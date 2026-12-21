#!/usr/bin/env python3
"""External LLM proposal worker for MueLu-owned tuning.

This worker speaks the same newline-delimited JSON protocol as
`muelu_gptune_worker.py`, but asks a Claude model for each candidate instead
of running GPTune.  MueLu still evaluates every candidate; the model sees the
search space, an optional problem description, and every result so far, and
proposes the next configuration as schema-constrained JSON.  Proposals are
validated and clamped to the search space before they are sent to MueLu.

Configuration (command-line options, so they can live in gptune.worker.argv):

  --model NAME          Model ID (default: $MUELU_LLM_MODEL, $ANTHROPIC_MODEL,
                        or claude-opus-5-5).
  --effort LEVEL        low | medium | high | xhigh | max (default: medium).
  --context TEXT        Free-text description of the problem being solved.
  --context-file PATH   Same, read from a file.
  --transcript PATH     Write the full conversation as JSON when finished.

Credentials and endpoint come from the environment as usual for the Anthropic
SDK (ANTHROPIC_API_KEY / ANTHROPIC_AUTH_TOKEN, ANTHROPIC_BASE_URL).  Stdout is
reserved for protocol messages; diagnostics go to stderr.
"""

import argparse
import json
import math
import os
import sys

# Keep a private handle on the real stdout for protocol messages and send
# everything else to stderr.
PROTOCOL_OUT = os.fdopen(os.dup(1), "w")
os.dup2(2, 1)
sys.stdout = sys.stderr

SYSTEM_PROMPT = """\
You are tuning the parameters of a MueLu algebraic multigrid preconditioner \
(Trilinos). MueLu builds a hierarchy and runs a Krylov solve for every \
configuration you propose, then reports the measured objective back to you.

Your job is to minimize the objective within a small evaluation budget:
- Use what you know about multigrid (smoother damping and sweeps, coarsening, \
aggregation, coarse solvers) to make a strong first guess, then use the \
measured results to refine.
- Each evaluation is expensive, so do not propose a configuration that has \
already been evaluated, and do not spend evaluations on choices you expect \
to be clearly worse.
- Stay strictly inside the bounds and allowed values of each parameter.
- Keep the rationale to one or two sentences.
"""


def log(message):
    print(f"[muelu_llm_worker] {message}", file=sys.stderr, flush=True)


def emit(message):
    PROTOCOL_OUT.write(json.dumps(message, separators=(",", ":")) + "\n")
    PROTOCOL_OUT.flush()


class Shutdown(Exception):
    pass


def read_message():
    line = sys.stdin.readline()
    if not line:
        raise Shutdown()
    message = json.loads(line)
    if message.get("type") == "shutdown":
        raise Shutdown()
    return message


def describe_param(key, param):
    ptype = param["type"]
    if ptype == "categorical":
        text = f"categorical, one of {json.dumps(param['values'])}"
    elif ptype == "integer":
        text = f"integer in [{param['min']}, {param['max']}]"
        if int(param.get("step", 1)) > 1:
            text += f" in steps of {param['step']}"
    else:
        text = f"real in [{param['min']}, {param['max']}]"
        if param.get("transform") == "log":
            text += " (log scale)"
    if "initial_value" in param:
        text += f"; the user's current value is {json.dumps(param['initial_value'])}"
    return f"- {key} = MueLu parameter \"{param['name']}\": {text}"


def candidate_schema(search_space):
    """JSON schema for one proposal.  Bounds are enforced in validate()."""
    properties = {}
    for i, param in enumerate(search_space):
        ptype = param["type"]
        if ptype == "categorical":
            properties[f"p{i}"] = {"type": "string", "enum": [str(v) for v in param["values"]]}
        elif ptype == "integer":
            properties[f"p{i}"] = {"type": "integer"}
        else:
            properties[f"p{i}"] = {"type": "number"}
    keys = list(properties)
    return {
        "type": "object",
        "properties": {
            "rationale": {"type": "string"},
            "candidate": {
                "type": "object",
                "properties": properties,
                "required": keys,
                "additionalProperties": False,
            },
        },
        "required": ["rationale", "candidate"],
        "additionalProperties": False,
    }


def validate(search_space, proposal):
    """Map a p0, p1, ... proposal onto MueLu keys, clamping to the space.

    Returns (candidate, notes) where notes lists any corrections made.
    """
    candidate = {}
    notes = []
    for i, param in enumerate(search_space):
        key, name, ptype = f"p{i}", param["name"], param["type"]
        if key not in proposal:
            raise ValueError(f"proposal is missing {key}")
        raw = proposal[key]
        if ptype == "categorical":
            by_str = {str(v): v for v in param["values"]}
            if str(raw) not in by_str:
                raise ValueError(f"{key}={raw!r} is not one of {list(by_str)}")
            candidate[name] = by_str[str(raw)]
            continue

        lo, hi = param["min"], param["max"]
        if ptype == "integer":
            value = int(round(float(raw)))
            step = max(1, int(param.get("step", 1)))
            value = lo + step * round((value - lo) / step)
            value = int(min(max(value, lo), hi))
        else:
            value = float(raw)
            if not math.isfinite(value):
                raise ValueError(f"{key}={raw!r} is not a finite number")
            value = min(max(value, float(lo)), float(hi))
        if value != raw:
            notes.append(f"{key} adjusted from {raw} to {value} to fit the search space")
        candidate[name] = value
    return candidate, notes


def to_params(search_space, candidate):
    """Inverse of validate(): MueLu-keyed candidate back to p0, p1, ..."""
    return {f"p{i}": candidate[param["name"]] for i, param in enumerate(search_space)}


def describe_result(tell, search_space):
    params = json.dumps(to_params(search_space, tell.get("candidate", {})))
    if tell.get("status", "success") != "success":
        reason = tell.get("message") or "setup or solve failed"
        return f"Candidate {params} FAILED: {reason}"
    m = tell.get("metrics", {})
    return (
        f"Candidate {params}: objective = {tell['objective']:.6g} "
        f"(setup {m.get('setup_time', 0):.4g} s, solve {m.get('solve_time', 0):.4g} s, "
        f"{m.get('iteration_count', -1)} iterations, converged = {m.get('converged')})"
    )


class Proposer:
    def __init__(self, args, spec):
        import anthropic  # deferred so --help works without the SDK

        self.anthropic = anthropic
        self.client = anthropic.Anthropic(max_retries=4)
        self.model = args.model
        self.effort = args.effort
        self.space = spec["search_space"]
        self.schema = candidate_schema(self.space)
        self.messages = []

        lines = [
            f"Objective to minimize: {spec['objective']}.",
            f"Evaluation budget: {spec['max_evaluations']} configurations.",
            "",
            "Search space (propose values for these keys):",
            *(describe_param(f"p{i}", p) for i, p in enumerate(self.space)),
        ]
        if args.context:
            lines += ["", "Problem description from the user:", args.context.strip()]
        lines += ["", "Propose the first configuration to evaluate."]
        self.messages.append({"role": "user", "content": "\n".join(lines)})

    def _ask(self):
        response = self.client.messages.create(
            model=self.model,
            max_tokens=16000,
            system=SYSTEM_PROMPT,
            cache_control={"type": "ephemeral"},
            output_config={"effort": self.effort, "format": {"type": "json_schema", "schema": self.schema}},
            messages=self.messages,
        )
        if response.stop_reason == "refusal":
            raise RuntimeError(f"model declined the request: {response.stop_details}")
        if response.stop_reason == "max_tokens":
            raise RuntimeError("model response was truncated at max_tokens")
        self.messages.append({"role": "assistant", "content": response.content})
        text = next((b.text for b in response.content if b.type == "text"), "")
        return json.loads(text)

    def propose(self, evaluated):
        """Return (candidate, rationale), retrying once on an invalid proposal."""
        for attempt in range(3):
            proposal = self._ask()
            try:
                candidate, notes = validate(self.space, proposal["candidate"])
            except (ValueError, TypeError) as exc:
                self.messages.append({"role": "user", "content": f"That proposal is invalid: {exc}. Propose again."})
                continue
            if candidate in evaluated and attempt < 2:
                self.messages.append({
                    "role": "user",
                    "content": "That configuration has already been evaluated. Propose a different one.",
                })
                continue
            for note in notes:
                log(note)
            return candidate, proposal.get("rationale", ""), notes
        raise RuntimeError("model did not produce a valid new proposal")

    def report(self, tell, notes, remaining):
        text = describe_result(tell, self.space)
        if notes:
            text += "\nNote: " + "; ".join(notes) + "."
        text += f"\n{remaining} evaluations remain. Propose the next configuration."
        self.messages.append({"role": "user", "content": text})

    def transcript(self):
        def plain(content):
            if isinstance(content, str):
                return content
            return [b.to_dict() if hasattr(b, "to_dict") else b for b in content]

        return [{"role": m["role"], "content": plain(m["content"])} for m in self.messages]


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--model", default=os.environ.get("MUELU_LLM_MODEL") or os.environ.get("ANTHROPIC_MODEL") or "claude-opus-5-5")
    parser.add_argument("--effort", default="medium", choices=["low", "medium", "high", "xhigh", "max"])
    parser.add_argument("--context", default="")
    parser.add_argument("--context-file")
    parser.add_argument("--transcript")
    args = parser.parse_args(argv)
    if args.context_file:
        with open(args.context_file) as f:
            args.context = (args.context + "\n" + f.read()).strip()
    return args


def main(argv):
    args = parse_args(argv)

    spec = read_message()
    if spec.get("type") != "init" or spec.get("protocol") != "muelu-gptune-worker":
        raise RuntimeError("expected a muelu-gptune-worker init message")
    if not spec.get("search_space"):
        raise RuntimeError("init message has an empty search space")

    proposer = Proposer(args, spec)
    emit({"type": "ready", "protocol": "muelu-gptune-worker", "version": 1})
    log(f"using model {args.model} at effort {args.effort}")

    max_evaluations = int(spec.get("max_evaluations", 1))
    evaluated = []
    best_candidate, best_objective = {}, None
    status, message = "success", "LLM worker selected the best evaluated candidate."

    try:
        for idx in range(max_evaluations):
            try:
                candidate, rationale, notes = proposer.propose(evaluated)
            except (proposer.anthropic.APIError, RuntimeError, ValueError) as exc:
                log(f"stopping early: {exc}")
                status, message = "stopped", f"LLM worker stopped early: {exc}"
                break

            log(f"eval {idx + 1}/{max_evaluations}: {json.dumps(candidate)} -- {rationale}")
            emit({"type": "candidate", "candidate_id": str(idx), "candidate": candidate})

            tell = read_message()
            if tell.get("type") != "tell":
                raise RuntimeError(f"expected tell message, got {tell.get('type')!r}")
            tell.setdefault("candidate", candidate)
            evaluated.append(candidate)
            log(describe_result(tell, proposer.space))

            if tell.get("status", "success") == "success":
                objective = float(tell["objective"])
                if best_objective is None or objective < best_objective:
                    best_candidate, best_objective = candidate, objective
            proposer.report(tell, notes, max_evaluations - idx - 1)
    finally:
        if args.transcript:
            with open(args.transcript, "w") as f:
                json.dump(proposer.transcript(), f, indent=2)

    if best_objective is None:
        if status != "stopped":
            message = "No LLM-proposed candidate evaluated successfully."
        status = "failed"
    emit({
        "type": "best",
        "best_candidate": best_candidate,
        "best_objective": 0.0 if best_objective is None else best_objective,
        "evaluations_performed": len(evaluated),
        "status": status,
        "message": message,
    })

    # Wait for MueLu to close the session.
    while True:
        read_message()


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Shutdown:
        sys.exit(0)
    except Exception as exc:
        log(f"failed: {exc}")
        raise
