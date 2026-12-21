#!/usr/bin/env python3
"""External LLM proposal worker for MueLu-owned tuning.

Speaks the `muelu-tuning-worker` protocol (version 2) over newline-delimited
JSON on stdin/stdout, and asks a Claude model for each candidate.  MueLu still
evaluates every candidate; the model sees the measured results and proposes
the next configuration.

Both autotune modes are supported:

  declared  The deck has an `autotune` > `search space`.  The model proposes
            values for the declared parameters (schema-constrained JSON);
            proposals are validated and clamped to the space.
  open      No search space.  The model sees the base deck, the problem facts
            MueLu computed, the allowed and frozen lists and documentation for
            the relevant MueLu parameters, and proposes a partial parameter
            list.  The worker sanity-checks the JSON; MueLu does the real
            validation and reports `invalid` proposals back with its message,
            which the model sees on the next turn.

Configuration (command-line options, so they can live in autotune.worker.argv):

  --model NAME          Model ID (default: $MUELU_LLM_MODEL, $ANTHROPIC_MODEL,
                        or claude-opus-5-5).
  --effort LEVEL        low | medium | high | xhigh | max (default: medium).
  --context TEXT        Extra free-text description of the problem (open mode
                        also receives autotune > problem description).
  --context-file PATH   Same, read from a file.
  --master-list PATH    MueLu masterList.xml for parameter documentation
                        (default: the copy in this source tree).
  --transcript PATH     Write the full conversation as JSON when finished.
  --no-fallbacks        Do not request server-side refusal fallbacks (for
                        endpoints that reject the beta parameter).
  --replay PATH         Testing: read model replies (a JSON list of strings)
                        from PATH instead of calling the API.

Credentials and endpoint come from the environment as usual for the Anthropic
SDK (ANTHROPIC_API_KEY / ANTHROPIC_AUTH_TOKEN, ANTHROPIC_BASE_URL).  Stdout is
reserved for protocol messages; diagnostics go to stderr.

Privacy: in open mode the prompt contains the problem description, matrix
statistics and the user's MueLu deck, all of which are sent to the model
service.
"""

import argparse
import json
import math
import os
import re
import sys
import xml.etree.ElementTree as ET

# Keep a private handle on the real stdout for protocol messages and send
# everything else to stderr.
PROTOCOL_OUT = os.fdopen(os.dup(1), "w")
os.dup2(2, 1)
sys.stdout = sys.stderr

PROTOCOL = "muelu-tuning-worker"
FALLBACK_BETA = "server-side-fallback-2026-07-01"
EPHEMERAL = {"type": "ephemeral"}
DEFAULT_MASTER_LIST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "doc", "UsersGuide", "masterList.xml")

DECLARED_SYSTEM_PROMPT = """\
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

OPEN_SYSTEM_PROMPT = """\
You are tuning a MueLu algebraic multigrid preconditioner (Trilinos). You \
choose which MueLu parameters to change, not only their values. Each \
proposal is a partial MueLu parameter list that MueLu merges over the user's \
deck, builds a hierarchy from, and evaluates with a Krylov solve; it then \
reports the measured objective and hierarchy statistics back to you.

Your job is to minimize the objective within a small evaluation budget:
- Start from the user's deck and the problem facts (size, nonzeros per row, \
block size, symmetry estimate, available user data such as coordinates or a \
nullspace). Make a strong first proposal from what you know about multigrid \
for this kind of problem, then refine using the measured results.
- Change only parameters you have a reason to change, and only keys that are \
allowed and not frozen. Do not propose options that need user data that is \
not available.
- Rules for the parameter list:
  * Top-level keys are MueLu parameters; sublists such as "smoother: params" \
and "coarse: params" are nested JSON objects with Ifpack2/Amesos2 settings.
  * Sublists merge into the deck. Changing "smoother: type" or "coarse: type" \
discards the deck's old "smoother: params" / "coarse: params", so give the \
settings the new type needs.
  * JSON null removes a key from the deck.
  * Use integers for integer parameters and decimals (e.g. 1.0) for real ones.
  * Level-specific sublists ("level 1", ...) are not supported.
- A proposal MueLu cannot accept comes back as "invalid" with MueLu's error \
message. Invalid proposals do not use up the budget, but several in a row end \
the run, so fix the problem the message describes.
- Do not repeat a configuration that has already been evaluated.
- Robustness matters, not just speed on the measured solve: before a \
configuration becomes the best so far, MueLu re-checks it on a random \
right-hand side and rejects it as failed if the preconditioner breaks down \
(for example a Chebyshev smoother with too few eigenvalue iterations).

Reply with exactly one JSON object and nothing else:
{"rationale": "<one or two sentences>", "parameters": {<partial MueLu parameter list>}}
"""

# Ifpack2 settings that masterList.xml does not document (they live inside
# the smoother and coarse params sublists).
IFPACK2_NOTES = """\
Common entries inside "smoother: params" (Ifpack2):
- smoother: type "RELAXATION": "relaxation: type" ("Jacobi", "Gauss-Seidel", \
"Symmetric Gauss-Seidel", "MT Gauss-Seidel", "MT Symmetric Gauss-Seidel", \
"Two-stage Gauss-Seidel"), "relaxation: sweeps" (int), \
"relaxation: damping factor" (double).
- smoother: type "CHEBYSHEV": "chebyshev: degree" (int), \
"chebyshev: ratio eigenvalue" (double), "chebyshev: eigenvalue max iterations" (int).
- smoother: type "ILUT": "fact: ilut level-of-fill" (double), \
"fact: drop tolerance" (double). smoother: type "RILUK": \
"fact: iluk level-of-fill" (int).
- smoother: type "SCHWARZ": "schwarz: overlap level" (int), \
"subdomain solver name" (e.g. "RILUK"), "subdomain solver parameters" (sublist).
"""

# Default documentation subset when the deck does not restrict keys.
DEFAULT_DOC_PREFIXES = (
    "smoother:", "coarse:", "aggregation:", "max levels", "multigrid algorithm",
    "sa:", "repartition:", "problem: type", "number of equations", "cycle type",
    "transpose: use implicit", "tentative:", "emin:",
)
MAX_DOC_ENTRIES = 90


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


# ---------------------------------------------------------------------------
# Model access


class ModelClient:
    """One Messages API conversation, or replayed replies for testing."""

    def __init__(self, args, system_prompt):
        self.model = args.model
        self.effort = args.effort
        self.system = system_prompt
        self.fallbacks = not args.no_fallbacks
        self.messages = []
        self.replay = None
        if args.replay:
            with open(args.replay) as f:
                self.replay = list(json.load(f))
            self.client = None
            self.api_errors = ()
        else:
            import anthropic  # deferred so --help and --replay work without the SDK

            self.client = anthropic.Anthropic(max_retries=4)
            self.api_errors = (anthropic.APIError,)

    def user(self, text):
        self.messages.append({"role": "user", "content": text})

    def _with_breakpoint(self):
        """The conversation with a cache breakpoint on the newest user message.

        Explicit breakpoints rather than top-level automatic caching: some
        routes (e.g. Bedrock through a proxy) ignore the top-level form.  Each
        turn reads the prefix cached by the previous turn's breakpoint.
        """
        messages = list(self.messages)
        last = messages[-1]
        if last["role"] == "user" and isinstance(last["content"], str):
            messages[-1] = {"role": "user", "content": [{"type": "text", "text": last["content"], "cache_control": EPHEMERAL}]}
        return messages

    def ask(self, schema=None):
        """Send the conversation, append the reply, and return its text."""
        if self.replay is not None:
            if not self.replay:
                raise RuntimeError("replay file has no more model replies")
            text = self.replay.pop(0)
            self.messages.append({"role": "assistant", "content": text})
            return text

        output_config = {"effort": self.effort}
        if schema is not None:
            output_config["format"] = {"type": "json_schema", "schema": schema}
        request = dict(
            model=self.model,
            max_tokens=16000,
            system=[{"type": "text", "text": self.system, "cache_control": EPHEMERAL}],
            output_config=output_config,
            messages=self._with_breakpoint(),
        )
        if self.fallbacks:
            # On a policy decline the API re-runs the request on a fallback
            # model chosen by refusal category.
            response = self.client.beta.messages.create(betas=[FALLBACK_BETA], fallbacks="default", **request)
        else:
            response = self.client.messages.create(**request)

        if response.stop_reason == "refusal":
            raise RuntimeError(f"model declined the request: {response.stop_details}")
        if response.stop_reason == "max_tokens":
            raise RuntimeError("model response was truncated at max_tokens")
        u = response.usage
        log(f"usage: input {u.input_tokens}, cache read {getattr(u, 'cache_read_input_tokens', 0) or 0}, "
            f"cache write {getattr(u, 'cache_creation_input_tokens', 0) or 0}, output {u.output_tokens}")
        # Pass the content back unchanged (thinking and fallback blocks included).
        self.messages.append({"role": "assistant", "content": response.content})
        return "".join(b.text for b in response.content if b.type == "text")

    def transcript(self):
        def plain(content):
            if isinstance(content, str):
                return content
            return [b.to_dict() if hasattr(b, "to_dict") else b for b in content]

        return [{"role": m["role"], "content": plain(m["content"])} for m in self.messages]


def format_hierarchy(h):
    if not h:
        return ""
    rows = ", ".join(f"{int(r)}" for r in h.get("rows_per_level", []))
    return (
        f"; hierarchy: {h.get('levels')} levels, rows per level [{rows}], "
        f"operator complexity {h.get('operator_complexity', 0):.3g}, coarse solver {h.get('coarse_solver', '?')}"
    )


def describe_baseline(spec):
    """Line for the result MueLu measured for the unchanged deck, if any."""
    b = spec.get("baseline")
    if not b:
        return []
    if b.get("status") != "success":
        return ["", f"The user's deck unchanged was evaluated first and FAILED: {b.get('message') or 'setup or solve failed'}"]
    return ["", "The user's deck unchanged was evaluated first (this did not use the budget; it is kept unless "
            f"you beat it): {format_metrics(b)}{format_hierarchy(b.get('hierarchy'))}"]


def format_metrics(tell):
    m = tell.get("metrics", {})
    return (
        f"objective = {tell.get('objective', 0):.6g} (setup {m.get('setup_time', 0):.4g} s, "
        f"solve {m.get('solve_time', 0):.4g} s, {m.get('iteration_count', -1)} iterations, "
        f"converged = {m.get('converged')})"
    )


# ---------------------------------------------------------------------------
# Declared mode (fixed, typed search space)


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


class DeclaredProposer:
    def __init__(self, args, spec):
        self.model = ModelClient(args, DECLARED_SYSTEM_PROMPT)
        self.space = spec["search_space"]
        self.schema = candidate_schema(self.space)
        lines = [
            f"Objective to minimize: {spec['objective']}.",
            f"Evaluation budget: {spec['max_evaluations']} configurations.",
            "",
            "Search space (propose values for these keys):",
            *(describe_param(f"p{i}", p) for i, p in enumerate(self.space)),
        ]
        if args.context:
            lines += ["", "Problem description from the user:", args.context.strip()]
        lines += describe_baseline(spec)
        lines += ["", "Propose the first configuration to evaluate."]
        self.model.user("\n".join(lines))

    def propose(self, evaluated):
        """Return (candidate, rationale, notes), retrying on an invalid proposal."""
        for attempt in range(3):
            proposal = json.loads(self.model.ask(self.schema))
            try:
                candidate, notes = validate(self.space, proposal["candidate"])
            except (ValueError, TypeError, KeyError) as exc:
                self.model.user(f"That proposal is invalid: {exc}. Propose again.")
                continue
            if candidate in evaluated and attempt < 2:
                self.model.user("That configuration has already been evaluated. Propose a different one.")
                continue
            for note in notes:
                log(note)
            return candidate, proposal.get("rationale", ""), notes
        raise RuntimeError("model did not produce a valid new proposal")

    def describe(self, tell, candidate):
        params = json.dumps(to_params(self.space, candidate))
        if tell.get("status", "success") != "success":
            return f"Candidate {params} FAILED: {tell.get('message') or 'setup or solve failed'}"
        return f"Candidate {params}: {format_metrics(tell)}{format_hierarchy(tell.get('hierarchy'))}"

    def report(self, tell, candidate, notes, remaining):
        text = self.describe(tell, candidate)
        if notes:
            text += "\nNote: " + "; ".join(notes) + "."
        text += f"\n{remaining} evaluations remain. Propose the next configuration."
        self.model.user(text)


def run_declared(args, spec):
    if not spec.get("search_space"):
        raise RuntimeError("declared-mode init message has an empty search space")
    proposer = DeclaredProposer(args, spec)
    emit({"type": "ready", "protocol": PROTOCOL, "version": 2, "modes": ["declared", "open"]})
    log(f"declared mode; using model {args.model} at effort {args.effort}")

    max_evaluations = int(spec.get("max_evaluations", 1))
    evaluated = []
    best_candidate, best_objective = {}, None
    status, message = "success", "LLM worker selected the best evaluated candidate."
    try:
        for idx in range(max_evaluations):
            try:
                candidate, rationale, notes = proposer.propose(evaluated)
            except (*proposer.model.api_errors, RuntimeError, ValueError) as exc:
                log(f"stopping early: {exc}")
                status, message = "stopped", f"LLM worker stopped early: {exc}"
                break

            log(f"eval {idx + 1}/{max_evaluations}: {json.dumps(candidate)} -- {rationale}")
            emit({"type": "candidate", "candidate_id": str(idx), "candidate": candidate})
            tell = read_message()
            if tell.get("type") != "tell":
                raise RuntimeError(f"expected tell message, got {tell.get('type')!r}")
            evaluated.append(candidate)
            log(proposer.describe(tell, candidate))
            if tell.get("status", "success") == "success":
                objective = float(tell["objective"])
                if best_objective is None or objective < best_objective:
                    best_candidate, best_objective = candidate, objective
            proposer.report(tell, candidate, notes, max_evaluations - idx - 1)
    finally:
        write_transcript(args, proposer.model)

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


# ---------------------------------------------------------------------------
# Open mode (the model picks the parameters)


def leaf(path):
    return path.rsplit("||", 1)[-1]


def matches(pattern, path):
    """Same rule as MueLu's MatchesParameterPattern."""
    if not pattern:
        return False
    if pattern.endswith("*"):
        prefix = pattern[:-1]
        return path.startswith(prefix) or leaf(path).startswith(prefix)
    return path == pattern or leaf(path) == pattern or path.startswith(pattern + "||")


def flatten(params, prefix=""):
    """Nested parameter object -> {'a||b': value}.  Empty objects are skipped."""
    out = {}
    for key, value in params.items():
        path = f"{prefix}||{key}" if prefix else key
        if isinstance(value, dict):
            out.update(flatten(value, path))
        else:
            out[path] = value
    return out


def canonical(params):
    return json.dumps(params, sort_keys=True, separators=(",", ":"))


def extract_json_object(text):
    """Parse the reply: a bare JSON object, possibly inside a ``` fence."""
    fence = re.search(r"```(?:json)?\s*(\{.*\})\s*```", text, re.S)
    if fence:
        text = fence.group(1)
    start = text.find("{")
    if start < 0:
        raise ValueError("the reply contains no JSON object")
    obj, _ = json.JSONDecoder().raw_decode(text[start:])
    if not isinstance(obj, dict):
        raise ValueError("the reply is not a JSON object")
    return obj


def check_open_proposal(reply, allowed, frozen):
    """Sanity checks before MueLu sees the proposal.  Returns (parameters, rationale)."""
    if "parameters" not in reply or not isinstance(reply["parameters"], dict):
        raise ValueError('the reply must have a "parameters" object')
    parameters = reply["parameters"]
    flat = flatten(parameters)
    if not flat:
        raise ValueError('"parameters" does not change anything')
    for path, value in flat.items():
        if not path or any(not part for part in path.split("||")):
            raise ValueError(f"empty parameter name in {path!r}")
        if isinstance(value, float) and not math.isfinite(value):
            raise ValueError(f"{path} is not a finite number")
        if isinstance(value, list) and not all(isinstance(v, (int, float, str)) and not isinstance(v, bool) for v in value):
            raise ValueError(f"{path}: arrays may contain only numbers or strings")
        hit = next((p for p in frozen if matches(p, path)), None)
        if hit:
            raise ValueError(f"{path} is frozen (matches {hit!r}); do not change it")
        if allowed and not any(matches(p, path) for p in allowed):
            raise ValueError(f"{path} is not in the allowed parameters {allowed}")
    return parameters, str(reply.get("rationale", ""))


def strip_latex(text):
    text = re.sub(r"Table~?\\ref\{[^}]*\}", "the User's Guide", text)
    text = re.sub(r"\\(?:texttt|textit|textbf|emph)\{([^}]*)\}", r"\1", text)
    text = re.sub(r"\\[a-zA-Z]+\{([^}]*)\}", r"\1", text)
    return re.sub(r"\s+", " ", text.replace("~", " ")).strip()


def load_parameter_docs(path, allowed, frozen):
    """Curated MueLu parameter documentation from masterList.xml."""
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as exc:
        log(f"no parameter documentation ({path}: {exc})")
        return []
    lines = []
    for category in root:
        for p in category.findall("parameter"):
            name = (p.findtext("name") or "").strip()
            if not name or (p.findtext("visible") or "").strip() == "false":
                continue
            if any(matches(f, name) for f in frozen):
                continue
            if allowed:
                if not any(matches(a, name) or a.startswith(name + "||") for a in allowed):
                    continue
            elif not name.startswith(DEFAULT_DOC_PREFIXES):
                continue
            ptype = (p.findtext("type") or "").replace("\\parameterlist", "sublist").strip()
            default = (p.findtext("default") or "").strip()
            desc = strip_latex(p.findtext("description") or "")
            lines.append(f"- \"{name}\" ({ptype}, default {default}): {desc}")
            if len(lines) >= MAX_DOC_ENTRIES:
                return lines
    return lines


def describe_problem(problem):
    lines = []
    if problem.get("description"):
        lines.append(f"Description from the user: {problem['description']}")
    facts = [(k, problem[k]) for k in ("global_rows", "global_nnz", "nnz_per_row", "block_size",
                                       "symmetry_estimate", "user_data", "num_ranks", "execution_space") if k in problem]
    if facts:
        lines.append("Facts computed by MueLu:")
        for key, value in facts:
            if key == "symmetry_estimate":
                note = " (||Ax - A^T x|| / ||Ax|| for a random x; ~0 means symmetric)" if value is not None else " (not available)"
                lines.append(f"- symmetry_estimate: {json.dumps(value)}{note}")
            else:
                lines.append(f"- {key}: {json.dumps(value)}")
    return lines


class OpenProposer:
    def __init__(self, args, spec):
        self.model = ModelClient(args, OPEN_SYSTEM_PROMPT)
        self.allowed = list(spec.get("allowed", []))
        self.frozen = list(spec.get("frozen", []))
        self.max_invalid = int(spec.get("max_consecutive_invalid", 3))

        problem = dict(spec.get("problem", {}))
        if args.context:
            problem["description"] = (problem.get("description", "") + "\n" + args.context).strip()
        limit = float(spec.get("max_seconds_per_candidate") or 0)
        lines = [
            f"Objective to minimize: {spec['objective']}.",
            f"Evaluation budget: {spec['max_evaluations']} evaluated configurations "
            f"(invalid proposals are free, but {self.max_invalid} invalid proposals in a row end the run).",
        ]
        if limit > 0:
            lines.append(f"Time limit: a configuration whose setup plus solve takes longer than {limit:g} s fails.")
        lines += ["", "Problem:", *describe_problem(problem)]
        lines += describe_baseline(spec)
        lines += ["", "The user's MueLu deck (your proposals are merged over it):",
                  json.dumps(spec.get("base_parameters", {}), indent=1)]
        lines += ["", "Allowed parameters: " + (json.dumps(self.allowed) if self.allowed else "any valid MueLu parameter that is not frozen")]
        lines += ["Frozen parameters (never change these): " + json.dumps(self.frozen),
                  "Matching: an entry matches a full '||' path, a leaf name or a sublist that contains the key; "
                  "a trailing '*' matches by prefix."]
        docs = load_parameter_docs(args.master_list, self.allowed, self.frozen)
        if docs:
            lines += ["", "MueLu parameters (from MueLu's master parameter list):", *docs]
        lines += ["", IFPACK2_NOTES, "Propose the first configuration to evaluate."]
        self.model.user("\n".join(lines))

    def propose(self, evaluated):
        """Return (parameters, rationale), re-asking on replies that fail local checks."""
        for attempt in range(3):
            text = self.model.ask()
            try:
                parameters, rationale = check_open_proposal(extract_json_object(text), self.allowed, self.frozen)
            except (ValueError, TypeError) as exc:
                self.model.user(f"That reply is not usable: {exc}. Reply again with one JSON object "
                                '{"rationale": ..., "parameters": {...}}.')
                continue
            if canonical(parameters) in evaluated and attempt < 2:
                self.model.user("That configuration has already been evaluated. Propose a different one.")
                continue
            return parameters, rationale
        raise RuntimeError("model did not produce a usable new proposal")

    @staticmethod
    def describe(tell, parameters):
        status = tell.get("status", "success")
        text = f"Proposal {json.dumps(parameters)}: "
        if status == "invalid":
            return text + f"INVALID (rejected by MueLu before setup, budget not used): {tell.get('message')}"
        if status != "success":
            text += f"FAILED: {tell.get('message') or 'setup or solve failed'}; {format_metrics(tell)}"
        else:
            text += format_metrics(tell)
        text += format_hierarchy(tell.get("hierarchy"))
        if tell.get("removed_parameters"):
            text += f"; removed from the deck: {json.dumps(tell['removed_parameters'])}"
        if "applied_parameters" in tell:
            text += f"; MueLu applied: {json.dumps(tell['applied_parameters'])}"
        return text

    def report(self, tell, parameters, remaining, consecutive_invalid):
        text = self.describe(tell, parameters)
        if consecutive_invalid:
            text += f"\n{consecutive_invalid} invalid proposal(s) in a row; the run ends at {self.max_invalid}."
        text += f"\n{remaining} evaluations remain. Propose the next configuration."
        self.model.user(text)


def run_open(args, spec):
    proposer = OpenProposer(args, spec)
    emit({"type": "ready", "protocol": PROTOCOL, "version": 2, "modes": ["declared", "open"]})
    log(f"open mode; using model {args.model} at effort {args.effort}")

    max_evaluations = int(spec.get("max_evaluations", 1))
    evaluated = set()
    evaluations = consecutive_invalid = proposals = 0
    best_parameters, best_objective = {}, None
    status, message = "success", "LLM worker selected the best evaluated candidate."
    try:
        while evaluations < max_evaluations and consecutive_invalid < proposer.max_invalid:
            try:
                parameters, rationale = proposer.propose(evaluated)
            except (*proposer.model.api_errors, RuntimeError, ValueError) as exc:
                log(f"stopping early: {exc}")
                status, message = "stopped", f"LLM worker stopped early: {exc}"
                break

            log(f"proposal {proposals + 1} (evaluation {evaluations + 1}/{max_evaluations}): {json.dumps(parameters)} -- {rationale}")
            emit({"type": "candidate", "candidate_id": str(proposals), "parameters": parameters})
            proposals += 1
            tell = read_message()
            if tell.get("type") != "tell":
                raise RuntimeError(f"expected tell message, got {tell.get('type')!r}")
            log(proposer.describe(tell, parameters))

            if tell.get("status") == "invalid":
                consecutive_invalid += 1
            else:
                consecutive_invalid = 0
                evaluations += 1
                evaluated.add(canonical(parameters))
                if tell.get("status", "success") == "success":
                    objective = float(tell["objective"])
                    if best_objective is None or objective < best_objective:
                        best_parameters, best_objective = parameters, objective
            if evaluations < max_evaluations and consecutive_invalid < proposer.max_invalid:
                proposer.report(tell, parameters, max_evaluations - evaluations, consecutive_invalid)
    finally:
        write_transcript(args, proposer.model)

    if consecutive_invalid >= proposer.max_invalid:
        status, message = "stopped", f"LLM worker stopped after {consecutive_invalid} consecutive invalid proposals."
    if best_objective is None:
        if status != "stopped":
            message = "No LLM-proposed candidate evaluated successfully."
        status = "failed"
    emit({
        "type": "best",
        "best_parameters": best_parameters,
        "best_objective": 0.0 if best_objective is None else best_objective,
        "evaluations_performed": evaluations,
        "status": status,
        "message": message,
    })


# ---------------------------------------------------------------------------


def write_transcript(args, model):
    if args.transcript:
        with open(args.transcript, "w") as f:
            json.dump(model.transcript(), f, indent=2)


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--model", default=os.environ.get("MUELU_LLM_MODEL") or os.environ.get("ANTHROPIC_MODEL") or "claude-opus-5-5")
    parser.add_argument("--effort", default="medium", choices=["low", "medium", "high", "xhigh", "max"])
    parser.add_argument("--context", default="")
    parser.add_argument("--context-file")
    parser.add_argument("--master-list", default=DEFAULT_MASTER_LIST)
    parser.add_argument("--transcript")
    parser.add_argument("--no-fallbacks", action="store_true")
    parser.add_argument("--replay")
    args = parser.parse_args(argv)
    if args.context_file:
        with open(args.context_file) as f:
            args.context = (args.context + "\n" + f.read()).strip()
    return args


def main(argv):
    args = parse_args(argv)
    spec = read_message()
    if spec.get("type") != "init" or spec.get("protocol") != PROTOCOL:
        raise RuntimeError(f"expected a {PROTOCOL} init message")

    if spec.get("mode", "declared") == "open":
        run_open(args, spec)
    else:
        run_declared(args, spec)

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
