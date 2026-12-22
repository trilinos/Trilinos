#!/usr/bin/env python3
"""Deterministic newline-delimited JSON worker for MueLu autotune tests.

Declared mode: proposes the baseline and one-at-a-time variations of the
search space.

Open mode (protocol version 2, no search space): proposes a fixed script of
partial parameter lists chosen with --script, then checks that MueLu reported
the expected status for each.  On a match it prints FAKE_OPEN_SCRIPT_OK to
stderr, otherwise FAKE_OPEN_SCRIPT_MISMATCH.

Options:
  --script NAME         open-mode script (default: default); see OPEN_SCRIPTS
  --expensive-sweeps N  relaxation sweeps for the expensive candidate
  --v1                  answer 'ready' as a version 1 worker (no 'modes')
"""

import argparse
import json
import sys


def log(message):
    print(message, file=sys.stderr, flush=True)


def emit(message):
    print(json.dumps(message, separators=(",", ":")), flush=True)


def candidate_values(param):
    if param["type"] == "categorical":
        return list(param.get("values", []))
    if param["type"] == "integer":
        lo = int(param["min"])
        hi = int(param["max"])
        values = [lo]
        if hi != lo:
            values.append(hi)
        return values
    lo = float(param["min"])
    hi = float(param["max"])
    values = [lo]
    mid = 0.5 * (lo + hi)
    if mid != lo and mid != hi:
        values.append(mid)
    if hi != lo:
        values.append(hi)
    return values


def make_candidates(spec):
    search_space = spec.get("search_space", [])
    max_evaluations = int(spec.get("max_evaluations", 1))

    baseline = {}
    for param in search_space:
        name = param["name"]
        if "initial_value" in param:
            baseline[name] = param["initial_value"]
        else:
            values = candidate_values(param)
            if values:
                baseline[name] = values[0]

    candidates = []

    def add(candidate):
        if candidate not in candidates and len(candidates) < max_evaluations:
            candidates.append(dict(candidate))

    add(baseline)
    for param in search_space:
        if len(candidates) >= max_evaluations:
            break
        for value in candidate_values(param):
            candidate = dict(baseline)
            candidate[param["name"]] = value
            add(candidate)
            if len(candidates) >= max_evaluations:
                break

    return candidates


def open_scripts(expensive_sweeps):
    """Each entry: (parameters, expected status)."""
    valid = ({"smoother: params": {"relaxation: sweeps": 2}}, "success")
    unknown = ({"smoother: tpye": "CHEBYSHEV"}, "invalid")
    frozen = ({"verbosity": "high"}, "invalid")
    disallowed_or_frozen = ({"problem: type": "Poisson-2D"}, "invalid")
    expensive = ({"smoother: params": {"relaxation: sweeps": expensive_sweeps}}, "failed")
    return {
        # A valid change, an unknown key, a frozen key, then a configuration
        # that hits 'max seconds per candidate'.
        "default": [valid, unknown, frozen, expensive],
        # Three invalid proposals in a row: MueLu stops before the fourth.
        "invalid-streak": [unknown, frozen, disallowed_or_frozen, valid],
        # For tests without a real hierarchy (every evaluated candidate succeeds).
        "basic": [valid, unknown, ({"max levels": 2}, "success")],
    }


def check_open_init(init):
    problems = []
    if init.get("version") != 2:
        problems.append("init version is not 2")
    if not isinstance(init.get("base_parameters"), dict):
        problems.append("init has no base_parameters object")
    if "autotune" in init.get("base_parameters", {}):
        problems.append("base_parameters still contains autotune")
    if "verbosity" not in init.get("frozen", []):
        problems.append("frozen list lacks the always-frozen 'verbosity'")
    problem = init.get("problem", {})
    if "global_rows" in problem and not problem["global_rows"] > 0:
        problems.append("problem.global_rows is not positive")
    return problems


def run_open(init, args):
    script = open_scripts(args.expensive_sweeps)[args.script]
    max_evaluations = int(init.get("max_evaluations", 1))
    max_invalid = int(init.get("max_consecutive_invalid", 3))
    problems = check_open_init(init)

    emit({"type": "ready", "protocol": "muelu-tuning-worker", "version": 2, "modes": ["declared", "open"]})

    statuses = []
    expected = []
    evaluations = 0
    consecutive_invalid = 0
    best_parameters, best_objective = {}, None
    for idx, (parameters, status) in enumerate(script):
        if evaluations >= max_evaluations or consecutive_invalid >= max_invalid:
            break
        emit({"type": "candidate", "candidate_id": str(idx), "parameters": parameters})
        tell = json.loads(sys.stdin.readline())
        if tell.get("type") == "shutdown":
            return 0
        if tell.get("type") != "tell":
            raise RuntimeError("expected tell message")
        log(f"fake worker: candidate {idx} {json.dumps(parameters)} -> {tell.get('status')}: {tell.get('message', '')}")
        statuses.append(tell.get("status"))
        expected.append(status)
        if tell.get("status") == "invalid":
            consecutive_invalid += 1
            continue
        consecutive_invalid = 0
        evaluations += 1
        if tell.get("status") == "success":
            if "applied_parameters" not in tell:
                problems.append(f"tell for candidate {idx} has no applied_parameters")
            if init.get("problem", {}).get("global_rows") and "hierarchy" not in tell:
                problems.append(f"tell for candidate {idx} has no hierarchy statistics")
            objective = float(tell.get("objective", 0.0))
            if best_objective is None or objective < best_objective:
                best_objective, best_parameters = objective, parameters

    if statuses != expected:
        problems.append(f"statuses {statuses} != expected {expected}")
    if problems:
        log("FAKE_OPEN_SCRIPT_MISMATCH " + "; ".join(problems))
    else:
        log(f"FAKE_OPEN_SCRIPT_OK statuses={','.join(statuses)}")

    emit({
        "type": "best",
        "best_parameters": best_parameters,
        "best_objective": 0.0 if best_objective is None else best_objective,
        "evaluations_performed": evaluations,
        "status": "success" if best_objective is not None else "failed",
        "message": "Fake tuning worker finished its open-mode script.",
    })
    for line in sys.stdin:
        if json.loads(line).get("type") == "shutdown":
            return 0
    return 0


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--script", default="default", choices=sorted(open_scripts(1)))
    parser.add_argument("--expensive-sweeps", type=int, default=20000)
    parser.add_argument("--v1", action="store_true")
    return parser.parse_args(argv)


def main():
    args = parse_args(sys.argv[1:])
    line = sys.stdin.readline()
    if not line:
        return 1
    init = json.loads(line)
    if init.get("type") != "init":
        raise RuntimeError("expected init message")

    if init.get("mode") == "open" and not args.v1:
        return run_open(init, args)

    candidates = make_candidates(init)
    best_candidate = {}
    best_objective = None
    evaluations = 0

    emit({"type": "ready", "protocol": "muelu-tuning-worker", "version": 1})

    for idx, candidate in enumerate(candidates):
        emit({"type": "candidate", "candidate_id": str(idx), "candidate": candidate})
        tell_line = sys.stdin.readline()
        if not tell_line:
            return 1
        tell = json.loads(tell_line)
        if tell.get("type") == "shutdown":
            return 0
        if tell.get("type") != "tell":
            raise RuntimeError("expected tell message")
        evaluations += 1
        objective = float(tell.get("objective", 0.0))
        if tell.get("status", "success") == "success" and (best_objective is None or objective < best_objective):
            best_objective = objective
            best_candidate = candidate

    emit(
        {
            "type": "best",
            "best_candidate": best_candidate,
            "best_objective": 0.0 if best_objective is None else best_objective,
            "evaluations_performed": evaluations,
            "status": "success" if best_objective is not None else "failed",
            "message": "Fake tuning worker selected the best evaluated candidate.",
        }
    )

    for line in sys.stdin:
        message = json.loads(line)
        if message.get("type") == "shutdown":
            return 0
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:  # pragma: no cover - defensive process diagnostics
        log(f"fake_muelu_tuning_worker.py failed: {exc}")
        raise
