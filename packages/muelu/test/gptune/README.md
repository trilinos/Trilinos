# Optional MueLu/GPTune Python integration test

This directory contains two optional MueLu/GPTune paths:

- `diffusion_gptune_demo.py`: a Python-driver integration test that runs the
  GPTune Python stack against a small MueLu diffusion problem.
- `muelu_gptune_worker.py`: an external worker for the MueLu-owned tuning path,
  where MueLu applies/evaluates candidates and Python only proposes them through
  a newline-delimited JSON ask/tell protocol.

Both paths are off by default and intended for environments that can provide the
needed Python runtime dependencies.

The integration test does the following:

1. imports GPTune through Python,
2. asks GPTune to tune a few MueLu parameters for a small `Laplace2D` problem,
3. evaluates each GPTune candidate by launching the existing MueLu scaling
   driver, and
4. reports the best parameter set with a `GPTUNE_DEMO_BEST ...` line.

The Python-driver integration path remains useful as an end-to-end GPTune smoke
test.  The C++ `autotune` sublist now also has a MueLu-owned startup tuning loop
with a fixed deterministic backend and an optional external worker backend.
That path records typed candidate history, supports solve-oriented objectives,
and can return the best evaluated hierarchy without a duplicate final setup.  The
worker backend keeps Python/GPTune out of the Trilinos process: C++ sends an
`init` JSON message, reads `candidate` messages, evaluates each candidate inside
MueLu, sends `tell` messages with objectives, and receives a final `best`
message.

For a standalone setup guide suitable for sharing with other users, see
[`SETUP.md`](SETUP.md).

## CMake options

Configure Trilinos with MueLu and enable the optional test:

```bash
cmake -S /path/to/Trilinos -B /path/to/build \
  -DTrilinos_ENABLE_MueLu=ON \
  -DMueLu_ENABLE_GPTUNE_PYTHON_DEMO=ON \
  -DMueLu_AUTOTUNE_PYTHONPATH=/path/to/GPTune \
  -DPython3_EXECUTABLE=/path/to/gptune-python
```

`MueLu_AUTOTUNE_PYTHONPATH` should point at a GPTune checkout whose parent path
lets Python import `GPTune`.  When this variable is set, the CTest environment
uses it directly instead of appending the ambient `PYTHONPATH`; this avoids
mixing the requested Python executable with incompatible site-packages from the
Trilinos build environment.

To opt into the MueLu-owned external worker backend, also configure with:

```bash
-DMueLu_ENABLE_AUTOTUNE_WORKER=ON
```

Then use `autotune.backend = worker` (the default when
`autotune.worker.argv` is set) and provide `autotune.worker.argv` in the MueLu
parameter list, for example an argv array equivalent to:

```text
python3 /path/to/muelu_gptune_worker.py
```

The deterministic `fake_muelu_tuning_worker.py` script uses the same protocol and
is intended for process/protocol tests that should not import GPTune.

The worker can be any executable that speaks the `muelu-tuning-worker`
protocol (MueLu speaks version 2; version 1 workers such as
`muelu_gptune_worker.py` keep working in declared mode). Teuchos splits `Array(string)` values on commas, so `autotune` > `worker` >
`argv` entries cannot contain commas.

`muelu_gptune_worker.py` runs GPTune's own `MLA` loop; each GPTune objective
call becomes a `candidate` message that MueLu evaluates.  Under MPI only rank 0
launches the worker, and candidate timings are max-reduced across ranks, so all
ranks retain the same hierarchy.  `gptune_worker_poisson.xml.in` is a complete
XML-only example (`smoother: params||relaxation: sweeps` and `damping factor`,
iteration-count objective); with the worker option enabled it is run by the
`AutotuneWorkerXMLPoisson` test on two ranks.  Parameters with `active if`
clauses are always sent to GPTune as active.

Set `autotune` > `write tuned deck` to a filename to have rank 0 write the best
parameter list as a plain MueLu XML deck after tuning (the base deck plus the
best candidate, with the `autotune` sublist and non-serializable entries such as
`user data` removed).  That deck can be passed to MueLu directly without
re-tuning.  If no candidate succeeds, nothing is written and the result message
says so.  The default (empty) writes nothing.

## Baseline and robustness check (both modes)

Two keys guard against tuning making things worse:

| Key | Type | Default | Meaning |
|---|---|---|---|
| `evaluate baseline` | bool | `true` with the worker backend, `false` with `fixed` | Evaluate the deck unchanged before the worker's first proposal.  It does not use `max evaluations`, it is kept if no proposal beats it, and its result is sent to the worker as `baseline` in `init`.  The fixed backend already starts from a baseline candidate. |
| `verify best candidate` | bool | `true` | Before a candidate becomes the new best, run one untimed solve (same solver, tolerance and iteration cap) on a random right-hand side.  A breakdown or non-convergence makes the candidate `failed`, with the reason in its `tell` message. |

The timed evaluation solves with the right-hand side `A*ones`, which is smooth
and can hide a preconditioner that is not positive definite.  In experiments,
an LLM worker cut `chebyshev: eigenvalue max iterations` to 3-5; the resulting
decks scored well during tuning but CG broke down on other right-hand sides.
The check only runs for would-be best candidates, so it costs one extra solve
each time the best improves.  It verifies the hierarchy that is kept; a
setting that is only sometimes unstable (eigenvalue estimates use a random
start vector) can still pass once and fail in a later setup.

## Open search mode

With a `search space` sublist, autotune runs in **declared mode**: the worker
only varies the declared, typed parameters (this is what GPTune needs).
Without one, it runs in **open mode**: the worker proposes partial MueLu
parameter lists, which MueLu checks against its own parameter schema and
merges over the user's deck.  Open mode needs a worker that declares
`"modes": [..., "open"]` in its `ready` message; a version 1 worker is
rejected at startup.

Optional keys (open mode only; combining `allowed parameters`,
`frozen parameters` or `problem description` with `search space` is an error):

| Key | Type | Default | Meaning |
|---|---|---|---|
| `problem description` | string | empty | Free text passed to the worker. |
| `allowed parameters` | Array(string) | empty = any valid key | Keys the worker may change. |
| `frozen parameters` | Array(string) | empty | Keys the worker may not change; frozen wins over allowed. |
| `max seconds per candidate` | double | 0 = no limit | Soft time limit (also honored in declared mode). |

An `allowed`/`frozen` entry matches a full `||` path, a leaf name, or a
sublist that contains the path; a trailing `*` matches by prefix on the path or
the leaf (`smoother: *` covers `smoother: type` and everything in
`smoother: params`).  A plain name that is neither a MueLu nor an Ifpack2
parameter is a parse error, so typos do not silently match nothing.  Entries
cannot contain commas (Teuchos splits `Array(string)` values on commas).

Some keys are always frozen: `autotune`, `user data`, `verbosity`,
`output filename`, `print initial parameters`, `print unused parameters`,
`export data`, `xml parameter file`, `parameterlist: syntax`,
`hierarchy label`, `number of equations`, `use external multigrid package`,
`amgx:params`, `Hierarchy`, `Factories`, `MueLu preconditioner`, `level *`
(level-specific sublists are not tunable in this version), the aggregation and
aggregate-quality file-output keys, `repartition: print partition distribution`,
`maxwell1: dump matrices`, `refmaxwell: dump matrices`, `debug: graph level`,
`synchronize factory timers` and `kokkos tuning: muelu parameter mapping`.
`problem: type` is not frozen by default; freeze it if resetting its defaults
would be surprising.  Decks using the advanced factory syntax, a facade, an
external XML file or ML syntax are rejected in open mode.

How a proposal becomes a candidate:

- Top-level keys and their types come from MueLu's master list.  Unknown keys
  make the proposal `invalid` (with a "did you mean" hint); they are never
  dropped.  Integers are accepted for `double` parameters, not vice versa.
- Keys inside sublists (`smoother: params`, `coarse: params`, ...) are not
  validated by MueLu.  Their type comes from the base deck, then from Ifpack2's
  valid parameters, then from the JSON literal (`1` is an int, `1.0` a
  double).  Errors there surface as `failed` during setup.
- Sublists merge into the base deck.  JSON `null` removes a key or sublist.
  Changing `smoother: type`, `smoother: pre type`, `smoother: post type` or
  `coarse: type` drops the base deck's matching `... params` sublist, since
  those settings belong to the old type; the `tell` message lists such
  removals in `removed_parameters`.
- Frozen and disallowed keys (including implied removals) make the proposal
  `invalid`.  So does an error from MueLu's own validation
  (`ParameterListInterpreter`), whose message is passed back verbatim.

`invalid` proposals do not use up `max evaluations`; after 3 in a row the loop
stops and keeps the best result so far.  `failed` (setup or solve error, time
limit, non-convergence) does use up the budget.

**Time limit.**  A collective setup cannot be interrupted safely, so
`max seconds per candidate` is soft: if the slowest rank's setup time exceeds
it, the solve is skipped and the candidate `failed`; otherwise the solve runs
(capped by `evaluation` > `max iterations`) and the candidate fails if setup
plus solve time exceeds the limit.  All decisions use max-reduced times, so
every rank takes the same branch.

**Protocol (version 2).**  In open mode `init` adds `mode: "open"`,
`base_parameters` (the deck as nested JSON, without `autotune` and `user data`),
`allowed`, `frozen` (the effective list including the always-frozen keys),
`max_consecutive_invalid`, `baseline` (when evaluated), and `problem` with the description and global
facts: `global_rows`, `global_nnz`, `nnz_per_row` (`mean`, `max`),
`block_size`, `symmetry_estimate` (`||Ax - A^T x|| / ||Ax||` for one random
`x`, or `null`), `user_data` (names of the entries present), `num_ranks` and
`execution_space`.  Candidates are
`{"type": "candidate", "candidate_id": ..., "parameters": {nested partial list}}`.
`tell` carries `status` (`success`, `failed` or `invalid`), `message`,
`metrics`, `applied_parameters` and `removed_parameters`, and in both modes a
`hierarchy` object (`levels`, `rows_per_level`, `nnz_per_level`,
`operator_complexity`, `coarse_solver`) when a hierarchy was built.  The final
`best` message may carry `best_parameters`.  Declared mode sends `mode:
"declared"` and is otherwise unchanged.

`fake_muelu_tuning_worker.py` implements open mode with fixed scripts;
`open_worker_poisson.xml.in` runs its default script (a valid change, an
unknown key, a frozen key, and a configuration over the time limit) as the
`AutotuneOpenModeFakeWorker` tests on one and two ranks.

**Recommended use.**  Open-mode runs with an LLM worker are not reproducible
(`seed` does not control them).  Tune once with `write tuned deck`, then use the
written deck in production: no worker, network or nondeterminism at run time.

**Privacy.**  Open mode sends the problem description, matrix statistics and
your deck to the worker.  If the worker calls an external model service, that
information leaves the machine; some applications will need a local model or
cannot use an LLM worker at all.

A known-good local configuration used during development was:

```bash
-DMueLu_ENABLE_GPTUNE_PYTHON_DEMO=ON
-DMueLu_AUTOTUNE_PYTHONPATH=/scratch/malphil/tuner-ldrd/GPTune
-DPython3_EXECUTABLE=/scratch/malphil/tuner-ldrd/gptune-venv-313-test/bin/python
```

## Verify the Python environment

Before configuring Trilinos, check that the selected Python can import the
packages the integration test needs:

```bash
PYTHONPATH=/path/to/GPTune /path/to/gptune-python - <<'PY'
from autotune.space import Space, Integer, Real
from autotune.problem import TuningProblem
from GPTune.gptune import GPTune
from GPTune.computer import Computer
from GPTune.data import Data
from GPTune.options import Options
print("GPTUNE_IMPORT_OK")
PY
```

The PyPI package named `autotune` is not sufficient for GPTune; the required
module is the GPTune/ytopt `autotune` package that provides
`autotune.space` and `autotune.problem`.

## Run the integration test

After configuring and building, run the integration test with verbose output:

```bash
ctest --test-dir /path/to/build -R GPTunePythonIntegration -V
```

A real GPTune run prints lines like:

```text
GPTUNE_DEMO_IMPORT_OK
GPTUNE_DEMO_EVAL eval=1 ... objective=...
GPTUNE_DEMO_BEST max_levels=... relaxation_sweeps=... objective=...
```

If the GPTune Python stack is unavailable, the test prints:

```text
GPTUNE_DEMO_SKIP GPTune Python stack is unavailable: ...
```

and passes.  This skip behavior keeps GPTune as an optional runtime dependency
for MueLu.  To turn missing GPTune imports into a hard failure while debugging,
run `diffusion_gptune_demo.py` manually with `--require-gptune`.

## Experimental: LLM-proposed candidates

`muelu_llm_worker.py` speaks the worker protocol (version 2, both modes) but
asks a Claude model for each candidate instead of running GPTune.  It needs the
`anthropic` Python package, network access, and API credentials
(`ANTHROPIC_API_KEY` or `ANTHROPIC_AUTH_TOKEN`, optionally `ANTHROPIC_BASE_URL`).

- **Declared mode:** the model proposes values for the declared search space as
  schema-constrained JSON; proposals are validated and clamped to the space.
- **Open mode:** the model sees the base deck, the problem facts, the allowed
  and frozen lists, and documentation for the relevant MueLu parameters (a
  curated subset of `doc/UsersGuide/masterList.xml`, plus notes on common
  Ifpack2 smoother settings), and replies with a partial parameter list.  The
  worker checks the JSON and the allowed/frozen lists itself and re-asks on a
  bad reply; MueLu does the real validation, and its `invalid` messages and the
  hierarchy statistics of each evaluated candidate go back to the model on the
  next turn.

Select it through `autotune.worker.argv`, for example:

```text
{python3, /path/to/muelu_llm_worker.py, --effort, high, --transcript, run.json}
```

Options: `--model` (default `$MUELU_LLM_MODEL`, then `$ANTHROPIC_MODEL`, then
`claude-opus-5-5`), `--effort`, `--context`/`--context-file` (extra problem
description), `--master-list` (parameter documentation source), `--transcript`
to save the conversation (keep it: LLM runs are not reproducible and `seed`
does not control them), `--no-fallbacks` (the worker otherwise asks the API to
retry a declined request on a fallback model), and `--replay FILE` (testing:
take model replies from a JSON list instead of calling the API).  Teuchos
splits `Array(string)` values on commas, so keep commas out of `--context` or
use `--context-file`.  Configured examples are `llm_worker_poisson.xml`
(declared) and `llm_open_poisson.xml` (open); they are not registered as CTests
because they need credentials.  See "Open search mode" above for the privacy
note: in open mode the deck and matrix statistics are sent to the model service.

## Dependency notes

GPTune's Python dependencies include packages such as `GPy`, `autotune`,
`scikit-optimize`, `cGP`, and `hybridMinimization`.  Some GPTune requirement
files refer to GitHub-hosted dependencies, so offline or restricted containers
may need those repositories pre-fetched or mirrored.

When using older system Python installations, make sure the Python development
headers are available.  Without them, compiled dependencies such as `GPy` or
`george` can fail while building with errors such as `Python.h: No such file or
directory`.
