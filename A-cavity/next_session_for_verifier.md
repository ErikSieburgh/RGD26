# Next session: verifier (A-verifier)

Written at the end of the verifier session, 2026-11-30.

## State
- Branch `A-verifier`, pushed: `origin/A-verifier` = `d169d47` (merge of `origin/A-main`).
  In this checkout `origin` is `ErikSieburgh/RGD26` (the builder calls it `fork`).
- Verifier commits: `86d388d` grid tests, `9e99e89` advection/diffusion order,
  `82f88de` gradient/divergence/Poisson consistency and dx != dy,
  `57b0c85` builder tests fail (not skip) until implemented; references removed.
- Tests (`cd A-cavity && .venv/bin/python -m pytest -q -rf`): **59 passed, 9 failed, 0 skipped**.
  All 9 failures: `cavity.operators is not implemented yet` (expected).
- `A-main` does NOT yet have `9e99e89`, `82f88de`, `57b0c85`: the reviewer must merge `A-verifier`.

## Done this session
- Grid tests (`tests/grid_checks.py`, `tests/test_grid.py`): 2D, rectangular, uniform, staggered.
  Run on the builder's `src/cavity/grid.py` after merging `A-main`: **14/14 pass**. Code read
  after the tests existed: computed from N and aspect, nothing tuned or hard-coded.
- Spatial discretization tests (`tests/discretization_checks.py`, `tests/test_operators.py`,
  manufactured fields in `tests/mms.py`, checked in `tests/test_mms.py`), interior only
  (points >= 0.2 from the walls), N = 16, 32, 64, aspects 1, 2, 1.3:
  - advection and diffusion of u, v: 4th order;
  - pressure gradient and divergence: 4th order;
  - `pressure_laplacian(p)` == `divergence(gradient(p))` to round-off (random p);
  - aspect 1.3 gives dy != dx: a dx/dy swap is invisible at aspect 1 and 2.
- Not done, on purpose: wall closures (order next to the walls), energy conservation,
  milestone 3 (the group chose to wait). Reference operators were removed at the user's
  request; they are in `82f88de` if the checks need re-validating.

## Open decisions for the group
1. Operator interface (proposal at the top of `tests/discretization_checks.py`), not in SPEC.md:
   `cavity.operators.advection(g, u, v)`, `diffusion(g, u, v)` -> (term_u, term_v), + sign, no 1/Re;
   `gradient(g, p)`, `divergence(g, u, v)`, `pressure_laplacian(g, p)`.
   If the pressure solve never forms its operator (e.g. FFT), the consistency test needs another hook.
2. Grid interface `make_grid` (in `tests/grid_checks.py`) and the dy != dx rule: builder follows it,
   but it is still not in SPEC.md.
3. Walls: how are no-slip, the lid and the pressure condition applied, and what order is
   acceptable next to the walls (one lower is usual)? Blocks the wall-closure tests.
4. Harness assumptions in `scripts/harness.py` (output on nodes, psi sign, info keys).

## Next steps
1. When the builder pushes `cavity.operators`: `git fetch && git merge origin/A-main`, run
   `pytest -q -rf`. Only after the tests have run, read `src/cavity/operators.py`.
2. If an order test fails, check first whether it is the interface (names, signs, 1/Re) or the numerics.
3. After the group decides on the walls: write wall-closure order tests.
4. Milestone 3 when the group is ready.

## Read first
`CLAUDE.md`, `SPEC.md`, `tests/discretization_checks.py` (header), `tests/test_operators.py`,
`next_session_for_reviewer.md`.

## Suggested `doc/LOG.md` lines
- Grid: the verifier's grid tests, written before the builder's code, passed 14/14 on `make_grid`; code reviewed, nothing tuned.
- With dx == dy in every test case a dx/dy swap passed all order tests; caught by adding aspect 1.3.
- A single Taylor-Green mode makes (u.grad)u a pure gradient and can hide a missing term; used two unrelated modes.
- Builder tests were first skipped when the code was missing, so a skip could look like a pass; changed to fail with "not implemented yet".
