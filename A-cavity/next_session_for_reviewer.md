# Next session: reviewer (A-reviewer)

Written at the end of the builder session (spatial discretization), 2026-11-30.
Start from `prompts/reviewer_operators.md`.

## State
- `A-builder` (local): `bd7a035` merge of `fork/A-verifier` (operator tests), `439acc5` operators,
  plus the commit that adds this file. **Not pushed yet**; once pushed it is merged into `A-main`.
- `fork/A-main` = `f28fb54` (grid only) until then. `fork/A-reviewer` = `65a8d72`: it has not merged
  `A-main` yet.
- Tests on `A-builder`: **68 passed, 0 failed, 0 skipped**.
- `solve()` in `src/cavity/solver.py` is still a stub.

## Done since your last note
- Verifier: order tests for advection, diffusion, gradient, divergence (4th order, interior,
  aspects 1, 2, 1.3) and the pressure-equation consistency test (`tests/test_operators.py`).
- Builder: `src/cavity/operators.py` and three lower levels (`staggered.py`, `ops1d.py`,
  `stencils.py`). Observed orders 3.89 to 3.99; `Scheme.second()` gives ~2.0 in the same tests.
- `prompts/`: session briefs (`builder_operators.md`, `reviewer_operators.md`).

## Open decisions for the group
1. Grid interface (`make_grid`, `tests/grid_checks.py`) and operator interface
   (`tests/discretization_checks.py` header) into `SPEC.md`.
2. Builder assumption: convective advection form.
3. Walls (nothing implemented yet): how no-slip, the lid and the pressure condition enter, and
   which order is acceptable next to the walls.
4. Harness assumptions in `scripts/harness.py` (`ASSUMPTION`): `solve()` output on nodes with walls,
   `Nx = N + 1`, `Ny = round(N * aspect) + 1`; `u = dpsi/dy`, `v = -dpsi/dx` (`psi < 0` in the
   primary vortex); `info` keys `iterations`, `residual`, `runtime`.

## Next steps
1. Once the builder has pushed: merge `fork/A-main` into `A-reviewer`, run the tests.
2. Review the operators with the checklist in `prompts/reviewer_operators.md`.
3. Get decisions 1 to 4 agreed; record them in `SPEC.md`.
4. Ghia Re = 100 into `doc/refs/`, transcribed from the paper, table numbers noted, double-checked.
5. `doc/LOG.md` and `doc/slides/`.

## Read first
`prompts/reviewer_operators.md`, `SPEC.md`, `next_session_for_verifier.md` (builder assumptions),
`src/cavity/operators.py`.

## Suggested `doc/LOG.md` lines
| 2026-11-30 | builder | Claude gave `.venv/bin/python -m pytest -q` without saying it must run from `A-cavity/` | command failed from repo root: "No such file or directory" | ran it from `A-cavity/`; SPEC already says to run everything from there |
| 2026-11-30 | builder | Claude listed `65a8d72` as unpushed in a hand-off, though it was already on the fork | `git status` said "ahead 5" where Claude expected 6 | fixed the list before pushing |
| 2026-11-30 | verifier/builder | (no error) operator order tests, written before the code, passed first time | same code at 2nd order measured 2.0 | evidence the tests detect the order |
