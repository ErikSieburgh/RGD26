# Next session: reviewer (A-reviewer)

Written at the end of the builder session (milestone 4, pressure solve and projection), 2026-11-30.
Start from `prompts/reviewer_pressure.md`.

## State
- `fork/A-main` = `fork/A-builder` = `8acb683`, plus the commit that adds this note and the prompt.
  It contains your review (`57a8013`), the verifier's pressure tests (`5dca96f`) and the builder's
  milestone 4 (`8acb683`).
- Tests on `A-main`: **112 passed, 3 failed, 0 skipped**. The 3 are all
  `test_projection_removes_gradient_fields`, disputed (see the prompt, checklist item 6).
- `solve()` in `src/cavity/solver.py` is still a stub.

## Done since your last review
- Verifier: `tests/pressure_checks.py`, `tests/test_pressure.py` (33 tests), self-tested on a 2nd-order MAC
  fixture `tests/mac2.py`.
- Builder: conservative divergence (flux form), Neumann `pressure_laplacian`, `cavity/pressure.py`
  (`solve_pressure`, `project`, `pressure_matrix`), `Discretization.operator`. Your findings 1 and 2 are
  addressed by this; please confirm.

## Open decisions for the group
1. Divergence near-wall closure: the builder chose the flux form (exact conservation, O(h) locally in the
   wall cells). Confirm or change.
2. Disputed test: the cubic phi is exact for 4th-order stencils. The verifier decides; you propose.
3. Momentum wall closures (no-slip, lid, order next to walls): the likely next milestone.
4. Grid, operator and pressure interfaces into `SPEC.md`. Harness assumptions in `scripts/harness.py`.

## Read first
`prompts/reviewer_pressure.md`, `doc/review_operators.md`, `next_session_for_verifier.md`,
`src/cavity/pressure.py`.

## Suggested `doc/LOG.md` lines
| 2026-11-30 | builder | Verifier test used a cubic phi for "gradient field removed at order >= 1.5"; 4th-order stencils reproduce cubics exactly, so the residual is round-off and the test fails | builder prototype before implementing: residual 1e-14 rising with N | reported to verifier; quartic phi gives order ~3.8 |
