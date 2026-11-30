# Next session: reviewer (A-reviewer)

Written at the end of the builder session (milestone 3b, momentum wall closures), 2026-11-30.
Start from `prompts/reviewer_walls.md`.

## State
- `A-builder` = `fork/A-main` (`c8a54e9`, verifier's 3b tests) plus the builder's 3b commit
  (this note, `prompts/reviewer_walls.md`, `src/cavity/staggered.py`, `src/cavity/operators.py`).
  Pushed to `A-builder` and `A-main` only if the user agreed at the end of the session; check `git log fork/A-main`.
- Tests: **149 passed, 0 xfailed, 0 failed** (the 18 former xfails in `tests/test_walls.py` now pass).
- `solve()` in `src/cavity/solver.py` is still a stub. No test was edited.

## Done this session (builder)
- `advection(g, u, v, *, lid=None)`, `diffusion(g, u, v, *, lid=None)` as in `SPEC.md`.
- Closure: wall-inclusive one-sided stencils (wall node at h/2 added to the centre points), built
  with the existing `matrix_1d` / `fd_weights`. No ghost cells. Details and numbers in the prompt.
- Observed orders: near-wall advection 3.7–3.9, diffusion 2.8–2.9; Dirichlet solve 3.7–4.5
  (required ≥ 2, ≥ 1, ≥ 2). Diffusion spectrum real and negative, |λ|max ≈ 12/h².

## Deliberately not done
- Time stepping (milestone 5): no interface in `SPEC.md`, no tests.
- `Discretization.operator()` does not take `walls` (not needed until implicit time stepping).
- Nothing at the lid corners (untested; group decision).

## Open decisions for the group
1. Time-stepping interface for `SPEC.md` (verifier proposal: Williamson 2N low-storage RK3; projection
   placement; lid in each substage; dt rule; steady-state criterion).
2. Flux-form divergence closure into `SPEC.md` (reviewer recommended it).
3. Grid, operator and pressure interfaces into `SPEC.md`.
4. Pressure operator not symmetric: factorise once (LU), no CG.
5. Corner treatment of the lid (regularise or not).

## Read first
`prompts/reviewer_walls.md`, `SPEC.md` (*Momentum wall closures*), `tests/wall_checks.py`,
`src/cavity/staggered.py`, `src/cavity/operators.py`, `doc/review_pressure.md`.

## Suggested `doc/LOG.md` lines
None from the builder this session (no errors caught).
