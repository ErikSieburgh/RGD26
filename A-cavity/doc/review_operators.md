# Review: grid and spatial operators (milestones 1 and 2)

Reviewer session, 2026-11-30. Checklist: `prompts/reviewer_operators.md`.
- First pass on `A-main` = `e2c239b`.
- **Redone on `A-main` = `a9bfc0d`** (builder refactor: physics terms in `operators.py`, discrete
  calculus `Discretization` in `staggered.py`). Line numbers below refer to `a9bfc0d`.

Tests: **68 passed, 0 failed, 0 skipped** (`python -m pytest -q -rf`, Python 3.11.3, numpy 1.26.3, scipy 1.12.0).

## The refactor
- Outputs of all five operators before (`e2c239b`) and after (`a9bfc0d`): max difference **0.0** on
  random u, v, p (N = 16 / aspect 1, N = 32 / aspect 1.3, N = 16 / aspect 2). The builder's claim
  "bit-identical" is confirmed independently.
- Read again: every term maps to the same points as before (e.g. `interp(v, "v", "u")` is x centres
  to faces, then y faces to centres). No test changed. Behaviour, and so every finding of the first
  pass, is unchanged.
- New: a keyword-only `scheme` argument on the public functions (cross-checks only) and a general
  `Discretization.apply(f, src, dst, mx, my)` (finding 7).

## Independent checks
Reviewer scripts (not committed), calling only the public functions in `cavity.operators`:

| Check | Result |
|---|---|
| `pressure_laplacian(p)` for p = 1, x, y, xy (N = 16, 32; aspects 1, 1.3) | all ~1e-13: **x, y and xy are in the null space**, not only constants |
| Numerical null space of `pressure_laplacian`, N = 16, aspect 1 | **8** singular values < 1e-8 of the largest (a Neumann Laplacian has 1) |
| Same with `scheme=Scheme.second()` | **4**: so the cause is the wall-face gradient, not the order |
| `gradient(x)` on the wall faces | 1.0, extrapolated from interior centres (no wall condition) |
| `sum(divergence) dA`, zero normal velocity on all walls, random field | 0.25 (N 16), 0.28 (aspect 1.3), -0.08 (N 32); a conservative divergence gives 0 |
| Same with `scheme=Scheme.second()` | -3e-17: the 2nd-order divergence is conservative; the 4th-order near-wall rows are not |
| `1^T pressure_laplacian` (compatibility condition) | not ~0 (2.9e3) |
| Eigenvalues of `pressure_laplacian` | 5 to 6 with small positive real part (~0.01) |
| `d2dx2` on u, wall faces removed (Dirichlet) | all eigenvalues negative (OK) |

## Findings

Severity: **blocker** (must be settled before the next milestone), **should fix**, **note**.

| # | Severity | Owner | Where (`a9bfc0d`) | Finding |
|---|---|---|---|---|
| 1 | blocker | group | `operators.py:58-74` | `pressure_laplacian` = `divergence(gradient(p))` with the wall-face gradient *extrapolated* from the interior. Its null space contains p = x, y, xy (8 vectors at N = 16; 4 even at 2nd order), not only constants. A projection with it cannot remove a uniform pressure gradient, and the Poisson solve is non-unique beyond the mean. Correct in the interior (the tests pass); wrong as the operator of the pressure equation. Fixed by the wall decision: the normal velocity on wall faces is prescribed, so the wall-face gradient must not act (Neumann). |
| 2 | blocker | group | `operators.py:64-67`, `stencils.py:45-57` | The 4th-order divergence is not conservative next to the walls: with zero normal velocity on every wall, `sum(D) dA` = 0.25, not 0 (the 2nd-order one gives 3e-17). So mass is not conserved discretely, and the Poisson compatibility condition is not "sum of right-hand side = 0". Decide the near-wall closure with this in mind (e.g. conservative 2nd-order rows next to walls, or handle the compatibility explicitly). |
| 3 | should fix | builder | `staggered.py:16-19` (also `next_session_for_verifier.md`, builder assumption 3) | Docstring still says near-wall rows "use no wall values". Not true across the wall: `d2dx2` of u at face 1 uses wall face 0, and interpolation to faces uses wall faces. True only along the wall (u along y, v along x), which is exactly where the lid and no-slip must enter. Not changed by the refactor. |
| 4 | should fix | group | `operators.py:48-53` | The lid velocity u = 1 has no node in the u array (u lives at yc). It must enter through ghost values or a wall-inclusive stencil in `d2dy2` on u (and in `ddy(u)` and `interp(v, "v", "u")` for advection). Main wall decision; the corner discontinuity (u = 1 meets u = 0) will dominate the error. |
| 5 | note | group | `operators.py:38-45` | Convective advection form: does not conserve kinetic energy discretely. Fine at Re = 100; at a higher twist Re it may need more resolution or the skew-symmetric form. Decide after the first steady result; the interface does not change. |
| 6 | note | group | all | Near-wall rows are lower order (one-sided). The full solver will converge at less than 4th order (walls, lid corners). Nobody presents "4th order" for the solution without a convergence study. |
| 7 | note | builder / verifier | `operators.py:24-33`, `staggered.py:46-60, 93-103` | Untested code: `Scheme.second()`, the `scheme` keyword, the cache, and the general `Discretization.apply` paths that no operator uses (e.g. `ddx(u, "u", "v")`). Small and useful for cross-checks (2nd order measured 2.0; it also located findings 1 and 2 here). Verifier: add a test for `scheme=Scheme.second()` (order 2) if you want it covered; otherwise keep it as a documented cross-check tool. |
| 8 | note | group | `grid.py:28-33` | `Ny = round(N * aspect)`: if `N * aspect` is not an integer, `dy != dx` (tested at aspect 1.3, operators pass). Agree on it for the twist and put the grid interface in `SPEC.md`. |
| 9 | ok | - | `stencils.py`, `staggered.py:51-60` | Weights are computed (Fornberg) from stencil widths; no typed-in coefficients; no reference to Ghia or the manufactured fields in `src/`. Nothing tuned. |
| 10 | ok | - | git log | Independence: `tests/` changed only by the verifier (plus the initial skeleton), `src/` only by the builder; the refactor touched no test. |
| 11 | ok | - | `operators.py:38-67`, `staggered.py:30, 93-103` | Locations and signs: `POINTS` maps p, u, v to the right centre/face sets; interpolation happens only where point sets differ; `dx` along x, `dy` along y (aspect 1.3 passes, so no swap); `+(u.grad)u`, no `1/Re`. |

## Bottom line
In the interior the operators are right and verified to 4th order, independently of the code; the
refactor changed no output. They are **not yet usable as a pressure equation** (findings 1, 2): the
wall treatment must be decided first. The next milestone's tests (projection leaves zero divergence
in every cell, null space = constants only) would catch both.

## Status update (milestone 4 review, 2026-11-30)
Findings 1, 2, 3 resolved; 4 and 8 open; 5, 6, 7 open notes. Details: `doc/review_pressure.md`.
