# Review: grid and spatial operators (milestones 1 and 2)

Reviewer session, 2026-11-30, on `A-main` = `e2c239b`. Checklist: `prompts/reviewer_operators.md`.
Tests: **68 passed, 0 failed, 0 skipped** (`python -m pytest -q -rf`, Python 3.11.3, numpy 1.26.3, scipy 1.12.0).

Independent checks (reviewer scripts, not committed; they only call `StaggeredOperators` on random
and polynomial fields, N = 16 and 32, aspects 1.0 and 1.3):

| Check | Result |
|---|---|
| `pressure_laplacian(p)` for p = 1, x, y, xy | all ~1e-13: **x, y and xy are in the null space**, not only constants |
| Numerical null space of `pressure_laplacian` (N = 16, aspect 1) | **8** singular values < 1e-8 of the largest (a Neumann Laplacian has 1) |
| `gradient(x)` on the wall faces | 1.0, extrapolated from interior centres (no wall condition) |
| Discrete Gauss: `sum(divergence) dA` with zero normal velocity on all walls | 0.25 (random field); a conservative divergence gives 0 |
| `1^T pressure_laplacian` (left null vector = compatibility condition) | not ~0 (2.9e3): the usual "sum of right-hand side = 0" is not the compatibility condition |
| Eigenvalues of `pressure_laplacian` | 5 to 6 with small positive real part (~0.01) |
| `D2_ff` along x with wall faces removed (Dirichlet) | all eigenvalues negative (OK) |

## Findings

Severity: **blocker** (must be settled before the next milestone), **should fix**, **note**.

| # | Severity | Owner | Where | Finding |
|---|---|---|---|---|
| 1 | blocker | group | `staggered.py:99-113` | `pressure_laplacian` = `divergence(gradient(p))` with the wall-face gradient *extrapolated* from the interior. Its null space contains p = x, y, xy (8 vectors at N = 16), not only constants. A projection with this operator cannot remove a uniform pressure gradient, and a Poisson solve is non-unique beyond the mean. Correct in the interior (the tests pass); wrong as the operator of the pressure equation. Fixed by the wall decision: on wall faces the normal velocity is prescribed, so the wall-face gradient must not act (Neumann). |
| 2 | blocker | group | `staggered.py:104-107`, `stencils.py:45-57` | The 4th-order divergence is not conservative near the walls: with zero normal velocity on every wall, `sum(D) dA` is 0.25, not 0. So the compatibility condition of the Poisson problem is not "sum of right-hand side = 0", and mass is not conserved discretely. Decide the near-wall closure with this in mind (e.g. conservative 2nd-order rows next to walls, or accept and handle the compatibility explicitly). |
| 3 | should fix | builder | `staggered.py:11-13`, `next_session_for_verifier.md` assumption 3 | Docstring says near-wall rows "use no wall values". Not true for the wall-normal direction: e.g. `D2_ff` along x for u at face 1 uses wall face 0 (u on the left wall), and the interpolations to faces include wall faces. True only for the tangential direction (u along y, v along x), which is exactly where the lid and no-slip must enter. Correct the wording so nobody relies on it. |
| 4 | should fix | group | `staggered.py:93-94` | The lid velocity u = 1 has no node in the u array (u lives at yc). It must enter through ghost values or a wall-inclusive stencil in `D2_cc` along y (and the `v_at_u` / `D_cc` advection terms). This is the main wall decision; with a 5-point one-sided stencil the corner discontinuity (u = 1 meets u = 0) will dominate the error. |
| 5 | note | group | `staggered.py:79-87` | Convective advection form: does not conserve kinetic energy discretely. Acceptable at Re = 100 (diffusion dominates); at a higher twist Re it may need more resolution or the skew-symmetric form. Suggest: decide after the first steady result; keep the interface unchanged (both forms agree for divergence-free fields, as the tests note). |
| 6 | note | group | `staggered.py`, all | Near-wall rows are lower order (one-sided). The full solver will converge at less than 4th order (walls, lid corners). Nobody presents "4th order" for the solution without a convergence study. |
| 7 | note | builder | `staggered.py:38-41`, `operators.py:18-26` | `Scheme.second()` and the per-grid cache are not covered by any test. Small and harmless; `second()` is a useful cross-check (it measured 2.0, showing the order tests are sensitive). Fine to keep if the verifier agrees, or add a one-line test. |
| 8 | note | group | `grid.py:28-33` | `Ny = round(N * aspect)`: if `N * aspect` is not an integer, `dy != dx` (tested at aspect 1.3, operators pass). Agree on this for the twist and put the grid interface in `SPEC.md`. |
| 9 | ok | - | `stencils.py` | Weights are computed (Fornberg), no typed-in coefficients; no reference to Ghia or the manufactured fields in `src/`. Nothing tuned. |
| 10 | ok | - | git log | Independence: `tests/` changed only by the verifier (plus the initial skeleton), `src/` only by the builder. No test edited by the builder. |
| 11 | ok | - | `staggered.py:79-107` | Locations and signs: interpolations go to the right points (v -> u-points via x then y, u -> v-points likewise), derivatives use `dx` along x and `dy` along y (aspect 1.3 passes, so no swap), `+(u.grad)u`, no `1/Re`. |

## Bottom line
In the interior the operators are right and verified to 4th order, independently of the code.
They are **not yet usable as a pressure equation** (findings 1, 2): the wall treatment must be
decided first, and the next milestone's tests (projection leaves zero divergence everywhere, null
space = constants only) would catch both.
