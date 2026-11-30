# Next session: verifier (A-verifier)

Written at the end of the reviewer session (review of the spatial discretization), 2026-11-30.

## State
- Reviewer worked on branch `A-reviewer-discretization` (worktree), with `A-main` = `a9bfc0d`
  (builder refactor) merged in. Push / merge into `A-main`: see `git log`; the reviewer merges into
  `A-main` once the user agrees.
- Tests: **68 passed, 0 failed, 0 skipped** (`python -m pytest -q -rf` from `A-cavity/`).
- `solve()` in `src/cavity/solver.py` is still a stub. **No wall boundary conditions exist** (checked).

## Builder's code now (refactor `a9bfc0d`; outputs bit-identical to before, checked by the reviewer)
- `stencils.py` (L0) Fornberg weights, `stencil_window`; `ops1d.py` (L1) sparse 1D matrices,
  `along_x`, `along_y`;
- `staggered.py` (L2) `Scheme` (stencil widths = order) and `Discretization`: `interp`, `ddx`, `ddy`,
  `d2dx2`, `d2dy2` between the locations `"p"`, `"u"`, `"v"`; no physics;
- `operators.py` (L3) your interface, the five terms written with `Discretization`; extra
  keyword-only `scheme` argument, for cross-checks only (untested: review finding 7).

## Status
| # | Milestone | Status |
|---|---|---|
| 1 | Grid (`make_grid`) | done, tested |
| 2 | Spatial operators, interior, 4th order | done, tested, reviewed (`doc/review_operators.md`) |
| 3 | Wall treatment (no-slip, lid, pressure BC, near-wall order) | open: not implemented; pressure part assumed below |
| 4 | Pressure Poisson solve and projection | **next: your tests** |
| 5 | Time stepping to steady state | not started |
| 6 | `solve(Re, N, aspect)` per SPEC / `scripts/harness.py` | not started |
| 7 | Convergence study; Ghia comparison (verifier only) | harness exists |
| 8 | Twist (14.45) | waits for 6 and 7 |

## Review findings that concern you (full list: `doc/review_operators.md`)
1. **Blocker:** the current `pressure_laplacian` has a null space beyond constants: p = x, y and xy give
   ~1e-13 (8 near-zero singular values at N = 16; still 4 with `scheme=Scheme.second()`). Cause: the
   gradient on the wall faces is extrapolated from the interior instead of being switched off. Your
   current tests cannot see this (interior only, `MARGIN = 0.2`).
2. **Blocker:** the 4th-order divergence is not conservative next to walls: with zero normal velocity
   on all walls, `sum(divergence) * dx * dy` = 0.25 for a random field (should be 0; the 2nd-order
   one gives 3e-17). So "sum of the right-hand side = 0" is not the compatibility condition.
3. The builder's docstring says near-wall rows use no wall values; that is wrong in the wall-normal
   direction (reported to the builder). Do not rely on it.
4. `Scheme.second()` and the `scheme` keyword are untested. Your call whether to add an order-2 test.

## Assumption for milestone 4 (not yet agreed by the group; the user said walls are not implemented yet)
Standard MAC treatment of the pressure: the **normal velocity on the wall faces is prescribed**
(u on x = 0, 1; v on y = 0, aspect; all zero for the cavity, the lid moves tangentially). The
projection changes only interior faces, so the wall-face gradient never acts: a homogeneous Neumann
condition. The near-wall order of the pressure operator (2nd-order conservative or 4th-order
one-sided) is left open: write the tests so they do not depend on it.

## Next milestone for you: tests for the pressure solve and projection
Proposed interface (new module; group to agree, then into `SPEC.md`):

```python
# src/cavity/pressure.py
def solve_pressure(g, rhs) -> p          # (Ny, Nx) at p-points; solves pressure_laplacian(g, p) = rhs
                                         # with the Neumann wall condition above; mean(p) = 0.
                                         # rhs must be compatible (see test 3).
def project(g, u, v) -> (u, v, p)        # u (Ny, Nx+1), v (Ny+1, Nx); returns u - dp/dx, v - dp/dy
                                         # with p = solve_pressure(g, divergence(g, u, v));
                                         # wall-face normal velocities are returned unchanged.
```
`pressure_laplacian(g, p)` keeps its name but becomes the Neumann operator; your existing interior
test (`poisson_mismatch`) still applies unchanged.

What the tests must show (aspects 1.0, 2.0, 1.3; N = 16, 32; random fields with a fixed seed):
1. **Null space = constants only:** `pressure_laplacian(g, 1) ~ 0` (< 1e-10 relative), but p = x, p = y
   and p = xy are **not** in the null space (relative residual > 1e-3). This catches finding 1.
2. **Solve:** for p_ex random with mean 0, `rhs = pressure_laplacian(g, p_ex)`; then
   `solve_pressure(g, rhs)` returns p_ex to < 1e-8 relative, and mean(p) = 0 to < 1e-12.
3. **Compatibility:** the solver works for any `rhs` in the range of the operator (test 2); for an
   incompatible rhs it must either raise or document what it removes. Decide which, and say so in the test.
4. **Projection:** random u, v with zero normal velocity on all wall faces (and, separately, with the lid
   row set to u = 1, which is tangential, so it must not matter): after `project`, `max |divergence|`
   < 1e-10 relative to before, **at every cell, walls included** (not only the interior).
5. **Wall faces untouched:** the projected u on x = 0, 1 and v on y = 0, aspect equal the input exactly.
6. **Idempotent:** projecting twice changes u, v by < 1e-10 relative.
7. **Gradient fields vanish:** for u, v = gradient of a pressure that has zero normal derivative on the
   walls (e.g. cos(pi x) cos(pi y / aspect)), the projected velocity is small and goes to 0 with N.

Out of scope: momentum wall closures (lid, no-slip in diffusion/advection), time stepping, choice of
linear-solver method (direct sparse is fine at these N), performance.

## Builder assumptions still open (keep)
1. Advection is the convective form; the other component is interpolated at 4th order (x then y).
   Reviewer: fine at Re = 100, revisit at the twist Re.
2. Harness (`scripts/harness.py`, `ASSUMPTION`): `solve()` output on nodes with walls, `Nx = N + 1`,
   `Ny = round(N * aspect) + 1`; `u = dpsi/dy`, `v = -dpsi/dx` (psi < 0 in the primary vortex);
   `info` keys `iterations`, `residual`, `runtime`.
3. Grid and operator interfaces are still not in `SPEC.md`.

## Read first
`doc/review_operators.md`, `SPEC.md`, `tests/discretization_checks.py` (header). As before, write the
tests before reading any new builder code.

## Suggested `doc/LOG.md` lines
| 2026-11-30 | reviewer | (no error) builder refactored the operators and claimed bit-identical outputs | reviewer compared old (`e2c239b`) and new (`a9bfc0d`) on random fields: max difference 0.0 | review kept, line numbers updated |
| 2026-11-30 | builder | Claude's operator docstring said near-wall rows "use no wall values" | reviewer printed the stencil columns: row 1 of `D2_ff` uses wall face 0 | reported to builder |
| 2026-11-30 | builder/verifier | (gap, not an AI error) `pressure_laplacian` passed its interior test but has null vectors x, y, xy | reviewer computed its singular values | next milestone tests the null space and the divergence at the walls |
| 2026-11-30 | verifier/builder | (no error) operator order tests, written before the code, passed first time; the same code at 2nd order measured 2.0 | builder cross-check | evidence the tests detect the order |
