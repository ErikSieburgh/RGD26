# Prompt: builder, spatial discretization (`cavity.operators`)

Use this as the opening prompt of a builder session (branch `A-builder`), or to redo or
continue the milestone. Read `CLAUDE.md` and `SPEC.md` first.

## Goal
Implement the 4th-order spatial discretization of the incompressible Navier-Stokes terms on the
uniform staggered (MAC) grid from `src/cavity/grid.py`, so that the verifier's tests in
`tests/test_operators.py` pass, without editing any test. Write it for general `N` and `aspect`.

## Read first
1. `tests/discretization_checks.py` (header: the agreed interface proposal)
2. `tests/test_operators.py` (what is required)
3. `src/cavity/grid.py` (the grid dict `g`)
4. `next_session_for_builder.md` (hand-off from the verifier)

## Required public interface (`src/cavity/operators.py`)
```python
advection(g, u, v)       -> (Au, Av)  # (u.grad)u at u-points, (u.grad)v at v-points; + sign, no 1/Re
diffusion(g, u, v)       -> (Lu, Lv)  # laplacian(u), laplacian(v); no 1/Re
gradient(g, p)           -> (Gx, Gy)  # dp/dx at u-points, dp/dy at v-points
divergence(g, u, v)      -> D         # at cell centres, (Ny, Nx)
pressure_laplacian(g, p) -> L         # the operator the pressure equation uses, (Ny, Nx)
```
Shapes: `u` (Ny, Nx+1), `v` (Ny+1, Nx), `p` (Ny, Nx); arrays indexed `[j, i]`; walls included;
no ghost cells. Outputs have the shape of the input they belong to.

## Design: four levels, each uses only the level below
```
operators.py   L3  the Navier-Stokes terms (the public API above), written in L2 calculus
staggered.py   L2  Scheme (stencil widths = order) + Discretization (interp/derivatives between p, u, v); no physics
ops1d.py       L1  1D sparse matrix between two point sets; apply along x or y
stencils.py    L0  Fornberg finite-difference weights; stencil window choice; no grid knowledge
grid.py            make_grid (existing)
```
- **L0** `fd_weights(x0, nodes, m)`: weights of the m-th derivative (m = 0: interpolation) at `x0`.
  `stencil_window(x0, nodes, width)`: the `width` consecutive nodes most centred on `x0`, shifted
  inward at the ends. The only place that decides "centred inside, one-sided at the walls".
- **L1** `matrix_1d(src, dst, m, width)` -> CSR matrix (len(dst), len(src)).
  `along_x(M, f)`, `along_y(M, f)` apply it to a 2D field.
- **L2** `Scheme.fourth()`: widths interpolation 4, staggered derivative 4, collocated first
  derivative 5, collocated second derivative 5 (4th order, symmetric, in the interior).
  `Scheme.second()` exists for cross-checks. `Discretization(g, scheme)` is the discrete
  calculus of one grid, no physics: `interp(f, src, dst)`, `ddx`, `ddy`, `d2dx2`, `d2dy2`, with
  `src`, `dst` in `"p"`, `"u"`, `"v"`; one primitive `apply(f, src, dst, mx, my)`; shape checks
  (`ValueError` with the expected shape); 1D matrices built on first use.
- **L3** `operators.py`: the five terms as plain functions of `g`, written so they read like the
  equations, e.g. `Au = u*d.ddx(u,"u","u") + d.interp(v,"v","u")*d.ddy(u,"u","u")`. One cached
  `Discretization` per grid; keyword-only `scheme` for cross-checks. Nothing beyond what
  `tests/test_operators.py` covers.
  - Advection: convective form; the other velocity component is interpolated (4th order).
  - `pressure_laplacian(p) = divergence(gradient(p))`, exactly, everywhere. No pressure
    boundary condition: that is part of the (undecided) wall treatment.

## Not in this milestone
Wall boundary conditions (no-slip, lid), their order near walls, the Poisson solve, time stepping,
`solve()`. Rows next to the walls use one-sided stencils as a placeholder; they must be finite.

## Rules
- Never edit a test to make it pass. If a test looks wrong, tell the user and the verifier.
- Never use or recall the Ghia reference data.
- Do not change `SPEC.md` silently: interface changes go to the group.
- Do not commit or push until the user asks.

## Done when
- `cd A-cavity && .venv/bin/python -m pytest -q -rf` : `tests/test_operators.py` 9/9 pass and
  nothing that passed before fails.
- Builder sanity checks pass (not committed; `tests/` belongs to the verifier): `fd_weights`
  reproduces `[1,-27,27,-1]/24`, `[-1,9,9,-1]/16`, `[-1,16,-30,16,-1]/12`; `Scheme.second()`
  shows order ~2 in the verifier's checks; no NaN anywhere, wall rows included.

## End of session
Write `next_session_for_verifier.md` (state, test result, observed orders, assumptions, open
decisions), suggest `doc/LOG.md` lines, then ask the user about commit and push (push procedure in
`CLAUDE.md`: role branch, then `A-main`).
