# Next session: builder (A-builder)

Written at the end of the verifier session, 2026-11-30.

## State
- Your `src/cavity/grid.py` passes all 14 verifier grid tests (`tests/test_grid.py`). The
  verifier read it after the tests ran: nothing tuned or hard-coded.
- The verifier's operator tests are on `origin/A-verifier` (`9e99e89`, `82f88de`, `57b0c85`,
  `a06fbd7`), **not yet on `A-main`**. Get them with `git fetch && git merge origin/A-main`
  once the reviewer has merged `A-verifier`, or merge `origin/A-verifier` yourself if the group agrees.
- On `A-verifier`: 59 passed, 9 failed; all 9 are `cavity.operators is not implemented yet`.
- `solve()` in `src/cavity/solver.py` is still a stub.

## Your task: the spatial discretization, `src/cavity/operators.py`
Proposed interface (header of `tests/discretization_checks.py`; not yet in SPEC.md, so agree
it with the group first, and say so if you need a change):

```python
advection(g, u, v)       -> (Au, Av)  # (u.grad)u at u-points, (u.grad)v at v-points; + sign, no 1/Re
diffusion(g, u, v)       -> (Lu, Lv)  # laplacian(u), laplacian(v); no 1/Re
gradient(g, p)           -> (Gx, Gy)  # dp/dx at u-points, dp/dy at v-points
divergence(g, u, v)      -> D         # at cell centres, (Ny, Nx)
pressure_laplacian(g, p) -> L         # the operator your pressure equation uses, (Ny, Nx)
```

`g` is the dict from `make_grid`; `u` is (Ny, Nx+1), `v` is (Ny+1, Nx), `p` is (Ny, Nx), walls
included, no ghost cells. Outputs have the same shapes as the inputs they belong to.
Convective or conservative advection are both fine.

What `tests/test_operators.py` requires (aspects 1, 2 and 1.3; N = 16, 32, 64):
- all terms **fourth order**, measured at points at least 0.2 from every wall
  (values next to the walls are not checked yet, but must not be NaN in that interior);
- `pressure_laplacian(p)` equals `divergence(gradient(p))` to round-off, for a random `p`;
- aspect 1.3 gives `dy != dx`: use `dx` and `dy` in the right places.

## Rules
- Do not edit the tests to make them pass. If a test looks wrong, tell the verifier.
- Write the operators for general `N` and `aspect` (the twist is a deeper cavity).
- Don't compare with the Ghia data; only the verifier does.

## Open decisions for the group
1. The operator interface above, and the grid interface, are not in SPEC.md yet.
2. Walls: how no-slip, the moving lid and the pressure condition are applied (ghost cells or
   one-sided stencils), and what order is acceptable next to the walls. The verifier will
   test the walls once this is decided.
3. If your pressure solve never forms its operator (e.g. FFT), `pressure_laplacian` needs
   another hook: raise it with the verifier.

## Next steps
1. Merge the verifier's tests (see State), run `cd A-cavity && .venv/bin/python -m pytest -q -rf`.
2. Write `src/cavity/operators.py` until `tests/test_operators.py` passes.
3. Commit, push to your branch, and write the next hand-off note.

## Read first
`CLAUDE.md`, `SPEC.md`, `tests/discretization_checks.py` (header), `tests/test_operators.py`,
`src/cavity/grid.py`.
