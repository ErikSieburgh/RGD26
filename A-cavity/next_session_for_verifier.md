# Next session: verifier (A-verifier)

Written at the end of the builder session (spatial discretization), 2026-11-30.

## State
- Branch `A-builder`: merged `fork/A-verifier` (`a3b93c5`), then added `cavity.operators`.
  Commit/push status: see `git log`; the builder pushes `A-builder` and merges it into `A-main`.
- Tests (`cd A-cavity && .venv/bin/python -m pytest -q -rf`): **68 passed, 0 failed, 0 skipped**
  (all 9 `test_operators.py` tests pass; nothing that passed before fails). No test edited.
- Observed orders (your `observed_orders` / `pressure_orders`, N = 16, 32, 64): 3.89 to 3.99 for all
  terms at aspects 1, 2, 1.3. `poisson_mismatch` = 0.0 at all three aspects.
- Builder cross-check: the same code with `Scheme.second()` gives 1.97 to 2.00 in your checks, so
  the order tests do tell 2nd from 4th order.

## Done this session
- `src/cavity/` in four levels, each using only the one below:
  - `stencils.py` (L0): Fornberg weights `fd_weights(x0, nodes, m)`, `stencil_window` (centred inside,
    one-sided at the ends);
  - `ops1d.py` (L1): `matrix_1d(src, dst, m, width)` sparse 1D operators, `along_x`, `along_y`;
  - `staggered.py` (L2): `Scheme` (stencil widths = order), `AxisOperators`, `StaggeredOperators`;
  - `operators.py` (L3): your proposed interface, cached per grid.
- `prompts/builder_operators.md`: the brief this session followed (reusable).
- Not done, on purpose: wall boundary conditions, Poisson solve, time stepping, `solve()`.

## Assumptions to check (not in SPEC.md)
1. Advection is the **convective** form `u du/dx + v du/dy`; the other velocity component is
   interpolated with 4th-order stencils (x then y).
2. `pressure_laplacian(p)` = `divergence(gradient(p))` with the **wall-normal gradient set to zero**
   (velocity on the walls is fixed by the BC, not corrected by pressure). It equals
   `divergence(gradient(p))` exactly away from the walls; it differs in the first cells next to a
   wall. Constants are in its null space (checked: `L @ 1` ~ 1e-13).
3. Rows next to the walls use one-sided stencils of the same width (lower order). They ignore the
   wall values (lid velocity, no-slip) for tangential velocity: placeholder until the walls are decided.
4. `StaggeredOperators.pressure_laplacian_matrix()` (sparse) matches `pressure_laplacian` to 1e-16;
   intended for the Poisson milestone, not tested by you yet.

## Open decisions for the group
1. Operator and grid interfaces into SPEC.md.
2. Walls: how no-slip and the lid enter (ghost values or wall nodes in the stencils), and which
   order is acceptable next to the walls. In the code this changes only `stencil_window` /
   `AxisOperators` and `StaggeredOperators._wall_normal_zeroed`.

## Next steps
1. `git fetch && git merge origin/A-main`, run `pytest -q -rf`; then read `src/cavity/` (start with
   `operators.py`, then `staggered.py`). Check nothing is tuned to your manufactured fields.
2. Once the walls are decided: wall-closure order tests.
3. A test for the pressure-equation matrix (e.g. `pressure_laplacian_matrix() @ p.ravel()` vs
   `pressure_laplacian`) if you want it in the interface.

## Read first
`prompts/builder_operators.md`, `src/cavity/operators.py`, `src/cavity/staggered.py`.

## Suggested `doc/LOG.md` lines
- Operators: the verifier's order tests, written before the code, passed first time (orders 3.9 to 4.0);
  the same code at 2nd order gave ~2, so the tests are sensitive to the order.
