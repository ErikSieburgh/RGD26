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
  - `staggered.py` (L2): `Scheme` (stencil widths = order), `Discretization` (interpolation and
    derivatives between the locations p, u, v; no physics);
  - `operators.py` (L3): your proposed interface; the terms written with `Discretization`.
    Extra keyword-only `scheme` argument, for cross-checks only.
  - Refactored once (terms moved from `staggered.py` to `operators.py`); outputs bit-identical
    before and after on random fields.
- `prompts/builder_operators.md`: the brief this session followed (reusable).
- Not done, on purpose: wall boundary conditions, Poisson solve, time stepping, `solve()`.

## Assumptions to check (not in SPEC.md)
1. Advection is the **convective** form `u du/dx + v du/dy`; the other velocity component is
   interpolated with 4th-order stencils (x then y).
2. `pressure_laplacian(p)` = `divergence(gradient(p))` exactly, everywhere, as your interface
   says. No pressure boundary condition is applied.
3. **No boundary conditions are implemented.** Rows next to the walls use one-sided stencils of the
   same width (lower order), only so the output is finite; they use no wall values (lid, no-slip).

## Open decisions for the group
1. Operator and grid interfaces into SPEC.md.
2. Walls: how no-slip, the lid and the pressure condition enter (ghost values or wall nodes in
   the stencils), and which order is acceptable next to the walls. In the code this belongs in
   `stencil_window` / `Discretization`, not in the public interface.

## Next steps
1. `git fetch && git merge origin/A-main`, run `pytest -q -rf`; then read `src/cavity/` (start with
   `operators.py`, then `staggered.py`). Check nothing is tuned to your manufactured fields.
2. Once the walls are decided: wall-closure order tests.

## Read first
`prompts/builder_operators.md`, `src/cavity/operators.py`, `src/cavity/staggered.py`.

## Suggested `doc/LOG.md` lines
- Operators: the verifier's order tests, written before the code, passed first time (orders 3.9 to 4.0);
  the same code at 2nd order gave ~2, so the tests are sensitive to the order.
