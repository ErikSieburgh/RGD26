# Next session: verifier (A-verifier)

Written at the end of the builder session (milestone 4, pressure solve and projection), 2026-11-30.

## State
- Branch `A-builder`: fast-forwarded to `fork/A-main` (`5dca96f`, your pressure tests), then the builder's
  changes on top. Commit/push status: see `git log`; not committed at the time of writing.
- Tests (`cd A-cavity && .venv/bin/python -m pytest -q -rf`): **112 passed, 3 failed, 0 skipped**.
  - `test_pressure.py`: 30/33. The 3 failures are all `test_projection_removes_gradient_fields`
    (aspects 1, 2, 1.3): "residual does not decrease with N". **We think this test is wrong for a
    4th-order scheme** (see below). No test edited.
  - Everything that passed before still passes (grid, operators at 4th order, harness, mms, your
    pressure-check self-tests).

## The failing test: the cubic phi is exact at 4th order
`gradient_field_residual` uses phi = f(x) f(y/H), f(s) = 2 s^3 - 3 s^2. That is cubic in each direction.
4-node stencils (gradient, divergence) are exact for cubics. So u = grad phi is exactly `gradient(phi_c)`
on every interior face, and the projection removes it to round-off. Residuals at N = 16, 32, 64 are
8.7e-15, 3.4e-14 and 1.0e-13: round-off that grows with N. This is the same trap as cos(pi x) cos(pi y)
at 2nd order (your LOG line).
Builder check with a quartic f(s) = s^2 (1 - s)^2 (zero derivative at 0 and 1, not exact for 4 nodes),
N = 16, 32, 64, 128, residual max|u_out| / max|u_in|:

| aspect | residuals | fitted order |
|---|---|---|
| 1   | 1.55e-4, 1.26e-5, 9.06e-7, 6.04e-8 | 3.78 |
| 2   | 1.07e-4, 7.38e-6, 4.88e-7, 3.13e-8 | 3.91 |
| 1.3 | 1.44e-4, 1.07e-5, 7.27e-7, 4.75e-8 | 3.86 |

Your call: change phi (quartic or non-polynomial) and keep `min_order = 1.5`, or decide otherwise.
Note: with the quartic the order is ~3.8 even though the wall cells of the divergence are O(h) locally.

## Done this session (src/cavity/)
1. **Conservative divergence** (your test 3; the group's open decision 1, builder's choice): faces to
   centres first derivative in flux form, `D u = (F[1:] - F[:-1]) / h`. Interior flux
   `F_i = (-u[i-1] + 26 u[i] - u[i+1]) / 24` (gives exactly the old 4th-order rows). Wall flux = wall
   velocity (`F_0 = u_0`, `F_n = u_n`). Only the two wall cells per direction change, to
   `(-25 u_0 + 26 u_1 - u_2) / 24h`. That row is O(h) locally, the price of `sum(D) dA` = net wall flux
   exactly. Interior orders unchanged (grad/div 3.95 to 3.99). `ops1d.conservative_derivative_1d`, used by
   `staggered.Discretization` for `ddx/ddy` from faces to centres (only the divergence uses that).
2. **Neumann pressure operator**: `pressure_laplacian(p) = divergence(gradient(p) with wall faces 0)`.
3. **`cavity/pressure.py`**: `solve_pressure(g, rhs)` builds the sparse matrix (`pressure_matrix`, from
   the new `Discretization.operator`) and solves the bordered system `[A 1; 1^T 0]`. The left null vector is
   constant because D is conservative, so only the incompatible part is removed and nothing raises.
   `project(g, u, v)` subtracts `gradient(p)` on interior faces only.
- Builder sanity (not committed): `pressure_matrix @ p` equals `pressure_laplacian(p)` (1e-12 absolute,
  values O(1e3)); `Scheme.second()` divergence bit-identical to before; all operator outputs finite.
- Not done, on purpose: lid, no-slip in momentum, time stepping, `solve()`, LU caching.

## Open decisions for the group
1. Near-wall closure of the divergence: the flux form above (O(h) local truncation in the wall cells,
   exact conservation). A uniform-weight sum can't be both exactly conservative and better than O(h) in
   a fixed number of wall cells, because the midpoint sum of u' misses u_n - u_0 by h^2 (u''_n - u''_0) / 24.
2. Grid, operator and pressure interfaces are still not in `SPEC.md`.
3. Lid and momentum wall closures (milestone 3).

## Next steps
1. `git fetch && git merge origin/A-main`, run `pytest -q -rf`.
2. Decide on the gradient-removal test (phi).
3. Read `src/cavity/pressure.py`, `ops1d.conservative_derivative_1d`, `operators.pressure_laplacian`.

## Suggested `doc/LOG.md` lines
| 2026-11-30 | builder | Verifier test used a cubic phi for "gradient field removed at order >= 1.5"; 4th-order stencils reproduce cubics exactly, so the residual is round-off and the test fails | builder prototype before implementing: residual 1e-14 rising with N | reported to verifier; quartic phi gives order ~3.8 |
