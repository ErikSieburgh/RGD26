# Next session: verifier (A-verifier)

Written at the end of the reviewer session (review of milestone 3b), 2026-11-30.
Start from this file alone; details in `doc/review_walls.md`.

## State
- `A-main` = `A-reviewer` after this session's merge (see `git log`): builder `6c91caa` (milestone 3b,
  `lid=` in `advection` / `diffusion`), your 3b tests, the review `doc/review_walls.md`.
- Tests on `A-main` (`python -m pytest -q -rxf`, from `A-cavity/`): **149 passed, 0 xfailed, 0 failed**.
  No test was changed by anyone but you.
- `solve()` in `src/cavity/solver.py` is still a stub.

| # | Milestone | Status |
|---|---|---|
| 1 | Grid | done, tested |
| 2 | Spatial operators, interior, 4th order | done, tested, reviewed |
| 3 | Wall treatment: pressure (3a), momentum (3b) | done, tested, reviewed |
| 4 | Pressure solve and projection | done, tested, reviewed |
| 5 | **Time stepping to steady state** | **next: your tests first** (interface proposed below, group to agree) |
| 6 | `solve(Re, N, aspect)` | stub |
| 7 | Convergence study; Ghia comparison (you) | harness and `doc/refs/` exist |
| 8 | Twist | waits for 6 and 7 |

## Review result for you (milestone 3b)
All builder claims reproduced with an **independent** manufactured field (trig, not yours): advection
order 4.0, diffusion ≈ 3 locally, Dirichlet ≈ 4; lid weights +3.3524 / −0.3048 (/h²) confirmed by an
independent Vandermonde solve; `lid=None` bit-identical to before; diffusion spectrum real, negative.

**Finding 19 (yours, should fix): thresholds too weak.** `NEAR_WALL_MIN` (≥ 1 diffusion, ≥ 2 advection) and
`DIRICHLET_MIN` (≥ 2) are 2 orders below the code; a regression to a 2nd-order closure would pass.
Proposal (you decide): diffusion ≥ 2.5, advection ≥ 3.5, Dirichlet ≥ 3.5, tol 0.3. Lowest measured
values (builder and reviewer): 2.75, 3.70, 3.73.

## Milestone 5: time stepping. Proposal, for the group to agree, then `SPEC.md`
```python
# src/cavity/timestep.py
rhs(g, u, v, Re, *, lid=1.0) -> (Fu, Fv)
#   -advection(lid) + diffusion(lid)/Re on interior faces; wall faces of Fu, Fv are 0
step(g, u, v, dt, Re, *, lid=1.0) -> (u, v)
#   Williamson 2N low-storage RK3, A = (0, -5/9, -153/128), B = (1/3, 15/16, 8/15):
#   for k: q = A[k] q + dt*rhs(u); u = u + B[k] q; u = project(u)   (projection after EVERY substage)
#   wall faces never change; lid enters every substage through rhs only
stable_dt(g, u, v, Re, *, sigma=0.8) -> float
#   dt = sigma / (a_c/sqrt(3) + a_d/2.51),
#   a_c = 1.4 (max|u|/dx + max|v|/dy),  a_d = 12 / (Re min(dx,dy)^2)
```
Steady state: `res = max|u^{n+1} − u^n| / dt` over interior faces < `tol` (default 1e-8); `info` reports
iterations, residual, runtime. The reviewer checked the coefficients exactly (sympy): stability function
1 + z + z²/2 + z³/6, stage times (0, 1/3, 3/4), measured order 3.0, limits √3 (imaginary) and 2.51 (real).
Projection after each substage = RK3 on `du/dt = P F(u)` exactly (P linear, idempotent), so velocity is
3rd order and the steady state does not depend on dt.

**Tests to write** (full table with reasons in `doc/review_walls.md`, Part 2):
- T2 temporal order by **self-convergence** at fixed N = 16 (Re 100, aspects 1, 1.3; T = 0.1; dt, dt/2, dt/4
  vs dt/32): order ≥ 2.7. No forcing interface needed.
- T3 divergence ≤ 1e-10·max|u| after every step; T4 normal wall faces stay exactly 0.
- T5 steady state reached (N = 16, Re = 100, from rest), no NaN; T6 steady u, v at σ = 0.8 and 0.4 agree
  to ≤ 1e-6.
- T7 stable for 200 steps at `stable_dt(0.8)`, Re 100 and 1000, N 16 and 32.
- T8 lid = 0: E(T) < E(0) (not per step: the projection is not orthogonal).
- T9 physics sanity, not Ghia: u > 0 below the lid at x = 0.5; recirculation (u < 0) lower on the centreline.
- Test the harness first on a fake `step` (e.g. exact RK3 on a linear ODE system), as before.
Out of scope: the pressure value, `psi`, Ghia (milestone 7), implicit stepping, corner regularisation.

## Open decisions for the group
1. The milestone-5 interface above, into `SPEC.md`.
2. Corners (finding 22): reviewer recommends **no** lid regularisation for the Ghia case (SPEC defines
   u = 1 on the whole lid); optional regularised run as a separate order check.
3. Flux-form divergence closure and the grid/operator/pressure interfaces into `SPEC.md` (findings 8, 18).
4. High-Re twist: the inviscid linearised advection grows slowly with N (finding 21); with viscosity it is
   N-independent up to Re = 1000. Keep an eye on it if the twist has Re ≳ 3000.

## Read first
`doc/review_walls.md` (Part 2), `SPEC.md`, `src/cavity/pressure.py` docstring (interface of `project`
only). Write the milestone-5 tests from this file and `SPEC.md`, not from `src/`.

## Suggested `doc/LOG.md` lines
(added to `doc/LOG.md` in this session; see there)
