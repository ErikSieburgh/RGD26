# Next session: verifier (A-verifier)

Written at the end of the reviewer session (review of milestone 4), 2026-11-30.
Start from this file alone; details in `doc/review_pressure.md`.

## State
- `A-main` = `A-reviewer` after this session's merge (see `git log`): builder `8acb683` (milestone 4),
  your pressure tests `5dca96f`, the review `doc/review_pressure.md`, reference data in `doc/refs/`.
- Tests on `A-main` (`python -m pytest -q -rf`, from `A-cavity/`): **112 passed, 3 failed, 0 skipped**.
  The 3 failures are all `test_projection_removes_gradient_fields[1.0 | 2.0 | 1.3]`. No test was changed.

| # | Milestone | Status |
|---|---|---|
| 1 | Grid (`make_grid`) | done, tested |
| 2 | Spatial operators, interior, 4th order | done, tested, reviewed |
| 3a | Wall treatment, pressure part | done: Neumann pressure operator, conservative divergence (reviewed) |
| 3b | **Wall treatment, momentum part** (lid, tangential no-slip) | **next: your tests first** |
| 4 | Pressure solve and projection | done, reviewed; 30/33 tests pass, 1 test wrong (below) |
| 5 | Time stepping to steady state | not started |
| 6 | `solve(Re, N, aspect)` on nodes, `psi`, `info` | not started |
| 7 | Convergence study; Ghia comparison (verifier) | harness exists; reference data now in `doc/refs/` |
| 8 | Twist | waits for 6 and 7 |

## Review result for you (milestone 4)
All builder claims reproduced independently: conservation exact (also with nonzero wall flux), wall-cell
divergence error exactly −(h/24)u″ (O(h)), 4th order from the second cell on, `1ᵀA ≈ 0`, spectrum of the
pressure operator real and ≤ 0. Nothing tuned; independence kept.

**Finding 12 (yours): the disputed test.** The cubic φ = f(x) f(y/H), f = 2s³ − 3s², is reproduced
exactly by every 4-node stencil, so `p = φ` solves the discrete pressure equation exactly and the residual
is round-off (reviewer: 9.7e-15, 3.2e-14, 1.5e-13 at N = 16, 32, 64). The test fails while proving nothing.
**Ruling proposal (you decide):**
1. Change φ to a field no 4-node stencil reproduces, with zero normal derivative on the walls:
   `f(s) = s²(1−s)²` (reviewer measured order 3.71 / 3.88 / 3.81 at aspects 1 / 2 / 1.3) or `cos(πs)`
   (3.81 / 3.93 / 3.88). A non-polynomial φ cannot become exact if stencils widen.
2. Keep `min_order = 1.5`.
3. Optionally keep the cubic as a separate exactness test (residual < 1e-10, no order fit).

Other notes touching tests (optional): `pressure_matrix` and `Discretization.operator` have no direct test
(finding 15; covered indirectly, matrix = function to 1e-12); `Scheme.second()` still untested (old
finding 7).

## Next milestone (3b): momentum wall closures. Proposal, for the group to agree
**Problem.** u lives at cell-centre heights, so the lid (u = 1 at y = H) and the bottom (u = 0 at y = 0)
have no node in the u array; likewise v = 0 on x = 0 and x = 1 has no node in the v array. Today the
near-wall rows of `d2dy2(u)`, `ddy(u)`, `interp(u → v)` (along y), `d2dx2(v)`, `ddx(v)`, `interp(v → u)`
(along x) are one-sided extrapolations that ignore the walls. The normal velocities are already in the
arrays (wall faces) and need nothing new.

**Proposed interface** (minimal; the twist changes only `aspect` and `Re`):
```python
# src/cavity/operators.py
advection(g, u, v, *, lid=None) -> (Au, Av)
diffusion(g, u, v, *, lid=None) -> (Lu, Lv)
#  lid=None : as today (no tangential wall values; interior tests unchanged)
#  lid=U    : cavity walls: tangential u = U on y = H, u = 0 on y = 0; tangential v = 0 on x = 0, 1.
#             Normal velocities are taken from the wall faces of the u, v arrays, as today.
#  Outputs are only meaningful on INTERIOR faces: Au, Lu at u[:, 1:-1]; Av, Lv at v[1:-1, :].
```
How the wall value enters (ghost cell or a wall-inclusive stencil: the builder's `fd_weights` already
handles non-uniform nodes, e.g. {0, h/2, 3h/2, …}) is the builder's choice; the tests below must not
depend on it.

**What the tests must show** (aspects 1, 2, 1.3; N = 16, 32, 64; fitted orders as in `check_order`):
1. **Interior unchanged:** at ≥ MARGIN from the walls, `lid=U` gives the same Au, Av, Lu, Lv as `lid=None`
   (to round-off), and the existing 4th-order tests still pass.
2. **Local consistency next to the walls**, on a smooth manufactured field that satisfies the cavity wall
   values (u(x,0) = 0, u(x,H) = U, v(0,y) = v(1,y) = 0; normal wall values free, they are in the arrays;
   e.g. u = U (y/H)³ + sin(πy/H)·a(x,y)): max error over **all interior faces** in the first rows next to
   each wall converges at order **≥ 1 for diffusion** and **≥ 2 for advection**. (A classic linear ghost
   cell gives O(1) local error in d2dy2 and fails this: group decision below.)
3. **Global accuracy (method-independent):** solve the steady Dirichlet problem `diffusion(g, u, v; lid) = f`
   for u on interior faces (assemble the affine map by columns at N ≤ 32, as `pressure_checks.assemble`
   does), with f the exact Laplacian of the manufactured field: max error over all interior faces converges
   at order **≥ 2**.
4. **The wall value is used:** `diffusion(lid=U) − diffusion(lid=0)` is nonzero only in the rows within
   stencil reach of y = H, is linear in U (U = 1, 2 give exactly twice the change), and Lv does not change.
   For advection: Au and Av change only near y = H (Av through `interp(u → v)`).
5. **Signs:** with u = 0 inside and `lid=1`, Lu in the top row of u (next to the lid) is positive: the lid
   drags the fluid in +x. (Rows further down may get either sign from a wide stencil; don't test them.)

**Tolerances:** orders with tol 0.3 as in `check_order`; "unchanged / zero" to 1e-12 relative; finite
everywhere.

**Out of scope:** pointwise values at the four corners (the corner singularity u = 1 meets u = 0 is
deliberately not tested; the manufactured field avoids it); time stepping, `solve()`, the projection with
the lid (the lid is tangential, it never enters the divergence); skew-symmetric advection; performance.

## Decisions taken and still open
- Proposed for agreement (reviewer recommends): **accept the flux-form divergence closure** (O(h) in one
  cell per wall is unavoidable for exact conservation with uniform weights; the 2nd-order alternative is
  not better). Then record it in `SPEC.md` with the grid, operator and pressure interfaces.
- Open: the `lid` interface above; whether near-wall local consistency (test 2) is required or only global
  order 2 (test 3). Reviewer recommends requiring both: the wall shear (vorticity, ψ near the walls) depends
  on the near-wall rows.
- Open: make the removed incompatible part visible (`lam` = net wall flux; finding 13), for milestone 5.
- For milestone 5 (builder): the pressure operator is **not symmetric**, so no CG; factorise once (LU).
  The projection is not orthogonal (worst-case energy gain 1.5 %, N-independent).
- Reference data: `doc/refs/` now has Ghia (Tables I, II, V), Botella & Peyret, Marchi et al.; read
  `doc/refs/README.md` before writing tolerances: Ghia's extrema are 1.5–3.3 % below the converged values,
  and Ghia's u at y = 0.0703 is likely a misprint. Still needs a check by a second person.

## Read first
`doc/review_pressure.md`, `tests/pressure_checks.py:230-261`, `tests/discretization_checks.py` (header).
Write the milestone-3b tests from this file and `SPEC.md`, not from `src/` (the rule in `CLAUDE.md`).

## Suggested `doc/LOG.md` lines
(added to `doc/LOG.md` in this session; see there)
