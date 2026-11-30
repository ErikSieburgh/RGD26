# Review: momentum wall closures (milestone 3b)

Reviewer session, 2026-11-30. Checklist: `prompts/reviewer_walls.md`. Reviewed on `A-main` = `6c91caa`
(builder `6c91caa`, verifier tests `149d43f`, `9f51614`, `c8a54e9`, SPEC `520c40f`). Line numbers refer to `6c91caa`.

Tests: **149 passed, 0 xfailed, 0 failed** (`python -m pytest -q -rxf`, Python 3.11.3, numpy 1.26.3,
scipy 1.12.0, sympy 1.14.0). As expected.

## Independent checks
Reviewer scripts (not committed), calling only `cavity.grid` and `cavity.operators`. The manufactured field
is **not** the verifier's: `psi = U H (s − sin(πs)/π)/2 + 0.3 H sin²(πx)(1+x) sin²(πs)(1+s/2)`, `s = y/H`
(trig, non-polynomial, exact cavity wall values, `u_yy ≠ 0` at y = 0 and H), derivatives by sympy.

| # | Check | Result |
|---|---|---|
| A | Max error over **all** interior faces, N = 16, 32, 64, 128 (orders between successive N) | adv_u 3.94–4.00, adv_v 3.96–4.00; lap_u 3.34 → 3.21; lap_v 3.47 → 3.29 (aspect 1), 3.14 → 2.76 → 2.87 (aspects 2, 1.3). Builder's table reproduced (theirs: 3.7–3.9 and 2.8–2.9) |
| B | Dirichlet problem `diffusion(lid=1) = f` for the interior faces, N = 8, 16, 32 | u: 4.21–5.16; v: 3.75–4.44 (aspects 1, 2, 1.3). Builder: 3.73–4.47 |
| C | Weights on the lid node, `u = v = 0`, lid = 1: `Lu·h²` in the top rows | **+3.3524** (top row), **−0.3048** (second row), 0 below; N = 16 and 32. An independent Vandermonde solve on the nodes (−3.5, −2.5, −1.5, −0.5, 0)h gives the same: (0.0476, −0.4, 2.3333, −5.3333, **3.3524**) at −0.5h and (…, **−0.3048**) at −1.5h. `Lv`, `Au`, `Av` exactly 0 |
| D | `lid=None` vs the code before 3b (`61560d2`), random fields, (N, aspect) = (16, 1), (24, 1.3), (16, 2) | max difference **0** (bit-identical) |
| E | Spectrum of the wall-closed diffusion on interior faces (lid = 0), N = 16, 32, aspects 1, 1.3 | real (max \|Im\| = 0), all negative. Largest −19.739 = −2π² (aspect 1) and −15.710 = −π²(1 + 1/1.3²) (aspect 1.3): the lowest continuous Dirichlet eigenvalue. Most negative · h² = −11.8 to −11.9 (interior 4th-order symbol: −2·16/3 = −10.7) |
| F | Linearised advection `−J` about the smooth field (lid = 1), N = 16…40, aspect 1 | inviscid: max Re λ = 3.98, 4.59, 5.29, 6.01 for N = 16, 24, 32, 40 (**grows ≈ 0.09 N**); max \|λ\|·h ≈ 3–4. Physical bound for this field (max eigenvalue of −sym∇U): 6.74. With `Scheme.second()`: 13.5 → 33.8 (≈ 0.85 N, real eigenvalue, at the right wall) |
| G | Same with viscosity, `−J + L/Re` | max Re λ: Re 100: 1.07, 1.09, 1.09; Re 400: 1.80, 1.82, 1.83; Re 1000: 1.99, 2.11, 2.15; Re 3200: 3.45, 3.39, 3.17 (N = 24, 32, 40). **N-independent (physical)** up to Re 1000 |
| H | Typed-in numbers in `src/` changes | none; weights from `matrix_1d` / `fd_weights`; wall values only 0, `lid` (`operators.py:48`) |
| I | `git log` since the last review | `tests/`: verifier only. `src/`: builder only. `6c91caa` touches no test |
| J | Williamson 2N RK3 for milestone 5, A = (0, −5/9, −153/128), B = (1/3, 15/16, 8/15) (sympy, exact) | stability function 1 + z + z²/2 + z³/6; stage times (0, 1/3, 3/4); order 3.01–3.04 on y′ = −y² + cos t; stability limits: imaginary axis \|z\| ≤ 1.732 (√3), real axis z ≥ −2.513 |

## Answers to the checklist
1. **Wall values: correct.** `_walls` (`operators.py:42-48`) gives u = (0, lid) along y and v = (0, 0)
   along x; `_pad` (`staggered.py:171-177`) puts `lo` at index 0 (y = 0 / x = 0) and `hi` at the end
   (y = H / x = 1). Sign and side confirmed by check C (+3.35/h² in the **top** row, positive) and by the
   verifier's sign test. The interpolations pick up the right walls too: `interp(v → u)` along x with v = 0
   on the side walls, `interp(u → v)` along y with u = lid on top.
2. **Order: consistent.** A 5-node second derivative on unequal spacing (first gap h/2) has O(h³) local
   truncation; observed 2.8–3.3, tending to 3 (check A). A 5-node first derivative: O(h⁴); observed 4.0.
   The Dirichlet problem is ≈ 4th order (check B): an O(h³) truncation in one row next to the wall costs
   no order globally (the usual gain of the boundary rows in an elliptic problem), so the interior
   4th order dominates.
3. **Tests weaker than the code:** yes, by 1–2 orders. Finding 19.
4. **Non-monotone stencil:** the −0.305/h² is the price of a 5-node one-sided stencil; it is harmless for
   the steady state (the operator is negative definite, check E). Effect at an impulsive start: finding 20.
5. **Stability:** diffusion real and negative (E). Linearised advection: no grid-scale instability once
   viscosity is present (G); without viscosity, max Re λ grows slowly with N (F). Finding 21.
   Diffusive limit |λ|max·h² ≈ 11.9, 11 % above the interior value; use 12/h² in the dt rule.
6. **Corners:** finding 22 (group).
7. **Scope and API:** findings 23, 24 (notes).
8. **Nothing tuned:** check H.
9. **Independence: kept** (check I).
10. **Previous findings:** table below.

## Findings
Severity: **blocker** / **should fix** / **note**. Owner: builder / verifier / group.

| # | Severity | Owner | Where (`6c91caa`) | Finding |
|---|---|---|---|---|
| 19 | should fix | verifier | `tests/wall_checks.py` (`NEAR_WALL_MIN`, `DIRICHLET_MIN`) | Thresholds (≥ 1 diffusion, ≥ 2 advection and Dirichlet) are 2 orders below what the code gives; a regression to a 2nd-order closure would pass. Proposal (verifier decides): diffusion ≥ 2.5, advection ≥ 3.5, Dirichlet ≥ 3.5, tol 0.3 unchanged. Margins from the lowest measured values (2.75, 3.70, 3.73) ≥ 0.25. |
| 20 | note | group | `staggered.py:111-132` (weights in check C) | The second row of u has −0.305/h² on the lid node. After an impulsive lid start the first explicit step pushes the second row **backwards** by about 0.3·ν dt/h² (≈ −0.06 at the diffusive dt limit; estimate, not run). A start-up transient only; no effect on the steady state. Do not use "u ≥ 0 under the lid" or monotone checks in the first steps. |
| 21 | note | group | `operators.py:51-64` | Convective form with one-sided wall rows: the inviscid linearised operator has max Re λ growing ≈ 0.09 N (4.0 → 6.0 for N = 16 → 40); with viscosity it is N-independent up to Re = 1000 (check G). Fine for the base case and a moderate twist. For a twist at Re ≳ 3000 on fine grids, watch for slow grid-scale growth; the remedy would be the skew-symmetric form (previous finding 5). `Scheme.second()` is much worse (≈ 0.85 N): use it for cross-checks only, never for time stepping. |
| 22 | note | group | — | Corners (0, H), (1, H): u jumps from 0 to the lid. Nothing is done there and nothing should be done for the Ghia case: `SPEC.md` defines the lid as u = 1 on the whole top wall, and regularising it changes the problem being compared. Recommendation: no regularisation; measure convergence of the centreline profiles (away from the corners), and expect reduced order in global norms. Optional extra verification: one run with a regularised lid (e.g. u = 16x²(1−x)²) to show the full order on a smooth problem. Group decision. |
| 23 | note | builder | `staggered.py:134-147` | `Discretization.operator()` has no `walls`; implicit diffusion would need the affine (lid) part. Not needed for an explicit RK3. |
| 24 | note | builder | `staggered.py:118-122` | `walls` is silently ignored along an axis without an operation (intended, documented), and an unknown axis key (e.g. `"z"`) raises a cryptic `substring not found`. Cosmetic. |

## Status of the previous findings
| # | Status | Note |
|---|---|---|
| 4 | **resolved** | lid and tangential no-slip (this milestone) |
| 5 | open (note) | advection form; strengthened by finding 21 |
| 6 | open (note) | ~2nd order globally near walls and corners; finding 22 adds the corner |
| 7 | open (note) | `Scheme.second()` untested; finding 21: unsuitable for time stepping |
| 8 | **open** | grid interface (`Ny = round(N·aspect)`) still not in `SPEC.md` |
| 12 | **resolved** | verifier `1d8919e`: quartic φ = s²(1−s)²; the 3 tests pass |
| 13 | open (note) | silent removal of the incompatible part; becomes relevant in milestone 5 (wall values change every stage) |
| 14 | open → milestone 5 | no CG; factorise the pressure matrix once per grid (`splu`) |
| 15 | open (note) | `pressure_matrix`, `Discretization.operator` without a direct test |
| 16 | ok | |
| 17 | **resolved** | module docstring `staggered.py:16-20` now says the flux form is used for every face-to-centre derivative |
| 18 | **open** | flux-form divergence closure not yet in `SPEC.md` |

## Bottom line
Milestone 3b is correct. The lid and no-slip values enter on the right walls with the right sign, the
closure is 4th order for advection, ≈ 3rd locally and ≈ 4th globally for diffusion, the interior and the
`lid=None` path are bit-identical to before, and every number of the builder was reproduced with an
independent field. Nothing blocks milestone 5. One test change is proposed to the verifier (finding 19);
the group decides on the corners (22) and keeps an eye on high-Re advection (21).

## Part 2: milestone 5, time stepping (proposal for the group, then `SPEC.md`)

### Interface
```python
# src/cavity/timestep.py
rhs(g, u, v, Re, *, lid=1.0) -> (Fu, Fv)
#   -advection(g, u, v, lid=lid) + diffusion(g, u, v, lid=lid) / Re on INTERIOR faces;
#   wall faces of Fu (u[:, [0, -1]]) and Fv (v[[0, -1], :]) are 0.
step(g, u, v, dt, Re, *, lid=1.0) -> (u, v)
#   one step of Williamson's 2N low-storage RK3:
#     A = (0, -5/9, -153/128), B = (1/3, 15/16, 8/15)
#     for k: q = A[k] q + dt * rhs(u);  u = u + B[k] q;  u = project(u)
#   projection (cavity.pressure.project) after EVERY substage; wall faces never change
#   (normal velocity 0); the lid enters every substage through rhs only.
stable_dt(g, u, v, Re, *, sigma=0.8) -> float
#   dt = sigma / ( a_c / sqrt(3) + a_d / 2.51 ),
#   a_c = 1.4 * (max|u| / dx + max|v| / dy),   a_d = 12 / (Re * min(dx, dy)**2)
```
`solve(Re, N, aspect)` (milestone 6) then: start from rest, lid = 1 impulsively, `step` with `stable_dt`
until steady.

Why these choices:
- **Projection after each substage** makes the scheme exactly RK3 applied to `du/dt = P F(u)`: `P` is
  linear, idempotent (`|P² − P|` = 1e-15, previous review) and leaves divergence-free fields unchanged, so
  `P(u + B q) = u + B P q`. Hence 3rd order for the velocity, and the **steady state satisfies
  `P F(u) = 0` independently of dt** (testable).
- **dt rule** from the measured spectra: 4th-order central first derivative, max |symbol·h| = 1.372 → 1.4;
  diffusion |λ|max·h² ≈ 11.9 → 12 (check E); RK3 limits √3 and 2.51 (check J). The sum form is
  conservative. Example: Re = 100, N = 64, max|u| = 1, max|v| ≈ 0.3 gives dt ≈ 0.003 (diffusion-limited),
  i.e. ~10⁴ steps to t = 30.
- **Steady-state criterion:** `res = max |u^{n+1} − u^n| / dt` over interior faces of u and v (lid speed 1);
  stop when `res < tol`, default `tol = 1e-8`; `info` reports `iterations`, `residual` (= res), `runtime`.
- **Performance:** factorise the pressure matrix once per grid (`scipy.sparse.linalg.splu`), not
  `spsolve` per projection (finding 14): 3 projections per step, thousands of steps.

### What the tests must show (verifier)
| # | Test | Pass criterion |
|---|---|---|
| T1 | Coefficients | `step` on a linear test problem reproduces R(z) = 1 + z + z²/2 + z³/6 (e.g. compare one step with the exact 3-stage Taylor polynomial applied to `P F` on a small grid), or: temporal order below |
| T2 | Temporal order, **self-convergence** at fixed grid (N = 16, Re = 100, aspect 1 and 1.3): smooth divergence-free initial field with the cavity wall values, lid = 1, T = 0.1; dt, dt/2, dt/4 against dt/32 | order ≥ 2.7 (expect 3). No manufactured forcing needed: the spatial error cancels at fixed N |
| T3 | Divergence after every step | `max |divergence|` ≤ 1e-10 · max|u| over 20 steps |
| T4 | Wall faces | normal wall faces stay exactly 0 after every step |
| T5 | Steady state reached | N = 16, Re = 100, from rest: `res < 1e-8` within a bounded number of steps; no NaN |
| T6 | Steady state independent of dt | the same case with σ = 0.8 and σ = 0.4: steady u, v agree to ≤ 1e-6 (follows from the projected-RK3 property; a fractional-step scheme with an O(dt) pressure error would fail it) |
| T7 | Stability at the dt rule | Re = 100 and Re = 1000, N = 16 and 32, 200 steps at `stable_dt(sigma=0.8)`: bounded, kinetic energy finite; with σ = 3 it is allowed to blow up (shows the rule is not vacuous; informative, not required) |
| T8 | Energy decay without lid | lid = 0, random smooth divergence-free start: E(T) < E(0) (not required monotone per step: projection not orthogonal, previous finding 14) |
| T9 | Physics sanity (not Ghia) | steady Re = 100, N = 16: u > 0 just below the lid at x = 0.5, u < 0 somewhere on the vertical centreline below mid-depth (recirculation), vortex clockwise |

Tolerances: orders with tol 0.3 as elsewhere; "zero" = 1e-10 relative.

**Out of scope for milestone 5:** the pressure value itself (from the stage projections it is not the
physical pressure; not needed for Ghia), `psi`, the comparison with Ghia (verifier, milestone 7), implicit
or adaptive time stepping, corner regularisation (finding 22).
