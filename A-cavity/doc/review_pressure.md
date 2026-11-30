# Review: pressure solve and projection (milestone 4)

Reviewer session, 2026-11-30. Checklist: `prompts/reviewer_pressure.md`. Reviewed on `A-main` = `a217ae7`
(builder `8acb683`, verifier tests `5dca96f`). Line numbers refer to that commit.

Tests: **112 passed, 3 failed, 0 skipped** (`python -m pytest -q -rf`, Python 3.11.3, numpy 1.26.3,
scipy 1.12.0). The 3 failures are exactly `test_projection_removes_gradient_fields[1.0 | 2.0 | 1.3]`,
as expected. Nothing else fails.

## Independent checks
Reviewer scripts (not committed), calling only `cavity.grid`, `cavity.operators`, `cavity.pressure`.

| # | Check | Result |
|---|---|---|
| 0 | `pressure_matrix(g) @ p` vs `pressure_laplacian(g, p)` (the solve uses the matrix, the tests the function) | 7e-13 to 4e-12 absolute, entries O(1e3): same operator |
| 1 | Projection of a field with **nonzero, net-zero** wall-normal velocity (in left, out right) | max div after 3e-13 (N 16) / 3e-12 (N 32, aspect 1.3); wall faces unchanged |
| 1b | Same with **net inflow** (incompatible) | divergence after = uniform, equal to net flux / area (−0.6376); no warning |
| 2a | `sum(D) dA` vs net wall flux, random field, **nonzero** wall-normal velocity | difference ≤ 7e-16 (N 16/32, aspects 1, 1.3, 2): exactly conservative |
| 2b | Local divergence error, smooth compressible field, N = 16…128 | wall cells order **1.00–1.02**; second ring 3.96–3.99; interior 3.86–3.98 (aspects 1, 1.3) |
| 3 | Wall-cell error vs the prediction −(h/24) u″(wall) | ratio 1.000 at N = 32, 64, 128 |
| 4 | `max |1ᵀA|` | 2.5e-13 to 4e-12, with `max |A|` = 1e3 to 2e4: left null vector is constant |
| 5 | Symmetry, spectrum of `A` (N 16, 32; aspects 1, 1.3) | `|A−Aᵀ|/|A|` = 3.5e-2 (not symmetric); eigenvalues **real**, all ≤ 0 (one 0, largest nonzero −9.87 = −π² at aspect 1) |
| 5b | Kinetic energy after projection | random fields: always decreases (ratio 0.36–0.57, 200 samples each). Worst case (largest singular value of the projection on interior faces): **1.0075** at N = 8, 16, 24, 32, i.e. energy can grow by up to 1.5 % for an adversarial field. Bounded, does not grow with N. Idempotent (`|P²−P|` 1e-15) |
| 6 | Disputed test, residual max\|u_out\|/max\|u_in\| at N = 16, 32, 64 | cubic: 9.7e-15, 3.2e-14, 1.5e-13 (round-off, grows with N); quartic s²(1−s)²: order 3.71 / 3.88 / 3.81 (aspects 1 / 2 / 1.3); cos(πs): 3.81 / 3.93 / 3.88. Builder's numbers reproduced |
| 7 | Typed-in numbers in `src/` | none beyond 0, 1, ½ and the stencil widths (`staggered.py:50,55`); flux weights from `fd_weights` (`ops1d.py:58-59`). No reference values or test fields in `src/` |
| 9 | `git log` since the last review | `tests/`: verifier only (`5dca96f`, …). `src/`: builder only (`8acb683`, …). The builder commit touches no test |

## Answers to the checklist

1. **Wall condition: consistent, and right.** `A = D Z G` (`pressure.py:29-36`) and `project` subtracts
   `G p` on interior faces only (`pressure.py:65-66`), i.e. it subtracts `Z G p`. So
   `D(u − Z G p) = D u − A p`, which is 0 up to the incompatible part: the same condition, by
   construction. It is the right one for a cavity: every wall is impermeable, the normal velocity is
   prescribed (0, the lid moves tangentially), so the projection must not change it (homogeneous Neumann
   for p in the discrete sense). Check 1 confirms it also with nonzero (net-zero) wall flux.
2. **Conservation: exact** with nonzero wall flux too (check 2a). Local error: O(h) in the wall cells,
   4th order from the second cell on (check 2b), as the builder said.
3. **The cost of the closure: the argument holds.** The midpoint rule gives
   `u_n − u_0 = h Σ u′(x_{i+½}) + (h²/24)(u″_n − u″_0) + O(h⁴)`. If `Σ D u · h = u_n − u_0` exactly,
   the cell errors must add up to `(h²/24)(u″_n − u″_0)`; with stencils of fixed width that sum lives in
   a fixed number of cells, so some cell has an O(h) error. Measured: the wall-cell error is exactly
   −(h/24) u″ (check 3), which is the whole missing term in one cell. The alternative (2nd-order
   conservative rows next to the walls, `F_1 = u_1`) moves the same O(h) term into the second cell; it
   is not better. The way out would be non-uniform cell weights (summation-by-parts norms), which is more
   than this milestone needs.
   **Consequence:** O(h) local truncation in one cell per wall usually costs about one order globally
   (elliptic problems: O(h) local in a boundary layer of one cell gives O(h²) global). Expect about
   2nd order near the walls and in global norms, not 4th. Together with the corner singularity, nobody
   should present "4th order" for the solution (previous finding 6 stands).
4. **Compatibility: holds** (check 4). An assertion in the code is not needed: `check_compatibility`
   uses the numerical left null vector and `check_conservation` tests the cause. A cheap safeguard would
   be to return or log `lam` (the removed incompatible part): it is the net wall flux, and in a cavity it
   must be round-off. Silent removal of a real net inflow (check 1b) would hide a bug in the wall values
   at milestone 5. Note, not a blocker.
5. **Projection quality.** `A` is not symmetric (3.5 %), but its spectrum is real and non-positive, so
   the pressure equation is well posed and stable. The projection is not orthogonal: it can increase
   the kinetic energy, by at most 1.5 %, for an adversarial field, independently of N (check 5b).
   For milestone 5: (a) energy is not a guaranteed Lyapunov function of the scheme, so watch it, but a
   bound of 1.5 % per projection on grid-scale modes is small; (b) **CG cannot be used** (not symmetric);
   a direct sparse LU (factorised once per grid) is the natural choice, GMRES/BiCGStab the iterative
   option.
6. **Disputed test: see the ruling proposal below.**
7. **Nothing tuned** (check 7).
8. **Scope.** See findings 15–17.
9. **Independence: kept** (check 9).
10. **Previous findings:** status table below.

## Findings

Severity: **blocker** / **should fix** / **note**. Owner: builder / verifier / group.

| # | Severity | Owner | Where (`a217ae7`) | Finding |
|---|---|---|---|---|
| 12 | should fix | verifier | `tests/pressure_checks.py:230-245` | `gradient_field_residual` uses a cubic phi, which 4-node stencils reproduce exactly: the projection removes it by an algebraic identity (`Z G φ = u` exactly), so the residual is round-off growing with N and the test fails while proving nothing. Ruling proposal below. |
| 13 | note | group | `pressure.py:39-55` | `solve_pressure` silently removes any incompatible part. In a cavity that part is the net wall flux, which must be round-off. Consider returning or logging it (e.g. `project` could expose `lam`), so a wrong wall value at milestone 5 shows up instead of becoming a uniform divergence (check 1b). No test change needed now. |
| 14 | note | builder | `pressure.py`, `operators.py:71-80` | Pressure operator not symmetric (3.5 %); spectrum real, ≤ 0; projection not orthogonal, worst-case energy gain 1.5 %, N-independent. For milestone 5: no CG; factorise `M` once per grid (`splu`) instead of `spsolve` every step (also the performance note: no LU caching). |
| 15 | note | builder / verifier | `pressure.py:24-36`, `staggered.py:111-124` | `pressure_matrix` (public) and `Discretization.operator` have no direct test. They are covered indirectly: `check_solve` recovers p through the matrix, and check 0 shows matrix = function to 1e-12. Verifier may add a direct matrix-vs-function test; otherwise make `pressure_matrix` private. |
| 16 | note | builder | `ops1d.py:60-62` | The `width > 4` guard is untested and unreachable with the two schemes in use (widths 2 and 4). It is a correct refusal, not new behaviour; fine to keep. (It is checked after `a` is computed; harmless.) |
| 17 | note | builder | `staggered.py:140-141` | The conservative flux form is used for **every** face-to-centre first derivative, not only in `divergence` (e.g. a future `ddx(u, "u", "v")`). Correct for a derivative, but the O(h) wall rows then appear wherever that path is used. Say so in the docstring, or restrict it to the divergence. |
| 18 | note | group | `ops1d.py:38-69` | Closure decision (open decision 1): **recommend accepting** the flux form. It is exactly conservative, the O(h) cost is unavoidable with uniform weights (answer 3), and the alternative is not better. Record it in `SPEC.md` once agreed. |

### Ruling proposal on `test_projection_removes_gradient_fields` (finding 12)
The cubic does not test the projection's accuracy. With `φ` cubic, `gradient(φ)` equals the exact
`∇φ` on every interior face (4-node stencils, interior and one-sided), so `p = φ` solves the discrete
pressure equation exactly and the projected field is 0 by algebra, regardless of the divergence's
accuracy. "Exact" here only repeats what `check_projection` already tests (`u_out = u − G p`,
divergence-free). This is the second time a test field happened to be exact for the scheme
(`cos πx cos πy` was the first, at 2nd order).

Proposal for the verifier (the verifier decides; no test is changed by anyone else):
1. **Change φ** to a field that no 4-node stencil reproduces and that has zero normal derivative on the
   walls: `f(s) = s²(1−s)²` (quartic, measured order 3.71–3.88) or `f(s) = cos(πs)` (3.81–3.93, not
   exact at 4th order). Prefer the quartic or, better, a non-polynomial one, so the test cannot become
   exact again if the stencils widen.
2. **Keep `min_order = 1.5`** (the test must not depend on the near-wall order). Optionally keep the cubic
   as a separate, clearly named exactness test (residual < 1e-10, no order fit): it is a valid property
   of a 4th-order scheme, just not a convergence test.
3. Do **not** treat "exact" as a pass inside the convergence test: a pass that cannot fail teaches nothing.

## Status of the previous findings (`doc/review_operators.md`)

| # | Status | Note |
|---|---|---|
| 1 | **resolved** | Neumann `pressure_laplacian` (`operators.py:71-80`); null space = constants (test passes) |
| 2 | **resolved** | flux-form divergence, exactly conservative (check 2a); O(h) wall cells (finding 18) |
| 3 | **resolved** | `staggered.py:16-21` no longer claims "uses no wall values"; it says the wall rows are one-sided only to stay finite and that no-slip and the lid are not decided |
| 4 | **open** | lid and tangential no-slip: the next milestone (below) |
| 5 | open (note) | advection form; decide after the first steady result |
| 6 | open (note) | strengthened by answer 3: expect ~2nd order globally |
| 7 | open (note) | `Scheme.second()` still untested (it reproduced the 2nd-order MAC divergence bit-identically, builder) |
| 8 | **open** | grid interface and `Ny = round(N·aspect)` still not in `SPEC.md` |
| 9–11 | ok | unchanged |

## Bottom line
Milestone 4 is correct: the pressure equation is consistent with the projection, the divergence is
exactly conservative, the solve is unique up to a constant, and every claim of the builder was reproduced
independently. One test (finding 12) is wrong and should be changed by the verifier. Nothing blocks the
next milestone. The things to carry into milestones 5–7: no CG, ~2nd order globally near walls, and make a
nonzero net wall flux visible.
