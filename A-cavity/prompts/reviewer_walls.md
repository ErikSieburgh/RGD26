# Prompt: reviewer, after the momentum wall closures (milestone 3b)

Use this as the opening prompt of a reviewer session (branch `A-reviewer`). Read `CLAUDE.md`
and `SPEC.md` first, then `next_session_for_reviewer.md`.

## Your role
Reviewer and presenter: physics checks, reference data in `doc/refs/`, `doc/LOG.md`, slides in
`doc/slides/`. You do not write the solver or the tests. When you find a problem, report it to the
builder (code) or the verifier (tests); do not fix their files yourself.

This session has two outputs:
1. a review of milestone 3b (the `lid=` keyword of `advection` and `diffusion`);
2. the project status and **the next milestone (time stepping, 5), specified well enough for the
   verifier to write its tests**, including the time-stepping interface for `SPEC.md`.

## Get the work
```bash
git fetch fork && git switch A-reviewer && git merge fork/A-main
cd A-cavity && .venv/bin/python -m pytest -q -rxf      # expect 149 passed, 0 xfailed, 0 failed
```
(`fork` = `ErikSieburgh/RGD26`; in some clones it is called `origin`. Never push to
`Fluids-Surfaces-Group/RGD26`.) Anything failing or xfailing is a finding.

## Read first
1. `SPEC.md`, section *Momentum wall closures*
2. `tests/wall_checks.py` (header: manufactured field, the five checks), `tests/test_walls.py`
3. `src/cavity/staggered.py` (module docstring, `Discretization.apply`, `_matrix`, `_pad`),
   then `src/cavity/operators.py` (`_walls`, `advection`, `diffusion`)
4. `doc/review_pressure.md`: your previous review (open findings)

## What the builder did
- **Wall-inclusive stencil, no ghost cells.** Along an axis where a field sits at the cell centres
  (u along y, v along x), the two walls are added to the 1D node set: `"w"` = (wall, centres, wall),
  so the first gap is h/2. The field is padded with the wall values and the usual
  `matrix_1d` / `stencil_window` / `fd_weights` stencils are built on those nodes. Same widths as
  for centres (5 nodes for d/dx and d²/dx², 4 for interpolation). Interior rows use the same nodes,
  so they are unchanged.
- **Which terms.** Every operation on u gets `walls = {"y": (0, lid)}`, every one on v
  `walls = {"x": (0, 0)}`: `d2dy2(u)`, `ddy(u)`, `d2dx2(v)`, `ddx(v)`, `interp(v -> u)` along x,
  `interp(u -> v)` along y. Walls are ignored along an axis with no operation. Normal wall values come
  from the arrays (unchanged). `lid=None` gives the old result exactly.
- Pressure, divergence, gradient: unchanged.

## Builder's numbers (finest of N = 16, 32, 64; Dirichlet N = 8, 16, 32)
| aspect | adv_u | adv_v | lap_u | lap_v | dirichlet_u | dirichlet_v |
|---|---|---|---|---|---|---|
| 1.0 | 3.91 | 3.70 | 2.86 | 2.90 | 4.25 | 4.29 |
| 2.0 | 3.83 | 3.70 | 2.86 | 2.82 | 4.47 | 3.73 |
| 1.3 | 3.86 | 3.70 | 2.86 | 2.90 | 4.32 | 4.21 |
Required: ≥ 2, ≥ 2, ≥ 1, ≥ 1, ≥ 2, ≥ 2 (tol 0.3).

Spectrum of the wall-closed diffusion on interior faces (lid = 0, N = 16, 32; aspect 1, 1.3): real,
max Re λ < 0, min Re λ ≈ −12/h² (dense eigenvalues of the assembled map).

## Review checklist
1. **Correct wall values.** u = lid on y = H, 0 on y = 0; v = 0 on x = 0, 1. Sign and side of the lid.
   Reproduce test 5 by hand: top-row weight on the lid node is +3.35/h² (nodes H−3.5h … H−0.5h, H).
2. **Order.** Reproduce the table above with your own script (`cavity.grid`, `cavity.operators` only).
   Local order near the wall: 5 nodes, 2nd derivative, so O(h³) truncation; first derivative O(h⁴).
   Is that consistent with the observed 2.9 and 3.7–3.9?
3. **Tests weaker than the code.** Thresholds are ≥ 1 / ≥ 2; the code gives ~3 / ~4. Should the
   verifier tighten them (so a later regression to 2nd order is caught)? Proposal for the verifier only.
4. **Non-monotone stencil.** The second row of u has weight −0.305/h² on the lid node (the top row
   +3.35/h²). Physically harmless? Any effect on positivity or on the first time steps after the lid
   starts?
5. **Stability for milestone 5.** Spectrum real and negative (builder's check). Repeat it, and also
   for the advection operator linearised about a smooth field (is it close to imaginary, as needed
   for RK3?). Note the diffusive limit: |λ|max ≈ 12/h², slightly above the interior 4th-order value.
6. **Corners.** u = lid meets u = 0 at (0, H) and (1, H). The y-stencil of u at face i = 1 sees the
   lid; the x-stencil sees the side-wall u = 0. Nothing is tested at the corners. Is anything needed
   (e.g. regularised lid) before the Ghia comparison? Do not decide alone: group decision.
7. **Scope and API.** New keyword `walls` on `Discretization.interp/ddx/ddy/d2dx2/d2dy2/apply`, new
   point set `"w"`, helper `_pad`. `Discretization.operator()` has no `walls` (not needed yet; implicit
   time stepping would need the affine part). Note only.
8. **Nothing tuned.** All weights from `fd_weights`; no typed-in constants.
9. **Independence.** `git log -- A-cavity/tests/` only verifier; `git log -- A-cavity/src/` only builder.
   The builder changed no test.
10. **Previous findings.** Update the status in `doc/review_pressure.md` (lid finding should be resolved).

Write the findings to `doc/review_walls.md`: one line per finding, severity (blocker / should fix /
note), owner (builder / verifier / group), file:line.

## Part 2: next milestone (5, time stepping)
| # | Milestone | Status |
|---|---|---|
| 1 | Grid | done, tested |
| 2 | Spatial operators, interior, 4th order | done, tested, reviewed |
| 3 | Wall treatment: pressure (3a), momentum (3b) | 3a done, reviewed; 3b done, tested, **this review** |
| 4 | Pressure solve and projection | done, tested, reviewed |
| 5 | Time stepping to steady state | not started; **no interface in `SPEC.md` yet** |
| 6 | `solve(Re, N, aspect)` (SPEC interface, `scripts/harness.py`) | stub |
| 7 | Convergence study; Ghia comparison (verifier only) | harness and refs exist |
| 8 | Twist | waits for 6 and 7 |

Specify for the verifier, with the group: function name and signature (e.g. one step
`step(g, u, v, dt, Re, *, lid)`), which low-storage RK3 (verifier proposal: Williamson 2N,
A = (0, −5/9, −153/128), B = (1/3, 15/16, 8/15)), projection after each substage or once, how the lid
enters each substage, the dt rule (CFL and diffusive limit), and the steady-state criterion. Then what
the tests must show (temporal order on a manufactured unsteady problem, divergence after each step,
steady state reached), tolerances, and out of scope.

## Rules
- Never edit tests or solver code; report problems to their owner.
- Never use reference data recalled from memory.
- Interface changes go to the group, then into `SPEC.md`.
- Commit only to `A-reviewer`; when you push it, also merge it into `A-main` (procedure in `CLAUDE.md`).

## End of session (required)
1. `doc/review_walls.md`: the findings.
2. Overwrite `next_session_for_verifier.md` so the verifier can start milestone 5 from it alone.
3. Suggest `doc/LOG.md` lines.
4. Commit, push `A-reviewer`, merge into `A-main` and push (procedure in `CLAUDE.md`), after the user agrees.
