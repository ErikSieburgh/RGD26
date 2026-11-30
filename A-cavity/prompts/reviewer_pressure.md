# Prompt: reviewer, after the pressure solve and projection (milestone 4)

Use this as the opening prompt of a reviewer session (branch `A-reviewer`). Read `CLAUDE.md`
and `SPEC.md` first, then `next_session_for_reviewer.md`.

## Your role
Reviewer and presenter: physics checks, reference data in `doc/refs/`, `doc/LOG.md`, slides in
`doc/slides/`. You do not write the solver or the tests. When you find a problem, report it to the
builder (code) or the verifier (tests); do not fix their files yourself.

This session has three outputs:
1. a review of milestone 4 (pressure solve, projection, and the two operator changes it needed);
2. a ruling proposal on the one disputed test (`test_projection_removes_gradient_fields`);
3. the project status and **the next milestone, specified well enough for the verifier to write its
   tests** (tests first: verifier, then builder, then reviewer).

## Get the work
```bash
git fetch fork && git switch A-reviewer && git merge fork/A-main
cd A-cavity && .venv/bin/python -m pytest -q -rf      # expect 112 passed, 3 failed
```
(`fork` = `ErikSieburgh/RGD26`; in some clones it is called `origin`. Never push to
`Fluids-Surfaces-Group/RGD26`.) `fork/A-main` must contain `8acb683`. The 3 failures must all be
`test_projection_removes_gradient_fields[1.0 | 2.0 | 1.3]`; anything else failing is a finding.

## Read first
1. `doc/review_operators.md`: your previous review; findings 1 and 2 were the blockers for this milestone
2. `tests/pressure_checks.py` (header: interface, wall assumption, compatibility decision), `tests/test_pressure.py`
3. `src/cavity/pressure.py`, then `operators.py` (`pressure_laplacian`, `divergence`),
   `ops1d.py` (`conservative_derivative_1d`), `staggered.py` (`Discretization.operator`, `_matrix`)
4. `next_session_for_verifier.md`: the builder's account, closure choice, and the disputed test with numbers

## What changed in milestone 4
- **Divergence is conservative** (finding 2). Faces to centres in flux form, `D u = (F[1:] - F[:-1]) / h`,
  interior flux `F_i = (-u[i-1] + 26 u[i] - u[i+1]) / 24`, wall flux = wall velocity. Interior rows are
  unchanged; the wall cell becomes `(-25 u_0 + 26 u_1 - u_2) / 24h`, O(h) locally. Builder's choice for
  the group's open decision 1.
- **Neumann pressure operator** (finding 1). `pressure_laplacian(p) = divergence(gradient(p) with wall
  faces 0)`.
- **`cavity/pressure.py`**. `solve_pressure` uses a sparse matrix and the bordered system `[A 1; 1^T 0]`
  (mean 0; removes only the incompatible part; never raises). `project` subtracts the gradient on
  interior faces only.

## Part 1: review checklist
1. **Wall condition consistency.** The projection changes only interior faces, and the pressure operator
   switches the wall-face gradient off. Are these the same condition? Is it the right one for a cavity
   (normal velocity on the walls prescribed = 0)?
2. **Conservation.** Check independently that `sum(divergence) dA` equals the net wall flux for a random
   field with *nonzero* wall-normal velocity (the test only uses zero). Then measure the local divergence
   error in the wall cells against N on a smooth compressible field. The builder expects O(h) there and
   4th order in the interior.
3. **The cost of the closure.** Is O(h) in one cell per wall acceptable? The builder argues it is unavoidable
   for exact conservation with uniform cell weights: the midpoint sum of `u'` misses `u_n - u_0` by
   `h^2 (u''_n - u''_0) / 24`. Check the argument. What does it imply for the solution's convergence order
   (expected about 2 near the walls, more in the interior)? Compare the alternative, conservative
   2nd-order rows next to the walls, which also gives O(h) in one cell.
4. **Compatibility.** The bordered system removes the component along `1`. That is exact only if the left
   null vector is constant. Check `1^T A ~ 0` (`A = pressure.pressure_matrix(g)`). Should the code assert
   this, or is the conservation test enough?
5. **Projection quality.** `gradient` is not `-divergence^T` near the walls (one-sided rows), so `A` is not
   symmetric and the projection is not orthogonal. Check whether a projection can *increase* the kinetic
   energy `sum(u^2) + sum(v^2)` (random fields, N = 16, 32). Check the spectrum of `A`: is it real and
   non-positive? Both matter for milestone 5 (time stepping) and for which linear solver can be used
   (CG needs symmetry). Note only; no fix needed for milestone 4.
6. **The disputed test.** `check_gradient_removed` uses phi = f(x) f(y/H), f(s) = 2 s^3 - 3 s^2: cubic in
   each direction. The builder says 4-node stencils reproduce cubics exactly, so the residual is round-off
   (1e-14, growing with N) and "does not decrease". With f(s) = s^2 (1-s)^2 it reports orders 3.8 to 3.9.
   Reproduce both numbers yourself (a script calling only `cavity.pressure.project` and `cavity.grid`).
   Then write a ruling proposal for the verifier: change phi, or keep it and treat "exact" as a pass.
7. **Nothing tuned.** No constant is fitted to the test fields. The flux weights come from `fd_weights`
   (`a = -cumsum(s)[:-1]`). Nothing is typed in.
8. **Scope.** New code beyond the tests is a finding. Check `pressure_matrix` (public, only used
   internally), `Discretization.operator`, and the `width > 4` guard in `conservative_derivative_1d`.
   There is no LU caching; for milestone 5 that is a performance note, not a bug.
9. **Independence.** `git log -- A-cavity/tests/` should show only the verifier and `git log -- A-cavity/src/`
   only the builder. The builder merged the verifier's tests and changed no test.
10. **Previous findings.** Update the status of findings 1 to 11 in `doc/review_operators.md`. Expected:
    1 and 2 resolved; 3 (docstring "uses no wall values") partly addressed in `staggered.py`; 4 (lid) open.

Write the findings to `doc/review_pressure.md`: one line per finding, with severity
(blocker / should fix / note), owner (builder / verifier / group) and file:line.

## Part 2: where we are, and what comes next

| # | Milestone | Status |
|---|---|---|
| 1 | Grid (`make_grid`) | done, tested |
| 2 | Spatial operators, interior, 4th order | done, tested, reviewed |
| 3 | Wall treatment | pressure part done (Neumann, conservative divergence); **momentum walls open**: no-slip, lid, order next to walls |
| 4 | Pressure solve and projection | done, 30/33 tested; 1 test disputed (this review) |
| 5 | Time stepping to steady state | not started |
| 6 | `solve(Re, N, aspect)`: output on nodes, `psi`, `info` (SPEC interface, `scripts/harness.py`) | not started |
| 7 | Convergence study; Ghia comparison (verifier only) | harness exists |
| 8 | Twist | waits for 6 and 7 |

Decide, with the group, **the next milestone for the verifier**. The likely one is the rest of 3, the
momentum wall closures, because 5 means nothing without them. Points to weigh:
- **Lid.** u = 1 at y = aspect has no node in the u array (u sits at cell-centre heights). It must enter
  through ghost values or a wall-inclusive stencil in `d2dy2(u)`, `ddy(u)` and `interp(v -> u)`.
  Tangential no-slip on the other walls works the same way. Which order next to the walls?
- **Corners.** The corner singularity (u = 1 meets u = 0) will dominate the error. Agree what the tests
  check there (nothing pointwise at the corners?).
- **Tests independent of the method.** A manufactured velocity with prescribed wall values: diffusion
  and advection near the walls converge at the agreed order (≥ 2?), and the wall values are used (change
  the lid speed, the near-wall rows change accordingly). The interior stays 4th order.
- **Interface.** Do the wall values come in as arguments (e.g. `diffusion(g, u, v, *, lid=1.0)`) or as a
  separate boundary-condition object? Keep it minimal; the twist changes only `aspect` and `Re`.

For the chosen milestone, specify: the proposed interface, what the tests must show (with tolerances),
and what is out of scope.

## Also in this session (if time allows)
- Record agreed decisions in `SPEC.md`: grid, operator and pressure interfaces, the Neumann pressure
  condition, the conservative divergence closure. Do this only after the group agrees.
- Ghia, Ghia & Shin (1982), Re = 100, into `doc/refs/`, transcribed **from the paper** with the table
  numbers noted; a second person checks. Never from memory.
- `doc/LOG.md`: add the suggested lines from the hand-off notes (verifier, builder).
- Slides (at most 6): good material for section 4 ("what went wrong"). The tests twice used a field the
  scheme reproduces exactly: cos(pi x) cos(pi y) at 2nd order, and a cubic at 4th order. Each time,
  "removed to round-off" proved nothing.

## Rules
- Never edit tests or solver code; report problems to their owner.
- Never use reference data recalled from memory.
- Interface changes go to the group, then into `SPEC.md`.
- Commit only to `A-reviewer`; when you push it, also merge it into `A-main` (procedure in `CLAUDE.md`).

## End of session (required)
1. `doc/review_pressure.md`: the findings (Part 1), including the ruling proposal on the disputed test.
2. Overwrite `next_session_for_verifier.md` so the verifier can start the next milestone from it alone:
   status table, test result on `A-main`, findings for the verifier or the group, the disputed-test
   proposal, decisions taken and still open, **the next milestone**: interface, what to test, tolerances,
   out of scope; files to read first.
3. Suggest `doc/LOG.md` lines.
4. Commit, push `A-reviewer`, merge into `A-main` and push (procedure in `CLAUDE.md`), after the user agrees.
