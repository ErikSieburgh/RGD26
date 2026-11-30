# Prompt: reviewer, after the spatial discretization

Use this as the opening prompt of a reviewer session (branch `A-reviewer`). Read `CLAUDE.md`
and `SPEC.md` first, then `next_session_for_reviewer.md`.

## Your role
Reviewer and presenter: physics checks, reference data in `doc/refs/`, `doc/LOG.md`, slides in
`doc/slides/`. You do not write the solver or the tests. When you find a problem, report it to the
builder (code) or the verifier (tests); do not fix their files yourself.

This session has two outputs:
1. a review of what exists now (grid and spatial operators);
2. a clear status of the project and **the next milestone, specified well enough for the verifier
   to write its tests** (the group works tests first: verifier, then builder, then reviewer).

## Get the work
```bash
git fetch fork && git switch A-reviewer && git merge fork/A-main
cd A-cavity && .venv/bin/python -m pytest -q -rf      # expect 68 passed
```
(`fork` = `ErikSieburgh/RGD26`; in some clones it is called `origin`. Never push to
`Fluids-Surfaces-Group/RGD26`.) `fork/A-main` must contain `7f1f793`.

## Read first
1. `prompts/builder_operators.md`: what the builder set out to do
2. `src/cavity/operators.py` (public interface), then `staggered.py`, `ops1d.py`, `stencils.py`, `grid.py`
3. `tests/discretization_checks.py` (header), `tests/test_operators.py`, `tests/grid_checks.py`
4. `next_session_for_verifier.md`: the builder's assumptions
5. `scripts/harness.py` (header): the verifier's assumptions about `solve()` output

## Part 1: review checklist
1. **Locations.** p at cell centres, u on vertical faces, v on horizontal faces, walls on faces.
   Does every operator take its input from, and return it at, the right points?
2. **Signs and scaling.** Advection is `+(u.grad)u`, diffusion is the plain Laplacian, no `1/Re`.
   `dx` along x, `dy` along y (aspect 1.3 has `dy != dx`).
3. **Advection form.** Convective form. It does not conserve kinetic energy discretely, unlike the
   skew-symmetric or conservative forms. Acceptable at Re = 100? At the twist's (higher?) Re?
4. **Pressure equation.** `pressure_laplacian` is exactly `divergence(gradient(p))`, with no pressure
   boundary condition yet; which one the projection needs is part of the wall decision.
5. **Walls.** No boundary condition is implemented. Rows next to the walls use one-sided stencils
   that use no wall values, only so the output is finite. Expect the full solver to converge at
   less than 4th order (walls; lid corners with discontinuous velocity). Nobody should present
   "4th order" for the solution without a convergence study.
6. **Nothing tuned.** Stencil weights are computed (Fornberg), not typed in. Check that no constant
   is fitted to the manufactured fields (`tests/mms.py`) or to Ghia.
7. **Independence.** Tests changed only by the verifier, code only by the builder (`git log -- tests/`,
   `git log -- src/`).
8. **Scope.** Code implements only what `tests/test_operators.py` covers (plus the grid). Anything
   untested is a finding.

Write the findings to `doc/review_operators.md`: one line per finding, with severity
(blocker / should fix / note), owner (builder / verifier / group) and file:line.

## Part 2: where we are, and what comes next
Milestones (proposal; confirm or change with the group):

| # | Milestone | Status |
|---|---|---|
| 1 | Grid (`make_grid`) | done, tested |
| 2 | Spatial operators, interior, 4th order | done, tested (this review) |
| 3 | Wall treatment: no-slip, lid, pressure condition; order next to walls | **decision needed**, no code, no tests |
| 4 | Pressure Poisson solve and projection (linear solver) | not started |
| 5 | Time stepping to steady state | not started |
| 6 | `solve(Re, N, aspect)`: output on nodes, `psi`, `info` (SPEC interface, `scripts/harness.py`) | not started |
| 7 | Convergence study; Ghia comparison (verifier only) | harness exists |
| 8 | Twist (14.45) | waits for 6 and 7 |

Decide, with the group, **the next milestone for the verifier** and write it down so that the
verifier can start without asking. Points to weigh:
- The linear solver (4) is the most self-contained next piece, but it solves *some* operator: which
  one depends on the pressure part of decision 3 (fixed normal velocity on the wall faces, so the
  wall-face gradient does not act, or something else). Settle that part of 3 first.
- Natural tests for 4, independent of the solver method: the solved `p` satisfies the discrete
  equation to a tolerance for a compatible right-hand side; after a projection the discrete
  divergence is at round-off **everywhere, walls included**; projecting twice changes nothing;
  the null space (constant pressure) is handled (mean fixed, compatibility of the right-hand side).
- The momentum wall closures (rest of 3) are needed before 5 gives a meaningful steady state.

For the chosen milestone, specify: the proposed interface (function names, arguments, shapes,
which BC it assumes), what the tests must show (with tolerances), and what is out of scope.

## Also in this session (if time allows)
- Record agreed decisions in `SPEC.md` (operator and grid interfaces, wall treatment, harness
  assumptions), after the group agrees.
- Ghia, Ghia & Shin (1982), Re = 100: transcribe **from the paper**, never from memory (of a person
  or an AI), into `doc/refs/` in the SPEC format, with table numbers noted; a second person checks.
- `doc/LOG.md`: add the suggested lines from the hand-off notes and any AI mistakes you catch.
- Slides (at most 6, `doc/slides/`): a slide on the operator verification (orders 3.9 to 4.0 for every
  term; the same code at 2nd order measures 2.0) fits presentation section 5.

## Rules
- Never edit tests or solver code; report problems to their owner.
- Never use reference data recalled from memory.
- Interface changes go to the group, then into `SPEC.md`.
- Commit only to `A-reviewer`; when you push it, also merge it into `A-main` (procedure in `CLAUDE.md`).

## End of session (required)
1. `doc/review_operators.md`: the findings (Part 1).
2. Overwrite `next_session_for_verifier.md` so the verifier can start the next milestone from it alone:
   - status table (milestones 1 to 8: done / decided / open), test result on `A-main`;
   - the review findings that concern the verifier or the group;
   - decisions taken in this session, and those still open;
   - **the next milestone for the verifier**: interface, what to test, tolerances, out of scope;
   - files to read first. Keep the builder's still-valid assumptions from the old note.
3. Suggest `doc/LOG.md` lines.
4. Commit, push `A-reviewer`, merge into `A-main` and push (procedure in `CLAUDE.md`), after the user agrees.
