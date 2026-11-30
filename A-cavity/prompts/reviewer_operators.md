# Prompt: reviewer, spatial discretization (`cavity.operators`)

Use this as the opening prompt of a reviewer session (branch `A-reviewer`). Read `CLAUDE.md`
and `SPEC.md` first, then `next_session_for_reviewer.md`.

## Your role
Reviewer and presenter: physics checks, reference data in `doc/refs/`, `doc/LOG.md`, slides in
`doc/slides/`. You do not write the solver or the tests. When you find a problem, report it to the
builder (code) or the verifier (tests); do not fix their files yourself.

## Get the work
```bash
git fetch fork && git switch A-reviewer && git merge fork/A-main
cd A-cavity && .venv/bin/python -m pytest -q -rf      # expect 68 passed
```
(`fork` = `ErikSieburgh/RGD26`; in some clones it is called `origin`. Never push to
`Fluids-Surfaces-Group/RGD26`.) If `fork/A-main` does not yet contain the builder's operators
commit (`git log --oneline fork/A-main -- src/cavity/operators.py` is empty), ask the builder to push.

## Read first
1. `prompts/builder_operators.md`: what the builder set out to do
2. `src/cavity/operators.py` (public interface), then `staggered.py`, `ops1d.py`, `stencils.py`
3. `tests/discretization_checks.py` (header) and `tests/test_operators.py`: what is verified
4. `next_session_for_verifier.md`: the builder's assumptions

## Review checklist (physics and numerics)
1. **Locations.** p at cell centres, u on vertical faces, v on horizontal faces, walls on faces.
   Does every operator take its input from, and return it at, the right points?
2. **Signs and scaling.** Advection is `+(u.grad)u`, diffusion is the plain Laplacian, no `1/Re`
   in the operators. `dx` used along x, `dy` along y (aspect 1.3 has `dy != dx`).
3. **Advection form.** The builder chose the convective form. It does not conserve kinetic energy
   discretely, unlike the skew-symmetric or conservative forms. Acceptable at Re = 100? At the
   twist's Re? Raise it with the group if not.
4. **Pressure equation.** `pressure_laplacian` is exactly divergence(gradient(p)), with no
   pressure boundary condition yet. Which condition the projection needs at the walls is part of
   the wall decision (item 5).
5. **Walls.** No boundary condition is implemented. Interior stencils are 4th order; rows next
   to the walls use one-sided stencils that use no wall values (no-slip, lid), only so that the
   output is finite. The group must decide the wall treatment. Expect the full solver to converge at less than 4th order: the walls, and the lid
   corners (discontinuous velocity), limit it. Make sure nobody presents "4th order" for the whole
   solution without a convergence study.
6. **Nothing tuned.** The stencil weights are computed (Fornberg), not typed in. Check that no
   constant is fitted to the verifier's manufactured fields (`tests/mms.py`) or to Ghia.
7. **Independence.** The verifier wrote the tests before reading the code; the builder did not
   edit any test. Confirm from `git log` (tests changed only by the verifier).

## Also in this session
- Get the open decisions in `next_session_for_reviewer.md` agreed and recorded in `SPEC.md`
  (operator and grid interfaces, wall treatment, harness assumptions).
- Ghia, Ghia & Shin (1982), Re = 100: transcribe **from the paper**, never from memory (of a person
  or an AI), into `doc/refs/` in the SPEC format, with table numbers noted. Have a second person
  check every digit.
- `doc/LOG.md`: add the suggested lines from the hand-off notes, and any AI mistakes you catch.
- Slides (at most 6, `doc/slides/`): start now; a slide on the verification of the operators
  (orders 3.9 to 4.0 for every term; the same code at 2nd order measures 2.0) fits section 5.

## Rules
- Never edit tests or solver code; report problems to their owner.
- Never use reference data recalled from memory.
- Interface changes go to the group, then into `SPEC.md`.
- Commit only to `A-reviewer`; when you push it, also merge it into `A-main` (procedure in `CLAUDE.md`).

## End of session
Write `next_session_for_<role>.md` for whoever works next (ask if unsure): review findings, decisions
taken, what is still open. Suggest `doc/LOG.md` lines.
