# Context for Claude Code: group B (slip on a striped superhydrophobic surface)

You are helping group B at the FSG Research Group Day 2026. The task and the agreed interface are in `SPEC.md`. Read it before doing anything else.

## The point of the exercise
The goal is to **show that the answer is right**, not just to produce one. Favour verification (convergence, comparison with the analytical results, independent methods) over speed or polish. State uncertainty plainly. Never present a result as validated unless it has been compared with something independent.

## Ask who you are working for
At the start of a session, if you don't know, ask which role the user has:
1. **Builder, parallel flow:** `src/slip/parallel.py` (Laplace problem for the streamwise velocity).
2. **Builder, perpendicular flow:** `src/slip/perpendicular.py` (2D Stokes).
3. **Verifier:** `src/slip/analytical.py` and `tests/`. **Do not read the builders' code until the tests exist**; write them from `SPEC.md` only. An independent second method (e.g. a series solution for the parallel case) is valuable.
4. **Reviewer and presenter:** literature, physical sanity checks, `doc/LOG.md`, slides in `doc/slides/`.

Builders do not compare with the analytical formulas themselves; only the verifier does.

## Rules
- **Work only inside `B-slip/`.** Other groups use the other folders of this repository.
- **Follow the interface in `SPEC.md`:** lengths scaled with the period, L = 1. If it needs to change, say so and let the group agree.
- **Never edit a test to make it pass.** If a test looks wrong, tell the user and let the verifier decide.
- **The twist is announced at 14.45** with parameters nobody has seen. Support finite `bs` and `H` from the start.
- **Expect slow convergence.** The stress is singular at the stripe edges. Report convergence rates honestly, and check where the stripe edges fall relative to the grid; it affects the results.
- **Check formulas against the papers,** not against memory: Philip (1972), Lauga & Stone (2003). Say where each formula comes from.
- **Keep runs short:** this runs on laptops during a 2.5-hour session.
- **Log your mistakes.** When the user catches an error of yours, or you notice one, suggest a line for `doc/LOG.md`.
- **Work on your role's branch** (`B-builder-parallel`, `B-builder-perp`, `B-verifier`, `B-reviewer`), never directly on `main`; see `SPEC.md`. Commit small and often. Don't commit large output files.
