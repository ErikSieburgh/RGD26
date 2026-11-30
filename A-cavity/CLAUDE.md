# Context for Claude Code: group A (lid-driven cavity)

You are helping group A at the FSG Research Group Day 2026. The task and the agreed interface are in `SPEC.md`. Read it before doing anything else.

## The point of the exercise
The goal is to **show that the answer is right**, not just to produce one. Favour verification (convergence, conservation, independent checks) over speed or polish. State uncertainty plainly. Never present a result as validated unless it has been compared with something independent.

## Ask who you are working for
At the start of a session, if you don't know, ask which role the user has:
1. **Builder:** writes the solver in `src/cavity/`. Does not use the reference data; only the verifier compares with it.
2. **Verifier:** writes tests and the comparison with Ghia et al. in `scripts/` and `tests/`. **Do not read `src/cavity/` until the tests exist**; write them from `SPEC.md` only. Test the harness first on a known analytical velocity field.
3. **Reviewer and presenter:** reference data in `doc/refs/`, physics checks, `doc/LOG.md`, slides in `doc/slides/`.

## Rules
- **Work only inside `A-cavity/`.** Other groups use the other folders of this repository.
- **Follow the interface in `SPEC.md`.** If it needs to change, say so and let the group agree; don't change it silently.
- **Never edit a test to make it pass.** If a test looks wrong, tell the user and let the verifier decide.
- **The twist is announced at 14.45** with parameters nobody has seen. Write the solver for general `Re` and `aspect` from the start.
- **Beware of remembering the answer.** If a result matches Ghia suspiciously well, check that nothing was tuned or hard-coded to fit it.
- **Never write reference data from memory.** The Ghia, Ghia & Shin (1982) values must be transcribed from the paper, with the table number noted in the file. Values recalled by an AI are a known source of errors.
- **Keep runs short:** this runs on laptops during a 2.5-hour session. Start coarse (N = 32 or 64) and refine only for the convergence study.
- **Log your mistakes.** When the user catches an error of yours, or you notice one, suggest a line for `doc/LOG.md`.
- **Work on your role's branch** (`A-builder`, `A-verifier`, `A-reviewer`), never directly on `main`; see `SPEC.md`. Commit small and often. Don't commit large output files.

## Every push also goes to `A-main` (always)
Group A's `main` is **`A-main`**, not the shared `main` (groups B and C use that). Push only to the fork `ErikSieburgh/RGD26` (remote `origin` in most clones, `fork` in some; check with `git remote -v`), never to `Fluids-Surfaces-Group/RGD26`.

Whenever you push your role's branch, also merge it into `A-main` and push that, in the same step:

```bash
git push <fork> A-<role>
git fetch <fork> && git switch A-main && git merge --ff-only <fork>/A-main
git merge A-<role>
cd A-cavity && .venv/bin/python -m pytest -q && cd ..   # or your own Python
git push <fork> A-main && git switch A-<role>
```

- **Merge conflict, or a test that passed before now fails:** stop, don't push `A-main`, tell the user.
- Never push to `main`, never force-push.

## Hand-off between sessions (always)
- **At the start of a session**, read `next_session_for_<your role>.md` in this folder if it exists (`verifier`, `builder` or `reviewer`).
- **At the end of every session**, write `next_session_for_<role>.md` for the role that works next, without being asked. If unsure which role is next, ask the user. Overwrite the old file; keep it short. It is a prompt the next session can start from:
  - state: branch, last commits, pushed or not, test result (`passed / skipped / failed`);
  - what this session did, and what it deliberately did not do;
  - open decisions for the group (interface changes, assumptions not yet in `SPEC.md`);
  - the next concrete steps, and the files to read first;
  - suggested lines for `doc/LOG.md`, if any.
- Commit it together with the session's work.
