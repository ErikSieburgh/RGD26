# RGD26: hands-on challenges

FSG Research Group Day 2026, Falun. Led by Marco Laudato. Day 1, 14.00–17.00; presentations Day 2, 08.30.

| Folder | Challenge | People |
|---|---|---|
| [`A-cavity/`](A-cavity/SPEC.md) | Lid-driven cavity | 3 |
| [`B-slip/`](B-slip/SPEC.md) | Effective slip on a striped superhydrophobic surface | 4 |
| [`C-burgers/`](C-burgers/SPEC.md) | Inferring viscosity from noisy data | 4 |

Start with `SPEC.md` in your group's folder. It has the problem, the roles, the interface, the timeline and the presentation outline.

Every group folder has the same layout:

```text
SPEC.md     the task and the interface
CLAUDE.md   context for Claude Code
src/        the code
tests/      tests
scripts/    convergence studies, comparisons, plots
doc/        LOG.md, refs/, slides/
results/    output
```

## Working in a shared repository

- **Stay in your own folder.** Then the three groups never get in each other's way.
- **Work on your role's branch** (for example `A-builder`, `B-verifier`, `C-pinn`; the full list is in each `SPEC.md`). `main` holds the starting files; one person per group merges into it. Several Claude Code sessions on one laptop: one worktree per branch, `git worktree add ../RGD26-A-verifier A-verifier`.
- Run your code from inside your folder, for example `cd B-slip && pytest`.
- Do not commit large files (simulation output, model checkpoints): save them in `results/` (`.png` and `.npz` there are ignored).

## Software

Python 3.10+ with the packages in your folder's `requirements.txt`:
`pip install -r <folder>/requirements.txt`
