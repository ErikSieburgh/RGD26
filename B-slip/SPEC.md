# Challenge B: Effective slip on a striped superhydrophobic surface (4 people)

FSG Research Group Day 2026, Falun. Hands-on challenges led by Marco Laudato.

**Problem.** Stokes shear flow over a periodic surface with alternating no-slip and
shear-free (gas) stripes. Period *L*, gas fraction *φ*. Compute the effective slip
length numerically for flow **parallel** and **perpendicular** to the stripes.

**Base case.** Compare with the analytical results of **Philip (1972)** and
**Lauga & Stone (2003)**:

- parallel: b∥ = (L/π) ln[sec(πφ/2)]
- perpendicular: b⊥ = b∥/2

The singularities at the stripe edges make convergence slow, and that is part of the challenge.

**Twist (announced at 14.45).** Replace the shear-free stripes with stripes of
**finite local slip length** *b_s*, or confine the flow to a channel of finite height.
Marco gives the parameters at 14.45. No reference is given.

## Roles

| Person | Role | Tools |
|---|---|---|
| 1 | **Builder, parallel flow:** a Laplace problem for the streamwise velocity (`src/slip/parallel.py`) | Claude Code |
| 2 | **Builder, perpendicular flow:** 2D Stokes, for example stream function or finite elements (`src/slip/perpendicular.py`) | Claude Code |
| 3 | **Verifier:** convergence near the stripe edges, comparison with the analytical formulas, independent tests (`src/slip/analytical.py`, `tests/`) | Separate Claude Code session |
| 4 | **Reviewer and presenter:** literature, physical sanity checks, `doc/LOG.md`, slides | Claude chat in the Team project |

**Who waits for whom.** No one. Persons 1 and 2 are fully independent. The verifier
implements the analytical formulas and the convergence tests, and ideally an
independent second method for the parallel case, for example a series solution.

## The goal

Not just to get the answer, but to **show that the answer is right**:
*verification* (is the code solving the equations correctly?) and *validation*
(is the model right for the problem?), using Claude collaboratively and quickly.

## How to work

- **Agree on interfaces in the first 10 minutes.** A proposal is in the Interface section below; change it if you like, then work in parallel.
- **The verifier writes tests from the description only** and does not read the builder's code until the tests exist.
- **Only the verifier works with the reference data.** Builders don't compare with it themselves. Verifier: watch for results that match the benchmark because the AI *remembers* it (tuned parameters, hard-coded values).
- **Commit often** to your role's branch (see *Branches and worktrees* below).
- **Keep `doc/LOG.md`:** every time the AI got something wrong, and how you caught it. This feeds the presentation and the code of conduct.
- **The presenter builds the slides from the start** (in `doc/slides/`), not at the end.

## Layout

```text
B-slip/
├── SPEC.md        the task and the interface (this file)
├── CLAUDE.md      context for Claude Code
├── src/slip/      parallel.py, perpendicular.py               builders
│                  analytical.py                               verifier
├── tests/         tests, written from this file only          verifier
├── scripts/       convergence studies, plots                  verifier, builders
├── doc/           LOG.md, refs/, slides/                      reviewer
└── results/       output (plots are not committed)
```

Run everything from inside `B-slip/`: `pytest` finds the code in `src/` through `conftest.py`; scripts run as `PYTHONPATH=src python scripts/<name>.py`.

## Branches and worktrees

`main` holds the starting files. **Each role has its own branch**, already created from `main`: `B-builder-parallel`, `B-builder-perp`, `B-verifier`, `B-reviewer`. All of them start with the same files.

```bash
git clone https://github.com/Fluids-Surfaces-Group/RGD26.git
cd RGD26
git switch B-builder-parallel            # your role's branch
```

Running several Claude Code sessions on one laptop? Give each its own folder (a *worktree*), one per branch:

```bash
git worktree add ../RGD26-B-builder-perp B-builder-perp
```

- **Commit and push to your own branch** (`git push`). Nobody else writes to it, so there are no conflicts.
- **The reviewer merges into `main`** (the orchestrator role): `git switch main && git pull && git merge origin/B-builder-parallel && git push`.
- **To get the others' work**, merge `main` into your branch: `git fetch && git merge origin/main`.
- The branches also keep the roles apart: the verifier sees the builders' code only once it has been merged.

## Timeline (Day 1)

| Time | |
|---|---|
| 14.00–14.10 | Read this, agree on interfaces, split the work |
| 14.10–14.45 | **Base case:** compute it; the verifier compares it with the reference |
| 14.45 | **Twist announced by Marco**, with parameters (or data) nobody has seen before |
| 14.45–15.30 | **Twist:** no reference answer, so convince yourselves |
| 15.30–16.00 | *Coffee* |
| 16.00–16.45 | **Twist, continued** |
| 16.45–17.00 | **Freeze the code.** Finish the slides (at most 6) |

The base case is short on purpose. The AI has probably seen it before and may solve it
in one prompt; that is fine, it checks your pipeline. The real test is the twist.

You may continue in the free time before dinner.

## Presentation (Day 2, 08.30; 20 min: 12 presenting, 8 questions)

1. The task, the roles and how the tools were set up
2. The base case against the reference
3. The twist: results, and why you believe them
4. What went wrong and how you caught it
5. Verification and validation: what convinced you, and what didn't
6. Cost (time, tokens, human effort) and one lesson for the code of conduct

## Interface

A proposal; change it in the first 10 minutes if you like.

All lengths are scaled with the period, L = 1. The gas stripe is centred in the period.

```python
# src/slip/parallel.py
def b_parallel(phi: float, N: int, bs: float = float("inf"), H: float = float("inf")) -> float:
    """Effective slip length for shear flow parallel to the stripes.
    phi: gas fraction; N: resolution (points per period);
    bs: local slip length on the gas stripes (inf = shear-free);
    H: channel height (inf = semi-infinite shear flow)."""

# src/slip/perpendicular.py
def b_perpendicular(phi, N, bs=float("inf"), H=float("inf")) -> float:
    """Same, for flow perpendicular to the stripes."""

# src/slip/analytical.py
def b_parallel_exact(phi): ...
def b_perpendicular_exact(phi): ...
```

Results: `results/<name>.csv` with columns `phi,N,bs,H,b`.
