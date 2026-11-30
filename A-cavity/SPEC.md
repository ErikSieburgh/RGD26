# Challenge A: Lid-driven cavity (3 people)

FSG Research Group Day 2026, Falun. Hands-on challenges led by Marco Laudato.

**Problem.** 2D incompressible flow in a cavity with a moving lid, solving the
Navier–Stokes equations with a method of your choice.

**Definitions.** Re = *U W* / ν, based on the lid speed *U* and the cavity **width** *W* (also for the deeper cavity in the twist). Scale lengths with *W* and velocities with *U*, so the cavity is 1 wide, `aspect` deep, and the lid moves with *u* = 1. The vertical centreline is *x* = 0.5; the horizontal centreline is at mid-depth, *y* = aspect/2.

**Base case.** Square cavity, Re = 100. Compare *u* along the vertical centreline,
*v* along the horizontal centreline, and the position of the primary vortex centre
with **Ghia, Ghia & Shin (1982)**, *J. Comput. Phys.* 48, 387–411.

**Twist (announced at 14.45).** A deeper cavity at a different Re. Marco gives the
parameters at 14.45, and there is no reference. How do you know your answer is right?

## Roles

| Person | Role | Tools |
|---|---|---|
| 1 | **Builder:** writes the solver (`src/cavity/`); does not use the reference data | Claude Code |
| 2 | **Verifier:** grid-convergence study, divergence check, script comparing with Ghia's data; written independently of the solver (`scripts/`, `tests/`) | Separate Claude Code session |
| 3 | **Reviewer and presenter:** pulls out the reference data into `doc/refs/`, checks the physics, keeps `doc/LOG.md`, builds the slides | Claude chat in the Team project |

**Who waits for whom.** All three start at once. The verifier builds the test
harness against the interface and tests it on a known analytical velocity field.
They only need the real solver from about 14.30.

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
A-cavity/
├── SPEC.md        the task and the interface (this file)
├── CLAUDE.md      context for Claude Code
├── src/cavity/    the solver                                  builder
├── tests/         tests, written from this file only          verifier
├── scripts/       convergence study, comparison with Ghia     verifier
├── doc/           LOG.md, refs/ (reference data), slides/     reviewer
└── results/       output (plots are not committed)
```

Run everything from inside `A-cavity/`: `pytest` finds the code in `src/` through `conftest.py`; scripts run as `PYTHONPATH=src python scripts/<name>.py`.

## Branches and worktrees

`main` holds the starting files and is shared with groups B and C. **Group A integrates on its own branch `A-main`**, created from `main`, so the other groups' merges stay out of our work. **Each role has its own branch**, already created from `main`: `A-builder`, `A-verifier`, `A-reviewer`. All of them start with the same files.

```bash
git clone https://github.com/Fluids-Surfaces-Group/RGD26.git
cd RGD26
git switch A-builder            # your role's branch
```

Running several Claude Code sessions on one laptop? Give each its own folder (a *worktree*), one per branch:

```bash
git worktree add ../RGD26-A-verifier A-verifier
```

- **Commit and push to your own branch** (`git push`). Nobody else writes to it, so there are no conflicts.
- **Every push also goes to `A-main`.** Whoever pushes their role's branch merges it into `A-main` and pushes that too: `git switch A-main && git pull && git merge A-<role> && git push && git switch A-<role>`. On a merge conflict or a newly failing test, stop and sort it out with the group first. Never merge into `main`.
- **To get the others' work**, merge `A-main` into your branch: `git fetch && git merge origin/A-main`.
- The branches also keep the roles apart: the verifier sees the builders' code only after merging `A-main` into `A-verifier`, so the verifier does that only once the tests exist.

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

```python
# src/cavity/solver.py
def solve(Re: float, N: int, aspect: float = 1.0) -> dict:
    """Steady lid-driven cavity. Width 1, depth `aspect`, lid at the top (y = aspect)
    moving with u = 1. N = number of grid intervals across the width.
    Re = U W / nu, based on the lid speed and the cavity WIDTH (= 1), for any aspect.

    Returns a dict with
      x   : (Nx,) grid coordinates, including the walls
      y   : (Ny,)
      u, v: (Ny, Nx) velocity components
      psi : (Ny, Nx) stream function (psi = 0 on the walls)
      info: dict with iterations, final residual, runtime in seconds
    """
```

```text
doc/refs/ghia_re100_u.csv   y,u   (u on the vertical centreline x = 0.5)
doc/refs/ghia_re100_v.csv   x,v   (v on the horizontal centreline y = 0.5)
doc/refs/ghia_re100_vortex.txt    primary vortex centre (x, y) and psi_min
```

`scripts/compare_ghia.py` reads the solver output and the files in `doc/refs/`, and
writes a plot and an error table to `results/`.

### Momentum wall closures (milestone 3b; added by the verifier on 2026-11-30, with the user's approval)

```python
# src/cavity/operators.py
advection(g, u, v, *, lid=None) -> (Au, Av)
diffusion(g, u, v, *, lid=None) -> (Lu, Lv)
#  g    : grid dict from cavity.grid.make_grid; u (Ny, Nx+1) at g["u_at"], v (Ny+1, Nx) at g["v_at"]
#  lid=None : no tangential wall values (interior operators only)
#  lid=U    : cavity walls: tangential u = U on y = H, u = 0 on y = 0;
#             tangential v = 0 on x = 0 and x = 1.
#             Normal velocities are the wall faces of the u, v arrays.
#  Only INTERIOR faces are meaningful: Au, Lu at u[:, 1:-1]; Av, Lv at v[1:-1, :].
```

How the wall value enters (ghost cell or wall-inclusive stencil) is the builder's choice.
Tests: `tests/test_walls.py` (checks in `tests/wall_checks.py`).
