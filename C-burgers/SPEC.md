# Challenge C: Inferring viscosity from noisy data (4 people)

FSG Research Group Day 2026, Falun. Hands-on challenges led by Marco Laudato.

**Problem.** Burgers' equation, u_t + u u_x = ν u_xx on [−1, 1], with
u(x, 0) = −sin(πx), u(±1, t) = 0. Infer **ν with uncertainty** from sparse, noisy
data, using two methods in parallel.

**Data.** The base-case data are already in `data/` (see `data/README.md`): 2,000
points with 1% noise, in 5 noise realisations. The true value is ν = 0.01/π.

**Base case.** Both methods recover the true ν within their stated uncertainty.
Use the 5 noise realisations: is the uncertainty *calibrated*? This is the classic
inverse problem of **Raissi, Perdikaris & Karniadakis (2019)**, *J. Comput. Phys.*
378, 686–707.

**Twist (released at 14.45).** Marco releases new data in `data/twist/`: sparser,
noisier, and generated with a model that is **not exactly** the one above. Nobody
in the group knows how. Infer ν as before. Does each method notice that the model is
wrong, or does it return a wrong ν with confident error bars? This separates *verification* (is the inference
code correct?) from *validation* (is the model right?).

## Roles

| Person | Role | Tools |
|---|---|---|
| 1 | **Forward model:** reference solver (convergence-checked), fast solver for the others, then helps test whether the model fits the twist data (`src/burgers/`) | Claude Code |
| 2 | **Bayesian inference:** classical solver plus MCMC, giving the posterior for ν (`src/bayes/`) | Claude Code |
| 3 | **Neural network:** a physics-informed neural network (PINN) that learns u and ν together (`src/pinn/`) | Claude Code |
| 4 | **Validation lead and presenter:** checks coverage and model fit (residuals!), `doc/LOG.md`, slides | Claude chat in the Team project |

**Who waits for whom.** Everyone starts at once, since the base-case data are
already here. Person 2 needs a fast forward solver for MCMC: Person 1 delivers it by
about 14.30, or Person 2 starts with a simple one of their own. The twist data come
from Marco at 14.45.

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
C-burgers/
├── SPEC.md        the task and the interface (this file)
├── CLAUDE.md      context for Claude Code
├── data/          base-case data; twist data in data/twist/ at 14.45
├── src/burgers/   forward model                               person 1
├── src/bayes/     MCMC                                        person 2
├── src/pinn/      PINN                                        person 3
├── tests/         tests                                       everyone
├── scripts/       runs, coverage and residual plots           everyone
├── doc/           LOG.md, refs/, slides/                      validation lead
└── results/       output (large files are not committed)
```

Run everything from inside `C-burgers/`: `pytest` finds the code in `src/` through `conftest.py`; scripts run as `PYTHONPATH=src python scripts/<name>.py`.

## Branches and worktrees

`main` holds the starting files. **Each role has its own branch**, already created from `main`: `C-forward`, `C-bayes`, `C-pinn`, `C-validation`. All of them start with the same files.

```bash
git clone https://github.com/Fluids-Surfaces-Group/RGD26.git
cd RGD26
git switch C-forward            # your role's branch
```

Running several Claude Code sessions on one laptop? Give each its own folder (a *worktree*), one per branch:

```bash
git worktree add ../RGD26-C-bayes C-bayes
```

- **Commit and push to your own branch** (`git push`). Nobody else writes to it, so there are no conflicts.
- **The validation lead merges into `main`** (the orchestrator role): `git switch main && git pull && git merge origin/C-forward && git push`.
- **To get the others' work**, merge `main` into your branch: `git fetch && git merge origin/main`.
- **Twist data:** Marco pushes them to `main` at 14.45. Get them with `git fetch && git merge origin/main`.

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
# src/burgers/forward.py
def solve(nu: float, nx: int = 256, nt: int = 2000, forcing=None) -> tuple:
    """Solve on x in [-1, 1], t in [0, 1]. Returns (x, t, U) with U.shape == (nt+1, nx+1)."""

def at_points(nu: float, t, x, **kw):
    """u at scattered points (t, x), by interpolating the solution of solve()."""

# data loading (everyone)
import numpy as np
t, x, u = np.loadtxt("data/base_noise1pct_r0.csv", delimiter=",", skiprows=1, unpack=True)
```

Inference results: `results/<method>_<dataset>.json`, for example
`results/mcmc_base_noise1pct_r0.json`, with keys

```json
{"nu_mean": 0.0, "nu_lo95": 0.0, "nu_hi95": 0.0, "runtime_s": 0.0, "notes": ""}
```

Person 4 collects these into the coverage plot.
