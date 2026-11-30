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
| 1 | **Forward model:** reference solver (convergence-checked), fast solver for the others, then helps test whether the model fits the twist data (`burgers/`) | Claude Code |
| 2 | **Bayesian inference:** classical solver plus MCMC, giving the posterior for ν (`bayes/`) | Claude Code |
| 3 | **Neural network:** a physics-informed neural network (PINN) that learns u and ν together (`pinn/`) | Claude Code |
| 4 | **Validation lead and presenter:** checks coverage and model fit (residuals!), `LOG.md`, slides | Claude chat in the Team project |

**Who waits for whom.** Everyone starts at once, since the base-case data are
already here. Person 2 needs a fast forward solver for MCMC: Person 1 delivers it by
about 14.30, or Person 2 starts with a simple one of their own. The twist data come
from Marco at 14.45.

## The goal

Not just to get the answer, but to **show that the answer is right**:
*verification* (is the code solving the equations correctly?) and *validation*
(is the model right for the problem?), using Claude collaboratively and quickly.

## How to work

- **Agree on interfaces in the first 10 minutes.** A proposal is in `INTERFACE.md`; change it if you like, then work in parallel.
- **The verifier writes tests from the description only** and does not read the builder's code until the tests exist.
- **Only the verifier works with the reference data.** Builders don't compare with it themselves. Verifier: watch for results that match the benchmark because the AI *remembers* it (tuned parameters, hard-coded values).
- **Commit often**, to small branches or straight to `main` — agree which in the first 10 minutes.
- **Keep `LOG.md`:** every time the AI got something wrong, and how you caught it. This feeds the presentation and the code of conduct.
- **The presenter builds the slides from the start** (in `slides/`), not at the end.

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
