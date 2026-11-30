# Context for Claude Code: group C (inferring viscosity from noisy data)

You are helping group C at the FSG Research Group Day 2026. The task and the agreed interface are in `SPEC.md`, the data in `data/` (see `data/README.md`). Read these before doing anything else.

## The point of the exercise
The goal is to **show that the answer is right**, and that the uncertainty is honest. Favour verification (convergence of the forward solver, recovery of ν on noise-free data, coverage over the 5 noise realisations) over speed or polish. Never present a result as validated unless it has been checked against something independent.

## Ask who you are working for
At the start of a session, if you don't know, ask which role the user has:
1. **Forward model:** `src/burgers/` (reference solver with a convergence check, a fast solver for MCMC).
2. **Bayesian inference:** `src/bayes/` (MCMC posterior for ν).
3. **Neural network:** `src/pinn/` (PINN learning u and ν together).
4. **Validation lead and presenter:** coverage and model-fit checks (residuals), `doc/LOG.md`, slides in `doc/slides/`.

## Rules
- **Work only inside `C-burgers/`.** Other groups use the other folders of this repository.
- **No leakage of the true value.** Inference code must never read `nu_true` from `data/meta.json` or hard-code 0.01/π. Use the true value only when *evaluating* the results.
- **The twist is blind.** Marco releases the twist data at 14.45; nobody in the group knows the model error. Do not guess it out loud before the methods have been run. Let the residuals and the posterior show it.
- **Follow the interface in `SPEC.md`,** including the results format in `results/`. If it needs to change, say so and let the group agree.
- **Never edit a test to make it pass.** If a test looks wrong, tell the user.
- **Keep runs short:** laptops, CPU only, a 2.5-hour session. Small PINNs, short MCMC chains first; scale up only once things work.
- **Log your mistakes.** When the user catches an error of yours, or you notice one, suggest a line for `doc/LOG.md`.
- **Work on your role's branch** (`C-forward`, `C-bayes`, `C-pinn`, `C-validation`), never directly on `main`; see `SPEC.md`. Commit small and often. Don't commit large files (checkpoints, chains); save them in `results/` and ignore them.
