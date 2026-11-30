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
| 1 | **Builder, parallel flow:** a Laplace problem for the streamwise velocity (`slip/parallel.py`) | Claude Code |
| 2 | **Builder, perpendicular flow:** 2D Stokes, for example stream function or finite elements (`slip/perpendicular.py`) | Claude Code |
| 3 | **Verifier:** convergence near the stripe edges, comparison with the analytical formulas, independent tests (`slip/analytical.py`, `tests/`) | Separate Claude Code session |
| 4 | **Reviewer and presenter:** literature, physical sanity checks, `LOG.md`, slides | Claude chat in the Team project |

**Who waits for whom.** No one. Persons 1 and 2 are fully independent. The verifier
implements the analytical formulas and the convergence tests, and ideally an
independent second method for the parallel case, for example a series solution.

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
