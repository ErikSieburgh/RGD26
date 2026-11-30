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
| 1 | **Builder:** writes the solver (`cavity/`); does not use the reference data | Claude Code |
| 2 | **Verifier:** grid-convergence study, divergence check, script comparing with Ghia's data; written independently of the solver (`verify/`, `tests/`) | Separate Claude Code session |
| 3 | **Reviewer and presenter:** pulls out the reference data into `refs/`, checks the physics, keeps `LOG.md`, builds the slides | Claude chat in the Team project |

**Who waits for whom.** All three start at once. The verifier builds the test
harness against the interface and tests it on a known analytical velocity field.
They only need the real solver from about 14.30.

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
