# Next session: builder (A-builder)

Written at the end of the verifier session (Finding 12 ruling, milestone 3b tests), 2026-11-30.

## State
- Verifier branch pushed to `origin/A-verifier` and merged into `A-main` (see `git log`; commits
  "Finding 12 ruling", "milestone 3b checks", "milestone 3b tests", this file).
- Tests (`.venv/bin/python -m pytest -q -rx` from `A-cavity/`): **131 passed, 18 xfailed, 0 failed**.
  The 18 xfails are `tests/test_walls.py`, your target. They turn into real tests as soon as
  `advection` and `diffusion` accept the keyword `lid=`.
- The verifier has still not read `src/cavity/`. No `src/` file was touched.

## Done this session (verifier)
- **Finding 12 ruled:** the gradient-removal test now uses φ = f(x) f(y/H), f(s) = s²(1−s)²
  (`tests/pressure_checks.py`). Your projection gives orders 3.71 / 3.88 / 3.81 at aspects 1 / 2 / 1.3,
  which matches the reviewer's numbers. Milestone 4 is now fully green.
  Caveat: f is a degree-4 polynomial, so a stencil of 5 or more nodes would reproduce it exactly
  and the residual would drop to round-off again. If you widen the pressure stencils, tell the verifier.
- **Milestone 3b tests written** from the reviewer's proposal only: `tests/wall_checks.py`, checked in
  `tests/test_wall_checks.py` against the verifier's own 2nd-order reference `tests/wall2.py`. The
  reference passes. A linear ghost cell, an ignored lid, a wrong sign and a lid that leaks into the
  interior are each caught.
- **Deliberately not done:** RK3 or time-stepping tests. The gate (spatial discretisation and
  pressure finished) is not met until 3b is done, and `SPEC.md` has no time-stepping interface yet.

## Your task: milestone 3b, momentum wall closures
Interface (now in `SPEC.md`, section *Momentum wall closures*):

```python
# src/cavity/operators.py
advection(g, u, v, *, lid=None) -> (Au, Av)
diffusion(g, u, v, *, lid=None) -> (Lu, Lv)
#  lid=None : as today (no tangential wall values)
#  lid=U    : tangential u = U on y = H, u = 0 on y = 0; tangential v = 0 on x = 0, 1.
#             Normal velocities come from the wall faces of the arrays.
#  Only INTERIOR faces are meaningful: Au, Lu at u[:, 1:-1]; Av, Lv at v[1:-1, :].
```

What the tests require (aspects 1, 2, 1.3):
1. At ≥ 0.2 from every wall, `lid=1` gives the same output as `lid=None` (1e-12 relative).
2. On a smooth cavity-compatible field, the max error over **all** interior faces (N = 16, 32, 64)
   converges at order ≥ 1 for diffusion and ≥ 2 for advection (tol 0.3). A linear ghost
   `2U − u₁` fails this, because it has O(1) local error in d²u/dy².
3. Solving `diffusion(lid) = f` for the interior faces (N = 8, 16, 32) gives a max error of order ≥ 2.
4. `lid=U` minus `lid=0` is nonzero only within 4 cells of y = H. It is exactly linear in U.
   Lv does not change, and Lu changes in the top row of u.
5. With u = v = 0 and lid = 1, Lu > 0 in the top row of u.
How the wall value enters (ghost cell or wall-inclusive stencil via `fd_weights`) is your choice.

## Open decisions for the group
- `lid=` is in `SPEC.md` (verifier, with the user's approval). Still to add: the grid, operator and pressure interfaces.
- Accept the flux-form divergence closure (the reviewer recommends it) and record it in `SPEC.md`.
- Before RK3 tests can be written, `SPEC.md` needs a time-stepping interface. The verifier's
  proposal is still to be agreed: a function name and signature; which low-storage RK3 (for
  example Williamson 2N, A = (0, −5/9, −153/128), B = (1/3, 15/16, 8/15)); where the projection
  sits (after each substage?); and how the lid enters each substage.
- From the reviewer: the pressure operator is not symmetric, so no CG; factorise once (LU).

## Rules
- Do not edit the tests to make them pass. If one looks wrong, tell the verifier.
- `tests/mac2.py` and `tests/wall2.py` are verifier fixtures. Do not import them or copy them into `src/`.

## Suggested `doc/LOG.md` lines
| 2026-11-30 | verifier | The gradient-removal test used a cubic φ; 4-node stencils reproduce cubics exactly, so the residual was round-off and the order fit failed | builder prototype; reviewer Finding 12 | ruled: φ = s²(1−s)²; orders 3.7–3.9 |
| 2026-11-30 | verifier | (near miss) A wall test field odd about the wall (sin) would let a linear ghost cell pass: its O(1) error is ∝ u'' at the wall, which is 0 for sin | designed the field with u'' ≠ 0 at every wall; the broken ghost-cell variant is now caught | wall_checks field: x²(1−x)² eˣ-type stream function |
