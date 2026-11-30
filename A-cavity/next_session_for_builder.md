# Next session: builder (A-builder)

Written at the end of the verifier session (pressure-solve tests), 2026-11-30.

## State
- Verifier worked in worktree `.claude/worktrees/A-verifier-pressure` (branch `A-verifier-pressure`,
  from `A-main` = `57a8013`), pushed to `origin/A-verifier` and merged into `A-main` (see `git log`).
- Tests (`python -m pytest -q -rf` from `A-cavity/`): **82 passed, 33 failed, 0 skipped**.
  All 33 failures are in `tests/test_pressure.py` and are expected: your target.
- Your code was not read beyond what the failing messages show. No `src/` file was touched.

## Your task: milestone 4, pressure solve and projection
Interface (header of `tests/pressure_checks.py`; group to agree, then into `SPEC.md`):

```python
# src/cavity/pressure.py
solve_pressure(g, rhs) -> p        # (Ny, Nx); pressure_laplacian(g, p) = rhs, mean(p) = 0
project(g, u, v) -> (u, v, p)      # interior faces: u - gradient(p); wall faces unchanged;
                                   # p = solve_pressure(g, divergence(g, u, v))
```

What the tests require (aspects 1, 2, 1.3; N = 16, 32, some 64):
1. `pressure_laplacian(p) == divergence(gradient(p) with wall-face values set to 0)` at **every**
   cell, walls included (Neumann: the wall-face gradient never acts). Today: O(1) mismatch next to walls.
2. Null space of `pressure_laplacian` = constants only (one zero singular value). Today: x, y, xy too.
3. **`divergence` is conservative**: `sum(D) dx dy = 0` for zero normal velocity on the walls.
   Today: 1e-4 to 9e-3 relative (review finding 2). This is a group decision on the near-wall closure;
   the test stays until the group decides otherwise.
4. `solve_pressure(L(p_ex))` returns `p_ex` to 1e-8, mean 0 to 1e-12.
5. **Incompatible rhs: do not raise.** Remove only the component along the left null vector of
   the operator (= constants if the divergence is conservative), so `rhs = L(p_ex) + c*ell` returns
   `p_ex`. Pinning one cell fails this.
6. After `project`: divergence < 1e-10 relative in every cell; wall-face normal velocity exactly
   unchanged; idempotent.
7. A gradient field with zero normal derivative is removed, residual converging at order >= 1.5.

## Rules
- Do not edit the tests to make them pass. If one looks wrong, tell the verifier.
- `tests/mac2.py` is the verifier's 2nd-order test fixture, used only to test the checks.
  Do not import it or copy it into `src/`.

## Open decisions for the group
1. Near-wall closure of the 4th-order divergence (test 3). Options: conservative 2nd-order rows
   next to the walls, or a conservative 4th-order closure. Note: a 4th-order one-sided stencil
   can pass every projection test and still fail test 3 (see `check_conservation` docstring).
2. Interfaces of grid, operators and pressure are still not in `SPEC.md`.
3. The lid has no node in the u array, so it does not enter the pressure problem; it is part of
   milestone 3 (momentum wall closures), still open.

## Read first
`tests/pressure_checks.py` (header), `tests/test_pressure.py`, `doc/review_operators.md` (findings 1, 2).

## Suggested `doc/LOG.md` lines
| 2026-11-30 | verifier | Claude's first compatibility rule ("raise if rhs incompatible > 1e-8 relative") would fire on round-off: a 2nd projection pass has rhs ~1e-14 | self-test of the checks on the verifier's own 2nd-order reference failed on idempotence | rule changed to "remove only the incompatible part, never raise" |
| 2026-11-30 | verifier | Claude used cos(pi x) cos(pi y) as the gradient field to remove; it is an exact discrete eigenmode, so the residual was round-off and proved nothing | convergence check on the reference saw no decrease | switched to a polynomial phi |
| 2026-11-30 | verifier | Claude assumed "zero divergence in every cell after projection" also catches a non-conservative divergence (as proposed in the hand-off); it does not for any tensor-product divergence | a deliberately non-conservative variant passed the projection check | added a separate conservation test |
