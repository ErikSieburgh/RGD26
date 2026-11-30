# Next session: reviewer (A-reviewer)

Written at the end of the builder session, 2026-11-30.

## State
- Branch `A-builder` (local), 5 commits ahead of `fork/A-builder`, **not pushed yet** (`65a8d72`, SPEC: integrate on `A-main`, is already on the fork):
  - `1d1bf45`, `86d388d` verifier: harness on analytical fields, grid tests (merged from `fork/A-verifier`)
  - `1f5850c` merge of `fork/A-verifier` into `A-builder`
  - `3e33a78` builder: `src/cavity/grid.py`, `make_grid(N, aspect)`
  - the commit that adds this file and the hand-off rule in `CLAUDE.md`
- Tests on `A-builder`: 65 passed, 0 skipped (`cd A-cavity && .venv/bin/python -m pytest -q`).
- `solve()` in `src/cavity/solver.py` is still a stub (`NotImplementedError`).
- `A-main` has nothing of group A's work yet.

## Done in the builder session
- Python 3.11 venv in `A-cavity/.venv` from `requirements.txt` (not committed; each laptop makes its own).
- Merged the verifier's harness and grid tests; wrote `grid.py` to the verifier's proposed interface without reading `tests/ref_grid.py`. No test was changed.
- Not done: no solver, no push, no merge into `A-main`.

## Open decisions for the group
1. **Grid interface** (`make_grid`, proposed in `tests/grid_checks.py`) is not in `SPEC.md`. Agree and add it.
   `Ny = round(N * aspect)`, `dy = aspect / Ny`: if `N * aspect` is not an integer, `dy != dx`. OK for the twist?
2. **Harness assumptions** in `scripts/harness.py` (marked `ASSUMPTION`), to confirm or change:
   - `solve()` output on nodes with walls: `Nx = N + 1`, `Ny = round(N * aspect) + 1`. The solver works on a staggered grid, so it must interpolate `u`, `v`, `psi` to these nodes.
   - Sign: `u = dpsi/dy`, `v = -dpsi/dx`, so the clockwise primary vortex has `psi < 0`.
   - `info` keys: `iterations`, `residual`, `runtime`.

## Next steps (reviewer)
1. Ask the builder to push `A-builder` to `fork`, then merge it into `A-main` (`git fetch fork && git switch A-main && git merge fork/A-builder && git push fork A-main`). Push to `fork`, never `origin`.
2. Get the group to agree on the open decisions above; record them in `SPEC.md`.
3. Review `src/cavity/grid.py` against `tests/grid_checks.py` and the physics (staggered MAC layout, walls on faces).
4. Transcribe Ghia, Ghia & Shin (1982), Re = 100, from the paper (not from memory) into `doc/refs/` in the SPEC format; note the table numbers.
5. Start `doc/slides/` and keep `doc/LOG.md`.

## Read first
`SPEC.md`, `CLAUDE.md`, `tests/grid_checks.py`, `scripts/harness.py` (header), `src/cavity/grid.py`.

## Suggested `doc/LOG.md` line
| 2026-11-30 | builder | Claude gave `.venv/bin/python -m pytest -q` without saying it must run from `A-cavity/` | command failed from repo root: "No such file or directory" | ran it from `A-cavity/`; SPEC already says to run everything from there |
