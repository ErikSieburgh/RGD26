"""Checks for the grid, limited to what the group specified:
a 2D, rectangular, uniform, staggered (MAC) grid. Written from SPEC.md and that
decision; no solver code was read.

PROPOSED INTERFACE (not yet in SPEC.md; the group must agree on it):

    # src/cavity/grid.py
    def make_grid(N: int, aspect: float = 1.0) -> dict

    Nx, Ny  : number of cells in x and y; Nx = N, Ny = round(N * aspect)
    dx, dy  : cell size; dx = 1 / Nx, dy = aspect / Ny
    xf (Nx+1,), yf (Ny+1,) : cell faces, walls included (0..1 and 0..aspect)
    xc (Nx,),   yc (Ny,)   : cell centres
    p_at = (xc, yc)   pressure at cell centres
    u_at = (xf, yc)   u on vertical faces
    v_at = (xc, yf)   v on horizontal faces

check_grid() returns a list of problems (empty = OK).
"""
from __future__ import annotations

import numpy as np

KEYS = ("Nx", "Ny", "dx", "dy", "xf", "yf", "xc", "yc", "p_at", "u_at", "v_at")
TOL = 1e-12


def _uniform_axis(name, f, c, n, length, d, problems):
    """Rectangular + uniform: faces f from 0 to length with constant spacing d;
    centres c halfway between faces."""
    if f.shape != (n + 1,):
        problems.append(f"{name}f has shape {f.shape}, expected ({n + 1},)")
        return
    if c.shape != (n,):
        problems.append(f"{name}c has shape {c.shape}, expected ({n},)")
        return
    scale = max(1.0, length)
    if abs(d - length / n) > TOL * scale:
        problems.append(f"d{name} = {d!r}, expected {length}/{n} = {length / n!r}")
    if abs(f[0]) > TOL * scale:
        problems.append(f"{name}f[0] = {f[0]!r}, expected 0")
    if abs(f[-1] - length) > TOL * scale:
        problems.append(f"{name}f[-1] = {f[-1]!r}, expected {length}")
    df = np.diff(f)
    if np.max(np.abs(df - length / n)) > 1e-10 * scale:
        problems.append(f"{name}f is not uniform with spacing {length}/{n}: "
                        f"spacings in [{df.min()!r}, {df.max()!r}]")
    mid = 0.5 * (f[:-1] + f[1:])
    if np.max(np.abs(c - mid)) > 1e-10 * scale:
        problems.append(f"{name}c are not the midpoints of {name}f "
                        f"(max offset {np.max(np.abs(c - mid)):.3g})")


def _location(g, var, want_x, want_y, wx, wy, problems):
    """Staggered: each variable sits at the agreed (x, y) points."""
    lx, ly = (np.asarray(a, float) for a in g[f"{var}_at"])
    for axis, got, want, wname in (("x", lx, want_x, wx), ("y", ly, want_y, wy)):
        if got.shape != want.shape or not np.allclose(got, want, atol=TOL, rtol=0):
            problems.append(f"{var} {axis}-locations are not {wname}")


def check_grid(g: dict, N: int, aspect: float = 1.0) -> list[str]:
    missing = [k for k in KEYS if k not in g]
    if missing:
        return [f"missing key {k!r}" for k in missing]

    problems: list[str] = []
    if g["Nx"] != N:
        problems.append(f"Nx = {g['Nx']}, expected N = {N}")
    if g["Ny"] != round(N * aspect):
        problems.append(f"Ny = {g['Ny']}, expected round(N * aspect) = {round(N * aspect)}")
    if problems:
        return problems

    xf, yf, xc, yc = (np.asarray(g[k], float) for k in ("xf", "yf", "xc", "yc"))
    _uniform_axis("x", xf, xc, g["Nx"], 1.0, float(g["dx"]), problems)
    _uniform_axis("y", yf, yc, g["Ny"], float(aspect), float(g["dy"]), problems)
    if problems:
        return problems

    _location(g, "p", xc, yc, "xc", "yc", problems)
    _location(g, "u", xf, yc, "xf", "yc", problems)
    _location(g, "v", xc, yf, "xc", "yf", problems)
    return problems


def field_shapes(g: dict) -> dict:
    """(Ny, Nx)-ordered array shapes implied by the variable locations."""
    return {var: (len(g[f"{var}_at"][1]), len(g[f"{var}_at"][0])) for var in ("p", "u", "v")}
