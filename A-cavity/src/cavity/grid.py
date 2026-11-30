"""Uniform staggered (MAC) grid on the rectangle [0, 1] x [0, aspect].

Interface as proposed by the verifier in tests/grid_checks.py:

    Nx, Ny  : number of cells; Nx = N, Ny = round(N * aspect)
    dx, dy  : cell size; dx = 1 / Nx, dy = aspect / Ny
    xf, yf  : cell faces, walls included, shapes (Nx+1,), (Ny+1,)
    xc, yc  : cell centres, shapes (Nx,), (Ny,)
    p_at = (xc, yc)  pressure at cell centres      -> p array (Ny, Nx)
    u_at = (xf, yc)  u on vertical faces           -> u array (Ny, Nx+1)
    v_at = (xc, yf)  v on horizontal faces         -> v array (Ny+1, Nx)

Arrays are indexed [j, i] with j along y and i along x. If N * aspect is not an
integer, Ny is rounded and dy differs slightly from dx; the depth stays exactly
`aspect`.
"""
from __future__ import annotations

import numpy as np


def make_grid(N: int, aspect: float = 1.0) -> dict:
    if int(N) != N or N < 1:
        raise ValueError(f"N must be a positive integer, got {N!r}")
    if not aspect > 0:
        raise ValueError(f"aspect must be positive, got {aspect!r}")
    Nx = int(N)
    Ny = int(round(Nx * aspect))
    if Ny < 1:
        raise ValueError(f"N * aspect = {Nx * aspect} gives no cells in y")

    dx = 1.0 / Nx
    dy = aspect / Ny
    xf = np.linspace(0.0, 1.0, Nx + 1)
    yf = np.linspace(0.0, aspect, Ny + 1)
    xc = (np.arange(Nx) + 0.5) * dx
    yc = (np.arange(Ny) + 0.5) * dy

    return {
        "Nx": Nx, "Ny": Ny, "dx": dx, "dy": dy,
        "xf": xf, "yf": yf, "xc": xc, "yc": yc,
        "p_at": (xc, yc), "u_at": (xf, yc), "v_at": (xc, yf),
    }
