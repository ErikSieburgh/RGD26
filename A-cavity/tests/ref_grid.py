"""The verifier's own minimal staggered grid, written from the PROPOSED interface
in grid_checks.py. Used only to show that the grid checks accept a correct grid
and reject broken ones. It is NOT the solver's grid.
"""
import numpy as np


def ref_grid(N: int, aspect: float = 1.0) -> dict:
    Nx, Ny = N, round(N * aspect)
    xf = np.linspace(0.0, 1.0, Nx + 1)
    yf = np.linspace(0.0, aspect, Ny + 1)
    xc = 0.5 * (xf[:-1] + xf[1:])
    yc = 0.5 * (yf[:-1] + yf[1:])
    return {"Nx": Nx, "Ny": Ny, "dx": 1.0 / Nx, "dy": aspect / Ny,
            "xf": xf, "yf": yf, "xc": xc, "yc": yc,
            "p_at": (xc, yc), "u_at": (xf, yc), "v_at": (xc, yf)}
