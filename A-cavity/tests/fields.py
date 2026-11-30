"""Analytical velocity fields for testing the harness (no solver involved).

psi(x, y) = -A * X^a (1-X)^b * Y^c (1-Y)^d,   X = x, Y = y / H (H = aspect)
u = dpsi/dy, v = -dpsi/dx  (exactly divergence-free, psi = 0 on all walls,
u = v = 0 on all walls since every exponent is >= 2).

The minimum of psi is at X = a/(a+b), Y = c/(c+d), so with (a,b,c,d) = (2,3,3,2)
the vortex centre is at (0.4, 0.6 H): off the grid nodes for N = 32 and 64.
"""
import numpy as np


def poly_field(N: int, aspect: float = 1.0, a=2, b=3, c=3, d=2, A=1000.0,
               lid: bool = False) -> dict:
    H = aspect
    x = np.linspace(0.0, 1.0, N + 1)
    y = np.linspace(0.0, H, int(round(N * H)) + 1)
    X, Y = np.meshgrid(x, y / H)  # shape (Ny, Nx)

    f = X ** a * (1 - X) ** b
    fp = a * X ** (a - 1) * (1 - X) ** b - b * X ** a * (1 - X) ** (b - 1)
    g = Y ** c * (1 - Y) ** d
    gp = c * Y ** (c - 1) * (1 - Y) ** d - d * Y ** c * (1 - Y) ** (d - 1)

    psi = -A * f * g
    u = -A * f * gp / H          # dpsi/dy, with dY/dy = 1/H
    v = A * fp * g               # -dpsi/dx
    if lid:
        u = u.copy()
        u[-1, 1:-1] = 1.0
    return {"x": x, "y": y, "u": u, "v": v, "psi": psi,
            "info": {"iterations": 0, "residual": 0.0, "runtime": 0.0}}


def centre(a=2, b=3, c=3, d=2, aspect=1.0, A=1000.0):
    """Exact (x, y, psi_min) of poly_field."""
    X, Y = a / (a + b), c / (c + d)
    psi = -A * X ** a * (1 - X) ** b * Y ** c * (1 - Y) ** d
    return X, Y * aspect, psi


def u_exact(x0, y, aspect=1.0, a=2, b=3, c=3, d=2, A=1000.0):
    Y = np.asarray(y) / aspect
    f = x0 ** a * (1 - x0) ** b
    gp = c * Y ** (c - 1) * (1 - Y) ** d - d * Y ** c * (1 - Y) ** (d - 1)
    return -A * f * gp / aspect


def v_exact(x, y0, aspect=1.0, a=2, b=3, c=3, d=2, A=1000.0):
    X = np.asarray(x)
    Y = y0 / aspect
    fp = a * X ** (a - 1) * (1 - X) ** b - b * X ** a * (1 - X) ** (b - 1)
    return A * fp * Y ** c * (1 - Y) ** d
