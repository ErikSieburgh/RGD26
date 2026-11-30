"""Verifier's own 2nd-order MAC pressure solve and projection, used ONLY to test
the checks in pressure_checks.py (test the test before testing the solver).
Written from textbook MAC formulas; independent of src/cavity/.

Same interface as the proposed cavity.pressure / cavity.operators functions:
    make_grid(N, aspect) -> dict   (keys as in grid_checks.py)
    gradient(g, p) -> (Gx, Gy)     wall faces EXTRAPOLATED (like a plain stencil would)
    divergence(g, u, v) -> D       conservative 2nd-order
    pressure_laplacian(g, p)       D(G0 p), G0 = gradient with wall faces set to 0 (Neumann)
    solve_pressure(g, rhs) -> p    mean(p) = 0; the constant (incompatible) part of rhs is removed
    project(g, u, v) -> (u, v, p)

BROKEN variants (for checking that the checks catch the reviewer's finding 1):
    broken_pressure_laplacian      D(G p) with the extrapolated wall-face gradient
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla



def make_grid(N: int, aspect: float = 1.0) -> dict:
    Nx, Ny = N, int(round(N * aspect))
    dx, dy = 1.0 / Nx, aspect / Ny
    xf, yf = np.linspace(0, 1, Nx + 1), np.linspace(0, aspect, Ny + 1)
    xc, yc = 0.5 * (xf[:-1] + xf[1:]), 0.5 * (yf[:-1] + yf[1:])
    return {"Nx": Nx, "Ny": Ny, "dx": dx, "dy": dy, "xf": xf, "yf": yf, "xc": xc, "yc": yc,
            "p_at": (xc, yc), "u_at": (xf, yc), "v_at": (xc, yf)}


def gradient(g, p):
    p = np.asarray(p, float)
    Gx = np.empty((g["Ny"], g["Nx"] + 1))
    Gy = np.empty((g["Ny"] + 1, g["Nx"]))
    Gx[:, 1:-1] = (p[:, 1:] - p[:, :-1]) / g["dx"]
    Gy[1:-1, :] = (p[1:, :] - p[:-1, :]) / g["dy"]
    Gx[:, 0], Gx[:, -1] = Gx[:, 1], Gx[:, -2]          # extrapolated: no wall condition
    Gy[0, :], Gy[-1, :] = Gy[1, :], Gy[-2, :]
    return Gx, Gy


def divergence(g, u, v):
    return (np.diff(u, axis=1) / g["dx"]) + (np.diff(v, axis=0) / g["dy"])


def _neumann_gradient(g, p):
    Gx, Gy = gradient(g, p)
    Gx[:, [0, -1]] = 0.0
    Gy[[0, -1], :] = 0.0
    return Gx, Gy


def pressure_laplacian(g, p):
    return divergence(g, *_neumann_gradient(g, p))


def broken_pressure_laplacian(g, p):
    return divergence(g, *gradient(g, p))


def _matrix(g):
    def lap1d(n, h):
        main = -2.0 * np.ones(n)
        main[0] = main[-1] = -1.0                       # Neumann: wall flux off
        return sp.diags([np.ones(n - 1), main, np.ones(n - 1)], [-1, 0, 1]) / h**2
    Nx, Ny = g["Nx"], g["Ny"]
    return (sp.kron(sp.identity(Ny), lap1d(Nx, g["dx"]))
            + sp.kron(lap1d(Ny, g["dy"]), sp.identity(Nx))).tocsr()


def solve_pressure(g, rhs):
    """Bordered system [A 1; 1^T 0][p; lam] = [rhs; 0]: mean(p) = 0, and lam is
    the part of rhs outside the range of A (A symmetric: left null vector = 1)."""
    A = _matrix(g)
    n = A.shape[0]
    one = sp.csr_matrix(np.ones((n, 1)))
    M = sp.bmat([[A, one], [one.T, None]]).tocsc()
    b = np.concatenate([np.asarray(rhs, float).ravel(), [0.0]])
    sol = spla.spsolve(M, b)
    return sol[:-1].reshape(g["Ny"], g["Nx"])


def project(g, u, v):
    p = solve_pressure(g, divergence(g, u, v))
    Gx, Gy = gradient(g, p)
    u, v = np.array(u, float), np.array(v, float)
    u[:, 1:-1] -= Gx[:, 1:-1]
    v[1:-1, :] -= Gy[1:-1, :]
    return u, v, p
