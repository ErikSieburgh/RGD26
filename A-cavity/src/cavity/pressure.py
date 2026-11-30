"""Pressure solve and projection, in the interface proposed by the verifier
(tests/pressure_checks.py):

    solve_pressure(g, rhs) -> p      pressure_laplacian(g, p) = rhs, mean(p) = 0
    project(g, u, v) -> (u, v, p)    u - dp/dx, v - dp/dy on interior faces,
                                     p = solve_pressure(g, divergence(g, u, v));
                                     wall faces unchanged

The pressure operator is operators.pressure_laplacian (Neumann: the wall-face
gradient never acts), assembled as a sparse matrix. Its null space is the
constants. Because the divergence is conservative (sum over the cells = net wall
flux, which the wall-face mask removes), its left null vector is also constant:
a right-hand side is compatible exactly when its sum is zero.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .operators import discretization, divergence, gradient


def pressure_matrix(g: dict) -> sp.csr_matrix:
    """operators.pressure_laplacian as a sparse (Nx*Ny, Nx*Ny) matrix on p raveled
    row-major: divergence @ (wall faces off) @ gradient."""
    d = discretization(g)
    Nx, Ny = int(g["Nx"]), int(g["Ny"])
    G = sp.vstack([d.operator("p", "u", mx=1), d.operator("p", "v", my=1)])
    D = sp.hstack([d.operator("u", "p", mx=1), d.operator("v", "p", my=1)])
    off_u = np.ones((Ny, Nx + 1))
    off_u[:, [0, -1]] = 0.0
    off_v = np.ones((Ny + 1, Nx))
    off_v[[0, -1], :] = 0.0
    Z = sp.diags(np.concatenate([off_u.ravel(), off_v.ravel()]))
    return (D @ Z @ G).tocsr()


def solve_pressure(g: dict, rhs) -> np.ndarray:
    """p (Ny, Nx) with pressure_laplacian(g, p) = rhs and mean(p) = 0.

    Bordered system [A 1; 1^T 0] [p; lam] = [rhs; 0]: the last row fixes the mean,
    and lam takes up the component of rhs along the left null vector (constant),
    i.e. exactly the incompatible part of rhs. Never raises on an incompatible rhs.
    """
    Nx, Ny = int(g["Nx"]), int(g["Ny"])
    rhs = np.asarray(rhs, dtype=float)
    if rhs.shape != (Ny, Nx):
        raise ValueError(f"rhs must have shape {(Ny, Nx)}, got {rhs.shape}")
    A = pressure_matrix(g)
    one = sp.csr_matrix(np.ones((Nx * Ny, 1)))
    M = sp.bmat([[A, one], [one.T, None]], format="csc")
    sol = spla.spsolve(M, np.concatenate([rhs.ravel(), [0.0]]))
    p = sol[:-1].reshape(Ny, Nx)
    return p - p.mean()


def project(g: dict, u, v):
    """(u, v, p): the velocity minus the pressure gradient on interior faces, so
    that divergence(g, u, v) = 0 in every cell; wall faces returned unchanged."""
    u = np.array(u, dtype=float)
    v = np.array(v, dtype=float)
    p = solve_pressure(g, divergence(g, u, v))
    Gx, Gy = gradient(g, p)
    u[:, 1:-1] -= Gx[:, 1:-1]
    v[1:-1, :] -= Gy[1:-1, :]
    return u, v, p
