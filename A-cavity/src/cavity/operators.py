"""Level 3: the terms of the incompressible Navier-Stokes equations on the
staggered grid, in the interface proposed by the verifier
(tests/discretization_checks.py).

    advection(g, u, v)       -> (Au, Av)   (u.grad)u at u-points, (u.grad)v at v-points
    diffusion(g, u, v)       -> (Lu, Lv)   laplacian(u), laplacian(v); no 1/Re
    gradient(g, p)           -> (Gx, Gy)   dp/dx at u-points, dp/dy at v-points
    divergence(g, u, v)      -> D          at cell centres, (Ny, Nx)
    pressure_laplacian(g, p) -> L          the pressure-equation operator, (Ny, Nx)

g is the dict from cavity.grid.make_grid; u (Ny, Nx+1), v (Ny+1, Nx), p (Ny, Nx).
Fourth order away from the walls. The divergence is conservative; the pressure
operator has the Neumann wall condition; no other boundary conditions are applied
(see staggered.py). The optional keyword `scheme` (staggered.Scheme) changes the order,
for cross-checks only.

The terms are written with the discrete calculus of staggered.Discretization:
interp(f, src, dst), ddx(f, src, dst), ... map a field between the locations
"p", "u", "v".
"""
from __future__ import annotations

from .staggered import Discretization, Scheme

_cache: dict[tuple, Discretization] = {}


def discretization(g: dict, scheme: Scheme | None = None) -> Discretization:
    """The (cached) Discretization of grid g, 4th order unless `scheme` says otherwise."""
    scheme = scheme or Scheme.fourth()
    key = (int(g["Nx"]), int(g["Ny"]), float(g["dx"]), float(g["dy"]), scheme)
    if key not in _cache:
        _cache[key] = Discretization(g, scheme)
    return _cache[key]


# -- momentum -----------------------------------------------------------------

def advection(g, u, v, *, scheme=None):
    """Convective form: Au = u du/dx + v du/dy at u-points, Av = u dv/dx + v dv/dy
    at v-points; the other velocity component is interpolated to the point."""
    d = discretization(g, scheme)
    u, v = d.field(u, "u"), d.field(v, "v")
    Au = u * d.ddx(u, "u", "u") + d.interp(v, "v", "u") * d.ddy(u, "u", "u")
    Av = d.interp(u, "u", "v") * d.ddx(v, "v", "v") + v * d.ddy(v, "v", "v")
    return Au, Av


def diffusion(g, u, v, *, scheme=None):
    """Laplacian of u at u-points and of v at v-points."""
    d = discretization(g, scheme)
    Lu = d.d2dx2(u, "u", "u") + d.d2dy2(u, "u", "u")
    Lv = d.d2dx2(v, "v", "v") + d.d2dy2(v, "v", "v")
    return Lu, Lv


# -- pressure and continuity --------------------------------------------------

def gradient(g, p, *, scheme=None):
    """dp/dx at u-points (Ny, Nx+1) and dp/dy at v-points (Ny+1, Nx)."""
    d = discretization(g, scheme)
    return d.ddx(p, "p", "u"), d.ddy(p, "p", "v")


def divergence(g, u, v, *, scheme=None):
    """du/dx + dv/dy at cell centres, (Ny, Nx)."""
    d = discretization(g, scheme)
    return d.ddx(u, "u", "p") + d.ddy(v, "v", "p")


def pressure_laplacian(g, p, *, scheme=None):
    """The operator of the pressure equation: divergence(G0 p), where G0 p is
    gradient(p) with the wall-face values set to 0. The normal velocity on the
    walls is prescribed, so a projection never changes it: the wall-face
    gradient does not act (homogeneous Neumann). Then a projection with this
    operator leaves no discrete divergence, and its null space is the constants."""
    Gx, Gy = gradient(g, p, scheme=scheme)
    Gx[:, [0, -1]] = 0.0
    Gy[[0, -1], :] = 0.0
    return divergence(g, Gx, Gy, scheme=scheme)
