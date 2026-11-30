"""Level 3: the public spatial-discretization interface (as proposed by the
verifier in tests/discretization_checks.py).

    advection(g, u, v)       -> (Au, Av)   (u.grad)u at u-points, (u.grad)v at v-points
    diffusion(g, u, v)       -> (Lu, Lv)   laplacian(u), laplacian(v); no 1/Re
    gradient(g, p)           -> (Gx, Gy)   dp/dx at u-points, dp/dy at v-points
    divergence(g, u, v)      -> D          at cell centres, (Ny, Nx)
    pressure_laplacian(g, p) -> L          the pressure-equation operator, (Ny, Nx)

g is the dict from cavity.grid.make_grid; u (Ny, Nx+1), v (Ny+1, Nx), p (Ny, Nx).
Fourth order away from the walls. Each function delegates to a StaggeredOperators
built once per grid (see staggered.py for the numerics).
"""
from __future__ import annotations

from .staggered import Scheme, StaggeredOperators

_cache: dict[tuple, StaggeredOperators] = {}


def operators_for(g: dict) -> StaggeredOperators:
    """The (cached) 4th-order operators of grid g."""
    key = (int(g["Nx"]), int(g["Ny"]), float(g["dx"]), float(g["dy"]))
    if key not in _cache:
        _cache[key] = StaggeredOperators(g, Scheme.fourth())
    return _cache[key]


def advection(g, u, v):
    return operators_for(g).advection(u, v)


def diffusion(g, u, v):
    return operators_for(g).diffusion(u, v)


def gradient(g, p):
    return operators_for(g).gradient(p)


def divergence(g, u, v):
    return operators_for(g).divergence(u, v)


def pressure_laplacian(g, p):
    return operators_for(g).pressure_laplacian(p)
