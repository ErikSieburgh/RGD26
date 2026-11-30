"""Level 2: the spatial discretization on the uniform staggered (MAC) grid.

    Scheme              stencil widths, i.e. the order of accuracy
    AxisOperators       the 1D matrices of one axis (centres <-> faces)
    StaggeredOperators  the 2D operators of the Navier-Stokes equations

Locations (see grid.py): p at (xc, yc), u at (xf, yc), v at (xc, yf). Arrays are
indexed [j, i], walls included, no ghost cells. Signs: advection is +(u.grad)u,
diffusion is the plain Laplacian (no 1/Re).

Walls: rows next to a wall use one-sided stencils (chosen in stencils.py), and
the pressure Laplacian ignores the wall-normal gradient (see pressure_laplacian).
How the no-slip and lid conditions enter is NOT decided yet; it belongs in
stencils.stencil_window and StaggeredOperators._wall_normal_zeroed, not in the API.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from .ops1d import along_x, along_y, matrix_1d


@dataclass(frozen=True)
class Scheme:
    """Stencil widths (number of nodes) per kind of 1D operator."""
    interp: int        # interpolation centres <-> faces
    stag_deriv: int    # first derivative centres <-> faces
    deriv: int         # first derivative on the same points
    deriv2: int        # second derivative on the same points

    @classmethod
    def fourth(cls) -> "Scheme":
        """4th order in the interior (symmetric stencils)."""
        return cls(interp=4, stag_deriv=4, deriv=5, deriv2=5)

    @classmethod
    def second(cls) -> "Scheme":
        """2nd order in the interior; for cross-checks of the order tests."""
        return cls(interp=2, stag_deriv=2, deriv=3, deriv2=3)


class AxisOperators:
    """1D operators along one axis, between cell centres c and faces f (walls included).

    Names read source-to-destination: I_cf interpolates centres to faces,
    D_fc differentiates face values to centres, D2_ff is d2/dx2 on faces, etc.
    """

    def __init__(self, c, f, scheme: Scheme):
        self.c, self.f = np.asarray(c, float), np.asarray(f, float)
        s = scheme
        self.I_cf = matrix_1d(self.c, self.f, 0, s.interp)
        self.I_fc = matrix_1d(self.f, self.c, 0, s.interp)
        self.D_cf = matrix_1d(self.c, self.f, 1, s.stag_deriv)
        self.D_fc = matrix_1d(self.f, self.c, 1, s.stag_deriv)
        self.D_cc = matrix_1d(self.c, self.c, 1, s.deriv)
        self.D_ff = matrix_1d(self.f, self.f, 1, s.deriv)
        self.D2_cc = matrix_1d(self.c, self.c, 2, s.deriv2)
        self.D2_ff = matrix_1d(self.f, self.f, 2, s.deriv2)


class StaggeredOperators:
    """Discrete advection, diffusion, gradient, divergence and pressure Laplacian
    for one grid (a dict from cavity.grid.make_grid)."""

    def __init__(self, g: dict, scheme: Scheme | None = None):
        self.scheme = scheme or Scheme.fourth()
        self.Nx, self.Ny = int(g["Nx"]), int(g["Ny"])
        self.x = AxisOperators(g["xc"], g["xf"], self.scheme)
        self.y = AxisOperators(g["yc"], g["yf"], self.scheme)
        self.shape_p = (self.Ny, self.Nx)
        self.shape_u = (self.Ny, self.Nx + 1)
        self.shape_v = (self.Ny + 1, self.Nx)

    # -- momentum terms -------------------------------------------------------

    def advection(self, u, v):
        """(u.grad)u at u-points and (u.grad)v at v-points, convective form."""
        u, v = self._velocity(u, v)
        X, Y = self.x, self.y
        v_at_u = along_y(Y.I_fc, along_x(X.I_cf, v))
        u_at_v = along_y(Y.I_cf, along_x(X.I_fc, u))
        Au = u * along_x(X.D_ff, u) + v_at_u * along_y(Y.D_cc, u)
        Av = u_at_v * along_x(X.D_cc, v) + v * along_y(Y.D_ff, v)
        return Au, Av

    def diffusion(self, u, v):
        """Laplacian of u at u-points and of v at v-points."""
        u, v = self._velocity(u, v)
        X, Y = self.x, self.y
        Lu = along_x(X.D2_ff, u) + along_y(Y.D2_cc, u)
        Lv = along_x(X.D2_cc, v) + along_y(Y.D2_ff, v)
        return Lu, Lv

    # -- pressure and continuity ----------------------------------------------

    def gradient(self, p):
        """dp/dx at u-points (Ny, Nx+1) and dp/dy at v-points (Ny+1, Nx)."""
        p = self._field(p, self.shape_p, "p")
        return along_x(self.x.D_cf, p), along_y(self.y.D_cf, p)

    def divergence(self, u, v):
        """du/dx + dv/dy at cell centres, (Ny, Nx)."""
        u, v = self._velocity(u, v)
        return along_x(self.x.D_fc, u) + along_y(self.y.D_fc, v)

    def pressure_laplacian(self, p):
        """The operator of the pressure equation: divergence(gradient(p)) with the
        wall-normal gradient set to zero, because the velocity on the walls is fixed
        by the boundary condition and is not corrected by the pressure. Equal to
        divergence(gradient(p)) away from the walls."""
        Gx, Gy = self.gradient(p)
        return self.divergence(*self._wall_normal_zeroed(Gx, Gy))

    def pressure_laplacian_matrix(self) -> sp.csr_matrix:
        """pressure_laplacian as a sparse (Nx*Ny, Nx*Ny) matrix acting on p.ravel()."""
        X, Y = self.x, self.y
        Lx = X.D_fc @ self._interior_faces(self.Nx + 1) @ X.D_cf
        Ly = Y.D_fc @ self._interior_faces(self.Ny + 1) @ Y.D_cf
        return (sp.kron(sp.identity(self.Ny), Lx) + sp.kron(Ly, sp.identity(self.Nx))).tocsr()

    # -- helpers --------------------------------------------------------------

    @staticmethod
    def _wall_normal_zeroed(Gx, Gy):
        Gx, Gy = Gx.copy(), Gy.copy()
        Gx[:, [0, -1]] = 0.0
        Gy[[0, -1], :] = 0.0
        return Gx, Gy

    @staticmethod
    def _interior_faces(n_faces: int) -> sp.dia_matrix:
        keep = np.ones(n_faces)
        keep[[0, -1]] = 0.0
        return sp.diags(keep)

    def _velocity(self, u, v):
        return self._field(u, self.shape_u, "u"), self._field(v, self.shape_v, "v")

    @staticmethod
    def _field(a, shape, name):
        a = np.asarray(a, dtype=float)
        if a.shape != shape:
            raise ValueError(f"{name} must have shape {shape}, got {a.shape}")
        return a
