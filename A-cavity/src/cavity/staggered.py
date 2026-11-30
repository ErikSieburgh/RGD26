"""Level 2: discrete calculus on the uniform staggered (MAC) grid. No physics.

    Scheme          stencil widths, i.e. the order of accuracy
    Discretization  interpolation and derivatives between the grid locations

Locations (see grid.py), as (x points, y points):

    "p"  cell centres         (xc, yc)  -> array (Ny, Nx)
    "u"  vertical faces       (xf, yc)  -> array (Ny, Nx+1)
    "v"  horizontal faces     (xc, yf)  -> array (Ny+1, Nx)

Every operation maps a field at one location to another location, e.g.
interp(v, "v", "u") gives v at the u-points, ddx(p, "p", "u") gives dp/dx there.
Arrays are indexed [j, i], walls included, no ghost cells.

Walls: no boundary condition is applied here. Rows next to a wall use one-sided
stencils (chosen in stencils.stencil_window) only so that every output is finite.
Exception: the first derivative from faces to centres (used by the divergence) is
in flux form (ops1d.conservative_derivative_1d), so that its sum over the cells is
exactly the net wall flux (discrete mass conservation). How no-slip and the lid
enter is NOT decided yet (open group decision).

`operator(src, dst, mx, my)` gives the same operation as a sparse matrix acting
on the raveled field (row-major, [j, i]), for assembling linear systems.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from .ops1d import along_x, along_y, conservative_derivative_1d, matrix_1d

# For each location: which 1D point set ("c" centres, "f" faces) along x and along y.
POINTS = {"p": ("c", "c"), "u": ("f", "c"), "v": ("c", "f")}


@dataclass(frozen=True)
class Scheme:
    """Stencil widths (number of nodes) per kind of 1D operation."""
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

    def width(self, m: int, same_points: bool) -> int:
        """Stencil width of the m-th derivative between two 1D point sets."""
        if m == 0 and not same_points:
            return self.interp
        if m == 1:
            return self.deriv if same_points else self.stag_deriv
        if m == 2 and same_points:
            return self.deriv2
        raise ValueError(f"no stencil for derivative {m} "
                         f"({'same' if same_points else 'staggered'} points)")


class Discretization:
    """Interpolation and derivatives between the locations p, u, v of one grid
    (a dict from cavity.grid.make_grid). The 1D matrices are built on first use."""

    def __init__(self, g: dict, scheme: Scheme | None = None):
        self.scheme = scheme or Scheme.fourth()
        Nx, Ny = int(g["Nx"]), int(g["Ny"])
        self.shape = {"p": (Ny, Nx), "u": (Ny, Nx + 1), "v": (Ny + 1, Nx)}
        self._points = {"x": {"c": np.asarray(g["xc"], float), "f": np.asarray(g["xf"], float)},
                        "y": {"c": np.asarray(g["yc"], float), "f": np.asarray(g["yf"], float)}}
        self._matrices = {}

    # -- the operations -------------------------------------------------------

    def interp(self, f, src: str, dst: str) -> np.ndarray:
        """f at location src, interpolated to location dst."""
        return self.apply(f, src, dst)

    def ddx(self, f, src: str, dst: str) -> np.ndarray:
        return self.apply(f, src, dst, mx=1)

    def ddy(self, f, src: str, dst: str) -> np.ndarray:
        return self.apply(f, src, dst, my=1)

    def d2dx2(self, f, src: str, dst: str) -> np.ndarray:
        return self.apply(f, src, dst, mx=2)

    def d2dy2(self, f, src: str, dst: str) -> np.ndarray:
        return self.apply(f, src, dst, my=2)

    def apply(self, f, src: str, dst: str, mx: int = 0, my: int = 0) -> np.ndarray:
        """d^mx/dx^mx d^my/dy^my of f, from location src to location dst. Along
        each axis: the derivative if requested, else interpolation if the point
        sets differ, else nothing."""
        f = self.field(f, src)
        (sx, sy), (tx, ty) = POINTS[src], POINTS[dst]
        if mx or sx != tx:
            f = along_x(self._matrix("x", sx, tx, mx), f)
        if my or sy != ty:
            f = along_y(self._matrix("y", sy, ty, my), f)
        return f

    def operator(self, src: str, dst: str, mx: int = 0, my: int = 0) -> sp.csr_matrix:
        """apply(., src, dst, mx, my) as a sparse matrix (size of dst, size of src)
        acting on fields raveled row-major ([j, i], i fastest)."""
        (sx, sy), (tx, ty) = POINTS[src], POINTS[dst]
        Ny, Nx = self.shape[src]
        M = sp.identity(Nx * Ny, format="csr")
        if mx or sx != tx:
            Mx = self._matrix("x", sx, tx, mx)
            M = sp.kron(sp.identity(Ny), Mx, format="csr") @ M
            Nx = Mx.shape[0]
        if my or sy != ty:
            My = self._matrix("y", sy, ty, my)
            M = sp.kron(My, sp.identity(Nx), format="csr") @ M
        return M.tocsr()

    def field(self, f, loc: str) -> np.ndarray:
        """f as a float array, checked to have the shape of location loc."""
        f = np.asarray(f, dtype=float)
        if f.shape != self.shape[loc]:
            raise ValueError(f"field at {loc!r} must have shape {self.shape[loc]}, got {f.shape}")
        return f

    # -- helpers --------------------------------------------------------------

    def _matrix(self, axis: str, src: str, dst: str, m: int):
        key = (axis, src, dst, m)
        if key not in self._matrices:
            pts = self._points[axis]
            width = self.scheme.width(m, same_points=src == dst)
            if m == 1 and (src, dst) == ("f", "c"):
                self._matrices[key] = conservative_derivative_1d(pts["f"], width)
            else:
                self._matrices[key] = matrix_1d(pts[src], pts[dst], m, width)
        return self._matrices[key]
