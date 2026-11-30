"""Verifier's own 2nd-order MAC advection and diffusion WITH wall closures, used
ONLY to test the checks in wall_checks.py (test the test before testing the
solver). Textbook formulas; independent of src/cavity/.

Interface as proposed for milestone 3b:
    advection(g, u, v, *, lid=None) -> (Au, Av)    convective form, u.grad u
    diffusion(g, u, v, *, lid=None) -> (Lu, Lv)
Outputs are filled on interior faces only (wall faces 0).

Near-wall rows with lid given: wall-inclusive 3-point stencils on the nodes
{wall at distance h/2, first node, second node}:
    f''(0) ~ (8/3 f_w - 4 f_0 + 4/3 f_1) / h^2       O(h)   (wall at -h/2, node at +h)
    f'(0)  ~ (-4/3 f_w + f_0 + 1/3 f_1) / h          O(h^2)
lid=None: one-sided extrapolation from the interior (the walls are ignored).

BROKEN variants (each must be caught by at least one check):
    LinearGhost   ghost value 2 f_w - f_0 with the central stencils: O(1) local
                  error in the second derivative (caught by near_wall_orders)
    IgnoresLid    the top wall value is always 0 (caught by check_lid_locality)
    WrongSign     the top wall value is -U (caught by check_lid_sign)
    Leaky         lid=U adds 1e-6 U everywhere (caught by check_interior_unchanged)
"""
from __future__ import annotations

import numpy as np


class Reference:
    mode = "wall"          # how the near-wall rows use the wall value

    def top_value(self, lid):
        return lid

    # 1D closures along axis 0 of f (rows = nodes; wall values w_lo, w_hi, or None)
    def d2(self, f, h, w_lo, w_hi):
        out = np.empty_like(f)
        out[1:-1] = (f[2:] - 2 * f[1:-1] + f[:-2]) / h**2
        for i, j, w in ((0, 1, w_lo), (-1, -2, w_hi)):
            if w is None:
                k = 2 if i == 0 else -3
                out[i] = (f[i] - 2 * f[j] + f[k]) / h**2
            elif self.mode == "ghost":
                out[i] = (f[j] - 3 * f[i] + 2 * w) / h**2
            else:
                out[i] = (8 / 3 * w - 4 * f[i] + 4 / 3 * f[j]) / h**2
        return out

    def d1(self, f, h, w_lo, w_hi):
        out = np.empty_like(f)
        out[1:-1] = (f[2:] - f[:-2]) / (2 * h)
        for i, j, w, sgn in ((0, 1, w_lo, 1), (-1, -2, w_hi, -1)):
            k = 2 if i == 0 else -3
            if w is None:
                out[i] = sgn * (-3 * f[i] + 4 * f[j] - f[k]) / (2 * h)
            elif self.mode == "ghost":
                out[i] = sgn * (f[j] - (2 * w - f[i])) / (2 * h)
            else:
                out[i] = sgn * (-4 / 3 * w + f[i] + f[j] / 3) / h
        return out

    def _walls(self, lid):
        if lid is None:
            return None, None, None
        return 0.0, self.top_value(lid), 0.0     # u at y=0, u at y=H, v at x=0,1

    def leak(self, lid):
        return 0.0

    def diffusion(self, g, u, v, *, lid=None):
        u, v = np.asarray(u, float), np.asarray(v, float)
        dx, dy = g["dx"], g["dy"]
        ub, ut, vw = self._walls(lid)
        Lu, Lv = np.zeros_like(u), np.zeros_like(v)
        Lu[:, 1:-1] = ((u[:, 2:] - 2 * u[:, 1:-1] + u[:, :-2]) / dx**2
                       + self.d2(u, dy, ub, ut)[:, 1:-1])
        Lv[1:-1, :] = ((v[2:, :] - 2 * v[1:-1, :] + v[:-2, :]) / dy**2
                       + self.d2(v.T, dx, vw, vw).T[1:-1, :])
        e = self.leak(lid)
        return Lu + e, Lv + e

    def advection(self, g, u, v, *, lid=None):
        u, v = np.asarray(u, float), np.asarray(v, float)
        dx, dy = g["dx"], g["dy"]
        ub, ut, vw = self._walls(lid)
        Au, Av = np.zeros_like(u), np.zeros_like(v)
        vbar = 0.25 * (v[:-1, :-1] + v[:-1, 1:] + v[1:, :-1] + v[1:, 1:])   # at u[:, 1:-1]
        ubar = 0.25 * (u[:-1, :-1] + u[:-1, 1:] + u[1:, :-1] + u[1:, 1:])   # at v[1:-1, :]
        ux = (u[:, 2:] - u[:, :-2]) / (2 * dx)
        uy = self.d1(u, dy, ub, ut)[:, 1:-1]
        Au[:, 1:-1] = u[:, 1:-1] * ux + vbar * uy
        vx = self.d1(v.T, dx, vw, vw).T[1:-1, :]
        vy = (v[2:, :] - v[:-2, :]) / (2 * dy)
        Av[1:-1, :] = ubar * vx + v[1:-1, :] * vy
        e = self.leak(lid)
        return Au + e, Av + e


class LinearGhost(Reference):
    mode = "ghost"


class IgnoresLid(Reference):
    def top_value(self, lid):
        return 0.0


class WrongSign(Reference):
    def top_value(self, lid):
        return -lid


class Leaky(Reference):
    def leak(self, lid):
        return 0.0 if lid is None else 1e-6 * lid


_ref = Reference()
advection, diffusion = _ref.advection, _ref.diffusion
