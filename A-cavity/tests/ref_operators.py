"""The verifier's own interior operators on the staggered grid, 2nd and 4th order.
Used only to show that the order checks can tell them apart. NOT the solver's.

Values where the stencil does not fit (near the walls) are NaN.
"""
import numpy as np


def _along(f, axis, fn):
    return np.moveaxis(fn(np.moveaxis(np.asarray(f, float), axis, 0)), 0, axis)


def _empty(n, rest):
    return np.full((n,) + rest, np.nan)


# ---- 1-D stencils along axis 0 ----
def _d1_2(f, h):
    o = _empty(f.shape[0], f.shape[1:]); o[1:-1] = (f[2:] - f[:-2]) / (2 * h); return o


def _d2_2(f, h):
    o = _empty(f.shape[0], f.shape[1:]); o[1:-1] = (f[2:] - 2 * f[1:-1] + f[:-2]) / h ** 2; return o


def _f2c_2(f):            # faces (n+1) -> centres (n)
    return 0.5 * (f[:-1] + f[1:])


def _c2f_2(f):            # centres (n) -> faces (n+1)
    o = _empty(f.shape[0] + 1, f.shape[1:]); o[1:-1] = 0.5 * (f[:-1] + f[1:]); return o


def _d1_4(f, h):
    o = _empty(f.shape[0], f.shape[1:])
    o[2:-2] = (-f[4:] + 8 * f[3:-1] - 8 * f[1:-3] + f[:-4]) / (12 * h)
    return o


def _d2_4(f, h):
    o = _empty(f.shape[0], f.shape[1:])
    o[2:-2] = (-f[4:] + 16 * f[3:-1] - 30 * f[2:-2] + 16 * f[1:-3] - f[:-4]) / (12 * h ** 2)
    return o


def _f2c_4(f):
    o = _empty(f.shape[0] - 1, f.shape[1:])
    o[1:-1] = (9 * (f[1:-2] + f[2:-1]) - (f[:-3] + f[3:])) / 16
    return o


def _c2f_4(f):
    o = _empty(f.shape[0] + 1, f.shape[1:])
    o[2:-2] = (9 * (f[1:-2] + f[2:-1]) - (f[:-3] + f[3:])) / 16
    return o


STENCILS = {2: (_d1_2, _d2_2, _f2c_2, _c2f_2), 4: (_d1_4, _d2_4, _f2c_4, _c2f_4)}


def make_operators(order=4, interp_order=None, drop_v_duy=False):
    """Return (advection, diffusion). `interp_order` and `drop_v_duy` plant
    deliberate errors, for testing the checks."""
    d1, d2, _, _ = STENCILS[order]
    _, _, f2c, c2f = STENCILS[interp_order or order]

    def advection(g, u, v):
        dx, dy = g["dx"], g["dy"]
        ux = _along(u, 1, lambda f: d1(f, dx))
        uy = _along(u, 0, lambda f: d1(f, dy))
        v_u = _along(_along(v, 0, f2c), 1, c2f)       # v at u-points
        Au = u * ux + (0.0 if drop_v_duy else v_u * uy)
        vx = _along(v, 1, lambda f: d1(f, dx))
        vy = _along(v, 0, lambda f: d1(f, dy))
        u_v = _along(_along(u, 0, c2f), 1, f2c)       # u at v-points
        Av = u_v * vx + v * vy
        return Au, Av

    def diffusion(g, u, v):
        dx, dy = g["dx"], g["dy"]
        lap = lambda f: _along(f, 1, lambda s: d2(s, dx)) + _along(f, 0, lambda s: d2(s, dy))
        return lap(u), lap(v)

    return advection, diffusion
