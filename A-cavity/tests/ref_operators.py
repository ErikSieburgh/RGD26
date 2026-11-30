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


# ---- derivatives across the stagger ----
def _df2c_2(f, h):        # faces (n+1) -> derivative at centres (n)
    return (f[1:] - f[:-1]) / h


def _dc2f_2(f, h):        # centres (n) -> derivative at faces (n+1)
    o = _empty(f.shape[0] + 1, f.shape[1:]); o[1:-1] = (f[1:] - f[:-1]) / h; return o


def _df2c_4(f, h):
    o = _empty(f.shape[0] - 1, f.shape[1:])
    o[1:-1] = (27 * (f[2:-1] - f[1:-2]) - (f[3:] - f[:-3])) / (24 * h)
    return o


def _dc2f_4(f, h):
    o = _empty(f.shape[0] + 1, f.shape[1:])
    o[2:-2] = (27 * (f[2:-1] - f[1:-2]) - (f[3:] - f[:-3])) / (24 * h)
    return o


STAGGERED_D = {2: (_df2c_2, _dc2f_2), 4: (_df2c_4, _dc2f_4)}


def _spacings(g, swap_dxdy):
    return (g["dy"], g["dx"]) if swap_dxdy else (g["dx"], g["dy"])


def make_pressure_operators(order=4, swap_dxdy=False, compact_laplacian=False):
    """Return (gradient, divergence, pressure_laplacian).
    `swap_dxdy` and `compact_laplacian` plant deliberate errors."""
    df2c, dc2f = STAGGERED_D[order]
    d2 = STENCILS[order][1]

    def gradient(g, p):          # p (Ny, Nx) -> (Ny, Nx+1), (Ny+1, Nx)
        dx, dy = _spacings(g, swap_dxdy)
        return _along(p, 1, lambda f: dc2f(f, dx)), _along(p, 0, lambda f: dc2f(f, dy))

    def divergence(g, u, v):     # -> (Ny, Nx)
        dx, dy = _spacings(g, swap_dxdy)
        return _along(u, 1, lambda f: df2c(f, dx)) + _along(v, 0, lambda f: df2c(f, dy))

    def pressure_laplacian(g, p):
        if compact_laplacian:    # a valid 4th-order Laplacian, but not div(grad)
            dx, dy = g["dx"], g["dy"]
            return _along(p, 1, lambda f: d2(f, dx)) + _along(p, 0, lambda f: d2(f, dy))
        return divergence(g, *gradient(g, p))

    return gradient, divergence, pressure_laplacian


def make_operators(order=4, interp_order=None, drop_v_duy=False, swap_dxdy=False):
    """Return (advection, diffusion). `interp_order`, `drop_v_duy` and
    `swap_dxdy` plant deliberate errors, for testing the checks."""
    d1, d2, _, _ = STENCILS[order]
    _, _, f2c, c2f = STENCILS[interp_order or order]

    def advection(g, u, v):
        dx, dy = _spacings(g, swap_dxdy)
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
        dx, dy = _spacings(g, swap_dxdy)
        lap = lambda f: _along(f, 1, lambda s: d2(s, dx)) + _along(f, 0, lambda s: d2(s, dy))
        return lap(u), lap(v)

    return advection, diffusion
