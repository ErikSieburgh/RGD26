"""Manufactured velocity field with exact advective and diffusive terms.

    psi(x, y) = sum_k A_k sin(a_k x + p_k) sin(b_k y / H + q_k),   H = aspect
    u = dpsi/dy,  v = -dpsi/dx      (exactly divergence-free)

Two modes with unrelated wave numbers and phases, so no term cancels by
symmetry (a single Taylor-Green mode makes (u.grad)u a pure gradient, which
could hide a missing term). The field does NOT satisfy the cavity boundary
conditions: it is only used to test operators away from the walls.

Exact terms returned:
    adv_u = u du/dx + v du/dy,   adv_v = u dv/dx + v dv/dy
    lap_u = d2u/dx2 + d2u/dy2,   lap_v = d2v/dx2 + d2v/dy2
"""
import numpy as np

MODES = [  # (A, a, p, b, q)
    (1.0, 1.3 * np.pi, 0.4, 1.1 * np.pi, 0.7),
    (0.5, 2.1 * np.pi, 1.9, 0.8 * np.pi, 0.2),
]


def _derivs(k, phase, s):
    """sin(k s + phase) and its first three derivatives."""
    sn, cs = np.sin(k * s + phase), np.cos(k * s + phase)
    return sn, k * cs, -k ** 2 * sn, -k ** 3 * cs


def evaluate(x, y, aspect=1.0) -> dict:
    x, y = np.asarray(x, float), np.asarray(y, float)
    z = np.zeros(np.broadcast(x, y).shape)
    u, ux, uy, uxx, uyy = z.copy(), z.copy(), z.copy(), z.copy(), z.copy()
    v, vx, vy, vxx, vyy = z.copy(), z.copy(), z.copy(), z.copy(), z.copy()
    for A, a, p, b, q in MODES:
        F0, F1, F2, F3 = _derivs(a, p, x)
        G0, G1, G2, G3 = _derivs(b / aspect, q, y)
        u += A * F0 * G1
        ux += A * F1 * G1
        uy += A * F0 * G2
        uxx += A * F2 * G1
        uyy += A * F0 * G3
        v -= A * F1 * G0
        vx -= A * F2 * G0
        vy -= A * F1 * G1
        vxx -= A * F3 * G0
        vyy -= A * F1 * G2
    return {"u": u, "v": v, "ux": ux, "uy": uy, "vx": vx, "vy": vy,
            "adv_u": u * ux + v * uy, "adv_v": u * vx + v * vy,
            "lap_u": uxx + uyy, "lap_v": vxx + vyy, "div": ux + vy}
