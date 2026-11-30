"""Level 0: finite-difference stencil weights on arbitrary 1D nodes.

No knowledge of grids, fields or boundary conditions. Everything above this
level builds its operators from these two functions:

    fd_weights(x0, nodes, m)        weights of the m-th derivative at x0
    stencil_window(x0, nodes, w)    which w consecutive nodes to use for x0
"""
from __future__ import annotations

import numpy as np


def fd_weights(x0: float, nodes, m: int) -> np.ndarray:
    """Weights c such that sum(c * f(nodes)) approximates f^(m)(x0).

    m = 0 gives interpolation. Fornberg's algorithm (Math. Comp. 51, 1988), valid
    for any distinct nodes; with n nodes the result is exact for polynomials of
    degree n - 1.
    """
    x = np.asarray(nodes, dtype=float)
    n = x.size
    if m < 0 or m >= n:
        raise ValueError(f"need 0 <= m < len(nodes), got m={m}, {n} nodes")
    c = np.zeros((n, m + 1))
    c[0, 0] = 1.0
    c1, c4 = 1.0, x[0] - x0
    for i in range(1, n):
        mn = min(i, m)
        c2, c5, c4 = 1.0, c4, x[i] - x0
        for j in range(i):
            c3 = x[i] - x[j]
            c2 *= c3
            if j == i - 1:
                for k in range(mn, 0, -1):
                    c[i, k] = c1 * (k * c[i - 1, k - 1] - c5 * c[i - 1, k]) / c2
                c[i, 0] = -c1 * c5 * c[i - 1, 0] / c2
            for k in range(mn, 0, -1):
                c[j, k] = (c4 * c[j, k] - k * c[j, k - 1]) / c3
            c[j, 0] = c4 * c[j, 0] / c3
        c1 = c2
    return c[:, m]


def stencil_window(x0: float, nodes, width: int) -> slice:
    """The `width` consecutive nodes whose midpoint is closest to x0.

    In the interior this is the symmetric stencil around x0; near the ends of
    `nodes` it is shifted inward (one-sided). This is the only place that decides
    how stencils behave next to the walls.
    """
    x = np.asarray(nodes, dtype=float)
    if not 1 <= width <= x.size:
        raise ValueError(f"stencil width {width} needs 1..{x.size} nodes")
    mids = 0.5 * (x[: x.size - width + 1] + x[width - 1:])
    start = int(np.argmin(np.abs(mids - x0)))
    return slice(start, start + width)
