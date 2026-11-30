"""Level 1: one-dimensional operators as sparse matrices, and how to apply them
to 2D fields indexed [j, i] (j along y, i along x).

    M = matrix_1d(src, dst, m, width)    maps values at src to the m-th derivative at dst
    D = conservative_derivative_1d(faces, width)   faces -> centres d/dx, flux form
    along_x(M, f), along_y(M, f)         apply M to every row / column of f
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp

from .stencils import fd_weights, stencil_window


def matrix_1d(src, dst, m: int, width: int) -> sp.csr_matrix:
    """Sparse (len(dst), len(src)) matrix: row k holds the weights of the m-th
    derivative at dst[k], from `width` nodes of src chosen by stencil_window.

    m = 0 is interpolation. src and dst may be the same points (collocated) or
    different ones (staggered: centres to faces or faces to centres).
    """
    src = np.asarray(src, dtype=float)
    dst = np.asarray(dst, dtype=float)
    rows, cols, vals = [], [], []
    for k, x0 in enumerate(dst):
        win = stencil_window(x0, src, width)
        idx = np.arange(win.start, win.stop)
        rows.append(np.full(width, k))
        cols.append(idx)
        vals.append(fd_weights(x0, src[win], m))
    return sp.csr_matrix(
        (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
        shape=(dst.size, src.size),
    )


def conservative_derivative_1d(faces, width: int) -> sp.csr_matrix:
    """Sparse (n, n+1) first derivative from the n+1 faces to the n cell centres,
    in flux form: D u = (F[1:] - F[:-1]) / h, so that sum(D u) h = u[-1] - u[0]
    exactly (discrete conservation).

    The interior flux F_i is derived from the centred staggered stencil of this
    width, so every row that matrix_1d would centre is unchanged (width 4:
    F_i = (-u[i-1] + 26 u[i] - u[i+1]) / 24; width 2: F_i = u[i]). At the two end
    faces (the walls) F = u: the flux through a wall is the wall velocity. This
    makes the two end cells lower order (O(h) for width 4), the price of exact
    conservation with uniform cell weights. Uniform faces only.
    """
    x = np.asarray(faces, dtype=float)
    n = x.size - 1
    h = x[1] - x[0]
    if not np.allclose(np.diff(x), h):
        raise ValueError("conservative_derivative_1d needs uniformly spaced faces")
    if width % 2 or width < 2:
        raise ValueError(f"staggered stencil width must be even and >= 2, got {width}")
    half = width // 2
    s = fd_weights(0.0, (np.arange(width) - (width - 1) / 2), 1)   # centred, unit spacing
    a = -np.cumsum(s)[:-1]                     # flux weights on faces i-half+1 .. i+half-1
    if half > 2:
        raise ValueError(f"conservative closure for stencil width {width} is not defined "
                         "(flux stencil would reach past the wall)")

    F = sp.lil_matrix((n + 1, n + 1))
    F[0, 0] = F[n, n] = 1.0                    # wall flux = wall velocity
    for i in range(1, n):
        F[i, i - half + 1:i + half] = a
    Delta = sp.diags([-np.ones(n), np.ones(n)], [0, 1], shape=(n, n + 1))
    return (Delta @ F.tocsr() / h).tocsr()


def along_x(M: sp.spmatrix, f: np.ndarray) -> np.ndarray:
    """Apply M along x (the last index) of f: f is (ny, M.shape[1])."""
    return np.asarray((M @ f.T).T)


def along_y(M: sp.spmatrix, f: np.ndarray) -> np.ndarray:
    """Apply M along y (the first index) of f: f is (M.shape[1], nx)."""
    return np.asarray(M @ f)
