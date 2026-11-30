"""Level 1: one-dimensional operators as sparse matrices, and how to apply them
to 2D fields indexed [j, i] (j along y, i along x).

    M = matrix_1d(src, dst, m, width)    maps values at src to the m-th derivative at dst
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


def along_x(M: sp.spmatrix, f: np.ndarray) -> np.ndarray:
    """Apply M along x (the last index) of f: f is (ny, M.shape[1])."""
    return np.asarray((M @ f.T).T)


def along_y(M: sp.spmatrix, f: np.ndarray) -> np.ndarray:
    """Apply M along y (the first index) of f: f is (M.shape[1], nx)."""
    return np.asarray(M @ f)
