"""Tests of the grid checks themselves, on the verifier's reference grid.
No solver code is used. If these fail, test_grid.py cannot be trusted.
"""
import numpy as np
import pytest

from grid_checks import check_grid
from ref_grid import ref_grid

# Rectangular: square and deeper/shallower cavities; odd N included.
CASES = [(32, 1.0), (17, 1.0), (16, 2.0), (16, 1.5), (10, 0.5), (16, 1.3)]  # 1.3: dy != dx


@pytest.mark.parametrize("N, aspect", CASES)
def test_reference_grid_passes(N, aspect):
    assert check_grid(ref_grid(N, aspect), N, aspect) == []


def _set(key, fn):
    def br(g):
        g[key] = fn(g)
    return br


BREAKAGES = [
    # counts and spacing
    ("Nx = N+1 (points instead of cells)", lambda g: g.__setitem__("Nx", g["Nx"] + 1), "Nx ="),
    ("dx = 1/(N-1)", _set("dx", lambda g: 1.0 / (g["Nx"] - 1)), "dx ="),
    # rectangular: walls at 0, 1 and aspect
    ("xf shifted", _set("xf", lambda g: g["xf"] + 0.01), "xf[0]"),
    ("depth wrong", _set("yf", lambda g: 0.9 * g["yf"]), "yf[-1]"),
    # uniform
    ("xf stretched", _set("xf", lambda g: g["xf"] ** 1.2), "not uniform"),
    # cell centres
    ("xc on faces", _set("xc", lambda g: g["xf"][:-1]), "xc are not the midpoints"),
    ("yc wrong length", _set("yc", lambda g: g["yf"]), "yc has shape"),
    # staggered locations
    ("p on faces", _set("p_at", lambda g: (g["xf"], g["yf"])), "p x-locations"),
    ("u at cell centres (collocated)", _set("u_at", lambda g: (g["xc"], g["yc"])), "u x-locations"),
    ("u and v swapped", _set("u_at", lambda g: g["v_at"]), "u x-locations"),
    ("v at vertical faces", _set("v_at", lambda g: (g["xf"], g["yc"])), "v x-locations"),
    ("missing key", lambda g: g.pop("v_at"), "missing key 'v_at'"),
]


@pytest.mark.parametrize("name, breakage, expected", BREAKAGES, ids=[b[0] for b in BREAKAGES])
def test_checks_detect_breakage(name, breakage, expected):
    N, aspect = 16, 1.5
    g = ref_grid(N, aspect)
    breakage(g)
    probs = check_grid(g, N, aspect)
    assert any(expected in p for p in probs), probs


def test_dy_equal_to_dx_is_caught_when_N_aspect_not_whole():
    """dy must be aspect / Ny, not dx, when N * aspect is not a whole number."""
    g = ref_grid(16, 1.3)
    g["dy"] = g["dx"]
    assert any("dy =" in p for p in check_grid(g, 16, 1.3))
