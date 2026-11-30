"""Tests for the builder's grid (cavity.grid.make_grid): 2D, rectangular,
uniform, staggered. Written from SPEC.md and the PROPOSED interface in
grid_checks.py, before reading src/cavity/. These FAIL until cavity.grid exists.
"""
import importlib

import pytest

from grid_checks import check_grid, field_shapes

# (16, 1.3): N * aspect = 20.8 is not a whole number, so Ny = 21 and dy = 1.3/21 != dx.
CASES = [(32, 1.0), (64, 1.0), (17, 1.0), (32, 2.0), (16, 1.5), (20, 0.5), (16, 1.3)]


def make_grid(N, aspect):
    try:
        mod = importlib.import_module("cavity.grid")
    except ImportError as e:
        pytest.fail(f"cavity.grid is not implemented yet ({e})")
    if not hasattr(mod, "make_grid"):
        pytest.fail("cavity.grid has no make_grid")
    return mod.make_grid(N, aspect)


@pytest.mark.parametrize("N, aspect", CASES)
def test_grid_is_rectangular_uniform_staggered(N, aspect):
    assert check_grid(make_grid(N, aspect), N, aspect) == []


@pytest.mark.parametrize("N, aspect", CASES)
def test_staggered_field_shapes(N, aspect):
    Nx, Ny = N, round(N * aspect)
    assert field_shapes(make_grid(N, aspect)) == {
        "p": (Ny, Nx), "u": (Ny, Nx + 1), "v": (Ny + 1, Nx)}
