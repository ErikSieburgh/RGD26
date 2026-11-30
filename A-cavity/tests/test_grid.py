"""Tests for the builder's grid (cavity.grid.make_grid): 2D, rectangular,
uniform, staggered. Written from SPEC.md and the PROPOSED interface in
grid_checks.py, before reading src/cavity/. Skipped until cavity.grid exists.
"""
import pytest

from grid_checks import check_grid, field_shapes

grid_mod = pytest.importorskip("cavity.grid", reason="cavity.grid not written yet")
make_grid = grid_mod.make_grid

# (16, 1.3): N * aspect = 20.8 is not a whole number, so Ny = 21 and dy = 1.3/21 != dx.
CASES = [(32, 1.0), (64, 1.0), (17, 1.0), (32, 2.0), (16, 1.5), (20, 0.5), (16, 1.3)]


@pytest.mark.parametrize("N, aspect", CASES)
def test_grid_is_rectangular_uniform_staggered(N, aspect):
    assert check_grid(make_grid(N, aspect), N, aspect) == []


@pytest.mark.parametrize("N, aspect", CASES)
def test_staggered_field_shapes(N, aspect):
    Nx, Ny = N, round(N * aspect)
    assert field_shapes(make_grid(N, aspect)) == {
        "p": (Ny, Nx), "u": (Ny, Nx + 1), "v": (Ny + 1, Nx)}
