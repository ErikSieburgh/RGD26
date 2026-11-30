"""Tests for the builder's spatial discretization (cavity.operators): advective
and diffusive terms on the staggered grid must be FOURTH-order accurate away from
the walls. Written from SPEC.md and the PROPOSED interface in
discretization_checks.py, before reading src/cavity/. Skipped until the modules exist.
"""
import pytest

from discretization_checks import check_order, observed_orders

grid_mod = pytest.importorskip("cavity.grid", reason="cavity.grid not written yet")
ops = pytest.importorskip("cavity.operators", reason="cavity.operators not written yet")


@pytest.mark.parametrize("aspect", [1.0, 2.0])
def test_advection_and_diffusion_are_fourth_order(aspect):
    orders = observed_orders(grid_mod.make_grid, ops.advection, ops.diffusion, aspect=aspect)
    assert check_order(orders, expected=4.0) == []
