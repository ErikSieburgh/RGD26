"""Tests for the builder's spatial discretization (cavity.operators) on the
staggered grid, away from the walls:
  - advection, diffusion, pressure gradient and divergence are FOURTH order;
  - the pressure equation uses exactly divergence(gradient(p));
  - all of this also holds when dy != dx (aspect 1.3).
Written from SPEC.md and the PROPOSED interface in discretization_checks.py,
before reading src/cavity/. Skipped until the modules exist.
"""
import pytest

from discretization_checks import (check_order, observed_orders, poisson_mismatch,
                                   pressure_orders)

grid_mod = pytest.importorskip("cavity.grid", reason="cavity.grid not written yet")
ops = pytest.importorskip("cavity.operators", reason="cavity.operators not written yet")

ASPECTS = [1.0, 2.0, 1.3]       # 1.3: N * aspect not a whole number, so dy != dx


@pytest.mark.parametrize("aspect", ASPECTS)
def test_advection_and_diffusion_are_fourth_order(aspect):
    orders = observed_orders(grid_mod.make_grid, ops.advection, ops.diffusion, aspect=aspect)
    assert check_order(orders, expected=4.0) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_gradient_and_divergence_are_fourth_order(aspect):
    orders = pressure_orders(grid_mod.make_grid, ops.gradient, ops.divergence, aspect=aspect)
    assert check_order(orders, expected=4.0) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_pressure_laplacian_is_divergence_of_gradient(aspect):
    m = poisson_mismatch(ops.gradient, ops.divergence, ops.pressure_laplacian,
                         grid_mod.make_grid(32, aspect), aspect)
    assert m < 1e-12, f"pressure Laplacian differs from div(grad) by {m:.2e} (relative)"
