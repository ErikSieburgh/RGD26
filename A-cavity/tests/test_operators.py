"""Tests for the builder's spatial discretization (cavity.operators) on the
staggered grid, away from the walls:
  - advection, diffusion, pressure gradient and divergence are FOURTH order;
  - the pressure equation uses exactly divergence(gradient(p));
  - all of this also holds when dy != dx (aspect 1.3).
Written from SPEC.md and the PROPOSED interface in discretization_checks.py,
before reading src/cavity/. These FAIL until cavity.grid and cavity.operators exist.

Note: a dx/dy swap is invisible at aspect 1 and 2 (dx == dy); only aspect 1.3
can catch it.
"""
import importlib

import pytest

from discretization_checks import (check_order, observed_orders, poisson_mismatch,
                                   pressure_orders)

ASPECTS = [1.0, 2.0, 1.3]       # 1.3: N * aspect not a whole number, so dy != dx


def load(module, *names):
    try:
        mod = importlib.import_module(module)
    except ImportError as e:
        pytest.fail(f"{module} is not implemented yet ({e})")
    missing = [n for n in names if not hasattr(mod, n)]
    if missing:
        pytest.fail(f"{module} has no {', '.join(missing)}")
    return [getattr(mod, n) for n in names]


@pytest.mark.parametrize("aspect", ASPECTS)
def test_advection_and_diffusion_are_fourth_order(aspect):
    (make_grid,) = load("cavity.grid", "make_grid")
    advection, diffusion = load("cavity.operators", "advection", "diffusion")
    orders = observed_orders(make_grid, advection, diffusion, aspect=aspect)
    assert check_order(orders, expected=4.0) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_gradient_and_divergence_are_fourth_order(aspect):
    (make_grid,) = load("cavity.grid", "make_grid")
    gradient, divergence = load("cavity.operators", "gradient", "divergence")
    orders = pressure_orders(make_grid, gradient, divergence, aspect=aspect)
    assert check_order(orders, expected=4.0) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_pressure_laplacian_is_divergence_of_gradient(aspect):
    (make_grid,) = load("cavity.grid", "make_grid")
    ops = load("cavity.operators", "gradient", "divergence", "pressure_laplacian")
    m = poisson_mismatch(*ops, make_grid(32, aspect), aspect)
    assert m < 1e-12, f"pressure Laplacian differs from div(grad) by {m:.2e} (relative)"
