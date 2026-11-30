"""Tests of the discretization checks themselves: the manufactured field, and the
order measurement on the verifier's own 2nd- and 4th-order operators.
No solver code is used. If these fail, test_operators.py cannot be trusted.
"""
import numpy as np
import pytest

from discretization_checks import check_order, observed_orders
from mms import evaluate
from ref_grid import ref_grid
from ref_operators import make_operators

ASPECTS = [1.0, 2.0]


# ---------------- manufactured field ----------------
@pytest.mark.parametrize("aspect", ASPECTS)
def test_mms_is_divergence_free(aspect):
    X, Y = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, aspect, 41))
    e = evaluate(X, Y, aspect)
    assert np.max(np.abs(e["div"])) < 1e-12 * np.max(np.abs(e["ux"]))


@pytest.mark.parametrize("aspect", ASPECTS)
def test_mms_exact_terms_match_finite_differences(aspect):
    """Independent check of the hand-derived exact terms: fine central
    differences of u and v themselves (step 1e-4, error ~1e-7)."""
    rng = np.random.default_rng(0)
    x, y = rng.uniform(0.1, 0.9, 50), rng.uniform(0.1, 0.9, 50) * aspect
    d = 1e-4
    f = lambda xx, yy, k: evaluate(xx, yy, aspect)[k]
    e = evaluate(x, y, aspect)
    for k in ("u", "v"):
        fx = (f(x + d, y, k) - f(x - d, y, k)) / (2 * d)
        fy = (f(x, y + d, k) - f(x, y - d, k)) / (2 * d)
        lap = (f(x + d, y, k) + f(x - d, y, k) + f(x, y + d, k) + f(x, y - d, k)
               - 4 * f(x, y, k)) / d ** 2
        adv = e["u"] * fx + e["v"] * fy
        scale = np.max(np.abs(e[f"lap_{k}"]))
        np.testing.assert_allclose(e[f"adv_{k}"], adv, atol=1e-6 * scale)
        np.testing.assert_allclose(e[f"lap_{k}"], lap, atol=1e-4 * scale)


# ---------------- order measurement ----------------
@pytest.mark.parametrize("aspect", ASPECTS)
def test_fourth_order_reference_passes(aspect):
    orders = observed_orders(ref_grid, *make_operators(order=4), aspect=aspect)
    assert check_order(orders, expected=4) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_second_order_reference_is_rejected_as_fourth(aspect):
    orders = observed_orders(ref_grid, *make_operators(order=2), aspect=aspect)
    probs = check_order(orders, expected=4)
    assert len(probs) == 4, probs                      # every term flagged
    assert check_order(orders, expected=2) == []       # and measured as 2nd order


def test_second_order_interpolation_is_caught_in_advection_only():
    """4th-order derivatives with 2nd-order interpolation of the advecting
    velocity: advection drops to 2nd order, diffusion stays 4th."""
    orders = observed_orders(ref_grid, *make_operators(order=4, interp_order=2))
    probs = check_order(orders, expected=4)
    assert any(p.startswith("adv_u") for p in probs)
    assert any(p.startswith("adv_v") for p in probs)
    assert not any(p.startswith("lap") for p in probs)


def test_missing_advection_term_is_caught():
    orders = observed_orders(ref_grid, *make_operators(order=4, drop_v_duy=True))
    probs = check_order(orders, expected=4)
    assert [p.split(":")[0] for p in probs] == ["adv_u"], probs


def test_wrong_sign_is_caught():
    adv, dif = make_operators(order=4)
    flipped = lambda g, u, v: tuple(-a for a in dif(g, u, v))
    probs = check_order(observed_orders(ref_grid, adv, flipped), expected=4)
    assert {p.split(":")[0] for p in probs} == {"lap_u", "lap_v"}


def test_nan_in_interior_is_caught():
    adv, dif = make_operators(order=4)
    def broken(g, u, v):
        Lu, Lv = dif(g, u, v)
        Lu = Lu.copy(); Lu[Lu.shape[0] // 2, Lu.shape[1] // 2] = np.nan
        return Lu, Lv
    probs = check_order(observed_orders(ref_grid, adv, broken), expected=4)
    assert any(p.startswith("lap_u") for p in probs)
