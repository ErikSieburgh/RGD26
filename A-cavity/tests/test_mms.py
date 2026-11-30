"""Checks of the manufactured fields in mms.py: the hand-derived exact terms
are compared with fine finite differences of the fields themselves. No solver
is used. If these fail, test_operators.py compares against wrong answers.
"""
import numpy as np
import pytest

from mms import compressible, evaluate, pressure

ASPECTS = [1.0, 2.0, 1.3]


@pytest.mark.parametrize("aspect", ASPECTS)
def test_velocity_field_is_divergence_free(aspect):
    X, Y = np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, aspect, 41))
    e = evaluate(X, Y, aspect)
    assert np.max(np.abs(e["div"])) < 1e-12 * np.max(np.abs(e["ux"]))


@pytest.mark.parametrize("aspect", ASPECTS)
def test_advection_and_laplacian_match_finite_differences(aspect):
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
        scale = np.max(np.abs(e[f"lap_{k}"]))
        np.testing.assert_allclose(e[f"adv_{k}"], e["u"] * fx + e["v"] * fy, atol=1e-6 * scale)
        np.testing.assert_allclose(e[f"lap_{k}"], lap, atol=1e-4 * scale)


@pytest.mark.parametrize("aspect", ASPECTS)
def test_pressure_and_compressible_fields_match_finite_differences(aspect):
    rng = np.random.default_rng(1)
    x, y = rng.uniform(0.1, 0.9, 50), rng.uniform(0.1, 0.9, 50) * aspect
    d = 1e-4
    P = lambda xx, yy: pressure(xx, yy, aspect)["p"]
    p = pressure(x, y, aspect)
    np.testing.assert_allclose(p["px"], (P(x + d, y) - P(x - d, y)) / (2 * d), atol=1e-6)
    np.testing.assert_allclose(p["py"], (P(x, y + d) - P(x, y - d)) / (2 * d), atol=1e-6)
    U = lambda xx, yy, k: compressible(xx, yy, aspect)[k]
    div = ((U(x + d, y, "u") - U(x - d, y, "u")) + (U(x, y + d, "v") - U(x, y - d, "v"))) / (2 * d)
    np.testing.assert_allclose(compressible(x, y, aspect)["div"], div, atol=1e-6)
    assert np.max(np.abs(compressible(x, y, aspect)["div"])) > 1.0   # really compressible
