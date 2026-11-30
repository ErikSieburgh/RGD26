"""Tests of the verifier harness on analytical fields. No solver is used here.

If these fail, the harness is wrong, and nothing it says about the solver
can be trusted.
"""
import math

import numpy as np
import pytest

import harness as h
from fields import centre, poly_field, u_exact, v_exact


# ---------------- interface checker ----------------
@pytest.mark.parametrize("aspect", [1.0, 2.0, 1.5])
def test_check_result_accepts_good_field(aspect):
    assert h.check_result(poly_field(16, aspect, lid=True), 16, aspect) == []


def test_check_result_flags_missing_lid():
    probs = h.check_result(poly_field(16, lid=False), 16)
    assert any("lid u" in p for p in probs)


@pytest.mark.parametrize("breakage, expected", [
    (lambda r: r.pop("psi"), "missing key 'psi'"),
    (lambda r: r["u"].__setitem__((0, 5), 0.1), "bottom u"),
    (lambda r: r["v"].__setitem__((5, 0), 0.1), "left v"),
    (lambda r: r["v"].__setitem__((5, -1), 0.1), "right v"),
    (lambda r: r["v"].__setitem__((-1, 5), 0.1), "lid v"),
    (lambda r: r["psi"].__setitem__((0, 5), 0.1), "psi on walls"),
    (lambda r: r["info"].pop("residual"), "info is missing 'residual'"),
    (lambda r: r["u"].__setitem__((5, 5), np.nan), "non-finite"),
    (lambda r: r.__setitem__("x", r["x"] * 0.9), "x[-1]"),
])
def test_check_result_detects_breakage(breakage, expected):
    r = poly_field(16, lid=True)
    breakage(r)
    probs = h.check_result(r, 16)
    assert any(expected in p for p in probs), probs


def test_check_result_ignores_lid_corners():
    r = poly_field(16, lid=True)
    r["u"][-1, 0] = 0.5
    r["u"][-1, -1] = 1.0
    assert h.check_result(r, 16) == []


def test_check_result_flags_wrong_grid_size():
    r = poly_field(16, 2.0, lid=True)
    assert any("grid" in p for p in h.check_result(r, 16, 1.0))


# ---------------- centrelines ----------------
@pytest.mark.parametrize("aspect", [1.0, 2.0])
def test_centrelines_exact_on_grid_lines(aspect):
    r = poly_field(32, aspect)
    y, u = h.u_vertical_centreline(r)
    np.testing.assert_allclose(u, u_exact(0.5, y, aspect), atol=1e-12)
    x, v = h.v_horizontal_centreline(r)          # default y0 = aspect / 2
    np.testing.assert_allclose(v, v_exact(x, aspect / 2, aspect), atol=1e-12)


def test_centreline_interpolation_is_second_order():
    """Odd N: x = 0.5 is not a grid line, so the harness interpolates."""
    errs, hs = [], []
    for N in (17, 33, 65):
        r = poly_field(N)
        y, u = h.u_vertical_centreline(r)
        errs.append(np.max(np.abs(u - u_exact(0.5, y))))
        hs.append(1 / N)
    assert 1.8 < h.order_from_errors(errs, hs) < 2.2


def test_profile_error_exact_at_grid_nodes():
    r = poly_field(64)
    y, u = h.u_vertical_centreline(r)
    yref = np.array([0.0, 0.125, 0.5, 0.890625, 1.0])     # all on the N = 64 grid
    assert h.profile_error(y, u, yref, u_exact(0.5, yref))["max_abs"] < 1e-12


def test_profile_error_second_order_off_nodes():
    """Reference points off the grid: only linear-interpolation error, O(h^2)."""
    yref = np.array([0.1, 0.37, 0.61, 0.9, 0.97])
    errs = []
    for N in (32, 64, 128):
        y, u = h.u_vertical_centreline(poly_field(N))
        errs.append(h.profile_error(y, u, yref, u_exact(0.5, yref))["max_abs"])
    assert 1.7 < h.order_from_errors(errs, [1 / 32, 1 / 64, 1 / 128]) < 2.3


# ---------------- divergence ----------------
@pytest.mark.parametrize("aspect", [1.0, 2.0])
def test_divergence_second_order_on_divergence_free_field(aspect):
    errs, hs = [], []
    for N in (32, 64, 128):
        errs.append(h.divergence(poly_field(N, aspect))["max_abs"])
        hs.append(1 / N)
    assert 1.8 < h.order_from_errors(errs, hs) < 2.2


def test_divergence_detects_compressible_field():
    r = poly_field(32)
    X, _ = np.meshgrid(r["x"], r["y"])
    r["u"] = r["u"] + X            # adds du/dx = 1 everywhere
    assert abs(h.divergence(r)["rms"] - 1.0) < 0.05


# ---------------- stream function consistency ----------------
def test_streamfunction_mismatch_converges():
    errs = [max(h.streamfunction_mismatch(poly_field(N)).values()) for N in (32, 64, 128)]
    assert 1.8 < h.order_from_errors(errs, [1 / 32, 1 / 64, 1 / 128]) < 2.2


def test_streamfunction_mismatch_detects_sign_flip():
    r = poly_field(64)
    r["psi"] = -r["psi"]
    m = h.streamfunction_mismatch(r)
    assert m["u"] > 0.5 * np.max(np.abs(r["u"]))


# ---------------- symmetry ----------------
def test_symmetry_zero_for_symmetric_field():
    s = h.lr_symmetry_error(poly_field(32, a=2, b=2))
    assert max(s.values()) < 1e-12


def test_symmetry_detects_asymmetric_field():
    r = poly_field(32)  # a=2, b=3
    assert h.lr_symmetry_error(r)["psi"] > 0.1 * abs(r["psi"].min())


def test_symmetry_rejects_asymmetric_grid():
    r = poly_field(32)
    r["x"] = r["x"] ** 1.1
    with pytest.raises(ValueError):
        h.lr_symmetry_error(r)


# ---------------- vortex centre ----------------
@pytest.mark.parametrize("aspect", [1.0, 2.0])
def test_vortex_centre_converges_to_exact(aspect):
    xc, yc, pc = centre(aspect=aspect)
    errs = []
    for N in (32, 64, 128):
        vc = h.vortex_centre(poly_field(N, aspect))
        errs.append(math.hypot(vc["x"] - xc, vc["y"] - yc))
        assert vc["psi_min"] < 0
        assert abs(vc["psi_min"] - pc) < 1e-3 * abs(pc)
    # Refined estimate must beat the raw node spacing by a wide margin.
    assert errs[0] < 0.1 / 32
    assert errs[-1] < errs[0]


# ---------------- grid convergence tools ----------------
@pytest.mark.parametrize("p_true", [1.0, 2.0, 1.5])
def test_observed_order_recovers_synthetic_order(p_true):
    f0, C = 0.25, 3.0
    f = [f0 + C * hh ** p_true for hh in (0.1, 0.05, 0.025)]
    o = h.observed_order(*f, r=2.0)
    assert abs(o["p"] - p_true) < 1e-10
    assert abs(o["f_extrap"] - f0) < 1e-12
    assert o["monotone"]


def test_gci_bounds_actual_error():
    f0, C = 0.25, 3.0
    f = [f0 + C * hh ** 2 + 0.5 * hh ** 3 for hh in (0.1, 0.05, 0.025)]
    o = h.observed_order(*f)
    actual = abs(f[2] - f0) / abs(f[2])
    assert actual < o["gci_fine"]


def test_observed_order_flags_oscillatory_convergence():
    o = h.observed_order(1.0, 1.1, 1.05)
    assert not o["monotone"] and math.isnan(o["p"])


def test_order_from_errors():
    hs = np.array([0.1, 0.05, 0.025])
    assert abs(h.order_from_errors(7 * hs ** 2, hs) - 2) < 1e-12
