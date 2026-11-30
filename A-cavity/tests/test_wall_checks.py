"""Tests OF the milestone-3b checks (wall_checks.py), before they are used on the
solver: the manufactured field is right, the verifier's own 2nd-order reference
(wall2.py) passes every check, and each deliberately broken variant is caught."""
import numpy as np
import pytest

import mac2
import wall2
import wall_checks as wc

ASPECTS = [1.0, 2.0, 1.3]


# The manufactured field --------------------------------------------------------

@pytest.mark.parametrize("aspect", ASPECTS)
def test_field_derivatives_match_finite_differences(aspect):
    """Exact derivatives vs 4th-order central differences of u, v (step 1e-3)."""
    r = np.random.default_rng(1)
    x, y = r.uniform(0.1, 0.9, 50), aspect * r.uniform(0.1, 0.9, 50)
    U, d = 1.3, 1e-3
    F = lambda x, y: wc.cavity_field(x, y, aspect, U)          # noqa: E731

    def dd(q, ax, n):
        e = (d, 0) if ax == "x" else (0, d)
        f = [F(x + k * e[0], y + k * e[1])[q] for k in (-2, -1, 0, 1, 2)]
        if n == 1:
            return (f[0] - 8 * f[1] + 8 * f[3] - f[4]) / (12 * d)
        return (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * d**2)

    e = F(x, y)
    for q, ax, key in (("u", "x", "ux"), ("u", "y", "uy"), ("v", "x", "vx"), ("v", "y", "vy")):
        assert np.allclose(dd(q, ax, 1), e[key], atol=1e-7, rtol=1e-7), key
    lap_u = dd("u", "x", 2) + dd("u", "y", 2)
    lap_v = dd("v", "x", 2) + dd("v", "y", 2)
    assert np.allclose(lap_u, e["lap_u"], atol=1e-5, rtol=1e-6)
    assert np.allclose(lap_v, e["lap_v"], atol=1e-5, rtol=1e-6)
    assert np.allclose(e["ux"] + e["vy"], 0, atol=1e-12)            # divergence-free


@pytest.mark.parametrize("aspect", ASPECTS)
def test_field_wall_values_and_curvature(aspect):
    """Cavity wall values hold; tangential second derivatives at the walls are
    NOT zero (otherwise a linear ghost cell would go unnoticed)."""
    U = 1.7
    s = np.linspace(0.05, 0.95, 19)
    bottom = wc.cavity_field(s, 0 * s, aspect, U)
    top = wc.cavity_field(s, 0 * s + aspect, aspect, U)
    left = wc.cavity_field(0 * s, aspect * s, aspect, U)
    right = wc.cavity_field(0 * s + 1, aspect * s, aspect, U)
    assert np.allclose(bottom["u"], 0, atol=1e-14) and np.allclose(top["u"], U, atol=1e-14)
    assert np.allclose(left["v"], 0, atol=1e-14) and np.allclose(right["v"], 0, atol=1e-14)
    # u_yy at y = 0 and y = H, v_xx at x = 0 and x = 1 (from lap minus the other part)
    d = 1e-4
    for y0 in (0.0, aspect):
        f = [wc.cavity_field(s, 0 * s + y0 + k * d, aspect, U)["u"] for k in (-1, 0, 1)]
        assert np.max(np.abs((f[0] - 2 * f[1] + f[2]) / d**2)) > 1.0
    for x0 in (0.0, 1.0):
        f = [wc.cavity_field(0 * s + x0 + k * d, aspect * s, aspect, U)["v"] for k in (-1, 0, 1)]
        assert np.max(np.abs((f[0] - 2 * f[1] + f[2]) / d**2)) > 1.0


# The reference passes ------------------------------------------------------------

@pytest.mark.parametrize("aspect", ASPECTS)
def test_reference_passes_every_check(aspect):
    """The 2nd-order reference sits close to the thresholds at these coarse N
    (adv ~1.8 vs >= 1.7; Dirichlet v 1.72 at aspect 2) because it is still
    pre-asymptotic: pairwise orders rise to 1.94 / 0.98 at N = 64 -> 128.
    A 4th-order interior with any consistent wall closure has wide margins."""
    adv, dif = wall2.advection, wall2.diffusion
    assert wc.has_lid(adv) and wc.has_lid(dif)
    for N in (16, 32):
        g = mac2.make_grid(N, aspect)
        assert wc.check_interior_unchanged(adv, dif, g, aspect) == []
        assert wc.check_lid_locality(adv, dif, g, aspect) == []
        assert wc.check_lid_sign(dif, g) == []
    orders = wc.near_wall_orders(mac2.make_grid, adv, dif, aspect)
    assert wc.check_min_order(orders, wc.NEAR_WALL_MIN) == []
    orders = wc.dirichlet_orders(mac2.make_grid, dif, aspect)
    assert wc.check_min_order(orders, wc.DIRICHLET_MIN) == []


# Each broken variant is caught ---------------------------------------------------

@pytest.mark.parametrize("aspect", ASPECTS)
def test_linear_ghost_cell_is_caught(aspect):
    b = wall2.LinearGhost()
    orders = wc.near_wall_orders(mac2.make_grid, b.advection, b.diffusion, aspect)
    problems = wc.check_min_order(orders, wc.NEAR_WALL_MIN)
    assert any(p.startswith("lap_u") for p in problems), problems
    assert any(p.startswith("lap_v") for p in problems), problems


def test_ignored_lid_is_caught():
    b = wall2.IgnoresLid()
    g = mac2.make_grid(16, 1.0)
    assert any("not use" in p for p in wc.check_lid_locality(b.advection, b.diffusion, g, 1.0))
    orders = wc.near_wall_orders(mac2.make_grid, b.advection, b.diffusion, 1.0)
    assert wc.check_min_order(orders, wc.NEAR_WALL_MIN) != []


def test_wrong_sign_is_caught():
    b = wall2.WrongSign()
    assert wc.check_lid_sign(b.diffusion, mac2.make_grid(16, 1.0)) != []


def test_leaky_lid_is_caught():
    b = wall2.Leaky()
    g = mac2.make_grid(16, 1.3)
    assert wc.check_interior_unchanged(b.advection, b.diffusion, g, 1.3) != []
    assert any("cells below" in p for p in wc.check_lid_locality(b.advection, b.diffusion, g, 1.3))


def test_missing_lid_keyword_is_detected():
    assert not wc.has_lid(lambda g, u, v: (u, v))
