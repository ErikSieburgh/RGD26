"""Tests for the builder's momentum wall closures (milestone 3b): the lid and
tangential no-slip in cavity.operators.advection / diffusion, keyword lid=.
Written from the milestone-3b proposal (next_session_for_verifier.md) and
wall_checks.py, before reading src/cavity/. The checks themselves are tested in
test_wall_checks.py on the verifier's own reference.

XFAIL until the builder adds the keyword lid= (milestone 3b not implemented):
the interface is still a proposal for the group to agree on.
"""
import pytest

import wall_checks as wc
from test_operators import ASPECTS, load


def ops():
    (make_grid,) = load("cavity.grid", "make_grid")
    advection, diffusion = load("cavity.operators", "advection", "diffusion")
    if not (wc.has_lid(advection) and wc.has_lid(diffusion)):
        pytest.xfail("milestone 3b: cavity.operators.advection/diffusion have no lid= "
                     "keyword yet (builder; interface proposed, not yet in SPEC.md)")
    return make_grid, advection, diffusion


@pytest.mark.parametrize("N", [16, 32])
@pytest.mark.parametrize("aspect", ASPECTS)
def test_interior_unchanged_by_lid(aspect, N):
    """1. At >= 0.2 from every wall, lid=1 gives the same Au, Av, Lu, Lv as lid=None."""
    make_grid, adv, dif = ops()
    assert wc.check_interior_unchanged(adv, dif, make_grid(N, aspect), aspect) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_near_wall_consistency(aspect):
    """2. Max error over ALL interior faces, cavity-compatible manufactured field,
    N = 16, 32, 64: order >= 1 for diffusion, >= 2 for advection (tol 0.3)."""
    make_grid, adv, dif = ops()
    orders = wc.near_wall_orders(make_grid, adv, dif, aspect)
    assert wc.check_min_order(orders, wc.NEAR_WALL_MIN) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_dirichlet_problem_second_order(aspect):
    """3. diffusion(lid) = exact Laplacian solved for the interior faces of u and v
    (N = 8, 16, 32): max error order >= 2 (tol 0.3)."""
    make_grid, _, dif = ops()
    orders = wc.dirichlet_orders(make_grid, dif, aspect)
    assert wc.check_min_order(orders, wc.DIRICHLET_MIN) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_lid_is_local_and_linear(aspect):
    """4. lid=U minus lid=0 on a random field: only within 4 cells of y = H,
    linear in U, Lv unchanged, Lu changes in the top row."""
    make_grid, adv, dif = ops()
    assert wc.check_lid_locality(adv, dif, make_grid(16, aspect), aspect) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_lid_drags_fluid_forward(aspect):
    """5. u = v = 0 inside, lid = 1: Lu > 0 in the top row of u."""
    make_grid, _, dif = ops()
    assert wc.check_lid_sign(dif, make_grid(16, aspect)) == []
