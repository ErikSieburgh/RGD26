"""Tests for the pressure solve and the projection (milestone 4), against the
PROPOSED interface in pressure_checks.py (cavity.pressure: solve_pressure,
project; cavity.operators: gradient, divergence, pressure_laplacian).
Written from SPEC.md and next_session_for_verifier.md before reading any new
solver code. The checks themselves are tested in test_pressure_checks.py.

Expected to FAIL until cavity.pressure exists and the wall treatment of the
pressure (Neumann: wall-face gradient off) is implemented. check_conservation
is also expected to fail on the 4th-order divergence (review finding 2) until
the group decides the near-wall closure.

The lid (u = 1 at y = aspect) has no node in the u array (u at cell-centre
heights), so it cannot enter the divergence or the projection: no lid case here.
"""
import importlib

import pytest

import pressure_checks as pc

ASPECTS = [1.0, 2.0, 1.3]       # 1.3: dy != dx
NS = [16, 32]


def load(module, *names):
    try:
        mod = importlib.import_module(module)
    except ImportError as e:
        pytest.fail(f"{module} is not implemented yet ({e})")
    missing = [n for n in names if not hasattr(mod, n)]
    if missing:
        pytest.fail(f"{module} has no {', '.join(missing)}")
    return [getattr(mod, n) for n in names]


def grid(N, aspect):
    (make_grid,) = load("cavity.grid", "make_grid")
    return make_grid(N, aspect)


def ops():
    return load("cavity.operators", "gradient", "divergence", "pressure_laplacian")


@pytest.mark.parametrize("aspect", ASPECTS)
def test_nullspace_is_constants_only(aspect):
    """1. L(1) = 0; p = x, y, xy are NOT annihilated; one zero singular value."""
    _, _, L = ops()
    assert pc.check_nullspace(L, grid(16, aspect)) == []


@pytest.mark.parametrize("N", NS)
@pytest.mark.parametrize("aspect", ASPECTS)
def test_laplacian_is_divergence_of_neumann_gradient(aspect, N):
    """L(p) == divergence(gradient(p) with wall faces 0) at EVERY cell."""
    gradient, divergence, L = ops()
    assert pc.check_operator_consistency(gradient, divergence, L, grid(N, aspect)) == []


@pytest.mark.parametrize("N", NS)
@pytest.mark.parametrize("aspect", ASPECTS)
def test_divergence_is_conservative(aspect, N):
    """sum(divergence) dA = 0 for zero normal velocity on the walls (finding 2)."""
    _, divergence, _ = ops()
    assert pc.check_conservation(divergence, grid(N, aspect)) == []


@pytest.mark.parametrize("N", NS)
@pytest.mark.parametrize("aspect", ASPECTS)
def test_solve_recovers_pressure(aspect, N):
    """2. solve_pressure(L(p_ex)) = p_ex (1e-8 relative), mean 0."""
    _, _, L = ops()
    (solve_pressure,) = load("cavity.pressure", "solve_pressure")
    assert pc.check_solve(L, solve_pressure, grid(N, aspect)) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_incompatible_rhs_removes_only_the_incompatible_part(aspect):
    """3. DECISION: no exception; only the component along the left null vector
    is removed, so rhs = L(p_ex) + c ell returns p_ex (c = 1e-3 and 1e-14)."""
    _, _, L = ops()
    (solve_pressure,) = load("cavity.pressure", "solve_pressure")
    assert pc.check_compatibility(L, solve_pressure, grid(16, aspect)) == []


@pytest.mark.parametrize("N", NS)
@pytest.mark.parametrize("aspect", ASPECTS)
def test_projection(aspect, N):
    """4-6. Divergence-free at every cell (1e-10 relative), wall faces exactly
    unchanged, u - gradient(p) on interior faces, idempotent."""
    gradient, divergence, _ = ops()
    (project,) = load("cavity.pressure", "project")
    assert pc.check_projection(divergence, gradient, project, grid(N, aspect)) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_projection_removes_gradient_fields(aspect):
    """7. A gradient field with zero normal derivative on the walls is removed,
    up to a residual that converges (order >= 1.5) with N = 16, 32, 64."""
    (make_grid,) = load("cavity.grid", "make_grid")
    (project,) = load("cavity.pressure", "project")
    assert pc.check_gradient_removed(make_grid, project, aspect) == []
