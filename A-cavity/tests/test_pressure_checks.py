"""Tests of the TESTS: the checks in pressure_checks.py must pass on the
verifier's own 2nd-order MAC reference (mac2.py) and must FAIL on deliberately
broken variants that reproduce the reviewer's findings 1 and 2
(doc/review_operators.md). No solver code involved."""
import numpy as np
import pytest

import mac2
import pressure_checks as pc

ASPECTS = [1.0, 2.0, 1.3]


@pytest.mark.parametrize("aspect", ASPECTS)
def test_reference_passes_every_check(aspect):
    for N in (16, 32):
        g = mac2.make_grid(N, aspect)
        assert pc.check_conservation(mac2.divergence, g) == []
        assert pc.check_operator_consistency(mac2.gradient, mac2.divergence,
                                             mac2.pressure_laplacian, g) == []
        assert pc.check_solve(mac2.pressure_laplacian, mac2.solve_pressure, g) == []
        assert pc.check_projection(mac2.divergence, mac2.gradient, mac2.project, g) == []
    g = mac2.make_grid(16, aspect)
    assert pc.check_nullspace(mac2.pressure_laplacian, g) == []
    assert pc.check_compatibility(mac2.pressure_laplacian, mac2.solve_pressure, g) == []
    assert pc.check_gradient_removed(mac2.make_grid, mac2.project, aspect) == []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_extrapolated_wall_gradient_is_caught(aspect):
    """Finding 1: L = D(G p) with the wall-face gradient extrapolated."""
    g = mac2.make_grid(16, aspect)
    problems = pc.check_nullspace(mac2.broken_pressure_laplacian, g)
    assert any("p = x is in the null space" in s for s in problems)
    assert any("near-zero singular values" in s for s in problems)
    assert pc.check_operator_consistency(mac2.gradient, mac2.divergence,
                                         mac2.broken_pressure_laplacian, g) != []


def _nonconservative_divergence(g, u, v):
    """Finding 2, full-rank kind: an extra term in ONE corner cell, so
    sum(D) dA != 0 and no weighting of the cells telescopes. (A defect applied to
    a whole column would not do: any tensor-product divergence Dx(x)I + I(x)Dy
    has the left null vector lx(x)ly, so a projection still zeroes it.)"""
    D = mac2.divergence(g, u, v)
    D[0, 0] += 0.3 * u[0, 1] / g["dx"]
    return D


def _reweighted_divergence(g, u, v):
    """Finding 2, rank-deficient kind: the first column also sees the flux
    difference of column 1. sum(D) != 0, but a non-uniform weighting still
    telescopes, so a projection can zero it in every cell."""
    D = mac2.divergence(g, u, v)
    D[:, 0] += 0.3 * (u[:, 2] - u[:, 1]) / g["dx"]
    return D


def _lstsq_tools(divergence):
    """Pressure operator and a least-squares projection built on `divergence`,
    consistent with it (so only the non-conservation can make it fail)."""
    def gradient0(g, p):
        Gx, Gy = mac2.gradient(g, p)
        Gx[:, [0, -1]] = 0.0
        Gy[[0, -1], :] = 0.0
        return Gx, Gy

    def L(g, p):
        return divergence(g, *gradient0(g, p))

    def project(g, u, v):
        A = pc.assemble(L, g)
        p = np.linalg.lstsq(A, divergence(g, u, v).ravel(), rcond=None)[0]
        p = (p - p.mean()).reshape(g["Ny"], g["Nx"])
        Gx, Gy = mac2.gradient(g, p)
        u, v = u.copy(), v.copy()
        u[:, 1:-1] -= Gx[:, 1:-1]
        v[1:-1, :] -= Gy[1:-1, :]
        return u, v, p
    return L, project


@pytest.mark.parametrize("aspect", ASPECTS)
def test_nonconservative_divergence_is_caught(aspect):
    g = mac2.make_grid(16, aspect)
    u, v = pc.random_velocity(g)
    assert abs(np.sum(_nonconservative_divergence(g, u, v))) > 1e-3  # really not conservative
    L, project = _lstsq_tools(_nonconservative_divergence)
    assert pc.check_operator_consistency(mac2.gradient, _nonconservative_divergence, L, g) == []
    problems = pc.check_projection(_nonconservative_divergence, mac2.gradient, project, g)
    assert any("divergence after projection" in s for s in problems)
    assert pc.check_conservation(_nonconservative_divergence, g) != []


@pytest.mark.parametrize("aspect", ASPECTS)
def test_reweighted_divergence_needs_the_conservation_check(aspect):
    """The projection check alone misses this one; check_conservation catches it."""
    g = mac2.make_grid(16, aspect)
    L, project = _lstsq_tools(_reweighted_divergence)
    assert pc.check_projection(_reweighted_divergence, mac2.gradient, project, g) == []
    assert pc.check_conservation(_reweighted_divergence, g) != []


def test_pinned_cell_solver_is_caught():
    """Pinning p in one cell (replacing its equation) puts any incompatible part
    of rhs into that cell: fails the compatibility decision, though it passes
    check_solve on a compatible rhs."""
    g = mac2.make_grid(16, 1.0)

    def pinned(g, rhs):
        A = pc.assemble(mac2.pressure_laplacian, g)
        b = np.asarray(rhs, float).ravel().copy()
        A[0, :] = 0.0
        A[0, 0] = 1.0
        b[0] = 0.0
        p = np.linalg.solve(A, b)
        return (p - p.mean()).reshape(g["Ny"], g["Nx"])
    assert pc.check_solve(mac2.pressure_laplacian, pinned, g) == []
    problems = pc.check_compatibility(mac2.pressure_laplacian, pinned, g)
    assert any("incompatible part 1e-03" in s for s in problems)


def test_wall_face_change_is_caught():
    g = mac2.make_grid(16, 1.0)

    def leaky(g, u, v):
        u1, v1, p = mac2.project(g, u, v)
        u1[:, 0] -= 1e-3
        return u1, v1, p
    assert any("wall-face" in s for s in pc.check_projection(mac2.divergence, mac2.gradient,
                                                             leaky, g))
