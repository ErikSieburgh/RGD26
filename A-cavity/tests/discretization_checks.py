"""Order-of-accuracy checks for the spatial discretization (advection, diffusion)
on the staggered grid. Written from SPEC.md and the group's decisions; no solver
code was read.

PROPOSED INTERFACE (not yet in SPEC.md; the group must agree on it):

    # src/cavity/operators.py
    def advection(g, u, v) -> (Au, Av)
    def diffusion(g, u, v) -> (Lu, Lv)

    g    : grid dict from cavity.grid.make_grid (see grid_checks.py)
    u    : (Ny, Nx+1) at g["u_at"];  v : (Ny+1, Nx) at g["v_at"]  (walls included)
    Au   = (u.grad) u  at u-points, Av = (u.grad) v at v-points   (+ sign, no 1/Re)
    Lu   = laplacian(u) at u-points, Lv = laplacian(v) at v-points (no 1/Re)
    Outputs have the same shapes as u and v. Convective or conservative form are
    both fine: they agree for the divergence-free test field.

    def gradient(g, p) -> (Gx, Gy)           p (Ny, Nx) at g["p_at"];
                                             Gx = dp/dx at u-points, Gy = dp/dy at v-points
    def divergence(g, u, v) -> D             D = du/dx + dv/dy at cell centres, (Ny, Nx)
    def pressure_laplacian(g, p) -> L        the operator the pressure equation uses, (Ny, Nx)
                                             must equal divergence(gradient(p)) in the interior

What is tested: the truncation error of each term, at points at
least MARGIN from every wall, on a smooth manufactured field (mms.py). Wall
closures are NOT tested here: they depend on how the boundary conditions are
applied, which is a later milestone.
"""
from __future__ import annotations

import numpy as np

import harness as h
from mms import compressible, evaluate, pressure

MARGIN = 0.2              # physical distance from the walls; >= 3 cells at N = 16
NS = (16, 32, 64)
COMPONENTS = ("adv_u", "adv_v", "lap_u", "lap_v")


def _points(g, var):
    xs, ys = g[f"{var}_at"]
    return np.meshgrid(np.asarray(xs, float), np.asarray(ys, float))


def _interior(X, Y, aspect):
    return (X >= MARGIN) & (X <= 1 - MARGIN) & (Y >= MARGIN) & (Y <= aspect - MARGIN)


def operator_errors(advection, diffusion, g, aspect=1.0) -> dict:
    """Max |numerical - exact| over interior points, per term. inf if the term
    has the wrong shape or is non-finite in the interior."""
    Xu, Yu = _points(g, "u")
    Xv, Yv = _points(g, "v")
    eu, ev = evaluate(Xu, Yu, aspect), evaluate(Xv, Yv, aspect)
    Au, Av = advection(g, eu["u"], ev["v"])
    Lu, Lv = diffusion(g, eu["u"], ev["v"])
    mu, mv = _interior(Xu, Yu, aspect), _interior(Xv, Yv, aspect)
    return _errors((("adv_u", Au, eu["adv_u"], mu), ("adv_v", Av, ev["adv_v"], mv),
                    ("lap_u", Lu, eu["lap_u"], mu), ("lap_v", Lv, ev["lap_v"], mv)))


def _errors(items) -> dict:
    out = {}
    for name, num, ex, m in items:
        num = np.asarray(num, float)
        if num.shape != ex.shape or not np.all(np.isfinite(num[m])):
            out[name] = float("inf")
        else:
            out[name] = float(np.max(np.abs(num[m] - ex[m])))
    return out


def pressure_errors(gradient, divergence, g, aspect=1.0) -> dict:
    """Max interior error of dp/dx, dp/dy (pressure field) and of the divergence
    (a field that is NOT divergence-free)."""
    Xp, Yp = _points(g, "p")
    Xu, Yu = _points(g, "u")
    Xv, Yv = _points(g, "v")
    Gx, Gy = gradient(g, pressure(Xp, Yp, aspect)["p"])
    D = divergence(g, compressible(Xu, Yu, aspect)["u"], compressible(Xv, Yv, aspect)["v"])
    return _errors((
        ("grad_x", Gx, pressure(Xu, Yu, aspect)["px"], _interior(Xu, Yu, aspect)),
        ("grad_y", Gy, pressure(Xv, Yv, aspect)["py"], _interior(Xv, Yv, aspect)),
        ("div", D, compressible(Xp, Yp, aspect)["div"], _interior(Xp, Yp, aspect))))


def poisson_mismatch(gradient, divergence, pressure_laplacian, g, aspect=1.0, seed=0) -> float:
    """max |L(p) - D(G(p))| / max |L(p)| over interior cell centres, for a RANDOM p.

    Zero (round-off) only if the pressure equation uses exactly the discrete
    divergence of the discrete gradient. Any other Laplacian, even a 4th-order
    one, leaves a divergence in the velocity after the projection."""
    Xp, Yp = _points(g, "p")
    p = np.random.default_rng(seed).standard_normal(Xp.shape)
    L = np.asarray(pressure_laplacian(g, p), float)
    DG = np.asarray(divergence(g, *gradient(g, p)), float)
    m = _interior(Xp, Yp, aspect)
    if L.shape != DG.shape or not (np.all(np.isfinite(L[m])) and np.all(np.isfinite(DG[m]))):
        return float("inf")
    return float(np.max(np.abs(L[m] - DG[m])) / np.max(np.abs(L[m])))


def observed_orders(make_grid, advection, diffusion, aspect=1.0, Ns=NS) -> dict:
    """{term: (order, [errors])} for advection and diffusion."""
    return orders_from(make_grid, lambda g: operator_errors(advection, diffusion, g, aspect),
                       aspect, Ns)


def pressure_orders(make_grid, gradient, divergence, aspect=1.0, Ns=NS) -> dict:
    """{term: (order, [errors])} for the gradient and the divergence."""
    return orders_from(make_grid, lambda g: pressure_errors(gradient, divergence, g, aspect),
                       aspect, Ns)


def orders_from(make_grid, error_fn, aspect, Ns=NS) -> dict:
    """Order from a least-squares fit of log(error) vs log(1/N) over Ns."""
    runs = [error_fn(make_grid(N, aspect)) for N in Ns]
    out = {}
    for c in runs[0]:
        es = [r[c] for r in runs]
        if not all(np.isfinite(es)) or min(es) <= 0:
            out[c] = (float("nan"), es)
        else:
            out[c] = (h.order_from_errors(es, [1 / N for N in Ns]), es)
    return out


def check_order(orders: dict, expected: float = 4.0, tol: float = 0.3) -> list[str]:
    """Problems if any term's observed order is not expected +- tol, or its error
    does not decrease monotonically with refinement."""
    problems = []
    for c, (p, es) in orders.items():
        if not np.isfinite(p) or abs(p - expected) > tol:
            problems.append(f"{c}: observed order {p:.2f}, expected {expected} "
                            f"(errors {', '.join(f'{e:.2e}' for e in es)})")
        elif not all(a > b for a, b in zip(es, es[1:])):
            problems.append(f"{c}: error does not decrease monotonically ({es})")
    return problems
