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

What is tested: the truncation error of each of the four terms, at points at
least MARGIN from every wall, on a smooth manufactured field (mms.py). Wall
closures are NOT tested here: they depend on how the boundary conditions are
applied, which is a later milestone.
"""
from __future__ import annotations

import numpy as np

import harness as h
from mms import evaluate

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
    out = {}
    for name, num, ex, m in (("adv_u", Au, eu["adv_u"], mu), ("adv_v", Av, ev["adv_v"], mv),
                             ("lap_u", Lu, eu["lap_u"], mu), ("lap_v", Lv, ev["lap_v"], mv)):
        num = np.asarray(num, float)
        if num.shape != ex.shape or not np.all(np.isfinite(num[m])):
            out[name] = float("inf")
        else:
            out[name] = float(np.max(np.abs(num[m] - ex[m])))
    return out


def observed_orders(make_grid, advection, diffusion, aspect=1.0, Ns=NS) -> dict:
    """{term: (order, [errors])}, order from a least-squares fit over Ns."""
    errs = {c: [] for c in COMPONENTS}
    for N in Ns:
        e = operator_errors(advection, diffusion, make_grid(N, aspect), aspect)
        for c in COMPONENTS:
            errs[c].append(e[c])
    out = {}
    for c in COMPONENTS:
        es = errs[c]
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
