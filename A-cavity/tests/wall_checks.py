"""Checks for the momentum wall closures (milestone 3b): the lid u = U on y = H
and tangential no-slip on the other walls. Written from SPEC.md and the
milestone-3b proposal in next_session_for_verifier.md (reviewer, 2026-11-30);
no solver code was read.

PROPOSED INTERFACE (not yet in SPEC.md; the group must agree on it):

    # src/cavity/operators.py
    advection(g, u, v, *, lid=None) -> (Au, Av)
    diffusion(g, u, v, *, lid=None) -> (Lu, Lv)
      lid=None : no tangential wall values (as before; interior unchanged)
      lid=U    : cavity walls: tangential u = U on y = H, u = 0 on y = 0;
                 tangential v = 0 on x = 0 and x = 1. Normal velocities are the
                 wall faces of the u, v arrays.
      Outputs are only meaningful on INTERIOR faces: Au, Lu at u[:, 1:-1];
      Av, Lv at v[1:-1, :].

How the wall value enters (ghost cell, wall-inclusive stencil, ...) is the
builder's choice; nothing here depends on it.

Checks (each returns a list of problems, empty = OK):
  1. check_interior_unchanged   lid=U equals lid=None at >= MARGIN from every wall
  2. near_wall_orders            max error over ALL interior faces: order >= 1
                                 (diffusion), >= 2 (advection)
  3. dirichlet_orders            steady problem diffusion(lid) = f, solved for the
                                 interior faces: max error order >= 2
  4. check_lid_locality          lid=U minus lid=0: only near y = H, linear in U,
                                 Lv unchanged
  5. check_lid_sign              u = v = 0, lid = 1: Lu > 0 in the top row of u
Not tested: pointwise values at the corners, time stepping, the projection.

Manufactured field (exactly divergence-free, smooth, satisfies the cavity wall
values u(x,0) = 0, u(x,H) = U, v(0,y) = v(1,y) = 0; normal wall values free):
    psi = U H s^4 / 4 + C H A(x) B(s),   s = y / H
    A(x) = x^2 (1-x)^2 e^x,   B(s) = s^2 (1-s)^2 e^(0.7 s)
    u = dpsi/dy,  v = -dpsi/dx
A'(0) = A'(1) = 0 and B'(0) = B'(1) = 0 give the wall values. The second
derivatives of the TANGENTIAL velocity at each wall are nonzero (u_yy at y = 0, H;
v_xx at x = 0, 1), so a linear ghost cell (O(1) local error ~ u''/4) is caught;
a field odd about the wall (sin) would hide it. Non-polynomial (exponential
factors), so no finite stencil reproduces it exactly.
"""
from __future__ import annotations

import inspect
from math import comb

import numpy as np

import harness as h

C = 10.0                  # size of the x-dependent part (u, v of order 1)
KB = 0.7                  # exponent in B
MARGIN = 0.2              # as in discretization_checks
REACH_CELLS = 4           # how far (in cells) the lid may act below y = H
NS = (16, 32, 64)
NS_DIRICHLET = (8, 16, 32)
TOL = 0.3                 # order tolerance, as in check_order
REL = 1e-12               # "unchanged / zero", relative


# Manufactured field ----------------------------------------------------------

def _P(s):
    """P = s^2 (1-s)^2 = s^2 - 2 s^3 + s^4 and its first three derivatives."""
    return (s**2 - 2 * s**3 + s**4, 2 * s - 6 * s**2 + 4 * s**3,
            2 - 12 * s + 12 * s**2, -12 + 24 * s)


def _P_exp(s, k):
    """(P e^{k s})^(n) for n = 0..3, by Leibniz."""
    P = _P(s)
    e = np.exp(k * s)
    return [e * sum(comb(n, j) * k ** (n - j) * P[j] for j in range(n + 1)) for n in range(4)]


def cavity_field(x, y, aspect=1.0, U=1.0) -> dict:
    """u, v and the exact advection and Laplacian at points (x, y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    H = aspect
    s = y / H
    A = _P_exp(x, 1.0)
    B = _P_exp(s, KB)
    # psi derivatives (d/dy = d/ds / H)
    p_y = U * s**3 + C * A[0] * B[1]
    p_yy = 3 * U * s**2 / H + C * A[0] * B[2] / H
    p_yyy = 6 * U * s / H**2 + C * A[0] * B[3] / H**2
    p_x = C * H * A[1] * B[0]
    p_xx = C * H * A[2] * B[0]
    p_xxx = C * H * A[3] * B[0]
    p_xy = C * A[1] * B[1]
    p_xxy = C * A[2] * B[1]
    p_xyy = C * A[1] * B[2] / H
    u, v = p_y, -p_x
    ux, uy, vx, vy = p_xy, p_yy, -p_xx, -p_xy
    return {"u": u, "v": v,
            "ux": ux, "uy": uy, "vx": vx, "vy": vy,
            "adv_u": u * ux + v * uy, "adv_v": u * vx + v * vy,
            "lap_u": p_xxy + p_yyy, "lap_v": -p_xxx - p_xyy}


def _pts(g, var):
    return np.meshgrid(*(np.asarray(a, float) for a in g[f"{var}_at"]))


def field_on_grid(g, aspect, U=1.0):
    eu = cavity_field(*_pts(g, "u"), aspect, U)
    ev = cavity_field(*_pts(g, "v"), aspect, U)
    return eu, ev


def _rel(a, b):
    return float(np.max(np.abs(a)) / max(np.max(np.abs(b)), 1e-300))


def has_lid(fn) -> bool:
    """True if fn accepts the keyword lid= (milestone 3b implemented)."""
    try:
        return "lid" in inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False


# 1. Interior unchanged --------------------------------------------------------

def check_interior_unchanged(advection, diffusion, g, aspect, U=1.0) -> list[str]:
    eu, ev = field_on_grid(g, aspect, U)
    u, v = eu["u"], ev["v"]
    problems = []
    for name, op in (("advection", advection), ("diffusion", diffusion)):
        a0 = [np.asarray(a, float) for a in op(g, u.copy(), v.copy())]
        a1 = [np.asarray(a, float) for a in op(g, u.copy(), v.copy(), lid=U)]
        for comp, var, x0, x1 in (("u", "u", a0[0], a1[0]), ("v", "v", a0[1], a1[1])):
            X, Y = _pts(g, var)
            m = (X >= MARGIN) & (X <= 1 - MARGIN) & (Y >= MARGIN) & (Y <= aspect - MARGIN)
            if x1.shape != X.shape:
                problems.append(f"{name}(lid={U}) {comp}-output has shape {x1.shape}, "
                                f"expected {X.shape}")
                continue
            r = _rel(x1[m] - x0[m], x0[m])
            if not np.isfinite(r) or r > REL:
                problems.append(f"{name} {comp}-component changes with lid={U} at >= {MARGIN} "
                                f"from the walls: {r:.2e} relative")
    return problems


# 2. Near-wall local consistency -----------------------------------------------

def interior_face_errors(advection, diffusion, g, aspect, U=1.0) -> dict:
    """Max |numerical - exact| over ALL interior faces (u[:, 1:-1], v[1:-1, :]),
    with lid=U. inf if the output is not finite there."""
    eu, ev = field_on_grid(g, aspect, U)
    Au, Av = advection(g, eu["u"].copy(), ev["v"].copy(), lid=U)
    Lu, Lv = diffusion(g, eu["u"].copy(), ev["v"].copy(), lid=U)
    out = {}
    for name, num, ex, sl in (("adv_u", Au, eu["adv_u"], np.s_[:, 1:-1]),
                              ("adv_v", Av, ev["adv_v"], np.s_[1:-1, :]),
                              ("lap_u", Lu, eu["lap_u"], np.s_[:, 1:-1]),
                              ("lap_v", Lv, ev["lap_v"], np.s_[1:-1, :])):
        num = np.asarray(num, float)
        if num.shape != ex.shape or not np.all(np.isfinite(num[sl])):
            out[name] = float("inf")
        else:
            out[name] = float(np.max(np.abs(num[sl] - ex[sl])))
    return out


def _orders(make_grid, error_fn, aspect, Ns) -> dict:
    runs = [error_fn(make_grid(N, aspect)) for N in Ns]
    out = {}
    for c in runs[0]:
        es = [r[c] for r in runs]
        if not all(np.isfinite(es)) or min(es) <= 0:
            out[c] = (float("nan"), es)
        else:
            out[c] = (h.order_from_errors(es, [1 / N for N in Ns]), es)
    return out


def near_wall_orders(make_grid, advection, diffusion, aspect, U=1.0, Ns=NS) -> dict:
    return _orders(make_grid, lambda g: interior_face_errors(advection, diffusion, g, aspect, U),
                   aspect, Ns)


def check_min_order(orders: dict, minimum: dict, tol: float = TOL) -> list[str]:
    """Each term's order >= minimum[term] - tol, and its error decreases monotonically."""
    problems = []
    for c, (p, es) in orders.items():
        want = minimum[c]
        if not np.isfinite(p) or p < want - tol:
            problems.append(f"{c}: observed order {p:.2f}, expected >= {want} "
                            f"(errors {', '.join(f'{e:.2e}' for e in es)})")
        elif not all(a > b for a, b in zip(es, es[1:])):
            problems.append(f"{c}: error does not decrease monotonically ({es})")
    return problems


NEAR_WALL_MIN = {"adv_u": 2.0, "adv_v": 2.0, "lap_u": 1.0, "lap_v": 1.0}


# 3. Global accuracy: steady Dirichlet problem ---------------------------------

def dirichlet_errors(diffusion, g, aspect, U=1.0) -> dict:
    """Solve diffusion(lid=U) = exact Laplacian for the interior faces of u (and,
    separately, of v), the wall faces held at the exact values. The map from the
    interior unknowns to the interior outputs is affine; it is assembled column
    by column. Returns the max error of the solution over the interior faces."""
    eu, ev = field_on_grid(g, aspect, U)
    out = {}
    for comp, sl, k in (("u", np.s_[:, 1:-1], 0), ("v", np.s_[1:-1, :], 1)):
        base = [eu["u"].copy(), ev["v"].copy()]
        exact = base[k][sl].copy()

        def F(w):
            arrs = [base[0].copy(), base[1].copy()]
            arrs[k][sl] = w.reshape(exact.shape)
            return np.asarray(diffusion(g, arrs[0], arrs[1], lid=U)[k], float)[sl].ravel()

        n = exact.size
        b = F(np.zeros(n))
        M = np.empty((n, n))
        e = np.zeros(n)
        for j in range(n):
            e[j] = 1.0
            M[:, j] = F(e) - b
            e[j] = 0.0
        f = (eu if k == 0 else ev)[f"lap_{comp}"][sl].ravel()
        try:
            w = np.linalg.solve(M, f - b)
        except np.linalg.LinAlgError:
            out[f"dirichlet_{comp}"] = float("inf")
            continue
        err = np.max(np.abs(w - exact.ravel()))
        out[f"dirichlet_{comp}"] = float(err) if np.isfinite(err) else float("inf")
    return out


def dirichlet_orders(make_grid, diffusion, aspect, U=1.0, Ns=NS_DIRICHLET) -> dict:
    return _orders(make_grid, lambda g: dirichlet_errors(diffusion, g, aspect, U), aspect, Ns)


DIRICHLET_MIN = {"dirichlet_u": 2.0, "dirichlet_v": 2.0}


# 4. The lid value is used, locally and linearly --------------------------------

def _random_velocity(g, seed=0):
    r = np.random.default_rng(seed)
    u = r.standard_normal((g["Ny"], g["Nx"] + 1))
    v = r.standard_normal((g["Ny"] + 1, g["Nx"]))
    u[:, [0, -1]] = 0.0
    v[[0, -1], :] = 0.0
    return u, v


def check_lid_locality(advection, diffusion, g, aspect, seed=0) -> list[str]:
    """op(lid=U) - op(lid=0) on a random field: nonzero only within REACH_CELLS
    cells of y = H; exactly linear in U (U = 2 gives twice the U = 1 change);
    Lv does not change. Diffusion's Lu must change in the top row of u."""
    u, v = _random_velocity(g, seed)
    problems = []
    H, dy = g["yf"][-1], g["dy"]
    for name, op in (("diffusion", diffusion), ("advection", advection)):
        r0, r1, r2 = ([np.asarray(a, float) for a in op(g, u.copy(), v.copy(), lid=U)]
                      for U in (0.0, 1.0, 2.0))
        for k, (comp, var, sl) in enumerate((("u", "u", np.s_[:, 1:-1]),
                                             ("v", "v", np.s_[1:-1, :]))):
            d1, d2 = (r1[k] - r0[k])[sl], (r2[k] - r0[k])[sl]
            scale = max(np.max(np.abs(r0[k][sl])), 1.0)
            Y = _pts(g, var)[1][sl]
            far = Y < H - REACH_CELLS * dy - 1e-12
            if np.max(np.abs(d1[far]), initial=0.0) > REL * scale:
                problems.append(f"{name} {comp}: lid changes faces more than {REACH_CELLS} "
                                f"cells below y = H (max {np.max(np.abs(d1[far])):.2e})")
            if np.max(np.abs(d2 - 2 * d1)) > 1e-10 * max(np.max(np.abs(d1)), scale * REL):
                problems.append(f"{name} {comp}: change is not linear in the lid speed")
            if name == "diffusion" and comp == "v" and np.max(np.abs(d1)) > REL * scale:
                problems.append("diffusion: Lv depends on the lid speed")
            if name == "diffusion" and comp == "u":
                top = d1[-1, :]
                if not np.all(np.abs(top) > 1e-8 * scale):
                    problems.append("diffusion: Lu in the top row of u does not change with "
                                    "the lid speed (lid value not used)")
    return problems


# 5. Sign ----------------------------------------------------------------------

def check_lid_sign(diffusion, g) -> list[str]:
    """u = v = 0 and lid = 1: the lid drags the fluid in +x, so Lu > 0 in the top
    row of u (interior faces). Other rows are not tested."""
    u = np.zeros((g["Ny"], g["Nx"] + 1))
    v = np.zeros((g["Ny"] + 1, g["Nx"]))
    Lu, _ = diffusion(g, u, v, lid=1.0)
    top = np.asarray(Lu, float)[-1, 1:-1]
    if not np.all(np.isfinite(top)) or not np.all(top > 0):
        return [f"Lu in the top row is not positive with lid = 1 (min {np.min(top):.3g})"]
    return []
