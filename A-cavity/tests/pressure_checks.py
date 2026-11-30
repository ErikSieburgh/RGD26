"""Checks for the pressure solve and the projection (milestone 4). Written from
SPEC.md and next_session_for_verifier.md only; no solver code was read.

PROPOSED INTERFACE (not yet in SPEC.md; the group must agree on it):

    # src/cavity/pressure.py
    def solve_pressure(g, rhs) -> p      (Ny, Nx) at p-points; solves pressure_laplacian(g, p) = rhs
                                         with mean(p) = 0. If rhs is not in the range of the operator,
                                         removes only its incompatible part (see check_compatibility).
    def project(g, u, v) -> (u, v, p)    u (Ny, Nx+1), v (Ny+1, Nx); returns u - dp/dx, v - dp/dy
                                         on INTERIOR faces, p = solve_pressure(g, divergence(g, u, v));
                                         wall-face normal velocities returned unchanged.

    # src/cavity/operators.py (existing names)
    gradient(g, p), divergence(g, u, v), pressure_laplacian(g, p)

WALL ASSUMPTION (standard MAC, not yet agreed by the group): the normal velocity
on the wall faces is prescribed, the projection changes only interior faces, so
the wall-face gradient never acts (homogeneous Neumann). Consequence tested in
check_operator_consistency: pressure_laplacian(p) == divergence(G0 p) at EVERY
cell, where G0 = gradient(p) with the wall-face values set to 0.

DECISION (verifier, check_compatibility): solve_pressure does NOT raise. It removes
exactly the incompatible part of rhs, i.e. its component along the left null
vector ell of the operator (ell ~ constant when the divergence is conservative),
and solves for the rest: for rhs = L(p_ex) + c * ell it returns p_ex (mean 0).
A solver that pins one cell and dumps the incompatibility there fails this.
Why not raise: inside a projection, a second pass gets a rhs that is pure
round-off, whose "incompatible fraction" is O(1); a relative-tolerance check then
raises on noise (found when testing these checks). A non-conservative divergence
(review finding 2) is still caught, by check_projection (divergence at every cell).

Nothing here depends on the near-wall ORDER of the operators (2nd-order
conservative or 4th-order one-sided): all checks are exact algebraic properties,
except check_gradient_removed, which only asks for convergence (order >= 1.5).

Each check returns a list of problems (empty = OK).
"""
from __future__ import annotations

import numpy as np

SEED = 0
NULL_TOL = 1e-8        # singular value counted as zero, relative to the largest


def _rng(seed=SEED):
    return np.random.default_rng(seed)


def random_p(g, seed=SEED):
    p = _rng(seed).standard_normal((g["Ny"], g["Nx"]))
    return p - p.mean()


def random_velocity(g, seed=SEED):
    """Random u, v with zero normal velocity on every wall face (the cavity)."""
    r = _rng(seed + 1)
    u = r.standard_normal((g["Ny"], g["Nx"] + 1))
    v = r.standard_normal((g["Ny"] + 1, g["Nx"]))
    u[:, [0, -1]] = 0.0
    v[[0, -1], :] = 0.0
    return u, v


def _rel(a, b):
    return float(np.max(np.abs(a)) / max(np.max(np.abs(b)), 1e-300))


def assemble(L, g) -> np.ndarray:
    """Dense matrix of the linear map p -> L(g, p), column by column."""
    n = g["Nx"] * g["Ny"]
    M = np.empty((n, n))
    e = np.zeros(n)
    for k in range(n):
        e[k] = 1.0
        M[:, k] = np.asarray(L(g, e.reshape(g["Ny"], g["Nx"])), float).ravel()
        e[k] = 0.0
    return M


# 1. Null space ---------------------------------------------------------------

def check_nullspace(L, g) -> list[str]:
    """The pressure operator annihilates constants and nothing else.
    (a) L(1) ~ 0;  (b) p = x, y, xy give a clearly nonzero L(p);
    (c) exactly one singular value below NULL_TOL * largest, its vector constant."""
    problems = []
    X, Y = np.meshgrid(*g["p_at"])
    scale = 1.0 / min(g["dx"], g["dy"]) ** 2          # size of L on an O(1) field
    r1 = _rel(L(g, np.ones_like(X)), np.ones_like(X)) / scale
    if r1 > 1e-10:
        problems.append(f"L(1) is not ~0: {r1:.2e} relative")
    for name, p in (("x", X), ("y", Y), ("xy", X * Y)):
        r = _rel(L(g, p), p) / scale
        if r < 1e-3:
            problems.append(f"p = {name} is in the null space: |L p| = {r:.2e} relative "
                            "(wall-face gradient not switched off?)")
    if g["Nx"] * g["Ny"] <= 2048:
        _, s, Vt = np.linalg.svd(assemble(L, g))
        k = int(np.sum(s < NULL_TOL * s[0]))
        if k != 1:
            problems.append(f"{k} near-zero singular values (expected 1); "
                            f"smallest: {', '.join(f'{x:.1e}' for x in s[-min(k + 1, 9):] / s[0])}")
        else:
            w = Vt[-1]
            if np.std(w) > 1e-8 * np.max(np.abs(w)):
                problems.append("the null vector is not constant")
    return problems


# 2. Operator consistency (Neumann = wall-face gradient off) --------------------

def check_operator_consistency(gradient, divergence, L, g, seed=SEED) -> list[str]:
    """L(p) == divergence(G0 p) at every cell, walls included, for random p."""
    p = random_p(g, seed)
    Gx, Gy = (np.array(a, float) for a in gradient(g, p))
    Gx[:, [0, -1]] = 0.0
    Gy[[0, -1], :] = 0.0
    DG = np.asarray(divergence(g, Gx, Gy), float)
    Lp = np.asarray(L(g, p), float)
    if Lp.shape != DG.shape:
        return [f"pressure_laplacian shape {Lp.shape}, divergence shape {DG.shape}"]
    r = _rel(Lp - DG, Lp)
    if r > 1e-12:
        j, i = np.unravel_index(np.argmax(np.abs(Lp - DG)), Lp.shape)
        return [f"pressure_laplacian != divergence(gradient with wall faces 0): {r:.2e} "
                f"relative, worst at cell (j={j}, i={i}) of ({g['Ny']}, {g['Nx']})"]
    return []


# 2b. Discrete mass conservation (review finding 2) --------------------------------

def check_conservation(divergence, g, seed=SEED) -> list[str]:
    """sum(D) dx dy == net outflow through the walls, which is 0 for zero normal
    velocity on every wall face. A non-conservative divergence can still be
    zeroed in every cell by a projection if it has a non-constant left null
    vector, and ANY tensor-product divergence Dx(x)I + I(x)Dy has one (lx(x)ly:
    each 1D operator maps n-1 interior faces to n cells). So check_projection
    alone does not cover this."""
    u, v = random_velocity(g, seed)
    D = np.asarray(divergence(g, u, v), float)
    total = abs(np.sum(D)) * g["dx"] * g["dy"]
    scale = np.sum(np.abs(D)) * g["dx"] * g["dy"]
    if total > 1e-12 * scale:
        return [f"sum(divergence) dA = {total:.2e} for zero wall flux "
                f"(relative {total / scale:.2e}); not conservative"]
    return []


# 3. Solve ---------------------------------------------------------------------

def check_solve(L, solve_pressure, g, seed=SEED) -> list[str]:
    problems = []
    p_ex = random_p(g, seed)
    p = np.asarray(solve_pressure(g, L(g, p_ex)), float)
    if p.shape != p_ex.shape:
        return [f"solve_pressure returned shape {p.shape}, expected {p_ex.shape}"]
    r = _rel(p - p_ex, p_ex)
    if r > 1e-8:
        problems.append(f"p not recovered: {r:.2e} relative error")
    m = abs(p.mean()) / np.max(np.abs(p))
    if m > 1e-12:
        problems.append(f"mean(p) = {m:.2e} relative, expected 0")
    return problems


# 4. Compatibility ---------------------------------------------------------------

def check_compatibility(L, solve_pressure, g, seed=SEED) -> list[str]:
    """rhs = L(p_ex) + c * ell, with an incompatible part of 1e-3 and of 1e-14
    (round-off) relative: solve_pressure must return p_ex (mean 0) without raising.
    ell is the left null vector of the assembled operator, so this does not
    assume the operator is conservative."""
    problems = []
    U, _, _ = np.linalg.svd(assemble(L, g))
    ell = U[:, -1].reshape(g["Ny"], g["Nx"])           # left null vector, |ell| = 1
    p_ex = random_p(g, seed)
    rhs = np.asarray(L(g, p_ex), float)
    size = np.linalg.norm(rhs)
    for c in (1e-3, 1e-14):
        try:
            p = np.asarray(solve_pressure(g, rhs + c * size * ell), float)
        except Exception as e:                          # noqa: BLE001
            problems.append(f"incompatible part {c:.0e}: solve_pressure raised {e!r}")
            continue
        r = _rel(p - p_ex, p_ex)
        if r > 1e-8:
            problems.append(f"incompatible part {c:.0e}: p differs from p_ex by {r:.2e} "
                            "(more than the incompatible component removed?)")
    return problems


# 5-7. Projection --------------------------------------------------------------

def check_projection(divergence, gradient, project, g, seed=SEED) -> list[str]:
    """Divergence-free at every cell; wall faces untouched; u_out = u - grad p on
    interior faces with the returned p; idempotent."""
    problems = []
    u, v = random_velocity(g, seed)
    D0 = np.asarray(divergence(g, u, v), float)
    u1, v1, p = (np.asarray(a, float) for a in project(g, u.copy(), v.copy()))
    if u1.shape != u.shape or v1.shape != v.shape:
        return [f"project returned shapes {u1.shape}, {v1.shape}; expected {u.shape}, {v.shape}"]

    D1 = np.asarray(divergence(g, u1, v1), float)
    r = _rel(D1, D0)
    if r > 1e-10:
        j, i = np.unravel_index(np.argmax(np.abs(D1)), D1.shape)
        problems.append(f"divergence after projection {r:.2e} relative, worst at cell "
                        f"(j={j}, i={i}) of ({g['Ny']}, {g['Nx']})")

    if not (np.array_equal(u1[:, [0, -1]], u[:, [0, -1]])
            and np.array_equal(v1[[0, -1], :], v[[0, -1], :])):
        problems.append("wall-face normal velocity changed by the projection")

    Gx, Gy = gradient(g, p)
    r = max(_rel(u1[:, 1:-1] - (u[:, 1:-1] - np.asarray(Gx)[:, 1:-1]), u),
            _rel(v1[1:-1, :] - (v[1:-1, :] - np.asarray(Gy)[1:-1, :]), v))
    if r > 1e-12:
        problems.append(f"interior faces are not u - gradient(p) with the returned p: {r:.2e}")

    u2, v2, _ = (np.asarray(a, float) for a in project(g, u1.copy(), v1.copy()))
    r = max(_rel(u2 - u1, u1), _rel(v2 - v1, v1))
    if r > 1e-10:
        problems.append(f"projection not idempotent: second pass changes u, v by {r:.2e}")
    return problems


def gradient_field_residual(project, g) -> float:
    """u, v = exact gradient of phi = f(x) f(y / H), f(s) = s^2 (1 - s)^2, which has
    zero normal derivative on the walls. Returns max |projected| / max |input|.
    (Not cos(pi x) cos(pi y / H): that is an exact discrete eigenmode of the
    2nd-order MAC operator and is removed to round-off, which tells nothing.
    Not the cubic 2 s^3 - 3 s^2 used before: every 4-node stencil reproduces a
    cubic exactly, so the residual was round-off and the order fit failed
    (review Finding 12; verifier's ruling 2026-11-30). Caveat: a degree-4
    polynomial would again be exact for stencils of 5 or more nodes.)"""
    H = g["yf"][-1]
    f = lambda s: s**2 * (1 - s)**2                    # noqa: E731
    fp = lambda s: 2 * s * (1 - s) * (1 - 2 * s)       # noqa: E731
    Xu, Yu = np.meshgrid(*g["u_at"])
    Xv, Yv = np.meshgrid(*g["v_at"])
    u = fp(Xu) * f(Yu / H)
    v = f(Xv) * fp(Yv / H) / H
    u[:, [0, -1]] = 0.0
    v[[0, -1], :] = 0.0
    u1, v1, _ = project(g, u.copy(), v.copy())
    return max(np.max(np.abs(u1)), np.max(np.abs(v1))) / max(np.max(np.abs(u)), np.max(np.abs(v)))


def check_gradient_removed(make_grid, project, aspect, Ns=(16, 32, 64), min_order=1.5):
    """A pure gradient field is removed, up to a residual that decreases with N
    at observed order >= min_order (2 expected with any consistent closure)."""
    rs = [gradient_field_residual(project, make_grid(N, aspect)) for N in Ns]
    if not all(np.isfinite(rs)) or min(rs) <= 0:
        return [f"residuals {rs}"]
    order = np.polyfit(np.log(1.0 / np.array(Ns)), np.log(rs), 1)[0]
    problems = []
    if not all(a > b for a, b in zip(rs, rs[1:])):
        problems.append(f"residual does not decrease with N: {rs}")
    if order < min_order:
        problems.append(f"residual order {order:.2f} < {min_order} "
                        f"({', '.join(f'{r:.2e}' for r in rs)})")
    return problems
