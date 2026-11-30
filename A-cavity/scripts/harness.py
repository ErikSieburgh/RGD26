"""Verification harness for the lid-driven cavity (group A, verifier).

Written from SPEC.md only, without looking at src/cavity/. Every function works
on a result dict in the SPEC interface:

    x (Nx,), y (Ny,), u, v, psi (Ny, Nx), info (dict)

Assumptions that are NOT yet agreed with the group are marked ASSUMPTION; they
are collected here so they are easy to change:

  * ASSUMPTION grid:   Nx = N + 1 and Ny = round(N * aspect) + 1, walls included.
  * ASSUMPTION sign:   u = d(psi)/dy, v = -d(psi)/dx, so the clockwise primary
                       vortex (lid moving in +x) has psi < 0.
  * ASSUMPTION info:   keys "iterations", "residual", "runtime".
  * Lid corners (x = 0 and x = 1 at y = aspect) are never checked: the lid
    velocity is discontinuous there and any value is defensible.
"""
from __future__ import annotations

import math

import numpy as np

INFO_KEYS = ("iterations", "residual", "runtime")


# --------------------------------------------------------------------------
# Interface conformance
# --------------------------------------------------------------------------
def expected_shape(N: int, aspect: float) -> tuple[int, int]:
    """(Ny, Nx) under the grid ASSUMPTION above."""
    return int(round(N * aspect)) + 1, N + 1


def check_result(res: dict, N: int, aspect: float = 1.0, *, wall_tol: float = 1e-10,
                 check_shape: bool = True) -> list[str]:
    """Return a list of interface / boundary-condition violations (empty = OK)."""
    problems: list[str] = []
    for key in ("x", "y", "u", "v", "psi", "info"):
        if key not in res:
            problems.append(f"missing key {key!r}")
    if problems:
        return problems

    x, y = np.asarray(res["x"], float), np.asarray(res["y"], float)
    u, v, psi = (np.asarray(res[k], float) for k in ("u", "v", "psi"))

    if x.ndim != 1 or y.ndim != 1:
        problems.append("x and y must be 1-D")
        return problems
    for name, a in (("u", u), ("v", v), ("psi", psi)):
        if a.shape != (y.size, x.size):
            problems.append(f"{name} has shape {a.shape}, expected (Ny, Nx) = {(y.size, x.size)}")
        elif not np.all(np.isfinite(a)):
            problems.append(f"{name} contains non-finite values")
    if problems:
        return problems
    if check_shape and (y.size, x.size) != expected_shape(N, aspect):
        problems.append(f"grid (Ny, Nx) = {(y.size, x.size)}, expected {expected_shape(N, aspect)}")

    if not (np.all(np.diff(x) > 0) and np.all(np.diff(y) > 0)):
        problems.append("x and y must be strictly increasing")
    for name, got, want in (("x[0]", x[0], 0.0), ("x[-1]", x[-1], 1.0),
                            ("y[0]", y[0], 0.0), ("y[-1]", y[-1], aspect)):
        if abs(got - want) > 1e-12 * max(1.0, aspect):
            problems.append(f"{name} = {got}, expected {want}")

    # No-slip on bottom, left, right; lid u = 1, v = 0 (corners excluded).
    walls = {
        "bottom u": u[0, :], "bottom v": v[0, :],
        "left u": u[:-1, 0], "left v": v[:-1, 0],
        "right u": u[:-1, -1], "right v": v[:-1, -1],
        "lid v": v[-1, 1:-1],
    }
    for name, vals in walls.items():
        err = np.max(np.abs(vals))
        if err > wall_tol:
            problems.append(f"{name}: max |value| = {err:.3g}, expected 0")
    lid_err = np.max(np.abs(u[-1, 1:-1] - 1.0))
    if lid_err > wall_tol:
        problems.append(f"lid u: max |u - 1| = {lid_err:.3g}")

    psi_wall = max(np.max(np.abs(psi[0, :])), np.max(np.abs(psi[-1, :])),
                   np.max(np.abs(psi[:, 0])), np.max(np.abs(psi[:, -1])))
    if psi_wall > wall_tol:
        problems.append(f"psi on walls: max |psi| = {psi_wall:.3g}, expected 0")

    info = res["info"]
    if not isinstance(info, dict):
        problems.append("info must be a dict")
    else:
        for k in INFO_KEYS:
            if k not in info:
                problems.append(f"info is missing {k!r}")
    return problems


# --------------------------------------------------------------------------
# Profiles along the centrelines
# --------------------------------------------------------------------------
def _interp_columns(x: np.ndarray, f: np.ndarray, x0: float) -> np.ndarray:
    """Linear interpolation of f(y, x) to x = x0, for every row."""
    j = int(np.searchsorted(x, x0))
    if j < x.size and math.isclose(x[j], x0, abs_tol=1e-12):
        return f[:, j].copy()
    if j == 0 or j == x.size:
        raise ValueError(f"x0 = {x0} outside the grid")
    w = (x0 - x[j - 1]) / (x[j] - x[j - 1])
    return (1 - w) * f[:, j - 1] + w * f[:, j]


def u_vertical_centreline(res: dict, x0: float = 0.5) -> tuple[np.ndarray, np.ndarray]:
    """(y, u(x0, y)); linear interpolation in x if x0 is not a grid line."""
    x, y = np.asarray(res["x"], float), np.asarray(res["y"], float)
    return y, _interp_columns(x, np.asarray(res["u"], float), x0)


def v_horizontal_centreline(res: dict, y0: float | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(x, v(x, y0)); y0 defaults to mid-depth y[-1] / 2 (SPEC)."""
    x, y = np.asarray(res["x"], float), np.asarray(res["y"], float)
    if y0 is None:
        y0 = 0.5 * y[-1]
    return x, _interp_columns(y, np.asarray(res["v"], float).T, y0)


def profile_error(s: np.ndarray, f: np.ndarray, s_ref, f_ref) -> dict:
    """Interpolate the computed profile f(s) to the reference points; return errors."""
    s_ref, f_ref = np.asarray(s_ref, float), np.asarray(f_ref, float)
    f_at = np.interp(s_ref, s, f)
    e = f_at - f_ref
    return {"max_abs": float(np.max(np.abs(e))), "rms": float(np.sqrt(np.mean(e ** 2))),
            "at_ref": f_at, "err": e}


# --------------------------------------------------------------------------
# Physics diagnostics
# --------------------------------------------------------------------------
def divergence(res: dict) -> dict:
    """Discrete du/dx + dv/dy at interior nodes (second-order central differences).

    This is the verifier's own operator, not the solver's. On a staggered or
    spectral solver it measures interpolation error as well, so judge it by its
    trend with N, not by its absolute size.
    """
    x, y = np.asarray(res["x"], float), np.asarray(res["y"], float)
    u, v = np.asarray(res["u"], float), np.asarray(res["v"], float)
    div = np.gradient(u, x, axis=1) + np.gradient(v, y, axis=0)
    d = div[1:-1, 1:-1]
    return {"max_abs": float(np.max(np.abs(d))), "rms": float(np.sqrt(np.mean(d ** 2))),
            "field": div}


def streamfunction_mismatch(res: dict) -> dict:
    """Interior max |u - dpsi/dy| and |v + dpsi/dx| (sign ASSUMPTION above)."""
    x, y = np.asarray(res["x"], float), np.asarray(res["y"], float)
    u, v, psi = (np.asarray(res[k], float) for k in ("u", "v", "psi"))
    eu = (u - np.gradient(psi, y, axis=0))[1:-1, 1:-1]
    ev = (v + np.gradient(psi, x, axis=1))[1:-1, 1:-1]
    return {"u": float(np.max(np.abs(eu))), "v": float(np.max(np.abs(ev)))}


def lr_symmetry_error(res: dict) -> dict:
    """Mirror symmetry about x = 0.5: u(x) = u(1-x), v(x) = -v(1-x), psi(x) = psi(1-x).

    Holds for Stokes flow (Re -> 0); a measure of how far the flow is from it.
    Requires a grid symmetric about x = 0.5.
    """
    x = np.asarray(res["x"], float)
    if not np.allclose(x, 1.0 - x[::-1], atol=1e-12):
        raise ValueError("grid is not symmetric about x = 0.5")
    u, v, psi = (np.asarray(res[k], float) for k in ("u", "v", "psi"))
    return {"u": float(np.max(np.abs(u - u[:, ::-1]))),
            "v": float(np.max(np.abs(v + v[:, ::-1]))),
            "psi": float(np.max(np.abs(psi - psi[:, ::-1])))}


def _parabola_vertex(fm: float, f0: float, fp: float) -> float:
    """Offset (in grid steps, in [-1, 1]) of the vertex of the parabola through 3 points."""
    den = fm - 2 * f0 + fp
    if den == 0:
        return 0.0
    return float(np.clip(0.5 * (fm - fp) / den, -1.0, 1.0))


def vortex_centre(res: dict) -> dict:
    """Primary vortex: location and value of min(psi), refined by 1-D parabolic fits.

    Searches interior nodes only. Assumes the primary vortex has psi < 0 (sign
    ASSUMPTION); returns psi_min as found, so a wrong sign shows up as > 0.
    Assumes a locally uniform grid around the minimum.
    """
    x, y = np.asarray(res["x"], float), np.asarray(res["y"], float)
    psi = np.asarray(res["psi"], float)
    inner = psi[1:-1, 1:-1]
    i, j = np.unravel_index(np.argmin(inner), inner.shape)
    i, j = i + 1, j + 1
    dj = _parabola_vertex(psi[i, j - 1], psi[i, j], psi[i, j + 1])
    di = _parabola_vertex(psi[i - 1, j], psi[i, j], psi[i + 1, j])
    xc = x[j] + dj * (x[j + 1] - x[j - 1]) / 2
    yc = y[i] + di * (y[i + 1] - y[i - 1]) / 2
    # Value of the separable quadratic model at the refined point.
    def q(fm, f0, fp, t):
        return f0 + 0.5 * (fp - fm) * t + 0.5 * (fp - 2 * f0 + fm) * t * t
    psi_min = (q(psi[i, j - 1], psi[i, j], psi[i, j + 1], dj)
               + q(psi[i - 1, j], psi[i, j], psi[i + 1, j], di) - psi[i, j])
    return {"x": float(xc), "y": float(yc), "psi_min": float(psi_min),
            "node": (int(i), int(j))}


# --------------------------------------------------------------------------
# Grid convergence
# --------------------------------------------------------------------------
def observed_order(f_coarse: float, f_medium: float, f_fine: float, r: float = 2.0,
                   Fs: float = 1.25) -> dict:
    """Observed order p, Richardson extrapolation and GCI (Roache) from 3 grids.

    Grids refined by a constant ratio r (h_coarse = r h_medium = r^2 h_fine).
    If the differences change sign the convergence is oscillatory and p is nan.
    """
    e21 = f_medium - f_coarse
    e32 = f_fine - f_medium
    if e32 == 0 or e21 == 0 or (e21 / e32) <= 0:
        return {"p": float("nan"), "f_extrap": float("nan"), "gci_fine": float("nan"),
                "monotone": False}
    p = math.log(e21 / e32) / math.log(r)
    f_ext = f_fine + e32 / (r ** p - 1)
    gci = Fs * abs(e32 / f_fine) / (r ** p - 1) if f_fine != 0 else float("nan")
    return {"p": p, "f_extrap": f_ext, "gci_fine": gci, "monotone": True}


def order_from_errors(errors, hs) -> float:
    """Least-squares slope of log(error) vs log(h): the convergence order."""
    return float(np.polyfit(np.log(np.asarray(hs, float)), np.log(np.asarray(errors, float)), 1)[0])
