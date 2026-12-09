"""W49-XCOSMO probe P2c: independent QCD-axion misalignment relic rebuild (Spark-facing).

Public entry point: run_grid(smoke: bool) -> dict (strict-JSON-ready, no timings).
Local CLI: python -I -B axion_relic.py writes results/axion_relic_local.json from the reduced
(smoke) grid; --full [--out PATH] runs the full grid.

Portability contract: numpy, scipy.special and the standard library only; runs unchanged on
python 3.12.3 + numpy 1.26.4 + scipy 1.11.4 and on python 3.13 + numpy 2.x + scipy 1.16.
No np.trapezoid, no multiprocessing (one vectorized process).

Physics (independent of the W48 code; only constants and tables are transcribed):
  * Equation of motion theta'' + 3 H theta' + m_a(T)^2 sin(theta) = 0 written with
    u = -ln T as the clock.  Entropy conservation g_*s T^3 a^3 = const gives
    dN/du = J(T) = 1 + (1/3) dln g_*s / dln T (N = ln a), radiation domination gives
    H = sqrt(pi^2 g_* / 90) T^2 / M_P.  With v = d theta / dN:
        d theta / du = J v
        d v / du     = -(3 J - 2 - G / 2) v - J (m_a / H)^2 sin(theta),   G = dln g_* / dln T.
  * RK4 on a per-f_a non-uniform u grid with step h <= min(h_max, c_step / omega_u) (defaults
    c_step = 0.05, h_max = 0.01; DOP853 at rtol 1e-11 agrees to ~3e-6),
    omega_u = J m_a / H; table knots of piecewise-linear g_*(T) and the chi kink are step
    boundaries, so no RK4 step straddles a discontinuity of the right-hand side.
  * Number density from the exact pendulum action (complete elliptic integrals) plus the
    first-order non-adiabatic correction (3 H + mdot / m) theta thetadot / (2 m), evaluated
    at m_a / H = 2000 (convergence recorded at 500 and 1000).  The W48-style naive estimator
    rho / m_a at m_a / H = 120 is recorded separately to isolate solver differences.
  * Post-inflationary average over theta_i in [0, pi]: Gauss-Legendre panels in
    t = -log10(1 - theta / pi) out to theta = pi - pi 1e-8, plus an analytic tail bound.
"""
from __future__ import annotations

import json
import math
import os
import sys
from typing import Any

import numpy as np
from scipy.special import ellipe, ellipk

PI = math.pi
LN10 = math.log(10.0)

# ---------------------------------------------------------------------------
# Constants transcribed from W48 (audit target 4d4348c9), with provenance.
# ---------------------------------------------------------------------------
MP_GEV = 2.43536e18                       # W48 cosmo_rge.py:23 (reduced Planck mass)
CHI0_GEV4 = 0.0756 ** 4                   # W48 pillar_m1.py:58
TC_GEV = 0.150                            # W48 pillar_m1.py:59
N_CHI = 8.16                              # W48 pillar_m1.py:60
T0_GEV = 2.7255 * 8.617333262e-14         # W48 pillar_m1.py:52
GSTAR_S0 = 3.9091                         # W48 pillar_m1.py:53
S0_GEV3 = (2.0 * PI * PI / 45.0) * GSTAR_S0 * (T0_GEV ** 3)   # W48 pillar_m1.py:54
RHO_C0_OVER_H2 = 8.09589e-47              # W48 pillar_m1.py:55
OMEGA_DM_H2 = 0.1200                      # W48 pillar_m1.py:43
OMEGA_WINDOW = (0.1176, 0.1224)           # W48 pillar_m1.py:45-46
BETA_ISO_MAX = 0.038                      # W48 pillar_m1.py:47
A_S = 2.10e-9                             # W48 pillar_m1.py:49

W48_FA_XI = {"1": 222180796040.0, "2": 122602521280.0, "3": 86750778485.0}  # W48 results/m1_spark.json
W48_H_INF_MAX_PRE = 2.15e7                # W48 report.md:58 (results value 21544346.9)
AXION_FA_REL = 0.05                       # W49 design_gate tolerances.axion_fa_rel
AXION_HINF_FACTOR = 2.0                   # W49 design_gate tolerances.axion_hinf_factor

# W48 _GSTAR_TABLE, pillar_m1.py:63-83: (log10(T/GeV), g_*, g_*s); W48 interpolates linearly in
# log10 T with T floored at 1e-4 GeV and np.interp end clamping (pillar_m1.py:86-92).
W48_GSTAR_TABLE = np.array([
    [-4.0, 3.36, 3.91],
    [-3.0, 3.36, 3.91],
    [-2.0, 10.75, 10.75],
    [-1.3, 12.2, 12.2],
    [-1.0, 17.8, 17.5],
    [-0.82, 30.5, 29.0],
    [-0.70, 48.0, 46.5],
    [-0.50, 61.5, 60.5],
    [-0.20, 71.0, 70.5],
    [0.0, 75.75, 75.5],
    [0.5, 83.5, 83.5],
    [1.0, 86.25, 86.25],
    [1.5, 92.5, 92.5],
    [2.0, 102.0, 102.0],
    [2.5, 106.75, 106.75],
    [6.5, 106.75, 106.75],
    [7.5, 107.75, 107.75],
    [10.0, 170.75, 170.75],
    [13.0, 175.75, 175.75],
])

CHI_MODELS = ("w48", "borsanyi_powerlaw")
G_MODELS = ("w48_table", "smooth_fit")

# ---------------------------------------------------------------------------
# Independent smooth g_*(T), g_*s(T): free massive ideal-gas species sum (exact Bose-Einstein /
# Fermi-Dirac integrals, PDG-like masses) with the QCD sector a logistic blend in ln T between a
# hadron-resonance gas (pi, K, eta, rho, omega, K*, eta', phi, nucleons) and a free quark-gluon
# plasma, centre 0.170 GeV, width 0.15 in ln T.  Interaction corrections to the QGP pressure are
# NOT modelled; this is a sensitivity model, not a lattice fit.
# ---------------------------------------------------------------------------
_SMOOTH_CENTRE_GEV = 0.170
_SMOOTH_WIDTH_LNT = 0.15
_LEPTON_EW = [  # (mass GeV, internal dof, fermion?)
    (0.0, 2.0, False),            # photon
    (0.0, 6.0, True),             # three left-handed neutrinos + antineutrinos
    (0.000511, 4.0, True),        # e
    (0.10566, 4.0, True),         # mu
    (1.77686, 4.0, True),         # tau
    (80.3692, 6.0, False),        # W+-
    (91.1876, 3.0, False),        # Z
    (125.20, 1.0, False),         # h
]
_QGP = [
    (0.0, 16.0, False),           # gluons
    (0.0022, 12.0, True),         # u
    (0.0047, 12.0, True),         # d
    (0.0935, 12.0, True),         # s
    (1.27, 12.0, True),           # c
    (4.18, 12.0, True),           # b
    (172.57, 12.0, True),         # t
]
_HRG = [
    (0.13957, 2.0, False), (0.13498, 1.0, False),            # pi+-, pi0
    (0.49368, 2.0, False), (0.49761, 2.0, False),            # K+-, K0 K0bar
    (0.54786, 1.0, False), (0.77526, 9.0, False),            # eta, rho
    (0.78266, 3.0, False), (0.8955, 12.0, False),            # omega, K*
    (0.95778, 1.0, False), (1.019461, 3.0, False),           # eta', phi
    (0.93827, 4.0, True), (0.93957, 4.0, True),              # p pbar, n nbar (2 spin x 2)
]


def _gl_panels(edges: list[float], n: int) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (b - a) * x + 0.5 * (b + a))
        ws.append(0.5 * (b - a) * w)
    return np.concatenate(xs), np.concatenate(ws)


_Y_NODES, _Y_WEIGHTS = _gl_panels([0.0, 2.0, 8.0, 24.0, 64.0], 48)


def _species_g(x: np.ndarray, dof: float, fermion: bool) -> tuple[np.ndarray, np.ndarray]:
    """(g_rho, g_s) contribution of one species at x = m / T (arrays)."""
    if np.all(x == 0.0):
        f = 7.0 / 8.0 if fermion else 1.0
        return np.full_like(x, dof * f), np.full_like(x, dof * f)
    xx = np.minimum(x, 80.0)[:, None]
    y = _Y_NODES[None, :]
    e = np.sqrt(y * y + xx * xx)
    q = np.exp(-e)
    occ = q / (1.0 + q) if fermion else q / (1.0 - q)
    rho = (_Y_WEIGHTS[None, :] * y * y * e * occ).sum(axis=1) / (2.0 * PI * PI)
    pres = (_Y_WEIGHTS[None, :] * (y ** 4) / e * occ).sum(axis=1) / (6.0 * PI * PI)
    rho = np.where(x >= 80.0, 0.0, rho)
    pres = np.where(x >= 80.0, 0.0, pres)
    return dof * (30.0 / (PI * PI)) * rho, dof * (45.0 / (2.0 * PI * PI)) * (rho + pres)


def _build_smooth_table() -> np.ndarray:
    lt = np.linspace(-3.0, 3.5, 3251)
    t = 10.0 ** lt
    g = np.zeros_like(t)
    gs = np.zeros_like(t)
    for m, d, fe in _LEPTON_EW:
        a, b = _species_g(m / t, d, fe)
        g += a
        gs += b
    w = 1.0 / (1.0 + np.exp(-(np.log(t) - math.log(_SMOOTH_CENTRE_GEV)) / _SMOOTH_WIDTH_LNT))
    for m, d, fe in _QGP:
        a, b = _species_g(m / t, d, fe)
        g += w * a
        gs += w * b
    for m, d, fe in _HRG:
        a, b = _species_g(m / t, d, fe)
        g += (1.0 - w) * a
        gs += (1.0 - w) * b
    return np.column_stack([lt, g, gs])


_TABLE_CACHE: dict[str, np.ndarray] = {}


def g_table(model: str) -> np.ndarray:
    if model == "w48_table":
        return W48_GSTAR_TABLE
    if model == "smooth_fit":
        if "smooth_fit" not in _TABLE_CACHE:
            _TABLE_CACHE["smooth_fit"] = _build_smooth_table()
        return _TABLE_CACHE["smooth_fit"]
    raise ValueError(model)


def g_values(model: str, temp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    tab = g_table(model)
    x = np.log10(np.maximum(temp, 1e-4))
    return np.interp(x, tab[:, 0], tab[:, 1]), np.interp(x, tab[:, 0], tab[:, 2])


def g_log_slopes(model: str, temp: np.ndarray, temp_side: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """dln g/dln T and dln g_s/dln T at temp, using the table segment that contains temp_side."""
    tab = g_table(model)
    xk = tab[:, 0]
    xs = np.log10(np.maximum(temp_side, 1e-4))
    idx = np.clip(np.searchsorted(xk, xs, side="right") - 1, 0, len(xk) - 2)
    inside = (xs >= xk[0]) & (xs < xk[-1])
    dx = xk[idx + 1] - xk[idx]
    sg = np.where(inside, (tab[idx + 1, 1] - tab[idx, 1]) / dx, 0.0)
    sgs = np.where(inside, (tab[idx + 1, 2] - tab[idx, 2]) / dx, 0.0)
    g, gs = g_values(model, temp)
    return sg / (g * LN10), sgs / (gs * LN10)


def chi_and_slope(model: str, temp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """chi(T) in GeV^4 and dln chi / dln T."""
    if model == "w48":           # W48 pillar_m1.py:95-97
        xx = (temp / TC_GEV) ** N_CHI
        return CHI0_GEV4 / (1.0 + xx), -N_CHI * xx / (1.0 + xx)
    if model == "borsanyi_powerlaw":
        above = temp > TC_GEV
        ratio = np.where(above, temp / TC_GEV, 1.0)
        return CHI0_GEV4 * ratio ** (-N_CHI), np.where(above, -N_CHI, 0.0)
    raise ValueError(model)


def hubble(model: str, temp: np.ndarray) -> np.ndarray:
    g, _ = g_values(model, temp)
    return np.sqrt(PI * PI * g / 90.0) * temp * temp / MP_GEV


def ma_over_h(fa: np.ndarray, temp: np.ndarray, chi_model: str, g_model: str) -> np.ndarray:
    chi, _ = chi_and_slope(chi_model, temp)
    return np.sqrt(chi) / fa / hubble(g_model, temp)


def u_at_ratio(fa: np.ndarray, ratio: float, chi_model: str, g_model: str) -> np.ndarray:
    """u = -ln T where m_a / H = ratio (m_a / H increases monotonically with u)."""
    lo = np.full(fa.shape, -math.log(1.0e4))
    hi = np.full(fa.shape, -math.log(1.0e-3))
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        up = ma_over_h(fa, np.exp(-mid), chi_model, g_model) > ratio
        hi = np.where(up, mid, hi)
        lo = np.where(up, lo, mid)
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# Vectorized RK4 misalignment solver
# ---------------------------------------------------------------------------
RATIO_START = 1.0e-3
RATIO_RECORD = (500.0, 1000.0, 2000.0)
RATIO_NAIVE = 120.0


def _grid(fa: np.ndarray, chi_model: str, g_model: str, c_step: float, h_max: float) -> np.ndarray:
    n_fa = fa.size
    u0 = u_at_ratio(fa, RATIO_START, chi_model, g_model)
    u1 = u_at_ratio(fa, RATIO_RECORD[-1], chi_model, g_model)
    s = np.linspace(0.0, 1.0, 8001)
    uu = u0[:, None] + (u1 - u0)[:, None] * s[None, :]
    om = ma_over_h(fa[:, None], np.exp(-uu), chi_model, g_model)
    dens = np.maximum(1.0 / h_max, om / c_step)
    cum = np.concatenate([np.zeros((n_fa, 1)), np.cumsum(0.5 * (dens[:, 1:] + dens[:, :-1]) * np.diff(uu, axis=1), axis=1)], axis=1)
    n_steps = int(math.ceil(float(cum[:, -1].max()))) + 8
    bounds = np.empty((n_fa, n_steps + 1))
    for i in range(n_fa):
        bounds[i] = np.interp(np.linspace(0.0, cum[i, -1], n_steps + 1), cum[i], uu[i])
    specials = [u_at_ratio(fa, RATIO_NAIVE, chi_model, g_model)]
    for r in RATIO_RECORD[:-1]:
        specials.append(u_at_ratio(fa, r, chi_model, g_model))
    knots_u: list[float] = []
    if g_model == "w48_table":
        knots_u.extend(float(-x * LN10) for x in W48_GSTAR_TABLE[:, 0])
    if chi_model == "borsanyi_powerlaw":
        knots_u.append(-math.log(TC_GEV))
    for i in range(n_fa):
        pts = [float(sp[i]) for sp in specials] + knots_u
        for p in pts:
            if bounds[i, 1] < p < bounds[i, -2]:
                j = int(np.argmin(np.abs(bounds[i] - p)))
                bounds[i, j] = p
    if not np.all(np.diff(bounds, axis=1) > 0.0):
        raise RuntimeError("non-monotonic u grid after snapping")
    return bounds


def _coeffs(fa: np.ndarray, u: np.ndarray, u_side: np.ndarray, chi_model: str, g_model: str):
    temp = np.exp(-u)
    gl, gsl = g_log_slopes(g_model, temp, np.exp(-u_side))
    jac = 1.0 + gsl / 3.0
    r2 = ma_over_h(fa, temp, chi_model, g_model) ** 2
    return jac, 3.0 * jac - 2.0 - 0.5 * gl, jac * r2


def _estimators(fa: np.ndarray, u: np.ndarray, u_side: np.ndarray, th: np.ndarray, v: np.ndarray,
                chi_model: str, g_model: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (Omega_corrected_action, Omega_naive_rho_over_m, k2) at clock u (per row)."""
    temp = np.exp(-u)[:, None]
    g, gs = g_values(g_model, temp)
    _, gsl = g_log_slopes(g_model, temp, np.exp(-u_side)[:, None])
    jac = 1.0 + gsl / 3.0
    chi, dlnchi = chi_and_slope(chi_model, temp)
    ma = np.sqrt(chi) / fa[:, None]
    hh = np.sqrt(PI * PI * g / 90.0) * temp * temp / MP_GEV
    thdot = hh * v
    energy = 0.5 * thdot * thdot + ma * ma * (1.0 - np.cos(th))
    k2 = energy / (2.0 * ma * ma)
    small = k2 < 1.0e-3
    kk = np.clip(k2, 0.0, 0.999999)
    act_ell = (8.0 * ma / PI) * (ellipe(kk) - (1.0 - kk) * ellipk(kk))
    act_ser = (energy / ma) * (1.0 + k2 / 8.0 + 3.0 * k2 * k2 / 64.0)
    action = np.where(small, act_ser, act_ell)
    mu = -0.5 * dlnchi / jac
    corr = hh * hh * (3.0 + mu) * th * v / (2.0 * ma)
    ent = (2.0 * PI * PI / 45.0) * gs * temp ** 3
    conv = np.sqrt(CHI0_GEV4) * fa[:, None] * S0_GEV3 / RHO_C0_OVER_H2
    om_corr = conv * (action + corr) / ent
    om_corr = np.where(k2 < 0.999, om_corr, np.nan)
    om_naive = conv * (energy / ma) / ent
    return om_corr, om_naive, k2


def solve_omega(fa: np.ndarray, theta: np.ndarray, chi_model: str, g_model: str,
                c_step: float = 0.05, h_max: float = 0.01) -> dict[str, Any]:
    """Omega_a h^2 (misalignment only) for f_a rows x theta_i columns."""
    fa = np.asarray(fa, dtype=float)
    theta = np.asarray(theta, dtype=float)
    if theta.ndim == 1:
        theta = np.broadcast_to(theta, (fa.size, theta.size)).copy()
    bounds = _grid(fa, chi_model, g_model, c_step, h_max)
    n_steps = bounds.shape[1] - 1
    ua = bounds[:, :-1]
    ub = bounds[:, 1:]
    hstep = (ub - ua).T.copy()
    um = 0.5 * (ua + ub)
    eps = 1.0e-9 * (ub - ua)
    fac = fa[:, None]
    c0 = [a.T.copy() for a in _coeffs(fac, ua, ua + eps, chi_model, g_model)]
    cm = [a.T.copy() for a in _coeffs(fac, um, um, chi_model, g_model)]
    c1 = [a.T.copy() for a in _coeffs(fac, ub, ub - eps, chi_model, g_model)]
    rec_ratios = (RATIO_NAIVE,) + RATIO_RECORD
    rec_idx = np.empty((fa.size, len(rec_ratios)), dtype=int)
    for r, ratio in enumerate(rec_ratios):
        target = u_at_ratio(fa, ratio, chi_model, g_model)
        rec_idx[:, r] = np.argmin(np.abs(bounds - target[:, None]), axis=1)
    rec_idx[:, -1] = n_steps
    rec_any = np.zeros(n_steps + 1, dtype=bool)
    rec_any[rec_idx.ravel()] = True
    rec_th = [np.zeros_like(theta) for _ in rec_ratios]
    rec_v = [np.zeros_like(theta) for _ in rec_ratios]
    th = theta.copy()
    v = np.zeros_like(theta)
    for k in range(n_steps):
        h = hstep[k][:, None]
        a0, b0, q0 = c0[0][k][:, None], c0[1][k][:, None], c0[2][k][:, None]
        am, bm, qm = cm[0][k][:, None], cm[1][k][:, None], cm[2][k][:, None]
        a1, b1, q1 = c1[0][k][:, None], c1[1][k][:, None], c1[2][k][:, None]
        k1t = a0 * v
        k1v = -b0 * v - q0 * np.sin(th)
        t2 = th + 0.5 * h * k1t
        v2 = v + 0.5 * h * k1v
        k2t = am * v2
        k2v = -bm * v2 - qm * np.sin(t2)
        t3 = th + 0.5 * h * k2t
        v3 = v + 0.5 * h * k2v
        k3t = am * v3
        k3v = -bm * v3 - qm * np.sin(t3)
        t4 = th + h * k3t
        v4 = v + h * k3v
        k4t = a1 * v4
        k4v = -b1 * v4 - q1 * np.sin(t4)
        th = th + (h / 6.0) * (k1t + 2.0 * k2t + 2.0 * k3t + k4t)
        v = v + (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        if rec_any[k + 1]:
            for r in range(len(rec_ratios)):
                rows = np.nonzero(rec_idx[:, r] == k + 1)[0]
                if rows.size:
                    rec_th[r][rows] = th[rows]
                    rec_v[r][rows] = v[rows]
    out: dict[str, Any] = {"n_steps": int(n_steps)}
    rows_all = np.arange(fa.size)
    for r, ratio in enumerate(rec_ratios):
        ur = bounds[rows_all, rec_idx[:, r]]
        us = bounds[rows_all, np.maximum(rec_idx[:, r] - 1, 0)]
        oc, onv, k2 = _estimators(fa, ur, 0.5 * (ur + us), rec_th[r], rec_v[r], chi_model, g_model)
        out[f"omega_corr_{int(ratio)}"] = oc
        out[f"omega_naive_{int(ratio)}"] = onv
        out[f"k2_{int(ratio)}"] = k2
    out["omega"] = out[f"omega_corr_{int(RATIO_RECORD[-1])}"]
    return out


def dop853_single(fa: float, theta_i: float, chi_model: str, g_model: str, rtol: float = 1.0e-11) -> float:
    """Independent cross-check: scipy DOP853 on the same u-clock ODE, segment-wise between table
    knots, estimator at m_a / H = 2000."""
    from scipy.integrate import solve_ivp
    far = np.array([fa])
    u0 = float(u_at_ratio(far, RATIO_START, chi_model, g_model)[0])
    u1 = float(u_at_ratio(far, RATIO_RECORD[-1], chi_model, g_model)[0])
    cuts = [u0, u1]
    if g_model == "w48_table":
        cuts.extend(float(-x * LN10) for x in W48_GSTAR_TABLE[:, 0])
    if chi_model == "borsanyi_powerlaw":
        cuts.append(-math.log(TC_GEV))
    cuts = sorted(c for c in set(cuts) if u0 <= c <= u1)

    def rhs_factory(side: float):
        def rhs(u: float, y: np.ndarray) -> list[float]:
            ua = np.array([[u]])
            jac, b, q = _coeffs(far[:, None], ua, ua + side, chi_model, g_model)
            return [float(jac[0, 0]) * y[1], -float(b[0, 0]) * y[1] - float(q[0, 0]) * math.sin(y[0])]
        return rhs

    y = np.array([theta_i, 0.0])
    for a, b in zip(cuts[:-1], cuts[1:]):
        sol = solve_ivp(rhs_factory(0.0), (a, b), y, method="DOP853", rtol=rtol, atol=1e-14,
                        max_step=max((b - a) / 50.0, 1e-6), first_step=min(1e-6, (b - a) / 10.0))
        if not sol.success:
            raise RuntimeError(sol.message)
        y = sol.y[:, -1]
    oc, _, _ = _estimators(far, np.array([u1]), np.array([u1 - 1e-9]), np.array([[y[0]]]), np.array([[y[1]]]),
                           chi_model, g_model)
    return float(oc[0, 0])


# ---------------------------------------------------------------------------
# theta_i nodes and averages
# ---------------------------------------------------------------------------
T_PANELS = [0.0, 0.125, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
T_MAX = T_PANELS[-1]
TAIL_T = (5.0, 6.0, 7.0, 8.0)
W48_THETA = np.linspace(0.03, 3.05, 45)          # W48 pillar_m1.py:973
W48_FA = np.geomspace(1.0e9, 1.0e14, 48)          # W48 pillar_m1.py:972
W48_HINF = np.geomspace(1.0e6, 1.0e14, 25)        # W48 pillar_m1.py:988


def theta_of_t(t: np.ndarray) -> np.ndarray:
    return PI * (1.0 - 10.0 ** (-t))


def node_set(n_hi: int, n_lo: int) -> dict[str, Any]:
    t_hi, w_hi = _gl_panels(T_PANELS, n_hi)
    t_lo, w_lo = _gl_panels(T_PANELS, n_lo)
    t_tail = np.array(TAIL_T)
    th = np.concatenate([theta_of_t(t_hi), theta_of_t(t_lo), theta_of_t(t_tail), W48_THETA])
    sl = {
        "hi": slice(0, t_hi.size),
        "lo": slice(t_hi.size, t_hi.size + t_lo.size),
        "tail": slice(t_hi.size + t_lo.size, t_hi.size + t_lo.size + t_tail.size),
        "w48": slice(t_hi.size + t_lo.size + t_tail.size, th.size),
    }
    jac_hi = PI * LN10 * 10.0 ** (-t_hi) * w_hi
    jac_lo = PI * LN10 * 10.0 ** (-t_lo) * w_lo
    return {"theta": th, "slices": sl, "wq_hi": jac_hi, "wq_lo": jac_lo, "t_hi": t_hi}


def averages(om: np.ndarray, nodes: dict[str, Any]) -> dict[str, np.ndarray]:
    sl = nodes["slices"]
    int_hi = (om[:, sl["hi"]] * nodes["wq_hi"][None, :]).sum(axis=1)
    int_lo = (om[:, sl["lo"]] * nodes["wq_lo"][None, :]).sum(axis=1)
    tail_om = om[:, sl["tail"]]
    lt = np.array(TAIL_T) * LN10
    p_fit = np.log(tail_om[:, -1] / tail_om[:, -2]) / math.log(lt[-1] / lt[-2])
    p_bound = np.maximum(2.0, 2.0 * p_fit)
    eps_k = PI * 10.0 ** (-T_MAX)
    tail_bound = tail_om[:, -1] * eps_k / (1.0 - p_bound / lt[-1])
    exact = (int_hi + tail_bound) / PI
    om48 = om[:, sl["w48"]]
    dth = np.diff(W48_THETA)
    trunc = np.sum(0.5 * (om48[:, :-1] + om48[:, 1:]) * dth[None, :], axis=1) / (W48_THETA[-1] - W48_THETA[0])
    return {
        "exact_0_pi": exact,
        "exact_0_pi_lo_order": (int_lo + tail_bound) / PI,
        "tail_bound_rel": tail_bound / (int_hi + tail_bound),
        "tail_p_fit": p_fit,
        "w48_truncated_trapezoid": trunc,
    }


def root_loglog_cubic(fa: np.ndarray, om: np.ndarray, target: float) -> float | None:
    x = np.log(fa)
    y = np.log(om)
    lt = math.log(target)
    if not (np.all(np.isfinite(y)) and np.all(np.diff(y) > 0.0)):
        return None
    if lt < y[0] or lt > y[-1]:
        return None
    i = int(np.searchsorted(y, lt) - 1)
    i = min(max(i, 0), x.size - 2)
    j0 = min(max(i - 1, 0), x.size - 4) if x.size >= 4 else 0
    xs = x[j0:j0 + 4]
    ys = y[j0:j0 + 4]

    def lag(xv: float) -> float:
        tot = 0.0
        for a in range(xs.size):
            term = ys[a]
            for b in range(xs.size):
                if b != a:
                    term *= (xv - xs[b]) / (xs[a] - xs[b])
            tot += term
        return tot

    lo, hi = float(x[i]), float(x[i + 1])
    flo = lag(lo) - lt
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        fm = lag(mid) - lt
        if (fm > 0.0) == (flo > 0.0):
            lo, flo = mid, fm
        else:
            hi = mid
    return float(math.exp(0.5 * (lo + hi)))


def root_w48_style(fa: np.ndarray, om: np.ndarray, target: float) -> float:
    """W48 pillar_m1.py:423: exp(np.interp(log target, log Omega, log f_a))."""
    return float(np.exp(np.interp(math.log(target), np.log(om), np.log(fa))))


def m_a_uev(fa: float) -> float:
    return math.sqrt(CHI0_GEV4) / fa * 1.0e15


# ---------------------------------------------------------------------------
# Pre-inflationary isocurvature scan
# ---------------------------------------------------------------------------
P_ISO_MAX = BETA_ISO_MAX * A_S / (1.0 - BETA_ISO_MAX)


def h_max_from_slope(fa: np.ndarray, dln_om_dtheta: np.ndarray) -> np.ndarray:
    """beta_iso = P / (P + A_s), P = (H / (2 pi f_a))^2 (dln Omega / d theta_i)^2 (anharmonic form).

    Harmonic limit dln Omega / d theta = 2 / theta gives P = 4 (H / (2 pi theta f_a))^2.
    """
    return 2.0 * PI * fa * math.sqrt(P_ISO_MAX) / np.abs(dln_om_dtheta)


def _theta_of_z(z: np.ndarray) -> np.ndarray:
    """theta_i = pi (1 - 10^-t) with t = exp(z); ln Omega is close to linear in z at both ends."""
    return theta_of_t(np.exp(z))


def _dtheta_dz(z: np.ndarray) -> np.ndarray:
    t = np.exp(z)
    return t * PI * LN10 * 10.0 ** (-t)


def solve_theta_for_target(fa: np.ndarray, th_nodes: np.ndarray, om_nodes: np.ndarray, target: float,
                           chi_model: str, g_model: str, c_step: float) -> dict[str, np.ndarray]:
    """Solve Omega_a h^2(f_a, theta_i) = target per f_a by Newton in z = ln t (direct ODE solves)."""
    t_nodes = -np.log10(1.0 - th_nodes / PI)
    order = np.argsort(t_nodes)
    zs = np.log(t_nodes[order])
    oms = om_nodes[:, order]
    lt = math.log(target)
    guess = np.full(fa.size, np.nan)
    for i in range(fa.size):
        y = np.log(oms[i])
        ok = np.isfinite(y)
        if not ok.any():
            continue
        ys, xs = y[ok], zs[ok]
        if lt < ys[0]:
            guess[i] = xs[0] + 0.5 * (lt - ys[0])
        elif lt <= ys[-1]:
            guess[i] = float(np.interp(lt, ys, xs))
    valid = np.isfinite(guess)
    z = np.where(valid, guess, 0.0)
    dz = 1.0e-4
    z_max = math.log(T_MAX)
    for _ in range(6):
        trip = np.column_stack([z - dz, z, z + dz])
        res = solve_omega(fa, _theta_of_z(trip), chi_model, g_model, c_step=c_step)["omega"]
        dlog = (np.log(res[:, 2]) - np.log(res[:, 0])) / (2.0 * dz)
        step = (lt - np.log(res[:, 1])) / dlog
        z = np.minimum(z + np.clip(step, -1.0, 1.0), z_max)
    trip = np.column_stack([z - dz, z, z + dz])
    fin = solve_omega(fa, _theta_of_z(trip), chi_model, g_model, c_step=c_step)["omega"]
    dlog_dz = (np.log(fin[:, 2]) - np.log(fin[:, 0])) / (2.0 * dz)
    dln = dlog_dz / _dtheta_dz(z)
    resid = np.abs(fin[:, 1] / target - 1.0)
    valid = valid & (resid < 1.0e-6)
    return {"theta_i": np.where(valid, _theta_of_z(z), np.nan), "omega_at_theta": np.where(valid, fin[:, 1], np.nan),
            "dln_omega_dtheta": np.where(valid, dln, np.nan), "valid": valid,
            "residual": np.where(np.isfinite(guess), resid, np.nan)}


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------
def _r(x: Any, sig: int = 10) -> Any:
    if x is None:
        return None
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    xf = float(x)
    if not math.isfinite(xf):
        return None
    return float(f"{xf:.{sig}g}")


def _rl(arr: Any, sig: int = 10) -> list:
    return [_r(v, sig) for v in np.asarray(arr, dtype=float).ravel()]


# ---------------------------------------------------------------------------
# Main grid
# ---------------------------------------------------------------------------
def run_grid(smoke: bool) -> dict[str, Any]:
    n_fa = 9 if smoke else 61
    fa = np.geomspace(1.0e10, 1.0e13, n_fa)
    n_hi, n_lo = (6, 4) if smoke else (10, 6)
    c_step = 0.05
    nodes = node_set(n_hi, n_lo)
    theta = nodes["theta"]
    combos: dict[str, Any] = {}
    primary_key = "chi=w48|g=w48_table"
    primary_store: dict[str, Any] = {}
    for chi_model in CHI_MODELS:
        for g_model in G_MODELS:
            key = f"chi={chi_model}|g={g_model}"
            sol = solve_omega(fa, theta, chi_model, g_model, c_step=c_step)
            om = sol["omega"]
            av = averages(om, nodes)
            av_1000 = averages(sol["omega_corr_1000"], nodes)
            av_500 = averages(sol["omega_corr_500"], nodes)
            av_naive = averages(sol["omega_naive_120"], nodes)
            roots: dict[str, Any] = {}
            for rule, arr in (("exact_0_pi", av["exact_0_pi"]),
                              ("exact_0_pi_lo_order", av["exact_0_pi_lo_order"]),
                              ("exact_0_pi_stop_1000", av_1000["exact_0_pi"]),
                              ("exact_0_pi_stop_500", av_500["exact_0_pi"]),
                              ("w48_truncated_trapezoid", av["w48_truncated_trapezoid"]),
                              ("w48_truncated_naive120", av_naive["w48_truncated_trapezoid"]),
                              ("exact_0_pi_naive120", av_naive["exact_0_pi"])):
                for xi in (1, 2, 3):
                    f_star = root_loglog_cubic(fa, arr, OMEGA_DM_H2 / xi)
                    roots[f"{rule}|xi={xi}"] = {
                        "f_a_star_GeV": _r(f_star),
                        "m_a_ueV": _r(m_a_uev(f_star)) if f_star else None,
                        "ratio_to_w48": _r(f_star / W48_FA_XI[str(xi)]) if f_star else None,
                    }
            sl = nodes["slices"]
            rec = {
                "omega_avg_exact_0_pi": _rl(av["exact_0_pi"]),
                "omega_avg_w48_truncated": _rl(av["w48_truncated_trapezoid"]),
                "exact_over_truncated": _rl(av["exact_0_pi"] / av["w48_truncated_trapezoid"]),
                "quadrature_hi_vs_lo_max_rel": _r(np.max(np.abs(av["exact_0_pi_lo_order"] / av["exact_0_pi"] - 1.0))),
                "tail_bound_rel_max": _r(np.max(av["tail_bound_rel"])),
                "tail_p_fit_range": [_r(np.min(av["tail_p_fit"])), _r(np.max(av["tail_p_fit"]))],
                "stop_1000_vs_2000_avg_max_rel": _r(np.max(np.abs(av_1000["exact_0_pi"] / av["exact_0_pi"] - 1.0))),
                "stop_500_vs_2000_avg_max_rel": _r(np.max(np.abs(av_500["exact_0_pi"] / av["exact_0_pi"] - 1.0))),
                "naive120_vs_corrected_harmonic_node_rel": _rl(
                    sol["omega_naive_120"][:, sl["hi"]][:, 0] / om[:, sl["hi"]][:, 0] - 1.0, 6),
                "max_k2_at_stop": _r(np.nanmax(sol["k2_2000"])),
                "n_invalid_nodes": int(np.sum(~np.isfinite(om))),
                "rk4_steps": sol["n_steps"],
                "roots": roots,
            }
            combos[key] = rec
            if key == primary_key:
                primary_store = {"om": om, "sol": sol, "av": av}
    # ---- RK4 step-halving check (primary combo, 3 f_a points) ----
    sub = np.array([fa[0], fa[fa.size // 2], fa[-1]])
    th_sub = theta[nodes["slices"]["hi"]]
    coarse = solve_omega(sub, th_sub, "w48", "w48_table", c_step=c_step)["omega"]
    fine = solve_omega(sub, th_sub, "w48", "w48_table", c_step=0.5 * c_step, h_max=0.005)["omega"]
    step_check = _r(np.nanmax(np.abs(coarse / fine - 1.0)))
    # ---- direct verification at the primary root ----
    prim_root = combos[primary_key]["roots"]["exact_0_pi|xi=1"]["f_a_star_GeV"]
    verify = None
    if prim_root:
        vv = solve_omega(np.array([prim_root]), theta, "w48", "w48_table", c_step=c_step)["omega"]
        verify = _r(averages(vv, nodes)["exact_0_pi"][0] / OMEGA_DM_H2 - 1.0)
    # ---- DOP853 cross-validation of the vectorized RK4 (primary models) ----
    anchors = []
    xval_max = 0.0
    fa_anchor = [1.0e10, 2.2e11, 1.0e13] if not smoke else [2.2e11]
    th_anchor = [0.5, 2.5, PI * (1.0 - 1.0e-4)]
    rk = solve_omega(np.array(fa_anchor), np.array(th_anchor), "w48", "w48_table", c_step=c_step)["omega"]
    for i, f in enumerate(fa_anchor):
        for j, tv in enumerate(th_anchor):
            ref = dop853_single(f, tv, "w48", "w48_table")
            rel = abs(float(rk[i, j]) / ref - 1.0)
            xval_max = max(xval_max, rel)
            anchors.append({"f_a_GeV": _r(f), "theta_i": _r(tv), "rk4": _r(rk[i, j]), "dop853": _r(ref), "rel": _r(rel, 4)})
    # ---- decomposition of the average at the f_a grid point nearest 2.22e11 (primary models) ----
    i0 = int(np.argmin(np.abs(np.log(fa / W48_FA_XI["1"]))))
    t_cut = -math.log10(1.0 - W48_THETA[-1] / PI)
    tn_a, tw_a = _gl_panels([0.0, 0.05, 0.25, 0.5, 1.0, t_cut], 10)
    tn_b, tw_b = _gl_panels([t_cut, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0], 10)
    th_a, th_b = theta_of_t(tn_a), theta_of_t(tn_b)
    dec = solve_omega(np.array([fa[i0]]), np.concatenate([th_a, th_b]), "w48", "w48_table", c_step=c_step)["omega"][0]
    i_a = float(np.sum(dec[:th_a.size] * PI * LN10 * 10.0 ** (-tn_a) * tw_a))
    i_b = float(np.sum(dec[th_a.size:] * PI * LN10 * 10.0 ** (-tn_b) * tw_b))
    om_trunc_nodes = primary_store["om"][i0, nodes["slices"]["w48"]]
    trap = float(np.sum(0.5 * (om_trunc_nodes[:-1] + om_trunc_nodes[1:]) * np.diff(W48_THETA)))
    decomposition = {
        "f_a_GeV": _r(fa[i0]),
        "int_0_to_3p05": _r(i_a),
        "int_3p05_to_pi": _r(i_b),
        "share_of_integral_above_3p05": _r(i_b / (i_a + i_b)),
        "w48_trapezoid_0p03_to_3p05": _r(trap),
        "avg_exact_0_pi": _r((i_a + i_b) / PI),
        "avg_w48_rule": _r(trap / (W48_THETA[-1] - W48_THETA[0])),
        "avg_ratio_exact_over_w48_rule": _r(((i_a + i_b) / PI) / (trap / (W48_THETA[-1] - W48_THETA[0]))),
    }
    # ---- W48-grid replica (primary models, W48 f_a and theta grids) ----
    idx48 = np.arange(W48_FA.size) if not smoke else np.arange(0, W48_FA.size, 6)
    fa48 = W48_FA[idx48]
    rep = solve_omega(fa48, W48_THETA, "w48", "w48_table", c_step=c_step)
    replica: dict[str, Any] = {"f_a_grid": _rl(fa48), "f_a_index_in_w48_grid": [int(i) for i in idx48],
                               "theta_grid": _rl(W48_THETA)}
    for est in ("omega", "omega_naive_120"):
        omr = rep[est]
        dth = np.diff(W48_THETA)
        post = np.sum(0.5 * (omr[:, :-1] + omr[:, 1:]) * dth[None, :], axis=1) / (W48_THETA[-1] - W48_THETA[0])
        f_rep = {str(xi): root_w48_style(fa48, post, OMEGA_DM_H2 / xi) for xi in (1, 2, 3)}
        dln = np.gradient(np.log(np.maximum(omr, 1e-30)), W48_THETA, axis=1)   # W48 pillar_m1.py:400
        h_best = 0.0
        best_pt = None
        for h_inf in W48_HINF:                                                  # W48 pillar_m1.py:806-833
            for i, f in enumerate(fa48):
                if f <= h_inf / (2.0 * PI):
                    continue
                dtheta = h_inf / (2.0 * PI * f)
                for j in range(W48_THETA.size):
                    o = omr[i, j]
                    p_iso = ((o / OMEGA_DM_H2) * dln[i, j] * dtheta) ** 2
                    beta = p_iso / (A_S + p_iso)
                    if OMEGA_WINDOW[0] <= o <= OMEGA_WINDOW[1] and beta < BETA_ISO_MAX and h_inf > h_best:
                        h_best = float(h_inf)
                        best_pt = {"f_a_GeV": _r(f), "theta_i": _r(W48_THETA[j]), "omega_h2": _r(o), "beta_iso": _r(beta)}
        replica[est] = {
            "post_inf_fa_star_GeV": {k: _r(v) for k, v in f_rep.items()},
            "post_inf_fa_star_ratio_to_w48": {k: _r(v / W48_FA_XI[k]) for k, v in f_rep.items()},
            "pre_inf_max_H_inf_window_method_GeV": _r(h_best),
            "pre_inf_best_point": best_pt,
            "omega_grid_6sig": [[_r(x, 6) for x in row] for row in omr],
        }
    # ---- pre-inflationary scan (all four model combos, frozen probe grids) ----
    h_grid = np.geomspace(1.0e6, 1.0e14, 81)
    pre: dict[str, Any] = {}
    th_hi = theta[nodes["slices"]["hi"]]
    for chi_model in CHI_MODELS:
        for g_model in G_MODELS:
            key = f"chi={chi_model}|g={g_model}"
            if key == primary_key:
                om_hi = primary_store["om"][:, nodes["slices"]["hi"]]
            else:
                om_hi = solve_omega(fa, th_hi, chi_model, g_model, c_step=c_step)["omega"]
            sol_t = solve_theta_for_target(fa, th_hi, om_hi, OMEGA_DM_H2, chi_model, g_model, c_step)
            hmax = h_max_from_slope(fa, sol_t["dln_omega_dtheta"])
            hmax = np.where(sol_t["valid"] & (fa > 0.0), hmax, 0.0)
            viable = []
            for h_inf in h_grid:
                ok = (hmax >= h_inf) & (fa > h_inf / (2.0 * PI))
                viable.append(bool(ok.any()))
            vgrid = h_grid[np.array(viable)]
            ib = int(np.argmax(hmax))
            dln = sol_t["dln_omega_dtheta"]
            harm = 2.0 / sol_t["theta_i"]
            pre[key] = {
                "max_H_inf_grid_GeV": _r(vgrid.max()) if vgrid.size else None,
                "max_H_inf_continuous_GeV": _r(hmax[ib]),
                "argmax_f_a_GeV": _r(fa[ib]),
                "argmax_theta_i": _r(sol_t["theta_i"][ib]),
                "argmax_omega_h2": _r(sol_t["omega_at_theta"][ib]),
                "argmax_at_fa_grid_edge": bool(ib == fa.size - 1),
                "ratio_continuous_to_w48": _r(hmax[ib] / W48_H_INF_MAX_PRE),
                "ratio_grid_to_w48": _r(vgrid.max() / W48_H_INF_MAX_PRE) if vgrid.size else None,
                "theta_i_star": _rl(sol_t["theta_i"]),
                "dln_omega_dtheta_over_harmonic": _rl(dln / harm, 8),
                "H_max_by_fa_GeV": _rl(hmax),
                "theta_solve_residual_max_valid": _r(np.nanmax(np.where(sol_t["valid"], sol_t["residual"], np.nan))),
                "n_fa_with_solution": int(np.sum(sol_t["valid"])),
                "viable_H_count": int(sum(viable)),
            }
    # ---- extended f_a range diagnostic (W48's own f_a span 1e9-1e14, primary models) ----
    fa_ext = np.geomspace(1.0e9, 1.0e14, 6 if smoke else 21)
    om_ext = solve_omega(fa_ext, th_hi, "w48", "w48_table", c_step=c_step)["omega"]
    st_ext = solve_theta_for_target(fa_ext, th_hi, om_ext, OMEGA_DM_H2, "w48", "w48_table", c_step)
    hm_ext = np.where(st_ext["valid"], h_max_from_slope(fa_ext, st_ext["dln_omega_dtheta"]), 0.0)
    ie = int(np.argmax(hm_ext))
    ext = {
        "f_a_grid_GeV": _rl(fa_ext),
        "H_max_by_fa_GeV": _rl(hm_ext),
        "theta_i_star": _rl(st_ext["theta_i"]),
        "max_H_inf_continuous_GeV": _r(hm_ext[ie]),
        "argmax_f_a_GeV": _r(fa_ext[ie]),
        "ratio_to_w48": _r(hm_ext[ie] / W48_H_INF_MAX_PRE),
    }
    # ---- A8 evaluation ----
    prim = combos[primary_key]["roots"]["exact_0_pi|xi=1"]
    fa_star = prim["f_a_star_GeV"]
    a8_i_dev = abs(fa_star / W48_FA_XI["1"] - 1.0) if fa_star else None
    hp = pre[primary_key]["max_H_inf_grid_GeV"]
    a8_ii_factor = max(hp / W48_H_INF_MAX_PRE, W48_H_INF_MAX_PRE / hp) if hp else None
    a8 = {
        "i_fa_star_exact_avg_GeV": fa_star,
        "i_rel_dev_from_w48": _r(a8_i_dev),
        "i_fires": bool(a8_i_dev is not None and a8_i_dev > AXION_FA_REL),
        "ii_max_H_inf_grid_GeV": hp,
        "ii_factor_vs_w48": _r(a8_ii_factor),
        "ii_fires": bool(a8_ii_factor is not None and a8_ii_factor > AXION_HINF_FACTOR),
        "ii_continuous_max_H_inf_GeV": pre[primary_key]["max_H_inf_continuous_GeV"],
        "ii_note": ("max over the frozen probe grid f_a in geomspace(1e10, 1e13, 61) with theta_i solved for "
                    "Omega_a h^2 = 0.12 exactly; the bound rises with f_a, so the argmax sits at the f_a grid edge"),
        "tolerances": {"axion_fa_rel": AXION_FA_REL, "axion_hinf_factor": AXION_HINF_FACTOR},
    }
    a8["fires"] = bool(a8["i_fires"] or a8["ii_fires"])
    return {
        "probe": "P2c_axion_relic",
        "smoke": bool(smoke),
        "grid": {
            "f_a_GeV": _rl(fa),
            "n_f_a": int(fa.size),
            "theta_nodes_total": int(theta.size),
            "ode_trajectories_main_grid": int(len(CHI_MODELS) * len(G_MODELS) * fa.size * theta.size),
            "theta_panels_t": T_PANELS,
            "gauss_legendre_hi_lo": [n_hi, n_lo],
            "theta_nodes_hi": _rl(theta[nodes["slices"]["hi"]]),
            "tail_nodes_theta": _rl(theta[nodes["slices"]["tail"]]),
            "xi_str": [1, 2, 3],
            "H_inf_grid": "geomspace(1e6, 1e14, 81)",
            "chi_models": list(CHI_MODELS),
            "g_models": list(G_MODELS),
            "c_step": c_step,
            "stop_ratio": RATIO_RECORD[-1],
        },
        "conventions": {
            "omega_formula": "Omega h^2 = m_a0 (n_a / s)(T_stop) s_0 / (rho_c / h^2), n_a = f_a^2 [pendulum action + (3H + mdot/m) theta thetadot / (2 m)]",
            "isocurvature": "P_iso = (H_inf / (2 pi f_a))^2 (dln Omega / d theta_i)^2; beta_iso = P_iso / (P_iso + A_s), A_s = 2.10e-9",
            "average_exact": "(1/pi) int_0^pi Omega d theta_i: GL panels in t = -log10(1 - theta/pi) to theta = pi - pi 1e-8, plus tail bound Omega_K eps_K / (1 - p / L_K)",
            "average_w48": "trapezoid over linspace(0.03, 3.05, 45) divided by 3.02 (W48 pillar_m1.py:419-421)",
            "chi_w48": "chi0 / (1 + (T / 0.150)^8.16), chi0 = 0.0756^4 GeV^4",
            "chi_borsanyi_powerlaw": "chi0 for T <= 0.150 GeV, chi0 (T / 0.150)^-8.16 above",
            "g_smooth_fit": "free massive ideal-gas species sum; QCD sector logistic blend HRG -> free QGP at 0.170 GeV, width 0.15 in ln T",
        },
        "models": combos,
        "rk4_step_halving_max_rel": step_check,
        "dop853_crossvalidation": {"anchors": anchors, "max_rel": _r(xval_max, 4)},
        "average_decomposition_near_w48_root": decomposition,
        "primary_root_direct_check_rel": verify,
        "w48_replica": replica,
        "pre_inflationary": pre,
        "pre_inflationary_extended_fa_1e9_1e14": ext,
        "A8": a8,
    }


def _dump(obj: Any) -> str:
    return json.dumps(obj, allow_nan=False, sort_keys=True, indent=1) + "\n"


def _compare_w48_grid(res: dict[str, Any], lane_dir: str) -> dict[str, Any] | None:
    """Local-only: compare the replica grid with W48's archived 5-significant-digit omega grid."""
    path = os.path.join(lane_dir, "..", "wave48_cosmo_dm_inflation_cc", "results", "m1_spark.json")
    if not os.path.exists(path):
        return None
    with open(path, "r", encoding="utf-8") as fh:
        w48 = json.load(fh)["axion_misalignment"]
    idx = np.array(res["w48_replica"]["f_a_index_in_w48_grid"], dtype=int)
    ref = np.array(w48["omega_grid_rounded"], dtype=float)[idx]
    fa_ok = np.allclose(np.array(w48["f_a_vals"], dtype=float)[idx], np.array(res["w48_replica"]["f_a_grid"]), rtol=1e-9)
    out: dict[str, Any] = {"source": "exploratory/wave48_cosmo_dm_inflation_cc/results/m1_spark.json (read-only data)",
                           "f_a_grid_matches": bool(fa_ok), "rows_compared": int(idx.size)}
    mid = int(np.argmin(np.abs(np.array(res["w48_replica"]["f_a_grid"]) - 2.2e11)))
    for est in ("omega", "omega_naive_120"):
        mine = np.array(res["w48_replica"][est]["omega_grid_6sig"], dtype=float)
        rel = mine / ref - 1.0
        out[est] = {"max_abs_rel": _r(np.max(np.abs(rel)), 6), "median_rel": _r(np.median(rel), 6),
                    "rel_by_theta_at_fa_near_2p2e11": _rl(rel[mid], 5),
                    "f_a_near_2p2e11_GeV": res["w48_replica"]["f_a_grid"][mid]}
    return out


def main(argv: list[str]) -> int:
    """Default: reduced (smoke) grid -> results/axion_relic_local.json.  --full: full grid; written
    only to the path given by --out (the full grid is the Spark deliverable)."""
    full = "--full" in argv
    lane_dir = os.path.dirname(os.path.abspath(__file__))
    res = run_grid(smoke=not full)
    cmp_ = _compare_w48_grid(res, lane_dir)
    if cmp_ is not None:
        res["w48_archived_grid_comparison"] = cmp_
    out_path = None
    if "--out" in argv:
        out_path = argv[argv.index("--out") + 1]
    elif not full:
        os.makedirs(os.path.join(lane_dir, "results"), exist_ok=True)
        out_path = os.path.join(lane_dir, "results", "axion_relic_local.json")
    if out_path is not None:
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(_dump(res))
    sys.stdout.write(_dump({"A8": res["A8"], "w48_archived_grid_comparison": cmp_}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
