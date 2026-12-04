"""Kahler-moduli stabilisation (LVS) on the explicit Swiss-cheese base B = Bl_pt P^3 = P(O + O(1)) over P^2.

Volume (exact, from base_geometry ring): J = t_b (zeta + H) - t_s zeta, V = (t_b^3 - t_s^3)/6,
tau_i = t_i^2/2, so V = (sqrt2/3)(tau_b^(3/2) - tau_s^(3/2)).  Small cycle D_s = zeta = P^2 with normal O(-1):
ED3 chi(O) = 1 (one-instanton W term, a = 2 pi).  alpha'^3: xi = -chi(X3) zeta(3) / (2 (2 pi)^3) with the
Sen-limit double cover chi(X3) = 2 c3 - 2 c1 c2 - 4 c1^3 = -260 (computed in base_geometry).  Full N = 1 F-term
potential is minimised numerically (no large-volume approximation), Hessian reported, AdS status explicit.
Complex structure and dilaton: statistical (Denef-Douglas), NOT solved.  Writes stabilized_moduli_handoff.json.
"""
from __future__ import annotations

import json
import os
from math import pi, sqrt, log, exp

import numpy as np
from scipy.optimize import minimize, brentq
from scipy.special import zeta
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
MP = 2.435e18
CHI_X3 = -260
A_INST, A_PREF = 2 * pi, 1.0


def xi_hat(gs):
    return -CHI_X3 * zeta(3) / (2 * (2 * pi) ** 3) / gs ** 1.5


def potential(tb, ts, gs, W0):
    """F-term potential with the instanton axion at its minimum (relative sign -1).

    Evaluated with mpmath at 60 digits: the no-scale cancellation is O(1/V) relative, beyond double precision
    for V > 1e12.  Returns floats (V_F, volume, V + xi/2).
    """
    with mp.workdps(60):
        tb, ts = mp.mpf(tb), mp.mpf(ts)
        xh = mp.mpf(xi_hat(gs))
        c = mp.sqrt(2) / 3
        V = c * (tb ** 1.5 - ts ** 1.5)
        Vi = [1.5 * c * mp.sqrt(tb), -1.5 * c * mp.sqrt(ts)]
        Vij = [[0.75 * c / mp.sqrt(tb), 0], [0, -0.75 * c / mp.sqrt(ts)]]
        Y = V + xh / 2
        K = -2 * mp.log(Y)
        Ki = [-2 * v / Y for v in Vi]
        G = mp.matrix(2, 2)
        for i in range(2):
            for j in range(2):
                G[i, j] = (2 * Vi[i] * Vi[j] / Y ** 2 - 2 * Vij[i][j] / Y) / 4
        Ginv = G ** -1
        e = A_PREF * mp.exp(-A_INST * ts)
        W = mp.mpf(W0) - e
        DW = [0.5 * Ki[0] * W, A_INST * e + 0.5 * Ki[1] * W]
        quad = sum(DW[i] * Ginv[i, j] * DW[j] for i in range(2) for j in range(2))
        val = (mp.mpf(gs) / 2) * mp.exp(K) * (quad - 3 * W ** 2)
        return float(val), float(V), float(Y)


def minimise(gs, W0, guess):
    vref = abs(potential(exp(guess[0]), exp(guess[1]), gs, W0)[0]) or 1.0
    def f(x):
        tb_, ts_ = exp(x[0]), exp(x[1])
        if tb_ <= 1.05 * ts_:
            return 1e30
        try:
            return potential(tb_, ts_, gs, W0)[0] / vref
        except (ValueError, TypeError, ZeroDivisionError):
            return 1e30
    res = minimize(f, guess, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-30, "maxiter": 40000})
    res = minimize(f, res.x, method="Nelder-Mead", options={"xatol": 1e-13, "fatol": 1e-32, "maxiter": 40000})
    tb, ts = exp(res.x[0]), exp(res.x[1])
    # Hessian in log variables x = ln tau, normalised by |V_min| (dimensionless, O(1) entries)
    Vref = abs(potential(tb, ts, gs, W0)[0])
    fv = lambda x: potential(exp(x[0]), exp(x[1]), gs, W0)[0] / Vref
    x0 = np.array([log(tb), log(ts)])
    h = 1e-3
    H = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            ei, ej = np.eye(2)[i] * h, np.eye(2)[j] * h
            H[i, j] = (fv(x0 + ei + ej) - fv(x0 + ei - ej) - fv(x0 - ei + ej) + fv(x0 - ei - ej)) / (4 * h * h)
    grad = [(fv(x0 + np.eye(2)[i] * h) - fv(x0 - np.eye(2)[i] * h)) / (2 * h) for i in range(2)]
    Vmin, vol, Y = potential(tb, ts, gs, W0)
    eig = np.linalg.eigvalsh(H)
    W = W0 - A_PREF * exp(-A_INST * ts)
    m32 = sqrt(gs / 2) * abs(W) / Y * MP
    Ms = MP * gs ** 0.25 * sqrt(pi / vol)
    return {"g_s": gs, "W0": W0, "tau_b": tb, "tau_s": ts, "volume": vol, "xi_hat": float(xi_hat(gs)),
            "xi_hat_over_volume": float(xi_hat(gs) / vol), "V_min_MP4": float(Vmin), "AdS": bool(Vmin < 0),
            "hessian_logtau_eigenvalues_over_absVmin": list(map(float, eig)), "gradient_logtau_over_absVmin": list(map(float, grad)), "hessian_positive": bool(np.all(eig > 0)),
            "m_3/2_GeV": float(m32), "M_string_GeV": Ms, "M_KK_GeV": Ms / vol ** (1 / 6),
            "a_tau_s": A_INST * ts, "controlled_tau_s_gt_1_and_xi_over_V_lt_0p1": bool(ts > 1 and xi_hat(gs) / vol < 0.1)}


def lvs_guess(gs, W0):
    ts = (xi_hat(gs) * 3 / sqrt(2) * 0.5) ** (2 / 3) + 0.5
    vol = 3 * W0 * sqrt(ts) * exp(A_INST * ts) / (4 * A_INST * A_PREF) * sqrt(2)
    tb = (3 * vol / sqrt(2)) ** (2 / 3)
    return np.array([log(max(tb, 2 * ts)), log(ts)])


def gut_on_big_cycle(gs, alpha_gut_inv=25.10):
    """GUT divisor ~ big cycle: alpha^-1 = 2 tau_GUT (DBI, Einstein frame).  Find W0 giving tau_b = alpha^-1/2."""
    tau_target = alpha_gut_inv / 2
    def gap(lw):
        r = minimise(gs, 10 ** lw, lvs_guess(gs, 10 ** lw))
        return log(r["tau_b"]) - log(tau_target)
    lws = np.linspace(-10, -4, 7)
    vals = []
    for lw in lws:
        try:
            vals.append(gap(lw))
        except Exception:
            vals.append(np.nan)
    out = {"target_tau_GUT": tau_target, "scan_log10W0": list(map(float, lws)),
           "scan_log_tau_b_gap": [float(v) if np.isfinite(v) else None for v in vals]}
    for i in range(len(lws) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
            lw = brentq(gap, lws[i], lws[i + 1], xtol=1e-6)
            out["solution"] = minimise(gs, 10 ** lw, lvs_guess(gs, 10 ** lw))
            break
    return out


def complex_structure_statistics(h31_lower=77, L_budget=15):
    """Denef-Douglas style estimates only; nothing is solved."""
    b3 = 2 * (h31_lower + 1)
    log10_nvac = (b3 / 2) * np.log10(2 * pi * L_budget) - sum(np.log10(np.arange(1, b3 // 2 + 1)))
    return {"h31_lower_bound_KMW_base": h31_lower, "tadpole_budget_after_gauge_flux_m0": L_budget,
            "tadpole_budget_after_gauge_flux_m5": -15, "K=b3": b3,
            "log10_flux_vacua_estimate": float(log10_nvac),
            "P(g_s<0.3)_fundamental_domain": 3 * 0.3 / pi,
            "P(|W0|<w)": "~ w^2 (uniform in the complex W0 plane near 0)",
            "status": "statistical only; no explicit G4 flux fixing U and tau constructed"}


def main():
    pts = []
    for gs, W0 in ((0.2, 1.0), (0.25, 1.0), (0.3, 1.0), (0.2, 10.0)):
        pts.append(minimise(gs, W0, lvs_guess(gs, W0)))
    gut = gut_on_big_cycle(0.2)
    rep = pts[0]
    handoff = {
        "status": "ILLUSTRATIVE_KAHLER_SECTOR_ONLY: no globally consistent GUT flux vacuum exists in the scanned geometries",
        "geometry": "B = Bl_pt P^3 (P^2 base, T = 1): two-modulus Swiss cheese; chi(X3) = -260 (Sen limit)",
        "representative_point": rep,
        "g_s": rep["g_s"], "volume": rep["volume"], "M_string_GeV": rep["M_string_GeV"], "m_3/2_GeV": rep["m_3/2_GeV"],
        "kahler_vevs": {"tau_b": rep["tau_b"], "tau_s": rep["tau_s"]},
        "complex_structure_vevs": None, "axio_dilaton": {"g_s": rep["g_s"], "fixed_by": "assumed input (not solved)"},
        "AdS_or_dS": "AdS (V_min < 0); no uplift constructed or claimed",
        "scan": pts, "gut_on_big_cycle_g_s_0p2": gut,
        "complex_structure": complex_structure_statistics(),
        "conventions": {"M_P_reduced_GeV": MP, "e^K_dilaton": "g_s/2", "e^K_cs": 1, "ED3": "a = 2 pi, A = 1",
                        "M_s": "M_P g_s^(1/4) sqrt(pi/V)", "m_3/2": "sqrt(g_s/2) |W| / (V + xi/2) M_P"},
    }
    with open(os.path.join(HERE, "stabilized_moduli_handoff.json"), "w") as f:
        json.dump(handoff, f, indent=1, allow_nan=False)
    for p in pts:
        print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in p.items()})
    print("GUT", gut.get("solution"))


if __name__ == "__main__":
    main()
