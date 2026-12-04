"""Independent audit of 23E Task 2: Junghans bound, Table 4 replay, AdS small-cycle control, Hessian.

The potential is built symbolically (sympy) from arXiv:2106.11964 Eqs. (5.20)-(5.23), (5.29) and the
uplift coefficient of Eq. (5.14) (n_b = 1, q_phi = 2), then solved with mpmath Newton iterations in
(ln V, tau_3, tau_4) at 50 digits. Nothing here imports 23E code. Axions sit at the interference
minimum of Eq. (5.24) (cos = -1 for each single-instanton term).

Units: Einstein-frame 4-cycle volumes tau_E in l_s = 2 pi sqrt(alpha'); string frame tau_str = g_s tau_E.
"""
from math import log, log10, pi, sqrt

import mpmath
import sympy as sp

from audit_common import CHI_DP5, CHI_HAT, CHI_X, D_SWISS, ZETA3, xi_of

mpmath.mp.dps = 50
A_E3 = 2 * pi
F_UP = 1 / (2 * sqrt(2) * pi * D_SWISS ** (1 / 3))       # Eq. (5.14)/(5.29): c2/q_phi
F_UP_548_SYMBOLIC = (1 / D_SWISS) ** (1 / 3) / (4 * pi)   # Eq. (5.48) as printed (symbolic part)
M_PLANCK_REDUCED_GEV = 2.435e18

# Table 4 of arXiv:2106.11964v2 (p. 42), transcribed for comparison only (never used as input).
TABLE4 = {
    "chi_eff_56": [(0.10, 3.57e-6, 3.23, 115.6), (0.05, 2.22e-13, 5.98, 301.1), (0.03, 3.72e-23, 9.63, 626.4),
                   (0.02, 1.79e-35, 14.21, 1131.3), (0.01, 1.21e-72, 27.94, 3145.2)],
    "chi_full_96": [(0.10, 2.88e-9, 4.42, 188.6), (0.05, 1.05e-19, 8.35, 503.2), (0.03, 8.38e-34, 13.59, 1057.4),
                    (0.02, 1.61e-51, 20.15, 1919.3), (0.01, 6.85e-105, 39.82, 5363.7)],
}

_L, _t3, _t4, _w, _A3, _A4, _zeta, _up, _a, _d = sp.symbols("L t3 t4 w A3 A4 zeta up a d", positive=True)


def _potential(full):
    vol = sp.exp(_L)
    if not full:        # Eq. (5.23) with cos = -1, plus the uplift of Eq. (5.29)
        terms = [8 * _a**2 * A**2 * sp.sqrt(t) * sp.exp(-2 * _a * t) / (3 * _d * vol)
                 - 4 * _a * A * _w * t * sp.exp(-_a * t) / vol**2 for A, t in ((_A3, _t3), (_A4, _t4))]
        base = sum(terms) + 3 * _zeta * _w**2 / (4 * vol**3)
    else:               # Eqs. (5.20)-(5.22), single-instanton cosines = -1, cross cosine = +1 (see report)
        p, m = 2 * vol + _zeta, 4 * vol - _zeta
        v_alpha = 12 * _zeta * _w**2 / (p**2 * m)
        v_np1 = sum(-8 * _w * A * sp.exp(-_a * t) / (p * m) * (4 * _a * t + 3 * _zeta / p)
                    for A, t in ((_A3, _t3), (_A4, _t4)))
        v_np2 = sum(16 * _a**2 * sp.sqrt(t) * A**2 * sp.exp(-2 * _a * t) / (3 * _d * p)
                    + 4 * A**2 * sp.exp(-2 * _a * t) / (p * m) * (8 * _a * t * (_a * t + 1) + 3 * _zeta / p)
                    for A, t in ((_A3, _t3), (_A4, _t4)))
        v_np2 += (8 * _A3 * _A4 * sp.exp(-_a * (_t3 + _t4)) / (p * m)
                  * (4 * (_a * _t3 + _a * _t4 + 2 * _a**2 * _t3 * _t4) + 3 * _zeta / p))
        base = v_alpha + v_np1 + v_np2
    return base + _up * _w**2 / vol**sp.Rational(8, 3)


def _compile(full):
    expr = _potential(full)
    variables = (_L, _t3, _t4)
    grad = [sp.diff(expr, v) for v in variables]
    hess = [[sp.diff(g, v) for v in variables] for g in grad]
    args = (_L, _t3, _t4, _w, _A3, _A4, _zeta, _up, _a, _d)
    f = sp.lambdify(args, expr, "mpmath")
    g = [sp.lambdify(args, e, "mpmath") for e in grad]
    h = [[sp.lambdify(args, e, "mpmath") for e in row] for row in hess]
    return f, g, h


_COMPILED = {}


def compiled(full=False):
    if full not in _COMPILED:
        _COMPILED[full] = _compile(full)
    return _COMPILED[full]


def zeta_of(euler_abs, gs):
    return mpmath.mpf(xi_of(euler_abs)) / mpmath.mpf(gs) ** mpmath.mpf(1.5)


def ads_point(gs, euler_abs, w_over_a=1.0, a4_over_a3=1.0, full=False, guess=None):
    """Stationary point of V without uplift; returns tau_E, ln V and the scaled Hessian."""
    f, g, h = compiled(full)
    zeta = zeta_of(euler_abs, gs)
    w = mpmath.mpf(w_over_a)
    params = (w, mpmath.mpf(1), mpmath.mpf(a4_over_a3), zeta, mpmath.mpf(0), mpmath.mpf(A_E3), mpmath.mpf(D_SWISS))
    if guess is None:
        t0 = (zeta / (4 * D_SWISS)) ** (mpmath.mpf(2) / 3) + mpmath.mpf(1) / (3 * A_E3)
        l0 = mpmath.log(3 * D_SWISS * mpmath.sqrt(t0) / (4 * A_E3) * w) + A_E3 * t0
        t4_0 = t0 - mpmath.log(1 / mpmath.mpf(a4_over_a3)) / A_E3 if a4_over_a3 != 1.0 else t0
        guess = (l0, t0, t4_0)

    def scaled(L, t3, t4):
        s = mpmath.exp(3 * L) / w**2
        return [s * gi(L, t3, t4, *params) for gi in g]

    L, t3, t4 = mpmath.findroot(scaled, guess, tol=mpmath.mpf(10) ** -40, maxsteps=200)
    s = mpmath.exp(3 * L) / w**2
    hess = mpmath.matrix(3, 3)
    for i in range(3):
        for j in range(3):
            hess[i, j] = s * h[i][j](L, t3, t4, *params)
    eig = mpmath.eigsy(hess)[0]
    resid = max(abs(x) for x in scaled(L, t3, t4))
    schur = hess[0, 0] - (hess[0, 1] ** 2 / hess[1, 1] + hess[0, 2] ** 2 / hess[2, 2]) if hess[1, 2] == 0 else None
    return {
        "gs": gs, "tau3_E": float(t3), "tau4_E": float(t4), "ln_V_E": float(L),
        "tau3_string": float(gs * t3), "tau4_string": float(gs * t4),
        "V_E_over_w_over_A": float(mpmath.exp(L) / w),
        "scaled_potential": float(s * f(L, t3, t4, *params)),
        "scaled_hessian_eigenvalues": [float(x) for x in eig],
        "scaled_hessian_diag": [float(hess[i, i]) for i in range(3)],
        "scaled_hessian_offdiag_t3t4": float(hess[1, 2]),
        "schur_lnV": None if schur is None else float(schur),
        "max_scaled_gradient": float(resid),
    }


def minkowski_point(gs, euler_abs, f_up=F_UP, guess=None):
    """Symmetric Minkowski point: grad V = 0 and V = 0, unknowns (ln V, tau, ln(w/A))."""
    f, g, _ = compiled(False)
    zeta = zeta_of(euler_abs, gs)
    a, d = mpmath.mpf(A_E3), mpmath.mpf(D_SWISS)

    def eqs(L, t, lw):
        w = mpmath.exp(lw)
        params = (w, mpmath.mpf(1), mpmath.mpf(1), zeta, mpmath.mpf(f_up), a, d)
        s = mpmath.exp(3 * L) / w**2
        return [s * g[0](L, t, t, *params), s * (g[1](L, t, t, *params) + g[2](L, t, t, *params)),
                s * f(L, t, t, *params)]

    if guess is None:   # leading-order analytics of Eqs. (5.36)-(5.41) as a starting point only
        t0 = (zeta / (4 * d)) ** (mpmath.mpf(2) / 3)
        v0 = (27 * d / (4 * a * f_up)) ** 3 * 8 * t0 ** mpmath.mpf(1.5)
        lw0 = mpmath.log(v0 * 4 * a / (3 * d * mpmath.sqrt(t0))) - a * t0
        guess = (mpmath.log(v0), t0, lw0)
    L, t, lw = mpmath.findroot(eqs, guess, tol=mpmath.mpf(10) ** -40, maxsteps=400)
    return {"gs": gs, "tau_E": float(t), "V_E": float(mpmath.exp(L)),
            "W0_over_A": float(mpmath.exp(lw)), "V_string": float(gs ** 1.5 * mpmath.exp(L)),
            "max_residual": float(max(abs(x) for x in eqs(L, t, lw)))}


def junghans_bound(euler_abs, stack=8, p_b=2, f_b=0.5, kappa_bbb=4, kappa_s_eff=1.0, alpha=9 / 8):
    """arXiv:2609.35985 Eq. (3.1): V_s = 729 pi^3 alpha^3 xi / (2 a^3 k_bbb^2 ((N/2) p_b f_b)^3 k_sss)."""
    xi_hat = xi_of(euler_abs)
    flux = stack / 2 * p_b * f_b
    bound = 729 * pi**3 * alpha**3 * xi_hat / (2 * A_E3**3 * kappa_bbb**2 * flux**3 * kappa_s_eff)
    return {"corrected_convention": bound, "source_convention_times_N3": bound * stack**3,
            "coefficient_39": 729 * pi**3 * alpha**3 * ZETA3 / (2 * 2 * (2 * pi) ** 3), "flux_factor": flux}


def required_slope(gs, euler_abs, v_string_target=100.0, dressed=True):
    """Leading flux slope r1 (W0 = exp(-2 pi r1/g_s), unit amplitude) giving string-frame volume target.

    Fluxed E3 prefactor: A_eff = exp(-2 pi/g_s) [flux, -F^2/2 = 1] times exp(+2 pi chi(S)/(24 g_s)) if
    the curvature-induced D3 charge is kept in the action ("dressed"); "bare" drops it.
    """
    c = ads_point(gs, euler_abs)["V_E_over_w_over_A"]       # V_E = c * W0/A_eff, exact for Eq. (5.23)
    ln_a_eff = -2 * pi / gs + (2 * pi * CHI_DP5 / 24 / gs if dressed else 0.0)
    ln_w = log(v_string_target / gs**1.5) - log(c) + ln_a_eff
    return -gs * ln_w / (2 * pi)


def audit():
    out = {"F_up": {"eq_5_14_5_29": F_UP, "eq_5_48_printed_symbolic": F_UP_548_SYMBOLIC,
                    "ratio": F_UP / F_UP_548_SYMBOLIC}}
    out["junghans"] = {"chi_hat_56": junghans_bound(56), "chi_96": junghans_bound(96)}

    # Table 4 replay (Minkowski) with F_up of Eq. (5.14) and, as a control, with the (5.48) symbolic value.
    replay, worst = {}, 0.0
    for key, euler_abs in (("chi_eff_56", 56), ("chi_full_96", 96)):
        rows = []
        for gs, w_print, t_print, v_print in TABLE4[key]:
            r = minkowski_point(gs, euler_abs)
            dev = max(abs(r["tau_E"] / t_print - 1), abs(r["V_E"] / v_print - 1), abs(r["W0_over_A"] / w_print - 1))
            worst = max(worst, dev)
            r["max_rel_dev_vs_table4"] = dev
            rows.append(r)
        replay[key] = rows
    alt = minkowski_point(0.1, 96, f_up=F_UP_548_SYMBOLIC)
    out["table4_replay"] = {"rows": replay, "max_rel_dev": worst,
                            "V_string_range": [min(r["V_string"] for v in replay.values() for r in v),
                                               max(r["V_string"] for v in replay.values() for r in v)],
                            "control_eq548_symbolic_gs0p1_chi96": alt}

    # AdS branch.
    ads = {}
    for key, euler_abs in (("chi_hat_56", 56), ("chi_96", 96)):
        xi = xi_of(euler_abs)
        leading = (xi / (4 * D_SWISS)) ** (2 / 3)
        point = ads_point(0.1, euler_abs)
        c = point["V_E_over_w_over_A"]
        full_pts = {str(v): ads_point(0.1, euler_abs, w_over_a=v / c, full=True) for v in (100.0, 300.0, 3000.0)}
        w_inherited = TABLE4["chi_eff_56" if euler_abs == 56 else "chi_full_96"][0][1]
        w_inh = minkowski_point(0.1, euler_abs)["W0_over_A"]
        inherited = ads_point(0.1, euler_abs, w_over_a=w_inh)
        scan = []
        for gs in (0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5):
            p = ads_point(gs, euler_abs)
            scan.append({"gs": gs, "tau_string": p["tau3_string"],
                         "minus_one_curve_area": sqrt(p["tau3_string"] / 2),
                         "worldsheet_weight_exp_minus_2pi_area": float(mpmath.exp(-2 * pi * sqrt(p["tau3_string"] / 2))),
                         "gs_times_E3_action_over_2pi_bare": p["tau3_string"] - CHI_DP5 / 24,
                         "curvature_over_tree": (CHI_DP5 / 24) / p["tau3_string"],
                         "min_hessian_eigenvalue": min(p["scaled_hessian_eigenvalues"])})
        asym = []
        for k in range(0, 13, 2):
            try:
                p = ads_point(0.1, euler_abs, a4_over_a3=10.0 ** (-k))
            except (ValueError, ZeroDivisionError, AttributeError, TypeError):   # Newton left the real chart
                asym.append({"log10_A4_over_A3": -k, "solution": "none found"})
                continue
            if min(p["tau3_E"], p["tau4_E"]) <= 1 / A_E3:          # x = a tau must exceed 1
                asym.append({"log10_A4_over_A3": -k, "solution": "outside x > 1"})
                continue
            if min(p["scaled_hessian_eigenvalues"]) < 1e-6 or p["tau4_E"] > p["tau3_E"]:
                asym.append({"log10_A4_over_A3": -k, "solution": "degenerate (decoupled tau4, zero mode)"})
                continue
            asym.append({"log10_A4_over_A3": -k, "tau3_string": p["tau3_string"], "tau4_string": p["tau4_string"],
                         "min_hessian_eigenvalue": min(p["scaled_hessian_eigenvalues"])})
        v100 = 100 / 0.1**1.5
        ads[key] = {
            "xi": xi, "tau_string_leading": leading, "tau_string_single_cycle_max_leading": 2 ** (2 / 3) * leading,
            "gs_0p1": point, "gs_0p1_full_potential_by_target_V_E": full_pts,
            "inherited_W0_over_A_table4_printed": w_inherited, "inherited_W0_over_A_replayed": w_inh,
            "inherited_V_string": 0.1**1.5 * inherited["V_E_over_w_over_A"] * w_inh,
            "log10_W0_over_A_for_V_string_100": log10(v100 / point["V_E_over_w_over_A"]),
            "gs_scan": scan, "asymmetric_A": asym,
            "max_tau_string_over_scans": max([s["tau_string"] for s in scan]
                                             + [max(a_["tau3_string"], a_["tau4_string"]) for a_ in asym if "tau3_string" in a_]),
            "required_r1_V_string_100": {
                "dressed": {str(gs): required_slope(gs, euler_abs, dressed=True) for gs in (0.05, 0.1, 0.2, 0.3)},
                "bare": {str(gs): required_slope(gs, euler_abs, dressed=False) for gs in (0.05, 0.1, 0.2, 0.3)}},
        }
        # W0 ~ 1 at g_s = 0.1: bulk volume and string scale (estimate, sqrt(pi) g_s^(1/4) M_P / sqrt(V)).
        for label, dressed in (("dressed", True), ("bare", False)):
            ln_a_eff = -2 * pi / 0.1 + (2 * pi * CHI_DP5 / 24 / 0.1 if dressed else 0.0)
            vol = point["V_E_over_w_over_A"] * mpmath.exp(-ln_a_eff)
            ads[key][f"W0_1_{label}"] = {"log10_V_E": float(mpmath.log10(vol)),
                                         "M_s_GeV": float(sqrt(pi) * 0.1**0.25 * M_PLANCK_REDUCED_GEV / mpmath.sqrt(vol))}
    out["ads"] = ads
    out["unit_stretch"] = {
        "criterion": "tau_string >= 2 (unit-area (-1)-curves: area = sqrt(tau_string/2))",
        "xi_needed_symmetric": 4 * D_SWISS * 2 ** 1.5, "xi_needed_single": 2 * D_SWISS * 2 ** 1.5,
        "chi_hat_abs_needed_symmetric": 4 * D_SWISS * 2 ** 1.5 * 2 * (2 * pi) ** 3 / ZETA3,
        "chi_hat_abs_needed_single": 2 * D_SWISS * 2 ** 1.5 * 2 * (2 * pi) ** 3 / ZETA3,
        "bare_action_sign_flip_xi": 4 * D_SWISS * (CHI_DP5 / 24) ** 1.5,
        "model_I_chi_abs": [abs(CHI_HAT), abs(CHI_X)],
    }
    return out


if __name__ == "__main__":
    import json
    print(json.dumps(audit(), indent=1, allow_nan=False)[:6000])
