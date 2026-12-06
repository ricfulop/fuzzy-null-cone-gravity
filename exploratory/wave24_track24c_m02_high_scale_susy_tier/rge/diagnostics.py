"""Visible EFT diagnostics. No vacuum-dependent tower is modeled."""
from itertools import product
from math import atan, cos, exp, log, pi, sin

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from rge import w22e, x22e
from verdict import DESIGN

INPUT = DESIGN["inputs"]
MZ = INPUT["MZ_GeV"]
GSTR = INPUT["gstr_diagnostic"]
MSTR = INPUT["string_prefactor_GeV"] * GSTR
M02 = INPUT["MS_GeV"]
SM_INPUTS = dict(mt=INPUT["mt_GeV"], alphas=INPUT["alpha_s_MZ"],
                 mh=INPUT["mh_GeV"], mw=INPUT["MW_GeV"])
LOOP = x22e.L


def integrate(beta, lo, hi, initial, method="DOP853"):
    grid = (2 * log(lo), 2 * log(hi))
    sol = solve_ivp(lambda _, y: beta(y), grid, initial, method=method,
                    rtol=1e-10, atol=1e-13, dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return lambda scale: sol.sol(2 * log(scale))


def qcd_alpha(lo, hi, alpha, flavors, loops=2):
    """MS QCD with fixed active flavor number, using d alpha / d log(mu²)."""
    beta0 = 11 - 2 * flavors / 3
    beta1 = 102 - 38 * flavors / 3

    def beta(x):
        a = x[0]
        return [-beta0 * a**2 / (4 * pi) - (loops == 2) * beta1 * a**3 / (4 * pi)**2]

    if lo == hi:
        return alpha
    return float(integrate(beta, lo, hi, [alpha])(hi)[0])


def beta_mssm(state):
    """Martin–Vaughn Eqs. (4.12), (4.14), (4.16), diagonal third-family limit."""
    a, b, c, t, d, e = state
    one = x22e.beta_mssm(state)
    tau_bottom_trace = 3 * d + e
    common = -16 * c**2 / 9 + 8 * c * b + 15 * b**2 / 2 + b * a
    down_lepton_trace = -3 * (3 * d**2 + t * d + e**2) + (16 * c - 2 * a / 5) * d + 6 * a * e / 5
    top2 = (-22 * t**2 - 5 * d**2 - 5 * t * d - d * e
            + (16 * c + 6 * b + 6 * a / 5) * t + 2 * a * d / 5
            + common + 136 * c * a / 45 + 2743 * a**2 / 450)
    bottom2 = (down_lepton_trace - 5 * t**2 - 3 * d * tau_bottom_trace - 4 * d**2 - 2 * t * d
               + 4 * a * t / 5 + (6 * b + 4 * a / 5) * d
               + common + 8 * c * a / 9 + 287 * a**2 / 90)
    tau2 = (down_lepton_trace - 3 * e * tau_bottom_trace - 4 * e**2 + 6 * b * e
            + 15 * b**2 / 2 + 9 * b * a / 5 + 27 * a**2 / 2)
    one[3:] += np.array([t * top2, d * bottom2, e * tau2]) / LOOP**2
    return one


def visible_gauge(ms, tanb, sm_inputs=SM_INPUTS, loops=3, method="DOP853",
                  sin2=INPUT["sin2_theta_MS_MZ"]):
    """Mix measured MZ gauge inputs with NNLO quartic/Yukawa at the top scale.

    Electroweak MS-bar inputs are used in the full SM convention near MZ.
    QCD alone uses the 5-flavor input below mt and leading top decoupling.
    """
    mt = sm_inputs["mt"]
    alpha = 1 / INPUT["alpha_em_MS_MZ_inverse"]
    gf_mz = 4 * pi * np.array([5 * alpha / (3 * (1 - sin2)), alpha / sin2, sm_inputs["alphas"]])
    at_top = x22e.weak_scale(**sm_inputs)
    beta_sm = lambda y: x22e.beta_sm(y, loops)
    y_mz = integrate(beta_sm, mt, MZ, at_top, method)(MZ)
    y_mz[:3] = gf_mz
    low = integrate(beta_sm, MZ, mt, y_mz, method)
    at_top[:2] = low(mt)[:2]
    at_top[2] = 4 * pi * qcd_alpha(MZ, mt, sm_inputs["alphas"], 5)
    sm = integrate(beta_sm, mt, ms, at_top, method)
    y_ms = sm(ms)
    a_ms = 4 * pi / y_ms[:3] - np.array([0, 2, 3]) / (12 * pi)
    angle = atan(tanb)
    y_mssm = np.r_[4 * pi / a_ms,
                   y_ms[3] / sin(angle)**2,
                   y_ms[4:6] / cos(angle)**2]
    uv = integrate(beta_mssm, ms, MSTR, y_mssm, method)
    inv = lambda scale: 4 * pi / uv(scale)[:3]
    a_str = inv(MSTR)
    delta = a_str - 4 * pi / GSTR**2
    m12 = exp(brentq(lambda lmu: inv(exp(lmu))[0] - inv(exp(lmu))[1], log(ms), log(MSTR)))
    a12 = inv(m12)
    out = {"MS_GeV": ms, "tan_beta_proxy": tanb, "alpha_inverse_MZ": list(4*pi/gf_mz),
           "alpha_inverse_MS_DR": list(a_ms), "Mstr_GeV": MSTR,
           "alpha_inverse_Mstr": list(a_str), "required_delta": list(delta),
           "required_delta_relative_SU2": list(a_str - a_str[1]),
           "M12_GeV": m12, "delta3_at_M12": float(a12[2] - a12[0]),
           "known_finite_DR_conversion": [0, -2 / (12 * pi), -3 / (12 * pi)],
           "known_degenerate_log_shifts": [0, 0, 0],
           "spectrum_thresholds_supplied": None}
    def sm_gauge(scale):
        if scale >= mt:
            return sm(scale)
        values = low(scale)
        values[2] = 4 * pi * qcd_alpha(MZ, scale, sm_inputs["alphas"], 5)
        return values

    return out, sm_gauge, uv, y_ms


def higgs_diagnostics():
    """Grid/box sensitivity, independently anchored by the NNLO weak-scale map."""
    output = {}
    tanbs = INPUT["tan_beta_proxy"]
    for loops in (2, 3):
        rows = []
        for i, j in product((-1, 0, 1), repeat=2):
            inputs = dict(SM_INPUTS,
                          mt=SM_INPUTS["mt"] + i * INPUT["mt_direct_sigma"],
                          alphas=SM_INPUTS["alphas"] + j * INPUT["alpha_s_sigma"])
            model = x22e.Model(inputs, loops=loops)
            roots = [model.roots("high", tanb) for tanb in tanbs]
            # Where the band intersects this EFT's quartic matching curve, solve for tan beta.
            endpoints = []
            for ms in M02:
                f = lambda tb: model.hss_residual(ms, tb)
                endpoints.append(brentq(f, 1, 3) if f(1) * f(3) < 0 else None)
            rows.append({"top_shift_sigma": i, "alpha_s_shift_sigma": j,
                         "roots_by_tan_beta_GeV": roots, "tan_beta_at_M02_endpoints": endpoints})
        output[str(loops)] = rows
    return output


def controls():
    m = x22e.Model(x22e.INPUTS["X22E"])
    legacy = x22e.Model(x22e.INPUTS["PDG2024"])
    high = m.roots("high", 1)[0]
    split = m.roots("split", 1)[0]
    archived = m.unification("high", high, 1)
    archived_split = m.unification("split", split, 1)

    def lifetimes(gauge):
        return [x22e.d6_lifetime_years(gauge["M12_GeV"], 1 / gauge["inverse_alpha_at_M12"][0], a)
                for a in (3.5, 2)]

    # Same degenerate boundary, independent published 22E g vs X22E g² implementation.
    other_sm = w22e.sm()
    def residual(mu):
        state = other_sm(mu)
        return w22e.quartic_residual(state, 1) - w22e.scalar_match(state, 1, True)

    other_root = w22e.sample_root(residual, 1e9, 1e13)[0]
    def top_variation(dmt):
        mt = m.inputs["mt"] + dmt
        return log(x22e.Model(dict(m.inputs, mt=mt)).roots("high", 1)[0], 10)

    mts = (171.41, 171.99, 172.28, 172.57, 172.86, 173.15, 173.34, 173.73)
    historical_top_slope = np.polyfit(mts, [top_variation(mt - m.inputs["mt"]) for mt in mts], 1)[0]
    return {"high_loop2_GeV": high, "high_legacy_pdg_GeV": legacy.roots("high", 1)[0],
            "split_loop2_GeV": split, "gut4d_gauge": archived, "split_gauge": archived_split,
            "gut4d_tau_years": lifetimes(archived), "split_tau_years": lifetimes(archived_split),
            "high_independent_22E_equations_GeV": other_root,
            "local_dlog10MS_dmt": (top_variation(0.01) - top_variation(-0.01)) / 0.02,
            "historical_scan_fit_dlog10MS_dmt": float(historical_top_slope)}
