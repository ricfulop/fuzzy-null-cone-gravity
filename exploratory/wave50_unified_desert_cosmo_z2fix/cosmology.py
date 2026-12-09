"""Biased-wall, misalignment and two-field diagnostics on the shared point."""
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from model import C, D, HBAR, LHS, LS, M0_SQ, MP, MS, P, TRILINEAR, V_TRUE, rge
import axion_relic
import inflation2f

G_ANN = 107.75
# Equilibrated plasma proxy at reheating: SM + S + VL quarks + complex PQ.
G_REHEAT = G_ANN + 7 / 8 * 72 + 2
A_WALL = 0.8
C_ANN = 2.0


def hubble(temperature, degrees):
    return math.sqrt(math.pi ** 2 * degrees / 90) * temperature ** 2 / MP


def wall_vacua(temperature, cubic=C, odd_portal=D):
    # The leading thermal potential is T^2 Tr[M^2(S)] / 24.
    thermal_mass = (LS / 4 + LHS / 6) * temperature ** 2
    thermal_tadpole = (cubic + 4 * odd_portal) * temperature ** 2 / 24
    roots = sorted(float(root.real) for root in np.roots([LS, cubic / 2, thermal_mass - M0_SQ,
                                                  thermal_tadpole]) if abs(root.imag) < 1e-6)
    if len(roots) != 3:
        raise ValueError("the potential does not have a resolved pair of minima")
    lo, _, hi = roots
    # Factor the difference V(hi)-V(lo) to avoid subtracting the even vacuum energy.
    dv = (hi - lo) * (
        LS * (hi + lo) * (hi * hi + lo * lo) / 4
        + cubic * (hi * hi + hi * lo + lo * lo) / 6
        + (thermal_mass - M0_SQ) * (hi + lo) / 2 + thermal_tadpole
    )
    sigma = 2 * math.sqrt(2 * LS) / 3 * ((M0_SQ - thermal_mass) / LS) ** 1.5
    return {"minima": [lo, hi], "Delta_V": abs(dv), "sigma": sigma}


def wall_result():
    tc = math.sqrt(M0_SQ / (LS / 4 + LHS / 6))

    def pressure_balance(t):
        v = wall_vacua(t)
        return v["Delta_V"] / (2 * C_ANN * A_WALL * v["sigma"]) - hubble(t, G_ANN)

    t_ann = brentq(pressure_balance, 1e3, 0.9 * tc)
    ann = wall_vacua(t_ann)
    vacuum = wall_vacua(0)
    h_ann = hubble(t_ann, G_ANN)
    h_dom = 2 * A_WALL * vacuum["sigma"] / (3 * MP ** 2)
    t_dom = math.sqrt(h_dom * MP / math.sqrt(math.pi ** 2 * G_ANN / 90))
    width = TRILINEAR ** 2 / (8 * math.pi * MS)
    reheat = math.sqrt(width * MP / math.sqrt(math.pi ** 2 * G_REHEAT / 90))
    omega_r_h2 = 4.18e-5
    redshift = (G_ANN / 3.36) * (3.9091 / G_ANN) ** (4 / 3)
    omega_peak = omega_r_h2 * redshift * 0.7 * (A_WALL * ann["sigma"] / (MP ** 2 * h_ann)) ** 2 / (24 * math.pi)
    f_peak = h_ann / HBAR / (2 * math.pi) * axion_relic.T0_GEV / t_ann * (3.9091 / G_ANN) ** (1 / 3)
    # Scaling-spectrum approximation f^3 below and f^-1 above peak.
    omega_integrated = omega_peak * (1 / 3 + 1)
    neff_gw = omega_integrated / 5.61e-6
    pta_frequencies = (2e-9, 1e-7)
    omega_pta = omega_peak * min((min(pta_frequencies[1], f_peak) / f_peak) ** 3,
                                 f_peak / max(pta_frequencies[0], f_peak))
    omega_pta_reference = 1e-10
    return {
        "T_c_unbiased": tc, "T_ann": t_ann, "T_dom": t_dom,
        "Delta_V": vacuum["Delta_V"], "Delta_V_at_ann": ann["Delta_V"],
        "tension_at_ann_GeV3": ann["sigma"], "minima_at_ann_GeV": ann["minima"],
        "T_reh": reheat, "gstar_reheat_proxy": G_REHEAT, "gstar_wall_epoch": G_ANN,
        "tau_S": HBAR / width, "width_GeV": width,
        "wall_fraction_at_ann": 2 * A_WALL * ann["sigma"] / (3 * MP ** 2 * h_ann),
        "GW_peak_Hz": f_peak, "GW_peak_Omega_h2": omega_peak,
        "GW_PTA_band_Hz": list(pta_frequencies), "GW_PTA_band_max_Omega_h2": omega_pta,
        "GW_Delta_N_eff": neff_gw, "pta_reference_Omega_h2": omega_pta_reference,
        "pta_ratio_max": omega_pta / omega_pta_reference, "cmb_ratio": neff_gw / 0.17,
        "scope": "leading thermal potential and radiation-era scaling estimate",
    }


def axion_result():
    fa = np.unique([*np.geomspace(1e11, 2.5e11, 9), P["f_a"]])
    nodes = axion_relic.node_set(10, 6)
    solution = axion_relic.solve_omega(fa, nodes["theta"], "w48", "w48_table")
    average = axion_relic.averages(solution["omega"], nodes)
    relic = average["exact_0_pi"]
    return {
        "fa_GeV": P["f_a"], "m_a_microeV": axion_relic.m_a_uev(P["f_a"]),
        "angle_min": 0, "angle_max": math.pi,
        "Omega_h2": float(relic[np.searchsorted(fa, P["f_a"])]),
        "fa_at_target_GeV": axion_relic.root_loglog_cubic(fa, relic, 0.12),
        "quadrature_max_relative_difference": float(max(abs(average["exact_0_pi_lo_order"] / relic - 1))),
        "tail_max_fraction": float(max(average["tail_bound_rel"])),
        "scan": [{"fa_GeV": float(f), "Omega_h2": float(o)} for f, o in zip(fa, relic, strict=True)],
        "scope": "specified susceptibility and g-star table, misalignment only",
    }


def relevant_running(flow):
    """One-loop Hessian-trace beta functions in the H/S projection.

    The signed mass terms are (mH2 H†H - mS2 S²/2). The independent S
    tadpole vanishes at matching and is subsequently generated.
    """
    def beta(t, state):
        c, d, _, m_s2, m_h2 = state
        x, _ = flow.state_at(t)
        g1, g2 = x[:2]
        lh, lhs, ls = x[8:11]
        two_gamma_h = 2 * (3 * sum(x[3:7] ** 2) + x[7] ** 2) - 0.9 * g1 ** 2 - 4.5 * g2 ** 2
        return np.array([
            18 * ls * c + 12 * lhs * d,
            lhs * c + (12 * lh + 4 * lhs + two_gamma_h) * d,
            -m_s2 * c + 4 * m_h2 * d,
            6 * ls * m_s2 - c * c - 4 * d * d - 4 * lhs * m_h2,
            (12 * lh + two_gamma_h) * m_h2 - lhs * m_s2 + 2 * d * d,
        ]) / (16 * math.pi ** 2)

    initial = [C, D, 0, M0_SQ, -LHS * V_TRUE ** 2 / 2 - D * V_TRUE - rge.HIGGS ** 2 / 2]
    lo, hi = math.log(MS) + 1e-10, flow.t_end
    result = solve_ivp(beta, (lo, hi), initial, method="DOP853", rtol=1e-8, atol=[1e-14] * 5,
                       dense_output=True)
    if not result.success or result.t[-1] < hi:
        raise RuntimeError(result.message)
    return result


def inflation_result(flow):
    odd = relevant_running(flow)
    t = np.linspace(odd.t[0], odd.t[-1], 500)
    x = np.array([flow.state_at(z)[0][8:11] for z in t])
    coup = inflation2f.Couplings(t, *x.T)
    # Dimensionful contributions use units of M_P and the full coordinate
    # gradient and Hessian of V_odd/Omega^2 (including scale derivatives).
    odd_interp = CubicSpline(t, odd.sol(t).T / [MP, MP, MP ** 3, MP ** 2, MP ** 2])
    base_class = inflation2f._TwoField

    class BiasedValley(base_class):
        def pot(self, h, s, second=True):
            base = super().pot(h, s, second)
            omega = self.omega(h, s)
            v = np.array([h, s])
            go = 2 * np.array([self.xh, self.xs]) * v
            ho = np.diag(2 * np.array([self.xh, self.xs]))
            rad2 = h * h + s * s
            scale = min(t[-1], max(t[0], self.t_of(h, s)))
            gt = v / rad2 - go / (2 * omega)
            ht = np.eye(2) / rad2 - 2 * np.outer(v, v) / rad2 ** 2 - ho / (2 * omega) + np.outer(go, go) / (2 * omega ** 2)
            mon = np.array([s ** 3 / 6, s * h * h / 2, s, -s * s / 2, h * h / 2])
            grad = np.array([[0, s * s / 2], [s * h, h * h / 2], [0, 1], [0, -s], [h, 0]])
            hess = np.array([[[0, 0], [0, s]], [[s, h], [h, 0]], [[0, 0], [0, 0]],
                             [[0, 0], [0, -1]], [[1, 0], [0, 0]]])
            w, w1, w2 = (odd_interp(scale, i) for i in range(3))
            value = w @ mon
            g = w @ grad + (w1 @ mon) * gt
            result = [value / omega ** 2, *(g / omega ** 2 - 2 * value * go / omega ** 3)]
            if second:
                a = w1 @ grad
                hv = (np.tensordot(w, hess, axes=1) + np.outer(a, gt) + np.outer(gt, a)
                      + (w1 @ mon) * ht + (w2 @ mon) * np.outer(gt, gt))
                hu = hv / omega ** 2 - 2 * (np.outer(g, go) + np.outer(go, g) + value * ho) / omega ** 3
                hu += 6 * value * np.outer(go, go) / omega ** 4
                result.extend((hu[0, 0], hu[0, 1], hu[1, 1]))
            return tuple(a + float(b) for a, b in zip(base, result, strict=True))

    inflation2f._TwoField = BiasedValley
    try:
        result = inflation2f.two_field(coup, P["xi_H"], P["xi_S"], alpha0=math.pi / 2 - 0.05, N_list=(55,))
    finally:
        inflation2f._TwoField = base_class
    if not result["ok"]:
        raise RuntimeError(result["reason"])
    pivot = next(iter(result["N"].values()))
    odd_pivot = odd.sol(math.log(pivot["mu_star_GeV"]))
    return {
        "N_star": 55, "As": pivot["A_s_ms"], "ns": pivot["n_s_ms"], "r": pivot["r_ms"],
        "beta_iso": pivot["beta_iso"], "Lambda_uni": result["Lambda_uni_GeV"],
        "mu_3_at_pivot_GeV": float(odd_pivot[0]), "mu_HS_at_pivot_GeV": float(odd_pivot[1]),
        "tadpole_at_pivot_GeV3": float(odd_pivot[2]), "pivot": pivot,
        "scope": "two-field MS on mixed-order running with one-loop H/S relevant projection",
    }
