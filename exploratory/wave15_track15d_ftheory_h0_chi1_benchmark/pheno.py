"""Two-loop MSSM gauge running, hypercharge-flux thresholds and proton decay estimates.

Inputs (PDG 2024 MS-bar at M_Z): alpha_em^-1 = 127.951, sin^2 theta_W = 0.23121, alpha_s = 0.1180;
SM running below M_SUSY (two-loop gauge, one-loop top Yukawa), MSSM above (N_H = 1 pair, tan beta = 10).
Hypercharge flux on S[U(3) x U(2)] with unit m (m/5 of the integral class M, M^2 = -2): at the KK scale
alpha_a^-1 = (2/g_s)(v - (1/2) int c1(L_a)^2), giving alpha_2^-1 - alpha_3^-1 = m^2 |M^2| / (5 g_s) and the
tree relation alpha_1^-1 = (3/5) alpha_2^-1 + (2/5) alpha_3^-1 (Blumenhagen arXiv:0812.0248).
Writes unification_proton.json.
"""
from __future__ import annotations

import json
import os
from math import log, pi, sqrt, exp

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
MZ = 91.1876
INPUTS = {"alpha_em_inv_MZ": 127.951, "sin2_thetaW_MZ": 0.23121, "alpha_s_MZ": 0.1180, "m_top_pole": 172.5,
          "M_SUSY_GeV": 1000.0, "tan_beta": 10.0, "super_k_p_to_epi0_years": 2.4e34,
          "super_k_p_to_Knu_years": 5.9e33}
SM_B = np.array([41 / 10, -19 / 6, -7.0])
SM_BB = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
SM_CT = np.array([17 / 10, 3 / 2, 2.0])
MS_B = np.array([33 / 5, 1.0, -3.0])
MS_BB = np.array([[199 / 25, 27 / 5, 88 / 5], [9 / 5, 25, 24], [11 / 5, 9, 14]])
MS_CT = np.array([26 / 5, 6.0, 4.0])


def couplings_MZ(alpha_s=None, s2w=None):
    a_em = 1 / INPUTS["alpha_em_inv_MZ"]
    s2 = INPUTS["sin2_thetaW_MZ"] if s2w is None else s2w
    a1 = (5 / 3) * a_em / (1 - s2)
    a2 = a_em / s2
    a3 = INPUTS["alpha_s_MZ"] if alpha_s is None else alpha_s
    return np.sqrt(4 * pi * np.array([a1, a2, a3]))


def rhs(t, y, susy):
    g, yt = y[:3], y[3]
    b, bb, ct = (MS_B, MS_BB, MS_CT) if susy else (SM_B, SM_BB, SM_CT)
    k = 1 / (16 * pi ** 2)
    dg = g ** 3 * k * b + g ** 3 * k ** 2 * (bb @ (g ** 2) - ct * yt ** 2)
    if susy:
        dy = yt * k * (6 * yt ** 2 - 13 / 15 * g[0] ** 2 - 3 * g[1] ** 2 - 16 / 3 * g[2] ** 2)
    else:
        dy = yt * k * (4.5 * yt ** 2 - 17 / 20 * g[0] ** 2 - 9 / 4 * g[1] ** 2 - 8 * g[2] ** 2)
    return np.r_[dg, dy]


def run(alpha_s=None, s2w=None, mu_max=1e19, n=400):
    g0 = couplings_MZ(alpha_s, s2w)
    yt0 = sqrt(2) * 162.5 / 246.22          # MS-bar m_t(m_t) ~ 162.5 GeV, run from M_Z (one-loop accuracy)
    ms = INPUTS["M_SUSY_GeV"]
    t1 = log(ms / MZ)
    s1 = solve_ivp(rhs, (0, t1), np.r_[g0, yt0], args=(False,), rtol=1e-10, atol=1e-12, dense_output=True)
    beta = np.arctan(INPUTS["tan_beta"])
    y1 = s1.y[:, -1].copy()
    y1[3] = y1[3] / np.sin(beta)
    t2 = log(mu_max / MZ)
    s2 = solve_ivp(rhs, (t1, t2), y1, args=(True,), rtol=1e-10, atol=1e-12, dense_output=True)

    def ainv(mu):
        t = log(mu / MZ)
        g = (s1.sol(t) if t <= t1 else s2.sol(t))[:3]
        return 4 * pi / g ** 2
    return ainv


def analysis():
    ainv = run()
    mgut = brentq(lambda lm: (lambda a: a[0] - a[1])(ainv(10 ** lm)), 14, 18.5)
    MG = 10 ** mgut
    a = ainv(MG)
    # scale where the hypercharge-flux tree relation alpha1^-1 = 3/5 alpha2^-1 + 2/5 alpha3^-1 holds
    rel = lambda lm: (lambda b: b[0] - 0.6 * b[1] - 0.4 * b[2])(ainv(10 ** lm))
    mstar = 10 ** brentq(rel, 14, 18.5)
    b = ainv(mstar)
    delta = b[1] - b[2]
    # alpha_s(M_Z) required for exact unification (one-scale)
    def mismatch(als):
        f = run(alpha_s=als)
        m = brentq(lambda lm: (lambda c: c[0] - c[1])(f(10 ** lm)), 14, 18.5)
        c = f(10 ** m)
        return c[2] - c[0]
    as_pred = brentq(mismatch, 0.10, 0.15)
    # sin^2 theta_W predicted from alpha_em, alpha_s with exact unification
    def mismatch_s(s2):
        f = run(s2w=s2)
        m = brentq(lambda lm: (lambda c: c[0] - c[1])(f(10 ** lm)), 13, 18.9)
        c = f(10 ** m)
        return c[2] - c[0]
    s2_pred = brentq(mismatch_s, 0.225, 0.240)
    out = {"inputs": INPUTS,
           "two_loop_MSSM": {"log10_MGUT_alpha1_eq_alpha2": mgut, "alpha_inv_at_MGUT": list(map(float, a)),
                             "alpha3_inv_minus_alpha12_inv_at_MGUT": float(a[2] - a[0]),
                             "alpha_s_MZ_required_for_exact_unification": as_pred,
                             "sin2_thetaW_predicted_given_alpha_s": s2_pred},
           "hypercharge_flux_threshold": {
               "log10_M_star_tree_relation": float(np.log10(mstar)), "alpha_inv_at_M_star": list(map(float, b)),
               "Delta_low_energy_alpha2inv_minus_alpha3inv": float(delta),
               "flux_prediction_Delta": "m^2 |M^2| / (5 g_s) > 0",
               "required_g_s_m1": (2.0 / (5 * delta)) if delta > 0 else None,
               "required_g_s_m5": (50.0 / (5 * delta)) if delta > 0 else None,
               "flux_Delta_at_g_s": {f"{gs}": {"m1": 2 / (5 * gs), "m5": 50 / (5 * gs)} for gs in (0.1, 0.2, 0.3)},
               "sign_compatible": bool(delta > 0)}}
    out["proton_decay"] = proton(MG, 1 / a[0])
    out["running_table"] = [{"log10_mu": float(lm), "alpha_inv": list(map(float, ainv(10 ** lm)))}
                            for lm in np.linspace(np.log10(MZ), 17.5, 40)]
    return out


def proton(MX, alpha_gut):
    """Dimension-6 gauge exchange p -> e+ pi0 (Nath-Fileviez Perez conventions; lattice W0 from Aoki et al 2017)."""
    mp, mpi = 0.938272, 0.134977
    W0 = 0.131                       # |<pi0|(ud)_R u_L|p>| in GeV^2
    AR = 2.5                         # long+short distance renormalization, assumed
    Vud = 0.9737
    g2 = 4 * pi * alpha_gut
    hbar = 6.582119569e-25           # GeV s
    year = 3.15576e7

    def tau(M):
        C = g2 / M ** 2
        gamma = mp / (32 * pi) * (1 - mpi ** 2 / mp ** 2) ** 2 * AR ** 2 * C ** 2 * (1 + (1 + Vud ** 2) ** 2) * W0 ** 2
        return hbar / gamma / year
    t = tau(MX)
    m_min = brentq(lambda lm: tau(10 ** lm) - INPUTS["super_k_p_to_epi0_years"], 13, 18)
    return {"dim6_tau_p_to_epi0_years_at_MGUT": t, "M_X_GeV": MX, "alpha_GUT": alpha_gut,
            "Super_K_bound_years": INPUTS["super_k_p_to_epi0_years"], "passes_dim6": bool(t > INPUTS["super_k_p_to_epi0_years"]),
            "M_X_min_GeV": 10 ** m_min,
            "dim4": "forbidden: 10_-1 5bar_3 5bar_3 has U(1)_X charge +5 (exact while U(1)_X unbroken)",
            "dim5": ("QQQL ~ 10_-1^3 5bar_3 has U(1)_X charge 0: allowed; generated by colour-triplet KK exchange on the "
                     "Higgs curve with M_T ~ M_KK; rate depends on uncomputed triplet couplings and soft masses; no bound claimed"),
            "hadronic_inputs": {"W0_GeV2": W0, "A_R": AR, "V_ud": Vud}}


def main():
    out = analysis()
    with open(os.path.join(HERE, "unification_proton.json"), "w") as f:
        json.dump(out, f, indent=1, allow_nan=False)
    print(json.dumps({k: v for k, v in out.items() if k != "running_table"}, indent=1))


if __name__ == "__main__":
    main()
