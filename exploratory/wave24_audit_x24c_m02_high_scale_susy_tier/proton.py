"""Independent proton-decay screen for X24C: C6 targets, lambda'lambda'' bounds, D5 wino stress
points with the c5 requirement, and the D6 X-boson mass bound.

Lattice: Yoo et al. 2111.01608 Table VIII (continuum, MS-bar 2 GeV, Q^2 = 0).  The pi0 element is
pi+/sqrt(2) by isospin (their Eq. 10).  Short-distance factors use one-loop anomalous dimensions with
my own running couplings; the five-flavour long-distance factor uses two-loop QCD.
"""
from __future__ import annotations

import math

import rge
import common as C

# W0 central and (stat, sys_excited, sys_continuum) in GeV^2
W = {
    "pi_LL": (0.151, (0.014, 0.008, 0.026)),
    "pi_LR": (-0.159, (0.015, 0.020, 0.025)),
    "K_uds_LL": (0.1006, (0.0080, 0.0060, 0.0046)),     # <K+|(ud)_L s_L|p>
    "K_uds_LR": (-0.109, (0.010, 0.008, 0.014)),        # <K+|(ud)_L s_R|p>
    "K_usd_LL": (0.0284, (0.0030, 0.0017, 0.0012)),
    "K_usd_LR": (-0.0398, (0.0031, 0.0020, 0.0052)),
    "K_dsu_LL": (-0.0717, (0.0054, 0.0041, 0.0035)),
    "K_dsu_LR": (-0.0443, (0.0035, 0.0026, 0.0027)),
}


def w_value(key, mode="central", pi0=False):
    c, errs = W[key]
    v = abs(c) if mode == "central" else abs(c) + math.sqrt(sum(e * e for e in errs))
    return v / math.sqrt(2) if pi0 else v


def amp_bound(channel, years):
    """Largest |sum C W| (GeV^-2 GeV^2 = dimensionless-in-GeV^0 times GeV^2/GeV^2) allowed by a limit."""
    mm = C.M_PI0 if channel == "e_pi" else C.M_KP
    pref = C.M_P / (32 * math.pi) * (1 - mm ** 2 / C.M_P ** 2) ** 2
    gamma_max = C.HBAR_GEV_S / (years * C.YEAR_S)
    return math.sqrt(gamma_max / pref)


def lifetime(channel, amplitude):
    mm = C.M_PI0 if channel == "e_pi" else C.M_KP
    pref = C.M_P / (32 * math.pi) * (1 - mm ** 2 / C.M_P ** 2) ** 2
    return C.HBAR_GEV_S / (pref * amplitude ** 2) / C.YEAR_S


def alpha_s_2gev(alpha_s=C.ALPHA_S):
    """Two-loop QCD, nf = 5 from M_Z to m_b = 4.18, nf = 4 to 2 GeV (continuous matching)."""
    def beta(nf):
        b0 = 11 - 2 * nf / 3
        b1 = 102 - 38 * nf / 3
        return lambda t, y: [2 * y[0] ** 2 * (-rge.K1 * b0 - rge.K1 ** 2 * b1 * y[0])]
    g = 4 * math.pi * alpha_s
    g_mb = rge.run(beta(5), [g], math.log(C.MZ), math.log(4.18))[0]
    g_2 = rge.run(beta(4), [g_mb], math.log(4.18), math.log(2.0))[0]
    return g_mb / (4 * math.pi), g_2 / (4 * math.pi)


def a_long():
    a_mb, a_2 = alpha_s_2gev()
    return (a_mb / C.ALPHA_S) ** (6 / 23) * (a_2 / a_mb) ** (6 / 25)


def sm_alphas(ms):
    y = rge.sm_at(ms, "A", 2)
    return [y[i] / (4 * math.pi) for i in range(3)]


def a_short(ms, kind):
    """SM one-loop factor C(M_Z)/C(M_S); exponents -gamma0/(2b) with SM b = (41/10, -19/6, -7)."""
    aS = sm_alphas(ms)
    aZ = [1 / (0.6 * C.ALPHA_EM_INV_MZ * (1 - C.SIN2_MZ)), 1 / (C.ALPHA_EM_INV_MZ * C.SIN2_MZ), C.ALPHA_S]
    gam = {"qqql": (1 / 10, 9 / 2, 4.0), "duql": (23 / 10, 9 / 4, 4.0)}[kind]
    b = (41 / 10, -19 / 6, -7.0)
    out = 1.0
    for i in range(3):
        out *= (aZ[i] / aS[i]) ** (-gam[i] / (2 * b[i]))
    return out


def a_mssm_qqql(ms, mt_scale):
    """MSSM factor C5(M_S)/C5(M_T) for the superpotential QQQL: gamma0 = 2*sum C(i) = (2/5, 6, 8)."""
    o_lo = rge.offsets(ms)
    a_lo = [1 / a for a in o_lo["alpha_inverse_MS_DR"]]
    # run MSSM to mt_scale
    y = rge.sm_at(ms, "A", 2)
    dr = [o_lo["alpha_inverse_MS_DR"][i] for i in range(3)]
    y0 = [4 * math.pi / a for a in dr] + [2 * y[3]]
    yT = rge.run(rge.mssm_beta, y0, math.log(ms), math.log(mt_scale))
    a_hi = [yT[i] / (4 * math.pi) for i in range(3)]
    gam = (2 / 5, 6.0, 8.0)
    b = (33 / 5, 1.0, -3.0)
    out = 1.0
    for i in range(3):
        out *= (a_lo[i] / a_hi[i]) ** (-gam[i] / (2 * b[i]))
    return out, a_lo


def screen():
    AL = a_long()
    limits = {"e_pi": C.SUPERK_EPI, "nu_K": C.SUPERK_NUK, "nu_K_prelim": C.SUPERK_NUK_PRELIM}
    amp = {k: amp_bound("e_pi" if k == "e_pi" else "nu_K", v) for k, v in limits.items()}
    # isolated C6 targets (single coefficient, single lattice element)
    targets = {}
    for mode in ("central", "max"):
        targets[mode] = {
            "e_pi_LR": amp["e_pi"] / w_value("pi_LR", mode, pi0=True),
            "e_pi_LL": amp["e_pi"] / w_value("pi_LL", mode, pi0=True),
            "nu_K_LR_published": amp["nu_K"] / w_value("K_uds_LR", mode),
            "nu_K_LR_prelim": amp["nu_K_prelim"] / w_value("K_uds_LR", mode),
            "nu_K_LL_published": amp["nu_K"] / w_value("K_uds_LL", mode),
        }
    rows = []
    for ms in C.MS_POINTS:
        A_duql = a_short(ms, "duql") * AL
        A_qqql = a_short(ms, "qqql") * AL
        # RPV squark exchange: C6(2 GeV) = A_duql * lambda'lambda''/M_S^2
        lam = {k: targets["max"][k] * ms ** 2 / A_duql for k in ("e_pi_LR", "nu_K_LR_published", "nu_K_LR_prelim")}
        lam_c = {k: targets["central"][k] * ms ** 2 / A_duql for k in ("e_pi_LR", "nu_K_LR_published")}
        aS = sm_alphas(ms)
        g2sq = 4 * math.pi * aS[1]
        wino = g2sq / (32 * math.pi ** 2 * ms)           # degenerate wino dressing per contraction
        d5 = {}
        for mt_label, mt_scale in (("Mstr", C.m_str()), ("MPl_red", 2.4e18)):
            a5, _ = a_mssm_qqql(ms, mt_scale)
            c6_unit = a5 * A_qqql * wino / mt_scale           # |c5| = 1 at M_T
            tau = {}
            for mode in ("central", "max"):
                tau[mode] = {"e_pi": lifetime("e_pi", c6_unit * w_value("pi_LL", mode, pi0=True)),
                             "nu_K": lifetime("nu_K", c6_unit * w_value("K_uds_LL", mode))}
            c5max = {mode: {"e_pi": math.sqrt(tau[mode]["e_pi"] / C.SUPERK_EPI),
                            "nu_K_published": math.sqrt(tau[mode]["nu_K"] / C.SUPERK_NUK),
                            "nu_K_prelim": math.sqrt(tau[mode]["nu_K"] / C.SUPERK_NUK_PRELIM)}
                     for mode in tau}
            d5[mt_label] = {"A_mssm_C5": a5, "C6_per_unit_c5": c6_unit, "tau_unit_c5_years": tau,
                            "tau_c5_3_years_max": {k: v / 9 for k, v in tau["max"].items()},
                            "max_c5_times_Mstr_over_MT": c5max}
        rows.append({"MS_GeV": ms, "A_long": AL, "A_duql_total": A_duql, "A_qqql_total": A_qqql,
                     "lambda_prime_lambda_dprime_max_latticeMax": lam,
                     "lambda_prime_lambda_dprime_max_central": lam_c,
                     "wino_dressing_GeV_inv": wino, "g2sq_MS": g2sq, "D5": d5})
    # D6 X-boson bound (minimal SU(5)-type couplings, alpha_G at M_str, factor 1 + (1+|Vud|^2)^2)
    a_str = rge.offsets(1e11)["alpha_inverse_Mstr"]
    alpha_g = 1 / a_str[1]
    g2 = 4 * math.pi * alpha_g
    A_X = a_short(1e11, "duql") * AL           # conservative: SM running only below 1e11 GeV
    vud2 = 0.9737 ** 2
    w_pi = w_value("pi_LR", "central", pi0=True)
    coh = math.sqrt(1 + (1 + vud2) ** 2)
    # amplitude = g2/M^2 * A_X * w_pi * coh <= amp
    mx_min = math.sqrt(g2 * A_X * w_pi * coh / amp["e_pi"])
    ell_d6 = math.log(C.m_str() / mx_min)
    return {"amplitude_bounds": amp, "C6_targets": targets, "rows": rows,
            "D6_XY": {"alpha_G_inverse": 1 / alpha_g, "A_X": A_X, "MX_min_GeV": mx_min,
                      "ell_XY_max_from_D6": ell_d6,
                      "note": "single lightest XY state; KK towers only add to the coefficient"},
            "future": {"HyperK_epi_90": C.HYPERK_EPI_90, "HyperK_nuK_90": C.HYPERK_NUK_90,
                       "HyperK_epi_3sigma": C.HYPERK_EPI_3S, "HyperK_nuK_3sigma": C.HYPERK_NUK_3S,
                       "DUNE_nuK_90": C.DUNE_NUK_90}}


if __name__ == "__main__":
    import json
    print(json.dumps(C.rnd(screen(), 4), indent=1)[:6000])
