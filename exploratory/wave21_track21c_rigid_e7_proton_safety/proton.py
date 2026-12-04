"""Proton-decay rates (routes B2, B3, B4) with the frozen inputs R001-R012.

Dimension 6 (2003.03285 Eqs. 45, 50):
  Gamma(e+ pi0)  = g5^4 m_p/(32 pi M_X^4) (1 - m_pi^2/m_p^2)^2 A_L^2 W_pi^2 [A_S1^2 + (1+|V_ud|^2)^2 A_S2^2]
  Gamma(nubar K+) = g5^4 m_p/(32 pi M_X^4) (1 - m_K^2/m_p^2)^2 A_L^2 A_S1^2 [|V_us|^2 W1^2 + |V_ud|^2 W2^2]
Dimension 4 (X16B bound scaling): tau_4 = tau_SK (bound(m_sq) / (lambda' lambda''))^2.
"""
from __future__ import annotations

import math

import moduli as md
import running as rn

M_P, M_PI0, M_K = 0.938272, 0.134977, 0.493677
V_UD, V_US = 0.97373, 0.2243
HBAR = 6.582119569e-25
YEAR = 365.25 * 86400.0
SK_EPI, SK_NUK = 2.4e34, 5.9e33
HK_EPI_90, HK_EPI_3S = 7.8e34, 6.3e34
HK_NUK_90, HK_NUK_3S = 3.2e34, 2.0e34
DUNE_NUK_90 = 1.3e34
A_L, A_L_BAND = 1.247, 0.10


def _sig(*e):
    return 1e-3 * math.sqrt(sum(x * x for x in e))


# 2111.01608 Table VIII continuum W0 (GeV^2), errors in units of 1e-3 combined in quadrature
W_PIPLUS, S_PIPLUS = 0.159, _sig(15, 20, 25)
W_K_USD, S_K_USD = 0.0398, _sig(3.1, 2.0, 5.2)      # <K+|(us)_L d_R|p> = <K+|(us)_R d_L|p> (parity)
W_K_UDS, S_K_UDS = 0.109, _sig(10, 8, 14)           # <K+|(ud)_L s_R|p>
XCHECK_SET = {"W_pi0": 0.131, "W_K_usd": 0.049, "W_K_uds": 0.134}   # 1705.01338 via 2003.03285


def w_pi0(nsig=0.0):
    return (W_PIPLUS + nsig * S_PIPLUS) / math.sqrt(2)


def to_years(width_gev):
    return HBAR / width_gev / YEAR


def tau_epi(mx, alpha_inv, a_s1, a_s2, w_pi, a_l=A_L):
    g4 = (4 * math.pi / alpha_inv) ** 2
    width = (g4 * M_P / (32 * math.pi * mx ** 4) * (1 - M_PI0 ** 2 / M_P ** 2) ** 2 * a_l ** 2 * w_pi ** 2
             * (a_s1 ** 2 + (1 + V_UD ** 2) ** 2 * a_s2 ** 2))
    return to_years(width)


def tau_nuk(mx, alpha_inv, a_s1, w1, w2, a_l=A_L):
    g4 = (4 * math.pi / alpha_inv) ** 2
    width = (g4 * M_P / (32 * math.pi * mx ** 4) * (1 - M_K ** 2 / M_P ** 2) ** 2 * a_l ** 2 * a_s1 ** 2
             * (V_US ** 2 * w1 ** 2 + V_UD ** 2 * w2 ** 2))
    return to_years(width)


def hadronic_corners():
    """(label, W_pi0, W1(ud s), W2(us d), A_L) at the +-2 sigma / +-10 percent corners and centre."""
    out = [("central", w_pi0(), W_K_UDS, W_K_USD, A_L)]
    out.append(("fast", w_pi0(2), W_K_UDS + 2 * S_K_UDS, W_K_USD + 2 * S_K_USD, A_L * (1 + A_L_BAND)))
    out.append(("slow", w_pi0(-2), W_K_UDS - 2 * S_K_UDS, W_K_USD - 2 * S_K_USD, A_L * (1 - A_L_BAND)))
    return out


MSUSY_GRID = [10 ** (3 + 0.25 * k) for k in range(9)]       # 1 .. 100 TeV
KAPPA = (1.0 / 3.0, 1.0, 3.0)


def route_bu():
    rows = []
    for ms in MSUSY_GRID:
        for a_s in (rn.ALPHA_S - 2 * rn.ALPHA_S_SIGMA, rn.ALPHA_S, rn.ALPHA_S + 2 * rn.ALPHA_S_SIGMA):
            mg, ag, a3g, _ = rn.unification(ms, alpha_s=a_s)
            for kap in KAPPA:
                mx = kap * mg
                s1, s2 = rn.a_s_factors(ms, mx, alpha_s=a_s)
                for lab, wpi, w1, w2, al in hadronic_corners():
                    rows.append({"route": "BU", "msusy": ms, "alpha_s": a_s, "kappa": kap, "M_GUT": mg,
                                 "alpha_inv": ag, "M_X": mx, "A_S1": s1, "A_S2": s2, "hadronic": lab,
                                 "tau_epi": tau_epi(mx, ag, s1, s2, wpi, al),
                                 "tau_nuk": tau_nuk(mx, ag, s1, w1, w2, al)})
    return rows


def route_td(coset="P0", nrho=24):
    rows = []
    cache = {}
    for rho in md.rho_grid(nrho):
        for a_inv in md.ALPHA_INV_BAND:
            r = md.normalized(md.U_HAT[coset], rho, a_inv)
            for kap in KAPPA:
                mx = kap * r["M_KK"]
                for ms in (MSUSY_GRID[0], MSUSY_GRID[4], MSUSY_GRID[-1]):
                    key = (round(mx, -10), ms)
                    if key not in cache:
                        cache[key] = rn.a_s_factors(ms, mx)
                    s1, s2 = cache[key]
                    for lab, wpi, w1, w2, al in hadronic_corners():
                        rows.append({"route": "TD", "coset": coset, "rho": float(rho), "alpha_inv": a_inv,
                                     "kappa": kap, "vol": r["vol"], "M_s": r["M_s"], "M_KK": r["M_KK"],
                                     "M_X": mx, "msusy": ms, "A_S1": s1, "A_S2": s2, "hadronic": lab,
                                     "tau_epi": tau_epi(mx, a_inv, s1, s2, wpi, al),
                                     "tau_nuk": tau_nuk(mx, a_inv, s1, w1, w2, al)})
    return rows


def envelope(rows, key):
    v = [r[key] for r in rows]
    return min(v), max(v)


def central_rows(rows):
    return [r for r in rows if r["hadronic"] == "central" and r["kappa"] == 1.0]


def tau_dim4(lam_prod, m_sq_tev, channel="pi"):
    """Lifetime implied by |lambda' lambda''| using the X16B bound scaling (bound at SK)."""
    if lam_prod <= 0:
        return math.inf
    if channel == "pi":
        bound, tau_ref = 3.506e-25, SK_EPI
    else:
        bound, tau_ref = 2.43e-24, SK_NUK
    b = bound * (m_sq_tev / 2.0) ** 2
    return 10.0 ** log10_tau_dim4(lam_prod, m_sq_tev, channel) if 2 * math.log10(b / lam_prod) < 300 else math.inf


def log10_tau_dim4(lam_prod, m_sq_tev, channel="pi"):
    """log10 of tau_dim4 (safe for very small couplings)."""
    bound, tau_ref = (3.506e-25, SK_EPI) if channel == "pi" else (2.43e-24, SK_NUK)
    b = bound * (m_sq_tev / 2.0) ** 2
    return math.log10(tau_ref) + 2 * (math.log10(b) - math.log10(lam_prod))


def kill_reach(tau90, alpha_local):
    """Background-free Poisson: exclusion at 1-alpha needs ln(1/alpha) expected events vs ln(10) at 90%."""
    return tau90 * math.log(10.0) / math.log(1.0 / alpha_local)


if __name__ == "__main__":
    bu = route_bu()
    td = route_td("P0", nrho=9)
    print("BU epi", "%.3e %.3e" % envelope(bu, "tau_epi"), "nuk", "%.3e %.3e" % envelope(bu, "tau_nuk"))
    print("TD epi", "%.3e %.3e" % envelope(td, "tau_epi"), "nuk", "%.3e %.3e" % envelope(td, "tau_nuk"))
    c = [r for r in central_rows(bu) if abs(r["alpha_s"] - rn.ALPHA_S) < 1e-12]
    for r in c:
        print("BU central msusy %.0e M_X %.3e a^-1 %.2f tau_epi %.3e tau_nuk %.3e" % (r["msusy"], r["M_X"], r["alpha_inv"], r["tau_epi"], r["tau_nuk"]))
