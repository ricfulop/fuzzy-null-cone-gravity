"""Audit X19E: Kerr horizon scales and the four frozen cost-to-frequency map slots.

Independent of 19E's reproduce.geometry. G = c = 1, lengths in remnant-mass units M.
Constants: GM_sun/c^2 = 1476.625 m (IAU 2015 nominal solar mass parameter divided by c^2)
and l_P = 1.616255e-35 m (CODATA 2018), the same physical inputs the freeze names.
"""

from math import log, pi, sqrt

MSUN_M = 1476.625
LPLANCK_M = 1.616255e-35
MAP_SLOTS = ("r_plus", "R_A", "1/kappa_H", "(R_A/l_P)/kappa_H")


def kerr_scales(a, mass_source):
    """Horizon data for spin a and source-frame mass (solar masses)."""
    root = sqrt(1 - a * a)
    rp, rm = 1 + root, 1 - root
    omega_h = a / (rp * rp + a * a)          # = a / (2 r_+)
    kappa = (rp - rm) / (2 * (rp * rp + a * a))  # surface gravity = (r_+ - r_-)/(4 r_+)
    t_h = kappa / (2 * pi)
    r_area = sqrt(rp * rp + a * a)           # areal radius sqrt(A/4pi) = sqrt(2 r_+)
    m_over_lp = mass_source * MSUN_M / LPLANCK_M
    ra_over_lp = r_area * m_over_lp
    s = pi * ra_over_lp ** 2                 # dimensionless area A/(4 l_P^2)
    g_over_cg = sqrt(32 * pi) / ra_over_lp   # kappa/R = sqrt(32 pi G)/R_A
    maps = {"r_plus": rp, "R_A": r_area, "1/kappa_H": 1 / kappa,
            "(R_A/l_P)/kappa_H": ra_over_lp / kappa}
    # equatorial proper distance l_P: r_w - r_+ = (r_+ - r_-)(l_P/M)^2/(4 r_+^2) (leading order)
    log_offset = log((rp - rm) / (4 * rp * rp)) - 2 * log(m_over_lp)
    return {"a": a, "r_plus": rp, "r_minus": rm, "Omega_H": omega_h, "kappa_H": kappa,
            "T_H": t_h, "R_A": r_area, "s": s, "g_over_cg": g_over_cg, "maps": maps,
            "wall_log_offset": log_offset}


def slot_parameters(scales, lam, m, omega_witness):
    """beta_cost = 1/(lambda T_H); signed band nu in (-lambda m Omega_H, 0);
    witness nu_w = lambda (omega_w - m Omega_H)."""
    beta = 1.0 / (lam * scales["T_H"])
    edge = lam * m * scales["Omega_H"]
    witness = lam * (omega_witness - m * scales["Omega_H"])
    return beta, edge, witness
