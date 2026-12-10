"""Pillar H3: Unified Cross-Pillar Scale Ledger (W=292 & W=411 -> Lambda_sp -> ell_UV -> A_min -> N_cells -> S_BH, t_Page, sqrt(s_BH)).

Self-contained pure stdlib + NumPy + SciPy engine (Spark-safe, zero mpmath) anchored
directly to pinned W49-CINF results/e1.json and W49-CINF's C^infty Friedrichs-bump
spectral density on [1.0, 2.5].
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]

MP_GEV = 2435360000000000000.0
M_SMG_GEV = 3290000000000000.0
HBAR_C_GEV_M = 1.973269804e-16
HBAR_GEV_S = 6.582119569e-25
G_N_IN_MP = 1.0 / (8.0 * math.pi)
L_P_IN_MP = math.sqrt(G_N_IN_MP)
LN2 = math.log(2.0)

# C^infty Friedrichs bump on [1.0, 2.5] (exact W49-CINF kernel)
A_LO, B_HI = 1.0, 2.5
MID, HALF = 1.75, 0.75
_GX96, _GW96 = leggauss(96)
_U96 = MID + HALF * _GX96
_XI96 = (_U96 - MID) / HALF
_RAW96 = np.exp(-1.0 / (1.0 - _XI96 * _XI96))
_Z96 = float((HALF * _GW96) @ _RAW96)
_WR96 = (HALF * _GW96) * (_RAW96 / _Z96)


def _im_delta_acv_cinf(b_mp_inv: float, sqrt_s_mp: float, m_uv_mp: float) -> float:
    """Exact C^infty Friedrichs-bump smeared ACV Gaussian inelastic absorption Im delta_0(b, s)."""
    s = sqrt_s_mp * sqrt_s_mp
    m2 = m_uv_mp * m_uv_mp
    alpha = s / m2
    if alpha <= 1.0:
        return 0.0
    # At each u in [1.0, 2.5], effective tension alpha'_u = 1 / (u * m2)
    # a_R(u) = (2 / (u * m2)) * ln(s / (u * m2)), a_I(u) = pi / (u * m2)
    x = alpha / _U96
    valid = x > 1.0
    if not np.any(valid):
        return 0.0
    uv = _U96[valid]
    wv = _WR96[valid]
    xv = x[valid]
    a_r = (2.0 / (uv * m2)) * np.log(xv)
    a_i = math.pi / (uv * m2)
    z0 = (b_mp_inv * b_mp_inv) / (4.0 * a_r)
    terms = np.where(z0 > 700.0, 0.0, (a_i / (2.0 * a_r)) * np.exp(-np.minimum(z0, 700.0)))
    return G_N_IN_MP * s * float(np.dot(wv, terms))


def _bisect_sqrt_s_bh(m_uv_mp: float) -> tuple[float, float]:
    """Solve Im delta_ACV^{C^infty}(R_s(s), s) = 1 for the trans-Planckian BH dominance onset sqrt(s_BH)."""
    def f(sqs: float) -> float:
        r_s = 2.0 * G_N_IN_MP * sqs  # = sqs / (4 pi) in M_P^-1
        return _im_delta_acv_cinf(r_s, sqs, m_uv_mp) - 1.0

    # At small sqrt_s (~ sqrt(s_{Rs = ell_UV})), R_s << b_abs so f > 0; at huge sqrt_s, R_s >> b_abs so f < 0!
    sqs_uv = 4.0 * math.pi / m_uv_mp
    lo = sqs_uv
    while f(lo) <= 0.0:
        lo *= 0.5
        if lo < 1.0:
            raise RuntimeError("Failed to bracket lower side of sqrt(s_BH)")
    hi = sqs_uv * 2.0
    while f(hi) >= 0.0:
        hi *= 2.0
        if hi > 1e12:
            raise RuntimeError("Failed to bracket upper side of sqrt(s_BH)")
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if abs(hi - lo) <= 1e-14 * mid:
            return mid, abs(f(mid))
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    mid = 0.5 * (lo + hi)
    return mid, abs(f(mid))


def _compute_single_ledger(w: int, label: str, ns: int, nf: int, nv: int, lam_gev: float) -> dict[str, Any]:
    lam_mp = lam_gev / MP_GEV
    ell_uv_mp = 1.0 / lam_mp
    ell_uv_lp = ell_uv_mp / L_P_IN_MP
    ell_uv_m = HBAR_C_GEV_M / lam_gev

    a_cell = 8.0 * math.pi / (lam_mp * lam_mp)
    a_min = 4.0 * math.pi * a_cell
    s_bh = 0.25 * a_min

    # Even-integer Principal3D cell count at A_min and continuum ratio A_min / a_cell = 4 pi
    jm = math.isqrt(max(1, int(math.floor(a_min / a_cell))))
    n_cells = 2 * (((jm + 1) ** 2) // 2)
    k_min = int(math.floor(a_min / 4.0))
    p_min = k_min + 2

    # Minimal BH mass where R_s(M) = ell_UV => M = ell_UV / (2 G_N) = 4 pi M_P^2 / Lambda_sp
    m_bh_min_mp = 4.0 * math.pi / lam_mp
    m_bh_min_gev = m_bh_min_mp * MP_GEV

    # Effective radiation dof g_* (Page 1976 / Stefan-Boltzmann geometric-optics benchmark):
    # g_* = Ns + (7/8)*2*Nf + 2*Nv + 2 (graviton)
    g_star = float(ns) + 1.75 * float(nf) + 2.0 * float(nv) + 2.0
    alpha_sb = 9.0 * g_star / (40960.0 * math.pi)
    # Page 1976 greybody-weighted flux coefficient per species (spin 0, 1/2, 1, 2):
    alpha_page76 = ns * 2.02e-4 + nf * 1.13e-4 + nv * 4.60e-5 + 5.2e-6

    # Evaporation time in Planck times t_P = sqrt(G_N):
    # t_evap / t_P = (1 / (3 * alpha_evap)) * (A_min / (16 pi))^{3/2}
    t_evap_lp = ((a_min / (16.0 * math.pi)) ** 1.5) / (3.0 * alpha_page76)
    t_evap_sb_lp = ((a_min / (16.0 * math.pi)) ** 1.5) / (3.0 * alpha_sb)
    # Exact unitary half-entropy Page time (S_BH(t_Page) = S_BH(0)/2 => M = M_0 / sqrt(2)):
    frac_half = 1.0 - (2.0 ** (-1.5))
    t_page_half_lp = t_evap_lp * frac_half
    # Page (1993) irreversible thermal-emission Page time (beta_rad = dS_rad / |dS_BH| = 1.35 matching H1):
    beta_rad = 1.35
    frac_thermal = 1.0 - ((beta_rad / (1.0 + beta_rad)) ** 1.5)
    t_page_thermal_lp = t_evap_lp * frac_thermal

    # Convert Planck times to seconds: t_P = l_P / c = (1 / sqrt(8 pi) M_P) * hbar
    t_p_sec = (L_P_IN_MP / MP_GEV) * HBAR_GEV_S

    # Trans-Planckian scales:
    # 1. R_s(s) = ell_UV occurs at sqrt(s) = 4 pi M_P^2 / Lambda_sp = M_BH_min
    sqs_uv_mp = 4.0 * math.pi / lam_mp
    # 2. Exact C^infty ACV black-hole dominance onset sqrt(s_BH) where Im delta_ACV^{C^infty}(R_s, s) = 1
    sqs_bh_mp, bis_res = _bisect_sqrt_s_bh(lam_mp)
    a_pl_at_bh_onset = 2.0 * sqs_bh_mp * sqs_bh_mp

    return {
        "W": int(w),
        "label": label,
        "Ns": int(ns),
        "Nf": int(nf),
        "Nv": int(nv),
        "g_star_eff": g_star,
        "lambda_sp_GeV": lam_gev,
        "lambda_sp_over_M_P": lam_mp,
        "ell_UV_M_P_inv": ell_uv_mp,
        "ell_UV_planck": ell_uv_lp,
        "ell_UV_meters": ell_uv_m,
        "a_cell_planck": a_cell,
        "headroom_vs_200ln2": a_cell / (200.0 * LN2),
        "headroom_vs_sector_bound": a_cell / (4.0 * (nf + 2) * LN2),
        "A_min_planck": a_min,
        "k_min_p3d": k_min,
        "p_min_p3d": p_min,
        "N_cells_continuum_4pi": a_min / a_cell,
        "N_cells_at_A_min": int(n_cells),
        "S_BH_at_A_min": s_bh,
        "M_BH_min_M_P": m_bh_min_mp,
        "M_BH_min_GeV": m_bh_min_gev,
        "alpha_evap_page76": alpha_page76,
        "alpha_evap_sb": alpha_sb,
        "t_evap_planck": t_evap_lp,
        "t_evap_sb_planck": t_evap_sb_lp,
        "t_evap_seconds": t_evap_lp * t_p_sec,
        "t_Page_half_entropy_planck": t_page_half_lp,
        "t_Page_half_entropy_seconds": t_page_half_lp * t_p_sec,
        "t_Page_thermal_planck": t_page_thermal_lp,
        "t_Page_thermal_seconds": t_page_thermal_lp * t_p_sec,
        "page_half_entropy_fraction": frac_half,
        "page_thermal_fraction": frac_thermal,
        "sqrt_s_Rs_eq_ell_UV_M_P": sqs_uv_mp,
        "sqrt_s_BH_onset_M_P": sqs_bh_mp,
        "A_Pl_at_BH_onset": a_pl_at_bh_onset,
        "onset_bisection_residual": bis_res,
    }


def run(progress=None) -> dict[str, Any]:
    """Build and certify the unified cross-pillar scale ledger for W=292, W=411, and M_SMG."""
    e1 = json.loads((REPO / "exploratory" / "wave49_cinf_eikonal_3pm_bridge" / "results" / "e1.json").read_text(encoding="utf-8"))
    lam_292 = float(e1["species"]["horizons"]["100.5"]["root_gev_250"])
    lam_411 = lam_292 * math.sqrt(292.0 / 411.0)

    l292 = _compute_single_ledger(292, "SM48", 4, 48, 12, lam_292)
    l411 = _compute_single_ledger(411, "C1a-N1", 15, 84, 12, lam_411)
    l_smg = _compute_single_ledger(411, "M_SMG_reference", 15, 84, 12, M_SMG_GEV)

    if progress:
        progress("h3_ledger", 1, of=1, unit="ledger")

    return {
        "scope_guard": {
            "paper1_paper2_regulators_equated": False,
            "regulators_identified_with_k": False,
            "full_4d_qg_consistency_claimed": False,
        },
        "anchor_source": "exploratory/wave49_cinf_eikonal_3pm_bridge/results/e1.json",
        "cinf_Z_inf_check": _Z96,
        "ledgers": {
            "W_292": l292,
            "W_411": l411,
        },
        "reference_rungs": {
            "M_SMG": l_smg,
        },
        "cross_ratios": {
            "lambda_411_over_292": l411["lambda_sp_GeV"] / l292["lambda_sp_GeV"],
            "expected_sqrt_292_over_411": math.sqrt(292.0 / 411.0),
            "A_min_411_over_292": l411["A_min_planck"] / l292["A_min_planck"],
            "expected_411_over_292": 411.0 / 292.0,
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
