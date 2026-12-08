"""Pillar 1: 120-Digit Exact Published Vacuum Re-Audit (MMNS24, CMMNS26, DKMMR21, DKMM19).

Independently verifies in 120-digit mpmath:
  1. AdS -> dS uplift matching, warped throat hierarchy exp(-8*pi*K'/(3*g_s*M*n_cf)),
     predicted conifold vev |z_cf| = (1/(2*pi)) exp(-2*pi*K'/(g_s*M*n_cf)), and
     MMNS24 Eq. (3.38) / CMMNS26 Eq. (5.1) analytical |W_0| lower bound.
  2. Singular-Bulk ratios V_E^(2/3)/Q_throat and V_E^(2/3)/Q_O = 1/g_N1^X (checked against
     published MMNS24 Table 7 and CMMNS26 Table 7 to full published precision), plus
     GHJ20 Eq. (4.2) divisor-to-bulk warping parameter g_s M^2 * (tau_Sigma / V_E^(2/3))
     and dual Coxeter c_D in {1, 6} scaling.
  3. BDGL conifold destabilization bound g_s M^2 >= 46.1 (1809.06861 Eq. 3.3: sqrt(g_s)*M > 6.8),
     KS supergravity curvature control g_s M >= 1, KPV metastability M > 12, Frey-Polchinski
     flux parity & compensator bundle status, remaining D3 tadpole Q_rem, and alpha'/instanton
     control (Vol_s(C_min) >= 1 and string-frame smallest ED3 divisor volume tau_s_min).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import mpmath as mp

import published_vacua_catalog as CAT
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "p1_vacuum_reaudit.json"


def _mp(val: str | int | float) -> mp.mpf:
    s = str(val).strip()
    if "/" in s and "e" not in s.lower():
        num, den = s.split("/", 1)
        return mp.mpf(num.strip()) / mp.mpf(den.strip())
    return mp.mpf(s)


def _audit_ds_vacuum(rec: dict[str, Any], thr: dict[str, Any]) -> dict[str, Any]:
    mp.mp.dps = int(thr["mpmath_dps"])

    M = mp.mpf(rec["M"])
    K_prime = _mp(rec["K_prime"])
    n_cf = mp.mpf(rec["n_cf"])
    gs_ads = _mp(rec["gs_AdS"])
    gs_ds = _mp(rec["gs_dS"])
    W0_ds = _mp(rec["W0_dS"])
    z_cf_ads = _mp(rec["z_cf_AdS"])
    z_cf_ds = _mp(rec["z_cf_dS"])
    VE_ads = _mp(rec["V_E_AdS"])
    VE_ds = _mp(rec["V_E_dS"])
    V0 = _mp(rec["V0_Mpl4"])
    Q_O = mp.mpf(rec["Q_O_cov"])
    Q_flux = mp.mpf(rec["Q_flux_cov"])
    Q_bundle = mp.mpf(rec["Q_bundle_cov"])
    p_anti = mp.mpf(rec["p_antiD3"])
    N_D3 = mp.mpf(rec["N_D3_mobile"])

    # Exact Gauss's law check (covering space: Q_flux + Q_bundle + 2*N_D3 - 2*p_antiD3 = Q_O)
    gauss_lhs = Q_flux + Q_bundle + 2 * N_D3 - 2 * p_anti
    gauss_residual = int(mp.nint(gauss_lhs - Q_O))
    Q_rem_cov = int(mp.nint(Q_O + 2 * p_anti - Q_flux - Q_bundle))

    # Throat D3 charge in covering space: Q_throat = M * K' (per MMNS24 Eqs. 3.10-3.11)
    # Single-throat quotient charge: N_throat_single = M * K' / n_cf
    Q_throat_cov = M * K_prime
    N_throat_single = Q_throat_cov / n_cf
    throat_fraction_of_flux = Q_throat_cov / Q_flux

    # Exact KS throat hierarchy & predicted |z_cf| from MMNS24 Eq. (3.11)
    # <|z_cf|> = (1/(2*pi)) * exp(-2*pi*Q_throat / (g_s * M^2 * n_cf)) = (1/(2*pi)) * exp(-2*pi*K'/(g_s*M*n_cf))
    exp_arg_ads = (2 * mp.pi * K_prime) / (gs_ads * M * n_cf)
    z_cf_pred_ads = mp.exp(-exp_arg_ads) / (2 * mp.pi)
    exp_arg_ds = (2 * mp.pi * K_prime) / (gs_ds * M * n_cf)
    z_cf_pred_ds = mp.exp(-exp_arg_ds) / (2 * mp.pi)

    # Warped throat redshift factor e^(4 A_0) = a_0^4 ~ (2*pi*|z_cf|)^(4/3) = exp(-8*pi*K'/(3*g_s*M*n_cf))
    warp_a0_4_from_zcf_ds = mp.power(2 * mp.pi * z_cf_ds, mp.mpf(4) / mp.mpf(3))
    warp_a0_4_from_flux_ds = mp.exp(-(8 * mp.pi * K_prime) / (3 * gs_ds * M * n_cf))
    # Also compute single-throat (n_cf=1) naive formula exp(-8*pi*K'/(3*g_s*M)) for comparison
    warp_a0_4_single_throat_form = mp.exp(-(8 * mp.pi * K_prime) / (3 * gs_ds * M))

    # Coupling & stability control parameters
    gsM_ds = gs_ds * M
    gsM2_ds = gs_ds * M * M
    sqrt_gs_M_ds = mp.sqrt(gs_ds) * M
    bdgl_floor = _mp(thr["bdgl_min_gs_M2"])
    bdgl_strict_6p8_sq = mp.mpf("6.8") ** 2  # 46.24 from BDGL Eq. (3.3)
    kpv_min_M = mp.mpf(thr["kpv_min_flux_M"])

    passes_kpv = bool(M > kpv_min_M)
    passes_ks_sugra = bool(gsM_ds >= _mp(thr["ks_throat_min_gs_M"]))
    passes_bdgl_46p1 = bool(gsM2_ds >= bdgl_floor)
    passes_bdgl_6p8sq = bool(gsM2_ds >= bdgl_strict_6p8_sq)
    passes_weak_gs = bool(gs_ds <= _mp(thr["max_weak_coupling_gs"]))

    # Singular-Bulk ratios (covering space & single-throat)
    VE_23_ds = mp.power(VE_ds, mp.mpf(2) / mp.mpf(3))
    V23_over_QO = VE_23_ds / Q_O
    V23_over_Qthroat_cov = VE_23_ds / Q_throat_cov
    V23_over_Nthroat_single = VE_23_ds / N_throat_single
    g_X_N1_calc = Q_O / VE_23_ds
    g_X_N1_pub = _mp(rec["g_X_N1_pub"])
    g_X_N1_abs_diff = abs(g_X_N1_calc - g_X_N1_pub)

    # Divisor volumes directly from published instanton actions S(D) = 2*pi*tau_D / c_D
    S_min_ED3 = _mp(rec["S_min_ED3"])
    S_min_gaug = _mp(rec["S_min_gaugino"])
    S_retain = _mp(rec["S_retain"])
    tau_E_min_ED3 = S_min_ED3 / (2 * mp.pi)
    tau_s_min_ED3 = gs_ds * tau_E_min_ED3
    tau_E_min_SO8 = (6 * S_min_gaug) / (2 * mp.pi)
    tau_s_min_SO8 = gs_ds * tau_E_min_SO8
    tau_E_retain_c1 = S_retain / (2 * mp.pi)
    tau_E_retain_c6 = (6 * S_retain) / (2 * mp.pi)

    # GHJ20 Eq. (4.2) Singular-Bulk condition: g_s M^2 * (tau_Sigma / V_E^(2/3)) <= 1
    ghj20_ratio_c1 = gsM2_ds * (tau_E_retain_c1 / VE_23_ds)
    ghj20_ratio_c6_unreduced = gsM2_ds * (tau_E_retain_c6 / VE_23_ds)
    ghj20_ratio_c6_div_c = (gsM2_ds / 6) * (tau_E_retain_c6 / VE_23_ds)

    # MMNS24 Eq. (3.38) / CMMNS26 Eq. (5.1) analytical |W_0| lower bound with zeta = 114.037
    zeta_uplift = mp.mpf("114.037")
    W0_bound_QO = (
        (1 / (gs_ds * gs_ds * M))
        * mp.sqrt((zeta_uplift * Q_O) / mp.power(2 * mp.pi, mp.mpf(4) / mp.mpf(3)))
        * mp.exp(-(2 * mp.pi * Q_O) / (3 * gsM2_ds))
    )
    W0_bound_Qthroat = (
        (1 / (gs_ds * gs_ds * M))
        * mp.sqrt((zeta_uplift * Q_throat_cov) / mp.power(2 * mp.pi, mp.mpf(4) / mp.mpf(3)))
        * mp.exp(-(2 * mp.pi * Q_throat_cov) / (3 * gsM2_ds))
    )

    # Potent curve & alpha'/instanton control
    Vol_s_Cmin = _mp(rec["Vol_s_Cmin"])
    passes_potent_curve_ge1 = bool(Vol_s_Cmin >= _mp(thr["min_potent_curve_vol_string_frame"]))
    passes_string_frame_ed3_ge1 = bool(tau_s_min_ED3 >= 1)
    passes_frey_polchinski = bool((not rec["odd_flux_present"]) or rec["compensator_bundle_present"])

    # Exact Hubble scale H_dS = sqrt(V_0 / 3) in Planck units
    H_dS_Mpl = mp.sqrt(V0 / 3)

    # Overall Pillar-1 pass requires ALL control conditions simultaneously
    clears_overall_singular_bulk = bool(V23_over_QO > 1 and V23_over_Qthroat_cov > 1 and ghj20_ratio_c6_unreduced < 1)
    clears_all_pillar1_controls = bool(
        gauss_residual == 0
        and passes_kpv
        and passes_ks_sugra
        and passes_bdgl_46p1
        and clears_overall_singular_bulk
        and passes_weak_gs
        and passes_potent_curve_ge1
        and passes_frey_polchinski
    )

    return {
        "vacuum_id": rec["vacuum_id"],
        "paper": rec["paper"],
        "arxiv": rec["arxiv"],
        "section_ref": rec["section_ref"],
        "h11": rec["h11"],
        "h21": rec["h21"],
        "Q_O_cov": int(rec["Q_O_cov"]),
        "Q_flux_cov": int(rec["Q_flux_cov"]),
        "Q_bundle_cov": int(rec["Q_bundle_cov"]),
        "p_antiD3": int(rec["p_antiD3"]),
        "gauss_residual": gauss_residual,
        "Q_rem_cov": Q_rem_cov,
        "M": int(rec["M"]),
        "K_prime_float": round(float(K_prime), 6),
        "Q_throat_cov": round(float(Q_throat_cov), 6),
        "N_throat_single": round(float(N_throat_single), 6),
        "throat_fraction_of_flux": round(float(throat_fraction_of_flux), 6),
        "gs_dS": float(gs_ds),
        "W0_dS": float(W0_ds),
        "gsM_dS": round(float(gsM_ds), 6),
        "gsM2_dS": round(float(gsM2_ds), 6),
        "gsM2_from_pub_gsM": round(float(_mp(rec["gsM_dS_pub"]) * M), 6),
        "sqrt_gs_M_dS": round(float(sqrt_gs_M_ds), 6),
        "bdgl_shortfall_ratio_vs_46p1": round(float(gsM2_ds / bdgl_floor), 6),
        "V_E_dS": float(VE_ds),
        "V0_Mpl4": float(V0),
        "log10_V0_Mpl4": round(float(mp.log10(V0)), 4),
        "H_dS_Mpl": float(H_dS_Mpl),
        "z_cf_AdS_pub": float(z_cf_ads),
        "z_cf_AdS_pred_eq311": float(z_cf_pred_ads),
        "z_cf_dS_pub": float(z_cf_ds),
        "z_cf_dS_pred_eq311": float(z_cf_pred_ds),
        "log10_warp_a0_4_from_zcf_dS": round(float(mp.log10(warp_a0_4_from_zcf_ds)), 4),
        "log10_warp_a0_4_from_flux_dS": round(float(mp.log10(warp_a0_4_from_flux_ds)), 4),
        "log10_warp_a0_4_single_throat_form": round(float(mp.log10(warp_a0_4_single_throat_form)), 4),
        "log10_W0_bound_QO_eq338": round(float(mp.log10(W0_bound_QO)), 4),
        "log10_W0_bound_Qthroat_eq338": round(float(mp.log10(W0_bound_Qthroat)), 4),
        "V23_over_QO": round(float(V23_over_QO), 6),
        "V23_over_Qthroat_cov": round(float(V23_over_Qthroat_cov), 6),
        "V23_over_Nthroat_single": round(float(V23_over_Nthroat_single), 6),
        "g_X_N1_calc": round(float(g_X_N1_calc), 6),
        "g_X_N1_pub": float(g_X_N1_pub),
        "g_X_N1_abs_diff": round(float(g_X_N1_abs_diff), 6),
        "max_g_i_N1_pub": float(_mp(rec["max_g_i_N1_pub"])),
        "tau_E_min_ED3": round(float(tau_E_min_ED3), 6),
        "tau_s_min_ED3": round(float(tau_s_min_ED3), 6),
        "tau_E_min_SO8": round(float(tau_E_min_SO8), 6),
        "tau_s_min_SO8": round(float(tau_s_min_SO8), 6),
        "tau_E_retain_c1": round(float(tau_E_retain_c1), 6),
        "tau_E_retain_c6": round(float(tau_E_retain_c6), 6),
        "ghj20_ratio_c1": round(float(ghj20_ratio_c1), 6),
        "ghj20_ratio_c6_unreduced": round(float(ghj20_ratio_c6_unreduced), 6),
        "ghj20_ratio_c6_div_c": round(float(ghj20_ratio_c6_div_c), 6),
        "Vol_s_Cmin": float(Vol_s_Cmin),
        "passes_kpv_M_gt_12": passes_kpv,
        "passes_ks_sugra_gsM_ge_1": passes_ks_sugra,
        "passes_bdgl_gsM2_ge_46p1": passes_bdgl_46p1,
        "passes_bdgl_gsM2_ge_6p8sq": passes_bdgl_6p8sq,
        "clears_overall_singular_bulk": clears_overall_singular_bulk,
        "passes_weak_gs_le_0p3": passes_weak_gs,
        "passes_potent_curve_Vols_ge_1": passes_potent_curve_ge1,
        "passes_string_frame_ed3_ge_1": passes_string_frame_ed3_ge1,
        "passes_frey_polchinski_quantization": passes_frey_polchinski,
        "clears_all_pillar1_controls": clears_all_pillar1_controls,
    }


def _audit_ads_vacuum(rec: dict[str, Any], thr: dict[str, Any]) -> dict[str, Any]:
    mp.mp.dps = int(thr["mpmath_dps"])
    gs = _mp(rec["gs"])
    W0 = _mp(rec["W0"])
    VE = _mp(rec["V_E"])
    Vs = _mp(rec["V_s"])
    V0 = _mp(rec["V0_Mpl4"])
    Q_O_cov = mp.mpf(rec["Q_O_cov"])
    Q_O_quot = mp.mpf(rec["Q_O_quot"])
    Q_flux_quot = _mp(rec["Q_flux_quot"])
    N_D3_quot = _mp(rec["N_D3_mobile_quot"])

    VE_from_Vs = Vs / mp.power(gs, mp.mpf(3) / mp.mpf(2))
    VE_23 = mp.power(VE, mp.mpf(2) / mp.mpf(3))
    V23_over_QO_cov = VE_23 / Q_O_cov
    g_X_N1_cov = Q_O_cov / VE_23
    # Minimum |W_0| reachable if the entire tadpole Q_O_cov were put into a BDGL-safe throat (g_s M^2 = 46.1, M = 14)
    bdgl = _mp(thr["bdgl_min_gs_M2"])
    gs_bdgl_M14 = bdgl / (14 * 14)
    zeta_uplift = mp.mpf("114.037")
    W0_min_bdgl_M14 = (
        (1 / (gs_bdgl_M14 * gs_bdgl_M14 * 14))
        * mp.sqrt((zeta_uplift * Q_O_cov) / mp.power(2 * mp.pi, mp.mpf(4) / mp.mpf(3)))
        * mp.exp(-(2 * mp.pi * Q_O_cov) / (3 * bdgl))
    )
    can_uplift_bdgl_at_published_W0 = bool(W0 >= W0_min_bdgl_M14)

    return {
        "vacuum_id": rec["vacuum_id"],
        "paper": rec["paper"],
        "arxiv": rec["arxiv"],
        "section_ref": rec["section_ref"],
        "h11": rec["h11"],
        "h21": rec["h21"],
        "Q_O_cov": int(rec["Q_O_cov"]),
        "Q_O_quot": int(rec["Q_O_quot"]),
        "Q_flux_quot": float(Q_flux_quot),
        "N_D3_mobile_quot": float(N_D3_quot),
        "gs": round(float(gs), 6),
        "log10_W0": round(float(mp.log10(W0)), 4),
        "V_s": float(Vs),
        "V_E_pub": float(VE),
        "V_E_from_Vs_gs": round(float(VE_from_Vs), 2),
        "log10_abs_V0_Mpl4": round(float(mp.log10(abs(V0))), 4),
        "V23_over_QO_cov": round(float(V23_over_QO_cov), 6),
        "g_X_N1_cov": round(float(g_X_N1_cov), 6),
        "g_X_N1_pub": float(_mp(rec["g_X_N1_pub"])) if rec["g_X_N1_pub"] is not None else None,
        "log10_W0_min_bdgl_M14_eq338": round(float(mp.log10(W0_min_bdgl_M14)), 4),
        "can_uplift_bdgl_at_published_W0": can_uplift_bdgl_at_published_W0,
    }


def run_pillar1() -> dict[str, Any]:
    gate = V.load_gate()
    thr = gate["frozen_physics_thresholds"]
    mp.mp.dps = int(thr["mpmath_dps"])

    mmns_audits = [_audit_ds_vacuum(r, thr) for r in CAT.MMNS24_DS_VACUA]
    cmmns_audits = [_audit_ds_vacuum(r, thr) for r in CAT.CMMNS26_DS_VACUA]
    dkmmr_audits = [_audit_ads_vacuum(r, thr) for r in CAT.DKMMR21_ADS_VACUA]

    # Also audit CMMNS26 Table 6 high-gsM families (all from M=13 virtual parent)
    tab6_audits = []
    bdgl_floor = _mp(thr["bdgl_min_gs_M2"])
    for row in CAT.CMMNS26_TABLE6_HIGH_GSM:
        M = mp.mpf(row["M"])
        gsM = _mp(row["gsM"])
        gs = gsM / M
        gsM2 = gsM * M
        VE = _mp(row["V_E"])
        V23_over_QO = mp.power(VE, mp.mpf(2) / mp.mpf(3)) / 360
        tab6_audits.append({
            "family": row["family"],
            "word": row["word"],
            "M": int(row["M"]),
            "gs": round(float(gs), 6),
            "gsM": float(gsM),
            "gsM2": round(float(gsM2), 6),
            "passes_bdgl_46p1": bool(gsM2 >= bdgl_floor),
            "V23_over_QO": round(float(V23_over_QO), 6),
        })

    # Audit MMNS24 Appendix C Tables 8-9 for BDGL & KPV
    appc_audits = []
    for row in CAT.MMNS24_APPENDIX_C_VACUA:
        M = mp.mpf(row["M"])
        gs = _mp(row["gs"])
        gsM = gs * M
        gsM2 = gs * M * M
        appc_audits.append({
            "vacuum_id": row["vacuum_id"],
            "h11": row["h11"],
            "h21": row["h21"],
            "M": int(row["M"]),
            "gs": float(gs),
            "gsM": round(float(gsM), 6),
            "gsM2": round(float(gsM2), 6),
            "log10_W0": round(float(mp.log10(_mp(row["W0"]))), 4),
            "passes_kpv_M_gt_12": bool(M > 12),
            "passes_bdgl_46p1": bool(gsM2 >= bdgl_floor),
            "even_flux": bool(row["even_flux"]),
        })

    # CMMNS26 1,159,086-vacuum ensemble Singular-Bulk bounds
    ens = CAT.CMMNS26_LANDSCAPE_SUMMARY
    ens_VE_min = _mp(ens["V_E_min"])
    ens_VE_max = _mp(ens["V_E_max"])
    ens_V23_QO_min = mp.power(ens_VE_min, mp.mpf(2) / mp.mpf(3)) / mp.mpf(ens["Q_O_cov"])
    ens_V23_QO_max = mp.power(ens_VE_max, mp.mpf(2) / mp.mpf(3)) / mp.mpf(ens["Q_O_cov"])

    all_flagship_ds = mmns_audits + cmmns_audits
    n_ds_total = len(all_flagship_ds)
    n_ds_clear_sb = sum(1 for x in all_flagship_ds if x["clears_overall_singular_bulk"])
    n_ds_pass_bdgl = sum(1 for x in all_flagship_ds if x["passes_bdgl_gsM2_ge_46p1"])
    n_ds_pass_all = sum(1 for x in all_flagship_ds if x["clears_all_pillar1_controls"])
    n_mmns_pass_gsM = sum(1 for x in mmns_audits if x["passes_ks_sugra_gsM_ge_1"])
    n_mmns_pass_cmin = sum(1 for x in mmns_audits if x["passes_potent_curve_Vols_ge_1"])
    n_cmmns_pass_cmin = sum(1 for x in cmmns_audits if x["passes_potent_curve_Vols_ge_1"])
    max_gsM2_flagship = max(x["gsM2_dS"] for x in all_flagship_ds)
    max_g_X_diff = max(x["g_X_N1_abs_diff"] for x in all_flagship_ds)

    # Determine Pillar 1 grade dynamically
    if n_ds_pass_all >= 1:
        grade = "PASS_CONTROLLED_DS_WITH_BDGL_AND_SB"
    elif n_ds_clear_sb == n_ds_total and n_ds_pass_bdgl == 0:
        grade = "PARTIAL_BULK_CLEAR_BDGL_AND_CONTROL_OBSTRUCTED"
    else:
        grade = "OBSTRUCTED_SINGULAR_BULK_AND_BDGL"

    payload = {
        "task_id": "P1_vacuum_reaudit",
        "grade": grade,
        "mpmath_dps": int(thr["mpmath_dps"]),
        "fabricated_proxy_spectrum_used": False,
        "headline_summary": {
            "flagship_ds_audited": n_ds_total,
            "flagship_ds_clearing_overall_singular_bulk": n_ds_clear_sb,
            "flagship_ds_passing_bdgl_46p1": n_ds_pass_bdgl,
            "flagship_ds_passing_all_p1_controls": n_ds_pass_all,
            "max_flagship_gsM2": max_gsM2_flagship,
            "bdgl_floor": float(bdgl_floor),
            "mmns24_passing_gsM_ge_1": n_mmns_pass_gsM,
            "mmns24_passing_Vols_Cmin_ge_1": n_mmns_pass_cmin,
            "mmns24_passing_frey_polchinski": sum(1 for x in mmns_audits if x["passes_frey_polchinski_quantization"]),
            "cmmns26_passing_Vols_Cmin_ge_1": n_cmmns_pass_cmin,
            "cmmns26_passing_frey_polchinski_via_compensator": sum(1 for x in cmmns_audits if x["passes_frey_polchinski_quantization"]),
            "all_flagship_ds_Q_rem_cov_zero": all(x["Q_rem_cov"] == 0 for x in all_flagship_ds),
            "max_abs_diff_g_X_N1_vs_published_tables": max_g_X_diff,
            "cmmns26_table6_high_gsM_passing_bdgl": sum(1 for x in tab6_audits if x["passes_bdgl_46p1"]),
            "cmmns26_1p16M_ensemble_V23_over_QO_range": [
                round(float(ens_V23_QO_min), 4),
                round(float(ens_V23_QO_max), 4),
            ],
            "dkmmr21_ads_audited": len(dkmmr_audits),
            "dkmmr21_ads_upliftable_at_bdgl": sum(1 for x in dkmmr_audits if x["can_uplift_bdgl_at_published_W0"]),
            "honest_ensemble_caveat": (
                "All 11 published flagship dS vacua (5 MMNS24 + 6 CMMNS26) and all 5 CMMNS26 Table 6 "
                "high-gsM families have g_s M^2 <= 44.842 < 46.1; CMMNS26 Sec. 6.1 notes one additional "
                "unpublished parent among the 119 parents with an offset having g_s M > 3 whose exact M "
                "is not tabulated in the PDF and is therefore marked unverified rather than claimed excluded."
            ),
        },
        "mmns24_ds_vacua": mmns_audits,
        "cmmns26_ds_vacua": cmmns_audits,
        "cmmns26_table6_high_gsM": tab6_audits,
        "dkmmr21_ads_vacua": dkmmr_audits,
        "mmns24_appendix_c_vacua": appc_audits,
        "dkmm19_pfv_reference": {
            "vacuum_id": CAT.DKMM19_PFV_BENCHMARK["vacuum_id"],
            "h11": 2,
            "h21": 272,
            "gs": round(float(_mp(CAT.DKMM19_PFV_BENCHMARK["gs"])), 6),
            "W0": float(_mp(CAT.DKMM19_PFV_BENCHMARK["W0"])),
            "Q_O_quot": 138,
            "Q_flux_quot": 124,
            "N_D3_mobile_quot": 14,
            "note": "Complex-structure PFV only (Kahler moduli not stabilized in 1912.10047).",
        },
    }

    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_pillar1()
    h = res["headline_summary"]
    print(
        f"Pillar 1 complete: grade={res['grade']}, "
        f"SB_clear={h['flagship_ds_clearing_overall_singular_bulk']}/{h['flagship_ds_audited']}, "
        f"BDGL_pass={h['flagship_ds_passing_bdgl_46p1']}/{h['flagship_ds_audited']}, "
        f"max_gsM2={h['max_flagship_gsM2']}, max_gX_diff={h['max_abs_diff_g_X_N1_vs_published_tables']}"
    )
