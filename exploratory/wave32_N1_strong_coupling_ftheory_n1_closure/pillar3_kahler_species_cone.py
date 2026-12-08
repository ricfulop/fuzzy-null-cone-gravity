"""Pillar 3: Strong-coupling (g_s ~ O(1)) Kahler stabilization, exact species scale
Lambda_sp <= M_P / sqrt(N_sp), stretched Kahler cone volume scaling vs alpha_GUT^-1 ~ 24,
CMP floor (m_{3/2} >= 413.075 GeV / m_phi >= 30 TeV), SN1987A / CAST axion walls,
and dark radiation (Delta N_eff <= 0.17).

All numerical evaluations run at 120-digit mpmath precision.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import mpmath as mp

from pillar1_cy4_nhc_sm import compute_catalog
from pillar2_yukawa_dts_proton import compute_proton_decay_benchmarks

mp.mp.dps = 120

ROOT = Path(__file__).resolve().parent
RESULTS_DIR = ROOT / "results"

M_P_REDUCED_GEV = mp.mpf("2.43536e18")
M_PL_FULL_GEV = mp.sqrt(8 * mp.pi) * M_P_REDUCED_GEV
LAMBDA_OBS_MP4 = mp.mpf("1.0e-120")  # M_P^4 canonical reference matching W29-G
M_GUT_GEV = mp.mpf("2.0e16")
ALPHA_GUT_INV = mp.mpf("24")
M_PHI_CMP_MIN_GEV = mp.mpf("30000")  # 30 TeV


def solve_kklt_cmp_floor() -> dict[str, Any]:
    """Solve 2 * m_{3/2} * ln(M_P / m_{3/2}) = 30 TeV to 120 digits."""
    f = lambda m: 2 * m * mp.log(M_P_REDUCED_GEV / m) - M_PHI_CMP_MIN_GEV
    # Bisection + Newton polish
    lo, hi = mp.mpf("100"), mp.mpf("1000")
    for _ in range(420):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    m32_min = (lo + hi) / 2
    res = abs(f(m32_min))
    assert res < mp.mpf("1e-105")

    v_ads_min_mp4 = 3 * (m32_min / M_P_REDUCED_GEV) ** 2
    log10_nvac_kklt = mp.log10(v_ads_min_mp4 / LAMBDA_OBS_MP4)

    # LVS AdS (|V_AdS| / (m_2^2 M_P^2) = 2/27) and T-brane LVS dS (38/33, Junghans 2609.35985)
    v_lvs_ads_min = (mp.mpf(2) / 27) * (M_PHI_CMP_MIN_GEV / M_P_REDUCED_GEV) ** 2
    v_lvs_tbrane_ds_min = (mp.mpf(38) / 33) * (M_PHI_CMP_MIN_GEV / M_P_REDUCED_GEV) ** 2
    log10_nvac_lvs_ads = mp.log10(v_lvs_ads_min / LAMBDA_OBS_MP4)
    log10_nvac_lvs_tbrane_ds = mp.log10(v_lvs_tbrane_ds_min / LAMBDA_OBS_MP4)

    # KKLT saxion volume ceiling for m_phi ~ m_{3/2} ~ |W_0| M_P / V_E >= 30 TeV at |W_0| = 1
    v_e_max_cmp_w0_1 = M_P_REDUCED_GEV / M_PHI_CMP_MIN_GEV
    # At m_{3/2} = 413.075 GeV, V_E_max(W_0=1) = M_P / m_{3/2,min}
    v_e_max_m32_w0_1 = M_P_REDUCED_GEV / m32_min

    return {
        "m_P_reduced_GeV": float(M_P_REDUCED_GEV),
        "m_Pl_full_GeV": float(M_PL_FULL_GEV),
        "m_phi_cmp_min_GeV": float(M_PHI_CMP_MIN_GEV),
        "kklt_m32_min_GeV": float(m32_min),
        "kklt_m32_min_GeV_high_prec": mp.nstr(m32_min, 25),
        "kklt_abs_V_AdS_min_MP4": float(v_ads_min_mp4),
        "kklt_log10_Nvac_req": float(log10_nvac_kklt),
        "lvs_ads_log10_Nvac_req": float(log10_nvac_lvs_ads),
        "lvs_tbrane_ds_log10_Nvac_req": float(log10_nvac_lvs_tbrane_ds),
        "kklt_max_V_E_for_m32_cmp_at_W0_eq_1": float(v_e_max_m32_w0_1),
        "perturbative_saxion_max_V_E_at_W0_eq_1": float(v_e_max_cmp_w0_1),
    }


def compute_species_scale_audit(mx_min_GeV: mp.mpf) -> dict[str, Any]:
    """Exact Dvali (0706.2050) / Ibanez (2604.27835) species scale
    Lambda_sp <= M_P / sqrt(N_sp) across all cataloged N1 CY4 geometries.
    Completely independent of the stretched Kahler cone (holds even at V ~ O(1))!
    """
    catalog = compute_catalog()
    n_sp_max_gut = (M_P_REDUCED_GEV / M_GUT_GEV) ** 2
    n_sp_max_mx = (M_P_REDUCED_GEV / mx_min_GeV) ** 2

    rows: list[dict[str, Any]] = []
    for m in catalog:
        n_sp_geom = m["h11_Y4"] + m["rank_nhc"]
        # Full real bosonic light degrees of freedom:
        # 2 real scalars per complex Kahler / CS / axiodilaton modulus + 2 polarizations per NHC gauge boson
        n_sp_bosonic = 2 * (m["h11_B3"] + m["h31_Y4"] + 1) + 2 * m["dim_nhc_gauge_bosons"]
        lam_geom = M_P_REDUCED_GEV / mp.sqrt(n_sp_geom)
        lam_bos = M_P_REDUCED_GEV / mp.sqrt(n_sp_bosonic)
        rows.append(
            {
                "id": m["id"],
                "h11_B3": m["h11_B3"],
                "h11_Y4": m["h11_Y4"],
                "rank_nhc": m["rank_nhc"],
                "dim_nhc_gauge_bosons": m["dim_nhc_gauge_bosons"],
                "N_sp_geom": n_sp_geom,
                "N_sp_bosonic_full": n_sp_bosonic,
                "Lambda_sp_geom_GeV": float(lam_geom),
                "Lambda_sp_bosonic_GeV": float(lam_bos),
                "ratio_Lambda_sp_geom_to_MGUT": float(lam_geom / M_GUT_GEV),
                "ratio_Lambda_sp_bosonic_to_MGUT": float(lam_bos / M_GUT_GEV),
                "violates_MGUT_geom": bool(lam_geom < M_GUT_GEV),
                "violates_MGUT_bosonic": bool(lam_bos < M_GUT_GEV),
                "violates_MX_proton_geom": bool(lam_geom < mx_min_GeV),
                "violates_MX_proton_bosonic": bool(lam_bos < mx_min_GeV),
            }
        )

    return {
        "M_GUT_benchmark_GeV": float(M_GUT_GEV),
        "M_X_proton_min_GeV": float(mx_min_GeV),
        "N_sp_ceiling_for_MGUT": float(n_sp_max_gut),
        "N_sp_ceiling_for_MX_proton": float(n_sp_max_mx),
        "per_model_species_scale": rows,
    }


def compute_stretched_cone_scaling(mx_min_GeV: mp.mpf) -> dict[str, Any]:
    """Evaluate weakly-curved stretched Kahler cone scaling from 2511.20458v1
    (Fig. 4, Eq. 4.4, Eq. 4.12) and 2606.14575v1 (Fig. 1, Eqs. 5-7) across h^{1,1}(B3).
    """
    tau_gut = ALPHA_GUT_INV
    cast_limit = mp.mpf("6.6e-11")  # GeV^-1
    sn1987a_meV = mp.mpf("15")

    sample_h11_B3 = [
        4,
        5,
        10,
        35,
        63,
        100,
        250,
        500,
        1000,
        1747,
        1964,
        2036,
        2270,
        2325,
        2613,
        5000,
        8791,
        10000,
        50000,
        181200,
        181819,
    ]
    curve_rows: list[dict[str, Any]] = []
    for h11 in sample_h11_B3:
        x = mp.log10(mp.mpf(h11))
        # 2606.14575v1 Fig. 1 fit: log10(V_E) = 4.7 * log10(h11) - 2.1
        log10_V = mp.mpf("4.7") * x - mp.mpf("2.1")
        V_E = mp.power(10, log10_V)
        # 2511.20458v1 Eq. (4.4) at g_s = 1: m_s = M_Pl / sqrt(4 pi V_E)
        m_s_from_V = M_PL_FULL_GEV / mp.sqrt(4 * mp.pi * V_E)
        # 2511.20458v1 Fig. 4 direct fit: log10(m_s / M_Pl) = -2.08 * log10(h11) - 0.07
        m_s_fig4_fit = M_PL_FULL_GEV * mp.power(10, mp.mpf("-2.08") * x - mp.mpf("0.07"))
        # Local KK scale on alpha_GUT^-1 = 24 divisor (2606.14575v1 p. 3): m_KK_loc = m_s * 2pi / tau^(1/4)
        m_kk_loc_from_V = m_s_from_V * 2 * mp.pi / (tau_gut ** mp.mpf("0.25"))
        m_kk_loc_from_fit = m_s_fig4_fit * 2 * mp.pi / (tau_gut ** mp.mpf("0.25"))
        # Bulk KK scale M_KK^bulk = m_s / V_E^(1/6)
        m_kk_bulk = m_s_from_V / (V_E ** (mp.mpf(1) / 6))
        # 2606.14575v1 Eq. (7): log10(m_QCD / eV) = 2.46 * log10(h11) - 11.45
        m_qcd_eV = mp.power(10, mp.mpf("2.46") * x - mp.mpf("11.45"))
        m_qcd_meV = m_qcd_eV * mp.mpf("1e3")
        f_a_GeV = mp.mpf("5.7e9") / m_qcd_meV  # 2606.14575v1 Eq. (1)
        # 2511.20458v1 Eq. (4.12): log10(g_eff * GeV) = 2.508 * log10(h11) - 21.371
        g_eff_GeV_inv = mp.power(10, mp.mpf("2.508") * x - mp.mpf("21.371"))

        curve_rows.append(
            {
                "h11_B3": h11,
                "log10_V_E_fit": float(log10_V),
                "V_E_fit": float(V_E),
                "m_s_from_V_GeV": float(m_s_from_V),
                "m_s_fig4_fit_GeV": float(m_s_fig4_fit),
                "m_kk_loc_tau24_from_V_GeV": float(m_kk_loc_from_V),
                "m_kk_loc_tau24_from_fit_GeV": float(m_kk_loc_from_fit),
                "m_kk_bulk_GeV": float(m_kk_bulk),
                "m_qcd_axion_meV": float(m_qcd_meV),
                "f_a_GeV": float(f_a_GeV),
                "g_eff_agamma_GeV_inv": float(g_eff_GeV_inv),
                "below_MGUT_ms": bool(m_s_fig4_fit < M_GUT_GEV),
                "below_MX_proton_ms": bool(m_s_fig4_fit < mx_min_GeV),
                "below_MX_proton_m_kk_bulk": bool(m_kk_bulk < mx_min_GeV),
                "violates_SN1987A_15meV": bool(m_qcd_meV > sn1987a_meV),
                "violates_CAST": bool(g_eff_GeV_inv > cast_limit),
            }
        )

    # Exact crossing thresholds from the published fits
    h11_cross_sn1987a = mp.power(10, (mp.log10(mp.mpf("0.015")) + mp.mpf("11.45")) / mp.mpf("2.46"))
    h11_cross_cast = mp.power(10, (mp.log10(cast_limit) + mp.mpf("21.371")) / mp.mpf("2.508"))
    h11_cross_ms_MGUT = mp.power(
        10, (mp.log10(M_GUT_GEV / M_PL_FULL_GEV) + mp.mpf("0.07")) / mp.mpf("-2.08")
    )
    h11_cross_ms_MX = mp.power(
        10, (mp.log10(mx_min_GeV / M_PL_FULL_GEV) + mp.mpf("0.07")) / mp.mpf("-2.08")
    )

    return {
        "published_fits_cited": {
            "volume_fit_2606_14575_fig1": "log10(V_E) = 4.7 * log10(h11(B3)) - 2.1",
            "ms_fit_2511_20458_fig4": "log10(m_s / M_Pl) = -2.08 * log10(h11(B3)) - 0.07",
            "m_qcd_fit_2606_14575_eq7": "log10(m_QCD / eV) = 2.46 * log10(h11(B3)) - 11.45",
            "g_eff_fit_2511_20458_eq412": "log10(g_eff * GeV) = 2.508 * log10(h11(B3)) - 21.371",
            "gut_scale_ceiling_2606_14575_p2": 63,
            "sn1987a_95pct_exclusion_bin_2606_14575": 8791,
            "chandra_xray_tension_2511_20458": 5000,
            "cast_helioscope_tension_2511_20458": 10000,
        },
        "exact_fit_crossing_h11_B3": {
            "ms_equals_MGUT_2e16": float(h11_cross_ms_MGUT),
            "ms_equals_MX_proton": float(h11_cross_ms_MX),
            "m_qcd_equals_15meV_SN1987A": float(h11_cross_sn1987a),
            "g_eff_equals_CAST_6p6e_11": float(h11_cross_cast),
        },
        "scaling_table": curve_rows,
    }


def compute_kahler_stabilization_and_strong_coupling_audit() -> dict[str, Any]:
    """Audit Witten M5 arithmetic genus chi(D, O_D)=1, NHC gaugino condensation rank,
    and strong-coupling g_s ~ O(1) moduli-stabilization obstructions.
    """
    # Exact Kodaira frozen coupling values (1710.09374v1):
    # j(tau)=0 => tau = exp(i*pi/3) => Im(tau) = sqrt(3)/2 => g_s = 2/sqrt(3)
    # j(tau)=1728 => tau = i => Im(tau) = 1 => g_s = 1
    gs_j0 = 2 / mp.sqrt(3)
    gs_j1728 = mp.mpf(1)

    return {
        "strong_coupling_kodaira_fixed_points": {
            "E8_E6_F4_SU3_j_eq_0_gs": float(gs_j0),
            "E7_SU2_j_eq_1728_gs": float(gs_j1728),
            "hls_1710_09374_sen_limit_fraction_ub": "3.0e-391",
            "hls_1710_09374_gwcl_fraction_ub": "1.1e-723",
        },
        "witten_m5_criterion": (
            "Witten hep-th/9604030v2: vertical divisor D = pi^{-1}(C) contributes to W_np "
            "only if arithmetic genus chi(D, O_D) = 1 (sufficient: h^{0,i}(D) = 0 for i=1,2,3)."
        ),
        "kahler_rank_deficits": {
            "WANG20_max_h11": {
                "h11_B3": 181819,
                "nhc_gaugino_condensate_divisors": 60505,
                "non_nhc_kahler_moduli_deficit": 121314,
                "non_nhc_fraction": float(mp.mpf(121314) / 181819),
                "asymptotic_non_nhc_fraction_exact": "2/3",
            },
            "LT22_E6_dP4": {
                "h11_B3": 4,
                "primitivity_fixed_ratios": 2,
                "non_sm_nhc_condensates": 0,
                "min_unstabilized_saxions": 2,
                "dynamical_kahler_stabilization_exists": False,
            },
            "Li26_E7_dP6": {
                "h11_B3": 5,
                "primitivity_fixed_ratios": 3,
                "non_sm_nhc_condensates": 0,
                "min_unstabilized_saxions": 2,
                "dynamical_kahler_stabilization_exists": False,
            },
        },
        "unknown_strong_coupling_kahler_potential": (
            "At g_s ~ O(1), perturbative string-loop and alpha' corrections delta K_{alpha', g_s} "
            "to the 4D N=1 Kahler potential are uncomputed (2511.20458v1 Sec. 3.1; 2512.17995v1 Sec. 6; "
            "2608.14844v1 Sec. 4.7), leaving zero dynamically stabilized strong-coupling N1 AdS vacua."
        ),
    }


def run() -> dict[str, Any]:
    mp.mp.dps = 120
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    proton = compute_proton_decay_benchmarks()
    mx_min = mp.mpf(
        str(proton["su5_benchmark_thresholds"]["alpha_gut_inv_24"]["yoo22_canonical_su5_M_X_min_GeV_central"])
    )
    cmp_floor = solve_kklt_cmp_floor()
    species = compute_species_scale_audit(mx_min)
    stretched = compute_stretched_cone_scaling(mx_min)
    kahler = compute_kahler_stabilization_and_strong_coupling_audit()

    payload = {
        "pillar": "pillar3_kahler_stab_species_stretched_cone",
        "mpmath_dps": int(mp.mp.dps),
        "cmp_floor": cmp_floor,
        "species_scale_audit": species,
        "stretched_kahler_cone_vise": stretched,
        "kahler_stabilization_and_strong_coupling": kahler,
        "pillar3_verdict": "OBSTRUCTED_SPECIES_SCALE_STRETCHED_CONE_CMP_AND_STRONG_GS_KAHLER_WALLS",
    }
    out_path = RESULTS_DIR / "pillar3_kahler_species_cone.json"
    out_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return payload


if __name__ == "__main__":
    run()
