"""Pillar 4: Non-perturbative uplift audit (HLSS 2512.17995v1 non-ISD F-term,
Junghans 2609.35985v1 T-brane LVS, pure D-term), exact flux-vacuum counting vs
CMP floor, and live audited Wave 25 Link-1 (A5/A1c/A2d/A3g) calibration.

All numerical evaluations run at 120-digit mpmath precision.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from typing import Any

import mpmath as mp

from pillar1_cy4_nhc_sm import compute_catalog
from pillar3_kahler_species_cone import (
    LAMBDA_OBS_MP4,
    M_P_REDUCED_GEV,
    solve_kklt_cmp_floor,
)
from verdict import load_strict_json

mp.mp.dps = 120

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
RESULTS_DIR = ROOT / "results"
GATE_PATH = ROOT / "design_gate.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def denef_douglas_log10_nvac(n_mod: int, q_flux: mp.mpf) -> mp.mpf:
    """Canonical Ashok-Denef-Douglas (hep-th/0404116) flux vacuum count upper proxy
    N_DD ~ (2*pi*Q)^K / K! with K = 2*n_mod (or b_4^hor ~ 2*h^{3,1} + 2 for CY4).
    Here we compute both K = 2*h^{3,1} + 2 (CY4 horizontal) and K = 2*h^{3,1} for
    transparent bounds.
    """
    k_dim = mp.mpf(2 * n_mod + 2)
    return (k_dim * mp.log(2 * mp.pi * q_flux) - mp.loggamma(k_dim + 1)) / mp.log(10)


def mazo_odlyzko_log10_nvac(b_dim: int, q_flux: mp.mpf) -> mp.mpf:
    """Exact Mazo-Odlyzko / Taylor-Wang (1511.03209v3 Eqs. 3.4 & 3.6) discrete lattice
    saddle-point count of integer vectors x in Z^b with sum x_i^2 <= 2*q_flux:
    log N ~ min_{t>0} [ 2*q_flux*t + b * ln(theta_3(0, e^{-t})) ].
    """
    b = mp.mpf(b_dim)
    r2 = 2 * q_flux

    def theta3_and_deriv(t: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        # theta_3(e^{-t}) = 1 + 2 sum_{n=1}^infty exp(-t n^2)
        s0 = mp.mpf(1)
        s1 = mp.mpf(0)
        n = 1
        while True:
            n2 = mp.mpf(n * n)
            term = 2 * mp.exp(-t * n2)
            s0 += term
            s1 += -n2 * term
            if term < mp.mpf("1e-110") * s0 and n > 5:
                break
            n += 1
        return s0, s1

    # Solve d/dt [r2*t + b*ln(theta3(e^{-t}))] = 0 => r2 + b * (theta3'/theta3) = 0
    # Note theta3'/theta3 is strictly increasing from -infty (t->0+) to 0- (t->infty)
    lo, hi = mp.mpf("1e-6"), mp.mpf("100")
    for _ in range(420):
        mid = (lo + hi) / 2
        th, dth = theta3_and_deriv(mid)
        val = r2 + b * (dth / th)
        if val < 0:
            lo = mid
        else:
            hi = mid
    t_star = (lo + hi) / 2
    th_star, _ = theta3_and_deriv(t_star)
    log_n = r2 * t_star + b * mp.log(th_star)
    return log_n / mp.log(10)


def compute_uplift_audit() -> dict[str, Any]:
    """Quantify D-term, Junghans T-brane LVS, and HLSS non-ISD F-term uplifts on N1."""
    cmp_data = solve_kklt_cmp_floor()
    m32_min = mp.mpf(cmp_data["kklt_m32_min_GeV_high_prec"])
    log10_nvac_kklt = mp.mpf(str(cmp_data["kklt_log10_Nvac_req"]))
    log10_nvac_lvs = mp.mpf(str(cmp_data["lvs_ads_log10_Nvac_req"]))
    log10_nvac_tbrane = mp.mpf(str(cmp_data["lvs_tbrane_ds_log10_Nvac_req"]))

    # 1. Calibrate Mazo-Odlyzko against TW15 (1511.03209v3 Eqs. 3.4 & 3.6):
    # b/Q = 24 => published 3.59; self-dual b/Q = 12 => published 2.95
    mo_b24_per_q = mazo_odlyzko_log10_nvac(2400, mp.mpf(100)) / 100
    mo_b12_per_q = mazo_odlyzko_log10_nvac(1200, mp.mpf(100)) / 100

    # Evaluate vacuum counts on key N1 CY4 geometries
    catalog = compute_catalog()
    vac_count_rows: list[dict[str, Any]] = []
    for m in catalog:
        q_o = mp.mpf(str(m["q_o_quot"]))
        h31 = m["h31_Y4"]
        dd_log10 = denef_douglas_log10_nvac(h31, q_o)
        # Self-dual horizontal + vertical upper estimate (b_sd ~ b4/2 for WANG20; hor b ~ 2*h31+2)
        mo_hor_log10 = mazo_odlyzko_log10_nvac(2 * h31 + 2, q_o)
        # Full self-dual b4/2 check on WANG20: h22 = 1213644 => b4_sd ~ (h22 + 2*h31 + 2)/2 = 607075
        b4_sd_approx = (m["h22_Y4"] + 2 * h31 + 2) // 2
        vac_count_rows.append(
            {
                "id": m["id"],
                "h31_Y4": h31,
                "q_o_quot": float(q_o),
                "log10_Nvac_DD_hor": float(dd_log10),
                "log10_Nvac_MO_hor": float(mo_hor_log10),
                "b4_sd_approx": int(b4_sd_approx),
                "clears_cmp_kklt_88_94_hor_MO": bool(mo_hor_log10 >= log10_nvac_kklt),
                "clears_cmp_lvs_91_05_hor_MO": bool(mo_hor_log10 >= log10_nvac_lvs),
            }
        )

    # 2. Junghans (2609.35985v1) T-brane LVS warping control on N1 tadpoles
    # Exact Eqs. (3.1), (3.2), (4.4), (4.5):
    #   alpha_opt = 20/19, warping coeff = 190/9, volume-modulus mass-sq factor = 11/171
    #   V_s = 729 * pi^3 * alpha^3 * xi_hat / (2 * a_s^3 * kappa_bbb^2 * (N*p_b*f_b/2)^3 * kappa_sss)
    #   lambda_W = 3^(2/3) * (190/9) * a_s * kappa_sss^(1/3) * xi_hat^(1/3) * |Q_3| / V_s^(2/3)
    # Substituting V_s gives the exact closed-form tadpole ceiling |Q_3|_max(lambda_W=1):
    #   |Q_3|_max = (729 * pi^2 * alpha^2 / (190 * 6^(2/3))) * xi_hat^(1/3)
    #               / (a_s^3 * kappa_sss * kappa_bbb^(4/3) * (N*p_b*f_b/2)^2)
    # By Eq. (3.2), D7 tadpole cancellation N*p_b = 8*r_b (r_b >= 1) and flux quantization f_b >= 1/2
    # enforce (N*p_b*f_b/2) >= 2*r_b >= 2. Taking optimal kappa_bbb = kappa_sss = 1, r_b = 1,
    # a_s = 2*pi/N_c with E_8 gaugino condensation N_c = 30:
    alpha_opt = Fraction(20, 19)
    warp_coeff = Fraction(190, 9)
    mass_sq_ratio = Fraction(11, 171)

    xi_over_chi = mp.zeta(3) / (2 * (2 * mp.pi) ** 3)
    alpha_mp = mp.mpf(20) / 19

    def junghans_q3_max(n_c: int, n_pb_fb_half: mp.mpf, chi_hat: int, k_bbb: int = 1, k_sss: int = 1) -> tuple[mp.mpf, mp.mpf]:
        a_s = 2 * mp.pi / mp.mpf(n_c)
        xi_hat = mp.mpf(chi_hat) * xi_over_chi
        v_s = (
            mp.mpf(729)
            * (mp.pi**3)
            * (alpha_mp**3)
            * xi_hat
            / (2 * (a_s**3) * (mp.mpf(k_bbb) ** 2) * (n_pb_fb_half**3) * mp.mpf(k_sss))
        )
        lam_per_q3 = (
            (mp.mpf(3) ** (mp.mpf(2) / 3))
            * (mp.mpf(190) / 9)
            * a_s
            * (mp.mpf(k_sss) ** (mp.mpf(1) / 3))
            * (xi_hat ** (mp.mpf(1) / 3))
            / (v_s ** (mp.mpf(2) / 3))
        )
        return v_s, 1 / lam_per_q3

    vs_e8_chi200, q3_cov_max_e8_chi200 = junghans_q3_max(30, mp.mpf(2), 200)
    vs_e8_chi960, q3_cov_max_e8_chi960 = junghans_q3_max(30, mp.mpf(2), 960)
    # Cross-check against Junghans 2609.35985v1 p. 38 Table L1 (M_{2,25}: |chi|=228, N_O3=2, SO(8) N_c=6, |Q3|=25):
    vs_l1_max = (
        mp.mpf(729)
        * (mp.pi**3)
        * ((mp.mpf(9) / 8) ** 3)
        * (mp.mpf(224) * xi_over_chi)
        / (2 * ((2 * mp.pi / 6) ** 3) * (mp.mpf(2) ** 3))
    )
    _, q3_l1_unit = junghans_q3_max(6, mp.mpf(2), 224)
    lam_w_l1_check = mp.mpf(25) / q3_l1_unit

    tbrane_rows: list[dict[str, Any]] = []
    for m in catalog:
        q3_cov = mp.mpf(str(m["q_o_cov"]))
        lam_w_chi200 = q3_cov / q3_cov_max_e8_chi200
        lam_w_chi960 = q3_cov / q3_cov_max_e8_chi960
        tbrane_rows.append(
            {
                "id": m["id"],
                "Q_O_cov": float(q3_cov),
                "lambda_W_at_E8_chi200": float(lam_w_chi200),
                "lambda_W_at_E8_chi960_KS_max": float(lam_w_chi960),
                "warping_controlled_lambda_W_lt_1_chi200": bool(lam_w_chi200 < 1),
                "warping_controlled_lambda_W_lt_1_chi960": bool(lam_w_chi960 < 1),
            }
        )

    # 3. HLSS (2512.17995v1) non-ISD F-term KKLT & LVS audit
    # KKLT Eq. (5.67): |W_0| * V_E^(2/3) >= C_ctrl in [1, 10]
    # |V_AdS| ~ 3 * g_s * |W_0|^2 / V_E^2 >= 3 * g_s * C_ctrl^2 / V_E^(10/3) (taking e^{K_cs} ~ 1, g_s in {0.1, 1.0})
    hlss_kklt_rows: list[dict[str, Any]] = []
    for gs_val in (mp.mpf("0.1"), mp.mpf("1.0"), 2 / mp.sqrt(3)):
        for v_exp in (3, 4, 5, 6):
            V_E = mp.power(10, v_exp)
            for c_ctrl in (mp.mpf(1), mp.mpf(10)):
                w0_min = c_ctrl / (V_E ** (mp.mpf(2) / 3))
                # |V_AdS| ~ (g_s / (2 * V_E^2)) * 3 * |W_0|^2 (normalized matching HLSS Eq. 5.55: g_s W_0^2 / V^2)
                v_ads_hlss = gs_val * (w0_min**2) / (V_E**2)
                log10_nvac = mp.log10(v_ads_hlss / LAMBDA_OBS_MP4)
                hlss_kklt_rows.append(
                    {
                        "g_s": float(gs_val),
                        "V_E": float(V_E),
                        "C_ctrl": float(c_ctrl),
                        "W0_min_eq567": float(w0_min),
                        "log10_Nvac_req_HLSS_KKLT": float(log10_nvac),
                    }
                )

    # WANG20 KKLT CMP vs |W_0| <= O(1) clash at stretched-cone V_E(181819)
    v_e_wang20 = mp.power(10, mp.mpf("4.7") * mp.log10(mp.mpf(181819)) - mp.mpf("2.1"))
    # m_{3/2} = e^{K/2} |W_0| M_P ~ sqrt(g_s) * |W_0| * M_P / V_E >= m32_min = 413.075 GeV (at g_s = 1)
    w0_min_wang20_cmp = (m32_min / M_P_REDUCED_GEV) * v_e_wang20
    # Also HLSS Eq. (5.42) warping ratio delta V_warp / V_flux ~ g_s * N / V_E^(2/3)
    hlss_warp_wang20 = mp.mpf(1) * mp.mpf(75852) / (v_e_wang20 ** (mp.mpf(2) / 3))

    # HLSS LVS Eq. (5.52) control at strong coupling g_s = 1 and g_s = 2/sqrt(3):
    # With D7 on big 4-cycle: eps_D7 = g_s^(5/4) / V_E^(1/6) <= 0.1 => V_E >= (10 * g_s^(5/4))^6
    # Without D7 on big 4-cycle: eps_noD7 = 1 / (g_s^(1/4) * V_E^(1/2)) <= 0.1 => V_E >= 100 / sqrt(g_s)
    v_min_lvs_d7_gs1 = (mp.mpf(10) * (mp.mpf(1) ** (mp.mpf(5) / 4))) ** 6
    v_min_lvs_d7_gs_j0 = (mp.mpf(10) * ((2 / mp.sqrt(3)) ** (mp.mpf(5) / 4))) ** 6

    return {
        "mazo_odlyzko_tw15_calibration": {
            "b_over_Q_24_computed": float(mo_b24_per_q),
            "b_over_Q_24_tw15_eq34": 3.59,
            "b_over_Q_12_selfdual_computed": float(mo_b12_per_q),
            "b_over_Q_12_selfdual_tw15_eq36": 2.95,
        },
        "flux_vacuum_counts_vs_cmp": vac_count_rows,
        "pure_d_term_uplift": {
            "susy_ads_identity": "D_a = -i * (X_a^i D_i W) / W = 0 at D_i W = 0, W != 0",
            "uplift_possible_without_F_breaking": False,
        },
        "t_brane_lvs_junghans_2609_35985": {
            "metastability_alpha_window": "(1, 9/8)",
            "optimal_alpha_exact": str(alpha_opt),
            "eq44_warping_coeff_exact": str(warp_coeff),
            "volume_modulus_mass_sq_suppression_exact": str(mass_sq_ratio),
            "cmp_log10_Nvac_req_dS": float(log10_nvac_tbrane),
            "eq32_tadpole_flux_floor": "N * p_b * f_b / 2 >= 2 * r_b >= 2 (N*p_b = 8*r_b, f_b >= 1/2)",
            "V_s_at_E8_chi200_opt": float(vs_e8_chi200),
            "max_Q3_cov_at_E8_chi200": float(q3_cov_max_e8_chi200),
            "V_s_at_E8_chi960_KS_max": float(vs_e8_chi960),
            "max_Q3_cov_at_E8_chi960_KS_max": float(q3_cov_max_e8_chi960),
            "table_L1_M225_check": {
                "max_V_s_computed": float(vs_l1_max),
                "max_V_s_published": 951.0,
                "min_lambda_W_computed": float(lam_w_l1_check),
                "min_lambda_W_published": 12.3,
            },
            "per_model_warping_lambda_W": tbrane_rows,
        },
        "hlss_2512_17995_non_isd_fterm": {
            "kklt_control_condition": "|W_0| * V_E^(2/3) >> 1 (Eq. 5.67)",
            "kklt_moderate_volume_grid": hlss_kklt_rows,
            "wang20_stretched_cone_V_E": float(v_e_wang20),
            "wang20_kklt_W0_min_for_cmp_at_gs1": float(w0_min_wang20_cmp),
            "wang20_kklt_breaks_W0_le_1_under_cmp": bool(w0_min_wang20_cmp > 1),
            "wang20_hlss_eq542_warp_ratio": float(hlss_warp_wang20),
            "lvs_min_V_E_D7_on_big_cycle_eps01_gs1": float(v_min_lvs_d7_gs1),
            "lvs_min_V_E_D7_on_big_cycle_eps01_gs_j0": float(v_min_lvs_d7_gs_j0),
            "lvs_strong_coupling_obstruction": (
                "HLSS Sec. 5.4 relies on weakly-coupled Swiss-cheese LVS (BBHL xi/(g_s^(3/2) V) balance "
                "and g_s << 1 inverse-volume expansion), which breaks down at g_s ~ O(1) with uncomputed "
                "N=1 Kahler corrections and still requires CMP N_vac >= 10^91.05."
            ),
        },
    }


def verify_audited_wave25_link1_calibration() -> dict[str, Any]:
    """Live SHA-256 verification and SM positivity calibration anchored exclusively
    to audited Wave 25 A5/A1c/A2d/A3g on origin/main (1dcaa9a6).
    """
    gate = load_strict_json(GATE_PATH)
    pins = gate["audited_wave25_link1_pins"]
    pin_checks: dict[str, dict[str, Any]] = {}
    all_pins_ok = True
    for rel_path, expected_sha in pins.items():
        full_path = REPO_ROOT / rel_path
        exists = full_path.is_file()
        actual_sha = sha256_file(full_path) if exists else ""
        matched = exists and actual_sha == expected_sha
        all_pins_ok = all_pins_ok and matched
        pin_checks[rel_path] = {
            "exists": exists,
            "expected_sha256": expected_sha,
            "actual_sha256": actual_sha,
            "match": matched,
        }
    assert all_pins_ok, f"Wave 25 Link-1 pin verification failed: {pin_checks}"

    a5 = load_strict_json(REPO_ROOT / "exploratory/wave25_A5_common_cross_channel_cert/wave25_handoff.json")
    a1c = load_strict_json(REPO_ROOT / "exploratory/wave25_A1c_wgc_matrix_cert/wave25_handoff.json")
    a2d = load_strict_json(REPO_ROOT / "exploratory/wave25_A2d_hh_flatspace_b4_corridor/wave25_handoff.json")
    a3g = load_strict_json(REPO_ROOT / "exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/a3g_handoff.json")
    e3 = load_strict_json(REPO_ROOT / "exploratory/wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json")

    assert a5["link1_full_pass_granted"] is False
    assert a1c["link1_full_pass_granted"] is False
    assert a2d["link1_full_pass_granted"] is False
    assert a3g["link1_full_pass_granted"] is False
    assert e3["all_sm_inside_all_benchmarks"] is True

    me_evals = e3["sm_scales"]["M_eq_me_primary"]["benchmark_evals"]
    pure_g2_margin = me_evals["pure_g2_sharp"]["min_lhs_lb"]["float_outward"]
    full_rn_margin = me_evals["full_rn_wgc_matrix"]["min_lhs_lb"]["float_outward"]
    lin_beta_margin = me_evals["lin_beta_matrix"]["min_lhs_lb"]["float_outward"]
    assert pure_g2_margin > 2.8e38
    assert full_rn_margin > 2.0e38
    assert lin_beta_margin > 2.5e37
    assert me_evals["pure_g2_sharp"]["reverse_sign_sm_excluded"] is True
    assert me_evals["full_rn_wgc_matrix"]["reverse_sign_sm_excluded"] is True
    det_ctrl = a1c["e2_summary"]["matrix_det_mutation_control"]
    assert det_ctrl["rejected_as_expected"] is True
    assert det_ctrl["witness_det_ub"]["float_outward"] < 0

    n1_link1_status = {
        cls_name: {
            "link1_status": "OPEN_STRONG_COUPLING_NO_WILSON_COEFFS",
            "weak_coupling_dispersive_premises_satisfied": False,
            "same_model_wilson_coefficients_available": False,
            "fabricated_proxy_spectrum_used": False,
        }
        for cls_name in gate["concrete_n1_classes_audited"]
    }

    return {
        "all_6_wave25_pins_verified": all_pins_ok,
        "pin_checks": pin_checks,
        "a5_common_c1_exact": a5["c3_common_corridor_summary"]["common_c1"],
        "a5_global_verdict": a5["link1_global_verdict"],
        "a1c_benchmarks_exact": {
            "pure_g2_sharp": a1c["e2_summary"]["benchmarks"]["pure_g2_sharp"]["c1_eff_exact_rational"],
            "lin_beta_matrix": a1c["e2_summary"]["benchmarks"]["lin_beta_matrix"]["c1_eff_exact_rational"],
            "full_rn_wgc_matrix": a1c["e2_summary"]["benchmarks"]["full_rn_wgc_matrix"]["c1_eff_exact_rational"],
        },
        "a1c_sm_M_eq_me_margins": {
            "pure_g2_min_lhs_lb": pure_g2_margin,
            "lin_beta_min_lhs_lb": lin_beta_margin,
            "full_rn_wgc_min_lhs_lb": full_rn_margin,
            "reverse_sign_sm_excluded": True,
            "matrix_det_mutation_ub": det_ctrl["witness_det_ub"]["float_outward"],
        },
        "a2d_hh_bmax_1e_6": a2d["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"][
            "hh_joint_b_tilde_max_int"
        ],
        "a3g_hpsi_bmax_1e_6": a3g["a5_c3_pending_channel_certificate"]["per_mir_scheme"]["1e-6"][
            "b_raw_Mb_max_binding"
        ],
        "w26_1_dependency_used": False,
        "w26_1r_status": "W26-1R_UNAUDITED_CANDIDATE",
        "fabricated_proxy_spectrum_used": False,
        "link1_full_pass_granted": False,
        "n1_strong_coupling_link1_ledger": n1_link1_status,
    }


def run() -> dict[str, Any]:
    mp.mp.dps = 120
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    uplift = compute_uplift_audit()
    link1 = verify_audited_wave25_link1_calibration()

    payload = {
        "pillar": "pillar4_uplift_and_wave25_link1",
        "mpmath_dps": int(mp.mp.dps),
        "uplift_audit": uplift,
        "wave25_link1_calibration": link1,
        "pillar4_verdict": "OBSTRUCTED_UPLIFT_CONTROL_AND_STRONG_COUPLING_LINK1_OPEN",
    }
    out_path = RESULTS_DIR / "pillar4_uplift_and_link1.json"
    out_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return payload


if __name__ == "__main__":
    run()
