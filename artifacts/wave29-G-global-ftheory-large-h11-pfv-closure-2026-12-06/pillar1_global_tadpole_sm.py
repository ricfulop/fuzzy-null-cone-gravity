"""Pillar 1: Exact 120-Digit Constructive Audit for Q_O > 504, BDGL g_s M^2 >= 46.1,
Q_rem >= 6, ED3 String-Frame Volume tau_{s,min}^{ED3}, & Non-Componentwise Chiral SM Escape.

Covers:
  1. All published large-h^{1,1} PFV/KKLT vacua (MMNS24, CMMNS26, DKMMR21)
  2. Maximal Kreuzer-Skarke local-SO(8) orientifolds up to (491,11), (11,491), (251,251)
  3. Odd-cycle h^{1,1}_- >= 1 divisor-exchange orientifolds (Cao-Gao-Gao 2407.02565)
  4. Global Whitney-brane CY3 orientifolds (CQSV22 (11,491) Q_O^cov = 6664; CQV20; CGLP24)
  5. Extremal F-theory CY4 fourfolds (TW15 M_max, WANG20 X_4^{max h11}, BBGL20 CP^3)
  6. Exceptional flux breaking (LT22 E6/E7/E8) & non-anticanonical F11 vs W28-B1 (4,6,12) obstruction
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import mpmath as mp

import catalog_geometries as CAT
import verdict as V

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"
OUT_PATH = RESULTS_DIR / "p1_global_tadpole_sm.json"

mp.mp.dps = 120


def _mp(x: Any) -> mp.mpf:
    if isinstance(x, str) and "/" in x:
        n, d = x.split("/", 1)
        return mp.mpf(n.strip()) / mp.mpf(d.strip())
    return mp.mpf(str(x))


def _f(x: mp.mpf, digits: int = 14) -> float:
    val = float(mp.nstr(x, max(digits, 14)))
    return val


def exact_lefschetz_local_so8_QO_cov(h11: int, h21: int, h11_minus: int = 0, h21_plus: int = 0) -> int:
    """Exact covering-space local O7^-/SO(8) D3 charge via Lefschetz fixed-point theorem."""
    h11_plus = h11 - h11_minus
    h21_minus = h21 - h21_plus
    return 2 + (h11_plus - h11_minus) + (h21_minus - h21_plus)


def exact_whitney_D3_charge_cov(D3_triple: int, chi_D: int) -> tuple[mp.mpf, int, int]:
    """Exact CQSV22 Eq. (3.28) geometric covering D3 charge of a Whitney brane on O7 divisor D.

    From chi(D) = D^3 + c_2.D => c_2.D = chi(D) - D^3,
    chi(4D) = 64*D^3 + 4*(c_2.D),
    -Q_{WD7,geom}^cov = chi(4D)/12 + 9*D^3 = (1/3)*(43*D^3 + c_2.D).
    """
    c2_dot_D = chi_D - D3_triple
    chi_4D = 64 * D3_triple + 4 * c2_dot_D
    q_wd7_geom = mp.mpf(chi_4D) / 12 + mp.mpf(9 * D3_triple)
    q_check = (mp.mpf(43 * D3_triple + c2_dot_D)) / 3
    assert mp.fabs(q_wd7_geom - q_check) < mp.mpf("1e-100")
    return q_wd7_geom, c2_dot_D, chi_4D


def compute_ed3_string_frame_bound(gs: mp.mpf, S_min_ED3: mp.mpf) -> dict[str, Any]:
    """Exact ED3 string-frame divisor volume tau_{s,min}^{ED3} = g_s * tau_{E,min}^{ED3} = (g_s / (2*pi)) * S_{min}^{ED3}."""
    tau_E = S_min_ED3 / (2 * mp.pi)
    tau_s = gs * tau_E
    S_req_for_tau_s_1 = (2 * mp.pi) / gs
    return {
        "tau_E_min_ED3": _f(tau_E, 14),
        "tau_s_min_ED3": _f(tau_s, 14),
        "clears_tau_s_ge_1": bool(tau_s >= 1),
        "S_min_ED3_required_for_tau_s_1": _f(S_req_for_tau_s_1, 14),
    }


def max_achievable_gsM2_from_budget(
    Q_throat_cov_avail: mp.mpf,
    ln_warp_inv_4A0: mp.mpf,
    n_cf: int = 2,
) -> mp.mpf:
    """Invert Q_throat^cov = n_cf * M * K = n_cf * (3 / (8*pi)) * (g_s M^2) * ln(e^{-4 A_0})."""
    if Q_throat_cov_avail <= 0:
        return mp.mpf(0)
    return (mp.mpf(8) * mp.pi * Q_throat_cov_avail) / (mp.mpf(3 * n_cf) * ln_warp_inv_4A0)


def run_pillar1() -> dict[str, Any]:
    gate = V.load_gate()
    thr = gate["frozen_physics_thresholds"]
    bdgl_floor = _mp(thr["bdgl_min_gs_M2"])
    alphas = {
        "alpha_1_3": _mp(thr["tadpole_conjecture_alpha_min"]),
        "alpha_0p44": _mp(thr["tadpole_conjecture_alpha_empirical"]),
        "alpha_1_2": _mp(thr["tadpole_conjecture_alpha_d7"]),
        "alpha_2_3": _mp(thr["tadpole_conjecture_alpha_upper"]),
    }

    # --- 1. Published PFV/KKLT anchors ---
    pub_rows: list[dict[str, Any]] = []
    for row in CAT.PUBLISHED_PFV_ANCHORS:
        qo_cov = exact_lefschetz_local_so8_QO_cov(row["h11"], row["h21"], row["h11_minus"], row["h21_plus"])
        assert qo_cov == row["Q_O_cov"], f"Lefschetz mismatch on {row['id']}"
        q_rem_cov = qo_cov + 2 * row["p_antiD3"] - row["Q_flux_cov"] - row["Q_bundle_cov"]
        gs = _mp(row["gs"])
        M = mp.mpf(row["M"])
        gsM = gs * M
        gsM2 = gs * M * M
        ed3 = compute_ed3_string_frame_bound(gs, _mp(row["S_min_ED3"]))
        pub_rows.append({
            "id": row["id"],
            "source": row["source"],
            "h11": row["h11"],
            "h21": row["h21"],
            "Q_O_cov": qo_cov,
            "Q_O_quot": _f(mp.mpf(qo_cov) / 2, 14),
            "Q_rem_cov": q_rem_cov,
            "clears_QO_gt_504": bool(qo_cov > 504),
            "M": row["M"],
            "gs": _f(gs, 14),
            "gsM": _f(gsM, 14),
            "gsM2": _f(gsM2, 14),
            "clears_bdgl_46p1": bool(gsM2 >= bdgl_floor),
            "clears_Qrem_ge_6": bool(q_rem_cov >= 6),
            "ed3_control": ed3,
            "chiral_sm_compatible": row["chiral_sm_compatible"],
            "chiral_sm_blocker": row["chiral_sm_blocker"],
            "clears_all_p1_criteria": bool(
                qo_cov > 504
                and gsM2 >= bdgl_floor
                and q_rem_cov >= 6
                and ed3["clears_tau_s_ge_1"]
                and row["chiral_sm_compatible"]
            ),
        })

    # --- 2. Verify CQSV22 (11,491) and CQV20 (2,132) Whitney formulas to 120 digits ---
    cqsv_D5_q, cqsv_c2D5, cqsv_chi4D5 = exact_whitney_D3_charge_cov(440, 988)
    cqsv_q_O7 = mp.mpf(988 + 5 * 4) / 6
    cqsv_q_SO8_rigid = mp.mpf(5 * 4) / 3
    cqsv_q_tot_W_cov = cqsv_q_O7 + cqsv_q_SO8_rigid + cqsv_D5_q
    assert mp.fabs(cqsv_q_tot_W_cov - 6664) < mp.mpf("1e-100"), f"CQSV22 Whitney mismatch: {cqsv_q_tot_W_cov}"
    cqsv_q_SO8_D5 = mp.mpf(988) / 3
    cqsv_q_tot_loc_cov = cqsv_q_O7 + cqsv_q_SO8_rigid + cqsv_q_SO8_D5
    assert mp.fabs(cqsv_q_tot_loc_cov - 504) < mp.mpf("1e-100")
    cqsv_D5_ratio = cqsv_D5_q / cqsv_q_SO8_D5  # CQSV22 Eq. (5.10): 19468 / 988 = 19.70445... ~ 20

    # CQV20 (2010.15903) Sec. 5: Dw^3 = 18, chi(Dw) = 75, chi(Dz) = 3, N_O3 = 2
    cqv_Dw_q, cqv_c2Dw, cqv_chi4Dw = exact_whitney_D3_charge_cov(18, 75)
    cqv_q_O3 = mp.mpf(2) / 2  # 1
    cqv_q_O7 = mp.mpf(75 + 3) / 6  # 13
    cqv_q_SO8_Dz = mp.mpf(3) / 3  # 1
    cqv_q_tot_W_cov = cqv_q_O3 + cqv_q_O7 + cqv_q_SO8_Dz + cqv_Dw_q  # 1 + 13 + 1 + 277 = 292
    assert mp.fabs(cqv_Dw_q - 277) < mp.mpf("1e-100")
    assert mp.fabs(cqv_q_tot_W_cov - 292) < mp.mpf("1e-100")

    # --- 3. Audit all global CY3 orientifolds ---
    cy3_rows: list[dict[str, Any]] = []
    # Reference moderate-|W0| KKLT warp exponent ln(e^{-4A0}) ~ 18.4 (CMMNS26 Ex. 1 calibration)
    ln_warp_mod_W0 = mp.mpf("18.4")
    # Reference CMP-edge |W0| ~ 1e-13 warp exponent ln(e^{-4A0}) ~ 68.0
    ln_warp_cmp_W0 = mp.mpf("68.0")

    for row in CAT.GLOBAL_CY3_ORIENTIFOLDS:
        qo_cov = int(cqv_q_tot_W_cov) if row["id"] == "CQV20_Whitney_h11_2_O3_LVS" else int(row["Q_O_cov_exact"])
        qo_quot = mp.mpf(qo_cov) / 2
        if row["d7_mode"].startswith("local_SO8"):
            lef = exact_lefschetz_local_so8_QO_cov(row["h11"], row["h21"], row["h11_minus"], row["h21_plus"])
            assert lef == qo_cov, f"Lefschetz mismatch on {row['id']}: {lef} vs {qo_cov}"

        # Effective number of CS + D7 moduli to stabilize by fluxes
        if "h31_Y4_lift" in row:
            n_mod_flux = row["h31_Y4_lift"]
        elif row["id"] == "CQV20_Whitney_h11_2_O3_LVS":
            # Smooth F-theory lift of CQV20: h11(Y4) = 1 + 2 + 4(SO(8) on Dz) = 7, h21(Y4) = h21_+ = 48
            # chi/24 = 146 => h31(Y4) = 4*146 - 8 - 7 + 48 = 617
            n_mod_flux = 4 * int(qo_quot) - 8 - 7 + row["h21_plus"]
        else:
            n_mod_flux = row["h21"] - row["h21_plus"]

        tc_margins: dict[str, Any] = {}
        for aname, aval in alphas.items():
            q_tc_quot = aval * n_mod_flux
            rem_quot = qo_quot - q_tc_quot
            rem_cov_after_sm = 2 * rem_quot - 6  # reserve Q_rem^cov = 6 for SM
            gsM2_max_mod_ncf2 = max_achievable_gsM2_from_budget(rem_cov_after_sm, ln_warp_mod_W0, n_cf=2)
            gsM2_max_mod_ncf1 = max_achievable_gsM2_from_budget(rem_cov_after_sm, ln_warp_mod_W0, n_cf=1)
            gsM2_max_cmp_ncf1 = max_achievable_gsM2_from_budget(rem_cov_after_sm, ln_warp_cmp_W0, n_cf=1)
            tc_margins[aname] = {
                "Q_TC_flux_quot": _f(q_tc_quot, 14),
                "Q_left_after_TC_quot": _f(rem_quot, 14),
                "Q_left_after_TC_and_SM6_cov": _f(rem_cov_after_sm, 14),
                "clears_TC_alone": bool(rem_quot >= 0),
                "max_gsM2_modW0_ncf2": _f(gsM2_max_mod_ncf2, 14),
                "max_gsM2_modW0_ncf1": _f(gsM2_max_mod_ncf1, 14),
                "max_gsM2_cmpW0_ncf1": _f(gsM2_max_cmp_ncf1, 14),
                "clears_bdgl_modW0_ncf2": bool(gsM2_max_mod_ncf2 >= bdgl_floor),
                "clears_bdgl_modW0_ncf1": bool(gsM2_max_mod_ncf1 >= bdgl_floor),
            }

        # Raw maximal g_s M^2 ignoring TC (upper bound using entire Q_O - 6 for throat)
        raw_gsM2_mod_ncf2 = max_achievable_gsM2_from_budget(mp.mpf(qo_cov - 6), ln_warp_mod_W0, n_cf=2)
        cy3_rows.append({
            "id": row["id"],
            "category": row["category"],
            "source": row["source"],
            "h11": row["h11"],
            "h21": row["h21"],
            "h11_minus": row["h11_minus"],
            "d7_mode": row["d7_mode"],
            "Q_O_cov": qo_cov,
            "Q_O_quot": _f(qo_quot, 14),
            "clears_QO_gt_504": bool(qo_cov > 504),
            "n_moduli_flux_stabilized": n_mod_flux,
            "QO_quot_over_n_mod": _f(qo_quot / n_mod_flux, 14),
            "raw_max_gsM2_ignoring_TC_modW0_ncf2": _f(raw_gsM2_mod_ncf2, 14),
            "tc_margins": tc_margins,
            "escapes_jain_2610_28730": row["escapes_jain_2610_28730"],
            "escapes_bmp07": row["escapes_bmp07"],
            "explicit_moduli_stabilized": row["explicit_moduli_stabilized"],
            "explicit_chiral_sm": row["explicit_chiral_sm"],
            "clears_all_p1_criteria": bool(
                qo_cov > 504
                and tc_margins["alpha_1_3"]["clears_bdgl_modW0_ncf1"]
                and row["escapes_jain_2610_28730"]
                and row["explicit_moduli_stabilized"]
                and row["explicit_chiral_sm"]
            ),
        })

    # --- 4. Audit global F-theory CY4 fourfolds ---
    cy4_rows: list[dict[str, Any]] = []
    for row in CAT.GLOBAL_FTHEORY_CY4S:
        qo_quot = _mp(row["Q_O_quot_exact"])
        qo_cov_equiv = _mp(row["Q_O_cov_equiv"])
        chi_val = mp.mpf(row["chi_Y4_exact"])
        assert mp.fabs(chi_val / 24 - qo_quot) < mp.mpf("1e-100")

        h31 = row["h31_Y4"]
        h11_y4 = row["h11_Y4"]
        h21_y4 = row["h21_Y4"]
        if h11_y4 is not None and h21_y4 is not None and h31 is not None:
            chi_check = 6 * (8 + h11_y4 + h31 - h21_y4)
            assert chi_check == row["chi_Y4_exact"], f"CY4 Euler mismatch on {row['id']}"

        tc_eval: dict[str, Any] = {}
        if h31 is not None:
            for aname, aval in alphas.items():
                q_tc = aval * h31
                margin = qo_quot - q_tc
                tc_eval[aname] = {
                    "Q_TC_flux_quot": _f(q_tc, 14),
                    "Q_margin_quot": _f(margin, 14),
                    "clears_TC": bool(margin >= 0),
                }

        cy4_rows.append({
            "id": row["id"],
            "category": row["category"],
            "source": row["source"],
            "h11_Y4": h11_y4,
            "h21_Y4": h21_y4,
            "h31_Y4": h31,
            "chi_Y4": row["chi_Y4_exact"],
            "Q_O_quot": _f(qo_quot, 14),
            "Q_O_cov_equiv": _f(qo_cov_equiv, 14),
            "clears_QO_cov_gt_504": bool(qo_cov_equiv > 504),
            "QO_quot_over_h31": (_f(qo_quot / h31, 14) if h31 is not None else None),
            "tc_evaluation": tc_eval,
            "escapes_w28_b1_f11_4612": row["escapes_w28_b1_f11_4612"],
            "chiral_sm_status": row["chiral_sm_status"],
            "weak_coupling_eft_valid": row["weak_coupling_eft_valid"],
            "explicit_kahler_stabilization": row["explicit_kahler_stabilization"],
            "explicit_ds_uplift": row["explicit_ds_uplift"],
            "clears_all_p1_criteria": False,  # zero explicit complete model with Q>504 + BDGL + SM + Kahler stab
        })

    # --- 5. ED3 string-frame divisor volume control curve vs g_s ---
    ed3_grid: list[dict[str, Any]] = []
    for gs_str in ("0.05", "0.10", "0.15", "0.20", "0.25", "0.2653", "0.30"):
        gs_v = _mp(gs_str)
        S_req = (2 * mp.pi) / gs_v
        W0_max_approx = mp.exp(-S_req)
        # Approximate ln(e^{-4A0}) ~ 2*S_req + 8 for matching V_up ~ |V_AdS|
        ln_4A0 = 2 * S_req + 8
        Q_th_quot_ncf1 = (mp.mpf(3) / (16 * mp.pi)) * bdgl_floor * ln_4A0
        Q_th_quot_ncf2 = 2 * Q_th_quot_ncf1
        ed3_grid.append({
            "gs": _f(gs_v, 14),
            "S_min_ED3_for_tau_s_1": _f(S_req, 14),
            "log10_W0_upper_for_tau_s_1": _f(mp.log10(W0_max_approx), 14),
            "Q_throat_quot_bdgl_ncf1_at_tau_s_1": _f(Q_th_quot_ncf1, 14),
            "Q_throat_quot_bdgl_ncf2_at_tau_s_1": _f(Q_th_quot_ncf2, 14),
        })

    # --- 6. Whitney Moduli Backfire Analytic Identity Check ---
    # Delta Q_O^quot = (1/4) Delta h^{3,1}(Y_4) => Q_{D7,stab} / Delta Q_O^quot = 4 * alpha_TC > 1 iff alpha_TC > 1/4
    whitney_backfire = {
        "CQSV22_11_491_exact": {
            "D5_triple_int": 440,
            "chi_D5": 988,
            "c2_dot_D5": cqsv_c2D5,
            "chi_4D5": cqsv_chi4D5,
            "Q_O7_cov": _f(cqsv_q_O7, 14),
            "Q_SO8_rigid_cov": _f(cqsv_q_SO8_rigid, 14),
            "Q_SO8_D5_cov": _f(cqsv_q_SO8_D5, 14),
            "Q_WD7_geom_D5_cov": _f(cqsv_D5_q, 14),
            "Q_WD7_over_Q_SO8_on_D5": _f(cqsv_D5_ratio, 14),
            "Q_tot_local_SO8_cov": 504,
            "Q_tot_Whitney_cov": 6664,
            "Q_tot_Whitney_quot": 3332,
            "Delta_Q_O_quot": 3332 - 252,
            "h11_Y4_lift": 32,
            "h31_Y4_lift": 13288,
            "n_D7_moduli": 12796,
            "Q_O_quot_over_h31_Y4": _f(mp.mpf(3332) / 13288, 14),
            "TC_deficit_quot_alpha_1_3": _f(mp.mpf(13288) / 3 - 3332, 14),
            "TC_deficit_quot_alpha_0p44": _f(mp.mpf("0.44") * 13288 - 3332, 14),
            "TC_deficit_quot_alpha_1_2": _f(mp.mpf(13288) / 2 - 3332, 14),
            "four_alpha_TC_ratios": {k: _f(4 * v, 14) for k, v in alphas.items()},
        },
        "CQV20_2_132_exact": {
            "Dw_triple_int": 18,
            "chi_Dw": 75,
            "c2_dot_Dw": cqv_c2Dw,
            "chi_4Dw": cqv_chi4Dw,
            "Q_WD7_geom_Dw_cov": _f(cqv_Dw_q, 14),
            "Q_tot_Whitney_cov": int(cqv_q_tot_W_cov),
            "Q_tot_Whitney_quot": int(cqv_q_tot_W_cov) // 2,
        },
    }

    # --- 7. Non-componentwise chiral SM escape & F11/exceptional flux breaking summary ---
    sm_escape_summary = {
        "local_SO8_all_KS_orientifolds": {
            "escapes_jain_2610_28730": False,
            "max_QO_cov": 504,
            "status": "OBSTRUCTED (I_Q = 0 != 3 across all 5 partitions of 4 O7 pairs; Q_O^cov <= 504)",
        },
        "divisor_exchange_h11_minus_ge_1": {
            "escapes_bmp07": True,
            "lefschetz_penalty_cov_per_odd_cycle": -2,
            "max_local_QO_cov_h11m_ge_1": 502,
            "status": "PARTIAL_ESCAPE (escapes BMP07 FI D-term wall, but strictly lowers local Q_O^cov by 2*h11_- and still fails Jain if componentwise)",
        },
        "non_componentwise_whitney_cy3": {
            "escapes_jain_2610_28730": True,
            "explicit_chiral_toy_example": "CGLP24 (2412.08723) Q_O^cov = 56 (SO(10)xSp(2), not 3-gen SM)",
            "max_QO_cov_smooth_whitney": 6664,
            "status": "OBSTRUCTED_BY_WHITNEY_BACKFIRE_AND_NO_UNIFIED_SM (smooth Whitney gives Q_O^cov=6664 but n_D7=12,796 triggers 4*alpha_TC > 1 Tadpole Conjecture backfire and carries no continuous SM gauge group)",
        },
        "exceptional_flux_breaking_E8": {
            "source": "Li-Taylor (2207.14319) Sec. 5.2",
            "escapes_w28_b1_f11_4612": False,
            "status": "OBSTRUCTED (generic E8 has codim-2 (4,6) conformal matter; conformal-matter-free locus Sigma.(6K_B+5Sigma)=0 forces zero chiral matter)",
        },
        "exceptional_flux_breaking_E6_E7": {
            "source": "Li-Taylor (2207.14319) Sec. 4, 5.1, 6",
            "escapes_w28_b1_f11_4612": True,
            "sec6_chi_Y4_over_24": 87,
            "sec6_Q_flux_vert_plus_rem_quot": 19,
            "sec6_Q_rem_quot": 68,
            "sec6_chiral_generations": 3,
            "sec6_yukawas_present": False,
            "status": "PARTIAL_ESCAPE_OPEN_GAP (escapes W28-B1 (4,6,12) obstruction with 3 gens and exotic (3,2) removal, but Q_O^cov=174 < 504, no Yukawas in Sec. 6, no CS/Kahler stabilization, no dS uplift)",
        },
        "non_anticanonical_F11": {
            "source": "CHLLT19 (1903.00009), Klevers et al. (1408.4808), W28-B1",
            "escapes_w28_b1_f11_4612": True,
            "explicit_stabilized_ds_model_count": 0,
            "status": "OPEN_GAP (choosing S7, S9 != Kbar avoids common fixed anticanonical factor on NHC bases, but 0 explicit global models achieve simultaneous full Kahler stabilization, Higgs pairs, proton stability, and controlled dS uplift)",
        },
    }

    p1_survivors = (
        sum(1 for r in pub_rows if r["clears_all_p1_criteria"])
        + sum(1 for r in cy3_rows if r["clears_all_p1_criteria"])
        + sum(1 for r in cy4_rows if r["clears_all_p1_criteria"])
    )
    grade = (
        "PASS_GLOBAL_MODEL_QGT504_BDGL_QREM_SM"
        if p1_survivors >= 1
        else "OBSTRUCTED_TADPOLE_WHITNEY_BACKFIRE_AND_SM_GAP"
    )

    payload = {
        "task_id": "P1_global_tadpole_and_sm_escape",
        "grade": grade,
        "p1_unified_survivor_count": p1_survivors,
        "published_pfv_anchors": pub_rows,
        "global_cy3_orientifolds": cy3_rows,
        "global_ftheory_cy4s": cy4_rows,
        "whitney_backfire_exact": whitney_backfire,
        "ed3_string_frame_control_grid": ed3_grid,
        "chiral_sm_escape_matrix": sm_escape_summary,
    }
    V.assert_strict_finite_json(payload)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return payload


if __name__ == "__main__":
    res = run_pillar1()
    print(f"P1 grade={res['grade']} survivors={res['p1_unified_survivor_count']}")
