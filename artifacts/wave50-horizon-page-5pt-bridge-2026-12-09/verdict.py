"""Frozen verdict reducer for Wave 50 Track 3A (W50-HORIZON-PAGE-5PT).

Reduces measured Pillar H1 (Principal3D + Type II_1 Gamma-clock Page curve),
Pillar H2 (5-point C^infty spinor-helicity factorization & double-soft BMS),
and Pillar H3 (Unified cross-pillar scale ledger) evidence to one of the four
frozen verdicts:
  - HORIZON_PAGE_5PT_BRIDGE_VERIFIED
  - PARTIAL_HORIZON_PAGE_5PT_BRIDGE
  - OBSTRUCTED_HORIZON_PAGE_5PT_BRIDGE
  - INVALID_FAIL_CLOSED
"""
import json
import math
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
CONST = DESIGN["constants"]
MP_GEV = CONST["M_P_GeV"]
M_SMG_GEV = CONST["M_SMG_GeV"]
LN2 = math.log(2.0)


def _is_num(x):
    return type(x) in (int, float) and math.isfinite(x)


def _is_int(x):
    return type(x) is int


def _pos(x):
    return _is_num(x) and x > 0.0


def _bounded(x, limit):
    return _is_num(x) and abs(x) <= limit


def _near(x, y, rel=1e-11, abs_tol=1e-12):
    return _is_num(x) and _is_num(y) and math.isclose(x, y, rel_tol=rel, abs_tol=abs_tol)


def _all_finite(obj):
    if isinstance(obj, dict):
        return all(isinstance(k, str) and _all_finite(v) for k, v in obj.items())
    if isinstance(obj, list):
        return all(_all_finite(v) for v in obj)
    if type(obj) is float:
        return math.isfinite(obj)
    return type(obj) in (int, bool, str) or obj is None


def _get(mapping, *keys):
    cur = mapping
    for k in keys:
        if not isinstance(cur, dict) or k not in cur:
            return None
        cur = cur[k]
    return cur


def _check_scope_custody(h1, h2, h3):
    for block in (h1, h2, h3):
        guard = _get(block, "scope_guard")
        if not isinstance(guard, dict):
            return False
        if guard.get("paper1_paper2_regulators_equated") is not False:
            return False
        if guard.get("regulators_identified_with_k") is not False:
            return False
        if guard.get("full_4d_qg_consistency_claimed") is not False:
            return False
    return True


def _eval_h1(h1):
    c1 = DESIGN["h1"]
    species_map = _get(h1, "species_sectors")
    p3d = _get(h1, "principal3d_high_area")
    thm_a = _get(h1, "theorem_a_boundary")
    clog = _get(h1, "c_log_analysis")
    page_map = _get(h1, "page_curve_by_species")
    cont_ii1 = _get(h1, "continuous_ii1_gsl")
    gluing = _get(h1, "tripartite_gluing_ssa")
    neg_ctrl = _get(h1, "negative_controls")
    if not all(isinstance(x, dict) for x in (species_map, p3d, thm_a, clog, page_map, cont_ii1, gluing, neg_ctrl)):
        return None

    # 1. Negative controls (instrument calibration -> fail-closed if broken)
    hawking_ok = all(
        _is_num(_get(neg_ctrl, f"W_{w}", "hawking_nonunitary_final_nats"))
        and _get(neg_ctrl, f"W_{w}", "hawking_nonunitary_final_nats") >= c1["hawking_nonunitary_final_min_nats"]
        for w in c1["species_weights"]
    )
    naive_metric_ok = (
        _is_num(_get(neg_ctrl, "naive_metric_re_p0_min_eig"))
        and _get(neg_ctrl, "naive_metric_re_p0_min_eig") <= c1["naive_metric_tamper_max_eig"]
    )
    h1_neg_ok = hawking_ok and naive_metric_ok

    # 2. Species cell headroom, BH area law, Principal3D high-area & Theorem A honesty
    anchor = CONST["lambda_sp_292_anchor_GeV"]
    species_ok = True
    for w in c1["species_weights"]:
        sec = _get(species_map, f"W_{w}")
        if not isinstance(sec, dict):
            species_ok = False
            break
        expected_lam = anchor * math.sqrt(CONST["W_sm48"] / float(w))
        expected_acell = 8.0 * math.pi * ((MP_GEV / expected_lam) ** 2)
        expected_amin = 4.0 * math.pi * expected_acell
        nf = CONST["Nf_sm48"] if w == 292 else CONST["Nf_c1a_n1"]
        bound_sm48 = 200.0 * LN2
        bound_sector = 4.0 * (nf + 2) * LN2
        ok = (
            sec.get("W") == w
            and _near(sec.get("lambda_sp_GeV"), expected_lam, rel=1e-9)
            and _near(sec.get("a_cell_planck"), expected_acell, rel=1e-9)
            and _near(sec.get("A_min_planck"), expected_amin, rel=1e-9)
            and _is_num(sec.get("headroom_vs_200ln2"))
            and _near(sec["headroom_vs_200ln2"], expected_acell / bound_sm48, rel=1e-9)
            and sec["headroom_vs_200ln2"] >= c1["species_cell_headroom_min"]
            and _is_num(sec.get("headroom_vs_sector_bound"))
            and _near(sec["headroom_vs_sector_bound"], expected_acell / bound_sector, rel=1e-9)
            and sec["headroom_vs_sector_bound"] >= c1["species_cell_headroom_min"]
            and _is_num(sec.get("bh_area_law_top_rel_err"))
            and abs(sec["bh_area_law_top_rel_err"]) <= c1["bh_area_law_rel_tol"]
            and _is_num(sec.get("finite_area_alpha_residual"))
        )
        species_ok = species_ok and ok

    rungs = p3d.get("high_area_rungs")
    p3d_ok = (
        isinstance(rungs, list)
        and [r.get("area") for r in rungs if isinstance(r, dict)] == c1["p3d_high_areas_planck"]
        and _bounded(p3d.get("sparse_vs_dense_max_err"), c1["p3d_sparse_dense_tol"])
        and all(
            _bounded(r.get("ir_hermiticity_max"), c1["p3d_ir_hermiticity_tol"])
            and _pos(r.get("single_ir_comm_defect"))
            and _pos(r.get("two_ir_comm_defect"))
            and _is_num(r.get("single_subdominance_ratio"))
            and r["single_subdominance_ratio"] <= c1["p3d_subdominance_ratio_max"]
            and _is_num(r.get("two_subdominance_ratio"))
            and r["two_subdominance_ratio"] <= c1["p3d_subdominance_ratio_max"]
            and _pos(r.get("uv_edge_full_comm_norm"))
            for r in rungs
        )
    )
    thm_a_ok = (
        _bounded(thm_a.get("identity_residual_max"), c1["theorem_a_identity_tol"])
        and _is_num(thm_a.get("min_d_over_l"))
        and thm_a["min_d_over_l"] >= c1["theorem_a_min_d_over_l"]
        and _is_num(thm_a.get("uv_edge_norm_low"))
        and _is_num(thm_a.get("uv_edge_norm_high"))
        and thm_a["uv_edge_norm_high"] > thm_a["uv_edge_norm_low"] > 10.0
        and _is_num(thm_a.get("top_shell_weight_min"))
        and thm_a["top_shell_weight_min"] > 0.9
    )
    h1_species_cell_and_area_law = species_ok and p3d_ok and thm_a_ok

    # 3. Logarithmic entropy coefficient c_log = -3/2 stability across W=292 and W=411
    clog_sectors_ok = all(
        _is_num(_get(clog, f"W_{w}", "c_log_gc_ii1"))
        and abs(_get(clog, f"W_{w}", "c_log_gc_ii1") - c1["c_log_target"]) <= c1["c_log_abs_tol"]
        and _is_num(_get(clog, f"W_{w}", "c_log_mc_fixed_n"))
        and abs(_get(clog, f"W_{w}", "c_log_mc_fixed_n") - (-2.0)) <= c1["c_log_abs_tol"]
        and _is_num(_get(clog, f"W_{w}", "s_over_sbh_top"))
        and abs(_get(clog, f"W_{w}", "s_over_sbh_top") - 1.0) <= c1["bh_area_law_rel_tol"]
        for w in c1["species_weights"]
    )
    clk_ok = (
        _bounded(clog.get("gamma_clock_digamma_max_err"), c1["gamma_clock_digamma_tol"])
        and _bounded(clog.get("gamma_clock_beta_invariance_max_err"), c1["gamma_clock_beta_invariance_tol"])
    )
    h1_clog_stability = clog_sectors_ok and clk_ok

    # 4. Unitary Page curve, GSL, subadditivity/SSA, and KMS
    page_all_ok = True
    for w in c1["species_weights"]:
        pg = _get(page_map, f"W_{w}")
        if not isinstance(pg, dict):
            page_all_ok = False
            break
        traj = pg.get("trajectory")
        if not isinstance(traj, list) or len(traj) < 5:
            page_all_ok = False
            break
        gsl_steps = [
            traj[i + 1]["S_gen_coarse"] - traj[i]["S_gen_coarse"]
            for i in range(len(traj) - 1)
            if isinstance(traj[i], dict)
            and isinstance(traj[i + 1], dict)
            and _is_num(traj[i].get("S_gen_coarse"))
            and _is_num(traj[i + 1].get("S_gen_coarse"))
        ]
        qes_ok = all(
            isinstance(row, dict)
            and _is_num(row.get("S_rad"))
            and _is_num(row.get("S_QES_min_bound"))
            and row["S_rad"] >= -c1["page_endpoint_tol"]
            and row["S_rad"] <= row["S_QES_min_bound"] + c1["page_qes_tol"]
            and _bounded(row.get("global_norm_err"), c1["global_norm_tol"])
            for row in traj
        )
        ok = (
            len(gsl_steps) == len(traj) - 1
            and all(d > 0.0 for d in gsl_steps)
            and qes_ok
            and _is_num(pg.get("E_cav_0"))
            and _is_num(pg.get("E_max_BY"))
            and 0.0 <= pg["E_cav_0"] < pg["E_max_BY"]
            and _is_num(pg.get("G_q_min_eig"))
            and pg["G_q_min_eig"] >= c1["gq_min_eig_floor"]
            and _bounded(pg.get("G_q_unitarity_err"), c1["gq_unitarity_tol"])
            and _bounded(pg.get("S_rad_initial"), c1["page_endpoint_tol"])
            and _bounded(pg.get("S_rad_final"), c1["page_endpoint_tol"])
            and _is_num(pg.get("S_rad_peak"))
            and pg["S_rad_peak"] >= c1["page_peak_min_nats"]
            and _bounded(pg.get("max_schmidt_parity_err"), c1["schmidt_parity_tol"])
            and _bounded(pg.get("kms_modular_flow_err"), c1["kms_modular_flow_tol"])
        )
        page_all_ok = page_all_ok and ok

    cont_ok = (
        _bounded(cont_ii1.get("tr_Pi_minus_1_err"), c1["continuous_ii1_trace_tol"])
        and _is_num(cont_ii1.get("cooled_Delta_A_over_4Gh"))
        and cont_ii1["cooled_Delta_A_over_4Gh"] < 0.0
        and _pos(cont_ii1.get("cooled_Delta_S_gen"))
        and _bounded(cont_ii1.get("abs_err_GSL_vs_continuous_II1"), c1["continuous_ii1_gsl_tol"])
        and _bounded(cont_ii1.get("max_traciality_err"), c1["continuous_ii1_trace_tol"])
    )
    gluing_ok = (
        _bounded(gluing.get("decoupled_additivity_err"), c1["additivity_tol"])
        and _is_num(gluing.get("mutual_info_L_R"))
        and gluing["mutual_info_L_R"] >= c1["ssa_min_margin"]
        and _is_num(gluing.get("mutual_info_LS_R"))
        and gluing["mutual_info_LS_R"] >= c1["ssa_min_margin"]
        and _is_num(gluing.get("strong_subadditivity_margin"))
        and gluing["strong_subadditivity_margin"] >= c1["ssa_min_margin"]
        and _is_num(gluing.get("G_q_k4_min_eig"))
        and gluing["G_q_k4_min_eig"] >= c1["gq_min_eig_floor"]
        and _pos(gluing.get("T_glue_min_eig"))
    )
    h1_page_curve_gsl_ssa_kms = page_all_ok and cont_ok and gluing_ok

    return {
        "neg_ok": h1_neg_ok,
        "flags": {
            "h1_species_cell_and_area_law": h1_species_cell_and_area_law,
            "h1_clog_stability": h1_clog_stability,
            "h1_page_curve_gsl_ssa_kms": h1_page_curve_gsl_ssa_kms,
        },
    }


def _eval_h2(h2):
    c2 = DESIGN["h2"]
    soft = _get(h2, "soft_theorems")
    dsoft = _get(h2, "double_soft_bms")
    coll = _get(h2, "collinear_factorization")
    mass = _get(h2, "massive_regge_factorization")
    mreg = _get(h2, "multiregge")
    neg = _get(h2, "negative_control")
    if not all(isinstance(x, dict) for x in (soft, dsoft, coll, mass, mreg, neg)):
        return None

    # Negative control (fail-closed if broken)
    h2_neg_ok = (
        _is_num(neg.get("injected_soft_rel_err"))
        and neg["injected_soft_rel_err"] >= c2["neg_ctrl_min_soft_err"]
        and _is_num(neg.get("injected_min_residue_norm"))
        and neg["injected_min_residue_norm"] <= c2["neg_ctrl_max_residue_norm"]
    )

    # (a) Soft-graviton S^(0), S^(1) + Low/Weinberg soft-photon S_gam^(0)
    soft_ok = _bounded(soft.get("momentum_conservation_max_err"), c2["momentum_conservation_tol"])
    for sec in c2["sectors"]:
        for hel in c2["helicity_configs"]:
            entry = _get(soft, sec, hel)
            if not isinstance(entry, dict):
                soft_ok = False
                break
            if sec == "hh_g_psipsi":
                ok = (
                    _bounded(entry.get("soft_photon_s0_rel_err"), c2["soft_photon_rel_tol"])
                    and _bounded(entry.get("soft_graviton_s0_rel_err"), c2["soft_s0_rel_tol"])
                    and _bounded(entry.get("soft_graviton_s1_rel_err"), c2["soft_s1_rel_tol"])
                )
            else:
                ok = (
                    _bounded(entry.get("s0_rel_err"), c2["soft_s0_rel_tol"])
                    and _bounded(entry.get("s1_rel_err"), c2["soft_s1_rel_tol"])
                    and _bounded(entry.get("ref_spinor_independence_err"), c2["soft_s1_rel_tol"])
                )
            soft_ok = soft_ok and ok

    # (b) Consecutive double-soft BMS commutators + zero spurious double/contact poles
    dsoft_ok = (
        _bounded(dsoft.get("same_helicity_commutator_rel_err"), c2["double_soft_same_hel_tol"])
        and _bounded(dsoft.get("opposite_helicity_bms_rel_err"), c2["double_soft_opp_hel_bms_tol"])
        and _pos(abs(dsoft["opposite_helicity_bms_magnitude"]) if _is_num(dsoft.get("opposite_helicity_bms_magnitude")) else None)
        and _bounded(dsoft.get("spurious_double_pole_max_residual"), c2["spurious_double_pole_tol"])
        and _bounded(dsoft.get("spurious_contact_pole_max_residual"), c2["spurious_contact_pole_tol"])
        and _bounded(dsoft.get("cinf_vs_gr_bms_shift_max"), c2["double_soft_opp_hel_bms_tol"])
    )

    # (c) Collinear & massive C^infty Regge threshold factorization
    coll_ok = True
    for sec in c2["sectors"]:
        for hel in c2["helicity_configs"]:
            entry = _get(coll, sec, hel)
            if not isinstance(entry, dict) or not _bounded(entry.get("collinear_rel_err"), c2["collinear_rel_tol"]):
                coll_ok = False
    mass_levels = mass.get("levels")
    mass_ok = (
        isinstance(mass_levels, list)
        and [r.get("n") for r in mass_levels if isinstance(r, dict)] == c2["massive_levels"]
        and _is_num(mass.get("cinf_edge_probe_val"))
        and 0.0 <= mass["cinf_edge_probe_val"] <= c2["massive_cinf_edge_tol"]
        and all(
            _bounded(r.get("soft_residue_match_max_rel_err"), c2["massive_residue_soft_rel_tol"])
            and _bounded(r.get("spurious_double_pole_err"), c2["spurious_double_pole_tol"])
            and _is_num(r.get("min_pw_residue_norm"))
            and r["min_pw_residue_norm"] >= c2["massive_min_norm_tol"]
            and _pos(r.get("leading_pw_residue_norm"))
            for r in mass_levels
        )
    )
    h2_collinear_and_massive = coll_ok and mass_ok

    # (d) Multi-Regge high-energy growth exponent < 2 across all 4 sectors
    mreg_ok = True
    for sec in c2["sectors"]:
        for hel in c2["helicity_configs"]:
            entry = _get(mreg, sec, hel)
            if not isinstance(entry, dict):
                mreg_ok = False
                break
            exp_val = entry.get("cinf_regge_exponent")
            gr_val = entry.get("gr_tree_exponent")
            if not (_is_num(exp_val) and exp_val <= c2["multiregge_exponent_max"] and _is_num(gr_val)):
                mreg_ok = False

    return {
        "neg_ok": h2_neg_ok,
        "flags": {
            "h2_soft_theorems": soft_ok,
            "h2_double_soft_bms": dsoft_ok,
            "h2_collinear_and_massive_factorization": h2_collinear_and_massive,
            "h2_multiregge_bounded": mreg_ok,
        },
    }


def _eval_h3(h3):
    c3 = DESIGN["h3"]
    rows = _get(h3, "ledgers")
    if not isinstance(rows, dict):
        return None
    tol = c3["scaling_rel_tol"]
    anchor = CONST["lambda_sp_292_anchor_GeV"]
    all_ok = True
    for w in DESIGN["h1"]["species_weights"]:
        row = _get(rows, f"W_{w}")
        if not isinstance(row, dict):
            all_ok = False
            break
        lam = anchor * math.sqrt(CONST["W_sm48"] / float(w))
        lam_mp = lam / MP_GEV
        ell_uv_mp_inv = 1.0 / lam_mp
        a_cell = 8.0 * math.pi / (lam_mp * lam_mp)
        a_min = 4.0 * math.pi * a_cell
        s_bh = 0.25 * a_min
        sqs_uv = 4.0 * math.pi / lam_mp
        ok = (
            row.get("W") == w
            and _near(row.get("lambda_sp_GeV"), lam, rel=tol)
            and M_SMG_GEV < row["lambda_sp_GeV"] < MP_GEV / 2.0
            and _near(row.get("ell_UV_M_P_inv"), ell_uv_mp_inv, rel=tol)
            and _near(row.get("a_cell_planck"), a_cell, rel=tol)
            and _near(row.get("A_min_planck"), a_min, rel=tol)
            and _is_int(row.get("N_cells_at_A_min"))
            and row["N_cells_at_A_min"] >= 12
            and _near(row.get("S_BH_at_A_min"), s_bh, rel=tol)
            and _pos(row.get("t_evap_planck"))
            and _pos(row.get("t_Page_half_entropy_planck"))
            and _near(
                row["t_Page_half_entropy_planck"] / row["t_evap_planck"],
                c3["page_half_entropy_fraction"],
                rel=c3["page_fraction_tol"],
            )
            and _pos(row.get("t_Page_thermal_planck"))
            and 0.4 * row["t_evap_planck"] < row["t_Page_thermal_planck"] < row["t_Page_half_entropy_planck"]
            and _near(row.get("sqrt_s_Rs_eq_ell_UV_M_P"), sqs_uv, rel=tol)
            and _pos(row.get("sqrt_s_BH_onset_M_P"))
            and row["sqrt_s_BH_onset_M_P"] > row["sqrt_s_Rs_eq_ell_UV_M_P"]
            and row["sqrt_s_BH_onset_M_P"] > c3["min_transplanckian_onset_mp"]
            and _bounded(row.get("onset_bisection_residual"), 1e-10)
        )
        all_ok = all_ok and ok

    r292 = _get(rows, "W_292")
    r411 = _get(rows, "W_411")
    ratios_ok = (
        isinstance(r292, dict)
        and isinstance(r411, dict)
        and _pos(r292.get("lambda_sp_GeV"))
        and _pos(r411.get("lambda_sp_GeV"))
        and _near(r411["lambda_sp_GeV"] / r292["lambda_sp_GeV"], math.sqrt(292.0 / 411.0), rel=tol)
        and _pos(r292.get("A_min_planck"))
        and _pos(r411.get("A_min_planck"))
        and _near(r411["A_min_planck"] / r292["A_min_planck"], 411.0 / 292.0, rel=tol)
    )
    return {"flags": {"h3_unified_scale_ledger": all_ok and ratios_ok}}


def evaluate(h1, h2, h3):
    """Evaluate measured H1, H2, H3 artifacts to one of the four frozen verdicts."""
    if not (isinstance(h1, dict) and isinstance(h2, dict) and isinstance(h3, dict)):
        return {"verdict": "INVALID_FAIL_CLOSED", "flags": {}, "failed": ["schema_invalid"]}
    if not (_all_finite(h1) and _all_finite(h2) and _all_finite(h3)):
        return {"verdict": "INVALID_FAIL_CLOSED", "flags": {}, "failed": ["nonfinite_input"]}
    if not _check_scope_custody(h1, h2, h3):
        return {"verdict": "INVALID_FAIL_CLOSED", "flags": {}, "failed": ["scope_custody_violated"]}

    r1 = _eval_h1(h1)
    r2 = _eval_h2(h2)
    r3 = _eval_h3(h3)
    if r1 is None or r2 is None or r3 is None:
        return {"verdict": "INVALID_FAIL_CLOSED", "flags": {}, "failed": ["missing_required_section"]}

    flags = {}
    flags.update(r1["flags"])
    flags["h1_negative_controls"] = r1["neg_ok"]
    flags.update(r2["flags"])
    flags["h2_negative_control"] = r2["neg_ok"]
    flags.update(r3["flags"])

    failed = [name for name, passed in flags.items() if not passed]

    if not (r1["neg_ok"] and r2["neg_ok"]):
        return {"verdict": "INVALID_FAIL_CLOSED", "flags": flags, "failed": failed}

    p1_ok = all(r1["flags"].values())
    p2_ok = all(r2["flags"].values())
    p3_ok = all(r3["flags"].values())

    if p1_ok and p2_ok and p3_ok:
        label = "HORIZON_PAGE_5PT_BRIDGE_VERIFIED"
    elif p1_ok or p2_ok or (p3_ok and (flags["h1_page_curve_gsl_ssa_kms"] or flags["h2_soft_theorems"])):
        label = "PARTIAL_HORIZON_PAGE_5PT_BRIDGE"
    else:
        label = "OBSTRUCTED_HORIZON_PAGE_5PT_BRIDGE"

    return {"verdict": label, "flags": flags, "failed": failed}
