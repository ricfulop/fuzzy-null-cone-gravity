"""Frozen synthetic control tests for Wave 50 Track 3A verdict reducer."""
from copy import deepcopy
import importlib.util
import math
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location(
    "wave50_track3a_verdict", Path(__file__).resolve().parents[1] / "verdict.py"
)
verdict = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verdict)


def _clean_guard():
    return {
        "paper1_paper2_regulators_equated": False,
        "regulators_identified_with_k": False,
        "full_4d_qg_consistency_claimed": False,
    }


@pytest.fixture
def evidence():
    const = verdict.CONST
    mp_gev = const["M_P_GeV"]
    anchor = const["lambda_sp_292_anchor_GeV"]
    ln2 = math.log(2.0)

    species_sectors = {}
    clog_block = {
        "gamma_clock_digamma_max_err": 5e-4,
        "gamma_clock_beta_invariance_max_err": 2e-4,
    }
    page_by_species = {}
    neg_h1 = {"naive_metric_re_p0_min_eig": -0.0774}
    ledgers = {}

    for w in (292, 411):
        lam = anchor * math.sqrt(292.0 / w)
        lam_mp = lam / mp_gev
        ell_uv = 1.0 / lam_mp
        a_cell = 8.0 * math.pi / (lam_mp * lam_mp)
        a_min = 4.0 * math.pi * a_cell
        nf = 48 if w == 292 else 84
        key = f"W_{w}"
        species_sectors[key] = {
            "W": w,
            "lambda_sp_GeV": lam,
            "a_cell_planck": a_cell,
            "A_min_planck": a_min,
            "headroom_vs_200ln2": a_cell / (200.0 * ln2),
            "headroom_vs_sector_bound": a_cell / (4.0 * (nf + 2) * ln2),
            "bh_area_law_top_rel_err": 1e-5,
            "finite_area_alpha_residual": 0.00435,
        }
        clog_block[key] = {
            "c_log_gc_ii1": -1.502,
            "c_log_mc_fixed_n": -2.002,
            "s_over_sbh_top": 0.99995,
        }
        traj = []
        for m in range(9):
            s_bh = (8 - m) * ln2
            s_rc = m * ln2
            s_qes = min(s_bh, s_rc)
            s_rad = 0.0 if m in (0, 8) else max(0.0, s_qes - 0.5)
            traj.append({
                "step": m,
                "S_rad": s_rad,
                "S_QES_min_bound": s_qes,
                "S_gen_coarse": s_bh + 1.35 * s_rc,
                "global_norm_err": 1e-15,
            })
        page_by_species[key] = {
            "E_cav_0": 7.6,
            "E_max_BY": const["E_max_BY"],
            "G_q_min_eig": 0.6172,
            "G_q_unitarity_err": 5e-14,
            "S_rad_initial": 1e-16,
            "S_rad_peak": 2.20,
            "S_rad_final": 4e-16,
            "max_schmidt_parity_err": 1e-15,
            "kms_modular_flow_err": 2e-15,
            "trajectory": traj,
        }
        neg_h1[key] = {"hawking_nonunitary_final_nats": 8.0 * ln2}
        t_evap = 1e14 * (w / 292.0) ** 3
        ledgers[key] = {
            "W": w,
            "lambda_sp_GeV": lam,
            "ell_UV_M_P_inv": ell_uv,
            "a_cell_planck": a_cell,
            "A_min_planck": a_min,
            "N_cells_at_A_min": 16,
            "S_BH_at_A_min": 0.25 * a_min,
            "t_evap_planck": t_evap,
            "t_Page_half_entropy_planck": t_evap * (1.0 - 2.0 ** (-1.5)),
            "t_Page_thermal_planck": t_evap * 0.54,
            "sqrt_s_Rs_eq_ell_UV_M_P": 4.0 * math.pi / lam_mp,
            "sqrt_s_BH_onset_M_P": 35000.0 * (292.0 / w) ** (-0.5),
            "onset_bisection_residual": 1e-14,
        }

    h1 = {
        "scope_guard": _clean_guard(),
        "species_sectors": species_sectors,
        "principal3d_high_area": {
            "sparse_vs_dense_max_err": 1e-14,
            "high_area_rungs": [
                {
                    "area": a,
                    "ir_hermiticity_max": 5e-16,
                    "single_ir_comm_defect": 1e-10,
                    "two_ir_comm_defect": 3e-10,
                    "single_subdominance_ratio": 1e-4,
                    "two_subdominance_ratio": 3e-4,
                    "uv_edge_full_comm_norm": 220.0 + idx * 20.0,
                }
                for idx, a in enumerate(verdict.DESIGN["h1"]["p3d_high_areas_planck"])
            ],
        },
        "theorem_a_boundary": {
            "identity_residual_max": 2e-15,
            "min_d_over_l": 1.89,
            "uv_edge_norm_low": 28.4375,
            "uv_edge_norm_high": 240.0,
            "top_shell_weight_min": 0.95,
        },
        "c_log_analysis": clog_block,
        "page_curve_by_species": page_by_species,
        "continuous_ii1_gsl": {
            "tr_Pi_minus_1_err": 1e-15,
            "cooled_Delta_A_over_4Gh": -0.23,
            "cooled_Delta_S_gen": 0.065,
            "abs_err_GSL_vs_continuous_II1": 2e-14,
            "max_traciality_err": 1e-16,
        },
        "tripartite_gluing_ssa": {
            "decoupled_additivity_err": 0.0,
            "mutual_info_L_R": 8e-4,
            "mutual_info_LS_R": 9e-4,
            "strong_subadditivity_margin": 8e-4,
            "G_q_k4_min_eig": 0.6172,
            "T_glue_min_eig": 1e-12,
        },
        "negative_controls": neg_h1,
    }

    soft_block = {"momentum_conservation_max_err": 0.0}
    coll_block = {}
    mreg_block = {}
    for sec in verdict.DESIGN["h2"]["sectors"]:
        soft_block[sec] = {}
        coll_block[sec] = {}
        mreg_block[sec] = {}
        for hel in verdict.DESIGN["h2"]["helicity_configs"]:
            if sec == "hh_g_psipsi":
                soft_block[sec][hel] = {
                    "soft_photon_s0_rel_err": 1e-15,
                    "soft_graviton_s0_rel_err": 1e-15,
                    "soft_graviton_s1_rel_err": 1e-14,
                }
            else:
                soft_block[sec][hel] = {
                    "s0_rel_err": 1e-15,
                    "s1_rel_err": 1e-14,
                    "ref_spinor_independence_err": 1e-15,
                }
            coll_block[sec][hel] = {"collinear_rel_err": 1e-14}
            mreg_block[sec][hel] = {"cinf_regge_exponent": 1.55, "gr_tree_exponent": 2.0}

    h2 = {
        "scope_guard": _clean_guard(),
        "soft_theorems": soft_block,
        "double_soft_bms": {
            "same_helicity_commutator_rel_err": 1e-14,
            "opposite_helicity_bms_rel_err": 1e-14,
            "opposite_helicity_bms_magnitude": 0.2005,
            "spurious_double_pole_max_residual": 1e-15,
            "spurious_contact_pole_max_residual": 1e-15,
            "cinf_vs_gr_bms_shift_max": 1e-15,
        },
        "collinear_factorization": coll_block,
        "massive_regge_factorization": {
            "cinf_edge_probe_val": 1e-150,
            "levels": [
                {
                    "n": n,
                    "soft_residue_match_max_rel_err": 1e-14,
                    "spurious_double_pole_err": 1e-15,
                    "min_pw_residue_norm": 0.0,
                    "leading_pw_residue_norm": 0.5 / n,
                }
                for n in (1, 2, 3)
            ],
        },
        "multiregge": mreg_block,
        "negative_control": {
            "injected_soft_rel_err": 2.0,
            "injected_min_residue_norm": -0.25,
        },
    }

    h3 = {
        "scope_guard": _clean_guard(),
        "ledgers": ledgers,
    }
    return h1, h2, h3


def test_full_verified(evidence):
    res = verdict.evaluate(*evidence)
    assert res["verdict"] == "HORIZON_PAGE_5PT_BRIDGE_VERIFIED"
    assert res["failed"] == []


def test_partial_when_one_pillar_fails(evidence):
    h1, h2, h3 = evidence
    h2["multiregge"]["hhhhh"]["mhv"]["cinf_regge_exponent"] = 2.05
    res = verdict.evaluate(h1, h2, h3)
    assert res["verdict"] == "PARTIAL_HORIZON_PAGE_5PT_BRIDGE"
    assert res["failed"] == ["h2_multiregge_bounded"]


def test_partial_when_h1_clog_drifts(evidence):
    h1, h2, h3 = evidence
    h1["c_log_analysis"]["W_411"]["c_log_gc_ii1"] = -1.25
    res = verdict.evaluate(h1, h2, h3)
    assert res["verdict"] == "PARTIAL_HORIZON_PAGE_5PT_BRIDGE"
    assert res["failed"] == ["h1_clog_stability"]


def test_obstructed_when_both_bridges_fail(evidence):
    h1, h2, h3 = evidence
    h1["page_curve_by_species"]["W_411"]["S_rad_final"] = 1.0
    h2["soft_theorems"]["hhhhh"]["mhv"]["s1_rel_err"] = 1e-3
    res = verdict.evaluate(h1, h2, h3)
    assert res["verdict"] == "OBSTRUCTED_HORIZON_PAGE_5PT_BRIDGE"
    assert "h1_page_curve_gsl_ssa_kms" in res["failed"]
    assert "h2_soft_theorems" in res["failed"]


@pytest.mark.parametrize(
    ("block_idx", "path", "value"),
    [
        (0, ("negative_controls", "W_411", "hawking_nonunitary_final_nats"), 0.01),
        (0, ("negative_controls", "naive_metric_re_p0_min_eig"), 0.1),
        (1, ("negative_control", "injected_soft_rel_err"), 1e-6),
        (1, ("negative_control", "injected_min_residue_norm"), 0.05),
        (0, ("scope_guard", "paper1_paper2_regulators_equated"), True),
        (1, ("scope_guard", "regulators_identified_with_k"), True),
        (2, ("scope_guard", "full_4d_qg_consistency_claimed"), True),
        (0, ("theorem_a_boundary", "identity_residual_max"), float("nan")),
        (1, ("double_soft_bms", "opposite_helicity_bms_rel_err"), float("inf")),
    ],
)
def test_invalid_fail_closed(evidence, block_idx, path, value):
    target = evidence[block_idx]
    for k in path[:-1]:
        target = target[k]
    target[path[-1]] = value
    res = verdict.evaluate(*evidence)
    assert res["verdict"] == "INVALID_FAIL_CLOSED"


def test_invalid_missing_section(evidence):
    h1, h2, h3 = deepcopy(evidence)
    del h2["double_soft_bms"]
    res = verdict.evaluate(h1, h2, h3)
    assert res["verdict"] == "INVALID_FAIL_CLOSED"


@pytest.mark.parametrize(
    ("block_idx", "path", "value", "flag"),
    [
        (0, ("species_sectors", "W_411", "headroom_vs_200ln2"), 10.0, "h1_species_cell_and_area_law"),
        (0, ("principal3d_high_area", "high_area_rungs", 0, "two_subdominance_ratio"), 0.5, "h1_species_cell_and_area_law"),
        (0, ("theorem_a_boundary", "min_d_over_l"), 0.5, "h1_species_cell_and_area_law"),
        (0, ("c_log_analysis", "gamma_clock_digamma_max_err"), 0.05, "h1_clog_stability"),
        (0, ("page_curve_by_species", "W_292", "S_rad_final"), 0.5, "h1_page_curve_gsl_ssa_kms"),
        (0, ("page_curve_by_species", "W_411", "kms_modular_flow_err"), 1e-6, "h1_page_curve_gsl_ssa_kms"),
        (0, ("tripartite_gluing_ssa", "strong_subadditivity_margin"), -1e-4, "h1_page_curve_gsl_ssa_kms"),
        (0, ("continuous_ii1_gsl", "cooled_Delta_S_gen"), -0.01, "h1_page_curve_gsl_ssa_kms"),
        (1, ("soft_theorems", "hh_g_psipsi", "split", "soft_photon_s0_rel_err"), 1e-6, "h2_soft_theorems"),
        (1, ("double_soft_bms", "spurious_double_pole_max_residual"), 1e-6, "h2_double_soft_bms"),
        (1, ("double_soft_bms", "opposite_helicity_bms_rel_err"), 1e-6, "h2_double_soft_bms"),
        (1, ("collinear_factorization", "hhh_psipsi", "mhv", "collinear_rel_err"), 1e-6, "h2_collinear_and_massive_factorization"),
        (1, ("massive_regge_factorization", "levels", 1, "min_pw_residue_norm"), -1e-4, "h2_collinear_and_massive_factorization"),
        (1, ("massive_regge_factorization", "cinf_edge_probe_val"), 1e-5, "h2_collinear_and_massive_factorization"),
        (2, ("ledgers", "W_411", "sqrt_s_BH_onset_M_P"), 10.0, "h3_unified_scale_ledger"),
        (2, ("ledgers", "W_292", "t_Page_half_entropy_planck"), 1.0, "h3_unified_scale_ledger"),
    ],
)
def test_individual_flag_rejections(evidence, block_idx, path, value, flag):
    target = evidence[block_idx]
    for k in path[:-1]:
        target = target[k]
    target[path[-1]] = value
    res = verdict.evaluate(*evidence)
    assert flag in res["failed"]
    assert res["verdict"] != "HORIZON_PAGE_5PT_BRIDGE_VERIFIED"
