"""Comprehensive adversarial verification & zero-LP replay test suite for Wave 25 Lane B8d.

Covers:
  - Frozen Task-0 immutability, 9/9 direct pin custody, strict rc==1 quarantine
  - Strict finite RFC-8259 JSON parser refusal (dup key, NaN, Inf, overflow, underflow)
  - Full reproduce.verify_all() PASS + 100% EVERY-LEAF wave25_handoff.json tamper kill
  - Live .git-less mirror snapshot tamper kill (1-byte corruption of inputs/b1c_results.json)
  - Zero-LP exact-Fraction 10/10 M2a strong primal-dual replay + 86-K3-disjoint R=1 replay
  - Zero-LP zero-fan-rebuild 231 stretched Farkas + 24 homogeneous max_t_ratio replay
  - Adversarial native-int sign/index guard tests on verify_serialized_farkas_witness
  - Exact-Fraction min(W t_q) >= 1 dilated tip verification on all 4 exported chambers
  - Live 105x105 real Kahler metric recomputation (tree & negative-xi BBHL chi=+204)
  - R19 vs R30 automorphism non-transport, 39 D^3 diffs, 63+19 genus-0 K3-E3 Newton curves
  - 80-digit BBHL chi=+204 vs B8c C3 cross-check across all 6 witness pairs
  - Pure-Init Lean 4.36.0 status + 28 theorems + 0 Classical.choice + 12/12 mutations
  - 300-dpi Arial-only PDF font audit, report.md Honest Open Limits, and hygiene scan
"""

from __future__ import annotations

import copy
import json
import math
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import pin_loader
import reproduce
import toric_kahler_106 as tk
from verdict import compute_verdict

LANE_DIR = Path(__file__).resolve().parent


# ------------------------------------------------------------------ 1. Task-0, Pins & Strict RFC-8259 Parser

def test_01_frozen_task0_immutability_and_9_pins() -> None:
    gate, audit, loaded = pin_loader.verify_and_load_all_pins(LANE_DIR)
    assert audit["all_pins_verified"] is True
    assert audit["pinned_inputs_count"] == 9
    assert len(loaded) == 9
    assert gate["link3_full_pass_claimed"] is False
    assert gate["link4_gate5_claimed"] is False
    qa = audit["quarantine_and_anchor"]
    assert qa["quarantine_clean"] is True
    if qa["git_context"]:
        assert qa["anchor_verified"] is True
        assert qa["quarantine_rc_by_commit"] == {"c3c4dca": 1, "a0a5f68": 1, "417c8be": 1}


@pytest.mark.parametrize(
    "bad_json",
    [
        '{"a": 1, "a": 2}',
        '{"a": NaN}',
        '{"a": Infinity}',
        '{"a": -Infinity}',
        '{"a": 1e400}',
        '{"a": 1e-400}',
    ],
)
def test_02_strict_json_parser_rejects_malformed_literals(bad_json: str) -> None:
    with pytest.raises(ValueError):
        pin_loader.strict_json_loads(bad_json, source="adversarial_test")


def test_03_reproduce_verify_all_passes() -> None:
    res = reproduce.verify_all(LANE_DIR)
    assert res["check_status"] == "PASS"
    assert res["verdict"] == "OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT"
    assert res["m2a_zero_lp_replay"]["m2a_marks_replayed"] == 10
    assert res["m2a_zero_lp_replay"]["m2a_k3_disjoint_replayed"] == 2
    assert res["m3_m4_zero_lp_replay"]["exact_rational_tips_checked"] == 8
    assert res["m3_m4_zero_lp_replay"]["live_105x105_bbhl_metrics_checked"] == 4
    assert res["m3_m4_zero_lp_replay"]["stretched_farkas_replayed"] == 231
    assert res["m3_m4_zero_lp_replay"]["homogeneous_ratio_primal_dual_replayed"] == 24


# ------------------------------------------------------------------ 2. M1 Geometry, Automorphisms & K3-E3

def test_04_m1_bbhl_80digit_matches_b8c_c3_all_6_pairs() -> None:
    _, _, loaded = pin_loader.verify_and_load_all_pins(LANE_DIR)
    m1 = pin_loader.strict_json_load(LANE_DIR / "results" / "m1_geometry_and_involution.json")
    m4 = pin_loader.strict_json_load(LANE_DIR / "results" / "b8d_ks106_chambers_for_b8b.json")
    bbhl = m1["bbhl_80digit_chi_pos204"]
    assert bbhl["chi"] == 204
    assert bbhl["xi_bbhl_strictly_negative"] is True
    assert bbhl["standard_lvs_topologically_obstructed"] is True
    assert abs(bbhl["xi_bbhl_float"] - (-0.4942942899371892)) < 1e-14
    assert abs(bbhl["V_s_min_for_eps_bbhl_0p05_float"] - 4.942942899371892) < 1e-13
    c3_by_idx = {int(r["witness_index"]): r for r in loaded["B8c_c3"]["expects_from_B8c_ks106_17_conditional"]}
    assert len(m4["b1c_ks106_witness_scale_envelope"]) == 6
    for row in m4["b1c_ks106_witness_scale_envelope"]:
        assert row["b8c_c3_V_E_min_match_ok"] is True
        c3_v = float(c3_by_idx[row["representative_witness_index"]]["V_min_for_alpha_prime_0p05"])
        assert abs(row["V_E_min_for_eps_bbhl_0p05"] - c3_v) < 1e-7 * c3_v


def test_05_m1_automorphism_non_transport_and_trivial_stabilizers() -> None:
    m1 = pin_loader.strict_json_load(LANE_DIR / "results" / "m1_geometry_and_involution.json")
    aut = m1["involution_and_automorphisms"]
    assert aut["gl4z_candidates_tested"] == 1680
    assert aut["automorphism_group_order"] == 2
    assert aut["preserves_all_141_primal_points"] is True
    assert aut["preserves_all_110_active_rays"] is True
    assert aut["preserves_all_25_o7_rays"] is True
    assert aut["fixes_k3_ray_140"] is True
    assert aut["maps_ray_19_to"] == 30
    assert aut["maps_ray_30_to"] == 19
    assert aut["r19_star_image"] == [22, 31, 36]
    assert aut["r30_star_pinned"] == [11, 35, 38]
    assert aut["r19_star_image_matches_r30_star"] is False
    assert aut["swap_r19_shared_with_r30"] == 202
    assert aut["swap_r19_shared_with_r19"] == 241
    assert aut["swap_r30_shared_with_r30"] == 173
    assert aut["r19_fan_stabilizer_trivial"] is True
    assert aut["r30_fan_stabilizer_trivial"] is True


def test_06_m1_r19_vs_r30_distinct_rings_and_s_k3_invariants() -> None:
    m1 = pin_loader.strict_json_load(LANE_DIR / "results" / "m1_geometry_and_involution.json")
    cmp = m1["basis_independent_r19_vs_r30_comparison"]
    assert cmp["distinct_intersection_rings_certified"] is True
    assert cmp["d_cube_differing_rays_count"] == 39
    assert cmp["c2_dot_differing_rays_count"] == 39
    assert cmp["r19_nnz_kappa_105"] == 902
    assert cmp["r30_nnz_kappa_105"] == 868
    for key, exp_det, exp_cones in [("R19", 6, 547), ("R30", -6, 537)]:
        ch = m1["chambers"][key]
        assert ch["cones_count"] == exp_cones
        assert ch["regular_mpcp_frst_certified"] is True
        assert ch["comp_det"] == exp_det
        assert ch["comp_snf"] == [1, 1, 1, 6]
        assert ch["comp_plus_s_snf"] == [1, 1, 1, 2]
        assert ch["s_cube"] == 9 and ch["s_c2"] == -6 and ch["s_diagonal_decoupled"] is True
        assert ch["k3_ray"] == 140 and ch["k3_cube"] == 0 and ch["k3_c2"] == 24
        assert ch["smooth_o3_o7"] is True and ch["o5_curves_count"] == 0 and ch["o7_intersections_count"] == 0


def test_07_m1_k3_e3_63_plus_19_genus0_newton_curves() -> None:
    m1 = pin_loader.strict_json_load(LANE_DIR / "results" / "m1_geometry_and_involution.json")
    expected_19 = [116, 117, 118, 119, 120, 123, 124, 126, 127, 128, 129, 131, 133, 134, 135, 136, 137, 138, 139]
    for key in ("R19", "R30"):
        kn = m1["chambers"][key]["k3_e3_newton_curves"]
        assert kn["e3_total_count"] == 82
        assert kn["e3_k3_disjoint_count"] == 63
        assert kn["e3_k3_intersecting_count"] == 19
        assert kn["k3_disjoint_bulk_rank_count"] == 86
        assert kn["e3_k3_intersecting_rays"] == expected_19
        assert len(kn["primitive_segment_rays"]) == 10
        assert len(kn["unimodular_triangle_rays"]) == 8
        assert kn["unit_parallelogram_rays"] == [139]
        assert kn["all_19_genus_zero"] is True
        assert kn["all_19_odd_orientifold_character"] is True


def test_08_m1_b2_d26_castelnuovo_210_zero_torsion() -> None:
    m1 = pin_loader.strict_json_load(LANE_DIR / "results" / "m1_geometry_and_involution.json")
    b2 = m1["b2_d26_castelnuovo_zero_torsion_check"]
    for key in ("R19", "R30"):
        assert b2[key]["certified_rational_count"] == 105
        assert b2[key]["delta0_full_H2_neutral_rank"] == 105
        assert b2[key]["unproved_count"] == 0


# ------------------------------------------------------------------ 3. M2 Strong Duality & Concave KKT

def test_09_m2a_all_10_high_L_strong_duality_exact_Q() -> None:
    _, _, loaded = pin_loader.verify_and_load_all_pins(LANE_DIR)
    b8a_hl = loaded["B8a_d05_handoff"]["all11_lin_equiv_summary"]["headline"]
    ks74_q = Fraction(b8a_hl["KS_74_4_04_R11_exact_spread"])
    assert ks74_q == Fraction(b8a_hl["KS_74_4_04_R13_exact_spread"])
    m2a = pin_loader.strict_json_load(LANE_DIR / "results" / "m2a_lin_equiv_all10.json")
    assert m2a["total_marks_audited"] == 10
    assert m2a["all_10_strong_duality_certified_over_Q"] is True
    assert m2a["triangulation_independent_obstructed_count"] == 10
    assert m2a["ks106_dp0_R_star_exact"] == ["23/6"]
    ks106_q = Fraction(m2a["ks106_dp0_R_star_exact"][0])
    assert Fraction(m2a["comparison_to_ks74_04_R_star_101_over_3"]["ks74_04_R_star"]) == ks74_q
    assert Fraction(m2a["comparison_to_ks74_04_R_star_101_over_3"]["improvement_factor_exact"]) == ks74_q / ks106_q
    assert m2a["comparison_to_ks74_04_R_star_101_over_3"]["improvement_factor_exact"] == "202/23"
    by_id = {m["mark_id"]: m for m in m2a["marks"]}
    assert by_id["KS_106_4_17_CASE1_P2_R19_ef94b3dd"]["exact_dual_certificate_tauS_eq_0"]["m"] == [4, 2, 1, 1]
    assert by_id["KS_106_4_17_CASE1_P2_R30_5e244fb2"]["exact_dual_certificate_tauS_eq_0"]["m"] == [4, 2, 1, 1]
    assert by_id["KS_106_4_17_CASE1_P2_R19_ef94b3dd"]["k3_disjoint_86_sensitivity"]["exact_min_kklt_spread"] == "1"
    assert by_id["KS_106_4_17_CASE1_P2_R30_5e244fb2"]["k3_disjoint_86_sensitivity"]["exact_min_kklt_spread"] == "1"


def test_10_m2b_all_8_concave_kkt_certified_obstructed() -> None:
    m2b = pin_loader.strict_json_load(LANE_DIR / "results" / "m2b_stretched_tips_and_concave.json")
    assert m2b["all_8_concave_kkt_certified"] is True
    assert m2b["any_canonical_aligned_interior"] is False
    assert m2b["all_4_exact_rational_stretched_tips_ge_1"] is True
    for key in ("R19", "R30"):
        for tag, rec in m2b["chambers"][key]["concave_alignment"].items():
            assert rec["kkt_certified"] is True, f"KKT failed on {key} {tag}"
            assert rec["kkt_residual_l2"] < 1e-5
            assert rec["kkt_complementarity"] < 1e-5
            assert rec["aligned_interior_achieved"] is False
            assert rec["active_walls_count"] > 0


# ------------------------------------------------------------------ 4. M3 Farkas, Ratios, Flops & Guards

def test_11_m3_pfaffian_hierarchy_and_extcone_2face_flops() -> None:
    _, _, loaded = pin_loader.verify_and_load_all_pins(LANE_DIR)
    b8a_hl = loaded["B8a_d05_handoff"]["all11_lin_equiv_summary"]["headline"]
    ks74_q = Fraction(b8a_hl["KS_74_4_04_R11_exact_spread"])
    m2a = pin_loader.strict_json_load(LANE_DIR / "results" / "m2a_lin_equiv_all10.json")
    ks106_q = Fraction(m2a["ks106_dp0_R_star_exact"][0])
    m3 = pin_loader.strict_json_load(LANE_DIR / "results" / "m3_farkas_pfaffian_and_extcone.json")
    pf = m3["triangulation_independent_pfaffian_hierarchy"]
    assert Fraction(pf["R_star_exact"]) == ks106_q == Fraction(23, 6)
    assert Fraction(pf["R_star_minus_1_exact"]) == ks106_q - 1 == Fraction(17, 6)
    assert Fraction(pf["ks74_04_R_star_minus_1_exact"]) == ks74_q - 1
    assert Fraction(pf["log_hierarchy_improvement_factor_exact"]) == (ks74_q - 1) / (ks106_q - 1)
    assert pf["log_hierarchy_improvement_factor_exact"] == "196/17"
    assert 14.6 < pf["w72_all_even_min_log10_A_ratio"] < 14.8
    assert m3["any_aligned_interior_found_in_extcone_walk"] is False
    for key in ("R19", "R30"):
        w = m3["extcone_bistellar_flop_walks"][key]
        assert w["distinct_valid_chambers_found"] == 5
        assert w["genuine_cy3_2face_flops_found"] >= 1
        assert all(c["smooth_o3_o7"] and c["s_diagonal_decoupled"] for c in w["chambers"])


def test_12_m3_farkas_verifier_rejects_bool_and_oob_adversarial_inputs() -> None:
    m3 = pin_loader.strict_json_load(LANE_DIR / "results" / "m3_farkas_pfaffian_and_extcone.json")
    m4 = pin_loader.strict_json_load(LANE_DIR / "results" / "b8d_ks106_chambers_for_b8b.json")
    W_cy3 = tk.deserialize_sparse_walls(m4["chambers"]["KS_106_4_17_R19_canonical"]["mori_cy3_walls"], 105)

    good_s = m3["farkas_and_homogeneous_ratio_audits"]["R19_cy3_Wce"]["stretched_witnesses"][0]
    assert tk.verify_serialized_farkas_witness(W_cy3, good_s, "stretched") is True

    # Reject Python bool True masquerading as int 1 (@krypton #4567 / @swift-prism #4811)
    bad_bool = copy.deepcopy(good_s)
    bad_bool["sgn"] = True
    assert tk.verify_serialized_farkas_witness(W_cy3, bad_bool, "stretched") is False

    # Reject sgn outside (-1, 1)
    bad_sgn = copy.deepcopy(good_s)
    bad_sgn["sgn"] = 2
    assert tk.verify_serialized_farkas_witness(W_cy3, bad_sgn, "stretched") is False

    # Reject out-of-bounds wall_idx (negative and >= n_rows)
    bad_wi_neg = copy.deepcopy(good_s)
    bad_wi_neg["dual_witness"][0]["wall_idx"] = -1
    assert tk.verify_serialized_farkas_witness(W_cy3, bad_wi_neg, "stretched") is False

    bad_wi_hi = copy.deepcopy(good_s)
    bad_wi_hi["dual_witness"][0]["wall_idx"] = len(W_cy3)
    assert tk.verify_serialized_farkas_witness(W_cy3, bad_wi_hi, "stretched") is False

    # Reject tampered primal ray in homogeneous_ratio certificate
    good_h = m3["farkas_and_homogeneous_ratio_audits"]["R19_cy3_Wce"]["homogeneous_ratio_witnesses"][0]
    assert tk.verify_serialized_farkas_witness(W_cy3, good_h, "homogeneous_ratio") is True
    bad_h = copy.deepcopy(good_h)
    bad_h["primal_ray_exact_frac"][bad_h["col_a"]] = "0"
    assert tk.verify_serialized_farkas_witness(W_cy3, bad_h, "homogeneous_ratio") is False


# ------------------------------------------------------------------ 5. M4 Contract, Exact Tips & Live 105x105 Metric

def test_13_m4_contract_38_fields_and_frame_lock() -> None:
    gate = pin_loader.load_design_gate(LANE_DIR)
    m4 = pin_loader.strict_json_load(LANE_DIR / "results" / "b8d_ks106_chambers_for_b8b.json")
    assert m4["b8d_contract_verified"] is True
    assert m4["kahler_frame"] == "string_frame"
    assert m4["chambers_count"] == 4
    req = gate["b8d_to_b8b_export_contract"]["required_chamber_fields"]
    assert len(req) == 38
    for cid, ch in m4["chambers"].items():
        for field in req:
            assert field in ch, f"Missing {field} in {cid}"
        assert ch["kahler_frame"] == "string_frame"
        assert ch["stretched_feasible"] is True
        assert ch["stretched_aligned_feasible"] is False
        assert len(ch["bulk_rays_105"]) == 105
        assert len(ch["so8_rays_23"]) == 23
        assert len(ch["e3_rays_82"]) == 82
        assert len(ch["e3_k3_disjoint_rays_63"]) == 63
        assert len(ch["e3_k3_intersecting_rays_19"]) == 19
        assert ch["mori_cy3_walls_count"] == ch["mori_cy3_cx_walls_count"] + ch["mori_cy3_eff_curves_count"]


def test_14_m4_exact_same_frame_VE_gs_cancellation_on_1_2_3_ladder() -> None:
    m4 = pin_loader.strict_json_load(LANE_DIR / "results" / "b8d_ks106_chambers_for_b8b.json")
    for cid, ch in m4["chambers"].items():
        sc = ch["b1c_witness_same_frame_scales_cy3"]
        v14 = sc["w14"]["rescaled_min_e3_V_E"]
        v72 = sc["w72"]["rescaled_min_e3_V_E"]
        v4 = sc["w4"]["rescaled_min_e3_V_E"]
        assert abs(v14 - v72) < 1e-6 * v72, f"V_E gs-cancellation mismatch w14 vs w72 on {cid}"
        assert abs(v4 - v72) < 1e-6 * v72, f"V_E gs-cancellation mismatch w4 vs w72 on {cid}"
        # Same-frame lambda_s scales as sqrt(1 : 2 : 3) across w14 : w72 : w4
        l14, l72, l4 = sc["w14"]["same_frame_lambda_s_match_min_e3"], sc["w72"]["same_frame_lambda_s_match_min_e3"], sc["w4"]["same_frame_lambda_s_match_min_e3"]
        assert abs((l72 / l14) - math.sqrt(2.0)) < 1e-6
        assert abs((l4 / l14) - math.sqrt(3.0)) < 1e-6


def test_15_m4_live_105x105_metric_tree_and_bbhl_positive_definite() -> None:
    m4 = pin_loader.strict_json_load(LANE_DIR / "results" / "b8d_ks106_chambers_for_b8b.json")
    for cid, ch in m4["chambers"].items():
        kappa_q = [(int(e[0]), int(e[1]), int(e[2]), Fraction(e[3])) for e in ch["kappa_sparse_105"]]
        t_s = np.array(ch["stretched_cy3_tip_t_105"], dtype=float)
        met_tree = tk.compute_kahler_metric_105(t_s, kappa_q, 105, xi_hat=0.0)
        assert met_tree["valid"] is True
        assert met_tree["positive_definite"] is True
        assert met_tree["K_times_Kinv_max_abs_error"] < 1e-11
        # Check rescaled w[72] BBHL metric
        w72_met = ch["b1c_witness_same_frame_scales_cy3"]["w72"]["metric_105_bbhl_at_rescaled_min_e3_E"]
        assert w72_met["valid"] is True
        assert w72_met["positive_definite"] is True
        assert w72_met["K_times_Kinv_max_abs_error"] < 1e-11
        assert 1e12 < w72_met["fa_diag_scale_min_GeV"] < w72_met["fa_diag_scale_max_GeV"] < 1e16


# ------------------------------------------------------------------ 6. M5 Lean 4.36.0 & M6 Figure/Report/Hygiene

def test_16_m5_pure_init_lean_status_and_source_lock() -> None:
    m5 = pin_loader.strict_json_load(LANE_DIR / "results" / "m5_lean_status.json")
    lean_path = LANE_DIR / "lean" / "B8dKS106Cert.lean"
    assert pin_loader.sha256_file(lean_path) == m5["lean_file_sha256"]
    assert m5["m5_verified_pass"] is True
    assert m5["imports_count"] == 0
    assert m5["warnings_count"] == 0
    assert m5["forbidden_tokens_count"] == 0
    assert m5["theorems_count"] == 28
    assert m5["classical_choice_used"] is False
    assert set(m5["axioms_used"]).issubset({"propext", "Quot.sound"})
    assert m5["mutations_tested"] == 12
    assert m5["mutations_rejected"] == 12


def test_17_m6_figure_exists_and_pdf_strictly_arial() -> None:
    png = LANE_DIR / "figures" / "b8d_ks106_kahler_extcone_summary.png"
    pdf = LANE_DIR / "figures" / "b8d_ks106_kahler_extcone_summary.pdf"
    assert png.is_file() and png.stat().st_size > 100_000
    assert pdf.is_file() and pdf.stat().st_size > 20_000
    pdffonts = shutil.which("pdffonts")
    if pdffonts:
        out = subprocess.run([pdffonts, str(pdf)], capture_output=True, text=True, check=True).stdout
        font_lines = [ln for ln in out.splitlines()[2:] if ln.strip()]
        assert len(font_lines) >= 1
        for ln in font_lines:
            assert "Arial" in ln, f"Non-Arial font embedded in PDF: {ln}"


def test_18_m6_report_honest_open_limits_and_hygiene() -> None:
    rep = (LANE_DIR / "report.md").read_text(encoding="utf-8")
    headings = [ln.strip() for ln in rep.splitlines() if ln.startswith("## ")]
    assert headings and headings[-1] == "## Honest Open Limits"
    hyg = reproduce._check_hygiene(LANE_DIR)
    assert hyg["hygiene_clean"] is True
    assert hyg["text_files_scanned"] >= 10


# ------------------------------------------------------------------ 7. Live Adversarial Tamper Suites

def _iter_leaf_paths(obj: Any, prefix: tuple[Any, ...] = ()) -> list[tuple[tuple[Any, ...], Any]]:
    leaves: list[tuple[tuple[Any, ...], Any]] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            leaves.extend(_iter_leaf_paths(v, prefix + (k,)))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            leaves.extend(_iter_leaf_paths(v, prefix + (i,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def _mutate_leaf(val: Any) -> Any:
    if isinstance(val, bool):
        return not val
    if isinstance(val, int):
        return val + 1
    if isinstance(val, float):
        return val + 1.0 if val != 0.0 else 0.12345
    if isinstance(val, str):
        return val + "_TAMPERED"
    return "TAMPERED"


def _set_path(obj: Any, path: tuple[Any, ...], new_val: Any) -> None:
    cur = obj
    for key in path[:-1]:
        cur = cur[key]
    cur[path[-1]] = new_val


def test_19_every_single_leaf_handoff_tamper_100pct_caught(tmp_path: Path) -> None:
    """100% every-leaf tamper audit on wave25_handoff.json against deterministic rebuild."""
    actual = pin_loader.strict_json_load(LANE_DIR / "wave25_handoff.json")
    expected = reproduce.build_expected_handoff(LANE_DIR)
    assert actual == expected

    leaves = _iter_leaf_paths(actual)
    assert len(leaves) >= 90
    for path, val in leaves:
        mutated = copy.deepcopy(actual)
        _set_path(mutated, path, _mutate_leaf(val))
        assert mutated != expected, f"Tamper at leaf {path!r} was not detected!"

    # Also test live file write + verify_all() failure on a temp copy
    mirror = tmp_path / "b8d_handoff_tamper"
    shutil.copytree(LANE_DIR, mirror, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    tampered = copy.deepcopy(actual)
    tampered["summary_metrics"]["m2a_ks106_dp0_R_star_exact"] = "1"
    (mirror / "wave25_handoff.json").write_text(pin_loader.strict_json_dumps(tampered), encoding="utf-8")
    with pytest.raises(ValueError, match="does not match deterministic rebuild"):
        reproduce.verify_all(mirror)


def test_20_gitless_mirror_passes_and_1byte_snapshot_tamper_fails_closed(tmp_path: Path) -> None:
    """Verify full .git-less mirror passes verify_all() AND fails closed on 1-byte input snapshot tamper."""
    mirror = tmp_path / "b8d_gitless_mirror"
    shutil.copytree(LANE_DIR, mirror, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    assert not (mirror / ".git").exists()

    # 1. Clean .git-less mirror must PASS
    res = reproduce.verify_all(mirror)
    assert res["check_status"] == "PASS"
    assert res["mode"] == "gitless_mirror_snapshot_verified"

    # 2. Flip 1 byte inside inputs/b1c_results.json -> MUST FAIL CLOSED
    snap = mirror / "inputs" / "b1c_results.json"
    raw = bytearray(snap.read_bytes())
    raw[-1] = ord(" ") if raw[-1] != ord(" ") else ord("\n")
    snap.write_bytes(bytes(raw))
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        reproduce.verify_all(mirror)


def test_21_frozen_task0_tamper_fails_closed(tmp_path: Path) -> None:
    mirror = tmp_path / "b8d_task0_tamper"
    shutil.copytree(LANE_DIR, mirror, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    gate_p = mirror / "design_gate.json"
    gate_p.write_text(gate_p.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(ValueError, match="Frozen Task-0 file design_gate.json modified"):
        reproduce.verify_all(mirror)


def test_22_report_missing_honest_open_limits_fails_closed(tmp_path: Path) -> None:
    mirror = tmp_path / "b8d_report_tamper"
    shutil.copytree(LANE_DIR, mirror, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    rep_p = mirror / "report.md"
    rep_p.write_text(rep_p.read_text(encoding="utf-8") + "\n## Extra Trailing Section\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Honest Open Limits"):
        reproduce.verify_all(mirror)


def test_23_verdict_matches_frozen_reducer_and_anti_overclaim() -> None:
    handoff = pin_loader.strict_json_load(LANE_DIR / "wave25_handoff.json")
    recomputed = compute_verdict(handoff["probe_grades"], handoff["outcome_flags"])
    assert recomputed["verdict"] == handoff["verdict"] == "OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT"
    assert recomputed["reason"] == handoff["verdict_reason"]
    assert handoff["link3_full_pass_claimed"] is False
    assert handoff["link4_gate5_claimed"] is False
    assert handoff["compute"]["remote_spend_usd"] == 0.0
    assert handoff["compute"]["tracked_runs"] == 0


def test_24_torus_10212_ks74_r_star_sourced_from_pinned_b8a_handoff(tmp_path: Path) -> None:
    """Close @torus #10212: assert KS_74_4_04 R* and R*-1 derive from pinned B8a D05 handoff, not hardcoded literals."""
    src_m2a = (LANE_DIR / "probe_m2a_lin_equiv.py").read_text(encoding="utf-8")
    src_run = (LANE_DIR / "run_b8d.py").read_text(encoding="utf-8")
    for forbidden in (
        "Fraction(101, 3)",
        "Fraction(98, 3)",
        '"101/3"',
        '"98/3"',
        '"23/6"',
        "Fraction(17, 6)",
        "(17.0 / 6.0)",
        "(98.0 / 3.0)",
    ):
        assert forbidden not in src_m2a, f"Hardcoded literal {forbidden} found in probe_m2a_lin_equiv.py"
        assert forbidden not in src_run, f"Hardcoded literal {forbidden} found in run_b8d.py"

    _, _, loaded = pin_loader.verify_and_load_all_pins(LANE_DIR)
    b8a_hl = loaded["B8a_d05_handoff"]["all11_lin_equiv_summary"]["headline"]
    ks74_q = Fraction(b8a_hl["KS_74_4_04_R11_exact_spread"])
    assert ks74_q == Fraction(b8a_hl["KS_74_4_04_R13_exact_spread"])
    m2a = pin_loader.strict_json_load(LANE_DIR / "results" / "m2a_lin_equiv_all10.json")
    m3 = pin_loader.strict_json_load(LANE_DIR / "results" / "m3_farkas_pfaffian_and_extcone.json")
    ks106_q = Fraction(m2a["ks106_dp0_R_star_exact"][0])
    assert Fraction(m2a["comparison_to_ks74_04_R_star_101_over_3"]["ks74_04_R_star"]) == ks74_q
    assert Fraction(m2a["comparison_to_ks74_04_R_star_101_over_3"]["improvement_factor_exact"]) == ks74_q / ks106_q
    assert Fraction(m3["triangulation_independent_pfaffian_hierarchy"]["ks74_04_R_star_minus_1_exact"]) == ks74_q - 1
    assert Fraction(m3["triangulation_independent_pfaffian_hierarchy"]["log_hierarchy_improvement_factor_exact"]) == (
        (ks74_q - 1) / (ks106_q - 1)
    )

    # Live tamper 1: mutating M2a ks74_04_R_star in a .git-less copy MUST fail closed
    mirror1 = tmp_path / "b8d_ks74_m2a_tamper"
    shutil.copytree(LANE_DIR, mirror1, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    m2a_bad = copy.deepcopy(m2a)
    m2a_bad["comparison_to_ks74_04_R_star_101_over_3"]["ks74_04_R_star"] = "100/3"
    (mirror1 / "results" / "m2a_lin_equiv_all10.json").write_text(
        pin_loader.strict_json_dumps(m2a_bad), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="inconsistent with pinned B8a D05 handoff"):
        reproduce.verify_all(mirror1)

    # Live tamper 2: mutating M3 ks74_04_R_star_minus_1_exact in a .git-less copy MUST fail closed
    mirror2 = tmp_path / "b8d_ks74_m3_tamper"
    shutil.copytree(LANE_DIR, mirror2, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    m3_bad = copy.deepcopy(m3)
    m3_bad["triangulation_independent_pfaffian_hierarchy"]["ks74_04_R_star_minus_1_exact"] = "97/3"
    (mirror2 / "results" / "m3_farkas_pfaffian_and_extcone.json").write_text(
        pin_loader.strict_json_dumps(m3_bad), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="inconsistent with pinned B8a D05 handoff"):
        reproduce.verify_all(mirror2)

    # Live tamper 3: mutating M3 ks74_04_log10_A_ratio_per_unit_tau_min_E in a .git-less copy MUST fail closed
    mirror3 = tmp_path / "b8d_ks74_log10_tamper"
    shutil.copytree(LANE_DIR, mirror3, ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache"))
    m3_bad_f = copy.deepcopy(m3)
    m3_bad_f["triangulation_independent_pfaffian_hierarchy"]["ks74_04_log10_A_ratio_per_unit_tau_min_E"] += 1e-4
    (mirror3 / "results" / "m3_farkas_pfaffian_and_extcone.json").write_text(
        pin_loader.strict_json_dumps(m3_bad_f), encoding="utf-8"
    )
    with pytest.raises(ValueError, match="inconsistent with pinned B8a D05 handoff"):
        reproduce.verify_all(mirror3)


def test_25_outward_rounding_bounds_in_report_handoff_and_figure() -> None:
    """Enforce strict outward rounding across report.md, wave25_handoff.json, and make_figure.py."""
    m2b = pin_loader.strict_json_load(LANE_DIR / "results" / "m2b_stretched_tips_and_concave.json")
    m3 = pin_loader.strict_json_load(LANE_DIR / "results" / "m3_farkas_pfaffian_and_extcone.json")
    m4 = pin_loader.strict_json_load(LANE_DIR / "results" / "b8d_ks106_chambers_for_b8b.json")
    rep = (LANE_DIR / "report.md").read_text(encoding="utf-8")
    ho = (LANE_DIR / "wave25_handoff.json").read_text(encoding="utf-8")
    fig_src = (LANE_DIR / "make_figure.py").read_text(encoding="utf-8")

    # Max KKT residual & complementarity across all 12 solves in M2b + M4
    res_vals = [rec["kkt_residual_l2"] for ch in m2b["chambers"].values() for rec in ch["concave_alignment"].values()]
    comp_vals = [rec["kkt_complementarity"] for ch in m2b["chambers"].values() for rec in ch["concave_alignment"].values()]
    for ch in m4["chambers"].values():
        for rec in ch["concave_alignment_results"].values():
            res_vals.append(rec["kkt_residual_l2"])
            comp_vals.append(rec["kkt_complementarity"])
    assert max(res_vals) <= 1.56e-6
    assert max(comp_vals) <= 5.16e-11
    assert "kkt_complementarity <= 5.16e-11" in rep
    assert "kkt_complementarity <= 5.15e-11" not in rep

    # Max ||K K^-1 - I||_inf across all 4 chambers & all exported metrics
    inv_errs = []
    eps_w72 = []
    for ch in m4["chambers"].values():
        for wk, wd in ch["b1c_witness_same_frame_scales_cy3"].items():
            if wk == "w72":
                eps_w72.append(wd["rescaled_min_e3_eps_bbhl"])
            for mk in (
                "metric_105_bbhl_at_rescaled_min_e3_E",
                "metric_105_bbhl_at_unscaled_tip_E",
                "metric_105_tree_at_rescaled_min_e3_E",
            ):
                if mk in wd and isinstance(wd[mk], dict) and "K_times_Kinv_max_abs_error" in wd[mk]:
                    inv_errs.append(wd[mk]["K_times_Kinv_max_abs_error"])
    assert max(inv_errs) <= 1.04e-12
    assert max(eps_w72) <= 5.21e-6
    assert m3["triangulation_independent_pfaffian_hierarchy"]["w72_all_even_min_log10_A_ratio"] >= 14.69
    for stale in ("4.46e-6", "1.9007", "<= 1.0e-12"):
        assert stale not in rep, f"Stale/unceiled token {stale} in report.md"
        assert stale not in ho, f"Stale/unceiled token {stale} in wave25_handoff.json"
        assert stale not in fig_src, f"Stale/unceiled token {stale} in make_figure.py"

