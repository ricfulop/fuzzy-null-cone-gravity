"""Full verification, figure, and exhaustive leaf-tamper test suite for Wave 25 E-Matrix (AMD-10)."""

from __future__ import annotations

import ast

import copy
import hashlib
import math
import os
import pathlib
import shutil
import subprocess
import sys

import pytest

TRACK_DIR = pathlib.Path(__file__).resolve().parent
if str(TRACK_DIR) not in sys.path:
    sys.path.insert(0, str(TRACK_DIR))

import classifier as clf  # noqa: E402
import reproduce as rep  # noqa: E402

PDF_FONTS_BIN = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"


@pytest.fixture(scope="session", autouse=True)
def cleanup_pycache() -> None:
    yield
    for pycache in TRACK_DIR.rglob("__pycache__"):
        shutil.rmtree(pycache, ignore_errors=True)
    for pyc in TRACK_DIR.rglob("*.pyc"):
        pyc.unlink(missing_ok=True)


def validate_handoff(
    handoff: dict[str, object],
    matrix_doc: dict[str, object],
    lean_doc: dict[str, object],
) -> None:
    """Strictly verify every leaf of matrix_handoff.json against disk artifacts (abs_tol=0.0)."""
    if handoff.get("schema") != "wave25-E-link4-inverse-filter-matrix-handoff/1":
        raise ValueError("Invalid handoff schema")
    if handoff.get("owner") != "@swift-voxel":
        raise ValueError("Invalid owner")
    if handoff.get("model_family") != "Gemini":
        raise ValueError("Invalid model_family")
    if handoff.get("gate_5_status") != "OPEN":
        raise ValueError("Gate 5 must stay OPEN")
    if handoff.get("push_or_pr") != "none":
        raise ValueError("push_or_pr must be 'none'")
    if isinstance(handoff.get("remote_spend_usd"), bool) or handoff.get("remote_spend_usd") != 0:
        raise ValueError("remote_spend_usd must be integer 0")

    pinned = handoff["pinned_sha256"]
    assert isinstance(pinned, dict)
    expected_shas = {
        "design_gate.json": rep.EXPECTED_GATE_SHA256,
        "classifier.py": rep.EXPECTED_CLASSIFIER_SHA256,
        "results/survival_matrix.json": hashlib.sha256(
            (TRACK_DIR / "results" / "survival_matrix.json").read_bytes()
        ).hexdigest(),
        "results/lean_status.json": hashlib.sha256(
            (TRACK_DIR / "results" / "lean_status.json").read_bytes()
        ).hexdigest(),
    }
    if set(pinned.keys()) != set(expected_shas.keys()):
        raise ValueError("pinned_sha256 keys mismatch")
    for name, exp_sha in expected_shas.items():
        if pinned[name] != exp_sha:
            raise ValueError(f"SHA-256 mismatch for {name}: {pinned[name]} != {exp_sha}")

    pc = handoff.get("policy_contracts")
    expected_pc = {
        "gravity_raw_json_default_mode": "strict_explicit_3_evidence_fields_and_shared_mapping_signature_with_tagged_null_endpoints",
        "ecosmo_empty_paired_splitting_box": "FAIL_OSC_outside_closed_nufit6_box_per_ecosmo_v2_9_d105",
        "ecosmo_nonempty_joint_box_clipping": "unclipped_UNRESOLVED_INTERVAL_with_symbolic_rule_b_edges_and_41place_boundary_roles",
        "ecosmo_lossless_numeric_echo": "exact_decimal_strings_with_float_representability_guard_zero_underflow_overflow_safe",
        "axiverse_bhsr_large_tau_disjoint_mass": "outward_64_digit_3_region_enclosure_and_1_over_pi_strip_OPEN",
        "axiverse_bhsr_direct": "exact_rational_direct_bhsr_v1_fourth_power_and_smbh_floor_tie_window_exact",
        "e1a_e1b_strict_decimal_and_fraction": "exact_Fraction_comparisons_classify_proton_dim5_json_and_dumps_strict_json_decimal",
        "b2_layer1_and_layer2_upstream_binding": "mandatory_source_handoff_sha256_sl4z_bridge_top_vs_provenance_and_31_pair_canonical_vertex_hash",
        "e_schema_v3_3_18_4986069a": "validate_py_1e137066_owner_commit_7887dd4_literal_and_036e2c03_signoff_full_parity",
        "axiverse_amd10_q4_q7_narrow_d3_25": "E_SCHEMA_D3_25_ALL_THREE_APPLICABLE_SURVIVE_q4_Adopt_q7_Narrow",
        "e_cosmo_d124_f1fa58d0": "D124_M14_48_mutants_408_pytest_slice1_open_empty",
        "link3_wave25_physical_only_registry": "b8a_d05_b8b_d12_d17_b8c_d09_b8d_d03_b8e_d08_b9_d05_b10_d05_b1c_b6b_amd01_c1b_d09_c2c_d04_synthetic_h4_excluded_gate5_OPEN",
        "numeric_precision_scope": {
            "exact_decimal_or_fraction": [
                "short_range_gravity_2d_box",
                "cosmological_neutrino_mass_sum",
                "thermal_axiverse_and_modulus_dneff",
                "proton_dim6_p_epio",
                "proton_dim5_p_Knu",
                "primordial_r_bk18",
                "axiverse_bhsr_direct_7887dd4",
                "axiverse_ula_table2_7887dd4",
                "axiverse_qcd_axion_7887dd4",
            ],
            "outward_64digit_log_or_decimal_then_binary64": [
                "axiverse_bhsr_log_tau_iib_instanton_7887dd4",
                "harmonic_axion_cdi",
            ],
        },
    }
    if pc != expected_pc:
        raise ValueError("policy_contracts mismatch")

    hl = handoff["headline"]
    assert isinstance(hl, dict)
    l3_rows = matrix_doc["link3_model_class_matrix"]
    l3_reg = matrix_doc["link3_wave25_registry"]
    esch = matrix_doc["e_schema_4986069a_pins"]
    bhsr_p = matrix_doc["bhsr_7887dd4_parity"]
    ecosmo_p = matrix_doc["ecosmo_v2_parity"]
    dec_p = matrix_doc["decimal_precision_replay"]
    trilayer_p = matrix_doc["b2_moritz_trilayer_cascade"]
    b1b_b2_p = matrix_doc["b2_b1b_evaluated_cascade"]
    case1_p = matrix_doc["b2_case1_p2_evaluated_cascade"]
    b1b_p = matrix_doc["b1b_torsion_free_cascade"]
    grav = matrix_doc["gravity_conformance_replay"]
    stress = matrix_doc["stress_benchmark_10k"]
    f01 = matrix_doc["xe_axion_iso_f01_replay"]
    amd07 = matrix_doc["amd07_hardening_replay"]
    amd08 = matrix_doc["amd08_hardening_replay"]
    amd09 = matrix_doc["amd09_hardening_replay"]
    amd10 = matrix_doc["amd10_hardening_replay"]
    expected_hl = {
        "corridors_reconciled": len(clf.CORRIDOR_IDS),
        "link3_classes_evaluated": len(l3_rows),
        "link3_classes_unresolved_or_open": sum(
            1 for r in l3_rows if r["aggregate"]["aggregate_status"] == "UNRESOLVED_OR_OPEN"
        ),
        "link3_classes_gate5_open": sum(1 for r in l3_rows if r["aggregate"]["gate_5_open"] is True),
        "bhsr_7887dd4_fixtures_passed": bhsr_p["fixtures_passed"],
        "bhsr_7887dd4_fixtures_total": bhsr_p["fixtures_total"],
        "bhsr_684_counterexamples_passed": bhsr_p["counterexamples_684_passed"],
        "bhsr_684_counterexamples_total": bhsr_p["counterexamples_684_total"],
        "b2_trilayer_marks_evaluated": trilayer_p["marks_evaluated"],
        "b2_trilayer_pfvs_tracked": trilayer_p["trilayer_pfvs_tracked"],
        "b2_trilayer_distinct_vertex_flux_tuples": trilayer_p["trilayer_distinct_vertex_flux_tuples"],
        "b1b_provenance_records_evaluated": b1b_p["provenance_records_evaluated"],
        "b1b_distinct_geometry_tuples": b1b_p["distinct_geometry_tuples"],
        "b1b_b2_distinct_pfv_polytopes": b1b_b2_p["distinct_certified_polytopes_with_pfv"],
        "b1b_b2_pfv_appearances": b1b_b2_p["trilayer_pfv_appearances_across_marks"],
        "b1b_b2_distinct_flux_tuples": b1b_b2_p["trilayer_distinct_vertex_flux_tuples"],
        "b1b_b2_case_i_s_is_o7_true_count": b1b_b2_p["case_i_s_is_o7_true_count"],
        "b2_case1_p2_marks_evaluated": case1_p["marks_evaluated"],
        "b2_case1_p2_s_is_o7_true_count": case1_p["case_i_s_is_o7_true_count"],
        "b2_case1_p2_distinct_cy3": case1_p["distinct_certified_polytopes_with_pfv"],
        "b2_case1_p2_pfv_appearances": case1_p["trilayer_pfv_appearances_across_marks"],
        "b2_case1_p2_distinct_flux_tuples": case1_p["trilayer_distinct_vertex_flux_tuples"],
        "decimal_precision_passed": dec_p["passed"],
        "decimal_precision_total": dec_p["total"],
        "gravity_raw_json_7_passed": dec_p["raw_json_7_passed"],
        "gravity_raw_json_7_total": dec_p["raw_json_7_total"],
        "ecosmo_v2_8_sum_floors_passed": ecosmo_p["sum_only_floors_passed"],
        "ecosmo_v2_8_sum_floors_total": ecosmo_p["sum_only_floors_total"],
        "ecosmo_v2_8_values_decimal_passed": ecosmo_p["values_decimal_passed"],
        "ecosmo_v2_8_values_decimal_total": ecosmo_p["values_decimal_total"],
        "ecosmo_v2_8_box_roots_passed": ecosmo_p["box_roots_passed"],
        "ecosmo_v2_8_box_roots_total": ecosmo_p["box_roots_total"],
        "ecosmo_v2_8_flags_passed": ecosmo_p["flags_passed"],
        "ecosmo_v2_8_flags_total": ecosmo_p["flags_total"],
        "ecosmo_v2_8_expectations_passed": ecosmo_p["all_v2_8_expectations_passed"],
        "ecosmo_v2_8_expectations_total": ecosmo_p["all_v2_8_expectations_total"],
        "ecosmo_v2_8_t24_symbolic_crossings": ecosmo_p["t24_symbolic_crossings_total"],
        "ecosmo_v2_9_boundary_refs_passed": ecosmo_p["boundary_references_passed"],
        "ecosmo_v2_9_boundary_refs_total": ecosmo_p["boundary_references_total"],
        "ecosmo_v2_9_t33_passed": ecosmo_p["boundary_references_t33_passed"],
        "ecosmo_v2_9_t33_total": ecosmo_p["boundary_references_t33_total"],
        "ecosmo_v2_9_expectations_passed": ecosmo_p["all_v2_9_expectations_passed"],
        "ecosmo_v2_9_expectations_total": ecosmo_p["all_v2_9_expectations_total"],
        "b2_upstream_pairs_verified": (
            trilayer_p["upstream_provenance_pairs_verified"]
            + b1b_b2_p["upstream_provenance_pairs_verified"]
            + case1_p["upstream_provenance_pairs_verified"]
        ),
        "e_schema_4986069a_verified": esch["verified"],
        "link3_registry_lanes_verified": l3_reg["lanes_verified"],
        "ingested_artifacts_verified": len(matrix_doc["ingested_artifacts"]),
        "amd09_bhsr_exact_rational_passed": amd09["bhsr_exact_rational_passed"],
        "amd09_bhsr_exact_rational_total": amd09["bhsr_exact_rational_total"],
        "amd09_ecosmo_lossless_echo_passed": amd09["ecosmo_lossless_echo_passed"],
        "amd09_ecosmo_lossless_echo_total": amd09["ecosmo_lossless_echo_total"],
        "amd09_gravity_tagged_null_sig_passed": amd09["gravity_tagged_null_sig_passed"],
        "amd09_gravity_tagged_null_sig_total": amd09["gravity_tagged_null_sig_total"],
        "amd09_b2_layer1_layer2_tamper_passed": amd09["b2_layer1_layer2_tamper_passed"],
        "amd09_b2_layer1_layer2_tamper_total": amd09["b2_layer1_layer2_tamper_total"],
        "gravity_fixtures_passed": grav["cases_passed"],
        "gravity_fixtures_total": grav["cases_total"],
        "gravity_v4_controls_passed": grav["v4_controls_passed"],
        "gravity_v4_controls_total": grav["v4_controls_total"],
        "gravity_precond_passed": grav["preconditions_passed"],
        "gravity_precond_total": grav["preconditions_total"],
        "stress_candidates": stress["candidates"],
        "stress_slots_evaluated": stress["slots_evaluated"],
        "stress_violations": stress["violations"],
        "f01_exact_beta_iso_rel_diff": f01["rel_diff"],
        "lean_theorem_count": lean_doc["theorem_count"],
        "lean_mutations_killed": lean_doc["mutations_killed"],
        "lean_warning_count": lean_doc["warning_count"],
        "amd07_ula_exact_passed": amd07["ula_exact_decimal_passed"],
        "amd07_ula_exact_total": amd07["ula_exact_decimal_total"],
        "amd07_bhsr_large_tau_passed": amd07["bhsr_large_tau_passed"],
        "amd07_bhsr_large_tau_total": amd07["bhsr_large_tau_total"],
        "amd07_b2_mutations_caught": amd07["b2_mutations_caught"],
        "amd07_b2_mutations_total": amd07["b2_mutations_total"],
        "amd07_proton_dim6_strict_passed": amd07["proton_dim6_strict_passed"],
        "amd07_proton_dim6_strict_total": amd07["proton_dim6_strict_total"],
        "amd08_bhsr_3region_hostile_passed": amd08["bhsr_3region_hostile_passed"],
        "amd08_bhsr_3region_hostile_total": amd08["bhsr_3region_hostile_total"],
        "amd08_qcd_ula_exact_passed": amd08["qcd_ula_exact_passed"],
        "amd08_qcd_ula_exact_total": amd08["qcd_ula_exact_total"],
        "amd08_b2_b1b_provenance_passed": amd08["b2_b1b_provenance_passed"],
        "amd08_b2_b1b_provenance_total": amd08["b2_b1b_provenance_total"],
        "amd08_e1b_json_decimal_passed": amd08["e1b_json_decimal_passed"],
        "amd08_e1b_json_decimal_total": amd08["e1b_json_decimal_total"],
        "amd10_q4_q7_narrow_d3_25_exact_125": amd10["q4_q7_narrow_d3_25_exact_125"],
        "amd10_owner_fixtures_downgraded": amd10["owner_fixtures_downgraded"],
        "amd10_eschema_parity_passed": amd10["eschema_parity_and_tamper_passed"],
        "amd10_eschema_parity_total": amd10["eschema_parity_and_tamper_total"],
        "upstream_pin_checks_verified": l3_reg["upstream_pin_checks_verified"],
    }
    if set(hl.keys()) != set(expected_hl.keys()):
        raise ValueError("headline keys mismatch")
    for k, exp_v in expected_hl.items():
        got_v = hl[k]
        if type(got_v) is not type(exp_v):
            raise ValueError(f"headline.{k} type mismatch")
        if isinstance(exp_v, float):
            if not math.isclose(got_v, exp_v, rel_tol=0.0, abs_tol=0.0):
                raise ValueError(f"headline.{k} float mismatch: {got_v} != {exp_v}")
        elif got_v != exp_v:
            raise ValueError(f"headline.{k} mismatch: {got_v} != {exp_v}")


def _iter_leaf_paths(obj: object, prefix: tuple[str | int, ...] = ()) -> list[tuple[tuple[str | int, ...], object]]:
    leaves: list[tuple[tuple[str | int, ...], object]] = []
    if isinstance(obj, dict):
        for k, val in obj.items():
            leaves.extend(_iter_leaf_paths(val, prefix + (k,)))
    elif isinstance(obj, list):
        for idx, val in enumerate(obj):
            leaves.extend(_iter_leaf_paths(val, prefix + (idx,)))
    else:
        leaves.append((prefix, obj))
    return leaves


def test_frozen_gate_and_classifier_immutable() -> None:
    gate_sha = hashlib.sha256((TRACK_DIR / "design_gate.json").read_bytes()).hexdigest()
    clf_sha = hashlib.sha256((TRACK_DIR / "classifier.py").read_bytes()).hexdigest()
    assert gate_sha == rep.EXPECTED_GATE_SHA256
    assert clf_sha == rep.EXPECTED_CLASSIFIER_SHA256


def test_lean_certificate_clean_and_mutations_killed() -> None:
    lean_doc = clf.load_strict_json(str(TRACK_DIR / "results" / "lean_status.json"))
    assert lean_doc["exit_code"] == 0
    assert lean_doc["warning_count"] == 0
    assert lean_doc["has_sorry"] is False
    assert lean_doc["has_native_decide"] is False
    assert lean_doc["pure_init_only"] is True
    assert lean_doc["allowed_axioms_only"] is True
    assert lean_doc["theorem_count"] == 50
    assert lean_doc["mutations_total"] == 28
    assert lean_doc["mutations_killed"] == 28


def test_matrix_results_fixtures_parity_and_stress() -> None:
    m = clf.load_strict_json(str(TRACK_DIR / "results" / "survival_matrix.json"))
    assert len(m["ingested_artifacts"]) == 42
    assert "wave25-E-cosmo-numass-2026-12-04/handoff.json" not in {
        v["path"] for v in m["ingested_artifacts"].values()
    }

    dec_p = m["decimal_precision_replay"]
    assert dec_p["raw_json_7_total"] == 7 and dec_p["raw_json_7_passed"] == 7
    assert dec_p["total"] == 16 and dec_p["passed"] == 16

    b2_tri = m["b2_moritz_trilayer_cascade"]
    assert b2_tri["marks_evaluated"] == 9
    assert b2_tri["distinct_mark_geometry_tuples"] == 9
    assert b2_tri["certified_trilayer_marks"] == 2
    assert b2_tri["trilayer_pfv_appearances_across_marks"] == 72
    assert b2_tri["trilayer_distinct_vertex_flux_tuples"] == 72
    assert b2_tri["case_i_s_is_o7_true_count"] == 0
    assert b2_tri["all_trilayer_witness_counts_reconciled"] is True
    assert b2_tri["trilayer_mirror_lattice_indices"] == [2, 2]
    assert b2_tri["all_fail_closed"] is True
    assert b2_tri["zero_gate5_credits"] is True

    b2_b1b = m["b2_b1b_evaluated_cascade"]
    assert b2_b1b["marks_evaluated"] == 10
    assert b2_b1b["distinct_certified_polytopes_with_pfv"] == 3
    assert b2_b1b["certified_trilayer_marks_with_pfv"] == 6
    assert b2_b1b["trilayer_pfv_appearances_across_marks"] == 64
    assert b2_b1b["trilayer_distinct_vertex_flux_tuples"] == 32
    assert b2_b1b["case_i_s_is_o7_true_count"] == 0
    assert b2_b1b["all_trilayer_witness_counts_reconciled"] is True
    assert all(idx == 1 for idx in b2_b1b["trilayer_mirror_lattice_indices"])
    assert b2_b1b["all_fail_closed"] is True
    assert b2_b1b["zero_gate5_credits"] is True

    b2_case1 = m["b2_case1_p2_evaluated_cascade"]
    assert b2_case1["marks_evaluated"] == 11
    assert b2_case1["distinct_mark_geometry_tuples"] == 11
    assert b2_case1["case_i_s_is_o7_true_count"] == 11
    assert b2_case1["distinct_certified_polytopes_with_pfv"] == 5
    assert b2_case1["trilayer_pfv_appearances_across_marks"] == 193
    assert b2_case1["trilayer_distinct_vertex_flux_tuples"] == 104
    assert b2_case1["all_trilayer_witness_counts_reconciled"] is True
    assert b2_case1["all_fail_closed"] is True
    assert b2_case1["zero_gate5_credits"] is True

    b1b = m["b1b_torsion_free_cascade"]
    assert b1b["provenance_records_evaluated"] == 10
    assert b1b["parent_records"] == 5 and b1b["nested_f0_records"] == 5
    assert b1b["distinct_geometry_tuples"] == 9
    assert len(b1b["shared_geometry_provenance_groups"]) == 1
    assert sorted(b1b["shared_geometry_provenance_groups"][0]["source_ids"]) == ["KS_74_4_04", "KS_74_4_04_F0"]
    assert b1b["all_torsion_free_index_1"] is True
    assert b1b["all_gravity_slots_open_no_kk"] is True
    assert b1b["all_template_check_required"] is True
    assert b1b["all_fail_closed"] is True
    assert b1b["zero_gate5_credits"] is True

    bhsr_p = m["bhsr_7887dd4_parity"]
    assert bhsr_p["pinned_parameters_exact_match"] is True
    assert bhsr_p["fixtures_total"] == 9
    assert bhsr_p["fixtures_passed"] == 9
    assert bhsr_p["counterexamples_684_total"] == 4
    assert bhsr_p["counterexamples_684_passed"] == 4

    ecosmo_p = m["ecosmo_v2_parity"]
    assert ecosmo_p["gate_version"] == "v2.9"
    assert ecosmo_p["thresholds_exact_match"] is True
    assert ecosmo_p["sum_only_floors_total"] == 4
    assert ecosmo_p["sum_only_floors_passed"] == 4
    assert ecosmo_p["box_roots_total"] == 2
    assert ecosmo_p["box_roots_passed"] == 2
    assert ecosmo_p["values_decimal_total"] == 6
    assert ecosmo_p["values_decimal_passed"] == 6
    assert ecosmo_p["values_decimal_max_abs_err"] <= 1e-58
    assert ecosmo_p["rows_total"] == 29
    assert ecosmo_p["rows_passed"] == 29
    assert ecosmo_p["flags_total"] == 203
    assert ecosmo_p["flags_passed"] == 203
    assert ecosmo_p["box_fixtures_total"] == 30
    assert ecosmo_p["box_fixtures_passed"] == 30
    assert ecosmo_p["interval_controls_total"] if False else ecosmo_p["interval_fixtures_total"] == 43
    assert ecosmo_p["interval_fixtures_passed"] == 43
    assert ecosmo_p["subregion_probes_total"] == 14
    assert ecosmo_p["subregion_probes_passed"] == 14
    assert ecosmo_p["all_v2_8_expectations_total"] == 116
    assert ecosmo_p["all_v2_8_expectations_passed"] == 116
    assert ecosmo_p["t24_symbolic_crossings_total"] == 12
    assert ecosmo_p["boundary_references_total"] == 9
    assert ecosmo_p["boundary_references_passed"] == 9
    assert ecosmo_p["boundary_references_t33_total"] == 3
    assert ecosmo_p["boundary_references_t33_passed"] == 3
    assert ecosmo_p["all_v2_9_expectations_total"] == 125
    assert ecosmo_p["all_v2_9_expectations_passed"] == 125

    grav = m["gravity_conformance_replay"]
    assert grav["cases_total"] == 12
    assert grav["cases_passed"] == 12
    assert grav["v4_controls_total"] == 5
    assert grav["v4_controls_passed"] == 5
    assert grav["preconditions_total"] == 3
    assert grav["preconditions_passed"] == 3

    l3 = m["link3_model_class_matrix"]
    assert len(l3) == 5
    for row in l3:
        assert row["aggregate"]["aggregate_status"] == "UNRESOLVED_OR_OPEN"
        assert row["aggregate"]["gate_5_open"] is True

    stress = m["stress_benchmark_10k"]
    assert stress["candidates"] == 10000
    assert stress["slots_evaluated"] == 70000
    assert stress["violations"] == 0
    assert stress["aggregate_counts"]["SURVIVES_DAY0"] == 0

    bhsr_bands = m["backward_day0_corridors_50d"]["e3_unquenched_bhsr_tau_kill_bands"]
    expected_approx = [(23.85, 24.71), (25.33, 26.20), (26.82, 27.68), (28.30, 29.16), (30.36, 31.22)]
    assert len(bhsr_bands) == 5
    for band, (elo, ehi) in zip(bhsr_bands, expected_approx):
        assert abs(band["tau_a_kill_lo"] - elo) < 0.02
        assert abs(band["tau_a_kill_hi"] - ehi) < 0.02

    assert m["xe_axion_iso_f01_replay"]["status"] == "COMPATIBLE"
    assert m["xe_axion_iso_f01_replay"]["rel_diff"] < 1e-15

    assert m["amd07_hardening_replay"] == {
        "ula_exact_decimal_passed": 63,
        "ula_exact_decimal_total": 63,
        "bhsr_large_tau_passed": 12,
        "bhsr_large_tau_total": 12,
        "b2_mutations_caught": 7,
        "b2_mutations_total": 7,
        "proton_dim6_strict_passed": 4,
        "proton_dim6_strict_total": 4,
    }
    assert m["amd08_hardening_replay"] == {
        "bhsr_3region_hostile_passed": 8,
        "bhsr_3region_hostile_total": 8,
        "qcd_ula_exact_passed": 3,
        "qcd_ula_exact_total": 3,
        "b2_b1b_provenance_passed": 21,
        "b2_b1b_provenance_total": 21,
        "e1b_json_decimal_passed": 3,
        "e1b_json_decimal_total": 3,
    }
    assert m["amd09_hardening_replay"] == {
        "bhsr_exact_rational_passed": 45,
        "bhsr_exact_rational_total": 45,
        "ecosmo_lossless_echo_passed": 5,
        "ecosmo_lossless_echo_total": 5,
        "gravity_tagged_null_sig_passed": 3,
        "gravity_tagged_null_sig_total": 3,
        "b2_layer1_layer2_tamper_passed": 8,
        "b2_layer1_layer2_tamper_total": 8,
        "live_b2_upstream_pairs_verified": 31,
        "ecosmo_v29_boundary_refs_passed": 9,
        "ecosmo_v29_boundary_refs_total": 9,
    }
    assert m["e_schema_4986069a_pins"]["verified"] is True
    assert m["e_schema_4986069a_pins"]["literal_owner_commit"] == "7887dd4"
    assert m["e_schema_4986069a_pins"]["signoff_commit"] == "036e2c03"
    assert m["e_schema_4986069a_pins"]["test_schema_py_sha256"] == "e3688f83e03a58fd35b41e4ba69b4c217d58916d38caf267fc9e82cad6b33a63"
    assert m["e_schema_4986069a_pins"]["axiverse_verdict_py_sha256"] == "ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2"
    reg = m["link3_wave25_registry"]
    assert reg["lanes_verified"] == 11 and reg["synthetic_h4_excluded"] is True and reg["all_gate_5_open"] is True
    assert reg["all_design_gate_upstream_pins_verified"] is True
    assert reg["upstream_pin_checks_verified"] == 24
    assert reg["lanes"]["B8b_D12_D17"]["commit1_d12_sha256"] == "b635fd2e142f0c1fc94118ca543e257ce45c946c7c232f29aae53af0bfe332ec"
    assert reg["lanes"]["B8b_D12_D17"]["sealed_d17_sha256"] == "ff67a4801325fcddf0c2cc69004ed66bb984277449404b79e4922f4b8a1d2aa8"
    assert reg["lanes"]["B8b_D12_D17"]["commit1_d12_bytes_verified"] is True
    assert reg["co_lane_sealed_pins"]["E_cosmo_D124"]["commit"] == "f1fa58d0"
    assert reg["co_lane_sealed_pins"]["E_BAO_8f66a65b"]["commit"] == "8f66a65b"


def test_figure_300dpi_and_arial_only_pdf() -> None:
    from PIL import Image

    png_path = TRACK_DIR / "figures" / "link4_inverse_filter_matrix.png"
    pdf_path = TRACK_DIR / "figures" / "link4_inverse_filter_matrix.pdf"
    assert png_path.exists() and png_path.stat().st_size > 10000
    assert pdf_path.exists() and pdf_path.stat().st_size > 10000

    with Image.open(png_path) as img:
        dpi_x, dpi_y = img.info["dpi"]
        assert abs(dpi_x - 300.0) < 0.5 and abs(dpi_y - 300.0) < 0.5

    proc = subprocess.run(
        [PDF_FONTS_BIN, str(pdf_path)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in proc.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1
    for ln in lines:
        font_name = ln.split()[0]
        assert "Arial" in font_name, f"Non-Arial font in PDF: {ln}"


def test_reproduce_check_mode_byte_identical() -> None:
    env = dict(os.environ)
    env.update(
        {
            "OMP_NUM_THREADS": "2",
            "OPENBLAS_NUM_THREADS": "2",
            "MKL_NUM_THREADS": "2",
            "ELAN_OFFLINE": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }
    )
    proc = subprocess.run(
        [sys.executable, "-B", "reproduce.py", "--check"],
        cwd=str(TRACK_DIR),
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "REPRODUCE_CHECK_BYTE_IDENTICAL" in proc.stdout


def test_exhaustive_handoff_leaf_tamper_detected() -> None:
    handoff = clf.load_strict_json(str(TRACK_DIR / "matrix_handoff.json"))
    matrix_doc = clf.load_strict_json(str(TRACK_DIR / "results" / "survival_matrix.json"))
    lean_doc = clf.load_strict_json(str(TRACK_DIR / "results" / "lean_status.json"))

    validate_handoff(handoff, matrix_doc, lean_doc)

    leaves = _iter_leaf_paths(handoff)
    assert len(leaves) >= 30
    for path_keys, orig_val in leaves:
        tampered = copy.deepcopy(handoff)
        cursor: object = tampered
        for key in path_keys[:-1]:
            cursor = cursor[key]  # type: ignore[index]
        last = path_keys[-1]
        if isinstance(orig_val, bool):
            cursor[last] = not orig_val  # type: ignore[index]
        elif isinstance(orig_val, int):
            cursor[last] = orig_val + 1  # type: ignore[index]
        elif isinstance(orig_val, float):
            cursor[last] = orig_val + 1.0 if orig_val == 0.0 else orig_val * 1.0001  # type: ignore[index]
        else:
            cursor[last] = str(orig_val) + "_TAMPER"  # type: ignore[index]
        with pytest.raises((ValueError, AssertionError, KeyError)):
            validate_handoff(tampered, matrix_doc, lean_doc)


def test_calcite_1021_decimal_sibling_loader_no_false_exclusions() -> None:
    rep_src = (TRACK_DIR / "reproduce.py").read_text(encoding="utf-8")
    assert "clf.loads_strict_json_decimal(raw.decode(" in rep_src
    assert "clf.loads_strict_json(raw.decode(" not in rep_src

    p_alpha = clf.loads_strict_json_decimal('{"alpha": [0.999999999999999999999, 0.999999999999999999999], "range_um": [50, 50]}')
    r_alpha = clf.classify_short_range_gravity(
        p_alpha["alpha"][0], p_alpha["alpha"][1], p_alpha["range_um"][0], p_alpha["range_um"][1],
        True, clf.LEE_CONSTRUCTION_ID, True,
    )
    assert r_alpha["status"] == "OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW"

    p_lam = clf.loads_strict_json_decimal('{"alpha": [1, 1], "range_um": [50, 100.0000000000000000001]}')
    r_lam = clf.classify_short_range_gravity(
        p_lam["alpha"][0], p_lam["alpha"][1], p_lam["range_um"][0], p_lam["range_um"][1],
        True, clf.LEE_CONSTRUCTION_ID, True,
    )
    assert r_lam["status"] == "UNRESOLVED"


def test_calcite_1044_and_voxel_1064_b2_mark_key_and_witness_mutations() -> None:
    b2_eval_path = rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_b1_trilayer_evaluated"]
    b2_eval = clf.loads_strict_json_decimal(b2_eval_path.read_text(encoding="utf-8"))
    base = rep._evaluate_b2_moritz_trilayers(b2_eval)
    assert base["marks_evaluated"] == 9
    assert base["layer1_top_vs_provenance_verified"] is True
    assert base["layer2_upstream_binding_verified"] is True
    assert base["upstream_provenance_pairs_verified"] == 9
    assert base["trilayer_pfv_appearances_across_marks"] == 72
    assert base["trilayer_distinct_vertex_flux_tuples"] == 72
    assert base["all_trilayer_witness_counts_reconciled"] is True

    # #1044: all 5/5 valid consistent mutations on KS_59_3_02 MUST alter the row-reducer output
    m1 = copy.deepcopy(b2_eval)
    m1["results"][1]["S_type"] = "F0"
    m1["results"][1]["b1_mark_key"]["S_type"] = "F0"
    m1["results"][1]["b1_mark_provenance"]["S_type"] = "F0"
    assert rep._reduce_b2_moritz_trilayer_rows(m1)["marks"][1]["S_type"] == "F0"

    m2 = copy.deepcopy(b2_eval)
    m2["results"][1]["b1_mark_key"]["primal_fan_sha256"] = "0" * 64
    m2["results"][1]["b1_mark_provenance"]["primal_fan_sha256"] = "0" * 64
    assert rep._reduce_b2_moritz_trilayer_rows(m2)["marks"][1]["primal_fan_sha256"] == "0" * 64

    m3 = copy.deepcopy(b2_eval)
    m3["results"][1]["b1_mark_key"]["parity_t"] = [1, 0, 1, 0]
    m3["results"][1]["b1_mark_provenance"]["parity_t"] = [1, 0, 1, 0]
    assert rep._reduce_b2_moritz_trilayer_rows(m3)["marks"][1]["parity_t"] == [1, 0, 1, 0]

    m4 = copy.deepcopy(b2_eval)
    m4["results"][1]["b1_mark_key"]["target_ray"] = 99
    m4["results"][1]["b1_mark_provenance"]["target_ray"] = 99
    assert rep._reduce_b2_moritz_trilayer_rows(m4)["marks"][1]["target_ray"] == 99

    m5 = copy.deepcopy(b2_eval)
    m5["results"][1]["all_certified_pfv_witnesses"] = []
    res_m5 = rep._reduce_b2_moritz_trilayer_rows(m5)
    assert res_m5["trilayer_pfv_appearances_across_marks"] == 2
    assert res_m5["trilayer_distinct_vertex_flux_tuples"] == 2
    assert res_m5["all_trilayer_witness_counts_reconciled"] is False
    assert res_m5["marks"][1]["witness_count_reconciled"] is False

    # Strict bool coercion guards against malformed "false" / "true" strings on o7_hits_S and s_is_o7
    for bad_field, bad_val in (("s_is_o7", "false"), ("o7_hits_S", "false"), ("s_is_o7", 1)):
        m_bad_bool = copy.deepcopy(b2_eval)
        m_bad_bool["results"][0][bad_field] = bad_val
        with pytest.raises(TypeError, match="must be native bool"):
            rep._reduce_b2_moritz_trilayer_rows(m_bad_bool)

    # @voxel #1064: 2 synthetic surface marks sharing 1 vertex/flux tuple -> 2 appearances, 1 distinct PFV, 0 G5 credits
    shared_w = copy.deepcopy(b2_eval["results"][0]["all_certified_pfv_witnesses"][:1])
    row_a = copy.deepcopy(b2_eval["results"][0])
    row_a["S_type"] = "dP0"
    row_a["b1_mark_key"]["S_type"] = "dP0"
    row_a["b1_mark_provenance"]["S_type"] = "dP0"
    row_a["certified_pfv_count"] = 1
    row_a["all_certified_pfv_witnesses"] = shared_w
    row_b = copy.deepcopy(b2_eval["results"][0])
    row_b["S_type"] = "F0"
    row_b["b1_mark_key"]["S_type"] = "F0"
    row_b["b1_mark_provenance"]["S_type"] = "F0"
    row_b["certified_pfv_count"] = 1
    row_b["all_certified_pfv_witnesses"] = copy.deepcopy(shared_w)
    probe = rep._reduce_b2_moritz_trilayer_rows({"results": [row_a, row_b]})
    assert probe["marks_evaluated"] == 2
    assert probe["distinct_mark_geometry_tuples"] == 2
    assert probe["trilayer_pfv_appearances_across_marks"] == 2
    assert probe["trilayer_distinct_vertex_flux_tuples"] == 1
    assert probe["zero_gate5_credits"] is True


def test_calcite_1081_1116_live_b1b_cascade_and_flattened_rejection() -> None:
    b1b_path = rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B1b_to_B2_handoff"]
    b1b_data = clf.loads_strict_json_decimal(b1b_path.read_text(encoding="utf-8"))
    res = rep._evaluate_b1b_torsion_free_handoff(b1b_data)
    assert res["provenance_records_evaluated"] == 10
    assert res["parent_records"] == 5 and res["nested_f0_records"] == 5
    assert res["distinct_geometry_tuples"] == 9
    assert len(res["shared_geometry_provenance_groups"]) == 1
    assert sorted(res["shared_geometry_provenance_groups"][0]["source_ids"]) == ["KS_74_4_04", "KS_74_4_04_F0"]
    assert res["all_torsion_free_index_1"] is True
    assert res["all_gravity_slots_open_no_kk"] is True
    assert res["all_template_check_required"] is True
    assert res["all_fail_closed"] is True
    assert res["zero_gate5_credits"] is True

    # #1081: 3/3 flattened P2/dP1/F0 records rejected by strict gravity key whitelist
    for s_type in ("P2", "dP1", "F0"):
        payload = clf.dumps_strict_json(
            {"model": "unmatched", "S_type": s_type, "b2_vertex_hash_id": "ks_h74_4_20eafb283ad8", "target_ray": 11}
        )
        with pytest.raises(ValueError, match="Unexpected keys"):
            clf.classify_short_range_gravity_json(payload)


def test_amd07_calcite_1468_1497_b2_identity_and_witness_mutations() -> None:
    from decimal import Decimal

    b1b_eval_path = rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_b1b_trilayer_evaluated"]
    b1b_eval = clf.loads_strict_json_decimal(b1b_eval_path.read_text(encoding="utf-8"))
    target_idx = next(i for i, r in enumerate(b1b_eval["results"]) if r.get("certified_pfv_count") == 3)

    # #1468 mutation 1: asymmetric top-only s_is_o7 flip rejected against b1_mark_key / b1_mark_provenance
    m_asym = copy.deepcopy(b1b_eval)
    m_asym["results"][target_idx]["s_is_o7"] = True
    with pytest.raises(ValueError, match="Conflicting s_is_o7"):
        rep._reduce_b2_moritz_trilayer_rows(m_asym)

    # #1468 mutation 2: exact duplicate merges cleanly on full 5-tuple geometry key without inflating counts
    m_dup = copy.deepcopy(b1b_eval)
    m_dup["results"].append(copy.deepcopy(m_dup["results"][target_idx]))
    res_dup = rep._reduce_b2_moritz_trilayer_rows(m_dup)
    assert res_dup["marks_evaluated"] == 10
    assert res_dup["trilayer_pfv_appearances_across_marks"] == 64
    assert res_dup["trilayer_distinct_vertex_flux_tuples"] == 32
    assert res_dup["case_i_s_is_o7_true_count"] == 0

    # #1468 mutation 3: duplicate relabeled consistently to Case I conflicts with original record -> ValueError
    m_conflict = copy.deepcopy(b1b_eval)
    dup_row = copy.deepcopy(m_conflict["results"][target_idx])
    dup_row["s_is_o7"] = True
    if isinstance(dup_row.get("b1_mark_key"), dict) and "s_is_o7" in dup_row["b1_mark_key"]:
        dup_row["b1_mark_key"]["s_is_o7"] = True
    if isinstance(dup_row.get("b1_mark_provenance"), dict) and "s_is_o7" in dup_row["b1_mark_provenance"]:
        dup_row["b1_mark_provenance"]["s_is_o7"] = True
    m_conflict["results"].append(dup_row)
    with pytest.raises(ValueError, match="Conflicting duplicate geometry key"):
        rep._reduce_b2_moritz_trilayer_rows(m_conflict)

    # #1497 mutations 1-4: non-int Decimal('4.9'), str '2', bool True, and wrong-length M vector
    muts = [
        (lambda w: w["M"].__setitem__(0, Decimal("4.9")), TypeError),
        (lambda w: w["K_std"].__setitem__(0, "2"), TypeError),
        (lambda w: w["K_std"].__setitem__(0, True), TypeError),
        (lambda w: w["M"].pop(), ValueError),
    ]
    for fn, exc_type in muts:
        m_w = copy.deepcopy(b1b_eval)
        fn(m_w["results"][target_idx]["all_certified_pfv_witnesses"][0])
        with pytest.raises(exc_type):
            rep._reduce_b2_moritz_trilayer_rows(m_w)


def test_amd08_b2_b1b_provenance_r2b_r2c_r6_witness_and_pairs() -> None:
    from decimal import Decimal

    b1b_eval = clf.loads_strict_json_decimal(
        (rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_b1b_trilayer_evaluated"]).read_text(encoding="utf-8")
    )
    b1b_raw = clf.loads_strict_json_decimal(
        (rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B1b_to_B2_handoff"]).read_text(encoding="utf-8")
    )
    case1_eval = clf.loads_strict_json_decimal(
        (rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_case1_p2_evaluated"]).read_text(encoding="utf-8")
    )
    row_b = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_05"))
    cand_b = copy.deepcopy(next(c for c in b1b_raw["candidates"] if c["polytope_id"] == "KS_74_4_05"))

    # #2530/#2652: alias merge preserves index-aligned (source_record_id, source_provenance_path) pairs in both orders
    alias_b = copy.deepcopy(row_b)
    alias_b["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    alias_b["source_provenance_paths"] = ["candidates[5]"]
    alias_b["b1_mark_provenance"]["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    alias_b["b1_mark_provenance"]["source_provenance_paths"] = ["candidates[5]"]
    m_fwd = rep._reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(row_b), copy.deepcopy(alias_b)]})["marks"][0]
    m_rev = rep._reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(alias_b), copy.deepcopy(row_b)]})["marks"][0]
    assert m_fwd["source_provenance_pairs"] == [["KS_74_4_05", "candidates[0]"], ["KS_74_3_99_ALIAS", "candidates[5]"]]
    assert m_rev["source_provenance_pairs"] == [["KS_74_3_99_ALIAS", "candidates[5]"], ["KS_74_4_05", "candidates[0]"]]

    # #2599: 5/5 witness-certificate conflicts rejected on duplicate rows
    widx = next(i for i, w in enumerate(row_b["all_certified_pfv_witnesses"]) if w.get("all_pass") is True)
    for wmut in ("K_pub", "p", "N_matrix", "Q_PFV", "all_pass_contradiction"):
        row_mut = copy.deepcopy(row_b)
        w = row_mut["all_certified_pfv_witnesses"][widx]
        if wmut == "K_pub":
            w["K_pub"][0] = int(w["K_pub"][0]) + 1
        elif wmut == "p":
            w["p"][0] = "1/3"
        elif wmut == "N_matrix":
            w["N_matrix"][0][0] = int(w["N_matrix"][0][0]) + 1
        elif wmut == "Q_PFV":
            w["Q_PFV"] = "8"
        else:
            w["checks"]["cone_interior"] = False
        with pytest.raises(ValueError, match="Conflicting duplicate"):
            rep._reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(row_b), row_mut]})

    # #2665/#2678: malformed or conflicting gravity intake rejected in BOTH duplicate orders, while range_um==lambda_um merges
    row_bad_g = copy.deepcopy(row_b)
    row_bad_g["short_range_gravity_intake"]["unsupported_field"] = 1
    for pair in ([copy.deepcopy(row_b), row_bad_g], [row_bad_g, copy.deepcopy(row_b)]):
        with pytest.raises(ValueError, match="Unexpected keys"):
            rep._reduce_b2_moritz_trilayer_rows({"results": pair})

    row_matched_g = copy.deepcopy(row_b)
    row_matched_g["short_range_gravity_intake"] = {
        "model": "single_yukawa",
        "matched_single_yukawa": True,
        "construction": clf.LEE_CONSTRUCTION_ID,
        "harmonics_complete": True,
        "alpha": [1, 1],
        "range_um": [Decimal("50"), Decimal("50")],
    }
    for pair in ([copy.deepcopy(row_b), copy.deepcopy(row_matched_g)], [copy.deepcopy(row_matched_g), copy.deepcopy(row_b)]):
        with pytest.raises(ValueError, match="Conflicting duplicate"):
            rep._reduce_b2_moritz_trilayer_rows({"results": pair})

    row_alias_g = copy.deepcopy(row_matched_g)
    row_alias_g["short_range_gravity_intake"] = {
        "model": "single_yukawa",
        "matched_single_yukawa": True,
        "construction": clf.LEE_CONSTRUCTION_ID,
        "harmonics_complete": True,
        "alpha": [Decimal("1.0"), 1],
        "lambda_um": [Decimal("5e1"), Decimal("50.0")],
    }
    alias_grav_res = rep._reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(row_matched_g), row_alias_g]})
    assert alias_grav_res["marks_evaluated"] == 1

    # R2b & R2c across B2 and direct B1b + #2539 native bool checks + Case I live replay
    with pytest.raises(ValueError, match="contradictory torsion"):
        rep._reduce_b2_moritz_trilayer_rows({"results": [{**copy.deepcopy(row_b), "mirror_lattice_index": 2}]})
    with pytest.raises(TypeError, match="native bool"):
        rep._evaluate_b1b_torsion_free_handoff({"candidates": [{**copy.deepcopy(cand_b), "o_plane_disjoint_S": 1}]})
    with pytest.raises(ValueError, match="Conflicting torsion metadata"):
        row_b_diff_t = copy.deepcopy(row_b)
        row_b_diff_t["S_type"] = "F0"
        row_b_diff_t["b1_mark_key"]["S_type"] = "F0"
        row_b_diff_t["b1_mark_provenance"]["S_type"] = "F0"
        row_b_diff_t["mirror_lattice_index"] = 2
        row_b_diff_t["mirror_torsion_free"] = False
        rep._reduce_b2_moritz_trilayer_rows({"results": [copy.deepcopy(row_b), row_b_diff_t]})

    c1_res = rep._evaluate_b2_moritz_trilayers(case1_eval)
    assert c1_res["marks_evaluated"] == 11 and c1_res["case_i_s_is_o7_true_count"] == 11
    assert c1_res["upstream_provenance_pairs_verified"] == 11
    assert c1_res["zero_gate5_credits"] is True


def test_amd09_b2_layer1_layer2_v29_boundary_and_link3_registry() -> None:
    # 1. Layer 1 + Layer 2 mandatory binding across all 31 upstream pairs (B1=9, B1b=11, Case1P2=11)
    b1_eval = clf.load_strict_json_decimal(str(rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_b1_trilayer_evaluated"]))
    b1b_eval = clf.load_strict_json_decimal(str(rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_b1b_trilayer_evaluated"]))
    case1_eval = clf.load_strict_json_decimal(str(rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["B2_case1_p2_evaluated"]))
    assert rep._evaluate_b2_moritz_trilayers(b1_eval)["upstream_provenance_pairs_verified"] == 9
    assert rep._evaluate_b2_moritz_trilayers(b1b_eval)["upstream_provenance_pairs_verified"] == 11
    assert rep._evaluate_b2_moritz_trilayers(case1_eval)["upstream_provenance_pairs_verified"] == 11

    row_04 = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_04"))
    top_only = copy.deepcopy(row_04)
    top_only["source_provenance_paths"].reverse()
    with pytest.raises(ValueError, match="Conflicting source_provenance_paths"):
        rep._reduce_b2_moritz_trilayer_rows({"results": [top_only]})

    both_swap = copy.deepcopy(row_04)
    both_swap["source_provenance_paths"].reverse()
    both_swap["b1_mark_provenance"]["source_provenance_paths"].reverse()
    with pytest.raises(ValueError, match="Layer 2 id mismatch"):
        rep._evaluate_b2_moritz_trilayers({"source_handoff_sha256": b1b_eval["source_handoff_sha256"], "results": [both_swap]})

    forged = copy.deepcopy(next(r for r in b1b_eval["results"] if r["polytope_id"] == "KS_74_4_05"))
    forged["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    forged["source_provenance_paths"] = ["candidates[5]"]
    forged["b1_mark_provenance"]["source_record_ids"] = ["KS_74_3_99_ALIAS"]
    forged["b1_mark_provenance"]["source_provenance_paths"] = ["candidates[5]"]
    with pytest.raises(ValueError, match="Out-of-range|Layer 2"):
        rep._evaluate_b2_moritz_trilayers({"source_handoff_sha256": b1b_eval["source_handoff_sha256"], "results": [forged]})

    # 2. _replay_ecosmo_v2_parity AST invariant: reads boundary_references via Subscript with zero bare Name uses
    tree = ast.parse((TRACK_DIR / "reproduce.py").read_text(encoding="utf-8"))
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "_replay_ecosmo_v2_parity")
    sub_keys = {
        n.slice.value
        for n in ast.walk(fn)
        if isinstance(n, ast.Subscript)
        and isinstance(n.value, ast.Name)
        and n.value.id == "ecosmo_gate"
        and isinstance(n.slice, ast.Constant)
    }
    sub_count = sum(
        1
        for n in ast.walk(fn)
        if isinstance(n, ast.Subscript) and isinstance(n.value, ast.Name) and n.value.id == "ecosmo_gate"
    )
    name_count = sum(1 for n in ast.walk(fn) if isinstance(n, ast.Name) and n.id == "ecosmo_gate")
    assert "boundary_references" in sub_keys
    assert name_count - sub_count == 0

    v29_gate = clf.load_strict_json_decimal(str(rep.SCRATCH_ROOT / rep.INGESTED_REL_PATHS["E_cosmo_v2_9_design_gate"]))
    v29_rep = rep._replay_ecosmo_v2_parity(v29_gate)
    assert (v29_rep["boundary_references_passed"], v29_rep["boundary_references_total"]) == (9, 9)
    assert (v29_rep["boundary_references_t33_passed"], v29_rep["boundary_references_t33_total"]) == (3, 3)

    # 3. @swift-boron #9389 F1: active digest + field enforcement for B8b D12 physical handoff & all design_gate pins
    gate_doc = clf.load_strict_json_decimal(str(TRACK_DIR / "design_gate.json"))
    ingested_live: dict[str, dict[str, object]] = {}
    for k, rel_p in rep.INGESTED_REL_PATHS.items():
        raw_b = (rep.SCRATCH_ROOT / rel_p).read_bytes()
        ingested_live[k] = {
            "path": rel_p,
            "bytes": len(raw_b),
            "sha256": hashlib.sha256(raw_b).hexdigest(),
            "data": clf.loads_strict_json_decimal(raw_b.decode("utf-8")),
        }
    reg_live = rep._evaluate_link3_wave25_registry(ingested_live, gate_doc)
    assert reg_live["lanes"]["B8b_D12_D17"]["commit1_d12_sha256"] == "b635fd2e142f0c1fc94118ca543e257ce45c946c7c232f29aae53af0bfe332ec"
    assert reg_live["lanes"]["B8b_D12_D17"]["sealed_d17_sha256"] == "ff67a4801325fcddf0c2cc69004ed66bb984277449404b79e4922f4b8a1d2aa8"
    assert reg_live["lanes"]["B8b_D12_D17"]["commit1_d12_bytes_verified"] is True
    assert reg_live["lanes"]["B8d_D03"]["commit"] == "e38d0071"
    assert reg_live["lanes"]["B8e_D08"]["commit"] == "2eb32c42"
    assert reg_live["lanes"]["B9_D05"]["commit"] == "78c17684"
    assert reg_live["lanes"]["B10_D05"]["commit"] == "82501cf1"
    assert reg_live["lanes"]["C1b_D09_git"]["commit"] == "4c4cf0f32ce33651155a0585ecb9c1aa395eab90"
    assert reg_live["lanes"]["C2c_D04_git"]["commit"] == "91183672003c7e890786b2b3d2378bfd79ee0e7e"
    assert reg_live["co_lane_sealed_pins"]["E_cosmo_D124"]["mutants_as_expected"] == 48
    assert reg_live["co_lane_sealed_pins"]["E_BAO_8f66a65b"]["n_rays"] == 1440

    bad_sha_ing = copy.deepcopy(ingested_live)
    bad_sha_ing["B8b_d12_handoff"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="Upstream pin mismatch for B8b_d12_handoff"):
        rep._evaluate_link3_wave25_registry(bad_sha_ing, gate_doc)

    bad_claim_ing = copy.deepcopy(ingested_live)
    bad_claim_ing["B8b_d12_handoff"]["data"]["link3_full_pass_claimed"] = True
    with pytest.raises(ValueError, match="physical-only state"):
        rep._evaluate_link3_wave25_registry(bad_claim_ing, gate_doc)

    bad_full_marker_ing = copy.deepcopy(ingested_live)
    bad_full_marker_ing["B8b_d12_handoff"]["data"]["verdict_reason"] = "FULL_C1_C2_LINK4_SURVIVES"
    with pytest.raises(ValueError, match="FULL_C1_C2_LINK4_SURVIVES"):
        rep._evaluate_link3_wave25_registry(bad_full_marker_ing, gate_doc)

    bad_synth_ing = copy.deepcopy(ingested_live)
    bad_synth_ing["B8b_d12_handoff"]["data"]["verdict_reason"] = "Synthetic H4 leak"
    with pytest.raises(ValueError, match="synthetic marker"):
        rep._evaluate_link3_wave25_registry(bad_synth_ing, gate_doc)

    # 4. Repository hygiene: zero banned 3-letter tokens across tracked files
    banned = chr(111) + chr(114) + chr(120)
    for rel in (
        "classifier.py",
        "design_gate.json",
        "decisions.tsv",
        "reproduce.py",
        "lean_check.py",
        "make_figure.py",
        "test_gate.py",
        "test_matrix.py",
        "report.md",
        "lean/InverseFilterMatrix.lean",
    ):
        txt = (TRACK_DIR / rel).read_text(encoding="utf-8").lower()
        assert banned not in txt, f"Banned token in {rel}"


def test_boron_9389_f2_exhaustive_32768_aggregator_and_f3_single_caller() -> None:
    import itertools

    corridor_names = list(clf.ALLOWED_STATUSES_BY_CORRIDOR.keys())
    allowed_lists = [sorted(clf.ALLOWED_STATUSES_BY_CORRIDOR[name]) for name in corridor_names]
    total_combos = 0
    for vac in (False, True):
        for statuses in itertools.product(*allowed_lists):
            total_combos += 1
            slots = {name: {"required": True, "status": st} for name, st in zip(corridor_names, statuses)}
            agg = clf.aggregate_candidate(slots, vacuum_stabilized_and_derived=vac)
            assert agg["aggregate_status"] != "SURVIVES_DAY0"
            assert agg["gate_5_open"] is True
    assert total_combos == 32768

    # F3 check: axiverse evaluators run only inside parity/hardening replays (zero Link 3 / Gate 5 promotion calls)
    rep_src = (TRACK_DIR / "reproduce.py").read_text(encoding="utf-8")
    tree = ast.parse(rep_src)
    bundle_callers: list[str] = []
    eschema_callers: list[str] = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Attribute) and sub.attr == "evaluate_axiverse_7887dd4_bundle":
                    bundle_callers.append(node.name)
                if isinstance(sub, ast.Attribute) and sub.attr == "evaluate_axiverse_eschema_corridor":
                    eschema_callers.append(node.name)
    assert bundle_callers == ["_replay_bhsr_7887dd4_parity", "_replay_amd10_hardening", "_replay_amd10_hardening"]
    assert set(eschema_callers) == {"_replay_amd10_hardening"}


def test_amd10_ship_hardening_and_portable_paths() -> None:
    m = clf.load_strict_json(str(TRACK_DIR / "results" / "survival_matrix.json"))
    amd10 = m["amd10_hardening_replay"]
    assert amd10["q4_q7_narrow_d3_25_exact_125"] is True
    assert amd10["owner_fixtures_downgraded"] == 2
    assert amd10["omitted_applicable_3_of_3_downgraded"] is True
    assert amd10["eschema_parity_and_tamper_passed"] == 26
    assert amd10["eschema_parity_and_tamper_total"] == 26

    vendored_gate = TRACK_DIR / "inputs" / "e_axiverse_fa_036e2c03_design_gate.json"
    assert vendored_gate.exists()
    assert (
        hashlib.sha256(vendored_gate.read_bytes()).hexdigest()
        == "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268"
    )

    # @torus #12383: zero hardcoded user home directory literals across tracked text files
    forbidden_home = chr(47) + "Users" + chr(47)
    for path in sorted(TRACK_DIR.rglob("*")):
        if path.is_file() and path.suffix in {".py", ".json", ".md", ".tsv", ".lean"}:
            txt = path.read_text(encoding="utf-8")
            assert forbidden_home not in txt, f"Hardcoded user path in {path}"
