"""Frozen tests for the W50-XCINF-EIKONAL design gate and reducer."""
import copy
import importlib.util
import json
import math
import re
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
_SPEC = importlib.util.spec_from_file_location("w50_xcinf_verdict", LANE / "verdict.py")
V = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(V)
D = json.loads((LANE / "design_gate.json").read_text())
W49_LABEL = D["audited"]["label"]
OTHER_LABEL = D["audited"]["labels"][1]


def verified_fixture():
    variants = {n: {"min_delay_plus_err": 1e-5, "points": 100000} for n in D["p2"]["regulator"]["variants"]}
    boundary = [
        {
            "alpha": a,
            "points": 128,
            "phase_gap_scaled": 1e-3,
            "resolved_levels": 5,
            "gap1_finest_resolved": 1e-6,
            "ratio_max_resolved": 0.5,
            "gap1_max_all_levels": 1e-5,
            "gap2_max": 1e-6,
        }
        for a in D["p2"]["boundary"]["alphas"]
    ]
    return {
        "custody": {
            "origin_main_sha": D["audited"]["merged_main"],
            "merged_tree_equals_lane_tree": True,
            "task0_freeze_parent_is_baseline": True,
            "task0_bytes_identical": True,
            "w49_forbidden_ancestors_absent": True,
            "audit_forbidden_ancestors_absent": True,
            "integrity_manifest_ok": True,
            "mirror_identical": True,
            "replay_environment_ok": True,
            "reproduce_check_ok": True,
            "reproduce_label": W49_LABEL,
            "pytest_ok": True,
            "pytest_passed": 22,
            "lean_ok": True,
            "lean_theorems": 14,
            "lean_mutations_killed": 14,
            "isolated_child_processes": True,
        },
        "static": {"tautological_fields": [], "proof_language_hits": []},
        "report_numbers": {"checked": 60, "mismatches": [], "unsourced": []},
        "p1": {
            "rebuild": {k: 0.0 for k in D["p1"]["rebuild_tolerances"]},
            "c_hh_extracted_abs": 0.0,
            "species_signs_ok": True,
            "dense_pw": {
                "alpha_count": 1000,
                "focus_min_count": 100,
                "alpha_min": 1e-4,
                "alpha_max": 100.5,
                "max_integer_j": 60,
                "max_half_two_j": 79,
                "entries_checked": 300000,
                "resolved_negatives": 0,
                "min_eigenvalue_plus_10err": 1e-13,
            },
            "amd01": {
                "bounds_sha_ok": True,
                "gate_sha_ok": True,
                "acceptance_ok": True,
                "status_matches": True,
                "margin_max_rel": 0.0,
            },
            "species_horizon": {
                "root_1000_over_mp": 0.05,
                "root_1000_resolved": True,
                "binding_equals_horizon_all": False,
                "report_all_alpha_phrase": False,
            },
        },
        "p2": {
            "box": {
                "iteration_imaginary_verified": True,
                "w48_anchors_resolved": 2,
                "anchors_resolved": 77,
                "resolution_rel_max": 1e-8,
                "w48_anchor_min_delay_iter_sub_plus_err": 1.0,
                "remainder_vs_2pm_rel_max": 0.1,
                "im_remainder_scaled_max": 0.0,
            },
            "regulator": {
                "v0_reproduces_w49": True,
                "v0_rel_max": 0.0,
                "v0_min_delay_minus_err": 1e-5,
                "variants": variants,
            },
            "boundary": boundary,
            "dense_e2": {
                "points": 400000,
                "alpha_min": 1e-4,
                "alpha_max": 1000.0,
                "b_over_rs_min": 1.0,
                "b_over_rs_max": 10.0,
                "masses_ok": True,
                "sub_min_delay_minus_err": 1e-5,
                "heavy_min_delay_minus_err": 1e-5,
                "max_singular_excess": 0.0,
                "min_absorption_scaled": 0.0,
                "quadrature_errors_max": 1e-6,
                "quadrature_checks": 100,
            },
            "tp": {
                "points": 25000,
                "alpha_max": D["p2"]["tp"]["alpha_target"],
                "energy_max": 20.0,
                "min_delay_minus_err": 0.5,
                "max_singular_excess": 0.0,
                "min_absorption_scaled": 0.0,
                "quadrature_errors_max": 1e-6,
                "quadrature_checks": 200,
                "overlap_alpha1000": 1e-14,
                "junction_phase_gap_scaled": 1e-6,
                "junction_slope_gap_scaled": 1e-6,
                "junction_slope_fd_err": 1e-6,
            },
            "lit": {"checked": True, "matches_w49": True},
        },
        "p3": {
            "saddle": {"coeff_bJ": 4.0 / 3.0, "coeff_be": 7.0 / 3.0, "coeff_sin": 2.0, "configs": 4},
            "coupled": {"points": 100000, "w49_def_min_minus_err": 1e-5, "wigner_smith_min_plus_err": 1e-5},
            "pm_scope_max_ratio": 0.01,
        },
        "repair_sets": {
            "F0": W49_LABEL,
            "F1": W49_LABEL,
            "F2": W49_LABEL,
            "F3": W49_LABEL,
            "F123": W49_LABEL,
            "F0_matches_committed": True,
            "child_isolated": True,
        },
        "spark": {
            "host": "spark-0808",
            "arch": "aarch64",
            "paid_usd": 0,
            "max_workers": 3,
            "peak_rss_sum_mb": 500.0,
            "mem_available_kib": 8000000,
            "payload_sha_ok": True,
            "omp_threads": 2,
            "openblas_threads": 2,
        },
    }


def mutate(ev, path, value):
    keys = path.split(".")
    node = ev
    for k in keys[:-1]:
        node = node[int(k)] if isinstance(node, list) else node[k]
    last = keys[-1]
    if isinstance(node, list):
        node[int(last)] = value
    elif value is DELETE:
        del node[last]
    else:
        node[last] = value
    return ev


DELETE = object()
T = 4.0 / 3.0

CASES = [
    # (id, [(path, value), ...], expected verdict, expected trigger prefix or None)
    ("I1_missing", [("custody.lean_ok", DELETE)], V.INVALID, "I1_schema"),
    ("I1_nan", [("p2.tp.overlap_alpha1000", float("nan"))], V.INVALID, "I1_schema"),
    ("I1_inf", [("p2.dense_e2.max_singular_excess", float("inf"))], V.INVALID, "I1_schema"),
    ("I1_bool_as_int", [("custody.pytest_passed", True)], V.INVALID, "I1_schema"),
    ("I1_int_as_bool", [("custody.lean_ok", 1)], V.INVALID, "I1_schema"),
    ("I1_float_as_int", [("p2.dense_e2.points", 400000.0)], V.INVALID, "I1_schema"),
    ("I1_variant_missing", [("p2.regulator.variants.no_2pm", DELETE)], V.INVALID, "I1_schema"),
    ("I1_variant_nan", [("p2.regulator.variants.no_3pm.min_delay_plus_err", float("nan"))], V.INVALID, "I1_schema"),
    ("I1_boundary_key", [("p2.boundary.0.gap2_max", DELETE)], V.INVALID, "I1_schema"),
    ("I1_taut_kind", [("static.tautological_fields", [{"file": "a.py", "line": 1, "field": "x", "kind": "bogus"}])], V.INVALID, "I1_schema"),
    ("I1_hit_line", [("static.proof_language_hits", [{"line": 0, "text": "proof"}])], V.INVALID, "I1_schema"),
    ("I1_record_type", [("report_numbers.mismatches", [{"line": 3, "printed": 0.5}])], V.INVALID, "I1_schema"),
    ("I1_section_type", [("spark", [])], V.INVALID, "I1_schema"),
    ("I2", [("custody.origin_main_sha", "0" * 40)], V.INVALID, "I2_origin_main"),
    ("I3", [("custody.audit_forbidden_ancestors_absent", False)], V.INVALID, "I3_audit_ancestry"),
    ("I4", [("custody.replay_environment_ok", False)], V.INVALID, "I4_replay_environment"),
    ("I5_host", [("spark.host", "spark-5da5")], V.INVALID, "I5_spark_custody"),
    ("I5_arch", [("spark.arch", "x86_64")], V.INVALID, "I5_spark_custody"),
    ("I5_paid", [("spark.paid_usd", 0.01)], V.INVALID, "I5_spark_custody"),
    ("I5_workers", [("spark.max_workers", 4)], V.INVALID, "I5_spark_custody"),
    ("I5_workers_zero", [("spark.max_workers", 0)], V.INVALID, "I5_spark_custody"),
    ("I5_omp", [("spark.omp_threads", 4)], V.INVALID, "I5_spark_custody"),
    ("I5_openblas", [("spark.openblas_threads", 1)], V.INVALID, "I5_spark_custody"),
    ("I5_mem", [("spark.mem_available_kib", 4194303)], V.INVALID, "I5_spark_custody"),
    ("I5_rss", [("spark.peak_rss_sum_mb", 2500.5)], V.INVALID, "I5_spark_custody"),
    ("I5_rss_zero", [("spark.peak_rss_sum_mb", 0.0)], V.INVALID, "I5_spark_custody"),
    ("I5_payload", [("spark.payload_sha_ok", False)], V.INVALID, "I5_spark_custody"),
    ("I6_flag", [("p2.regulator.v0_reproduces_w49", False)], V.INVALID, "I6_v0_control"),
    ("I6_rel", [("p2.regulator.v0_rel_max", 2e-9)], V.INVALID, "I6_v0_control"),
    ("I7_label", [("repair_sets.F0", OTHER_LABEL)], V.INVALID, "I7_f0_control"),
    ("I7_match", [("repair_sets.F0_matches_committed", False)], V.INVALID, "I7_f0_control"),
    ("I8_report", [("report_numbers.checked", 59)], V.INVALID, "I8_coverage"),
    ("I8_pw_count", [("p1.dense_pw.alpha_count", 999)], V.INVALID, "I8_coverage"),
    ("I8_pw_focus", [("p1.dense_pw.focus_min_count", 99)], V.INVALID, "I8_coverage"),
    ("I8_pw_range", [("p1.dense_pw.alpha_max", 101.0)], V.INVALID, "I8_coverage"),
    ("I8_pw_j", [("p1.dense_pw.max_integer_j", 59)], V.INVALID, "I8_coverage"),
    ("I8_pw_2j", [("p1.dense_pw.max_half_two_j", 77)], V.INVALID, "I8_coverage"),
    ("I8_pw_entries", [("p1.dense_pw.entries_checked", 299999)], V.INVALID, "I8_coverage"),
    ("I8_box", [("p2.box.w48_anchors_resolved", 1)], V.INVALID, "I8_coverage"),
    ("I8_variants", [("p2.regulator.variants.ir_mu2_1e-4.points", 99999)], V.INVALID, "I8_coverage"),
    ("I8_boundary_alpha", [("p2.boundary.3.alpha", 31.0)], V.INVALID, "I8_coverage"),
    ("I8_boundary_points", [("p2.boundary.1.points", 127)], V.INVALID, "I8_coverage"),
    ("I8_e2_points", [("p2.dense_e2.points", 399999)], V.INVALID, "I8_coverage"),
    ("I8_e2_quad", [("p2.dense_e2.quadrature_checks", 99)], V.INVALID, "I8_coverage"),
    ("I8_e2_alpha", [("p2.dense_e2.alpha_max", 1001.0)], V.INVALID, "I8_coverage"),
    ("I8_e2_b", [("p2.dense_e2.b_over_rs_min", 0.9)], V.INVALID, "I8_coverage"),
    ("I8_e2_masses", [("p2.dense_e2.masses_ok", False)], V.INVALID, "I8_coverage"),
    ("I8_tp_points", [("p2.tp.points", 24999)], V.INVALID, "I8_coverage"),
    ("I8_tp_quad", [("p2.tp.quadrature_checks", 199)], V.INVALID, "I8_coverage"),
    ("I8_tp_alpha", [("p2.tp.alpha_max", 1.0e6)], V.INVALID, "I8_coverage"),
    ("I8_tp_energy", [("p2.tp.energy_max", 19.0)], V.INVALID, "I8_coverage"),
    ("I8_saddle", [("p3.saddle.configs", 3)], V.INVALID, "I8_coverage"),
    ("I8_coupled", [("p3.coupled.points", 99999)], V.INVALID, "I8_coverage"),
    ("I9_custody", [("custody.isolated_child_processes", False)], V.INVALID, "I9_isolation"),
    ("I9_repair", [("repair_sets.child_isolated", False)], V.INVALID, "I9_isolation"),
    ("I10", [("repair_sets.F2", "BOGUS")], V.INVALID, "I10_labels"),
    ("I11", [("p2.box.iteration_imaginary_verified", False)], V.INVALID, "I11_iteration_identity"),
    ("R1_tree", [("custody.merged_tree_equals_lane_tree", False)], V.REFUTED, "R1_custody"),
    ("R1_parent", [("custody.task0_freeze_parent_is_baseline", False)], V.REFUTED, "R1_custody"),
    ("R1_bytes", [("custody.task0_bytes_identical", False)], V.REFUTED, "R1_custody"),
    ("R1_ancestry", [("custody.w49_forbidden_ancestors_absent", False)], V.REFUTED, "R1_custody"),
    ("R1_manifest", [("custody.integrity_manifest_ok", False)], V.REFUTED, "R1_custody"),
    ("R1_mirror", [("custody.mirror_identical", False)], V.REFUTED, "R1_custody"),
    ("R1_reproduce", [("custody.reproduce_check_ok", False)], V.REFUTED, "R1_custody"),
    ("R1_reproduce_f0", [("custody.reproduce_check_ok", False), ("repair_sets.F0", OTHER_LABEL)], V.REFUTED, "R1_custody"),
    ("R1_label", [("custody.reproduce_label", OTHER_LABEL)], V.REFUTED, "R1_custody"),
    ("R1_pytest", [("custody.pytest_ok", False)], V.REFUTED, "R1_custody"),
    ("R1_pytest_count", [("custody.pytest_passed", 21)], V.REFUTED, "R1_custody"),
    ("R1_lean", [("custody.lean_ok", False)], V.REFUTED, "R1_custody"),
    ("R1_lean_count", [("custody.lean_theorems", 13), ("custody.lean_mutations_killed", 13)], V.REFUTED, "R1_custody"),
    ("R1_mutations", [("custody.lean_mutations_killed", 13)], V.REFUTED, "R1_custody"),
    ("R2_F1", [("repair_sets.F1", OTHER_LABEL)], V.REFUTED, "R2_repair_flip"),
    ("R2_F2", [("repair_sets.F2", OTHER_LABEL)], V.REFUTED, "R2_repair_flip"),
    ("R2_F3", [("repair_sets.F3", OTHER_LABEL)], V.REFUTED, "R2_repair_flip"),
    ("R2_F123", [("repair_sets.F123", OTHER_LABEL)], V.REFUTED, "R2_repair_flip"),
    ("R3_count", [("p1.dense_pw.resolved_negatives", 1)], V.REFUTED, "R3_dense_pw"),
    ("R3_min", [("p1.dense_pw.min_eigenvalue_plus_10err", -1e-15)], V.REFUTED, "R3_dense_pw"),
    ("R4_sub", [("p2.dense_e2.sub_min_delay_minus_err", 0.0)], V.REFUTED, "R4_dense_e2"),
    ("R4_heavy", [("p2.dense_e2.heavy_min_delay_minus_err", -1e-9)], V.REFUTED, "R4_dense_e2"),
    ("R4_v0", [("p2.regulator.v0_min_delay_minus_err", 0.0)], V.REFUTED, "R4_dense_e2"),
    ("R4_excess", [("p2.dense_e2.max_singular_excess", 2e-9)], V.REFUTED, "R4_dense_e2"),
    ("R4_absorption", [("p2.dense_e2.min_absorption_scaled", -2e-13)], V.REFUTED, "R4_dense_e2"),
    ("R4_quad", [("p2.dense_e2.quadrature_errors_max", 3e-3)], V.REFUTED, "R4_dense_e2"),
    ("R5_phase", [("p2.boundary.0.phase_gap_scaled", 6e-3)], V.REFUTED, "R5_boundary"),
    ("R5_second", [("p2.boundary.1.gap2_max", 2e-4)], V.REFUTED, "R5_boundary"),
    ("R5_ratio", [("p2.boundary.2.ratio_max_resolved", 0.7)], V.REFUTED, "R5_boundary"),
    ("R5_finest", [("p2.boundary.3.gap1_finest_resolved", 2e-4)], V.REFUTED, "R5_boundary"),
    ("R5_unresolved", [("p2.boundary.0.resolved_levels", 1), ("p2.boundary.0.gap1_max_all_levels", 2e-4)], V.REFUTED, "R5_boundary"),
    ("R5_unresolved_ratio_ignored", [("p2.boundary.0.resolved_levels", 1), ("p2.boundary.0.ratio_max_resolved", 0.9)], V.VERIFIED, None),
    ("R5_resolved_allgap_ignored", [("p2.boundary.0.gap1_max_all_levels", 2e-4)], V.VERIFIED, None),
    ("R6_delay", [("p2.tp.min_delay_minus_err", 0.0)], V.REFUTED, "R6_tp"),
    ("R6_excess", [("p2.tp.max_singular_excess", 2e-9)], V.REFUTED, "R6_tp"),
    ("R6_absorption", [("p2.tp.min_absorption_scaled", -2e-13)], V.REFUTED, "R6_tp"),
    ("R6_quad", [("p2.tp.quadrature_errors_max", 3e-3)], V.REFUTED, "R6_tp"),
    ("R6_overlap", [("p2.tp.overlap_alpha1000", 2e-10)], V.REFUTED, "R6_tp"),
    ("R6_junction_phase", [("p2.tp.junction_phase_gap_scaled", 6e-3)], V.REFUTED, "R6_tp"),
    ("R6_junction_slope", [("p2.tp.junction_slope_gap_scaled", 2e-4)], V.REFUTED, "R6_tp"),
    ("R6_junction_unresolved", [("p2.tp.junction_slope_gap_scaled", 2e-4), ("p2.tp.junction_slope_fd_err", 1e-4)], V.VERIFIED, None),
    ("R7_z", [("p1.rebuild.z_inf", 2e-9)], V.REFUTED, "R7_rebuild"),
    ("R7_rho", [("p1.rebuild.rho_endpoints", 2e-3)], V.REFUTED, "R7_rebuild"),
    ("R7_hilbert", [("p1.rebuild.hilbert", 2e-8)], V.REFUTED, "R7_rebuild"),
    ("R7_residues", [("p1.rebuild.residues", 2e-12)], V.REFUTED, "R7_rebuild"),
    ("R7_taylor", [("p1.rebuild.taylor", 2e-6)], V.REFUTED, "R7_rebuild"),
    ("R7_c2", [("p1.rebuild.c2", 2e-6)], V.REFUTED, "R7_rebuild"),
    ("R7_species", [("p1.rebuild.species_root", 0.02)], V.REFUTED, "R7_rebuild"),
    ("R7_signs", [("p1.species_signs_ok", False)], V.REFUTED, "R7_rebuild"),
    ("R7_bounds", [("p1.amd01.bounds_sha_ok", False)], V.REFUTED, "R7_rebuild"),
    ("R7_gate", [("p1.amd01.gate_sha_ok", False)], V.REFUTED, "R7_rebuild"),
    ("R7_status", [("p1.amd01.status_matches", False)], V.REFUTED, "R7_rebuild"),
    ("R7_margin", [("p1.amd01.margin_max_rel", 2e-3)], V.REFUTED, "R7_rebuild"),
    ("R8_high", [("p3.saddle.coeff_bJ", T * (1 + 2e-4))], V.REFUTED, "R8_saddle"),
    ("R8_low", [("p3.saddle.coeff_bJ", T * (1 - 2e-4))], V.REFUTED, "R8_saddle"),
    ("R8_within", [("p3.saddle.coeff_bJ", T * (1 + 5e-5))], V.VERIFIED, None),
    ("A1_mismatch", [("report_numbers.mismatches", [{"line": 3, "printed": "0.5"}])], V.AMENDED, "A1_report_numbers"),
    ("A1_unsourced", [("report_numbers.unsourced", [{"line": 9, "printed": "27.0 s"}])], V.AMENDED, "A1_report_numbers"),
    ("A2", [("static.tautological_fields", [{"file": "e1_precision.py", "line": 10, "field": "c_hh_strict", "kind": "literal_gated_field"}])], V.AMENDED, "A2_tautology"),
    ("A3", [("p2.box.w48_anchor_min_delay_iter_sub_plus_err", -1.0)], V.AMENDED, "A3_box_rootcause"),
    ("A4", [("p2.box.remainder_vs_2pm_rel_max", 0.6)], V.AMENDED, "A4_2pm_underived"),
    ("A5", [("p2.box.im_remainder_scaled_max", 2e-9)], V.AMENDED, "A5_absorptive_dropped"),
    ("A6", [("p2.regulator.variants.flip_2pm.min_delay_plus_err", -1e-6)], V.AMENDED, "A6_inserted_dependence"),
    ("A7_ir", [("p2.regulator.variants.ir_mu2_1e-10.min_delay_plus_err", -1e-6)], V.AMENDED, "A7_ir_dependence"),
    ("A7_nonuniversal", [("p2.regulator.variants.nonuniversal.min_delay_plus_err", -1e-6)], V.AMENDED, "A7_ir_dependence"),
    ("A8", [("p2.regulator.variants.reg3pm_mu10.min_delay_plus_err", -1e-6)], V.AMENDED, "A8_regulator_dependence"),
    ("A9", [("static.proof_language_hits", [{"line": 47, "text": "step-halving proof"}])], V.AMENDED, "A9_proof_language"),
    ("A10", [("p3.coupled.wigner_smith_min_plus_err", -1e-6)], V.AMENDED, "A10_wigner_smith"),
    ("A10_w49_nonpositive", [("p3.coupled.wigner_smith_min_plus_err", -1e-6), ("p3.coupled.w49_def_min_minus_err", 0.0)], V.VERIFIED, None),
    ("A11", [("p3.pm_scope_max_ratio", 0.1)], V.AMENDED, "A11_pm_scope"),
    ("A12_z", [("p1.rebuild.z_inf", 1e-12)], V.AMENDED, "A12_rebuild_precision"),
    ("A12_margin", [("p1.amd01.margin_max_rel", 1e-6)], V.AMENDED, "A12_rebuild_precision"),
    ("A13_root", [("p1.species_horizon.root_1000_over_mp", 0.01)], V.AMENDED, "A13_species_scope"),
    ("A13_root_unresolved", [("p1.species_horizon.root_1000_over_mp", 0.01), ("p1.species_horizon.root_1000_resolved", False)], V.VERIFIED, None),
    ("A13_phrase", [("p1.species_horizon.binding_equals_horizon_all", True), ("p1.species_horizon.report_all_alpha_phrase", True)], V.AMENDED, "A13_species_scope"),
    ("A13_no_phrase", [("p1.species_horizon.binding_equals_horizon_all", True)], V.VERIFIED, None),
    ("A14", [("p2.lit.matches_w49", False)], V.AMENDED, "A14_literature"),
    ("A14_unchecked", [("p2.lit.checked", False), ("p2.lit.matches_w49", False)], V.VERIFIED, None),
    ("A15", [("p1.amd01.acceptance_ok", False)], V.AMENDED, "A15_amd01_acceptance"),
    ("A6_v0_nonpositive", [("p2.regulator.v0_min_delay_minus_err", -1e-6), ("p2.regulator.variants.no_2pm.min_delay_plus_err", -1e-6)], V.REFUTED, "R4_dense_e2"),
    ("host_suffix", [("spark.host", "spark-0808.local")], V.VERIFIED, None),
]


def test_fixture_is_verified():
    ev = verified_fixture()
    assert V.validate(D["evidence_schema"], ev) == []
    out = V.evaluate(ev)
    assert out == {"verdict": V.VERIFIED, "invalid": [], "schema_errors": [], "refute": [], "amend": []}


@pytest.mark.parametrize("cid,muts,expected,trigger", CASES, ids=[c[0] for c in CASES])
def test_trigger(cid, muts, expected, trigger):
    ev = verified_fixture()
    for path, value in muts:
        mutate(ev, path, value)
    out = V.evaluate(ev)
    assert out["verdict"] == expected, (cid, out)
    fired = out["invalid"] + out["refute"] + out["amend"]
    if trigger is None:
        assert fired == []
    else:
        assert any(f.split(":")[0] == trigger for f in fired), (cid, out)


def test_every_frozen_trigger_is_exercised():
    exercised = {c[3] for c in CASES if c[3] is not None}
    frozen = set()
    for group in D["triggers"].values():
        frozen |= set(group)
    assert exercised == frozen


def test_precedence():
    ev = verified_fixture()
    mutate(ev, "static.proof_language_hits", [{"line": 47, "text": "proof"}])
    assert V.evaluate(ev)["verdict"] == V.AMENDED
    mutate(ev, "repair_sets.F2", OTHER_LABEL)
    assert V.evaluate(ev)["verdict"] == V.REFUTED
    mutate(ev, "spark.paid_usd", 5)
    out = V.evaluate(ev)
    assert out["verdict"] == V.INVALID
    assert out["refute"] == ["R2_repair_flip"] and out["amend"] == ["A9_proof_language"]


def test_reducer_is_pure():
    ev = verified_fixture()
    snap = copy.deepcopy(ev)
    V.evaluate(ev)
    assert ev == snap


def test_design_gate_contract():
    assert D["verdicts"] == ["VERIFIED", "AMENDED", "REFUTED", "INVALID_AUDIT_FAIL_CLOSED"]
    assert D["precedence"] == ["INVALID_AUDIT_FAIL_CLOSED", "REFUTED", "AMENDED", "VERIFIED"]
    assert [V.VERIFIED, V.AMENDED, V.REFUTED, V.INVALID] == D["verdicts"]
    a = D["audited"]
    assert a["merged_main"] == "731667c77a853149b5156509b66de45c74ccb138"
    assert a["lane_commit"] == "81de0468d4f10f353077a0cc07da18413bb910df"
    assert a["task0_freeze"] == "8e8ddab69724386b5d88b5dae851f116958b535f"
    assert a["lane_tree"] == "8d701b385150a13fda31cb4ae7a22f3ecc5b5b74"
    assert a["label"] in a["labels"] and len(a["labels"]) == 3
    assert D["forbidden_ancestors"] == [
        "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
        "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
        "417c8bef2b3726c30a28f50eb7ae417347029945",
        "1f63a926e7cb3d70c21635b74ee96f8847aefbf9",
    ]
    s = D["spark"]
    assert (s["host"], s["address"], s["arch"]) == ("spark-0808", "100.76.107.42", "aarch64")
    assert s["slim_base"] == D["forbidden_ancestors"][3]
    assert (s["max_workers"], s["omp_threads"], s["openblas_threads"]) == (3, 2, 2)
    assert s["min_mem_available_kib"] == 4 * 1024 * 1024
    assert s["max_peak_rss_sum_mb"] == 2500.0 and s["paid_usd"] == 0
    assert s["max_archive_gzip_bytes"] == 2500000
    assert D["p1"]["amd01"]["bounds_sha256"] == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
    for tol in D["p1"]["rebuild_tolerances"].values():
        assert 0 < tol["amend"] < tol["refute"]
    assert D["p1"]["amd01"]["margin_amend_rel"] < D["p1"]["amd01"]["margin_refute_rel"]
    reg = D["p2"]["regulator"]
    groups = reg["inserted_group"] + reg["ir_group"] + reg["regulator_group"]
    assert sorted(groups) == sorted(reg["variants"]) and len(set(groups)) == len(groups)
    assert set(reg["definitions"]) == set(reg["variants"])
    b = D["p2"]["boundary"]
    assert b["alphas"] == [1.0, 2.5, 25.0, 32.0]
    steps = b["first_order_steps"]
    assert all(steps[i + 1] == steps[i] / 2 for i in range(len(steps) - 1))
    assert math.isclose(D["p2"]["tp"]["alpha_target"], (20.0 / D["p1"]["species_horizon"]["tp_mass_over_mp"]) ** 2, rel_tol=1e-12)
    assert D["p3"]["theta_3pm_target_bJ"] == 4.0 / 3.0
    assert set(D["repair_set_mapping"]) == {"F0", "F1", "F2", "F3", "F123", "execution"}


def test_schema_kinds_known():
    kinds = {"str", "bool", "int", "num", "taut_list", "hit_list", "record_list", "variant_map", "boundary_list"}

    def leaves(node):
        if isinstance(node, dict):
            for v in node.values():
                yield from leaves(v)
        else:
            yield node

    assert set(leaves(D["evidence_schema"])) <= kinds


def test_task0_hygiene():
    token = chr(111) + chr(114) + chr(120)
    retired = "".join(["ab0a", "e252"])
    for rel in D["audited"]["task0_files"]:
        text = (LANE / rel).read_text()
        assert token not in text.lower(), rel
        assert retired not in text, rel
        assert not re.search("W26" + r"-1(?!R)", text), rel
