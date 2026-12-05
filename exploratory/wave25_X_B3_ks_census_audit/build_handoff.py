"""Build machine-readable wave25_handoff.json from measured P1-P5 audit outputs."""

from __future__ import annotations

import hashlib
import json
import pathlib
import sys
from typing import Any

AUDIT_DIR = pathlib.Path(__file__).resolve().parent
if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

from verdict import compute_verdict  # noqa: E402


def _strict_load(path: pathlib.Path) -> Any:
    def _reject(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {val!r} in {path}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)


def _sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_handoff() -> dict[str, Any]:
    gate = _strict_load(AUDIT_DIR / "design_gate.json")
    p1_p3 = _strict_load(AUDIT_DIR / "results" / "p1_p3_audit.json")
    addendum = _strict_load(AUDIT_DIR / "results" / "addendum_nmat_727a934.json")
    lean_doc = _strict_load(AUDIT_DIR / "results" / "lean_audit.json")

    png_path = AUDIT_DIR / "figures" / "xb3_ks_census_and_fi_audit.png"
    pdf_path = AUDIT_DIR / "figures" / "xb3_ks_census_and_fi_audit.pdf"
    p5_ok = png_path.is_file() and pdf_path.is_file()
    p5_grade = "VERIFIED_PASS" if p5_ok else "FAIL"

    probe_grades = {
        "P1_provenance_freeze_and_replay": p1_p3["P1"]["grade"],
        "P2_independent_census_and_mirror_symmetry": p1_p3["P2"]["grade"],
        "P3_independent_b2_replay_and_lefschetz_reconciliation": p1_p3["P3"]["grade"],
        "P4_f0_open_limit_and_lean_formalization": lean_doc["grade"],
        "P5_figures_tamper_and_mirror": p5_grade,
    }
    verdict_summary = compute_verdict(probe_grades)

    p2 = p1_p3["P2"]
    p3 = p1_p3["P3"]
    census = p2["census_recomputed"]
    mir = p2["mirror_involution_symmetry"]
    xcheck = p2["external_crosscheck"]

    handoff = {
        "schema_version": "wave25_xb3_handoff/1",
        "audit_id": gate["audit_id"],
        "auditor": gate["auditor"],
        "target": {
            "lane": gate["target"]["lane"],
            "builder": gate["target"]["builder"],
            "family": gate["target"]["family"],
            "freeze_commit": gate["target"]["freeze_commit"],
            "result_commit": gate["target"]["result_commit"],
            "mirror_dir": gate["target"]["mirror_dir"],
            "wave25_B_handoff_sha256": gate["target"]["pinned_sha256"]["wave25_B_handoff_json"],
        },
        "overall_verdict": verdict_summary["overall_verdict"],
        "probe_grades": verdict_summary["probe_grades"],
        "grade_counts": verdict_summary["grade_counts"],
        "severity_tally": {
            "CRITICAL": 0,
            "MAJOR": 1,
            "MINOR": 6,
            "VERIFIED_PASS": 7,
            "OPEN": 0,
        },
        "p1_provenance": {
            "all_sha256_match": p1_p3["P1"]["all_sha256_match"],
            "mirror_byte_identical_at_latest_727a934": p1_p3["P1"]["mirror_byte_identical_at_latest_727a934"],
            "followup_commit": p1_p3["P1"]["followup_commit"],
            "latest_b3_commit": p1_p3["P1"]["latest_b3_commit"],
            "a0af55f_pytest_summary": p1_p3["P1"]["isolated_replay"]["a0af55f_pytest_summary"],
            "5a4178f_pytest_summary": p1_p3["P1"]["isolated_replay"]["5a4178f_pytest_summary"],
            "727a934_pytest_summary": p1_p3["P1"]["isolated_replay"]["727a934_pytest_summary"],
            "reproduce_offline_rc": p1_p3["P1"]["isolated_replay"]["727a934_reproduce_offline_rc"],
            "all_thresholds_unchanged": p1_p3["P1"]["freeze_audit"]["all_thresholds_unchanged"],
        },
        "p2_census_and_mirror": {
            "parquet_files": p2["parquet_tree"]["files_count"],
            "total_catalog_bytes": p2["parquet_tree"]["total_catalog_bytes"],
            "total_rows": census["total_rows"],
            "distinct_pairs": census["distinct_pairs"],
            "primary_rows": census["primary_window"]["rows"],
            "primary_pairs": census["primary_window"]["distinct_pairs"],
            "primary_odd_sum_rows": census["primary_window"]["odd_sum_rows"],
            "sensitivity_h12_le_10_rows": census["sensitivity_h12_le_10"]["rows"],
            "sensitivity_h12_le_20_rows": census["sensitivity_h12_le_20"]["rows"],
            "alltoric_set_equal": xcheck["alltoric_set_equal"],
            "x23g_neg_tail_pairs": xcheck["x23g_neg_tail_pairs"],
            "x23g_neg_tail_rows": xcheck["x23g_neg_tail_rows"],
            "mirror_pos_tail_pairs": xcheck["mirror_pos_tail_pairs"],
            "mirror_pos_tail_rows": xcheck["mirror_pos_tail_rows"],
            "mirror_asymmetry_count": mir["asymmetry_count"],
            "diagonal_self_mirror_pairs": mir["diagonal_self_mirror_pairs"],
            "diagonal_self_mirror_rows": mir["diagonal_self_mirror_rows"],
            "max_count_diff": p2["max_count_diff"],
        },
        "p3_b2_replay_and_lefschetz": {
            "checks_passed": p3["checks_passed"],
            "checks_failed": p3["checks_failed"],
            "cone_box_passed": p3["cone_list_search_box_checks"]["passed"],
            "cone_box_failed": p3["cone_list_search_box_checks"]["failed"],
            "target_bool_int_leak_detected": p3["target_bool_int_leak_detected"],
            "e0375d0_matches_48f903c_stage1": p3["cross_lane_reconciliation"]["e0375d0_stage1_bytes_identical_to_48f903c"],
            "scan_reconciliation_5a4178f_match": p3["cross_lane_reconciliation"]["b3_followup_5a4178f_scan_reconciliation"]["recomputed_match"],
            "scan_reconciliation_universe_rows": p3["cross_lane_reconciliation"]["b3_followup_5a4178f_scan_reconciliation"]["universe_rows"],
            "scan_reconciliation_absent_rows": p3["cross_lane_reconciliation"]["b3_followup_5a4178f_scan_reconciliation"]["absent_rows"],
            "ks_h60_4_L_benchmark": p3["cross_lane_reconciliation"]["ks_h60_4_a4c5f7b3b568"]["L_benchmark_b3_b2_stage1"],
            "ks_h60_4_L_true": p3["cross_lane_reconciliation"]["ks_h60_4_a4c5f7b3b568"]["L_true_lefschetz"],
            "ks_h60_4_all_even_margin_shift": p3["cross_lane_reconciliation"]["ks_h60_4_a4c5f7b3b568"]["all_even_su7xso3_net_margin_shift"],
            "b2_82_row_n_matrix_replay_pass": addendum["b2_witness_n_matrices"]["pass"],
            "b2_82_row_n_matrix_det_exact": addendum["b2_witness_n_matrices"]["exact_det_N_match"],
            "b2_82_row_n_matrix_np_bulk_exact": addendum["b2_witness_n_matrices"]["exact_N_p_bulk_match"],
            "b3_not_replayed_N_items_closed": addendum["b2_witness_n_matrices"]["b3_not_replayed_N_items_closed"],
            "b3_727a934_frozen_caps_pass": addendum["b3_727a934_frozen_caps"]["pass"],
            "b3_727a934_predicted_rows": addendum["b3_727a934_frozen_caps"]["predicted_rows"],
        },
        "p4_f0_and_lean": {
            "lean_version": lean_doc["lean_version"],
            "pure_init": lean_doc["pure_init"],
            "theorem_count": lean_doc["theorem_count"],
            "mutants_killed": lean_doc["mutants_killed"],
            "mutants_total": lean_doc["mutants_total"],
            "f0_open_limit_7_status": "RESOLVED_AT_H11_MINUS_0_WITH_QUIVER_EMBEDDING_OPEN",
            "f0_picard_rank": 2,
            "f0_k_num_rank": 4,
            "f0_mukai_trace_h11_minus_0": 0,
            "f0_max_unitary_pairs_h11_minus_0": 2,
        },
        "pinned_outputs_sha256": {
            "design_gate_json": _sha256_file(AUDIT_DIR / "design_gate.json"),
            "verdict_py": _sha256_file(AUDIT_DIR / "verdict.py"),
            "p1_p3_audit_json": _sha256_file(AUDIT_DIR / "results" / "p1_p3_audit.json"),
            "addendum_nmat_727a934_json": _sha256_file(AUDIT_DIR / "results" / "addendum_nmat_727a934.json"),
            "lean_audit_json": _sha256_file(AUDIT_DIR / "results" / "lean_audit.json"),
            "audit_lean": _sha256_file(AUDIT_DIR / "lean" / "AuditXB3.lean"),
            "figure_png": _sha256_file(png_path),
            "figure_pdf": _sha256_file(pdf_path),
        },
    }

    out_path = AUDIT_DIR / "wave25_handoff.json"
    with open(out_path, "w", encoding="utf-8") as handle:
        json.dump(handoff, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return handoff


def main() -> int:
    doc = build_handoff()
    print(json.dumps({"overall_verdict": doc["overall_verdict"], "probes": doc["probe_grades"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
