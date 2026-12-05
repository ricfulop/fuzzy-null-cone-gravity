"""Comprehensive audit verification suite for Wave 25 X-B3 (Probes P1-P5)."""

from __future__ import annotations

import json
import os
import pathlib
import subprocess
import sys

import pytest

AUDIT_DIR = pathlib.Path(__file__).resolve().parents[1]
if str(AUDIT_DIR) not in sys.path:
    sys.path.insert(0, str(AUDIT_DIR))

from audit_b3 import TARGET_REL, TARGET_REV, parse_int_strict  # noqa: E402
from verdict import compute_verdict  # noqa: E402


def _strict_load(path: pathlib.Path) -> dict:
    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=lambda c: (_ for _ in ()).throw(ValueError(c)),
    )


def test_p1_provenance_pins_and_isolated_replay() -> None:
    p1_p3 = _strict_load(AUDIT_DIR / "results" / "p1_p3_audit.json")
    p1 = p1_p3["P1"]
    assert p1["grade"] == "AMENDED"
    assert all(p1["ancestry"].values())
    assert p1["all_sha256_match"] is True
    assert p1["mirror_byte_identical_at_latest_727a934"] is True
    assert p1["isolated_replay"]["a0af55f_reproduce_offline_rc"] == 0
    assert p1["isolated_replay"]["a0af55f_pytest_rc"] == 0
    assert p1["isolated_replay"]["a0af55f_pytest_summary"] == "54 passed"
    assert p1["isolated_replay"]["5a4178f_reproduce_offline_rc"] == 0
    assert p1["isolated_replay"]["5a4178f_pytest_rc"] == 0
    assert p1["isolated_replay"]["5a4178f_pytest_summary"] == "69 passed"
    assert p1["isolated_replay"]["727a934_reproduce_offline_rc"] == 0
    assert p1["isolated_replay"]["727a934_pytest_rc"] == 0
    assert p1["isolated_replay"]["727a934_pytest_summary"] == "71 passed"
    assert p1["freeze_audit"]["all_thresholds_unchanged"] is True
    assert [g["id"] for g in p1["minor_gaps"]] == ["X00", "X01", "X02", "X03"]


def test_addendum_82_n_matrices_and_727a934_frozen_caps() -> None:
    add = _strict_load(AUDIT_DIR / "results" / "addendum_nmat_727a934.json")
    assert add["all_pass"] is True
    nm = add["b2_witness_n_matrices"]
    assert nm["sha256_match"] is True
    assert nm["total_rows"] == 82
    assert nm["symmetric_matrices"] == 82
    assert nm["exact_det_N_match"] == 82
    assert nm["exact_N_p_bulk_match"] == 82
    assert nm["exact_Q_PFV_match"] == 82
    assert nm["stage1_stored_witnesses_matched"] == 80
    assert nm["b3_not_replayed_N_items_closed"] == 10
    assert nm["orome_conifold_bulk_note"]["bulk_indices_1_to_4_exact"] is True
    fc = add["b3_727a934_frozen_caps"]
    assert fc["pass"] is True
    assert fc["predicted_pairs"] == 38
    assert fc["predicted_rows"] == 164
    assert fc["mismatched_pairs"] == []


def test_p2_independent_census_and_mirror_symmetry() -> None:
    p2 = _strict_load(AUDIT_DIR / "results" / "p1_p3_audit.json")["P2"]
    assert p2["grade"] == "VERIFIED_PASS"
    assert p2["max_count_diff"] == 0
    c = p2["census_recomputed"]
    assert c["total_rows"] == 473800776
    assert c["distinct_pairs"] == 30108
    assert c["duplicate_pairs"] == 0
    assert c["primary_window"]["rows"] == 6472
    assert c["primary_window"]["distinct_pairs"] == 265
    assert c["primary_window"]["odd_sum_rows"] == 622
    assert c["controls"]["(43,3)"] == 1
    assert c["controls"]["(45,3)"] == 2
    assert c["controls"]["(60,4)"] == 31
    assert c["controls"]["(61,4)"] == 11
    assert c["controls"]["(69,3)"] == 18
    mir = p2["mirror_involution_symmetry"]
    assert mir["all_30108_pairs_exact_count_symmetric"] is True
    assert mir["asymmetry_count"] == 0
    assert mir["diagonal_self_mirror_pairs"] == 136
    assert mir["diagonal_self_mirror_rows"] == 15066976


def test_p3_b2_replay_bool_leak_and_lefschetz_shift() -> None:
    p3 = _strict_load(AUDIT_DIR / "results" / "p1_p3_audit.json")["P3"]
    assert p3["grade"] == "AMENDED"
    assert p3["checks_passed"] == 1023
    assert p3["checks_failed"] == 0
    assert p3["cone_list_search_box_checks"] == {"passed": 42, "failed": 0}
    assert p3["target_bool_int_leak_detected"] is True
    with pytest.raises(TypeError):
        parse_int_strict(True)
    rec = p3["cross_lane_reconciliation"]
    assert rec["e0375d0_stage1_bytes_identical_to_48f903c"] is True
    sr = rec["b3_followup_5a4178f_scan_reconciliation"]
    assert sr["recomputed_match"] is True
    assert sr["universe_rows"] == 715
    assert sr["absent_rows"] == 490
    assert sr["primary_distinct_scanned_bounds"] == [172, 173]
    assert rec["ks_h60_4_a4c5f7b3b568"]["L_benchmark_b3_b2_stage1"] == "33"
    assert rec["ks_h60_4_a4c5f7b3b568"]["L_true_lefschetz"] == "32"
    assert rec["ks_h60_4_a4c5f7b3b568"]["all_even_su7xso3_net_margin_shift"] == "73/4 -> 69/4"


def test_p4_lean_pure_init_and_all_five_mutants() -> None:
    lean = _strict_load(AUDIT_DIR / "results" / "lean_audit.json")
    assert lean["grade"] == "VERIFIED_PASS"
    assert lean["pure_init"] is True
    assert lean["theorem_count"] == 18
    assert lean["mutants_killed"] == 5 == lean["mutants_total"]
    assert lean["checks"]["compiles"] is True
    assert lean["checks"]["no_sorry"] is True
    assert lean["checks"]["no_warning_text"] is True
    assert lean["checks"]["no_native_decide"] is True
    assert lean["checks"]["axioms_subset"] is True
    assert lean["checks"]["axioms_cover_all_theorems"] is True
    for thm, ax_list in lean["axioms"].items():
        assert "Classical.choice" not in ax_list, f"Unexpected Classical.choice in {thm}"


def test_p5_figure_pdffonts_arial_only() -> None:
    png = AUDIT_DIR / "figures" / "xb3_ks_census_and_fi_audit.png"
    pdf = AUDIT_DIR / "figures" / "xb3_ks_census_and_fi_audit.pdf"
    assert png.is_file() and png.stat().st_size > 10_000
    assert pdf.is_file() and pdf.stat().st_size > 10_000
    res = subprocess.run(
        ["/opt/homebrew/bin/pdffonts", str(pdf)],
        capture_output=True,
        text=True,
        check=True,
    )
    lines = [ln for ln in res.stdout.splitlines()[2:] if ln.strip()]
    assert len(lines) >= 1
    for ln in lines:
        font_name = ln.split()[0]
        assert "Arial" in font_name, f"Non-Arial font embedded: {font_name}"


def test_verdict_from_measured_outputs_only() -> None:
    p1_p3 = _strict_load(AUDIT_DIR / "results" / "p1_p3_audit.json")
    lean = _strict_load(AUDIT_DIR / "results" / "lean_audit.json")
    handoff = _strict_load(AUDIT_DIR / "wave25_handoff.json")
    computed = compute_verdict(
        {
            "P1_provenance_freeze_and_replay": p1_p3["P1"]["grade"],
            "P2_independent_census_and_mirror_symmetry": p1_p3["P2"]["grade"],
            "P3_independent_b2_replay_and_lefschetz_reconciliation": p1_p3["P3"]["grade"],
            "P4_f0_open_limit_and_lean_formalization": lean["grade"],
            "P5_figures_tamper_and_mirror": "VERIFIED_PASS",
        }
    )
    assert handoff["overall_verdict"] == computed["overall_verdict"] == "CONFIRMED-WITH-AMENDMENTS"
    assert handoff["probe_grades"] == computed["probe_grades"]
