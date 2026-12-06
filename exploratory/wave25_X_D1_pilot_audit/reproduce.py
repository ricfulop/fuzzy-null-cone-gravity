"""Authoritative deterministic reproduction script for Wave 25 X-D1-Pilot audit.

Usage:
  python3 -B reproduce.py          # run Probes P1-P5, write results.json, wave25_handoff.json, figures
  python3 -B reproduce.py --check  # recompute and verify exact byte-for-byte match against committed JSONs
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import tempfile
from pathlib import Path
from typing import Any

from make_figure import build_figure
from run_audit import (
    _extract_pinned_target,
    _load_target_modules,
    run_probe_p1,
    run_probe_p2,
    run_probe_p3,
    run_probe_p4,
)
from verdict import compute_verdict
from verify_lean import verify_lean

AUDIT_DIR = Path(__file__).resolve().parent


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_all_results() -> tuple[dict[str, Any], dict[str, Any]]:
    gate_path = AUDIT_DIR / "design_gate.json"
    verdict_path = AUDIT_DIR / "verdict.py"
    gate = json.loads(gate_path.read_text(encoding="utf-8"))

    with tempfile.TemporaryDirectory(prefix="xd1_pilot_repro_") as tmp:
        pilot_dir = _extract_pinned_target(gate, Path(tmp))
        mods = _load_target_modules(pilot_dir)
        p1 = run_probe_p1(mods)
        p2 = run_probe_p2(mods)
        p3 = run_probe_p3(mods)
        p4 = run_probe_p4(mods, pilot_dir)

    p5 = verify_lean()

    probe_grades = {
        "P1_stats_and_verdict": p1["grade"],
        "P2_driver_guards_and_ledger": p2["grade"],
        "P3_d4c_sidecar_contract": p3["grade"],
        "P4_kernel_refresh_and_24i_anchor": p4["grade"],
        "P5_lean4_formalization": p5["grade"],
    }
    verdict_obj = compute_verdict(probe_grades)

    all_findings = p1["findings"] + p2["findings"] + p3["findings"] + p4["findings"] + p5["findings"]
    severity_counts = {
        sev: sum(1 for f in all_findings if f["severity"] == sev)
        for sev in ("CRITICAL", "MAJOR", "MINOR")
    }

    results: dict[str, Any] = {
        "audit_id": gate["audit_id"],
        "target_commit": gate["target"]["commit"],
        "target_owner": gate["target"]["owner"],
        "auditor": gate["auditor"]["handle"],
        "design_gate_sha256": _sha256_file(gate_path),
        "verdict_py_sha256": _sha256_file(verdict_path),
        "pinned_sha256_verified_count": len(gate["pinned_target_sha256"]),
        "remote_spend_usd": 0,
        "verdict": verdict_obj,
        "severity_counts": severity_counts,
        "findings": all_findings,
        "probes": {
            "P1_stats_and_verdict": p1,
            "P2_driver_guards_and_ledger": p2,
            "P3_d4c_sidecar_contract": p3,
            "P4_kernel_refresh_and_24i_anchor": p4,
            "P5_lean4_formalization": p5,
        },
    }

    handoff: dict[str, Any] = {
        "schema_version": 1,
        "audit_id": gate["audit_id"],
        "target_commit": gate["target"]["commit"],
        "target_branch": gate["target"]["branch"],
        "target_owner": gate["target"]["owner"],
        "auditor": gate["auditor"]["handle"],
        "anchor_commit": gate["baseline_provenance"]["anchor_commit"],
        "design_gate_sha256": results["design_gate_sha256"],
        "verdict_py_sha256": results["verdict_py_sha256"],
        "pinned_target_files_verified": results["pinned_sha256_verified_count"],
        "remote_spend_usd": 0,
        "overall_verdict": verdict_obj["overall_verdict"],
        "probe_grades": verdict_obj["probe_grades"],
        "severity_counts": severity_counts,
        "finding_ids": [f["id"] for f in all_findings],
        "key_metrics": {
            "p1_max_stat_parity_diff": p1["parity"]["max_stat_parity_diff"],
            "p1_nan_snr_verdict": p1["adversarial_checks"]["nan_snr_verdict"],
            "p1_odd_block_nominal_blocks": p1["adversarial_checks"]["odd_block_actual_nominal_blocks"],
            "p1_odd_block_d4c_blocks": p1["adversarial_checks"]["odd_block_actual_d4c_blocks"],
            "p1_odd_block_reported_mean": p1["adversarial_checks"]["odd_block_reported_nom_mean"],
            "p1_odd_block_true_9blk_mean": p1["adversarial_checks"]["odd_block_true_9blk_mean"],
            "p1_snr_double_dropped_min": p1["adversarial_checks"]["snr_double_min_val"],
            "p1_tau_inf_crashes_json": p1["adversarial_checks"]["tau_inf_crash_defect"],
            "p2_chunk0_actual_cpu_s": p2["telemetry_and_ledger_checks"]["chunk0_actual_cpu_s"],
            "p2_chunk0_reported_ledger_cpu_s": p2["telemetry_and_ledger_checks"]["chunk0_reported_ledger_cpu_s"],
            "p2_guard_initial_estimate_bytes": p2["guard_checks"]["initial_estimate_bytes"],
            "p2_guard_after_120MB_estimate_bytes": p2["guard_checks"]["after_120MB_peak_estimate_bytes"],
            "p2_ledger_race_load_status": p2["telemetry_and_ledger_checks"]["ledger_race_load_status"],
            "p2_ledger_race_budget_status": p2["telemetry_and_ledger_checks"]["ledger_race_budget_status"],
            "p2_refresh_n4_action_abs_diff": p2["refresh_parity_N4"]["action_abs_diff"],
            "p3_n5_row_max_abs_diff": p3["n5_parity"]["row_max_abs_diff"],
            "p3_nickel_control_C_err": p3["n5_parity"]["nickel_control_C_err"],
            "p3_cancel_roots_abs_D": p3["adversarial_checks"]["cancel_roots_abs_D"],
            "p3_cancel_export_abs_C": p3["adversarial_checks"]["cancel_export_abs_C"],
            "p3_nickel_700_exact_pooled_C_re": p3["adversarial_checks"]["nickel_700_exact_pooled_C"][0],
            "p3_nickel_700_exported_pooled_C_re": p3["adversarial_checks"]["nickel_700_exported_pooled_C"][0],
            "p3_n4_hardcoded_p_nonzero_diff": p3["adversarial_checks"]["n4_hardcoded_p_nonzero_diff"],
            "p4_max_action_abs": p4["max_errors_across_N4_N5"]["action_abs"],
            "p4_max_logabs_abs": p4["max_errors_across_N4_N5"]["logabs_abs"],
            "p4_max_force_rel": p4["max_errors_across_N4_N5"]["force_rel"],
            "p4_max_phase_abs": p4["max_errors_across_N4_N5"]["phase_abs"],
            "p4_24i_anchor_exact_match": p4["track_24i_anchor"]["exact_bit_match"],
            "p5_lean_theorem_count": p5["theorem_count"],
            "p5_lean_mutations_killed": p5["mutations_killed"],
            "p5_lean_warnings": p5["warnings"],
            "p5_lean_sorry_count": p5["sorry_count"],
        },
        "erratum_62_physics_credit": False,
    }
    return results, handoff


def verify_handoff_against_results(handoff: dict[str, Any], results: dict[str, Any]) -> None:
    """Strict leaf-by-leaf consistency check used by both --check and 100% leaf tamper tests."""
    expected_results_keys = {
        "schema_version": 1,
        "audit_id": results["audit_id"],
        "target_commit": results["target_commit"],
        "target_branch": "wave25/d-su5-readiness",
        "target_owner": results["target_owner"],
        "auditor": results["auditor"],
        "anchor_commit": "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca",
        "design_gate_sha256": results["design_gate_sha256"],
        "verdict_py_sha256": results["verdict_py_sha256"],
        "pinned_target_files_verified": results["pinned_sha256_verified_count"],
        "remote_spend_usd": results["remote_spend_usd"],
        "overall_verdict": results["verdict"]["overall_verdict"],
        "probe_grades": results["verdict"]["probe_grades"],
        "severity_counts": results["severity_counts"],
        "finding_ids": [f["id"] for f in results["findings"]],
        "erratum_62_physics_credit": False,
    }
    p1 = results["probes"]["P1_stats_and_verdict"]
    p2 = results["probes"]["P2_driver_guards_and_ledger"]
    p3 = results["probes"]["P3_d4c_sidecar_contract"]
    p4 = results["probes"]["P4_kernel_refresh_and_24i_anchor"]
    p5 = results["probes"]["P5_lean4_formalization"]
    expected_metrics = {
        "p1_max_stat_parity_diff": p1["parity"]["max_stat_parity_diff"],
        "p1_nan_snr_verdict": p1["adversarial_checks"]["nan_snr_verdict"],
        "p1_odd_block_nominal_blocks": p1["adversarial_checks"]["odd_block_actual_nominal_blocks"],
        "p1_odd_block_d4c_blocks": p1["adversarial_checks"]["odd_block_actual_d4c_blocks"],
        "p1_odd_block_reported_mean": p1["adversarial_checks"]["odd_block_reported_nom_mean"],
        "p1_odd_block_true_9blk_mean": p1["adversarial_checks"]["odd_block_true_9blk_mean"],
        "p1_snr_double_dropped_min": p1["adversarial_checks"]["snr_double_min_val"],
        "p1_tau_inf_crashes_json": p1["adversarial_checks"]["tau_inf_crash_defect"],
        "p2_chunk0_actual_cpu_s": p2["telemetry_and_ledger_checks"]["chunk0_actual_cpu_s"],
        "p2_chunk0_reported_ledger_cpu_s": p2["telemetry_and_ledger_checks"]["chunk0_reported_ledger_cpu_s"],
        "p2_guard_initial_estimate_bytes": p2["guard_checks"]["initial_estimate_bytes"],
        "p2_guard_after_120MB_estimate_bytes": p2["guard_checks"]["after_120MB_peak_estimate_bytes"],
        "p2_ledger_race_load_status": p2["telemetry_and_ledger_checks"]["ledger_race_load_status"],
        "p2_ledger_race_budget_status": p2["telemetry_and_ledger_checks"]["ledger_race_budget_status"],
        "p2_refresh_n4_action_abs_diff": p2["refresh_parity_N4"]["action_abs_diff"],
        "p3_n5_row_max_abs_diff": p3["n5_parity"]["row_max_abs_diff"],
        "p3_nickel_control_C_err": p3["n5_parity"]["nickel_control_C_err"],
        "p3_cancel_roots_abs_D": p3["adversarial_checks"]["cancel_roots_abs_D"],
        "p3_cancel_export_abs_C": p3["adversarial_checks"]["cancel_export_abs_C"],
        "p3_nickel_700_exact_pooled_C_re": p3["adversarial_checks"]["nickel_700_exact_pooled_C"][0],
        "p3_nickel_700_exported_pooled_C_re": p3["adversarial_checks"]["nickel_700_exported_pooled_C"][0],
        "p3_n4_hardcoded_p_nonzero_diff": p3["adversarial_checks"]["n4_hardcoded_p_nonzero_diff"],
        "p4_max_action_abs": p4["max_errors_across_N4_N5"]["action_abs"],
        "p4_max_logabs_abs": p4["max_errors_across_N4_N5"]["logabs_abs"],
        "p4_max_force_rel": p4["max_errors_across_N4_N5"]["force_rel"],
        "p4_max_phase_abs": p4["max_errors_across_N4_N5"]["phase_abs"],
        "p4_24i_anchor_exact_match": p4["track_24i_anchor"]["exact_bit_match"],
        "p5_lean_theorem_count": p5["theorem_count"],
        "p5_lean_mutations_killed": p5["mutations_killed"],
        "p5_lean_warnings": p5["warnings"],
        "p5_lean_sorry_count": p5["sorry_count"],
    }
    expected_full = {**expected_results_keys, "key_metrics": expected_metrics}

    def _assert_exact(path: str, got: Any, exp: Any) -> None:
        if type(got) is not type(exp):
            raise AssertionError(f"Type mismatch at {path}: {type(got).__name__} != {type(exp).__name__}")
        if isinstance(exp, dict):
            if set(got.keys()) != set(exp.keys()):
                raise AssertionError(f"Key mismatch at {path}: {set(got.keys()) ^ set(exp.keys())}")
            for k in exp:
                _assert_exact(f"{path}.{k}", got[k], exp[k])
        elif isinstance(exp, list):
            if len(got) != len(exp):
                raise AssertionError(f"Length mismatch at {path}: {len(got)} != {len(exp)}")
            for i, (gv, ev) in enumerate(zip(got, exp)):
                _assert_exact(f"{path}[{i}]", gv, ev)
        else:
            if got != exp:
                raise AssertionError(f"Value mismatch at {path}: {got!r} != {exp!r}")

    _assert_exact("handoff", handoff, expected_full)


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or verify Wave 25 X-D1-Pilot audit.")
    parser.add_argument("--check", action="store_true", help="Verify exact match against committed JSONs and PDF fonts.")
    args = parser.parse_args()

    results, handoff = build_all_results()
    verify_handoff_against_results(handoff, results)

    res_text = json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n"
    hof_text = json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n"

    res_path = AUDIT_DIR / "results.json"
    hof_path = AUDIT_DIR / "wave25_handoff.json"

    if args.check:
        if not res_path.exists() or not hof_path.exists():
            raise FileNotFoundError("Committed results.json / wave25_handoff.json missing for --check")
        if res_path.read_text(encoding="utf-8") != res_text:
            raise RuntimeError("results.json does not match deterministic replay")
        if hof_path.read_text(encoding="utf-8") != hof_text:
            raise RuntimeError("wave25_handoff.json does not match deterministic replay")
        fig_meta = build_figure(results)
        print(json.dumps({"check": "PASS", "overall_verdict": handoff["overall_verdict"], "figure": fig_meta}, indent=2))
    else:
        res_path.write_text(res_text, encoding="utf-8")
        hof_path.write_text(hof_text, encoding="utf-8")
        fig_meta = build_figure(results)
        print(json.dumps({"status": "WRITTEN", "overall_verdict": handoff["overall_verdict"], "figure": fig_meta}, indent=2))


if __name__ == "__main__":
    main()
