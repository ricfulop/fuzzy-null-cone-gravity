"""Authoritative deterministic reproduction script for Wave 25 X-E-QCD pre-sweep audit."""

from __future__ import annotations

import argparse
import hashlib
import json
import tempfile
from pathlib import Path
from typing import Any

from make_figure import build_figure
from run_audit import (
    LIVE_TIP_COMMIT,
    _extract_commit_dir,
    _load_target_modules,
    run_probe_q1,
    run_probe_q2,
    run_probe_q3,
    run_probe_q4,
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
    pins = gate["pinned_target_sha256"]
    rel_files = list(pins.keys())

    with tempfile.TemporaryDirectory(prefix="xe_qcd_rp_") as tmp_p, tempfile.TemporaryDirectory(
        prefix="xe_qcd_rl_"
    ) as tmp_l:
        dir_p = _extract_commit_dir(gate["target"]["commit"], rel_files, Path(tmp_p), expected_pins=pins)
        dir_l = _extract_commit_dir(LIVE_TIP_COMMIT, rel_files, Path(tmp_l), expected_pins=None)
        mods_p = _load_target_modules(dir_p, "rp_pinned")
        mods_l = _load_target_modules(dir_l, "rp_live")
        q1 = run_probe_q1(mods_p, mods_l, dir_p, dir_l)
        q2 = run_probe_q2(mods_p, mods_l, dir_p, dir_l)
        q3 = run_probe_q3(mods_p, mods_l, dir_p)
        q4 = run_probe_q4(mods_p, mods_l, dir_l)

    q5 = verify_lean()

    probe_grades = {
        "Q1_primary_source_and_provenance": q1["grade"],
        "Q2_verdict_and_boundary_contract": q2["grade"],
        "Q3_50digit_misalignment_and_harmonic_variance": q3["grade"],
        "Q4_headroom_guards_and_handoff_integrity": q4["grade"],
        "Q5_lean4_formalization": q5["grade"],
    }
    verdict_obj = compute_verdict(probe_grades)

    all_findings = q1["findings"] + q2["findings"] + q3["findings"] + q4["findings"] + q5["findings"]
    severity_pinned = {
        sev: sum(1 for f in all_findings if f["severity"] == sev)
        for sev in ("CRITICAL", "MAJOR", "MINOR")
    }
    live_findings = [f for f in all_findings if f.get("live_in_b5df557")]
    severity_live = {
        sev: sum(1 for f in live_findings if f["severity"] == sev)
        for sev in ("CRITICAL", "MAJOR", "MINOR")
    }

    results: dict[str, Any] = {
        "audit_id": gate["audit_id"],
        "pinned_target_commit": gate["target"]["commit"],
        "live_tip_checked_commit": LIVE_TIP_COMMIT,
        "target_owner": gate["target"]["owner"],
        "auditor": gate["auditor"]["handle"],
        "design_gate_sha256": _sha256_file(gate_path),
        "verdict_py_sha256": _sha256_file(verdict_path),
        "pinned_sha256_verified_count": len(pins),
        "remote_spend_usd": 0,
        "gate_5_open": True,
        "verdict": verdict_obj,
        "severity_counts_pinned_0b6a2d4": severity_pinned,
        "severity_counts_live_b5df557": severity_live,
        "live_tip_b5df557_open_finding_ids": [f["id"] for f in live_findings],
        "findings": all_findings,
        "probes": {
            "Q1_primary_source_and_provenance": q1,
            "Q2_verdict_and_boundary_contract": q2,
            "Q3_50digit_misalignment_and_harmonic_variance": q3,
            "Q4_headroom_guards_and_handoff_integrity": q4,
            "Q5_lean4_formalization": q5,
        },
    }

    handoff: dict[str, Any] = {
        "schema_version": 1,
        "audit_id": gate["audit_id"],
        "pinned_target_commit": gate["target"]["commit"],
        "live_tip_checked_commit": LIVE_TIP_COMMIT,
        "target_owner": gate["target"]["owner"],
        "auditor": gate["auditor"]["handle"],
        "anchor_commit": gate["baseline_provenance"]["anchor_commit"],
        "design_gate_sha256": results["design_gate_sha256"],
        "verdict_py_sha256": results["verdict_py_sha256"],
        "pinned_target_files_verified": results["pinned_sha256_verified_count"],
        "remote_spend_usd": 0,
        "gate_5_open": True,
        "overall_verdict": verdict_obj["overall_verdict"],
        "probe_grades": verdict_obj["probe_grades"],
        "severity_counts_pinned_0b6a2d4": severity_pinned,
        "severity_counts_live_b5df557": severity_live,
        "finding_ids_all": [f["id"] for f in all_findings],
        "finding_ids_live_b5df557": [f["id"] for f in live_findings],
        "key_metrics": {
            "q1_actual_rev2_gate_sha256": q1["provenance_checks"]["actual_rev2_gate_sha256"],
            "q1_live_b5df557_emitted_gate_sha256": q1["provenance_checks"]["live_b5df557_handoff_gate_sha256"],
            "q1_live_b5df557_emitted_commit": q1["provenance_checks"]["live_b5df557_handoff_commit"],
            "q1_live_b5df557_stale_sha_bug": q1["provenance_checks"]["live_b5df557_stale_sha_bug"],
            "q1_inherited_As_vs_table4_rel_diff": q1["primary_pdf_checks"]["inherited_As_vs_table4_rel_diff"],
            "q2_d13_closed_in_b5df557": q2["d13_closed_in_b5df557"],
            "q2_d14_closed_in_b5df557": q2["d14_closed_in_b5df557"],
            "q2_pinned_exact_contact_verdict": q2["pinned_0b6a2d4_outcomes"]["exact_contact"],
            "q2_live_exact_contact_verdict": q2["live_b5df557_outcomes"]["exact_contact"],
            "q3_rows_verified": q3["rows_verified"],
            "q3_pq_limited_rows_total": q3["pq_limited_rows_total"],
            "q3_hilltop_pi_minus_theta_1e10": q3["hilltop_min_pi_minus_theta_at_1e10"],
            "q3_max_rel_theta_i": q3["max_rel_errors_564_rows"]["theta_i"],
            "q3_max_rel_D": q3["max_rel_errors_564_rows"]["D"],
            "q3_max_rel_H_iso": q3["max_rel_errors_564_rows"]["H_iso_GeV"],
            "q3_max_rel_r_iso": q3["max_rel_errors_564_rows"]["r_iso_ceiling"],
            "q3_portability_1e12_r_iso_rel_diff": q3["portability_ref_max_rel_diffs"]["r_iso_ceiling"],
            "q3_harmonic_max_s_on_ceiling": q3["harmonic_vs_linear"]["max_s_on_cdi_ceiling"],
            "q3_harmonic_max_rel_diff_on_ceiling": q3["harmonic_vs_linear"]["max_rel_diff_on_cdi_ceiling"],
            "q3_exponent_mut_rel_err_live": q3["exponent_mutation_check"]["rel_err_live_b5df557"],
            "q4_headroom_and_tamper_pass": q4["grade"] == "VERIFIED_PASS",
            "q5_lean_theorem_count": q5["theorem_count"],
            "q5_lean_mutations_killed": q5["mutations_killed"],
            "q5_lean_warnings": q5["warnings"],
            "q5_lean_sorry_count": q5["sorry_count"],
        },
    }
    return results, handoff


def verify_handoff_against_results(handoff: dict[str, Any], results: dict[str, Any]) -> None:
    """Strict leaf-by-leaf consistency check used by --check and 100% leaf tamper tests."""
    q1 = results["probes"]["Q1_primary_source_and_provenance"]
    q2 = results["probes"]["Q2_verdict_and_boundary_contract"]
    q3 = results["probes"]["Q3_50digit_misalignment_and_harmonic_variance"]
    q4 = results["probes"]["Q4_headroom_guards_and_handoff_integrity"]
    q5 = results["probes"]["Q5_lean4_formalization"]
    expected: dict[str, Any] = {
        "schema_version": 1,
        "audit_id": results["audit_id"],
        "pinned_target_commit": results["pinned_target_commit"],
        "live_tip_checked_commit": results["live_tip_checked_commit"],
        "target_owner": results["target_owner"],
        "auditor": results["auditor"],
        "anchor_commit": "70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca",
        "design_gate_sha256": results["design_gate_sha256"],
        "verdict_py_sha256": results["verdict_py_sha256"],
        "pinned_target_files_verified": results["pinned_sha256_verified_count"],
        "remote_spend_usd": results["remote_spend_usd"],
        "gate_5_open": results["gate_5_open"],
        "overall_verdict": results["verdict"]["overall_verdict"],
        "probe_grades": results["verdict"]["probe_grades"],
        "severity_counts_pinned_0b6a2d4": results["severity_counts_pinned_0b6a2d4"],
        "severity_counts_live_b5df557": results["severity_counts_live_b5df557"],
        "finding_ids_all": [f["id"] for f in results["findings"]],
        "finding_ids_live_b5df557": results["live_tip_b5df557_open_finding_ids"],
        "key_metrics": {
            "q1_actual_rev2_gate_sha256": q1["provenance_checks"]["actual_rev2_gate_sha256"],
            "q1_live_b5df557_emitted_gate_sha256": q1["provenance_checks"]["live_b5df557_handoff_gate_sha256"],
            "q1_live_b5df557_emitted_commit": q1["provenance_checks"]["live_b5df557_handoff_commit"],
            "q1_live_b5df557_stale_sha_bug": q1["provenance_checks"]["live_b5df557_stale_sha_bug"],
            "q1_inherited_As_vs_table4_rel_diff": q1["primary_pdf_checks"]["inherited_As_vs_table4_rel_diff"],
            "q2_d13_closed_in_b5df557": q2["d13_closed_in_b5df557"],
            "q2_d14_closed_in_b5df557": q2["d14_closed_in_b5df557"],
            "q2_pinned_exact_contact_verdict": q2["pinned_0b6a2d4_outcomes"]["exact_contact"],
            "q2_live_exact_contact_verdict": q2["live_b5df557_outcomes"]["exact_contact"],
            "q3_rows_verified": q3["rows_verified"],
            "q3_pq_limited_rows_total": q3["pq_limited_rows_total"],
            "q3_hilltop_pi_minus_theta_1e10": q3["hilltop_min_pi_minus_theta_at_1e10"],
            "q3_max_rel_theta_i": q3["max_rel_errors_564_rows"]["theta_i"],
            "q3_max_rel_D": q3["max_rel_errors_564_rows"]["D"],
            "q3_max_rel_H_iso": q3["max_rel_errors_564_rows"]["H_iso_GeV"],
            "q3_max_rel_r_iso": q3["max_rel_errors_564_rows"]["r_iso_ceiling"],
            "q3_portability_1e12_r_iso_rel_diff": q3["portability_ref_max_rel_diffs"]["r_iso_ceiling"],
            "q3_harmonic_max_s_on_ceiling": q3["harmonic_vs_linear"]["max_s_on_cdi_ceiling"],
            "q3_harmonic_max_rel_diff_on_ceiling": q3["harmonic_vs_linear"]["max_rel_diff_on_cdi_ceiling"],
            "q3_exponent_mut_rel_err_live": q3["exponent_mutation_check"]["rel_err_live_b5df557"],
            "q4_headroom_and_tamper_pass": q4["grade"] == "VERIFIED_PASS",
            "q5_lean_theorem_count": q5["theorem_count"],
            "q5_lean_mutations_killed": q5["mutations_killed"],
            "q5_lean_warnings": q5["warnings"],
            "q5_lean_sorry_count": q5["sorry_count"],
        },
    }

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

    _assert_exact("handoff", handoff, expected)


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce or check Wave 25 X-E-QCD audit.")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()

    results, handoff = build_all_results()
    verify_handoff_against_results(handoff, results)

    res_text = json.dumps(results, indent=2, sort_keys=True, allow_nan=False) + "\n"
    hof_text = json.dumps(handoff, indent=2, sort_keys=True, allow_nan=False) + "\n"
    res_path = AUDIT_DIR / "results.json"
    hof_path = AUDIT_DIR / "wave25_handoff.json"

    if args.check:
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
