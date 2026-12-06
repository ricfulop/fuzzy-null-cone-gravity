"""End-to-end deterministic runner and --check verifier for Wave 25 X-E-Schema-v31."""
from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path
from typing import Any

from lean_verify import verify_lean
from make_figure import build_figure
from run_audit import run_probes_s1_to_s5
from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    derive_probe_grade,
    dump_strict_json,
    load_strict_json,
)

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
FREEZE_COMMIT = "8ae4d6dddddb82f22906461d97d2c98528625d90"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_findings_tsv(findings: list[dict[str, Any]], path: Path) -> str:
    lines = ["finding_id\tprobe\tseverity\tsummary"]
    for item in findings:
        clean_summary = item["summary"].replace("\t", " ").replace("\n", " ")
        lines.append(f"{item['finding_id']}\t{item['probe']}\t{item['severity']}\t{clean_summary}")
    content = "\n".join(lines) + "\n"
    path.write_text(content, encoding="utf-8")
    return content


def _build_handoff(
    gate: dict[str, Any],
    results: dict[str, Any],
    findings: list[dict[str, Any]],
    lean_status: dict[str, Any],
) -> dict[str, Any]:
    by_probe: dict[str, list[dict[str, Any]]] = {p: [] for p in REQUIRED_PROBES}
    for f in findings:
        by_probe[f["probe"]].append(f)

    probe_grades: dict[str, str] = {}
    for p in REQUIRED_PROBES:
        if p == "S6_lean_formal_verification":
            probe_grades[p] = "VERIFIED_PASS" if lean_status["compiled_clean"] else "BLOCKER_DEFECT"
        else:
            probe_grades[p] = derive_probe_grade(by_probe[p])

    verdict_block = compute_verdict(probe_grades, findings, gate, lean_status)
    s1 = results["S1_provenance_hygiene_replay"]
    s2 = results["S2_schema_and_parser_boundary_fuzzing"]
    s3 = results["S3_short_range_2d_box_and_yukawa_scope"]
    s4 = results["S4_general_comparisons_axiverse_and_lattice"]
    s5 = results["S5_cross_lane_handoff_alignment"]

    return {
        "schema_version": "wave25-x-e-schema-v31-handoff-v1",
        "audit_id": gate["audit_id"],
        "core_link": gate["core_link"],
        "auditor": gate["auditor"],
        "auditor_model_family": gate["auditor_model_family"],
        "target_owner": gate["target_owner"],
        "target_model_family": gate["target_model_family"],
        "cross_family": gate["cross_family"],
        "baseline_commit": gate["baseline_commit"],
        "freeze_commit": FREEZE_COMMIT,
        "design_gate_sha256": _sha256_file(ROOT / "design_gate.json"),
        "verdict_py_sha256": _sha256_file(ROOT / "verdict.py"),
        "target_commit": gate["target"]["commit"],
        "target_rule_version": gate["target"]["declared_rule_version"],
        "verdict": verdict_block["verdict"],
        "probe_grades": verdict_block["probe_grades"],
        "severity_counts": verdict_block["severity_counts"],
        "finding_ids": [f["finding_id"] for f in findings],
        "headline_metrics": {
            "s1_pinned_files_matched": s1["pinned_files_matched"],
            "s1_pinned_files_total": s1["pinned_files_total"],
            "s1_mirror_source_diff_rc": s1["mirror_source_diff_rc"],
            "s1_target_pytest_rc": s1["target_pytest_rc"],
            "s1_validate_template_rc": s1["validate_template_rc"],
            "s1_short_range_ref_git_pin_exact": s1["short_range_ref_git_pin_exact"],
            "s2_duplicate_json_key_rejected": s2["duplicate_json_key_rejected"],
            "s2_bool_smuggling_rejected": s2["bool_smuggling_rejected"],
            "s2_eq_proton_1e13_gap_false_compatible": s2["eq_proton_1e13_gap_false_compatible"],
            "s2_eq_1e400_vs_2e400_false_compatible": s2["eq_1e400_vs_2e400_false_compatible"],
            "s2_placeholder_zero_hash_reaches_survives_day0": s2["placeholder_zero_hash_reaches_survives_day0"],
            "s3_owner_box_fixtures_matched": s3["owner_box_fixtures_matched"],
            "s3_raw_json_fixtures_matched": s3["raw_json_fixtures_matched"],
            "s3_extended_exact_box_cases_matched": s3["extended_exact_box_cases_matched"],
            "s3_scope_and_reference_tampers_rejected": s3["scope_and_reference_tampers_rejected"],
            "s3_f1_contradictory_repulsive_term_accepted": s3["s3_f1_contradictory_repulsive_term_accepted"],
            "s4_comparison_exact_matches": s4["comparison_exact_matches"],
            "s4_lattice_fail_closed_guards_passed": s4["lattice_fail_closed_guards_passed"],
            "s4_f1_in_box_alpha5_lambda50_oos_survives_day0": s4["s4_f1_in_box_alpha5_lambda50_oos_survives_day0"],
            "s4_f1_asymmetry_neg_alpha_oos_blocked": s4["s4_f1_asymmetry_neg_alpha_oos_blocked"],
            "s5_prior_1940d96_majors_closed_count": s5["prior_1940d96_majors_closed_count"],
            "s5_prior_1940d96_majors_total": s5["prior_1940d96_majors_total"],
            "s5_gravity_v3_vs_v41_box_endpoints_identical": s5["gravity_v3_vs_v41_box_endpoints_identical"],
            "s6_lean_theorem_count": lean_status["theorem_count"],
            "s6_lean_mutations_killed": lean_status["mutations_killed"],
            "s6_lean_mutations_total": lean_status["mutations_total"],
            "s6_lean_warning_count": lean_status["warning_count"],
            "s6_lean_sorry_count": lean_status["sorry_count"],
        },
        "remote_spend_usd": 0,
        "tracked_runs": 0,
    }


def _strip_volatile_timing(results: dict[str, Any]) -> dict[str, Any]:
    out = dict(results)
    s1 = dict(out["S1_provenance_hygiene_replay"])
    # Replace elapsed seconds in pytest summary for deterministic comparison
    summary = s1.get("target_pytest_summary", "")
    if " passed in " in summary:
        s1["target_pytest_summary"] = summary.split(" in ")[0]
    out["S1_provenance_hygiene_replay"] = s1
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Re-run and verify parity against committed artifacts.")
    args = parser.parse_args()

    gate = load_strict_json(ROOT / "design_gate.json")
    results, findings = run_probes_s1_to_s5()
    lean_status = verify_lean()
    handoff = _build_handoff(gate, results, findings, lean_status)

    if args.check:
        committed_results = load_strict_json(ROOT / "results.json")
        committed_lean = load_strict_json(ROOT / "lean_status.json")
        committed_handoff = load_strict_json(ROOT / "wave25_handoff.json")
        if _strip_volatile_timing(results) != _strip_volatile_timing(committed_results):
            raise AssertionError("results.json mismatch on --check replay")
        if lean_status != committed_lean:
            raise AssertionError("lean_status.json mismatch on --check replay")
        if handoff != committed_handoff:
            raise AssertionError("wave25_handoff.json mismatch on --check replay")
        # Also verify frozen design_gate.json and verdict.py unchanged since FREEZE_COMMIT
        if (REPO_ROOT / ".git").exists():
            for rel in ("design_gate.json", "verdict.py"):
                frozen_bytes = subprocess.run(
                    ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_X_E_schema_v31_audit/{rel}"],
                    cwd=REPO_ROOT,
                    check=True,
                    capture_output=True,
                ).stdout
                if (ROOT / rel).read_bytes() != frozen_bytes:
                    raise AssertionError(f"Frozen file {rel} modified since freeze {FREEZE_COMMIT}")
        print(f"CHECK PASS: {handoff['verdict']} ({handoff['severity_counts']}), Lean {lean_status['theorem_count']} thms ({lean_status['mutations_killed']}/{lean_status['mutations_total']} mut)")
        return

    (ROOT / "results.json").write_text(dump_strict_json(results), encoding="utf-8")
    _write_findings_tsv(findings, ROOT / "findings.tsv")
    (ROOT / "lean_status.json").write_text(dump_strict_json(lean_status), encoding="utf-8")
    (ROOT / "wave25_handoff.json").write_text(dump_strict_json(handoff), encoding="utf-8")
    png_path, pdf_path = build_figure(results, lean_status, handoff)
    print(f"GENERATED: {handoff['verdict']} ({handoff['severity_counts']}), figure={png_path.name}/{pdf_path.name}")


if __name__ == "__main__":
    main()
