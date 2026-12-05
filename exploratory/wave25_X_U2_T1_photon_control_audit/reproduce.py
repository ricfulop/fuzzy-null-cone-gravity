"""End-to-end deterministic runner and --check verifier for Wave 25 X-U2-T1 audit."""
from __future__ import annotations

import argparse
import hashlib
import subprocess
from pathlib import Path
from typing import Any

from lean_verify import verify_lean
from make_figure import build_figure
from run_audit import run_probes_u1_to_u4
from verdict import (
    REQUIRED_PROBES,
    compute_verdict,
    derive_probe_grade,
    dump_strict_json,
    load_strict_json,
)

ROOT = Path(__file__).resolve().parent
REPO_ROOT = ROOT.parent.parent
FREEZE_COMMIT = "19b443ef96b7169aab0a34f9a519a9d1c8cd1c8f"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_findings_tsv(findings: list[dict[str, Any]], path: Path) -> str:
    lines = ["finding_id\tprobe\tseverity\tsummary"]
    for item in findings:
        clean = item["summary"].replace("\t", " ").replace("\n", " ")
        lines.append(f"{item['finding_id']}\t{item['probe']}\t{item['severity']}\t{clean}")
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
        if p == "U5_lean_formal_verification":
            probe_grades[p] = "VERIFIED_PASS" if lean_status["compiled_clean"] else "BLOCKER_DEFECT"
        else:
            probe_grades[p] = derive_probe_grade(by_probe[p])

    verdict_block = compute_verdict(probe_grades, findings, gate, lean_status)
    u1 = results["U1_provenance_hygiene_replay"]
    u2 = results["U2_independent_symbolic_qft_and_helicity"]
    u3 = results["U3_60digit_numerical_and_ward_verification"]
    u4 = results["U4_implementation_and_mutation_audit"]

    return {
        "schema_version": "wave25-x-u2-t1-handoff-v1",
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
        "target_gate_freeze_commit": gate["target"]["target_gate_freeze_commit"],
        "verdict": verdict_block["verdict"],
        "probe_grades": verdict_block["probe_grades"],
        "severity_counts": verdict_block["severity_counts"],
        "finding_ids": [f["finding_id"] for f in findings],
        "headline_metrics": {
            "u1_pinned_files_matched": u1["pinned_files_matched"],
            "u1_pinned_files_total": u1["pinned_files_total"],
            "u1_gate_unchanged_from_f3b687e": u1["gate_unchanged_from_f3b687e"],
            "u1_mirror_u2t1_files_matched": u1["mirror_u2t1_files_matched"],
            "u1_regen_results_byte_identical": u1["regen_results_byte_identical"],
            "u1_target_pytest_rc": u1["target_pytest_rc"],
            "u2_unpol_matches_textbook_exact": u2["unpol_matches_textbook_exact"],
            "u2_bw_closed_form_integral_exact": u2["bw_closed_form_integral_exact"],
            "u2_pp_closed_form_integral_exact": u2["pp_closed_form_integral_exact"],
            "u2_helicity_avg_closed_form_exact": u2["helicity_avg_closed_form_exact"],
            "u2_mostly_plus_signature_exact_match": u2["mostly_plus_signature_exact_match"],
            "u2_full_tensor_ward_k1_all4": all(u2["full_tensor_ward_k1_all4_exact"]),
            "u2_full_tensor_ward_k2_all4": all(u2["full_tensor_ward_k2_all4_exact"]),
            "u2_swap_unpol_pointwise_invariant": u2["swap_unpol_pointwise_invariant"],
            "u3_max_rel_diff_Im_vs_60d": u3["max_rel_diff_Im_vs_60d"],
            "u3_max_rel_diff_spectrum_defs_vs_60d": u3["max_rel_diff_spectrum_defs_vs_60d"],
            "u3_within_1e_28_audit_bar": u3["within_1e_28_audit_bar"],
            "u3_out_of_plane_ey_swap_ward_zero": u3["out_of_plane_ey_swap_ward_zero"],
            "u4_im_over_alpha2_non_circular": u4["im_over_alpha2_non_circular"],
            "u4_fail_verdict_reachable_live": u4["fail_verdict_reachable_live"],
            "u4_all_5_live_mutations_caught": u4["all_5_live_mutations_caught_by_control_or_ward"],
            "u5_lean_theorem_count": lean_status["theorem_count"],
            "u5_lean_mutations_killed": lean_status["mutations_killed"],
            "u5_lean_mutations_total": lean_status["mutations_total"],
            "u5_lean_warning_count": lean_status["warning_count"],
            "u5_lean_sorry_count": lean_status["sorry_count"],
        },
        "remote_spend_usd": 0,
        "tracked_runs": 0,
    }


def _strip_volatile(results: dict[str, Any]) -> dict[str, Any]:
    out = dict(results)
    u1 = dict(out["U1_provenance_hygiene_replay"])
    summary = u1.get("target_pytest_summary", "")
    if " passed" in summary:
        u1["target_pytest_summary"] = summary.split(" passed")[0] + " passed"
    out["U1_provenance_hygiene_replay"] = u1
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Re-run and verify parity against committed artifacts.")
    parser.add_argument("--fast", action="store_true", help="Skip re-running the 2-minute target pytest during fast check.")
    args = parser.parse_args()

    gate = load_strict_json(ROOT / "design_gate.json")
    results, findings = run_probes_u1_to_u4(run_full_target_pytest=not args.fast)
    lean_status = verify_lean()
    handoff = _build_handoff(gate, results, findings, lean_status)

    if args.check:
        committed_results = load_strict_json(ROOT / "results.json")
        committed_lean = load_strict_json(ROOT / "lean_status.json")
        committed_handoff = load_strict_json(ROOT / "wave25_handoff.json")
        if _strip_volatile(results) != _strip_volatile(committed_results):
            raise AssertionError("results.json mismatch on --check replay")
        if lean_status != committed_lean:
            raise AssertionError("lean_status.json mismatch on --check replay")
        if handoff != committed_handoff:
            raise AssertionError("wave25_handoff.json mismatch on --check replay")
        if (REPO_ROOT / ".git").exists():
            for rel in ("design_gate.json", "verdict.py"):
                frozen_bytes = subprocess.run(
                    ["git", "show", f"{FREEZE_COMMIT}:exploratory/wave25_X_U2_T1_photon_control_audit/{rel}"],
                    cwd=REPO_ROOT,
                    check=True,
                    capture_output=True,
                ).stdout
                if (ROOT / rel).read_bytes() != frozen_bytes:
                    raise AssertionError(f"Frozen file {rel} modified since {FREEZE_COMMIT}")
        print(
            f"CHECK PASS: {handoff['verdict']} ({handoff['severity_counts']}), "
            f"Lean {lean_status['theorem_count']} thms ({lean_status['mutations_killed']}/{lean_status['mutations_total']} mut)"
        )
        return

    (ROOT / "results.json").write_text(dump_strict_json(results), encoding="utf-8")
    _write_findings_tsv(findings, ROOT / "findings.tsv")
    (ROOT / "lean_status.json").write_text(dump_strict_json(lean_status), encoding="utf-8")
    (ROOT / "wave25_handoff.json").write_text(dump_strict_json(handoff), encoding="utf-8")
    png_path, pdf_path = build_figure(results, lean_status, handoff)
    print(f"GENERATED: {handoff['verdict']} ({handoff['severity_counts']}), figure={png_path.name}/{pdf_path.name}")


if __name__ == "__main__":
    main()
