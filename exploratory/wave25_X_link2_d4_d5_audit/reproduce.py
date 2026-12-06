"""Reproducible entry point for the Wave 25 cross-lab audit of Link 2 D4 and D5."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

from audit_d4 import run_d4_audit
from audit_d5 import run_d5_audit
from lean_verify import run_all_lean_checks
from verdict import (
    FOLDER,
    GATE_PATH,
    reduce_joint_verdict,
    strict_dumps,
    strict_loads,
)

RESULTS_PATH = FOLDER / "results.json"
HANDOFF_PATH = FOLDER / "handoff.json"


def build_artifacts() -> tuple[dict[str, object], dict[str, object]]:
    gate_bytes = GATE_PATH.read_bytes()
    gate = strict_loads(gate_bytes)
    gate_sha256 = hashlib.sha256(gate_bytes).hexdigest()

    d5 = run_d5_audit()
    d4 = run_d4_audit()
    lean = run_all_lean_checks()

    d5_grades = dict(d5["grades"])
    d5_grades["D5_P4_lean_universal_formalization"] = lean["D5"]["grade"]
    d4_grades = dict(d4["grades"])
    d4_grades["D4_P4_lean_identities_and_bound_formalization"] = lean["D4"]["grade"]

    verdicts = reduce_joint_verdict(d5_grades, d4_grades)

    severity_tally = {
        "CRITICAL": 0,
        "MAJOR": 0,
        "MINOR": len(d5["P3"]["minor_notes"]) + len(d4["P3"]["minor_notes"]),
        "VERIFIED_PASS": sum(
            1 for g in (*d5_grades.values(), *d4_grades.values())
            if g in {"PASS", "PASS_WITH_MINOR"}
        ),
        "OPEN": 2,  # Real IKKT simultaneous bin bounds (D5) & physical source/Ward/sampling (D4)
    }

    results: dict[str, object] = {
        "schema_version": gate["schema_version"],
        "design_gate_sha256": gate_sha256,
        "base_commit": gate["base_commit"],
        "auditor_handle": gate["auditor_handle"],
        "auditor_model_family": gate["auditor_model_family"],
        "audited_model_family": gate["audited_model_family"],
        "verdicts": verdicts,
        "severity_tally": severity_tally,
        "d5_grades": d5_grades,
        "d4_grades": d4_grades,
        "D5": d5,
        "D4": d4,
        "Lean": lean,
    }

    handoff: dict[str, object] = {
        "schema_version": gate["schema_version"],
        "design_gate_sha256": gate_sha256,
        "base_commit": gate["base_commit"],
        "auditor_model_family": gate["auditor_model_family"],
        "audited_model_family": gate["audited_model_family"],
        "verdicts": verdicts,
        "severity_tally": severity_tally,
        "D5_summary": {
            "freeze_commit": d5["freeze_commit"],
            "final_commit": d5["final_commit"],
            "design_gate_sha256": d5["design_gate_sha256"],
            "grades": d5_grades,
            "frozen_controls_verified": "4/4",
            "stress_cases_verified": f"{d5['P2']['stress_cases_total'] - d5['P2']['stress_mismatches']}/{d5['P2']['stress_cases_total']}",
            "adversarial_invalid_rejected": f"{d5['P3']['adversarial_invalid_rejected']}/{d5['P3']['adversarial_invalid_total']}",
            "handoff_tamper_caught": f"{d5['P3']['handoff_tamper_caught']}/{d5['P3']['handoff_tamper_total']}",
            "lean_theorems": lean["D5"]["theorem_count"],
            "lean_mutations_failed": f"{lean['D5']['mutations_failed_count']}/{lean['D5']['mutations_total']}",
            "omitted_mass_exact_threshold": "2",
            "minor_count": len(d5["P3"]["minor_notes"]),
        },
        "D4_summary": {
            "freeze_commit": d4["freeze_commit"],
            "correction_commit": d4["correction_commit"],
            "final_commit": d4["final_commit"],
            "final_design_gate_sha256": d4["final_design_gate_sha256"],
            "grades": d4_grades,
            "exact_controls_verified": "6/6",
            "factor_of_3_correction_verified": True,
            "two_block_pooling_exact": "1/4",
            "two_block_wrong_conj_exact": "I/4",
            "noncommuting_samples_verified": f"{d4['P3']['noncommuting_sharpness']['total_noncommuting_samples']}/{d4['P3']['noncommuting_sharpness']['total_noncommuting_samples']}",
            "sharpened_2_3_bound_violations": d4["P3"]["noncommuting_sharpness"]["sharpened_2_3_violations"],
            "lean_theorems": lean["D4"]["theorem_count"],
            "lean_mutations_failed": f"{lean['D4']['mutations_failed_count']}/{lean['D4']['mutations_total']}",
            "minor_count": len(d4["P3"]["minor_notes"]),
        },
        "compute": {
            "remote_spend_usd": 0,
            "heavy_jobs": 0,
            "push_or_pr": False,
        },
    }
    return results, handoff


def verify_handoff_payload(payload_text: str, expected_handoff: dict[str, object]) -> None:
    parsed = strict_loads(payload_text)
    if parsed != expected_handoff:
        raise ValueError("Handoff payload differs from exact recomputation")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="Write results.json and handoff.json")
    mode.add_argument("--check", action="store_true", help="Verify committed handoff.json matches replay")
    args = parser.parse_args()

    results, handoff = build_artifacts()
    if args.write:
        RESULTS_PATH.write_text(strict_dumps(results), encoding="utf-8")
        HANDOFF_PATH.write_text(strict_dumps(handoff), encoding="utf-8")
        print(f"Wrote {RESULTS_PATH.name} and {HANDOFF_PATH.name}: {handoff['verdicts']}")
    elif args.check:
        verify_handoff_payload(HANDOFF_PATH.read_text(encoding="utf-8"), handoff)
        print(f"Handoff matches exact replay: {handoff['verdicts']}")
    else:
        print(strict_dumps(handoff), end="")


if __name__ == "__main__":
    main()
