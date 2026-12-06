"""Reproducible entry point for the Wave 25 X-C3 cross-lab audit."""

from __future__ import annotations

import argparse
import hashlib

from audit_c3 import run_xc3_audit
from lean_verify import run_lean_verification
from verdict import (
    FOLDER,
    GATE_PATH,
    reduce_audit_verdict,
    strict_dumps,
    strict_loads,
)

RESULTS_PATH = FOLDER / "results.json"
HANDOFF_PATH = FOLDER / "handoff.json"


def build_artifacts() -> tuple[dict[str, object], dict[str, object]]:
    gate_bytes = GATE_PATH.read_bytes()
    gate = strict_loads(gate_bytes)
    gate_sha256 = hashlib.sha256(gate_bytes).hexdigest()

    c3 = run_xc3_audit()
    lean = run_lean_verification()

    probe_grades = dict(c3["grades"])
    probe_grades["XC3_P5_lean_universal_classification_formalization"] = lean["grade"]
    audit_verdict = reduce_audit_verdict(probe_grades)

    severity_tally = {
        "CRITICAL": len(c3["findings"]["CRITICAL"]),
        "MAJOR": len(c3["findings"]["MAJOR"]),
        "MINOR": len(c3["findings"]["MINOR"]),
        "VERIFIED_PASS": sum(
            1 for g in probe_grades.values() if g in {"PASS", "PASS_WITH_MINOR"}
        ),
        "OPEN": 2,  # 4D compact non-toric Z3/Z4 CY4 geometry + quantized G4 & C1/C2/C4
    }

    amended_recommendation = (
        "AMEND_C3: REOPEN_Z3_TO_HOLD (SU(5)xZ_3 (1,0,1,2) satisfies strict Tier A & SMxZ_3 B_3 forbids UDD+QQQL); "
        "UPGRADE_Z4_TARGET_TO_(1,3,2,0)_MOD_4 (forbids dim-4 + LH_u to all orders in S_2 AND bare dim-5 QQQL); "
        "REPAIR_ERRATA_18_26_AND_GRADE_DRIVEN_VERDICT; KEEP_4D_GEOMETRY_HOLD"
    )

    results: dict[str, object] = {
        "schema_version": gate["schema_version"],
        "design_gate_sha256": gate_sha256,
        "base_commit": gate["base_commit"],
        "auditor_handle": gate["auditor_handle"],
        "auditor_model_family": gate["auditor_model_family"],
        "audited_handle": gate["audited_handle"],
        "audited_model_family": gate["audited_model_family"],
        "target_commit": c3["target_commit"],
        "audit_verdict": audit_verdict,
        "amended_recommendation": amended_recommendation,
        "severity_tally": severity_tally,
        "probe_grades": probe_grades,
        "audit": c3,
        "Lean": lean,
    }

    su5 = c3["P3"]["su5_by_k"]
    sm_z3 = c3["P3"]["sm_z3"]
    handoff: dict[str, object] = {
        "schema_version": gate["schema_version"],
        "design_gate_sha256": gate_sha256,
        "base_commit": gate["base_commit"],
        "target_commit": c3["target_commit"],
        "auditor_model_family": gate["auditor_model_family"],
        "audited_model_family": gate["audited_model_family"],
        "audit_verdict": audit_verdict,
        "amended_recommendation": amended_recommendation,
        "severity_tally": severity_tally,
        "probe_grades": probe_grades,
        "key_findings": {
            "erratum_18_26_regression_detected": c3["P1"]["erratum_18_26_regression"],
            "verdict_hardcoded_on_charge_fail": c3["P2"]["recommendation_unchanged_on_charge_fail"],
            "hardcoded_witness_flags": c3["P2"]["hardcoded_witness_flags"],
            "universal_qqql_plus_mu_zero_k2_to_6": c3["P3"]["universal_qqql_plus_mu_zero_all_k_2_to_6"],
            "su5_z3_strict_tier_a_anom_free_count": su5["3"]["bare_mu_tier_a_anom_free_count"],
            "su5_z3_witnesses": su5["3"]["bare_mu_tier_a_anom_free"],
            "sm_z3_baryon_triality_count": sm_z3["baryon_triality_dim4_and_dim5_proton_safe_count"],
            "sm_z3_canonical_b3_verified": sm_z3["canonical_b3_present"],
            "su5_z4_bare_mu_count": su5["4"]["bare_mu_tier_a_anom_free_count"],
            "su5_z4_dim5_forbid_s2_safe_count": su5["4"]["dim5_forbid_s_dressed_safe_anom_free_count"],
            "su5_z4_superior_witnesses": su5["4"]["dim5_forbid_s_dressed_safe_anom_free"],
            "target_lean_replay_ok": c3["P4"]["target_lean_ok"],
            "audit_lean_theorems": lean["theorem_count"],
            "audit_lean_mutations_failed": f"{lean['mutations_failed_count']}/{lean['mutations_total']}",
        },
        "compute": {
            "remote_spend_usd": 0,
            "heavy_jobs": 0,
            "push_or_pr": False,
        },
    }
    return results, handoff


def verify_handoff_payload(payload_text: str, expected_handoff: dict[str, object]) -> None:
    if strict_loads(payload_text) != expected_handoff:
        raise ValueError("Handoff differs from exact recomputation")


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
        print(f"Wrote results.json and handoff.json: {handoff['audit_verdict']}")
    elif args.check:
        verify_handoff_payload(HANDOFF_PATH.read_text(encoding="utf-8"), handoff)
        print(f"Handoff matches exact replay: {handoff['audit_verdict']}")
    else:
        print(strict_dumps(handoff), end="")


if __name__ == "__main__":
    main()
