"""Frozen Task-0 verdict classifier for Wave 55 Track 1A independent audit."""

import argparse
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())
TARGET_VERDICT = DESIGN["target"]["verdict"]
ALLOWED_TARGET_VERDICTS = set(DESIGN["allowed_target_verdicts"])
MIN_COUNTS = DESIGN["minimum_counts"]

TOP_KEYS = {
    "schema_version",
    "custody",
    "verification",
    "decisive",
    "counterfactuals",
    "flags",
    "counts",
}
FLAG_KEYS = {
    "verifier_hardening_gap",
    "scope_amendment_required",
}
COUNT_KEYS = {
    "target_pytest_passed",
    "tamper_fixtures_total",
    "tamper_fixtures_rejected",
    "tamper_bypasses_found",
    "target_lean_theorems",
    "target_lean_mutations_killed",
    "audit_lean_theorems",
    "audit_lean_mutations_killed",
    "audit_lean_axioms",
    "audit_lean_imports",
    "audit_lean_sorry",
    "audit_lean_warnings",
    "gigalean_pins_checked",
    "gigalean_vbm_writes",
    "figures_rendered",
}


def _is_int(value):
    return type(value) is int


def _is_bool(value):
    return type(value) is bool


def _mapping_ok(record, keys, allowed):
    return (
        type(record) is dict
        and set(record) == set(keys)
        and all(type(v) is str and v in allowed for v in record.values())
    )


def _counts_consistent(counts, verification, decisive, flags):
    if type(counts) is not dict or set(counts) != COUNT_KEYS:
        return False
    if any(not _is_int(v) or v < 0 for v in counts.values()):
        return False
    if counts["gigalean_vbm_writes"] != 0:
        return False
    total = counts["tamper_fixtures_total"]
    rejected = counts["tamper_fixtures_rejected"]
    bypasses = counts["tamper_bypasses_found"]
    if rejected + bypasses != total:
        return False
    if bypasses > 0 and not flags["verifier_hardening_gap"]:
        return False
    if verification["probe1_fresh_replay"] == "pass":
        if counts["target_pytest_passed"] < MIN_COUNTS["target_pytest_passed"]:
            return False
    if verification["probe1_tamper_suite"] == "pass":
        if total < MIN_COUNTS["tamper_fixtures_total"]:
            return False
    if verification["probe3_jacobi_and_pins"] == "pass":
        if counts["gigalean_pins_checked"] < MIN_COUNTS["gigalean_pins_checked"]:
            return False
    if verification["probe5_lean_audit_cert"] == "pass":
        if (
            counts["audit_lean_theorems"] < MIN_COUNTS["audit_lean_theorems"]
            or counts["audit_lean_mutations_killed"] != counts["audit_lean_theorems"]
            or counts["audit_lean_axioms"] != 0
            or counts["audit_lean_imports"] != 0
            or counts["audit_lean_sorry"] != 0
            or counts["audit_lean_warnings"] != 0
        ):
            return False
    if decisive["lean_or_pin_contradiction"] == "clear":
        if (
            counts["target_lean_theorems"] != MIN_COUNTS["target_lean_theorems"]
            or counts["target_lean_mutations_killed"] != MIN_COUNTS["target_lean_theorems"]
        ):
            return False
    if verification["probe5_figures"] == "pass":
        if counts["figures_rendered"] < MIN_COUNTS["figures_rendered"]:
            return False
    return True


def classify(evidence):
    if type(evidence) is not dict or set(evidence) != TOP_KEYS:
        return "INVALID"
    if not _is_int(evidence["schema_version"]) or evidence["schema_version"] != 1:
        return "INVALID"

    custody = evidence["custody"]
    verification = evidence["verification"]
    decisive = evidence["decisive"]
    counterfactuals = evidence["counterfactuals"]
    flags = evidence["flags"]
    counts = evidence["counts"]

    if not (
        _mapping_ok(custody, DESIGN["custody_keys"], {"pass", "fail", "unresolved"})
        and _mapping_ok(verification, DESIGN["verification_keys"], {"pass", "fail", "unresolved"})
        and _mapping_ok(decisive, DESIGN["decisive_keys"], {"witness", "clear", "unresolved"})
        and _mapping_ok(counterfactuals, DESIGN["counterfactual_keys"], ALLOWED_TARGET_VERDICTS)
        and type(flags) is dict
        and set(flags) == FLAG_KEYS
        and all(_is_bool(v) for v in flags.values())
    ):
        return "INVALID"

    if not _counts_consistent(counts, verification, decisive, flags):
        return "INVALID"

    cf_all_match = all(v == TARGET_VERDICT for v in counterfactuals.values())
    if not cf_all_match and decisive["counterfactual_verdict_flip"] != "witness":
        return "INVALID"
    if cf_all_match and decisive["counterfactual_verdict_flip"] == "witness":
        return "INVALID"

    if any(v != "pass" for v in custody.values()):
        return "INVALID"

    if "witness" in decisive.values() or not cf_all_match:
        return "REFUTED"

    if (
        flags["verifier_hardening_gap"]
        or flags["scope_amendment_required"]
        or any(v != "pass" for v in verification.values())
        or any(v != "clear" for v in decisive.values())
    ):
        return "AMENDED"

    return "CONFIRMED"


def reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    try:
        evidence = json.loads(args.evidence.read_text(), object_pairs_hook=reject_duplicate_keys)
    except (OSError, ValueError):
        evidence = None
    print(classify(evidence))


if __name__ == "__main__":
    main()
