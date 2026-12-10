"""Frozen audit verdict reducer for Wave 53 Track 2A (W53-XB3-1LOOP-EIKONAL)."""
import argparse
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text(encoding="utf-8"))
CONFIRMED = "CONFIRMED"
AMENDED = "AMENDED"
REFUTED = "REFUTED"
INVALID = "INVALID"

TOP_KEYS = frozenset({
    "custody",
    "probes_completed",
    "verification",
    "decisive",
    "counterfactual_replay",
    "material_amendments",
    "scope_correction",
})
STATUS_VALUES = frozenset({"pass", "fail", "unresolved"})
DECISIVE_VALUES = frozenset({"clear", "witness", "unresolved"})
UPSTREAM_VERDICTS = frozenset(DESIGN["upstream_verdicts"])
COUNTERFACTUAL_KEYS = tuple(DESIGN["counterfactual_cases"].keys())


def _string_map(record, keys, allowed):
    return (
        isinstance(record, dict)
        and set(record) == set(keys)
        and all(type(value) is str and value in allowed for value in record.values())
    )


def _bool_map(record, keys):
    return (
        isinstance(record, dict)
        and set(record) == set(keys)
        and all(type(value) is bool for value in record.values())
    )


def classify(evidence):
    if not isinstance(evidence, dict) or set(evidence) != TOP_KEYS:
        return INVALID
    custody = evidence["custody"]
    probes = evidence["probes_completed"]
    verification = evidence["verification"]
    decisive = evidence["decisive"]
    counterfactuals = evidence["counterfactual_replay"]
    amendments = evidence["material_amendments"]
    scope_correction = evidence["scope_correction"]

    if not (
        _string_map(custody, DESIGN["custody_keys"], STATUS_VALUES)
        and _bool_map(probes, DESIGN["probe_keys"])
        and _string_map(verification, DESIGN["verification_keys"], STATUS_VALUES)
        and _string_map(decisive, DESIGN["decisive_keys"], DECISIVE_VALUES)
        and _string_map(counterfactuals, COUNTERFACTUAL_KEYS, UPSTREAM_VERDICTS)
        and isinstance(amendments, list)
        and all(type(item) is str and bool(item.strip()) for item in amendments)
        and type(scope_correction) is bool
    ):
        return INVALID

    if any(value != "pass" for value in custody.values()):
        return INVALID

    if (
        counterfactuals["F123"] != DESIGN["target_verdict"]
        and decisive["verdict_flip_f123"] != "witness"
    ):
        return INVALID

    if "witness" in decisive.values():
        return REFUTED

    if any(value is not True for value in probes.values()):
        return INVALID

    if (
        scope_correction
        or len(amendments) > 0
        or any(value != "pass" for value in verification.values())
        or any(value != "clear" for value in decisive.values())
    ):
        return AMENDED

    return CONFIRMED


def reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    args = parser.parse_args()
    try:
        evidence = json.loads(
            args.evidence.read_text(encoding="utf-8"),
            object_pairs_hook=reject_duplicate_keys,
        )
    except (OSError, ValueError):
        evidence = None
    print(classify(evidence))


if __name__ == "__main__":
    main()
