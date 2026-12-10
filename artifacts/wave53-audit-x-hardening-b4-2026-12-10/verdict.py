"""Frozen verdict classifier for the independent Wave 53 audit."""
import argparse
import json
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def shape_matches(record, keys, allowed):
    return (
        isinstance(record, dict)
        and set(record) == set(keys)
        and all(isinstance(value, str) and value in allowed for value in record.values())
    )


def classify(evidence):
    if not isinstance(evidence, dict) or set(evidence) != {
        "custody", "verification", "decisive", "scope_correction"
    }:
        return "INVALID"
    custody = evidence["custody"]
    verification = evidence["verification"]
    decisive = evidence["decisive"]
    if not (
        shape_matches(custody, DESIGN["custody_keys"], {"pass", "fail", "unresolved"})
        and shape_matches(verification, DESIGN["verification_keys"], {"pass", "fail", "unresolved"})
        and shape_matches(decisive, DESIGN["decisive_keys"], {"witness", "clear", "unresolved"})
        and isinstance(evidence["scope_correction"], bool)
    ):
        return "INVALID"
    if any(value != "pass" for value in custody.values()):
        return "INVALID"
    if "witness" in decisive.values():
        return "REFUTED"
    if (
        evidence["scope_correction"]
        or any(value != "pass" for value in verification.values())
        or any(value != "clear" for value in decisive.values())
    ):
        return "AMENDED"
    return "VERIFIED"


def reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate evidence key")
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
