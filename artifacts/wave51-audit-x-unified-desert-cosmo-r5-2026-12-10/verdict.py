"""Task-0 verdict for the independent audit."""
import argparse
import json
from pathlib import Path

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())
PHYSICAL_NONCLOSURE = {
    "PARTIAL_UNIFIED_DESERT_COSMO_R5",
    "OBSTRUCTED_UNIFIED_DESERT_COSMO_R5",
}


def reduce(record):
    completed = record.get("completed", {})
    sets = record.get("repair_sets", {})
    closure = GATE["closure"]
    baseline_ok = sets.get("F0", {}).get("verdict") == closure
    physical_failures = [
        name for name in GATE["repair_sets"] if name != "F0"
        and sets.get(name, {}).get("physical_counterfactual_complete") is True
        and sets[name].get("verdict") in PHYSICAL_NONCLOSURE
    ]
    pending = [name for name in GATE["required"] if completed.get(name) is not True]
    pending += [
        name for name in GATE["repair_sets"] if name != "F0"
        and (
            sets.get(name, {}).get("physical_counterfactual_complete") is not True
            or sets[name].get("verdict") not in PHYSICAL_NONCLOSURE | {closure}
        )
    ]
    amendments = record.get("amendments", [])
    if not baseline_ok:
        pending.insert(0, "F0")
    if baseline_ok and physical_failures:
        verdict = "REFUTED"
    elif pending:
        verdict = None
    else:
        verdict = "AMENDED" if amendments else "VERIFIED"
    return {"verdict": verdict, "pending": pending,
            "physical_reducer_failures": physical_failures, "amendments": amendments}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("record", type=Path)
    args = parser.parse_args()
    print(json.dumps(reduce(json.loads(args.record.read_text())), indent=2))
