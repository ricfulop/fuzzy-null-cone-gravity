"""Frozen decision function for this audit."""
import json
import sys

CRITERIA = (
    "custody_and_replay",
    "c1_m2",
    "c2_corridor",
    "m1_uv_gate",
    "minor_and_literature",
)


def decide(evidence):
    """Require explicit Boolean entries and apply the frozen precedence."""
    keys = {"load_bearing_counterexample", *CRITERIA}
    if set(evidence) != keys or any(type(evidence[key]) is not bool for key in keys):
        raise ValueError("all frozen criteria and the counterexample flag must be Boolean")
    if evidence["load_bearing_counterexample"]:
        return "REFUTED"
    if all(evidence[key] for key in CRITERIA):
        return "VERIFIED_PASS"
    return "AMENDED"


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as source:
        print(decide(json.load(source)))
