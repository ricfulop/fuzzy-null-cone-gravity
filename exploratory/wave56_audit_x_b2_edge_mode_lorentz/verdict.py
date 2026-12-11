"""Frozen verdict rules. Run from any directory with a local evidence bundle."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
DESIGN_SHA256 = "01c826c4e99bd5507f6a843ccbc3ee02ea20e86937421373b33ee9fc3445c58f"

SCHEMA = {
    "target_tests": int, "target_check": bool, "fixtures": int, "accepted_forgery": int,
    "e1_rebuilt": bool, "e2_rebuilt": bool, "clock_headline_rel": float,
    "clock_headline_matches": bool, "clock_boundary_rel": float,
    "coupling_identity": bool, "quadrature_error": float, "scalar_shift_obstructed": bool,
    "angular_wall": bool, "target_theorems": int, "target_killed": int,
    "new_theorems": int, "new_killed": int, "zero_axioms": bool, "pins": int,
    "pin_declarations": int, "vbm_writes": int, "figures": int,
    "counterfactuals": int,
}


def unique(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate key: {key}")
        obj[key] = value
    return obj


def reject_constant(value):
    raise ValueError(f"nonfinite number: {value}")


def parse(data):
    return json.loads(data, object_pairs_hook=unique, parse_constant=reject_constant)


def exact_keys(obj, keys):
    if type(obj) is not dict or obj.keys() != set(keys):
        raise ValueError("undeclared or missing key")


def evaluate(bundle, root=ROOT):
    try:
        exact_keys(bundle, ("metrics", "sha256"))
        metrics, digests = bundle["metrics"], bundle["sha256"]
        exact_keys(metrics, SCHEMA)
        for name, kind in SCHEMA.items():
            value = metrics[name]
            if kind is float:
                valid = type(value) in (float, int) and math.isfinite(value) and value >= 0
            elif kind is int:
                valid = type(value) is int and value >= 0
            else:
                valid = type(value) is bool
            if not valid:
                raise ValueError(f"invalid metric: {name}")

        frozen = (root / "design_gate.json").read_bytes()
        if hashlib.sha256(frozen).hexdigest() != DESIGN_SHA256:
            raise ValueError("design digest")
        gate = parse(frozen)
        exact_keys(digests, gate["sources"])
        for name, digest in digests.items():
            source = root / name
            if not source.resolve().is_relative_to(root.resolve()):
                raise ValueError("source escapes bundle")
            if type(digest) is not str or not re.fullmatch("[a-f0-9]{64}", digest):
                raise ValueError("invalid digest syntax")
            data = source.read_bytes()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"source digest: {name}")
            parse(data)

        m = metrics
        if (m["target_killed"] > m["target_theorems"] or m["new_killed"] > m["new_theorems"]
                or m["accepted_forgery"] > m["fixtures"] or m["counterfactuals"] > 5):
            raise ValueError("inconsistent count")
        if (m["fixtures"] < gate["minimum_fixtures"]
                or m["new_theorems"] < gate["minimum_new_theorems"]
                or m["pins"] != gate["pin_count"] or m["pin_declarations"] != gate["pin_declarations"]
                or m["figures"] != gate["figures"] or m["vbm_writes"] or m["counterfactuals"] != 5):
            return "INVALID_FAIL_CLOSED"
        if (m["target_tests"] != gate["target_tests"] or not m["target_check"]
                or not m["e1_rebuilt"] or not m["e2_rebuilt"] or not m["clock_headline_matches"]
                or m["clock_headline_rel"] > gate["clock_limit"] or not m["coupling_identity"]
                or not m["scalar_shift_obstructed"] or m["target_theorems"] != gate["target_theorems"]
                or m["target_killed"] != m["target_theorems"]
                or m["new_killed"] != m["new_theorems"] or not m["zero_axioms"]):
            return "REFUTED"
        if (m["accepted_forgery"] or m["quadrature_error"] > gate["clock_limit"]
                or m["clock_boundary_rel"] > gate["boundary_ratio"] * m["clock_headline_rel"]
                or m["angular_wall"]):
            return "AMENDED"
        return "VERIFIED"
    except (OSError, ValueError, RuntimeError, TypeError, KeyError, OverflowError):
        return "INVALID_FAIL_CLOSED"


def load(path):
    try:
        return evaluate(parse(Path(path).read_bytes()), Path(path).resolve().parent)
    except (OSError, ValueError, TypeError, OverflowError):
        return "INVALID_FAIL_CLOSED"


if __name__ == "__main__":
    result = load(sys.argv[1] if len(sys.argv) == 2 else ROOT / "evidence.json")
    print(result)
    sys.exit(result == "INVALID_FAIL_CLOSED")
