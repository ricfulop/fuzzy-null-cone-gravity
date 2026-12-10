"""Frozen reducer. A finite benchmark never sets a proof field by extrapolation."""

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
THRESHOLDS = json.loads((ROOT / "design_gate.json").read_text())["thresholds"]
METRICS = {
    "classical_edge_identity", "terminal_commutator", "terminal_exchange",
    "terminal_resolvent_error", "finite_counterexample", "matter_slope",
}
FLAGS = {
    "complete_finite_grid", "exact_matter_trace_checks", "joint_limit_certificate",
    "principal_measure_identified", "microscopic_stress_derivation",
    "exact_limit_obstruction",
}


def keys(value, required):
    if type(value) is not dict or set(value) != required:
        raise ValueError("wrong key set")


def classify(evidence):
    keys(evidence, {"schema_version", "metrics", "flags"})
    version = evidence["schema_version"]
    if type(version) is not int or version != 1:
        raise ValueError("invalid schema version")
    metrics, flags = evidence["metrics"], evidence["flags"]
    keys(metrics, METRICS)
    keys(flags, FLAGS)
    for name, value in metrics.items():
        lower, upper = (-12, 12) if name == "matter_slope" else (0, 1e100)
        if type(value) not in (int, float) or not lower <= value <= upper or not math.isfinite(value):
            raise ValueError(f"out of range: {name}")
    if any(type(value) is not bool for value in flags.values()):
        raise ValueError("flags must be booleans")
    if flags["exact_limit_obstruction"] and flags["joint_limit_certificate"]:
        raise ValueError("incompatible proof claims")
    if not flags["complete_finite_grid"]:
        raise ValueError("finite grid is incomplete")
    if metrics["classical_edge_identity"] > THRESHOLDS["classical_edge_identity"]:
        raise ValueError("classical identity control failed")
    if flags["exact_limit_obstruction"]:
        return "BOUNDARY2_OBSTRUCTED"
    fixed_recovery = max(metrics["terminal_commutator"], metrics["terminal_exchange"]) <= THRESHOLDS["terminal_fixed_input"]
    spectral_recovery = metrics["terminal_resolvent_error"] <= THRESHOLDS["terminal_resolvent_error"]
    full_proof = all(flags[name] for name in (
        "joint_limit_certificate", "principal_measure_identified",
        "microscopic_stress_derivation", "exact_matter_trace_checks",
    ))
    if full_proof and fixed_recovery and spectral_recovery:
        return "BOUNDARY2_INTERIOR_DECOUPLED"
    if fixed_recovery or spectral_recovery:
        return "BOUNDARY2_PARTIALLY_SCOPED"
    if metrics["finite_counterexample"] >= THRESHOLDS["exact_finite_counterexample"]:
        return "BOUNDARY2_OBSTRUCTED"
    return "BOUNDARY2_PARTIALLY_SCOPED"


def unique_object(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate JSON key")
    return result


if __name__ == "__main__":
    print(classify(json.loads(Path(sys.argv[1]).read_text(), object_pairs_hook=unique_object)))
