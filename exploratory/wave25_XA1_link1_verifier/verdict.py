"""Grade-driven verdict reducer for wave25_XA1_link1_verifier (Erratum 51 compliant).

Computes overall verdict strictly from measured per-probe grades.
Never uses literal verdict overrides.
"""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
VALID_PROBE_GRADES = ("PASS", "PASS_WITH_CORRECTIONS", "FAIL", "OPEN")
VALID_OVERALL = ("VERIFIED_PASS", "VERIFIED_WITH_CORRECTIONS", "REFUTED_OR_FAIL", "INCOMPLETE")


def load_gate(path: Path | None = None) -> dict:
    p = path or (HERE / "design_gate.json")
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh, parse_constant=_reject_nan)


def _reject_nan(val: str):
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {val}")


def compute_verdict(probe_grades: dict[str, str], expected_probes: list[str] | tuple[str, ...]) -> dict:
    """Reduce per-probe grades to overall audit verdict per design_gate.json."""
    missing = [k for k in expected_probes if k not in probe_grades]
    extra = [k for k in probe_grades if k not in expected_probes]
    if extra:
        raise ValueError(f"Unexpected probes not in frozen gate: {extra}")

    invalid = {k: v for k, v in probe_grades.items() if v not in VALID_PROBE_GRADES}
    if invalid:
        raise ValueError(f"Invalid probe grade(s): {invalid}")

    counts = {g: 0 for g in VALID_PROBE_GRADES}
    for k in expected_probes:
        g = probe_grades.get(k, "OPEN")
        counts[g] += 1

    if counts["FAIL"] > 0:
        overall = "REFUTED_OR_FAIL"
    elif counts["OPEN"] > 0 or missing:
        overall = "INCOMPLETE"
    elif counts["PASS_WITH_CORRECTIONS"] > 0:
        overall = "VERIFIED_WITH_CORRECTIONS"
    else:
        overall = "VERIFIED_PASS"

    assert overall in VALID_OVERALL
    return {
        "overall_verdict": overall,
        "probe_grades": {k: probe_grades.get(k, "OPEN") for k in expected_probes},
        "counts": counts,
        "missing_probes": missing,
    }


def evaluate_from_results(results: dict, gate: dict | None = None) -> dict:
    g = gate or load_gate()
    expected = list(g["probes"].keys())
    grades = results.get("probe_grades", {})
    return compute_verdict(grades, expected)
