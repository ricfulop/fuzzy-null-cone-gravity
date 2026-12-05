"""Pure grade-driven verdict reducer for the Wave 25 X-C3 cross-lab audit."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping

FOLDER = Path(__file__).resolve().parent
GATE_PATH = FOLDER / "design_gate.json"

ALLOWED_GRADES = frozenset(
    {"PASS", "PASS_WITH_MINOR", "MAJOR_DEFECT", "CRITICAL_FAIL", "OPEN"}
)

REQUIRED_PROBES = (
    "XC3_P1_provenance_freeze_and_errata_compliance",
    "XC3_P2_verdict_reachability_and_tamper_audit",
    "XC3_P3_exhaustive_zk_charge_and_anomaly_classification",
    "XC3_P4_target_lean_replay_and_ftheory_scope",
    "XC3_P5_lean_universal_classification_formalization",
)


def _reject_constant(value: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {value}")


def _unique_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, val in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key rejected: {key}")
        out[key] = val
    return out


def strict_loads(raw: bytes | str) -> object:
    if isinstance(raw, bytes):
        raw = raw.decode("utf-8")
    return json.loads(
        raw,
        parse_constant=_reject_constant,
        object_pairs_hook=_unique_keys,
    )


def strict_dumps(obj: object) -> str:
    return json.dumps(obj, indent=2, allow_nan=False) + "\n"


def reduce_audit_verdict(probe_grades: Mapping[str, str]) -> str:
    if tuple(sorted(probe_grades.keys())) != tuple(sorted(REQUIRED_PROBES)):
        raise ValueError(
            f"Probe set mismatch: got {sorted(probe_grades.keys())}, "
            f"expected {sorted(REQUIRED_PROBES)}"
        )
    grades = [probe_grades[p] for p in REQUIRED_PROBES]
    for probe, grade in zip(REQUIRED_PROBES, grades):
        if grade not in ALLOWED_GRADES:
            raise ValueError(f"Invalid grade {grade!r} for probe {probe}")
    if any(g == "CRITICAL_FAIL" for g in grades):
        return "AUDIT_REJECTED"
    if any(g == "MAJOR_DEFECT" for g in grades):
        return "AUDIT_AMENDED_MAJOR"
    if any(g == "OPEN" for g in grades):
        return "AUDIT_INCOMPLETE"
    if any(g == "PASS_WITH_MINOR" for g in grades):
        return "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    return "AUDIT_CONFIRMED"
