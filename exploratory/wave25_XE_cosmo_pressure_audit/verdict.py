"""Grade-driven verdict classifier for Wave 25 X-E-Cosmo-Pressure audit."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

ALLOWED_PROBE_GRADES = frozenset(
    {"PASS", "MINOR_NOTE", "MAJOR_DEFECT", "CRITICAL_FAIL", "OPEN", "NOT_RUN"}
)
VERDICT_CLASSES = (
    "AUDIT_CONFIRMED",
    "AUDIT_CONFIRMED_WITH_MINOR_NOTES",
    "AUDIT_AMENDED_MAJOR",
    "AUDIT_REJECTED_CRITICAL",
    "AUDIT_INCOMPLETE",
)
REQUIRED_SEVERITY_KEYS = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS", "OPEN")


def _reject_constant(name: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {name}")


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key rejected: {k!r}")
        out[k] = v
    return out


def load_strict_json(path: str | Path) -> Any:
    raw = Path(path).read_text(encoding="utf-8")
    return json.loads(
        raw,
        parse_constant=_reject_constant,
        object_pairs_hook=_reject_duplicate_keys,
    )


def _validate_nonneg_int(name: str, value: Any) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"Severity count {name!r} must be a non-negative int, got {value!r}")
    return value


def compute_verdict(
    probe_grades: dict[str, str],
    severity_tally: dict[str, int],
    required_probes: list[str] | tuple[str, ...],
) -> str:
    """Compute overall audit verdict strictly from probe grades and severity tally."""
    if not isinstance(probe_grades, dict):
        raise ValueError("probe_grades must be a dict")
    if not isinstance(severity_tally, dict):
        raise ValueError("severity_tally must be a dict")
    if not required_probes:
        raise ValueError("required_probes must be non-empty")

    req_set = set(required_probes)
    if len(req_set) != len(required_probes):
        raise ValueError("Duplicate probe id in required_probes")

    unknown = set(probe_grades.keys()) - req_set
    if unknown:
        raise ValueError(f"Unknown probe ids present: {sorted(unknown)}")

    missing = req_set - set(probe_grades.keys())
    if missing:
        return "AUDIT_INCOMPLETE"

    grades = []
    for pid in required_probes:
        g = probe_grades[pid]
        if not isinstance(g, str) or g not in ALLOWED_PROBE_GRADES:
            raise ValueError(f"Invalid grade {g!r} for probe {pid!r}")
        grades.append(g)

    for key in REQUIRED_SEVERITY_KEYS:
        if key not in severity_tally:
            raise ValueError(f"Missing severity tally key {key!r}")
    crit = _validate_nonneg_int("CRITICAL", severity_tally["CRITICAL"])
    maj = _validate_nonneg_int("MAJOR", severity_tally["MAJOR"])
    minor = _validate_nonneg_int("MINOR", severity_tally["MINOR"])
    _validate_nonneg_int("VERIFIED_PASS", severity_tally["VERIFIED_PASS"])
    _validate_nonneg_int("OPEN", severity_tally["OPEN"])

    if any(g in ("OPEN", "NOT_RUN") for g in grades):
        return "AUDIT_INCOMPLETE"
    if crit >= 1 or any(g == "CRITICAL_FAIL" for g in grades):
        return "AUDIT_REJECTED_CRITICAL"
    if maj >= 1 or any(g == "MAJOR_DEFECT" for g in grades):
        return "AUDIT_AMENDED_MAJOR"
    if minor >= 1 or any(g == "MINOR_NOTE" for g in grades):
        return "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    return "AUDIT_CONFIRMED"


def compute_verdict_from_gate(
    gate_path: str | Path,
    probe_grades: dict[str, str],
    severity_tally: dict[str, int],
) -> str:
    gate = load_strict_json(gate_path)
    req = [p["id"] for p in gate["probes"]]
    return compute_verdict(probe_grades, severity_tally, req)
