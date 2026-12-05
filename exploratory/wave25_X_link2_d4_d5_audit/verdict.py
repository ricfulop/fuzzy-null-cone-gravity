"""Pure grade-driven verdict reducer for the Wave 25 D4/D5 cross-lab audit."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Mapping

FOLDER = Path(__file__).resolve().parent
GATE_PATH = FOLDER / "design_gate.json"

ALLOWED_GRADES = frozenset(
    {"PASS", "PASS_WITH_MINOR", "MAJOR_DEFECT", "CRITICAL_FAIL", "OPEN"}
)

REQUIRED_D5_PROBES = (
    "D5_P1_provenance_freeze_hygiene",
    "D5_P2_independent_minimax_and_oracle",
    "D5_P3_adversarial_contract_and_tamper",
    "D5_P4_lean_universal_formalization",
)

REQUIRED_D4_PROBES = (
    "D4_P1_provenance_freeze_correction_hygiene",
    "D4_P2_independent_exact_controls_and_pooling",
    "D4_P3_noncommuting_bound_sharpness_and_adversarial",
    "D4_P4_lean_identities_and_bound_formalization",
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


def reduce_target_verdict(
    probe_grades: Mapping[str, str],
    required_probes: tuple[str, ...],
) -> str:
    if tuple(sorted(probe_grades.keys())) != tuple(sorted(required_probes)):
        raise ValueError(
            f"Probe set mismatch: got {sorted(probe_grades.keys())}, "
            f"expected {sorted(required_probes)}"
        )
    grades = [probe_grades[p] for p in required_probes]
    for probe, grade in zip(required_probes, grades):
        if grade not in ALLOWED_GRADES:
            raise ValueError(f"Invalid grade {grade!r} for probe {probe}")
    if any(g in {"CRITICAL_FAIL", "MAJOR_DEFECT"} for g in grades):
        return "REJECTED"
    if any(g == "OPEN" for g in grades):
        return "INCOMPLETE"
    if any(g == "PASS_WITH_MINOR" for g in grades):
        return "CONFIRMED_WITH_MINOR_NOTES"
    return "CONFIRMED"


def reduce_joint_verdict(
    d5_grades: Mapping[str, str],
    d4_grades: Mapping[str, str],
) -> dict[str, str]:
    d5_verdict = reduce_target_verdict(d5_grades, REQUIRED_D5_PROBES)
    d4_verdict = reduce_target_verdict(d4_grades, REQUIRED_D4_PROBES)
    pair = (d5_verdict, d4_verdict)
    if "REJECTED" in pair:
        joint = "AUDIT_REJECTED"
    elif "INCOMPLETE" in pair:
        joint = "AUDIT_INCOMPLETE"
    elif "CONFIRMED_WITH_MINOR_NOTES" in pair:
        joint = "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    else:
        joint = "AUDIT_CONFIRMED"
    return {
        "D5_verdict": d5_verdict,
        "D4_verdict": d4_verdict,
        "joint_verdict": joint,
    }
