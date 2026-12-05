"""Pure grade-driven verdict reducer for Wave 25 X-E-Schema + C2b Gravity Bridge Audit."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
GATE_PATH = HERE / "design_gate.json"


def _reject_constant(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {token}")


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"Duplicate JSON key: {k}")
        out[k] = v
    return out


def strict_json_loads(raw: str) -> Any:
    return json.loads(raw, parse_constant=_reject_constant, object_pairs_hook=_reject_duplicate_keys)


def load_gate(path: Path = GATE_PATH) -> dict[str, Any]:
    return strict_json_loads(path.read_text(encoding="utf-8"))


def compute_target_verdict(probe_grades: list[str], lean_grade: str) -> str:
    if "CRITICAL_FAIL" in probe_grades or lean_grade == "CRITICAL_FAIL":
        return "AUDIT_CRITICAL_FAIL"
    if "OPEN" in probe_grades or lean_grade != "VERIFIED_PASS":
        return "AUDIT_INCOMPLETE"
    if "AMENDED_MAJOR" in probe_grades:
        return "AUDIT_AMENDED_MAJOR"
    if "CONFIRMED_WITH_MINOR_NOTES" in probe_grades:
        return "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    return "AUDIT_VERIFIED_PASS"


def compute_verdict(grades: dict[str, str], gate: dict[str, Any] | None = None) -> dict[str, Any]:
    """Derive joint and per-target audit verdicts strictly from probe grades (zero overrides)."""
    gate = gate or load_gate()
    probes_spec = gate["probes"]
    expected_keys = set(probes_spec.keys())
    if set(grades.keys()) != expected_keys:
        raise ValueError(f"Probe grade keys mismatch: got {sorted(grades)}, expected {sorted(expected_keys)}")
    for k, g in grades.items():
        if not isinstance(g, str) or g not in probes_spec[k]["allowed_grades"]:
            raise ValueError(f"Invalid grade {g!r} for probe {k}")

    vals = list(grades.values())
    p6 = grades["P6_lean_formal_verification"]

    if "CRITICAL_FAIL" in vals:
        joint = "AUDIT_CRITICAL_FAIL"
        reason = "At least one pre-registered audit probe failed with CRITICAL_FAIL."
    elif "OPEN" in vals or p6 != "VERIFIED_PASS":
        joint = "AUDIT_INCOMPLETE"
        reason = "At least one audit probe remains OPEN or Lean verification (P6) has not passed."
    elif "AMENDED_MAJOR" in vals:
        joint = "AUDIT_AMENDED_MAJOR"
        reason = "All probes and Lean proofs completed; at least one MAJOR contract/semantic amendment is required."
    elif "CONFIRMED_WITH_MINOR_NOTES" in vals:
        joint = "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
        reason = "All probes and Lean proofs completed with zero CRITICAL/MAJOR findings and >= 1 MINOR note."
    else:
        joint = "AUDIT_VERIFIED_PASS"
        reason = "All 6 pre-registered audit probes and pure-Init Lean 4.36.0 proofs passed cleanly."

    target_a_verdict = compute_target_verdict(
        [
            grades["P1_provenance_and_hygiene"],
            grades["P2_eschema_adversarial_semantics"],
            grades["P4_cross_lane_contract_alignment"],
            grades["P5_independent_reference_spec"],
        ],
        p6,
    )
    target_b_verdict = compute_target_verdict(
        [
            grades["P1_provenance_and_hygiene"],
            grades["P3_c2b_gravity_adapter_adversarial"],
            grades["P4_cross_lane_contract_alignment"],
            grades["P5_independent_reference_spec"],
        ],
        p6,
    )

    assert joint in gate["verdict_classes"]
    return {
        "verdict": joint,
        "target_A_eschema_verdict": target_a_verdict,
        "target_B_c2b_gravity_verdict": target_b_verdict,
        "reason": reason,
        "grades": dict(grades),
    }
