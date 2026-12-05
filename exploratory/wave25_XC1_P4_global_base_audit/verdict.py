"""Grade-driven verdict reducer for Wave 25 X-C1-P4/P5 cross-lab audit."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

GATE_FILE = Path(__file__).resolve().parent / "design_gate.json"


def _reject_nonfinite(constant: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant rejected: {constant}")


def canonical_digest(data: dict[str, Any]) -> str:
    """Return the SHA-256 hex digest of canonical strict JSON bytes."""
    encoded = json.dumps(
        data, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def load_gate(path: Path = GATE_FILE) -> tuple[dict[str, Any], str]:
    """Load design_gate.json with strict RFC-8259 checks and return (gate, sha256)."""
    raw_bytes = Path(path).read_bytes()
    gate = json.loads(raw_bytes.decode("utf-8"), parse_constant=_reject_nonfinite)
    if not isinstance(gate, dict):
        raise ValueError("design_gate.json root must be a JSON object")
    return gate, hashlib.sha256(raw_bytes).hexdigest()


def validate_grades(grades: dict[str, str], gate: dict[str, Any]) -> None:
    """Verify exact probe-key match and valid enum grade per probe."""
    if not isinstance(grades, dict):
        raise ValueError("grades must be a mapping")
    probe_specs = gate["probes"]
    expected_keys = set(probe_specs.keys())
    given_keys = set(grades.keys())
    if given_keys != expected_keys:
        missing = sorted(expected_keys - given_keys)
        extra = sorted(given_keys - expected_keys)
        raise ValueError(f"Probe key mismatch: missing={missing}, extra={extra}")
    for key, spec in probe_specs.items():
        allowed = spec["allowed"]
        val = grades[key]
        if not isinstance(val, str) or val not in allowed:
            raise ValueError(f"Invalid grade for {key}: {val!r} not in {allowed}")


def compute_verdict(
    grades: dict[str, str],
    gate: dict[str, Any] | None = None,
    gate_sha256: str | None = None,
) -> dict[str, Any]:
    """Reduce per-probe grades into overall audit verdict without hard-coded literals."""
    if gate is None:
        gate, file_sha = load_gate()
        gate_sha256 = gate_sha256 or file_sha
    elif gate_sha256 is None:
        gate_sha256 = canonical_digest(gate)

    validate_grades(grades, gate)

    b1 = grades["B1_blowup_ring_and_normal_bundle"]
    b2 = grades["B2_base_loci_and_restriction_surjectivity"]
    b3 = grades["B3_global_flatness_and_singularities"]
    b4 = grades["B4_p4b_yukawa_incidence"]
    b5 = grades["B5_p5_g4_flux_and_tadpole"]
    b6 = grades["B6_lean_certificates"]

    reasons: list[str] = []
    if "INCOMPLETE" in grades.values() or b6 == "FAIL":
        verdict = "AUDIT_INCOMPLETE"
        reasons.append("At least one probe is INCOMPLETE or Lean certificates failed.")
    elif b1 == "FAIL" or "OBSTRUCTED_SCOPED" in (b2, b3, b4, b5):
        verdict = "AUDIT_OBSTRUCTED_SCOPED"
        reasons.append("Ring verification failed or at least one global/flux probe found a scoped obstruction.")
    elif "CORRECTION_NEEDED" in (b1, b2, b3, b4, b5) or b5 == "OPEN":
        verdict = "AUDIT_VERIFIED_WITH_CORRECTIONS"
        reasons.append("Core checks pass with corrections required or P5 G4 flux remains open.")
    else:
        verdict = "AUDIT_VERIFIED_PASS"
        reasons.append("All six independent probes B1-B6 passed without corrections.")

    if verdict not in gate["overall_verdicts"]:
        raise RuntimeError(f"Reducer emitted unexpected verdict: {verdict}")

    return {
        "verdict": verdict,
        "grades": dict(grades),
        "gate_sha256": gate_sha256,
        "reasons": reasons,
    }


def synthetic_reachability_cases() -> dict[str, dict[str, Any]]:
    """Explicit synthetic probe vectors reaching every overall audit verdict class."""
    return {
        "AUDIT_VERIFIED_PASS": {
            "expected": "AUDIT_VERIFIED_PASS",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "VERIFIED_PASS",
                "B2_base_loci_and_restriction_surjectivity": "VERIFIED_PASS",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "VERIFIED_PASS",
                "B6_lean_certificates": "VERIFIED_PASS",
            },
        },
        "AUDIT_VERIFIED_WITH_CORRECTIONS_via_B2": {
            "expected": "AUDIT_VERIFIED_WITH_CORRECTIONS",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "VERIFIED_PASS",
                "B2_base_loci_and_restriction_surjectivity": "CORRECTION_NEEDED",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "VERIFIED_PASS",
                "B6_lean_certificates": "VERIFIED_PASS",
            },
        },
        "AUDIT_VERIFIED_WITH_CORRECTIONS_via_B5_OPEN": {
            "expected": "AUDIT_VERIFIED_WITH_CORRECTIONS",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "VERIFIED_PASS",
                "B2_base_loci_and_restriction_surjectivity": "VERIFIED_PASS",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "OPEN",
                "B6_lean_certificates": "VERIFIED_PASS",
            },
        },
        "AUDIT_OBSTRUCTED_SCOPED_via_B1_FAIL": {
            "expected": "AUDIT_OBSTRUCTED_SCOPED",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "FAIL",
                "B2_base_loci_and_restriction_surjectivity": "VERIFIED_PASS",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "VERIFIED_PASS",
                "B6_lean_certificates": "VERIFIED_PASS",
            },
        },
        "AUDIT_OBSTRUCTED_SCOPED_via_B2": {
            "expected": "AUDIT_OBSTRUCTED_SCOPED",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "VERIFIED_PASS",
                "B2_base_loci_and_restriction_surjectivity": "OBSTRUCTED_SCOPED",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "OPEN",
                "B6_lean_certificates": "VERIFIED_PASS",
            },
        },
        "AUDIT_INCOMPLETE_via_B6_FAIL": {
            "expected": "AUDIT_INCOMPLETE",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "VERIFIED_PASS",
                "B2_base_loci_and_restriction_surjectivity": "VERIFIED_PASS",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "VERIFIED_PASS",
                "B6_lean_certificates": "FAIL",
            },
        },
        "AUDIT_INCOMPLETE_via_B1_INCOMPLETE": {
            "expected": "AUDIT_INCOMPLETE",
            "grades": {
                "B1_blowup_ring_and_normal_bundle": "INCOMPLETE",
                "B2_base_loci_and_restriction_surjectivity": "VERIFIED_PASS",
                "B3_global_flatness_and_singularities": "VERIFIED_PASS",
                "B4_p4b_yukawa_incidence": "VERIFIED_PASS",
                "B5_p5_g4_flux_and_tadpole": "VERIFIED_PASS",
                "B6_lean_certificates": "VERIFIED_PASS",
            },
        },
    }
