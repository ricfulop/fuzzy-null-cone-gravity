"""Frozen verdict reducer for X-A3b-G0cG1 cross-family audit."""

from __future__ import annotations

from typing import Any

REQUIRED_PROBES = ("P1", "P2", "P3", "P4", "P5", "P6")
ALLOWED_SEVERITIES = ("CRITICAL", "MAJOR", "MINOR")
ALLOWED_VERDICTS = (
    "AUDIT_CONFIRMED",
    "AUDIT_CONFIRMED_WITH_MINOR_NOTES",
    "AUDIT_AMENDED_MAJOR",
    "AUDIT_REFUTED_CRITICAL",
)


def _require_strict_bool(value: Any, name: str) -> bool:
    if type(value) is not bool:
        raise ValueError(f"{name} must be a strict bool, got {type(value).__name__}")
    return value


def _require_nonneg_int(value: Any, name: str) -> int:
    if type(value) is not int or value < 0:
        raise ValueError(f"{name} must be a non-negative int, got {value!r}")
    return value


def evaluate_audit(payload: dict[str, Any], gate: dict[str, Any]) -> dict[str, Any]:
    """Deterministically grade X-A3b-G0cG1 from frozen gate rules."""
    if not isinstance(payload, dict) or not isinstance(gate, dict):
        raise ValueError("payload and gate must be dicts")

    probes = payload.get("probes")
    if not isinstance(probes, dict) or set(probes) != set(REQUIRED_PROBES):
        raise ValueError(f"probes must contain exact keys {REQUIRED_PROBES}")

    probe_pass: dict[str, bool] = {}
    for pid in REQUIRED_PROBES:
        entry = probes[pid]
        if not isinstance(entry, dict):
            raise ValueError(f"probe {pid} must be a dict")
        probe_pass[pid] = _require_strict_bool(entry.get("passed"), f"probes.{pid}.passed")

    lean_theorems = _require_nonneg_int(payload.get("lean_theorems"), "lean_theorems")
    lean_mutations_killed = _require_nonneg_int(
        payload.get("lean_mutations_killed"), "lean_mutations_killed"
    )
    lean_mutations_total = _require_nonneg_int(
        payload.get("lean_mutations_total"), "lean_mutations_total"
    )
    lean_warnings = _require_nonneg_int(payload.get("lean_warnings"), "lean_warnings")
    lean_sorry = _require_nonneg_int(payload.get("lean_sorry"), "lean_sorry")

    rules = gate["grading_rules"]
    min_thms = _require_nonneg_int(rules["min_lean_theorems"], "min_lean_theorems")
    min_muts = _require_nonneg_int(rules["min_lean_mutations_killed"], "min_lean_mutations_killed")

    lean_ok = (
        lean_theorems >= min_thms
        and lean_mutations_killed >= min_muts
        and lean_mutations_killed == lean_mutations_total
        and lean_warnings == 0
        and lean_sorry == 0
    )
    if probe_pass["P5"] and not lean_ok:
        raise ValueError("P5 cannot be passed when Lean requirements are unmet")

    findings = payload.get("findings")
    if not isinstance(findings, list):
        raise ValueError("findings must be a list")

    counts = {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0}
    seen_ids: set[str] = set()
    for idx, finding in enumerate(findings):
        if not isinstance(finding, dict):
            raise ValueError(f"finding[{idx}] must be a dict")
        fid = finding.get("id")
        sev = finding.get("severity")
        if not isinstance(fid, str) or not fid.strip() or fid in seen_ids:
            raise ValueError(f"finding[{idx}] has invalid or duplicate id: {fid!r}")
        if sev not in ALLOWED_SEVERITIES:
            raise ValueError(f"finding[{idx}] has invalid severity: {sev!r}")
        seen_ids.add(fid)
        counts[sev] += 1

    math_confirmed = (
        probe_pass["P2"]
        and probe_pass["P3"]
        and probe_pass["P4"]
        and counts["CRITICAL"] == 0
    )
    all_probes_pass = all(probe_pass.values()) and lean_ok

    if not all_probes_pass or counts["CRITICAL"] > 0:
        verdict = "AUDIT_REFUTED_CRITICAL"
    elif counts["MAJOR"] > 0:
        verdict = "AUDIT_AMENDED_MAJOR"
    elif counts["MINOR"] > 0:
        verdict = "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    else:
        verdict = "AUDIT_CONFIRMED"

    link1_claimed = _require_strict_bool(payload.get("link1_pass_claimed", False), "link1_pass_claimed")
    if link1_claimed:
        raise ValueError("link1_pass_claimed must remain False for X-A3b-G0cG1")

    return {
        "audit_id": gate["audit_id"],
        "target_commit": gate["target_commit"],
        "verdict": verdict,
        "mathematical_truth_status": "CONFIRMED" if math_confirmed else "REFUTED",
        "g0c_global_symbolic_certificate": "CERTIFIED" if (probe_pass["P2"] and probe_pass["P5"] and lean_ok) else "UNVERIFIED",
        "g1_structure_certificate": "CERTIFIED" if (probe_pass["P3"] and probe_pass["P4"] and probe_pass["P5"] and lean_ok) else "UNVERIFIED",
        "all_probes_pass": all_probes_pass,
        "counts": counts,
        "lean": {
            "theorems": lean_theorems,
            "mutations_killed": lean_mutations_killed,
            "mutations_total": lean_mutations_total,
            "warnings": lean_warnings,
            "sorry": lean_sorry,
        },
        "link1_pass_claimed": False,
    }
