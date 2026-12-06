"""Grade-driven, pre-registered verdict engine for Wave 25 X-E-Schema-v31 audit."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

REQUIRED_PROBES: tuple[str, ...] = (
    "S1_provenance_hygiene_replay",
    "S2_schema_and_parser_boundary_fuzzing",
    "S3_short_range_2d_box_and_yukawa_scope",
    "S4_general_comparisons_axiverse_and_lattice",
    "S5_cross_lane_handoff_alignment",
    "S6_lean_formal_verification",
)

VALID_PROBE_GRADES: frozenset[str] = frozenset(
    {
        "VERIFIED_PASS",
        "PASS_WITH_MINOR_NOTES",
        "AMENDED_MAJOR",
        "BLOCKER_DEFECT",
        "PENDING",
    }
)

VALID_SEVERITIES: frozenset[str] = frozenset({"CRITICAL", "MAJOR", "MINOR"})

VALID_VERDICTS: frozenset[str] = frozenset(
    {
        "AUDIT_VERIFIED_PASS",
        "AUDIT_CONFIRMED_WITH_MINOR_NOTES",
        "AUDIT_AMENDED_MAJOR",
        "AUDIT_BLOCKED_CRITICAL",
        "AUDIT_INCOMPLETE",
    }
)

ALLOWED_AXIOMS: frozenset[str] = frozenset(
    {"propext", "Classical.choice", "Quot.sound"}
)


def _reject_constant(token: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON token rejected: {token!r}")


def _reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"Duplicate JSON key rejected: {key!r}")
        out[key] = value
    return out


def load_strict_json(path: Path) -> Any:
    raw = path.read_text(encoding="utf-8")
    return json.loads(
        raw,
        parse_constant=_reject_constant,
        object_pairs_hook=_reject_duplicate_keys,
    )


def dump_strict_json(obj: Any) -> str:
    return json.dumps(obj, indent=2, sort_keys=False, allow_nan=False) + "\n"


def _is_strict_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _is_strict_bool(val: Any) -> bool:
    return isinstance(val, bool)


def derive_probe_grade(probe_findings: list[dict[str, Any]]) -> str:
    sevs = [f["severity"] for f in probe_findings]
    if "CRITICAL" in sevs:
        return "BLOCKER_DEFECT"
    if "MAJOR" in sevs:
        return "AMENDED_MAJOR"
    if "MINOR" in sevs:
        return "PASS_WITH_MINOR_NOTES"
    return "VERIFIED_PASS"


def validate_lean_status(
    lean_status: dict[str, Any] | None,
    gate: dict[str, Any],
    s6_grade: str,
) -> None:
    if s6_grade == "PENDING":
        return
    if not isinstance(lean_status, dict):
        raise ValueError("Non-PENDING S6 requires a lean_status dict")
    req = gate["pre_registered_probes"]["S6_lean_formal_verification"]
    min_thms = req["min_theorems"]
    min_muts = req["min_mutations_killed"]
    allowed = frozenset(req["allowed_axioms"])

    for k in ("theorem_count", "mutations_killed", "mutations_total", "warning_count", "sorry_count"):
        if k not in lean_status or not _is_strict_int(lean_status[k]):
            raise ValueError(f"lean_status.{k} must be a strict int")
    if not _is_strict_bool(lean_status.get("compiled_clean")):
        raise ValueError("lean_status.compiled_clean must be a strict bool")
    axioms = lean_status.get("axioms_used")
    if not isinstance(axioms, list) or not all(isinstance(a, str) for a in axioms):
        raise ValueError("lean_status.axioms_used must be a list of strings")

    meets_bar = (
        lean_status["compiled_clean"] is True
        and lean_status["warning_count"] == 0
        and lean_status["sorry_count"] == 0
        and lean_status["theorem_count"] >= min_thms
        and lean_status["mutations_killed"] >= min_muts
        and lean_status["mutations_killed"] == lean_status["mutations_total"]
        and frozenset(axioms).issubset(allowed)
    )
    if s6_grade == "VERIFIED_PASS" and not meets_bar:
        raise ValueError("S6 cannot be VERIFIED_PASS when Lean proof bar is not met")


def compute_verdict(
    probe_grades: dict[str, str],
    findings: list[dict[str, Any]],
    gate: dict[str, Any],
    lean_status: dict[str, Any] | None = None,
) -> dict[str, Any]:
    if not isinstance(probe_grades, dict):
        raise ValueError("probe_grades must be a dict")
    if set(probe_grades.keys()) != set(REQUIRED_PROBES):
        missing = sorted(set(REQUIRED_PROBES) - set(probe_grades.keys()))
        extra = sorted(set(probe_grades.keys()) - set(REQUIRED_PROBES))
        raise ValueError(f"probe_grades key mismatch: missing={missing}, extra={extra}")

    for probe, grade in probe_grades.items():
        if not isinstance(grade, str) or grade not in VALID_PROBE_GRADES:
            raise ValueError(f"Invalid grade {grade!r} for probe {probe!r}")

    if not isinstance(findings, list):
        raise ValueError("findings must be a list")

    by_probe: dict[str, list[dict[str, Any]]] = {p: [] for p in REQUIRED_PROBES}
    seen_ids: set[str] = set()
    sev_counts = {"CRITICAL": 0, "MAJOR": 0, "MINOR": 0}

    for item in findings:
        if not isinstance(item, dict):
            raise ValueError("Each finding must be a dict")
        fid = item.get("finding_id")
        probe = item.get("probe")
        sev = item.get("severity")
        summary = item.get("summary")
        if not isinstance(fid, str) or not fid.strip():
            raise ValueError("finding_id must be a non-empty string")
        if fid in seen_ids:
            raise ValueError(f"Duplicate finding_id: {fid!r}")
        seen_ids.add(fid)
        if probe not in by_probe:
            raise ValueError(f"Finding {fid!r} references unknown probe {probe!r}")
        if sev not in VALID_SEVERITIES:
            raise ValueError(f"Finding {fid!r} has invalid severity {sev!r}")
        if not isinstance(summary, str) or not summary.strip():
            raise ValueError(f"Finding {fid!r} requires a non-empty summary")
        by_probe[probe].append(item)
        sev_counts[sev] += 1

    # Enforce strict grade <-> findings consistency for every non-PENDING probe
    for probe, grade in probe_grades.items():
        if grade == "PENDING":
            if by_probe[probe]:
                raise ValueError(f"PENDING probe {probe!r} cannot carry findings")
            continue
        expected = derive_probe_grade(by_probe[probe])
        if grade != expected:
            raise ValueError(
                f"Probe {probe!r} declared grade {grade!r} contradicts findings-derived grade {expected!r}"
            )

    validate_lean_status(lean_status, gate, probe_grades["S6_lean_formal_verification"])

    grades_list = [probe_grades[p] for p in REQUIRED_PROBES]
    if "PENDING" in grades_list:
        verdict = "AUDIT_INCOMPLETE"
    elif "BLOCKER_DEFECT" in grades_list:
        verdict = "AUDIT_BLOCKED_CRITICAL"
    elif "AMENDED_MAJOR" in grades_list:
        verdict = "AUDIT_AMENDED_MAJOR"
    elif "PASS_WITH_MINOR_NOTES" in grades_list:
        verdict = "AUDIT_CONFIRMED_WITH_MINOR_NOTES"
    else:
        verdict = "AUDIT_VERIFIED_PASS"

    assert verdict in VALID_VERDICTS
    # Sanity check finite numbers if any metric is later attached
    for cnt in sev_counts.values():
        if not _is_strict_int(cnt) or cnt < 0 or not math.isfinite(cnt):
            raise ValueError("Invalid severity count")

    return {
        "verdict": verdict,
        "probe_grades": {p: probe_grades[p] for p in REQUIRED_PROBES},
        "severity_counts": sev_counts,
        "finding_count": len(findings),
    }
