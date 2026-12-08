"""Frozen Task-0 verdict reducer for Wave 39 Track W39-C.

Pre-registered 3-way verdict classifier enforcing hard governance invariants,
audited Wave 25 Link-1 floor integrity, 16-paradigm x 6-gate matrix completeness,
cross-wave consistency, and deterministic classification between:
  - TOE_CONSTRUCTIVE_SURVIVOR_FOUND
  - MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED
  - INCONSISTENT_LEDGER
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

VALID_VERDICTS = (
    "TOE_CONSTRUCTIVE_SURVIVOR_FOUND",
    "MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED",
    "INCONSISTENT_LEDGER",
)

QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)

EXPECTED_PARADIGM_IDS = tuple(f"P{i:02d}" for i in range(1, 17))
EXPECTED_GATE_IDS = ("G1", "G2", "G3", "G4", "G5", "G6")
VALID_GATE_STATUSES = ("PASS", "PARTIAL", "OPEN", "FAIL")
EXPECTED_DOOR_IDS = ("D1", "D2", "D3")

REQUIRED_GOVERNANCE_EXACT = {
    "fabricated_proxy_spectrum_used": False,
    "link1_global_verdict": "LINK1-CONDITIONAL",
    "link1_full_pass": False,
    "link3_full_pass": False,
    "link4_day0_pass": False,
    "gate5_credit": "OPEN",
    "remote_cloud_spend_usd": 0,
    "tracked_cloud_runs": 0,
    "single_threaded_cpu_only": True,
    "distinct_paper1_paper2_regulators_preserved": True,
}

REQUIRED_BOOL_FLAGS = (
    "p1_all_16_paradigms_ingested_from_disk",
    "p2_shared_constants_zero_contradictions",
    "p2_cross_wave_lean_audit_verified",
    "p3_escape_blueprint_and_3_doors_formalized",
    "p4_wave25_link1_floor_verified",
    "p4_crosscheck_and_lean_verified",
)


def _require_bool(mapping: Mapping[str, Any], key: str) -> bool:
    if key not in mapping:
        raise ValueError(f"Missing required boolean evidence key: {key}")
    val = mapping[key]
    if type(val) is not bool:
        raise TypeError(f"Evidence key {key!r} must be strict bool, got {type(val).__name__}")
    return val


def validate_governance(governance: Mapping[str, Any]) -> None:
    """Fail closed if any mandatory governance or quarantine invariant is violated."""
    for key, expected in REQUIRED_GOVERNANCE_EXACT.items():
        if key not in governance:
            raise ValueError(f"Missing mandatory governance key: {key}")
        actual = governance[key]
        if type(actual) is not type(expected) or actual != expected:
            raise ValueError(
                f"Governance invariant violated for {key}: expected {expected!r}, got {actual!r}"
            )

    quarantine = governance.get("quarantine_exit_codes")
    if not isinstance(quarantine, Mapping) or set(quarantine.keys()) != set(QUARANTINED_COMMITS):
        raise ValueError(
            "quarantine_exit_codes must be a mapping containing the exact 3 quarantined commits"
        )
    for commit in QUARANTINED_COMMITS:
        rc = quarantine[commit]
        if type(rc) is not int or rc != 1:
            raise ValueError(f"Quarantined commit {commit} must have exit code 1, got {rc!r}")


def _audit_matrix(paradigm_matrix: Any) -> tuple[bool, list[str], list[str], dict[str, dict[str, int]]]:
    """Audit the 16x6 paradigm matrix and return (valid, errors, survivor_ids, gate_histogram)."""
    errors: list[str] = []
    survivor_ids: list[str] = []
    gate_histogram: dict[str, dict[str, int]] = {
        g: {s: 0 for s in VALID_GATE_STATUSES} for g in EXPECTED_GATE_IDS
    }

    if not isinstance(paradigm_matrix, Sequence) or isinstance(paradigm_matrix, (str, bytes)):
        return False, ["paradigm_matrix must be a sequence of 16 paradigm records"], [], gate_histogram

    if len(paradigm_matrix) != len(EXPECTED_PARADIGM_IDS):
        errors.append(
            f"paradigm_matrix length must be {len(EXPECTED_PARADIGM_IDS)}, got {len(paradigm_matrix)}"
        )

    seen_ids: list[str] = []
    for idx, row in enumerate(paradigm_matrix):
        if not isinstance(row, Mapping):
            errors.append(f"Row {idx} is not a mapping")
            continue
        pid = row.get("id")
        if not isinstance(pid, str) or pid not in EXPECTED_PARADIGM_IDS:
            errors.append(f"Row {idx} has invalid paradigm id {pid!r}")
            continue
        seen_ids.append(pid)

        gates = row.get("gates")
        if not isinstance(gates, Mapping):
            errors.append(f"Paradigm {pid} missing gates mapping")
            continue
        if set(gates.keys()) != set(EXPECTED_GATE_IDS):
            errors.append(f"Paradigm {pid} gates keys mismatch: {sorted(gates.keys())}")
            continue

        row_valid = True
        all_pass = True
        for gid in EXPECTED_GATE_IDS:
            st = gates[gid]
            if not isinstance(st, str) or st not in VALID_GATE_STATUSES:
                errors.append(f"Paradigm {pid} gate {gid} has invalid status {st!r}")
                row_valid = False
                all_pass = False
            else:
                gate_histogram[gid][st] += 1
                if st != "PASS":
                    all_pass = False
        if row_valid and all_pass:
            survivor_ids.append(pid)

    if len(set(seen_ids)) != len(seen_ids):
        errors.append("Duplicate paradigm IDs detected in paradigm_matrix")
    if set(seen_ids) != set(EXPECTED_PARADIGM_IDS):
        missing = sorted(set(EXPECTED_PARADIGM_IDS) - set(seen_ids))
        if missing:
            errors.append(f"Missing paradigm IDs: {missing}")

    return len(errors) == 0, errors, survivor_ids, gate_histogram


def _audit_doors(escape_doors: Any) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not isinstance(escape_doors, Sequence) or isinstance(escape_doors, (str, bytes)):
        return False, ["escape_doors must be a sequence of 3 door records"]
    if len(escape_doors) != len(EXPECTED_DOOR_IDS):
        errors.append(f"escape_doors length must be 3, got {len(escape_doors)}")
    seen: list[str] = []
    for idx, item in enumerate(escape_doors):
        if not isinstance(item, Mapping):
            errors.append(f"Door {idx} is not a mapping")
            continue
        did = item.get("id")
        if not isinstance(did, str) or did not in EXPECTED_DOOR_IDS:
            errors.append(f"Door {idx} has invalid id {did!r}")
            continue
        seen.append(did)
        if item.get("currently_closed_as_survivor") is not False:
            errors.append(
                f"Door {did} must have strict bool currently_closed_as_survivor=False unless survivor exists"
            )
    if set(seen) != set(EXPECTED_DOOR_IDS) or len(seen) != len(set(seen)):
        errors.append("escape_doors must contain exact unique IDs D1, D2, D3")
    return len(errors) == 0, errors


def classify_verdict(evidence: Mapping[str, Any]) -> dict[str, Any]:
    """Deterministically evaluate the frozen 3-way verdict from structured evidence."""
    if not isinstance(evidence, Mapping):
        raise TypeError("evidence must be a mapping")

    governance = evidence.get("governance")
    if not isinstance(governance, Mapping):
        raise ValueError("Missing or malformed 'governance' block")
    validate_governance(governance)

    flags = {key: _require_bool(evidence, key) for key in REQUIRED_BOOL_FLAGS}

    inconsistency_reasons: list[str] = []
    matrix_ok, matrix_errors, survivor_ids, gate_histogram = _audit_matrix(
        evidence.get("paradigm_matrix")
    )
    if not matrix_ok:
        inconsistency_reasons.extend(matrix_errors)

    for key in (
        "p1_all_16_paradigms_ingested_from_disk",
        "p2_shared_constants_zero_contradictions",
        "p2_cross_wave_lean_audit_verified",
        "p4_wave25_link1_floor_verified",
        "p4_crosscheck_and_lean_verified",
    ):
        if not flags[key]:
            inconsistency_reasons.append(f"Required ledger integrity flag is False: {key}")

    if inconsistency_reasons:
        verdict = "INCONSISTENT_LEDGER"
        rationale = (
            "Cross-wave ledger consistency, disk ingestion, Wave 25 Link-1 floor replay, "
            "independent cross-check, or 16x6 paradigm matrix integrity failed verification."
        )
    elif len(survivor_ids) >= 1:
        verdict = "TOE_CONSTRUCTIVE_SURVIVOR_FOUND"
        rationale = (
            f"Consistent 39-wave master ledger identifies {len(survivor_ids)}/16 audited "
            f"paradigm(s) passing all six joint 4D ToE gates G1..G6: {', '.join(survivor_ids)}."
        )
    else:
        doors_ok, door_errors = _audit_doors(evidence.get("escape_doors"))
        if not flags["p3_escape_blueprint_and_3_doors_formalized"] or not doors_ok:
            if not flags["p3_escape_blueprint_and_3_doors_formalized"]:
                inconsistency_reasons.append(
                    "p3_escape_blueprint_and_3_doors_formalized is False with 0/16 survivors"
                )
            inconsistency_reasons.extend(door_errors)
            verdict = "INCONSISTENT_LEDGER"
            rationale = (
                "Zero paradigms pass G1..G6, but the formal minimal escape blueprint or "
                "3-door catalog (D1, D2, D3) failed completeness validation."
            )
        else:
            verdict = "MASTER_NECESSARY_ESCAPE_BLUEPRINT_VERIFIED"
            rationale = (
                "All 16/16 ToE paradigms are machine-ingested from disk with zero cross-wave "
                "contradictions, audited Wave 25 Link-1 floor, independent cross-check, and "
                "Pure-Init Lean 4.36.0 certification; 0/16 pass G1..G6 simultaneously, and "
                "the minimal necessary escape specification plus 3 unclosed doors (D1, D2, D3) "
                "are formally verified."
            )

    assert verdict in VALID_VERDICTS
    return {
        "schema_version": "w39c-verdict-v1",
        "track": "W39-C",
        "verdict": verdict,
        "rationale": rationale,
        "survivor_count": len(survivor_ids),
        "survivor_ids": survivor_ids,
        "paradigm_count": len(EXPECTED_PARADIGM_IDS),
        "gate_histogram": gate_histogram,
        "inconsistency_reasons": inconsistency_reasons,
        "flags": flags,
        "governance": dict(governance),
    }
