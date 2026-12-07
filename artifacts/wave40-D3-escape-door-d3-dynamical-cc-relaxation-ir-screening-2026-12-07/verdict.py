"""Frozen Task-0 verdict reducer for Wave 40 Track W40-D3.

Pre-registered deterministic 3-way verdict classifier for Escape Door D3
(dynamical cosmological-constant relaxation, IR graviton secular screening,
membrane/4-form discharge, self-organised localisation, and post-reheating
causal-timing theorems):
  - CONSTRUCTIVE_DOOR_D3_BREACH
  - HOLD_EXACT_OPEN_GAP
  - SCOPED_OBSTRUCTION_DOOR_D3_CLOSED
"""

from __future__ import annotations

from typing import Any, Mapping, Sequence

VALID_VERDICTS = (
    "CONSTRUCTIVE_DOOR_D3_BREACH",
    "HOLD_EXACT_OPEN_GAP",
    "SCOPED_OBSTRUCTION_DOOR_D3_CLOSED",
)

QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)

EXPECTED_MECHANISM_IDS = (
    "M1_tsamis_woodard_ir_graviton_screening",
    "M2_chu_quantum_horizon_chaos_screening",
    "M3_branchina_spinodal_rg_ir_screening",
    "M4_fab_four_center_manifold_self_tuning",
    "M5_kaloper_westphal_4form_membrane_discharge",
    "M6_giudice_mccullough_you_sol_cc",
    "M7_gkr_and_mmn_rolling_bounce_relaxation",
    "M8_post_reheating_local_causal_weinberg_screening",
)

EXPECTED_GATE_IDS = (
    "D3_G1",
    "D3_G2",
    "D3_G3",
    "D3_G4",
    "D3_G5",
    "D3_G6",
)

VALID_GATE_STATUSES = ("PASS", "OPEN", "FAIL")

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

REQUIRED_PILLAR_FLAGS = (
    "p1_ir_screening_and_nbreak_verified",
    "p2_membrane_sol_and_bounce_verified",
    "p3_causal_timing_weinberg_ppn_verified",
    "p4_wave25_link1_floor_verified",
    "p4_crosscheck_and_lean_verified",
)


def _require_strict_bool(mapping: Mapping[str, Any], key: str) -> bool:
    if key not in mapping:
        raise ValueError(f"Missing required boolean key: {key}")
    val = mapping[key]
    if type(val) is not bool:
        raise TypeError(f"Key {key!r} must be strict bool, got {type(val).__name__}")
    return val


def validate_governance(governance: Mapping[str, Any]) -> None:
    """Fail closed if any mandatory governance or quarantine invariant is violated."""
    if not isinstance(governance, Mapping):
        raise TypeError("governance must be a mapping")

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
    for sha in QUARANTINED_COMMITS:
        rc = quarantine[sha]
        if type(rc) is not int or rc != 1:
            raise ValueError(f"Quarantined commit {sha} must have exit code 1, got {rc!r}")


def _audit_mechanisms(
    mechanisms: Any,
) -> tuple[list[str], list[str], list[str], dict[str, dict[str, int]]]:
    """Validate all 8 mechanisms across the 6 Door D3 gates.

    Returns (breach_ids, open_gap_ids, closed_ids, gate_histogram).
    """
    if not isinstance(mechanisms, Sequence) or isinstance(mechanisms, (str, bytes)):
        raise TypeError("mechanisms must be a sequence of mechanism audit records")

    if len(mechanisms) != len(EXPECTED_MECHANISM_IDS):
        raise ValueError(
            f"Expected exactly {len(EXPECTED_MECHANISM_IDS)} mechanisms, got {len(mechanisms)}"
        )

    breach_ids: list[str] = []
    open_gap_ids: list[str] = []
    closed_ids: list[str] = []
    gate_histogram: dict[str, dict[str, int]] = {
        gid: {st: 0 for st in VALID_GATE_STATUSES} for gid in EXPECTED_GATE_IDS
    }
    seen_ids: list[str] = []

    for idx, rec in enumerate(mechanisms):
        if not isinstance(rec, Mapping):
            raise TypeError(f"Mechanism record {idx} must be a mapping")
        mid = rec.get("id")
        if not isinstance(mid, str) or mid not in EXPECTED_MECHANISM_IDS:
            raise ValueError(f"Mechanism record {idx} has invalid id {mid!r}")
        seen_ids.append(mid)

        gates = rec.get("gates")
        if not isinstance(gates, Mapping):
            raise ValueError(f"Mechanism {mid} missing gates mapping")
        if set(gates.keys()) != set(EXPECTED_GATE_IDS):
            raise ValueError(
                f"Mechanism {mid} gates mismatch: expected {EXPECTED_GATE_IDS}, got {sorted(gates.keys())}"
            )

        fail_count = 0
        open_count = 0
        for gid in EXPECTED_GATE_IDS:
            st = gates[gid]
            if not isinstance(st, str) or st not in VALID_GATE_STATUSES:
                raise ValueError(f"Mechanism {mid} gate {gid} has invalid status {st!r}")
            gate_histogram[gid][st] += 1
            if st == "FAIL":
                fail_count += 1
            elif st == "OPEN":
                open_count += 1

        if fail_count == 0 and open_count == 0:
            breach_ids.append(mid)
        elif fail_count == 0 and open_count > 0:
            open_gap_ids.append(mid)
        else:
            closed_ids.append(mid)

    if len(set(seen_ids)) != len(EXPECTED_MECHANISM_IDS) or set(seen_ids) != set(
        EXPECTED_MECHANISM_IDS
    ):
        raise ValueError("mechanisms must contain each pre-registered mechanism ID exactly once")

    return breach_ids, open_gap_ids, closed_ids, gate_histogram


def classify_verdict(evidence: Mapping[str, Any]) -> dict[str, Any]:
    """Deterministically evaluate the frozen 3-way verdict from structured evidence."""
    if not isinstance(evidence, Mapping):
        raise TypeError("evidence must be a mapping")

    validate_governance(evidence.get("governance"))

    pillar_flags = {
        key: _require_strict_bool(evidence, key) for key in REQUIRED_PILLAR_FLAGS
    }
    if not all(pillar_flags.values()):
        missing_true = [k for k, v in pillar_flags.items() if not v]
        raise ValueError(
            f"All required verification pillar flags must be True before classification; False: {missing_true}"
        )

    breach_ids, open_gap_ids, closed_ids, gate_histogram = _audit_mechanisms(
        evidence.get("mechanisms")
    )

    if len(breach_ids) >= 1:
        verdict = "CONSTRUCTIVE_DOOR_D3_BREACH"
        rationale = (
            f"{len(breach_ids)}/{len(EXPECTED_MECHANISM_IDS)} audited Door D3 mechanism(s) "
            f"simultaneously cleared all six gates D3_G1..D3_G6: {', '.join(breach_ids)}."
        )
    elif len(open_gap_ids) >= 1:
        verdict = "HOLD_EXACT_OPEN_GAP"
        rationale = (
            f"0/{len(EXPECTED_MECHANISM_IDS)} mechanisms breached Door D3, while "
            f"{len(open_gap_ids)}/{len(EXPECTED_MECHANISM_IDS)} survived every quantitative gate "
            f"with unresolved exact computation(s): {', '.join(open_gap_ids)}."
        )
    else:
        verdict = "SCOPED_OBSTRUCTION_DOOR_D3_CLOSED"
        rationale = (
            f"All {len(closed_ids)}/{len(EXPECTED_MECHANISM_IDS)} pre-registered Door D3 "
            "mechanisms (IR graviton secular screening, quantum horizon chaos, withdrawn R+R^2 "
            "spinodal RG, Fab-Four self-tuning, Kaloper-Westphal 4-form discharge, SOL, "
            "rolling/bounce relaxation, and generic post-reheating local causal screening) "
            "failed quantitative causal-timing, perturbative-validity, Weinberg no-go, "
            "or fifth-force/empty-universe gates."
        )

    assert verdict in VALID_VERDICTS
    return {
        "schema_version": "w40d3-verdict-v1",
        "track": "W40-D3",
        "verdict": verdict,
        "rationale": rationale,
        "breach_count": len(breach_ids),
        "breach_ids": breach_ids,
        "open_gap_count": len(open_gap_ids),
        "open_gap_ids": open_gap_ids,
        "closed_count": len(closed_ids),
        "closed_ids": closed_ids,
        "mechanism_count": len(EXPECTED_MECHANISM_IDS),
        "gate_histogram": gate_histogram,
        "pillar_flags": pillar_flags,
        "governance": dict(evidence["governance"]),
    }
