"""Frozen Task-0 verdict reducer for Wave 42 Invention Track INV-4 (W42-INV4).

Pre-registered deterministic 3-way verdict classifier for global, future-boundary,
and Lorentzian-measure post-reheating vacuum-energy architectures transcending
Escape Door D3:
  - WALL_BROKEN_CONSTRUCTIVE
  - CONDITIONAL_NONLOCAL_ESCAPE
  - GLOBAL_CC_NOGO_PROVED

Enforces all six W40-D3 guillotines (D3_G1..D3_G6), the explicit non-circularity
classifier (NON_CIRCULAR_DYNAMICAL vs TAUTOLOGICAL_REENCODING), pinned E-BAO and
Link-4 observational compatibility, governance invariants, and Pure-Init Lean 4.36.0
no-go theorem verification when all candidate architectures close.
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

VALID_VERDICTS = (
    "WALL_BROKEN_CONSTRUCTIVE",
    "CONDITIONAL_NONLOCAL_ESCAPE",
    "GLOBAL_CC_NOGO_PROVED",
)

VALID_NON_CIRCULARITY = (
    "NON_CIRCULAR_DYNAMICAL",
    "TAUTOLOGICAL_REENCODING",
)

VALID_GATE_STATUSES = ("PASS", "OPEN", "FAIL")

QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)

EXPECTED_ARCHITECTURE_IDS = (
    "4A1_future_boundary_iplus_entropy_constraint",
    "4A2_bulk_spacetime_averaged_omnia_sequestra",
    "4A3_frg_monotonic_horizon_entropy_lock",
    "4A4_future_event_horizon_holographic_de",
    "4B1_lorentzian_picard_lefschetz_entropy_measure",
    "4B2_uqsl2_discrete_level_entropy_measure",
    "4B3_two_stage_lorentzian_reheat_causal_diamond_measure",
)

EXPECTED_GATE_IDS = (
    "D3_G1",
    "D3_G2",
    "D3_G3",
    "D3_G4",
    "D3_G5",
    "D3_G6",
)

CORE_ESCAPE_GATES = ("D3_G1", "D3_G2", "D3_G4", "D3_G5")

REQUIRED_GOVERNANCE_EXACT = {
    "fabricated_proxy_spectrum_used": False,
    "w26_1_ab0ae252_dependency_used": False,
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
    "p1_4a_future_boundary_flrw_pert_verified",
    "p2_4b_lorentzian_uqsl2_measure_verified",
    "p3_4c_bao_link4_scoring_verified",
    "p4_crosscheck_verified",
    "p4_lean_nogo_verified",
)

ELASTICITY_REENCODING_TOL = 1e-6
ABLATION_DECADES_MIN = 20.0
LAMBDA_FREE_LOCK_MAX_DEX_ERROR = 3.0


def _require_strict_bool(mapping: Mapping[str, Any], key: str) -> bool:
    if key not in mapping:
        raise ValueError(f"Missing required boolean key: {key}")
    val = mapping[key]
    if type(val) is not bool:
        raise TypeError(f"Key {key!r} must be strict bool, got {type(val).__name__}")
    return val


def _require_finite_float(mapping: Mapping[str, Any], key: str) -> float:
    if key not in mapping:
        raise ValueError(f"Missing required numeric key: {key}")
    val = mapping[key]
    if type(val) is bool or not isinstance(val, (int, float)):
        raise TypeError(f"Key {key!r} must be numeric (non-bool), got {type(val).__name__}")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"Key {key!r} must be finite, got {val!r}")
    return fval


def classify_non_circularity(audit: Mapping[str, Any]) -> str:
    """Deterministically separate NON_CIRCULAR_DYNAMICAL from TAUTOLOGICAL_REENCODING.

    An architecture is TAUTOLOGICAL_REENCODING whenever:
      1. It introduces a global/boundary/cutoff parameter whose elasticity with respect
         to Lambda_obs is -1 (or exact reciprocal power-law re-encoding) AND removing
         Lambda-equivalent inputs leaves >= 20 decades of equally valid trial solutions
         without any Lambda-free self-consistency lock predicting rho_Lambda_obs within
         3 dex; OR
      2. It explicitly encodes a boundary-flux / cutoff ratio tuned directly to
         rho_Lambda_obs / M^4 with elasticity |e - 1| <= 1e-6 or |e + 1| <= 1e-6 and
         fails ablation.
    """
    if not isinstance(audit, Mapping):
        raise TypeError("non_circularity_audit must be a mapping")

    requires_tuned_input = _require_strict_bool(audit, "requires_lambda_equivalent_input")
    ablation_all_solvable = _require_strict_bool(audit, "ablation_all_trials_solvable")
    ablation_decades = _require_finite_float(audit, "ablation_decades_swept")
    lambda_free_reproduces = _require_strict_bool(audit, "lambda_free_lock_reproduces_obs")

    if not requires_tuned_input:
        return "NON_CIRCULAR_DYNAMICAL"

    elasticity = _require_finite_float(audit, "elasticity_dln_param_dln_lambda")
    is_unit_elasticity = (
        abs(elasticity + 1.0) <= ELASTICITY_REENCODING_TOL
        or abs(elasticity - 1.0) <= ELASTICITY_REENCODING_TOL
    )
    if (
        is_unit_elasticity
        and ablation_all_solvable
        and ablation_decades >= ABLATION_DECADES_MIN
        and not lambda_free_reproduces
    ):
        return "TAUTOLOGICAL_REENCODING"

    return "NON_CIRCULAR_DYNAMICAL"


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


def _audit_architectures(
    architectures: Any,
) -> tuple[
    list[str],
    list[str],
    list[str],
    dict[str, dict[str, int]],
    dict[str, int],
    dict[str, dict[str, Any]],
]:
    """Validate all 7 global architectures across D3_G1..D3_G6 + non-circularity + E-BAO/Link-4."""
    if not isinstance(architectures, Sequence) or isinstance(architectures, (str, bytes)):
        raise TypeError("architectures must be a sequence of architecture audit records")

    if len(architectures) != len(EXPECTED_ARCHITECTURE_IDS):
        raise ValueError(
            f"Expected exactly {len(EXPECTED_ARCHITECTURE_IDS)} architectures, "
            f"got {len(architectures)}"
        )

    constructive_ids: list[str] = []
    conditional_ids: list[str] = []
    closed_ids: list[str] = []
    gate_histogram: dict[str, dict[str, int]] = {
        gid: {st: 0 for st in VALID_GATE_STATUSES} for gid in EXPECTED_GATE_IDS
    }
    non_circularity_histogram: dict[str, int] = {
        label: 0 for label in VALID_NON_CIRCULARITY
    }
    per_architecture_summary: dict[str, dict[str, Any]] = {}
    seen_ids: list[str] = []

    for idx, rec in enumerate(architectures):
        if not isinstance(rec, Mapping):
            raise TypeError(f"Architecture record {idx} must be a mapping")
        aid = rec.get("id")
        if not isinstance(aid, str) or aid not in EXPECTED_ARCHITECTURE_IDS:
            raise ValueError(f"Architecture record {idx} has invalid id {aid!r}")
        seen_ids.append(aid)

        gates = rec.get("gates")
        if not isinstance(gates, Mapping) or set(gates.keys()) != set(EXPECTED_GATE_IDS):
            raise ValueError(
                f"Architecture {aid} must provide exact gates {EXPECTED_GATE_IDS}"
            )
        statuses: dict[str, str] = {}
        for gid in EXPECTED_GATE_IDS:
            st = gates[gid]
            if not isinstance(st, str) or st not in VALID_GATE_STATUSES:
                raise ValueError(f"Architecture {aid} gate {gid} has invalid status {st!r}")
            statuses[gid] = st
            gate_histogram[gid][st] += 1

        nc_audit = rec.get("non_circularity_audit")
        derived_nc = classify_non_circularity(nc_audit)
        declared_nc = rec.get("non_circularity")
        if declared_nc not in VALID_NON_CIRCULARITY:
            raise ValueError(
                f"Architecture {aid} has invalid non_circularity {declared_nc!r}"
            )
        if declared_nc != derived_nc:
            raise ValueError(
                f"Architecture {aid} declared non_circularity={declared_nc!r} "
                f"contradicts quantitative audit classification {derived_nc!r}"
            )
        non_circularity_histogram[derived_nc] += 1

        bao_link4_pass = _require_strict_bool(rec, "bao_link4_compatible")

        all_six_pass = all(statuses[g] == "PASS" for g in EXPECTED_GATE_IDS)
        has_hard_fail = any(statuses[g] == "FAIL" for g in EXPECTED_GATE_IDS)
        core_four_pass = all(statuses[g] == "PASS" for g in CORE_ESCAPE_GATES)
        is_non_circular = derived_nc == "NON_CIRCULAR_DYNAMICAL"

        if all_six_pass and is_non_circular and bao_link4_pass:
            outcome = "CONSTRUCTIVE_BREACH"
            constructive_ids.append(aid)
        elif (
            core_four_pass
            and not has_hard_fail
            and is_non_circular
            and bao_link4_pass
        ):
            outcome = "CONDITIONAL_ESCAPE"
            conditional_ids.append(aid)
        else:
            outcome = "CLOSED_OBSTRUCTED"
            closed_ids.append(aid)

        per_architecture_summary[aid] = {
            "gates": statuses,
            "non_circularity": derived_nc,
            "bao_link4_compatible": bao_link4_pass,
            "outcome": outcome,
            "pass_count": sum(1 for st in statuses.values() if st == "PASS"),
            "open_count": sum(1 for st in statuses.values() if st == "OPEN"),
            "fail_count": sum(1 for st in statuses.values() if st == "FAIL"),
        }

    if set(seen_ids) != set(EXPECTED_ARCHITECTURE_IDS):
        raise ValueError("Duplicate or missing architecture IDs in audit records")

    return (
        constructive_ids,
        conditional_ids,
        closed_ids,
        gate_histogram,
        non_circularity_histogram,
        per_architecture_summary,
    )


def classify_verdict(evidence: Mapping[str, Any]) -> dict[str, Any]:
    """Deterministically compute the frozen 3-way verdict for Wave 42 Track INV-4."""
    if not isinstance(evidence, Mapping):
        raise TypeError("evidence must be a mapping")

    validate_governance(evidence.get("governance"))

    pillar_flags: dict[str, bool] = {}
    for flag in REQUIRED_PILLAR_FLAGS:
        val = _require_strict_bool(evidence, flag)
        if not val:
            raise ValueError(f"Required pillar verification flag {flag!r} is False")
        pillar_flags[flag] = val

    (
        constructive_ids,
        conditional_ids,
        closed_ids,
        gate_histogram,
        non_circularity_histogram,
        per_architecture_summary,
    ) = _audit_architectures(evidence.get("architectures"))

    if len(constructive_ids) >= 1:
        verdict = "WALL_BROKEN_CONSTRUCTIVE"
        rationale = (
            f"{len(constructive_ids)}/{len(EXPECTED_ARCHITECTURE_IDS)} invented global "
            f"architectures cleared all 6 D3_G1..D3_G6 guillotines, passed NON_CIRCULAR_DYNAMICAL "
            f"ablation, and satisfied E-BAO/Link-4 constraints: {', '.join(constructive_ids)}."
        )
    elif len(conditional_ids) >= 1:
        verdict = "CONDITIONAL_NONLOCAL_ESCAPE"
        rationale = (
            f"0/{len(EXPECTED_ARCHITECTURE_IDS)} architectures achieved an unconditional breach, "
            f"while {len(conditional_ids)}/{len(EXPECTED_ARCHITECTURE_IDS)} non-circular global "
            f"architectures cleared D3_G1, D3_G2, D3_G4, D3_G5 and E-BAO/Link-4 with no hard "
            f"FAILs (conditional nonlocal escape): {', '.join(conditional_ids)}."
        )
    else:
        verdict = "GLOBAL_CC_NOGO_PROVED"
        rationale = (
            f"All {len(closed_ids)}/{len(EXPECTED_ARCHITECTURE_IDS)} invented global, "
            "future-boundary, and Lorentzian/U_q(sl_2) quantum-cosmology architectures "
            "either violated causality/unitarity/stability/runaway bounds or collapsed into "
            "TAUTOLOGICAL_REENCODING of bare Lambda_0, establishing the formal Global "
            "Post-Reheating CC Conservation and Non-Circularity No-Go Theorem in Pure-Init "
            "Lean 4.36.0."
        )

    assert verdict in VALID_VERDICTS
    return {
        "schema_version": "w42inv4-verdict-v1",
        "track": "W42-INV4",
        "verdict": verdict,
        "rationale": rationale,
        "constructive_count": len(constructive_ids),
        "constructive_ids": constructive_ids,
        "conditional_count": len(conditional_ids),
        "conditional_ids": conditional_ids,
        "closed_count": len(closed_ids),
        "closed_ids": closed_ids,
        "architecture_count": len(EXPECTED_ARCHITECTURE_IDS),
        "gate_histogram": gate_histogram,
        "non_circularity_histogram": non_circularity_histogram,
        "per_architecture_summary": per_architecture_summary,
        "pillar_flags": pillar_flags,
        "governance": dict(evidence["governance"]),
    }
