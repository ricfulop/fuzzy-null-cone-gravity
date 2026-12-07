"""Frozen Task-0 verdict reducer for Wave 36 Track W36-C.

Pre-registered 3-way verdict classifier enforcing governance invariants,
audited Wave 25 Link-1 floor integrity, and deterministic classification
between constructive breakthrough, scoped boundary/AdS4 obstruction, and
open construction gaps.
"""

from __future__ import annotations

from typing import Any, Mapping

VALID_VERDICTS = (
    "CONSTRUCTIVE_IR_FINITE_4D_BOUND_OR_N6_BREAKTHROUGH",
    "HOLD_EXACT_OPEN_GAP",
    "SCOPED_OBSTRUCTION_BOUNDARY_OR_ADS4_LIMIT",
)

QUARANTINED_COMMITS = (
    "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9",
    "a0a5f688fbb2e7f5059e872d5cf42876024236f8",
    "417c8bef2b3726c30a28f50eb7ae417347029945",
)

REQUIRED_GOVERNANCE_EXACT = {
    "fabricated_proxy_spectrum_used": False,
    "link1_global_verdict": "LINK1-CONDITIONAL",
    "link1_full_pass": False,
    "link3_full_pass": False,
    "link4_day0_pass": False,
    "gate5_credit": "OPEN",
    "remote_cloud_spend_usd": 0,
    "tracked_cloud_runs": 0,
}

REQUIRED_BOOL_FLAGS = (
    "p1_dirichlet_scalar_functional_reproduced",
    "p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d",
    "p2_spinning_crossing_gram_psd_closed",
    "p2_spinning_boundary_or_crossing_obstructed",
    "p3_ads4_cft3_dispersive_bounds_verified",
    "p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed",
    "p3_ads4_limit_obstructed_for_flat_ds_chiral_sm",
    "p4_wave25_link1_floor_verified",
    "open_construction_gaps_remain",
)


def _require_bool(mapping: Mapping[str, Any], key: str) -> bool:
    if key not in mapping:
        raise ValueError(f"Missing required boolean evidence key: {key}")
    val = mapping[key]
    if not isinstance(val, bool):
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


def classify_verdict(evidence: Mapping[str, Any]) -> dict[str, Any]:
    """Deterministically evaluate the frozen 3-way verdict from structured evidence."""
    if not isinstance(evidence, Mapping):
        raise TypeError("evidence must be a mapping")

    governance = evidence.get("governance")
    if not isinstance(governance, Mapping):
        raise ValueError("Missing or malformed 'governance' block")
    validate_governance(governance)

    flags = {key: _require_bool(evidence, key) for key in REQUIRED_BOOL_FLAGS}

    if not flags["p4_wave25_link1_floor_verified"]:
        raise ValueError("Cannot emit verdict without live-verified Wave 25 Link-1 floor")

    dirichlet_route_breakthrough = (
        flags["p1_dirichlet_scalar_functional_reproduced"]
        and flags["p2_spinning_crossing_gram_psd_closed"]
        and not flags["p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d"]
        and not flags["p2_spinning_boundary_or_crossing_obstructed"]
    )
    ads4_route_breakthrough = (
        flags["p3_ads4_cft3_dispersive_bounds_verified"]
        and flags["p3_ads4_unconditional_n6_and_flat_ds_chiral_sm_closed"]
        and not flags["p3_ads4_limit_obstructed_for_flat_ds_chiral_sm"]
    )

    dirichlet_route_obstructed = (
        flags["p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d"]
        or flags["p2_spinning_boundary_or_crossing_obstructed"]
    )
    ads4_route_obstructed = flags["p3_ads4_limit_obstructed_for_flat_ds_chiral_sm"]

    obstruction_reasons: list[str] = []
    if flags["p1_boundary_assumptions_obstructed_for_asymptotic_flat_4d"]:
        obstruction_reasons.append(
            "P1_dirichlet_slab_nec_negative_tension_radion_and_Y0_log_recovery"
        )
    if flags["p2_spinning_boundary_or_crossing_obstructed"]:
        obstruction_reasons.append(
            "P2_spinning_helicity_flip_normal_pol_removal_and_wigner_crossing_obstruction"
        )
    if flags["p3_ads4_limit_obstructed_for_flat_ds_chiral_sm"]:
        obstruction_reasons.append(
            "P3_ads4_ir_log_return_ds_shapiro_flip_decompactification_and_planckian_n6_loophole"
        )

    if dirichlet_route_breakthrough or ads4_route_breakthrough:
        verdict = "CONSTRUCTIVE_IR_FINITE_4D_BOUND_OR_N6_BREAKTHROUGH"
    elif dirichlet_route_obstructed and ads4_route_obstructed:
        verdict = "SCOPED_OBSTRUCTION_BOUNDARY_OR_ADS4_LIMIT"
    else:
        verdict = "HOLD_EXACT_OPEN_GAP"

    l1_open_03_status = (
        "CLOSED_BY_DIRICHLET_SLAB_SPINNING_BOUND"
        if dirichlet_route_breakthrough
        else (
            "SCOPED_OBSTRUCTION_BOUNDARY_ASSUMPTIONS_L1_OPEN_03_REMAINS_OPEN"
            if dirichlet_route_obstructed
            else "OPEN_SPINNING_CROSSING_CONSTRUCTION_GAP"
        )
    )
    n6_higher_spin_status = (
        "UNCONDITIONALLY_CLOSED_IN_4D"
        if ads4_route_breakthrough
        else (
            "CONDITIONAL_SUB_PLANCKIAN_ADS4_ONLY_FLAT_DS_AND_PLANCKIAN_N6_OBSTRUCTED"
            if (flags["p3_ads4_cft3_dispersive_bounds_verified"] and ads4_route_obstructed)
            else "OPEN_N6_HIGHER_SPIN_GAP"
        )
    )

    assert verdict in VALID_VERDICTS
    return {
        "track": "W36-C",
        "verdict": verdict,
        "l1_open_03_status": l1_open_03_status,
        "n6_higher_spin_status": n6_higher_spin_status,
        "dirichlet_route_breakthrough": dirichlet_route_breakthrough,
        "ads4_route_breakthrough": ads4_route_breakthrough,
        "dirichlet_route_obstructed": dirichlet_route_obstructed,
        "ads4_route_obstructed": ads4_route_obstructed,
        "obstruction_reasons": obstruction_reasons,
        "flags": flags,
        "governance": dict(governance),
    }
