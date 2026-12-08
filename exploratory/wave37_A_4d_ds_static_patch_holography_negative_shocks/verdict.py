"""Frozen Task-0 verdict reducer for Wave 37 Track W37-A.

Pre-registered 3-way verdict classifier enforcing governance invariants,
quarantine ancestry checks, audited Wave 25 Link-1 floor integrity, and
deterministic classification among:
  - CONSTRUCTIVE_4D_DS_HOLOGRAPHY_CANDIDATE
  - HOLD_EXACT_OPEN_GAP
  - SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH
"""

from __future__ import annotations

from typing import Any, Mapping

VALID_VERDICTS = (
    "CONSTRUCTIVE_4D_DS_HOLOGRAPHY_CANDIDATE",
    "HOLD_EXACT_OPEN_GAP",
    "SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH",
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
    "p1_ds4_negative_shock_and_otoc_reproduced",
    "p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity",
    "p1_trace_positivity_and_non_traciality_obstructed_in_ds4",
    "p2_linearized_gravitons_and_sphere_phase_verified",
    "p2_interacting_graviton_ir_and_boost_algebra_closed",
    "p2_secular_newton_or_subhorizon_boost_obstructed",
    "p3_chiral_sm_and_flrw_expansion_embedded_consistently",
    "p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed",
    "p4_wave25_link1_floor_verified",
    "open_construction_gaps_remain",
)


def _require_bool(mapping: Mapping[str, Any], key: str) -> bool:
    if key not in mapping:
        raise ValueError(f"Missing required boolean evidence key: {key}")
    val = mapping[key]
    if not isinstance(val, bool):
        raise TypeError(
            f"Evidence key {key!r} must be strict bool, got {type(val).__name__}"
        )
    return val


def validate_governance(governance: Mapping[str, Any]) -> None:
    """Fail closed if any mandatory governance or quarantine invariant is violated."""
    for key, expected in REQUIRED_GOVERNANCE_EXACT.items():
        if key not in governance:
            raise ValueError(f"Missing mandatory governance key: {key}")
        actual = governance[key]
        if type(actual) is not type(expected) or actual != expected:
            raise ValueError(
                f"Governance invariant violated for {key}: "
                f"expected {expected!r}, got {actual!r}"
            )

    quarantine = governance.get("quarantine_exit_codes")
    if not isinstance(quarantine, Mapping) or set(quarantine.keys()) != set(
        QUARANTINED_COMMITS
    ):
        raise ValueError(
            "quarantine_exit_codes must be a mapping containing the exact 3 quarantined commits"
        )
    for commit in QUARANTINED_COMMITS:
        rc = quarantine[commit]
        if type(rc) is not int or rc != 1:
            raise ValueError(
                f"Quarantined commit {commit} must have exit code 1, got {rc!r}"
            )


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
        raise ValueError(
            "Cannot emit verdict without live-verified Wave 25 Link-1 floor"
        )

    p1_constructive = (
        flags["p1_ds4_negative_shock_and_otoc_reproduced"]
        and flags["p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity"]
        and not flags["p1_trace_positivity_and_non_traciality_obstructed_in_ds4"]
    )
    p2_constructive = (
        flags["p2_linearized_gravitons_and_sphere_phase_verified"]
        and flags["p2_interacting_graviton_ir_and_boost_algebra_closed"]
        and not flags["p2_secular_newton_or_subhorizon_boost_obstructed"]
    )
    p3_constructive = (
        flags["p3_chiral_sm_and_flrw_expansion_embedded_consistently"]
        and not flags["p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed"]
    )

    all_constructive = p1_constructive and p2_constructive and p3_constructive

    p1_obstructed = (
        flags["p1_trace_positivity_and_non_traciality_obstructed_in_ds4"]
        and not flags["p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity"]
    )
    p2_obstructed = (
        flags["p2_secular_newton_or_subhorizon_boost_obstructed"]
        and not flags["p2_interacting_graviton_ir_and_boost_algebra_closed"]
    )
    p3_obstructed = (
        flags["p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed"]
        and not flags["p3_chiral_sm_and_flrw_expansion_embedded_consistently"]
    )

    obstruction_reasons: list[str] = []
    if p1_obstructed:
        obstruction_reasons.append(
            "P1_ds4_negative_shock_l0_mode_trace_positivity_cyclicity_and_crossed_product_non_traciality"
        )
    if p2_obstructed:
        obstruction_reasons.append(
            "P2_ds4_1loop_graviton_secular_newton_breakdown_and_finite_dim_subhorizon_boost_tradeoff"
        )
    if p3_obstructed:
        obstruction_reasons.append(
            "P3_flrw_110dex_horizon_entropy_growth_ew_qcd_vacuum_shift_and_type_ii1_to_ii_infty_null_state_obstruction"
        )

    if all_constructive:
        verdict = "CONSTRUCTIVE_4D_DS_HOLOGRAPHY_CANDIDATE"
    elif p1_obstructed and (p2_obstructed or p3_obstructed):
        verdict = "SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH"
    else:
        verdict = "HOLD_EXACT_OPEN_GAP"

    static_patch_status = (
        "CONSTRUCTIVE_4D_CANDIDATE_CLEARED"
        if all_constructive
        else (
            "SCOPED_OBSTRUCTION_NEGATIVE_SHOCKS_AND_4D_COSMO_MATTER_BARRIERS"
            if verdict == "SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH"
            else "OPEN_CONSTRUCTION_GAPS_REMAIN"
        )
    )

    assert verdict in VALID_VERDICTS
    return {
        "track": "W37-A",
        "verdict": verdict,
        "static_patch_status": static_patch_status,
        "p1_constructive": p1_constructive,
        "p2_constructive": p2_constructive,
        "p3_constructive": p3_constructive,
        "p1_obstructed": p1_obstructed,
        "p2_obstructed": p2_obstructed,
        "p3_obstructed": p3_obstructed,
        "obstruction_reasons": obstruction_reasons,
        "flags": flags,
        "governance": dict(governance),
    }
