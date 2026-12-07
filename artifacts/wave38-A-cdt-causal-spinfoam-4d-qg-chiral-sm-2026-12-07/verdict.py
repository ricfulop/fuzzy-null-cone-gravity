"""Frozen Task-0 verdict reducer for Wave 38 Track W38-A.

Pre-registered 3-way verdict classifier enforcing governance invariants,
audited Wave 25 Link-1 floor integrity, cross-pillar logical consistency,
and deterministic classification between:
  - CONSTRUCTIVE_DISCRETE_QG_HOST_CANDIDATE
  - HOLD_EXACT_OPEN_GAP
  - SCOPED_OBSTRUCTION_DISCRETE_4D_QG
"""

from __future__ import annotations

from typing import Any, Mapping

VALID_VERDICTS = (
    "CONSTRUCTIVE_DISCRETE_QG_HOST_CANDIDATE",
    "HOLD_EXACT_OPEN_GAP",
    "SCOPED_OBSTRUCTION_DISCRETE_4D_QG",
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
    "single_threaded_cpu_only": True,
    "distinct_paper1_paper2_regulators_preserved": True,
}

REQUIRED_BOOL_FLAGS = (
    "p1_cdt_minisuperspace_and_flow_reproduced",
    "p1_cdt_48w_uv_host_viable",
    "p1_cdt_obstructed",
    "p2_spinfoam_toller_and_flatness_reproduced",
    "p2_spinfoam_48w_uv_host_viable",
    "p2_spinfoam_obstructed",
    "p3_w35c2_four_criteria_host_found",
    "p3_w35c2_both_discrete_models_obstructed",
    "p4_wave25_link1_floor_verified",
    "open_construction_gaps_remain",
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

    # Reject mutually contradictory viability + obstruction pairs.
    contradictions = (
        ("p1_cdt_48w_uv_host_viable", "p1_cdt_obstructed"),
        ("p2_spinfoam_48w_uv_host_viable", "p2_spinfoam_obstructed"),
        ("p3_w35c2_four_criteria_host_found", "p3_w35c2_both_discrete_models_obstructed"),
    )
    for pos_key, neg_key in contradictions:
        if flags[pos_key] and flags[neg_key]:
            raise ValueError(f"Contradictory evidence flags: both {pos_key} and {neg_key} are True")

    # Cross-pillar consistency: a joint 4-criterion host requires at least one viable model.
    if flags["p3_w35c2_four_criteria_host_found"] and not (
        flags["p1_cdt_48w_uv_host_viable"] or flags["p2_spinfoam_48w_uv_host_viable"]
    ):
        raise ValueError(
            "Contradictory evidence: p3_w35c2_four_criteria_host_found is True "
            "without either CDT or causal spinfoam being viable"
        )
    if flags["p3_w35c2_both_discrete_models_obstructed"] and (
        flags["p1_cdt_48w_uv_host_viable"] or flags["p2_spinfoam_48w_uv_host_viable"]
    ):
        raise ValueError(
            "Contradictory evidence: p3_w35c2_both_discrete_models_obstructed is True "
            "while a discrete model is marked viable"
        )

    cdt_viable = (
        flags["p1_cdt_minisuperspace_and_flow_reproduced"]
        and flags["p1_cdt_48w_uv_host_viable"]
        and not flags["p1_cdt_obstructed"]
    )
    spinfoam_viable = (
        flags["p2_spinfoam_toller_and_flatness_reproduced"]
        and flags["p2_spinfoam_48w_uv_host_viable"]
        and not flags["p2_spinfoam_obstructed"]
    )

    obstruction_reasons: list[str] = []
    if flags["p1_cdt_obstructed"]:
        obstruction_reasons.append(
            "P1_cdt_missing_spin2_graviton_unconfirmed_uv_limit_foliation_liv_doubling_and_cc_tuning"
        )
    if flags["p2_spinfoam_obstructed"]:
        obstruction_reasons.append(
            "P2_causal_spinfoam_flatness_gamma_tension_melon_refinement_doubling_and_cc_scale_gap"
        )
    if flags["p3_w35c2_both_discrete_models_obstructed"]:
        obstruction_reasons.append(
            "P3_both_discrete_4d_qg_candidates_fail_w35c2_four_criterion_48weyl_uv_host_gate"
        )

    if (
        (cdt_viable or spinfoam_viable)
        and flags["p3_w35c2_four_criteria_host_found"]
        and not flags["p3_w35c2_both_discrete_models_obstructed"]
        and not flags["open_construction_gaps_remain"]
    ):
        verdict = "CONSTRUCTIVE_DISCRETE_QG_HOST_CANDIDATE"
        rationale = (
            "At least one discrete background-independent 4D quantum gravity framework "
            "(4D CDT or Causal Lorentzian EPRL Spinfoams) reproduces its primary benchmarks "
            "and satisfies all four W35-C2 UV-host criteria for the 48-Weyl Standard Model "
            "with no remaining construction gaps."
        )
    elif (
        flags["p1_cdt_minisuperspace_and_flow_reproduced"]
        and flags["p2_spinfoam_toller_and_flatness_reproduced"]
        and (
            (flags["p1_cdt_obstructed"] and flags["p2_spinfoam_obstructed"])
            or flags["p3_w35c2_both_discrete_models_obstructed"]
        )
    ):
        verdict = "SCOPED_OBSTRUCTION_DISCRETE_4D_QG"
        rationale = (
            "Both 4D CDT and Causal Lorentzian EPRL Spinfoams reproduce their exact "
            "published semiclassical/combinatorial benchmarks, yet both fail the joint "
            "W35-C2 four-criterion 48-Weyl SM UV-host gate due to quantitative scoped "
            "obstructions across continuum spin-2 graviton propagation, Lorentz/boost "
            "and continuum-refinement control, chiral 48-Weyl fermion doubling without "
            "5D APS inflow, and cosmological constant fine-tuning across EW/QCD transitions."
        )
    else:
        verdict = "HOLD_EXACT_OPEN_GAP"
        rationale = (
            "Evidence does not certify either a complete constructive discrete 4D QG "
            "host for the 48-Weyl SM or a joint obstruction across both frameworks; "
            "explicit open mathematical or numerical gaps remain."
        )

    assert verdict in VALID_VERDICTS
    return {
        "schema_version": "w38a-verdict-v1",
        "track": "W38-A",
        "verdict": verdict,
        "rationale": rationale,
        "obstruction_reasons": obstruction_reasons,
        "flags": flags,
        "governance": dict(governance),
    }
