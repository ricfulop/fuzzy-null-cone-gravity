"""Frozen Task-0 verdict reducer for Wave 37 Track W37-B.

Pre-registered 3-way verdict classifier enforcing governance invariants,
audited Wave 25 Link-1 floor integrity, and deterministic classification
between a constructive form-factor quantum gravity candidate, a scoped
obstruction for nonlocal / form-factor QG + 48-Weyl SM, and an exact open gap.
"""

from __future__ import annotations

from typing import Any, Mapping

VALID_VERDICTS = (
    "CONSTRUCTIVE_FORM_FACTOR_QG_CANDIDATE",
    "HOLD_EXACT_OPEN_GAP",
    "SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG",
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
    "p1_pure_gravity_reproduced",
    "p1_sm48_asqg_unitary_pole_free",
    "p1_sm48_asqg_obstructed",
    "p2_idg_sm48_causal_dispersive_viable",
    "p2_idg_obstructed",
    "p3_nonlocal_fy_and_cc_vise_closed",
    "p3_fy_or_cc_vise_obstructed",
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

    # Reject mutually contradictory viability + obstruction pairs.
    contradictions = (
        ("p1_sm48_asqg_unitary_pole_free", "p1_sm48_asqg_obstructed"),
        ("p2_idg_sm48_causal_dispersive_viable", "p2_idg_obstructed"),
        ("p3_nonlocal_fy_and_cc_vise_closed", "p3_fy_or_cc_vise_obstructed"),
    )
    for pos_key, neg_key in contradictions:
        if flags[pos_key] and flags[neg_key]:
            raise ValueError(f"Contradictory evidence flags: both {pos_key} and {neg_key} are True")

    asqg_host_viable = (
        flags["p1_pure_gravity_reproduced"]
        and flags["p1_sm48_asqg_unitary_pole_free"]
        and not flags["p1_sm48_asqg_obstructed"]
    )
    idg_host_viable = (
        flags["p2_idg_sm48_causal_dispersive_viable"] and not flags["p2_idg_obstructed"]
    )
    matter_cc_viable = (
        flags["p3_nonlocal_fy_and_cc_vise_closed"] and not flags["p3_fy_or_cc_vise_obstructed"]
    )

    obstruction_reasons: list[str] = []
    if flags["p1_sm48_asqg_obstructed"]:
        obstruction_reasons.append(
            "P1_lorentzian_form_factor_asqg_sm48_spectral_pole_or_gauge_obstruction"
        )
    if flags["p2_idg_obstructed"]:
        obstruction_reasons.append(
            "P2_nonlocal_idg_sm48_complex_poles_acausal_godel_and_dispersion_obstruction"
        )
    if flags["p3_fy_or_cc_vise_obstructed"]:
        obstruction_reasons.append(
            "P3_nonlocal_minimal_fy_ceiling_idg_decoupling_and_cc_vise_obstruction"
        )

    if (asqg_host_viable or idg_host_viable) and matter_cc_viable and not flags["open_construction_gaps_remain"]:
        verdict = "CONSTRUCTIVE_FORM_FACTOR_QG_CANDIDATE"
        rationale = (
            "At least one form-factor or nonlocal gravitational host remains unitary, causal, "
            "pole-free, and dispersion-compatible when coupled to the 48-Weyl SM, and closes "
            "both Yukawa/hypercharge UV safety and the cosmological constant vise with no open gaps."
        )
    elif (flags["p1_sm48_asqg_obstructed"] and flags["p2_idg_obstructed"]) or flags["p3_fy_or_cc_vise_obstructed"]:
        verdict = "SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG"
        rationale = (
            "Both Lorentzian form-factor ASQG and nonlocal IDG hosts coupled to the 48-Weyl SM "
            "face quantitative scoped obstructions in spectral positivity/poles, causality/dispersion "
            "compatibility, or Yukawa/hypercharge and cosmological-constant closure."
        )
    else:
        verdict = "HOLD_EXACT_OPEN_GAP"
        rationale = (
            "No fatal obstruction closes all tested form-factor/nonlocal gravitational routes "
            "simultaneously with matter/CC closure, but explicit construction gaps remain open."
        )

    assert verdict in VALID_VERDICTS
    return {
        "verdict": verdict,
        "rationale": rationale,
        "asqg_host_viable": asqg_host_viable,
        "idg_host_viable": idg_host_viable,
        "matter_cc_viable": matter_cc_viable,
        "obstruction_reasons": obstruction_reasons,
        "open_construction_gaps_remain": flags["open_construction_gaps_remain"],
        "flags": flags,
        "governance": dict(governance),
    }
