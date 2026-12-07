"""Frozen Task-0 verdict reducer for Wave 35 Track W35-C2.

Pre-registered 3-way verdict classifier enforcing governance invariants,
Link-1 audited floor integrity, and Option 2 vs Option 3 decision logic.
"""

from __future__ import annotations

from typing import Any, Mapping

VALID_VERDICTS = (
    "CONSTRUCTIVE_CURVED_CHIRAL_SM_GRAVITY_VIABLE",
    "SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY",
    "HOLD_EXACT_OPEN_GAP",
)

REQUIRED_GOVERNANCE_EXACT = {
    "fabricated_proxy_spectrum_used": False,
    "link1_full_pass": False,
    "link3_full_pass": False,
    "link4_day0_pass": False,
    "gate5_credit": "OPEN",
    "remote_cloud_spend_usd": 0,
    "tracked_cloud_runs": 0,
}

REQUIRED_BOOL_FLAGS = (
    "p1_continuum_48_weyl_curved_phase_consistent",
    "p1_finite_H_cutoff_obstructs_exact_continuum_phase",
    "p2_stelle_ghost_or_physical_sheet_pole_obstructed",
    "p2_induced_newton_cancellation_or_tachyon_obstructed",
    "p2_quartic_cc_shift_obstructed",
    "p3_waves32_34_option2_obstructed",
    "p3_option3_background_matter_regulator_consistent",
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
    if not isinstance(quarantine, Mapping) or len(quarantine) != 3:
        raise ValueError("quarantine_exit_codes must be a mapping with all 3 quarantined commits")
    for commit, rc in quarantine.items():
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

    obstruction_reasons: list[str] = []
    if flags["p1_finite_H_cutoff_obstructs_exact_continuum_phase"]:
        obstruction_reasons.append("P1_finite_H_cutoff_integer_eta_and_bulk_extension_dependence")
    if flags["p2_stelle_ghost_or_physical_sheet_pole_obstructed"]:
        obstruction_reasons.append("P2_irreducible_c_weyl_73_30_stelle_ghost_or_physical_sheet_pole")
    if flags["p2_induced_newton_cancellation_or_tachyon_obstructed"]:
        obstruction_reasons.append("P2_exact_48W_12V_G_ind_cancellation_dipole_or_tachyon")
    if flags["p2_quartic_cc_shift_obstructed"]:
        obstruction_reasons.append("P2_quartic_Lambda_SMG_4_vacuum_energy_overshoot")
    if flags["p3_waves32_34_option2_obstructed"]:
        obstruction_reasons.append("P3_waves32_34_non_wilsonian_option2_obstruction")

    standalone_dynamical_gravity_obstructed = (
        flags["p2_stelle_ghost_or_physical_sheet_pole_obstructed"]
        or flags["p2_induced_newton_cancellation_or_tachyon_obstructed"]
        or flags["p2_quartic_cc_shift_obstructed"]
        or flags["p3_waves32_34_option2_obstructed"]
        or flags["p1_finite_H_cutoff_obstructs_exact_continuum_phase"]
    )

    if standalone_dynamical_gravity_obstructed:
        verdict = "SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY"
        option_classification = (
            "OPTION_3_MATTER_REGULATOR_NEEDING_INDEPENDENT_UV_GRAVITY_HOST"
            if (
                flags["p1_continuum_48_weyl_curved_phase_consistent"]
                and flags["p3_option3_background_matter_regulator_consistent"]
            )
            else "OPTION_2_AND_OPTION_3_OBSTRUCTED"
        )
    elif (
        flags["p1_continuum_48_weyl_curved_phase_consistent"]
        and not flags["open_construction_gaps_remain"]
    ):
        verdict = "CONSTRUCTIVE_CURVED_CHIRAL_SM_GRAVITY_VIABLE"
        option_classification = "OPTION_2_STANDALONE_4D_TOE_VIABLE"
    else:
        verdict = "HOLD_EXACT_OPEN_GAP"
        option_classification = "OPTION_2_UNRESOLVED_OPEN_GAPS"

    assert verdict in VALID_VERDICTS
    return {
        "track": "W35-C2",
        "verdict": verdict,
        "option_classification": option_classification,
        "standalone_option2_viable": verdict == "CONSTRUCTIVE_CURVED_CHIRAL_SM_GRAVITY_VIABLE",
        "continuum_48_weyl_matter_regulator_consistent": (
            flags["p1_continuum_48_weyl_curved_phase_consistent"]
            and flags["p3_option3_background_matter_regulator_consistent"]
        ),
        "obstruction_reasons": obstruction_reasons,
        "flags": flags,
        "governance": dict(governance),
    }
