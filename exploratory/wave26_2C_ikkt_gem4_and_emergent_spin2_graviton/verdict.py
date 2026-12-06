"""Fail-closed grading for the frozen Track 2C evidence contract."""
import json
import math
from pathlib import Path

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def finite(value):
    return type(value) in (int, float) and math.isfinite(value)


def true_flags(evidence, keys):
    return all(evidence.get(key) is True for key in keys)


def grade(evidence):
    gem = true_flags(evidence, (
        "order3_replayed", "order4_coefficients_validated", "all_six_dimensions_audited",
    ))
    ward = evidence.get("ward_relative_residual")
    gap = evidence.get("minimum_higher_spin_m_over_H")
    residues = evidence.get("tt_pole_residues")
    gravity = (
        true_flags(evidence, (
            "on_shell_stable_background", "full_reduced_operator_verified",
            "positive_newton_coefficient", "sourced_scalar_vector_ghost_absent",
        ))
        and type(residues) is list and len(residues) == 2
        and all(finite(value) and value > 0 for value in residues)
        and finite(ward) and 0 <= ward <= DESIGN["gravity"]["ward_relative_residual_max"]
        and (
            evidence.get("exact_higher_spin_decoupling") is True
            or (finite(gap) and gap >= DESIGN["gravity"]["higher_spin_gap_min_m_over_H"])
        )
    )
    full = gem and gravity and evidence.get("same_background_dynamically_selected") is True
    if full:
        verdict = "LINK2-FULL-PASS"
    elif gem and gravity:
        verdict = "GEM-AND-GRAVITY"
    elif gem:
        verdict = "GEM-ONLY"
    elif gravity:
        verdict = "GRAVITY-ONLY"
    else:
        verdict = "HOLD"
    return {"verdict": verdict, "link2_full_pass_granted": full}
