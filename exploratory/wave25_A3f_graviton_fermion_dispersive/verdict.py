"""Frozen grade-driven verdict reducer for Wave 25 Lane A3f
(Mixed Graviton-Fermion h psi -> h psi SM Dispersive Positivity Pilot, Erratum 60 Slot 4).

Immutable once committed at gate freeze. Enforces Erratum 51 (verdict strictly computed
from measured unit grades) and Erratum 60 (link1_full_pass_granted is ALWAYS False).
"""
from __future__ import annotations

UNIT_IDS = (
    "U0_tree_and_eft_selection_rules",
    "U1_sm_1loop_discontinuities",
    "U2_spinning_dispersive_bounds",
    "U3_lean4_formalization",
    "U4_packaging_figures_and_c5sm_handoff",
)

VALID_UNIT_GRADES = (
    "VERIFIED_PASS",
    "CERTIFIED_FINITE_WINDOW",
    "CONDITIONAL",
    "OPEN",
    "FAIL",
)

VERDICT_CLASSES = (
    "A3F_CERTIFIED_DISPERSIVE",
    "A3F_CERTIFIED_FINITE_WINDOW",
    "A3F_CONDITIONAL",
    "A3F_INCOMPLETE",
    "A3F_FAIL",
)


def grade_u0_tree_eft(
    *,
    exact_qi_matches: bool,
    mpmath_matches_within_tol: bool,
    ward_identities_pass: bool,
    mutations_killed: int,
    a3a_forward_crosscheck_ok: bool,
    selection_rules_proved: bool,
    min_mutations: int = 3,
) -> str:
    if not (
        exact_qi_matches
        and mpmath_matches_within_tol
        and ward_identities_pass
        and mutations_killed >= min_mutations
        and a3a_forward_crosscheck_ok
        and selection_rules_proved
    ):
        return "FAIL"
    return "VERIFIED_PASS"


def grade_u1_sm_discontinuities(
    *,
    yukawa_ward_ok: bool,
    yukawa_closed_form_ok: bool,
    yukawa_mutations_killed: int,
    qed_ward_ok: bool,
    qed_closed_form_ok: bool,
    qed_mutations_killed: int,
    ir_regulator_disclosed: bool,
    min_yukawa_mutations: int = 2,
    min_qed_mutations: int = 3,
) -> str:
    if not (
        yukawa_ward_ok
        and yukawa_closed_form_ok
        and yukawa_mutations_killed >= min_yukawa_mutations
        and qed_ward_ok
        and qed_closed_form_ok
        and qed_mutations_killed >= min_qed_mutations
        and ir_regulator_disclosed
    ):
        return "FAIL"
    return "VERIFIED_PASS"


def grade_u2_dispersive_bounds(
    *,
    exact_pole_cancellation_ok: bool,
    finite_spins_certified_count: int,
    all_finite_spins_positive: bool,
    bessel_large_j_matched: bool,
    sm_positive_control_inside_cone: bool,
    mir_dependence_disclosed: bool,
    uniform_all_spin_tail_certified: bool,
    min_finite_spins: int = 50,
) -> str:
    if not (
        exact_pole_cancellation_ok
        and finite_spins_certified_count >= min_finite_spins
        and all_finite_spins_positive
        and bessel_large_j_matched
        and sm_positive_control_inside_cone
        and mir_dependence_disclosed
    ):
        return "FAIL"
    if uniform_all_spin_tail_certified:
        return "VERIFIED_PASS"
    return "CERTIFIED_FINITE_WINDOW"


def grade_u3_lean(
    *,
    compiles_clean: bool,
    zero_warnings: bool,
    zero_sorry_and_forbidden: bool,
    theorem_count: int,
    axioms_subset_allowed: bool,
    zero_classical_choice: bool,
    mutations_killed: int,
    min_theorems: int = 18,
    min_mutations: int = 6,
) -> str:
    if not (
        compiles_clean
        and zero_warnings
        and zero_sorry_and_forbidden
        and theorem_count >= min_theorems
        and axioms_subset_allowed
        and zero_classical_choice
        and mutations_killed >= min_mutations
    ):
        return "FAIL"
    return "VERIFIED_PASS"


def grade_u4_packaging(
    *,
    figures_arial_only: bool,
    handoff_exact_match: bool,
    every_leaf_tamper_passed: bool,
    readonly_reproduce_passed: bool,
    mirror_diff_clean: bool,
    security_hygiene_clean: bool,
) -> str:
    if not (
        figures_arial_only
        and handoff_exact_match
        and every_leaf_tamper_passed
        and readonly_reproduce_passed
        and mirror_diff_clean
        and security_hygiene_clean
    ):
        return "FAIL"
    return "VERIFIED_PASS"


def reduce_verdict(unit_grades: dict[str, str]) -> dict[str, object]:
    """Deterministic fail-closed 5-class reducer over U0..U4."""
    if not isinstance(unit_grades, dict):
        raise TypeError("unit_grades must be a dict")
    missing = [u for u in UNIT_IDS if u not in unit_grades]
    extra = [k for k in unit_grades if k not in UNIT_IDS]
    if missing or extra:
        raise ValueError(f"Unit key mismatch: missing={missing}, extra={extra}")

    ordered = {u: unit_grades[u] for u in UNIT_IDS}
    for u, g in ordered.items():
        if g not in VALID_UNIT_GRADES:
            raise ValueError(f"Invalid grade for {u}: {g!r}")

    vals = list(ordered.values())
    if "FAIL" in vals:
        overall = "A3F_FAIL"
    elif "OPEN" in vals:
        overall = "A3F_INCOMPLETE"
    elif "CONDITIONAL" in vals:
        overall = "A3F_CONDITIONAL"
    elif "CERTIFIED_FINITE_WINDOW" in vals:
        overall = "A3F_CERTIFIED_FINITE_WINDOW"
    else:
        overall = "A3F_CERTIFIED_DISPERSIVE"

    return {
        "overall_verdict": overall,
        "unit_grades": ordered,
        "erratum60_slot": "graviton_fermion_boxes",
        "link1_full_pass_granted": False,
    }
