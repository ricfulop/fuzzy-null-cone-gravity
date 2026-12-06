"""Grade-driven audit verdict reducer for Wave 25 X-A1b34 (@photon A1b-3/A1b-4 audit).

Every overall verdict is derived strictly from measured per-probe grades (Erratum 51)
and all 4 overall verdict classes are provably reachable (Erratum 33).
"""
from __future__ import annotations

VALID_GRADES = ("VERIFIED_PASS", "PASS_WITH_CORRECTIONS", "FAIL", "OPEN")
REQUIRED_PROBES = ("P1", "P2", "P3", "P4", "P5")
OVERALL_VERDICTS = (
    "AUDIT_VERIFIED_PASS",
    "AUDIT_VERIFIED_WITH_CORRECTIONS",
    "AUDIT_FAIL",
    "AUDIT_INCOMPLETE",
)


def reduce_verdict(grades: dict[str, str]) -> dict[str, object]:
    if not isinstance(grades, dict):
        raise ValueError("grades must be a dictionary")
    missing = [k for k in REQUIRED_PROBES if k not in grades]
    extra = [k for k in grades if k not in REQUIRED_PROBES]
    if missing or extra:
        raise ValueError(f"probe key mismatch: missing={missing}, extra={extra}")
    for k in REQUIRED_PROBES:
        if grades[k] not in VALID_GRADES:
            raise ValueError(f"invalid grade for {k}: {grades[k]!r}")

    vals = [grades[k] for k in REQUIRED_PROBES]
    if any(v == "FAIL" for v in vals):
        overall = "AUDIT_FAIL"
    elif any(v == "OPEN" for v in vals):
        overall = "AUDIT_INCOMPLETE"
    elif any(v == "PASS_WITH_CORRECTIONS" for v in vals):
        overall = "AUDIT_VERIFIED_WITH_CORRECTIONS"
    else:
        overall = "AUDIT_VERIFIED_PASS"

    return {
        "overall_verdict": overall,
        "probe_grades": {k: grades[k] for k in REQUIRED_PROBES},
        "verified_pass_count": sum(v == "VERIFIED_PASS" for v in vals),
        "corrections_count": sum(v == "PASS_WITH_CORRECTIONS" for v in vals),
        "open_count": sum(v == "OPEN" for v in vals),
        "fail_count": sum(v == "FAIL" for v in vals),
        "link1_full_pass_granted": False,
    }


def grade_p1_provenance(
    all_sha256_match: bool,
    target_tests_pass: bool,
    hygiene_clean: bool,
    minor_issues: int = 0,
) -> str:
    if not (all_sha256_match and target_tests_pass):
        return "FAIL"
    if not hygiene_clean or minor_issues > 0:
        return "PASS_WITH_CORRECTIONS"
    return "VERIFIED_PASS"


def grade_p2_heat_kernel(
    dirac_coeffs_exact: bool,
    scalar_coeffs_exact: bool,
    conformal_xi_vanishes: bool,
    x1_identity_proved: bool,
    weyl_projection_exact: bool,
    minor_corrections: int = 0,
) -> str:
    if not (dirac_coeffs_exact and scalar_coeffs_exact and conformal_xi_vanishes and weyl_projection_exact):
        return "FAIL"
    if not x1_identity_proved:
        return "OPEN"
    if minor_corrections > 0:
        return "PASS_WITH_CORRECTIONS"
    return "VERIFIED_PASS"


def grade_p3_beta_map(
    weyl_symmetries_exact: bool,
    ward_identities_exact: bool,
    all_four_hmrv_terms_exact: bool,
    signed_phase_check_ok: bool,
    w_to_r_mutation_detected: bool,
    minor_corrections: int = 0,
) -> str:
    if not (weyl_symmetries_exact and ward_identities_exact and all_four_hmrv_terms_exact and w_to_r_mutation_detected):
        return "FAIL"
    if not signed_phase_check_ok or minor_corrections > 0:
        return "PASS_WITH_CORRECTIONS"
    return "VERIFIED_PASS"


def grade_p4_handoff(
    all_species_entries_exact: bool,
    factor2_impossibility_proved: bool,
    cross_source_consistent: bool,
    minor_corrections: int = 0,
) -> str:
    if not (all_species_entries_exact and factor2_impossibility_proved):
        return "FAIL"
    if not cross_source_consistent or minor_corrections > 0:
        return "PASS_WITH_CORRECTIONS"
    return "VERIFIED_PASS"


def grade_p5_lean(
    compiles_clean: bool,
    zero_sorry: bool,
    axioms_allowed: bool,
    theorem_count: int,
    mutations_killed: int,
    min_theorems: int = 15,
    min_mutations: int = 4,
) -> str:
    if not (compiles_clean and zero_sorry and axioms_allowed):
        return "FAIL"
    if theorem_count < min_theorems or mutations_killed < min_mutations:
        return "OPEN"
    return "VERIFIED_PASS"
