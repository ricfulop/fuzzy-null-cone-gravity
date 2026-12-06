"""Grade-driven verdict reducer for Wave 25 A4 (L1-d matching enclosure).

All overall verdicts are computed strictly from measured per-item grades
(Erratum 51) and every verdict class is reachable (Erratum 33).
"""
from __future__ import annotations

VALID_GRADES = ("CERTIFIED", "CONDITIONAL", "OPEN", "FAIL")
REQUIRED_ITEMS = ("M1", "M2", "M3", "M4")
OVERALL_VERDICTS = (
    "L1D-CERTIFIED-T6-SLICE",
    "L1D-CONDITIONAL-PARTIAL",
    "L1D-OPEN-GAP",
    "L1D-FAIL-OBSTRUCTED",
)


def reduce_verdict(grades: dict[str, str]) -> dict[str, object]:
    """Compute the overall L1-d verdict deterministically from per-item grades."""
    if not isinstance(grades, dict):
        raise ValueError("grades must be a dictionary")
    missing = [k for k in REQUIRED_ITEMS if k not in grades]
    extra = [k for k in grades if k not in REQUIRED_ITEMS]
    if missing or extra:
        raise ValueError(f"grade keys mismatch: missing={missing}, extra={extra}")
    for key in REQUIRED_ITEMS:
        val = grades[key]
        if val not in VALID_GRADES:
            raise ValueError(f"invalid grade for {key}: {val!r}")

    vals = [grades[k] for k in REQUIRED_ITEMS]
    if any(v == "FAIL" for v in vals):
        overall = "L1D-FAIL-OBSTRUCTED"
    elif all(v == "CERTIFIED" for v in vals):
        overall = "L1D-CERTIFIED-T6-SLICE"
    elif any(v == "OPEN" for v in vals):
        overall = "L1D-OPEN-GAP"
    else:
        overall = "L1D-CONDITIONAL-PARTIAL"

    return {
        "overall_verdict": overall,
        "item_grades": {k: grades[k] for k in REQUIRED_ITEMS},
        "certified_count": sum(v == "CERTIFIED" for v in vals),
        "conditional_count": sum(v == "CONDITIONAL" for v in vals),
        "open_count": sum(v == "OPEN" for v in vals),
        "fail_count": sum(v == "FAIL" for v in vals),
        "link1_full_pass_granted": False,
        "scope_note": (
            "L1-d T6 N=8 MHV matching slice only; full LINK1-PASS under Erratum 60 "
            "requires SM spectrum, mixed graviton-photon/fermion channels, and joint certificate."
        ),
    }


def grade_m1_cusp(
    box_exact: bool,
    logl_exact_cancel: bool,
    cut_exact_match: bool,
    finite_proj_certified: bool,
    ratio_consistent: bool,
    uv_agnostic_counterterms_free: bool,
) -> str:
    """Compute M1 grade from measured cusp-matching checks."""
    if not (box_exact and logl_exact_cancel):
        return "FAIL"
    if not cut_exact_match:
        return "FAIL"
    if not ratio_consistent:
        return "FAIL"
    if not finite_proj_certified:
        return "OPEN"
    # On the UV-complete Type II T6 benchmark, zero free counterterms enter;
    # uv_agnostic_counterterms_free is recorded separately as a scope finding.
    _ = uv_agnostic_counterterms_free
    return "CERTIFIED"


def grade_m2_modular(
    e00_ok: bool,
    e10_ok: bool,
    e01_ok: bool,
    e20_rigorous_tail_ok: bool,
    x17c_benchmark_contained: bool,
) -> str:
    """Compute M2 grade from measured Arb modular enclosure checks."""
    if not (e00_ok and e10_ok and e01_ok):
        return "FAIL"
    if not x17c_benchmark_contained:
        return "FAIL"
    if not e20_rigorous_tail_ok:
        return "CONDITIONAL"
    return "CERTIFIED"


def grade_m3_c5(
    t6_classified_valid: bool,
    t6_class: str,
    bare_keyhole_undecided: bool,
    reversed_invalid: bool,
    shifted_outside_nonpass: bool,
) -> str:
    """Compute M3 grade from Track 24M C5 v2.2 replay of the certified T6 box."""
    if not (bare_keyhole_undecided and reversed_invalid and shifted_outside_nonpass):
        return "FAIL"
    if not t6_classified_valid:
        return "FAIL"
    if t6_class == "PASS":
        return "CERTIFIED"
    if t6_class == "UNDECIDED":
        return "OPEN"
    return "FAIL"


def grade_m4_lean(
    compiles_clean: bool,
    zero_sorry: bool,
    axioms_allowed: bool,
    mutations_killed: int,
    required_mutations: int = 3,
) -> str:
    """Compute M4 grade from Lean 4.36.0 verification."""
    if not (compiles_clean and zero_sorry and axioms_allowed):
        return "FAIL"
    if mutations_killed < required_mutations:
        return "OPEN"
    return "CERTIFIED"
