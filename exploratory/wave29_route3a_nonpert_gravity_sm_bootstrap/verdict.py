"""Physical decision gates. Call only with independently verified evidence."""
from fractions import Fraction

COMMON = (
    "same_ir_safe_operator_and_dispersion",
    "all_helicity_crossing_and_light_cut_matching",
    "all_energy_spin_tails_certified",
)


def grade(flags, gaps=()):
    """Endpoint gaps are exact nonnegative Fractions including all errors."""
    common = all(flags.get(name) is True for name in COMMON)
    valid_gaps = len(gaps) == 2 and all(
        type(gap) is Fraction and 0 <= gap <= Fraction(1, 100) for gap in gaps
    )
    close = common and valid_gaps and flags.get("physical_primal_and_dual_bracket") is True
    witness = (
        common
        and flags.get("verified_small_cubic_primal") is True
        and flags.get("pole_free_sub_planckian_window") is True
    )
    exclusion = (
        common
        and flags.get("verified_positive_separation_arb") is True
        and flags.get("verified_pole_sensitive_no_resonance_exclusion") is True
    )
    c4 = "HOLD_TRUNCATION_GAP"
    if witness and not exclusion:
        c4 = "NO_RESONANCE_SURVIVES"
    if exclusion and not witness:
        c4 = "HIGHER_SPIN_FORCED"
    return {"L1-OPEN-03": "CLOSED" if close else "OPEN", "C4": c4}
