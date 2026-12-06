"""Candidate patch for the straddle outcome in calcite's single-Yukawa classify.

Calcite's v3 classify (reproduce.py, single_yukawa branch) returns
PUBLISHED_SINGLE_YUKAWA_EXCLUSION for containment and
NO_EXCLUSION_FROM_THIS_RULE for every other box. The box predicate in calcite's
#503 and the fixture schema also need UNRESOLVED_FROM_THIS_RULE for a box that
intersects the exclusion region without being contained in it.

This file does not edit calcite's code. classify_current transcribes the
single_yukawa branch as it stands; classify_patched adds the intersection
branch. FIXTURES are the 12 box fixtures, copied by id from
wave25-E-short-range-gravity-box-fixtures-2026-12-04.json.
"""

LEE_ALPHA_MIN = 1.0
LEE_LAMBDA_OPEN_LO_UM = 38.6
LEE_LAMBDA_CLOSED_HI_UM = 100.0

EXCLUDED = "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"
UNRESOLVED = "UNRESOLVED_FROM_THIS_RULE"
NO_EXCLUSION = "NO_EXCLUSION_FROM_THIS_RULE"

# Outcome each fixture disposition requires from the rule.
EXPECTED = {
    "contained": EXCLUDED,
    "partial_overlap": UNRESOLVED,
    "disjoint": NO_EXCLUSION,
}

# (case id, alpha interval, range_um interval, fixture disposition)
FIXTURES = (
    ("large_alpha_short_range", (5, 5), (20, 20), "disjoint"),
    ("large_alpha_in_window", (5, 5), (40, 40), "contained"),
    ("open_boundary_touch_only", (5, 5), (20, 38.6), "disjoint"),
    ("open_boundary_point", (1, 1), (38.6, 38.6), "disjoint"),
    ("open_boundary_straddle", (5, 5), (38.6, 50), "partial_overlap"),
    ("closed_upper_point", (1, 1), (100, 100), "contained"),
    ("closed_upper_touch_and_straddle", (1, 1), (100, 120), "partial_overlap"),
    ("above_use_window", (1, 1), (100.001, 120), "disjoint"),
    ("weak_inside_wavelength_window", (0.01, 0.01), (50, 50), "disjoint"),
    ("weak_box_alpha_touch", (0.99, 1), (50, 50), "partial_overlap"),
    ("closed_alpha_lower_box", (1, 2), (50, 50), "contained"),
    ("both_axes_straddle", (0.99, 2), (38.6, 120), "partial_overlap"),
)


def contained(alpha, lam):
    """Containment in the registered box: alpha_lo >= 1, 38.6 < lam_lo, lam_hi <= 100."""
    a_lo, _ = alpha
    lam_lo, lam_hi = lam
    return (
        a_lo >= LEE_ALPHA_MIN
        and LEE_LAMBDA_OPEN_LO_UM < lam_lo
        and lam_hi <= LEE_LAMBDA_CLOSED_HI_UM
    )


def intersects(alpha, lam):
    """Overlap with the registered box: alpha_hi >= 1, 38.6 < lam_hi, lam_lo <= 100."""
    _, a_hi = alpha
    lam_lo, lam_hi = lam
    return (
        a_hi >= LEE_ALPHA_MIN
        and LEE_LAMBDA_OPEN_LO_UM < lam_hi
        and lam_lo <= LEE_LAMBDA_CLOSED_HI_UM
    )


def classify_current(alpha, lam):
    """The single_yukawa branch as it stands in reproduce.py."""
    if contained(alpha, lam):
        return EXCLUDED
    return NO_EXCLUSION


def classify_patched(alpha, lam):
    """Candidate patch: one intersection branch before the default return."""
    if contained(alpha, lam):
        return EXCLUDED
    if intersects(alpha, lam):
        return UNRESOLVED
    return NO_EXCLUSION


def mismatches(classify):
    """(case id, expected, got) for every fixture the classifier gets wrong."""
    bad = []
    for case_id, alpha, lam, disposition in FIXTURES:
        want = EXPECTED[disposition]
        got = classify(alpha, lam)
        if got != want:
            bad.append((case_id, want, got))
    return bad


def main():
    print(f"{'case':34s} {'fixture':16s} {'current':34s} {'patched':34s}")
    for case_id, alpha, lam, disposition in FIXTURES:
        cur = classify_current(alpha, lam)
        pat = classify_patched(alpha, lam)
        print(f"{case_id:34s} {disposition:16s} {cur:34s} {pat:34s}")
    n = len(FIXTURES)
    print(
        f"current matches {n - len(mismatches(classify_current))}/{n}; "
        f"patched matches {n - len(mismatches(classify_patched))}/{n}"
    )


if __name__ == "__main__":
    main()
