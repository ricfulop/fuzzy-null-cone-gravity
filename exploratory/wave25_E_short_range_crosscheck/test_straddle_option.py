"""Checks for the candidate straddle patch in straddle_option_check.py."""

from straddle_option_check import (
    EXCLUDED,
    FIXTURES,
    LEE_ALPHA_MIN,
    LEE_LAMBDA_CLOSED_HI_UM,
    LEE_LAMBDA_OPEN_LO_UM,
    NO_EXCLUSION,
    UNRESOLVED,
    classify_current,
    classify_patched,
    contained,
    mismatches,
)


def test_fixture_table_has_the_twelve_box_cases():
    assert len(FIXTURES) == 12
    counts = {}
    for _, _, _, disposition in FIXTURES:
        counts[disposition] = counts.get(disposition, 0) + 1
    assert counts == {"contained": 3, "disjoint": 5, "partial_overlap": 4}


def test_current_branch_misses_exactly_the_four_partial_overlaps():
    bad = mismatches(classify_current)
    partial = {case_id for case_id, _, _, d in FIXTURES if d == "partial_overlap"}
    assert {case_id for case_id, _, _ in bad} == partial
    assert {got for _, _, got in bad} == {NO_EXCLUSION}


def test_patched_branch_matches_all_twelve_fixtures():
    assert mismatches(classify_patched) == []


def test_patch_changes_only_the_partial_overlap_outcome():
    for _, alpha, lam, disposition in FIXTURES:
        if disposition == "partial_overlap":
            assert classify_patched(alpha, lam) == UNRESOLVED
        else:
            assert classify_patched(alpha, lam) == classify_current(alpha, lam)


def test_registered_box_constants_and_containment_edges_are_unchanged():
    assert LEE_ALPHA_MIN == 1.0
    assert LEE_LAMBDA_OPEN_LO_UM == 38.6
    assert LEE_LAMBDA_CLOSED_HI_UM == 100.0
    assert contained((1.0, 2.0), (50.0, 100.0))
    assert not contained((1.0, 2.0), (38.6, 50.0))
    assert not contained((0.99, 2.0), (50.0, 50.0))


def _mutant(alpha_ok, lam_hi_ok, lam_lo_ok):
    """Patched classifier with one boundary test replaced by a mutated test."""

    def classify(alpha, lam):
        if contained(alpha, lam):
            return EXCLUDED
        _, a_hi = alpha
        lam_lo, lam_hi = lam
        if alpha_ok(a_hi) and lam_hi_ok(lam_hi) and lam_lo_ok(lam_lo):
            return UNRESOLVED
        return NO_EXCLUSION

    return classify


def test_mutant_closed_lower_lambda_bound_is_caught():
    mutant = _mutant(lambda a: a >= 1.0, lambda h: 38.6 <= h, lambda l: l <= 100.0)
    assert mismatches(mutant)


def test_mutant_strict_alpha_bound_is_caught():
    mutant = _mutant(lambda a: a > 1.0, lambda h: h > 38.6, lambda l: l <= 100.0)
    assert mismatches(mutant)


def test_mutant_open_upper_lambda_bound_is_caught():
    mutant = _mutant(lambda a: a >= 1.0, lambda h: h > 38.6, lambda l: l < 100.0)
    assert mismatches(mutant)
