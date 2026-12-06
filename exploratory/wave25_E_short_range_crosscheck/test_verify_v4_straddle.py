"""Checks of calcite's v4 straddle outcome, run through verify_v4_straddle."""

import straddle_option_check as candidate

from verify_v4_straddle import (
    PINS,
    boundary_rows,
    fixture_rows,
    float_literal_control,
    sha256_of,
    sign_rows,
)


def test_every_input_is_the_pinned_version():
    for path, digest in PINS.items():
        assert sha256_of(path) == digest, path


def test_v4_matches_all_twelve_fixtures_with_the_registered_labels():
    rows = fixture_rows()
    assert len(rows) == 12
    assert [row["id"] for row in rows if row["v4"] != row["want"]] == []
    counts = {}
    for row in rows:
        counts[row["v4"]] = counts.get(row["v4"], 0) + 1
    assert counts == {
        "PUBLISHED_SINGLE_YUKAWA_EXCLUSION": 3,
        "UNRESOLVED_BOX_STRADDLE": 4,
        "NO_EXCLUSION_FROM_THIS_RULE": 5,
    }


def test_v3_differs_from_v4_only_on_the_four_partial_overlaps():
    rows = fixture_rows()
    differ = [row for row in rows if row["v3"] != row["v4"]]
    assert len(differ) == 4
    assert {row["disposition"] for row in differ} == {"partial_overlap"}
    assert {row["v3"] for row in differ} == {"NO_EXCLUSION_FROM_THIS_RULE"}
    assert {row["v4"] for row in differ} == {"UNRESOLVED_BOX_STRADDLE"}
    assert sum(row["v3"] == row["want"] for row in rows) == 8


def test_v4_boundary_probes_are_exact_in_decimal():
    assert [row["id"] for row in boundary_rows() if row["got"] != row["want"]] == []


def test_sign_probes_fail_closed_with_value_error():
    for row in sign_rows():
        assert row["got"].startswith("ValueError"), row


def test_float_literal_loses_the_lower_edge_while_decimal_keeps_it():
    as_float, as_decimal = float_literal_control()
    assert as_float == "UNRESOLVED_BOX_STRADDLE"
    assert as_decimal == "PUBLISHED_SINGLE_YUKAWA_EXCLUSION"


def test_candidate_patch_agrees_with_v4_on_every_fixture_up_to_the_label():
    to_candidate = {
        "PUBLISHED_SINGLE_YUKAWA_EXCLUSION": candidate.EXCLUDED,
        "UNRESOLVED_BOX_STRADDLE": candidate.UNRESOLVED,
        "NO_EXCLUSION_FROM_THIS_RULE": candidate.NO_EXCLUSION,
    }
    for row in fixture_rows():
        alpha = tuple(float(x) for x in row["case"]["alpha"])
        lam = tuple(float(x) for x in row["case"]["range_um"])
        assert candidate.classify_patched(alpha, lam) == to_candidate[row["v4"]], row["id"]
