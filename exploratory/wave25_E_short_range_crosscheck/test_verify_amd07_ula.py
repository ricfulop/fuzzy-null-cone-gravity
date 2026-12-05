"""Pins for the AMD-07 ULA differential probe (verify_amd07_ula)."""

import pytest

import verify_amd07_ula as probe

PINS = {
    "owner_verdict_sha256": "ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2",
    "owner_gate_sha256": "b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268",
    "matrix_classifier_sha256": "e37a1945e40d58078deebb9e7a5655c4e46fe4d543c342e195196c79d3454e69",
}
OWNER_DOMAIN_SECTIONS = ("boundary_float", "boundary_decimal_strict", "random_float", "random_decimal_strict")


@pytest.fixture(scope="module")
def report():
    return probe.build_report()


def rows_by_label(report, section):
    return {r["label"]: r for r in report["rows"][section]}


def test_sources_are_the_pinned_bytes(report):
    assert report["pins"] == PINS


def test_grid_and_ceilings_equal_the_gate(report):
    c = report["constants"]
    assert c["grid_points"] == 9
    assert c["masses_equal"] is True
    assert c["limits_equal"] is True


def test_owner_domain_agrees_exactly_on_every_case(report):
    for section in OWNER_DOMAIN_SECTIONS:
        assert set(report["counts"][section]) == {"agree"}, section
    assert report["counts"]["boundary_float"]["agree"] == 9 * 7 * 3
    assert report["counts"]["random_float"]["agree"] == 9 * probe.RANDOM_PER_MASS


def test_owner_domain_is_not_vacuous(report):
    # Agreement only means something if all three raw verdicts occur on the domain.
    for section in ("random_float", "boundary_float"):
        seen = report["verdicts"][section]
        for raw in ("WITHIN_SCREEN", "EXCLUDED_95", "OPEN"):
            assert seen.get(f"owner:{raw}", 0) > 0, (section, raw)
            assert seen.get(f"matrix:{raw}", 0) == seen.get(f"owner:{raw}", 0), (section, raw)


def test_tolerance_split_is_fail_closed_only(report):
    counts = report["counts"]["tolerance_split"]
    assert sum(counts.values()) == 108
    assert set(counts) == {"agree", "matrix_open"}
    assert counts["matrix_open"] == 36
    withheld = [r for r in report["rows"]["tolerance_split"] if r["class"] == "matrix_open"]
    assert withheld
    assert all(r["matrix"] == "OPEN" and r["owner"] in ("WITHIN_SCREEN", "EXCLUDED_95") for r in withheld)


def test_degenerate_list_equals_the_owner_scalar_verdict(report):
    assert report["counts"]["degenerate_list_vs_owner_scalar"] == {"agree": 27}


def test_owner_refuses_list_masses_and_matrix_handles_them(report):
    counts = report["counts"]["owner_refuses_degenerate_list"]
    assert set(counts) <= {"owner_raises_matrix_verdict", "owner_raises_matrix_open"}
    assert sum(counts.values()) == 27


def test_non_degenerate_mass_is_open_in_the_matrix(report):
    assert report["counts"]["nondegenerate_list"] == {"owner_raises_matrix_open": 27}
    assert all(r["matrix"] == "OPEN" for r in report["rows"]["nondegenerate_list"])


def test_list_shapes_fail_loud(report):
    rows = rows_by_label(report, "list_shape")
    assert rows["inverted_mass"]["class"] == "both_raise"
    assert rows["length3_mass"]["class"] == "both_raise"
    assert rows["tuple_mass_degenerate"]["class"] == "owner_raises_matrix_verdict"
    assert rows["omega_tuple_degenerate"]["class"] == "owner_raises_matrix_verdict"


def test_bool_and_non_bool_flags(report):
    rows = rows_by_label(report, "bool_and_flags")
    assert rows["applicable_True_baseline"]["class"] == "agree"
    assert rows["applicable_False"]["class"] == "agree"
    for label in ("mass_True", "mass_list_True", "omega_True", "omega_list_False"):
        assert rows[label]["class"] == "both_raise", label
    for label in ("applicable_None", "applicable_int0", "applicable_int1", "applicable_str"):
        assert rows[label]["matrix"] == "EXC:TypeError", label
    assert rows["applicable_None"]["owner"] == "NOT_APPLICABLE"
    assert rows["applicable_int0"]["owner"] == "NOT_APPLICABLE"
    for label in ("scope_int1", "scope_str", "scope_None", "omega_None", "mass_None"):
        assert rows[label]["class"] == "agree" and rows[label]["matrix"] == "OPEN", label


def test_strict_decimal_rejects_binary64_and_non_bool_flags(report):
    rows = rows_by_label(report, "strict_decimal")
    assert rows["float_mass_strict_True"]["matrix"] == "EXC:TypeError"
    assert rows["float_omega_strict_True"]["matrix"] == "EXC:TypeError"
    assert rows["strict_int_flag"]["matrix"] == "EXC:TypeError"
    assert rows["strict_None"]["matrix"] == "EXC:TypeError"
    assert rows["float_mass_strict_False"]["matrix"] == "WITHIN_SCREEN"
    assert rows["int_omega_zero_strict_True"]["matrix"] == "WITHIN_SCREEN"
    assert report["counts"]["strict_decimal_vs_owner"] == {"agree": 2}


def test_non_finite_and_order_violations_raise_on_both_sides(report):
    assert report["counts"]["nonfinite_and_order"] == {"both_raise": 7}


def test_no_contrary_or_more_decisive_verdict_anywhere(report):
    for section, counts in report["counts"].items():
        assert "contrary" not in counts, section
        assert "matrix_more_decisive" not in counts, section
    assert report["flags"] == []


def test_ula_function_has_no_residual_tolerance_and_bundle_uses_default_intake(report):
    s = report["static"]
    assert s["ula_has_1e-9_literal"] is False
    assert s["ula_has_abs_call"] is False
    assert s["ula_float_literals"] == []
    assert s["bundle_ula_call_count"] == 1
    assert s["bundle_ula_call_keywords"] == []
