"""Checks of the E-Schema v3 short-range box rule, run through verify_eschema_box."""

from verify_eschema_box import (
    PINS,
    agrees_with_calcite,
    all_cases,
    evaluate,
    float_loader_control,
    reference_check,
    sha256_of,
)


def test_schema_files_are_the_pinned_versions():
    for path, digest in PINS.items():
        assert sha256_of(path) == digest, path


def test_sixteen_cases_are_the_twelve_fixtures_and_the_four_basalt_probes():
    cases = all_cases()
    ids = [case["id"] for case in cases]
    assert len(cases) == 16
    assert len(set(ids)) == 16
    assert ids[-4:] == [
        "basalt_alpha_just_below_one",
        "basalt_lambda_just_above_100",
        "basalt_lambda_epsilon_above_38_6",
        "basalt_repulsive_alpha",
    ]


def test_eschema_accepts_the_expected_status_on_every_case():
    failed = [case["id"] for case in all_cases() if not evaluate(case)["accepted"]]
    assert failed == []


def test_eschema_rejects_the_two_other_statuses_with_the_box_outcome_message():
    for case in all_cases():
        rejected = evaluate(case)["rejected"]
        assert len(rejected) == 2, case["id"]
        assert all(rejected.values()), case["id"]


def test_eschema_agrees_with_calcite_v4_up_to_the_label():
    disagreeing = [case["id"] for case in all_cases() if not agrees_with_calcite(case)]
    assert disagreeing == []


def test_negative_alpha_is_recorded_as_unresolved_not_raised():
    case = next(c for c in all_cases() if c["id"] == "basalt_repulsive_alpha")
    result = evaluate(case)
    assert result["accepted"], result["message"]
    assert case["status"] == "unresolved"
    assert case["reason"] == "template_scope"


def test_plain_float_loader_turns_the_box_edge_into_a_straddle():
    message = float_loader_control()
    assert "box outcome must be unresolved" in message


def test_reference_pins_and_rule_numbers_match_the_v3_handoff_and_gate():
    checks = reference_check()
    assert all(checks.values()), checks
