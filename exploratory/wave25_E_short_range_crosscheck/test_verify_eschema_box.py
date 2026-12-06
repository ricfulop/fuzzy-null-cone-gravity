"""Checks of the E-Schema short-range box rule, run through verify_eschema_box (default commit d0183df4, v3.3.0)."""

import hashlib

from verify_eschema_box import (
    CLAIM_RESPONSE_MATCH,
    CLAIM_YUKAWA_TEMPLATE,
    COMMIT,
    PINS_BY_COMMIT,
    agrees_with_calcite,
    all_cases,
    digest_checks,
    evaluate,
    float_loader_control,
    git_show,
    negative_controls,
    owner_box_cases,
    owner_vs_lane_difference,
    reference_check,
    schema_module,
    verdict,
)


def test_schema_files_are_the_pinned_versions():
    for name, digest in PINS_BY_COMMIT[COMMIT].items():
        assert hashlib.sha256(git_show(COMMIT, name)).hexdigest() == digest, name


def test_claim_texts_are_the_validators_claim_texts():
    module = schema_module()
    assert CLAIM_YUKAWA_TEMPLATE == module.CANDIDATE_YUKAWA_TEMPLATE_CLAIM
    assert CLAIM_RESPONSE_MATCH == module.CANDIDATE_RESPONSE_MATCH_CLAIM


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


def test_owner_box_fixtures_are_accepted_rejected_and_agree_with_calcite():
    cases = owner_box_cases()
    assert len(cases) == 12
    for case in cases:
        result = evaluate(case)
        assert result["accepted"], (case["id"], result["message"])
        assert all(result["rejected"].values()), case["id"]
        assert agrees_with_calcite(case), case["id"]


def test_owner_and_lane_fixture_sets_are_the_same_cases():
    only_lane, only_owner = owner_vs_lane_difference()
    assert only_lane == []
    assert only_owner == []


def test_single_field_negative_controls_are_all_rejected():
    controls = negative_controls()
    assert len(controls) == 7
    accepted = [name for name, text in controls.items() if verdict(text)[0]]
    assert accepted == []


def test_parameter_digest_is_exact_decimal_not_binary64():
    checks = digest_checks()
    assert checks == {
        "trailing_zero_and_int_forms_equal": True,
        "negative_zero_equals_zero": True,
        "nineteenth_digit_changes_digest": True,
        "float_collapse_changes_digest": True,
    }
