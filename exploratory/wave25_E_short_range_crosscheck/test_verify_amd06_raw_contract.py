"""Tests for verify_amd06_raw_contract.py: E-Matrix AMD-06's raw gravity-JSON contract at dad8b62d."""

import verify_amd06_raw_contract as v

MODULE = v.load_classifier()
CASES = v.cases(MODULE)


def test_constants_match_the_contract():
    assert MODULE.LEE_CONSTRUCTION_ID == v.LEE_CONSTRUCTION
    assert set(MODULE.ALLOWED_GRAVITY_JSON_KEYS) == v.CONTRACT_KEYS


def test_every_case_matches_its_expectation():
    failed = [r["id"] for r in (v.check(MODULE, c) for c in CASES) if not r["ok"]]
    assert failed == []


def test_seven_omitted_subsets_are_template_by_default():
    subsets = [c for c in CASES if c["id"].startswith("omit_")]
    assert len(subsets) == 7
    assert all(v.raw(MODULE, c["text"], optin=False) == v.TEMPLATE for c in subsets)


def test_three_explicit_null_controls_are_template_in_both_modes():
    nulls = [c for c in CASES if c["id"].startswith("null_")]
    assert len(nulls) == 3
    for c in nulls:
        assert v.raw(MODULE, c["text"], optin=False) == v.TEMPLATE, c["id"]
        assert v.raw(MODULE, c["text"], optin=True) == v.TEMPLATE, c["id"]


def test_minimal_calcite_json_is_template_by_default_and_legacy_on_opt_in():
    minimal = [c for c in CASES if c["id"].startswith("minimal_")]
    assert len(minimal) == 3
    for c in minimal:
        assert v.raw(MODULE, c["text"], optin=False) == v.TEMPLATE, c["id"]
        assert v.raw(MODULE, c["text"], optin=True) == c["optin"], c["id"]


def test_explicit_calcite_json_equals_the_production_outcome():
    explicit = [c for c in CASES if c["id"].startswith("explicit_")]
    assert len(explicit) == 3
    for c in explicit:
        assert v.check(MODULE, c)["ok"], c["id"]


def test_unknown_key_is_rejected_in_both_modes():
    case = next(c for c in CASES if c["id"] == "unknown_key")
    assert v.raw(MODULE, case["text"], optin=False) == v.RAISES
    assert v.raw(MODULE, case["text"], optin=True) == v.RAISES
