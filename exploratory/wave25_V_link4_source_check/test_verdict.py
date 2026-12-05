"""Tests for the wave-25 V-L4 source check.

Run:  PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_verdict.py
Controls are test-only, non-science fixtures and never enter sources.json or checks.json.
"""

import copy
import json
from decimal import Decimal
from pathlib import Path

import pytest

import verdict as V
from run_checks import load_strict

HERE = Path(__file__).resolve().parent
BANNED = chr(111) + chr(114) + chr(120)  # the forbidden three-letter token, built at runtime

# Test-only positive control. Its values copy the located quote in arXiv:2010.16098.
POSITIVE = {
    "check_id": "CTRL-POS",
    "fixture": "test-only, non-science",
    "builder_value": "2.4e34",
    "builder_channel": "p->e+pi0",
    "builder_cl": "90%",
    "builder_exposure": "450 kton-yr",
    "source_located": True,
    "source_primary": True,
    "source_value": "2.4e34",
    "source_channel": "p->e+pi0",
    "source_cl": "90%",
    "source_exposure": "450 kton-yr",
}

EXPECTED_IDS = ["P1", "P2", "P3", "P4", "P5", "A1"]


def fixture(**changes):
    rec = copy.deepcopy(POSITIVE)
    rec.update(changes)
    return rec


# ---- controls -------------------------------------------------------------

def test_positive_control_is_verified():
    assert V.classify(POSITIVE) == "VERIFIED"


def test_negative_value_last_digit_is_mismatch():
    assert V.classify(fixture(builder_value="2.5e34")) == "MISMATCH"


def test_negative_channel_swap_is_mismatch():
    assert V.classify(fixture(builder_channel="p->mu+pi0")) == "MISMATCH"


def test_negative_cl_change_is_mismatch():
    assert V.classify(fixture(builder_cl="95%")) == "MISMATCH"


def test_negative_exposure_change_is_mismatch():
    assert V.classify(fixture(builder_exposure="260 kton-yr")) == "MISMATCH"


def test_negative_primary_flag_removed_is_unsourced():
    assert V.classify(fixture(source_primary=False)) == "UNSOURCED"


def test_negative_not_located_is_unsourced():
    assert V.classify(fixture(source_located=False)) == "UNSOURCED"


def test_negative_cl_deleted_is_ambiguous():
    assert V.classify(fixture(builder_cl=None)) == "AMBIGUOUS"


def test_negative_exposure_deleted_is_ambiguous():
    assert V.classify(fixture(builder_exposure=None)) == "AMBIGUOUS"


def test_negative_channel_deleted_is_ambiguous():
    assert V.classify(fixture(builder_channel=None)) == "AMBIGUOUS"


def test_source_silent_on_cl_is_ambiguous():
    assert V.classify(fixture(source_cl="not_stated")) == "AMBIGUOUS"


# ---- precedence -----------------------------------------------------------

def test_precedence_unsourced_beats_mismatch():
    assert V.classify(fixture(source_primary=False, builder_value="2.5e34")) == "UNSOURCED"


def test_precedence_ambiguous_beats_mismatch():
    assert V.classify(fixture(builder_cl=None, builder_value="2.5e34")) == "AMBIGUOUS"


# ---- mutation tests: each live change must flip the verdict ---------------

MUTATIONS = [
    ({"builder_value": "2.5e34"}, "MISMATCH"),
    ({"builder_channel": "p->mu+pi0"}, "MISMATCH"),
    ({"builder_cl": "95%"}, "MISMATCH"),
    ({"builder_exposure": "260 kton-yr"}, "MISMATCH"),
    ({"source_primary": False}, "UNSOURCED"),
    ({"source_located": False}, "UNSOURCED"),
    ({"builder_cl": None}, "AMBIGUOUS"),
    ({"builder_exposure": None}, "AMBIGUOUS"),
    ({"builder_channel": None}, "AMBIGUOUS"),
]


@pytest.mark.parametrize("change,expected", MUTATIONS)
def test_mutation_flips_verdict(change, expected):
    assert V.classify(fixture(**change)) == expected
    assert V.classify(POSITIVE) == "VERIFIED"  # the control itself is untouched


# ---- rounding is significant-figure aware --------------------------------

@pytest.mark.parametrize(
    "builder,source,expected",
    [
        ("0.17", "0.1704", True),
        ("0.17", "0.1749", True),
        ("0.17", "0.1801", False),
        ("2.4e34", "2.40e34", True),
        ("2.4e34", "2.41e34", True),
        ("2.4e34", "2.6e34", False),
    ],
)
def test_value_rounding_at_printed_figures(builder, source, expected):
    assert V.value_matches(builder, source) is expected


def test_printed_sig_figs():
    assert V.printed_sig_figs("2.40e34") == 3
    assert V.printed_sig_figs("0.17") == 2
    assert V.printed_sig_figs("7.8e34") == 2


# ---- input validation -----------------------------------------------------

def test_validate_rejects_unknown_channel():
    with pytest.raises(ValueError):
        V.validate(fixture(builder_channel="p->e+pi"))


def test_validate_rejects_missing_field():
    rec = fixture()
    del rec["source_cl"]
    with pytest.raises(ValueError):
        V.validate(rec)


def test_validate_rejects_non_decimal_value():
    with pytest.raises(ValueError):
        V.validate(fixture(builder_value="2.4e3x"))


def test_validate_rejects_non_boolean_flag():
    with pytest.raises(ValueError):
        V.validate(fixture(source_primary="yes"))


# ---- checks.json and sources.json, read strictly --------------------------

def load_checks():
    return load_strict(HERE / "checks.json")


def test_all_six_checks_present_once():
    ids = [item["check_id"] for item in load_checks()["checks"]]
    assert ids == EXPECTED_IDS


def test_checks_json_verdicts_equal_classify_output():
    for item in load_checks()["checks"]:
        body = {k: v for k, v in item.items() if k != "verdict"}
        assert V.classify(body) == item["verdict"]
        assert item["verdict"] in V.VERDICTS


def test_no_verified_without_located_primary_source():
    for item in load_checks()["checks"]:
        if item["verdict"] == "VERIFIED":
            assert item["source_located"] is True and item["source_primary"] is True


def test_current_run_verdicts_are_all_ambiguous():
    # Snapshot of the frozen result: every builder value matches its primary
    # source, but no record identifies its channel, CL, exposure or combination.
    counts = load_checks()["counts"]
    assert counts == {"UNSOURCED": 0, "AMBIGUOUS": 6, "MISMATCH": 0, "VERIFIED": 0}


def test_every_check_source_is_a_used_primary_retrieval():
    sources = load_strict(HERE / "sources.json")["retrievals"]
    used = {r["source_id"]: r for r in sources if r["status"] == "used"}
    for item in load_checks()["checks"]:
        retrieval = used.get(item["source_id"])
        assert retrieval is not None, item["source_id"]
        assert retrieval["kind"] == "primary"


def test_quotes_are_at_most_forty_words():
    for item in load_checks()["checks"]:
        assert len(item["source_quote"].split()) <= 40, item["check_id"]


def test_checks_input_matches_checks_json():
    inputs = load_strict(HERE / "checks_input.json")["checks"]
    outputs = load_checks()["checks"]
    assert [r["check_id"] for r in inputs] == [r["check_id"] for r in outputs]
    for raw, out in zip(inputs, outputs):
        for key in raw:
            assert raw[key] == out[key], (raw["check_id"], key)


def test_decimal_values_are_finite():
    for item in load_checks()["checks"]:
        assert Decimal(item["builder_value"]).is_finite()
        assert Decimal(item["source_value"]).is_finite()


# ---- hygiene --------------------------------------------------------------

def test_every_json_file_is_strict_rfc8259():
    for path in sorted(HERE.glob("*.json")):
        load_strict(path)


def test_banned_token_absent_from_every_file():
    for path in sorted(HERE.iterdir()):
        if not path.is_file():
            continue
        with path.open("rb") as handle:
            data = handle.read().lower()
        assert BANNED.encode() not in data, path.name


def test_decisions_tsv_has_no_duplicate_rows():
    with (HERE / "decisions.tsv").open(encoding="utf-8") as handle:
        rows = [line.rstrip("\n") for line in handle if line.strip()]
    assert len(rows) == len(set(rows))
    assert rows[0].split("\t")[0] == "check_id"
