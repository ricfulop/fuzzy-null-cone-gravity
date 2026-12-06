"""Tests for rescore_r2_v24.py: the v2.4 addendum to the round-2 record.

Run from this folder:
  PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_rescore_r2_v24.py
Controls change one identifier of a rescored check and check the verdict moves as the
round-2 rules say it must. They do not feed any verdict into checks_r2.json.
"""

import copy
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import rescore_r2_v24 as rs  # noqa: E402
from run_checks_r2 import load_strict  # noqa: E402
from verdict_r2 import classify, validate  # noqa: E402

ROWS = {row["check_id"]: row for row in rs.run()}
BASE = {rec["check_id"]: rec for rec in load_strict(HERE / "checks_r2_input.json")["checks"]}


def _classify_with(cid, identifiers):
    rec = copy.deepcopy(BASE[cid])
    rec["claim"]["identifiers"] = dict(identifiers)
    validate(rec)
    return classify(rec)


def _kinds(findings):
    return [(f["kind"], f["field"]) for f in findings]


def test_guards_hold_for_every_check():
    # run() asserts the identifier-only change, the unchanged sources and retrieval ids,
    # the round-2 verdicts of the rescored checks, and the unchanged verdicts of the rest.
    assert len(ROWS) == len(BASE) == 24


@pytest.mark.parametrize("cid", rs.RESCORED)
def test_v24_verdict_is_expected(cid):
    assert ROWS[cid]["v24_verdict"] == rs.EXPECTED_V24[cid]
    assert ROWS[cid]["v24_findings"] == []


@pytest.mark.parametrize("cid", rs.RESCORED)
def test_round2_verdict_is_the_recorded_one(cid):
    assert ROWS[cid]["round2_verdict"] == rs.ROUND2[cid]


def test_round2_record_matches_checks_r2_json():
    recorded = {row["check_id"]: row["verdict"] for row in load_strict(HERE / "checks_r2.json")["checks"]}
    for cid in rs.RESCORED:
        assert recorded[cid] == rs.ROUND2[cid]


def test_control_dropping_model_from_R2_14_is_ambiguous():
    ids = dict(rs.CHANGES["R2-14"][1])
    del ids["model"]
    verdict, findings = _classify_with("R2-14", ids)
    assert verdict == "AMBIGUOUS"
    assert ("builder_omits", "model") in _kinds(findings)


def test_control_sigma_2sigma_on_R2_08_is_mismatch():
    ids = dict(rs.CHANGES["R2-08"][1])
    ids["sigma_level"] = "2sigma"
    verdict, findings = _classify_with("R2-08", ids)
    assert verdict == "MISMATCH"
    assert ("both_stated_differ", "sigma_level") in _kinds(findings)


def test_control_cl_90_on_R2_11_is_mismatch():
    ids = dict(rs.CHANGES["R2-11"][1])
    ids["cl"] = "90%"
    verdict, findings = _classify_with("R2-11", ids)
    assert verdict == "MISMATCH"
    assert ("both_stated_differ", "cl") in _kinds(findings)


def test_control_dropping_data_set_from_R2_13_is_ambiguous():
    ids = dict(rs.CHANGES["R2-13"][1])
    del ids["data_set"]
    verdict, findings = _classify_with("R2-13", ids)
    assert verdict == "AMBIGUOUS"
    assert ("builder_omits", "data_set") in _kinds(findings)


def test_control_round2_identifiers_still_give_ambiguous_on_R2_15():
    verdict, findings = _classify_with("R2-15", rs.CHANGES["R2-15"][0])
    assert verdict == "AMBIGUOUS"
    assert ("builder_omits", "model") in _kinds(findings)
