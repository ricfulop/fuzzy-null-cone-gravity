"""Tests for the post-verdict construction check (addendum 2).

Run:  PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_construction.py
Positive checks reproduce the thesis table and the crossings. Mutation checks show that a 0.95
coverage, a 49 um HUST bound and a wrong label fixture are each rejected.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import construction_check as cc  # noqa: E402
import verify as v  # noqa: E402


def test_every_table_row_reproduces_the_two_sigma_window_within_half_percent():
    worst, detail = cc.window_check(cc.COVERAGE_2SIGMA)
    assert len(detail) == len(cc.ROWS) == 21
    assert worst <= cc.REL_TOL, worst


def test_abs_column_is_the_one_sided_gaussian_edge_alpha_star_plus_z_sigma_within_one_percent():
    z, worst, _ = cc.one_sided_check()
    assert 1.6900 < z < 1.6903, z          # Phi^-1(0.9544997)
    assert worst <= 0.01, worst


def test_mutation_text_coverage_of_0p95_does_not_reproduce_the_table():
    worst, _ = cc.window_check(cc.COVERAGE_TEXT)
    assert worst > cc.REL_TOL, worst


def test_delta_chi2_6p17_is_the_95_percent_point_for_two_degrees_of_freedom():
    cov = 1.0 - math.exp(-6.17 / 2.0)
    assert 0.9540 < cov < 0.9546, cov


def test_abs_alpha_crosses_one_near_38_6_um():
    x = cc.crossings()["abs_alpha95_equals_1"]
    assert 38.5 < x < 38.8, x


def test_abs_alpha_crosses_8_3_near_30_um():
    x = cc.crossings()["abs_alpha95_equals_8_3"]
    assert 30.0 < x < 30.5, x


def test_signed_positive_limit_crosses_one_near_40_7_um():
    x = cc.crossings()["plus_alpha95_equals_1"]
    assert 40.5 < x < 40.9, x


def test_signed_positive_limit_crosses_8_3_near_31_7_um():
    x = cc.crossings()["plus_alpha95_equals_8_3"]
    assert 31.5 < x < 31.9, x


def test_repulsive_side_magnitude_crosses_one_near_27_um():
    x = cc.crossings()["minus_alpha95_magnitude_equals_1"]
    assert 26.5 < x < 27.3, x


def test_label_fixtures_flip_as_stated_and_disagree_at_40_um():
    rows = cc.fixture_check()
    assert all(r["ok"] for r in rows), rows
    abs40 = [r for r in rows if r["lambda_um"] == 40.0 and r["column"] == "abs"][0]
    plus40 = [r for r in rows if r["lambda_um"] == 40.0 and r["column"] == "plus"][0]
    assert abs40["excluded"] != plus40["excluded"]


def test_table_columns_are_monotone_in_lambda():
    assert cc.monotone_ok()


def test_c04_rule_verified_at_48_um_and_rejected_at_49_or_other_cl():
    assert cc.c04_rule(48, 95, "abs_alpha_le_1") == "VERIFIED"
    assert cc.c04_rule(49, 95, "abs_alpha_le_1") == "NOT_VERIFIED"
    assert cc.c04_rule(48, 90, "abs_alpha_le_1") == "NOT_VERIFIED"


def test_hust_record_carries_the_95_percent_48_um_statement_and_no_body_claim():
    rec = cc.HUST_RECORD
    text = rec["quote_piece_1"] + " " + rec["quote_piece_2"]
    assert "95% confidence level" in text and "48" in text
    assert rec["body_read"] is False


def test_overall_verdict_with_c04_verified_is_verified():
    with open(os.path.join(HERE, "results.json"), encoding="utf-8") as fh:
        verdicts = dict(json.load(fh)["verdicts"])
    verdicts["C04"] = "VERIFIED"
    assert v.overall(verdicts) == "VERIFIED"


def test_frozen_gate_and_verifier_are_unchanged_since_the_verdict():
    with open(os.path.join(HERE, "results.json"), encoding="utf-8") as fh:
        res = json.load(fh)
    with open(os.path.join(HERE, "design_gate.json"), "rb") as fh:
        assert hashlib_sha256(fh.read()) == res["design_gate_sha256"]
    with open(os.path.join(HERE, "sensitivity.json"), encoding="utf-8") as fh:
        sens = json.load(fh)
    with open(os.path.join(HERE, "verify.py"), "rb") as fh:
        assert hashlib_sha256(fh.read()) == sens["verify_py_sha256"]


def hashlib_sha256(data):
    import hashlib
    return hashlib.sha256(data).hexdigest()


def test_run_writes_strict_json_and_every_check_passes():
    res = cc.run()
    assert res["all_checks_pass"] is True, res["checks"]
    with open(os.path.join(HERE, "construction_results.json"), encoding="utf-8") as fh:
        def _reject(token):
            raise ValueError("non-RFC-8259 token: " + token)
        json.load(fh, parse_constant=_reject)
