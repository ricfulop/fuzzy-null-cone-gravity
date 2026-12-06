"""Tests for u2t3_claim_check.py: diagnostic of the frozen U2-T3 pass text (gate commit f3b687e).

The results file is read and checked for internal consistency; one fresh recomputation of each
family (threshold and high-energy) guards against drift. Each headline number must be moved by at
least one diagram-weight mutation.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_u2t3_claim_check.py
"""
import functools
import hashlib
import json
import os

import mpmath as mp
import pytest

import u2t3_claim_check as cc

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, cc.RESULTS_FILE)
SHA = os.path.join(HERE, cc.SHA_FILE)
GATE = os.path.join(HERE, cc.GATE_FILE)
NEW_FILES = ["u2t3_claim_check.py", "test_u2t3_claim_check.py", cc.RESULTS_FILE, cc.SHA_FILE]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
DPS = 60
TOL_COEF = mp.mpf("1e-7")  # threshold coefficients: corrections are O(beta^2), about 1e-8 at beta = 1e-4
TOL_EXP = mp.mpf("1e-6")  # same-channel exponent
TOL_EXP_AVG = mp.mpf("1e-5")  # unpolarised exponent carries the beta^5 opposite-channel term
TOL_UV = mp.mpf("1e-4")
MUT_MOVE = mp.mpf("1e-3")
HEADLINES = ["S_same_over_beta_cubed_1e-3", "S_opp_over_beta_fifth_1e-3", "S_opp_1e4", "S_avg_1e4"]


def _strict_load(text):
    def bad(c):
        raise ValueError("non-RFC-8259 constant: " + c)

    return json.loads(text, parse_constant=bad)


def _read_text(path):
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read()


def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


@functools.lru_cache(maxsize=None)
def _results():
    return _strict_load(_read_text(RESULTS))


def _th(beta_text):
    return next(row for row in _results()["threshold"] if row["beta"] == beta_text)


def _uv(r_text):
    return next(row for row in _results()["uv"] if row["r"] == r_text)


# ---- record integrity -----------------------------------------------------------------------
def test_results_are_strict_rfc8259_and_canonical():
    text = _read_text(RESULTS)
    data = _strict_load(text)
    assert data["schema"] == cc.SCHEMA
    assert data["unit"] == "U2-T3"
    assert text == cc.dumps_strict(data)


def test_sha_record_matches_results_bytes():
    record = _strict_load(_read_text(SHA))
    data = _read_bytes(RESULTS)
    assert record["schema"] == cc.SHA_SCHEMA
    assert record["file"] == cc.RESULTS_FILE
    assert record["bytes"] == len(data)
    assert record["sha256"] == hashlib.sha256(data).hexdigest()


def test_frozen_gate_is_pinned_and_unedited():
    data = _results()
    gate_bytes = _read_bytes(GATE)
    assert hashlib.sha256(gate_bytes).hexdigest() == data["frozen_gate"]["sha256"]
    gate = _strict_load(gate_bytes.decode("utf-8"))
    assert gate["status"] == "FROZEN_BEFORE_COMPUTATION"
    task = next(t for t in gate["tasks"] if t["id"] == "U2-T3")
    assert task["pass"] == data["frozen_gate"]["pass_text"]
    assert task["fail"] == data["frozen_gate"]["fail_text"]
    assert data["frozen_gate"]["edited_by_this_check"] is False


def test_mutation_record_matches_the_script_table():
    recorded = {k: v["weights_ABCD"] for k, v in _results()["mutations"].items()}
    assert recorded == {k: list(v) for k, v in cc.MUTATIONS.items()}
    for name, weights in recorded.items():
        assert weights != [1, 1, 1, 1], name


# ---- numerical content ----------------------------------------------------------------------
def test_linear_vs_helicity_basis_sums_agree():
    with mp.workdps(DPS):
        rel = mp.mpf(_results()["linear_vs_helicity"]["rel_diff"])
        assert rel <= mp.mpf("1e-30")


def test_threshold_same_channel_coefficient_is_one_third():
    with mp.workdps(DPS):
        assert abs(mp.mpf(_th("1e-4")["S_same_over_beta_cubed"]) - mp.mpf(1) / 3) <= TOL_COEF


def test_threshold_opposite_channel_coefficient_is_eight_fifteenths():
    with mp.workdps(DPS):
        assert abs(mp.mpf(_th("1e-4")["S_opp_over_beta_fifth"]) - mp.mpf(8) / 15) <= TOL_COEF


def test_threshold_has_no_linear_term():
    with mp.workdps(DPS):
        assert abs(mp.mpf(_th("1e-4")["S_avg_over_beta"])) <= TOL_COEF


def test_threshold_exponents_are_three_and_five():
    with mp.workdps(DPS):
        ex = _results()["threshold_exponents"]
        assert abs(mp.mpf(ex["same"]) - 3) <= TOL_EXP
        assert abs(mp.mpf(ex["opp"]) - 5) <= TOL_EXP
        assert abs(mp.mpf(ex["avg"]) - 3) <= TOL_EXP_AVG


def test_uv_opposite_channel_tends_to_two_thirds():
    with mp.workdps(DPS):
        assert abs(mp.mpf(_uv("1e6")["S_opp"]) - mp.mpf(2) / 3) <= TOL_UV


def test_uv_same_channel_tends_to_zero():
    with mp.workdps(DPS):
        assert abs(mp.mpf(_uv("1e6")["S_same"])) <= TOL_UV


def test_uv_unpolarised_tends_to_one_third():
    with mp.workdps(DPS):
        assert abs(mp.mpf(_uv("1e6")["S_avg"]) - mp.mpf(1) / 3) <= TOL_UV


def test_uv_log_slope_does_not_stabilise():
    d = _results()["uv_log_slope"]
    with mp.workdps(DPS):
        d1 = mp.mpf(d["d_1e4_1e5"])
        d2 = mp.mpf(d["d_1e5_1e6"])
        assert abs(d2) < abs(d1)  # decays; a true leading log would keep dS/dln r constant
        assert abs(d2 / d1 - 1) > mp.mpf("0.1")


# ---- frozen pass text -----------------------------------------------------------------------
def test_frozen_pass_text_is_not_met_as_written():
    ev = _results()["frozen_pass_text_evaluation"]
    with mp.workdps(DPS):
        linear = bool(abs(mp.mpf(_results()["threshold_exponents"]["avg"]) - 1) <= mp.mpf("1e-3"))
        d = _results()["uv_log_slope"]
        stabilised = bool(abs(mp.mpf(d["d_1e5_1e6"]) / mp.mpf(d["d_1e4_1e5"]) - 1) <= mp.mpf("0.1"))
    assert ev["threshold_linear_in_beta"] == linear
    assert ev["uv_stabilised_log_slope"] == stabilised
    assert ev["frozen_pass_text_met"] == (linear and stabilised)
    assert ev["frozen_pass_text_met"] is False
    assert ev["frozen_outcome_if_run"] == "FAIL"


# ---- mutation tests -------------------------------------------------------------------------
@pytest.mark.parametrize("headline", HEADLINES)
def test_each_headline_number_is_moved_by_some_mutation(headline):
    data = _results()
    with mp.workdps(DPS):
        base = mp.mpf(data["headline_base"][headline])
        moved = max(abs(mp.mpf(m[headline]) - base) / abs(base) for m in data["mutations"].values())
        assert moved > MUT_MOVE, headline


# ---- fresh recomputation --------------------------------------------------------------------
def test_fresh_recomputation_of_threshold_same_channel_matches_results():
    with mp.workdps(DPS):
        fresh = cc.S_values(mp.mpf("1e-3"))["same"]
        stored = mp.mpf(_th("1e-3")["S_same"])
        assert abs(fresh - stored) <= mp.mpf("1e-25") * abs(stored)


def test_fresh_recomputation_of_high_energy_opposite_channel_matches_results():
    with mp.workdps(cc.DPS_UV):
        fresh = cc.S_values(cc._uv_beta("1e4"))["opp"]
        stored = mp.mpf(_uv("1e4")["S_opp"])
        assert abs(fresh - stored) <= mp.mpf("1e-20") * abs(stored)


# ---- hygiene --------------------------------------------------------------------------------
def test_banned_token_absent_from_new_files():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        assert BANNED not in _read_text(os.path.join(HERE, name)).lower(), name
