"""Wave 25 Lane A, Unit 2: checks for the proposed U2-T3 gate-amendment record (proposal only).

The record is checked against the frozen gate (read only), the pinned claim-check results, and the closed forms
posted by pumice (board #1237). Every number in the record is checked against the closed forms, and each
record number has a mutation control.

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_u2t3_gate_amendment.py
"""
import copy
import hashlib
import json
import os
from fractions import Fraction

import mpmath as mp
import pytest

import build_u2t3_gate_amendment as bg

HERE = os.path.dirname(os.path.abspath(__file__))
RECORD = os.path.join(HERE, bg.RECORD_FILE)
GATE = os.path.join(HERE, bg.GATE_FILE)
RESULTS = os.path.join(HERE, bg.RESULTS_FILE)
GATE_SHA = "a554642a5cc1336ce7fe5c389618888a048fd7b311dd0ea07272a194663ea9e0"
RESULTS_SHA = "3a6ed644cf40bdf079ac824129aba697fcd073e23d411bb20d775aefb2a47a60"
NEW_FILES = ["build_u2t3_gate_amendment.py", "test_u2t3_gate_amendment.py", bg.RECORD_FILE]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
DPS = 80
REL_STORED = mp.mpf("1e-25")  # stored values are 30 digits; the closed forms agree to about 3e-30
TOL_COEF = mp.mpf("1e-10")  # threshold corrections are O(beta^2), about 1e-13 at beta = 1e-6
TOL_EXP = mp.mpf("1e-9")
TOL_UV = mp.mpf("1e-27")  # at r = 1e30 the corrections are about 3e-28
TOL_SUB = mp.mpf("1e-20")  # at r = 1e12 the remainder is O(ln r / r^2), about 2e-22
BETA_SMALL = mp.mpf("1e-6")
R_UV = mp.mpf("1e30")
R_SUB = mp.mpf("1e12")
BETA_COEF = mp.mpf("1e-4")  # the threshold coefficients are stated at this beta (relative tolerance below)
REL_COEF = mp.mpf("1e-6")
R_ABS = mp.mpf("1e8")  # the absolute high-energy check of version 2 (#1625)
R_RAW = mp.mpf("1e6")  # the raw errors recorded in version 2
ABS_TOL = mp.mpf("1e-6")
TOL_RAW = mp.mpf("1e-5")  # record values carry six significant digits
SCOPE_TEST_FILE = "test_u2t3_cd_identity.py"


def _strict_load(text):
    def bad(c):
        raise ValueError("non-RFC-8259 constant: " + c)

    return json.loads(text, parse_constant=bad)


def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def _record_text():
    with open(RECORD, "r", encoding="utf-8") as fh:
        return fh.read()


def _record():
    return _strict_load(_record_text())


def _stored():
    return _strict_load(_read_bytes(RESULTS).decode("utf-8"))


def _th(beta_text):
    return next(row for row in _stored()["threshold"] if row["beta"] == beta_text)


def _q(s):
    f = Fraction(s)
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def closed(b):
    """Pumice's closed forms (board #1237), returned as (S_same, S_opp, S_avg)."""
    L = mp.log((1 + b) / (1 - b))
    i1 = ((1 + b ** 2) ** 2 * L - 2 * b * (1 + b ** 2)) / 16
    i3 = (b ** 4 + 2 * b ** 2 - 11) * L / 16 + b * (33 - 28 * b ** 2 + 3 * b ** 4) / (24 * (1 - b ** 2))
    f = 2 * (1 - b ** 2)  # S = 8 I / r with r = 4 / (1 - b^2)
    s_same = f * i1
    s_opp = f * i3
    return s_same, s_opp, (s_same + s_opp) / 2


def closed_at_r(r):
    return closed(mp.sqrt(1 - 4 / r))


def record_problems(rec):
    """Every number in the record against the closed forms. An empty list means consistent."""
    problems = []
    by_id = {f["id"]: f["computed"] for f in rec["findings"] if "computed" in f}
    f1 = by_id["F1"]
    f2 = by_id["F2"]
    with mp.workdps(DPS):
        beta = BETA_SMALL
        same, opp, avg = closed(beta)
        refs = {"same": same / beta ** 3, "opp": opp / beta ** 5, "avg": avg / beta ** 3}
        for key, ref in refs.items():
            if abs(ref - _q(f1[key]["coefficient"])) > TOL_COEF:
                problems.append("F1 %s coefficient" % key)
        if _q(f1["linear_term"]) != 0:
            problems.append("F1 linear term not zero in the record")
        if abs(avg / beta) > TOL_COEF:
            problems.append("F1 linear term present in the closed form")
        lo = closed(mp.mpf("1e-6"))
        hi = closed(mp.mpf("1e-7"))
        for idx, key in enumerate(("same", "opp", "avg")):
            expo = mp.log(lo[idx] / hi[idx]) / mp.log(10)
            if abs(expo - _q(f1[key]["exponent"])) > TOL_EXP:
                problems.append("F1 %s exponent" % key)
        us, uo, ua = closed_at_r(R_UV)
        for key, val in (("same", us), ("opp", uo), ("avg", ua)):
            if abs(val - _q(f2["leading"][key])) > TOL_UV:
                problems.append("F2 %s leading" % key)
        ln_r = mp.log(R_SUB)
        ss, so, sa = closed_at_r(R_SUB)
        for key, val in (("same", ss), ("opp", so), ("avg", sa)):
            sub = f2["subleading_numerator_over_r"][key]
            expect = _q(f2["leading"][key]) + (_q(sub["ln_r"]) * ln_r + _q(sub["const"])) / R_SUB
            if abs(val - expect) > TOL_SUB:
                problems.append("F2 %s subleading" % key)
        raw = f2["raw_error_at_r1e6"]
        us1, uo1, ua1 = closed_at_r(R_RAW)
        for key, ref in (("same", abs(us1)), ("opp", abs(uo1 - mp.mpf(2) / 3)), ("avg", abs(ua1 - mp.mpf(1) / 3))):
            if abs(ref - _q(raw[key])) > TOL_RAW * ref:
                problems.append("F2 raw error at r = 1e6, %s" % key)
        dev = f2["deviation_at_r1e8"]
        us8, uo8, ua8 = closed_at_r(R_ABS)
        for key, ref in (("same", abs(us8)), ("opp", abs(uo8 - mp.mpf(2) / 3)), ("avg", abs(ua8 - mp.mpf(1) / 3))):
            if abs(ref - _q(dev[key])) > TOL_RAW * ref:
                problems.append("F2 deviation at r = 1e8, %s" % key)
            if ref > ABS_TOL:
                problems.append("F2 deviation at r = 1e8 above the absolute tolerance, %s" % key)
    return problems


def stored_problems():
    """Stored claim-check values against the closed forms at every threshold and UV point."""
    problems = []
    data = _stored()
    with mp.workdps(DPS):
        for row in data["threshold"]:
            cs, co, ca = closed(mp.mpf(row["beta"]))
            for key, ref in (("S_same", cs), ("S_opp", co), ("S_avg", ca)):
                if abs(mp.mpf(row[key]) - ref) > REL_STORED * abs(ref):
                    problems.append("threshold %s %s" % (row["beta"], key))
        for row in data["uv"]:
            cs, co, ca = closed_at_r(mp.mpf(row["r"]))
            for key, ref in (("S_same", cs), ("S_opp", co), ("S_avg", ca)):
                if abs(mp.mpf(row[key]) - ref) > REL_STORED * abs(ref):
                    problems.append("uv %s %s" % (row["r"], key))
    return problems


# ---- record integrity -----------------------------------------------------------------------
def test_record_is_strict_rfc8259_and_canonical():
    text = _record_text()
    data = _strict_load(text)
    assert data["schema"] == bg.SCHEMA
    assert text == bg.dumps_strict(data)


def test_record_is_proposal_only():
    rec = _record()
    assert rec["status"] == "PROPOSED_NOT_APPLIED"
    assert [s["role"] for s in rec["sign_off"]] == ["boron", "pumice", "Director"]
    assert [s["status"] for s in rec["sign_off"]] == ["PENDING", "PENDING", "PENDING"]


def test_gate_and_results_are_pinned():
    rec = _record()
    assert hashlib.sha256(_read_bytes(GATE)).hexdigest() == GATE_SHA
    assert rec["frozen_gate"]["sha256"] == GATE_SHA
    assert hashlib.sha256(_read_bytes(RESULTS)).hexdigest() == RESULTS_SHA
    assert rec["evidence"]["claim_check"]["results_sha256"] == RESULTS_SHA


def test_frozen_texts_are_quoted_verbatim_and_gate_unedited():
    rec = _record()
    gate = _strict_load(_read_bytes(GATE).decode("utf-8"))
    task = next(t for t in gate["tasks"] if t["id"] == "U2-T3")
    assert gate["status"] == "FROZEN_BEFORE_COMPUTATION"
    assert rec["frozen_gate"]["status"] == "FROZEN_BEFORE_COMPUTATION"
    assert rec["frozen_gate"]["pass_text"] == task["pass"]
    assert rec["frozen_gate"]["fail_text"] == task["fail"]
    assert rec["frozen_gate"]["edited_by_this_record"] is False


# ---- numbers ----------------------------------------------------------------------------------
def test_stored_claim_check_values_match_closed_forms():
    assert stored_problems() == []


def test_record_numbers_match_closed_forms():
    assert record_problems(_record()) == []


def test_closed_form_check_detects_a_wrong_coefficient():
    # control: an altered I_1 (b^5 coefficient 7/30 -> 8/30) must disagree with the stored threshold row
    with mp.workdps(DPS):
        b = mp.mpf("1e-3")
        cs, _, _ = closed(b)
        wrong = cs + 2 * (1 - b ** 2) * b ** 5 / 30
        stored = mp.mpf(_th("1e-3")["S_same"])
        assert abs(stored - cs) <= REL_STORED * abs(cs)
        assert abs(stored - wrong) > REL_STORED * abs(cs)


# (finding, key path, wrong value): each must be caught by record_problems
MUTATIONS = [
    ("F1", ("same", "coefficient"), "1/4"),
    ("F1", ("opp", "coefficient"), "8/16"),
    ("F1", ("avg", "coefficient"), "1/5"),
    ("F1", ("same", "exponent"), "2"),
    ("F1", ("opp", "exponent"), "4"),
    ("F1", ("linear_term",), "1"),
    ("F2", ("leading", "same"), "1/1000"),
    ("F2", ("leading", "opp"), "0.6667"),
    ("F2", ("leading", "avg"), "0.3333"),
    ("F2", ("subleading_numerator_over_r", "same", "const"), "-1"),
    ("F2", ("subleading_numerator_over_r", "opp", "ln_r"), "-5"),
    ("F2", ("subleading_numerator_over_r", "avg", "ln_r"), "-2"),
    ("F2", ("deviation_at_r1e8", "same"), "3.5e-7"),
    ("F2", ("deviation_at_r1e8", "opp"), "6.8e-7"),
    ("F2", ("deviation_at_r1e8", "avg"), "1.6e-7"),
    ("F2", ("raw_error_at_r1e6", "same"), "2.5e-5"),
    ("F2", ("raw_error_at_r1e6", "opp"), "4.9e-5"),
    ("F2", ("raw_error_at_r1e6", "avg"), "1.2e-5"),
]


@pytest.mark.parametrize("fid, path, value", MUTATIONS)
def test_each_record_number_has_a_mutation_control(fid, path, value):
    rec = copy.deepcopy(_record())
    node = next(f for f in rec["findings"] if f["id"] == fid)["computed"]
    for key in path[:-1]:
        node = node[key]
    assert node[path[-1]] != value  # the mutation really changes the record
    node[path[-1]] = value
    assert record_problems(rec), (fid, path, value)


def test_pass_text_states_the_expansions_and_the_tolerances():
    text = bg.PROPOSED_PASS + " " + bg.PROPOSED_FAIL
    for piece in ("(2 ln r - 2)/r", "2/3 + (6 - 4 ln r)/r", "1/3 + (2 - ln r)/r", "O(ln r/r^2)", "r^-1 ln r",
                  "absolute", "1e-6", "r = 1e8", "beta = 1e-4"):
        assert piece in text, piece
    assert "relative order" not in text  # the version 1 phrasing, withdrawn in version 2 (#1625)


def test_pumice_sign_off_is_conditional_on_the_version_2_text():
    rec = _record()
    pumice = next(s for s in rec["sign_off"] if s["role"] == "pumice")
    assert pumice["status"] == "PENDING"
    assert "#1625" in pumice["note"]


def test_threshold_coefficients_hold_to_1e6_relative_at_beta_1e4():
    f1 = next(f for f in _record()["findings"] if f["id"] == "F1")["computed"]
    with mp.workdps(DPS):
        same, opp, avg = closed(BETA_COEF)
        refs = {"same": same / BETA_COEF ** 3, "opp": opp / BETA_COEF ** 5, "avg": avg / BETA_COEF ** 3}
        for key, ref in refs.items():
            want = _q(f1[key]["coefficient"])
            assert abs(ref - want) <= REL_COEF * abs(want), key


def test_high_energy_deviations_are_below_the_absolute_tolerance_at_r1e8():
    dev = next(f for f in _record()["findings"] if f["id"] == "F2")["computed"]["deviation_at_r1e8"]
    with mp.workdps(DPS):
        s_same, s_opp, s_avg = closed_at_r(R_ABS)
        devs = {"same": abs(s_same), "opp": abs(s_opp - mp.mpf(2) / 3), "avg": abs(s_avg - mp.mpf(1) / 3)}
        for key, val in devs.items():
            assert val <= ABS_TOL, key
            assert abs(val - _q(dev[key])) <= TOL_RAW * val, key


def test_raw_errors_at_r1e6_match_the_stored_values_and_exceed_the_tolerance():
    raw = next(f for f in _record()["findings"] if f["id"] == "F2")["computed"]["raw_error_at_r1e6"]
    stored = next(row for row in _stored()["uv"] if mp.mpf(row["r"]) == R_RAW)
    with mp.workdps(DPS):
        stored_raw = {
            "same": abs(mp.mpf(stored["S_same"])),
            "opp": abs(mp.mpf(stored["S_opp"]) - mp.mpf(2) / 3),
            "avg": abs(mp.mpf(stored["S_avg"]) - mp.mpf(1) / 3),
        }
        for key, val in stored_raw.items():
            assert abs(val - _q(raw[key])) <= TOL_RAW * val, key
            assert val > ABS_TOL, key  # r = 1e6 cannot carry the absolute check, hence r = 1e8


def test_cd_scope_is_stated_and_its_control_test_exists():
    rec = _record()
    tt = rec["evidence"]["tt_identity"]
    assert "k1 . eps = 0" in tt["statement"]
    assert "zeta . k2 = 0" in tt["scope"]
    with open(os.path.join(HERE, SCOPE_TEST_FILE), "r", encoding="utf-8") as fh:
        assert ("def " + tt["scope_test"] + "(") in fh.read()
    assert any("CM gauge" in text for text in rec["not_claimed"])


def test_revision_records_both_reviews():
    text = " ".join(_record()["revision"]["changes"])
    assert "#1625" in text and "#1612" in text


# ---- hygiene ----------------------------------------------------------------------------------
def test_banned_token_absent_from_new_files():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        assert BANNED not in _read_bytes(os.path.join(HERE, name)).decode("utf-8").lower(), name
