"""Wave 25 Lane A, Unit 2, step U2-T2 tests (gate unit2_design_gate.json, commit f3b687e).

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_unit2_ward.py
Mutation tests build the amplitude with one diagram changed, in memory. Each must change the
amplitude and must be seen by the named Ward identity, and each must move the physical number.
"""
import functools
import hashlib
import json
import os
import re

import pytest
import sympy as sp

import unit2_ward_exact as uw

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, uw.RESULTS_FILE)
SHA = os.path.join(HERE, uw.SHA_FILE)
NEW_FILES = ["unit2_ward_exact.py", "test_unit2_ward.py", uw.RESULTS_FILE, uw.SHA_FILE]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
EXPECTED_PHYSICAL = {"sym": "153427968/5784025", "gen": "3682432/233289"}
POINTS = list(uw.KINEMATICS)

# (name, diagram weights, a_sum_sign, the Ward identity that must detect it)
MUT_CASES = [
    ("flip_A", {"A": -1}, 1, "photon_ward_pure_gauge_graviton"),
    ("flip_B", {"B": -1}, 1, "photon_ward_pure_gauge_graviton"),
    ("flip_C", {"C": -1}, 1, "photon_ward_pure_gauge_graviton"),
    ("double_C", {"C": 2}, 1, "photon_ward_pure_gauge_graviton"),
    ("flip_D", {"D": -1}, 1, "graviton_ward_xi_a"),
    ("drop_D", {"D": 0}, 1, "graviton_ward_xi_a"),
    ("A_momentum_sum_sign", {}, -1, "photon_ward_pure_gauge_graviton"),
]


def _strict_load(text):
    def bad(c):
        raise ValueError("non-RFC-8259 constant: " + c)
    return json.loads(text, parse_constant=bad)


def _mutate(raw, pattern, repl):
    """Apply a regex mutation and insist that it changed the text exactly once."""
    out, n = re.subn(pattern, repl, raw, count=1)
    assert n == 1 and out != raw, "mutation did not apply: " + pattern
    return out


@functools.lru_cache(maxsize=None)
def _results():
    return uw.build_results()


def _ward_rows(prefix):
    return [row for row in _results()["ward_checks"] if row["check"].startswith(prefix)]


def _config_for(detector, kin):
    """The (photon, graviton) polarisations of the Ward configuration named by a detector."""
    if detector == "photon_ward_pure_gauge_graviton":
        return kin["k1"], uw._pure_gauge(kin["k2"], uw.XI["xi_a"])
    if detector == "graviton_ward_xi_a":
        return uw.EPS1_PHYS, uw._pure_gauge(kin["k2"], uw.XI["xi_a"])
    raise KeyError(detector)


# ---- real tests ----------------------------------------------------------------

def test_T1_clifford_algebra_and_gamma_hermiticity():
    for m in range(4):
        for n in range(4):
            lhs = uw.GAMMA[m] * uw.GAMMA[n] + uw.GAMMA[n] * uw.GAMMA[m]
            rhs = 2 * (uw.METRIC[m] if m == n else 0) * sp.eye(4)
            assert lhs == rhs, (m, n)
    assert uw.GAMMA[0].H == uw.GAMMA[0]
    for i in (1, 2, 3):
        assert uw.GAMMA[i].H == -uw.GAMMA[i]


def test_T2_kinematics_polarisations_and_gauge_vectors():
    for point, kin in uw.KINEMATICS.items():
        uw._check_kinematics(point, kin)
    k2 = uw.KINEMATICS["sym"]["k2"]
    eps = uw.EPS2_PHYS
    assert sum(uw.METRIC[m] * eps[m][m] for m in range(4)) == 0  # traceless
    for mu in range(4):  # transverse: eps^{mu nu} k2_nu = 0
        assert sum(eps[mu][nu] * uw.METRIC[nu] * k2[nu] for nu in range(4)) == 0
    for name, xi in uw.XI.items():
        assert uw._dot(xi, k2) == 0, name


def test_T3_photon_ward_identity_is_exactly_zero_for_both_graviton_forms_and_points():
    rows = _ward_rows("photon_ward")
    assert len(rows) == 2 * len(POINTS)
    for row in rows:
        assert row["trace"] == "0" and row["zero"] is True, row


def test_T4_graviton_ward_identity_is_exactly_zero_for_every_gauge_mode_and_photon_and_point():
    rows = _ward_rows("graviton_ward")
    assert len(rows) == (len(uw.XI) + 1) * len(POINTS)  # gauge modes with eps1 = e1, plus eps1 = e2
    for row in rows:
        assert row["trace"] == "0" and row["zero"] is True, row


def test_T5_squared_amplitude_is_real_positive_and_anchored():
    phys = {row["point"]: row for row in _results()["physical_squared"]}
    for point in POINTS:
        assert phys[point]["real_and_positive"] is True, point
        assert phys[point]["trace"] == EXPECTED_PHYSICAL[point], point


def test_T6_verdict_is_PASS_and_every_mutation_is_detected():
    res = _results()
    assert res["verdict"] == {"U2-T2": "PASS"}
    assert len(res["mutations"]) == len(uw.MUTATIONS) * len(POINTS)
    assert all(m["detected"] for m in res["mutations"])


def test_T7_contact_term_drops_out_for_physical_graviton():
    proj = _results()["contact_projection_vanishes_for_physical_graviton"]
    assert all(proj[point] is True for point in POINTS)
    for point in POINTS:
        kin = uw.KINEMATICS[point]
        base = uw.squared(uw.amplitude(kin, kin["k1"], uw.EPS2_PHYS), kin)
        flipped = uw.squared(uw.amplitude(kin, kin["k1"], uw.EPS2_PHYS, weights={"C": -1}), kin)
        assert base == 0 and flipped == 0, point


def test_T8_without_D_the_graviton_identity_fails_so_D_is_needed():
    rows = _results()["diagnostics"]
    assert rows and all(row["nonzero"] is True for row in rows)


# ---- mutation tests: each must be detected ----------------------------------------

@pytest.mark.parametrize("point", POINTS)
@pytest.mark.parametrize("name, weights, a_sign, detector", MUT_CASES)
def test_M_mutation_changes_amplitude_and_is_seen_by_named_identity(name, weights, a_sign, detector, point):
    kin = uw.KINEMATICS[point]
    eps1, eps2 = _config_for(detector, kin)
    good = uw.amplitude(kin, eps1, eps2)
    bad = uw.amplitude(kin, eps1, eps2, weights=weights, a_sum_sign=a_sign)
    assert good != bad, name  # the mutation really changed the amplitude
    assert uw.squared(good, kin) == 0, name  # the unmutated identity holds
    assert uw.squared(bad, kin) != 0, name  # and the named identity sees the mutation


@pytest.mark.parametrize("point", POINTS)
@pytest.mark.parametrize("name, weights, a_sign, detector", MUT_CASES)
def test_M_mutation_moves_the_physical_number(name, weights, a_sign, detector, point):
    kin = uw.KINEMATICS[point]
    good = uw.squared(uw.amplitude(kin, uw.EPS1_PHYS, uw.EPS2_PHYS), kin)
    bad = uw.squared(uw.amplitude(kin, uw.EPS1_PHYS, uw.EPS2_PHYS, weights=weights, a_sum_sign=a_sign), kin)
    assert bad != good, name


def test_M_results_file_is_byte_identical_to_a_fresh_build():
    fresh = uw.dumps_strict(_results())
    with open(RESULTS, encoding="utf-8") as fh:
        assert fh.read() == fresh


def test_M_text_mutation_of_a_headline_number_is_detected():
    with open(RESULTS, encoding="utf-8") as fh:
        raw = fh.read()
    mutated = _mutate(raw, r'"trace": "153427968/5784025"', '"trace": "153427968/5784026"')
    assert mutated != raw
    assert mutated != uw.dumps_strict(_results())


# ---- hygiene -------------------------------------------------------------------

def test_H_results_and_sha_record_are_strict_rfc8259_json():
    for path in (RESULTS, SHA):
        with open(path, encoding="utf-8") as fh:
            _strict_load(fh.read())


def test_H_sha_record_matches_the_results_bytes():
    with open(RESULTS, "rb") as fh:
        data = fh.read()
    with open(SHA, encoding="utf-8") as fh:
        rec = _strict_load(fh.read())
    assert rec["file"] == uw.RESULTS_FILE
    assert rec["bytes"] == len(data)
    assert rec["sha256"] == hashlib.sha256(data).hexdigest()


def test_H_nan_is_rejected_by_the_strict_loader():
    with pytest.raises(ValueError):
        _strict_load('{"x": NaN}')


def test_H_banned_token_absent_from_new_files_and_names():
    for name in NEW_FILES:
        assert BANNED not in name.lower(), name
        with open(os.path.join(HERE, name), encoding="utf-8") as fh:
            assert BANNED not in fh.read().lower(), name
