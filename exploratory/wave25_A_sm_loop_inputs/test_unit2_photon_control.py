"""Wave 25 Lane A, Unit 2, task U2-T1 tests (gate unit2_design_gate.json, commit f3b687e).

Run from this folder:
  python3 -I -B -m pytest -p no:cacheprovider -W error -q test_unit2_photon_control.py

The control is the optical-theorem phase-space integral of the explicit-matrix squared amplitude,
compared with s sigma_BW from spectrum_defs.bw_sigma_hat. Mutation tests change one ingredient in
memory; each must be caught by the detector named for it. The swapped-propagator mutation leaves
the integrated control unchanged, so only the photon Ward identity catches it. The test asserts
that blind spot, so the control is not read as a test of the diagram pairing.
"""
import functools
import hashlib
import json
import os

import mpmath as mp
import pytest

import unit2_photon_control as up

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, up.RESULTS_FILE)
SHA = os.path.join(HERE, up.SHA_FILE)
GATE = os.path.join(HERE, up.GATE_FILE)
NEW_FILES = ["unit2_photon_control.py", "test_unit2_photon_control.py", up.RESULTS_FILE, up.SHA_FILE]
BANNED = chr(111) + chr(114) + chr(120)  # built at run time, never written literally
GATE_TOL = mp.mpf(up.GATE_TOL)
WARD_TOL = mp.mpf(up.WARD_TOL)
MUT_R = ("4.5", "10")
MUT_WARD_POINT = ("4.5", "0.3")

# name, flag overrides, detectors that must fire
MUT_CASES = [
    ("avg_den_2", {"avg_den": 2}, {"control"}),
    ("beta_missing_in_phase_space", {"beta_power": 0}, {"control"}),
    ("flux_s_instead_of_2s", {"flux_over_s": 1}, {"control"}),
    ("single_polarisation_pair", {"pol_pairs": ((0, 0),)}, {"control"}),
    ("drop_diagram_B", {"drop_B": True}, {"control", "ward"}),
    ("swapped_propagator_momenta", {"swap": True}, {"ward"}),
    ("mass_sign_in_numerator", {"mass_sign": -1}, {"control", "ward"}),
]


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


def _sha256(path):
    return hashlib.sha256(_read_bytes(path)).hexdigest()


def _flags(override):
    flags = dict(up.DEFAULT_FLAGS)
    flags.update(override)
    return flags


def _control_relative(r, flags):
    value, _ = up.im_over_alpha2(r, "A", flags)
    ref = up.reference_over_alpha2(r)
    with mp.workdps(up.DPS):
        return abs(value - ref) / abs(ref)


@functools.lru_cache(maxsize=None)
def _results_json():
    return _strict_load(_read_text(RESULTS))


@functools.lru_cache(maxsize=None)
def _fresh_point(r):
    return up.point_result(r)


# ---- real tests ------------------------------------------------------------------
def test_clifford_algebra_is_exact():
    assert up.clifford_residual() <= mp.mpf("1e-25")


def test_on_shell_and_momentum_conservation():
    with mp.workdps(up.DPS):
        for r, c in (("4.5", "0.3"), ("1e4", "-0.9")):
            rr, cc = mp.mpf(r), mp.mpf(c)
            kin = up.kinematics(rr, cc)
            assert abs(up.dot(kin["p1"], kin["p1"]) - 1) < mp.mpf("1e-30")
            assert abs(up.dot(kin["p2"], kin["p2"]) - 1) < mp.mpf("1e-30")
            assert abs(up.dot(kin["k1"], kin["k1"])) < mp.mpf("1e-30")
            assert abs(up.dot(kin["k2"], kin["k2"])) < mp.mpf("1e-30")
            assert abs(up.dot(kin["k1"], kin["k2"]) - rr / 2) < mp.mpf("1e-30")
            for mu in range(4):
                total = kin["p1"][mu] + kin["p2"][mu] - kin["k1"][mu] - kin["k2"][mu]
                assert abs(total) < mp.mpf("1e-30")


def test_squared_amplitude_is_real():
    with mp.workdps(up.DPS):
        kin = up.kinematics(mp.mpf("10"), mp.mpf("0.4"))
        for e1 in up.POL:
            for e2 in up.POL:
                value = up.squared(kin, e1, e2)
                assert abs(mp.im(value)) <= mp.mpf("1e-30") * max(1, abs(value))


def test_trace_equals_textbook_bracket():
    algebra = up.algebra_checks()
    assert algebra["pass"] is True
    assert mp.mpf(algebra["max_relative_deviation_trace_vs_textbook"]) <= mp.mpf(up.ALGEBRA_TOL)


def test_photon_ward_identity_holds():
    ward = up.ward_checks()
    assert ward["pass"] is True
    for row in ward["points"]:
        assert mp.mpf(row["relative_residual"]) <= WARD_TOL


def test_reference_helper_matches_closed_form():
    for r in up.R_POINTS:
        ref = up.reference_over_alpha2(r)
        closed = up.bw_closed_form_over_alpha2(r)
        with mp.workdps(up.REF_DPS):
            assert abs(ref - closed) / abs(closed) < mp.mpf("1e-40")


def test_control_points_within_gate_in_results():
    data = _results_json()
    assert [p["r_s_over_m2"] for p in data["points"]] == list(up.R_POINTS)
    for p in data["points"]:
        assert p["pass"] is True
        for key in ("relative_error_method_A", "relative_error_method_B", "relative_difference_A_vs_B"):
            assert mp.mpf(p[key]) <= GATE_TOL, (p["r_s_over_m2"], key)
    assert data["verdict"]["U2-T1"] == "PASS"


@pytest.mark.parametrize("r", up.R_POINTS)
def test_fresh_recomputation_matches_results(r):
    fresh = _fresh_point(r)
    stored = next(p for p in _results_json()["points"] if p["r_s_over_m2"] == r)
    assert fresh["pass"] is True
    with mp.workdps(up.DPS):
        a = mp.mpf(fresh["Im_M_over_alpha2_method_A"])
        b = mp.mpf(stored["Im_M_over_alpha2_method_A"])
        assert abs(a - b) / abs(b) <= mp.mpf("1e-28")
        ref = up.reference_over_alpha2(r)
        assert abs(a - ref) / abs(ref) <= GATE_TOL


def test_gate_file_pinned_and_unchanged():
    data = _results_json()
    assert _sha256(GATE) == data["gate"]["sha256"]
    gate = _strict_load(_read_text(GATE))
    assert gate["status"] == "FROZEN_BEFORE_COMPUTATION"
    task = next(t for t in gate["tasks"] if t["id"] == "U2-T1")
    assert task["pass"] == data["gate"]["pass_text"]
    assert task["fail"] == data["gate"]["fail_text"]
    assert data["gate"]["tolerance_relative"] == "1e-8"


def test_results_are_strict_rfc8259_and_canonical():
    text = _read_text(RESULTS)
    data = _strict_load(text)
    assert data["schema"] == up.SCHEMA
    assert text == up.dumps_strict(data)
    assert data["verdict"]["U2-T1"] == "PASS"


def test_sha_record_matches_results_file():
    record = _strict_load(_read_text(SHA))
    data = _read_bytes(RESULTS)
    assert record["schema"] == up.SHA_SCHEMA
    assert record["file"] == up.RESULTS_FILE
    assert record["bytes"] == len(data)
    assert record["sha256"] == hashlib.sha256(data).hexdigest()


def test_banned_token_absent_from_deliverables():
    for name in NEW_FILES:
        assert BANNED not in name.lower()
        assert BANNED not in _read_text(os.path.join(HERE, name)).lower(), name


# ---- mutation tests --------------------------------------------------------------
@pytest.mark.parametrize("name, override, detectors", MUT_CASES, ids=[c[0] for c in MUT_CASES])
def test_mutation_is_caught_by_named_detector(name, override, detectors):
    flags = _flags(override)
    assert flags != up.DEFAULT_FLAGS, "the mutation must change the flags"
    if "control" in detectors:
        for r in MUT_R:
            assert _control_relative(r, flags) > GATE_TOL, (name, r)
    if "ward" in detectors:
        assert up.ward_residual(*MUT_WARD_POINT, flags) > WARD_TOL, name
    if detectors == {"ward"}:
        # Blind spot, asserted on purpose: the integrated control does not move.
        for r in MUT_R:
            assert _control_relative(r, flags) <= GATE_TOL, (name, r)


def test_reference_factor_two_is_caught():
    value, _ = up.im_over_alpha2("4.5", "A")
    ref = up.reference_over_alpha2("4.5")
    with mp.workdps(up.DPS):
        assert abs(value - ref / 2) / abs(ref / 2) > GATE_TOL
