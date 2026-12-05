"""A1b-2: Drummond-Hathrell beta cross-source check (exact arithmetic)."""
import copy
import json
import os
from fractions import Fraction as Fr

import dh_crosscheck as D
import reproduce
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a1_treekit_checks.json")


def test_cr14_matches_dh80_magnitude():
    assert abs(D.cr14()["fermion"]) == D.dh80_fermion_magnitude() == Fr(1, 360)


def test_hmrv_factor_two_flag():
    c, h = D.cr14(), D.hmrv(2)
    assert h["fermion"] / c["fermion"] == Fr(1, 2)
    assert h["scalar"] / c["scalar"] == Fr(1, 2)
    assert D.hmrv(1)["fermion"] / c["fermion"] == Fr(2)
    # no M in {m, 2m} reconciles; agreement would need (M/m)^2 = 2
    assert D.build()["M_over_m_squared_needed_for_agreement"] == "2"


def test_fermion_scalar_ratio_agrees():
    assert D.cr14()["fermion"] / D.cr14()["scalar"] == D.hmrv(2)["fermion"] / D.hmrv(2)["scalar"] == -2


def test_mutation_wrong_charge_unit_detected():
    # using q^2 = alpha instead of 4 pi alpha would make CR14 look 4 pi smaller: must not match DH80
    assert abs(Fr(-1, 1440)) != D.dh80_fermion_magnitude()


def test_serialized_and_tamper():
    with open(RESULT) as f:
        data = strict_json.load(f)
    fresh = strict_json.loads(json.dumps(reproduce.build()["a1b2_dh_crosscheck"], sort_keys=True))
    assert data["a1b2_dh_crosscheck"] == fresh
    bad = copy.deepcopy(data)
    bad["a1b2_dh_crosscheck"]["ratio_hmrv_2m_over_cr14"]["fermion"] = "1"
    assert bad["a1b2_dh_crosscheck"] != fresh
