"""A1b-1: Euler-Heisenberg -> HMRV (g2, f2) map, factor-16 resolution, graviton-pole cross-check."""
import copy
import os
from fractions import Fraction as Fr

import mpmath as mp

import eh_map
import reproduce
import strict_json  # noqa: E402  (src on sys.path via conftest)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULT = os.path.join(HERE, "results", "a1_treekit_checks.json")


def test_eh_coefficients_exact():
    eh = eh_map.eh_alpha12()
    assert eh["spinor"] == (Fr(1, 90), Fr(7, 360))
    assert eh["scalar"] == (Fr(7, 1440), Fr(1, 1440))


def test_hmrv_table3_and_eq360_agree_with_M_equal_2m():
    d = eh_map.build()
    # Table 3 (units alpha^2/m^4) and eqs. (3.60)/(3.61) (units alpha^2/M^4, M = 2m)
    assert (d["spinor"]["g2_units_alpha2_over_m4"], d["spinor"]["f2_units_alpha2_over_m4"]) == ("11/45", "-1/15")
    assert (d["scalar"]["g2_units_alpha2_over_m4"], d["scalar"]["f2_units_alpha2_over_m4"]) == ("2/45", "1/30")
    assert (d["spinor"]["ghat2_units_alpha2_over_M4_M_eq_2m"], d["spinor"]["fhat2_units_alpha2_over_M4_M_eq_2m"]) == ("176/45", "-16/15")
    assert (d["scalar"]["ghat2_units_alpha2_over_M4_M_eq_2m"], d["scalar"]["fhat2_units_alpha2_over_M4_M_eq_2m"]) == ("32/45", "8/15")


def test_feynman_forward_map_independent():
    mp.mp.dps = 40  # D86: the 1e-30 tolerance needs >= 35 digits; previously inherited from an earlier test's dps
    for name, (a1, a2) in eh_map.eh_alpha12().items():
        g_pp, g_pm, f2 = eh_map.hmrv_map(mp.mpf(a1.numerator) / a1.denominator, mp.mpf(a2.numerator) / a2.denominator)
        gx = mp.mpf(8 * (a1 + a2).numerator) / (a1 + a2).denominator
        fx = mp.mpf(8 * (a1 - a2).numerator) / (a1 - a2).denominator
        assert abs(g_pp - gx) < 1e-30 and abs(g_pm - gx) < 1e-30
        assert abs(f2 - fx) < 1e-30


def test_mutation_swapped_operators_break_map():
    g_pp, _, f2 = eh_map.hmrv_map(mp.mpf(7) / 360, mp.mpf(1) / 90)  # alpha1 <-> alpha2
    assert abs(g_pp - 8 * (1 / 90 + 7 / 360)) < 1e-12  # g2 is symmetric ...
    assert abs(f2 - 8 * (1 / 90 - 7 / 360)) > 0.1  # ... but f2 flips sign: detected


def test_graviton_pole_normalisation_matches_hmrv():
    assert abs(eh_map.graviton_pole_crosscheck() - 1.0) < 1e-25
    assert abs(eh_map.graviton_pole_crosscheck("2.1") - 1.0) < 1e-25


def test_serialized_and_tamper():
    with open(RESULT) as f:
        data = strict_json.load(f)
    fresh = strict_json.loads(strict_json.dumps(reproduce.build()["a1b_eh_control"], sort_keys=True))
    assert data["a1b_eh_control"] == fresh
    bad = copy.deepcopy(data)
    bad["a1b_eh_control"]["spinor"]["ghat2_units_alpha2_over_M4_M_eq_2m"] = "11/45"
    assert bad["a1b_eh_control"] != fresh
