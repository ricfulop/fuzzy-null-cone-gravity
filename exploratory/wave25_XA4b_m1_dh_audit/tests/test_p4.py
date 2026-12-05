import glob
import json
import os
import shutil
import sys

import pytest
import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import p4_bds08  # noqa: E402


@pytest.fixture(autouse=True)
def no_bytecode():
    yield
    for d in glob.glob(os.path.join(HERE, "**", "__pycache__"), recursive=True):
        shutil.rmtree(d, ignore_errors=True)


def load(name):
    def bad(x):
        raise ValueError(x)
    with open(os.path.join(HERE, name)) as fh:
        return json.loads(fh.read(), parse_constant=bad)


def test_p4_recompute_matches_committed():
    assert p4_bds08.run() == load("p4_results.json")


def test_p4_uniform_global_sign_and_grade():
    r = p4_bds08.run()
    assert r["grade"] == "VERIFIED_PASS"
    assert r["bds08_spinor_alpha_over_pi_m2"] == {"RF2": "1/144", "RicFF": "-13/360",
                                                   "RiemFF": "1/360", "divF2": "1/30"}
    assert r["w_in_bds08_sign"] == {"RF2": "xi_H/48 + 3/32", "RicFF": "-41/120",
                                    "RiemFF": "-1/240", "divF2": "-37/240"}


@pytest.mark.parametrize("key,val", [("RicFF", sp.Rational(13, 360)), ("RiemFF", sp.Rational(-1, 360))])
def test_p4_mutation_relative_sign_flip_fails(key, val):
    r = p4_bds08.run(spin_override={key: val})
    assert r["grade"] == "MAJOR_DEFECT"
    assert r["spinor_equals_minus_engine"][key] is False
