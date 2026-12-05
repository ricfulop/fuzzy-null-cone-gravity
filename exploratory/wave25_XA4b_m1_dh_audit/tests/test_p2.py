import glob
import json
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import p2_pi_prime  # noqa: E402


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


def test_p2_recompute_matches_committed():
    assert p2_pi_prime.run() == load("p2_results.json")


def test_p2_values_and_grade():
    r = load("p2_results.json")
    assert r["grade"] == "VERIFIED_PASS"
    assert r["c_divF2_alpha_over_pi_m2"] == {"complex_scalar": "-1/240", "dirac": "-1/30", "w_boson_Rxi1": "37/240"}
    assert r["pi_prime_E_alpha_over_pi_m2"]["w_boson_Rxi1"] == "37/120"


@pytest.mark.parametrize("kw", [{"spin_scale": 0}, {"spin_scale": 2}, {"ghosts": 0}])
def test_p2_mutations_fail(kw):
    assert p2_pi_prime.run(**kw)["grade"] == "MAJOR_DEFECT"
