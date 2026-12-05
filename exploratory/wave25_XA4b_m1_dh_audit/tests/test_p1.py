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
import p1_operator_content  # noqa: E402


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


def test_p1_recompute_matches_committed():
    assert p1_operator_content.run() == load("p1_results.json")


def test_p1_values():
    r = load("p1_results.json")
    assert r["grade"] == "VERIFIED_PASS" and r["a0_net_complex_dof_W"] == 3
    assert r["a4_gravity_C2_E4_R2_over_360"] == {"conformal_scalar": ["3", "-1", "0"], "dirac": ["18", "-11", "0"],
                                                 "maxwell": ["36", "-62", "0"]}
    assert r["qed_b_coefficients"] == {"complex_scalar": "1/3", "dirac": "4/3", "w_boson": "-7"}


def test_p1_independent_seed():
    r = p1_operator_content.run(seed=77)
    assert r["grade"] == "VERIFIED_PASS"


@pytest.mark.parametrize("kw", [{"vector_ric_scale": 2}, {"g_scale": sp.Rational(1, 2)}])
def test_p1_mutations_fail(kw):
    assert p1_operator_content.run(**kw)["grade"] == "MAJOR_DEFECT"
