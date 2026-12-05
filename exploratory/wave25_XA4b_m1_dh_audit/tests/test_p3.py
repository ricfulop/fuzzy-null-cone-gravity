import glob
import json
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import p3_term_audit  # noqa: E402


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


def test_p3_recompute_matches_committed():
    assert p3_term_audit.run() == load("p3_results.json")


def test_p3_values():
    r = load("p3_results.json")
    assert r["grade"] == "VERIFIED_PASS" and r["beta_W_xi_H_independent"]
    assert r["w_raw_360a6_RF2_RicFF_RiemFF_divF2"] == ["30*xi_H + 135", "-492", "-6", "-222"]
    assert r["beta_weyl_L_E_alpha_over_pi_m2"] == {"complex_scalar": "1/720", "dirac": "-1/360", "w_boson": "1/240"}


def test_p3_mutation_wrong_target_item_fails():
    bad = {k: dict(v) for k, v in p3_term_audit.TARGET_ITEMS.items()}
    bad["vector"]["E3"] = (0, -360, 0)
    r = p3_term_audit.run(nsamp=4, target_items=bad)
    assert r["grade"] == "MAJOR_DEFECT" and r["items_match_target"]["vector"]["E3"] is False
