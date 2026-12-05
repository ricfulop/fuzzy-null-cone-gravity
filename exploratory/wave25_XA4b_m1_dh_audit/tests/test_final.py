import copy
import glob
import json
import os
import shutil
import sys

import pytest

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import final_verdict as FV  # noqa: E402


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


def test_handoff_recompute_and_verdict():
    h = load("handoff.json")
    assert FV.run() == h
    assert h["verdict"] == "AUDITED_FIRST_PRINCIPLES_DERIVATION" and h["p5_w_exact"] is True
    assert h["grades"] == {"P0": "VERIFIED_PASS", "P1": "VERIFIED_PASS", "P2": "VERIFIED_PASS",
                           "P3": "VERIFIED_PASS", "P4": "AMENDED", "P5": "VERIFIED_PASS"}
    assert h["w_boson_alpha_over_pi_mW2"]["bds08_mostly_plus_L_MP"] == {
        "RF2": "xi_H/48 + 3/32", "RicFF": "-41/120", "RiemFF": "-1/240", "divF2": "-37/240"}
    assert FV.verify(h) == []


def test_handoff_tamper_caught(tmp_path):
    h = load("handoff.json")
    for name in h["result_sha256"]:
        shutil.copy(os.path.join(HERE, name), tmp_path / name)
    assert FV.verify(h, str(tmp_path)) == []
    for name in h["result_sha256"]:
        p = tmp_path / name
        orig = p.read_bytes()
        p.write_bytes(orig + b"\n")
        assert FV.verify(h, str(tmp_path)) == [name]
        p.write_bytes(orig)


def test_grade_mutation_changes_verdict(monkeypatch):
    real = FV.load

    def fake(name):
        d = copy.deepcopy(real(name))
        if name == "p5_a6_results.json":
            d["w_matches_claim"]["RiemFF"] = False
        return d
    monkeypatch.setattr(FV, "load", fake)
    assert FV.run()["verdict"] == "REJECTED"
