import json
from pathlib import Path

import pytest

from control import chi_threshold, family_verdict, stretch, symmetric_tau

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="session", autouse=True)
def remove_bytecode():
    yield
    for path in HERE.rglob("*.pyc"):
        path.unlink()
    for path in sorted(HERE.rglob("__pycache__"), reverse=True):
        path.rmdir()


def test_frozen_controls():
    gate = json.loads((HERE / "design_gate.json").read_text())
    model = gate["controls"]["model_I"]
    kappa = model["kappa"]
    assert [round(symmetric_tau(q, kappa), 4) for q in model["chi"]] == [0.2746, 0.3934]
    assert round(chi_threshold(kappa), 1) == 1100.6
    assert stretch(-56, 4, 2) == "FAIL"
    assert stretch(-2000, 4, 2) == "PASS"
    assert stretch(None, 4, 2) == "OPEN"


def test_verdict_reachability_and_grade_mutation():
    row = {"eligible": True, "T1": stretch(-2000, 4, 2), "T3": "PASS"}
    assert family_verdict([row], "FAIL") == "REOPEN-CANDIDATE"
    row["T1"] = stretch(-56, 4, 2)
    assert family_verdict([row], "FAIL") == "NO-REOPEN"
    assert family_verdict([row], "PASS") == "REOPEN-POSSIBLE"
