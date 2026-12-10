import runpy
from pathlib import Path

import pytest

gate = runpy.run_path(str(Path(__file__).resolve().parents[1] / "verdict.py"))
reduce = gate["reduce"]


def evidence(complete, *findings):
    return {
        "completion": dict.fromkeys(gate["DESIGN"]["mandatory"], complete),
        "findings": list(findings),
    }


def test_confirmation_requires_complete_audit():
    assert reduce(evidence(False))["verdict"] == "INCOMPLETE"
    assert reduce(evidence(True))["verdict"] == "CONFIRMED"


def test_refutation_and_amendment_are_distinct_from_completeness():
    amendment = {"id": "receipt", "grade": "amendment", "evidence": "result.json"}
    counterexample = {
        "id": "physical_integrality", "grade": "refutation", "evidence": "exact.json"
    }
    assert reduce(evidence(False, amendment))["verdict"] == "AMENDED"
    result = reduce(evidence(False, amendment, counterexample))
    assert result["verdict"] == "REFUTED"
    assert not result["complete"]


def test_refutation_requires_registered_predicate():
    witness = {"id": "receipt", "grade": "refutation", "evidence": "result.json"}
    with pytest.raises(ValueError, match="unregistered"):
        reduce(evidence(True, witness))


def test_duplicate_and_integer_fields_fail_closed():
    witness = {"id": "receipt", "grade": "amendment", "evidence": "result.json"}
    with pytest.raises(ValueError, match="duplicate"):
        reduce(evidence(True, witness, witness))
    with pytest.raises(ValueError, match="booleans"):
        reduce(evidence(1))
