from copy import deepcopy
import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("audit_frozen_gate", Path(__file__).parents[1] / "verdict.py")
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def evidence():
    return {
        "coverage": dict.fromkeys(gate.DESIGN["coverage"], True),
        "repairs": dict.fromkeys(gate.DESIGN["counterfactuals"], gate.SOURCE),
        "registered_failures": [],
        "amendments": [],
    }


def test_all_labels():
    good = evidence()
    assert gate.evaluate(good) == gate.VERIFIED
    amended = deepcopy(good)
    amended["amendments"].append("Domain extension")
    assert gate.evaluate(amended) == gate.AMENDED
    refuted = deepcopy(good)
    refuted["registered_failures"].append("F2")
    refuted["repairs"]["F2"] = "OBSTRUCTED_HORIZON_5PT_R3"
    assert gate.evaluate(refuted) == gate.REFUTED
    assert gate.evaluate({}) == gate.INVALID


@pytest.mark.parametrize("key", gate.DESIGN["coverage"])
def test_missing_or_non_boolean_coverage_fails_closed(key):
    item = evidence()
    item["coverage"][key] = 1
    assert gate.evaluate(item) == gate.INVALID
    del item["coverage"][key]
    assert gate.evaluate(item) == gate.INVALID


def test_unchanged_source_must_corroborate_registered_failure():
    item = evidence()
    item["registered_failures"].append("F3")
    assert gate.evaluate(item) == gate.INVALID
    item = evidence()
    item["repairs"]["F0"] = "PARTIAL_HORIZON_5PT_R3"
    assert gate.evaluate(item) == gate.INVALID
