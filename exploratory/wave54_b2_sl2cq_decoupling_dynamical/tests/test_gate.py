import importlib.util
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location(
    "boundary_two_frozen_gate", Path(__file__).resolve().parents[1] / "verdict.py",
)
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)


def finite():
    return {
        "schema_version": 1,
        "metrics": {
            "classical_edge_identity": 5e-12, "terminal_commutator": 1e-8,
            "terminal_exchange": 1e-7, "terminal_resolvent_error": 1e-3,
            "finite_counterexample": 14.6, "matter_slope": -1.0,
        },
        "flags": dict.fromkeys(gate.FLAGS, False) | {
            "complete_finite_grid": True, "exact_matter_trace_checks": True,
        },
    }


def test_three_branches():
    evidence = finite()
    assert gate.classify(evidence) == "BOUNDARY2_PARTIALLY_SCOPED"
    evidence["flags"]["exact_limit_obstruction"] = True
    assert gate.classify(evidence) == "BOUNDARY2_OBSTRUCTED"
    evidence["flags"] = dict.fromkeys(gate.FLAGS, True) | {"exact_limit_obstruction": False}
    assert gate.classify(evidence) == "BOUNDARY2_INTERIOR_DECOUPLED"


@pytest.mark.parametrize("value", [-1, -0.01, 1e101, True, float("nan"), float("inf"), "0"])
def test_invalid_norm(value):
    evidence = finite()
    evidence["metrics"]["terminal_exchange"] = value
    with pytest.raises(ValueError):
        gate.classify(evidence)


@pytest.mark.parametrize("path", [(), ("metrics",), ("flags",)])
def test_extra_keys(path):
    evidence = finite()
    leaf = evidence if not path else evidence[path[0]]
    leaf["level_5"] = True
    with pytest.raises(ValueError):
        gate.classify(evidence)


@pytest.mark.parametrize("version", [0, 5, True, 1.0])
def test_version(version):
    evidence = finite()
    evidence["schema_version"] = version
    with pytest.raises(ValueError):
        gate.classify(evidence)


def test_incomplete_and_duplicate():
    evidence = finite()
    evidence["flags"]["complete_finite_grid"] = False
    with pytest.raises(ValueError):
        gate.classify(evidence)
    with pytest.raises(ValueError):
        gate.unique_object([("field", False), ("field", True)])
