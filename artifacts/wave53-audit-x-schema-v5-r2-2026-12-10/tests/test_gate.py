"""Tests for the frozen decision ordering."""
import importlib.util
from pathlib import Path

SPEC = importlib.util.spec_from_file_location(
    "frozen_audit_gate", Path(__file__).resolve().parents[1] / "verdict.py"
)
gate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(gate)


def test_frozen_decision_order():
    integrity = dict.fromkeys(gate.HARD_GATES, True)
    probes = dict.fromkeys(gate.PROBES, True)
    witness = {
        "invariant": "CROSS_BIND",
        "reproduced": True,
        "control_passed": True,
        "boundary": "documented validator",
    }
    assert gate.decide(integrity=integrity, probes=probes, findings=[]) == "CONFIRMED"
    assert gate.decide(integrity=integrity, probes={}, findings=[]) == "AMENDED"
    assert gate.decide(integrity=integrity, probes=probes, findings=[{}]) == "AMENDED"
    assert gate.decide(integrity=integrity, probes={}, findings=[witness]) == "REFUTED"
    assert gate.decide(integrity={}, probes=probes, findings=[witness]) == "INVALID"
