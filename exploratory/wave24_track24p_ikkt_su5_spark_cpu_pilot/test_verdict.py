# Derived from 6a991340:exploratory/wave24_track24o_ikkt_su5_readiness_pilot/test_verdict.py
"""Reachability and live perturbations for the frozen reducer."""
import json
from pathlib import Path

import pytest

from verdict import GATES, HARD, verdict

DESIGN = json.loads(Path(__file__).with_name("design_gate.json").read_text())


@pytest.mark.parametrize("outcome,changes", DESIGN["reachability"].items())
def test_reachability(outcome, changes):
    assert verdict(dict.fromkeys(GATES, "PASS") | changes) == outcome


@pytest.mark.parametrize("gate", GATES)
def test_live_grade_flip(gate):
    all_pass = dict.fromkeys(GATES, "PASS")
    assert verdict(all_pass) == "SU5-READY"
    expected = "INCOMPLETE" if gate in HARD else "SU5-MARGINAL"
    assert verdict(all_pass | {gate: "FAIL"}) == expected


def test_low_phase_requires_dynamics_evidence():
    grades = dict.fromkeys(GATES, "PASS") | {"phase": "SEVERE"}
    assert verdict(grades) == "SU5-NO-GO"
    assert verdict(grades | {"dynamics": "OPEN"}) == "INCOMPLETE"
