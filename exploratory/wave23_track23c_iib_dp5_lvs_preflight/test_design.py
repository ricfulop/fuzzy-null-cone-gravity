import copy
import json
from pathlib import Path

import pytest

from geometry_calc import classify, textbook_control

GATE = json.loads(Path(__file__).with_name("design_gate.json").read_text())


def test_quintic_pass():
    assert textbook_control(GATE["reachability"]["quintic"]) == ("PASS", ((1, 101), 5))


def test_wrong_quintic_fails():
    bad = copy.deepcopy(GATE["reachability"]["quintic"])
    bad["equation_degrees"][0][0] = 4
    assert textbook_control(bad) == ("FAIL", None)


@pytest.mark.parametrize("gate", GATE["checks"])
def test_classifier_reachability(gate):
    synthetic_packets = {
        "geometry_orientifold": [True, True, True, True, True],
        "tadpole": [True, True, 40 == 40, 40 >= 0],
        "freed_witten": [True, True, True, True, True],
        "e3": [True, (0, 0) == (0, 0), (0, 0) == (0, 0)],
        "odd_lattice": [True, True, True],
        "solver": [18 == 18, 1e-10 < 1e-8, 0.0 < 0.006, 0.1 < 0.5, 0.1 > 0, True],
    }
    packet = synthetic_packets[gate]
    assert classify(packet) == "PASS"
    assert classify(packet[:-1] + [None]) == "OPEN"
    assert classify(packet[:-1] + [False]) == "FAIL"
