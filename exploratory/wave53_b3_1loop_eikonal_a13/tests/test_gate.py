import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verdict import DESIGN, OBSTRUCTED, PARTIAL, RESOLVED, classify


def complete():
    loop = dict.fromkeys(DESIGN["loop"]["required"], True)
    loop.update(anchor_count=220, nodes=[1344, 5088], resolved_anchors=220,
                resolved_negative_delays=0, resolved_optical_failures=0)
    return dict(loop=loop, shapiro_subtracted_causality=True, species_threshold_map=True,
                disk=dict(energies=[64, 100, 250, 625], both_contours=True,
                          worst_mesh_drift=5e-11))


def test_complete_evidence_resolves():
    assert classify(complete()) == RESOLVED


@pytest.mark.parametrize("field", DESIGN["loop"]["required"])
def test_missing_loop_input_is_partial(field):
    packet = complete()
    del packet["loop"][field]
    assert classify(packet) == PARTIAL


@pytest.mark.parametrize("field", ["resolved_negative_delays", "resolved_optical_failures"])
def test_resolved_physical_failure(field):
    packet = complete()
    packet["loop"][field] = 1
    assert classify(packet) == OBSTRUCTED


def test_toy_failure_does_not_decide_physics():
    assert classify({"loop": {"resolved_negative_delays": 52}}) == PARTIAL


def test_certified_tree_obstruction():
    assert classify({"certified_tree_order_optical_obstruction": True}) == OBSTRUCTED


def test_strict_disk_tolerance():
    packet = complete()
    packet["disk"]["worst_mesh_drift"] = 1e-10
    assert classify(packet) == PARTIAL


def test_unknown_is_partial():
    assert classify({}) == PARTIAL
