"""Pins for the AMD-08 ship's E-cosmo point output (9e75dfed), as swift-argon #3049 and lattice #3059 raised it.

evaluate_ecosmo_v2_point decides every verdict on exact Decimal, but echoes sum_eV and lightest_eV as binary64. The first
test pins the current behaviour: three near-edge controls get three different verdicts while sum_eV is the same float for
all three. The three strict xfails are the requirements behind #3027 and #3059: the echo must tell near-edge sums apart,
a positive sum must not echo as zero, and a finite sum must serialize under strict JSON. They stay open until the
AMD-09 output contract lands. Read-only; no runs, no spend.
"""

from __future__ import annotations

import importlib.util
import json
import sys
import types
from decimal import Decimal
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parent
PROBE_PATH = LANE / "verify_amd07_d29_b2_intake.py"
SHIP = "9e75dfed"
EDGE = Decimal("0.101")  # the NO survival edge at the ship
NEAR = Decimal("1e-24")


@pytest.fixture(scope="module")
def clf():
    spec = importlib.util.spec_from_file_location("probe_echo_ship_pins", PROBE_PATH)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    probe.MATRIX_COMMIT = SHIP
    sys.modules.setdefault("lean_check", types.ModuleType("lean_check"))
    return probe.load_source("classifier", "classifier.py")


def test_near_edge_controls_split_verdicts_but_share_one_binary64_sum(clf):
    below = clf.evaluate_ecosmo_v2_point("NO", EDGE - NEAR)
    edge = clf.evaluate_ecosmo_v2_point("NO", EDGE)
    above = clf.evaluate_ecosmo_v2_point("NO", EDGE + NEAR)
    assert [out["raw_ecosmo_v2_status"] for out in (below, edge, above)] == [
        "SURVIVES_OSC_LCDM",
        "UNRESOLVED_CONTACT",
        "UNRESOLVED_CONVENTION",
    ]
    assert below["sum_eV"] == edge["sum_eV"] == above["sum_eV"] == 0.101


@pytest.mark.xfail(
    strict=True,
    reason="GAP (#3027/#3059): sums 0.101 - 1e-24 and 0.101 + 1e-24 echo identically; an exact echo must tell them apart",
)
def test_gap_exact_sum_echo_tells_the_near_edge_controls_apart(clf):
    below = clf.evaluate_ecosmo_v2_point("NO", EDGE - NEAR)
    above = clf.evaluate_ecosmo_v2_point("NO", EDGE + NEAR)
    echo_below = {key: value for key, value in below.items() if "sum" in key}
    echo_above = {key: value for key, value in above.items() if "sum" in key}
    assert echo_below != echo_above


@pytest.mark.xfail(
    strict=True,
    reason="GAP (#3009/#3027): a positive sum of 1e-400 echoes as 0.0 at the ship",
)
def test_gap_positive_underflow_is_not_echoed_as_zero(clf):
    tiny = clf.evaluate_ecosmo_v2_point("NO", Decimal("1e-400"))
    assert tiny["sum_eV"] != 0.0


@pytest.mark.xfail(
    strict=True,
    reason="GAP (#3009/#3059): a finite sum of 1e400 echoes as inf, which strict JSON rejects at the ship",
)
def test_gap_finite_overflow_serializes_under_strict_json(clf):
    huge = clf.evaluate_ecosmo_v2_point("NO", Decimal("1e400"))
    assert json.dumps(huge, allow_nan=False)
