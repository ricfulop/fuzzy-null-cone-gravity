"""Pins for the shipped axiverse BHSR classifier at a binary64 floor edge (voxel #3999, the fourth binary64 edge at 9e75dfed).

classify_axiverse_bhsr parses its direct bounds exactly, then converts them with float() before the sensitivity-floor
test. So f = 1e14 - 1e-20 GeV, which lies below the 1e14 GeV floor, is compared as 1e14 and returns the raw
FLAGGED_SENSITIVITY. The passing pins show the ship agrees with the exact side of the floor away from the edge: the
far-below point gives OPEN, and the floor and the points above it give FLAGGED_SENSITIVITY. The strict xfail is the exact
below-floor edge, whose exact side is the far-below side, so it should give the far-below OPEN. Read-only; no runs, no
spend.

The binary64 spacing at 1e14 is 2**-6 GeV, so every exact f in (1e14 - 2**-7, 1e14) rounds to 1e14 and is flagged
(quartz #4094). 1e14 - 0.0078 lies inside that window and is a second strict xfail; 1e14 - 0.0079 lies outside it and
gives OPEN.
"""

from __future__ import annotations

import decimal
import importlib.util
import sys
import types
from decimal import Decimal
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parent
PROBE_PATH = LANE / "verify_amd07_d29_b2_intake.py"
SHIP = "9e75dfed"
M_POINT = Decimal("5e-12")
# Literal strings, so each point is exact whatever the Decimal context.
FAR_BELOW = Decimal("99999000000000")  # 9.9999e13 GeV
EDGE_BELOW = Decimal("99999999999999.99999999999999999999")  # 1e14 - 1e-20 GeV
FLOOR = Decimal("100000000000000")  # 1e14 GeV
EDGE_ABOVE = Decimal("100000000000000.00000000000000000001")  # 1e14 + 1e-20 GeV
FAR_ABOVE = Decimal("100001000000000")  # 1.00001e14 GeV
# The binary64 window below the floor (quartz #4094): 1e14 - 0.0078 lies inside (1e14 - 2**-7, 1e14), 1e14 - 0.0079 outside.
WINDOW_INSIDE = Decimal("99999999999999.9922")  # 1e14 - 0.0078 GeV
WINDOW_OUTSIDE = Decimal("99999999999999.9921")  # 1e14 - 0.0079 GeV
GAP_BINARY64_EDGE = (
    "GAP (voxel #3999): f = 1e14 - 1e-20 GeV is below the sensitivity floor, so it should give the far-below OPEN; "
    "the direct-bounds path converts f_lo with float() before the floor test, and the ship returns FLAGGED_SENSITIVITY"
)
GAP_BINARY64_WINDOW = (
    "GAP (quartz #4094): f = 1e14 - 0.0078 GeV is below the floor and inside the binary64 window (1e14 - 2**-7, 1e14), "
    "so it should give the far-below OPEN; the ship's float() rounds it to 1e14 and returns FLAGGED_SENSITIVITY"
)


@pytest.fixture(scope="module")
def clf():
    spec = importlib.util.spec_from_file_location("probe_axiverse_edge_pins", PROBE_PATH)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    probe.MATRIX_COMMIT = SHIP
    sys.modules.setdefault("lean_check", types.ModuleType("lean_check"))
    return probe.load_source("classifier", "classifier.py")


def raw_status(clf, f):
    return clf.classify_axiverse_bhsr(M_POINT, M_POINT, f, f, scope_verified=True)["raw_7887dd4_status"]


def test_the_edge_points_are_exactly_1e_minus_20_off_the_floor():
    # Under the default 28-digit context, 1e14 - 1e-20 rounds back to 1e14, so the check runs at 60 digits.
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert EDGE_BELOW == FLOOR - Decimal("1e-20")
        assert EDGE_ABOVE == FLOOR + Decimal("1e-20")


def test_far_below_the_floor_is_open_at_the_ship(clf):
    assert raw_status(clf, FAR_BELOW) == "OPEN"


def test_the_floor_and_the_points_above_it_are_flagged_at_the_ship(clf):
    assert raw_status(clf, FLOOR) == "FLAGGED_SENSITIVITY"
    assert raw_status(clf, EDGE_ABOVE) == "FLAGGED_SENSITIVITY"
    assert raw_status(clf, FAR_ABOVE) == "FLAGGED_SENSITIVITY"


@pytest.mark.xfail(strict=True, reason=GAP_BINARY64_EDGE)
def test_gap_exact_point_below_the_floor_is_not_flagged(clf):
    assert raw_status(clf, EDGE_BELOW) == "OPEN"


def test_the_window_points_round_to_the_floor_or_one_ulp_below_it():
    # Binary64 arithmetic behind the window: 1e14 - 0.0078 rounds to 1e14; 1e14 - 0.0079 rounds to 1e14 - 2**-6.
    assert float(WINDOW_INSIDE) == 1e14
    assert float(WINDOW_OUTSIDE) == 1e14 - 2 ** -6


def test_just_outside_the_binary64_window_below_the_floor_is_open_at_the_ship(clf):
    assert raw_status(clf, WINDOW_OUTSIDE) == "OPEN"


@pytest.mark.xfail(strict=True, reason=GAP_BINARY64_WINDOW)
def test_gap_exact_point_inside_the_binary64_window_is_not_flagged(clf):
    assert raw_status(clf, WINDOW_INSIDE) == "OPEN"
