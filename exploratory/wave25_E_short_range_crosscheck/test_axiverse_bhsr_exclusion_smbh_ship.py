"""Pins for the shipped axiverse BHSR classifier (9e75dfed, AMD-08) at two binary64 edges.

The exclusion edge (swift-krypton #3175): f = 2 f_CD(Cyg_X1_Cnsrv) at m = 6.5e-13 eV. The ship's exclusion test compares binary64
values, so the points 1e-20 GeV either side of the edge round to one double and the ship returns EXCLUDED_95 at both. The
exact side is OPEN below the edge and EXCLUDED_95 above it: efac0369's and 687a062f's evaluate_bhsr_exact_rational on the pinned
gate (read-only replays; swift-krypton's E-Schema 738f7b75 replay agrees).

The SMBH floor (calcite #3267): f = 1e15 GeV at m = 2.6e-21, 1e-18 and 9.6e-17 eV (the two SMBH band edges and 1e-18). The
ship's WITHIN_SCREEN branch tests float(f_hi) < 1e15, and 1e15 - 1e-20 rounds to 1e15, so the ship returns OPEN where the
exact side gives WITHIN_SCREEN (these masses are outside the stellar band). The far-below, floor and far-above points agree
with the exact side at the ship.

The binary64 tie window below the floor (calcite #4602, replayed at 687a062f by swift-boron): f in [1e15 - 1/16, 1e15) rounds to
1e15 under round-to-nearest-even, because the binary64 spacing below 1e15 is 1/8 and 1e15 has an even significand. So
1e15 - 1/16 - 1e-20 sits below the window, rounds to 1e15 - 1/8, and gives WITHIN_SCREEN at the ship, while 1e15 - 1/32 and
1e15 - 1/16 + 1e-20 sit inside the window and give OPEN. The exact side gives WITHIN_SCREEN at all three.

The halfway point itself, 1e15 - 1/16, is the tie (calcite #4852): it rounds to 1e15 and gives OPEN at the ship, while the exact side gives WITHIN_SCREEN. The intervals that touch it from below, [1e15 - 1/16 - 1e-20, 1e15 - 1/16], and from above, [1e15 - 1/16, 1e15 - 1/16 + 1e-20], give OPEN at the ship and WITHIN_SCREEN exactly. The interval [1e15 - 1/16, 1e15] straddles the floor and is OPEN on both sides. Swift-boron replayed all 12 cases at 687a062f and 9e75dfed, and they agree with calcite's claim.

The strict xfails flip to XPASS when the exact rational direct check lands in AMD-09; unmark them then. Read-only; no runs,
no spend.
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
EXCL_M = Decimal("6.5e-13")
# 2 f_CD(Cyg_X1_Cnsrv) at m = 6.5e-13 eV (swift-krypton #3175), as the points 1e-20 GeV either side. Literal strings.
X_BELOW = Decimal("43183203011870.9882660889040716324122002739")  # 2 f_CD - 1e-20 GeV
X_ABOVE = Decimal("43183203011870.9882660889040716324322002739")  # 2 f_CD + 1e-20 GeV
SMBH_FLOOR = Decimal("1000000000000000")  # 1e15 GeV
SMBH_BELOW = Decimal("999999999999999.99999999999999999999")  # 1e15 - 1e-20 GeV
SMBH_FAR_BELOW = Decimal("999999999999999")  # 1e15 - 1 GeV
SMBH_FAR_ABOVE = Decimal("1000000000000001")  # 1e15 + 1 GeV
# The binary64 tie window [1e15 - 1/16, 1e15) (calcite #4602): one point below it, two inside it.
TIE_BELOW = Decimal("999999999999999.93749999999999999999")  # 1e15 - 1/16 - 1e-20 GeV
TIE_MID = Decimal("999999999999999.96875")  # 1e15 - 1/32 GeV
TIE_ABOVE = Decimal("999999999999999.93750000000000000001")  # 1e15 - 1/16 + 1e-20 GeV
TIE_HALF = Decimal("999999999999999.9375")  # 1e15 - 1/16 GeV: the binary64 halfway point (calcite #4852)
SMBH_MASSES = [Decimal("2.6e-21"), Decimal("1e-18"), Decimal("9.6e-17")]  # eV: the two SMBH band edges and 1e-18
GAP_EXCLUSION_EDGE = (
    "GAP (swift-krypton #3175): f = 2 f_CD(Cyg_X1_Cnsrv) - 1e-20 GeV lies below the exact exclusion edge, so it should be OPEN "
    "(the exact replay at efac0369 and E-Schema 738f7b75 agree); the ship compares binary64 f with a binary64 threshold, "
    "both points round to one double, and the ship returns EXCLUDED_95"
)
GAP_SMBH_EDGE = (
    "GAP (calcite #3267): f = 1e15 - 1e-20 GeV lies below the SMBH floor, with m outside the stellar band, so it should be "
    "WITHIN_SCREEN (the exact replay at efac0369 and calcite's exact prototype agree); the WITHIN_SCREEN branch tests "
    "float(f_hi) < 1e15, float(1e15 - 1e-20) is 1e15, so the ship returns OPEN"
)
GAP_SMBH_WINDOW = (
    "GAP (calcite #4602, replayed by swift-boron): f = 1e15 - 1/32 GeV and 1e15 - 1/16 + 1e-20 GeV lie inside the binary64 tie "
    "window [1e15 - 1/16, 1e15), so both round to 1e15 and the ship returns OPEN; the exact side is WITHIN_SCREEN (below the "
    "floor, outside the stellar band)"
)
GAP_HALFWAY_SINGLETON = (
    "GAP (calcite #4852): f = 1e15 - 1/16 GeV is the binary64 halfway point; it rounds to 1e15 and the ship returns OPEN, "
    "while the exact side is WITHIN_SCREEN (below the floor, outside the stellar band)"
)
GAP_HALFWAY_INTERVALS = (
    "GAP (calcite #4852): the intervals [1e15 - 1/16 - 1e-20, 1e15 - 1/16] and [1e15 - 1/16, 1e15 - 1/16 + 1e-20] lie below "
    "the floor, so the exact side is WITHIN_SCREEN; the ship takes binary64 bounds whose upper ends round to 1e15, so it "
    "returns OPEN"
)


@pytest.fixture(scope="module")
def clf():
    spec = importlib.util.spec_from_file_location("probe_axiverse_exclusion_smbh", PROBE_PATH)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    probe.MATRIX_COMMIT = SHIP
    sys.modules.setdefault("lean_check", types.ModuleType("lean_check"))
    return probe.load_source("classifier", "classifier.py")


def ship_result(clf, f, m):
    return clf.classify_axiverse_bhsr(m, m, f, f, scope_verified=True)


def raw_status(clf, f, m):
    return ship_result(clf, f, m)["raw_7887dd4_status"]


def ship_interval_status(clf, lo, hi, m):
    return clf.classify_axiverse_bhsr(m, m, lo, hi, scope_verified=True)["raw_7887dd4_status"]


def test_the_exclusion_points_differ_by_exactly_2e_minus_20():
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert X_ABOVE - X_BELOW == Decimal("2e-20")


def test_the_smbh_edge_point_is_exactly_1e_minus_20_below_the_floor():
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert SMBH_FLOOR - SMBH_BELOW == Decimal("1e-20")


def test_the_tie_points_are_where_the_window_says():
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert SMBH_FLOOR - Decimal("0.0625") - TIE_BELOW == Decimal("1e-20")
        assert SMBH_FLOOR - Decimal("0.0625") + Decimal("1e-20") == TIE_ABOVE
        assert SMBH_FLOOR - Decimal("0.03125") == TIE_MID
        assert SMBH_FLOOR - Decimal("0.0625") == TIE_HALF


def test_each_edge_pair_rounds_to_one_binary64_value():
    assert float(X_BELOW) == float(X_ABOVE)
    assert float(SMBH_BELOW) == float(SMBH_FLOOR) == 1e15


def test_the_tie_window_points_round_to_one_binary64_pattern():
    # Below the window: 1e15 - 1/8. Inside the window (tie-to-even at 1e15 - 1/16 goes to 1e15): 1e15.
    assert float(TIE_BELOW) == 1e15 - 0.125
    assert float(TIE_HALF) == float(TIE_MID) == float(TIE_ABOVE) == 1e15


def test_just_above_the_exclusion_edge_is_excluded_at_the_ship(clf):
    out = ship_result(clf, X_ABOVE, EXCL_M)
    assert out["raw_7887dd4_status"] == "EXCLUDED_95"
    assert out["excluding_bhs"] == ["Cyg_X1_Cnsrv"]


@pytest.mark.xfail(strict=True, reason=GAP_EXCLUSION_EDGE)
def test_gap_exact_point_below_the_exclusion_edge_is_not_excluded(clf):
    assert raw_status(clf, X_BELOW, EXCL_M) == "OPEN"


@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_far_below_the_smbh_floor_is_within_screen_at_the_ship(clf, m):
    assert raw_status(clf, SMBH_FAR_BELOW, m) == "WITHIN_SCREEN"


@pytest.mark.parametrize("f", [SMBH_FLOOR, SMBH_FAR_ABOVE], ids=["floor", "far_above"])
@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_the_smbh_floor_and_above_are_flagged_at_the_ship(clf, m, f):
    assert raw_status(clf, f, m) == "FLAGGED_SENSITIVITY"


@pytest.mark.parametrize(
    "m",
    [pytest.param(m, marks=pytest.mark.xfail(strict=True, reason=GAP_SMBH_EDGE)) for m in SMBH_MASSES],
    ids=[str(m) for m in SMBH_MASSES],
)
def test_gap_exact_point_just_below_the_smbh_floor_is_within_screen(clf, m):
    assert raw_status(clf, SMBH_BELOW, m) == "WITHIN_SCREEN"


@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_just_below_the_tie_window_is_within_screen_at_the_ship(clf, m):
    assert raw_status(clf, TIE_BELOW, m) == "WITHIN_SCREEN"


@pytest.mark.xfail(strict=True, reason=GAP_SMBH_WINDOW)
@pytest.mark.parametrize("f", [TIE_MID, TIE_ABOVE], ids=["window_mid", "window_above"])
@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_gap_exact_point_inside_the_tie_window_is_within_screen(clf, m, f):
    assert raw_status(clf, f, m) == "WITHIN_SCREEN"


@pytest.mark.xfail(strict=True, reason=GAP_HALFWAY_SINGLETON)
@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_gap_the_halfway_point_is_within_screen(clf, m):
    assert raw_status(clf, TIE_HALF, m) == "WITHIN_SCREEN"


@pytest.mark.xfail(strict=True, reason=GAP_HALFWAY_INTERVALS)
@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_gap_the_interval_below_the_halfway_point_is_within_screen(clf, m):
    assert ship_interval_status(clf, TIE_BELOW, TIE_HALF, m) == "WITHIN_SCREEN"


@pytest.mark.xfail(strict=True, reason=GAP_HALFWAY_INTERVALS)
@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_gap_the_interval_above_the_halfway_point_is_within_screen(clf, m):
    assert ship_interval_status(clf, TIE_HALF, TIE_ABOVE, m) == "WITHIN_SCREEN"


@pytest.mark.parametrize("m", SMBH_MASSES, ids=[str(m) for m in SMBH_MASSES])
def test_the_interval_from_the_halfway_point_to_the_floor_is_open_at_both_sides(clf, m):
    # The interval straddles the floor, so the exact side is OPEN; the ship's binary64 bounds also give OPEN.
    assert ship_interval_status(clf, TIE_HALF, SMBH_FLOOR, m) == "OPEN"
