"""Pins for the shipped axiverse BHSR classifier (9e75dfed, AMD-08) at two binary64 edges.

The exclusion edge (swift-krypton #3175): f = 2 f_CD(Cyg_X1_Cnsrv) at m = 6.5e-13 eV. The ship's exclusion test compares binary64
values, so the points 1e-20 GeV either side of the edge round to one double and the ship returns EXCLUDED_95 at both. The
exact side is OPEN below the edge and EXCLUDED_95 above it: efac0369's and 687a062f's evaluate_bhsr_exact_rational on the pinned gate
(read-only replays; swift-krypton's E-Schema 738f7b75 replay agrees).

The SMBH floor (calcite #3267): f = 1e15 GeV at m = 2.6e-21, 1e-18 and 9.6e-17 eV (the two SMBH band edges and 1e-18). The
ship's WITHIN_SCREEN branch tests float(f_hi) < 1e15, and 1e15 - 1e-20 rounds to 1e15, so the ship returns OPEN where the
exact side gives WITHIN_SCREEN (these masses are outside the stellar band). The far-below, floor and far-above points agree
with the exact side at the ship.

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


def test_the_exclusion_points_differ_by_exactly_2e_minus_20():
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert X_ABOVE - X_BELOW == Decimal("2e-20")


def test_the_smbh_edge_point_is_exactly_1e_minus_20_below_the_floor():
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert SMBH_FLOOR - SMBH_BELOW == Decimal("1e-20")


def test_each_edge_pair_rounds_to_one_binary64_value():
    assert float(X_BELOW) == float(X_ABOVE)
    assert float(SMBH_BELOW) == float(SMBH_FLOOR) == 1e15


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
