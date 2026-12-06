"""Pins for the shipped axiverse BHSR classifier (9e75dfed, AMD-08) at the #3248 binary64 edges.

swift-voxel #3248 reported binary64 false verdicts and missed exclusions at the exclusion edges (±1e-20 GeV brackets) and a
quench point. Each bracket here is a bisection of the exact side at 687a062f (B8b D10, read-only replay by swift-boron,
2026-12-05): for each (mass, BH) the least f (GeV) at which the BH is in exact_excluding_bhs was bracketed below 1e-21 GeV,
the lower end quantized DOWN and the upper end UP to 25 decimals, and both ends re-verified on the exact side. Both ends of each
bracket share one binary64 value, so the ship cannot separate them. The exact expectations are replay citations, not committed
controls in the B8b lane.

Also pinned: the Cyg_X1_Cnsrv quench bracket at m = 1e-12 eV (a binary64 gap of the same kind, from the same bisection method), and the
GRS_1915_105 quench point that #3248 cites. The cited f is the uncapped edge 0.05 f_CD_best_lo (age 5e9 yr) plus 1e-20 GeV (swift-quartz
#4986). The production evaluators cap t_hi at the Salpeter time 4.5e7 yr (min(age_high_yr, t_sal)), which moves the GRS edge to
171673536127.91735390 GeV (swift-voxel #4894), about 10.5 times the cited f, where GRS joins the straddle list. Cyg_X1_Cnsrv straddles
from 124099319567.56318950 GeV, lower and independent of the cap (its age 7.6e6 yr is below t_sal). So the exact status is OPEN just
above the Cyg edge, and the cited point, 7.6 times below it, is WITHIN_SCREEN on both sides; the point is pinned as agreement, not as a
gap.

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
OPEN, WITHIN, EXCLUDED = "OPEN", "WITHIN_SCREEN", "EXCLUDED_95"

# Exclusion brackets at 687a062f (exact side). Lower end: exact not excluded. Upper end: exact excluded by the named BH.
CYG_5E13_LO = "94873497017080.5612205973222453764315082"  # 5e-13 eV, Cyg_X1_Cnsrv
CYG_5E13_HI = "94873497017080.5612205973222453764316024"
CYG_8E13_LO = "23162474857685.6838917473931263126052867"  # 8e-13 eV, Cyg_X1_Cnsrv
CYG_8E13_HI = "23162474857685.6838917473931263126053808"
GRS_1E12_LO = "12777993063684.3060296440808835464952432"  # 1e-12 eV, GRS_1915_105
GRS_1E12_HI = "12777993063684.3060296440808835464953374"
M33_1E12_LO = "42214737069395.5922027158906130641849721"  # 1e-12 eV, M33_X7
M33_1E12_HI = "42214737069395.5922027158906130641850662"
GRS_12E12_LO = "7394671911854.3437671551394002005180641"  # 1.2e-12 eV, GRS_1915_105
GRS_12E12_HI = "7394671911854.3437671551394002005181582"
GRO_12E12_LO = "66830210687399.3319031072496524562907441"  # 1.2e-12 eV, GRO_J1655_40
GRO_12E12_HI = "66830210687399.3319031072496524562908382"
LMC_15E12_LO = "21552114008832.1920492258657505241387540"  # 1.5e-12 eV, LMC_X1
LMC_15E12_HI = "21552114008832.1920492258657505241388481"
GRO_2E12_LO = "14435325508478.2556910711659249305587103"  # 2e-12 eV, GRO_J1655_40
GRO_2E12_HI = "14435325508478.2556910711659249305588044"

# Quench bracket at m = 1e-12 eV for Cyg_X1_Cnsrv: exact WITHIN_SCREEN at the lower end, OPEN (straddle on Cyg_X1_Cnsrv) above.
CYG_Q_1E12_LO = "124099319567.5631895022269710743857900"
CYG_Q_1E12_HI = "124099319567.5631895022269710743858842"

# The GRS_1915_105 quench point cited in #3248 (m = 1e-12 eV). Exact WITHIN_SCREEN at 687a062f, and the ship agrees.
GRS_Q_VOXEL_3248 = "16286381644.1826667771962441190905455658"

GAP_MISSED_EXCLUSION = (
    "GAP (swift-voxel #3248): exact EXCLUDED_95 at the upper bracket point; the two ends share one binary64 value, which sits "
    "below the ship's binary64 exclusion threshold, so the ship returns OPEN (missed exclusion)"
)
GAP_FALSE_AGGREGATE = (
    "GAP (swift-voxel #3248): exact OPEN at the lower bracket point; the shared binary64 value sits above the ship's binary64 "
    "exclusion threshold, so the ship returns EXCLUDED_95 (false aggregate exclusion)"
)
GAP_FALSE_WITNESS = (
    "GAP (swift-voxel #3248): at the lower bracket point the exact excluding list is GRS_1915_105 alone; the ship also lists "
    "M33_X7 (false witness on the shared binary64 value)"
)
GAP_MISSED_WITNESS = (
    "GAP (swift-voxel #3248): at the upper bracket point the exact excluding list includes GRO_J1655_40; the ship's list omits "
    "it, although its status EXCLUDED_95 agrees"
)
GAP_QUENCH_CYG_1E12 = (
    "GAP (swift-boron, this lane): exact OPEN at the upper quench bracket point (Cyg_X1_Cnsrv straddles at m = 1e-12 eV); the "
    "shared binary64 value sits below the ship's binary64 quench threshold, so the ship returns WITHIN_SCREEN"
)

# (id, m, f, exact status, exact excluding list, gap). A gap makes the point a strict xfail.
POINTS = [
    ("cyg-5e-13-lo", "5e-13", CYG_5E13_LO, OPEN, [], None),
    ("cyg-5e-13-hi", "5e-13", CYG_5E13_HI, EXCLUDED, ["Cyg_X1_Cnsrv"], GAP_MISSED_EXCLUSION),
    ("cyg-8e-13-lo", "8e-13", CYG_8E13_LO, OPEN, [], None),
    ("cyg-8e-13-hi", "8e-13", CYG_8E13_HI, EXCLUDED, ["Cyg_X1_Cnsrv"], GAP_MISSED_EXCLUSION),
    ("grs-1e-12-lo", "1e-12", GRS_1E12_LO, OPEN, [], GAP_FALSE_AGGREGATE),
    ("grs-1e-12-hi", "1e-12", GRS_1E12_HI, EXCLUDED, ["GRS_1915_105"], None),
    ("m33-1e-12-lo", "1e-12", M33_1E12_LO, EXCLUDED, ["GRS_1915_105"], GAP_FALSE_WITNESS),
    ("m33-1e-12-hi", "1e-12", M33_1E12_HI, EXCLUDED, ["GRS_1915_105", "M33_X7"], None),
    ("grs-1.2e-12-lo", "1.2e-12", GRS_12E12_LO, OPEN, [], None),
    ("grs-1.2e-12-hi", "1.2e-12", GRS_12E12_HI, EXCLUDED, ["GRS_1915_105"], GAP_MISSED_EXCLUSION),
    ("gro-1.2e-12-lo", "1.2e-12", GRO_12E12_LO, EXCLUDED, ["GRS_1915_105", "LMC_X1"], None),
    ("gro-1.2e-12-hi", "1.2e-12", GRO_12E12_HI, EXCLUDED, ["GRO_J1655_40", "GRS_1915_105", "LMC_X1"], GAP_MISSED_WITNESS),
    ("lmc-1.5e-12-lo", "1.5e-12", LMC_15E12_LO, OPEN, [], GAP_FALSE_AGGREGATE),
    ("lmc-1.5e-12-hi", "1.5e-12", LMC_15E12_HI, EXCLUDED, ["LMC_X1"], None),
    ("gro-2e-12-lo", "2e-12", GRO_2E12_LO, OPEN, [], None),
    ("gro-2e-12-hi", "2e-12", GRO_2E12_HI, EXCLUDED, ["GRO_J1655_40"], GAP_MISSED_EXCLUSION),
    ("cyg-quench-1e-12-lo", "1e-12", CYG_Q_1E12_LO, WITHIN, [], None),
    ("cyg-quench-1e-12-hi", "1e-12", CYG_Q_1E12_HI, OPEN, [], GAP_QUENCH_CYG_1E12),
    ("grs-quench-voxel-3248", "1e-12", GRS_Q_VOXEL_3248, WITHIN, [], None),
]

BRACKETS = [
    ("cyg-5e-13", CYG_5E13_LO, CYG_5E13_HI),
    ("cyg-8e-13", CYG_8E13_LO, CYG_8E13_HI),
    ("grs-1e-12", GRS_1E12_LO, GRS_1E12_HI),
    ("m33-1e-12", M33_1E12_LO, M33_1E12_HI),
    ("grs-1.2e-12", GRS_12E12_LO, GRS_12E12_HI),
    ("gro-1.2e-12", GRO_12E12_LO, GRO_12E12_HI),
    ("lmc-1.5e-12", LMC_15E12_LO, LMC_15E12_HI),
    ("gro-2e-12", GRO_2E12_LO, GRO_2E12_HI),
    ("cyg-quench-1e-12", CYG_Q_1E12_LO, CYG_Q_1E12_HI),
]


@pytest.fixture(scope="module")
def clf():
    spec = importlib.util.spec_from_file_location("probe_axiverse_voxel3248", PROBE_PATH)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    probe.MATRIX_COMMIT = SHIP
    sys.modules.setdefault("lean_check", types.ModuleType("lean_check"))
    return probe.load_source("classifier", "classifier.py")


def ship_result(clf, f, m):
    return clf.classify_axiverse_bhsr(m, m, f, f, scope_verified=True)


def _as_param(point):
    pid, m, f, status, excl, gap = point
    marks = [pytest.mark.xfail(strict=True, reason=gap)] if gap else []
    return pytest.param(m, f, status, excl, id=pid, marks=marks)


@pytest.mark.parametrize("m, f, status, excl", [_as_param(p) for p in POINTS])
def test_each_point_matches_the_exact_side(clf, m, f, status, excl):
    out = ship_result(clf, Decimal(f), Decimal(m))
    assert out["raw_7887dd4_status"] == status
    # The ship sets excluding_bhs only when it excludes, so a missing key means no excluding BH.
    assert sorted(out.get("excluding_bhs") or []) == sorted(excl)


@pytest.mark.parametrize("name, lo, hi", BRACKETS, ids=[b[0] for b in BRACKETS])
def test_each_bracket_is_below_1e_minus_21_quantized_to_25_decimals_and_one_binary64_value(name, lo, hi):
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        assert Decimal("0") < Decimal(hi) - Decimal(lo) < Decimal("1e-21")
    assert -Decimal(lo).as_tuple().exponent == 25
    assert -Decimal(hi).as_tuple().exponent == 25
    assert float(Decimal(lo)) == float(Decimal(hi))
