from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fractions import Fraction

import numpy as np
import pytest

from algebra import optical, smearing
from analyticity import residue_control
from probes import first_level, partial_wave_metrics
from scattering import projections
from verdict import EXPECTED, classify


@pytest.mark.parametrize("change,outcome", [
    ({}, "VERIFIED_PASS"),
    ({"scope_ok": False}, "REFUTED"),
    ({"core_counterexample": True}, "REFUTED"),
    ({"core_counterexample": True, "deliverables_ok": False}, "REFUTED"),
    ({"live_replay_ok": False}, "AMENDED"),
    ({"custody_ok": 1}, "AMENDED"),
])
def test_verdict(change,outcome):
    assert classify(EXPECTED | change) == outcome


def test_missing_verdict_input():
    assert classify({}) == "AMENDED"


def test_spin_floors():
    assert optical()["floors_exact"] == [
        "854293214546389643/4657157311756950", "3117562300468225/60213751101504"]


def test_smearing():
    assert list(map(str,smearing())) == ["1","221/1980","16/693","15/2288"]


def test_factor_two_residue():
    row = residue_control()
    assert Fraction(row["gamma_residue_in_2_minus_x"]) == 2*Fraction(row["wave44_residue_in_2_minus_x"])


@pytest.mark.parametrize("kind",["b","c"])
def test_first_level_is_negative(kind):
    assert all(row["residue_projection"].startswith("[-") for row in first_level() if row["kind"]==kind)


@pytest.mark.parametrize("kind",["b","c"])
def test_below_box_threshold(kind):
    wave = projections(2e-12,kind,[22],points=48,count=96)[22]
    im, eq, alternative = partial_wave_metrics(wave)["hh"]
    assert im == 0 and eq == alternative and eq < 0


def test_conventions_differ():
    f = .5+.2j
    wave = {"hh":f, "gg":f,"gg_flip":0j,"hh_gg":0j}
    checks = partial_wave_metrics(wave)
    assert np.isclose(checks["equal"][1],-.09)
    assert np.isclose(checks["equal"][2],.11)
