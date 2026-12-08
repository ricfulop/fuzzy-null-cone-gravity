"""Frozen Task-0 gate tests for Wave 35 Track W35-C2."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from verdict import VALID_VERDICTS, classify_verdict, validate_governance

TRACK_DIR = Path(__file__).resolve().parent
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"


def _valid_governance() -> dict[str, Any]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "quarantine_exit_codes": {
            "c3c4dca468a3024c2850e16d0cb2809dc2bc34e9": 1,
            "a0a5f688fbb2e7f5059e872d5cf42876024236f8": 1,
            "417c8bef2b3726c30a28f50eb7ae417347029945": 1,
        },
    }


def _base_evidence() -> dict[str, Any]:
    return {
        "governance": _valid_governance(),
        "p1_continuum_48_weyl_curved_phase_consistent": True,
        "p1_finite_H_cutoff_obstructs_exact_continuum_phase": False,
        "p2_stelle_ghost_or_physical_sheet_pole_obstructed": False,
        "p2_induced_newton_cancellation_or_tachyon_obstructed": False,
        "p2_quartic_cc_shift_obstructed": False,
        "p3_waves32_34_option2_obstructed": False,
        "p3_option3_background_matter_regulator_consistent": True,
        "p4_wave25_link1_floor_verified": True,
        "open_construction_gaps_remain": False,
    }


def test_design_gate_schema_and_enum() -> None:
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    assert gate["track"] == "W35-C2"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert len(gate["quarantined_commits"]) == 3
    assert gate["governance"]["fabricated_proxy_spectrum_used"] is False
    assert gate["governance"]["link1_full_pass"] is False
    assert gate["governance"]["link3_full_pass"] is False
    assert gate["governance"]["link4_day0_pass"] is False
    assert gate["governance"]["gate5_credit"] == "OPEN"
    assert gate["governance"]["remote_cloud_spend_usd"] == 0
    assert gate["governance"]["tracked_cloud_runs"] == 0


def test_constructive_verdict_branch() -> None:
    out = classify_verdict(_base_evidence())
    assert out["verdict"] == "CONSTRUCTIVE_CURVED_CHIRAL_SM_GRAVITY_VIABLE"
    assert out["standalone_option2_viable"] is True
    assert out["obstruction_reasons"] == []


def test_scoped_obstruction_verdict_branch_option3() -> None:
    ev = _base_evidence()
    ev["p2_stelle_ghost_or_physical_sheet_pole_obstructed"] = True
    ev["p2_quartic_cc_shift_obstructed"] = True
    ev["p3_waves32_34_option2_obstructed"] = True
    ev["open_construction_gaps_remain"] = True
    out = classify_verdict(ev)
    assert out["verdict"] == "SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY"
    assert out["standalone_option2_viable"] is False
    assert out["continuum_48_weyl_matter_regulator_consistent"] is True
    assert out["option_classification"] == "OPTION_3_MATTER_REGULATOR_NEEDING_INDEPENDENT_UV_GRAVITY_HOST"
    assert len(out["obstruction_reasons"]) == 3


def test_hold_open_gap_verdict_branch() -> None:
    ev = _base_evidence()
    ev["open_construction_gaps_remain"] = True
    out = classify_verdict(ev)
    assert out["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert out["standalone_option2_viable"] is False
    assert out["obstruction_reasons"] == []


@pytest.mark.parametrize(
    "bad_key,bad_value",
    [
        ("fabricated_proxy_spectrum_used", True),
        ("link1_full_pass", True),
        ("link3_full_pass", True),
        ("link4_day0_pass", True),
        ("gate5_credit", "CLOSED"),
        ("remote_cloud_spend_usd", 1),
        ("tracked_cloud_runs", 1),
    ],
)
def test_governance_fail_closed(bad_key: str, bad_value: Any) -> None:
    gov = _valid_governance()
    gov[bad_key] = bad_value
    with pytest.raises(ValueError):
        validate_governance(gov)


def test_quarantine_fail_closed() -> None:
    gov = _valid_governance()
    gov["quarantine_exit_codes"]["c3c4dca468a3024c2850e16d0cb2809dc2bc34e9"] = 0
    with pytest.raises(ValueError):
        validate_governance(gov)


def test_non_bool_flag_rejected() -> None:
    ev = _base_evidence()
    ev["p2_quartic_cc_shift_obstructed"] = 1
    with pytest.raises(TypeError):
        classify_verdict(ev)


def test_missing_wave25_link1_verification_rejected() -> None:
    ev = _base_evidence()
    ev["p4_wave25_link1_floor_verified"] = False
    with pytest.raises(ValueError):
        classify_verdict(ev)
