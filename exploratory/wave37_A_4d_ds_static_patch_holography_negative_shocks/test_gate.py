"""Frozen Task-0 governance and verdict-reducer tests for Wave 37 Track W37-A."""

from __future__ import annotations

import json
from pathlib import Path
import re

import pytest

from verdict import (
    QUARANTINED_COMMITS,
    REQUIRED_BOOL_FLAGS,
    VALID_VERDICTS,
    classify_verdict,
    validate_governance,
)

TRACK_DIR = Path(__file__).resolve().parent
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"
BANNED_TOKEN_RE = re.compile("o" + "r" + "x", re.IGNORECASE)
HOME_PREFIX = "/" + "Users" + "/"


def _valid_governance() -> dict[str, object]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "quarantine_exit_codes": {sha: 1 for sha in QUARANTINED_COMMITS},
    }


def _base_evidence(**overrides: object) -> dict[str, object]:
    ev: dict[str, object] = {
        "governance": _valid_governance(),
        "p1_ds4_negative_shock_and_otoc_reproduced": True,
        "p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity": False,
        "p1_trace_positivity_and_non_traciality_obstructed_in_ds4": False,
        "p2_linearized_gravitons_and_sphere_phase_verified": True,
        "p2_interacting_graviton_ir_and_boost_algebra_closed": False,
        "p2_secular_newton_or_subhorizon_boost_obstructed": False,
        "p3_chiral_sm_and_flrw_expansion_embedded_consistently": False,
        "p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed": False,
        "p4_wave25_link1_floor_verified": True,
        "open_construction_gaps_remain": True,
    }
    ev.update(overrides)
    return ev


def test_design_gate_json_strict_schema_and_hygiene() -> None:
    raw = DESIGN_GATE_PATH.read_text(encoding="utf-8")
    assert HOME_PREFIX not in raw
    assert BANNED_TOKEN_RE.search(raw) is None
    gate = json.loads(raw)
    assert gate["track"] == "W37-A"
    assert gate["schema_version"] == "w37a-design-gate-v1"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert tuple(gate["quarantined_commits"]) == QUARANTINED_COMMITS
    assert gate["governance"]["fabricated_proxy_spectrum_used"] is False
    assert gate["governance"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert gate["governance"]["link1_full_pass"] is False
    assert gate["governance"]["link3_full_pass"] is False
    assert gate["governance"]["link4_day0_pass"] is False
    assert gate["governance"]["gate5_credit"] == "OPEN"
    assert gate["governance"]["remote_cloud_spend_usd"] == 0
    assert gate["governance"]["tracked_cloud_runs"] == 0
    assert gate["precision_and_verification_gates"]["min_lean_theorems"] >= 10
    assert gate["precision_and_verification_gates"]["min_lean_live_mutations_rejected"] >= 8
    assert len(gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]) == 5


def test_task0_files_hygiene() -> None:
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py"):
        text = (TRACK_DIR / fname).read_text(encoding="utf-8")
        assert HOME_PREFIX not in text
        assert BANNED_TOKEN_RE.search(text) is None


def test_verdict_constructive_branch() -> None:
    ev = _base_evidence(
        p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity=True,
        p1_trace_positivity_and_non_traciality_obstructed_in_ds4=False,
        p2_interacting_graviton_ir_and_boost_algebra_closed=True,
        p2_secular_newton_or_subhorizon_boost_obstructed=False,
        p3_chiral_sm_and_flrw_expansion_embedded_consistently=True,
        p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed=False,
        open_construction_gaps_remain=False,
    )
    out = classify_verdict(ev)
    assert out["verdict"] == "CONSTRUCTIVE_4D_DS_HOLOGRAPHY_CANDIDATE"
    assert out["obstruction_reasons"] == []
    assert out["p1_constructive"] is True
    assert out["p2_constructive"] is True
    assert out["p3_constructive"] is True


def test_verdict_scoped_obstruction_branch_p1_and_p2_p3() -> None:
    ev = _base_evidence(
        p1_trace_positivity_and_non_traciality_obstructed_in_ds4=True,
        p2_secular_newton_or_subhorizon_boost_obstructed=True,
        p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed=True,
    )
    out = classify_verdict(ev)
    assert out["verdict"] == "SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH"
    assert len(out["obstruction_reasons"]) == 3


def test_verdict_scoped_obstruction_branch_p1_and_p3_only() -> None:
    ev = _base_evidence(
        p1_trace_positivity_and_non_traciality_obstructed_in_ds4=True,
        p2_secular_newton_or_subhorizon_boost_obstructed=False,
        p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed=True,
    )
    out = classify_verdict(ev)
    assert out["verdict"] == "SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH"
    assert len(out["obstruction_reasons"]) == 2


def test_verdict_hold_open_gap_branch() -> None:
    ev = _base_evidence()
    out = classify_verdict(ev)
    assert out["verdict"] == "HOLD_EXACT_OPEN_GAP"


def test_verdict_hold_when_only_p1_obstructed() -> None:
    ev = _base_evidence(
        p1_trace_positivity_and_non_traciality_obstructed_in_ds4=True,
        p2_secular_newton_or_subhorizon_boost_obstructed=False,
        p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed=False,
    )
    out = classify_verdict(ev)
    assert out["verdict"] == "HOLD_EXACT_OPEN_GAP"


def test_verdict_hold_when_p1_repaired_but_p3_open() -> None:
    ev = _base_evidence(
        p1_simultaneous_cyclicity_positivity_repaired_in_4d_gravity=True,
        p2_interacting_graviton_ir_and_boost_algebra_closed=True,
        p3_chiral_sm_and_flrw_expansion_embedded_consistently=False,
        p3_dynamic_flrw_entropy_ew_qcd_or_type_ii1_obstructed=True,
    )
    out = classify_verdict(ev)
    assert out["verdict"] == "HOLD_EXACT_OPEN_GAP"


@pytest.mark.parametrize(
    ("bad_key", "bad_val"),
    [
        ("fabricated_proxy_spectrum_used", True),
        ("link1_global_verdict", "LINK1-PASS"),
        ("link1_full_pass", True),
        ("link3_full_pass", True),
        ("link4_day0_pass", True),
        ("gate5_credit", "CLOSED"),
        ("remote_cloud_spend_usd", 1),
        ("remote_cloud_spend_usd", False),
        ("tracked_cloud_runs", 1),
    ],
)
def test_governance_rejects_violations(bad_key: str, bad_val: object) -> None:
    gov = _valid_governance()
    gov[bad_key] = bad_val
    with pytest.raises(ValueError):
        validate_governance(gov)


def test_quarantine_rejects_ancestor_or_bool_rc() -> None:
    gov = _valid_governance()
    gov["quarantine_exit_codes"] = {
        QUARANTINED_COMMITS[0]: 0,
        QUARANTINED_COMMITS[1]: 1,
        QUARANTINED_COMMITS[2]: 1,
    }
    with pytest.raises(ValueError):
        validate_governance(gov)

    gov2 = _valid_governance()
    gov2["quarantine_exit_codes"] = {
        QUARANTINED_COMMITS[0]: True,
        QUARANTINED_COMMITS[1]: 1,
        QUARANTINED_COMMITS[2]: 1,
    }
    with pytest.raises(ValueError):
        validate_governance(gov2)


def test_requires_wave25_link1_floor_and_strict_bools() -> None:
    with pytest.raises(ValueError):
        classify_verdict(_base_evidence(p4_wave25_link1_floor_verified=False))

    for flag in REQUIRED_BOOL_FLAGS:
        with pytest.raises(TypeError):
            classify_verdict(_base_evidence(**{flag: 1}))
