"""Frozen Task-0 gate tests for Wave 38 Track W38-A."""

from __future__ import annotations

import json
import pathlib
import re

import pytest

import verdict

TRACK_DIR = pathlib.Path(__file__).resolve().parent
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"
BANNED_TOKEN_RE = re.compile(r"o" + r"r" + r"x", re.IGNORECASE)
HOME_PATH_PREFIX = "/Us" + "ers/"


def _clean_governance() -> dict[str, object]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "single_threaded_cpu_only": True,
        "distinct_paper1_paper2_regulators_preserved": True,
        "quarantine_exit_codes": {sha: 1 for sha in verdict.QUARANTINED_COMMITS},
    }


def _base_evidence(**overrides: object) -> dict[str, object]:
    payload: dict[str, object] = {
        "governance": _clean_governance(),
        "p1_cdt_minisuperspace_and_flow_reproduced": True,
        "p1_cdt_48w_uv_host_viable": False,
        "p1_cdt_obstructed": True,
        "p2_spinfoam_toller_and_flatness_reproduced": True,
        "p2_spinfoam_48w_uv_host_viable": False,
        "p2_spinfoam_obstructed": True,
        "p3_w35c2_four_criteria_host_found": False,
        "p3_w35c2_both_discrete_models_obstructed": True,
        "p4_wave25_link1_floor_verified": True,
        "open_construction_gaps_remain": True,
    }
    payload.update(overrides)
    return payload


def test_design_gate_schema_and_hygiene() -> None:
    raw = DESIGN_GATE_PATH.read_text(encoding="utf-8")
    assert not BANNED_TOKEN_RE.search(raw), "Banned runner token found in design_gate.json"
    assert HOME_PATH_PREFIX not in raw, "Home path leak found in design_gate.json"
    gate = json.loads(raw)
    assert gate["track"] == "W38-A"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == verdict.VALID_VERDICTS
    assert tuple(gate["quarantined_commits"]) == verdict.QUARANTINED_COMMITS
    assert gate["governance"]["fabricated_proxy_spectrum_used"] is False
    assert gate["governance"]["link1_global_verdict"] == "LINK1-CONDITIONAL"
    assert gate["governance"]["link1_full_pass"] is False
    assert gate["governance"]["link3_full_pass"] is False
    assert gate["governance"]["link4_day0_pass"] is False
    assert gate["governance"]["gate5_credit"] == "OPEN"
    assert gate["governance"]["remote_cloud_spend_usd"] == 0
    assert gate["governance"]["tracked_cloud_runs"] == 0
    pinned = gate["pillars"]["P4_wave25_link1_floor_crosscheck_and_lean"]["pinned_wave25_files"]
    assert set(pinned.keys()) == {"A5_c3", "A5_c4", "A1c_e3", "A2d_s4", "A3g_g2"}


def test_frozen_files_contain_no_banned_token_or_home_path() -> None:
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py"):
        text = (TRACK_DIR / fname).read_text(encoding="utf-8")
        assert not BANNED_TOKEN_RE.search(text), f"Banned token in {fname}"
        assert HOME_PATH_PREFIX not in text, f"Home path leak in {fname}"


def test_verdict_scoped_obstruction() -> None:
    res = verdict.classify_verdict(_base_evidence())
    assert res["verdict"] == "SCOPED_OBSTRUCTION_DISCRETE_4D_QG"
    assert len(res["obstruction_reasons"]) == 3


def test_verdict_constructive_cdt_candidate() -> None:
    res = verdict.classify_verdict(
        _base_evidence(
            p1_cdt_48w_uv_host_viable=True,
            p1_cdt_obstructed=False,
            p3_w35c2_four_criteria_host_found=True,
            p3_w35c2_both_discrete_models_obstructed=False,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "CONSTRUCTIVE_DISCRETE_QG_HOST_CANDIDATE"


def test_verdict_constructive_spinfoam_candidate() -> None:
    res = verdict.classify_verdict(
        _base_evidence(
            p2_spinfoam_48w_uv_host_viable=True,
            p2_spinfoam_obstructed=False,
            p3_w35c2_four_criteria_host_found=True,
            p3_w35c2_both_discrete_models_obstructed=False,
            open_construction_gaps_remain=False,
        )
    )
    assert res["verdict"] == "CONSTRUCTIVE_DISCRETE_QG_HOST_CANDIDATE"


def test_verdict_hold_open_gap_when_one_viable_with_gaps() -> None:
    res = verdict.classify_verdict(
        _base_evidence(
            p2_spinfoam_48w_uv_host_viable=True,
            p2_spinfoam_obstructed=False,
            p3_w35c2_four_criteria_host_found=True,
            p3_w35c2_both_discrete_models_obstructed=False,
            open_construction_gaps_remain=True,
        )
    )
    assert res["verdict"] == "HOLD_EXACT_OPEN_GAP"


def test_verdict_hold_open_gap_when_neither_obstructed() -> None:
    res = verdict.classify_verdict(
        _base_evidence(
            p1_cdt_obstructed=False,
            p2_spinfoam_obstructed=False,
            p3_w35c2_both_discrete_models_obstructed=False,
        )
    )
    assert res["verdict"] == "HOLD_EXACT_OPEN_GAP"


@pytest.mark.parametrize(
    "bad_gov_override",
    [
        {"fabricated_proxy_spectrum_used": True},
        {"link1_full_pass": True},
        {"link3_full_pass": True},
        {"link4_day0_pass": True},
        {"gate5_credit": "CLOSED"},
        {"remote_cloud_spend_usd": 1},
        {"tracked_cloud_runs": 1},
        {"distinct_paper1_paper2_regulators_preserved": False},
    ],
)
def test_governance_fail_closed(bad_gov_override: dict[str, object]) -> None:
    gov = _clean_governance()
    gov.update(bad_gov_override)
    with pytest.raises(ValueError):
        verdict.classify_verdict(_base_evidence(governance=gov))


def test_quarantine_nonzero_exit_rejected() -> None:
    gov = _clean_governance()
    gov["quarantine_exit_codes"] = {
        verdict.QUARANTINED_COMMITS[0]: 0,
        verdict.QUARANTINED_COMMITS[1]: 1,
        verdict.QUARANTINED_COMMITS[2]: 1,
    }
    with pytest.raises(ValueError):
        verdict.classify_verdict(_base_evidence(governance=gov))


def test_missing_wave25_verification_rejected() -> None:
    with pytest.raises(ValueError):
        verdict.classify_verdict(_base_evidence(p4_wave25_link1_floor_verified=False))


@pytest.mark.parametrize(
    "contradiction",
    [
        {"p1_cdt_48w_uv_host_viable": True, "p1_cdt_obstructed": True},
        {"p2_spinfoam_48w_uv_host_viable": True, "p2_spinfoam_obstructed": True},
        {
            "p3_w35c2_four_criteria_host_found": True,
            "p3_w35c2_both_discrete_models_obstructed": True,
        },
        {
            "p1_cdt_48w_uv_host_viable": False,
            "p2_spinfoam_48w_uv_host_viable": False,
            "p3_w35c2_four_criteria_host_found": True,
            "p3_w35c2_both_discrete_models_obstructed": False,
        },
    ],
)
def test_contradictory_flags_rejected(contradiction: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        verdict.classify_verdict(_base_evidence(**contradiction))


def test_strict_bool_enforced() -> None:
    with pytest.raises(TypeError):
        verdict.classify_verdict(_base_evidence(p1_cdt_obstructed=1))
