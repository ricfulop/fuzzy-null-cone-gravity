"""Frozen Task-0 unit tests for Wave 42 Track W42-INV4 design gate and verdict reducer."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import verdict as V

TRACK_DIR = Path(__file__).resolve().parent.parent
DESIGN_GATE_PATH = TRACK_DIR / "design_gate.json"


def _valid_governance() -> dict:
    return {
        "fabricated_proxy_spectrum_used": False,
        "w26_1_ab0ae252_dependency_used": False,
        "link1_global_verdict": "LINK1-CONDITIONAL",
        "link1_full_pass": False,
        "link3_full_pass": False,
        "link4_day0_pass": False,
        "gate5_credit": "OPEN",
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "single_threaded_cpu_only": True,
        "distinct_paper1_paper2_regulators_preserved": True,
        "quarantine_exit_codes": {sha: 1 for sha in V.QUARANTINED_COMMITS},
    }


def _tautological_audit() -> dict:
    return {
        "requires_lambda_equivalent_input": True,
        "elasticity_dln_param_dln_lambda": -1.0,
        "ablation_all_trials_solvable": True,
        "ablation_decades_swept": 20.0,
        "lambda_free_lock_reproduces_obs": False,
    }


def _non_circular_audit() -> dict:
    return {
        "requires_lambda_equivalent_input": False,
        "elasticity_dln_param_dln_lambda": 0.0,
        "ablation_all_trials_solvable": False,
        "ablation_decades_swept": 20.0,
        "lambda_free_lock_reproduces_obs": True,
    }


def _make_closed_evidence() -> dict:
    archs = []
    for aid in V.EXPECTED_ARCHITECTURE_IDS:
        archs.append(
            {
                "id": aid,
                "gates": {g: "FAIL" for g in V.EXPECTED_GATE_IDS},
                "non_circularity": "TAUTOLOGICAL_REENCODING",
                "non_circularity_audit": _tautological_audit(),
                "bao_link4_compatible": False,
            }
        )
    return {
        "governance": _valid_governance(),
        "p1_4a_future_boundary_flrw_pert_verified": True,
        "p2_4b_lorentzian_uqsl2_measure_verified": True,
        "p3_4c_bao_link4_scoring_verified": True,
        "p4_crosscheck_verified": True,
        "p4_lean_nogo_verified": True,
        "architectures": archs,
    }


def test_design_gate_schema_and_enums() -> None:
    gate = json.loads(DESIGN_GATE_PATH.read_text(encoding="utf-8"))
    assert gate["track"] == "W42-INV4"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == V.VALID_VERDICTS
    assert tuple(gate["non_circularity_enum"]) == V.VALID_NON_CIRCULARITY
    assert tuple(gate["gate_status_enum"]) == V.VALID_GATE_STATUSES
    assert tuple(g["id"] for g in gate["door_d3_gates"]) == V.EXPECTED_GATE_IDS
    assert tuple(a["id"] for a in gate["architectures"]) == V.EXPECTED_ARCHITECTURE_IDS
    assert tuple(gate["quarantined_commits"]) == V.QUARANTINED_COMMITS


def test_all_closed_emits_global_cc_nogo_proved() -> None:
    out = V.classify_verdict(_make_closed_evidence())
    assert out["verdict"] == "GLOBAL_CC_NOGO_PROVED"
    assert out["constructive_count"] == 0
    assert out["conditional_count"] == 0
    assert out["closed_count"] == len(V.EXPECTED_ARCHITECTURE_IDS)


def test_non_circular_full_pass_emits_wall_broken_constructive() -> None:
    ev = _make_closed_evidence()
    ev["architectures"][0] = {
        "id": V.EXPECTED_ARCHITECTURE_IDS[0],
        "gates": {g: "PASS" for g in V.EXPECTED_GATE_IDS},
        "non_circularity": "NON_CIRCULAR_DYNAMICAL",
        "non_circularity_audit": _non_circular_audit(),
        "bao_link4_compatible": True,
    }
    out = V.classify_verdict(ev)
    assert out["verdict"] == "WALL_BROKEN_CONSTRUCTIVE"
    assert out["constructive_ids"] == [V.EXPECTED_ARCHITECTURE_IDS[0]]


def test_non_circular_core_pass_with_open_g3_emits_conditional_nonlocal_escape() -> None:
    ev = _make_closed_evidence()
    gates = {g: "PASS" for g in V.EXPECTED_GATE_IDS}
    gates["D3_G3"] = "OPEN"
    ev["architectures"][0] = {
        "id": V.EXPECTED_ARCHITECTURE_IDS[0],
        "gates": gates,
        "non_circularity": "NON_CIRCULAR_DYNAMICAL",
        "non_circularity_audit": _non_circular_audit(),
        "bao_link4_compatible": True,
    }
    out = V.classify_verdict(ev)
    assert out["verdict"] == "CONDITIONAL_NONLOCAL_ESCAPE"
    assert out["conditional_ids"] == [V.EXPECTED_ARCHITECTURE_IDS[0]]


def test_tautological_reencoding_blocks_breach_and_conditional_escape() -> None:
    """Even if all 6 gates were PASS, TAUTOLOGICAL_REENCODING prevents a breach."""
    ev = _make_closed_evidence()
    ev["architectures"][0] = {
        "id": V.EXPECTED_ARCHITECTURE_IDS[0],
        "gates": {g: "PASS" for g in V.EXPECTED_GATE_IDS},
        "non_circularity": "TAUTOLOGICAL_REENCODING",
        "non_circularity_audit": _tautological_audit(),
        "bao_link4_compatible": True,
    }
    out = V.classify_verdict(ev)
    assert out["verdict"] == "GLOBAL_CC_NOGO_PROVED"
    assert out["constructive_count"] == 0
    assert out["conditional_count"] == 0


def test_mismatched_non_circularity_declaration_raises() -> None:
    ev = _make_closed_evidence()
    ev["architectures"][0]["non_circularity"] = "NON_CIRCULAR_DYNAMICAL"
    with pytest.raises(ValueError, match="contradicts quantitative audit"):
        V.classify_verdict(ev)


def test_governance_and_quarantine_fail_closed() -> None:
    ev = _make_closed_evidence()
    bad_spend = copy.deepcopy(ev)
    bad_spend["governance"]["remote_cloud_spend_usd"] = 1
    with pytest.raises(ValueError, match="remote_cloud_spend_usd"):
        V.classify_verdict(bad_spend)

    bad_q = copy.deepcopy(ev)
    bad_q["governance"]["quarantine_exit_codes"][V.QUARANTINED_COMMITS[0]] = 0
    with pytest.raises(ValueError, match="exit code 1"):
        V.classify_verdict(bad_q)

    bad_flag = copy.deepcopy(ev)
    bad_flag["p4_lean_nogo_verified"] = False
    with pytest.raises(ValueError, match="p4_lean_nogo_verified"):
        V.classify_verdict(bad_flag)

    bad_bool = copy.deepcopy(ev)
    bad_bool["architectures"][0]["bao_link4_compatible"] = 1
    with pytest.raises(TypeError, match="strict bool"):
        V.classify_verdict(bad_bool)
