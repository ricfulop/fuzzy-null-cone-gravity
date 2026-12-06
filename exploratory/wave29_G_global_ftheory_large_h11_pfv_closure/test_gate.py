"""Frozen Task-0 Gate Unit Tests for Wave 29 Track W29-G.

Validates design_gate.json schema, strict RFC-8259 JSON enforcement, all three verdict
outcomes, fail-closed rejection of fabricated proxy spectra and refuted W26-1 dependencies,
verification-gate gating, and SHA-256 identity of the audited Wave 25 A5/A1c/A2d/A3g
Link-1 baseline files.

This file is frozen at Task 0 and MUST remain byte-identical through final verification.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
import pytest

import verdict as V

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent


def _base_obstruction_grades() -> dict[str, str]:
    return {
        "P1_global_tadpole_and_sm_escape": "OBSTRUCTED_TADPOLE_WHITNEY_BACKFIRE_AND_SM_GAP",
        "P2_kklt_lambda_cmp_tadpole_vise": "OBSTRUCTED_GLOBAL_KKLT_VISE_WITH_SCOPED_FRONTIER",
        "P3_non_antid3_uplift_and_ftheory": "OBSTRUCTED_TBRANE_AND_KKLT_FTERM_CONTROL_WALLS",
        "P4_wave25_link1_eft_gate": "DIAGNOSTIC_WEAK_IIB_WAVE25_LINK1_ADMISSIBLE_ZERO_UNIFIED_SURVIVORS",
        "V1_crosscheck_and_lean": "PASS",
        "V2_repro_figures_hygiene": "PASS",
    }


def _base_survivor_grades() -> dict[str, str]:
    return {
        "P1_global_tadpole_and_sm_escape": "PASS_GLOBAL_MODEL_QGT504_BDGL_QREM_SM",
        "P2_kklt_lambda_cmp_tadpole_vise": "PASS_SIMULTANEOUS_CMP_LAMBDA_OBS_AND_TADPOLE",
        "P3_non_antid3_uplift_and_ftheory": "PASS_CONTROLLED_NON_ANTID3_DS_WITH_LAMBDA_OBS",
        "P4_wave25_link1_eft_gate": "SURVIVES_WAVE25_LINK1_UNIFIED",
        "V1_crosscheck_and_lean": "PASS",
        "V2_repro_figures_hygiene": "PASS",
    }


def test_design_gate_schema_and_policy() -> None:
    gate = V.load_gate()
    assert gate["track_code"] == "W29-G"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["compute_policy"]["tracked_runs_count"] == 0
    assert gate["compute_policy"]["local_cpu_only"] is True
    assert gate["link1_baseline_policy"]["forbid_refuted_w26_1_baseline"] is True
    assert gate["frozen_physics_thresholds"]["forbid_fabricated_proxy_spectrum"] is True
    assert set(gate["tasks"].keys()) == set(V.REQUIRED_TASKS)
    assert gate["verdict_classes"] == [
        V.VERDICT_SURVIVOR,
        V.VERDICT_SCOPED_OBSTRUCTION,
        V.VERDICT_HOLD_OPEN_GAP,
    ]


def test_pinned_wave25_link1_baseline_hashes_exist_when_in_repo() -> None:
    gate = V.load_gate()
    pins = gate["pinned_wave25_link1_sha256"]
    assert len(pins) == 8
    if (REPO_ROOT / "exploratory" / "wave25_A5_common_cross_channel_cert").is_dir():
        for rel_path, expected_sha in pins.items():
            full = REPO_ROOT / rel_path
            assert full.is_file(), f"Missing audited Wave 25 Link-1 file: {rel_path}"
            actual_sha = hashlib.sha256(full.read_bytes()).hexdigest()
            assert actual_sha == expected_sha, f"SHA-256 mismatch for {rel_path}"


def test_strict_rfc8259_json_rejects_bad_inputs() -> None:
    for bad in ('{"a": NaN}', '{"a": Infinity}', '{"a": -Infinity}', '{"a": 1, "a": 2}'):
        with pytest.raises(ValueError):
            V.strict_json_loads(bad)
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": float("nan")})
    with pytest.raises(ValueError):
        V.assert_strict_finite_json({"x": [1.0, float("inf")]})


def test_verdict_survivor_branch() -> None:
    res = V.compute_verdict(
        _base_survivor_grades(),
        unified_survivor_count=1,
        link1_admissible_unified_count=1,
        link4_day0_survives_unified_count=1,
        fabricated_proxy_spectrum_used=False,
        w26_1_dependency_used=False,
    )
    assert res["verdict"] == V.VERDICT_SURVIVOR
    assert res["link3_full_pass_claimed"] is True
    assert res["link4_day0_pass_claimed"] is True
    assert res["gate_5_credit"] == "EARNED_DAY0_DERIVED"


def test_verdict_scoped_obstruction_branch() -> None:
    res = V.compute_verdict(
        _base_obstruction_grades(),
        unified_survivor_count=0,
        link1_admissible_unified_count=0,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
        w26_1_dependency_used=False,
    )
    assert res["verdict"] == V.VERDICT_SCOPED_OBSTRUCTION
    assert res["link3_full_pass_claimed"] is False
    assert res["link4_day0_pass_claimed"] is False
    assert res["gate_5_credit"] == "OPEN"


def test_verdict_fail_closed_on_proxy_or_w26_1_or_verification() -> None:
    res_proxy = V.compute_verdict(
        _base_survivor_grades(),
        unified_survivor_count=1,
        link1_admissible_unified_count=1,
        link4_day0_survives_unified_count=1,
        fabricated_proxy_spectrum_used=True,
        w26_1_dependency_used=False,
    )
    assert res_proxy["verdict"] == V.VERDICT_HOLD_OPEN_GAP
    assert res_proxy["link3_full_pass_claimed"] is False
    assert res_proxy["link4_day0_pass_claimed"] is False
    assert res_proxy["gate_5_credit"] == "OPEN"

    res_w26 = V.compute_verdict(
        _base_survivor_grades(),
        unified_survivor_count=1,
        link1_admissible_unified_count=1,
        link4_day0_survives_unified_count=1,
        fabricated_proxy_spectrum_used=False,
        w26_1_dependency_used=True,
    )
    assert res_w26["verdict"] == V.VERDICT_HOLD_OPEN_GAP
    assert "refuted_w26_1_baseline_forbidden" in res_w26["reasons"]

    for vkey in ("V1_crosscheck_and_lean", "V2_repro_figures_hygiene"):
        g = _base_obstruction_grades()
        g[vkey] = "FAIL"
        res_v = V.compute_verdict(
            g,
            unified_survivor_count=0,
            link1_admissible_unified_count=0,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
        assert res_v["verdict"] == V.VERDICT_HOLD_OPEN_GAP

    g_open = _base_obstruction_grades()
    g_open["P2_kklt_lambda_cmp_tadpole_vise"] = "OPEN"
    res_open = V.compute_verdict(
        g_open,
        unified_survivor_count=0,
        link1_admissible_unified_count=0,
        link4_day0_survives_unified_count=0,
        fabricated_proxy_spectrum_used=False,
    )
    assert res_open["verdict"] == V.VERDICT_HOLD_OPEN_GAP


def test_inconsistent_counts_and_grades_rejected() -> None:
    with pytest.raises(ValueError):
        V.compute_verdict(
            _base_obstruction_grades(),
            unified_survivor_count=1,
            link1_admissible_unified_count=0,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
    with pytest.raises(ValueError):
        V.compute_verdict(
            _base_survivor_grades(),
            unified_survivor_count=1,
            link1_admissible_unified_count=2,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
    with pytest.raises(ValueError):
        V.compute_verdict(
            _base_survivor_grades(),
            unified_survivor_count=0,
            link1_admissible_unified_count=0,
            link4_day0_survives_unified_count=0,
            fabricated_proxy_spectrum_used=False,
        )
