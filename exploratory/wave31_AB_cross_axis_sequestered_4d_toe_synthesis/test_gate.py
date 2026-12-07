"""Frozen Task-0 unit tests for Wave 31 Track W31-AB design gate and verdict reducer."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from verdict import (
    VALID_VERDICTS,
    VERDICT_HOLD,
    VERDICT_SCOPED_OBSTRUCTION,
    VERDICT_SURVIVOR,
    evaluate_verdict,
    load_design_gate,
)

TRACK_DIR = Path(__file__).resolve().parent


def _base_scoped_obstruction_payload() -> dict:
    return {
        "governance": {
            "fabricated_proxy_spectrum_used": False,
            "refuted_w26_1_cited_as_valid": False,
            "quarantine_checks_all_exit_1": True,
            "wave25_handoffs_sha256_verified": True,
            "pdf_grounding_complete": True,
            "task0_frozen_parity_verified": True,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
            "banned_token_hits": 0,
        },
        "verification": {
            "crosscheck_passed": True,
            "crosscheck_zero_local_imports": True,
            "lean_passed": True,
            "lean_pure_init": True,
            "lean_sorry_count": 0,
            "lean_mutations_rejected": 8,
            "figures_count": 2,
            "figures_arial_only": True,
            "figures_300dpi": True,
            "strict_json_verified": True,
            "rk4_crosscheck_max_rel_err": 1e-8,
        },
        "pillar1": {
            "milp_z3_agreement_all": True,
            "audited_cell_count": 11,
            "audited_unsat_count_mode0": 11,
            "audited_unsat_count_mode1": 11,
            "non_cc_mus_verified_all_audited": True,
            "mode1_novel_sat_all_have_open_gaps": True,
            "mode1_constructed_survivor_count": 0,
            "constructed_survivor_all_gates_closed": False,
        },
        "pillar2": {
            "three_loop_five_coupling_used": True,
            "buttazzo_benchmark_max_abs_err": 0.0001,
            "w29l_mh_zero_lambda_abs_err_gev": 0.01,
            "constructed_survivor_count": 0,
            "constructed_survivor_all_gates_closed": False,
            "local_regime_verdicts": {
                "U1_EH": "SCOPED_OBSTRUCTION",
                "U2_fR": "SCOPED_OBSTRUCTION",
                "U3_local_quadratic": "SCOPED_OBSTRUCTION",
                "U4_sym_breaking_masses": "SCOPED_OBSTRUCTION",
            },
            "nonlocal_lorentzian_unimodular_status": "HOLD_EXACT_OPEN_GAP",
        },
        "pillar3": {
            "wave25_floor_anchored": True,
            "link1_full_pass_granted": False,
            "link1_full_pass_strictly_proved": False,
            "subaudit_verdicts": {
                "local_quadratic_stelle_tachyon": "SCOPED_OBSTRUCTION",
                "nonlocal_form_factors": "SCOPED_OBSTRUCTION",
                "cemz_shapiro_causality": "SCOPED_OBSTRUCTION",
                "knorr_platania_as_landscape": "SCOPED_OBSTRUCTION",
            },
        },
        "pillar4": {
            "decision_matrix_row_count": 24,
            "all_links_1_to_4_strictly_closed": False,
            "gate_5_strictly_closed": False,
        },
    }


def test_design_gate_schema_and_strict_json() -> None:
    gate = load_design_gate()
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert len(gate["quarantined_commits"]) == 3
    assert set(gate["wave25_link1_floor_anchors"].keys()) == {"A5", "A1c", "A2d", "A3g"}
    assert gate["provenance_guards"]["fabricated_proxy_spectrum_used_must_be"] is False
    # Verify strict RFC-8259 round-trip without NaN/Inf.
    dumped = json.dumps(gate, allow_nan=False)
    assert json.loads(dumped) == gate


def test_task0_files_contain_zero_banned_tokens() -> None:
    banned = chr(111) + chr(114) + chr(120)
    for fname in ("design_gate.json", "verdict.py", "test_gate.py", "conftest.py"):
        text = (TRACK_DIR / fname).read_text(encoding="utf-8").lower()
        assert banned not in text, f"Banned token detected in {fname}"


def test_scoped_obstruction_verdict_and_flags() -> None:
    res = evaluate_verdict(_base_scoped_obstruction_payload())
    assert res["verdict"] == VERDICT_SCOPED_OBSTRUCTION
    assert res["governance_passed"] is True
    assert res["verification_passed"] is True
    assert res["fabricated_proxy_spectrum_used"] is False
    assert res["link3_full_pass_claimed"] is False
    assert res["link4_day0_pass_claimed"] is False
    assert res["gate_5_credit"] == "OPEN"
    assert res["reasons"] == []


def test_survivor_verdict_requires_all_links_and_gate5_closed() -> None:
    payload = _base_scoped_obstruction_payload()
    payload["pillar1"]["mode1_constructed_survivor_count"] = 1
    payload["pillar1"]["constructed_survivor_all_gates_closed"] = True
    # Without Links 1-4 and Gate 5 closed, must fail-closed to HOLD.
    res_hold = evaluate_verdict(payload)
    assert res_hold["verdict"] == VERDICT_HOLD
    assert res_hold["gate_5_credit"] == "OPEN"

    payload["pillar4"]["all_links_1_to_4_strictly_closed"] = True
    payload["pillar4"]["gate_5_strictly_closed"] = True
    res_surv = evaluate_verdict(payload)
    assert res_surv["verdict"] == VERDICT_SURVIVOR
    assert res_surv["link3_full_pass_claimed"] is True
    assert res_surv["link4_day0_pass_claimed"] is True
    assert res_surv["gate_5_credit"] == "CLOSED"


@pytest.mark.parametrize(
    "mutator",
    [
        lambda p: p["governance"].__setitem__("fabricated_proxy_spectrum_used", True),
        lambda p: p["governance"].__setitem__("refuted_w26_1_cited_as_valid", True),
        lambda p: p["governance"].__setitem__("quarantine_checks_all_exit_1", False),
        lambda p: p["governance"].__setitem__("wave25_handoffs_sha256_verified", False),
        lambda p: p["governance"].__setitem__("remote_cloud_spend_usd", 1),
        lambda p: p["governance"].__setitem__("banned_token_hits", 1),
        lambda p: p["verification"].__setitem__("lean_mutations_rejected", 5),
        lambda p: p["verification"].__setitem__("lean_sorry_count", 1),
        lambda p: p["verification"].__setitem__("crosscheck_zero_local_imports", False),
        lambda p: p["verification"].__setitem__("figures_arial_only", False),
        lambda p: p["verification"].__setitem__("rk4_crosscheck_max_rel_err", 1e-4),
        lambda p: p["pillar1"].__setitem__("audited_unsat_count_mode1", 10),
        lambda p: p["pillar1"].__setitem__("milp_z3_agreement_all", False),
        lambda p: p["pillar2"].__setitem__("three_loop_five_coupling_used", False),
        lambda p: p["pillar2"]["local_regime_verdicts"].__setitem__(
            "U2_fR", "HOLD_EXACT_OPEN_GAP"
        ),
        lambda p: p["pillar3"]["subaudit_verdicts"].__setitem__(
            "cemz_shapiro_causality", "HOLD_EXACT_OPEN_GAP"
        ),
        lambda p: p["pillar4"].__setitem__("decision_matrix_row_count", 19),
    ],
)
def test_fail_closed_on_tamper(mutator) -> None:
    payload = copy.deepcopy(_base_scoped_obstruction_payload())
    mutator(payload)
    res = evaluate_verdict(payload)
    assert res["verdict"] == VERDICT_HOLD
    assert len(res["reasons"]) >= 1
