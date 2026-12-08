"""Frozen Task-0 unit tests for Wave 40 Track W40-D2 pre-registered gate."""

from __future__ import annotations

import copy
import pytest

from verdict import (
    ALLOWED_VERDICTS,
    BRANCH_A_SCHEMES,
    BRANCH_B_SCHEMES,
    SCHEME_CRITERIA_KEYS,
    evaluate_verdict,
    load_design_gate,
)


def _base_evidence() -> dict:
    gate = load_design_gate()
    schemes = {}
    for name in BRANCH_A_SCHEMES + BRANCH_B_SCHEMES:
        schemes[name] = {
            **{k: False for k in SCHEME_CRITERIA_KEYS},
            "has_verified_param_space_non_cc_obstruction": True,
            "has_rigorous_nonperturbative_open_gap": False,
        }
    return {
        "governance": {
            "baseline_commit": gate["baseline_commit"],
            "quarantined_non_ancestors_verified": True,
            "link1_global_verdict": "LINK1-CONDITIONAL",
            "link1_full_pass": False,
            "link3_full_pass": False,
            "link4_day0_pass": False,
            "gate5_credit": "OPEN",
            "fabricated_proxy_spectrum_used": False,
            "paper1_paper2_regulators_kept_distinct": True,
            "refuted_w26_1_excluded": True,
            "remote_cloud_spend_usd": 0,
            "tracked_cloud_runs": 0,
        },
        "verification": {
            "wave25_pinned_files_verified": 5,
            "crosscheck_passed": True,
            "crosscheck_count": 12,
            "lean_passed": True,
            "lean_theorem_count": 12,
            "lean_mutations_killed": 10,
            "lean_mutations_total": 10,
        },
        "schemes": schemes,
    }


def test_design_gate_schema() -> None:
    gate = load_design_gate()
    assert tuple(gate["allowed_verdicts"]) == ALLOWED_VERDICTS
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert len(gate["governance_invariants"]["quarantined_non_ancestors"]) == 3


def test_verdict_scoped_obstruction_closed() -> None:
    ev = _base_evidence()
    res = evaluate_verdict(ev)
    assert res["verdict"] == "SCOPED_OBSTRUCTION_DOOR_D2_CLOSED"
    assert res["integrity_passed"] is True
    assert res["branch_a_all_obstructed"] is True
    assert res["branch_b_all_obstructed"] is True
    assert res["unclosed_open_gap_schemes"] == []


def test_verdict_hold_exact_open_gap_branch_b() -> None:
    ev = _base_evidence()
    ev["schemes"]["B1_lorentzian_nlo_asqg_sm48"]["has_verified_param_space_non_cc_obstruction"] = False
    ev["schemes"]["B1_lorentzian_nlo_asqg_sm48"]["has_rigorous_nonperturbative_open_gap"] = True
    res = evaluate_verdict(ev)
    assert res["verdict"] == "HOLD_EXACT_OPEN_GAP"
    assert res["branch_a_all_obstructed"] is True
    assert res["branch_b_all_obstructed"] is False
    assert res["unclosed_open_gap_schemes"] == ["B1_lorentzian_nlo_asqg_sm48"]


def test_verdict_secondary_open_gap_does_not_override_full_param_space_obstruction() -> None:
    ev = _base_evidence()
    ev["schemes"]["A1_anselmi_fakeon"]["has_rigorous_nonperturbative_open_gap"] = True
    res = evaluate_verdict(ev)
    assert res["verdict"] == "SCOPED_OBSTRUCTION_DOOR_D2_CLOSED"
    assert res["unclosed_open_gap_schemes"] == []


def test_verdict_constructive_breach_requires_all_6_including_cc() -> None:
    ev = _base_evidence()
    target = ev["schemes"]["A1_anselmi_fakeon"]
    for k in SCHEME_CRITERIA_KEYS:
        target[k] = True
    target["has_verified_param_space_non_cc_obstruction"] = False
    res = evaluate_verdict(ev)
    assert res["verdict"] == "CONSTRUCTIVE_DOOR_D2_BREACH"
    assert res["breaching_schemes"] == ["A1_anselmi_fakeon"]

    # Clearing 5 non-CC criteria while failing CC must NOT grant CONSTRUCTIVE_DOOR_D2_BREACH
    ev2 = copy.deepcopy(ev)
    ev2["schemes"]["A1_anselmi_fakeon"]["clears_cc_catastrophe"] = False
    ev2["schemes"]["A1_anselmi_fakeon"]["has_rigorous_nonperturbative_open_gap"] = True
    res2 = evaluate_verdict(ev2)
    assert res2["verdict"] == "HOLD_EXACT_OPEN_GAP"


@pytest.mark.parametrize(
    "field,bad_value",
    [
        ("baseline_commit", "0000000000000000000000000000000000000000"),
        ("quarantined_non_ancestors_verified", False),
        ("link1_global_verdict", "LINK1-PASS"),
        ("link1_full_pass", True),
        ("link3_full_pass", True),
        ("link4_day0_pass", True),
        ("gate5_credit", "CLOSED"),
        ("fabricated_proxy_spectrum_used", True),
        ("paper1_paper2_regulators_kept_distinct", False),
        ("refuted_w26_1_excluded", False),
        ("remote_cloud_spend_usd", 1),
        ("tracked_cloud_runs", 1),
    ],
)
def test_governance_fail_closed(field: str, bad_value: object) -> None:
    ev = _base_evidence()
    ev["governance"][field] = bad_value
    with pytest.raises(ValueError, match="Governance/integrity gate failed"):
        evaluate_verdict(ev)


@pytest.mark.parametrize(
    "field,bad_value",
    [
        ("wave25_pinned_files_verified", 4),
        ("crosscheck_passed", False),
        ("crosscheck_count", 5),
        ("lean_passed", False),
        ("lean_theorem_count", 9),
        ("lean_mutations_killed", 7),
    ],
)
def test_verification_floors_fail_closed(field: str, bad_value: object) -> None:
    ev = _base_evidence()
    ev["verification"][field] = bad_value
    with pytest.raises(ValueError, match="Governance/integrity gate failed"):
        evaluate_verdict(ev)


def test_inconsistent_scheme_rejected() -> None:
    ev = _base_evidence()
    for k in SCHEME_CRITERIA_KEYS:
        ev["schemes"]["B1_lorentzian_nlo_asqg_sm48"][k] = True
    # Still marked obstructed -> inconsistent
    with pytest.raises(ValueError, match="Inconsistent record"):
        evaluate_verdict(ev)
