"""Task-0 frozen gate tests for Wave 32 Track W32-N1.

Verifies design_gate.json schema, all 3 verdict reachability branches,
governance tamper rejection, and strict RFC-8259 JSON discipline.
Do not modify after the Task-0 freeze commit.
"""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import pytest

from verdict import (
    REQUIRED_CONCRETE_N1_CLASSES,
    REQUIRED_PILLARS,
    VALID_VERDICTS,
    VERDICT_HOLD,
    VERDICT_OBSTRUCTION,
    VERDICT_SURVIVOR,
    contains_banned_token,
    evaluate_verdict,
    load_strict_json,
)

ROOT = Path(__file__).resolve().parent
GATE_PATH = ROOT / "design_gate.json"


def _base_summary() -> dict[str, Any]:
    return {
        "fabricated_proxy_spectrum_used": False,
        "w26_1_dependency_used": False,
        "quarantine_all_exit_1": True,
        "remote_cloud_spend_usd": 0,
        "tracked_cloud_runs": 0,
        "wave25_link1_pins_verified": True,
        "pillars": {name: {"status": "COMPLETE"} for name in REQUIRED_PILLARS},
        "concrete_n1_class_verdicts": {
            cls_name: "SCOPED_OBSTRUCTION" for cls_name in REQUIRED_CONCRETE_N1_CLASSES
        },
        "unified_survivor_count": 0,
        "residual_open_corners_count": 3,
        "v1a_crosscheck_passed": True,
        "v1b_lean_passed": True,
        "v2_hygiene_figures_passed": True,
        "lean_mutations_rejected": 8,
        "link1_full_pass_granted": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
    }


def test_design_gate_schema_and_hygiene() -> None:
    gate = load_strict_json(GATE_PATH)
    assert gate["track_id"] == "wave32_N1_strong_coupling_ftheory_n1_closure"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert tuple(gate["verdict_enum"]) == VALID_VERDICTS
    assert tuple(gate["required_pillars"]) == REQUIRED_PILLARS
    assert tuple(gate["concrete_n1_classes_audited"]) == REQUIRED_CONCRETE_N1_CLASSES
    assert gate["governance"]["remote_cloud_spend_usd"] == 0
    assert gate["governance"]["tracked_cloud_runs"] == 0
    assert gate["governance"]["fabricated_proxy_spectrum_allowed"] is False
    assert gate["governance"]["refuted_w26_1_dependency_allowed"] is False
    assert len(gate["audited_wave25_link1_pins"]) == 6
    assert not contains_banned_token(GATE_PATH.read_text(encoding="utf-8"))


def test_verdict_reachability_scoped_obstruction() -> None:
    res = evaluate_verdict(_base_summary())
    assert res["verdict"] == VERDICT_OBSTRUCTION
    assert res["unified_survivor_count"] == 0
    assert res["concrete_n1_obstructed_count"] == len(REQUIRED_CONCRETE_N1_CLASSES)
    assert res["gate_5_credit"] == "OPEN"


def test_verdict_reachability_survivor() -> None:
    s = _base_summary()
    s["concrete_n1_class_verdicts"]["LT22_E6_dP4"] = "SURVIVOR"
    s["unified_survivor_count"] = 1
    s["link1_full_pass_granted"] = True
    s["link3_full_pass_claimed"] = True
    s["link4_day0_pass_claimed"] = True
    s["gate_5_credit"] = "CLOSED"
    res = evaluate_verdict(s)
    assert res["verdict"] == VERDICT_SURVIVOR
    assert res["unified_survivor_count"] == 1


def test_verdict_reachability_hold_on_open_concrete_class() -> None:
    s = _base_summary()
    s["concrete_n1_class_verdicts"]["LT22_E6_dP4"] = "HOLD_EXACT_OPEN_GAP"
    res = evaluate_verdict(s)
    assert res["verdict"] == VERDICT_HOLD
    assert res["concrete_n1_hold_count"] == 1


def test_verdict_hold_on_failed_verification_or_insufficient_lean_mutations() -> None:
    s = _base_summary()
    s["lean_mutations_rejected"] = 5
    assert evaluate_verdict(s)["verdict"] == VERDICT_HOLD

    s2 = _base_summary()
    s2["v1a_crosscheck_passed"] = False
    assert evaluate_verdict(s2)["verdict"] == VERDICT_HOLD


def test_verdict_hold_if_survivor_lacks_link1_full_pass() -> None:
    s = _base_summary()
    s["concrete_n1_class_verdicts"]["LT22_E6_dP4"] = "SURVIVOR"
    s["unified_survivor_count"] = 1
    s["link1_full_pass_granted"] = False
    assert evaluate_verdict(s)["verdict"] == VERDICT_HOLD


@pytest.mark.parametrize(
    "mutator",
    [
        lambda d: d.__setitem__("fabricated_proxy_spectrum_used", True),
        lambda d: d.__setitem__("w26_1_dependency_used", True),
        lambda d: d.__setitem__("quarantine_all_exit_1", False),
        lambda d: d.__setitem__("remote_cloud_spend_usd", 1),
        lambda d: d.__setitem__("tracked_cloud_runs", 1),
        lambda d: d.__setitem__("wave25_link1_pins_verified", False),
        lambda d: d.__setitem__("link3_full_pass_claimed", True),
        lambda d: d.__setitem__("link4_day0_pass_claimed", True),
        lambda d: d.__setitem__("gate_5_credit", "CLOSED"),
        lambda d: d.__setitem__("bad_float", float("nan")),
        lambda d: d.__setitem__("bad_inf", float("inf")),
    ],
)
def test_governance_and_finiteness_tamper_rejection(mutator: Any) -> None:
    s = copy.deepcopy(_base_summary())
    mutator(s)
    with pytest.raises(ValueError):
        evaluate_verdict(s)


def test_banned_token_rejection() -> None:
    s = _base_summary()
    bad_tok = "".join((chr(79), chr(82), chr(88)))
    s["pillars"][REQUIRED_PILLARS[0]]["note"] = f"leak {bad_tok}"
    with pytest.raises(ValueError, match="banned"):
        evaluate_verdict(s)
