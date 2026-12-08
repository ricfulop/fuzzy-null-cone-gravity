"""Frozen Task-0 gate tests for Wave 44 Track 3 (W44-SCATTER).

Verifies design_gate.json schema and exercises all 5 verdict branches of verdict.py
before any production sweep runs.
"""
from __future__ import annotations

import copy
import sys
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402


def _all_true_base(gate: dict) -> dict:
    return {
        "scope_invariants": {k: True for k in gate["scope_invariants"]},
        "deliverables": {k: True for k in gate["deliverables"]},
        "pillar_S1": {
            **{k: True for k in gate["pillar_S1"]["required_checks"]},
            "S1_DECOUPLES": False,
            "S1_IR_AMPLIFICATION_OBSTRUCTION": True,
        },
        "pillar_S2": {
            **{k: True for k in gate["pillar_S2"]["required_checks"]},
            "S2_ALL_MECHANISMS_OBSTRUCTED": False,
            "mechanisms": {
                m: {
                    **{c: (m == "mech_b_regge_continuum") for c in gate["pillar_S2"]["per_mechanism_pass_criteria"]},
                    "pole_free_continuum": (m in ("mech_a_mandelstam_ds", "mech_b_regge_continuum")),
                }
                for m in gate["pillar_S2"]["mechanisms"]
            },
        },
    }


def test_design_gate_strict_schema() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    assert gate["track_id"] == "W44-SCATTER"
    assert gate["wave"] == 44
    assert gate["git_baseline"]["base_commit"] == "9a62ab4147278e8bb5a6a19fb6c58462354e852f"
    assert len(gate["git_baseline"]["quarantined_non_ancestors"]) == 3
    assert gate["compute_policy"]["remote_cloud_usd"] == 0
    assert gate["compute_policy"]["gpu_spend_usd"] == 0
    assert gate["pinned_read_only_inputs_sha256"][
        "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json"
    ] == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
    assert set(gate["verdict_rules"]["outcomes"]) == {
        "SCATTER_BREAKTHROUGH_W261R2_ADMISSIBLE",
        "PARTIAL_S1_OR_S2_ONLY",
        "DOUBLE_OBSTRUCTION_EXACT_NOGO",
        "HOLD_OPEN_GAP",
        "REFUTED",
    }
    assert gate["honest_scope_policy"]["full_gravitational_consistency_claimed"] is False
    assert gate["honest_scope_policy"]["paper_regulators_equated"] is False
    assert gate["honest_scope_policy"]["refuted_w26_1_cited_as_valid"] is False


def test_verdict_breakthrough_both_pass() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_true_base(gate)
    inp["pillar_S1"]["S1_DECOUPLES"] = True
    inp["pillar_S1"]["S1_IR_AMPLIFICATION_OBSTRUCTION"] = False
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "SCATTER_BREAKTHROUGH_W261R2_ADMISSIBLE"
    assert res["flags"]["S1_DECOUPLES"] is True
    assert res["flags"]["S2_COMPLETION_PASS"] is True
    assert res["flags"]["S2_POLE_FREE_CONTINUUM_PASS"] is True


def test_verdict_partial_s2_pass_s1_obstructed() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_true_base(gate)
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "PARTIAL_S1_OR_S2_ONLY"
    assert res["sub_verdict"] == "S2_POLE_FREE_CONTINUUM_W261R2_ADMISSIBLE_WITH_S1_IR_OBSTRUCTION"
    assert res["flags"]["S1_IR_AMPLIFICATION_OBSTRUCTION"] is True
    assert res["flags"]["S2_COMPLETION_PASS"] is True


def test_verdict_partial_s1_pass_s2_obstructed() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_true_base(gate)
    inp["pillar_S1"]["S1_DECOUPLES"] = True
    inp["pillar_S1"]["S1_IR_AMPLIFICATION_OBSTRUCTION"] = False
    inp["pillar_S2"]["S2_ALL_MECHANISMS_OBSTRUCTED"] = True
    for m in inp["pillar_S2"]["mechanisms"].values():
        m["w26_1r2_admissible"] = False
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "PARTIAL_S1_OR_S2_ONLY"
    assert res["sub_verdict"] == "S1_DECOUPLES_WITH_S2_OBSTRUCTION"


def test_verdict_double_obstruction() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_true_base(gate)
    inp["pillar_S2"]["S2_ALL_MECHANISMS_OBSTRUCTED"] = True
    for m in inp["pillar_S2"]["mechanisms"].values():
        m["coupled_unitarity_J0_20"] = False
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "DOUBLE_OBSTRUCTION_EXACT_NOGO"
    assert res["flags"]["S1_IR_AMPLIFICATION_OBSTRUCTION"] is True
    assert res["flags"]["S2_ALL_MECHANISMS_OBSTRUCTED"] is True


def test_verdict_refuted_on_scope_or_contradiction() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_true_base(gate)
    inp["scope_invariants"]["S.file_scope"] = False
    assert V.evaluate(inp, gate)["verdict"] == "REFUTED"

    inp2 = _all_true_base(gate)
    inp2["pillar_S1"]["S1_DECOUPLES"] = True
    assert V.evaluate(inp2, gate)["verdict"] == "REFUTED"

    inp3 = _all_true_base(gate)
    inp3["pillar_S1"]["S1.laurent_identity_certified"] = False
    assert V.evaluate(inp3, gate)["verdict"] == "REFUTED"


def test_verdict_hold_on_missing_deliverable_or_inconclusive() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_true_base(gate)
    inp["deliverables"]["D.lean_clean"] = False
    assert V.evaluate(inp, gate)["verdict"] == "HOLD_OPEN_GAP"

    inp2 = copy.deepcopy(_all_true_base(gate))
    inp2["pillar_S1"]["S1_IR_AMPLIFICATION_OBSTRUCTION"] = False
    assert V.evaluate(inp2, gate)["verdict"] == "HOLD_OPEN_GAP"
