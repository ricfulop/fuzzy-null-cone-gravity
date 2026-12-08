"""Frozen Task-0 gate tests for Wave 46 Track 3 (W46-EIKONAL-BRIDGE).

Committed at Task-0 alongside design_gate.json and verdict.py before any
production sweep and never modified afterwards.
"""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import pytest

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402


def _all_pass_inputs() -> dict:
    gate = V.load_strict_json(V.DESIGN_PATH)
    return {
        "schema_version": "w46_eikonal_bridge_verdict_inputs_v1",
        "scope_invariants": {k: True for k in gate["scope_invariants"]},
        "deliverables": {k: True for k in gate["deliverables"]},
        "pillar_E1": {
            **{k: True for k in gate["pillar_E1_acv_eikonal_resummation"]["required_checks"]},
            **{k: True for k in gate["pillar_E1_acv_eikonal_resummation"]["outcome_flags"]},
        },
        "pillar_E2": {
            **{k: True for k in gate["pillar_E2_tidal_horizon_crossover"]["required_checks"]},
            **{k: True for k in gate["pillar_E2_tidal_horizon_crossover"]["outcome_flags"]},
        },
        "pillar_E3": {
            **{k: True for k in gate["pillar_E3_principal3d_horizon_bridge"]["required_checks"]},
            **{k: True for k in gate["pillar_E3_principal3d_horizon_bridge"]["outcome_flags"]},
        },
    }


def test_design_gate_schema_and_honest_scope() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    assert gate["track_id"] == "W46-EIKONAL-BRIDGE"
    assert gate["baseline_commit"] == "a3877c2a74acfb918fc71d9095581578be6c5df8"
    assert len(gate["quarantined_commits"]) == 3
    assert set(gate["verdict_labels"]) == {
        "EIKONAL_UNITARY_BRIDGE_VERIFIED",
        "PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY",
        "OBSTRUCTED_EIKONAL_CAUSALITY_OR_UNITARITY_FAIL",
        "REFUTED",
        "HOLD_OPEN_GAP",
    }
    pol = gate["honest_scope_policy"]
    assert pol["regulators_paper1_paper2_equated"] is False
    assert pol["regulators_identified_with_level_k"] is False
    assert pol["full_4d_qg_consistency_claimed"] is False
    assert pol["black_hole_interior_microstate_consistency_claimed"] is False
    assert pol["refuted_w26_1_cited"] is False
    assert pol["remote_cloud_gpu_spend_usd"] == 0.0


def test_verdict_full_verified() -> None:
    res = V.evaluate(_all_pass_inputs())
    assert res["verdict"] == "EIKONAL_UNITARY_BRIDGE_VERIFIED"
    assert res["sub_verdict"] == "SM48_ACV_EIKONAL_UNITARY_CAUSAL_EXTERIOR_AND_PRINCIPAL3D_BRIDGE_COMPATIBLE"
    assert all(res["flags"].values())


def test_verdict_obstructed_unitarity_outer_fail() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E1"]["E1_UNITARITY_EXTERIOR_GE_RS"] = False
    inp["pillar_E1"]["E1_UNITARITY_OUTER_GE_2RS"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "OBSTRUCTED_EIKONAL_CAUSALITY_OR_UNITARITY_FAIL"
    assert res["sub_verdict"] == "EXTERIOR_EIKONAL_UNITARITY_FAIL"


def test_verdict_obstructed_causality_outer_fail() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E1"]["E1_CAUSALITY_EXTERIOR_GE_RS"] = False
    inp["pillar_E1"]["E1_CAUSALITY_OUTER_GE_2RS"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "OBSTRUCTED_EIKONAL_CAUSALITY_OR_UNITARITY_FAIL"
    assert res["sub_verdict"] == "EXTERIOR_CEMZ_CAUSALITY_TIME_ADVANCE_FAIL"


def test_verdict_obstructed_both_unitarity_and_causality_fail() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E1"]["E1_UNITARITY_EXTERIOR_GE_RS"] = False
    inp["pillar_E1"]["E1_UNITARITY_OUTER_GE_2RS"] = False
    inp["pillar_E1"]["E1_CAUSALITY_EXTERIOR_GE_RS"] = False
    inp["pillar_E1"]["E1_CAUSALITY_OUTER_GE_2RS"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "OBSTRUCTED_EIKONAL_CAUSALITY_OR_UNITARITY_FAIL"
    assert res["sub_verdict"] == "EXTERIOR_UNITARITY_AND_CEMZ_CAUSALITY_FAIL"


def test_verdict_partial_near_horizon_collar_unitarity_fail() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E1"]["E1_UNITARITY_EXTERIOR_GE_RS"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY"
    assert res["sub_verdict"] == "UNITARY_CAUSAL_OUTER_GE_2RS_ONLY_NEAR_HORIZON_COLLAR_FAIL"


def test_verdict_partial_near_horizon_collar_causality_fail() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E1"]["E1_CAUSALITY_EXTERIOR_GE_RS"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY"
    assert res["sub_verdict"] == "UNITARY_CAUSAL_OUTER_GE_2RS_ONLY_NEAR_HORIZON_COLLAR_FAIL"


def test_verdict_partial_e3_bridge_mismatch() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E3"]["E3_BRIDGE_COMPATIBLE"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY"
    assert res["sub_verdict"] == "EXTERIOR_EIKONAL_PASS_BUT_PRINCIPAL3D_BRIDGE_MISMATCH"


def test_verdict_partial_e2_crossover_incomplete() -> None:
    inp = _all_pass_inputs()
    inp["pillar_E2"]["E2_CROSSOVER_PASS"] = False
    res = V.evaluate(inp)
    assert res["verdict"] == "PARTIAL_EIKONAL_OUTSIDE_HORIZON_ONLY"
    assert res["sub_verdict"] == "EXTERIOR_EIKONAL_PASS_BUT_E2_CROSSOVER_INCOMPLETE"


def test_verdict_refuted_on_scope_failure() -> None:
    for key in _all_pass_inputs()["scope_invariants"]:
        inp = _all_pass_inputs()
        inp["scope_invariants"][key] = False
        res = V.evaluate(inp)
        assert res["verdict"] == "REFUTED"
        assert any(key in r for r in res["reasons"])


def test_verdict_refuted_on_required_check_false() -> None:
    for pillar, key in (
        ("pillar_E1", "E1.cemz_negative_control_detected"),
        ("pillar_E2", "E2.s_bh_dominance_scale_bracketed"),
        ("pillar_E3", "E3.honest_bh_interior_boundary_enforced"),
    ):
        inp = _all_pass_inputs()
        inp[pillar][key] = False
        res = V.evaluate(inp)
        assert res["verdict"] == "REFUTED"
        assert any(key in r for r in res["reasons"])


def test_verdict_refuted_on_domain_monotonicity_contradiction() -> None:
    inp1 = _all_pass_inputs()
    inp1["pillar_E1"]["E1_UNITARITY_EXTERIOR_GE_RS"] = True
    inp1["pillar_E1"]["E1_UNITARITY_OUTER_GE_2RS"] = False
    res1 = V.evaluate(inp1)
    assert res1["verdict"] == "REFUTED"
    assert "e1_domain_monotonicity_contradiction" in res1["reasons"]

    inp2 = _all_pass_inputs()
    inp2["pillar_E1"]["E1_CAUSALITY_EXTERIOR_GE_RS"] = True
    inp2["pillar_E1"]["E1_CAUSALITY_OUTER_GE_2RS"] = False
    res2 = V.evaluate(inp2)
    assert res2["verdict"] == "REFUTED"
    assert "e1_domain_monotonicity_contradiction" in res2["reasons"]


def test_verdict_hold_on_deliverable_failure() -> None:
    for key in _all_pass_inputs()["deliverables"]:
        inp = _all_pass_inputs()
        inp["deliverables"][key] = False
        res = V.evaluate(inp)
        assert res["verdict"] == "HOLD_OPEN_GAP"
        assert any(key in r for r in res["reasons"])


def test_verdict_hold_on_missing_required_or_outcome_flag() -> None:
    inp1 = _all_pass_inputs()
    del inp1["pillar_E1"]["E1.overlap_pole_sum_vs_regge_certified"]
    assert V.evaluate(inp1)["verdict"] == "HOLD_OPEN_GAP"

    inp2 = _all_pass_inputs()
    inp2["pillar_E3"]["E3_BRIDGE_COMPATIBLE"] = None
    assert V.evaluate(inp2)["verdict"] == "HOLD_OPEN_GAP"


def test_refuted_takes_precedence_over_hold_and_obstructed() -> None:
    inp = _all_pass_inputs()
    inp["scope_invariants"]["S.file_scope"] = False
    inp["deliverables"]["D.lean_clean"] = False
    inp["pillar_E1"]["E1_UNITARITY_EXTERIOR_GE_RS"] = False
    inp["pillar_E1"]["E1_UNITARITY_OUTER_GE_2RS"] = False
    assert V.evaluate(inp)["verdict"] == "REFUTED"


def test_hold_takes_precedence_over_obstructed() -> None:
    inp = _all_pass_inputs()
    inp["deliverables"]["D.pytest_clean"] = False
    inp["pillar_E1"]["E1_UNITARITY_EXTERIOR_GE_RS"] = False
    inp["pillar_E1"]["E1_UNITARITY_OUTER_GE_2RS"] = False
    assert V.evaluate(inp)["verdict"] == "HOLD_OPEN_GAP"


def test_strict_json_rejects_nan_and_inf(tmp_path: Path) -> None:
    bad = tmp_path / "bad.json"
    bad.write_text('{"x": NaN}\n', encoding="utf-8")
    with pytest.raises(ValueError, match="non-finite"):
        V.load_strict_json(bad)

    with pytest.raises(ValueError):
        V.dump_strict_json({"x": float("inf")})


def test_verdict_deterministic_and_cli_roundtrip(tmp_path: Path) -> None:
    inp = _all_pass_inputs()
    s1 = V.dump_strict_json(V.evaluate(copy.deepcopy(inp)))
    s2 = V.dump_strict_json(V.evaluate(copy.deepcopy(inp)))
    assert s1 == s2

    in_file = tmp_path / "in.json"
    out_file = tmp_path / "out.json"
    in_file.write_text(json.dumps(inp), encoding="utf-8")
    assert V.main([str(in_file), str(out_file)]) == 0
    assert out_file.read_text(encoding="utf-8") == s1
