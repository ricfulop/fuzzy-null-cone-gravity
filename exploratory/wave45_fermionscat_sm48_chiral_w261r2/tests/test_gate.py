"""Frozen Task-0 gate tests for Wave 45 Track 3 (W45-FERMIONSCAT).

Verifies design_gate.json schema and exercises all 5 verdict branches of
verdict.py before any production sweep runs.
"""
from __future__ import annotations

import copy
import sys
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
if str(LANE) not in sys.path:
    sys.path.insert(0, str(LANE))

import verdict as V  # noqa: E402


def _all_pass_base(gate: dict) -> dict:
    return {
        "scope_invariants": {k: True for k in gate["scope_invariants"]},
        "deliverables": {k: True for k in gate["deliverables"]},
        "pillar_P1": {
            **{k: True for k in gate["pillar_P1_chiral_5channel_smatrix"]["required_checks"]},
            "P1_ALL_OBSTRUCTED": False,
            "mechanisms": {
                m: {
                    **{
                        c: True
                        for c in gate["pillar_P1_chiral_5channel_smatrix"]["per_mechanism_pass_criteria"]
                    },
                    "pole_free_continuum": (m == "mech_b_sm48_pole_free"),
                }
                for m in gate["pillar_P1_chiral_5channel_smatrix"]["mechanisms"]
            },
        },
        "pillar_P2": {
            **{k: True for k in gate["pillar_P2_species_scale_unitarity"]["required_checks"]},
            "P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS": True,
            "P2_SPECIES_TIGHT_BELOW_1E17": False,
            "P2_SPECIES_OBSTRUCTED_BELOW_SMG": False,
        },
        "pillar_P3": {
            k: True for k in gate["pillar_P3_live_w261r2_taylor_and_boundaries"]["required_checks"]
        },
    }


def test_design_gate_strict_schema() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    assert gate["track_id"] == "W45-FERMIONSCAT"
    assert gate["wave"] == 45
    assert gate["git_baseline"]["base_commit"] == "3241bf0a5cd758179e5495d98673a57e67ecb6e3"
    assert len(gate["git_baseline"]["quarantined_non_ancestors"]) == 3
    assert gate["compute_policy"]["remote_cloud_usd"] == 0
    assert gate["compute_policy"]["gpu_spend_usd"] == 0
    assert gate["pinned_read_only_inputs_sha256"][
        "exploratory/wave43_w26_1r2_uv_gate_patch/results/gate_bounds.json"
    ] == "eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1"
    assert gate["sm48_constants"]["N_f_weyl"] == 48
    assert gate["sm48_constants"]["c_W_exact"] == "73/30"
    assert set(gate["verdict_rules"]["outcomes"]) == {
        "SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE",
        "PARTIAL_FERMION_SCATTER_OR_SPECIES_BOUNDED",
        "OBSTRUCTED_SM48_FERMION_NOGO",
        "HOLD_OPEN_GAP",
        "REFUTED",
    }
    assert gate["honest_scope_policy"]["full_gravitational_consistency_claimed"] is False
    assert gate["honest_scope_policy"]["paper_regulators_equated"] is False
    assert gate["honest_scope_policy"]["refuted_w26_1_cited_as_valid"] is False
    assert gate["honest_scope_policy"]["link1_full_pass_claimed"] is False


def test_verdict_admissible_pole_free() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_pass_base(gate)
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE"
    assert res["sub_verdict"] == "POLE_FREE_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING"
    assert res["flags"]["P1_POLE_FREE_PASS"] is True
    assert res["flags"]["P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS"] is True


def test_verdict_admissible_hybrid_only() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_pass_base(gate)
    inp["pillar_P1"]["mechanisms"]["mech_b_sm48_pole_free"]["w26_1r2_admissible_all_sectors"] = False
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE"
    assert res["sub_verdict"] == "HYBRID_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING"
    assert res["flags"]["P1_POLE_FREE_PASS"] is False


def test_verdict_partial_species_tight_or_partial_criteria() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_pass_base(gate)
    inp["pillar_P2"]["P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS"] = False
    inp["pillar_P2"]["P2_SPECIES_TIGHT_BELOW_1E17"] = True
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "PARTIAL_FERMION_SCATTER_OR_SPECIES_BOUNDED"
    assert res["sub_verdict"] == "W261R2_ADMISSIBLE_AT_SMG_BUT_SPECIES_CEILING_LE_1E17_GEV"

    inp2 = _all_pass_base(gate)
    for m in inp2["pillar_P1"]["mechanisms"].values():
        m["w26_1r2_admissible_all_sectors"] = False
    res2 = V.evaluate(inp2, gate)
    assert res2["verdict"] == "PARTIAL_FERMION_SCATTER_OR_SPECIES_BOUNDED"
    assert res2["sub_verdict"] == "PARTIAL_5CHANNEL_SCATTER_ONLY"


def test_verdict_obstructed_nogo() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_pass_base(gate)
    inp["pillar_P1"]["P1_ALL_OBSTRUCTED"] = True
    for m in inp["pillar_P1"]["mechanisms"].values():
        m["nonlinear_unitarity_J30_and_59_2"] = False
        m["w26_1r2_admissible_all_sectors"] = False
    res = V.evaluate(inp, gate)
    assert res["verdict"] == "OBSTRUCTED_SM48_FERMION_NOGO"

    inp2 = _all_pass_base(gate)
    inp2["pillar_P2"]["P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS"] = False
    inp2["pillar_P2"]["P2_SPECIES_OBSTRUCTED_BELOW_SMG"] = True
    res2 = V.evaluate(inp2, gate)
    assert res2["verdict"] == "OBSTRUCTED_SM48_FERMION_NOGO"


def test_verdict_refuted_on_scope_false_or_contradiction() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_pass_base(gate)
    inp["scope_invariants"]["S.file_scope"] = False
    assert V.evaluate(inp, gate)["verdict"] == "REFUTED"

    inp2 = _all_pass_base(gate)
    inp2["pillar_P1"]["P1.vs_residue_and_pv_50digit_certified"] = False
    assert V.evaluate(inp2, gate)["verdict"] == "REFUTED"

    inp3 = _all_pass_base(gate)
    inp3["pillar_P2"]["P2_SPECIES_TIGHT_BELOW_1E17"] = True
    assert V.evaluate(inp3, gate)["verdict"] == "REFUTED"

    inp4 = _all_pass_base(gate)
    inp4["pillar_P1"]["P1_ALL_OBSTRUCTED"] = True
    assert V.evaluate(inp4, gate)["verdict"] == "REFUTED"

    inp5 = _all_pass_base(gate)
    inp5["pillar_P3"]["P3.direct_taylor_extraction_verified"] = False
    assert V.evaluate(inp5, gate)["verdict"] == "REFUTED"


def test_verdict_hold_on_missing_deliverable_or_inconclusive() -> None:
    gate = V.load_strict_json(V.DESIGN_PATH)
    inp = _all_pass_base(gate)
    inp["deliverables"]["D.lean_clean"] = False
    assert V.evaluate(inp, gate)["verdict"] == "HOLD_OPEN_GAP"

    inp2 = copy.deepcopy(_all_pass_base(gate))
    inp2["pillar_P2"]["P2_SPECIES_BOUNDED_SUBPLANCKIAN_PASS"] = False
    assert V.evaluate(inp2, gate)["verdict"] == "HOLD_OPEN_GAP"

    inp3 = copy.deepcopy(_all_pass_base(gate))
    inp3["pillar_P1"]["P1.both_mechanisms_evaluated"] = None
    assert V.evaluate(inp3, gate)["verdict"] == "HOLD_OPEN_GAP"
