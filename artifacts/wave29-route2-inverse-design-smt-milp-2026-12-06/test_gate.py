"""Frozen Task-0 gate & schema contract unit tests for Wave 29 Route II."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

import verdict

HERE = Path(__file__).resolve().parent


def _make_valid_evidence(gate: dict, *, include_novel_sat: bool = True) -> dict:
    cell_results = {}
    for cell in gate["paradigm_cells"]["audited_mode_a"]:
        cell_results[cell] = {
            "status": "UNSAT",
            "muses": [["C1_TEST", "C3_TEST"]],
            "all_muses_verified_minimal": True,
            "marco_enumeration_complete": True,
            "milp_crosscheck_consistent": True,
        }
    novel_cells = gate["paradigm_cells"]["novel_mode_a"] + gate["paradigm_cells"]["novel_mode_b"]
    for idx, cell in enumerate(novel_cells):
        if include_novel_sat and idx == 0:
            cell_results[cell] = {
                "status": "SAT",
                "sat_witnesses": [
                    {
                        "interval_verified_120dps": True,
                        "outside_waves_14_28_catalogs": True,
                        "microscopic_gap_tags": ["UNCONSTRUCTED_UV_GEOMETRY"],
                    }
                ],
            }
        else:
            cell_results[cell] = {
                "status": "UNSAT",
                "muses": [["C3_TEST_NOVEL"]],
                "all_muses_verified_minimal": True,
                "marco_enumeration_complete": True,
                "milp_crosscheck_consistent": True,
            }
    return {
        "remote_spend_usd": 0,
        "tracked_runs_count": 0,
        "fabricated_proxy_spectrum_used": False,
        "refuted_w26_1_cited_as_valid": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "gate_5_credit": "OPEN",
        "quarantined_ancestors_clean": True,
        "constraint_bank_schema_valid": True,
        "all_git_provenance_verified": True,
        "one_axiom_relaxation_complete": True,
        "independent_crosscheck_passed": True,
        "figures_arial_pdffonts_verified": True,
        "lean_verification": {
            "lean_passed": True,
            "pure_init_only": True,
            "warnings_count": 0,
            "sorry_count": 0,
            "classical_choice_count": 0,
            "native_decide_count": 0,
            "theorems_count": 20,
            "mutations_rejected": 12,
            "mutations_total": 12,
        },
        "cell_results": cell_results,
    }


def test_design_gate_and_schema_load_cleanly() -> None:
    gate = verdict.load_gate(HERE / "design_gate.json")
    schema = json.loads((HERE / "constraint_bank_schema.json").read_text(encoding="utf-8"))
    assert gate["track_code"] == "W29-R2"
    assert gate["baseline_commit"] == "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb"
    assert gate["compute_policy"]["remote_spend_usd"] == 0
    assert gate["governance_invariants"]["forbid_refuted_w26_1_as_valid"] is True
    assert schema["schema_version"] == "wave29-route2-constraint-bank/1"


def test_verdict_audited_unsat_novel_sat() -> None:
    gate = verdict.load_gate()
    out = verdict.evaluate_verdict(gate, _make_valid_evidence(gate, include_novel_sat=True))
    assert out["verdict"] == "AUDITED_UNSAT_NOVEL_SAT_WITH_EXPLICIT_GAPS"
    assert out["reasons"] == []
    assert out["gate_5_credit"] == "OPEN"


def test_verdict_global_unsat_reachable() -> None:
    gate = verdict.load_gate()
    out = verdict.evaluate_verdict(gate, _make_valid_evidence(gate, include_novel_sat=False))
    assert out["verdict"] == "GLOBAL_UNSAT_UNDER_ENCODING"
    assert out["novel_cells_sat"] == []
    assert out["reasons"] == []


def test_verdict_fail_closed_on_refuted_w26_1_or_spend_or_proxy() -> None:
    gate = verdict.load_gate()
    for field, bad_val in [
        ("refuted_w26_1_cited_as_valid", True),
        ("remote_spend_usd", 1),
        ("fabricated_proxy_spectrum_used", True),
        ("link3_full_pass_claimed", True),
        ("gate_5_credit", "CLOSED"),
        ("quarantined_ancestors_clean", False),
    ]:
        ev = _make_valid_evidence(gate)
        ev[field] = bad_val
        out = verdict.evaluate_verdict(gate, ev)
        assert out["verdict"] == "FAIL_CLOSED_INTEGRITY_ERROR", (field, out)


def test_verdict_partial_on_missing_gap_tags_or_lean_failure() -> None:
    gate = verdict.load_gate()
    ev = _make_valid_evidence(gate, include_novel_sat=True)
    first_novel = gate["paradigm_cells"]["novel_mode_a"][0]
    ev["cell_results"][first_novel]["sat_witnesses"][0]["microscopic_gap_tags"] = []
    out = verdict.evaluate_verdict(gate, ev)
    assert out["verdict"] == "PARTIAL_AUDIT_OR_INCOMPLETE_MUS"

    ev2 = _make_valid_evidence(gate, include_novel_sat=True)
    ev2["lean_verification"]["classical_choice_count"] = 1
    out2 = verdict.evaluate_verdict(gate, ev2)
    assert out2["verdict"] == "PARTIAL_AUDIT_OR_INCOMPLETE_MUS"


def test_constraint_bank_validator_rejects_refuted_w26_1() -> None:
    sample_bank = {
        "schema_version": "wave29-route2-constraint-bank/1",
        "baseline_commit": "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb",
        "wave28_commits": {
            "W28-A": "43ef78dc",
            "W28-B1": "6de5892d",
            "W28-B2": "729a5551",
            "W28-C": "a6b63a93",
        },
        "excluded_refuted_sources": [
            {
                "track_code": "W26-1",
                "commit_sha": "ab0ae252909ea3676fcc61daf1d6cb4ac542625e",
                "refuted_by_path": "exploratory/wave26_audit_x26_1_coupled_multichannel_eft_sdp/report.md",
                "reason": "Refuted by X26-1-C1/C2",
            }
        ],
        "model_variables": [
            {"name": v, "domain_type": "rational", "units": "1", "description": v}
            for v in verdict.REQUIRED_MODEL_VARIABLES
        ],
        "blocks": list(verdict.REQUIRED_BLOCKS),
        "constraints": [
            {
                "id": f"C{(i % 4) + 1}_ITEM_{i:02d}",
                "name": f"Test constraint {i}",
                "block": verdict.REQUIRED_BLOCKS[i % 4],
                "commit_sha": "1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb",
                "repo_path": "exploratory/wave25_A5_common_cross_channel_cert/report.md",
                "line_or_equation": "L13",
                "gate_id": "C3",
                "constraint_kind": "rigorous_theorem_or_exact_arithmetic",
                "applies_to_modes": "Both",
                "applies_to_cells": ["A1_metastable_small_h11_KKLT"],
                "variables_used": ["h11"],
                "symbolic_form": "h11 >= 1",
                "exact_rational_params": {"min": "1"},
                "source_verification_anchor": "28.01",
            }
            for i in range(32)
        ],
    }
    assert verdict.validate_constraint_bank_structure(sample_bank) == []

    bad_sha = copy.deepcopy(sample_bank)
    bad_sha["constraints"][0]["commit_sha"] = "ab0ae252"
    errs = verdict.validate_constraint_bank_structure(bad_sha)
    assert any("FORBIDDEN" in e for e in errs)

    bad_path = copy.deepcopy(sample_bank)
    bad_path["constraints"][0]["repo_path"] = "exploratory/wave26_1_coupled_multichannel_eft_sdp/report.md"
    errs2 = verdict.validate_constraint_bank_structure(bad_path)
    assert any("FORBIDDEN" in e for e in errs2)


def test_strict_bool_rejects_int() -> None:
    gate = verdict.load_gate()
    ev = _make_valid_evidence(gate)
    ev["fabricated_proxy_spectrum_used"] = 0
    with pytest.raises(TypeError):
        verdict.evaluate_verdict(gate, ev)
