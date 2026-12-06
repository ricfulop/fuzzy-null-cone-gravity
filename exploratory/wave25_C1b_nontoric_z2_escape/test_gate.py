"""Task-0 immutable gate unit tests for Wave 25 C1b-NonToric-Z2-Escape."""
from __future__ import annotations

import copy
from pathlib import Path
import pytest

import verdict as v

LANE_DIR = Path(__file__).resolve().parent


def _base_summary(g4_grade: str = "VERIFIED_PASS", quant: int = 1, quant_clear: int = 1) -> dict:
    return {
        "schema_version": 1,
        "control_classification": "physical",
        "probe_grades": {
            "G1_upstream_pins_and_universal_tau41_pushforward": "VERIFIED_PASS",
            "G2_nontoric_global_base_family_geometry": "VERIFIED_PASS",
            "G3_multibase_fourfold_vertical_flux_rank": "VERIFIED_PASS",
            "G4_algebraic_g4_quantization_and_tadpole_audit": g4_grade,
            "G5_pure_init_lean_certificates": "VERIFIED_PASS",
            "G6_zero_import_crosscheck_figure_and_packaging": "VERIFIED_PASS",
        },
        "upstream_pins_verified_count": 12,
        "upstream_pins_expected_count": 12,
        "baseline_b0_exact_replay_pass": True,
        "bases_audited_count": 6,
        "distinct_picard_ranks_count": 3,
        "bases_with_rank_ge_3_vertical_flux": 4,
        "bases_clearing_fixed_base_component": 3,
        "bases_with_quantized_integral_g4_and_positive_tadpole": quant,
        "bases_with_zero_forced_fixed_components_and_quantized_g4": quant_clear,
        "lean_theorem_count": 24,
        "lean_live_mutations_killed": 10,
        "lean_zero_imports": True,
        "lean_zero_classical_choice": True,
        "lean_zero_forbidden_tokens": True,
        "zero_import_crosscheck_pass": True,
        "figure_arial_only_pass": True,
        "every_leaf_handoff_tamper_pass": True,
        "remote_spend_usd": 0,
        "tracked_runs_count": 0,
        "link3_full_pass_claimed": False,
        "link4_gate5_claimed": False,
        "dim5_proton_decay_protected_by_z2": False,
        "moduli_stabilization_claimed": False,
        "c3_yukawa_rank3_claimed": False,
    }


def test_design_gate_strict_json_and_hygiene() -> None:
    gate = v.strict_load_file(LANE_DIR / "design_gate.json")
    assert gate["schema_version"] == 1
    assert gate["lane_id"] == "C1b-NonToric-Z2-Escape"
    assert len(gate["upstream_pinned_inputs"]) == 12
    assert tuple(gate["probes"]) == v.REQUIRED_PROBES
    assert set(gate["overall_verdict_classes"]) == v.ALLOWED_VERDICTS
    for pinfo in gate["upstream_pinned_inputs"].values():
        assert len(pinfo["sha256"]) == 64
        assert len(pinfo["commit"]) == 40
        assert pinfo["bytes"] > 0


def test_all_five_verdict_classes_reachable() -> None:
    r1 = v.evaluate_verdict(_base_summary("VERIFIED_PASS", 1, 1))
    assert r1["overall_verdict"] == "C1B_GLOBAL_QUANTIZED_Z2_CANDIDATE_FOUND"
    assert r1["gate_ok"] is True

    r2 = v.evaluate_verdict(_base_summary("PASS_CONDITIONAL", 1, 0))
    assert r2["overall_verdict"] == "C1B_CONDITIONAL_QUANTIZED_WITH_BASE_LOCUS"
    assert r2["gate_ok"] is True

    r3 = v.evaluate_verdict(_base_summary("OBSTRUCTED_SCOPED", 0, 0))
    assert r3["overall_verdict"] == "C1B_OBSTRUCTED_SCOPED_ALGEBRAIC_QUANTIZATION"
    assert r3["gate_ok"] is True

    s_open = _base_summary("OPEN", 0, 0)
    r4 = v.evaluate_verdict(s_open)
    assert r4["overall_verdict"] == "C1B_INCOMPLETE_OR_OPEN"
    assert r4["gate_ok"] is True

    s_fail = _base_summary("FAIL", 0, 0)
    r5 = v.evaluate_verdict(s_fail)
    assert r5["overall_verdict"] == "GATE_ERROR"
    assert r5["gate_ok"] is False


def test_production_reducer_rejects_synthetic_and_nonphysical_controls() -> None:
    for bad_cls in ("synthetic", "calibration", "proxy", "", None, 1, True):
        s = _base_summary("VERIFIED_PASS", 1, 1)
        s["control_classification"] = bad_cls
        res = v.evaluate_verdict(s)
        assert res["overall_verdict"] == "GATE_ERROR"
        assert res["gate_ok"] is False


def test_strict_bool_int_and_key_tamper_rejected() -> None:
    # bool passed as int
    s = _base_summary()
    s["lean_theorem_count"] = True
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # int passed as bool
    s = _base_summary()
    s["baseline_b0_exact_replay_pass"] = 1
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # missing key
    s = _base_summary()
    del s["zero_import_crosscheck_pass"]
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # extra key
    s = _base_summary()
    s["unexpected_flag"] = False
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"


def test_count_hierarchy_and_non_overclaiming_enforced() -> None:
    # Contradictory count hierarchy: quant_clear > quant
    s = _base_summary("VERIFIED_PASS", 1, 2)
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # Contradictory grade vs count: VERIFIED_PASS with 0 quantized
    s = _base_summary("VERIFIED_PASS", 0, 0)
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # Contradictory grade vs count: OBSTRUCTED_SCOPED with 1 quantized
    s = _base_summary("OBSTRUCTED_SCOPED", 1, 0)
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # Non-overclaiming locks
    for k in (
        "link3_full_pass_claimed",
        "link4_gate5_claimed",
        "dim5_proton_decay_protected_by_z2",
        "moduli_stabilization_claimed",
        "c3_yukawa_rank3_claimed",
    ):
        s = _base_summary()
        s[k] = True
        assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # Classical choice forbidden
    s = _base_summary()
    s["lean_zero_classical_choice"] = False
    assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"

    # Compute spend / tracked run guard
    for k in ("remote_spend_usd", "tracked_runs_count"):
        s = _base_summary()
        s[k] = 1
        assert v.evaluate_verdict(s)["overall_verdict"] == "GATE_ERROR"


def test_strict_json_loader_rejects_all_malformed_inputs() -> None:
    bad_payloads = [
        '{"a": NaN}',
        '{"a": Infinity}',
        '{"a": -Infinity}',
        '{"a": 1, "a": 2}',
        '{"a": 1e400}',
        '{"a": 1e-400}',
        '{"a": "\\ud800"}',
        '{"a": "\x7f"}',
        '{"a": "\x01"}',
        '{"a": "' + v.BANNED_TOKEN_LOWER + '"}',
    ]
    for raw in bad_payloads:
        with pytest.raises(v.StrictJSONError):
            v.strict_loads(raw)

    ok = v.strict_loads('{"a": 0.0, "b": "clean", "c": -0.0}')
    assert ok == {"a": 0.0, "b": "clean", "c": 0.0}
    _ = copy.deepcopy(ok)
