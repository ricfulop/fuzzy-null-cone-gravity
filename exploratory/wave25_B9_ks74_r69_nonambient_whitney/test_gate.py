"""Task-0 unit tests for frozen design_gate.json and verdict.py."""

from __future__ import annotations

import copy
import json
from pathlib import Path

from verdict import evaluate_verdict


HERE = Path(__file__).resolve().parent


def _load_gate() -> dict:
    raw = (HERE / "design_gate.json").read_text(encoding="utf-8")
    return json.loads(raw)


def _valid_base_summary(gate: dict) -> dict:
    pins = {k: v["sha256"] for k, v in gate["pinned_inputs"].items()}
    return {
        "provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_count": 0,
            "link3_full_pass_claimed": False,
            "max_cpu_threads_used": 1,
            "pinned_input_sha256": pins,
        },
        "W1_whitney_cox_ring": {
            "status": "COMPLETED",
            "r69_whitney_mode": "FORCED_FACTORIZED",
            "r69_d96_h0_counts": {"1": 2, "2": 3, "4": 5, "6": 7, "8": 9},
            "delta_q_d3_whitney_quotient": "0",
            "whitney_min_flux_d3_quotient": "0",
            "whitney_e3_clean": False,
            "whitney_fw_clean": False,
        },
        "W2_nikulin_lattice": {
            "status": "COMPLETED",
            "d96_ambient_rank": 16,
            "d96_m1_count": 4,
            "k3_min_ambient_rank": 12,
            "k3_orth_rank": 10,
            "k3_min_even_verified": True,
            "f_i10_primitive_verified": True,
            "f_i10_half_in_dual_amb": True,
            "nikulin_existence_status": "EXISTS_ORTHOGONAL_GLUE",
            "orth_min_neg_norm_lower_bound": "2",
        },
        "W3_gauge_instanton_tadpole": {
            "status": "COMPLETED",
            "w2_q_pfv_quotient": "19",
            "w2_case1_l_net_quotient": "73/2",
            "w2_case1_headroom_quotient": "35/2",
            "w2_re_tau_exact": "1/2",
            "r69_delta_nonzero_rank": 73,
            "r69_rigid_e3_zero_chiral_count": 58,
            "r69_rigid_o7_zero_chiral_count": 15,
            "d_term_flat_entire_kahler_cone": True,
            "min_nonambient_flux_d3_quotient": "2",
        },
        "W4_cross_geometry_controls": {
            "status": "COMPLETED",
            "controls_checked": 4,
            "r11_d99_checked": True,
            "r13_d99_checked": True,
            "ks106_d140_checked": True,
            "ks106_k3_e3_count": 19,
        },
        "W5_crosscheck_and_lean": {
            "status": "COMPLETED",
            "zero_import_crosscheck_pass": True,
            "lean_theorems_proved": 24,
            "lean_live_mutations_rejected": 10,
            "lean_live_mutations_total": 10,
            "lean_classical_choice_count": 0,
            "lean_warnings": 0,
            "lean_sorry_count": 0,
        },
        "W6_packaging": {
            "status": "COMPLETED",
            "figure_dpi": 300,
            "figure_arial_only": True,
            "banned_token_count": 0,
            "handoff_leaf_tamper_verified": True,
        },
    }


def test_gate_schema_and_all_four_verdicts() -> None:
    gate = _load_gate()
    assert len(gate["pinned_inputs"]) == 6
    assert gate["compute_policy"]["max_remote_spend_usd"] == 0
    assert gate["compute_policy"]["max_tracked_runs"] == 0

    # 1. Forced-factorized Whitney + viable non-ambient flux
    s1 = _valid_base_summary(gate)
    r1 = evaluate_verdict(s1, gate)
    assert r1["verdict"] == "WHITNEY_FORCED_FACTORIZED_NONAMBIENT_ONLY_CONDITIONAL"
    assert r1["nonambient_viable"] is True
    assert r1["whitney_viable"] is False
    assert r1["nonambient_net_margin_quotient"] == "31/2"
    assert r1["errors"] == []

    # 2. Genuine Whitney viable
    s2 = copy.deepcopy(s1)
    s2["W1_whitney_cox_ring"]["r69_whitney_mode"] = "GENUINE_NONFACTORIZED_WHITNEY"
    s2["W1_whitney_cox_ring"]["delta_q_d3_whitney_quotient"] = "4"
    s2["W1_whitney_cox_ring"]["whitney_e3_clean"] = True
    s2["W1_whitney_cox_ring"]["whitney_fw_clean"] = True
    r2 = evaluate_verdict(s2, gate)
    assert r2["verdict"] == "NONAMBIENT_OR_WHITNEY_ESCAPE_VIABLE_CONDITIONAL"
    assert r2["whitney_viable"] is True
    assert r2["whitney_net_margin_quotient"] == "43/2"

    # 3. Both obstructed (tadpole overflow on non-ambient + forced factorized Whitney)
    s3 = copy.deepcopy(s1)
    s3["W3_gauge_instanton_tadpole"]["min_nonambient_flux_d3_quotient"] = "18"
    r3 = evaluate_verdict(s3, gate)
    assert r3["verdict"] == "ESCAPE_OBSTRUCTED_ON_R69_D96"
    assert r3["nonambient_viable"] is False
    assert r3["whitney_viable"] is False

    # 4. Obstructed via non-dual F_I10
    s4 = copy.deepcopy(s1)
    s4["W2_nikulin_lattice"]["f_i10_half_in_dual_amb"] = False
    s4["W2_nikulin_lattice"]["nikulin_existence_status"] = "OBSTRUCTED_NON_DUAL"
    s4["W3_gauge_instanton_tadpole"]["d_term_flat_entire_kahler_cone"] = False
    r4 = evaluate_verdict(s4, gate)
    assert r4["verdict"] == "ESCAPE_OBSTRUCTED_ON_R69_D96"


def test_fail_closed_guards() -> None:
    gate = _load_gate()
    base = _valid_base_summary(gate)

    # Pin mismatch
    s = copy.deepcopy(base)
    s["provenance"]["pinned_input_sha256"]["xb6b_audit_results"] = "0" * 64
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"

    # Nonzero remote spend or bool masquerading as int
    s = copy.deepcopy(base)
    s["provenance"]["remote_spend_usd"] = False
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"

    # Full pass claim rejected
    s = copy.deepcopy(base)
    s["provenance"]["link3_full_pass_claimed"] = True
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"

    # W1 forced factorized with nonzero delta_q rejected
    s = copy.deepcopy(base)
    s["W1_whitney_cox_ring"]["delta_q_d3_whitney_quotient"] = "1"
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"

    # W2/W3 cross-inconsistency rejected
    s = copy.deepcopy(base)
    s["W2_nikulin_lattice"]["f_i10_half_in_dual_amb"] = False
    s["W2_nikulin_lattice"]["nikulin_existence_status"] = "OBSTRUCTED_NON_DUAL"
    # d_term_flat_entire_kahler_cone still True -> must fail closed
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"

    # Wrong Re(tau) (e.g. 10 instead of 1/2) rejected
    s = copy.deepcopy(base)
    s["W3_gauge_instanton_tadpole"]["w2_re_tau_exact"] = "10"
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"

    # Lean Classical.choice > 0 rejected
    s = copy.deepcopy(base)
    s["W5_crosscheck_and_lean"]["lean_classical_choice_count"] = 1
    assert evaluate_verdict(s, gate)["verdict"] == "INCONCLUSIVE_OPEN"
