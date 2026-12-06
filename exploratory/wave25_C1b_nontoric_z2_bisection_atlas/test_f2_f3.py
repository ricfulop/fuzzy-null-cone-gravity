"""Pytest verification suite for Tasks F2 & F3 (615-ID atlas, Cone/Conic-Bundle obstructions,
two-parameter Universal Prime-Bezout Tower, and Amendment 01 verdict integration)."""
from __future__ import annotations

from fractions import Fraction
import json
import math
from pathlib import Path

import verdict_guarded as vg

LANE_DIR = Path(__file__).resolve().parent
ATLAS_PATH = LANE_DIR / "results" / "f2_f3_atlas_615.json"
F1_PATH = LANE_DIR / "results" / "f1_universal_and_b1.json"
GATE_PATH = LANE_DIR / "design_gate.json"
AMEND_PATH = LANE_DIR / "design_gate_amendment_01.json"


def _load_atlas() -> dict:
    assert ATLAS_PATH.is_file(), f"Missing {ATLAS_PATH}"
    return json.loads(ATLAS_PATH.read_text(encoding="utf-8"))


def test_f2_f3_exact_615_grid_and_double_obstruction() -> None:
    data = _load_atlas()
    s = data["summary"]
    assert s["total_candidates"] == 615
    assert s["by_family"] == {"family_A": 150, "family_B": 150, "family_C": 150, "family_D": 165}
    assert s["admissible_evaluated_count"] == 144
    assert s["geom_clean_count"] == 0
    assert s["full_escape_count"] == 0
    assert s["rank_vert_ge_3_count"] == 0
    assert s["odd_c2_vertical_count"] == 0
    assert s["any_integral_nd3_count"] == 0

    expected_grid = vg.generate_preregistered_grid()
    expected_ids = {cid for ids in expected_grid.values() for cid in ids}
    got_ids = {c["candidate_id"] for c in data["atlas_candidates"]}
    assert got_ids == expected_ids


def test_f2_f3_b1_replay_inside_atlas() -> None:
    data = _load_atlas()
    b1 = next(c for c in data["atlas_candidates"] if c["candidate_id"] == "A_m2_d3_g0_a1")
    assert b1["smooth_nontoric_base"] is True
    assert b1["zero_forced_fixed_components"] is False
    assert b1["gram_posdef"] is True
    assert b1["shifted_quantization_consistent"] is True
    assert b1["chi_10"] == "3"
    assert b1["chi_5bar_m"] == "3"
    assert b1["chi_5bar_h_c1"] == "0"
    assert b1["chi_5bar_h_c2"] == "0"
    assert b1["n_d3_best_algebraic"] == "611847/4492"
    assert b1["diagnostics"]["chi_y4"] == 3294
    assert b1["diagnostics"]["k_cubed"] == "38"
    assert b1["diagnostics"]["det_k3"] == "20214/125"
    assert b1["diagnostics"]["g4_sq_alg_min"] == "2340/1123"
    assert "HARTOGS_INHERITED_FIXED_COMPONENT" in b1["obstruction_codes"]
    assert "TADPOLE_FRACTIONAL_BEZOUT" in b1["obstruction_codes"]


def test_f3_universal_prime_bezout_tower_all_144_and_7_splits() -> None:
    data = _load_atlas()
    by_m = data["summary"]["by_m_prime_bezout_tower"]
    assert by_m["m=2"] == {"count": 72, "det_k3_values": ["20214/125"], "g4_sq_values": ["2340/1123"], "nd3_denoms": [4492]}
    assert by_m["m=3"] == {"count": 41, "det_k3_values": ["14598/125"], "g4_sq_values": ["2340/811"], "nd3_denoms": [3244]}
    assert by_m["m=4"] == {"count": 23, "det_k3_values": ["8982/125"], "g4_sq_values": ["2340/499"], "nd3_denoms": [1996]}
    assert by_m["m=5"] == {"count": 8, "det_k3_values": ["144/5"], "g4_sq_values": ["5681/500"], "nd3_denoms": [1000]}

    tower = data["universal_prime_bezout_tower"]
    assert tower["all_7_pairs_coprime_to_20"] is True
    assert tower["r1_primes"] == [1123, 811, 499]
    assert len(tower["rows"]) == 7
    for row in tower["rows"]:
        m_val, r_val = row["m"], row["r"]
        P_mr = 1760 - 312 * m_val - 13 * r_val
        assert row["P_m_r"] == P_mr
        assert Fraction(row["det_k3"]) == Fraction(18 * r_val * P_mr, 125)
        assert Fraction(row["g4_sq_alg"]) == Fraction(2340, P_mr)
        half = Fraction(1170, P_mr)
        assert row["reduced_denom"] == half.denominator
        assert half.denominator > 1 and math.gcd(half.denominator, 20) == 1


def test_f2_explicit_geometric_witnesses() -> None:
    data = _load_atlas()
    w = data["explicit_geometric_witnesses"]
    assert w["a_m2_d4_g0_a1_nodal_quartic_witness"]["jacobian_gcd"] == "u**2 - 1"
    assert w["a_m2_d4_g0_a1_nodal_quartic_witness"]["den_discriminant"] == 1436
    assert w["v4_dp4_four_line_check"]["total_4line_decompositions_of_minus_K"] == 40
    assert w["v4_dp4_four_line_check"]["all_pairwise_meeting_count"] == 0
    assert w["v5_conic_bundle_fiber_witness"]["H_dot_Cq"] == 2
    assert w["v5_conic_bundle_fiber_witness"]["S_dot_Cq"] == 1
    assert w["v5_conic_bundle_fiber_witness"]["gamma0_dot_Cq_upper"] == -3


def test_f2_f3_amendment_01_guarded_verdict_obstructed_scoped() -> None:
    data = _load_atlas()
    f1_res = json.loads(F1_PATH.read_text(encoding="utf-8"))
    gate = json.loads(GATE_PATH.read_text(encoding="utf-8"))
    amend = json.loads(AMEND_PATH.read_text(encoding="utf-8"))

    evidence = {
        "provenance": {
            "remote_spend_usd": 0,
            "tracked_runs_launched": 0,
            "quarantine_clean": True,
            "upstream_pins_verified": True,
        },
        "task_F1": f1_res["task_F1_summary"],
        "task_F4": {
            "lean_theorem_count": 24,
            "lean_classical_choice_count": 0,
            "lean_mutations_rejected": 10,
            "lean_mutations_total": 10,
            "lean_zero_warnings_sorry": True,
            "zero_import_crosscheck_passed": True,
        },
        "atlas_candidates": data["atlas_candidates"],
    }
    ver = vg.evaluate_verdict_guarded(evidence, gate, amend, lane_dir=LANE_DIR)
    assert ver["verdict"] == "C1B_OBSTRUCTED_SCOPED", f"Unexpected verdict: {ver}"
    assert ver["total_candidates_evaluated"] == 615
    assert ver["base_locus_clean_count"] == 0
    assert ver["full_escape_count"] == 0
    assert ver["obstructed_count"] == 615
    assert ver["reasons"] == []
    assert ver["link3_full_pass_claimed"] is False
    assert ver["gate_5_credit"] == "OPEN"
