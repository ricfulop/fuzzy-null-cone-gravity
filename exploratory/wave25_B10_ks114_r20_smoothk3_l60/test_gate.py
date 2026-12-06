"""Frozen Task-0 (D00) gate unit tests for Wave 25 Lane B10 (KS_114_4_05 R20 smooth-K3 L=60)."""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

LANE_DIR = Path(__file__).resolve().parent
if str(LANE_DIR) not in sys.path:
    sys.path.insert(0, str(LANE_DIR))

from verdict import VALID_VERDICTS, evaluate_b10_verdict


def _valid_base_summary() -> dict:
    return {
        "upstream_pins_verified": True,
        "k1_complete": True,
        "k2_complete": True,
        "k3_complete": True,
        "k4a_zero_import_crosscheck_pass": True,
        "k4b_lean_pure_init_pass": True,
        "k4b_lean_theorem_count": 28,
        "k4b_lean_mutants_killed": 12,
        "k4b_lean_uses_classical_choice": False,
        "link3_full_pass_claimed": False,
        "link4_day0_pass_claimed": False,
        "fabricated_proxy_spectrum_used": False,
        "k1_mirror_torsion_free": True,
        "k1_gv_all_exact_integers": True,
        "k1_weak_even_m_lp_complete_count": 10,
        "k1_weak_all_even_both_lp_complete_count": 2,
        "k1_all_even_both_covariant_dw_pass": True,
        "k2_unconditional_113_zero_flux_verified": True,
        "k2_d152_whitney_classification": "FACTORIZED_INTO_BRANE_PAIRS",
        "k2_d152_e3_curves_count": 19,
        "k2_d152_ambient_rank": 16,
        "k2_d152_ambient_abs_det": 15,
        "k2_d152_strictly_primitive": True,
        "k3_full_113_R_star": "181/28",
        "k3_k3_disjoint_94_R_star": "1",
        "k3_kahler_sugra_classification": "EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME",
        "k3_live_226x226_tachyon_free_exists": True,
        "k3_mpmath_50dps_fd_pass": True,
        "k3_O1_pfaffian_stretched_cone_feasible": False,
    }


def test_design_gate_json_schema_and_8_pins() -> None:
    gate = json.loads((LANE_DIR / "design_gate.json").read_text(encoding="utf-8"))
    assert gate["lane"] == "B10-KS114-R20-SmoothK3-L60"
    assert gate["decision_id"] == "D00"
    assert gate["target_mark"]["mark_id"] == "KS_114_4_05_CASE1_P2_R20_e4fdfaa6"
    assert gate["target_mark"]["h11"] == 114
    assert gate["target_mark"]["L_net_SU7_SO3_quotient"] == "113/2"
    assert gate["target_mark"]["unconditional_zero_flux_rank"] == 113
    pins = gate["upstream_pins"]
    assert len(pins) == 8
    for name, info in pins.items():
        assert len(info["sha256"]) == 64, f"bad sha len on {name}"
        assert all(c in "0123456789abcdef" for c in info["sha256"])
        assert info["bytes"] > 0


def test_verdict_all_even_pfv_kahler_wall() -> None:
    res = evaluate_b10_verdict(_valid_base_summary())
    assert res["valid"] is True
    assert res["verdict"] == "B10-ALL-EVEN-WEAK-PFV-FOUND-KAHLER-PFAFFIAN-WALL"
    assert res["verdict"] in VALID_VERDICTS


def test_verdict_full_controlled_ads_path() -> None:
    s = _valid_base_summary()
    s["k3_kahler_sugra_classification"] = "CONTROLLED_O1_PFAFFIAN_ADS_FOUND"
    s["k3_O1_pfaffian_stretched_cone_feasible"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is True
    assert res["verdict"] == "B10-FULL-CONTROLLED-INTERIOR-ADS-FOUND"


def test_verdict_even_m_only_path() -> None:
    s = _valid_base_summary()
    s["k1_weak_all_even_both_lp_complete_count"] = 0
    s["k1_all_even_both_covariant_dw_pass"] = False
    res = evaluate_b10_verdict(s)
    assert res["valid"] is True
    assert res["verdict"] == "B10-EVEN-M-ONLY-WEAK-PFV-FOUND"


def test_verdict_no_weak_pfv_path() -> None:
    s = _valid_base_summary()
    s["k1_weak_even_m_lp_complete_count"] = 0
    s["k1_weak_all_even_both_lp_complete_count"] = 0
    s["k1_all_even_both_covariant_dw_pass"] = False
    res = evaluate_b10_verdict(s)
    assert res["valid"] is True
    assert res["verdict"] == "B10-NO-WEAK-PFV-OR-GEOMETRY-OBSTRUCTED"


def test_verdict_obstructed_kahler_path() -> None:
    s = _valid_base_summary()
    s["k3_kahler_sugra_classification"] = "OBSTRUCTED_KAHLER_OR_BBHL_OR_HESSIAN"
    res = evaluate_b10_verdict(s)
    assert res["valid"] is True
    assert res["verdict"] == "B10-NO-WEAK-PFV-OR-GEOMETRY-OBSTRUCTED"


def test_reject_non_dict() -> None:
    res = evaluate_b10_verdict([])  # type: ignore[arg-type]
    assert res["valid"] is False and res["verdict"] == "B10-INCOMPLETE-OR-INVALID"


def test_reject_link4_claimed() -> None:
    s = _valid_base_summary(); s["link4_day0_pass_claimed"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_link3_claimed_under_pfaffian_wall() -> None:
    s = _valid_base_summary(); s["link3_full_pass_claimed"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_proxy_spectrum() -> None:
    s = _valid_base_summary(); s["fabricated_proxy_spectrum_used"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_classical_choice() -> None:
    s = _valid_base_summary(); s["k4b_lean_uses_classical_choice"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_too_few_lean_theorems() -> None:
    s = _valid_base_summary(); s["k4b_lean_theorem_count"] = 23
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_too_few_lean_mutants() -> None:
    s = _valid_base_summary(); s["k4b_lean_mutants_killed"] = 9
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_all_even_exceeds_even_m() -> None:
    s = _valid_base_summary()
    s["k1_weak_even_m_lp_complete_count"] = 1
    s["k1_weak_all_even_both_lp_complete_count"] = 2
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_cov_dw_without_all_even() -> None:
    s = _valid_base_summary()
    s["k1_weak_all_even_both_lp_complete_count"] = 0
    s["k1_all_even_both_covariant_dw_pass"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_k2_rank_gt_curves() -> None:
    s = _valid_base_summary(); s["k2_d152_ambient_rank"] = 20
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_k3_class_o1_contradiction() -> None:
    s = _valid_base_summary(); s["k3_O1_pfaffian_stretched_cone_feasible"] = True
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_fd_fail() -> None:
    s = _valid_base_summary(); s["k3_mpmath_50dps_fd_pass"] = False
    res = evaluate_b10_verdict(s)
    assert res["valid"] is False


def test_reject_missing_key_and_bool_int_confusion() -> None:
    s = _valid_base_summary(); del s["k1_mirror_torsion_free"]
    assert evaluate_b10_verdict(s)["valid"] is False
    s2 = _valid_base_summary(); s2["k4b_lean_theorem_count"] = True  # type: ignore[assignment]
    assert evaluate_b10_verdict(s2)["valid"] is False


def test_reject_incomplete_tasks_or_bad_pins() -> None:
    for key in ("upstream_pins_verified", "k1_complete", "k2_complete", "k3_complete", "k4a_zero_import_crosscheck_pass", "k4b_lean_pure_init_pass"):
        s = copy.deepcopy(_valid_base_summary())
        s[key] = False
        assert evaluate_b10_verdict(s)["valid"] is False
