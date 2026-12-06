"""Frozen Verdict Grader (Task 0) for Track D9(b): Rigid Fractional-D6 Iwasawa Discrete Torsion.

This module is pure and deterministic: it computes item grades, gate grades, and
the overall verdict strictly from measured inputs against thresholds in the
frozen design_gate.json. Never edit after D00 commit.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

GATE_PATH = Path(__file__).resolve().parent / "design_gate.json"
GATE = json.loads(GATE_PATH.read_text(encoding="utf-8"))
TH = GATE["thresholds"]

PASS = "PASS"
FAIL = "FAIL"
VERDICT_OBSTRUCTED = "OBSTRUCTED_DISCRETE_TORSION_MASSLESS_IWASAWA"
VERDICT_FEASIBLE = "FEASIBLE_CANDIDATE_FOUND"
VERDICT_FAIL = "FAIL_OR_INCOMPLETE"


def _is_finite_number(val: object) -> bool:
    if isinstance(val, bool):
        return False
    if isinstance(val, (int, float)):
        return math.isfinite(float(val))
    return False


def _grade_r0(r0: dict) -> str:
    if not isinstance(r0, dict):
        return FAIL
    if r0.get("iwasawa_rigidity_unique_tau_one") is not True:
        return FAIL
    if r0.get("su3_bianchi_kf1_positive") is not True:
        return FAIL
    if r0.get("x24n_m3_flip_minus24_to_plus40") is not True:
        return FAIL
    t11 = r0.get("table11_k0_control")
    if not isinstance(t11, dict):
        return FAIL
    if t11.get("all_re_omega_zero") is not True:
        return FAIL
    if t11.get("all_im_omega_positive") is not True:
        return FAIL
    if t11.get("tadpole_matches") is not True:
        return FAIL
    if t11.get("all_theorem_b_satisfied_weighted") is not True:
        return FAIL
    if t11.get("total_weighted_ratio") != "-1/17":
        return FAIL
    return PASS


def _grade_r1(r1: dict) -> str:
    if not isinstance(r1, dict):
        return FAIL
    if r1.get("sympy_pairwise_6of6_exact") is not True:
        return FAIL
    if r1.get("sympy_eighth_factorization_exact") is not True:
        return FAIL
    if r1.get("extremal_witness_attains_minus_eighth") is not True:
        return FAIL
    if r1.get("random_su3_trials") != TH["num_random_su3_trials"]:
        return FAIL
    min_pair = r1.get("random_min_pairwise")
    if not _is_finite_number(min_pair) or float(min_pair) < TH["pairwise_num_tol"]:
        return FAIL
    bfgs_min = r1.get("bfgs_min_q0")
    if not _is_finite_number(bfgs_min) or float(bfgs_min) < -0.125 - TH["bfgs_min_tol"]:
        return FAIL
    if r1.get("factorizable_scan_count", 0) <= 0:
        return FAIL
    if r1.get("factorizable_violations") != 0:
        return FAIL
    return PASS


def _grade_r2(r2: dict) -> str:
    if not isinstance(r2, dict):
        return FAIL
    if r2.get("k_max_scanned") != TH["k_scan_max"]:
        return FAIL
    if r2.get("generic_points_agree") is not True:
        return FAIL
    if r2.get("unit_area_mod4_law_exact") is not True:
        return FAIL
    if r2.get("half_area_equal_density_exact") is not True:
        return FAIL
    if r2.get("valid_lattice_configs_count", 0) <= 0:
        return FAIL
    return PASS


def _grade_r3(r3: dict) -> str:
    if not isinstance(r3, dict):
        return FAIL
    if r3.get("exhaustive_configs_checked", 0) <= 0:
        return FAIL
    if r3.get("all_farkas_duals_verified") is not True:
        return FAIL
    if r3.get("bbb_half_integer_f1_fails_threshold") is not True:
        return FAIL
    feasible_count = r3.get("feasible_nonzero_k_count")
    if not isinstance(feasible_count, int) or isinstance(feasible_count, bool) or feasible_count < 0:
        return FAIL
    if feasible_count == 0 and r3.get("universal_continuous_nogo_all_classes") is not True:
        return FAIL
    if feasible_count > 0 and not r3.get("feasible_witnesses"):
        return FAIL
    return PASS


def _grade_r4(r4: dict) -> str:
    if not isinstance(r4, dict):
        return FAIL
    if r4.get("all_15_open_moduli_nontrivial_z2z2_character") is not True:
        return FAIL
    if r4.get("twisted_fixed_tori_counted") is not True:
        return FAIL
    hatches = r4.get("escape_hatches")
    if not isinstance(hatches, list) or len(hatches) < 3:
        return FAIL
    return PASS


def _grade_r5(r5: dict) -> str:
    if not isinstance(r5, dict):
        return FAIL
    if r5.get("lean_compiled") is not True:
        return FAIL
    if r5.get("lean_warnings") != 0:
        return FAIL
    if r5.get("lean_sorry_count") != 0:
        return FAIL
    if r5.get("lean_native_decide_count") != 0:
        return FAIL
    if r5.get("lean_classical_choice_count") != 0:
        return FAIL
    thm_count = r5.get("lean_theorem_count", 0)
    mut_total = r5.get("lean_mutations_total", 0)
    mut_rejected = r5.get("lean_mutations_rejected", 0)
    if thm_count < TH["lean_min_theorems"]:
        return FAIL
    if mut_total < TH["lean_min_mutations"] or mut_rejected != mut_total:
        return FAIL
    if r5.get("figure_png_exists") is not True or r5.get("figure_pdf_exists") is not True:
        return FAIL
    if r5.get("figure_dpi") != TH["figure_dpi"] or r5.get("figure_arial_only") is not True:
        return FAIL
    return PASS


def evaluate(measured: dict) -> dict:
    """Compute fail-closed gate grades and overall verdict from measured dictionary."""
    if not isinstance(measured, dict):
        return {
            "gates": {"R0": FAIL, "R1": FAIL, "R2": FAIL, "R3": FAIL, "R4": FAIL, "R5": FAIL},
            "verdict": VERDICT_FAIL,
        }
    gates = {
        "R0": _grade_r0(measured.get("R0")),
        "R1": _grade_r1(measured.get("R1")),
        "R2": _grade_r2(measured.get("R2")),
        "R3": _grade_r3(measured.get("R3")),
        "R4": _grade_r4(measured.get("R4")),
        "R5": _grade_r5(measured.get("R5")),
    }
    r3 = measured.get("R3") if isinstance(measured.get("R3"), dict) else {}
    feasible_count = r3.get("feasible_nonzero_k_count")

    if (
        all(gates[k] == PASS for k in ("R0", "R1", "R2", "R3", "R4", "R5"))
        and feasible_count == 0
        and r3.get("universal_continuous_nogo_all_classes") is True
    ):
        verdict = VERDICT_OBSTRUCTED
    elif (
        all(gates[k] == PASS for k in ("R0", "R1", "R2", "R3"))
        and isinstance(feasible_count, int)
        and not isinstance(feasible_count, bool)
        and feasible_count > 0
    ):
        verdict = VERDICT_FEASIBLE
    else:
        verdict = VERDICT_FAIL

    return {"gates": gates, "verdict": verdict}
