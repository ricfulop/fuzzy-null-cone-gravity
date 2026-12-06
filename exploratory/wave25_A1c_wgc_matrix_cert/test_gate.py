"""Task-0 adversarial gate tests for Wave 25 Lane A1c (`verdict.py` + `design_gate.json`)."""
from __future__ import annotations

import copy
import math
from fractions import Fraction
from pathlib import Path

import pytest

import verdict as V

LANE = Path(__file__).resolve().parent
GATE = V.load_strict_json(LANE / "design_gate.json")


def _dyadic_lower(val_q: Fraction) -> dict[str, object]:
    """Build a valid exact dyadic + dual outward-rounded lower display float."""
    # Exact power-of-two representation for testing
    man = int(val_q * (1 << 40))
    exp = -40
    q_exact = Fraction(man, 1 << 40)
    f = float(q_exact)
    while Fraction(f) > q_exact or Fraction(repr(f)) > q_exact:
        f = math.nextafter(f, -math.inf)
    return {"man": str(man), "exp": exp, "float_outward": f}


def _dyadic_upper(val_q: Fraction) -> dict[str, object]:
    man = int(val_q * (1 << 40))
    exp = -40
    q_exact = Fraction(man, 1 << 40)
    f = float(q_exact)
    while Fraction(f) < q_exact or Fraction(repr(f)) < q_exact:
        f = math.nextafter(f, math.inf)
    return {"man": str(man), "exp": exp, "float_outward": f}


def _make_valid_bundle() -> dict[str, object]:
    e1 = {
        "all_five_sum_rules_zero_residual": True,
        "ibeta2_3_printed_double_pole_confirmed": True,
        "z2_x_z2_em_duality_verified": True,
        "tree_uv_completions_matched": True,
        "footnote16_sign_typo_recorded": True,
        "spins_even_verified": [0, 2, 4, 6, 8],
        "spins_odd_verified": [3, 5, 7],
        "ibeta2_3_double_pole_witnesses": {
            str(s): {
                "printed_double_pole_coeff": "1/2",
                "fixed_is_pure_polynomial_in_y": True,
                "direct_derivation_zero_residual": True,
            }
            for s in (2, 4, 6, 8, 3, 5, 7)
        },
    }

    bmarks = {}
    for name, bspec in GATE["stage_thresholds"]["E2_allspin_wgc_and_matrix_cert"]["benchmarks"].items():
        c1_q = Fraction(bspec["max_c1_eff_rational"]) - Fraction(1, 2)
        row = {
            "all_spin_certified": True,
            "bug2_psi4_cancellation_exact": True,
            "bug3_psi2_cancellation_exact": True,
            "beta2_discard_exact": True,
            "r_low_certified": True,
            "t2_certified": True,
            "t3_certified": True,
            "t4_spot_checks_passed": True,
            "t4_spot_check_count": 6,
            "l_cut": 120,
            "x0_rational": "1/10",
            "mu1_f_exact_zero": bspec["f3_free_required"],
            "mu1_h_exact_zero": bspec["h3_free_required"],
            "c1_eff_exact_rational": str(c1_q),
            "c1_eff_dyadic_ub": _dyadic_upper(c1_q),
            "l0_v0_min_lb": _dyadic_lower(Fraction(1, 2)),
            "l0_vm0_min_lb": _dyadic_lower(Fraction(0) if bspec["exact_duality_boundary_l0_vm0"] else Fraction(1, 4)),
            "r_low_min_scalar_lb": _dyadic_lower(Fraction(1, 1000)),
            "t2_min_scalar_lb": _dyadic_lower(Fraction(1, 100)),
            "t3_min_scalar_lb": _dyadic_lower(Fraction(1, 10000)),
            "large_b_scalar_floor_lb": _dyadic_lower(Fraction(1, 2)),
            "matrix_psd_certified": bspec["matrix_psd_required"],
        }
        if bspec["matrix_psd_required"]:
            row.update({
                "r_low_min_det_lb": _dyadic_lower(Fraction(1, 100000)),
                "t2_min_det_lb": _dyadic_lower(Fraction(1, 1000)),
                "t3_min_det_lb": _dyadic_lower(Fraction(1, 100000)),
                "large_b_det_coeff_lb": _dyadic_lower(Fraction(1, 4)),
            })
        bmarks[name] = row

    e2 = {
        "benchmarks": bmarks,
        "matrix_det_mutation_control": {
            "certified": False,
            "diagonals_still_positive": True,
            "rejected_as_expected": True,
            "reason": "matrix_det_nonpositive",
            "witness_det_ub": _dyadic_upper(Fraction(-1, 1000)),
        },
    }

    bnames = list(bmarks.keys())
    e3 = {
        "pinned_sm_inputs_sha256": dict(GATE["pinned_sm_inputs_sha256"]),
        "max_sm_recomp_rel_err": 1e-15,
        "all_sm_inside_all_benchmarks": True,
        "sm_scales": {
            sc: {
                "benchmark_evals": {
                    bn: {"all_corners_inside": True, "min_lhs_lb": _dyadic_lower(Fraction(1, 10))}
                    for bn in bnames
                }
            }
            for sc in ("M_eq_me_primary", "M_eq_2me_secondary")
        },
        "ir_impact_parameter_ceilings": {
            sch: {
                "b_tilde_max_lb": _dyadic_lower(Fraction(1000)),
                "b_phys_max_GeV_inv_lb": _dyadic_lower(Fraction(1000000)),
            }
            for sch in ("H0_over_me", "1e-10", "1e-6")
        },
    }

    e4 = {
        "lean_version": "4.36.0",
        "zero_warnings": True,
        "zero_sorry_or_admit": True,
        "zero_native_decide": True,
        "build_succeeded": True,
        "imports": ["Init"],
        "used_axioms": ["propext", "Classical.choice", "Quot.sound"],
        "theorem_count": 24,
        "axiom_free_theorem_count": 8,
        "mutations_total": 10,
        "mutations_rejected": 10,
    }

    e5 = {
        "link1_pass_claimed": False,
        "link1_full_pass_granted": False,
        "figures_present_and_verified": True,
        "arial_only_pdf_fonts": True,
        "reproduce_check_passed": True,
        "leaf_tamper_100pct_caught": True,
        "zero_banned_tokens": True,
        "git_provenance_clean": True,
        "verified_figures": list(GATE["stage_thresholds"]["E5_packaging_and_honest_scope"]["required_figures"]),
    }
    return {"e1": e1, "e2": e2, "e3": e3, "e4": e4, "e5": e5}


def test_gate_pinned_inputs_present_and_match_sha256() -> None:
    import hashlib
    for fname, expected in GATE["pinned_sm_inputs_sha256"].items():
        p = LANE / "inputs" / fname
        assert p.is_file(), f"Missing vendored input {p}"
        got = hashlib.sha256(p.read_bytes()).hexdigest()
        assert got == expected, f"SHA mismatch on {fname}"


def test_all_four_verdict_classes_reachable() -> None:
    b = _make_valid_bundle()
    assert V.compute_verdict(GATE)["track_verdict"] == "A1C_NOT_RUN"
    assert V.compute_verdict(GATE, e1=b["e1"])["track_verdict"] == "A1C_PARTIAL_CERTIFIED"
    res_pass = V.compute_verdict(GATE, **b)
    assert res_pass["track_verdict"] == "A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED"
    assert res_pass["link1_pass_claimed"] is False
    assert res_pass["link1_full_pass_granted"] is False

    bad = copy.deepcopy(b)
    bad["e1"]["ibeta2_3_printed_double_pole_confirmed"] = False
    assert V.compute_verdict(GATE, **bad)["track_verdict"] == "A1C_OBSTRUCTED"


def test_dyadic_inward_rounding_caught_both_binary64_and_decimal_repr() -> None:
    # Exact dyadic 1/3-like value: man = 33333333333333333333, exp = -66
    # Construct an inward-rounded lower bound by bumping float_outward up by 1 ULP!
    b = _make_valid_bundle()
    entry = b["e2"]["benchmarks"]["pure_g2_sharp"]["r_low_min_scalar_lb"]
    q_exact = Fraction(int(entry["man"]), 1 << (-entry["exp"]))
    # Bump float_outward above q_exact by 1 ULP -> MUST FAIL!
    entry["float_outward"] = math.nextafter(float(q_exact), math.inf)
    res = V.compute_verdict(GATE, **b)
    assert res["track_verdict"] == "A1C_OBSTRUCTED"
    assert any("inward_rounding_lower" in r for r in res["failure_reasons"]["E2"])

    # Also catch decimal-repr inward rounding (e.g. a binary64 float <= q whose repr(f) > q)!
    # Find an exact dyadic q lying strictly between Fraction(f) and Fraction(repr(f)) for f = 0.1!
    f01 = 0.1
    assert Fraction(f01) > Fraction(repr(f01))  # 0.1 in binary64 > 1/10!
    # Pick q = Fraction(repr(f01)) = 1/10? Not dyadic, so pick exact dyadic strictly between 1/10 and Fraction(0.1):
    # Actually test upper direction with f = 0.1: Fraction(0.1) > 1/10, pick exact dyadic q between 1/10 and Fraction(0.1)!
    # At scale 2^-60: int(0.1 * 2^60) / 2^60 < Fraction(0.1) and > 1/10!
    # Check:
    k = int(Fraction(1, 10) * (1 << 60)) + 1
    q_mid = Fraction(k, 1 << 60)
    assert Fraction(repr(f01)) < q_mid < Fraction(f01)
    ok_up, _, err_up = V.check_dyadic_outward({"man": str(k), "exp": -60, "float_outward": f01}, "upper")
    assert ok_up is False and err_up == "inward_rounding_upper"


def test_native_bool_and_int_guards_refuse_coercions() -> None:
    b = _make_valid_bundle()
    # String "true" or int 1 must NEVER pass bool check!
    for bad_val in ("true", 1, [True]):
        m = copy.deepcopy(b)
        m["e1"]["z2_x_z2_em_duality_verified"] = bad_val
        assert V.compute_verdict(GATE, **m)["track_verdict"] == "A1C_OBSTRUCTED"

    # Bool True must NEVER pass int check (theorem_count=True == 1)!
    m2 = copy.deepcopy(b)
    m2["e4"]["theorem_count"] = True
    assert V.compute_verdict(GATE, **m2)["track_verdict"] == "A1C_OBSTRUCTED"

    # Duplicate imports ["Init", "Init"] and duplicate axioms MUST fail!
    m3 = copy.deepcopy(b)
    m3["e4"]["imports"] = ["Init", "Init"]
    assert V.compute_verdict(GATE, **m3)["track_verdict"] == "A1C_OBSTRUCTED"

    m4 = copy.deepcopy(b)
    m4["e4"]["used_axioms"] = ["propext", "propext"]
    assert V.compute_verdict(GATE, **m4)["track_verdict"] == "A1C_OBSTRUCTED"


def test_matrix_det_mutation_control_and_honest_scope_guards() -> None:
    b = _make_valid_bundle()
    # Dropping or faking matrix_det_mutation_control MUST fail!
    m1 = copy.deepcopy(b)
    m1["e2"]["matrix_det_mutation_control"]["certified"] = True
    assert V.compute_verdict(GATE, **m1)["track_verdict"] == "A1C_OBSTRUCTED"

    m2 = copy.deepcopy(b)
    m2["e2"]["matrix_det_mutation_control"]["witness_det_ub"] = _dyadic_upper(Fraction(1, 1000))
    assert V.compute_verdict(GATE, **m2)["track_verdict"] == "A1C_OBSTRUCTED"

    # Forging link1_full_pass_granted = True MUST fail!
    m3 = copy.deepcopy(b)
    m3["e5"]["link1_full_pass_granted"] = True
    assert V.compute_verdict(GATE, **m3)["track_verdict"] == "A1C_OBSTRUCTED"

    # Dropping a required matrix det lower bound MUST fail!
    m4 = copy.deepcopy(b)
    del m4["e2"]["benchmarks"]["full_rn_wgc_matrix"]["t3_min_det_lb"]
    assert V.compute_verdict(GATE, **m4)["track_verdict"] == "A1C_OBSTRUCTED"
