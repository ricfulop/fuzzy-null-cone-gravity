"""Task-0 gate and fail-closed reducer tests for Wave 25 Lane A2d."""
from __future__ import annotations

import copy
from fractions import Fraction as Q
import math
from pathlib import Path
import sys

import pytest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import strict_json as sj
import verdict as V


def _dyad_export(q_val: Q, direction: str) -> dict:
    # Exact dyadic with exp=-20 rounded strictly outward
    shift = 20
    scaled = q_val * (1 << shift)
    if direction == "down":
        man = scaled.numerator // scaled.denominator
    else:
        man = (scaled.numerator + scaled.denominator - 1) // scaled.denominator
    exact = Q(man, 1 << shift)
    return {
        "dyadic": {"man": str(man), "exp": -shift},
        "float_outward": sj.outward_float_from_fraction(exact, direction),
    }


def _synthetic_passing_payload(gate: dict) -> dict:
    M_primary = Q(gate["shared_a5_c3_scales"]["common_M_primary_GeV"])
    s4_funcs = {}
    s3_funcs = {}
    for fn, a_val, psi2_p0 in (("F_g3_imp", Q(70, 1), Q(65, 1)), ("F_g4_imp", Q(25, 1), Q(99, 1))):
        s3_funcs[fn] = {
            "zero_gap_3zone_partition_verified": True,
            "certified_A_tail_lb": _dyad_export(a_val, "down"),
            "sectors": {
                sec: {
                    "zone1_high_sigma_certified": True,
                    "zone2_asymptotic_tail_certified": True,
                    "zone3_compact_core_certified": True,
                    "min_global_margin_lb": _dyad_export(Q(1, 10000), "down"),
                    "min_b3_weighted_lb": _dyad_export(Q(1, 1), "down"),
                }
                for sec in ("++", "+-")
            },
        }
        per_sc = {}
        for sc, sc_info in gate["shared_a5_c3_scales"]["schemes"].items():
            mir_q = Q(sc_info["m_IR_over_M"])
            delta_ir = (psi2_p0 + Q(1, 10)) * mir_q * mir_q
            # Exact conservative integer cube root
            ratio = a_val / delta_ir
            fl = ratio.numerator // ratio.denominator
            lo, hi = 1, 1
            while hi ** 3 <= fl:
                lo, hi = hi, hi * 2
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                if mid ** 3 <= fl:
                    lo = mid
                else:
                    hi = mid
            b_int = lo - 1
            phys_q = Q(b_int, 1) / M_primary
            per_sc[sc] = {
                "m_IR_over_M": sc_info["m_IR_over_M"],
                "delta_ir_total_upper_exact": f"{delta_ir.numerator}/{delta_ir.denominator}",
                "b_lin_max_int": b_int,
                "b_tilde_max_int": b_int,
                "physical_b_lin_max_GeV_inv_exact": f"{phys_q.numerator}/{phys_q.denominator}",
                "physical_b_lin_max_GeV_inv_floor": sj.exact_floor_sci_from_fraction(phys_q),
                "all_m_amgm_b3_suppressed": True,
                "exceeds_a5_binding_lumen_cap": True,
            }
        s4_funcs[fn] = {
            "A_eff_exact": f"{a_val.numerator}/{a_val.denominator}",
            "per_mir_scheme": per_sc,
        }
    return {
        "link1_full_pass_granted": False,
        "provenance": {
            "origin_main_ancestor": True,
            "quarantine_merge_base_rcs": {"c3c4dca": 1, "a0a5f68": 1, "417c8be": 1},
        },
        "S1": {
            "status": "COMPLETED",
            "theorems_proved": 20,
            "imports": ["Init"],
            "used_axioms": ["propext", "Quot.sound"],
            "mutations_tested": 6,
            "mutations_killed": 6,
            "compiler_warnings": 0,
            "zero_sorry_and_native_decide": True,
        },
        "S2": {
            "status": "COMPLETED",
            "literal_F_g4_J2_m1_pp_exact": "-87757/360360",
            "improved_F_g4_J2_m1_pp_exact": "272603/360360",
            "g5_cancellation_exact": True,
            "eq39_6of6_exact": True,
            "F_g3_matter_positive_on_unit_interval": True,
            "F_g4_matter_positive_on_unit_interval": True,
            "jacobi_9term_convex_verified": True,
        },
        "S3": {
            "status": "COMPLETED",
            "arb_prec_bits": 80,
            "functionals": s3_funcs,
            "overthreshold_negative_witnesses": [
                {"name": "literal_eq33b_J2_m1_pp", "certified_upper_bound": _dyad_export(Q(-1, 5), "up")},
                {"name": "overcap_ir_1e-6_plateau", "certified_upper_bound": _dyad_export(Q(-1, 1000000), "up")},
            ],
        },
        "S4": {
            "status": "COMPLETED",
            "continuous_all_m_amgm_ir_cert_verified": True,
            "functionals": s4_funcs,
        },
    }


def test_design_gate_strict_json_and_all_4_verdict_classes():
    gate = sj.load_json_strict(HERE / "design_gate.json")
    assert set(gate["verdict_classes"]) == {
        "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED",
        "A2D_PARTIAL_FUNCTIONAL_CERTIFIED",
        "A2D_OBSTRUCTED",
        "A2D_INCOMPLETE",
    }

    # 1. CERTIFIED
    base = _synthetic_passing_payload(gate)
    r1 = V.compute_verdict(base, gate)
    assert r1["overall_verdict"] == "A2D_HH_FLATSPACE_R3_B4_CORRIDOR_CERTIFIED", r1
    assert r1["link1_full_pass_granted"] is False

    # 2. PARTIAL (only F_g3_imp certified, F_g4_imp omitted cleanly)
    part = copy.deepcopy(base)
    del part["S3"]["functionals"]["F_g4_imp"]
    del part["S4"]["functionals"]["F_g4_imp"]
    r2 = V.compute_verdict(part, gate)
    assert r2["overall_verdict"] == "A2D_PARTIAL_FUNCTIONAL_CERTIFIED", r2

    # 3. INCOMPLETE (S3 pending)
    inc = copy.deepcopy(base)
    inc["S3"] = {"status": "PENDING"}
    inc["S4"] = {"status": "PENDING"}
    r3 = V.compute_verdict(inc, gate)
    assert r3["overall_verdict"] == "A2D_INCOMPLETE", r3

    # 4. OBSTRUCTED (link1_full_pass_granted = True)
    obs = copy.deepcopy(base)
    obs["link1_full_pass_granted"] = True
    r4 = V.compute_verdict(obs, gate)
    assert r4["overall_verdict"] == "A2D_OBSTRUCTED", r4


def test_fail_closed_type_quarantine_and_import_guards():
    gate = sj.load_json_strict(HERE / "design_gate.json")
    base = _synthetic_passing_payload(gate)

    # Non-bool string "false" / int 1 must be OBSTRUCTED
    m1 = copy.deepcopy(base)
    m1["S2"]["g5_cancellation_exact"] = "true"
    assert V.compute_verdict(m1, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    m2 = copy.deepcopy(base)
    m2["link1_full_pass_granted"] = 0
    assert V.compute_verdict(m2, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # Quarantine rc=128 (missing object, #3731) must be OBSTRUCTED
    m3 = copy.deepcopy(base)
    m3["provenance"]["quarantine_merge_base_rcs"]["c3c4dca"] = 128
    assert V.compute_verdict(m3, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # Duplicate Lean imports ["Init", "Init"] (#3538) and Classical.choice must be OBSTRUCTED
    m4 = copy.deepcopy(base)
    m4["S1"]["imports"] = ["Init", "Init"]
    assert V.compute_verdict(m4, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    m5 = copy.deepcopy(base)
    m5["S1"]["used_axioms"] = ["propext", "Classical.choice"]
    assert V.compute_verdict(m5, gate)["overall_verdict"] == "A2D_OBSTRUCTED"


def test_fail_closed_inward_float_cube_inflation_and_omission_bypass():
    gate = sj.load_json_strict(HERE / "design_gate.json")
    base = _synthetic_passing_payload(gate)

    # Inward float rounding on S3 margin (#1380/#3665) must be OBSTRUCTED
    m1 = copy.deepcopy(base)
    f_cur = m1["S3"]["functionals"]["F_g3_imp"]["sectors"]["++"]["min_global_margin_lb"]["float_outward"]
    m1["S3"]["functionals"]["F_g3_imp"]["sectors"]["++"]["min_global_margin_lb"]["float_outward"] = math.nextafter(
        math.nextafter(f_cur, math.inf), math.inf
    )
    assert V.compute_verdict(m1, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # Cube cap inflation +1 on S4 1e-6 must be OBSTRUCTED
    m2 = copy.deepcopy(base)
    row = m2["S4"]["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-6"]
    row["b_lin_max_int"] *= 2
    row["b_tilde_max_int"] = row["b_lin_max_int"]
    phys_q = Q(row["b_lin_max_int"], 1) / Q(gate["shared_a5_c3_scales"]["common_M_primary_GeV"])
    row["physical_b_lin_max_GeV_inv_exact"] = f"{phys_q.numerator}/{phys_q.denominator}"
    row["physical_b_lin_max_GeV_inv_floor"] = sj.exact_floor_sci_from_fraction(phys_q)
    assert V.compute_verdict(m2, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # Omission + inflation control (#3764): deleting 1e-10 while doubling 1e-6 MUST still grade OBSTRUCTED!
    m3 = copy.deepcopy(m2)
    del m3["S4"]["functionals"]["F_g3_imp"]["per_mir_scheme"]["1e-10"]
    assert V.compute_verdict(m3, gate)["overall_verdict"] == "A2D_OBSTRUCTED"

    # Display-float tamper (#3743): rounding floor UP above exact must be OBSTRUCTED
    m4 = copy.deepcopy(base)
    m4["S4"]["functionals"]["F_g4_imp"]["per_mir_scheme"]["1e-10"]["physical_b_lin_max_GeV_inv_floor"] = "9.999999e+99"
    assert V.compute_verdict(m4, gate)["overall_verdict"] == "A2D_OBSTRUCTED"


def test_strict_json_rejects_dups_nan_overflow_underflow_and_controls():
    with pytest.raises(ValueError):
        sj.loads_strict('{"a": 1, "a": 2}')
    with pytest.raises(ValueError):
        sj.loads_strict('{"a": NaN}')
    with pytest.raises(ValueError):
        sj.loads_strict('{"a": 1e400}')
    with pytest.raises(ValueError):
        sj.loads_strict('{"a": 1e-400}')
    with pytest.raises(ValueError):
        sj.loads_strict('{"a": -2e-500}')
    with pytest.raises(ValueError):
        sj.loads_strict('{"a": "\x01"}')
    assert sj.loads_strict('{"z": 0.0, "nz": -0.0, "ok": 1e-300}')["z"] == 0.0
