"""Verification and mutation tests for Wave 25 A4a Task M2 (128-bit Arb modular enclosure)."""
from __future__ import annotations

import copy
from fractions import Fraction as Q
import json
from pathlib import Path

import verdict as v

ROOT = Path(__file__).resolve().parent
M2_JSON = ROOT / "results" / "m2_modular_enclosure.json"


def _load_m2() -> dict:
    raw = M2_JSON.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {c}")))


def test_m2_rfc8259_and_grade_certified():
    m2 = _load_m2()
    gb = m2["gate_booleans"]
    assert gb == {
        "e00_ok": True,
        "e10_ok": True,
        "e01_ok": True,
        "e20_rigorous_tail_ok": True,
        "x17c_benchmark_contained": True,
    }
    assert v.grade_m2_modular(**gb) == "CERTIFIED"


def test_m2_modular_finite_parts_and_benchmarks():
    m2 = _load_m2()
    parts = m2["certified_modular_finite_parts"]
    expected = {
        "E00": 0.94134952785,
        "E10": 0.12764204983,
        "E01": 1.82569166782,
    }
    for k, ref in expected.items():
        rec = parts[k]
        assert Q(rec["lo"]) <= Q(rec["hi"])
        assert rec["rad"] <= 1e-8
        assert abs(rec["mid"] - ref) <= rec["rad"] + 5e-12

    e20 = parts["E20"]
    assert Q(e20["lo"]) <= Q(e20["hi"])
    assert e20["rad"] <= 1e-8
    assert 0.793717867 < e20["mid"] < 0.793717869

    h = m2["e20_mode_hierarchy_audit"]
    assert h["reproduces_17c_1mode_11digits"] is True
    assert h["reproduces_x17c_2mode_11digits"] is True
    assert h["all_modes_inside_2mode_certified_box"] is True
    assert h["x17c_2mode_inside_2mode_certified_box"] is True
    assert h["x17c_2mode_inside_tight_all_modes_box"] is False
    assert 5.8e-8 < h["x17c_2mode_minus_tight_all_modes_upper"] < 5.9e-8

    # Strict interval subset containment (not mere overlap), per @pumice #706 audit
    lo2 = Q(h["e20_2mode_certified_enclosure_arb"]["lo"])
    hi2 = Q(h["e20_2mode_certified_enclosure_arb"]["hi"])
    lo_all = Q(h["e20_all_modes_certified_arb"]["lo"])
    hi_all = Q(h["e20_all_modes_certified_arb"]["hi"])
    x17c_q = Q("0.79371792658")
    assert lo2 <= lo_all <= hi_all <= hi2
    assert lo2 <= x17c_q <= hi2
    assert hi_all < x17c_q

    # Regression guard: Region I sqrt must forward analytic=outer_analytic to Arb
    m2_src = (ROOT / "m2_modular_enclosure.py").read_text(encoding="utf-8")
    assert ".sqrt(analytic=outer_analytic)" in m2_src

    # Higher-mode M>=3 shift is strictly negative and resolved at >150 sigma above Arb radius
    sh = h["e20_higher_modes_M_ge_3_shift_arb"]
    assert Q(sh["hi"]) < 0
    assert -6.0e-8 < sh["mid"] < -5.7e-8


def test_m2_c211_ode_s_duality_and_tail_budgets():
    m2 = _load_m2()
    ver = m2["c211_verification"]
    assert ver["eq526_m1_exact"] is True
    assert ver["eq526_m2_exact"] is True
    assert ver["max_s_duality_abs_err_upper"] < 1e-18
    for idx in range(1, 9):
        assert ver["ode_residuals"][str(idx)] == "0"

    tb = m2["certified_tail_budgets"]["E20"]
    assert 0.0 < tb["lattice_tail"] < 1e-38
    assert 0.0 < tb["eisenstein_tail"] < 1e-17
    assert 0.0 < tb["c211_mixed_tail"] < 1e-23
    assert 0.0 < tb["c211_pure_tail"] < 1e-14
    assert 0.0 < tb["cusp_tail"] < 1e-10
    assert tb["total_tail_bound"] < 1e-10


def test_m2_gap_boxes_exact_containment():
    m2 = _load_m2()
    g = m2["t6_gap_coefficients"]
    for k in ("g0", "g2", "g3", "g4"):
        kh_lo, kh_hi = Q(g["keyhole_total_at_gap"][k][0]), Q(g["keyhole_total_at_gap"][k][1])
        sh_lo, sh_hi = Q(g["m1_n8_conversion_shift_window"][k][0]), Q(g["m1_n8_conversion_shift_window"][k][1])
        ft_lo, ft_hi = Q(g["finite_transfer_n8_box"][k][0]), Q(g["finite_transfer_n8_box"][k][1])
        sn_lo, sn_hi = (
            Q(g["finite_transfer_n8_plus_24e_disc_sensitivity_box"][k][0]),
            Q(g["finite_transfer_n8_plus_24e_disc_sensitivity_box"][k][1]),
        )
        assert kh_lo <= kh_hi
        assert sh_lo <= sh_hi
        assert ft_lo <= kh_lo + sh_lo and kh_hi + sh_hi <= ft_hi
        assert sn_lo <= ft_lo and ft_hi <= sn_hi


def test_m2_grade_mutations():
    m2 = _load_m2()
    base = m2["gate_booleans"]
    for key in ("e00_ok", "e10_ok", "e01_ok", "x17c_benchmark_contained"):
        mut = copy.deepcopy(base)
        mut[key] = False
        assert v.grade_m2_modular(**mut) == "FAIL"
    mut_cond = copy.deepcopy(base)
    mut_cond["e20_rigorous_tail_ok"] = False
    assert v.grade_m2_modular(**mut_cond) == "CONDITIONAL"
