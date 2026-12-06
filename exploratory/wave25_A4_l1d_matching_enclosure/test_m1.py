"""Verification and mutation tests for Wave 25 A4a Task M1 (exact D=4 cusp matching)."""
from __future__ import annotations

import copy
from fractions import Fraction as Q
import json
from pathlib import Path

import verdict as v

ROOT = Path(__file__).resolve().parent
M1_JSON = ROOT / "results" / "m1_cusp_matching.json"


def _load_m1() -> dict:
    raw = M1_JSON.read_text(encoding="utf-8")
    return json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {c}")))


def test_m1_rfc8259_and_grade_certified():
    m1 = _load_m1()
    gb = m1["gate_booleans"]
    assert gb == {
        "box_exact": True,
        "logl_exact_cancel": True,
        "cut_exact_match": True,
        "finite_proj_certified": True,
        "ratio_consistent": True,
        "uv_agnostic_counterterms_free": True,
    }
    assert v.grade_m1_cusp(**gb) == "CERTIFIED"


def test_m1_exact_symbolic_residuals_zero():
    m1 = _load_m1()
    g1a = m1["G1a_box_identity"]
    assert g1a["pass"] is True
    assert g1a["eps_m2_residual"] == "0"
    assert g1a["eps_m1_residual"] == "0"
    assert g1a["eps_0_residual"] == "0"
    assert g1a["polynomial_contact_shift_G2"] == [0, 0, 0, 0]

    sym = m1["G1b_G1c_cusp_symbolic"]
    assert sym["deg1_exact_match"] is True and sym["deg1_residual"] == "0"
    assert sym["deg2_exact_zero"] is True and sym["deg2_residual"] == "0"
    assert sym["deg3_exact_match"] is True and sym["deg3_residual"] == "0"
    assert sym["deg3_logL_cancel_residual"] == "0"
    assert sym["deg3_sum_xHx_over_sigma3"] == "5"
    assert sym["deg4_exact_match"] is True and sym["deg4_residual"] == "0"
    assert sym["deg4_logL_cancel_residual"] == "0"
    assert sym["deg4_sum_xHx_over_sigma2_sq"] == "1/4"


def test_m1_rho_and_clog_enclosures():
    m1 = _load_m1()
    arb = m1["G1d_arb_enclosures"]
    rc = arb["rho_constants"]
    assert rc["rho3_strictly_below_21_on_entire_window"] is True
    assert rc["rho4_strictly_below_21_on_entire_window"] is True
    assert 20.67 < rc["rho3_at_lnE_minus10"]["mid"] < 20.69
    assert 20.27 < rc["rho4_at_lnE_minus10"]["mid"] < 20.29
    assert 9.19 < rc["rho3_at_lnE_minus4p2587"]["mid"] < 9.20
    assert 8.79 < rc["rho4_at_lnE_minus4p2587"]["mid"] < 8.80

    # Match 17C c_log_at_gap to 15+ digits
    c3 = arb["c_log_at_gap"]["g3"]
    c4 = arb["c_log_at_gap"]["g4"]
    assert Q(c3["lo"]) <= Q(c3["hi"])
    assert Q(c4["lo"]) <= Q(c4["hi"])
    assert abs(c3["mid"] - 6.0436588571868855e-6) < 1e-18
    assert abs(c4["mid"] - 1.4036222567496516e-7) < 1e-19

    # Delta g window encloses both endpoints
    win = arb["delta_g_n8_exact_window"]
    ep_lo = arb["delta_g_n8_endpoints"]["lnE_minus10"]
    ep_hi = arb["delta_g_n8_endpoints"]["lnE_minus4p2587"]
    assert win["g0"]["lo"] == "0" and win["g0"]["hi"] == "0"
    assert win["g2"]["lo"] == "0" and win["g2"]["hi"] == "0"
    for k in ("g3", "g4"):
        assert Q(win[k]["lo"]) <= Q(ep_hi[k]["lo"]) <= Q(ep_hi[k]["hi"]) <= Q(win[k]["hi"])
        assert Q(win[k]["lo"]) <= Q(ep_lo[k]["lo"]) <= Q(ep_lo[k]["hi"]) <= Q(win[k]["hi"])


def test_m1_crosscheck_and_24e_discrepancy_audit():
    m1 = _load_m1()
    arb = m1["G1d_arb_enclosures"]
    kc = arb["kinematic_ratio_crosscheck"]
    assert kc["pass"] is True
    assert 0.0 < kc["max_abs_err_upper"] < 1e-35
    assert 0.0 < kc["arc_poly_projection_max_err_upper"] < 1e-11
    assert 0.0 < kc["cauchy_residue_2d_crosscheck_err_upper"] < 1e-10

    disc = arb["n8_vs_24e_row_discrepancy"]
    eff = disc["effective_delta_g_via_Cbare_inv_lnE_minus10"]
    # Verify non-zero 24E pure-GR dressing discrepancy is rigorously bounded
    assert eff["g0"]["mid"] < -4.0e-5
    assert eff["g3"]["mid"] > 4.0e-3
    assert eff["g4"]["mid"] < -2.0e-3
    assert arb["uv_agnostic_counterterm_audit"]["uv_complete_T6_free_counterterms"] == 0
    assert len(arb["uv_agnostic_counterterm_audit"]["uv_agnostic_EFT_free_counterterms"]) == 2


def test_m1_grade_mutations():
    m1 = _load_m1()
    base = m1["gate_booleans"]
    for key in ("box_exact", "logl_exact_cancel", "cut_exact_match", "ratio_consistent"):
        mut = copy.deepcopy(base)
        mut[key] = False
        assert v.grade_m1_cusp(**mut) == "FAIL"
    mut_open = copy.deepcopy(base)
    mut_open["finite_proj_certified"] = False
    assert v.grade_m1_cusp(**mut_open) == "OPEN"
