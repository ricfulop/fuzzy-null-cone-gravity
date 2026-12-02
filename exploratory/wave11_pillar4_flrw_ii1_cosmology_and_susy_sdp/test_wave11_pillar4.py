#!/usr/bin/env python3
"""Offline pytest suite for Wave 11 Pillar 4 (Modules 4a, 4b, Lean 4, Figures, Hygiene)."""

from __future__ import annotations

import json
import math
import re
import subprocess
from pathlib import Path
from typing import Any, Dict

import pytest

from common_w11_p4 import (
    DECISIONS_TSV,
    FIG_DIR,
    PILLAR4_W11_DIR,
    assert_no_banned_tokens,
    check_no_nans,
    verify_pdf_arial_only,
)


@pytest.fixture(scope="module")
def m4a() -> Dict[str, Any]:
    path = PILLAR4_W11_DIR / "module4a_results.json"
    raw = path.read_text(encoding="utf-8")
    assert_no_banned_tokens(raw, context=path.name)
    data = json.loads(raw)
    check_no_nans(data, path=path.name)
    return data


@pytest.fixture(scope="module")
def m4b() -> Dict[str, Any]:
    path = PILLAR4_W11_DIR / "module4b_results.json"
    raw = path.read_text(encoding="utf-8")
    assert_no_banned_tokens(raw, context=path.name)
    data = json.loads(raw)
    check_no_nans(data, path=path.name)
    return data


def test_module4a_first_law_and_ii1_fork(m4a: Dict[str, Any]) -> None:
    flrw = m4a["flrw_ii1_algebra_and_first_law"]
    clocks = flrw["smooth_gamma_clocks"]
    assert [c["k_cl"] for c in clocks] == [4, 16, 28, 36]
    for bg in flrw["backgrounds"].values():
        rows = bg["rows"]
        assert len(rows) >= 5
        assert max(r["cai_kim_rel_err"] for r in rows) <= 1e-12
        assert max(r["hayward_rel_err"] for r in rows) <= 1e-12
        assert max(abs(r["clock_shift_over_S_AH_k36"]) for r in rows) < 1e-115

    fork = flrw["fork_S_dS_vs_S_AH"]
    assert fork["S_dS_only_linear_DR2_DESY5_rho0"] == pytest.approx(2.321258, abs=1e-4)
    assert fork["S_dS_only_linear_DR2_DESY5_rho_neg088"] == pytest.approx(3.472057, abs=1e-4)
    assert fork["S_dS_only_linear_Euclid_Roman_rho_neg088"] == pytest.approx(9.136703, abs=1e-4)

    gsl_b = fork["S_AH_gsl_bulk_budget_DR2_DESY5"]
    assert gsl_b["required_Delta_S_bulk_min_nats"] > 3.0e122
    assert gsl_b["excess_factor_over_SMBH_bulk_entropy"] > 1.0e18
    assert gsl_b["full_FLRW_w_tot_min_z0_to_3"] > -1.0
    assert gsl_b["full_FLRW_apparent_horizon_GSL_holds"] is True
    assert gsl_b["phantom_crossing_z_c"] == pytest.approx(0.4052, abs=1e-3)


def test_module4a_models_abc_and_honest_audits(m4a: Dict[str, Any]) -> None:
    ma = m4a["model_a_thawing_quintessence"]
    assert len(ma["p_scan"]) == 6
    assert ma["best_overall_sigma_dr2_desy5_rho_neg088"] > 2.6
    assert ma["best_overall_sigma_stage4_euclid_roman"] > 8.0

    mb = m4a["model_b_running_vacuum"]
    b_cmb = mb["best_within_cmb_bound_abs_nu_le_1e_3"]
    assert abs(b_cmb["nu"]) <= 1e-3
    assert b_cmb["within_cmb_bbn_growth_bound_1e_3"] is True
    assert b_cmb["dr2_desy5_rho_neg088"]["sigma_2d_equiv"] > 3.8
    assert b_cmb["stage4_euclid_roman_rho_neg088"]["sigma_2d_equiv"] > 11.9

    mc = m4a["model_c_horizon_matter_exchange"]
    assert mc["exact_free_Om_wCDM_equiv_max_rel_err"] <= 1e-14
    best_lowz = min(mc["scan"], key=lambda r: r["dr2_desy5_tension_apparent_eos_fit"]["sigma_2d_equiv"])
    assert best_lowz["w0_micro"] >= -1.0
    assert best_lowz["gsl_S_AH_nondecreasing"] is True
    assert best_lowz["dr2_desy5_tension_apparent_eos_fit"]["sigma_2d_equiv"] < 0.2
    assert best_lowz["dr2_desy5_tension_low_z_only_distance_cpl"]["sigma_2d_equiv"] < 0.7

    bms = mc["growth_and_ap_benchmarks"]
    assert len(bms) == 4
    bm_085_010 = [b for b in bms if abs(b["w0_micro"] + 0.85) < 1e-9 and abs(b["beta"] - 0.10) < 1e-9][0]
    row_z05 = [r for r in bm_085_010["observables_by_z"] if abs(r["z"] - 0.5) < 1e-9][0]
    assert row_z05["fsigma8_delta_rel_diff_vs_CPL"] < -0.20
    assert row_z05["fsigma8_theta_rel_diff_vs_CPL"] < -0.10

    neg = m4a["negative_control_lcdm"]
    assert neg["w0"] == -1.0 and neg["wa"] == 0.0 and neg["nu"] == 0.0 and neg["beta"] == 0.0
    assert neg["2d_dr2_desy5_rho_neg088"]["sigma_2d_equiv"] > 3.9

    kd = m4a["kdS_naturalness_audit"]
    assert kd["dynamically_derived_from_Uq_sl2_FLRW"] is False
    assert len(kd["lambda_boundary_sensitivity"]) == 3
    for trial in kd["lambda_boundary_sensitivity"]:
        assert trial["dynamical_selection_of_1p191e123"] is False
        assert trial["local_eigenvalue_at_k_IR"] == pytest.approx(-3.0, abs=1e-12)


def test_module4b_gate0_and_finite_N_ward_before_sdp(m4b: Dict[str, Any]) -> None:
    g0 = m4b["gate0_d4_n2_quadrature"]
    assert g0["passed"] is True
    assert g0["tol_rel"] == pytest.approx(1e-11)
    for pt_key in ("point_05_05", "point_025_00"):
        pt = g0[pt_key]
        assert pt["max_rel_err"] <= 1e-11
        for chk in pt["checks"].values():
            assert chk["rel_err"] <= 1e-11
        assert pt["neg_ctrl_ward_sign_flip_rel_err"] > 1.0
    assert g0["point_025_00"]["neg_ctrl_deg4_sign_flip_rel_err"] > 1.5

    fn = m4b["finite_N_deg4_ward_dimensions"]
    assert set(fn.keys()) == {"D4_N4", "D6_N4", "D10_N3"}
    for info in fn.values():
        assert info["fit_rel_err"] <= 1e-12
        assert info["t2_coeff"] == pytest.approx(info["analytic_t2_coeff"], abs=1e-12)


def test_module4b_reality_isotropic_and_split_sdp(m4b: Dict[str, Any]) -> None:
    ra = m4b["bridge_d_cross_check_and_reality_audit"]["reality_and_tr_mk2_audit"]
    assert ra["D4_N4"]["exact_real_detM_nonneg"] is True
    assert ra["D4_N6"]["exact_real_detM_nonneg"] is True
    assert ra["D4_N4"]["detM_max_imag_over_real"] < 1e-10
    assert ra["D4_N6"]["tr_mk2_max_real"] < 0.0
    assert ra["D6_N4"]["exact_real_detM_nonneg"] is False
    assert ra["D6_N4"]["sdp_score_gram_status"] == "phase_quenched_positive_measure_relaxation"
    assert ra["D4_N4"]["sdp_score_gram_status"] == "exact_D4_detM_nonneg_with_planar_tr_mk2_closure"
    assert ra["D4_N2_400draw_iso_split_audit"]["max_abs_E_plus_I"] < 1e-8
    assert ra["D4_N3_400draw_iso_split_audit"]["split_2plus2_tr_mk2_E_pos_count"] > 0

    iso = m4b["isotropic_soD_planar_sdp"]
    assert len(iso["points"]) == 18
    for p in iso["points"]:
        assert p["wave11_mixed_trace_sdp"]["statuses"] == ["Solved", "Solved"]
        expected_rigor = (
            "exact_D4_detM_nonneg_assuming_planar_tr_mk2_le_0"
            if p["D"] == 4
            else "phase_quenched_positive_measure_relaxation"
        )
        assert p["measure_rigor"] == expected_rigor
        assert p["t2_min_tightening_factor"] > 2000.0
        hmc = p["bridge_d_N8_hmc"]
        if hmc is not None:
            assert hmc["contained_in_t2_bracket"] is True
            if p["m2"] > 0.0:
                assert hmc["contained_in_Sym_bracket"] is True
            else:
                # D=4, N=8 massless S_ym/N^2 obeys exact (1 - 1/N^2) finite-N factor vs planar 1.5
                assert math.isclose(hmc["S_ym_per_N2"], 1.5 * (1.0 - 1.0 / 64.0), rel_tol=2e-3)

    ineg = iso["negative_controls"]
    assert ineg["negative_S_ym_status"] == "PrimalInfeasible"
    assert ineg["wrong_dilation_rhs12_S_ym_max"] > 2.9

    sp = m4b["anisotropic_split_planar_sdp"]
    assert len(sp["points"]) == 24
    expected_see_m0 = {(4, 2): 0.5, (6, 3): 1.0, (10, 3): 1.0, (10, 4): 1.5}
    for p in sp["points"]:
        b = p["baseline_dilation_only"]
        w = p["wave11_split_mixed_trace"]
        expected_sp_rigor = (
            "exact_D4_detM_nonneg_assuming_split_planar_tr_mk2_le_0"
            if p["D"] == 4
            else "phase_quenched_positive_measure_relaxation"
        )
        assert p["split_measure_rigor"] == expected_sp_rigor
        assert b["statuses"] == ["Solved", "DualInfeasible"]
        assert b["t2_E_over_t2_I_max"] is None
        assert w["statuses"] == ["Solved", "Solved"]
        assert w["t2_E_over_t2_I_min"] > 0.0
        assert w["t2_E_over_t2_I_max"] is not None and math.isfinite(w["t2_E_over_t2_I_max"])
        if p["m2"] == 0.0:
            assert w["S_EE_max"] == pytest.approx(expected_see_m0[(p["D"], p["d_ext"])], abs=1e-4)

    assert sp["split_negative_control"]["D4_2plus2_negative_S_EI_status"] == "PrimalInfeasible"


def test_lean4_theorems_offline_zero_sorry() -> None:
    lean_bin = Path("/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean")
    lean_file = PILLAR4_W11_DIR / "wave11_pillar4_cosmo_susy_theorems.lean"
    proc = subprocess.run(
        [str(lean_bin), str(lean_file)],
        env={"ELAN_OFFLINE": "1", "PATH": "/usr/bin:/bin"},
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, f"Lean stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}"
    combined = proc.stdout + "\n" + proc.stderr
    assert "warning" not in combined.lower()
    assert "sorry" not in combined.lower()
    assert "Wave11Pillar4.flrw_apparent_horizon_gsl_iff" in combined
    assert "Wave11Pillar4.score_gram_m2_zero_nonzero_t2" in combined


def test_figures_arial_and_hygiene_zero_banned_tokens() -> None:
    stems = (
        "fig1_flrw_ii1_models_vs_desi_euclid",
        "fig2_apparent_phantom_gsl_and_growth",
        "fig3_susy_mixed_trace_sdp_anisotropy_d4_d6_d10",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000
        pdf = FIG_DIR / f"{stem}.pdf"
        fonts = verify_pdf_arial_only(pdf)
        assert all("Arial" in f for f in fonts)
        txt = subprocess.run(["pdftotext", str(pdf), "-"], capture_output=True, text=True, check=True)
        assert "???" not in txt.stdout
        assert_no_banned_tokens((FIG_DIR / f"{stem}.svg").read_text(encoding="utf-8"), context=stem)

    report_path = PILLAR4_W11_DIR / "report.md"
    assert report_path.exists()
    rep_txt = report_path.read_text(encoding="utf-8")
    for forbidden in ("file://", "http://", "https://", "worktrees/", "/Users/"):
        assert forbidden not in rep_txt, f"Forbidden non-relative link substring '{forbidden}' found in report.md"
    links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", rep_txt)
    assert len(links) > 0
    for target in links:
        rel_path = target.split("#")[0]
        assert not rel_path.startswith("/"), f"Non-relative link in report.md: {target}"
        assert (PILLAR4_W11_DIR / rel_path).exists(), f"Broken relative link in report.md: {target}"
    assert "## Attention" in rep_txt

    assert DECISIONS_TSV.exists()
    assert_no_banned_tokens(DECISIONS_TSV.read_text(encoding="utf-8"), context=DECISIONS_TSV.name)
    for p in PILLAR4_W11_DIR.rglob("*"):
        if p.is_file() and p.suffix in {".py", ".json", ".lean", ".md", ".svg", ".tsv"}:
            assert_no_banned_tokens(p.read_text(encoding="utf-8"), context=p.name)
