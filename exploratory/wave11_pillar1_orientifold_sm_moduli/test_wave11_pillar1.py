#!/usr/bin/env python3
"""Comprehensive behavioral verification suite for Wave 11 Pillar 1."""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import module1a_orientifold_tadpoles_higgs as m1a
import module1b_flux_moduli_fourway_closure as m1b
import module1c_worldsheet_yukawa_textures as m1c
import pillar1_common as p1c


def test_module1a_orientifold_end_to_end() -> None:
    """Verify Gate 0 controls, all 3 negative controls, and bounded N_H=7 classification floor."""
    res = m1a.run_module1a(write_outputs=False, log_decision=False)
    win = res["gate0_positive_controls"]["winning_minimal_nh7_vacuum"]
    assert win["rr_tadpole_residual"] == [0, 0, 0, 0]
    assert win["rr_tadpole_cancelled"] is True
    assert win["k_theory_probe_mod2"] == [0, 0, 0, 0]
    assert win["k_theory_passed"] is True
    assert win["exact_arctan_susy_passed"] is True
    assert win["max_arctan_residual_rad"] <= 1e-14
    pchi = math.prod(win["stabilized_chi_ratios"])
    for st_name, dbi_val in win["stack_DBI_factors"].items():
        assert math.isclose(dbi_val, win["stack_calibrated_Re_Z"][st_name] * pchi, rel_tol=1e-12)
    assert math.isclose(win["stack_DBI_factors"]["a_C"], 5.5, rel_tol=1e-12)
    assert win["stack_physical_vol_ratio"]["a_C"] > 1.5
    assert win["pati_salam_audit"]["n_gen_left_4_2L"] == 3
    assert win["pati_salam_audit"]["n_gen_right_4bar_2R"] == 3
    assert win["pati_salam_audit"]["higgs_sector"]["total_higgs_pairs"] == 7

    sm = win["pati_salam_audit"]["sm_4_anomaly_checks"]
    assert sm["n_generations"] == 3
    assert sm["total_weyl_fermions_incl_nuR"] == 48
    assert sm["n_su2_doublets_witten_even"] == 12
    assert abs(sm["tr_Y_gravitational_anomaly"]) <= 1e-14
    assert abs(sm["tr_SU3_sq_Y_anomaly"]) <= 1e-14
    assert abs(sm["tr_SU2_sq_Y_anomaly"]) <= 1e-14
    assert abs(sm["tr_Y_cubed_anomaly"]) <= 1e-14

    vfe = win["pati_salam_audit"]["visible_filler_exotics"]
    assert vfe["extra_SU2_L_doublets"] == 10
    assert vfe["extra_SU2_R_doublets"] == 6
    assert vfe["extra_SU4_C_fundamentals_4_or_4bar"] == 4
    assert vfe["su4_cubic_anomaly_from_fillers_net"] == 0
    assert vfe["all_fillers_pure_sym_nf0"] is False
    assert [r["n_f_flavor_pairs"] for r in vfe["per_filler"]] == [5, 3, 4]

    xcheck = res["gate0_positive_controls"]["bridge_d_6d_overlap_crosscheck"]
    assert xcheck["AB_QL_LL"]["exact_6D_overlap_index"] == 3
    assert xcheck["AC_split_2_plus_1"]["I_ac_overlap_index"] == -2
    assert xcheck["AC_split_2_plus_1"]["I_acp_overlap_index"] == -1

    neg = res["negative_controls"]
    assert neg["n1_wave10_unoriented_tadpoles"]["unoriented_Q_0_12_23_31"] == [14, -6, 4, 4]
    assert neg["n1_wave10_unoriented_tadpoles"]["rr_tadpole_cancelled"] is False
    assert neg["n2_rr_cancelled_k_theory_violation"]["rr_tadpole_cancelled"] is True
    assert neg["n2_rr_cancelled_k_theory_violation"]["k_theory_passed"] is False
    assert neg["n3_rr_and_k_theory_ok_susy_violation"]["rr_tadpole_cancelled"] is True
    assert neg["n3_rr_and_k_theory_ok_susy_violation"]["k_theory_passed"] is True
    assert neg["n3_rr_and_k_theory_ok_susy_violation"]["exact_arctan_susy_passed"] is False

    cls = res["systematic_classification"]
    assert cls["global_min_N_H_found"] == 7
    assert cls["zero_vacua_with_N_H_le_6"] is True
    assert cls["class_b_hidden_u_nd_total_vacua"] == 0
    k001 = cls["by_tilt_sector"]["[0, 0, 1]"]
    assert k001["u4_u2L_u2R_exact_vacua_count"] == 1280
    assert k001["u4_u2L_usp2R_exact_vacua_count"] == 28
    assert k001["u4_u2L_usp2R_min_N_H"] == 8


def test_module1b_flux_moduli_and_closure() -> None:
    """Verify GVW fluxes, 14x14 AdS/dS positive Hessians, A=0 runaway, RG, Bridge B, and CC audit."""
    res = m1b.run_module1b(write_outputs=False, log_decision=False)
    gvw = res["gvw_flux_benchmark"]
    assert 0 < gvw["N_flux_covering_T6"] <= 32
    assert gvw["within_covering_O3_tadpole"] is True
    assert gvw["unperturbed_abs_W_flux"] <= 1e-14
    assert gvw["unperturbed_max_abs_dW_flux"] <= 1e-14
    assert gvw["flux_8x8_hessian_positive_definite"] is True

    for key in ("primary_stabilized_vacuum", "secondary_large_w0_benchmark", "e2_instanton_benchmark"):
        vac = res[key]
        ads = vac["ads_solution"]
        ds = vac["ds_uplifted_solution"]
        fw = vac["fourway_closure_and_bounds"]
        assert ads["max_abs_DW"] <= 1e-12
        assert ads["hessian_positive_definite"] is True
        assert ads["hessian_min_eig"] > 0.0
        assert ds["max_abs_grad_y14"] <= 1e-11
        assert ds["analytic_vs_fd_grad_err"] <= 1e-8
        assert ds["hessian_positive_definite"] is True
        assert ds["hessian_min_eig"] > 0.0
        assert ds["V_dS_min_M_P4"] > 0.0
        assert 0.0 < ds["g_s"] < 1.0
        assert fw["fourway_closure_rel_err"] <= 1e-13
        assert fw["type_iia_3cycle_d6_scaling_audit"]["closure_3cycle_rel_err"] <= 1e-13
        assert fw["type_iia_3cycle_d6_scaling_audit"]["alpha_GUT_3cycle_D6"] > fw["alpha_GUT_from_D6_closure"]
        assert fw["bridgeB_bounds_comparison"]["A2_R8_uv_only"]["strictly_below_bound"] is True
        assert fw["cc_tuning_audit"]["remaining_tuning_decades_W0_or_uplift"] > 100.0

    neg = res["negative_control_noscale_runaway"]
    assert neg["runaway_confirmed"] is True
    assert neg["monotone_decreasing_toward_zero"] is True
    assert math.isclose(neg["exact_1_over_tau_cubed_ratio_tau1_to_100"], 1.0, rel_tol=1e-9)

    rg = res["ps_sm_rg_unification_audit"]
    assert rg["all_7_light_at_2TeV_negative_finding"]["hits_landau_pole_below_2e16"] is True
    assert rg["decoupled_6_of_7_at_Mint_exact_unification"]["max_2loop_spread_alpha_inv"] <= 1e-8
    assert res["rg_vs_closure_alpha_GUT_agreement"]["relative_difference"] < 0.01


def test_module1c_cim_yukawas_and_rank_theorem() -> None:
    """Verify CIM modular controls, parallel-brane negative control, Rank-1/Rank-2 theorem, and Rank-3 lift."""
    res = m1c.run_module1c(write_outputs=False, log_decision=False)
    gate0 = res["gate0_positive_and_negative_controls"]
    assert gate0["max_modular_rel_err"] <= 1e-13
    assert gate0["large_area_diagonal_dominance"][-1]["offdiag_over_diag"] < 1e-6
    assert gate0["negative_control_parallel_ab_sector"]["zero_yukawa_confirmed"] is True

    r1 = res["factorizable_rank1_single_higgs"]
    assert r1["m2_over_m3"] <= 1e-14
    assert r1["m1_over_m3"] <= 1e-14

    r2 = res["factorizable_rank2_mixed_higgs_obstruction"]
    assert r2["exact_rank_theorem_verified"] is True
    assert r2["mc_50_random_wilson_vev_max_m1_over_m3"] <= 1e-14

    r3 = res["nonfactorizable_rank3_siegel_lift"]
    assert r3["positive_definite_metric_up"] is True
    assert r3["positive_definite_metric_down"] is True
    assert 0.0 < r3["up_ratios_m_over_m3"][2] < r3["up_ratios_m_over_m3"][1] < 1.0
    assert 0.0 < r3["down_ratios_m_over_m3"][2] < r3["down_ratios_m_over_m3"][1] < 1.0
    assert r3["unitarity_err"] <= 1e-14


def test_lean4_theorems_compile_with_zero_axioms() -> None:
    """Compile Init-only Lean 4.36.0 theorems and verify zero sorry and empty axiom footprints."""
    lean_bin = Path(
        os.environ.get(
            "LEAN_BIN",
            "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean",
        )
    )
    lean_file = PKG_DIR / "wave11_pillar1_orientifold_theorems.lean"
    proc = subprocess.run(
        [str(lean_bin), str(lean_file)],
        capture_output=True,
        text=True,
        env={"PATH": "/usr/bin:/bin:/opt/homebrew/bin", "ELAN_OFFLINE": "1"},
        check=False,
    )
    assert proc.returncode == 0, f"Lean failed:\n{proc.stdout}\n{proc.stderr}"
    assert proc.stderr.strip() == ""
    assert "sorryAx" not in proc.stdout
    for line in proc.stdout.splitlines():
        if "depends on axioms:" in line:
            raise AssertionError(f"Unexpected non-empty axiom dependency in Lean output: {line}")


def test_outputs_strict_json_fonts_hygiene_and_relative_links() -> None:
    """Audit RFC-8259 strict JSONs, Arial-only PDFs, zero banned tokens, and strictly relative report links."""
    for jname in ("module1a_results.json", "module1b_results.json", "module1c_results.json"):
        jpath = PKG_DIR / jname
        assert jpath.exists(), f"Missing {jname}"
        raw = jpath.read_text(encoding="utf-8")
        p1c.assert_no_forbidden_tokens(raw, label=jname)
        json.loads(raw, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"Non-finite JSON token {c}")))

    stems = (
        "fig1_orientifold_tadpole_higgs_landscape",
        "fig2_flux_moduli_potential_and_closure",
        "fig3_yukawa_hierarchy_and_parameter_ledger",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            fpath = p1c.FIG_DIR / f"{stem}.{ext}"
            assert fpath.exists() and fpath.stat().st_size > 1000, f"Missing/empty figure {fpath}"
        svg_txt = (p1c.FIG_DIR / f"{stem}.svg").read_text(encoding="utf-8")
        p1c.assert_no_forbidden_tokens(svg_txt, label=f"{stem}.svg")

        pdf_path = p1c.FIG_DIR / f"{stem}.pdf"
        pdffonts_bin = shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts"
        pdftotext_bin = shutil.which("pdftotext") or "/opt/homebrew/bin/pdftotext"
        pf = subprocess.run([pdffonts_bin, str(pdf_path)], capture_output=True, text=True, check=True)
        font_lines = pf.stdout.splitlines()[2:]
        assert len(font_lines) > 0
        for fl in font_lines:
            font_name = fl.split()[0]
            assert any(allowed in font_name for allowed in ("ArialMT", "Arial-BoldMT")), (
                f"Disallowed PDF font {font_name} in {pdf_path.name}"
            )
        pt = subprocess.run([pdftotext_bin, str(pdf_path), "-"], capture_output=True, text=True, check=True)
        assert "???" not in pt.stdout, f"Unrendered '???' glyphs detected in {pdf_path.name}"

    for p in PKG_DIR.rglob("*"):
        if p.is_file() and p.suffix in {".py", ".json", ".lean", ".svg", ".md", ".tsv"}:
            p1c.assert_no_forbidden_tokens(p.read_text(encoding="utf-8"), label=str(p.relative_to(PKG_DIR)))

    report_path = PKG_DIR / "report.md"
    assert report_path.exists(), "Missing report.md"
    rep_txt = report_path.read_text(encoding="utf-8")
    for forbidden_substr in ("file://", "http://", "https://", "worktrees/", "/Users/"):
        assert forbidden_substr not in rep_txt, f"Forbidden link/path substring {forbidden_substr!r} in report.md"
    links = re.findall(r"\[[^\]]+\]\(([^)]+)\)", rep_txt)
    assert len(links) > 0, "Expected relative links in report.md"
    for target in links:
        rel_path = target.split("#")[0]
        assert not rel_path.startswith("/"), f"Non-relative link in report.md: {target}"
        assert (PKG_DIR / rel_path).exists(), f"Broken relative link in report.md: {target}"
