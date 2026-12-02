#!/usr/bin/env python3
"""End-to-end verification tests for Wave 10 Pillar 2 unified master action suite."""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import module2a_qdeformed_corner_stiffness as m2a
import module2b_susy_calibrated_3gen_branes as m2b
import module2c_fourway_closure_and_lambda as m2c
import pillar2_common as p2c

LEAN_BIN = Path(
    os.environ.get("LEAN_BIN")
    or "/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
PDF_FONTS_BIN = Path(os.environ.get("PDF_FONTS_BIN") or "/opt/homebrew/bin/pdffonts")


def _strict_json_load(path: Path) -> Any:
    def _reject_nonfinite(val: str) -> Any:
        raise ValueError(f"Non-RFC-8259 constant {val} in {path.name}")

    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_nonfinite)


def test_module2a_uq_podles_gq_and_r_invariance() -> None:
    res = m2a.run_module2a(write_outputs=False)
    assert res["max_uq_podles_algebra_err"] < 1e-12
    assert res["min_wenzl_kirillov_Gq_eig_vhalf"] > 0.61
    assert res["min_wenzl_kirillov_Gq_eig_vone"] > 0.24

    for row in res["wenzl_kirillov_checks"]:
        assert row["v_half_p0_gq_sa_err"] < 1e-13
        assert row["v_half_p0_idem_err"] < 1e-13
        assert row["v_half_naive_re_p0_min_eig_tamper"] < 0.0
        assert row["v_one_casimir_decomp_err"] < 1e-13
        assert row["v_one_gq_star_unitarity_err"] < 1e-13

    for row in res["myers_k_sweep"]:
        assert row["r_min"] > 0.0
        assert row["V_min"] < 0.0
        assert row["V_prime_exact"] < 1e-13
        assert row["V_prime_at_rmin_fd"] < 1e-8
        assert row["V_pp_fd_rel_err"] < 1e-5
        assert row["gamma_eta1"] > 0.0
        assert row["gamma_eta1_err"] < 1e-13

    ctrl = res["alpha_cs_zero_negative_control"]
    assert ctrl["r_min"] == 0.0
    assert ctrl["gamma_eta1"] == 0.0

    sym = res["sympy_checks"]
    assert sym["all_symbolic_residuals_zero"] is True
    assert sym["dOmega_c_sq_dR_residual"] == "0"
    assert sym["single_sphere_soft_scaling_R_exponent"] == "-2"
    assert sym["dOmega_single_dR_nonzero"] is True

    lad = res["quantum_ladder_r_invariance"]
    assert lad["max_analytic_R_drift"] < 1e-14
    assert lad["max_quantum_gap_R_drift"] < 1e-3

    clk = res["smooth_gamma_type_ii1_clock"]
    assert clk["tr_II1_identity_err"] < 1e-12
    assert clk["tr_II1_kms_err"] < 1e-12
    assert clk["tr_II1_cooled_err"] < 1e-12
    assert clk["S_II1_kms"] < 0.0
    assert clk["abs_err_Delta_S_gen_vs_II1"] < 1e-12
    assert clk["hot_pulse_Delta_S_bulk_control_lt_0"] < 0.0
    assert clk["hot_pulse_Delta_S_gen_pos"] > 0.0


def test_module2b_susy_calibration_higgs_obstruction_and_rg() -> None:
    res = m2b.run_module2b(write_outputs=False)
    mw = res["d10_majorana_weyl"]
    assert mw["s_real_supercharges"] == 16
    assert mw["clifford_max_err"] < 1e-14
    assert mw["weyl_sym_max_err"] < 1e-14
    assert abs(mw["moving_probe_STr_M4"]) < 1e-11
    assert abs(mw["moving_probe_STr_M6"]) < 1e-10
    assert len(mw["four_candidate_N1_supercharges"]) == 4

    sb = res["susy_calibration_and_branes"]
    assert sb["bridge_d_exact_arctan_resid"] < 1e-14
    assert sb["bridge_d_6d_overlap_sectors"]["AB_QL_LL"]["exact_6D_index"] == 3
    assert sb["bridge_d_6d_overlap_sectors"]["AC_uR_dR_eR_nuR"]["exact_6D_index"] == -3
    assert sb["bridge_d_6d_overlap_sectors"]["BC_Higgs_no_chiral"]["exact_6D_index"] == 0

    anom = sb["bridge_d_sm_anomalies"]
    assert anom["n_generations"] == 3
    assert anom["total_weyl_fermions_incl_nuR"] == 48
    assert abs(anom["tr_Y_gravitational_anomaly"]) < 1e-14
    assert abs(anom["tr_SU3_sq_Y_anomaly"]) < 1e-14
    assert abs(anom["tr_SU2_sq_Y_anomaly"]) < 1e-14
    assert abs(anom["tr_Y_cubed_anomaly"]) < 1e-14
    assert anom["n_su2_doublets_witten_even"] == 12

    for sec in (sb["bridge_d_AB_spectrum"], sb["bridge_d_AC_spectrum"]):
        assert abs(sec["min_bos_m2"]) < 1e-14
        assert abs(sec["min_ferm_m2"]) < 1e-14
        assert abs(sec["STr_M2"]) < 1e-13
        assert sec["bos_ferm_level_match_err"] < 1e-14

    bc_obs = sb["bridge_d_BC_higgs_obstruction"]
    assert bc_obs["proves_unconditional_N1_breaking_for_all_positive_areas"] is True
    assert bc_obs["min_bos_scalar_m2_tachyonic"] < 0.0
    assert bc_obs["D_term_potential_density_0p5_B1_sq"] > 0.0
    assert bc_obs["min_abs_linear_supercharge_resid"] > 1.0
    assert bc_obs["min_abs_arctan_supercharge_resid"] > 0.5

    mod_lin = sb["modified_n1_linear_triple"]
    assert mod_lin["shared_linear_supercharge"] == [[1, -1, -1]]
    assert mod_lin["overlap_6d_indices"]["AB_mod_lin"]["exact_6D_index"] == 3
    assert mod_lin["overlap_6d_indices"]["AC_mod_lin"]["exact_6D_index"] == -3
    assert mod_lin["overlap_6d_indices"]["BC_mod_lin"]["exact_6D_index"] == 0

    mod_wrap = sb["modified_wrapped_exact_arctan_model"]
    assert mod_wrap["max_arctan_resid"] < 1e-14
    assert mod_wrap["overlap_6d_indices"]["AB_wrapped"]["exact_6D_index"] == 3
    assert mod_wrap["overlap_6d_indices"]["AC_wrapped"]["exact_6D_index"] == -3
    assert mod_wrap["overlap_6d_indices"]["BC_wrapped"]["exact_6D_index"] == 0
    assert mod_wrap["n_bc_vectorlike_higgs_doublet_pairs"] == 25
    assert mod_wrap["t6_rr_tadpoles_unoriented"]["Q_0_D9_or_O6_bulk"] != 0
    for sec in mod_wrap["relative_angle_spectra"].values():
        assert abs(sec["min_bos_m2"]) < 1e-14
        assert abs(sec["STr_M2"]) < 1e-13
        assert sec["bos_ferm_level_match_err"] < 1e-14

    rg = res["rg_unification_and_bridge_b"]
    sm_rg = rg["non_susy_sm_1loop"]
    mssm_rg = rg["susy_calibrated_1loop"]["MSSM_2TeV"]
    assert sm_rg["sin2_err_vs_3_8"] < 1e-14
    assert mssm_rg["sin2_err_vs_3_8"] < 1e-14
    assert 1e12 < sm_rg["M_PS_GeV"] < 1e14
    assert 5e15 < mssm_rg["M_PS_GeV"] < 2e16
    assert mssm_rg["triangle_rel_mismatch_pct"] < sm_rg["triangle_rel_mismatch_pct"]
    assert mssm_rg["bridge_b_species_low_over_M_PS"] > 50.0


def test_module2c_fourway_closure_de_rank_and_gsl() -> None:
    res = m2c.run_module2c(write_outputs=False)
    assert res["sympy_fourway_closure"]["all_symbolic_residuals_zero"] is True
    assert res["max_numerical_closure_residual"] < 1e-12

    bmarks = {b["label"]: b for b in res["fourway_closure_benchmarks"]}
    w_2t = bmarks["Wrapped_Exact_Arctan_SUSY_v6_3.0_MSSM2TeV"]
    assert w_2t["passes_perturbative_gs_lt_1"] is True
    assert w_2t["passes_BridgeB_A2_R8_cutoff"] is True
    assert w_2t["nariai_27pi_kBY_over_4kdS"] < 1e-100

    w_6 = bmarks["Wrapped_Exact_Arctan_LargeArea_v6_6.0_MSSM2TeV"]
    _, _, _, exp_kap6 = m2c.solve_wrapped_stack_a_for_v6(6.0)
    assert math.isclose(w_6["kappa_DBI"], exp_kap6, rel_tol=1e-12)
    assert bmarks["Linearized_SUSY_v6_0.8_NonSUSY_SM_alpha"]["passes_perturbative_gs_lt_1"] is True
    assert bmarks["BridgeB_A2_R8_Ceiling_Saturated_7.68e17GeV"]["passes_perturbative_gs_lt_1"] is False

    ba_ex = bmarks["BridgeA_vs128_PureGravity_Cross_2.379e18GeV_EXCESS"]
    assert ba_ex["passes_BridgeB_A4_SOCP32_cutoff"] is False
    assert ba_ex["passes_perturbative_gs_lt_1"] is False

    de = res["dark_energy_hilbert_rank_identity"]
    assert de["gsl_forbids_phantom_check"]["pure_vacuum_delta_Sbulk_eq_0_assumed"] is True
    assert math.isclose(de["k_dS_obs"], 1.19074e123, rel_tol=1e-4)
    assert math.isclose(de["N_dS_rank_sqrt_k_dS"], math.sqrt(de["k_dS_obs"]), rel_tol=1e-12)
    assert de["rank_identity_rel_err"] < 1e-14
    assert de["naive_qft_vs_observed_gap"]["A2_R8_uv_only"]["decades_excess_loop_vs_obs"] > 114.0
    assert de["gsl_forbids_phantom_check"]["phantom_violates_GSL"] is True
    assert de["gsl_forbids_phantom_check"]["Delta_S_dS_nats"] < 0.0

    ledger = res["parameter_reduction_and_obstruction_ledger"]
    assert ledger["summary_counts"]["eliminated_postulates"] == 1
    assert len(ledger["irreducible_uv_parameters"]) >= 5
    assert len(ledger["open_dynamical_obstructions"]) >= 4


def test_lean4_theorems_offline_clean() -> None:
    lean_file = PKG_DIR / "wave10_pillar2_master_action_theorems.lean"
    env = os.environ.copy()
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, f"Lean failed:\n{proc.stdout}\n{proc.stderr}"
    assert "sorry" not in proc.stdout.lower()
    assert "sorry" not in proc.stderr.lower()
    assert "warning:" not in proc.stdout.lower()
    assert "warning:" not in proc.stderr.lower()
    assert "sorryAx" not in proc.stdout
    for thm in (
        "susy_calibration_3gen_existence",
        "susy_calibration_3gen_int_witness",
        "higgs_stack_bc_susy_breaking_obstruction",
        "matrix_ym_corner_stiffness_radius_invariance",
        "four_way_closure_and_ds_rank_identity",
        "ds_gsl_forbids_phantom_dark_energy",
    ):
        assert f"Wave10Pillar2MasterAction.{thm}" in proc.stdout


def test_artifacts_fonts_json_hygiene_and_links() -> None:
    for jname in ("module2a_results.json", "module2b_results.json", "module2c_results.json"):
        jpath = PKG_DIR / jname
        assert jpath.exists(), f"Missing {jname}"
        _ = _strict_json_load(jpath)

    fig_dir = PKG_DIR / "figures"
    stems = (
        "fig1_qdeformed_myers_and_corner_invariance",
        "fig2_susy_branes_higgs_and_sm_rg",
        "fig3_fourway_closure_and_lambda_rank",
    )
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            fpath = fig_dir / f"{stem}.{ext}"
            assert fpath.exists() and fpath.stat().st_size > 1000
        pdffonts_out = subprocess.check_output([str(PDF_FONTS_BIN), str(fig_dir / f"{stem}.pdf")], text=True)
        lines = [ln.strip() for ln in pdffonts_out.splitlines() if ln.strip()]
        assert len(lines) >= 3
        for ln in lines[2:]:
            clean = ln.split()[0].split("+", 1)[-1]
            assert clean in {"ArialMT", "Arial-BoldMT"}, f"Unexpected font {clean} in {stem}.pdf"

    for p in PKG_DIR.rglob("*"):
        if not p.is_file() or "__pycache__" in p.parts:
            continue
        if p.suffix.lower() in {".py", ".json", ".lean", ".md", ".tsv", ".svg"}:
            txt = p.read_text(encoding="utf-8", errors="ignore")
            p2c.assert_no_forbidden_tokens(txt, str(p.relative_to(PKG_DIR)))

    report_path = PKG_DIR / "report.md"
    assert report_path.exists()
    rep_txt = report_path.read_text(encoding="utf-8")
    assert "file://" not in rep_txt
    assert "worktrees/" not in rep_txt
    for target in re.findall(r"\[[^\]]+\]\(([^)]+)\)", rep_txt):
        if target.startswith("http"):
            continue
        assert not target.startswith("/"), f"Absolute link not allowed in report.md: {target}"
        resolved = (PKG_DIR / target).resolve()
        assert resolved.exists(), f"Broken relative link in report.md: {target}"
