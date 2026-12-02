"""End-to-end live verification pytest suite for Wave 12 Pillar 2."""

from __future__ import annotations

import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import mpmath as mp
import pytest

PKG_DIR = Path(__file__).resolve().parent
if str(PKG_DIR) not in sys.path:
    sys.path.insert(0, str(PKG_DIR))

import pillar2_common as pc
import module2a_vs_1loop_widths_herglotz as m2a
import module2b_genus1_modular_graph_integral as m2b
import module2c_2loop_goroff_sagnotti_and_1loop_sdp as m2c
import module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence as m2d


def test_strict_json_and_zero_forbidden_tokens() -> None:
    """Verify all JSONs reject NaN/Infinity and zero files emit the banned 3-letter CLI token."""
    for jname in ("module2a_results.json", "module2b_results.json", "module2c_results.json", "module2d_results.json"):
        jpath = PKG_DIR / jname
        assert jpath.exists(), f"Missing output JSON: {jpath}"
        raw = jpath.read_text(encoding="utf-8")
        pc.assert_no_forbidden_tokens(raw, jname)

        def _reject(val: str) -> None:
            raise ValueError(f"Non-standard JSON constant {val} in {jname}")

        parsed = json.loads(raw, parse_constant=_reject)
        json.dumps(parsed, allow_nan=False)

    for fpath in PKG_DIR.rglob("*"):
        if fpath.is_file() and "__pycache__" not in fpath.parts and fpath.suffix in {".py", ".json", ".tsv", ".lean", ".md", ".svg"}:
            pc.assert_no_forbidden_tokens(fpath.read_text(encoding="utf-8"), str(fpath.name))


def test_module2a_live_vs_partial_waves_and_herglotz_controls() -> None:
    """Live check of 70-digit VS partial-wave widths, optical sum, and causal vs wrong-sign UHP winding."""
    pw = m2a.compute_exact_vs_partial_waves(n_max=3, dps=70)
    assert pw["max_odd_or_above_regge_leak_d4s"] < 1e-60
    assert pw["max_poly_recon_err_d4s"] < 1e-60
    assert pw["max_poly_recon_err_d4d44"] < 1e-60
    assert pw["min_positive_partial_wave_c"] > 0.0

    lvl1 = pw["levels"][0]
    assert abs(lvl1["d4s"][0]["c_nJ"] - 1.0) < 1e-14
    assert abs(lvl1["d4s"][0]["c_Gamma_min"] - 0.25) < 1e-14
    assert abs(lvl1["per_channel_max_c_Gamma_min_over_GNMgap2"] - 0.25) < 1e-14
    assert abs(lvl1["opt_hh_sum_over_GNMgap2"] - (11.0 / 36.0)) < 1e-14

    ws = m2a.compute_string_width_and_herglotz_scan(pw)
    br = m2a.run_broadening_shifts_and_controls(ws)
    pos_ctrl = br["herglotz_positive_control"]
    neg_ctrl = br["herglotz_wrong_sign_negative_control"]
    assert pos_ctrl["is_uhp_analytic"] is True
    assert abs(pos_ctrl["uhp_winding_real"]) < 1e-25
    assert pos_ctrl["min_uhp_im_pi_h"] > 0.0
    assert pos_ctrl["im_prop_at_1"] > 0.0
    assert pos_ctrl["im_inv_prop_at_1"] < 0.0

    assert neg_ctrl["is_uhp_analytic"] is False
    assert abs(neg_ctrl["uhp_winding_real"] - 1.0) < 1e-12
    assert neg_ctrl["min_uhp_im_pi_h"] < 0.0
    assert neg_ctrl["im_prop_at_1"] < 0.0
    assert neg_ctrl["im_inv_prop_at_1"] > 0.0

    d2a = pc.load_json_strict(PKG_DIR / "module2a_results.json")
    assert d2a["exact_vs_partial_waves"]["n_max"] == 10
    shifts = d2a["broadening_shifts_and_controls"]["eft_shifts"]
    assert len(shifts) == 15
    assert all(r["positivity_preserved"] and r["inside_attack1_std_g0"] and r["inside_attack1_noj0_g0"] for r in shifts)


def test_module2b_live_modular_controls_and_compactified_shifts() -> None:
    """Live check of int_F d mu = pi/3, SL(2,Z) invariance, C_{1,1,1} identity, L-cancellation, and broken-arc divergence."""
    mp.mp.dps = 45
    tau = mp.mpc(mp.mpf("0.21"), mp.mpf("1.35"))
    tau_s = -1 / tau
    e2_a, e2_b = m2b.eisenstein_mp(2, tau, 28), m2b.eisenstein_mp(2, tau_s, 28)
    e3_a, e3_b = m2b.eisenstein_mp(3, tau, 28), m2b.eisenstein_mp(3, tau_s, 28)
    c111_a, c111_b = m2b.direct_torus_c111_mp(tau, 16), m2b.direct_torus_c111_mp(tau_s, 16)
    assert abs(e2_a - e2_b) < mp.mpf("1e-30")
    assert abs(e3_a - e3_b) < mp.mpf("1e-30")
    assert abs(c111_a - c111_b) < mp.mpf("1e-30")
    assert abs(c111_a - (e3_a + mp.zeta(3))) < mp.mpf("1e-8")

    ctrl = m2b.run_positive_and_negative_controls()
    assert ctrl["vol_F_err"] < 1e-13
    assert ctrl["max_C111_vs_E3_plus_zeta3_err"] < 1e-12
    assert ctrl["max_rankin_selberg_L_err"] < 1e-12
    for row in ctrl["negative_control_broken_arc_uv_divergence"]:
        assert abs(row["broken_domain_vol"] - row["exact_analytic_1_over_eps_minus_1_over_L"]) < 1e-9
    for row in ctrl["negative_control_wrong_domain_L_failure"]:
        assert abs(row["broken_E2_renorm_mismatch"]) > 0.5

    d2b = pc.load_json_strict(PKG_DIR / "module2b_results.json")
    bm_4d = next(r for r in d2b["genus1_eft_shifts"]["coupling_scan"] if abs(r["g_s"] - pc.G_S_BENCHMARK) < 1e-9)
    assert bm_4d["10D"]["delta_g2"] == 0.0
    assert bm_4d["4D_v6_3"]["delta_g2"] > 1.0
    assert bm_4d["4D_v6_3"]["inside_attack1_std"]
    assert bm_4d["4D_v6_3"]["inside_attack1_pg_gap4"]
    assert bm_4d["4D_v6_3"]["inside_attack1_no_j0"]
    cross = d2b["genus1_eft_shifts"]["g_s_boundary_crossings_4d_perturbative"]
    assert 0.7 < cross["g_s_cross_no_j0"] < cross["g_s_cross_pg_gap4"] < cross["g_s_cross_std"]


def test_module2c_live_helicity_rg_and_clarabel_1loop_sdp() -> None:
    """Live check of (+2, -60, 0) helicity counts, 209/2880, 2-loop RG CEMZ window, and Clarabel SDP + Farkas negative controls."""
    gs_data = m2c.compute_1loop_helicity_and_2loop_goroff_sagnotti()
    by_th = {r["theory"]: r for r in gs_data["spectra_table"]}
    assert by_th["Pure_GR"]["N_eff"] == 2
    assert by_th["GR_plus_SM"]["N_eff"] == -60
    assert by_th["N1_SUGRA"]["N_eff"] == 0
    assert by_th["N2_SUGRA"]["N_eff"] == 0
    assert by_th["N4_SUGRA"]["N_eff"] == 0
    assert by_th["N8_SUGRA"]["N_eff"] == 0
    assert gs_data["pure_gr_goroff_sagnotti_rational"] == "209/2880"
    assert gs_data["dunbar_norridge_bkz_2103_12728_coeff"] == "261/30"

    rg = m2c.audit_2loop_rg_cemz_causality()
    bb_hi = next(r for r in rg["benchmarks"] if r["label"] == "BridgeB_SM_hi")
    assert bb_hi["passes_cemz_shock_0p50_at_H0"] is True
    assert bb_hi["passes_cemz_shock_0p50_at_MZ"] is True
    assert bb_hi["passes_cemz_std_at_H0"] is True
    assert abs(bb_hi["delta_a3_at_H0"]) < 0.01
    crit = rg["critical_violation_thresholds"]["SM_N118_shock_H0"]
    assert 0.2 < crit["G_N_M_new2"] < 0.5

    sys_d = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    tree_g0 = m2c._solve_sdp_case(sys_d, sys_d["v_pole"], 0, maximize=True, corner="std")
    assert tree_g0["feasible"] and tree_g0["rel_dual_gap"] < 1e-5

    ir_bb = m2c._compute_1loop_ir_cut_vector(sys_d, 0.0217, 0.10, include_sm=True)
    assert ir_bb["ir_g2_shift"] == 0.0
    v_rhs = sys_d["v_pole"] - ir_bb["v_ir"]
    floors = (ir_bb["ir_g0_shift"], ir_bb["ir_g2_shift"])
    loop_g0_max = m2c._solve_sdp_case(sys_d, v_rhs, 0, maximize=True, lambda_pl_cap=0.0217, corner="std", eft_running_floors=floors)
    loop_g0_min = m2c._solve_sdp_case(sys_d, v_rhs, 0, maximize=False, lambda_pl_cap=0.0217, corner="std", eft_running_floors=floors)
    assert loop_g0_max["feasible"] and loop_g0_min["feasible"]
    assert loop_g0_min["obj_phys"] > 0.01
    assert loop_g0_max["obj_phys"] < tree_g0["obj_phys"]

    neg_im = m2c._solve_sdp_case(sys_d, -sys_d["v_pole"], 0, maximize=True, lambda_pl_cap=None, corner="std")
    assert not neg_im["feasible"] and neg_im["status"] == "PrimalInfeasible"
    assert neg_im["farkas"]["certified_infeasible"] is True
    assert neg_im["farkas"]["b_dot_z"] < -1e-6 and neg_im["farkas"]["dual_eq_res"] < 1e-6
    assert neg_im["farkas"]["min_nn_z"] >= -1e-7 and neg_im["farkas"]["min_soc_margin"] >= -1e-7

    ir_neg = m2c._compute_1loop_ir_cut_vector(sys_d, 0.25, 0.05, include_sm=True)
    neg_ov = m2c._solve_sdp_case(sys_d, sys_d["v_pole"] + 60.0 * ir_neg["v_ir"], 0, maximize=True, lambda_pl_cap=0.25, corner="std")
    assert not neg_ov["feasible"] and neg_ov["status"] == "PrimalInfeasible"
    assert neg_ov["farkas"]["certified_infeasible"] is True
    assert neg_ov["farkas"]["b_dot_z"] < -1e-6 and neg_ov["farkas"]["dual_eq_res"] < 1e-6
    assert neg_ov["farkas"]["min_nn_z"] >= -1e-7 and neg_ov["farkas"]["min_soc_margin"] >= -1e-7


def test_lean4_offline_compile_and_clean_axioms() -> None:
    """Compile pure-Init Lean 4.36.0 file offline and check zero warnings, zero sorryAx, clean axioms."""
    lean_file = PKG_DIR / "wave12_pillar2_loop_modular_theorems.lean"
    assert lean_file.exists()
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(pc.LEAN_BIN), str(lean_file)], capture_output=True, text=True, check=False, env=env)
    assert proc.returncode == 0, f"Lean failed:\n{proc.stdout}\n{proc.stderr}"
    combined = proc.stdout + "\n" + proc.stderr
    assert "warning:" not in combined.lower(), f"Lean emitted warnings:\n{combined}"
    assert "sorry" not in combined.lower(), f"Lean referenced sorry:\n{combined}"
    assert "ofreducebool" not in combined.lower(), f"Lean used native_decide/ofReduceBool:\n{combined}"
    for req_thm in (
        "susy_all_plus_helicity_cancellation",
        "sm_plus_gr_non_cancellation_minus_60",
        "modular_cutoff_L_cancellation_identity",
        "goroff_sagnotti_rg_cemz_window_bound",
        "herglotz_positive_width_causal_sign",
        "mssm_vs_sm_loop_positivity_window",
    ):
        assert req_thm in proc.stdout, f"Missing #print axioms output for {req_thm}"


def test_figures_exist_and_strictly_arial_pdffonts() -> None:
    """Verify all 4 figure triplets exist and PDFs use strictly Arial fonts via pdffonts."""
    stems = (
        "fig1_vs_widths_herglotz",
        "fig2_genus1_modular_graph_islands",
        "fig3_goroff_sagnotti_1loop_sdp",
        "fig4_sm_vs_mssm_1loop_sdp_and_genus1_convergence",
    )
    for stem in stems:
        for ext in ("png", "svg", "pdf"):
            fpath = PKG_DIR / "figures" / f"{stem}.{ext}"
            assert fpath.exists() and fpath.stat().st_size > 1000, f"Missing or empty figure: {fpath}"
        fonts = pc.verify_pdf_arial_only(PKG_DIR / "figures" / f"{stem}.pdf")
        assert len(fonts) >= 1 and all("arial" in f.lower() for f in fonts)


def test_module2d_live_mssm_sdp_r10_genus1_l36_and_fw_flat() -> None:
    """Live Stage 2 checks: MSSM split RG, R=8 vs R=10 Clarabel SDP, SOC3 rescaling, L=36 genus-1, and FW-flat."""
    import numpy as np

    d2d = pc.load_json_strict(PKG_DIR / "module2d_results.json")
    assert d2d["elapsed_sec"] <= 120.0

    # 1. Live split RG check: MSSM N_eff=0 above M_SUSY=2TeV suppresses delta a3(M_Z) by > 10x
    m_bb = 1.80e18
    lam_bb = (m_bb / pc.M_PL_GEV) ** 2
    rg_sm_uv = m2d._compute_split_rg_shifts("SM_plus_GR", m_bb, 0.1 * m_bb, lam_bb)
    rg_mssm_uv = m2d._compute_split_rg_shifts("MSSM_plus_GR", m_bb, 0.1 * m_bb, lam_bb)
    rg_sm_mz = m2d._compute_split_rg_shifts("SM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb)
    rg_mssm_mz = m2d._compute_split_rg_shifts("MSSM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb)
    assert rg_mssm_uv["n_eff_uv"] == 0 and rg_mssm_uv["delta_a3_2loop"] == 0.0
    assert rg_sm_mz["dg2"] == 0.0 and rg_mssm_mz["dg2"] == 0.0
    assert rg_mssm_mz["dg0"] > rg_sm_mz["dg0"] > 0.0
    assert abs(rg_sm_mz["delta_a3_2loop"]) / abs(rg_mssm_mz["delta_a3_2loop"]) > 10.0

    # 2. Live Clarabel R=8 vs R=10 refinement and SOC3 error checks at Bridge B (SM, mu = M_Z)
    sys8 = m2c._build_ir_smeared_system(R=8, p_max=0.995, p_ir=0.01)
    sys10 = m2c._build_ir_smeared_system(R=10, p_max=0.995, p_ir=0.01)
    b8 = m2d._solve_bundle(sys8, "SM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb, "std", 1e-12, True)
    b10 = m2d._solve_bundle(sys10, "SM_plus_GR", m_bb, pc.M_Z_GEV, lam_bb, "std", 3e-5, True)
    assert b8["in_solve_soc3_err"] < 1e-6 and b10["in_solve_soc3_err"] < 1e-6
    assert b10["cross_solve_a3_minus_sqrt_a3sq"] <= 0.0
    for key in ("g0_max", "g2_max", "a3_max_soc"):
        assert abs(b10[key] - b8[key]) / b8[key] < 0.01

    # Verify full Stage 2 JSON consistency
    sdp_d = d2d["sm_vs_mssm_vs_pure_gr_sdp"]
    for row in sdp_d["bridgeB_R8_bakeoff"]:
        assert row["in_solve_soc3_err"] < 1e-6
        assert row["cross_solve_a3_minus_sqrt_a3sq"] < 1e-4
    for row in sdp_d["bridgeB_R10_refinement"]:
        assert row["in_solve_soc3_err"] < 1e-6
        assert row["cross_solve_a3_minus_sqrt_a3sq"] <= 0.0
    sens = sdp_d["r10_svd_tol_sensitivity"]
    assert sens["svd_tol_3e5_rows_kept"] < sens["svd_tol_1e8_rows_kept"] <= sens["svd_rows_total"]
    fw_blk = d2d["fw_flat_vs_fw_b_broadening"]
    assert all(abs(r["v_6"] - pc.V6_BENCHMARK) < 1e-12 for r in fw_blk["rows"])
    assert all(abs(r["v_6"] - m2d.V6_LARGE_AREA) < 1e-12 for r in fw_blk["large_area_v6_6_point"])
    for pt in d2d["loop_shifted_string_compatibility"]["evaluated_points"]:
        assert pt["inside_R8_std_1loop"] and pt["inside_R8_noj0_1loop"] and pt["inside_R10_noj0_1loop"]

    # 3. Live L=24 vs L=36 (T^2)^3 cusp subtraction convergence (< 1e-9) and anisotropy factor
    v6 = pc.V6_BENCHMARK
    i_e2_vals = {}
    for cfg, A_tup in (("aniso", pc.A_BENCHMARK), ("iso", (3.0 ** (1.0 / 3.0),) * 3)):
        vals = {}
        for l_val in (24.0, 36.0):
            t1, t2, w = m2b._fundamental_domain_grid(l_val, n_t1=28, n_y=18)
            z6 = m2b.z_t6_norm_vec_f64(A_tup, t1, t2)
            e2 = m2b.eisenstein_vec_f64(2, t1, t2)
            fe2 = ((math.pi ** 2 / 180.0) * (l_val ** 4) + (pc.ZETA3 / math.pi) * l_val) / v6
            vals[l_val] = float(np.sum(w * z6 * e2)) - fe2
        assert abs(vals[36.0] - vals[24.0]) < 1e-9
        i_e2_vals[cfg] = vals[36.0]
    assert i_e2_vals["aniso"] / i_e2_vals["iso"] > 3.5

    g_v6_6 = next(r for r in d2d["genus1_moduli_and_L36"]["geometries"] if r["config"] == "Wave10_aniso_v6_6")
    assert g_v6_6["benchmark_eft_4d"]["inside_no_j0_g2_R10"] is True
    assert g_v6_6["benchmark_eft_4d"]["inside_attack1_no_j0_g0"] is True

    # 4. Live FW-flat vs FW-B broadening check at Wave 10 g_s = 0.4711
    gam_hh = (11.0 / 36.0) * pc.gn_mgap2_4d(pc.G_S_BENCHMARK, pc.V6_BENCHMARK)
    m_fwb = m2d._fw_moments_kernel(gam_hh, "FW-B")
    m_fwflat = m2d._fw_moments_kernel(gam_hh, "FW-flat")
    m_fwsym = m2d._fw_moments_kernel(gam_hh, "FW-flat-sym")
    dg0_b = 100.0 * (m_fwb["E_mu_m3"] - 1.0)
    dg0_f = 100.0 * (m_fwflat["E_mu_m3"] - 1.0)
    dg0_s = 100.0 * (m_fwsym["E_mu_m3"] - 1.0)
    assert dg0_b < dg0_f < 0.0 < dg0_s
    assert abs(dg0_f) < 0.5 and abs(dg0_b) > 2.0


def test_decisions_tsv_format() -> None:
    """Check decisions.tsv schema and non-empty 6-column rows."""
    tsv = PKG_DIR / "decisions.tsv"
    assert tsv.exists()
    with open(tsv, encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert len(rows) >= 4
    assert rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    for idx, row in enumerate(rows[1:], start=2):
        assert len(row) == 6, f"Line {idx} has {len(row)} columns"
        assert all(cell.strip() for cell in row), f"Empty field in line {idx}"
