#!/usr/bin/env python3
"""Offline verification suite for Wave 13 Track 4: Live Observational Falsification
(Front A: (2+1)D Kerr Teukolsky & GWOSC, Front B: 5-Dataset Model C MCMC, Front C: NASA HEASARC,
Lean 4.36.0 proofs, Arial-only publication figures, strict JSON, report-JSON consistency,
zero banned tokens, and Git isolation)."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
FIG_DIR = HERE / "figures"
GATE0_COMMIT = "c47be51"
LEAN_BIN = Path(shutil.which("lean") or (Path.home() / ".elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"))
PDF_FONTS_BIN = Path(shutil.which("pdffonts") or "/opt/homebrew/bin/pdffonts")
BANNED_TOKEN = chr(111) + chr(114) + chr(120)

if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import common_track4 as ct  # noqa: E402
import dataset_loaders as dl  # noqa: E402
import front_a_kerr_teukolsky_gwosc as fa_mod  # noqa: E402
import front_b_cosmology_mcmc_model_c as fb_mod  # noqa: E402
import front_c_heasarc_multimessenger_bounds as fc_mod  # noqa: E402

ct.enforce_thread_env()


def test_front_a_2plus1d_pde_controls_and_live_gwosc_results() -> None:
    """Verify (2+1)D Kerr Teukolsky controls (s=0 and s=-2), live GWOSC detection, injections, and time-slide bounds."""
    raw = (HERE / "front_a_results.json").read_text(encoding="utf-8")
    data = json.loads(raw)
    json.dumps(data, allow_nan=False)

    # 1. PDE convergence & Killing energy/flux balance positive controls
    ctrl = data["pde_controls"]
    assert ctrl["radial_converges_monotonically"] is True
    assert ctrl["radial_l2_diff_med_fine"] < 5.0e-4
    assert ctrl["angular_spectral_converged"] is True
    assert ctrl["angular_l2_diff_10_14"] < 1.0e-12
    flux_fine = ctrl["killing_energy_flux_balance_s0"][-1]
    assert flux_fine["rel_residual"] < 2.0e-4
    rb_s0 = ctrl["direct_robin_wall_echoes_s0"]
    assert rb_s0["finite"] is True
    assert abs(rb_s0["echo1_scaling_ratio_R090_over_R050"] - 1.80) < 0.05

    # 2. (2+1)D QNM accuracy, Kerr mode mixing, and ergoregion stability
    wf_sch = data["pde_2plus1d_waveforms"]["Schwarzschild_ref"]
    assert wf_sch["qnm_rel_err"] < 0.005
    assert wf_sch["primary_l3_over_l2_mode_mix"] < 1.0e-10
    for key in ("GW150914", "GW190521", "GW190517_055101"):
        wf = data["pde_2plus1d_waveforms"][key]
        assert wf["qnm_rel_err"] < 0.02
        assert wf["primary_l3_over_l2_mode_mix"] > 0.04
        assert wf["ergoregion_stability"]["boltzmann_stable"] is True
        assert wf["ergoregion_stability"]["neg_control_blowup"] is True

    # 3. Live GWOSC H1+L1 primary ringdown detection, whitening RMS, injection recovery & time slides
    evs = data["live_gwosc_events"]
    assert len(evs) == 3
    for ev in evs:
        pc = ev["primary_ringdown_positive_control"]
        assert pc["snr_coherent_H1L1"] > 5.0
        assert abs(pc["dt_H1_minus_L1_ms"]) <= 10.2
        assert 1.30 <= pc["offsource_z_rms_H1"] <= 1.55
        assert 1.30 <= pc["offsource_z_rms_L1"] <= 1.55
        assert ev["time_slide_negative_controls"]["n_slides"] >= 200
        bright = [r for r in ev["injection_recovery_positive_controls"] if r["label"] == "bright_SNR8_control"][0]
        assert abs(bright["noiseless_recovery_ratio"] - 1.0) < 0.01
        assert bright["exceeds_bg_95pct"] is True

    # 4. Live out-of-sample (2+1)D s=0 Killing energy conservation AND s=-2 gravitational PDE smoke test
    sol0 = fa_mod.KerrTeukolsky2Plus1D(chi=0.50, s=0, m=2, rs_min=-22.0, rs_max=60.0, drs_target=0.25, nth=8)
    r0 = sol0.evolve_primary(t_max=30.0, rs_init=12.0, sigma_init=3.0, obs_rs=30.0, inner_bc="absorb", track_energy=True)
    assert r0["finite"] is True
    assert r0["energy_balance"]["rel_residual"] < 1.0e-3

    sol2 = fa_mod.KerrTeukolsky2Plus1D(chi=0.686, s=-2, m=2, rs_min=-18.0, rs_max=45.0, drs_target=0.35, nth=6)
    r2 = sol2.evolve_primary(t_max=20.0, rs_init=10.0, sigma_init=3.0, obs_rs=25.0, inner_bc="absorb", track_energy=False)
    assert r2["finite"] is True
    assert np.all(np.isfinite(r2["wf_l2"])) and np.max(np.abs(r2["wf_l2"])) > 0.0

    # 5. Live matched_filter_complex_snr exact self-recovery positive control on synthetic damped sinusoid
    fs = 4096.0
    dt = 1.0 / fs
    n_pts = 4096
    t_tmpl = np.arange(512) * dt
    tmpl_short = np.exp(-t_tmpl / 0.015) * np.exp(-1j * 2.0 * np.pi * 220.0 * t_tmpl)
    tmpl = np.zeros(n_pts, dtype=np.complex128)
    tmpl[: len(tmpl_short)] = tmpl_short
    freqs = np.fft.rfftfreq(n_pts, d=dt)
    psd = np.ones_like(freqs)
    sig = np.zeros(n_pts, dtype=float)
    sig[1200 : 1200 + len(tmpl_short)] = np.real(tmpl_short)
    z_ts, sigma_opt = fa_mod.matched_filter_complex_snr(sig, dt, freqs, psd, tmpl, f_low=40.0, f_high=800.0)
    assert sigma_opt > 0.0
    assert abs(float(np.max(np.abs(z_ts))) - sigma_opt) / sigma_opt < 0.02


def test_front_b_cosmology_mcmc_controls_and_model_c_falsification() -> None:
    """Verify all 5 live cosmology dataset controls, 14 MCMC suites, live likelihood evaluation, and Model C falsification."""
    raw = (HERE / "front_b_results.json").read_text(encoding="utf-8")
    data = json.loads(raw)
    json.dumps(data, allow_nan=False)

    ctrl = data["positive_controls"]
    assert ctrl["model_c_wcdm_algebraic_equiv_max_rel_err"] < 1.0e-14
    assert ctrl["growth_rk4_vs_dop853_f_max_rel_err"] < 1.0e-4
    assert abs(ctrl["desy5_sn_only_lcdm"]["Om_best"] - 0.352) < 0.005
    assert abs(ctrl["pantheon_plus_sn_only_lcdm"]["Om_best"] - 0.333) < 0.005

    pl_cal = ctrl["planck_pr3_live_calibration"]
    assert pl_cal["spectra_goodness_of_fit"]["TT"]["n_bins"] == 83
    assert 0.04 <= pl_cal["live_ttteee_dilation_sigma_lA"] <= 0.14
    assert abs(pl_cal["fiducial_lcdm_forward_check"]["rd_drag_Mpc"] - 147.09) < 0.5

    # Verify all 14 MCMC suites exist with bounded Gelman-Rubin diagnostics
    suites = data["mcmc_suites"]
    assert len(suites) == 14
    for s_name, suite in suites.items():
        rhat_cap = 1.25 if "free_sig8" in s_name else 1.16
        assert 1.0 <= suite["max_r_hat"] <= rhat_cap, f"Unexpected R_hat in {s_name}: {suite['max_r_hat']}"

    sv = data["summary_verdict"]
    assert sv["PantheonPlus_branch"]["beta_ge_0p10_falsified_at_95CL"] is True
    assert sv["All5_stress_test"]["beta_ge_0p10_falsified_at_95CL"] is True
    assert sv["DESY5_branch"]["beta_95CL_upper_fdelta"] < 0.135
    assert sv["PantheonPlus_branch"]["beta_95CL_upper_fdelta"] < 0.10
    assert sv["All5_stress_test"]["beta_95CL_upper_fdelta"] < 0.10
    for branch in ("DESY5_branch", "PantheonPlus_branch", "All5_stress_test"):
        b = sv[branch]
        assert b["delta_chi2_w0wa_vs_LCDM"] < 0.0
        assert b["delta_chi2_ModelC_vs_w0waCDM"] > 5.0
        assert b["w0_micro_95CL_upper_fdelta"] < -0.92

    # Verify Wave 11's apparent-phantom benchmarks (-0.85, 0.10/0.15) are falsified (>5 sigma)
    b10_dy = [r for r in data["benchmark_profiles_desy5"] if r["label"] == "Wave11_beta_0p10_w0m085" and r["rsd_mode"] == "f_delta"][0]
    b15_dy = [r for r in data["benchmark_profiles_desy5"] if r["label"] == "Wave11_beta_0p15_w0m085" and r["rsd_mode"] == "f_delta"][0]
    assert b10_dy["delta_chi2_vs_LCDM"] > 30.0
    assert b15_dy["delta_chi2_vs_LCDM"] > 45.0
    assert b10_dy["delta_chi2_vs_w0waCDM"] > 50.0
    assert b15_dy["delta_chi2_vs_w0waCDM"] > 60.0

    # Live out-of-sample check of Model C algebraic identity & live JointCosmologyLikelihood.chi2_components
    om0, h0, w0m, beta = 0.33, 68.2, -0.82, 0.11
    or0 = fb_mod.OMEGA_R_H2 / ((h0 / 100.0) ** 2)
    mp = fb_mod.model_c_effective_params(om0, w0m, beta, or0)
    assert mp is not None
    z_arr = np.array([0.0, 0.5, 1.5, 10.0, 1089.0])
    e2_mc = fb_mod.e2_array(z_arr, "model_c", om0, h0, w0=w0m, beta=beta)
    opz = 1.0 + z_arr
    e2_dir = (
        om0 * (opz ** 3)
        - (beta * mp["ode0"] / mp["den"]) * ((opz ** mp["g_exp"]) - (opz ** 3))
        + or0 * (opz ** 4)
        + mp["ode0"] * (opz ** mp["g_exp"])
    )
    assert float(np.max(np.abs(e2_mc - e2_dir) / e2_dir)) < 1.0e-14

    like = fb_mod.LiveCosmologyData()
    comp = like.chi2_components("lcdm", om0=0.3030, h0=68.28, omb=0.02251, sig8_init=0.8108, include_desy5=True, include_pantheon=False)
    assert comp is not None and abs(comp["chi2_total"] - sv["DESY5_branch"]["chi2_min_LCDM"]) < 0.25


def test_front_c_heasarc_catalogs_and_scale_hierarchy() -> None:
    """Verify live NASA HEASARC catalog counts, Layer 1 vs Layer 2 separation, IXPE blazar detections, and Wave 10 checks."""
    raw = (HERE / "front_c_results.json").read_text(encoding="utf-8")
    data = json.loads(raw)
    json.dumps(data, allow_nan=False)

    gbm = data["fermi_gbm"]
    assert gbm["catalog_summary"]["n_grbs"] == 500
    assert gbm["catalog_summary"]["brightest_grb_name"] == "GRB221009553"
    assert len(gbm["layer1_pure_catalog_liv_bounds"]) == 4
    assert len(gbm["layer2_crossmatched_photon_tagged_anchors"]) >= 4

    ix_ni = data["ixpe_and_nicer"]
    assert ix_ni["ixpe_catalog_summary"]["n_pointings"] == 268
    assert ix_ni["nicer_catalog_summary"]["n_deep_observations"] == 500
    assert len(ix_ni["kerr_spin_wave12_followup_table"]) >= 7
    cyg = [r for r in ix_ni["kerr_spin_wave12_followup_table"] if r["target"] == "Cyg X-1"][0]
    assert 0.80 <= cyg["wave12_R_B_at_w220"] <= 0.90, f"High-spin Leaver continuation failed on Cyg X-1: {cyg}"

    # Verify positive-detection requirement for IXPE birefringence bounds (3C 273 upper limit excluded; BL Lac & Mrk 501 active)
    biref = {r["target"]: r for r in ix_ni["ixpe_blazar_liv_birefringence_bounds"]}
    assert biref["3C 273"]["detected_pd"] is False
    assert biref["3C 273"]["ixpe_2_8keV_E_QG_biref_GeV"] is None
    assert biref["BL Lac"]["detected_pd"] is True and biref["BL Lac"]["ixpe_2_8keV_E_QG_biref_GeV"] > 1.0e30
    assert biref["Mrk 501"]["detected_pd"] is True and biref["Mrk 501"]["ixpe_2_8keV_E_QG_biref_GeV"] > 9.0e29

    # Cross-check live Jacob-Piran distance integral monotonicity K_2(z) > K_1(z) for z > 0
    assert fc_mod.jacob_piran_kn(1.0, 2) > fc_mod.jacob_piran_kn(1.0, 1) > 0.0

    # Verify Wave 10 / Bridge B dim-6 RF^2 4U 0142+61 vacuum birefringence ratio ~ 2.43e-72
    mag_4u = [r for r in ix_ni["magnetar_vacuum_birefringence_audit"] if r["target"] == "4U 0142+61"][0]
    assert abs(math.log10(mag_4u["ratio_RF2_over_QED_BridgeB"]) - math.log10(2.43e-72)) < 0.05
    assert data["scale_compatibility_verdict"]["dim5_linear_LIV_at_Wave10_Ms_falsified_by_GRB221009A"] is True
    assert data["scale_compatibility_verdict"]["dim6_quadratic_LIV_at_Wave10_Ms_compatible"] is True
    assert "dim6_weyl_maxwell_RF2_on_4U0142_over_QED" in data["scale_compatibility_verdict"]


def test_lean4_track4_theorems_offline_zero_warnings_clean_axioms() -> None:
    """Compile Lean 4.36.0 Track 4 theorems offline with 0 warnings, 0 sorry, and clean core axioms."""
    lean_file = HERE / "wave13_track4_observational_theorems.lean"
    env = dict(os.environ, ELAN_OFFLINE="1")
    proc = subprocess.run([str(LEAN_BIN), str(lean_file)], capture_output=True, text=True, env=env, check=False)
    combined = proc.stdout + "\n" + proc.stderr
    assert proc.returncode == 0, f"Lean compile failed:\n{combined[:1500]}"
    assert "warning:" not in combined.lower(), f"Lean warning:\n{combined[:1000]}"
    assert "sorry" not in combined.lower(), f"Lean sorry found:\n{combined[:1000]}"
    assert "ofreducebool" not in combined.lower()
    expected_theorems = (
        "Wave13Track4.matched_filter_psd_cauchy_schwarz",
        "Wave13Track4.coherent_two_detector_snr_bound",
        "Wave13Track4.phase_maximized_quadrature_identity",
        "Wave13Track4.model_c_exact_wcdm_background_identity",
        "Wave13Track4.model_c_ghost_free_beta_ceiling",
        "Wave13Track4.sn_analytic_marginalization_optimal",
        "Wave13Track4.sn_analytic_marginalization_nonneg",
        "Wave13Track4.model_c_growth_friction_and_velocity_gap",
        "Wave13Track4.liv_dim5_vs_dim6_scale_hierarchy",
    )
    for thm in expected_theorems:
        assert f"'{thm}' depends on axioms:" in combined, f"Missing #print axioms for {thm}"


def test_figures_arial_only_pdffonts_and_triplets() -> None:
    """Verify all 3 publication figures exist as PNG/PDF/SVG triplets with strictly Arial PDF fonts."""
    stems = (
        "fig1_kerr_2plus1d_teukolsky_and_gwosc_echoes",
        "fig2_model_c_joint_mcmc_desidr2_fs8_sne_planck",
        "fig3_heasarc_liv_birefringence_and_spin_targets",
    )
    allowed = ("ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT")
    for stem in stems:
        for ext in ("png", "pdf", "svg"):
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 2000, f"Missing or empty figure: {p}"
        proc = subprocess.run([str(PDF_FONTS_BIN), str(FIG_DIR / f"{stem}.pdf")], capture_output=True, text=True, check=True)
        lines = [ln.strip() for ln in proc.stdout.splitlines()[2:] if ln.strip()]
        fonts = [ln.split()[0] for ln in lines]
        assert fonts, f"No fonts embedded in {stem}.pdf"
        assert all(any(f.endswith(sfx) for sfx in allowed) for f in fonts), f"Non-Arial fonts in {stem}.pdf: {fonts}"


def test_hygiene_report_json_consistency_no_banned_tokens_and_repo_isolation() -> None:
    """Verify report.md-to-JSON numeric consistency, decisions.tsv, zero banned tokens, and Gate 0 Git isolation."""
    report_txt = (HERE / "report.md").read_text(encoding="utf-8")
    assert len(report_txt) > 2500
    assert "honest open limits" in report_txt.lower()
    assert "3C 273` (which yielded only" in report_txt

    # Cross-check key headline metrics in report.md against live JSON artifacts on disk
    fa = json.loads((HERE / "front_a_results.json").read_text(encoding="utf-8"))
    fb = json.loads((HERE / "front_b_results.json").read_text(encoding="utf-8"))
    fc = json.loads((HERE / "front_c_results.json").read_text(encoding="utf-8"))

    assert f"{fa['combined_3event_bounds']['universal_constant_RB_90CL_unbounded']:.3f}" in report_txt
    assert f"{fa['combined_3event_bounds']['wave12_boltzmann_multiplier_kappa_B_90CL']:.2f}" in report_txt
    assert f"{fa['combined_3event_bounds']['fisher_combined_p_value']:.3f}" in report_txt
    assert f"{fb['summary_verdict']['DESY5_branch']['beta_95CL_upper_fdelta']:.4f}" in report_txt
    assert f"{fb['summary_verdict']['PantheonPlus_branch']['beta_95CL_upper_fdelta']:.4f}" in report_txt
    assert f"{fb['summary_verdict']['All5_stress_test']['beta_95CL_upper_fdelta']:.4f}" in report_txt
    assert f"{fb['summary_verdict']['DESY5_branch']['delta_chi2_ModelC_vs_w0waCDM']:.2f}" in report_txt
    assert f"{len(fb['mcmc_suites'])} Suites" in report_txt
    assert fc["fermi_gbm"]["catalog_summary"]["brightest_grb_name"] in report_txt

    with open(HERE / "decisions.tsv", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    assert rows[0] == ["ts", "phase", "decision", "why", "evidence", "result"]
    assert len(rows) >= 6

    # Strict zero banned 3-letter tokens across every text/code/SVG/JSON/Lean deliverable
    text_exts = {".py", ".lean", ".md", ".tsv", ".json", ".svg"}
    for p in HERE.rglob("*"):
        if p.is_file() and p.suffix.lower() in text_exts:
            txt = p.read_text(encoding="utf-8")
            assert BANNED_TOKEN not in txt.lower(), f"Banned token in {p.relative_to(HERE)}"

    # Strict JSON RFC-8259 compliance across all JSON files
    for jp in HERE.glob("*.json"):
        obj = json.loads(jp.read_text(encoding="utf-8"))
        json.dumps(obj, allow_nan=False)

    # Strict repository isolation vs Gate 0 commit + zero binary dataset files in Git!
    diff_out = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "diff", "--name-only", f"{GATE0_COMMIT}..HEAD"],
        capture_output=True, text=True, check=True,
    ).stdout.splitlines()
    stat_out = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "status", "--porcelain=v1", "-uall"],
        capture_output=True, text=True, check=True,
    ).stdout.splitlines()
    pending_paths = [ln[3:].strip() for ln in stat_out if ln.strip()]
    all_touched = sorted({p for p in (diff_out + pending_paths) if p})
    binary_exts = (".hdf5", ".h5", ".cov", ".csv", ".dat", ".vot", ".fits")
    for rel in all_touched:
        assert rel.startswith("exploratory/wave13_track4_live_observational_tests/"), f"Out-of-scope file touched: {rel}"
        assert not rel.lower().endswith(binary_exts), f"Raw dataset file must never enter Git: {rel}"
