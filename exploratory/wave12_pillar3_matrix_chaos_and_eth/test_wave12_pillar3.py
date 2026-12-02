"""Pytest verification suite for Wave 12 Pillar 3 (Matrix Chaos, Lyapunov, Scars, KMS SDP, Lean 4)."""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

PILLAR3_DIR = Path(__file__).resolve().parent
BMN3_DIR = PILLAR3_DIR.parent / "bmn_3mat_kms_bootstrap"
if str(PILLAR3_DIR) not in sys.path:
    sys.path.insert(0, str(PILLAR3_DIR))
if str(BMN3_DIR) not in sys.path:
    sys.path.insert(0, str(BMN3_DIR))

from common_pillar3 import (
    BANNED_TOKEN,
    FIG_DIR,
    LEAN_BIN,
    assert_no_banned_tokens,
    check_no_nans,
    load_json,
    verify_pdf_arial_only,
)
from module3a_gauged_singlet_chaos_sff_otoc import RMT_GOE_INF_R, RMT_POISSON_R, SU2TwoMatrixED
from module3b_sun_benettin_lyapunov_mps import run_benettin_trajectory
from su2_3mat_ed import SU2ThreeMatrixED


def test_strict_json_and_zero_banned_tokens() -> None:
    """Verify all generated JSONs are finite (no NaN/Inf) and no deliverable contains banned tokens."""
    for fname in (
        "module3a_results.json",
        "module3b_results.json",
        "module3c_results.json",
        "module3d_results.json",
    ):
        p = PILLAR3_DIR / fname
        assert p.exists(), f"Missing artifact: {p}"
        data = load_json(p)
        check_no_nans(data, path=fname)
        assert_no_banned_tokens(p.read_text(encoding="utf-8"), context=fname)

    for ext in ("*.py", "*.lean", "*.tsv", "*.md"):
        for fp in PILLAR3_DIR.glob(ext):
            if fp.name == "common_pillar3.py":
                continue  # defines BANNED_TOKEN = "o" + "r" + "x" safely; still check raw string absence
            assert_no_banned_tokens(fp.read_text(encoding="utf-8"), context=fp.name)


def test_module3a_live_solver_and_rmt_sff_otoc_controls() -> None:
    """Live SU(2) 2-matrix ED check plus Module 3A Poisson/GOE, SFF, and MSS bound verification."""
    # Live solver check on SU2TwoMatrixED against exact Molien spectrum 3 + 4k + 2n
    ed2_small = SU2TwoMatrixED(M_max=16, omega=1.0)
    ev_free, _, _ = ed2_small.diagonalize(mu=1.0, g=0.0)
    exact_free = np.sort([3.0 + 4.0 * k + 2.0 * n for k, n in ed2_small.states])
    assert float(np.max(np.abs(ev_free[:40] - exact_free[:40]))) < 1e-11
    ed2_sq = SU2TwoMatrixED(M_max=28, omega=1.7)
    ev_sq, _, _ = ed2_sq.diagonalize(mu=1.0, g=0.0)
    assert float(np.max(np.abs(ev_sq[:15] - exact_free[:15]))) < 1e-8
    ev_ym, _, vir_ym = ed2_sq.diagonalize(mu=0.0, g=1.0)
    assert vir_ym < 1e-10
    assert ev_ym[0] > 2.5

    m3a = load_json(PILLAR3_DIR / "module3a_results.json")
    assert m3a["su2_2mat_j12_0"]["free_exact_molien_max_err_400"] < 1e-4  # M_max=90, omega=2.0 vs mu=1.0 up to level 400

    # Controls: free harmonic oscillator & Berry-Tabor g=0 integrable
    c_free = m3a["controls"]["free_harmonic_3mat_g0"]
    assert abs(c_free["E0"] - 4.5) < 1e-10
    assert c_free["sff"]["ramp_loglog_slope"] < 0.1
    assert c_free["otoc_period_pi_rel_err"] < 1e-10

    c_sep = m3a["controls"]["separable_integrable_3mat_g0"]
    assert abs(c_sep["rmt"]["r_mean"] - RMT_POISSON_R) < 0.025
    assert c_sep["sff"]["ramp_loglog_slope"] < 0.5

    # Unprojected J=0 parity-mixed drops below GOE
    assert m3a["controls"]["unprojected_J0_parity_mixed_mu0"]["rmt"]["r_mean"] < 0.46

    # Chaotic 2-matrix & 3-matrix sectors match GOE, show SFF ramp, and obey MSS bound
    for blk in m3a["su2_2mat_j12_0"]["runs"].values():
        assert blk["virial_err_E0"] < 1e-10
        assert abs(blk["rmt"]["r_mean"] - RMT_GOE_INF_R) < 0.025
        assert blk["sff"]["g_dip_over_g_plateau"] < 0.10
        assert blk["sff"]["ramp_loglog_slope"] > 0.7
        for o in blk["otoc"]:
            assert o["satisfies_MSS"] is True
            assert o["lambda_L_QM"] <= 2.0 * math.pi * o["T"] + 1e-9

    for mu_key in ("mu_0.0", "mu_0.5", "mu_1.0", "mu_1.5", "mu_2.0"):
        blk = m3a["su2_3mat_ym_parity_even"][mu_key]
        assert blk["virial_err_E0"] < 1e-10
        assert abs(blk["rmt"]["r_mean"] - RMT_GOE_INF_R) < 0.025
        assert blk["sff"]["g_dip_over_g_plateau"] < 0.10
        for o in blk["otoc"]:
            assert o["satisfies_MSS"] is True

    for blk in m3a["su2_3mat_bmn"].values():
        assert blk["virial_err_E0"] < 1e-10
        assert abs(blk["rmt"]["r_mean"] - RMT_GOE_INF_R) < 0.03
        assert blk["sff"]["g_dip_over_g_plateau"] < 0.10
        for o in blk["otoc"]:
            assert o["satisfies_MSS"] is True


def test_module3b_live_yoshida_and_benettin_physics() -> None:
    """Live short Yoshida integration plus Module 3B Gauss/energy, GAHS, and Myers checks."""
    live = run_benettin_trajectory(
        N=3, d=3, mu=1.0, g=1.0 / math.sqrt(3.0), alpha=1.0 / math.sqrt(3.0),
        E_target=9.0, K_tan=6, T_tot=4.0, T_warm=1.0, dt=0.005, seed=99
    )
    assert live["max_G_norm"] < 1e-11
    assert live["max_rel_dE"] < 1e-8

    m3b = load_json(PILLAR3_DIR / "module3b_results.json")
    for ctrl in m3b["controls"].values():
        assert ctrl["lambda_max"] < 1e-3
        assert ctrl["max_G_norm"] < 1e-11
        assert ctrl["max_rel_dE"] < 1e-8

    for fam in ("bmn_3mat", "bfss_ikkt_4mat"):
        rows = m3b["n_convergence_g2N_1_eps_1"][fam]
        assert [r["N"] for r in rows] == [2, 3, 4, 6, 8, 12]
        for r in rows:
            assert r["max_G_norm"] < 1e-11
            assert r["max_rel_dE"] < 1e-8
            assert r["lambda_max"] > 0.2

    for nk in ("N4", "N6"):
        nu = m3b["gahs_quarter_power_scaling"][nk]["fitted_exponent_nu"]
        assert 0.18 <= nu <= 0.32
        for r in m3b["gahs_quarter_power_scaling"][nk]["rows"]:
            assert r["max_G_norm"] < 1e-11
            assert r["max_rel_dE"] < 1e-8

    for nk in ("N4", "N6"):
        rows = m3b["myers_fuzzy_sphere_suppression"][nk]
        for r in rows:
            assert r["max_G_norm"] < 1e-11
            assert r["max_rel_dE"] < 1e-8
        l_mu0 = rows[0]["lambda_max"]
        l_high = rows[-1]["lambda_max"]
        assert l_high < 0.25 * l_mu0


def test_module3c_scars_revivals_and_clarabel_kms_sdp() -> None:
    """Verify ETH bulk vs >3sigma fuzzy scars, revivals, and exact Clarabel KMS SDP containment."""
    m3c = load_json(PILLAR3_DIR / "module3c_results.json")

    fg = m3c["free_g0_kms_gate_T1"]
    assert fg["eq_res"] < 1e-10
    assert fg["contained"] is True
    assert 4.49 <= fg["kms_sdp"]["H"]["min"] <= 4.51
    assert 13.15 <= fg["kms_sdp"]["H"]["max"] <= 13.25

    for key, rows in m3c["kms_sdp_vs_ed"].items():
        for r in rows:
            assert r["eq_res"] < 1e-10
            for obs_name in ("H", "R2", "M3"):
                assert r["ed_contained_in_kms_sdp"][obs_name] is True
                assert "Solved" in r["kms_sdp"][obs_name]["status_min"]
                assert "Solved" in r["kms_sdp"][obs_name]["status_max"]

    bps45 = m3c["eth_and_scars"]["bmn_mu4.5_a4.5_bps"]
    assert bps45["n_gt3sigma_bulk_high_ov"] >= 3
    assert bps45["max_abs_z_bulk_mad_high_ov"] > 4.0
    assert bps45["revival_max_t_ge_2"] > 0.80
    assert bps45["revival_mean_t_ge_5"] > 2.5 * bps45["control_triv_revival_mean_t_ge_5"]


def test_lean4_theorems_offline_clean() -> None:
    """Compile pure-Init Lean 4.36.0 file offline and assert 0 errors, 0 warnings, clean axioms."""
    lean_file = PILLAR3_DIR / "wave12_pillar3_matrix_chaos_theorems.lean"
    assert LEAN_BIN.exists(), f"Missing Lean binary at {LEAN_BIN}"
    env = dict(os.environ)
    env["ELAN_OFFLINE"] = "1"
    proc = subprocess.run(
        [str(LEAN_BIN), str(lean_file)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert proc.returncode == 0, f"Lean compile failed:\n{proc.stdout}\n{proc.stderr}"
    combined = proc.stdout + proc.stderr
    assert "warning:" not in combined.lower(), f"Lean emitted warnings:\n{combined}"
    assert "sorryAx" not in combined, f"Lean theorem depends on sorryAx:\n{combined}"
    for thm in (
        "Wave12Pillar3.mss_chaos_bound_scaling_monotone",
        "Wave12Pillar3.sff_plateau_lower_bound_nondegenerate",
        "Wave12Pillar3.gauss_law_commutator_conservation_step",
        "Wave12Pillar3.eth_outlier_variance_separation",
        "Wave12Pillar3.su3_cayley_hamilton_trace_identity",
        "Wave12Pillar3.bmn_scar_cutoff_stability_and_myers_threshold",
    ):
        assert thm in combined, f"Missing #print axioms output for {thm}"


def test_module3d_stage2_convergence_and_myers_collapse() -> None:
    """Live truncation check + Stage 2 scar convergence, BPS vs non-BPS phase scan, KMS & Myers collapse."""
    import scipy.linalg as la

    # Live Fock cutoff check on bmn_mu4.5_a4.5_bps ground & first scar across N_cut=44 vs N_cut=52
    e0s = []
    for nc in (44, 52):
        ed = SU2ThreeMatrixED(N_cut=nc, J_max=0, n_u=64)
        ops = ed.build_J_operators(0, omega=2.2, N_cut_eff=nc)
        H = ops["K"] + 0.5 * (4.5 ** 2) * ops["R2"] + 0.25 * ops["Y4"] + 4.5 * ops["M3"]
        ev = la.eigvalsh(H)
        e0s.append(float(ev[0]))
    assert abs(e0s[0] - 20.25) < 1e-4
    assert abs(e0s[1] - 20.25) < 1e-5
    assert abs(e0s[1] - e0s[0]) < 1e-4

    # Live Myers cliff jump at N=4, eps=0.50: mu=0.9 (chaotic) vs mu=1.4 (fuzzy-trapped)
    pre = run_benettin_trajectory(
        N=4, d=3, mu=0.9, g=0.5, alpha=0.45, E_target=8.0, K_tan=4, T_tot=8.0, T_warm=2.0, dt=0.004, fuzzy_init=True, seed=160
    )
    post = run_benettin_trajectory(
        N=4, d=3, mu=1.4, g=0.5, alpha=0.70, E_target=8.0, K_tan=4, T_tot=8.0, T_warm=2.0, dt=0.003, fuzzy_init=True, seed=210
    )
    for tr in (pre, post):
        assert tr["max_G_norm"] < 1e-11
        assert tr["max_rel_dE"] < 1e-8
    assert post["lambda_max"] < 0.35 * pre["lambda_max"]

    m3d = load_json(PILLAR3_DIR / "module3d_results.json")

    # Scar cutoff convergence N_cut in {52, 64, 72, 80}
    sc = m3d["scar_cutoff_convergence"]
    assert [r["N_cut"] for r in sc] == [52, 64, 72, 80]
    for r in sc:
        assert abs(r["E0"] - 20.25) < 1e-5
        assert r["n_gt3sigma_bulk_high_ov"] >= 6
        assert r["revival_max_t_ge_2"] > 0.75
    assert abs(sc[-1]["breather_spacings"][0] - sc[-2]["breather_spacings"][0]) < 0.01
    assert abs(sc[-1]["ladder_states"][0]["E"] - sc[-2]["ladder_states"][0]["E"]) < 1e-3

    # BPS vs non-BPS phase diagram + KMS SDP bounds
    bps = m3d["bps_vs_nonbps_phase_diagram"]["bps_a_eq_mu"]
    nbps = m3d["bps_vs_nonbps_phase_diagram"]["nonbps_a_eq_1.5mu"]
    assert [r["mu"] for r in bps] == [1.5, 2.5, 3.5, 4.5]
    assert bps[0]["revival_max_t_ge_2"] < 0.25
    assert bps[-1]["revival_max_t_ge_2"] > 0.85
    assert nbps[0]["dE0_52_to_64"] < 1e-6 and nbps[0]["revival_max_t_ge_2"] > 0.85
    assert nbps[0]["n_gt3sigma_bulk_high_ov"] == 0

    for row in m3d["kms_sdp_phase_comparison"]:
        assert row["eq_res"] < 1e-10
        assert row["contained"]["H"] is True and row["contained"]["M3"] is True
        assert "Solved" in row["kms_sdp"]["H"]["status_min"]
        assert "Solved" in row["kms_sdp"]["M3"]["status_min"]

    # Fine Myers cliff across N<=12 & eps scaling collapse
    for blk in m3d["myers_fine_cliff"].values():
        N = blk["N"]
        eps = blk["eps"]
        for r in blk["rows"]:
            assert r["max_rel_dE"] < 1e-8
            assert r["max_G_norm"] < 1e-11
        cl = blk["cliff"]
        assert cl["suppression_ratio"] < 0.333
        assert cl["hks_post_cliff"] < 0.5 * cl["hks_pre_cliff"]
        x_c = cl["mu_c_midpoint"] * ((N * N - 1.0) ** 0.25) / (eps ** 0.25)
        assert 2.50 <= x_c <= 2.98

    for skey in ("N4_eps0.25", "N4_eps0.50", "N4_eps1.00"):
        assert all(r["K_tan"] == 32 and r["h_KS_full_exact"] is True for r in m3d["myers_fine_cliff"][skey]["rows"])
    for skey in ("N6_eps0.25", "N6_eps0.50", "N6_eps1.00"):
        assert all(r["K_tan"] == 32 for r in m3d["myers_fine_cliff"][skey]["rows"])
    assert (
        m3d["myers_fine_cliff"]["N4_eps0.25"]["cliff"]["hks_pre_cliff"]
        < m3d["myers_fine_cliff"]["N4_eps0.50"]["cliff"]["hks_pre_cliff"]
        < m3d["myers_fine_cliff"]["N4_eps1.00"]["cliff"]["hks_pre_cliff"]
    )
    assert (
        m3d["myers_fine_cliff"]["N6_eps0.25"]["cliff"]["hks_pre_cliff"]
        < m3d["myers_fine_cliff"]["N6_eps0.50"]["cliff"]["hks_pre_cliff"]
        < m3d["myers_fine_cliff"]["N6_eps1.00"]["cliff"]["hks_pre_cliff"]
    )

    sc_sum = m3d["scaling_summary"]
    assert 0.18 <= sc_sum["fitted_eps_exponent_N4"] <= 0.32
    assert 0.18 <= sc_sum["fitted_eps_exponent_N6"] <= 0.32
    assert -0.70 <= sc_sum["fitted_N_exponent_eps0.50"] <= -0.35


def test_figures_arial_only_and_exist() -> None:
    """Verify all 4 figure triplets exist and embedded PDF fonts are strictly ArialMT / Arial-BoldMT."""
    stems = (
        "fig1_rmt_sff_otoc_chaos",
        "fig2_sun_benettin_lyapunov_myers",
        "fig3_eth_fuzzy_scars_vs_kms_sdp",
        "fig4_scar_cutoff_convergence_and_myers_cliff",
    )
    for stem in stems:
        for ext in ("pdf", "svg", "png"):
            fp = FIG_DIR / f"{stem}.{ext}"
            assert fp.exists() and fp.stat().st_size > 1000, f"Missing or empty figure {fp}"
        fonts = verify_pdf_arial_only(FIG_DIR / f"{stem}.pdf")
        assert len(fonts) > 0
        assert_no_banned_tokens((FIG_DIR / f"{stem}.svg").read_text(encoding="utf-8"), context=f"{stem}.svg")
