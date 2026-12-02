"""Pytest checks for the Wave 13 cross-family audit of Wave 12 Pillar 3.

Most assertions read probe_results_pillar3.json (full run) or, if it is absent,
probe_results_pillar3_quick.json.  Three short live re-runs (harmonic OTOC null,
GAHS exact-scaling pair, ED virial residual) re-derive the load-bearing findings
from the imported Wave 12 functions.  Nothing outside this directory is written.

Run:  python3 -m pytest -p no:cacheprovider -q test_pillar3_probes.py   (< 90 s)
"""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
P3 = REPO / "exploratory" / "wave12_pillar3_matrix_chaos_and_eth"
sys.path.insert(0, str(HERE))


def _load():
    for name in ("probe_results_pillar3.json", "probe_results_pillar3_quick.json"):
        p = HERE / name
        if p.exists():
            return name, json.loads(p.read_text(encoding="utf-8"))
    pytest.skip("no probe results JSON; run probes_pillar3.py first")


NAME, DATA = _load()
PR = {k: v["result"] for k, v in DATA["probes"].items()}


def test_probe_run_clean_and_isolated():
    assert all(v["error"] is None for v in DATA["probes"].values())
    assert len(DATA["probes"]) == 10
    assert DATA["git_status_outside_audit_dirs_before"] == []
    assert DATA["git_status_outside_audit_dirs_after"] == []
    txt = (HERE / NAME).read_text(encoding="utf-8")
    assert "NaN" not in txt and "Infinity" not in txt


# --- CRITICAL: OTOC / MSS -------------------------------------------------------------

def test_committed_harmonic_control_is_not_zero():
    m3a = json.loads((P3 / "module3a_results.json").read_text(encoding="utf-8"))
    lam = {o["T"]: o["lambda_L_QM"] for o in m3a["controls"]["free_harmonic_3mat_g0"]["otoc"]}
    assert lam[1.0] > 0.7 and lam[4.0] > 0.4          # report prints lambda_L^QM = 0 / 0.0000
    rep = (P3 / "report.md").read_text(encoding="utf-8")
    assert "`lambda_L^QM = 0`" in rep
    # the null exponent is as large as two of the "chaotic" T = 1 ratios in the report table
    assert lam[1.0] / (2 * math.pi) > 0.1138


def test_otoc_fit_is_grid_and_window_fragile():
    case = next(c for c in PR["otoc"]["interacting"] if c["label"].endswith("mu1.5") and c["T"] == 1.0)
    assert abs(case["lam_original_grid"] - 5.6769) < 1e-3
    assert case["ratio_fine_5pts"] > 1.0                # same rule, finer grid -> exceeds 2 pi T
    lo, hi = case["window_shift_lam_range"]
    assert hi / lo > 2.5
    dmin, dmax = case["log_derivative_in_window_min_max"]
    assert dmin < 0.0 < dmax                            # no exponential plateau in the window
    harm = PR["otoc"]["harmonic_control"]
    assert all(h["lam_original_grid"] > 0.4 for h in harm)


def test_live_harmonic_otoc_null_gives_positive_exponent():
    import scipy.linalg as la
    import probes_pillar3 as P
    ed = P.SU2ThreeMatrixED(N_cut=60, J_max=0, n_u=72)
    idx = P.even_parity_indices(ed, 60)
    ops = ed.build_J_operators(0, omega=1.0, N_cut_eff=60)
    K = ops["K"][np.ix_(idx, idx)]
    R2 = ops["R2"][np.ix_(idx, idx)]
    ev, U = la.eigh(K + 0.5 * R2)
    rows = P.m3a.compute_thermal_otoc(ev, U.T @ R2 @ U, U.T @ (2.0 * K) @ U, [1.0], t_max=2.4, n_t=41)
    assert rows[0]["lambda_L_QM"] > 0.5                 # integrable oscillator "scrambles" under this fit


# --- CRITICAL: KMS containment has no discriminating power ----------------------------

def test_kms_bands_contain_wrong_values():
    s = PR["kms"]["summary"]
    assert PR["kms"]["n_values"] == 30 and PR["kms"]["n_thermal_states"] == 11
    assert s["all_inside"] is True
    assert s["frac_inside_if_ed_doubled"] == 1.0
    assert s["frac_inside_if_ed_x1.5"] == 1.0
    assert s["median_width_over_abs_ed"] > 5.0
    assert max(s["M3_upper_edges"]) <= 0.0 and min(s["M3_upper_edges"]) > -1e-5
    assert all(abs(h - 20.25) < 1e-3 for h in s["H_lower_edges_mu4.5"])


def test_ed_gibbs_states_violate_virial_and_are_unconverged():
    s = PR["kms"]["summary"]
    assert s["max_virial_err"] > 1.0
    tr = PR["kms"]["ed_truncation"]["mu4.5_a4.5"]
    e = [tr[f"Ncut{n}_J16"]["T6"]["E"] for n in (24, 28, 32)]
    assert e[2] - e[0] > 0.5 and e[2] - e[1] > 0.2      # still rising with N_cut at T = 6


def test_live_ed_virial_residual_at_T6():
    # committed module3c configuration (N_cut = 32, omega = 2.2); J_limit = 12 changes E by only 0.02
    from su2_3mat_ed import SU2ThreeMatrixED
    ed = SU2ThreeMatrixED(N_cut=32, J_max=16, n_u=48)
    out = ed.solve_thermal(mu=4.5, g=1.0, alpha=4.5, T_vals=[6.0], omega=2.2, N_cut_eff=32, J_limit=12)
    row = out["rows"][0]
    assert row["virial_err"] > 1.0                      # violates the SDP's <[H, S0]> = 0 equality
    assert abs(row["E"] - 38.93) < 0.05


# --- CRITICAL: GAHS 1/4 law is a symmetry identity ------------------------------------

def test_gahs_exact_scaling_pair_from_json():
    g = PR["benettin_convergence"]["gahs"]
    pair = g["exact_scaling_pair_N4"]
    assert abs(pair["energy_ratio"] - 16.0) < 1e-9
    assert abs(pair["nu_from_pair"] - 0.25) < 0.01
    assert g["reseeded_N4"]["nu_sd"] > 0.02             # fitted nu scatter is seed noise


def test_live_gahs_scaling_identity():
    import probes_pillar3 as P
    m3b = P.m3b
    X0, P0, basis = m3b.init_gauged_state(N=4, d=3, mu=0.0, g=0.5, alpha=0.0, E_target=4.0, seed=52)
    orig = m3b.init_gauged_state
    try:
        m3b.init_gauged_state = lambda **kw: (X0.copy(), P0.copy(), basis)
        a = m3b.run_benettin_trajectory(N=4, d=3, mu=0.0, g=0.5, alpha=0.0, E_target=1.0, K_tan=1,
                                        T_tot=24.0, T_warm=4.0, dt=0.004, qr_every=25, seed=52)
        m3b.init_gauged_state = lambda **kw: (2.0 * X0.copy(), 4.0 * P0.copy(), basis)
        b = m3b.run_benettin_trajectory(N=4, d=3, mu=0.0, g=0.5, alpha=0.0, E_target=1.0, K_tan=1,
                                        T_tot=12.0, T_warm=2.0, dt=0.002, qr_every=25, seed=52)
    finally:
        m3b.init_gauged_state = orig
    assert abs(b["E_0"] / a["E_0"] - 16.0) < 1e-9
    assert abs(b["lambda_max"] / a["lambda_max"] - 2.0) < 0.05


# --- MAJOR: KS partial sums, monotonicity, level statistics, SFF -----------------------

def test_ktan_partial_sums_and_full_exact_label():
    kb = PR["ktan_bias"]
    n4 = next(s for s in kb["spectra"] if s["case"].startswith("N4_eps0.50_mu0.70"))
    assert n4["n_positive_finite_time"] > n4["n_phys_positive_bound_code"]
    assert n4["frac_top32_of_nphys"] > 1.03          # K = 32 "full exact" exceeds the physical count
    assert kb["extrapolated_capture_fraction"]["N6_top32_of_nphys_measured"] < 0.75
    assert kb["extrapolated_capture_fraction"]["N12_top6_of_nphys"] < 0.10
    f = kb["fits_from_committed_json"]
    assert abs(f["gamma_N_exact_for_(N^2-1)^(-1/4)"] + 0.513) < 0.001
    assert f["hKS_drop_range"][0] < 3.3


def test_n4_monotonicity_weak_in_committed_data_but_reseed_supportive():
    m = PR["benettin_convergence"]["monotonicity_committed_json"]["N4"]
    assert abs(m["welch_t"]["hKS_0.25_to_0.5"]) < 1.0                                   # pooled committed points
    fp = m["first_grid_points"]
    assert fp["0.25"]["mu"] != fp["0.5"]["mu"] != fp["1.0"]["mu"]                      # mu confound
    rs = PR["benettin_convergence"].get("monotonicity_reseeded")
    if rs is not None:                                                                 # full run (P3-m8)
        assert all(t > 1.5 for t in rs["N4_welch_t_hKS"])


def test_level_statistics_unconverged_levels_and_se():
    r0 = PR["level_stats"]["parity_even_sectors"]["mu0.0"]
    assert r0["r_se_block_bootstrap"] > 2.0 * r0["r_se_committed_4windows"]
    assert r0["frac_bulk_levels_converged_0.1spacing"] < 0.1
    assert abs(r0["r_mean_all"] - 0.5307) < 3 * r0["r_se_block_bootstrap"]
    lad = PR["level_stats"].get("mu0_Ncut_ladder_60_72_84")
    if lad is not None:                                                                # full run
        assert lad["frac_bulk_levels_within_0.1_spacing_of_Ncut84"] < 0.05
        assert lad["n_lowest_levels_converged_0.1_low_spacing"] < lad["bulk_index_window"][0]
        e60, e72, e84 = lad["levels_at_index"]["300"]
        assert e60 >= e72 >= e84 and e60 - e84 > 1.0                                    # interlacing, unconverged


def test_sff_dip_ratio_fragile():
    s = PR["level_stats"]["sff_mu0"]
    assert s["sensitivity"]["beta_0.08"] > 0.045
    assert s["sensitivity"]["gauss_sigma_1"] < 0.5 * s["g_dip_over_g_plat_actual"]


# --- VERIFIED_PASS items --------------------------------------------------------------

def test_energy_gauss_claims_reproduce():
    c = PR["benettin_convergence"]["energy_gauss_claims"]
    assert c["stage1_n_runs"] == 36 and c["stage2_n_runs"] == 63
    assert round(c["stage1_max_rel_dE"], 11) == 8.71e-9 and round(c["stage1_max_G"], 14) == 1.54e-12
    assert round(c["stage2_max_rel_dE"], 11) == 3.53e-9 and round(c["stage2_max_G"], 14) == 1.99e-12


def test_lambda_max_numerically_stable_and_cliff_robust():
    b = PR["benettin_convergence"]["N4_eps0.50_mu0.70"]
    base = b["variants"][0]["lambda_max"]
    numerics = [v for v in b["variants"] if v["variant"].startswith(("dt", "qr_every"))]
    assert numerics and all(abs(v["lambda_max"] / base - 1) < 0.01 for v in numerics)   # P3-V3
    assert b["escaped_seed_lambda_sd"] / b["escaped_seed_lambda_mean"] > 0.03            # P3-m8 scatter
    cl = PR["cliff_seed_and_time"]
    agg = cl["aggregate"]
    assert agg["n_curve_seed_x_c_outside_claimed_range_Tbase"] <= max(1, agg["n_values"] // 5)
    assert all(c["seed0_Tbase_flags_match_committed"] for c in cl["curves"].values())
    if "fits_by_seed" in cl:                                                             # full run
        assert abs(cl["fits_by_seed"]["2T"]["beta_eps_N4_mean"] - 0.25) < 0.02
        g_T, g_2T = cl["fits_by_seed"]["Tbase"]["gamma_N_mean"], cl["fits_by_seed"]["2T"]["gamma_N_mean"]
        assert g_2T - g_T > 3 * cl["fits_by_seed"]["Tbase"]["gamma_N_sd"]                 # P3-m3 drift


def test_clarabel_edge_depends_on_solver_settings():
    diag = PR["kms"].get("clarabel_diagnostics_mu1_a2_T1")
    if diag is None:
        pytest.skip("solver diagnostics only in the full run")
    assert abs(diag["default_tol"]["H_max"] - 105.5727) < 1e-3                         # published edge
    assert diag["tight_tol_1e-10"]["H_max"] / diag["default_tol"]["H_max"] > 2.0       # P3-M5
    assert abs(diag["tight_tol_1e-10"]["H_min"] - diag["default_tol"]["H_min"]) < 1e-3


def test_parity_mixed_matches_two_goe_blocks():
    pm = PR["level_stats"]["parity_mixed"]
    assert abs(pm["r_mean_committed_method"] - pm["mc_two_goe_blocks_mean"]) < 2 * pm["r_se"]


def test_scar_numbers_reproduce_but_revival_mean_is_ipr():
    sc = PR["scars"]
    assert sc["reproduction"]["max_abs_diff_z_recomputed_vs_json_safe_idx"] < 1e-9
    assert sc["reproduction"]["n_high_ov_gt3_recomputed"] == 6
    rv = sc["revival_mean_vs_ipr"]
    assert abs(rv["revival_mean_t_ge_5"] / rv["ipr_fuzzy"] - 1) < 0.01
    assert sc["live_Ncut64"]["energy_mismatch_ctrl_minus_fuzzy"] > 5.0
    assert sc["std_z"]["n_high_ov_gt3"] <= 2


def test_lean_compiles_but_proves_int_proxies():
    L = PR["lean"]
    assert L["returncode"] == 0 and L["warnings"] == 0 and L["errors"] == 0
    assert L["sorry_count_outside_comments"] == 0
    assert L["axioms"]["gauss_law_commutator_conservation_step"] == []
    assert not L["uses_Real_or_Float"]
    assert L["gauss_theorem_assumes_force_covariance_hypothesis"] and L["mss_theorem_assumes_c_le_16T3"]


def test_committed_suite_passes_read_only():
    T = PR["tests"]
    assert T["returncode"] == 0 and T["git_status_changed"] is False
    assert T["n_asserts_on_committed_json_values"] > 0.6 * T["n_asserts"]


def test_deliverable_hygiene():
    banned = "o" + "r" + "x"
    for p in HERE.iterdir():
        if p.is_file() and p.suffix in (".py", ".md", ".tsv", ".json"):
            txt = p.read_text(encoding="utf-8").lower()
            assert banned not in txt, p.name
            if p.suffix == ".md":
                assert "file://" not in txt and "worktrees/" not in txt
    tsv = HERE / "decisions_pillar3.tsv"
    if tsv.exists():
        lines = tsv.read_text(encoding="utf-8").splitlines()
        assert lines[0] == "ts\tphase\tdecision\twhy\tevidence\tresult"
        assert all(len(ln.split("\t")) == 6 for ln in lines)
        assert all(re.match(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ$", ln.split("\t")[0]) for ln in lines[1:])
