#!/usr/bin/env python3
"""Assemble audit_results.json from this folder's probe outputs (strict JSON, allow_nan=False).

Every number below is read from a probe JSON in this folder; severities follow the Wave 13 taxonomy:
CRITICAL (headline false or true by construction), MAJOR (materially overstated, unconverged or a verification
gap), MINOR (provenance, wording or latent), VERIFIED_PASS (independently reproduced and it holds).

Usage: python3 build_audit_ledger.py
"""

from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "audit_results.json"
SEVERITIES = ("CRITICAL", "MAJOR", "MINOR", "VERIFIED_PASS")


def load(name):
    return json.loads((HERE / name).read_text())


def main():
    p1, p1b, p2 = load("p1_ikkt_results.json"), load("p1b_complex_reference.json"), load("p2_data_fidelity_results.json")
    p3c, p3b, p4 = load("p3c_fit_analysis.json"), load("p3b_chain_diagnostics.json"), load("p4_gwosc_results.json")
    p5, p6 = load("p5_lean_tests_results.json"), load("p6_hygiene_results.json")
    pb = p1["pole_bound"]["per_group"]
    su2 = p1["su2"]
    ex = p1b["exact"]
    jt = p1b["audited_estimators_joint_test"]
    pde = p1b["phase_dropping_estimators"]
    sad = p1["su4"]["saddles"]
    th = p1["thimble_1d"]
    ev = p4["events"]
    e19, e20 = ev["GW190519_153544"], ev["GW200208_222617"]
    prof = p3c["thawing_profile"]
    lean = p5["lean"]
    tests = p5["tests"]
    dropped_dev = sorted(abs(v["re_dev_in_audited_tilted17_se"]) for v in pde.values())
    dropped_rel = sorted(v["re_rel_err"] for v in pde.values())

    F = []

    def add(fid, probe, severity, claim, audited, recomputed, evidence, notes):
        assert severity in SEVERITIES
        F.append({"id": fid, "probe": probe, "severity": severity, "claim": claim, "audited_value": audited,
                  "recomputed_value": recomputed, "evidence_file": evidence, "notes": notes})

    # ---------------- P1 Gate 5a
    add("G5A-01", "P1 Gate 5a pole bound", "VERIFIED_PASS",
        "y . grad log Pf = P = 8(N^2-1) exactly, so the radial log drift is at least P/r - O(r)",
        "P = 24 (SU(2)), 64 (SU(3))",
        f"Euler residual <= {max(pb['SU2']['max_abs_euler_residual'], pb['SU3']['max_abs_euler_residual']):.1e}; "
        f"min r|grad log Pf|/P = {pb['SU2']['min_norm_grad_times_r_over_P']:.3f} (SU2), {pb['SU3']['min_norm_grad_times_r_over_P']:.3f} (SU3); "
        f"r x radial drift at r = 0.1: {pb['SU2']['approach_to_pole'][0]['r_times_radial_full_drift_re']:.2f}, "
        f"{pb['SU3']['approach_to_pole'][0]['r_times_radial_full_drift_re']:.2f}",
        "p1_ikkt_results.json", "Own octonion SO(9) gammas, randomly rotated su(N) basis and Parlett-Reid Pfaffian; random linear pencils also obey the identity.")
    add("G5A-02", "P1 Gate 5a drift tail exponent", "MINOR",
        "The pole supplies an algebraic lower bound on the physical drift-tail probability",
        "tail exponent D + P = 54 (SU(2)), 144 (SU(3))",
        f"bound reproduced: P(|drift| > K) >~ K^-{pb['SU2']['D_plus_P']} and K^-{pb['SU3']['D_plus_P']}",
        "p1_ikkt_results.json",
        "Mathematically correct but invisible at any feasible sample size; it cannot account for the fitted positive Pareto shapes, which remain descriptive (the audited text says so). Wording should not suggest the bound explains the observed tails.")
    add("G5A-03", "P1 Gate 5a SU(2) exact reference and spectral rule (real part)", "VERIFIED_PASS",
        "Deformed SU(2) spectral rule reproduces the exact finite-regulator temporal extent",
        "reference 0.0538362979 (SE 9.9e-9); tilted 8 x 2^17 rule 0.05383298 +- 3.28e-5",
        f"exact {su2['exact_x0sq']['re']:.13f} (quadrature spread {su2['exact_x0sq']['conv_spread_last3_re']:.1e}); "
        f"reference - exact = {su2['comparison']['reference_minus_exact']:.1e}; rule - exact = {su2['comparison']['spectral_minus_exact_in_se']:+.3f} SE; "
        f"own raw 27-dim spatial sampling {su2['semiraw_spatial_mc']['re']:.6f} +- {su2['semiraw_spatial_mc']['se_re']:.1e} ({su2['comparison']['semiraw_mc_minus_exact_in_se']:+.2f} SE)",
        "p1_ikkt_results.json",
        "Closed form Pf = c det(G_s - t t^T)^4 checked against the 48x48 Pfaffian (spread 9e-15). The audited reference differs from this audit's converged value by 7.7e-10, which matches this audit's order-80 truncation error; immaterial at the 3.3e-5 test precision.")
    add("G5A-04", "P1 Gate 5a complex N=2 reference (lead's added probe)", "VERIFIED_PASS",
        "Gate 5a '0.00616% match' of the deformed spectral rule to the exact N=2 reference <Tr X0^2/N>",
        "0.053833 +- 0.000033 vs 0.05383630 (real parts); stored Im -0.0401222 +- 0.0000136 vs reference -0.0401134",
        f"(1) exact value is complex: {ex['re']:.10f} {ex['im']:+.10f}i, |Im/Re| = {abs(ex['im_over_re']):.3f}, arg = {ex['arg_deg']:.2f} deg; "
        f"contour independence {max(abs(x) for x in p1b['contour_independence_tilted_spatial_minus_real']):.1e}; opposite e^(iS) sign gives the conjugate to "
        f"{max(abs(x) for x in p1b['opposite_sign_convention']['minus_conjugate_of_exact']):.1e}. "
        f"(2) the tilted rule reports Im and matches it: z_re = {jt['tilted_17_spectral']['z_re']:+.3f}, z_im = {jt['tilted_17_spectral']['z_im']:+.3f}, "
        f"joint chi2(2) p = {jt['tilted_17_spectral']['p_value']:.2f}, complex relative error {p1b['tilted_17_complex_relative_error']:.2e}; "
        f"HMC arms also report Im (floor 0.30 z_im {jt['hmc_su2_floor_0.30_block']['z_im']:+.2f}, floor 0.16 z_im {jt['hmc_su2_floor_0.16_block']['z_im']:+.2f} block SE). "
        f"(3) four phase-dropping estimators miss the real part by {100 * dropped_rel[0]:.0f}-{100 * dropped_rel[-1]:.0f}% "
        f"({dropped_dev[0]:.0f}-{dropped_dev[-1]:.0f} tilted-rule SE); none passes the audited rule even at HMC-size SE.",
        "p1b_complex_reference.json",
        "Own convention: Pf(M) exp(-S_b), c_ss = 1-i, c_0s = 1+i, m^2 = 1 (e^{+iS_L} with damping), real or tilted contour. "
        "The real-part agreement at SE 3.3e-5 is a discriminating test, and the imaginary part is reported and agrees, so the complex match is verified; "
        "the pass flag itself is real-only (G5A-05). Track 15E's quoted value differs from this audit's by 7.9e-10 (Re), 3.0e-10 (Im); "
        "15E's own replay (0.0538362820 - 0.0401134069i) differs by 1.6e-8, consistent with quadrature truncation. Compared only after recomputation.")
    add("G5A-05", "P1 Gate 5a pass rule uses the real part only", "MINOR",
        "su2_independent_spectral_crosscheck = pass; headline '0.00616%' relative error",
        "contours.py comparison(): relative = |re - target|/|target| <= 0.02 and |re - target|/SE < 1.5",
        f"real-part relative error 6.16e-5 for an observable with |Im/Re| = {abs(ex['im_over_re']):.2f}; complex relative error {p1b['tilted_17_complex_relative_error']:.2e}; "
        "the HMC comparison_to_exact flags use the same real-only rule",
        "p1b_complex_reference.json",
        "Latent: an estimator with a wrong imaginary part would still set the flag, and the audited test asserts only the stored flag (G6T-01). "
        "Fix: state the agreement as complex (Re -0.10 SE, Im -0.65 SE) and make the flag test both components.")
    h = su2["hmc_2pct_criterion_power"]
    add("G5A-06", "P1 Gate 5a HMC 2% criterion", "MINOR",
        "Floor 0.30 HMC passes and floor 0.16 misses the 2% point criterion",
        "floor 0.16: 2.94% off (SE/mean 0.20); floor 0.30: 0.50% off (SE/mean 0.16)",
        f"probability that an unbiased estimator with these SEs lands within 2%: {h['0.16']['prob_unbiased_estimator_lands_within_2pct']:.3f} and "
        f"{h['0.30']['prob_unbiased_estimator_lands_within_2pct']:.3f}",
        "p1_ikkt_results.json",
        "The 2% criterion cannot discriminate at this precision; both arms agree with the exact value within 0.2 SE (real) and 1.4 SE (imaginary, block SE). Neither 'pass' nor 'miss' carries information.")
    add("G5A-07", "P1 Gate 5a SU(4) spin-3/2 saddles", "VERIFIED_PASS",
        "Two non-Abelian SU(4) stationary orbits pass the full-gradient test (RMS ~1.7e-15)",
        "gradient RMS 2.57e-15 and 1.70e-15; 33 near-null Hessian directions; Delta Re S_eff = 46.7563424067",
        f"own construction: gradient RMS {sad[0]['full_gradient_rms']:.1e} and {sad[1]['full_gradient_rms']:.1e} "
        f"(1e-3 perturbation of u raises it to {sad[0]['radial_reduction_gradient_rms_if_u_perturbed_1e-3']:.1e}); "
        f"{sad[0]['hessian_sv_below_1e-7']} and {sad[1]['hessian_sv_below_1e-7']} null directions, gap ratio > 1e9; "
        f"min resolved SV {sad[0]['hessian_min_resolved_sv']:.5f}, {sad[1]['hessian_min_resolved_sv']:.5f}; Delta Re S_eff = {p1['su4']['delta_re_S_eff_second_minus_first']:.10f}",
        "p1_ikkt_results.json",
        "Saddle equation 2(1-i)u^2 + u - 2 = 0 and orbit dimension 15+36-15-3 = 33 rederived. Im S_eff of both saddles differs from the audited value by the same pi (Pfaffian sign branch); the difference 7.0825 agrees. "
        "Stationarity only: intersection numbers and dominance of the full integral are not established.")
    add("G5A-08", "P1 Gate 5a 1D thimble / Stokes argument", "VERIFIED_PASS",
        "On the radial slice the positive line has intersection numbers (1, 0) with the two roots for 0 <= s <= 1",
        "|u| < 1.3; Im-gap change <= 2 x 30 x 1.3^2 = 101.4 < 60 pi",
        f"max |u| = {th['max_abs_root']:.4f}; actual max gap change {th['max_change_of_gap']:.2f}; min |Im S gap| over s and sheets {th['min_over_s_and_sheets_abs_ImS_gap']:.2f}; "
        f"line integral / thimble integral - 1 = {th['line_over_thimble_minus_1']:.1e}",
        "p1_ikkt_results.json",
        "Numerical steepest-descent integration confirms the coefficient on the slice; track15a_restatements.lean proves 2x^2 <= 2 + x, x >= 0 => x < 13/10 and 101.4 < 60 pi from pi >= 3. Transverse gauge-fixed flows of the full IKKT integral remain open, as the audited text states.")
    add("G5A-09", "P1 Gate 5a provenance consistency", "MINOR",
        "Report prose resolves the radial-slice intersection; ledger and JSON say unresolved; ledger quotes the SU(2) pass in real parts",
        "ikkt_results.json su4.intersection_numbers = null; decisions.tsv: 'intersection unresolved'; 'real extent 0.05383298 vs 0.05383630'",
        "radial-slice result reproduced (G5A-08); full-integral intersection indeed unresolved",
        "p1_ikkt_results.json",
        "Wording: label the radial-slice coefficient explicitly in JSON and the ledger, and quote the complex comparison.")
    add("G5A-10", "P1 Gate 5a status", "VERIFIED_PASS",
        "Gate 5a holds (not pass); Gate 5b stays locked",
        "gate_5a.verdict = hold; su3_certified_exact_reference = false; su4_intersection_and_dominance_resolved = false",
        "every reproduced piece supports hold: SU(2) passes, the SU(4) saddles are stationary only, the HMC 2% criterion is uninformative, the drift pole is real",
        "p1_ikkt_results.json",
        "SU(3) spectral overlap (ESS 2.76) and the HMC chains were not recomputed here; the SU(3) flag is stored false by the audited run. Recommendation: HOLD.")

    # ---------------- P2 data fidelity
    lm = p2["loader_manifest_diff"]
    add("G6D-01", "P2 Gate 6 loader and manifest vs Gate 0", "VERIFIED_PASS",
        "The 27-file Gate 0 manifest and its loader are byte-identical to the requested source",
        "SHA-256 4ede505d... (loader), 7a7e3271... (manifest)",
        f"byte-identical: {lm['dataset_loaders.py']['byte_identical']} / {lm['datasets_manifest.json']['byte_identical']}; "
        f"{p2['manifest_files_matching_sha_and_size']}/{p2['manifest_file_count']} cached files match SHA-256 and size",
        "p2_data_fidelity_results.json", "Cache present; nothing re-downloaded. DESI DR2 means agree with the published table.")
    td = p2["tamper_detection"]["result"]
    add("G6D-02", "P2 Gate 6 tamper detection", "VERIFIED_PASS",
        "The hardened loader rejects modified or missing files",
        "loader asserts SHA-256 and size",
        f"flipped byte -> {td['desi_dr2_mean']}; missing file -> {td['sdss_dr12_fs_cov']}; untouched file -> {td['desi_dr1_mean']}",
        "p2_data_fidelity_results.json", "Run on a temporary copy of the cache.")
    ds = p2["des_sn5yr"]
    add("G6D-03", "P2 Gate 6 DES-SN5YR covariance handling", "VERIFIED_PASS",
        "Fits use a valid full SN covariance (1,829 DES-SN5YR or 1,590 Pantheon+ rows)",
        "cov_tot = cov_sys + diag(MUERR_FINAL^2); Pantheon+ zHD > 0.01",
        f"cov_sys is indefinite ({ds['cov_sys_negative_eigenvalues']} negative eigenvalues, min {ds['cov_sys_min_eig']:.2e} = "
        f"{ds['cov_sys_most_negative_over_min_diag_err2']:.2f} x smallest err^2) but cov_tot is positive definite (min eig {ds['cov_tot_min_eig']:.2e}, "
        f"condition {ds['cov_tot_condition']:.2e}); Pantheon+ subset {p2['pantheon_plus']['rows_z_gt_0p01']} rows, min eig {p2['pantheon_plus']['subset_min_eig']:.2e}",
        "p2_data_fidelity_results.json", "Only cov_tot enters the likelihood; the indefinite systematic block is harmless there but must not be used on its own.")
    gs = p2["gwosc_supplement"]
    add("G6D-04", "P2 GWOSC supplement provenance", "MINOR",
        "H1/L1 strain placed in a separate SHA-256 pinned cache",
        "gwosc_supplement.json (outside the Gate 0 manifest)",
        f"{gs['sha_matches']}/{gs['files']} SHA-256 matches; {gs['urls_listed']}/4 strain URLs listed in the pinned event JSON",
        "p2_data_fidelity_results.json", "Pinned outside the Gate 0 manifest and loader; remote bytes were not re-fetched here.")

    # ---------------- P3 fits
    rows = p3c["fits"]
    add("G6F-01", "P3 Gate 6 best-fit chi2 table", "VERIFIED_PASS",
        "chi2 Lambda/CPL/thawing for DESI DR2/DR1 x DES-SN5YR/Pantheon+ with SDSS f sigma8 and Planck compressed prior",
        "; ".join(f"{r['release']} {r['sn']}: {r['LambdaCDM']['audited_chi2']:.2f}/{r['CPL']['audited_chi2']:.2f}/{r['thawing']['audited_chi2']:.2f}" for r in rows),
        f"own likelihood reproduces all 12 best fits within {p3c['max_abs_my_minus_audited_chi2']:.1e}; Delta AIC / Delta BIC within {p3c['max_abs_daic_dbic_mismatch']:.1e}; "
        f"ordering Lambda > thawing > CPL in every combination: {p3c['ordering_holds_all_combos']}",
        "p3c_fit_analysis.json",
        "Own distances, growth ODE, analytic SN intercept and sigma8 profiling; Planck R, l_A, omega_b means, errors and correlations equal Chen-Huang-Wang 2018 Table I (arXiv 1808.05724). "
        "BIC uses n = scalar data-vector length (1848 / 1847 / 1609 / 1608) and is heuristic for correlated data, as disclosed.")
    pd2, pp1 = prof["DR2 DES-SN5YR"], prof["DR1 Pantheon+"]
    add("G6F-02", "P3 Gate 6 thawing amplitude", "VERIFIED_PASS",
        "Thawing best fit and posterior interval of A",
        f"DR2 DES-SN5YR: best {pd2['audited_best_fit_A']:.4f}, median {pd2['audited_posterior_median_A']:.4f} [{pd2['audited_posterior_68'][0]:.4f}, {pd2['audited_posterior_68'][1]:.4f}]; "
        f"DR1 Pantheon+: best {pp1['audited_best_fit_A']:.4f}, median {pp1['audited_posterior_median_A']:.4f} [{pp1['audited_posterior_68'][0]:.4f}, {pp1['audited_posterior_68'][1]:.4f}]",
        f"profile likelihood: DR2 DES-SN5YR A = {pd2['A_min']:.4f}, Delta chi2 = 1 interval [{pd2['A_lo_dchi2_1']:.4f}, {pd2['A_hi_dchi2_1']:.4f}]; "
        f"DR1 Pantheon+ A = {pp1['A_min']:.4f} [{pp1['A_lo_dchi2_1']:.4f}, {pp1['A_hi_dchi2_1']:.4f}]; Delta chi2(A = 0) = {pd2['dchi2_at_A0']:.2f}, {pp1['dchi2_at_A0']:.2f}",
        "p3c_fit_analysis.json",
        "Profile and posterior agree for DR2 DES-SN5YR; for DR1 Pantheon+ the posterior lower edge sits above the profile edge, as expected near the A >= 0 boundary. Delta chi2 of 1.94-10.62 is a preference of 1.4-3.3 sigma for one extra parameter, not a detection.")
    add("G6F-03", "P3 Gate 6 SDSS f sigma8 / DESI BAO double counting", "MINOR",
        "Primary likelihood adds SDSS DR12 f sigma8 to DESI BAO with no cross-covariance (disclosed)",
        "no DESI-SDSS cross-covariance; SDSS BAO not re-added",
        f"dropping f sigma8 shifts Delta chi2 vs Lambda by at most {p3c['max_abs_shift_without_fs8']:.2f} (thawing <= 0.014); an assumed cross-correlation rho = +-0.3 shifts it by at most {p3c['max_abs_shift_rho_pm0p3']:.2f}",
        "p3c_fit_analysis.json", "The overlap is real (BOSS volume) but does not drive the model preference. rho = +-0.3 is a stress assumption, not a published covariance.")
    add("G6F-04", "P3 Gate 6 MCMC convergence", "MINOR",
        "Largest split ensemble-mean R-hat 1.072; minimum 43.1 steps per autocorrelation time",
        "R-hat 1.072; N/tau 43.1 (four CPL fits < 50)",
        f"audited statistic reimplemented: {p3b['max_reimplemented_audited_rhat']:.4f}; rank-normalised split R-hat max {p3b['max_rank_normalised_rhat']:.3f} "
        f"({p3b['n_params_rank_rhat_above_1p01']}/{p3b['n_params_total']} above 1.01, {p3b['n_params_rank_rhat_above_1p05']} above 1.05); "
        f"min N/tau {p3b['min_steps_over_tau']:.1f}; ensemble medians agree within {p3b['max_ensemble_median_shift_over_sd']:.3f} posterior SD",
        "p3b_chain_diagnostics.json",
        "Every parameter fails the modern 1.01 R-hat target, so posterior intervals carry finite-chain error of order 0.1 SD; disclosed in the audited text. The best-fit chi2 table does not depend on the chains (G6F-01).")

    # ---------------- P4 GWOSC
    pj19, pj20 = e19["params_from_pinned_json"], e20["params_from_pinned_json"]
    add("G6G-01", "P4 GWOSC event parameters", "VERIFIED_PASS",
        "Templates use the catalog remnants of GW190519_153544 (GWTC-2.1) and GW200208_222617 (GWTC-3)",
        f"detector masses {e19['audited_detector_mass']}, {e20['audited_detector_mass']}; spins 0.82 (declared benchmark), 0.83",
        f"pinned JSON = catalog tables: GW190519 M_f {pj19['final_mass']}, z {pj19['redshift']}, chi_f {pj19['final_spin_pe_preferred']} [{pj19['final_spin_interval'][0]:.2f}, {pj19['final_spin_interval'][1]:.2f}]; "
        f"GW200208 M_f {pj20['final_mass']}, z {pj20['redshift']}, chi_f {pj20['final_spin_pe_preferred']} [{pj20['final_spin_interval'][0]:.2f}, {pj20['final_spin_interval'][1]:.2f}]; "
        f"detector masses {e19['detector_mass']:.2f}, {e20['detector_mass']:.2f}",
        "p4_gwosc_results.json",
        "Checked against GWTC-2.1 Table VIII and GWTC-3 Table IV. GWTC-3 flags GW200208_222617 as multimodal with network SNR 7.4, so its medians are a weak template anchor.")
    add("G6G-02", "P4 GWOSC echo delays", "VERIFIED_PASS",
        "First-arrival delays 0.7305 s and 0.5159 s for a wall one Planck proper length outside the horizon",
        f"{e19['audited_delay_s']:.6f} s, {e20['audited_delay_s']:.6f} s",
        f"{e19['delay']['delay_rstar0_s']:.6f} s, {e20['delay']['delay_rstar0_s']:.6f} s from an independent Kerr tortoise integration",
        "p4_gwosc_results.json", "Spin-control delays (0.79, 0.57, 0.97) also reproduced to < 1e-11 s.")
    q = p4["qnm_220"]
    add("G6G-03", "P4 GWOSC ringdown frequency and delay convention", "MINOR",
        "Ringdown frequencies 133.30 Hz and 193.06 Hz",
        f"{e19['audited_f220_hz']:.2f} Hz, {e20['audited_f220_hz']:.2f} Hz (Berti-Cardoso-Will fit)",
        f"Leaver continued fraction: {e19['f220_leaver_hz']:.2f} Hz, {e20['f220_leaver_hz']:.2f} Hz (fit {100 * e19['f220_bcw_vs_leaver_rel']:+.2f}%, {100 * e20['f220_bcw_vs_leaver_rel']:+.2f}%); "
        f"fit error {100 * q['0.57']['bcw_rel_err']:+.2f}% at a = 0.57 and {100 * q['0.97']['bcw_rel_err']:+.2f}% at a = 0.97; "
        f"delay measured from the photon orbit instead of r* = 0 is shorter by {1e3 * (e19['delay']['delay_rstar0_s'] - e19['delay']['delay_from_photon_orbit_s']):.1f} ms and "
        f"{1e3 * (e20['delay']['delay_rstar0_s'] - e20['delay']['delay_from_photon_orbit_s']):.1f} ms",
        "p4_gwosc_results.json",
        "Both are unstated conventions; the offsets are inside the +-98.7 / +-72.9 ms search windows, so they move but do not invalidate the window placement. Template spectral peak M omega 0.606 / 0.614 vs Leaver 0.600 / 0.607.")
    mf19, mf20 = e19["independent_matched_filter"], e20["independent_matched_filter"]
    add("G6G-04", "P4 GWOSC nominal echo p-values", "MAJOR",
        "Both events 'showed no significant first-echo excess'; nominal off-source p = 0.151 and 0.945",
        f"p = {mf19['audited_p']:.3f} (GW190519), {mf20['audited_p']:.3f} (GW200208), 72 off-source windows",
        f"independent matched filter (4 s Welch PSD): p = {mf19['p_value']:.3f} and {mf20['p_value']:.3f}; over 16 analysis variants p ranges "
        f"{e19['p_range_over_grid'][0]:.3f}-{e19['p_range_over_grid'][1]:.3f} (GW190519) and {e20['p_range_over_grid'][0]:.3f}-{e20['p_range_over_grid'][1]:.3f} (GW200208); "
        f"near-merger control windows reach p = {min(mf19['near_merger_control_p']):.3f} and {min(mf20['near_merger_control_p']):.3f}",
        "p4_gwosc_results.json",
        "The audited GW190519 value lies outside every variant of an independent implementation, and the result moves across 0.05 with the PSD segment length. "
        "Off-source windows far from the merger do not calibrate the near-merger region. 'No significant excess' is not established as a calibrated statement; injection recovery (90.3% / 88.9%) was not audited.")
    add("G6G-05", "P4 GWOSC 'verified' wording and detector timing", "MINOR",
        "Two events 'passed the waveform grid control'; verified echo replay",
        "grid overlaps > 0.99999999; SHA-pinned inputs",
        "'verified' covers grid convergence and input pinning only; one common time offset is applied to H1 and L1, ignoring up to 10 ms of inter-site delay (about one damping time, 9.6 / 6.8 ms)",
        "p4_gwosc_results.json", "Wording and a sensitivity loss, not a false-positive mechanism.")

    # ---------------- P5 Lean and tests
    add("G6L-01", "P5 audited Lean file", "VERIFIED_PASS",
        "Lean 4.36.0 compiles with zero warnings and no placeholders; dependencies confined to standard axioms",
        "4 theorems (radial orders, saddle equivalence, passive pole, thawing factorisation)",
        f"returncode {lean['baseline']['returncode']}, warnings {lean['baseline']['warnings']}, sorry {lean['baseline']['sorry']}; axioms standard only: {lean['axioms_standard_only']}; "
        f"{sum(1 for v in lean['mutations'].values() if not v['compiles'])}/{len(lean['mutations'])} statement mutations rejected; non-vacuity instances compile: {lean['nonvacuity_examples_compile']}",
        "p5_lean_tests_results.json", "Compiled offline in a temporary directory from the committed bytes.")
    add("G6L-02", "P5 audited Lean scope", "MINOR",
        "'The Lean file certifies the cleared-denominator radial, passive-pole, and thawing algebra'",
        "statements over Int / Nat",
        "saddle equivalence is a factor-60 identity over Int with no instance at the complex root; passive_pole proves (g_n gamma)^2 <= g_d^2 (gamma^2 + delta^2) for 0 <= g_n <= g_d, i.e. |R| <= 1, with no causality (gamma > 0) hypothesis; the thawing identity is a ring identity, and monotonicity on a, t > 0 is not stated",
        "p5_lean_tests_results.json", "Accurately described as algebra only in the audited text; the docstring 'causal' is not encoded.")
    jm = tests["json_mutations"]
    add("G6T-01", "P5 audited tests re-read stored results", "MAJOR",
        "The offline suite (12 tests) verifies the Gate 5/6 results",
        f"baseline: {tests['baseline_full_suite']['summary']}",
        f"{len(tests['mutations_that_still_pass'])}/{len(jm)} JSON mutations still pass: Lambda chi2 + 100 applied consistently, tilted-rule Re set to 0.06 with its flag kept, "
        "GW190519 p set to 0.001 with grid match 0.981; only 'thawing worse than Lambda' is caught",
        "p5_lean_tests_results.json",
        "No Gate 6 chi2, SU(2) spectral value or GW p-value is recomputed by the suite; the R-hat bound 1.08 sits just above the observed 1.072. The suite cannot be cited as verification of these numbers.")
    add("G6T-02", "P5 audited deliverable hygiene", "VERIFIED_PASS",
        "Both PDFs embed only ArialMT and Arial-BoldMT; zero occurrences of the prohibited token",
        "audited test uses a case-sensitive byte match",
        f"case-insensitive scan of {p6['n_files']} committed files: {p6['token_hits_case_insensitive_total']} hits; PDF fonts Arial only: {p6['pdf_fonts_arial_only']}; "
        f"strict JSON: {p6['strict_json_all']}; decisions.tsv duplicate rows: {p6['decisions_duplicate_rows']}",
        "p6_hygiene_results.json", "The case-sensitive test is a latent weakness only; nothing is currently missed.")

    counts = {s: sum(1 for f in F if f["severity"] == s) for s in SEVERITIES}
    out = {
        "audit": "Wave 15 Track 15A sub-audit of Wave 14 Gates 5a and 6",
        "audited_commit": "90ccf207dba76260721ac9f98326e2b9e073a5d5",
        "gate0_commit": "2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd",
        "base_commit": "35f67a9beda43ede9f3e26620517ffbb4a975e1b",
        "remote_gpu_usd": 0,
        "severity_counts": counts,
        "release_blockers": [
            "G6G-04: the GW190519 / GW200208 nominal echo p-values and the headline 'no significant first-echo excess' are not reproduced by an independent filter and are not calibrated near the merger",
            "G6T-01: the audited test suite must not be cited as verification of the Gate 6 chi2 table, the SU(2) spectral values or the GW p-values",
        ],
        "fix_before_reuse": [
            "G5A-05: restate the SU(2) agreement as complex (Re -0.10 SE, Im -0.65 SE, complex relative error 1.4e-4) and make the pass flag test both parts",
            "G5A-06: drop the HMC 2% pass/miss statements or replace them with SE-based comparisons",
            "G6F-04: reuse Gate 6 posterior intervals only with the R-hat > 1.01 caveat",
        ],
        "recommendation": {"gate_5a": "HOLD", "gate_6_cosmology_chi2_table": "reproduced", "gate_6_gw_echo_p_values": "not certified"},
        "findings": F,
    }
    OUT.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(counts)
    for f in F:
        print(f["id"], f["severity"], "|", f["probe"])


if __name__ == "__main__":
    main()
