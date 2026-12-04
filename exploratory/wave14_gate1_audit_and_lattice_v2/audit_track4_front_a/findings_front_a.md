# Wave 14 Gate 1: Cross-Family Sub-Audit of Wave 13 Track 4, Front A

**Audited work:** commit `a0a5f68`, branch `research/wave13-track4-live-observational-tests-2026-12-02`, folder `exploratory/wave13_track4_live_observational_tests/`, report Section 2 (Front A). The archived copy in the shared scratch area is byte-identical to the commit (`cmp` on all six files).
**Auditor:** Anthropic model family (cross-family with respect to the Gemini authors). The audit is read-only: the audited files were extracted with `git archive` into a private temporary directory, and only the Gate 0 loader was swapped for the hardened Wave 14 loader.
**Code references:** `FA:<line>` means `front_a_kerr_teukolsky_gwosc.py:<line>`, `T4T:<line>` means `test_wave13_track4.py:<line>`, and `R:<line>` means `report.md:<line>`, all at `a0a5f68`. `P:<key>` is a key in `probes_front_a_results.json`.
**Compute:** local CPU only. Total wall clock was about 10 min: one full re-run of the audited script (85 s), four probe runs of 70-96 s each including a determinism re-run (byte-identical), and the test suite (17 s).

## Summary table

| ID | Severity | Finding | Evidence (probe number) |
| :-- | :-- | :-- | :-- |
| T4A-M1 | MAJOR | The echo calibration slope (expected echo SNR per unit `|R_B|`) sets every `|R_B|` and `kappa_B` bound, and nothing independently validates it. The injection controls are circular: they are normalized with the same slope, PSD and template. | Noiseless ratio 1.0000078 is unchanged when the slope is scaled by 0.5, 2 or 3.7. Echo amplitude per unit `R_B` changes by 1.31x/1.36x/1.82x for a pure-220 primary versus the PDE pulse. The pre-peak template accounts for 9-32 % of the primary SNR. The "bright" injections need `R_B` = 2.05/2.17/8.48. |
| T4A-M2 | MAJOR | "`|R_B| >= 0.65` ruled out" and `kappa_B < 4.60` only exclude unphysical reflectivities (peak `|R(2 Omega_H)|` > 1). In the passive domain the data carry no information. The "Phys <= 1" column is not a physical prior and is dominated by its prior for GW190517. | Implied peak `|R|` at the bound is 4.43/3.85/1.92. Combined likelihood ratio L(`kappa`=1)/L(0) = 1.38. GW190517 "Phys" UL is 0.948, against 0.900 for a flat likelihood. The `kappa` UL is 1.88 with a [0,2] prior and 4.30 with [0,5]. |
| T4A-M3 | MAJOR | "Boltzmann loop gain stays below 1" is a frequency-grid artifact. At `omega = 2 Omega_H` the loop gain is exactly 1, so the stability is marginal, not strict. | Loop gain at the threshold is 0.99999999/0.99999999/0.99999994 with `R_B` = 1. The reported 0.9938/0.9995/0.9965 come from grid offsets of 4.2e-4/3.6e-5/2.0e-4. The Schwarzschild 0.4705 equals `exp(-0.06*4*pi)`, the grid floor. |
| T4A-M4 | MAJOR | The Front A tests mostly re-read stored flags. Their tolerances would let the extraction floor (m2) and the mixing error (m1) through. | 21 of 27 Front A asserts read JSON. The 6 live asserts are smoke tests and an identity. QNM tolerance is 2 %; mixing is only bounded below (> 0.04). `|dt_HL| <= 10.2` is enforced by the search window. |
| T4A-m1 | MINOR | The "l=3/l=2 mixing" values 5.46/5.69/8.17 % are not spheroidal mixing coefficients. The true values are 6.90/7.45/10.57 %, and the audited PDE reproduces them. | `|b3/b2|` from an independent spectral solve: 0.069018/0.074471/0.105733. PDE joint pencil: 0.069016/0.074469/0.105716. Reported/true = 0.79/0.76/0.77. |
| T4A-m2 | MINOR | The "Rel. Err vs Leaver 0.6-1.1 %" is an extraction floor, not solver accuracy. The same PDE output gives errors of 3e-6 to 1.7e-5. | Late-window pencil errors: 3.0e-6/3.4e-6/1.7e-5. The audited floor is flat in `drs`: 0.630/0.642/0.629 %. Reported imaginary-part errors are 3.0/3.0/1.7 %. |
| T4A-m3 | MINOR | The whitening check (off-source RMS close to `sqrt 2`) is in-sample and holds largely by construction. Out-of-sample (on-source) `|Z|^2` is inflated 8-10 % relative to the background. | 21 Welch segments (11+10), `nu_eff` = 39.9. A Gaussian Monte Carlo of the identical procedure gives an in-sample RMS of 1.377-1.400 and 1.434-1.469 in the excluded on-source interval. |
| T4A-m4 | MINOR | The time-slide p-values and the Fisher p = 0.506 are not reproducible, because the seed uses Python's per-process `hash()`. | Seed is 135477 under PYTHONHASHSEED=1 and 132871 under 2. Over 200 seeds, GW190517 p ranges 0.025-0.133 and Fisher p ranges 0.246-0.593. A full re-run gave p = 0.809/1.000/0.066. |
| T4A-m5 | MINOR | "Physically valid H1-L1 delays `|dt_HL| <= 10 ms`" holds by construction, and the "coherent" primary SNR is phase-maximized. | The L1 peak is searched only within +/-10.2 ms of H1 (FA:1157). `|coh|` = `w_H|z_H| + w_L|z_L|` matches to 1e-15. |
| T4A-V1 | VERIFIED_PASS | The (2+1)D BL Teukolsky operator, the `e^{i m phi}` convention, the spin terms, the Gauss-Jacobi factors `alpha = |m+s|`, `beta = |m-s|`, the eigenvalues `(l-s)(l+s+1)` and the horizon BC all match Teukolsky (1973) exactly. | Sympy radial operator: relative error at most 6.4e-16 (a wrong-W control gives 0.36-0.91). `c_t` and `sigma` agree to 3e-16. Correlation of the Goldberg sYlm with the audited basis is 1-1e-16. |
| T4A-V2 | VERIFIED_PASS | The PDE's QNMs and Kerr spheroidal mixing are physically right to about 1e-5. The independent Leaver solver matches the Berti-Cardoso-Will values. | Independent Leaver equals the audited Wave 12 Leaver to 1.3e-14 and Berti to at most 6.7e-7. PDE l3/l2 ratio at `omega_220` matches `b3/b2` in phase to 1.5e-6/2.2e-5/7.2e-5 rad. |
| T4A-V3 | VERIFIED_PASS | The s=0 energy/flux balance converges at O(`drs^2`). The Robin-wall echo scales linearly in `r_robin`, and the 0.8 % excess (1.8145 vs 1.8000) comes from a mismatched baseline. | Observed orders 1.98/1.98. The live re-run reproduces 3.4875e-4 exactly. With a Robin r=0 baseline the ratio is 1.8020, proportional to within 0.11 % over `r` = 0.25-0.90. |
| T4A-V4 | VERIFIED_PASS | The injection matched filter is linear, and the noisy SNR-8 recovery of 5.62 at GW150914 is a noise realization. | Noise phasor at the injection sample is -2.514+0.874i, so `|8 + z_n|` = 5.555. At 20 other off-source sites the recovery is 7.91 +/- 0.76 (GW150914), 8.39 +/- 0.72 and 7.71 +/- 1.24. |
| T4A-V5 | VERIFIED_PASS | The Fisher arithmetic and the Rice combined bounds reproduce exactly. Given the slope, the Rice limit applied to the window maximum is conservative. | chi2_6 = 5.2963, p = 0.50642. `r0` = 0.642518, `kappa` = 4.595859. Coverage Monte Carlo gives 0.92-1.00 against a 0.90 target. |
| T4A-V6 | VERIFIED_PASS | All three primary ringdown detections are significant against an off-source background of the identical maximized statistic. | 191 off-source anchors; background maxima 5.36/4.25/4.99 against observed 15.83/12.70/5.65, so p < 0.0052 for each. |

**Severity counts:** CRITICAL 0, MAJOR 4, MINOR 5, VERIFIED_PASS 6.

**Bottom line.** The numerics of the (2+1)D Kerr Teukolsky engine are better than the report says: the operator is exact and the QNMs and spheroidal mixing are right to about 1e-5. The *reported diagnostics* misstate this, giving a 0.6-1.1 % QNM "error" and 21-24 % low "mixing". On the GWOSC side, the data handling (PSD, matched filter, injections, Fisher combination) is mechanically sound and every number reproduces. However, the headline bound `|R_B| < 0.643` / `kappa_B < 4.60` only excludes reflectivities that are unphysical anyway (`|R| > 1`), and it rests on an echo-SNR calibration that no test validates. The stability statement "loop gain < 1" is a grid artifact; the exact value is 1. None of these issues creates a false detection. The null result ("consistent with GR plus Gaussian noise") survives every probe.

---

## T4A-M1 (MAJOR): The echo calibration slope is unvalidated, and the injection "positive controls" cannot test it

**Claim (R:68, R:74):** "5 synthetic coherent echo injections (including a bright `SNR = 8` positive control)"; Table A2 "Bright SNR=8 Inj. Ratio (Noiseless / Noisy SNR) `1.0000` / `5.62`".

**Code:** The slope is computed as `slope_z_per_rb = snr_qnm_coh * alpha_echo1_amp_per_RB_2plus1d * spectral_overlap_factor * train_boost` (FA:1253). The injection amplitude is `amp_strain = snr_target / sig_net_boltz` with `rb_inj = snr_target/slope` (FA:1292-1295). The recovered value is `rb_rec = z/slope`, and `noiseless_recovery_ratio = z_clean/snr_target` (FA:1318).

**Probe (`P:B_gwosc.events.*.injections`, `inject()`):**
- The noiseless coherent output is `amp * sigma_net = snr_target`, an algebraic identity. Scaling the slope by 0.5, 2 or 3.7 leaves the noiseless ratio at exactly 1.0000078 (GW150914), 0.9999961 (GW190521) and 1.0009966 (GW190517). The recovered/injected `R_B` ratio is identical in each case. The control therefore tests the plumbing (template equals injection, same PSD) and *cannot* detect an error in the slope. The slope is the only link between SNR and `|R_B|` in every upper limit.
- The slope is a model quantity with factor-level uncertainty:
  - `alpha_echo1_amp_per_RB` uses `E_echo1/E_QNM` from the PDE pulse (FA:711-740), which depends on the initial data (a Gaussian with `sigma = 2.5 M` and a complex carrier, FA:363). Replacing the primary with a pure 220 damped sinusoid changes the Parseval echo-1 energy ratio from 1.068e-3 to 1.846e-3 (GW150914), 1.293e-3 to 2.395e-3 (GW190521) and 2.325e-3 to 7.682e-3 (GW190517). That is a factor of 1.31x/1.36x/1.82x in the echo amplitude per unit `R_B` (`P:...echo_energy_initial_data_dependence`).
  - The PDE time-domain and frequency-domain echo energies disagree by 1.05-1.12x in amplitude (Table A1 PDE/FD column, R:62-64: 1.243/1.258/1.108 in energy).
  - The measured primary SNR (`snr_qnm_coh`) comes from a template that extends 10.8/36.4/12.7 ms *before* its peak (the PDE prompt burst). Truncating the template to post-peak only lowers the coherent SNR to 13.56/8.57/5.15, which is 0.86/0.68/0.91 of 15.83/12.70/5.65 (`P:...primary_snr_postpeak`).
- The "bright" control requires `R_B(omega_220)` = 2.046/2.170/8.484 (from the JSON `R_B_injected`). That reflectivity is unphysical: dividing by the Wave 12 `R_B(omega_220)` = 0.1450/0.1668/0.3342, the peak `|R(2 Omega_H)|` would be 14.1/13.0/25.4. The four injections in the physically motivated range `R_B` in {0.15, ..., 0.85} are never recovered above BG95 (all `exceeds_bg_95pct: false`).

**Verdict:** As a test of the matched-filter pipeline, the injection result is fine (see V4). As evidence for the `|R_B|` calibration it holds by construction, and the calibration itself carries a model uncertainty of roughly x1.3 to x1.8 that no probe constrains. Every `|R_B|` and `kappa_B` number in Table A2 and the executive summary inherits this. The bounds are not false, but they rest on unverified modeling. **MAJOR.**

## T4A-M2 (MAJOR): The "ruled-out" reflectivity region is unphysical, and the "Phys <= 1" column is mislabeled

**Claim (R:15, R:79):** "Universal Boltzmann-profile `|R_B| >= 0.65` ruled out at 90% CL ... Wave 12 Boltzmann multiplier `kappa_B < 4.60`"; Table A2 column "90% CL `|R_B|` Unbounded (Phys <= 1)".

**Code:** The wall law is `R_wall = r0_scale * (-exp(-|omega - 2 Omega_H|/(2 T_H)))` (FA:533), whose peak sits at `omega = 2 Omega_H`. The combined `r0` likelihood uses `mu = slope * r0` (FA:1476), where `slope` is the SNR per unit `|R_B(omega_220)|`. So `r0` is a universal `|R(omega_220)|`, and the implied peak is `r0 / R_B^Wave12(omega_220)`. The `kappa` likelihood uses `mu = slope * R_B^Wave12 * kappa` (FA:1474), so the peak is `kappa`. The priors are flat, with `r0` in [0,4] (FA:1468) and `kappa` in [0,20] (FA:1466). The per-event "Phys <= 1" column uses the prior `|R_B(omega_220)|` <= 1 (FA:1088), and the "Unbounded" column uses [0,6] (FA:1087).

**Probe (`P:B_gwosc.combined`, `P:B_gwosc.events.*.upper_limits`):**
- At the reported bound `r0 = 0.6425`, the implied peak reflectivity `|R(2 Omega_H)|` is 4.43 (GW150914), 3.85 (GW190521) and 1.92 (GW190517). `kappa_B = 4.60` means a peak `|R|` of 4.60. Every excluded configuration therefore has `|R| > 1` somewhere. Such a wall is not passive, and by the report's own ergoregion argument (`|R| = 1.15` "blows up") it is excluded anyway.
- In the passive domain `kappa <= 1`, the combined likelihood ratio L(`kappa`=1)/L(`kappa`=0) is 1.38, and the per-event values are 1.11/1.00/1.24. The data cannot distinguish the maximal passive Boltzmann wall from no echo at all. This is consistent with the predicted Wave 12 echo SNRs of 0.567/0.615/0.315.
- The "Phys <= 1" prior caps `|R_B(omega_220)|` at 1, but the passive cap for a Boltzmann profile is `R_B^Wave12(omega_220)` = 0.145/0.167/0.334. For GW190517 (slope 0.943 per unit `R_B`) the reported 0.948 is essentially the prior: a flat likelihood would give 0.900.
- The bounds depend on the prior and the method: `kappa` gives 1.88 with a [0,2] prior and 4.30 with [0,5] (4.60 at 10-40); `r0` is stable at 0.642-0.643. The CLs alternative gives `r0 < 0.555` and `kappa < 3.52`.

**Verdict:** The numbers reproduce exactly (V5). The "ruled out" statement is true but has no physical content, and calling the column "Phys" is wrong. The report's own caveat that Wave 12 echoes are unexcluded is correct and should be the headline. **MAJOR** (materially overstated).

## T4A-M3 (MAJOR): "Boltzmann loop gain < 1" is a grid artifact; the exact supremum is 1

**Claim (R:46, R:62-64):** "the round-trip cavity gain `max_omega |R_B(omega) R_BH(omega)|` stays below 1 at all three target spins"; Table A1 "`0.9938` vs `1.0011`", "`0.9995` vs `1.0018`", "`0.9965` vs `1.0189`", and Schwarzschild "`0.4705` vs `1.0000`".

**Code:** The loop gain is a maximum over a 457-point grid, `w_sn = linspace(0.06, 1.20, 457)` (FA:616, 625), and the stability flag is set by `boltzmann_stable = max_loop_boltz < 1.0` (FA:779).

**Probe (`P:A_loop_gain`, audited Sasaki-Nakamura solver):** At `omega = 2 Omega_H` the Boltzmann law gives `R_B = 1` exactly, and `|R_BH| = 1` because the horizon flux vanishes at the superradiant threshold. The audited SN solver returns `|R_BH(2 Omega_H)|` = 0.9999999936/0.9999999901/0.9999999444, so the loop gain at the threshold is 1.0000000 to 6e-8. On an 81-point fine grid (+/-0.02 around the threshold) the maximum sits exactly at the threshold, with offset 0.0. The reported margins are set by the distance from the nearest grid point to the threshold: +4.2e-4, -3.6e-5 and -2.0e-4. For Schwarzschild, `R_B(omega) = exp(-4 pi omega)` → 1 as `omega` → 0, and the reported 0.4705 equals `exp(-0.06*4*pi)` = 0.47049, the grid floor. At `omega = 0.02` the loop gain is already 0.778.

**Verdict:** The claim is false as a strict inequality: the cavity with a Boltzmann wall is *marginally* stable, with loop gain exactly 1 at `omega = m Omega_H`. The quoted sub-unity margins, and the `boltzmann_stable` test that rests on them (T4T:66), depend on grid sampling. The qualitative contrast with the mirror (`|R_BH| > 1` below threshold) is fine. **MAJOR** (the claim rests on unconverged numerics).

## T4A-M4 (MAJOR): The Front A tests are predominantly tautological

**Claim (R:259, Attention):** "expanded `test_wave13_track4.py` to test (2+1)D s=-2 evolution, matched filtering, cosmology likelihood evaluation, and report-to-JSON consistency".

**Probe (`P:C_tests`, AST classification of `test_front_a_2plus1d_pde_controls_and_live_gwosc_results`, T4T:40-108):** 21 asserts read stored JSON values or flags: `boltzmann_stable`, `neg_control_blowup`, `exceeds_bg_95pct`, `noiseless_recovery_ratio`, `qnm_rel_err < 0.02`, `mode_mix > 0.04`, `|dt_HL| <= 10.2`, and the RMS range. Six asserts are live, and they only check finiteness, an s=0 energy residual below 1e-3, and a matched-filter self-recovery that holds by construction (template equals signal, flat PSD). In detail:
- `qnm_rel_err < 0.02` (T4T:64) passes the 0.64-1.15 % extraction floor (m2).
- `mode_mix > 0.04` (T4T:65) passes values that are 21-24 % below the true coefficient (m1).
- `|dt_HL| <= 10.2` (T4T:75) cannot fail, because the L1 search window is +/-10.2 ms (FA:1157).
- `noiseless_recovery_ratio ~ 1` (T4T:80) is an identity (M1).
- `boltzmann_stable` (T4T:66) is grid-dependent (M3).
- Nothing tests the slope, the p-values, the upper limits or the PSD out of sample.

**Verdict:** A verification chain with these gaps could let a false Front A result through. **MAJOR.** `test_front_a.py` in this folder adds live recomputations for each of these points.

## T4A-m1 (MINOR): The reported "l=3/l=2 mixing" is a window-max ratio, not the spheroidal coefficient

**Claim (R:42, Table A1):** "dynamically generating physical Kerr spheroidal mode mixing (l = 2 <-> l = 3, 4, ...)"; "Primary l=3/l=2 Mix" = 5.46 %, 5.69 %, 8.17 % (Schwarzschild 0.00 %).

**Code:** `mode_mix_32 = max|wf_l3[68..114 M]| / max|wf_l2[68..114 M]|` (FA:597).

**Probe (`P:A_operator_qnm_mixing.A3`, `.A4`):**
- An independent spin-weighted spheroidal eigenproblem in a Goldberg sYlm basis (`l` <= 18), evaluated at the independent Leaver `a*omega_220`, gives `|b3/b2|` = 0.069018 (`chi` 0.686), 0.074471 (0.72) and 0.105733 (0.87). The corresponding phases are -0.15335/-0.14661/-0.10696 rad, and `|b4/b2|` = 0.0037/0.0043/0.0086.
- A joint two-channel matrix pencil on the *audited PDE's own* l=2 and l=3 projections (window [85,125] M, order 10) isolates the 220 component. It gives a ratio of 0.069016/0.074469/0.105716, with phase differences from `b3/b2` of 1.5e-6/2.2e-5/7.2e-5 rad.
- The reported numbers are 0.79/0.76/0.77 of the true coefficient. The window maximum mixes the 220 spheroidal component with the separately excited 320 mode (`M omega_320` = 0.7535-0.0847i at `chi` = 0.686), and the ratio depends on the initial data.
- The Schwarzschild "control" of 2.4e-14 is zero by construction, since every coupling term is proportional to `a`, so it cannot fail.

**Verdict:** The physics in the engine is right (see V2), but the tabulated "mixing" numbers are wrong as labeled; the correct values are 6.90 %, 7.45 % and 10.57 %. No downstream number uses them. **MINOR.**

## T4A-m2 (MINOR): "Rel. Err vs Leaver 0.6-1.1 %" is an extraction floor

**Claim (Table A1, R:52-53):** `(2+1)D M omega_220` = 0.52887-0.08378i (0.6421 %), 0.54424-0.08243i (0.6306 %), 0.64760-0.06798i (1.1458 %).

**Code:** An order-6 matrix pencil on the early window [68,114] M (FA:592-593, FA:149-170).

**Probe (`P:A3`, `P:A4`, `P:A5`):**
- The independent Leaver values are 0.526507-0.081305i, 0.541794-0.079991i and 0.640310-0.069150i. They equal the audited Wave 12 Leaver to 1e-14 and are anchored to Berti-Cardoso-Will at `chi` = 0, 0.9 and 0.99 (differences 4.5e-7, 3.6e-7, 6.7e-7).
- The reported 2+1D values have imaginary-part errors of 3.04 %, 3.05 % and 1.69 %.
- Re-running the audited PDE with identical settings and extracting with an order-10 pencil on [85,125] M gives relative errors of 3.0e-6, 3.4e-6 and 1.7e-5. The audited extraction on the same output still gives 0.642 %.
- Across `drs` = 0.32/0.22/0.16 the audited extraction gives 0.630/0.642/0.629 % (flat), while the late extraction gives 3.4e-6/3.0e-6/3.0e-6. The JSON's own "radial convergence" rows (0.731/0.723/0.730 %) and "angular" rows (0.823 % identical) are flat for the same reason.

**Verdict:** The quoted accuracy understates the solver by more than two orders of magnitude and does not converge with resolution, because it measures the fit, not the PDE. **MINOR** (presentation; no conclusion depends on it).

## T4A-m3 (MINOR): The whitening RMS check is in-sample, and on-source `|Z|^2` is inflated relative to background

**Claim (R:68):** "Welch PSD estimation (`2 s` Hann segments, 50% overlap, excluding a +/-2 s guard around `t_c`) ... off-source whitened complex matched-filter RMS matches the ideal Gaussian sqrt(2) = 1.414 within `0.1%-2.6%` on every detector (`1.378-1.415`)"; docstring "exact unit-variance noise whitening" (FA:18).

**Code:** `estimate_offsource_psd` (FA:923-940) averages Welch estimates over [1 s, t_c - 2 s] and [t_c + 4 s, end - 1 s]; the comment "Equal-length segments" (FA:939) is inaccurate (12.4 s vs 11.6 s). The RMS test region is `|t| in [4, 13] s` (FA:1176).

**Probe (`P:B_gwosc.events.*.whitening`):**
- **Segments and dof.** There are 11 + 10 = 21 averaged 2 s Hann segments. The exclusion window is [-2.0, +4.0] s, which is asymmetric, not +/-2 s. The lag-1 periodogram correlation for 50 %-overlap periodic Hann windows is 0.0278, giving `nu_eff` = 20.9 + 19.0, or 39.9 combined. From this, `E[1/P_hat]` bias is `nu/(nu-2)` = 1.053, and out-of-sample `|Z|^2` inflation is `nu/(nu-4)` = 1.111.
- **Leakage.** On-source data do not leak into the PSD. The longest template support (GW190521, +2.15 s after echo 1 at <= 1.22 s) ends at +3.37 s, inside the +4 s exclusion.
- **In-sample test.** The whole `|t| in [4,13] s` test region lies inside the PSD training data (`offsource_test_region_inside_psd_training_data: true`). An 8-realization colored Gaussian Monte Carlo of the identical procedure gives an in-sample RMS of 1.395 +/- 0.005, 1.380 +/- 0.017 and 1.400 +/- 0.008. The reported 1.378-1.415 is therefore what the procedure yields on ideal noise: the test is largely by construction and cannot detect a misestimated PSD.
- **Out of sample.** With the code's PSD, the Monte Carlo RMS inside the excluded on-source interval is 1.461/1.434/1.469, so on-source `|Z|^2` is inflated by a factor of 1.097/1.080/1.101 relative to the in-sample time-slide background. With a single-side PSD, the real-data out-of-sample RMS is 1.449-1.656.
- **Gaussianity.** The real data do pass Gaussianity diagnostics. The in-band variance of `ln(P_left/P_right)` is 0.189-0.217, against 0.211 predicted. The in-sample tail fractions are 0.75-1.17 % for `lnL > 4.6` (1.00 % expected) and 0.05-0.15 % for `lnL > 6.9` (0.10 % expected).

**Verdict:** The PSD and matched filter are correctly normalized (`E|Z|^2 = 2` in sample), but the cited check is weak. The on-source/background asymmetry biases p-values low and upper limits high. Both directions are harmless for a null result. **MINOR.**

## T4A-m4 (MINOR): Time-slide p-values (and the Fisher p = 0.506) are not reproducible

**Claim (R:15, R:78):** "0 echo detections (Fisher combined p = 0.506 vs 240 time slides)"; per-event p = 0.751, 0.988, 0.095.

**Code:** `rng = np.random.default_rng(seed=130400 + abs(hash(ev_name)) % 10000)` (FA:1264). Python randomizes string hashing per process.

**Probe (`P:C_tests`, `P:B_gwosc.events.*.time_slides_seed_dependence`):**
- The seed for "GW150914" is 135477 under PYTHONHASHSEED=1 and 132871 under PYTHONHASHSEED=2.
- A full re-run of the audited script in this session gave p = 0.809/1.000/0.066, which corresponds to a Fisher p of about 0.44.
- Over 200 seeds drawn from the code's own seed space (with an exact replica of the slide loop), the p-value ranges are:
  - GW150914: [0.680, 0.830], 5-95 % [0.718, 0.809]
  - GW190521: [0.963, 1.000]
  - GW190517: [0.025, 0.133], 5-95 % [0.046, 0.108]
  - Fisher p: [0.246, 0.593], median 0.455
- The background reuses few independent windows: GW190521 has 50 independent 0.37 s windows per detector, and 4.9 % of its background windows have template support that reaches the Tukey taper or wraps around.
- Two templates are searched (Boltzmann and U_q) and only the Boltzmann p enters the Fisher combination. The smallest U_q p is 0.083, so no trials correction would change anything.

**Verdict:** The null conclusion is robust across seeds, but the quoted p-values cannot be reproduced. **MINOR** (provenance).

## T4A-m5 (MINOR): Primary "light-travel-valid `dt_HL`" holds by construction; the "coherent" SNR is phase-maximized

**Claim (R:68):** "All three astrophysical primary ringdowns are detected with physically valid H1-L1 light-travel delays (`|dt_HL| <= 10 ms`)".

**Code:** The L1 peak is restricted to +/-10.2 ms of the H1 peak (FA:1157). The H1-L1 phase is taken from the same two peaks (FA:1165), so `|z_coh| = w_H|z_H| + w_L|z_L|` (FA:1170).

**Probe (`P:...primary_detection_background`):** The identity reproduces 15.826961 to 1e-15. Because of the search window, `|dt_HL| <= 10.2 ms` cannot fail.

**Verdict:** The cited delay evidence holds by construction. The detections themselves are real (V6). **MINOR** (wording).

## T4A-V1 (VERIFIED_PASS): Operator, sign conventions, angular basis and horizon BC

**Claims (R:42, task item 1):** frame dragging `a^2 sin^2(theta) d_t^2`; the `4 M a m r / Delta` cross term; the spin term `-2s[M(r^2-a^2)/Delta - r - i a cos(theta)] d_t`; `e^{i m phi}`; Gauss-Jacobi `alpha = |m+s|`, `beta = |m-s|`; eigenvalues `(l-s)(l+s+1)`.

**Probe (`P:A_operator_qnm_mixing.A0`, `.A1`, `.A1b_radial_operator_sympy`):**
- **Time-derivative terms.** I transcribed Teukolsky (1973, eq. 4.7) multiplied by `Delta/(r^2+a^2)^2` with `d_phi` -> `+i m`. `sigma` (FA:238) matches to 1.1e-16, `c_t` (FA:240-243) matches to 3.3e-16 relative, and `ang_fac` = `Delta/R2^2` exactly.
- **Radial operator.** The audited operator `d_{r*}^2 + c_rs d_{r*} - v_r` was applied to an analytic test function and compared with a sympy evaluation of `(Delta/R2^2) Delta^{-s} d_r(Delta^{s+1} d_r(W u))/W - V_phi`. With `W = (r^2+a^2)^{3/2}` for s=-2 and `(r^2+a^2)^{-1/2}` for s=0, the maximum relative error is 2.6e-16 to 6.4e-16 at `chi` = 0, 0.686 and 0.87. The wrong-W controls give 0.36-0.91, so the test is discriminating.
- **Angular basis and eigenvalues.** The audited reduced basis times `(1+x)^2` correlates with the Goldberg `_{-2}Y_{l2}` at 1-1e-16 for l = 2..7, so `alpha = |m+s| = 0` at x=+1 and `beta = |m-s| = 4` at x=-1 are correct. The eigenvalues are 4, 10, 18, 28, as expected. The diagonal `<2|cos|2>` = 0.66667 = `-ms/(l(l+1))`.
- **Horizon BC.** The inner damping `i m Omega_H + 4 kappa_H` (FA:301) matches the s=-2 ingoing behaviour `Delta^2 e^{-i k r*}`.
- **Sign of the spin coupling.** The sign of `e^{i m phi}` and of the cos-theta spin term is confirmed dynamically by the prograde `Re omega` and by the *phase* of the PDE's l3/l2 ratio (V2).

**Verdict:** Exact. **VERIFIED_PASS.**

## T4A-V2 (VERIFIED_PASS): PDE QNMs and spheroidal mixing are physically right to about 1e-5

**Probe (`P:A2`, `P:A3`, `P:A4`):**
- The independent Leaver solver (radial continued fraction at depth 600, unchanged at 1200, coupled to a spectral angular eigenvalue rather than the audited angular continued fraction) reproduces Berti-Cardoso-Will to <= 6.7e-7 and the audited Wave 12 Leaver to <= 1.3e-14.
- Late-window extraction of the audited PDE output gives errors of 3.0e-6, 3.4e-6 and 1.7e-5 at `chi` = 0.686, 0.72 and 0.87, and 6.4e-7 at `chi` = 0.
- The PDE's 220 ratio l3/l2 matches the spheroidal `b3/b2` in magnitude to 1.9e-6, 2.8e-6 and 1.8e-5, and in phase to 1.5e-6, 2.2e-5 and 7.2e-5 rad.

**Verdict:** The (2+1)D engine correctly evolves Kerr spheroidal mixing. **VERIFIED_PASS.** It is the diagnostics that are misreported (m1, m2).

## T4A-V3 (VERIFIED_PASS): s=0 Killing energy/flux balance and Robin-wall echoes

**Claim (R:54-55):** residual "3.487e-4 -> 1.557e-4 -> 7.696e-5 ... Monotonic O(drs^2) convergence"; Robin ratio "1.8145 (target 1.8000) ... Linear scaling within < 1%".

**Probe (`P:A_s0_controls`):**
- **Energy balance.** The observed convergence orders are 1.984 and 1.978, and the live re-run at `drs` = 0.30 reproduces 3.4874507e-4 exactly. About 3.1 % of the energy leaves through the boundaries over the run.
- **Robin wall.** Echo 1 scales linearly in `r_robin`: the slope is 0.1698, the intercept -1.3e-4, and the deviation from proportionality is at most 0.11 % over `r` = 0.25/0.5/0.75/0.9. The 0.8 % excess in the reported 1.8145 comes from subtracting the `absorb` baseline instead of the Robin r=0 baseline; the two differ by 1.56e-3 in the echo-1 window. With the matched baseline the ratio is 1.8020.

**Verdict:** **VERIFIED_PASS.** This is a discrete-energy-identity check of the s=0 companion only, not of the s=-2 echo injection.

## T4A-V4 (VERIFIED_PASS): The injection pipeline is linear; 5.62 is a noise realization

**Probe (`P:B_gwosc.events.*.injections`):** At the GW150914 injection sample (`t_c` - 7.5 s), the noise-only coherent output is -2.514+0.874i. The recovered SNR is 1.85, 5.62 and 13.54 at targets 4, 8 and 16, against `|mu + z_n|` = 1.72, 5.56 and 13.51; the window maximum adds a little. SNR-8 injections at 20 other off-source sites recover:
- GW150914: 7.91 +/- 0.76 (min 6.24)
- GW190521: 8.39 +/- 0.72
- GW190517: 7.71 +/- 1.24

The reported 9.05 for GW190517 is likewise the noise phasor 0.733+0.777i added to the signal (`|mu + z_n|` = 8.78), plus the window maximum. In complex SNR, recovery scales exactly linearly with the injected amplitude; `|Z|` approaches linear scaling at high SNR.

**Verdict:** **VERIFIED_PASS** for the matched filter. This does not validate the calibration (M1).

## T4A-V5 (VERIFIED_PASS): Fisher combination, Rice bounds, and the conservativeness of Rice on the window maximum

**Probe (`P:B_gwosc.fisher`, `P:B_gwosc.combined`):**
- **Reproduction.** From the JSON p-values, chi2_6 = 5.29626 and p = 0.506415, matching the report. The event analysis replicates `z_on`, the slope and `snr_qnm_coh` to 1e-12. The combined Rice bounds recompute to `r0` = 0.6425184 and `kappa_B` = 4.5958589.
- **Trials factor and validity of the single-lag Rice.** The empirical p-values compare a window maximum against background window maxima, so look-elsewhere inside the window is accounted for. A single-lag Rice likelihood evaluated at the window maximum is not a correct likelihood. A coverage Monte Carlo under the model `max(|mu + n|, B_bg)`, using the audited background samples, gives:
  - combined `r0` (true values 0.3, 0.5, 0.7, 1.0): coverage 1.00, 1.00, 0.993, 0.949
  - `kappa` (1, 2.5, 4): coverage 1.00
  - GW150914 alone (0.3, 0.6, 1.0): coverage 1.00, 0.999, 0.919

All of these are at or above the 0.90 target, so the limits are conservative, as claimed at FA:1074.

**Verdict:** **VERIFIED_PASS**, conditional on the slope (M1) and noting that the excluded region is unphysical (M2).

## T4A-V6 (VERIFIED_PASS): Primary ringdown detections

**Probe (`P:...primary_detection_background`):** The identical statistic was evaluated at 191 off-source anchors 0.1 s apart (`|t|` >= 4 s): an H1 maximum within +/-45 ms, then an L1 maximum within +/-10.2 ms, then a phase-maximized sum.

| Event | Background median | 95 % | 99 % | Max | Observed |
| :-- | :-- | :-- | :-- | :-- | :-- |
| GW150914 | 3.36 | 4.49 | 4.88 | 5.36 | 15.83 |
| GW190521 | 2.65 | 3.91 | 4.10 | 4.25 | 12.70 |
| GW190517 | 3.38 | 4.42 | 4.80 | 4.99 | 5.65 |

Each event has empirical p < 1/192 = 0.0052.

**Verdict:** All 3 detections stand. GW190517 is the marginal one. **VERIFIED_PASS.**

---

## Honest Open Limits

1. **Superradiant amplitude.** I did not independently compute the superradiant amplification `max|R_BH|` (1.0011/1.0018/1.0189). The loop-gain probe (M3) uses the audited Wave 12 Sasaki-Nakamura solver, and only its threshold value (`|R_BH(m Omega_H)| = 1`, an exact identity) was checked.
2. **Physical adequacy of the echo model.** The audit covers internal consistency, numerics and statistics. I did not assess the physical adequacy of the echo model: the Boltzmann wall law, cavity transfer `T_BH^2 R_wall`, horizon-injected s=-2 echo 1, the empirical `sqrt(1 + 0.35 n)` broadening of echoes 2-3, and the use of the outgoing primary spectrum as the source of the ingoing flux. M1 quantifies only two sources of model dependence: initial data, and pre-peak template content.
3. **Coverage model.** The coverage Monte Carlo (V5) models the on-source maximum as `max(|mu + n|, B)`, with B drawn independently from the 240 audited background maxima. It ignores the correlation between the signal sample and the rest of the window, and the in-sample/out-of-sample PSD asymmetry (m3).
4. **Scope of the whitening Monte Carlo.** It used the H1 PSD of each event, 8 realizations and stationary Gaussian noise. It does not model glitches or line non-stationarity.
5. **Definition of post-peak SNR.** The probe zeroes the pre-peak half of the audited template. That is one of several reasonable definitions of "ringdown SNR", and I did not compare it with published ringdown SNRs.
6. **Independence of the Leaver solver.** It follows the same published Leaver (1985) recurrence as the audited Wave 12 solver. Its independence lies in the implementation, the spectral angular method and the anchoring to tabulated Berti-Cardoso-Will values.
7. **Parts not re-derived.** I did not independently re-derive the s=-2 horizon-injection echo runs (`evolve_horizon_echo_injection`) or the PDE/FD echo-1 energy disagreement (0.87-1.26 in energy); they were only reproduced. The U_q comb template and Fronts B/C, Lean and figures are out of scope.
8. **Resolution coverage.** The QNM verification (V2) covers `drs` 0.16-0.32 and `nth` = 10 at three spins. It is a linear-perturbation check of the Teukolsky solver on a fixed Kerr background. It is not evidence of gravitational consistency of any nonlinear regulator, and it does not compare distinct regulators.
9. **Bytecode during tests.** Running `test_front_a.py` without `PYTHONDONTWRITEBYTECODE=1` makes pytest write an assertion-rewrite `.pyc` into `__pycache__/`. The mandated environment avoids this.

## Reproduce

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
cd exploratory/wave14_gate1_audit_and_lattice_v2/audit_track4_front_a
python3 probes_front_a.py                                   # about 95 s; deterministic, byte-identical JSON on repeat
python3 -m pytest -p no:cacheprovider -q test_front_a.py    # 11 passed, 0 skipped, 0 warnings (also clean under -W error)
```
