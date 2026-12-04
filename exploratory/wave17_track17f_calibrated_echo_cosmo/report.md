# Wave 17 Track 17F: gate-matched calibrated echo search with long strain, and the A_L-robust phantom test

Label: **phenomenological**. Date 2026-12-03. Author model claude-opus-5.5 (effort xhigh); a cross-family audit
(gpt-6.2-sol) follows. Local CPU only, $0 remote spend, nothing pushed.

**Recommendation: PASS, with a HOLD on the GW190519_153544 echo leg.** Long strain was acquired, and the gate-matched, calibrated echo search is null: familywise P = 0.871 (GW150914) and 0.988 (GW190519_153544), combined 0.983, and no bank row is sensitive at alpha = 1. The A_L-free phantom test is calibrated under five independent likelihood combinations. Union3 shows an A_L-robust preference only through C4 (variant b). DES-SN5YR is undetermined at the 3 sigma line. Pantheon+ is falsified as registered but undetermined with 200,000 simulations.

## Verdicts

| Task | Verdict | Basis |
|---|---|---|
| Task 1: long strain | **PASS** | 4,096 s per detector for both events, sha256-pinned, validated against the GWOSC 32 s files and the 1 Hz data-quality masks |
| Task 2: gate-matched calibrated echo search | **PASS** (GW150914); **HOLD** for GW190519_153544 (floor reported) | Strain acquired; gate-matched, IMR-peak-referenced, calibrated familywise P with a Westfall-Young trials correction over the bank and alpha_50 / alpha_90 per row. GW150914 meets every PASS condition. For GW190519_153544, loud background transients put the registered one-row floor at 0.0044 > 0.0027 (the HOLD case, floor reported). No echo: P = 0.871 and 0.988, combined 0.983 |
| Task 3: A_L-robust phantom test | **PASS** | A_L free and profiled. Calibrated sup p (9 nulls x 20,000 simulations, plus a 200,000-simulation supplement) under five independent combinations: C2 PR4 lensing, C3 ACT + PR4 lensing, C4 variant (b), C5 CamSpec PR4, C6 ACT DR6. Registered decisions: Union3 preference (C4 only), DES-SN5YR undetermined, Pantheon+ falsified (undetermined with 200,000 simulations) |
| Task 4: falsifier dossier v2 and addenda | **PASS** | v2, v2.1 and v2.2 committed (D17, D21, D22) before any on-source echo statistic and before any cosmology fit to data in this track |

Severity tally: 0 CRITICAL, 5 MAJOR, 8 MINOR, 12 VERIFIED_PASS, 5 OPEN.

## Provenance and binding wording

* Branch `research/wave17-track17f-calibrated-echo-cosmo-2026-12-03` from clean `main` `35f67a9beda43ede9f3e26620517ffbb4a975e1b`; `git merge-base --is-ancestor c3c4dca HEAD` fails (D01). No code from `c3c4dca`, `a0a5f68` or `417c8be` was imported, copied or run.
* Pre-registration: `falsifier_dossier_v2.json` (sha256 `05cc5c99…`, D17), `falsifier_dossier_v2_1_addendum.json` (sha256 `5294eb00…`, 2026-12-03T14:01:44Z, D21; secondary transient-vetoed echo analysis) and `falsifier_dossier_v2_2_addendum.json` (sha256 `5886a4ae…`, 2026-12-03T14:12:35Z, D22; X17E relay). All three predate every on-source echo statistic and every cosmology fit to data in this track. The tests pin all three hashes.
* The 17E handoff `wall_principle_handoff.json` (sha256 `2443ada8…`, commit `37eb226`) was used for row classification only. The X17E wording (commit `7ad0669f…`) is folded in through the v2.2 addendum.
* Echo wording: no derived nonzero echo exists within the tested hypothesis class (17E; X17E). The claim is conditional: Paper II's projected self-energy Sigma_P has not been computed at a Kerr port. Every bank row is a conditional phenomenological injection; the classical matched-port null is theory-preferred. No growing-mode count is quoted as a property of either event: the critical spin lies inside GW190519_153544's 90% interval, and B -> -B swaps the counts.
* Cosmology wording: every phantom statement names its SN sample and its A_L treatment (A_L free, flat prior 0.6-1.8, profiled). The X16F companion test that uses no CMB at all is described as removing all CMB information; it is not rerun here.

## Task 1: long strain (PASS)

| Event | Files (4,096 s, 4 kHz) | Route | Validation | Coincident valid time |
|---|---|---|---|---|
| GW150914 | H1, L1, GPS 1126257415-1126261511 | Internet Archive captures of the GWOSC event-API files; payload SHA-1 equals each capture's CDX digest | Bit-identical to the GWOSC 32 s files over their overlap (offset 8,323,072 samples, 0 differing samples) | 4,096 s |
| GW190519_153544 | H1, L1, GPS 1242312704-1242316800 | GWOSC O3a bulk files served by OSDF caches (Amsterdam and Singapore, assembled from byte ranges); the GWOSC origin was unreachable | sha256-pinned; 1 Hz masks read from the same files | 2,903 s (L1 has no DATA for 2,181-2,273 s and after 3,688 s) |

The GWOSC python client, `gwpy` and direct GWOSC URLs all failed (4, 4 and every attempt respectively). The exact
errors are in `strain_acquisition.json`. The data-quality rule (D06) keeps a second only if DATA, CBC_CAT1, CBC_CAT2
and NO_CBC_HW_INJ are set in both detectors. No raw strain is committed; the files live in the scratch cache with
their URLs and sha256 in `data_manifest.json`.

## Task 2: gate-matched, IMR-peak-referenced calibrated echo search (PASS; GW190519_153544 on HOLD)

### Design (registered in dossier v2 and v2.1 before the on-source look)

* **Time origin.** The 16E prompt ringdown starts at each detector's fitted IMR peak (`echo_imr_fit.json`), not at the rounded GPS time. For GW190519_153544 the peak lies 77-80 ms after the rounded GPS (X16F A03).
* **Bank.** 64 conditional rows (32 per event: A Ohmic gamma 0.1, 0.5, 2, 10 and B Drude gamma 0.5, 1 with W 0.1, 1, each at eps 1e-10, 1e-20, 1e-40, 1e-80) form the primary family. The 16 thermal rows form a separate family; 2 per event (eps 1e-10) are unsearchable because every pulse begins before the end of the ringdown gate, E = 10 tau_220. The 8 Ohmic gamma = 1 rows are the theory-preferred matched-port null (zero loop gain, no echo); they are realised as IMR-only null controls. The 24 gain-flagged rows are excluded.
* **Gate matching.** On-source and background windows pass through the same whitening, IMR-peak gate and statistic. The literal-gate check (`echo_literal_gate.json`) reproduces the full-stream statistic to a relative 2.6e-15 on 50 anchors per event.
* **Background.** N = 3,740 windows for GW150914 (lattice step 1.08 s) and N = 907 for GW190519_153544 (step 2.84 s), drawn from the long strain. The near-versus-far exchangeability test (windows within 300 s against the rest) gives an Anderson-Darling p of at least 0.25 (the cap) for every family and event. The smallest per-row p is 0.086 for GW150914 and 0.008 for GW190519_153544, the only row below 0.01 of 32. Decision: calibrate on all windows (D19).
* **Trials.** The bank rows are the trials: the familywise p of an event is the Westfall-Young pooled min-p over its 32 primary rows, computed on the same background. Time slides are part of each row's statistic and are reproduced in every background window, so they are never counted as extra trials. The two events combine by Sidak, 1 - (1 - min p)^2; Fisher's method is reported as a secondary check.
* **Thresholds.** The registered thresholds are p <= 0.0027 per event (familywise) and p <= 0.0027 combined. A pooled min-p cannot fall below (m + 1)/(N + 1), where m is the number of distinct background windows that maximize some row (the attainable floor, Lean-certified).
* **Secondary analysis (v2.1).** The same search with background windows vetoed when the whitened strain exceeds |y| = 25 (loud transients), registered before the on-source look because GW190519_153544's familywise floor exceeded 0.0027.

### Sensitivity floor per row (injections)

Injections add each row's echo to an IMR-only signal placed at the 40 background anchors closest to the event,
60 injections per row and amplitude, each with its own (M, a) draw from the joint remnant posterior and its own
phase and polarisation angle; the IMR peak is re-fitted after injection. alpha = 1 is the 16E symmetric-source echo amplitude
relative to the fitted ringdown amplitude. alpha_50 is the smallest alpha at which half the injections reach
familywise P <= 0.0027. The full table, with alpha_50 and alpha_90 for every row, is in `track17f_handoff.json`
(`echo.analyses.*.events.*.sensitivity_floor_per_row`).

| Event | Analysis | Family | Rows | Rows reaching alpha_50 (alpha <= 10) | Rows reaching alpha_90 | Smallest alpha_50 | Median alpha_50 (reached rows) |
|---|---|---|---|---|---|---|---|
| GW150914 | primary | primary | 32 | 23 | 21 | 1.16 (A Ohmic gamma 0.1, eps 1e-40) | 2.81 |
| GW150914 | primary | thermal | 6 | 5 | 5 | 2.36 | 4.14 |
| GW190519_153544 | primary | primary | 32 | 0 | 0 | none | none |
| GW190519_153544 | primary | thermal | 6 | 0 | 0 | none | none |
| GW150914 | secondary (transient veto) | primary | 32 | 23 | 21 | 1.16 | 2.81 |
| GW190519_153544 | secondary (transient veto) | primary | 32 | 5 | 4 | 4.03 (B Drude gamma 0.5, W 0.1, eps 1e-80) | 4.49 |
| GW190519_153544 | secondary (transient veto) | thermal | 6 | 2 | 1 | 7.11 | 8.56 |

* **No row reaches the threshold at alpha <= 1 in either event.** At the 16E symmetric-source amplitude, no conditional row would be detected at P <= 0.0027 with this data. The most sensitive GW150914 row needs 1.16 times that amplitude, where the median post-gate echo SNR is about 6.
* **False positives.** At alpha = 0 no injection of any row reaches P <= 0.0027 (0 of 60 per row).
* **GW190519_153544, primary analysis.** No row reaches P <= 0.0027 at any alpha up to 10. Three background windows with loud non-Gaussian transients (whitened |y| up to about 3.9e3) rank first in the primary rows. The one-row floor is therefore (3 + 1)/908 = 0.0044, above 0.0027, although N = 907 exceeds the 370 windows that a clean background would need. This is the event HOLD.
* **GW190519_153544, secondary analysis.** The |y| > 25 veto removes 20 windows (N = 887, m = 2, one-row floor 0.0034). An injection that wins several rows can still reach 1/888 = 0.0011, so 5 of 32 rows reach alpha_50, at alpha >= 4.0.
* GW150914 has no transient above the veto level (N = 3,740 in both analyses), so its two analyses are identical.

![Recovery fraction against injected amplitude](figures/echo_recovery.png)

### Null controls and on-source result

**Null controls.** IMR-only injections (alpha = 0) at the 200 background anchors nearest each event give familywise P
distributions consistent with uniform. The one-sided KS p is 0.53 (GW150914) and 0.87 (GW190519_153544) in the
primary analysis, and 0.53 and 0.78 in the secondary. 1 of 200 GW150914 null injections falls at P <= 0.0027, where
0.54 is expected. The re-fitted IMR peak moves by at most 2 samples (GW150914) and 17 samples (GW190519_153544).

**On-source** (`echo_onsource.json`, `echo_results.json`). P is the Westfall-Young pooled min-p over the 32
primary rows, with 95% Clopper-Pearson ends. The floors follow the v2.1 reporting rule.

| Event | Analysis | N | Familywise P (95% CI) | Smallest row p (row) | m | One-row floor | Every-row floor | Floor <= 0.0027 | Thermal-family P |
|---|---|---|---|---|---|---|---|---|---|
| GW150914 | primary | 3,740 | **0.871** (0.859-0.881) | 0.315 (B Drude gamma 1, W 1, eps 1e-40) | 8 | 0.0024 | 0.00027 | yes | 0.945 |
| GW190519_153544 | primary | 907 | **0.988** (0.978-0.994) | 0.632 (B Drude gamma 0.5, W 1, eps 1e-10) | 3 | 0.0044 | 0.0011 | **no (event HOLD)** | 0.953 |
| GW150914 | secondary | 3,740 | 0.871 (0.859-0.881) | 0.315 | 8 | 0.0024 | 0.00027 | yes | 0.945 |
| GW190519_153544 | secondary | 887 | 0.988 (0.978-0.994) | 0.632 | 2 | 0.0034 | 0.0011 | no | 0.952 |

* **Combined (two events, Sidak on the smaller P):** 0.983 in the primary analysis (Fisher 0.990). Propagating the GW150914 95% interval gives 0.980-0.986. The secondary analysis also gives 0.983 (Fisher 0.990), and the thermal family combines to 0.997.
* **Time-origin robustness:** refitting the IMR peak with the IMR template mass scaled by 0.95 and 1.05 (instead of the network-SNR-preferred 1.0) gives familywise P 0.871 and 0.858 (GW150914), and 0.996 and 0.972 (GW190519_153544).
* **Echo claim: none.** No event and no combination comes near 0.0027. The on-source windows look like typical background, and the null controls pass. This is a null result at the stated sensitivity floors: it constrains the conditional bank rows only at amplitudes above their alpha_50. It is not evidence for or against a derived echo, since none exists within the tested hypothesis class (17E; X17E).
* The X16F withdrawal stands. The GW150914 rank 0.0032 came from on-source-only gating; with a gate-matched background of 3,740 windows the familywise P is 0.871.

![On-source statistics against the background](figures/echo_onsource.png)

## Task 3: A_L-robust phantom test (PASS)

### What was runnable

A likelihood counts as runnable if it installs at $0 from public sources and reproduces its package's reference value
to the package's stated tolerance (dossier v2). All tests are in `cosmo_reference.json` and
`cosmo_reference_period_camb.json`.

| Likelihood | Reproduced | Reference | Status |
|---|---|---|---|
| Planck 2018 plik-lite TTTEEE | -291.33481 | -291.33481 | runnable |
| Planck PR4 lensing | 8.689 | 8.705 (places = 1) | runnable |
| Planck PR4 CamSpec NPIPE TTTEEE | 11337.337 | 11337.34 | runnable (needs recfast_planck; +9.6 with the CAMB 2.0.5 default) |
| ACT DR6 lensing, act_baseline with corrections | 13.974 (CAMB 1.5.9) | 14.00 (places = 1) | runnable |
| ACT DR6 lensing, actplanck_baseline with corrections | 21.149 (CAMB 1.5.9) | 21.20 (places = 1) | marginal: off by 0.0507 against a 0.05 rounding tolerance (MINOR m2) |
| ACT DR6 CMB-only lite (TTTEEE, and with the P-ACT Planck cut) | lnL -395.482 (CAMB 1.5.9) | -395.48 | runnable |
| DES-SN5YR, Pantheon+, Union3 | Union3 26.305 | 26.31 | runnable |
| HiLLiPoP / LoLLiPoP (Planck PR4) | - | - | not attempted |

### Method

* **Statistic.** Q = min chi^2 (non-phantom CPL: w0 >= -1 and w0 + wa >= -1) - min chi^2 (unrestricted CPL). A_L is free (flat 0.6-1.8) and profiled in every fit, together with omega_b, omega_c, 100 theta_MC, tau, ln(1e10 A_s), n_s and every likelihood nuisance. DESI DR2 BAO is always included.
* **Combinations.** C1 = plik-lite TTTEEE + low-l TT + SimAll EE (the X16F reference). C2 = C1 + PR4 lensing, variant (a): A_L scales the reconstruction as well as the lensed spectra. C3 = C1 + joint ACT DR6 + Planck PR4 lensing, variant (a). C4 = C2 with variant (b): the reconstruction sees the physical lensing potential. C5 = CamSpec PR4 TTTEEE + low-l TT + SimAll EE + PR4 lensing. C6 = ACT DR6 CMB-only lite + plik-lite cut to TT l < 1000 and TE/EE l < 600 + low-l TT + SimAll EE + ACT DR6 lensing. C2-C6 are the combinations independent of plik high-l alone.
* **Calibration** (D28). A CAMB grid in (w0, wa) (16 x 19 nodes, X16F spacing, lmax 3000 for C1-C5 and 6400 for C6) is exact at the nodes and bicubic between them. All other parameters, A_L included, enter linearly through node Jacobians and are profiled analytically. **Nuisances are profiled linearly, not fully re-profiled**; exact re-profiles at 4 off-node points per combination check the emulator. Q is simulated at 9 null points (the Lambda corner, 4 on the face w0 + wa = -1, 3 on the face w0 = -1, and the constrained best fit), with 20,000 simulations each, extending X16F's 5. The headline is the supremum p over the 9 nulls for the exact-fit Q, with 95% Clopper-Pearson ends (D32). The conservative value, the maximum over nulls of the p for the exact-fit and the emulator Q, is reported beside it.
* **Supplement** (D35). 200,000 fresh simulations (seed 20261210) at the Lambda corner, the sup-p null in every case, are reported beside the registered headline and never replace it. The same simulations also refit the CPL alternative in a box one node smaller (grid-edge sensitivity).

### Results (A_L free in every row)

Q in chi^2 units; p is the calibrated supremum over 9 null points (20,000 simulations each); the chi-bar^2 value
at the corner cone angle is an approximation shown only for comparison.

| Comb. | SN sample | Q | sup p, 20,000 sims (95%) | z (95%) | chi-bar^2 p (approx.) | 200,000-sim corner p (95%) | LCDM - CPL | Freezing - CPL | (w0, wa) CPL | A_L (CPL / non-phantom) |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 | DES-SN5YR | 5.39 | 0.0365 (0.0339-0.0392) | 1.79 (1.76-1.83) | 0.0372 | 0.0363 (0.0355-0.0371) | 16.23 | 7.91 | (-0.792, -0.599) | 1.167 / 1.230 |
| C1 | Pantheon+ | 2.06 | 0.216 (0.211-0.222) | 0.78 (0.77-0.80) | 0.216 | 0.216 (0.214-0.218) | 5.92 | 3.04 | (-0.875, -0.355) | 1.179 / 1.218 |
| C1 | Union3 | 6.04 | 0.0280 (0.0257-0.0303) | 1.91 (1.88-1.95) | 0.0270 | 0.0272 (0.0265-0.0280) | 10.89 | 7.80 | (-0.726, -0.772) | 1.163 / 1.227 |
| C2 | DES-SN5YR | 6.31 | 0.0222 (0.0202-0.0243) | 2.01 (1.97-2.05) | 0.0231 | 0.0228 (0.0222-0.0235) | 16.40 | 8.92 | (-0.786, -0.639) | 1.047 / 1.098 |
| C2 | Pantheon+ | 2.63 | 0.157 (0.152-0.162) | 1.01 (0.99-1.03) | 0.158 | 0.159 (0.157-0.161) | 6.05 | 3.64 | (-0.870, -0.391) | 1.057 / 1.089 |
| C2 | Union3 | 6.99 | 0.0170 (0.0152-0.0188) | 2.12 (2.08-2.16) | 0.0165 | 0.0165 (0.0159-0.0171) | 11.28 | 8.74 | (-0.716, -0.825) | 1.044 / 1.096 |
| C3 | DES-SN5YR | 6.25 | 0.0237 (0.0216-0.0259) | 1.98 (1.95-2.02) | 0.0238 | 0.0236 (0.0230-0.0243) | 16.39 | 8.85 | (-0.786, -0.637) | 1.065 / 1.117 |
| C3 | Pantheon+ | 2.60 | 0.161 (0.156-0.166) | 0.99 (0.97-1.01) | 0.161 | 0.160 (0.158-0.162) | 6.03 | 3.60 | (-0.871, -0.388) | 1.075 / 1.108 |
| C3 | Union3 | 6.92 | 0.0173 (0.0155-0.0192) | 2.11 (2.07-2.16) | 0.0171 | 0.0169 (0.0163-0.0174) | 11.23 | 8.66 | (-0.718, -0.817) | 1.061 / 1.115 |
| C4 | DES-SN5YR | 11.81 | 0.00145 (0.00093-0.00202) | 2.98 (2.87-3.11) | 0.00138 | 0.00144 (0.00128-0.00162) | 18.57 | 14.72 | (-0.770, -0.736) | 1.123 / 1.145 |
| C4 | Pantheon+ | 6.42 | 0.0238 (0.0217-0.0260) | 1.98 (1.94-2.02) | 0.0216 | 0.0215 (0.0209-0.0221) | 8.09 | 7.43 | (-0.853, -0.506) | 1.125 / 1.142 |
| C4 | Union3 | 12.15 | 0.00100 (0.00057-0.00148) | 3.09 (2.97-3.25) | 0.00119 | 0.00115 (0.00100-0.00130) | 14.07 | 13.52 | (-0.696, -0.930) | 1.121 / 1.143 |
| C5 | DES-SN5YR | 8.76 | 0.00680 (0.00566-0.00798) | 2.47 (2.41-2.53) | 0.00656 | 0.00656 (0.00621-0.00692) | 16.95 | 11.45 | (-0.777, -0.706) | 1.035 / 1.087 |
| C5 | Pantheon+ | 4.25 | 0.0708 (0.0672-0.0744) | 1.47 (1.44-1.50) | 0.0668 | 0.0667 (0.0656-0.0678) | 6.63 | 5.26 | (-0.861, -0.461) | 1.042 / 1.079 |
| C5 | Union3 | 9.35 | 0.00465 (0.00371-0.00564) | 2.60 (2.53-2.68) | 0.00493 | 0.00487 (0.00457-0.00518) | 12.31 | 10.94 | (-0.703, -0.900) | 1.031 / 1.084 |
| C6 | DES-SN5YR | 6.62 | 0.0224 (0.0203-0.0245) | 2.01 (1.97-2.05) | 0.0197 | 0.0196 (0.0190-0.0202) | 16.55 | 9.29 | (-0.787, -0.626) | 1.064 / 1.111 |
| C6 | Pantheon+ | 2.83 | 0.144 (0.140-0.149) | 1.06 (1.04-1.08) | 0.143 | 0.141 (0.139-0.142) | 6.16 | 3.88 | (-0.870, -0.388) | 1.072 / 1.103 |
| C6 | Union3 | 7.24 | 0.0140 (0.0124-0.0157) | 2.20 (2.15-2.24) | 0.0145 | 0.0143 (0.0138-0.0149) | 11.34 | 8.98 | (-0.720, -0.803) | 1.061 / 1.109 |

**C6** combines ACT DR6 CMB-only lite, plik-lite with the P-ACT cut, low-l TT, SimAll EE and ACT DR6 lensing
(variant a), on its own lmax 6400 grid. It behaves like C2 and C3. Q is 6.62, 2.83 and 7.24 for DES-SN5YR, Pantheon+
and Union3, with sup p 0.0224, 0.144 and 0.0140 (z 2.01, 1.06 and 2.20). The profiled A_L is 1.06-1.11.
C6 changes no decision.

![Q and calibrated significance per combination](figures/cosmo_Q.png)

![Best fits in the (w0, wa) plane](figures/cosmo_wplane.png)

### Registered decision per SN sample (independent combinations C2-C6)

The dossier v2 rule: the preference for phantom crossing holds A_L-robustly for an SN sample if sup p <= 0.00135
(3 sigma one-sided) under at least one independent combination. It is falsified if sup p > 0.0228 (2 sigma
one-sided) under every independent combination.

| SN sample | Independent combinations | sup p per combination (20,000) | Registered decision | Conservative p | 95% ends (20,000) | 200,000-sim supplement | 95% ends (200,000) |
|---|---|---|---|---|---|---|---|
| DES-SN5YR | C2, C3, C4, C5, C6 | C2 0.0222, C3 0.0237, C4 0.00145, C5 0.00680, C6 0.0224 | **undetermined** | undetermined | preference / undetermined | undetermined | preference / undetermined |
| Pantheon+ | C2, C3, C4, C5, C6 | C2 0.157, C3 0.161, C4 0.0238, C5 0.0708, C6 0.144 | **falsified** | falsified | undetermined / falsified | undetermined | undetermined / undetermined |
| Union3 | C2, C3, C4, C5, C6 | C2 0.0170, C3 0.0173, C4 0.00100, C5 0.00465, C6 0.0140 | **preference** | preference | preference / undetermined | preference | preference / preference |

The 95% columns apply the rule at the lower / upper Clopper-Pearson ends of every combination's p. The registered decision uses the 20,000-simulation sup p; the conservative column uses the larger of the exact-fit and emulator p. The 200,000-simulation columns are supplementary (D35, D37).

### Freezing against thawing (A_L free)

In every combination and SN sample the thawing best fit (w0 >= -1, w0 + wa >= -1, wa <= 0) coincides with the
non-phantom best fit, so Delta chi^2 (thawing - CPL) = Q. The freezing best fit (w0 >= -1, wa >= 0) is worse than
thawing in every case. The margin is 2.5-2.9 for DES-SN5YR (Delta chi^2 to CPL 7.91, 8.92, 8.85, 14.72, 11.45 and
9.29 for C1-C6, against 5.39, 6.31, 6.25, 11.81, 8.76 and 6.62 for thawing), 1.4-1.8 for Union3 and 0.98-1.05 for
Pantheon+. With A_L free, the data prefer thawing to freezing within the non-phantom class. Freezing is
disfavoured, not excluded: these are Delta chi^2 values, not calibrated tests.

### Robustness

* **Emulator against exact fits.** At 4 off-node points per combination, the exact A_L-free profile (CAMB at the point, every parameter re-fitted) and the linear emulator agree to within 0.040 in chi^2. Maximum |difference| by combination: C1 0.035, C2 0.031, C3 0.038, C4 0.040, C5 0.029, C6 0.024. The emulator also reproduces X16F's exact CPL and non-phantom chi^2 for C1 to 0.04, and its Q agrees with the exact-fit Q to within 0.05 everywhere (table columns Q and `Q_emulator` in the handoff).
* **Which null sets the supremum.** In every combination and SN sample the Lambda corner (-1, 0) gives the largest p. The face nulls give smaller p, as the asymptotics predict: on a face, Q follows half a chi^2_1 tail, below the corner's mixture.
* **Grid edges** (D34). At the corner at most 24 of 20,000 simulated CPL minima fall on the grid edge (C1 Union3). With 200,000 simulations the edge fraction is at most 0.1%, and refitting with a box one node smaller changes the corner p by at most 2.4% (C5 Union3: 0.00487 to 0.00476). The face nulls at (-0.55, -0.45) and (-1, 0.6) sit on or next to the edge (up to 5,434 edge minima of 20,000), so their p are biased low. They never set the supremum.
* **CAMB settings** (D31, D36). At the exact best fits, with parameters held fixed, Q moves by -0.04 to -0.13 under AccuracyBoost 2 and by -0.03 to +0.02 under recfast_planck recombination for C1-C5. For C6, the ACT DR6 package accuracy (lmax 9000, lens_potential_accuracy 8) moves Q by -0.08 to -0.21 (table below). In the decisive combination C4 the shifts are -0.07 under AccuracyBoost 2 for both DES-SN5YR and Union3, and -0.03 (DES-SN5YR) and -0.02 (Union3) under recfast_planck. To first order a Q shift of dQ multiplies p by about exp(-dQ/2). These shifts raise p by at most about 7% for C1-C5 and 11% for C6, and change no decision. CAMB 2.0.5 prints "mismatch in integrated times" at most w != -1 nodes. It printed this in 1,912 of 2,376 calls for the lmax 3000 grid, 2,256 of 2,376 for the lmax 6400 grid, and never in the LCDM fits.
* **Monte Carlo.** The 200,000-simulation corner p lies inside the 20,000-simulation 95% interval in 15 of 18 cases. The three exceptions are C4 Pantheon+ (0.0238 (0.0217-0.0260) against 0.0215 (0.0209-0.0221)), C5 Pantheon+ (0.0708 against 0.0667) and C6 DES-SN5YR (0.0224 against 0.0196). In all three the 20,000 value is the higher one, and the 200,000 value agrees with the chi-bar^2 approximation (0.0216, 0.0668, 0.0197). Of the 18 registered p, 13 are higher than their supplement, so the registered values lean conservative. Only the C4 Pantheon+ case changes a decision (MAJOR M3).

dQ at the exact best fits with every parameter held fixed (first order); - marks a variant not run for that combination.

| Comb. | SN sample | AccuracyBoost 2 | ACT package accuracy, default recombination | ACT package accuracy, recfast_planck | recfast_planck |
|---|---|---|---|---|---|
| C1 | DES-SN5YR | -0.067 | - | - | 0.017 |
| C1 | Pantheon+ | -0.045 | - | - | 0.006 |
| C1 | Union3 | -0.065 | - | - | 0.016 |
| C2 | DES-SN5YR | -0.069 | - | - | 0.016 |
| C2 | Pantheon+ | -0.047 | - | - | 0.017 |
| C2 | Union3 | -0.080 | - | - | 0.012 |
| C3 | DES-SN5YR | -0.131 | - | - | 0.010 |
| C3 | Pantheon+ | -0.054 | - | - | 0.009 |
| C3 | Union3 | -0.082 | - | - | 0.011 |
| C4 | DES-SN5YR | -0.066 | - | - | -0.026 |
| C4 | Pantheon+ | -0.039 | - | - | -0.014 |
| C4 | Union3 | -0.065 | - | - | -0.022 |
| C5 | DES-SN5YR | -0.107 | - | - | 0.016 |
| C5 | Pantheon+ | -0.070 | - | - | 0.011 |
| C5 | Union3 | -0.094 | - | - | 0.015 |
| C6 | DES-SN5YR | - | -0.198 | -0.120 | - |
| C6 | Pantheon+ | - | -0.127 | -0.077 | - |
| C6 | Union3 | - | -0.208 | -0.129 | - |

![Null distributions of Q](figures/cosmo_null_Q.png)

![Profiled A_L by model](figures/cosmo_AL.png)

### BAO z = 0.934 entry (dossier v2)

The frozen LCDM prediction is D_M/r_d = 21.998 +- 0.107 and DESI DR2 measures 21.576 +- 0.162, a residual of
-2.18 sigma. The registered falsifier uses DESI DR3 or later: frozen LCDM fails if |D_M/r_d - prediction| exceeds
3 sqrt(sigma_data^2 + sigma_pred^2), forecast 0.494. That entry is reachable but not testable today.

## Task 4: falsifier dossier v2 and addenda (PASS)

* `falsifier_dossier_v2.json`: three entries. The echo entry fixes events, files, data-quality rule, bank and families, the IMR-peak time origin, the background lattice, the trials rule and p <= 0.0027 per event and combined. The w(z) entry fixes the statistic, the A_L treatment, combinations C1-C6, the calibration and the 0.00135 / 0.0228 decision rule. The BAO entry fixes the frozen LCDM prediction at z = 0.934 and the DR3 rule.
* `_v2_1_addendum.json`: the secondary transient-vetoed echo analysis and the attainable-floor reporting, registered after the background showed GW190519_153544's floor above 0.0027 and before any on-source statistic.
* `_v2_2_addendum.json`: the X17E wording ("no derived nonzero echo exists within the tested hypothesis class"), the local-count and window caveats, and the priority of w(z) and BAO over echoes for Gate 5.

## Certified and Numerical results

### Certified (Lean 4.36.0, pure Init, `lean/Track17FArithmetic.lean`)

32 theorems, 0 warnings, 0 sorry, no native_decide; every printed axiom set lies within {propext,
Classical.choice, Quot.sound}; 11 of 11 live mutations fail to compile (`verify_lean.py`, `lean_verification.json`).

* **Rank to p.** `RankP k N` states (k + 1)/(N + 1) <= 0.0027 by cross-multiplication. `rankP_iff_rat` proves it equal to the rational inequality and `rankP_antitone` proves it monotone in k.
* **Attainable floor.** `floor_reaches_iff` and `attainable_iff`: p <= 0.0027 is reachable iff N >= 370 (`n369_fails`).
* **Familywise floors.** `fw_floor_GW150914`: (m + 1)/3741 <= 0.0027 iff m <= 9. `fw_floor_GW190519`: (m + 1)/908 <= 0.0027 iff m <= 1. `fw_floor_GW190519_vetoed`: (m + 1)/888 <= 0.0027 iff m <= 1 (secondary analysis, N = 887). Here m is the number of distinct background windows that maximize some row.
* **Monte Carlo thresholds.** `mc_threshold_20000` (k <= 53 for 0.0027). With 20,000 simulations, `mc_3sigma_one_sided` gives k <= 26 for 0.00135 and `mc_2sigma_one_sided` gives k <= 455 for 0.0228. With 200,000, `mc_3sigma_200k` gives k <= 269 and `mc_2sigma_200k` k <= 4,559.
* **Bonferroni over the bank.** `bonf_64_needs`: a Bonferroni correction over 64 rows needs N >= 23,703 (`bonf_64_fails_GW150914`). This is why the trials correction uses the Westfall-Young pooled min-p, whose floor is (m + 1)/(N + 1).
* **Window counts.** `window_count` and `fits_iff` count lattice windows; `span_for_370` gives the span needed for 370 windows. `span_GW150914`: 399.62 s at a 1.08 s step. `span_GW190519`: 1,050.88 s at 2.84 s. `max_windows_4096`: 3,792 and 1,442 windows fit in 4,096 s.
* **Sidak.** `sidak_le_bonferroni` (via `bernoulli`), `sidak_mono` and `sidak_two` hold. The two-event combination passes 0.0027 iff min p <= 0.0013509 (`sidak_two_pass`, `sidak_two_fail`, `sidak_two_pass_below`). The two-event floors are 7481/13995081 (GW150914) and 1815/824464 (GW190519_153544).

### Numerical (Python; not certified)

Everything else is numerical: whitening, IMR-peak fits, the echo statistic, backgrounds, injections, on-source p,
every likelihood, every fit, the CAMB grids, the linear profile and the Monte Carlo calibrations. The tests
(`test_track17f.py`) check these numbers for internal consistency and against the Lean thresholds. They do not
certify them.

## Findings

Labels: CRITICAL (invalidates a headline), MAJOR (limits a headline or a verdict), MINOR (bounded effect, stated),
VERIFIED_PASS (checked and holds), OPEN (not resolved here).

**CRITICAL: none.**

**MAJOR**

* **M1, Task 2: GW190519_153544 cannot reach the registered threshold in the primary analysis.** Three loud background transients rank first in the primary rows. That puts the one-row familywise floor at 0.0044 > 0.0027, and no injection reaches P <= 0.0027 at any alpha <= 10. This is the event HOLD. The registered secondary veto restores reach for only 5 of 32 rows, at alpha >= 4.0. Any echo statement for this event is weaker than for GW150914.
* **M2, Task 3: the Union3 preference rests on one combination.** Union3 crosses the registered 0.00135 line only under C4, the variant-(b) lensing treatment. Its sup p there is 0.00100 (0.00057-0.00148) with 20,000 simulations and 0.00115 (0.00100-0.00130) with 200,000. Under C2, C3, C5 and C6 it is 0.0170, 0.0173, 0.0047 and 0.0140, all between 2 and 3 sigma. The decision is resolved by the 200,000-simulation run and survives AccuracyBoost 2 and recfast_planck to first order (C4 Union3 dQ -0.065 and -0.022). Even so, it rests on the choice of lensing-reconstruction variant (b) and on one of five combinations (M5).
* **M3, Task 3: the Pantheon+ falsification is not robust to Monte Carlo error.** Every independent Pantheon+ sup p exceeds 0.0228, the smallest being C4's 0.0238 (0.0217-0.0260), so the registered rule returns "falsified". With 200,000 simulations, C4 gives 0.0215 (0.0209-0.0221), below 0.0228, and the chi-bar^2 approximation gives 0.0216. On the supplement the Pantheon+ outcome is therefore "undetermined", and that result is resolved within its Monte Carlo interval. The registered decision is reported as computed. I recommend treating Pantheon+ as undetermined: about 2.0 sigma one-sided under C4 and at most 1.5 sigma under C2, C3, C5 and C6.
* **M4, Task 3: DES-SN5YR stays undetermined at the 3 sigma line.** The C4 sup p is 0.00145 (0.00093-0.00202) with 20,000 simulations and 0.00144 (0.00128-0.00162) with 200,000. That is within Monte Carlo error of 0.00135. The CAMB-setting shifts in Q (-0.07 and -0.03) would raise p by about 5%. The other independent combinations give 0.0222 (C2), 0.0237 (C3), 0.0068 (C5) and 0.0224 (C6). The outcome is undetermined under every variant of the rule.
* **M5, Task 3: the registered decision rule has an uncorrected look-elsewhere effect.** "Preference if sup p <= 0.00135 under at least one of C2-C6" takes the minimum over 5 strongly correlated combinations, which share BAO, SN, low-l and most CMB data. The dossier set no trials correction for this choice. A preference reached through a single combination therefore carries less than its nominal 3 sigma.

**MINOR**

* **m1. Linear profiling** (D28). The calibration profiles nuisances and all non-(w0, wa) parameters, A_L included, linearly through node Jacobians; they are not fully re-profiled per simulation. The emulator matches exact re-profiles to 0.040 in chi^2 at 24 off-node points, but the simulated Q distributions inherit the linearisation.
* **m2. ACT DR6 lensing actplanck_baseline reference.** With CAMB 1.5.9 it reproduces 21.149 against 21.20, a difference of -0.0507 that misses the package's places = 1 tolerance by 0.0007. act_baseline (13.974 against 14.00) passes. C3 uses the actplanck likelihood; its Q lies within 0.07 of C2's in every SN sample.
* **m3. CAMB numerics and recombination** (D25, D31, D36). The integrated-times warnings, AccuracyBoost 2, recfast_planck and (for C6) the ACT package accuracy move Q by -0.21 to +0.02 at fixed parameters, which shifts p by at most about 11%. The CamSpec reference needs recfast_planck (+9.6 in chi^2 otherwise); the fits keep the CAMB default for X16F continuity.
* **m4. The exchangeability p is a capped bound.** The Anderson-Darling p is reported within [0.001, 0.25], so ">= 0.25" is all it says. One GW190519_153544 row has a near-versus-far p of 0.008; the family-level tests pass.
* **m5. GW190519_153544 data volume.** L1 has no DATA for 2,181-2,273 s and after 3,688 s. Coincident valid time is 2,903 s and the background has 907 windows (887 after the veto), against 3,740 for GW150914.
* **m6. Grid box.** The CPL alternative is restricted to w0 in [-1.30, -0.55] and wa in [-1.95, 0.75]. Every observed CPL minimum lies inside. At the sup-p null at most 0.1% of simulated minima touch the edge, and a box one node smaller moves p by at most 2.4%.
* **m7. Freezing against thawing.** The thawing model coincides with the non-phantom best fit everywhere. "Freezing disfavoured" is a Delta chi^2 of 0.98-2.9, not a calibrated exclusion.
* **m8. Correlated Monte Carlo streams.** The C6 calibration ran as a separate call with the same seed (20261203), so it reuses C1's random stream (D40). The reduced bases differ, so the samples are not identical, but the two calibrations' Monte Carlo errors are correlated.

**VERIFIED_PASS**

* **V1.** C1 reproduces X16F. The LCDM fit gives chi^2 2256.232 and A_L 1.1855, against X16F's 2256.237 and 1.1856. Q = 5.387 (DES-SN5YR) and 2.061 (Pantheon+), against X16F's 5.39 and 2.06.
* **V2.** Emulator validation: |emulator - exact| <= 0.040 at 4 off-node points for each of C1-C6 (24 points; C6 maximum 0.024).
* **V3.** The chi-bar^2 corner approximation agrees with the simulated sup p (for example C4 Union3: 0.00119 against 0.00100 at 20,000 and 0.00115 at 200,000).
* **V4.** The literal-gate check reproduces the full-stream statistic to 2.6e-15 on 50 anchors per event.
* **V5.** The GW150914 long strain is bit-identical to the GWOSC 32 s files; the data-quality masks are applied from the same files.
* **V6.** Null controls (IMR only, 200 anchors) are uniform: KS p = 0.53 and 0.87 (primary), 0.53 and 0.78 (secondary).
* **V7.** Near-versus-far exchangeability: Anderson-Darling p >= 0.25 for every family and event.
* **V8.** Pre-registration order holds. The dossier v2, v2.1 and v2.2 hashes are pinned in the tests and in decisions.tsv, and every on-source statistic is later in time.
* **V9.** Lean: 32 theorems, 0 warnings, axioms within the allowed set, 11 of 11 mutations killed.
* **V10.** Runnability: plik-lite, PR4 lensing, CamSpec PR4, ACT DR6 lensing (act_baseline), ACT DR6 lite and the three SN samples reproduce their package references.
* **V11.** Every fit satisfies its constraints. Non-phantom: w0 >= -1 and w0 + wa >= -1. Freezing: wa >= 0. Thawing: wa <= 0. LCDM A_L lies within 0.6-1.8. The test suite checks each one.
* **V12.** The handoff equals a fresh recomputation, and changing any of its leaves is detected.

**OPEN**

* **O1.** Paper II's projected self-energy Sigma_P at a Kerr port is not computed. Until it is, every echo row stays conditional and there is no derived echo to test.
* **O2.** The BAO z = 0.934 entry awaits DESI DR3 (forecast threshold 0.494 in D_M/r_d).
* **O3.** A calibration with full nonlinear re-profiling of every nuisance per simulation remains to be done.
* **O4.** Planck PR4 HiLLiPoP/LoLLiPoP was not attempted.
* **O5.** No trials correction is registered for the "any one of C2-C6" rule (M5).

## Definition-of-done gates moved

**Gate 5 (derived, pre-registered falsifiers): moved in execution, not closed.**

* All three registered entries are now testable with reachable thresholds, and two of them have been run end to end. The echo search is calibrated, gate-matched and referenced to the IMR peak, and returns a null result with per-row sensitivity floors. The w(z) test is calibrated with A_L free under five independent likelihood combinations. The BAO z = 0.934 entry is frozen and waits for DESI DR3.
* **None of these falsifiers is derived.** Per 17E and X17E, no derived nonzero echo exists within the tested hypothesis class, so the echo rows are conditional phenomenological injections. The w(z) and BAO statistics are phenomenological tests of LCDM extensions, not predictions of the program. Gate 5 therefore still needs a derived falsifier.
* Following the v2.2 priority, the Gate 5 weight goes to w(z) and BAO, each carrying its A_L caveat. The echo channel is low priority: GW150914 is a clean null above alpha_50 >= 1.16, and GW190519_153544 is on HOLD.
* No other Definition-of-Done gate is moved. Nothing here bears on Papers I-IV.

## Handoff files

* `track17f_handoff.json`: every headline recomputed from the result files, plus the verdicts. The tests require it to equal a fresh recomputation and detect a change to any of its leaves.
* `report.md` (this file), `decisions.tsv` (D01-D40), `falsifier_dossier_v2*.json`.
* Echo: `echo_results.json`, `echo_onsource.json`, `echo_null_controls.json`, `echo_injections.json`, `echo_background.json`, `echo_exchangeability.json`, `echo_literal_gate.json`, `echo_imr_fit.json`, `echo_preprocess.json`, `strain_acquisition.json`, `strain_validation.json`.
* Cosmology: `cosmo_fit_results.json`, `cosmo_calibration_results.json`, `cosmo_calibration_supplement.json`, `cosmo_validation_results.json`, `cosmo_robustness_results.json`, `cosmo_reference*.json`, `cosmo_grid_meta.json`, `cosmo_seeds.json`.
* Lean: `lean/Track17FArithmetic.lean`, `lean_verification.json`.
* `reproduce.py` lists every stage with its exact command.

## Honest Open Limits

1. **There is no derived echo to test.** Paper II's Sigma_P at a Kerr port is not computed, so every bank row is a conditional injection. The null result constrains those rows only above their alpha_50, and no row is sensitive at the 16E symmetric-source amplitude (alpha = 1). It says nothing about echoes outside the tested hypothesis class, and it does not show that the program's principles exclude echoes.
2. **GW190519_153544 is on HOLD.** Its registered primary analysis cannot reach 0.0027 because of loud background transients. The secondary analysis reaches it only for 5 rows at alpha >= 4. Only two events were pre-registered; no other event was examined.
3. **alpha is a relative amplitude.** alpha = 1 means the 16E symmetric-source echo relative to the fitted ringdown amplitude. The physical echo amplitude is model-dependent and is not predicted.
4. **Every phantom statement is A_L-conditional and phenomenological.** A_L is free and profiled (flat prior 0.6-1.8) throughout, with best fits 1.03-1.23. Freeing A_L cuts C1's Q by a factor of 2.4-3.5 relative to A_L = 1: from 12.88 to 5.39 for DES-SN5YR and from 7.22 to 2.06 for Pantheon+ (X16F). CPL is a parametrisation. A preference for w0 + wa < -1 is a statement about this parametrisation and these data, not a detection of phantom physics.
5. **The cosmology decisions sit at the thresholds.** Union3's preference comes from C4 alone. DES-SN5YR's C4 p is within Monte Carlo error of 0.00135. Pantheon+'s registered falsification becomes "undetermined" with 200,000 simulations. None of the three outcomes is robust to every analysis choice listed here. With the A_L caveat, the honest summary is a 2-3 sigma one-sided preference for w0 + wa < -1 that depends on the SN sample and on how A_L enters the lensing reconstruction.
6. **Lensing-reconstruction variants decide the outcome.** C4 differs from C2 only in letting A_L scale the lensed CMB but not the reconstructed lensing potential (variant b). This raises Q by 3.8-5.5, and that alone takes Union3 and DES-SN5YR across or to the 3 sigma line. Which variant is physically right depends on what A_L stands for, which this track does not decide.
7. **Approximations in the calibration.** Nuisances and the non-(w0, wa) parameters are profiled linearly. The supremum is taken over 9 tested null points, not the whole non-phantom boundary; the corner is the asymptotic supremum, and every case agrees. The CAMB default recombination is used, CAMB 2.0.5 prints accuracy warnings away from w = -1, and Q is restricted to the grid box. Each effect is measured above and bounded at a few percent in p, but none is eliminated.
8. **Likelihood coverage.** HiLLiPoP/LoLLiPoP was not attempted. The ACT actplanck lensing reference misses its tolerance by 0.0007. The companion test with all CMB information removed was not rerun here.
9. **Monte Carlo resolution.** The registered calibration uses 20,000 simulations per null. Near the thresholds its 95% intervals do not resolve the decisions, and the supplementary 200,000-simulation run changes the Pantheon+ outcome.
10. **Reproduction needs the scratch cache.** Raw strain, CAMB grids and simulated Q arrays live in `scratch-db17dab4/wave17-track17f-cache/` and are not committed. Their URLs and sha256 are in `data_manifest.json`. The GWOSC origin was unreachable, so the strain came from Internet Archive captures (GW150914) and OSDF caches (GW190519_153544).
