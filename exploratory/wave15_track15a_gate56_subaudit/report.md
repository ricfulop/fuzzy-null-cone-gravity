# Wave 15 Track 15A Sub-Audit of Wave 14 Gates 5a and 6

| | |
| :--- | :--- |
| Auditor | Claude Opus 5.5 (Anthropic), a cross-family sub-auditor for the Track 15A lead. The audited work was written by a different model family. |
| Audited object | Commit `90ccf207dba76260721ac9f98326e2b9e073a5d5`, folder `exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/`. The Gate 0 reference is `2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd`. |
| Audit branch | `research/wave15-track15a-gate56-subaudit-2026-12-02`, created at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. It is local only: not pushed, no PR. |
| Compute | Local CPU with 2 BLAS threads, offline Lean 4.36.0 (pure Init), Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, Matplotlib 3.10.6. Remote GPU spend: USD 0. |
| Mode | Read-only. Audited bytes are read through `git show` / `git archive`. The audited code runs only inside temporary copies (probe P5). None of the independent scripts imports an audited module. |
| Data | The Gate 0 cache was present, so nothing was re-downloaded. The catalog and prior values were checked against the published tables (GWTC-2.1, GWTC-3, Chen–Huang–Wang 2018). |

## Verdict

**Gate 5a: the HOLD status is correct.** I re-derived every Gate 5a claim I could check, and all of them reproduce:
- the P/r Pfaffian pole bound;
- the exact SU(2) reference, as a complex number;
- the agreement of the tilted spectral rule with that reference, in both its real and imaginary parts;
- the two SU(4) spin-3/2 saddles;
- the one-dimensional Stokes argument.

Nothing reproduced here would justify promoting the gate to pass. The SU(3) reference is stored as not certified, and I did not recompute it. The intersection numbers of the full integral remain open. Three items need fixing (all MINOR):
- The pass flag and the "0.00616%" headline use only the real part.
- The HMC 2% criterion is uninformative at the HMC standard errors.
- The JSON and the ledger disagree with the report prose on what was resolved.

**Gate 6 cosmology reproduces.** My own likelihood reproduces all twelve best-fit χ² values to 9.1e-7, and ΔAIC/ΔBIC to 1.1e-7. The ordering ΛCDM > thawing > CPL holds in all four data combinations. The profile likelihood of the thawing amplitude agrees with the posterior interval. Dropping SDSS fσ8 shifts the model preference by at most 0.28 in Δχ². The chains fail the modern R-hat < 1.01 target, which the audited text discloses (MINOR).

**Gate 6 GWOSC: the echo p-values are not certified (MAJOR).** The event parameters and echo delays reproduce. The 133.30 Hz and 193.06 Hz frequencies are Berti–Cardoso–Will fit values; Leaver's method gives 133.61 Hz and 193.65 Hz. The nominal p-values (0.151 and 0.945) do not reproduce in an independent matched filter. For GW190519 I get 0.041 at standard settings and 0.014–0.110 across 16 analysis variants; the audited 0.151 lies outside that range. The off-source background is not calibrated near the merger. The headline "no significant first-echo excess" is therefore not established.

**The audited tests verify less than the report implies (MAJOR).** Three of four JSON mutations pass the audited suite. The suite re-reads the stored χ², spectral values and p-values; it does not recompute them.

**The Lean file is valid but thin.** It compiles cleanly, depends only on standard axioms, and rejects all 7 mutations. Its content is integer algebra (MINOR).

Totals: **0 CRITICAL, 2 MAJOR, 10 MINOR, 15 VERIFIED_PASS.**

![Figure 1](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/figures/track15a_gate56_audit.png)

**Figure 1.** File: [figures/track15a_gate56_audit.pdf](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/figures/track15a_gate56_audit.pdf).
- **A.** Real (dots) and imaginary (diamonds) deviations of each SU(2) estimator from this audit's exact value, in units of that estimator's own SE.
- **B.** The exact complex value and four estimators that drop the phase, all computed by exact quadrature.
- **C.** Δχ² of thawing and CPL relative to ΛCDM: audited (squares), refitted here (dots), and refitted without SDSS fσ8 (crosses).
- **D.** Nominal off-source echo p-value against Welch segment length, with and without a merger gate. Dashed lines mark the audited values.

## Verdict table

| ID | Probe | Severity | One-line evidence | Evidence file |
| :--- | :--- | :--- | :--- | :--- |
| G5A-01 | Pole bound P/r | VERIFIED_PASS | Euler residual ≤ 9.2e-15; min r·\|∇log Pf\|/P = 1.18 (SU2), 1.23 (SU3); r × radial drift → 23.98, 63.97 | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-02 | Drift tail exponent | MINOR | The K^-54 / K^-144 bound is correct but cannot be seen in a finite sample, so it cannot explain the fitted Pareto shapes | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-03 | SU(2) exact value, real part | VERIFIED_PASS | Exact 0.0538362971133; audited reference − exact = 7.7e-10; tilted rule −0.10 SE | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-04 | Complex N=2 reference (lead's added probe) | VERIFIED_PASS | Exact 0.0538362971 − 0.0401134223i; tilted rule z_re −0.10, z_im −0.65, joint p = 0.81; phase-dropping estimators miss Re by 18–90% (290–1485 SE) | [p1b_complex_reference.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1b_complex_reference.json) |
| G5A-05 | Real-only pass rule | MINOR | `comparison()` tests `re` only; "0.00616%" is a real-part error; the complex relative error is 1.40e-4 | [p1b_complex_reference.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1b_complex_reference.json) |
| G5A-06 | HMC 2% criterion | MINOR | P(an unbiased estimate lands within 2%) = 0.078 / 0.098 at SE/mean 0.20 / 0.16 | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-07 | SU(4) spin-3/2 saddles | VERIFIED_PASS | Gradient RMS 8.2e-15 / 6.3e-15; 33 null directions; ΔRe S_eff = 46.7563424067 | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-08 | 1D thimble / Stokes | VERIFIED_PASS | max\|u\| = 1.2808; gap change ≤ 19.65 < 60π; line/thimble − 1 = 2.4e-6; intersection numbers (1, 0) | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-09 | Provenance consistency | MINOR | JSON `intersection_numbers = null` and ledger "unresolved", while the prose resolves the radial slice; the ledger quotes real parts only | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G5A-10 | Gate 5a status | VERIFIED_PASS | HOLD is correct: every reproduced piece is consistent with hold; SU(3) not recomputed | [p1_ikkt_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_results.json) |
| G6D-01 | Loader and manifest vs Gate 0 | VERIFIED_PASS | Byte-identical (4ede505d…, 7a7e3271…); 27/27 files match SHA-256 and size | [p2_data_fidelity_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p2_data_fidelity_results.json) |
| G6D-02 | Tamper detection | VERIFIED_PASS | Flipped byte → AssertionError; missing file → FileNotFoundError; untouched file accepted | [p2_data_fidelity_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p2_data_fidelity_results.json) |
| G6D-03 | DES-SN5YR covariance | VERIFIED_PASS | cov_sys has 832 negative eigenvalues (min −6.5e-4); cov_tot is positive definite (min eigenvalue 2.23e-3) and is the one used | [p2_data_fidelity_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p2_data_fidelity_results.json) |
| G6D-04 | GWOSC supplement provenance | MINOR | Pinned outside the Gate 0 manifest; 6/6 SHA matches; not re-fetched | [p2_data_fidelity_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p2_data_fidelity_results.json) |
| G6F-01 | Best-fit χ² table | VERIFIED_PASS | 12/12 within 9.1e-7; ΔAIC/ΔBIC within 1.1e-7; ordering ΛCDM > thawing > CPL in all combinations | [p3c_fit_analysis.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3c_fit_analysis.json) |
| G6F-02 | Thawing amplitude A | VERIFIED_PASS | Profile 0.1470 [0.1023, 0.1912] vs posterior 0.1475 [0.1028, 0.1921] (DR2 + DES-SN5YR) | [p3c_fit_analysis.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3c_fit_analysis.json) |
| G6F-03 | fσ8 / BAO double counting | MINOR | Dropping fσ8 shifts Δχ² by ≤ 0.28 (thawing ≤ 0.014); an assumed ρ = ±0.3 shifts it by ≤ 1.16 | [p3c_fit_analysis.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3c_fit_analysis.json) |
| G6F-04 | MCMC convergence | MINOR | Audited R-hat reproduces at 1.0724; rank-normalised R-hat 1.013–1.033 (60/60 above 1.01); N/τ ≥ 43.1; ensembles agree to 0.106 SD | [p3b_chain_diagnostics.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3b_chain_diagnostics.json) |
| G6G-01 | GW event parameters | VERIFIED_PASS | M_f, z and χ_f equal GWTC-2.1 Table VIII and GWTC-3 Table IV; detector masses 145.00 and 101.26 | [p4_gwosc_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p4_gwosc_results.json) |
| G6G-02 | Echo delays | VERIFIED_PASS | 0.730457 s and 0.515871 s, reproduced to 3e-12 s | [p4_gwosc_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p4_gwosc_results.json) |
| G6G-03 | QNM frequency and delay origin | MINOR | BCW fit 133.30 / 193.06 Hz vs Leaver 133.61 / 193.65 Hz (−0.23%, −0.31%); delays referenced to r* = 0, which is 6.2 / 4.6 ms later than the photon orbit | [p4_gwosc_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p4_gwosc_results.json) |
| G6G-04 | Nominal echo p-values | MAJOR | Independent p = 0.041 / 0.959; variant range 0.014–0.110 / 0.288–0.959; near-merger control windows at p = 0.014 | [p4_gwosc_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p4_gwosc_results.json) |
| G6G-05 | "Verified" wording and detector timing | MINOR | "Verified" covers grid convergence and input pinning only; one common H1/L1 offset ignores up to 10 ms | [p4_gwosc_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p4_gwosc_results.json) |
| G6L-01 | Audited Lean file | VERIFIED_PASS | rc 0, 0 warnings, 0 sorry, standard axioms; 7/7 mutations rejected; non-vacuity instances compile | [p5_lean_tests_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p5_lean_tests_results.json) |
| G6L-02 | Lean scope | MINOR | Statements over Int; no instance at the complex root; passive pole proves \|R\| ≤ 1 with no causality hypothesis | [p5_lean_tests_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p5_lean_tests_results.json) |
| G6T-01 | Audited tests re-read stored results | MAJOR | 3/4 JSON mutations still pass (ΛCDM χ² + 100, spectral Re = 0.06, GW p = 0.001) | [p5_lean_tests_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p5_lean_tests_results.json) |
| G6T-02 | Audited deliverable hygiene | VERIFIED_PASS | 0 case-insensitive token hits in 31 files; PDFs use Arial only; all JSON strict; no duplicate decision rows | [p6_hygiene_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p6_hygiene_results.json) |

The machine-readable ledger, with the claim, audited value, recomputed value and notes for every row, is [audit_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/audit_results.json).

## Lead's added probe: is the N=2 reference complex, and is the real-part match meaningful?

I recomputed the reference in my own convention before reading Track 15E's section A. Script: [p1b_complex_reference.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1b_complex_reference.py).

The convention is fixed end to end. Z = ∫ d³⁰x Pf(M) exp(−S_b), where:
- S_b = −(N/4) Σ_{μ≠ν} c_{μν} Tr[X_μ,X_ν]² + (N/2) m² Σ Tr X_μ²;
- c = 1 − i for space–space pairs and 1 + i for time–space pairs;
- m² = 1;
- the observable is O = Tr X_0²/N.

Then exp(−S_b) = exp(+i S_L) exp(−S_damp), where S_L is the Lorentzian Yang–Mills action. I checked the convention three ways:
- **Contour.** Integrating on the real spatial contour and on the Gate 5a tilted contour gives the same result to 1.6e-12.
- **Sign.** Flipping to e^{−iS} returns the complex conjugate to 1.6e-12. This is expected, because M is real for real X.
- **Truncation.** Quadrature orders 80 to 140 give values that change by less than 1.6e-12.

1. **Is the exact reference complex?** Yes. ⟨Tr X_0²/N⟩ = 0.0538362971 − 0.0401134223i, with |Im/Re| = 0.745 and argument −36.7°.
   - Track 15E's quoted value (0.0538362979 − 0.0401134226i) differs from mine by 7.9e-10 in the real part and 3.0e-10 in the imaginary part.
   - That value equals the Gate 5a reference. Its real-part offset equals my own order-80 truncation error (6.5e-9 at order 80 against 7.7e-10 here).
   - 15E's replay (0.0538362820 − 0.0401134069i) is 1.6e-8 away.
   - All of these differences are immaterial for a test with an SE of 3.3e-5.
2. **Does the Gate 5a estimator report or match the imaginary part?** It reports it, and it matches.
   - The tilted 8 × 2^17 spectral rule stores Im = −0.0401222 ± 0.0000136, which is −0.65 SE from the exact value. Its real part is −0.10 SE away.
   - A joint χ² with 2 degrees of freedom, treating Re and Im as uncorrelated, gives 0.43 (p = 0.81). The complex relative error is 1.40e-4.
   - Both HMC arms also report Im: +0.68 and +1.33 block SE (floor 0.16: +2.0 whole-chain SE).
   - The audited pass flag, however, uses only the real part (see G5A-05).
3. **Is the real-part agreement meaningful, or could an estimator that drops the phase satisfy it?** It is meaningful. I evaluated four phase-dropping estimators by exact quadrature:
   - weighted by |spatial weight × time-integrated factor|, on the real contour and on the tilted contour;
   - fully phase-quenched with weight |Pf e^{−S_b}|, on each contour.

   Their real parts are 0.0634, 0.1025, 0.0860 and 0.0689. That is 18–90% away from 0.05384, or 290–1485 times the rule's SE. None of them passes the audited rule, even at the HMC-size SE, because each fails the 2% tolerance.

**Grade: VERIFIED_PASS for the complex match (G5A-04).** A match on the real part alone would be at most MAJOR. Here the imaginary part is stored, quoted in the report prose ("0.646 combined SE"), and reproduced. The real-only design of the pass flag and of the "0.00616%" headline is graded separately as MINOR (G5A-05). It is a latent gap: a wrong imaginary part would still set the flag, and the audited test asserts only that flag.

## Detailed findings

### P1 · Gate 5a ([p1_ikkt_independent.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1_ikkt_independent.py), [p1b_complex_reference.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p1b_complex_reference.py))

**G5A-01, pole bound (VERIFIED_PASS).**
- M(x) is linear in x, so Euler's identity gives y·∇log Pf = dim(M)/2 = P = 8(N²−1) exactly wherever Pf ≠ 0. Cauchy–Schwarz then gives |∇log Pf| ≥ P/|y|.
- I built my own SO(9) gammas (octonion construction), a randomly rotated su(N) basis and a Parlett–Reid Pfaffian.
- The identity holds to 9.2e-15. The minimum of r|∇log Pf|/P over random tilted points is 1.18 (SU2) and 1.23 (SU3).
- Approaching the pole, r times the radial full drift tends to 24 and 64.

**G5A-02, tail exponent (MINOR).**
- The bound P(|drift| > K) ≳ K^-(D+P) holds, with exponent 54 for SU(2) and 144 for SU(3). Under the softened proposal the exponent is D: 30 and 80.
- Strictly, this rules out exponential decay. It is also invisible in any feasible sample.
- So it does not explain the positive Pareto shapes fitted in finite windows (for example, shape 0.74 for SU(3) at floor 0.16). The audited text calls those fits descriptive, which is correct.
- Recommendation: do not present the bound as the cause of the observed tails.

**G5A-03, SU(2) exact value (VERIFIED_PASS).**
- The SU(2) Pfaffian is c·det(G_s − t tᵀ)⁴ with |c| = 2²⁰. I checked this against the full 48 × 48 Pfaffian; the spread is 9e-15.
- I reduced the spatial part to ordered Gram eigenvalues with weight g^6.5|Δ| and integrated the time Gaussian exactly through an MGF series. The series matches Gauss–Hermite quadrature to 1e-15.
- Result: Re = 0.05383629711328, converged to 8e-13.
- An independent raw 27-dimensional spatial sampler, which does not use the Wishart reduction, gives 0.053877 ± 0.000073 (+0.55 SE).
- I also ran a fully raw 30-dimensional sampler (0.0385 ± 0.0072, −2.1 SE). Its weights are heavy-tailed, so it is not used for any verdict.

**G5A-05, real-only pass rule (MINOR).**
- `contours.py` `comparison()` computes `relative = |re − target|/|target|` and `delta_se = |re − target|/hypot(se_re, se_ref)`, and passes when relative ≤ 0.02 and delta_se < 1.5.
- The Gate 5a flag `su2_independent_spectral_crosscheck` and both HMC `comparison_to_exact` flags use this rule. So do the headline "0.00616%" and the ledger line "real extent 0.05383298 vs 0.05383630".

**G5A-06, HMC 2% criterion (MINOR).**
- The HMC standard errors are 20% and 16% of the mean. At that precision, an unbiased estimator lands within 2% of the truth only 8–10% of the time.
- So the statement "floor 0.16 misses 2%" and the floor-0.30 "pass" carry no information. Both arms are consistent with the exact value.

**G5A-07, SU(4) spin-3/2 saddles (VERIFIED_PASS).**
- Along the spin-3/2 ansatz the bosonic action is 30[u + (1−i)u²], with saddle equation 2(1−i)u² + u − 2 = 0. Its roots are u = 0.65907 + 0.21378i and −0.90907 − 0.46378i.
- In my own basis the full 10 × 15 gradient RMS is 8.2e-15 and 6.3e-15. A 1e-3 perturbation of u raises it to 5e-3.
- Each saddle has 33 Hessian singular values below 1e-7, with a gap ratio above 1e9. This matches the orbit dimension 15 + 36 − 15 − 3.
- The smallest resolved singular values are 2.34053 and 6.98650, and ΔRe S_eff = 46.7563424067. Both match the audited values.
- Im S_eff differs from the audited value by π for both saddles (a Pfaffian sign branch); the difference between the two saddles agrees.
- This establishes stationarity only.

**G5A-08, 1D thimble (VERIFIED_PASS).** Using S_s(u) = 30[(1−is)u² + u] − 60 log u:
- the roots stay within |u| ≤ 1.2808;
- the imaginary-action gap changes by at most 19.65, against the audited bound of 101.4 and the margin 60π = 188.5;
- the gap never closes (minimum 168.8);
- a numerically integrated steepest-descent path reproduces the positive-line integral to 2.4e-6, confirming intersection numbers (1, 0) on the radial slice.

The independent Lean restatements compile: [track15a_restatements.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/track15a_restatements.lean). They prove 2x² ≤ 2 + x, x ≥ 0 ⇒ x < 13/10, and 101.4 < 60π from π ≥ 3.

**G5A-09, provenance consistency (MINOR).** The radial-slice result is stated in the report prose, but `intersection_numbers` is `null` and the ledger says "intersection unresolved". Both are true about the full integral. The slice result should be labelled explicitly.

**G5A-10, status (VERIFIED_PASS).** HOLD is correct. This audit gives no ground for pass. The SU(3) angular overlap (ESS 2.76) and the HMC chains were not recomputed.

### P2 · Gate 6 data fidelity ([p2_data_fidelity.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p2_data_fidelity.py))

**G6D-01 and G6D-02 (VERIFIED_PASS).**
- The Gate 6 loader and manifest are byte-identical to Gate 0.
- All 27 cached files match their manifest SHA-256 and size.
- The loader rejects a flipped byte (AssertionError) and a missing file (FileNotFoundError), and accepts an untouched file. This was run on a temporary copy of the cache.

**G6D-03 (VERIFIED_PASS).**
- The DES-SN5YR systematic block on its own is indefinite: 832 negative eigenvalues, the most negative at −0.30 times the smallest err².
- The fits use cov_sys + diag(MUERR_FINAL²). That matrix is positive definite, with minimum eigenvalue 2.23e-3 and condition number 9.1e7.
- The Pantheon+ zHD > 0.01 subset (1590 rows) is positive definite.

**G6D-04 (MINOR).**
- The GWOSC strain supplement is pinned in its own JSON, outside the Gate 0 manifest and loader.
- 6/6 SHA-256 values match, and the four strain URLs appear in the pinned event JSON.
- I did not re-fetch the remote bytes.

### P3 · Gate 6 fits ([p3_cosmology_independent.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3_cosmology_independent.py), [p3c_fit_analysis.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3c_fit_analysis.py), [p3b_chain_diagnostics.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p3b_chain_diagnostics.py))

**G6F-01 (VERIFIED_PASS).** I wrote my own likelihood:
- distances by quadrature;
- the growth ODE in ln a;
- the Hu–Sugiyama z*;
- the sound horizon with ω_cb;
- the Aubourg r_d fit;
- analytic SN-intercept marginalisation and σ8 profiling;
- the compressed Planck prior.

The prior values match Chen, Huang and Wang (2018), Table I: R = 1.7502 ± 0.0046, l_A = 301.471 ± 0.090, ω_b = 0.02236 ± 0.00015, with correlations 0.46, −0.66 and −0.33 ([alphaXiv 1808.05724](https://www.alphaxiv.org/abs/1808.05724)).

With Nelder–Mead/Powell restarts, the twelve best fits match the audited χ² to 9.1e-7, and the information criteria match to 1.1e-7. At the audited best fits, every likelihood component agrees to 9.1e-7.

| BAO + SN | χ² Λ / CPL / thawing (both) | Δχ² thawing − Λ | Δχ² CPL − Λ | without fσ8 (thawing / CPL) |
| :--- | ---: | ---: | ---: | ---: |
| DR2 + DES-SN5YR | 1667.01 / 1649.07 / 1656.39 | −10.62 | −17.94 | −10.61 / −18.09 |
| DR1 + DES-SN5YR | 1666.91 / 1651.76 / 1658.50 | −8.41 | −15.15 | −8.41 / −15.43 |
| DR2 + Pantheon+ | 1423.27 / 1415.76 / 1420.21 | −3.06 | −7.50 | −3.05 / −7.61 |
| DR1 + Pantheon+ | 1424.22 / 1418.07 / 1422.28 | −1.94 | −6.14 | −1.93 / −6.35 |

**G6F-02 (VERIFIED_PASS).**
- A 14-point profile in A gives:
  - DR2 + DES-SN5YR: A = 0.1470, with Δχ² = 1 interval [0.1023, 0.1912]. The audited posterior median and 68% interval are 0.1475 [0.1028, 0.1921].
  - DR1 + Pantheon+: [0.0192, 0.1156] against the posterior [0.0319, 0.1183]. The lower edge is affected by the A ≥ 0 boundary, as expected.
- Δχ² at A = 0 equals Δχ² against ΛCDM. That is a 1.4–3.3σ preference for one added parameter, not a detection.

**G6F-03 (MINOR).**
- The audited text discloses that it has no DESI–SDSS cross-covariance.
- Removing SDSS fσ8 shifts the model preference by ≤ 0.28 in Δχ² (≤ 0.014 for thawing).
- An assumed cross-correlation of ρ = ±0.3 shifts it by ≤ 1.16. This is a stress assumption, not a published covariance.
- The double counting is real but does not drive the result.

**G6F-04 (MINOR).** Diagnostics recomputed from the archived chains of run d316c0e3 (its results JSON is byte-identical to the committed one):
- My reimplementation of the audited split ensemble-mean R-hat gives 1.0724.
- The rank-normalised split R-hat over all 64 walkers, each split in halves, lies between 1.013 and 1.033. All 60 parameters exceed the modern 1.01 target; none exceeds 1.05.
- N/τ ranges over 43.1–72.2, with the four CPL fits below 50.
- The two ensembles' medians agree to within 0.106 posterior SD.
- The stored percentiles reproduce exactly.
- Posterior intervals therefore carry finite-chain error of about 0.1 SD. The best-fit table does not depend on the chains.

### P4 · GWOSC templates ([p4_gwosc_independent.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p4_gwosc_independent.py))

**G6G-01 (VERIFIED_PASS).** The pinned parameters equal the catalog tables:
- GW190519_153544: M_f = 100.0, z = 0.45, χ_f = 0.79 (+0.07/−0.12), from [GWTC-2.1 Table VIII](https://www.alphaxiv.org/abs/2108.01045).
- GW200208_222617: M_f = 61, z = 0.66, χ_f = 0.83 (+0.14/−0.26), from [GWTC-3 Table IV](https://www.alphaxiv.org/abs/2111.03606).
- The detector masses 145.00 and 101.26 reproduce.

The spin 0.82 used for GW190519 is a declared benchmark rather than the posterior median. GWTC-3 describes GW200208_222617 as multimodal with network SNR 7.4, so its medians are a weak template anchor.

**G6G-02 (VERIFIED_PASS).** An independent Kerr tortoise integration, with the wall one Planck proper length outside r+, gives delays of 0.730457 s and 0.515871 s. The spin-control delays also reproduce, all to 3e-12 s.

**G6G-03 (MINOR).**
- My Leaver continued-fraction solver reproduces the literature values at a = 0 (0.373672 − 0.088962i) and a = 0.9.
- It gives f220 = 133.61 Hz and 193.65 Hz. The audited 133.30 Hz and 193.06 Hz are BCW-fit values (−0.23% and −0.31%).
- At the spin endpoints the fit is off by +0.72% (a = 0.57) and −0.44% (a = 0.97).
- The delays are measured from r* = 0. Measured from the photon orbit they would be 6.2 ms and 4.6 ms shorter, which is inside the ±98.7 ms and ±72.9 ms windows.

**G6G-04 (MAJOR).** I wrote an independent matched filter: Welch PSD, whitened complex SNR, the statistic max over a common offset of |z_H|² + |z_L|², and 72 off-source windows.
- **GW190519.** p = 0.041 with a 4 s Welch segment. Across a 16-variant grid (segment length, Tukey α, merger gate), p ranges over 0.014–0.110. The audited 0.151 lies outside that range, and the result crosses 0.05 depending on the segment length.
- **GW200208.** p ranges over 0.288–0.959, against the audited 0.945.
- **Near-merger controls.** Control windows between 1.6 s and 0.6 s before the merger reach p = 0.014–0.027 in every variant, for both events. The far-off-source background therefore does not calibrate the region the test is applied to.

"No significant first-echo excess" is not a calibrated statement on this evidence. Nor is any claim of an excess: with a two-event trials factor, p = 0.041 is not significant either. The honest summary is that the test is inconclusive and sensitive to analysis choices.

**G6G-05 (MINOR).**
- "Passed the waveform grid control" means that two grid resolutions agree (overlap above 0.99999999) and that the inputs are pinned.
- A single time offset is shared by H1 and L1, even though the inter-site delay can reach 10 ms, about one damping time (9.6 and 6.8 ms). This costs sensitivity; it does not create false positives.

### P5 · Lean and tests ([p5_lean_and_tests.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p5_lean_and_tests.py), [p6_hygiene_audited.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate56-subaudit-2026-12-02/p6_hygiene_audited.py))

**G6L-01 (VERIFIED_PASS).**
- The committed `wave14_gate5_6.lean` compiles under Lean 4.36.0 with rc 0, 0 warnings and 0 `sorry`.
- `ikkt_radial_orders` depends on no axioms; the other three theorems depend on [propext, Classical.choice, Quot.sound].
- All 7 statement mutations are rejected: 54→55, 120→121, saddle RHS, saddle coefficient, gain bound, non-negativity and factor sign.
- Concrete instances of every premise set compile, so no theorem is vacuous.

**G6L-02 (MINOR).** Everything is stated over Int or Nat:
- The saddle equivalence is a factor-60 identity, with no instance at the complex root.
- `passive_pole` proves (g_n γ)² ≤ g_d² (γ² + δ²) for 0 ≤ g_n ≤ g_d. That is |R| ≤ 1, with no γ > 0 (causality) hypothesis, even though the docstring says "causal".
- The thawing statement is a ring identity; monotonicity is not stated.

The audited text correctly calls this algebra only.

**G6T-01 (MAJOR).**
- The audited suite passes (12 passed in 13.4 s, offline uv environment).
- In a temporary copy, three JSON mutations still pass:
  - ΛCDM χ² raised by 100 in every group, with the derived fields kept consistent;
  - the tilted-rule real part set to 0.06, with its pass flag kept;
  - GW190519 p set to 0.001 and its grid match to 0.981.
- Only "thawing worse than ΛCDM" is caught.
- No Gate 6 χ², SU(2) spectral value or GW p-value is recomputed by the suite. The R-hat bound of 1.08 sits just above the observed 1.072.

**G6T-02 (VERIFIED_PASS).**
- A case-insensitive scan of all 31 committed files finds no banned token. The audited test matches case-sensitively, a latent weakness only.
- Both PDFs embed only ArialMT and Arial-BoldMT.
- All six JSON files parse as strict JSON.
- decisions.tsv has no duplicate rows.

## Release blockers

1. **G6G-04.** Do not release the GW190519 and GW200208 nominal echo p-values (0.151, 0.945) or the headline "no significant first-echo excess". An independent filter does not reproduce them, and the test is not calibrated near the merger. Report the analysis-choice range and call the result inconclusive, or calibrate with near-merger off-source windows and injections.
2. **G6T-01.** Do not cite the audited test suite as verification of the Gate 6 χ² table, the SU(2) spectral values or the GW p-values. Its tests re-read the stored JSON.

Fix before reuse (not blocking on their own):
- **G5A-05.** State the SU(2) agreement as complex: Re −0.10 SE, Im −0.65 SE, complex relative error 1.4e-4. Make the flag test both parts.
- **G5A-06.** Remove the HMC 2% pass/miss statements.
- **G6F-04.** Reuse the posterior intervals only with the R-hat > 1.01 caveat.
- **G5A-09.** Label the radial-slice intersection result in the JSON and the ledger.

## Recommendations to the lead (the decisions are the user's)

- **Gate 5a: HOLD.** Gate 5b stays locked. This audit gives no ground to change that, and no ground to kill the branch.
- **Gate 6 cosmology: the χ² table and the thawing preference reproduce.** The preference is 1.4–3.3σ for one parameter, depends on the SN sample, and is weaker than CPL in every combination.
- **Gate 6 GW echoes: do not certify** until the p-values are calibrated as described above.
- These checks are limited, finite-regulator tests. They are not evidence of full gravitational consistency. Paper I's and Paper II's nonlinear regulators are not compared or equated anywhere here.

## Reproduction

From this folder, with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`:

```sh
python3 p1_ikkt_independent.py            # ~40 s
python3 p1b_complex_reference.py          # ~20 s
python3 p2_data_fidelity.py               # needs the Gate 0 cache
W15_JOBDIR=/tmp/p3jobs sh -c '(for s in fits nofs8 profile; do python3 p3_cosmology_independent.py list $s; done) | xargs -P 6 -L 1 python3 -W ignore p3_cosmology_independent.py one'
W15_JOBDIR=/tmp/p3jobs python3 p3_cosmology_independent.py merge   # about 1.9 h of single-job CPU time in total
python3 p3c_fit_analysis.py
python3 p3b_chain_diagnostics.py          # needs the archived chains of run d316c0e3
python3 p4_gwosc_independent.py           # needs the pinned GWOSC supplement
python3 p5_lean_and_tests.py              # needs uv and the offline wheel cache
python3 p6_hygiene_audited.py
python3 build_audit_ledger.py
python3 make_figure.py
python3 -m pytest -p no:cacheprovider -W error -v test_wave15_track15a_gate56.py
```

The test file re-checks the key numbers. It reruns:
- the SU(2) exact quadrature at low order;
- the Leaver solver;
- the profile interval and the Δχ² values from the stored fits.

It also enforces the hygiene rules: case-insensitive token scan, strict JSON, unique decision rows, Arial-only PDF, and a clean compile of the independent Lean file.

## Honest Open Limits

- **SU(3) and HMC were not recomputed.** The SU(3) angular overlap (ESS 2.76), the SU(3) radial rule and the HMC chains are taken from the audited JSON. The Gate 5a HOLD recommendation does not depend on them, but they are unverified here.
- **The Kerr (2+1)D evolution was not rerun.** I checked the template's spectral peak, delay and frequency, not the propagator. The injection-recovery fractions (90.3% and 88.9%) and the 0.99999999 grid overlaps are unaudited.
- **The matched filter is my own implementation.** My GW p-values come from a different implementation and could themselves be biased. The finding rests on the spread across reasonable variants and on the near-merger controls, not on my point value. The five control windows per variant are correlated, so their low p-values are suggestive rather than a calibrated rate.
- **No new MCMC was run.** Convergence is judged on the archived chains, and the intervals are checked against a profile likelihood only for A in two combinations.
- **Nothing was re-downloaded.** Data fidelity is established against the Gate 0 manifest and cache, not against the remote archives. The GWOSC supplement is checked only against its own pinned hashes.
- **External values come from the papers.** The Planck compressed-prior values and the catalog parameters were compared against the published tables through a paper reader, not against machine-readable releases.
- **The cross-covariance is an assumption.** The ρ = ±0.3 DESI–SDSS correlation is a stress test, not a published covariance.
- **The Euclid forecast and the instrument scenarios were not audited.**
- **One profile job crashed and was rerun.** Profile point DR1 + Pantheon+ at A = 0.28 segfaulted twice with 2 BLAS threads and completed on a single-threaded rerun. It lies 18.8 above the minimum and does not affect the interval.
- **The phase-dropping estimators are not exhaustive.** The four I tested are the natural ones. An arbitrary estimator could in principle match the real part by accident; the imaginary-part agreement is what excludes that for the audited rule.
