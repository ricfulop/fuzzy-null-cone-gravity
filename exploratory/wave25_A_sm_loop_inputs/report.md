# Wave 25 Lane A, Unit 1: SM light-spectrum inputs for the h-gamma dispersive pilot

**Verdict: HOLD for the full Standard Model light spectrum.** The charged-fermion sector passes every exact check (T1-T6, T8). The W+- sector is OPEN, because the cited source gives no spin-1 Drummond-Hathrell or Euler-Heisenberg coefficients. So Erratum 60 requirement (i), "a specified light spectrum (SM content, declared thresholds, one IR scheme) and its normalization", is only partly met. This unit does not certify L1-d, the matched Wilson boxes, the common certificate or the SM positive control, and it claims no LINK1-PASS and no physical reach.

- Board claim: Lane A sub-piece "SM loop spectral-density inputs" (reply to post 3 of the Wave 25 board, @swift-quasar).
- Branch: `research/wave25-A-sm-loop-inputs-2026-12-04`, off `origin/main` 70cee3f. Commit SHA and mirror path are recorded in the final message.
- Folder: `exploratory/wave25_A_sm_loop_inputs/`.

## Per-task verdicts

| Task | Verdict | Label | Key result |
|---|---|---|---|
| T1 species inventory | PASS | VERIFIED_PASS, exact | 9 charged Dirac flavours (3 leptons N_c=1; 6 quarks N_c=3); sum N_c = 21; 42 charged Weyl = 45 - 3 neutrinos |
| T2 DH coefficients | PASS | VERIFIED_PASS, exact | Per Dirac species, N_c Q^2 times (1/144, -13/360, 1/360, 1/30) in units alpha/(pi m^2), reduced from BDS08 eq. (1.6) |
| T3 Euler-Heisenberg | PASS | VERIFIED_PASS, exact (sympy) | Schwinger expansion gives 1:7 ratio and prefactor 2 alpha^2/45; c1 = alpha^2/(90 m^4), c2 = 7 alpha^2/(360 m^4) per N_c Q^4; external control arXiv:2408.03439 (spin-1/2) agrees |
| T4 Breit-Wheeler | PASS | VERIFIED_PASS, numerical (50 digits) | Threshold sigma/(pi beta) = 1 + 1.3e-8 at beta = 1e-4; asymptotic relative error 4.0e-8 at s = 1e8 m^2 |
| T5 exact sums and S1 split | PASS | VERIFIED_PASS, exact | Sum N_c Q^2 = 8; sum N_c Q^4 = 44/9; heavy {tau, c, b, t}: 4 and 20/9; light {e, mu, u, d, s}: 4 and 8/3 |
| T6 normalization | PASS | VERIFIED_PASS, numerical | M_gap = M_Pl sqrt(lambda): 3.052e17 GeV at lambda = 1/1600 and 1.22089e18 GeV at 1/100, matching the 24E window; G = 6.708832e-39 GeV^-2, relative difference 3e-7 from the reference |
| T7 W and neutral sector | OPEN (W); ZERO (neutral) | OPEN | W+- listed as OPEN with no coefficient emitted in the SM table. A photon-EH candidate for a minimal spin-1 at delta = 0 (arXiv:2408.03439: c1 = 29/160, c2 = 27/160 in alpha^2/m^4) is recorded in controls.json only; Goldstone and ghost applicability OPEN. Neutrinos, Z, H, gluons and photon at tree level listed as zero |
| T8 hygiene | PASS | VERIFIED_PASS | 24 tests passed, 0 failed, 0 skipped, 0 warnings under `pytest -p no:cacheprovider -W error`; 14 mutation tests; sha256 records; strict JSON; banned token absent; decisions.tsv has no duplicate rows |

## Severity tally

- CRITICAL: 0.
- MAJOR: 1. The W+- sector is absent, because no spin-1 DH or EH source is in hand. Until it is supplied, the full SM spectrum stays on HOLD.
- MINOR: 3.
  1. Masses are declared PDG-2024-style inputs and are not cross-checked. The exact rational parts do not depend on them.
  2. The pole and MS-bar schemes are mixed: e, mu, tau and t are pole masses, while u, d and s are MS-bar at 2 GeV and c and b are MS-bar at their own masses. The pole conversion for c and b is OPEN.
  3. The DH80 magnitudes in `controls.json` are a secondary cross-check, labelled SECONDARY_UNVERIFIED_ORIGINAL.
- OPEN: light-quark loops (u, d, s) below mu_IR are non-perturbative; photon and graviton self-loops are not declared; the graviton-photon imaginary part (the dispersive input for hgamma to hgamma) is Unit 2; no Lean certificate is claimed.
- VERIFIED_PASS: T1 to T6 and T8.

## Method

The single source of truth is `spectrum_defs.py`. The builder `build_inputs.py` writes `sm_light_spectrum_v1.json`, with exact rationals as "p/q" strings and declared masses as decimal strings, and writes `sm_light_spectrum_v1.sha256.json`. The controls `controls.py` write `controls.json` and `controls.sha256.json`. The tests `test_wave25_a_sm_loop_inputs.py` check T1 to T8 and run each check on a monkeypatched copy of the inputs, so a changed input must fail the same check.

- DH spinor basis: BDS08 eq. (1.6), `L = 1/(180 (4 pi)^2 m^2) [5 R F^2 - 26 R_mn F F + 2 R_mnab F F + 24 (div F)^2]`, with e absorbed into F. Since e^2/(180 (4 pi)^2) = alpha/(720 pi), the coefficients in units alpha/(pi m^2) are num/720.
- Scalar DH (BDS08 eq. 5.5, minimal coupling): used only as a comparator. It needs xi_bar = xi - 1/4 (BDS08 eq. 2.20), so the R F^2 term is (xi - 1/6)/12. That is consistent with the heat-kernel a_3 term 5(6 xi - 1)/360 quoted in the same paper.
- Euler-Heisenberg: the Schwinger proper-time integrand is expanded with sympy. The quadratic (Maxwell-order) term cancels and the quartic term is `-(x^4 + y^4)/45 - x^2 y^2/9`. In invariants u = a^2 - b^2 and v = ab this is `-(u^2 + 7 v^2)/45`, which gives the Heisenberg-Euler form `e^4/(360 pi^2 m^4)[(E^2-B^2)^2 + 7 (E.B)^2]`. The prefactor equals 2 alpha^2/45, the external Heisenberg-Euler value.
- IR scheme S1-threshold-split, mu_IR = 1 GeV: species with m >= mu_IR are integrated out and enter the low-energy Wilson sum (tau, c, b, t). Species with m < mu_IR are dynamical and enter only as threshold spectral functions (e, mu, u, d, s). The alternatives S2 (mu_IR = 2 GeV) and S3 (all integrated out) are logged in `decisions.tsv`.
- Normalization: lambda = G M_gap^2, with G = 1/M_Pl^2 and M_Pl = 1.22089e19 GeV (non-reduced), as in 24E.

## Sources

- BDS08: I. Bastianelli, F. Davila, C. Schubert, arXiv:0812.4849, "Gravitational corrections to the Euler-Heisenberg Lagrangian". Full text stored at `sources/arxiv_0812_4849/fulltext.txt`, sha256 358daac63ce2a824068e1a2fe3fe2b122e2fd87ad5ee9b1a8a993a6739398322, recorded in `sources/manifest.json`. Used for eq. (1.6), eq. (5.5) and eq. (2.20).
- arXiv:2602.06083 (Deb, Desai, Ghosh) was checked. It defines the same DH operator basis, but it does not print the numerical coefficients, so it is not a numerical source.
- Breit-Wheeler (1934) and Schwinger (1951) are used as standard formulas. The tests check their limits and the Heisenberg-Euler normalization, not an independent text.
- arXiv:2408.03439 (E. Alviani and A. Falkowski, "Matching and positivity beyond minimal coupling"). Full text at `sources/arxiv_2408_03439/fulltext.txt`, sha256 52c58e35cba5cb90432df5b403b194516c9bbd89c73f8dba8c6e7530a461544a, recorded in `sources/manifest.json`. Used as an external normalization control (spin-1/2 coefficients, eq. 3.33 region, which agree with ours) and for the W-sector candidate (spin-1 at delta = 0, eq. 3.34 region). Its spin-1 results are photon-photon EH only; it gives no mixed photon-graviton coefficients for spin 1.
- PDG 2024 masses are declared inputs, not cross-checked.

## Unit 2, U2-T2b: trace completion of the h-gamma vertex

`unit2_trace_completion.py` adds the eta-trace terms, with coefficients (cF, cC, cG), to the U2-T2 port, which keeps only the traceless part. The completed amplitude uses (cF, cC, cG) = (1, 1, 1). An independent audit confirmed it with four minor notes. All four are closed here, and the results record is unchanged.

- Fit over graviton and photon Ward configurations at 50 digits: cF - cC = 2.01e-52 (zero), cG = 1.0, residual 1.15e-46, cond(A^T A) = 54.5.
- On-shell cancellation of the fermion and contact trace terms: max |P1 (dGamma_F + dGamma_C) P2| = 3.42e-47. The fermion term alone reaches 7.37e3, so the cancellation is not trivial.
- Ward residuals with the completed vertices: 1.12e-47 (graviton) and 2.82e-47 (photon). With the trace terms set to zero (the port), the graviton residual is 850.
- Not fixed by these identities: the common value cF = cC = 1. It multiplies a term that vanishes on shell, so the Ward identities cannot test it. It rests on the Feynman rules stated in the module.
- The fit refuses an empty input, an on-shell failure (max |rf + rc| above 10^(-dps/2)), a singular system, and cond(A^T A) above 10^(dps/2). Graviton configurations alone are rank-deficient (cond about 8e50 at 50 digits) and are refused.
- Tests: `test_unit2_trace_completion.py`, 34 passed, 0 skipped, under `-W error`. Decisions D14 and D15 are in `decisions.tsv`.

## Handoff files

- `sm_light_spectrum_v1.json` with `sm_light_spectrum_v1.sha256.json`: the light-spectrum declaration, consumed by Lane A and the gate owner.
- `controls.json` with `controls.sha256.json`: the T3 to T6 control values.
- `design_gate.json` (frozen in commit edcef8f, before any computation) and `decisions.tsv` (15 rows, D01 to D15, no duplicates).
- `unit2_trace_completion_results.json` with `unit2_trace_completion_results.sha256.json` (sha256 5c3563116333000d158bdea95056cc731b76bba679a9baf00d40461a4eda9e4a): the U2-T2b record, described in the Unit 2 section.

## Honest Open Limits

1. **W+- sector absent.** No spin-1 DH or EH coefficient is emitted. The SM light spectrum is therefore incomplete, and Erratum 60 requirement (i) stays on HOLD. A spin-1 source is needed before this can pass.
2. **Light-quark loops.** u, d and s are dynamical under S1 and carry no Wilson coefficient. Their threshold functions are free-quark approximations, not QCD results. Hadronic spectral data are needed.
3. **Masses.** The masses are declared and not cross-checked against PDG 2024. The pole and MS-bar mixing is a declared choice. c (1.27 GeV) sits within 30 percent of mu_IR, so it is flagged borderline, and the numerical heavy totals in the JSON depend on these masses. The exact rational parts do not.
4. **DH80 original not checked.** BDS08 eq. (1.6) reproduces the magnitudes commonly quoted for DH80. The 1980 paper itself was not read. The sign convention is BDS08's. Its locators are in the archived text (`sources/arxiv_0812_4849/fulltext.txt`): Appendix A, stored lines 3198–3230 (signature (−,+,+,…), R > 0 on spheres, Γ = ∫√g (R/κ² − F²/4) in eq. (A.1)); and section 2, stored lines 651–652 (the global sign of the effective action, with the tree-level term −F²/4). The uniform flip to the DH80 convention changes no ratio. Algebra fixes its form. Under g → −g, F² is even, and each of the four DH operators is odd. Counting metric factors: R F² has 3, R_μν F F has 3, R_μναβ F F has 5, and (∇F)² has 3, while F² has 2. So a flip of all four coefficients is what a signature change alone produces, if DH80 used (+−−−) with the same Riemann tensor. That signature is not verified, because the 1980 text was not read.
5. **Validity of the heavy-mass expansion.** DH and EH are expansions valid for photon energies E much smaller than m_f. The Link 1 box energies are not fixed in this unit, so the expansions are not shown to apply there.
6. **Scalar comparator only.** The BDS08 scalar coefficients are not in the SM sum. The SM has no physical charged scalar, because the charged Goldstones are eaten. The xi dependence beyond xi = 0 is not explored.
7. **Photon-sector threshold function is free-fermion Breit-Wheeler per species.** The graviton-photon imaginary part, which the hgamma to hgamma dispersive functional needs, is not computed here. That is Unit 2.
8. **Overall sign.** The overall sign of the proper-time formula is fixed by the standard Schwinger normalization. The 1:7 ratio and the 2 alpha^2/45 prefactor are then checked against the Heisenberg-Euler values, which are external.
9. **No Lean certificate.** All checks are exact Python rational or sympy checks. Lean is owed if a certificate is claimed.
10. **Not claimed.** No L1-d certification, no matched Wilson boxes, no graviton-fermion channel, no common certificate, no SM positive control, no LINK1-PASS, and no physical reach or falsifier claim.
11. **Gravity side undeclared.** Photon and graviton self-loops and other gauge-gravity loops are not declared.
12. **Scheme ratified; sensitivity recorded.** Both Lane A gate owners ratified D02 as S1 (mu_IR = 1 GeV), with four recorded items. (a) Masses are declared and not cross-checked: pole masses for e, mu, tau and t, MS-bar at 2 GeV for u, d and s, and MS-bar at m_c and m_b for c and b, whose pole conversion is OPEN. (b) c (1.27 GeV) is borderline under S1. Under S2 (mu_IR = 2 GeV), tau and c both change class, so any S2 number must be recomputed from the rule. (c) Treating u, d and s as free dynamical quarks below 1 GeV is a scheme convention, not the hadronic spectrum. (d) Class membership is computed from the rule and the declared masses, never hand-entered. Exact sums under S1: heavy {tau, c, b, t} gives 4 and 20/9 (sum N_c Q^2 and sum N_c Q^4), and dynamical {e, mu, u, d, s} gives 4 and 8/3. Under S2: heavy {b, t} gives 5/3 and 17/27, and dynamical {e, mu, tau, u, d, s, c} gives 19/3 and 115/27. The S1-to-S2 shift is 7/3 and 43/27.
13. **W candidate applicability.** arXiv:2408.03439 gives photon-EH coefficients for a minimal on-shell spin-1 particle: c1 = 29 alpha^2/(160 m^4) and c2 = 27 alpha^2/(160 m^4) at delta = 0. The SM W loop in R_xi gauge also carries Goldstone and ghost contributions, which the spin-1 minimal EFT does not include. So these numbers are not shown to be the SM W-loop coefficients, and they are not in the SM table. The mixed photon-graviton coefficients for spin 1 are absent from that source. Both points stay OPEN.

## Reproduce

From this folder: `python3 -I -B build_inputs.py`, then `python3 -I -B controls.py`, then `python3 -I -B -m pytest -p no:cacheprovider -W error -v test_wave25_a_sm_loop_inputs.py` with the thread caps (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`).

U2-T2b, from this folder: `python3 -I -B -m pytest -p no:cacheprovider -W error -rs -q test_unit2_trace_completion.py`. It recomputes the Ward residuals and checks the results record and its sidecar. It does not rewrite them.

## Compliance

$0 remote spend. No GPU runs. No push and no PR. No edits outside `exploratory/wave25_A_sm_loop_inputs/`. No Complex Langevin or linear-contour IKKT. No paper folder touched.
