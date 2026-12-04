# Wave 21 Track 21E: the conditional dark-stress bridge

**Label: CONDITIONAL, with no derived Gate 5 credit.** The test checks three added axioms (B1–B3) together with the CPL measurement model M. It does not test Paper I or Paper II. A rejection would kill only the added axioms with M; a non-rejection never confirms them. Gate 5 stays recorded as obstructed for the present postulates (O58, erratum 32).

**Missing-axiom note.** The non-phantom sign of the dark component is NOT-DERIVABLE from the present postulates (21F, X21F; erratum 31). 21E supplies the three missing axioms explicitly and freezes a test of them. No Paper I or Paper II postulate supplies B1, B2 or B3, and none is claimed. The program does not predict non-phantom dark energy. Paper II's occupation-budget projector and Paper I's nonlinear regulator are distinct and are not identified here.

**One-line verdict.** The CONDITIONAL DR3 falsifier is frozen (366e2db) before any power number. The bridge algebra is Lean-certified. The falsifier is DORMANT, because DR3 BAO is not public. It is **underpowered**: in the realistic DR2-conditioned forecast, the bridge-kill probability at the program threshold is 0.020–0.046 at the three DR2 CPL best fits (0.013–0.087 across the critical-value band). Recommendation: **HOLD**.

## Summary of findings

| # | Severity | Finding |
|---|---|---|
| F1 | **MAJOR** | The bridge kill is underpowered at DR3: in mode C, P(kill) is 0.0462, 0.0345 and 0.0200 at the Union3, DES-SN5YR and Pantheon+ CPL truths (K = 8). The frozen low-power rule triggers. |
| F2 | **MAJOR** | DR2 inheritance. Conditional on the observed DR2 BAO, P(kill) at the Lambda truth is 1.3e-3, about 4 times the unconditional track level 3.4e-4. The Lambda-variant false rejection is 3.9%. |
| F3 | **MAJOR** | The DR2-conditioned power sits almost entirely in the C4 cells (PR4 lensing variant b) with DES-SN5YR or Union3. Every Pantheon+ cell has 0 rejections in mode C. |
| F4 | **VERIFIED_PASS** | Size control. The pooled independent-stream size is 2.43e-5 (Q) and 2.45e-5 (Q_Lambda) against 2.25e-5. The corner is the supremum null in 18 of 18 cells. Grid-edge fraction is at most 5.2e-4. |
| F5 | **VERIFIED_PASS** | The emulator reproduces 17F's DR2 Q in 18 of 18 cells to 1e-6, and 17F's own DR2 null quantiles at f = 1. |
| F6 | **VERIFIED_PASS** | The independent implementation agrees: DR3 map to 2e-14, node chi2 to 4e-6, Q by continuous minimization within 0.037 of the grid Q. |
| F7 | **VERIFIED_PASS** | Lean: 26 theorems in 2 files, 0 warnings, 0 sorry, standard axioms, 10 of 10 mutations live. |
| F8 | **VERIFIED_PASS** | Freeze order. prereg_21e.json and Prereg21E.lean are byte-identical to 366e2db, which precedes the results commit. |
| F9 | **MINOR** | The chi-bar-squared critical value differs from Monte Carlo by -0.77 to +0.49 in Q. The sensitivity scenarios use chi-bar. |
| F10 | **MINOR** | Mode U familywise power is only bounded ([0.59, 1] at T_Union3), because the frozen design simulates cells independently. |
| F11 | **MINOR** | Process deviations, corrected before any result was used: a first C1 pass at 200,000 calibration sims was rerun at the frozen 1,000,000; three CPU entries (729 s in total) are estimates, not metered. |
| F12 | **OPEN** | Qualifications Q1–Q4 (layout map, DR3 emulator accuracy, exact-vs-emulator Q, CAMB settings) can only be checked on DR3. |
| F13 | **OPEN** | The template identity `hTmpl` (B2 plus a matched anchor gives template = true matter) is a premise of the Lean measurement theorem, not certified. |

**Severity tally:** **CRITICAL** 0, **MAJOR** 3, **MINOR** 3, **VERIFIED_PASS** 5, **OPEN** 2.

## Per-task verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| Task 0 (freeze) | DONE, VERIFIED_PASS | commit 366e2db1e02376aaad0ffcec3e2d5c3bc359c03d; prereg sha256 cdf29a19...; frozen 2026-12-04T02:06:29Z, before any power number |
| Task 1 (Lean) | DONE, VERIFIED_PASS (one stated premise not certified) | Bridge21E.lean: 16 theorems (15 public); Prereg21E.lean: 10; 10 live mutations |
| Task 2 (power) | DONE; the falsifier is UNDERPOWERED | mode C kill 0.046 / 0.035 / 0.020 at the CPL truths; false kill at Lambda 1.3e-3; size 2.43e-5 |
| Task 3 (DR2 status) | DONE; context only, not a test | 17F C4 Q 12.12 (Union3), 11.82 (DES-SN5YR), 6.39 (Pantheon+); this freeze's arithmetic gives p_prog 0.12 |
| Task 4 (DR3 blind) | DONE; DR3 BAO NOT PUBLIC | release metadata only; falsifier DORMANT |

## Task 0. Pre-registration freeze

**Task 0 verdict: DONE (VERIFIED_PASS).** Commit `366e2db1e02376aaad0ffcec3e2d5c3bc359c03d` contains only `prereg_21e.json` (sha256 `cdf29a1935787e1dbafd8b67a45d6c7797f1120bbb78f73e0d3953e33251408a`) and `Prereg21E.lean`. Its parent is clean main `35f67a9`, and the quarantined commits are not ancestors. The tests compare both files byte for byte with the freeze commit.

The frozen content:

- **Axioms.** B1 (renormalized local dark stress with $\rho_D > 0$), B2 (separately conserved, chosen before the look) and B3 (component entropy with $\dot S_D \ge 0$ and $\dot\rho_D = -C\dot S_D$, $C > 0$). The exchange variant was rejected because no exchange law or matter anchor is supplied, and exchange can mimic phantom (21F V3).
- **Measurement model M.** CPL. The kill tests B1–B3 together with M.
- **Statistic.** 17F's A_L-free Q, unchanged, plus the nested Lambda-exhaustion statistic $Q_\Lambda$, combined by closed testing.
- **Familywise rule.** Union bound over C2–C6 (21F's fallback, because X17F O3 left the joint covariance unvalidated), Bonferroni over the three SN samples, then the program multiplicity $K = 8$.
- **Per-cell level.** $\alpha' = 0.0027/(8 \cdot 3 \cdot 5) = 2.25\times10^{-5}$.
- **Kill criterion and qualifications.** Q1–Q5; any failed qualification gives HOLD.
- **Outcome labels.** KILL_BRIDGE / KILL_LAMBDA_ONLY / NOT_REJECTED / HOLD / DORMANT.

**Program-wide multiplicity (erratum 32).** The freeze counts $K = 8$ frozen data-facing tests with rejection rules, this one included: 17F-echo, 17F-wz, 17F-bao-z0.934, 19F-dr3-bao, X19F-addendum, 19F-GW250114-echo, 21F-conditional-protocol and 21E. The conditional-only count is 4. The threshold multiplies the track familywise p by $K$. This track therefore spends $0.0027/8 = 3.375\times10^{-4}$, and $K = 4$ and $K = 1$ are reported as sensitivity only. Earlier tests were frozen at 0.0027 each without such a correction, so the program-wide bound over the listed tests is not 0.0027. A program alpha-spending ledger is recommended to the orchestrator.

`Prereg21E.lean` certifies the fixed decision logic:
- $K = 8$ matches the list, and the multiplier is 120.
- The threshold edge is exact at 225/10^7.
- Closed testing never kills the bridge without the Lambda rejection (`killImpliesLambdaKill`, `gatedWithoutLambda`).
- DORMANT before release, HOLD on a failed qualification.
- No derived credit for any verdict.

## Task 1. The Lean certificate (certified)

**Task 1 verdict: DONE (VERIFIED_PASS for the algebra). One premise of the measurement theorem, `hTmpl`, is stated, not certified.**

File `Bridge21E.lean`, pure `Init`, Lean 4.36.0:
- 16 theorems (15 public, 1 private helper);
- 0 warnings, 0 `sorry`, no `native_decide`;
- `#print axioms` gives exactly {propext, Classical.choice, Quot.sound} for every public theorem (`lean_check.json`).

The statements hold in an arbitrary ordered field `F`, so the reals are one model; the witnesses are over `Rat`.

**What is proved.**

| Theorem | Statement |
|---|---|
| `bridgeNonPhantom` | B1, B2 (separately conserved) and B3 at one instant, with $H > 0$, give $\rho_D + p_D \ge 0$ and $1 + w_D \ge 0$. |
| `bridgeNonPhantomEverywhere` | The same at every instant of an arbitrary index type, i.e. at every z of the domain. |
| `measuredEqualsDark` | Under the separately conserved B2 and a matched template, the measured $w_{\rm fit}$ equals $w_D$. |
| `measuredNonPhantom` | Hence $1 + w_{\rm fit} \ge 0$. |
| `cplNonPhantomIff` | On $0 < a \le 1$ (as frozen): $w_0 + w_a(1-a) \ge -1$ for all $a$ iff $w_0 \ge -1$ and $w_0 + w_a \ge -1$. |
| `cplNonPhantomIffClosed` | The same on $0 \le a \le 1$. |
| `lambdaImpliesBridge`, `lambdaSaturates` | B-Lambda satisfies B1–B3 with $\dot S_D = 0$ and saturates the bound ($1 + w = 0$). |
| `dropExpansion`, `dropDensity`, `dropConservation`, `dropPositiveC`, `dropSecondLaw`, `dropConstitutiveLaw` | Each premise of `bridgeNonPhantom` is necessary: a rational point satisfies all the others with $1 + w_D < 0$. |
| `exchangeBreaksMeasurement` | With an exchange law, a separately conserved template that misses the true matter ($\rho_S = 1/2$, $\rho_{\rm tmpl} = 1$) gives $1 + w_{\rm fit} = -1$ while $1 + w_D = 0$. |

**The premises, exactly.** All quantities are values at one instant $t$ of an FRW background.

| Premise (Lean name) | Content | Source |
|---|---|---|
| `hH` | $H > 0$ | Background premise (expanding late universe), not one of B1–B3. Necessary (`dropExpansion`). |
| `hRho` | $\rho_D > 0$ | B1. Necessary (`dropDensity`). |
| `hEos` | $p_D = w_D\,\rho_D$ | B1, the definition of $w_D$. |
| `hCons` | $\dot\rho_D + 3H(\rho_D + p_D) = 0$ | B2 (separately conserved). Necessary (`dropConservation`). |
| `hC` | $C > 0$ | B3. Necessary (`dropPositiveC`). |
| `hS` | $\dot S_D \ge 0$ | B3. Necessary (`dropSecondLaw`). |
| `hLaw` | $\dot\rho_D = -C\,\dot S_D$ | B3. Necessary (`dropConstitutiveLaw`). |
| `hTot`, `hTotDot` | $\rho_{\rm tot} = \rho_S + \rho_D$, and the same for time derivatives | B1 additivity of the source (measurement theorem only). |
| `hSCons` | $\dot\rho_S + 3H(\rho_S + p_S) = 0$ | B2 for the standard components (measurement theorem only). |
| `hTmpl` | $\rho_{\rm tmpl} = \rho_S$ | **Premise, not certified.** B2 plus a template anchored at the true standard density gives this by uniqueness for $\dot\rho = -3H(1 + w_S)\rho$; pure `Init` has no real analysis. |
| `hTmplCons` | $\dot\rho_{\rm tmpl} + 3H(\rho_{\rm tmpl} + p_S) = 0$ | The template is a separately conserved fluid with the standard pressure. |
| `hFit`, `hFitDot` | $\rho_{\rm fit} = \rho_{\rm tot} - \rho_{\rm tmpl}$, and the same for derivatives | Definition of the fitted dark density. |
| `hW` | $3H\rho_{\rm fit}(1 + w_{\rm fit}) = -\dot\rho_{\rm fit}$ | Definition of the measured $w$. |

**Live mutations (10 of 10 break compilation, `lean_check.py`).**
- M1: $H > 0$ weakened to $H \ge 0$.
- M2: $\dot S_D \ge 0$ flipped.
- M3: strict conclusion $1 + w_D > 0$, false at Lambda.
- M4: template no longer equal to the true matter.
- M5: CPL endpoint $w_0 + w_a$ replaced by $w_0 + 2w_a$.
- M6: the `dropExpansion` witness with $H = +1$.
- M7: the exchange witness with the template matched.
- P1: per-cell edge 2.26e-5.
- P2: $K = 4$.
- P3: a kill without the Lambda rejection.

**What the Lean does not cover.**
- The analytic step behind `hTmpl`.
- The likelihoods, the emulator and the Monte Carlo.
- Whether CPL is adequate for a B1–B3 dark sector. M is part of what the kill tests.

## Task 2. Power analysis (numerical)

**Task 2 verdict: DONE. The frozen CONDITIONAL falsifier is UNDERPOWERED at DR3.** In the realistic forecast (mode C), the probability that DR3 kills the bridge at the program threshold is at most 0.046 at every DR2 CPL best fit. The frozen low-power rule therefore applies: this test is underpowered, at every DR3 volume ratio in the frozen band (kill at most 0.007 at 1.4 and at most 0.11 at 2.0). X19F found a related blind freeze near-powerless; 21E is in the same class for the bridge kill.

### Set-up and provenance

**DR3 precision.** $C_3 = (V_2/V_3)\,C_2$ on the 13-entry DESI DR2 BAO covariance (sha256 `252a1432...`), uniform across tracers. The central ratio is $V_3/V_2 = 5/3$ ($f = 0.6$); 1.4 and 2.0 are the sensitivity cases. Sources, verified through alphaXiv before the freeze:
- arXiv:2503.14738 (DESI DR2 BAO): DR2 is the first three years of operation, with Table III effective volumes;
- arXiv:1611.00036 (DESI Final Design Report): the five-year baseline survey;
- the official desi.lbl.gov page: releases planned for data through Y1, Y3 and Y6;
- 19F's audited volume forecast (32bc5ed, X19F 4f1a30f).

DR3 contains the DR2 volume, so $d_3 \mid d_2 \sim N(f d_2 + (1-f) m_T,\ f(1-f) C_2)$.

**Emulator.** 17F's audited emulator, read-only and sha256-pinned:
- grids `grid_g3000.npz` (`c6c53f3f...`) and `grid_g6400.npz` (`779af98d...`);
- fits `cosmo_fit_results.json` (`7456a7af...`);
- code copied with provenance lines from 17F 7623682 `cosmo_grid.py` (`fa712b68...`) and `cosmo_like.py` (`93f91e1e...`), audited by X17F ef74368.

It is a 16 x 19 CAMB node grid in $(w_0, w_a)$, exact at the nodes and bicubic between, with every other parameter (A_L included) profiled linearly through the node Jacobians. DR3 enters through the BAO rows of the DR2-whitened residuals and Jacobians, divided by $\sqrt f$, since $\mathrm{chol}(f C_2) = \sqrt f\,\mathrm{chol}(C_2)$. At $f = 1$ the emulator reproduces 17F's observed Q in all 18 cells to 1e-6 (`dr2_check.json`).

**Simulation modes.**
- **U (design):** every block (CMB, SN, DR3 BAO) drawn fresh at the truth; cells simulated independently, so familywise power is only bounded.
- **C (realistic):** CMB and SN fixed at the observed data, and the DR3 BAO drawn given the observed DR2 BAO. One draw is shared by all cells, so familywise frequencies are exact joint frequencies.
- **F (diagnostic):** CMB and SN at the observed data, and fresh DR3 BAO at the truth, independent of DR2.

**Truths.**
- CPL truths: the C4 unrestricted-CPL best fits $T_{\rm Union3} = (-0.696, -0.930)$, $T_{\rm DES} = (-0.770, -0.736)$ and $T_{\rm Pantheon+} = (-0.853, -0.506)$.
- Nulls: $N_\Lambda = (-1, 0)$, the face points $(-0.85, -0.15)$ and $(-1, 0.30)$, and the three C4 non-phantom constrained fits.
- Nuisance truth: the linear profile of each cell's observed data at fixed $(w_0, w_a)$.

**Calibration.**
- 1,000,000 Lambda-corner simulations per cell (all 18 cells) set the critical values.
- An independent 1,000,000-simulation stream per cell measures the size.
- The other 8 tested nulls (100,000 each) confirm that the corner is the supremum.

Under the frozen MC rule $(k+1)/(N+1) \le \alpha'$, the critical Q is the 22nd largest of $10^6$. Its uncertainty is the binomial order-statistic band, and every power number is also reported at both band ends.

### Calibration (VERIFIED_PASS)

| Cell | m | DR3 cone angle | q_crit MC [95% band] | chi-bar | Q_Lambda crit MC [band] | size Q (k of 1e6) | size Q_Lambda | edge frac |
|---|---|---|---|---|---|---|---|---|
| C1 DES-SN5YR | 310 | 0.618 | 20.34 [19.40, 21.14] | 19.97 | 21.16 [20.80, 22.21] | 16 | 20 | 6.0e-06 |
| C1 Pantheon+ | 312 | 0.648 | 20.20 [19.27, 21.13] | 19.95 | 21.77 [20.71, 23.36] | 30 | 21 | 4.0e-06 |
| C1 Union3 | 311 | 0.544 | 20.37 [19.36, 21.74] | 20.01 | 21.69 [20.77, 22.87] | 20 | 23 | 5.2e-04 |
| C2 DES-SN5YR | 316 | 0.617 | 19.93 [19.16, 20.90] | 19.97 | 21.56 [20.90, 22.32] | 21 | 17 | 6.0e-06 |
| C2 Pantheon+ | 318 | 0.648 | 19.51 [18.90, 21.65] | 19.95 | 21.30 [19.87, 22.60] | 29 | 24 | 4.0e-06 |
| C2 Union3 | 317 | 0.544 | 19.59 [18.82, 20.61] | 20.01 | 21.47 [20.51, 22.70] | 32 | 19 | 4.3e-04 |
| C3 DES-SN5YR | 325 | 0.617 | 20.01 [19.45, 20.60] | 19.97 | 21.83 [20.97, 22.70] | 24 | 22 | 9.0e-06 |
| C3 Pantheon+ | 327 | 0.648 | 19.66 [19.07, 20.17] | 19.95 | 20.50 [20.02, 21.34] | 34 | 37 | 3.0e-06 |
| C3 Union3 | 326 | 0.544 | 19.87 [19.18, 21.09] | 20.01 | 20.85 [19.96, 21.60] | 26 | 32 | 4.3e-04 |
| C4 DES-SN5YR | 318 | 0.629 | 19.90 [18.87, 20.41] | 19.96 | 21.17 [20.41, 22.64] | 23 | 32 | 1.0e-06 |
| C4 Pantheon+ | 320 | 0.654 | 19.79 [19.10, 21.03] | 19.94 | 21.83 [20.53, 23.34] | 14 | 16 | 0.0e+00 |
| C4 Union3 | 319 | 0.547 | 19.52 [18.51, 20.12] | 20.01 | 21.17 [20.41, 21.81] | 30 | 30 | 1.0e-04 |
| C5 DES-SN5YR | 346 | 0.619 | 20.74 [20.06, 21.81] | 19.96 | 21.81 [20.76, 22.76] | 17 | 19 | 2.0e-06 |
| C5 Pantheon+ | 348 | 0.648 | 19.74 [18.94, 20.85] | 19.95 | 21.91 [20.91, 23.05] | 29 | 17 | 2.0e-06 |
| C5 Union3 | 347 | 0.543 | 19.99 [18.80, 21.46] | 20.01 | 21.35 [20.64, 21.88] | 21 | 34 | 3.0e-04 |
| C6 DES-SN5YR | 317 | 0.616 | 20.09 [19.11, 21.28] | 19.97 | 22.12 [21.29, 22.87] | 19 | 17 | 1.0e-06 |
| C6 Pantheon+ | 319 | 0.645 | 19.69 [18.89, 20.18] | 19.95 | 20.46 [19.83, 21.31] | 22 | 27 | 1.0e-06 |
| C6 Union3 | 318 | 0.540 | 20.17 [19.25, 20.87] | 20.01 | 21.27 [20.46, 22.17] | 24 | 24 | 3.0e-04 |

- The critical Q at K = 8 is 19.5–20.7, against the chi-bar-squared asymptote of 19.94–20.01. The critical $Q_\Lambda$ is 20.5–22.1, against $\chi^2_2$ at 21.4.
- Pooled over the 15 decision cells on the independent streams, the size is 365/15,000,000 = 2.43e-5 for Q and 2.45e-5 for $Q_\Lambda$, against 2.25e-5. The excess is within the spread expected from estimating each critical value from 22 exceedances.
- The corner is the supremum null in all 18 cells. Its independent-stream exceedance of its own 0.999 quantile is at least 9.7e-4, while the other nulls give at most 3.3e-4, and no other null has more than 2 of 100,000 rejections at K = 8.
- The grid-edge fraction at the corner is at most 5.2e-4, inside qualification Q5 (≤ 1%).

### Power and false-positive rates, mode C (the realistic forecast)

Program level, K = 8, 100,000 joint draws per truth. Brackets give the 95% Clopper-Pearson interval. The band column gives the kill probability with every cell's critical value at the upper or lower end of its 95% band. The family columns give the Q rejection by the five decision combinations of that SN sample.

| Truth | kill [CP 95%] | kill across the critical-value band | Q program | Q_Lambda program | Lambda-only kill | DES-SN5YR family | Pantheon+ family | Union3 family |
|---|---|---|---|---|---|---|---|---|
| T_Union3 | 0.0462 [0.0449, 0.0475] | 0.0326 to 0.0871 | 0.0462 | 0.4952 | 0.4490 | 0.0407 | 0.0000 | 0.0274 |
| T_DES | 0.0345 [0.0333, 0.0356] | 0.0240 to 0.0667 | 0.0345 | 0.3768 | 0.3423 | 0.0315 | 0.0000 | 0.0181 |
| T_PantheonPlus | 0.0200 [0.0191, 0.0209] | 0.0134 to 0.0416 | 0.0200 | 0.2396 | 0.2196 | 0.0184 | 0.0000 | 0.0096 |
| N_Lambda | 0.0013 [0.0011, 0.0016] | 0.0008 to 0.0038 | 0.0013 | 0.0386 | 0.0373 | 0.0012 | 0.0000 | 0.0007 |
| N_face_sum | 3.0e-05 [6.2e-06, 8.8e-05] | 2.0e-05 to 0.0002 | 3.0e-05 | 0.0573 | 0.0573 | 2.0e-05 | 0.0000 | 2.0e-05 |
| N_face_w0 | 0.0000 [0.0000, 3.7e-05] | 0.0000 to 0.0000 | 0.0000 | 0.0037 | 0.0037 | 0.0000 | 0.0000 | 0.0000 |
| N_constrained_Union3 | 0.0005 [0.0004, 0.0007] | 0.0003 to 0.0013 | 0.0005 | 0.0427 | 0.0422 | 0.0004 | 0.0000 | 0.0003 |
| N_constrained_DES | 0.0004 [0.0003, 0.0005] | 0.0001 to 0.0010 | 0.0004 | 0.0440 | 0.0437 | 0.0002 | 0.0000 | 0.0003 |
| N_constrained_PantheonPlus | 0.0007 [0.0006, 0.0009] | 0.0004 to 0.0019 | 0.0007 | 0.0413 | 0.0405 | 0.0005 | 0.0000 | 0.0005 |

**Reading the table.**

1. **Power is low** (F1, MAJOR). At its own CPL best fit, each SN family rejects the non-phantom region with probability 0.027 (Union3), 0.032 (DES-SN5YR) and 0 (Pantheon+). The program-level kill is at most 0.046, or 0.087 at the unfavourable end of the critical-value band. The test is underpowered.
2. **DR2 inheritance** (F2, MAJOR, the mandatory disclosure). The unconditional size is controlled, but DR3 is not independent of DR2. Given the DR2 BAO already observed:
   - the kill probability under the Lambda truth is 1.3e-3, about 4 times the unconditional track level of 3.4e-4;
   - the Lambda statistic rejects at 3.9% under the Lambda truth.

   Any DR3 verdict must be reported with these conditional rates, together with the A_L caveat. A_L is free and profiled here, so the familiar A_L = 1 phantom numbers do not apply. The verdict must also name its SN sample and say "not a detection". With the DR2 multiplicity alone (K = 1), the conditional false kill under Lambda would have been 4.8%; the program correction to K = 8 is what keeps it near the 1e-3 scale.
3. **The Lambda-exhaustion component is moderately powered.** The Lambda statistic rejects at 0.50, 0.38 and 0.24 at the three CPL truths. Lambda-only kills (B-Lambda rejected while B1–B3 survive) are therefore the likely DR3 outcome under those truths. Given the 3.9% DR2-inherited rate under Lambda, a Lambda-only kill on DR3 would be evidence against exact Lambda conditional on the CPL family, not a result about B1–B3.
4. **Where the power sits** (F3, MAJOR). Nearly all mode-C rejections of Q come from the C4 cells (PR4 lensing with reconstruction seeing the physical potential, variant b) with DES-SN5YR (0.041 at T_Union3) or Union3 (0.027). C5 cells reach 0.0013, the others at most 1e-4, and every Pantheon+ cell is at 0 (fig2). A DR3 kill would therefore rest on the C4 variant-b choice.

**Sensitivity to the program count (mode C, context only, no decision role).**

| Truth | K = 4 kill | K = 1 kill | K = 1 Q_Lambda |
|---|---|---|---|
| T_Union3 | 0.1207 | 0.3829 | 0.9631 |
| T_DES | 0.0928 | 0.3287 | 0.9292 |
| T_PantheonPlus | 0.0606 | 0.2461 | 0.8591 |
| N_Lambda | 0.0062 | 0.0485 | 0.5184 |
| N_face_sum | 0.0004 | 0.0051 | 0.6576 |
| N_face_w0 | 1.0e-05 | 0.0003 | 0.2555 |
| N_constrained_Union3 | 0.0021 | 0.0243 | 0.5606 |
| N_constrained_DES | 0.0017 | 0.0181 | 0.5746 |
| N_constrained_PantheonPlus | 0.0034 | 0.0316 | 0.5439 |

Even without any program correction (K = 1), the kill power stays below 0.5 at every CPL truth, and the conditional false kill under Lambda rises to 4.8%.

### Modes F and U

| Truth | mode F kill | mode F Q_Lambda | mode U Q program bounds [max, min(1,sum)] | mode U Q_Lambda bounds |
|---|---|---|---|---|
| T_Union3 | 0.2216 | 0.5223 | [0.5898, 1.0000] | [0.9210, 1.0000] |
| T_DES | 0.1644 | 0.3557 | [0.2527, 1.0000] | [0.4911, 1.0000] |
| T_PantheonPlus | 0.0924 | 0.1784 | [0.0400, 0.2739] | [0.0623, 0.5247] |
| N_Lambda | 0.0022 | 0.0049 | [4.0e-05, 0.0002] | [0.0001, 0.0003] |
| N_face_sum | 0.0000 | 0.1374 | [2.0e-05, 0.0001] | [0.7864, 1.0000] |
| N_face_w0 | 0.0000 | 0.0416 | [4.0e-05, 8.0e-05] | [0.5393, 1.0000] |
| N_constrained_Union3 | 0.0005 | 0.0064 | [2.0e-05, 0.0001] | [0.0067, 0.0533] |
| N_constrained_DES | 0.0002 | 0.0117 | [6.0e-05, 0.0001] | [0.0368, 0.3247] |
| N_constrained_PantheonPlus | 0.0006 | 0.0047 | [2.0e-05, 6.0e-05] | [0.0013, 0.0114] |

Mode F, fresh DR3 BAO at the truth with no DR2 memory, is an optimistic diagnostic: the kill reaches 0.22 at most. Mode U is the design power if every dataset were redrawn. Per cell it reaches 0.25–0.59 at T_Union3 for the C4 cells (table below), but it does not describe DR3, because the CMB and SN data are already observed.

Under the face nulls the Lambda statistic rejects often in modes U and F. That is power, not error: Lambda is false there, and closed testing keeps those outcomes at KILL_LAMBDA_ONLY.

**Per SN sample and combination (Q at 2.25e-5).** Mode U uses 50,000 draws per cell and truth (95% CP half-width at most 0.0044); mode C uses 100,000 joint draws (half-width at most 0.0031). The per-cell CP intervals and the critical-value-band rates are in `power_results.json`. For example, C4 Union3 at T_Union3 in mode U is 0.245, ranging from 0.225 to 0.285 across the band.

| Cell | U: T_Union3 | U: T_DES | U: T_PantheonPlus | U: max over 6 nulls | C: T_Union3 | C: T_DES | C: T_PantheonPlus | C: max over 6 nulls |
|---|---|---|---|---|---|---|---|---|
| C2 DES-SN5YR | 0.3432 | 0.1157 | 0.0162 | 4.0e-05 | 9.0e-05 | 0.0001 | 5.0e-05 | 0.0000 |
| C2 Pantheon+ | 0.3922 | 0.1418 | 0.0204 | 2.0e-05 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| C2 Union3 | 0.1310 | 0.0409 | 0.0073 | 2.0e-05 | 5.0e-05 | 6.0e-05 | 2.0e-05 | 0.0000 |
| C3 DES-SN5YR | 0.3416 | 0.1146 | 0.0146 | 2.0e-05 | 6.0e-05 | 0.0001 | 5.0e-05 | 0.0000 |
| C3 Pantheon+ | 0.3914 | 0.1355 | 0.0192 | 6.0e-05 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| C3 Union3 | 0.1251 | 0.0391 | 0.0057 | 4.0e-05 | 2.0e-05 | 3.0e-05 | 2.0e-05 | 0.0000 |
| C4 DES-SN5YR | 0.5492 | 0.2276 | 0.0359 | 4.0e-05 | 0.0407 | 0.0315 | 0.0184 | 0.0012 |
| C4 Pantheon+ | 0.5898 | 0.2527 | 0.0400 | 4.0e-05 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| C4 Union3 | 0.2453 | 0.0880 | 0.0157 | 2.0e-05 | 0.0274 | 0.0181 | 0.0096 | 0.0007 |
| C5 DES-SN5YR | 0.3645 | 0.1210 | 0.0154 | 2.0e-05 | 0.0013 | 0.0011 | 0.0005 | 2.0e-05 |
| C5 Pantheon+ | 0.4338 | 0.1588 | 0.0243 | 2.0e-05 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| C5 Union3 | 0.1491 | 0.0469 | 0.0075 | 0.0000 | 0.0012 | 0.0008 | 0.0004 | 3.0e-05 |
| C6 DES-SN5YR | 0.3987 | 0.1426 | 0.0194 | 0.0000 | 0.0001 | 0.0002 | 5.0e-05 | 0.0000 |
| C6 Pantheon+ | 0.4545 | 0.1718 | 0.0243 | 4.0e-05 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |
| C6 Union3 | 0.1521 | 0.0473 | 0.0079 | 2.0e-05 | 3.0e-05 | 3.0e-05 | 2.0e-05 | 0.0000 |

The C1 reference cells (no decision role) are in `power_results.json` and fig2. In mode C they never reject.

### Sensitivity to the DR3 volume (mode C, chi-bar-squared critical values)

Mode C uses 100,000 joint draws per truth at K = 8. The N statistic uses the chi-bar-squared critical value at each scenario's DR3 cone angle, and Q_Lambda uses chi2 with 2 dof. The 5/3 row validates this against the Monte Carlo critical values in the main table: kill 0.0415 with chi-bar against 0.0462 with MC at T_Union3. Chi-bar is slightly conservative there, because the C4 Union3 MC critical value (19.52) lies below chi-bar (20.01).

| V3/V2 | kill at T_Union3 | kill at T_DES | kill at T_PantheonPlus | kill at N_Lambda | Q_Lambda at T_Union3 | Q_Lambda at N_Lambda | K = 1 kill at T_Union3 |
|---|---|---|---|---|---|---|---|
| 1.4 | 0.0068 | 0.0057 | 0.0029 | 0.0003 | 0.281 | 0.027 | 0.194 |
| 5/3 (chi-bar) | 0.0415 | 0.0310 | 0.0184 | 0.0013 | 0.454 | 0.033 | 0.350 |
| 2.0 | 0.1106 | 0.0839 | 0.0467 | 0.0026 | 0.602 | 0.033 | 0.494 |

Even at the optimistic volume ratio of 2.0, the kill power is at most 0.11. Mode U per-cell maxima at T_Union3 are 0.53 (1.4) and 0.64 (2.0). The conclusion "underpowered" holds across the whole frozen volume band. CP 95% half-widths are at most 0.002 and are listed in `sens_results.json`.

### Independent-implementation cross-check (erratum 20, VERIFIED_PASS)

`crosscheck21e.py` builds DR3 independently of the production path:
- The DR3 BAO vector is built in raw data space from the DESI DR2 mean and covariance files, as $d_3 = f d_2 + (1-f) d_{\rm new}$ with $d_{\rm new} \sim N(m_T, \tfrac{f}{1-f} C_2)$, using eigh square roots.
- It is whitened with an explicit $\mathrm{chol}(C_3)$.
- Each node is profiled by SVD least squares on the full rows.
- Q is found by SLSQP continuous minimization.

Results:
- The DR3 map agrees to 2.3e-14.
- Simulated conditional and marginal covariances match $f(1-f)C_2$ and $fC_2$ to 0.4% and 0.5% (200,000 draws).
- Draw by draw (840 draws: C4 with Union3 and DES-SN5YR, truths T_Union3 and N_Lambda, modes C and U), node chi2 agrees to 6.4e-12 in mode C and 3.8e-6 in mode U (the reduced basis).
- The independent fine-grid Q agrees to 2.3e-12.
- The continuous minimum gives Q larger by 0.006–0.011 on average (at most 0.037), the grid's resolution floor. That is negligible against the width of the critical-value band.
- At $f = 1$ the production kernel reproduces 17F's own DR2 Lambda-corner null:
  - C4 Union3: 90/95/99/99.9% quantiles 3.52/4.84/7.95/12.31 against 17F's 3.51/4.90/8.00/12.09; p at the observed Q 0.00113 against 17F's 0.00100 [0.00057, 0.00148];
  - C4 DES-SN5YR: p 0.00125 against 0.00145 [0.00093, 0.00202].

## Task 3. DR2 status (consistency check only; NOT a test)

**Task 3 verdict: DONE. Context only.** The statistic was frozen after DR2 was seen, so nothing here is a test or a verdict. The values are 17F's, read from `wave17-track17f-calibrated-echo-cosmo-2026-12-03/cosmo_calibration_results.json` (17F 7623682, sha256 `b6683195...`) and `cosmo_fit_results.json` (sha256 `7456a7af...`). The familywise values are X17F's (ef74368, `cosmo_sim_audit.json`, sha256 `52367ec6...`).

| C4 (A_L free) | DR2 Q (emulator; exact) | 17F sup p (20,000 sims) | Q_Lambda, emulator (exact LCDM - CPL) | X17F familywise p at 0 / 50 / 90% sharing |
|---|---|---|---|---|
| Union3 | 12.12; 12.15 | 0.00100 [0.00057, 0.00148] | 14.05 (14.07) | 0.0031 / 0.0026 / 0.0022 |
| DES-SN5YR | 11.82; 11.82 | 0.00145 [0.00093, 0.00202] | 18.57 (18.57) | 0.0038 / 0.0032 / 0.0028 |
| Pantheon+ | 6.39; 6.42 | 0.0238 [0.0217, 0.0260] | 8.07 (8.09) | 0.048 / 0.041 / 0.036 |

The other decision combinations are weaker. Their 17F sup p for Union3 / DES-SN5YR / Pantheon+ are 0.0170 / 0.0222 / 0.157 (C2), 0.0174 / 0.0237 / 0.161 (C3), 0.0047 / 0.0068 / 0.071 (C5) and 0.0141 / 0.0224 / 0.144 (C6). All 18 cells are listed in `dr2_check.json`.

These statements carry the A_L caveat: A_L is free here. Each names its SN sample. None is a detection, and none is evidence of phantom physics.

Under this freeze's arithmetic, for context only: the minimum decision-cell sup p per SN sample (17F) gives $p_s = 5 \cdot \min_i p_{i,s}$, that is 0.0050 (Union3), 0.0073 (DES-SN5YR) and 0.12 (Pantheon+). Then $p_{\rm track} = 3 \cdot 0.0050 = 0.015$ and $p_{\rm prog} = 8 \cdot 0.015 = 0.12$, which does not meet 0.0027. At DR3 precision the observed DR2 Q values (2.0–12.1) all sit well below the DR3 critical values (19.5–20.7, fig3). The DR2-conditioned forecast (mode C) puts the C4 Union3 median Q at 14.1 under T_Union3 and 11.0 under Lambda.

## Task 4. DR3 kept blind

**Task 4 verdict: DONE. DR3 BAO NOT PUBLIC; the falsifier is DORMANT.** Before the freeze (2026-12-04T02:00Z), only the official DESI release metadata was read:
- data.desi.lbl.gov/doc/releases/ lists EDR and DR1;
- data.desi.lbl.gov/doc/papers/ lists EDR, DR1 and DR2;
- desi.lbl.gov/for-scientists/ lists releases planned for data through Y1, Y3 and Y6.

Re-checked at 2026-12-04T05:23Z, before the results commit, with the same two metadata pages. data.desi.lbl.gov/doc/releases/ lists EDR (2023-06-13) and DR1 (2025-03-19); DR2 appears only as supporting data for the DR2 BAO paper. data.desi.lbl.gov/doc/papers/ lists EDR, DR1 and DR2 and no DR3 paper, result or product.

No DR3 measurement file was opened or downloaded, and no simulation used DR3 values.

## Recommendation: HOLD

**Recommendation for keeping 21E in the program's Gate 5 record: HOLD.** Keep the freeze, dormant, in the record as CONDITIONAL and UNDERPOWERED. Run it once when DR3 BAO is public, which costs minutes on the frozen code. Give a non-rejection no evidential weight, and do not count 21E as an effective Gate 5 falsifier. The orchestrator decides.

- **Why not PASS.** In the realistic forecast the bridge kill has probability at most 0.046 at every DR2 CPL best fit (0.087 at the edge of the critical-value band). Even the optimistic fresh-BAO diagnostic stays at or below 0.22. The frozen low-power rule triggers. 21E carries no derived credit, and listing it as a working falsifier would overstate it, as X19F found for the blind BAO freeze.
- **Why not KILL.** The freeze is clean, its size is controlled, the bridge algebra is certified, and evaluation is nearly free. Removing a frozen test after seeing its power would itself be a forking-paths step, and $K$ already counts it. Its Lambda-exhaustion component is moderately powered (0.24–0.50 in mode C), though its DR2-inherited false rate under Lambda is 3.9%. A kill would also retain informative contrast: the kill rate at the CPL fits is 15 to 35 times the conditional false-kill rate under Lambda.
- **Program context.** Per the orchestrator, 21E finishes as a CONDITIONAL-ONLY result with an explicit missing-axiom note, and no follow-up cosmology track from the static Paper I/II text is planned. This report does not propose one.

## Definition-of-Done gates

- **Gate 5 (falsifier).** No derived credit, and no movement toward a derived falsifier. The work adds one frozen CONDITIONAL test of added axioms to the record, with its power and false-positive profile measured. Gate 5 stays recorded as obstructed for the present postulates (O58).
- No other gate moves. Nothing here bears on proof of full gravitational consistency, and no regulator is identified.

## Files

| File | Role |
|---|---|
| `prereg_21e.json`, `Prereg21E.lean` | the freeze (commit 366e2db) |
| `Bridge21E.lean`, `lean_check.py`, `lean_check.json` | Task 1 certificate, compile record, live mutations |
| `emu21e.py` | DR3 emulator and simulation kernels (17F provenance) |
| `power21e.py` | stages: dr2, cells (calibration, size, nulls, mode U), joint (modes C and F), sens |
| `crosscheck21e.py`, `crosscheck_results.json` | independent implementation |
| `summarize21e.py`, `power_results.json` | assembled results, headline, cache record |
| `cells_results.json`, `joint_results.json`, `sens_results.json`, `dr2_check.json` | stage outputs |
| `make_figures.py`, `fig1_power`, `fig2_cells_modeC`, `fig3_calibration`, `fig4_Q_distributions` (.png and .pdf) | figures |
| `make_handoff.py`, `handoff_21e.json` | handoff for the orchestrator and other tracks |
| `decisions.tsv` | 32 methodological decisions |
| `budget_ledger.json` | CPU accounting against the 8 core-hour cap |
| `reproduce.py`, `test_21e.py` | reproduction and tests |

Per-draw arrays (float32) live outside the repository in `scratch-db17dab4/wave21-track21e-cache/`. Their sha256 and recomputed counts are recorded in `power_results.json` (cache_record).

## Certified versus numerical

- **Certified (exact, Lean).**
  - The bridge sign (`bridgeNonPhantom`, `bridgeNonPhantomEverywhere`) and the measured-w identity (`measuredEqualsDark`), given the premises listed in Task 1.
  - The CPL endpoint lemma, the B-Lambda nesting, and the necessity of each bridge premise.
  - The frozen decision logic (`Prereg21E.lean`).
- **Numerical (Monte Carlo on the audited emulator).** Every power, size and false-positive number, with CP intervals and critical-value bands, and the cross-check.

## Honest Open Limits

1. **The DR3 precision model is a forecast.** Uniform $C_3 = (V_2/V_3)C_2$ ignores tracer-dependent gains, new redshift bins and covariance-structure changes. The ratio band 1.4–2.0 brackets only the volume. A different DR3 layout could fail Q1 and give HOLD.
2. **The emulator is DR2-era.** Its accuracy at DR3 precision (Q2, Q3) and the CAMB-setting checks (Q4) can only be tested on DR3. Linear nuisance profiling may be less accurate when BAO errors shrink.
3. **Mode C conditions on all CMB and SN data as observed.** In reality some SN and CMB products may also update by the DR3 era; mode U bounds that case only loosely.
4. **The truths are DR2 best fits** (and DR2-conditioned nuisances). The power at other phantom histories is not mapped. The truths come from the same data whose DR2 tension is being re-tested. By inference, not measurement, the realistic power is if anything optimistic for the bridge kill.
5. **Mode U familywise power is only bounded**, because cells were simulated independently, as frozen. The joint design power at T_Union3 lies anywhere in [0.59, 1].
6. **The Lean measurement theorem takes `hTmpl` as a premise.** The ODE-uniqueness step from B2 plus a matched anchor is not formalized. The statements are pointwise algebra, not a formalization of cosmology.
7. **CPL adequacy is untested.** The kill tests B1–B3 together with M. A B1–B3 dark sector whose $w(a)$ is far from CPL is outside what the statistic sees.
8. **The DR2 inheritance cannot be removed.** DR3 contains DR2, and the statistic was frozen after DR2 was seen. The conditional false-kill under Lambda (1.3e-3) exceeds the unconditional level, and must accompany any DR3 verdict.
9. **The program count K = 8 is a judgment** about which frozen tests count. Earlier tests were frozen without a program correction, so no program-wide familywise guarantee holds.
10. **The budget record is partly estimated.** Three CPU entries (729 s, about 0.20 core-hours in total) are upper-bound estimates; the rest is metered by getrusage.
