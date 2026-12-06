# X24I audit of Track 24I: IKKT unpolarized reweighting preflight

**Verdict.** REWEIGHT-GO CONFIRMED-WITH-SCOPE; SU(3) calibration OK; 6ff03d8 GRADE-NEUTRAL; recommend (b).

Cross-family audit (claude-opus-5.5) of Track 24I (gpt-6.2-sol) at commit `eefeaf0b054e`. The audit recommends; it does not decide. Every verdict below is computed by `verdict.py` (frozen in the design commit `0c7fc98` before any chain) from grades measured by `analysis.py`. Claims are tagged [certified] (exact argument or exact arithmetic, Lean where stated) or [numerical] (Monte Carlo or floating-point measurement with stated error).

## 1. Verdict per task

| task | verdict | basis |
|---|---|---|
| P1 conventions | CONFIRMED | 4<S_B> = 18d in both ensembles; Gamma(18d/4) radial law exact [certified] |
| P2 kernel (probe A) | PASS | 9 regenerated configs, 79 chain endpoints, reflection, SU(3) reality [numerical] |
| P3 statistics (probe B) | REPRODUCED | 1032 numbers, max rel 0.0e+00 |
| P3 SU(3) calibration | OK | flips 128, SE ratio 0.95 |
| P3 independent SU(4) | phase OK, Ward PASS, dist OK | audit |<w>| 0.524 +- 0.010 vs 24I 0.539 +- 0.012 |
| P3 winding monitor | PASS | forward-flip-back reversibility on 24I endpoints |
| P4 6ff03d8 | GRADE-NEUTRAL | cutoffs pre PASS / aligned PASS |
| P5 shape | CONFIRMED | rank caps, no SSB inference, Gaussian control descriptive, archive method only |
| P6 Link 2 and next step | recommend (b) | see section 7 |
| REWEIGHT-GO | CONFIRMED-WITH-SCOPE | scope flags: su3_calibration_is_real_sign, plain_reweighting_su8_beyond_80h, projection_missed_m4 |

## 2. Conventions [certified]

Write X = r Omega with |Omega| = 1. The measure d^{10d}X = r^{10d-1} dr dOmega, S_B(X) = r^4 S_B(Omega) and |Pf(X)| = r^{8d} |Pf(Omega)|, while the phase Pf/|Pf| depends on Omega only. Hence, for every fixed angle, 4 S_B given Omega is 4 x Gamma(18d/4, 1) distributed and E[4 S_B | Omega] = 18d (54, 144, 270 at N = 2, 3, 4). Averaging over any angular law, the phase-quenched law or the phase-reweighted one, gives the same 18d, which is Z(beta) = beta^{-18d/4} Z(1) differentiated at beta = 1 (Nishimura-Vernizzi, hep-th/0003223, Eq. 17). 24I's every-8th-sweep refresh S_B' ~ Gamma(18d/4) with X -> (S_B'/S_B)^{1/4} X is the exact radial conditional, so it leaves the target invariant. All observables used have radial degree <= 8 < 14 (Austing-Wheater, hep-th/0103159). Lean (`X24I.lean`) checks the degree count 10d + 8d = 18d, the targets and 16d = 2 x 8d.

Consequence: the Ward identity constrains only the radial conditional. It is blind to the angular distribution and to the phase, in both ensembles.

## 3. Kernel (probe A) [numerical]

The audit kernel is 23H kernel A (`inputs/ikkt_a.py`, eaab119) at Omega = 0, phase by Parlett-Reid (`inputs/ikkt_b.py`) cross-checked by Householder. On 24I's nine fixed configurations, regenerated from seed 24000 with an identical basis (max difference 0), force agrees to 3.1e-15 relative, log|Pf| to 0.0e+00 and phase to 2.0e-15. On all 79 stored 24I chunk endpoints the recomputed phase matches the stored row to 3.8e-14. Reflection Pf(PX) = conj Pf(X) and SO(10) invariance hold to 8.7e-14. SU(3): max |Im w| = 4.1e-13 over 320 configurations of four kinds, so the SU(3) weight is a real sign [certified by the null direction for d = 8 < 10, numerically confirmed]. Kernel grade: PASS.

## 4. Statistics (probe B)

**Reproduction [numerical].** The frozen estimator, re-implemented from the `design_gate.json` text, reproduces 637 numbers of `su4.json` (max relative difference 0.0e+00) and 395 of `calibration.json` (0.0e+00). Recomputed grades (aligned definition): blocks PASS, cutoffs PASS, mobility PASS, phase PASS, start PASS, ward PASS; 24I's reducer returns REWEIGHT-GO.

SU(4) per chain: block size 117 / 109, SNR (min of B and 2B) 32.40 / 31.16, pq Ward z 0.78 / 1.71, reweighted Ward z 0.48 / 1.89. Largest start discrepancy 1.78 SE (lambda9).

**SU(3) calibration of 24I's chain [numerical].** 17400 post-burn rows, mean sign 0.6994, 128 sign flips, Sokal tau 30.3 sweeps (Geyer 32.6). The autocorrelation SE is 0.0422 against 24I's blocked 0.0400 (ratio 0.95); with 13 doubled blocks the blocked SE itself carries about 20% relative uncertainty. 24I's projection would STOP only if m3 < 0.286, 10.4 SE below the measured value, so the projection is grade-neutral (more than 4 SE from STOP).

- `su3_hmc_plus`: 18448 rows, mean sign 0.7179 +- 0.0460, 98 flips, block 826, 4<S_B> z 0.29, CPU 700 s.
- `su3_hmc_minus`: 18303 rows, mean sign 0.7161 +- 0.0351, 118 flips, block 680, 4<S_B> z 1.05, CPU 700 s.
- `su3_gibbs`: 38649 rows, mean sign 0.6994 +- 0.0209, 1388 flips, block 524, 4<S_B> z 0.88, CPU 1000 s.

Independent pooled sign 0.7056 +- 0.0167; 24I vs independent z = -0.14; largest z between independent chains 0.41. SU(3) calibration grade: OK.

**Ward blindness [certified + numerical].** On 24I's SU(4) rows, 4 S_B averaged inside each angular quintile (commutator ratio, gap3, gap4) stays at 270 (max |z| 2.89); reweighting by arbitrary angular functions moves gap3 by at least 4.0 SE while Ward stays within 3.38 SE. Same at SU(3) (max |z| 2.72 in bins, 0.75 under fake weights). The pre-refresh Ward column decorrelates in 1.0 sweeps against 4.0 for the radius. The Ward PASS is correct but is not evidence about the phase or the angular sampling.

**Independent SU(4) [numerical].** Two HMC chains (spread and commuting starts, Omelyan, randomized length, Metropolis dilatation, no radial refresh): pooled |<w>| = 0.5239 +- 0.0103 (SNR 50.6) against 24I's 0.5390 +- 0.0119, z = -0.96 (OK). Ward z per chain (pq, rw): su4_hmc_commuting 0.85, 0.66; su4_hmc_spread 0.56, 0.77 (PASS). Largest pq shape |z| vs 24I: 2.98 (OK).

- `su4_hmc_spread`: 21668 rows, phase 0.5152-0.0016i +- 0.0153, block 73, acceptance 0.760, 0.149 CPU s per sweep.
- `su4_hmc_commuting`: 19745 rows, phase 0.5312+0.0017i +- 0.0141, block 67, acceptance 0.786, 0.163 CPU s per sweep.

**Precision against the targets stated before running [numerical].** SU(4) pooled phase SE 0.0103 (target 0.008-0.013); reweighted Ward SE pooled 0.37 (target 0.4-0.8); SU(3) pooled sign SE 0.0167 over 3 chains (target <= 0.03).

**Winding monitor [numerical].** 384 leapfrog trajectories at 24I's settings from stored endpoints: forward-flip-back residual <= 5.8e-13 (PASS). Node-level phase continuity remains a numerical monitor, not a certificate (24I's own MINOR).

## 5. Commit 6ff03d8 (radial-cutoff Ward alignment)

[numerical + forensic] At the change the SU(4) spread chain had 0 of 24 chunks committed and the commuting chain 0; no earlier commit holds an SU(4) estimate (True). The change replaced the cutoff test's Ward column (pre-refresh action, column 6) by the post-refresh action 4 x ratio x (N R^2)^2 so that cut and Ward refer to the same configuration; refresh rows are 0.125 / 0.125 of rows. Both definitions graded with the frozen code:

| Ward column | chain | cutoff R | rows removed | pass | n fail | worst observable |
|---|---|---|---|---|---|---|
| pre | su4_spread | 3.4664 | 110 | True | 0 | lambda1 |
| pre | su4_spread | 3.7263 | 27 | True | 0 | lambda1 |
| pre | su4_commuting | 3.4664 | 119 | True | 0 | lambda1 |
| pre | su4_commuting | 3.7263 | 20 | True | 0 | lambda1 |
| aligned | su4_spread | 3.4664 | 110 | True | 0 | lambda1 |
| aligned | su4_spread | 3.7263 | 27 | True | 0 | lambda1 |
| aligned | su4_commuting | 3.4664 | 119 | True | 0 | lambda1 |
| aligned | su4_commuting | 3.7263 | 20 | True | 0 | lambda1 |

Cutoff grade: pre-refresh PASS (reducer REWEIGHT-GO), aligned PASS (reducer REWEIGHT-GO). The audit's re-implementation of the frozen estimator reproduces 24I's outputs (True). After 6ff03d8, 24I's code uses the post-refresh action, while a strict reading of the frozen design text names the pre-refresh action as the Ward observable, so the change matches the frozen text: False. Both columns give the same grades, so the change moves no grade. Change grade: **GRADE-NEUTRAL**.

## 6. Shape

[certified] T = X X^T / N has rank <= min(10, N^2 - 1). [numerical] On 24I's rows the normalized eigenvalues beyond the cap are <= 3.2e-16 (rank_ok True). 24I draws no SSB inference (True), labels the Gaussian control descriptive (True) and the polarized archive method-only (True). One sentence states that the DoD UV gate 'receives' the finite-N evidence; at N <= 4 this is method-readiness only (X09).

## 7. Link 2 and next steps (probe C)

**What a GO buys.** A resolved finite-N phase at N = 4 shows that plain reweighting is a usable method at N <= 4 to 6. It says nothing about SO(10) breaking: published evidence comes from large-N planar Gaussian expansion (SO(3), 1108.1293), factorization at N = 6-24 (SO(2) disfavoured at N = 12-16, SO(3) vs SO(4) undecided, 1509.05079) and complex Langevin at N = 24-128 (SO(3), 2002.07410; literature only, erratum 37).

**Phase decay [numerical].** Inputs: m3 = 0.7047 +- 0.0154 (24I and audit pooled, a real sign), m4 = 0.5304 +- 0.0078. 24I's form log m = -a(N^2 - 4) through SU(3) alone predicts m4 = 0.4317, 12.6 SE below the measurement.

| form | N | |<w>| median [16%, 84%] | core-h/start SNR 5 (central) | pessimistic |
|---|---|---|---|---|
| F1 24I, SU(3) only | 5 | 0.23 [0.21, 0.25] | 0.921 | 1.59 |
| F1 24I, SU(3) only | 6 | 0.106 [0.093, 0.12] | 12.8 | 36.3 |
| F1 24I, SU(3) only | 8 | 0.015 [0.012, 0.019] | 3.71e+03 | 2.23e+04 |
| F1 24I, SU(3) only | 12 | 5.54e-05 [3e-05, 0.0001] | 3.18e+09 | 5.33e+10 |
| F2 24I form, fit N = 3, 4 (central) | 5 | 0.321 [0.31, 0.33] | 0.495 | 0.827 |
| F2 24I form, fit N = 3, 4 (central) | 6 | 0.177 [0.17, 0.18] | 4.7 | 13.1 |
| F2 24I form, fit N = 3, 4 (central) | 8 | 0.039 [0.036, 0.042] | 549 | 3.29e+03 |
| F2 24I form, fit N = 3, 4 (central) | 12 | 0.000516 [0.00044, 0.00061] | 3.67e+07 | 6.14e+08 |
| F3 free intercept, N = 3, 4 | 5 | 0.368 [0.35, 0.38] | 0.389 | 0.635 |
| F3 free intercept, N = 3, 4 | 6 | 0.236 [0.22, 0.26] | 2.73 | 7.37 |
| F3 free intercept, N = 3, 4 | 8 | 0.0757 [0.063, 0.091] | 146 | 872 |
| F3 free intercept, N = 3, 4 | 12 | 0.00295 [0.0018, 0.0048] | 1.12e+06 | 1.88e+07 |

Cost model: production SU(4) CPU 0.1394 s per sweep (24I used the kernel timing 0.0449, ratio 3.10), cubic scaling in the 16d x 16d dense factorization ((d_N/15)^3 = 4.10, 12.7, 74.1, 866 at N = 5, 6, 8, 12; Lean-bracketed), samples n = 2 tau (1 - m^2) 25 / m^2 with tau_phase = 5.8 and the 8-block floor at tau_max = 5.8, plus 600 warm-up sweeps. Pessimistic: tau grows like d and leapfrog steps like d^(1/4).

**24I's next-step design.** Of the per-start ceilings, 24 h (SU(5)) and 80 h (SU(6)), both exceed the central F2 SNR-5 cost (0.50 h and 4.70 h) and the pessimistic one (0.83 h and 13.1 h). The order SU(5) then SU(6) with a GO gate and a 40% masked checkpoint stop rule is kept (stop rule present: True). At 0.571 s per SU(5) sweep (7-15 steps) the 600 warm-up sweeps take about 685 CPU s of each 1200 s chunk at 14-30 steps (57%), leaving about 451 measured sweeps, so the 2 h pilot is marginal on that arm. Named changes: timing, su3_only_projection. The DoS fallback (4 h pilot, then 16-30 h) is ordered correctly (SU(2) positive control first, overlap gates, stop rules); its cost is a planning estimate, not measured here.

**GB10 / DGX Spark.** NVIDIA publishes no FP64 figure; an NVIDIA forum reply (15 Oct 2025) calls the third-party FP64 figures incorrect and FP64 'not a target use case'; one user measured about 0.48 TFLOPS FP64. The CPU is 10 Cortex-X925 + 10 Cortex-A725 with 128 GB at 273 GB/s. The workload is FP64 dense complex factorization of 384-1008 matrices, so GB10 would act as a 20-core CPU host; it does not change the conclusions. Erratum 66: not verified, not used.

## 8. Findings

| id | source | criterion | 24I severity | audit severity | finding | basis | kind |
|---|---|---|---|---|---|---|---|
| I01 | 24I | design | VERIFIED_PASS | MINOR | Pre-measurement design and reducer | frozen reducer reproduced (True); post-freeze change 6ff03d8 matches the frozen text: False; grade effect GRADE-NEUTRAL | numerical+forensic |
| I02 | 24I | shape | VERIFIED_PASS | VERIFIED_PASS | Stored polarized shape archive, method only | rank caps measured on 24I rows; no SSB inference; control descriptive; archive method only | certified (rank) + inspection |
| I03 | 24I | kernel | VERIFIED_PASS | VERIFIED_PASS | Finite-configuration kernel comparison | audit kernel A vs 24I on 9 regenerated configs and 79 endpoints | numerical |
| I04 | 24I | negative_fermion | VERIFIED_PASS | VERIFIED_PASS | Wrong fermion sector detected | independent kernel agrees with 24I's fermion sector, so a wrong sector would have been caught | numerical |
| I05 | 24I | negative_truncation | VERIFIED_PASS | VERIFIED_PASS | Truncated-chain control rejected | recomputed: 100-row SU(2) prefix fails doubled-block qualification | numerical |
| I06 | 24I | calibration_ward | VERIFIED_PASS | VERIFIED_PASS | Small-N Ward control | recomputed PASS; Ward is blind to angular sampling and phase (scope) | certified+numerical |
| I07 | 24I | su2_phase | VERIFIED_PASS | VERIFIED_PASS | SU(2) positive phase control | SU(2) Pf >= 0 (certified, hep-th/0003223); recomputed | certified |
| I08 | 24I | projection | MINOR | MINOR | Heuristic SU(4) stop projection | F1 predicted m4 0.4317 vs measured 0.5304 (z 12.6); production CPU per sweep 3.10x 24I's kernel timing; grade-neutral (m3 10.4 SE above STOP) | numerical |
| I09 | 24I | mobility | VERIFIED_PASS | VERIFIED_PASS | SU(4) blocked mobility | recomputed | numerical |
| I10 | 24I | phase | VERIFIED_PASS | VERIFIED_PASS | SU(4) phase SNR | recomputed; independent SU(4) phase OK | numerical |
| I11 | 24I | start | VERIFIED_PASS | VERIFIED_PASS | SU(4) start agreement | recomputed | numerical |
| I12 | 24I | ward | VERIFIED_PASS | VERIFIED_PASS | SU(4) Ward test | recomputed PASS; phase- and angle-blind control (scope) | certified+numerical |
| I13 | 24I | blocks | VERIFIED_PASS | VERIFIED_PASS | SU(4) block-size stability | recomputed | numerical |
| I14 | 24I | cutoffs | VERIFIED_PASS | MINOR | SU(4) paired radial-cutoff stability | pre-refresh column PASS, aligned PASS; change GRADE-NEUTRAL | numerical+forensic |
| I15 | 24I | large_n | OPEN | OPEN | Large-N order and Lorentzian dynamics | confirmed open | scope |
| I16 | 24I | path_substeps | MINOR | MINOR | HMC-node phase continuity is numerical; finite substeps can miss Pfaffian zeros | confirmed; audit reversibility monitor PASS | numerical |
| X01 | X24I | su3_real_sign | - | MINOR | SU(3) Pfaffian is real (d = 8 < 10); the SU(3) 'phase' calibration is a sign average, a different problem class from the complex SU(4) phase | null-direction argument (hep-th/0003223) and max |Im w| over 320 configurations | certified+numerical |
| X02 | X24I | ward_blind | - | OPEN | Ward 4<S_B> = 18d holds conditionally on every angular configuration, so pq and reweighted Ward tests cannot detect a wrong phase or a wrong angular distribution | angular bins max |z| 2.89; arbitrary angular weights max Ward |z| 3.38 while gap3 shifts >= 4.0 SE | certified+numerical |
| X03 | X24I | su3_calibration | - | VERIFIED_PASS | 24I SU(3) sign calibration grades OK | flips 128, SE ratio 0.95, z vs independent -0.14, max z between independent 0.41 | numerical |
| X04 | X24I | indep_su4 | - | VERIFIED_PASS | Independent SU(4) chains: phase OK, Ward PASS, distributions OK | audit_chains su4_hmc_* | numerical |
| X05 | X24I | change_6ff03d8 | - | MINOR | 6ff03d8 graded GRADE-NEUTRAL | both cutoff definitions through 24I's reducer; git forensics | numerical+forensic |
| X06 | X24I | next_step_timing | - | MINOR | 24I's projection timing is 3.10x the measured production CPU per sweep | kernel/cross_checks.json vs chain metadata | numerical |
| X07 | X24I | pilot_warmup | - | MINOR | SU(5) pilot: 600 warm-up sweeps take 57% of a 20-minute chunk at leapfrog 14-30 | cubic timing model | numerical |
| X08 | X24I | reach | - | OPEN | Plain reweighting reach: SNR-5 phase costs ~549 core-h per start at SU(8) and ~3.7e+07 at SU(12); published SSB evidence needs N >= 12 (factorization) or large N (GEM, CLM) | phase-decay fit F2 and literature.tsv | numerical+literature |
| X09 | X24I | dod_scope | - | MINOR | 24I report states the DoD nonperturbative UV gate 'receives' the finite-N evidence; at N <= 4 this is method-readiness only | report.md text inspection; erratum 62 | inspection |
| X10 | X24I | gb10 | - | OPEN | GB10 (DGX Spark) has no official FP64 figure; NVIDIA calls FP64 a non-target use; erratum 66 keeps it unverified | literature.tsv web rows | literature |
| X11 | X24I | citations | - | VERIFIED_PASS | All 24I arXiv IDs and the 2411.18678 Eq. (3.4) / Appendix A pointer verified via alphaXiv | literature.tsv | literature |

Severity tally (audit): CRITICAL 0, MAJOR 0, MINOR 9, VERIFIED_PASS 14, OPEN 4.

## 9. Recommendation (the user decides)

**(b) run the SU(5) readiness pilot with the named changes.** Computed by `verdict.recommend` from REWEIGHT-GO = CONFIRMED-WITH-SCOPE, central SU(5) SNR-5 cost 0.50 core-h per start (ceiling 24) and named changes ['timing', 'su3_only_projection']. Concretely: (1) project from measured production CPU per sweep, not kernel timing; (2) project the SU(5) phase from the N = 3 and N = 4 points (F2, with F1 and F3 as bounds), not SU(3) alone; (3) give the 14-30 leapfrog arm a warm-up budget separate from its 20-minute measurement chunk; (4) report Ward as a radial-sector check only. The pilot stays local CPU, 2 core-hours.

Needs the user: Approve or reject the recommended next step (the audit only recommends). Choose whether 24I's next-step design is amended as named before any SU(5) run. Any remote or GPU spend (including DGX Spark / GB10) is Gate i and needs separate authorization.

## 10. Certified versus numerical

[certified] Ward degree count and targets; Gamma(18d/4) radial conditional; Ward blindness to angles and phase; SU(2) Pf >= 0; SU(3) Pf real; reflection conjugation; rank cap; cubic ratio brackets. Lean 4.36.0: 18 theorems in `X24I.lean` and `X24IBudget.lean`, 0 warnings, 0 sorry, axioms ['Quot.sound', 'propext'], 5 of 5 mutations killed. Lean covers: adjoint dimension, Weyl size 16d, Pfaffian degree 8d, radial count 10d + 8d = 18d, Ward targets 54/144/270, rank caps min(10, d), projection exponent 12/5, cubic cost-ratio brackets at N = 5, 6, 8, 12, stage caps, observed CPU ledger (stage caps and total, generated from the ledger lines present when lean_verify.py ran).

[numerical] Everything measured from chains: phases, SEs, tau, block grades, start and cutoff comparisons, independent-chain z-scores, phase-decay fits and costs.

## 11. Reproduction and accounting

`python3 -B analysis.py`, `python3 -B figures.py`, `python3 -B lean_verify.py`, `python3 -B build_report.py`, `python3 -B reproduce.py --check`, `python3 -B -m pytest -p no:cacheprovider -W error -v`, with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1` (chains: 1 thread). 11 chain files hashed in `results/chain_sha256.json`; 3 archives were re-encoded losslessly to clear the token scan (`reencode_npz.py`, `results/npz_reencode.json`, D19), with identical arrays.

| stage | CPU s |
|---|---|
| analysis | 29.7 |
| kernel | 156.1 |
| su3 | 3535.1 |
| su4 | 6600.2 |
| total | 10321.1 |

Total 2.867 core-hours of the 4.000 cap (first 23 ledger lines; a line booked after this report is not counted here). Remote spend USD 0, no GPU, no push, no PR.

**Load guard.** Every chain chunk, the kernel checks and analysis.py ran under the frozen 1-minute load <= 16 guard (each ledger line records the load1 at which it started; hand-booked predecessor lines without a recorded load1: debug_smoke_pre_design, su3_hmc_minus_attempt1_killed). Lines booked above 16: npz_reencode (4.8 CPU s, load1 29.8); lean_verify (5.0 CPU s, load1 24.4). These are packaging and verification steps only: reencode_npz.py has no in-process load check (D17, D20 disclosure), and the steps after D20 ran under the parent's packaging-only waiver with the observed load1 booked; pytest and the commit and mirror steps book no ledger line.

![Phase decay](figures/phase_decay.png)

![Cost](figures/cost_projection.png)

![Cutoff definitions](figures/cutoff_definitions.png)

![Ward blindness](figures/ward_blindness.png)

![Independent SU(4)](figures/su4_independent_comparison.png)

## Honest Open Limits

- Continuation: the first audit session (chat_6965b8a3-1420-5903-180b-ff5ceb9c4a12) stopped on an account spend limit after commits 0c7fc98 and 2a3bbdf; its uncommitted code and two SU(3) chunks were carried over unchanged and the CPU it booked stays in the ledger. Its orphaned runner, asleep in the load guard, was stopped before any chain ran here; it wrote nothing (decisions D15-D16). After analysis.py finished, the session was paused at the user's request and resumed with the instruction not to re-run completed chains; figures, Lean, report, handoff and tests ran afterwards from the preserved chain files (D18).
- Audit amendment: the frozen `su3_hmc_plus` start sat next to a Pfaffian zero wall and stalled; amendments A1-A3 (committed before any rerun) changed that start, trimmed the SU(3) targets and added a stall guard. Only su3_hmc_plus changes. su3_hmc_minus, su4_hmc_spread and su4_hmc_commuting accept their first frozen draw, so their starts are byte-identical to the frozen design.
- The independent SU(3) and SU(4) chains are shorter than 24I's; precision is reported as achieved against the targets stated before running (section 4), and no threshold was loosened.
- The largest independent-vs-24I SU(4) shape difference is |z| = 2.98 (radius; radius2 -2.96, lambda1 -2.77), inside the frozen 3.5 band (grade OK) but not far from it. These observables are strongly correlated, so this is one deviation rather than three; the audit chains have no radial refresh, and longer chains would be needed to tell a small sampler difference from a fluctuation. The phase, the quantity REWEIGHT-GO rests on, agrees at z = -0.96.
- estimate_before_change is decided from committed files and chunk counts; uncommitted printing of a partial SU(4) estimate before 6ff03d8 cannot be excluded from git alone.
- The phase-decay forms are two- and three-point fits; F1-F3 bracket but do not bound the SU(5)-SU(8) phase. The SU(3) point is a real sign and may not lie on the complex-phase curve.
- Cost projections assume cubic scaling of measured SU(4) CPU and fixed tau (central); a growth of tau with N beyond the pessimistic variant would raise the costs.
- Node-level phase continuity along trajectories is monitored, not certified; finite substeps can miss Pfaffian zeros.
- GB10 FP64 throughput has no official source; nothing here was run on it.
- No statement about SO(10) breaking, large N, the Lorentzian model or gravitational consistency follows from this audit; the Paper I and Paper II regulators are not compared.
