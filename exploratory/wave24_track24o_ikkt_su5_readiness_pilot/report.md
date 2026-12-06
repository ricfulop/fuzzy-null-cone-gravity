# Wave 24 Track 24O | Local SU(5) readiness pilot

**INCOMPLETE — recommend HOLD.** Link 2 is PARTIAL and Gate 4 is OPEN. The pilot can establish finite-N reweighting readiness under its sampling criteria.

## Required tasks

| Task | Grade | Evidence |
|---|---|---|
| freeze | PASS | Hash-pinned pre-chain commit and grade reducer. |
| kernel | PASS | 5 fixed configurations; independent action, force, matrix and phase. |
| chains | OPEN | Separate warm-ups and two ordered measurements per admitted start; see ledger. |
| scaling | OPEN | No SU(5) production sweeps; the all-N fit and c5-based tables are unavailable. |
| lean | PASS | Pure Init and live negative controls. |

## Certified identities

Ten traceless Hermitian matrices give 10d real bosonic coordinates for d = 24. The Weyl matrix has size 16d = 384 and the Pfaffian is homogeneous of degree 8d = 192. Radial integration contributes a total degree 18d = 432. Writing the bosonic action as r⁴ S_B(angle), the variable S_B at fixed angles is Gamma(108, 1) under the phase-quenched measure wherever the radial integral is defined. The unit phase is independent of positive radius. Thus 4 E[S_B] = 432 also holds for normalized full reweighting if its normalization is nonzero. Every use is a radial-sector check only.

For unit weights, E|w − E w|² = 1 − |E w|². The Lean check proves the centered-energy identity for equal weights and common-denominator coordinates by integer arithmetic. The real/complex population identity follows by expanding the squared modulus. The resulting marginal SD is not a Markov-chain standard error. The bound-based SNR uses the measured phase IAT as an input, and is conditional on that IAT estimate. Lean also checks the frozen block implication and the arithmetic of the budget caps. It does not certify the sampler, floating-point errors, the effective sample size, or conditional Gamma integration.

## Numerical kernel validation

| Maximum over five cases | Residual |
|---|---:|
| matrix_max_abs | 8.882e-16 |
| skew_max_abs | 4.578e-16 |
| action_abs | 2.842e-14 |
| phase_abs | 4.646e-14 |
| anchor_unit_abs | 0 |
| pf_squared_det_relative | 2.346e-13 |
| pf_abs_squared_det_abs_relative | 2.274e-13 |
| pf_mod_evaluator_relative | 1.137e-13 |
| force_relative | 2.901e-14 |
| boson_force_relative | 2.965e-16 |
| richardson_force_relative_max | 3.318e-10 |
| reversal_relative | 1.583e-15 |
| reflection_phase_abs | 0 |

For complex skew matrices the determinant relation is Pf(M)² = det M and therefore |Pf(M)|² = |det M|. The determinant in the fixed cases can have nonzero argument. A mutation removing the tenth Weyl term breaches the phase tolerance.

![Five fixed configurations](figures/kernel_residuals.png)

Positive plotted residuals below the display floor and exact numerical zeros are shown at the floor.

## Numerical chain evidence

| Start | Warm-up rows | Production rows | B | Blocks | τmax | c5 CPU s/sweep | Acceptance | Mean steps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| spread | 0 | 0 | — | — | — | — | — | — |
| near-commuting | 0 | 0 | — | — | — | — | — | — |

| Start | Chunk | Admission | Load range | Samples |
|---|---:|---|---:|---:|
| spread | 0 | load-blocked | 23.86–62.83 | 61 |
| near-commuting | 0 | load-blocked | 18.27–36.28 | 61 |

The ledger records each guard sample. Chunks with missing parents are unreached.

## Scaling and compute comparison

The SU(3) phase calibration is a real-sign average. The SU(3) and SU(4) estimates pool the original and independently audited data. Each fitted model uses the eligible measured ranks together. F1 uses equal log weights, F2 inverse-variance weights, and F3 adds a free intercept.

| N | Input | Mean | SE |
|---:|---|---:|---:|
| 3 | real sign | 0.704714 | 0.0154299 |
| 4 | complex phase modulus | 0.530368 | 0.00781016 |

No SU(5) production sweeps; the all-N fit and c5-based tables are unavailable.

No matched-precision IKKT phase-DOS CPU timing curve exists in the eligible evidence.

![Phase and readiness evidence](figures/phase_readiness.png)

Phase error bars show one standard error. SU(3) and SU(4) are prior evidence. An SU(5) point, when present, is conditional on the archived starts. The second panel uses production timing if available and measured admission loads otherwise.

### DGX Spark readiness specification

Measured baseline hardware is the Apple M5 Max CPU. A separately authorized GB10 feasibility job would compare complex FP64 (384, 560 and 1008 dimensional) factorization, force and phase against the Mac fixed inputs, then compare accepted production timing, peak memory, and CPU/GPU synchronization-inclusive wall time on the same arm. Require the frozen fixed-kernel tolerances and identical phase convention before any HMC timing. Collect CPU process time, device time, precision and library versions, RSS, initial load and free memory, and the checkpoint hash. A CPU-only fallback has the same evidence contract. GB10 FP64 HMC performance, runtime and cost are unverified in 24O. This is a specification with no allocation or launch.

A benchmark for phase-DOS/LLR would first reproduce the exact SU(2) sign control and the SU(4) phase at matched error, then quantify constrained-window overlaps and endpoint coverage and compare total CPU at the same observable and error target. The projected reweighting CPU scenario cannot establish an empirical crossover without that comparison.

## Verification and handoff

Recompute derived grades and archive integrity with `python3 -B reproduce.py --check`. Evidence and hashes are in `wave24_handoff.json`. Complete local CPU accounting, including failed verification attempts and guard admission time, is in `results/cpu_ledger.jsonl`. There was zero remote spend. Git publication was not used.

| ID | Severity | Finding |
|---|---|---|
| F01 | VERIFIED_PASS | All four reducer outcomes reachable and every gate has a live grade flip. |
| F02 | VERIFIED_PASS | Two independent evaluators cross-check five fixed SU(5) cases at the frozen tolerances. |
| F03 | VERIFIED_PASS | Pure-Init checks cover dimensions, radial degree, unit-phase variance, blocking and CPU caps. |
| F04 | OPEN | Two-start fixed-step warm-up grade OPEN. |
| F05 | OPEN | Two-start blocking grade OPEN. |
| F06 | OPEN | Measured phase gate OPEN under the frozen block rule. |
| F07 | OPEN | Ward radial-sector-only gate OPEN. |
| F08 | OPEN | Full-observable cross-start grade OPEN. |
| F09 | OPEN | Doubled block grade OPEN. |
| F10 | OPEN | Paired radial-cutoff grade OPEN. |
| F11 | MINOR | Accepted-node phase diagnostics cannot certify continuity between nodes. |
| F12 | OPEN | All-N phase fit and timing projection grade OPEN. |
| F13 | OPEN | Empirical phase-DOS/LLR crossover and GB10 FP64 production throughput. |
| F14 | OPEN | Large-N symmetry breaking and Lorentzian 3+1D expansion. |
| F15 | OPEN | Acceptance, numerical-failure and phase-node grade OPEN. |

## Honest Open Limits

Finite-N readiness cannot settle mixing across unvisited angular regions or large-N symmetry breaking. A radial Ward pass places no check on angular or phase sampling. Finite leapfrog-node monitoring cannot rule out Pfaffian zeros or winding between nodes. The three low-rank phase forms are planning sensitivities even when all three ranks are observed. A real SU(3) sign average need not follow the complex-phase curve. A projected cost is not a throughput benchmark at a new rank. The large-N, real-time, Lorentzian and dynamical (3+1)D requirements remain open.
