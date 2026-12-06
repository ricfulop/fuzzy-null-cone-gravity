# Wave 24P — Massless IKKT SU(5) Spark CPU pilot

**Verdict SU5-MARGINAL.** Core Link 2 remains PARTIAL and Gate 4 remains OPEN.

| Task | Verdict | Evidence |
|---|---|---|
| 0. Freeze | PASS | Three gate files committed before the connection and tracked launch. |
| 1. Spark preflight and portability | PASS | Tracked fixed-case compare archived |
| 2. Warm-up and production | PASS | near-commuting, 3912 post-warm-up sweeps, spread, 4068 post-warm-up sweeps |
| 3. Decay and cost scaling | PASS | F1/F2/F3 use N=3,4,5 (blocked) |
| 4. Formalization | PASS | Lean 4.36.0, 11 public theorems, 6 live failing mutations. |
| 5. Handoff | See archived checks | Analysis, tables, figures and code accompany the handoff. |

## Frozen grades

| Gate | Grade |
|---|---|
| admission | PASS |
| blocks | PASS |
| cross start | PASS |
| doubled block | PASS |
| dynamics | FAIL |
| kernel | PASS |
| phase | FAIL |
| radial cutoff | FAIL |
| ward | PASS |
| warmup | PASS |

## Certified

The adjoint dimension is 24 and the Euclidean Weyl matrix dimension is 384. The radial degree is 432 from 240 real bosonic coordinates and the degree-192 Pfaffian. At every angular configuration with positive quartic action, the radial density is proportional to r to the power 431 times exp(−S_B), with S_B proportional to r to the fourth power. The conditional distribution of S_B is Gamma(shape 108, rate 1), giving the Ward target 432. This is a radial-sector check only. It is blind to phase and angular sampling errors.

For unit phase weights the total single-draw variance is 1 − |mean phase|². The square root gives the frozen sigma_max. The conservative SNR proxy combines it with the estimated phase autocorrelation. The measured SNR uses the complex delete-block jackknife. The block size is max(50, ceil(20 times the largest estimated integrated autocorrelation time)), using both phase components and the full observable suite. Doubled blocks and radial cutoffs test sensitivity within each observed series.

Lean verifies dimension and degree arithmetic, finite unit-modulus variance in denominator-cleared rational coordinates, block-floor implications and CPU cap arithmetic subject to the component bounds. The analytic radial integral and numerical HMC validation stand outside the Lean certificate.

## Numerical

The code uses the massless model at Omega = 0. The deformed integral has a separate zero-deformation limit. [Komatsu et al., section 4.2 and Appendix A](https://www.alphaxiv.org/abs/2411.18678).

The fixed-case kernels use independent commutator and structure-constant assembly and independent Pfaffian algorithms. The 24O archive contains five residual vectors and determinant unit phases. The same five-case macOS replay records action, signed anchored Pfaffian phase and full force for direct comparison.

macOS replay maxima are 4.646e-14 for phase, 2.346e-13 for the complex Pfaffian-square/determinant residual, and 3.318e-10 for the relative finite-difference force.

Spark/macOS portability maxima are action 0, determinant_phase 7.003e-14, force 2.181e-14, phase 1.236e-14. All five cases clear the frozen thresholds.

Tracked preflight 6ac2b8e9-e84a-4806-a648-6eb727bcd191 recorded dependency-mismatch after 0.216 s.

Admitted Linux aarch64 on spark-0808 with load1 2.595, 18.916 GB available memory and 46.182 MB peak RSS. Application CPU 0.1451 seconds.

The system stack was Python 3.12.3, NumPy 1.26.4 and SciPy 1.11.4. The first snapshot's same-version check stopped the process before any fixed configurations. The retry pinned these Linux versions and kept the original numerical tolerances.

Tracked preflight c8c56e11-cac5-46f7-a145-82304374f739 recorded complete after 6.78 s.

Admitted Linux aarch64 on spark-0808 with load1 2.349, 18.891 GB available memory and 125.592 MB peak RSS. Application CPU 6.785 seconds.

![Fixed-case residuals](figures/kernel_residuals.png) The dashed line is the frozen tolerance. Smaller residuals use the 1e-6 display floor in tolerance units.

### near-commuting

Post-warm-up sweeps 3912, maximum IAT 7.31, block size 147, complete blocks 26. Acceptance 0.8024, 10.9 mean leapfrog steps, 0.4888 mean trajectory length and 0.6075 production CPU seconds per sweep. Accepted-node winding count 297. Accepted trajectories over the frozen node-increment threshold 6.50%. Numerical-failure fraction 0.00%. Doubled-block grade PASS. Radial-cutoff grade FAIL.

Complex blocked phase [0.24505874474232323, 0.009634346717171128], measured SD 0.9695872119193644, measured SE 0.0378723462075683, unit-modulus bound 0.9694603607103542, measured SNR 6.47564993033532 and conservative planning SNR 5.850996764044152 (clears five: True).

Doubled blocks 13, measured SNR 6.650981045148341, unit-bound proxy 5.850996764044153.

Radial-sector check only. PQ 4⟨S_B⟩ 431.925 ± 0.709 SE, target 432, standardized residual -0.10650427920072872.

Radial-sector check only. RW 4⟨S_B⟩ 425.908 ± 2.223 SE, target 432, standardized residual -2.7404570225621265.

### spread

Post-warm-up sweeps 4068, maximum IAT 9.08, block size 182, complete blocks 22. Acceptance 0.7935, 11.1 mean leapfrog steps, 0.4897 mean trajectory length and 0.5843 production CPU seconds per sweep. Accepted-node winding count 342. Accepted trajectories over the frozen node-increment threshold 6.91%. Numerical-failure fraction 0.00%. Doubled-block grade PASS. Radial-cutoff grade FAIL.

Complex blocked phase [0.1603345601816487, -0.012953447992564317], measured SD 0.9871010007816574, measured SE 0.04204438122141713, unit-modulus bound 0.986977728723633, measured SNR 3.825884928032833 and conservative planning SNR 4.181286442775026 (clears five: False).

Doubled blocks 11, measured SNR 3.4157354400199917, unit-bound proxy 4.1812864427750265.

Radial-sector check only. PQ 4⟨S_B⟩ 432.663 ± 0.809 SE, target 432, standardized residual 0.819693619582823.

Radial-sector check only. RW 4⟨S_B⟩ 429.923 ± 4.563 SE, target 432, standardized residual -0.455248515306713.

The largest cross-start absolute standardized difference is 3.002 for pq_lambda2. The frozen limit is 3.5.

## Scaling and handoff

SU(3) contributes a real-sign average. SU(4) contributes a complex-phase modulus. [Nishimura and Vernizzi, section 2](https://www.alphaxiv.org/abs/hep-th/0003223).

![Phase readiness](figures/phase_readiness.png) The markers are pooled 24I/X24I measurements at SU(3) and SU(4), and SU(5) production when available. Whiskers show one standard error.

Scaling precision label **blocked**. The weighted production timing is 0.5966 CPU seconds per sweep. The fit is a planning estimate conditional on the sampled chains and the assumed decay and cost laws.

| Model | N | Phase prediction | Central CPU core-h/start | Stress CPU core-h/start |
|---|---|---|---|---|
| F1 | 5 | 0.2374 | 0.595 | 0.595 |
| F1 | 6 | 0.1118 | 7.562 | 11.96 |
| F1 | 8 | 0.01644 | 1983 | 6622 |
| F2 | 5 | 0.3165 | 0.4011 | 0.4011 |
| F2 | 6 | 0.1732 | 3.277 | 5.097 |
| F2 | 8 | 0.03735 | 385.1 | 1283 |
| F3 | 5 | 0.3478 | 0.4011 | 0.4011 |
| F3 | 6 | 0.2114 | 2.271 | 3.484 |
| F3 | 8 | 0.05953 | 152.4 | 505.3 |

Fixed-budget crossings against 16 and 30 hypothetical core-hours are stored in the analysis. Those crossings do not estimate a measured phase-DOS speed advantage.

| SU(5) start | SNR-five production sweeps from blocked SE | CPU core-h including 600 warm-up sweeps |
|---|---|---|
| near-commuting | 2352 | 0.499 |
| spread | 8736 | 1.518 |

The observed SU(5) phase differs from the F2 fit by -3.73 observed standard errors. The data-anchored estimates scale the measured blocked SNR within each start. They assume inverse-square-root error scaling and address phase SNR alone. The dynamics and radial-cutoff failures remain independent readiness limits.

An empirical phase-DOS/LLR crossover requires a matched-precision cost curve. The [readiness specification](readiness_spec.md) gives the comparison contract and the separate GB10 checks.

Full grade and numeric leaves are in [analysis](results/analysis.json) and [handoff](wave24_handoff.json). The [CPU ledger](results/cpu_ledger.jsonl) distinguishes observed application CPU from submission and connection records. The [finding register](findings.tsv) records CRITICAL 0, MAJOR 1, MINOR 2, VERIFIED_PASS 6, OPEN 3.

Run python3 -B reproduce.py --check for deterministic archived replay. The [method decisions](decisions.tsv) and [verified sources](sources.tsv) document choices and provenance.

## Honest Open Limits

A finite-N readiness result would be a method check for reweighting. It leaves large-N symmetry breaking, Lorentzian time, dynamical (3+1)D expansion and full gravitational consistency open. A radial Ward pass cannot diagnose angular equilibration or phase sampling. Phase-path increments are sampled only at leapfrog nodes. GB10 FP64 has no throughput measurement here. This CPU pilot incurred zero paid remote spend.
