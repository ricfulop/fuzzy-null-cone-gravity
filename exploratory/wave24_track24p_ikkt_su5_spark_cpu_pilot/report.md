# Wave 24P — Massless IKKT SU(5) Spark CPU pilot

**Verdict INCOMPLETE.** Core Link 2 remains PARTIAL and Gate 4 remains OPEN.

| Task | Verdict | Evidence |
|---|---|---|
| 0. Freeze | PASS | Three gate files committed before the connection and tracked launch. |
| 1. Spark preflight and portability | PASS | Tracked fixed-case compare archived |
| 2. Warm-up and production | OPEN | near-commuting, 0 post-warm-up sweeps, spread, 0 post-warm-up sweeps |
| 3. Decay and cost scaling | OPEN | No SU(5) production sweeps; the all-N fit and c5-based tables are unavailable. |
| 4. Formalization | PASS | Lean 4.36.0, 11 public theorems, 6 live failing mutations. |
| 5. Handoff | See archived checks | Analysis, tables, figures and code accompany the handoff. |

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

![Fixed-case residuals](figures/kernel_residuals.png) The dashed line is the frozen tolerance. Exact zeros use the display floor.

## Scaling and handoff

SU(3) contributes a real-sign average. SU(4) contributes a complex-phase modulus. [Nishimura and Vernizzi, section 2](https://www.alphaxiv.org/abs/hep-th/0003223).

![Phase readiness](figures/phase_readiness.png) The markers are pooled 24I/X24I measurements at SU(3) and SU(4), and SU(5) production when available. Whiskers show one standard error.

The all-N fits and SU(5), SU(6) and SU(8) SNR-five cost projections require a measured SU(5) production point and sweep timing.

An empirical phase-DOS/LLR crossover requires a matched-precision cost curve. The [readiness specification](readiness_spec.md) gives the comparison contract and the separate GB10 checks.

Full grade and numeric leaves are in [analysis](results/analysis.json) and [handoff](wave24_handoff.json). The [CPU ledger](results/cpu_ledger.jsonl) distinguishes observed application CPU from submission and connection records. The [finding register](findings.tsv) records CRITICAL 0, MAJOR 0, MINOR 0, VERIFIED_PASS 5, OPEN 4.

Run python3 -B reproduce.py --check for deterministic archived replay. The [method decisions](decisions.tsv) and [verified sources](sources.tsv) document choices and provenance.

## Honest Open Limits

A finite-N readiness result would be a method check for reweighting. It leaves large-N symmetry breaking, Lorentzian time, dynamical (3+1)D expansion and full gravitational consistency open. A radial Ward pass cannot diagnose angular equilibration or phase sampling. Phase-path increments are sampled only at leapfrog nodes. GB10 FP64 has no throughput measurement here. This CPU pilot incurred zero paid remote spend.
