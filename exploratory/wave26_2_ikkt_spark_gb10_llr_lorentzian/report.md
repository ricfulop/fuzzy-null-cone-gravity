# Wave 26 Link 2 finite-N pilot

**HOLD**. The full Link 2 gate remains open.

See [protocol and source custody](method.md) and the [machine-readable verdict](results/summary.json).

## Spark tracked execution

- `254d3e78-72fe-4db0-b2ae-91778795e2de`, `5281da4a`, Cancelled at 15 m 03 s. The submission exceeded the 900 s cap and captured no application log.
- `20f554d3-1300-4cc1-91bb-a486ad33c049`, `a4222ea9`, Cancelled at 15 m 07 s with no application log. The execution service reported "Connection timed out" during submission.

The requested target was the DGX Spark GB10 at `100.76.107.42`. Both estimates returned unknown durations because the parent had no completed timings. Metered cloud spend was $0.

## Kernel parity and sweep timing

The measured execution was `local_cpu_fallback` (`arm64`). The largest available FP64 scaled residual was 4.65e-14.

| N | CPU FP64 (s) | CPU FP32 (s) | GB10 FP64 (s) | GB10 FP32 (s) | Same-host FP64 speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | 0.05194 | 0.04483 | — | — | — |
| 4 | 0.5118 | 0.1869 | — | — | — |
| 5 | 0.8952 | 0.644 | — | — | — |
| 6 | 2.638 | 1.684 | — | — | — |
| 8 | 22.6 | 12.08 | — | — | — |

The historical SU(5) Spark figure is 0.5966 CPU s per production sweep. Current rows use synchronized wall-clock timing for the fixed workload described in the protocol. Cross-host timing does not measure a GB10 speedup. The local fallback used one BLAS thread on an Apple M5 Max under concurrent host activity. The archive retains all three repeat times.

Worst fixed-configuration residuals by precision and backend are archived with per-case data. [Kernel results](results/gpu.json)

## P12 paired jump diagnostics

Starting positions came from 24P verified archived production replay. Cells report all-proposal jump counts followed by accepted-only counts in parentheses.

| Start | Distinct positions | Pairs | Nominal step | Half step | Quarter step |
| --- | ---: | ---: | ---: | ---: | ---: |
| spread | 24 | 24 | 3/24 (0/20) | 2/24 (1/22) | 1/24 (0/23) |
| near-commuting | 24 | 24 | 3/24 (2/19) | 1/24 (1/23) | 0/24 (0/23) |

Counts describe leapfrog nodes at fixed nominal trajectory length. This sample leaves population rates unresolved.

The stride-2 fallback uses closely spaced, distinct positions from exactly checked replays of archived checkpoint prefixes. [Verified paths](results/refinement_verified.json)

[Checkpoint-boundary screen](results/refinement.json)

The longer or alternate archived prefix was rejected because `spread_2.npz trace differs at sweep 33`. [Replay diagnostic](results/archive_replay_diagnostic.json)

The separate X24P Spark audit found 24, 9, 3 jumps among 24 deliberately selected high-jump paths at the nominal, half and quarter step. The nine paths originally accepted had 9, 6, 2 jumps. Thus refinement reduced the effect in this selected cohort, and two originally accepted paths still exceeded the threshold at the quarter step. Selection for large baseline jumps precludes interpreting these counts as production rates. [Independent audit extraction](results/x24p_phase_audit.json)

## Phase density versus direct reweighting

| N | Wang–Landau phase modulus | Direct phase modulus | Historical phase modulus | Between-replica SNR, density / direct | Between-replica cost–variance ratio | Qualified efficiency gain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.2684 | 0.5796 | 0.5239 ± 0.0103 | 0.6148 / 2.554 | 0.2716 | — |
| 5 | 0.04235 | 0.2759 | 0.2137 ± 0.0275 | 0.3514 / 1.481 | 2.416 | — |

The between-replica errors describe the observed spread of the complex mean. The cost–variance ratio divides direct CPU seconds times between-replica variance by the corresponding density quantity. Common initialization bias can suppress this variance estimate. Stable block errors, cross-start agreement and qualifying refinement are required for an efficiency claim. [Phase-density evidence](results/density.json)

## Larger-N cost scenarios

| N | Hypothetical phase modulus | Spark CPU seconds per sweep proxy | Independent-sample SNR 5 (core-h) | Variance inflation 18 (core-h) |
| --- | ---: | ---: | ---: | ---: |
| 6 | 0.07142 | 1.758 | 2.381 | 42.86 |
| 8 | 0.004387 | 15.06 | 5434 | 9.782e+04 |

This is a direct-reweighting scenario. It extrapolates log phase linearly in adjoint dimension from the two historical phase measurements, and scales the historical SU(5) timing by the measured same-CPU kernel cost ratios. It assumes stationary independent sampling or the stated variance inflation and omits warm-up. A measured density-solver cost at either larger size is unavailable.

## Finite Lorentzian correlator

| N | Temporal cutoff | Arm | Weight SNR | Connected early/late quadrupole | Jackknife SE (Re, Im) |
| --- | ---: | --- | ---: | ---: | ---: |
| 4 | 0.5 | fermionic | 1.576 | -0.003312 +0.0007693i | 0.006032, 0.00097 |
| 4 | 0.5 | bosonic | 30.1 | 0.003482 +0.0004054i | 0.000879, 0.0003169 |
| 4 | 1.0 | fermionic | 1.322 | 0.01213 +0.01018i | 0.01632, 0.01414 |
| 4 | 1.0 | bosonic | 15.21 | 0.004176 +0.0006562i | 0.0009862, 0.0006275 |
| 5 | 0.5 | fermionic | 0.6837 | -0.002206 -0.0001927i | 0.005618, 0.004675 |
| 5 | 0.5 | bosonic | 29.81 | 0.002288 +0.00016i | 0.0005099, 0.0002015 |
| 5 | 1.0 | fermionic | 1.436 | 0.001152 +9.425e-05i | 0.002215, 0.0004913 |
| 5 | 1.0 | bosonic | 13.12 | 0.00382 +0.0003403i | 0.0006446, 0.0004881 |

The maximum finite-regulator control residual was 1.49e-13. The cutoff study shares the same spatial cutoff and varies the temporal cutoff. The fermionic estimates must be read with their denominator SNR and weight ESS. The fixed-size results keep the propagation and 3+1D emergence gates open. [Lorentzian evidence](results/lorentzian.json)

![Denominator signal and real connected quadrupole across model sizes and cutoff arms](figures/lorentzian_controls.png)

Each point uses 128 independent volume draws for its cutoff pair. Error bars are one leave-one-draw-out jackknife standard error. The vertical SNR line marks the frozen floor of 3. [Vector figure](figures/lorentzian_controls.pdf)

## Verification

Pytest passed all 30 tests. Lean 4.36.0 checked 13 pure-Init theorems and rejected 7 live mutations with zero warnings.

Verified 1 deterministic summary, 4 checkpoint hashes, 14 FP64 parity cases and 35 statistical records
