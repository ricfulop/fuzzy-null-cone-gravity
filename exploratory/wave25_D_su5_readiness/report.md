# Wave 25 lane D-sub: SU(5) readiness projection from the stored Track 24I artifacts

**Verdict: CONDITIONAL.** The 2-core-hour SU(5) pilot from 24I `next_step.md` is ready only if SU(5) mixing stays near the measured SU(4) level (τ_max ≈ 5.8, boundary ≈ 8 to 12). The 24-core-hour per-start production ceiling is adequate at every mixing scenario tested (SNR ≥ 24). Recommended change: run the pilot as one 7–15 leapfrog setting at 40 core-minutes per start, which keeps the same 2-core-hour cap.

**Correction after review (photon #321, P3; figures in `sd_correction.json`, produced by `sd_correction.py`).** The SNR standard deviation is now the unit-modulus bound sd = √(1 − φ₅²) = 0.9200, the bound that 24I's predicted-SNR formula uses (24I `stats.py`, line 124). This supersedes the 0.751 of decision D01 for SNR figures. The frozen rows and verdicts below are not edited. Corrected figures: the 20-minute dense 7–15 pilot at τ_max = 5.81 gives SNR 4.55 (MARGINAL; was 5.58), and its SNR ≥ 5 boundary is τ = 4.82 (was 7.23). Four of the five cost laws still reach SNR ≥ 5 at τ = 5.81 (5.44 to 7.33). The recommended single 40-minute 7–15 setting keeps SNR 7.13 (dense) and 8.28 (central) at τ = 5.81; its SNR ≥ 5 boundaries fall to 11.81 (dense) and 15.95 (central). The block-rule boundaries (8.25, 11.8, 20.3, 27.4) do not use sd and are unchanged. The top-line CONDITIONAL verdict rests on unmeasured SU(5) mixing and stands.

Scope: analytic projection from stored 24I artifacts. No sampling, no new compute, $0 remote spend, no GPU, no Complex Langevin, no linear-contour deformation, no push, no PR, no paper-folder edits. Nothing here establishes large-N order, a Lorentzian time direction, or (3+1)D expansion (erratum 62 applies: the polarized results are method credit only).

## Task verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| T1 Inputs and reproduction | VERIFIED_PASS | Six 24I files match the frozen SHA-256 values. The rule B = max(50, ⌈20 τ_max⌉) reproduces the stored block sizes 117 (SU(4) spread), 109 (SU(4) commuting) and 653 (SU(3)). The stored SU(4) SNR 32.40 is reproduced from |mean|/SE. |
| T2 Cost ladder and exponents | VERIFIED_PASS | Per-sweep CPU cost: SU(2) 7.37 ms, SU(3) 32.60 ms, SU(4) spread 152.05 ms, SU(4) commuting 126.77 ms. Exponents in D = 16(N²−1): q₂₃ = 1.516, q₃₄(spread) = 2.450, q₃₄(commuting) = 2.160. |
| T3 Sign decay to SU(5) | MINOR | Phase mean φ = 0.698 (N=3), 0.542 (N=4 spread), 0.536 (N=4 commuting). Two-point extrapolation gives φ(5) ∈ [0.392, 0.421]. The two laws differ by about 7 percent. |
| T4 Pilot readiness (2 core-hours, 20-min chunks) | CONDITIONAL | Post-burn sweeps per chunk at the central cost law: 1,895. Qualifies at measured SU(4) mixing under all five cost laws (SNR 5.6 to 9.0 with conservative inputs). Blocked at τ_max = 32.6 under all five. |
| T5 Production ceiling (24 core-hours per start) | VERIFIED_PASS | Under the dense cubic cost law, 138,132 post-burn sweeps per start. SNR is 56.9, 30.7 and 24.0 at the three mixing scenarios, so the ceiling is not binding. |
| T6 Design alternatives | MINOR | The 14–30 setting cannot qualify unless its τ_max ≤ 4.0 (central) and has no qualifying window at all under the dense law. A single 40-min setting per start qualifies up to τ_max = 27.4 (central) or 20.3 (dense). |

## Severity tally

- CRITICAL: 0
- MAJOR: 1. The 20-min pilot chunk leaves only a 1.4× to 2.0× margin on mixing (boundaries 8.25 dense, 11.8 central, measured 5.81). The second leapfrog setting consumes half the budget with little chance of winning.
- MINOR: 3. The planning ratio (5/4)³ = 1.95 is below the measured D-law range of 2.04 to 4.10 (not binding, because production still passes). The φ(5) extrapolation rests on two points. The 24I runtime projection's assumed τ = 61.2 is conservative against every stored value (maximum 32.6).
- VERIFIED_PASS: 3 (T1, T2, T5).
- OPEN: 2. (a) SU(5) mixing is unmeasured. The stored ladder is non-monotone: τ_max = 1.20, 32.64, 5.81 at N = 2, 3, 4. The SU(3) value comes from a single chain with 26 blocks, and its cause is unexplained. (b) The SU(5) per-sample standard deviation is assumed, not measured.

## Pilot scenario table (7–15 setting, 20-min chunk, n_post = sweeps − 600)

| Cost law | c₅ (s/sweep) | n_post | τ = 5.81 (measured SU(4)) | τ = 20 (stress) | τ = 32.64 (SU(3)) |
|---|---|---|---|---|---|
| D-law q₂₃ | 0.310 | 3,269 | QUALIFIES (SNR 8.76) | MARGINAL (4.72) | BLOCKED-MIXING |
| D-law q₃₄ commuting | 0.420 | 2,259 | QUALIFIES (7.28) | BLOCKED-MIXING (3.92) | BLOCKED-MIXING |
| D-law q₃₄ spread (central) | 0.481 | 1,895 | QUALIFIES (6.67) | BLOCKED-MIXING (3.59) | BLOCKED-MIXING |
| D-law dense cubic | 0.623 | 1,326 | QUALIFIES (5.58) | BLOCKED-MIXING (3.01) | BLOCKED-MIXING |
| N-law planning cubic | 0.297 | 3,440 | QUALIFIES (8.98) | MARGINAL (4.84) | BLOCKED-MIXING |

SNR is computed with φ(5) = 0.392 and sd = 0.751, the conservative choices (decisions D01). Cells show verdict (SNR).

## Boundaries and alternatives

- Central law (7–15 setting): qualifies up to τ_max = 11.8; SNR ≥ 5 up to τ = 10.3.
- Dense law: qualifies up to τ_max = 8.25; SNR ≥ 5 up to τ = 7.2.
- 14–30 setting (cost 2×): central n_post = 647, so it qualifies only if τ_max ≤ 4.0. Dense law: n_post = 363, below the 8 × 50 = 400 floor, so it cannot qualify at any τ.
- Single 7–15 setting at 40 min per start, same total cap: central n_post = 4,391, qualifies up to τ_max = 27.4 (SNR ≥ 5 up to 23.9). Dense: n_post = 3,253, qualifies up to 20.3 (SNR ≥ 5 up to 17.7).

## Recommendation

1. Run the SU(5) pilot as a single 7–15 setting, 40 core-minutes per start, instead of two settings at 20 minutes each. The 14–30 setting only wins if its τ falls below 4.0 at SU(5), and no 14–30 data exist.
2. Check τ_max at 40% of the chunk and stop as BLOCKED-MIXING if it exceeds the single-setting dense boundary of 20.3 (SNR boundary 17.7 before the sd correction, 11.8 after it; the block-rule boundary 20.3 is unchanged).
3. Keep the 24-core-hour per-start production ceiling (48 core-hours for two starts). It is adequate for every mixing scenario tested. The SU(6) ceiling of 80 core-hours per start was not assessed.

## Reproduction

```
cd exploratory/wave25_D_su5_readiness
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 python3 -I reproduce.py
python3 -I build_handoff.py
python3 -m pytest -p no:cacheprovider -W error -v
```

Freeze: `design_gate.json` is committed as `3adea8e` before `reproduce.py` runs. Its six input hashes are checked on every run.

## Honest Open Limits

- No SU(5) sample exists. Every SU(5) number is a projection.
- SU(5) τ and sd are unmeasured. The verdicts depend on them. The pilot is exactly the measurement that would settle them.
- The cost-law exponents come from three points with different target sweeps and h values. No confidence interval is attached.
- The ladder's non-monotone τ is unexplained. If the SU(3) behaviour were typical, the pilot would be BLOCKED-MIXING under every cost law.
- Mobility (radial traversals per half) and Ward checks are not modelled. Qualification here is on blocks and SNR only.
- The planning-cubic ratio (5/4)³ is shown only as the optimistic bound.
- No claim is made about large N, a Lorentzian direction, or (3+1)D expansion. The lane is a readiness projection, not a physics result.
