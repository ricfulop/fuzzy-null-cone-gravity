# Wave 25 E-cosmo: Σm_ν Day-0 corridor

**Status:** COMPUTED_PENDING_CROSS_CHECK · **Owner:** @lattice · **Branch:** research/wave25-e-cosmo-numass-2026-12-04 · **Audit baseline:** 6b3f635 · **Frozen gate:** `design_gate.json` at 9568f50 (sha256 `06ddf1e0…`)

## Erratum (audit #451): the 0.0642 eV bound is not the oscillation-consistent limit

Checked against the full text of arXiv:2503.14744v3 (page numbers are the paper's). The Answer in brief below is withdrawn in part. The gate excluded the paper's m_l < 0.023 eV because only its abridged abstract page had been read; the number is in the abstract itself (p. 3). That was a sourcing error on our side.

- Eq. (15), p. 12: Σm_ν < 0.0642 eV comes from a degenerate-spectrum analysis (Σm_ν = 3m_ν, p. 13). The Table II caption (p. 16) states that the analysis uses the Σm_ν > 0 prior. The paper calls the degenerate approximation "clearly incompatible" with the oscillation splittings (p. 13), and says most of the posterior volume is excluded by neutrino oscillations (p. 17).
- With the oscillation floors imposed (§IV.C, p. 14): m_l < 0.023 eV (95%) for NO (Eq. 22, labelled NO or NO/IO) and m_l < 0.024 eV for IO (Eq. 23); Σm_ν < 0.101 eV for NO (Eq. 25) and Σm_ν < 0.133 eV for IO (Eq. 27); P(NO) = 0.91 and K = 10 (Eq. 24). Inverting the sum limits with the floors used here gives m1 < 22.26 meV (NO) and m3 < 23.49 meV (IO). The paper's m_l values are the primary ceilings; the inversions are cross-checks.

Consequences:

1. "IO is empty under ΛCDM" is withdrawn. The IO floor, 0.098922 eV, lies below 0.133 eV, so IO survives at 95% up to m3 < 24 meV.
2. "NO survives only with m1 ≤ 4.249 meV" is withdrawn. The oscillation-consistent ceiling is m1 < 23 meV.
3. The w0waCDM bound (0.163 eV, Table II, p. 16) and the Feldman–Cousins bound (0.053 eV, Eq. 29, p. 17) are also Σm_ν > 0 analyses. In the pages read (pp. 3, 12–17) I found no oscillation-prior version of either; pp. 18–34 are not yet checked. The abstract says the FC bound breaches the oscillation floor.
4. The effective-mass result Σm_ν,eff = −0.101 eV (pp. 20, 25) uses a parametrization that allows negative masses. It is not a physical mass bound and is not used.
5. Verified, no change: the baseline CMB is Planck PR4 CamSpec (high ℓ), SimAll and Commander (low ℓ), with Planck PR4 and ACT lensing (p. 12; Table II caption, p. 16). Alternatives: plik 0.0691 eV, L-H 0.0774 eV (Table II, p. 16).

v2 will be a new gate file; design_gate.json stays pinned. It will use the oscillation-prior ceilings, keep 0.0642 eV as the labelled baseline, add a NaN and bool guard to `disposition()` (reproduce.py lines 79–88), and pin the Euclid fiducial after checking its full text (audit MINOR-1b). Recorded as decision D14.

## Question

Do the public DESI DR2 plus CMB bounds on the neutrino mass sum, together with the oscillation floors, leave a Day-0 corridor for the neutrino spectrum of a Link 3 vacuum? If so, how large can the lightest neutrino mass be under each cosmology? The answer is a filter for neutrino sectors. No vacuum has been filtered yet: `vacuum_applications` is 0 (OL4).

## Answer in brief (withdrawn in part; see the erratum above)

- **ΛCDM (default, assumption A1):** the normal ordering (NO) survives only with lightest mass m1 ≤ 4.249 meV. Its sum floor is 0.058784 eV against the 0.0642 eV bound, a window of 5.416 meV. The inverted ordering (IO) is empty: its floor, 0.098922 eV, exceeds 0.0642 eV.
- **w0waCDM (sensitivity only; needs dynamical dark energy):** NO survives with m1 ≤ 46.81 meV, and IO with m3 ≤ 38.11 meV.
- **Open tension:** the frequentist Feldman–Cousins bound, 0.053 eV, lies below the NO floor, so every NO spectrum is flagged. IO is flagged too. The lane flags and does not kill on this (D03). Which statistic governs the filter is left open.

## Frozen inputs

Read only from `design_gate.json`, unchanged since 9568f50. Every source was read as an abstract or HTML page on 2026-12-04, not as a full PDF.

| Input | Value | Source as recorded |
|---|---|---|
| Δm²21 | 7.49 (±0.19) × 10⁻⁵ eV² | NuFIT 6.0, arXiv:2410.05380v2, Table 1 (HTML), IC24 with SK-atm |
| NO Δm²31, primary | 2.513 (+0.021/−0.019) × 10⁻³ eV² | same |
| IO Δm²32, primary | −2.484 (±0.020) × 10⁻³ eV² | same |
| NO Δm²31, IC19 (sensitivity) | 2.534 × 10⁻³ eV² | same, IC19 without SK-atm |
| IO Δm²32, IC19 (sensitivity) | −2.510 × 10⁻³ eV² | same |
| ΛCDM bound, Bayesian 95% | 0.0642 eV | DESI DR2 plus CMB, arXiv:2503.14744 v3, abstract page |
| w0waCDM bound, 95% | 0.163 eV | same |
| ΛCDM Feldman–Cousins 95% | 0.053 eV (flag only) | same |
| Euclid 1σ forecast, alone | 0.056 eV | arXiv:2405.06047, abstract page; a forecast, not a bound |
| Euclid 1σ forecast, with Planck | 0.023 eV | same |

- The 3σ ranges in the gate are used for the 3σ boxes: Δm²21 6.92–8.05 (×10⁻⁵ eV²), NO Δm²31 2.451–2.578 (×10⁻³ eV²), IO Δm²32 −2.547 to −2.421 (×10⁻³ eV²).
- The gate records one solar splitting for both IC24 and IC19 (D13).
- The CMB release combined with the DESI bound is not pinned (A4, OL1).
- Excluded as unverified or blind (D07): a 0.077 eV P-ACT figure, a 20 meV CMB-S4 plus Euclid mock, a −0.10 eV effective-mass central value, a 0.023 eV lightest-mass cap, and DESI DR3 (blind; errata 19F and 24 as cited in the gate).

## Results

From `results/e_cosmo_numass_results.json` (sha256 `d6b61d64…`). The JSON holds full precision; values here are rounded.

| Quantity | Value | Pre-registered range | Check |
|---|---|---|---|
| NO floor (Σm at m1 = 0) | 0.058784 eV | [0.0585, 0.0590] | pass |
| IO floor (Σm at m3 = 0) | 0.098922 eV | [0.0985, 0.0995] | pass |
| Max m1, NO, ΛCDM | 0.004249 eV (4.249 meV) | [0.0038, 0.0046] | pass |
| Max m1, NO, w0waCDM | 0.046810 eV (46.81 meV) | [0.044, 0.050] | pass |
| Max m3, IO, w0waCDM | 0.038114 eV (38.11 meV) | [0.034, 0.040] | pass |
| Max m3, IO, ΛCDM | empty | empty | pass |
| NO floor in Euclid+Planck units (0.023 eV) | 2.556 σ | [2.5, 2.7] | pass |

Derived values:

| Quantity | Value |
|---|---|
| ΛCDM window (0.0642 eV minus NO floor) | 0.005416 eV (5.416 meV) |
| Feldman–Cousins bound minus NO floor | −0.005784 eV |
| NO floor in Euclid-alone units (0.056 eV) | 1.050 σ |

Uncertainty boxes (floor ranges, eV):

| Box | Range |
|---|---|
| NO, 1σ in (Δm²21, Δm²31) | [0.058484, 0.059102] |
| NO, 3σ | [0.057826, 0.059746] |
| IO, 1σ in (Δm²21, abs Δm²32) | [0.098498, 0.099345] |
| IO, 3σ | [0.097582, 0.100245] |

IC19 sensitivity (no SK-atm), relative to the IC24 primary: NO floor 0.058993 eV (+0.000209 eV), IO floor 0.099447 eV (+0.000524 eV), and max m1 for NO under ΛCDM 0.004112 eV (−3.2%).

Dispositions for illustrative rows (D09):

| Row | Ordering | Σm (eV) | Disposition | FC flag |
|---|---|---|---|---|
| m1 = 0 | NO | 0.058784 | SURVIVES_LCDM | yes |
| m1 = 4 meV | NO | 0.063823 | SURVIVES_LCDM | yes |
| m1 = 5 meV | NO | 0.065374 | SURVIVES_ONLY_W0WA | yes |
| m3 = 0 | IO | 0.098922 | SURVIVES_ONLY_W0WA | yes |
| m3 = 50 meV | IO | 0.190662 | KILLED_95 | yes |
| Stated NO sum 0.0500 | NO | 0.050000 | FAIL_OSC | no |
| Stated NO sum 0.0600 | NO | 0.060000 | SURVIVES_LCDM | yes |

## Method

1. `reproduce.py` (stdlib only) reads every input from `design_gate.json` through a strict loader that rejects NaN and Infinity, and writes the gate's sha256 into both outputs.
2. Floors at zero lightest mass. NO: √Δm²21 + √Δm²31. IO: √|Δm²32| + √(|Δm²32| − Δm²21).
3. Sums. NO: m1 + √(m1² + Δm²21) + √(m1² + Δm²31). IO: m3 + √(m3² + |Δm²32|) + √(m3² + |Δm²32| − Δm²21).
4. Ceilings by bisection on [0, 1] eV, to a tolerance of 1e-13 eV (D12), for the largest lightest mass whose sum meets the bound. The bisection returns nothing when the floor already exceeds the bound, which is the IO case under ΛCDM.
5. Boxes. Floors are evaluated at the corners of the rectangles (Δm²21, Δm²31) for NO and (Δm²21, |Δm²32|) for IO, at 1σ and 3σ. Each floor is monotone in each variable, so the corners give the extrema; `reproduce.py` confirms this on a 33 × 33 grid. The IO floor falls as Δm²21 rises (erratum D10).
6. Dispositions, in order: FAIL_OSC if the sum is below the floor for its ordering; SURVIVES_LCDM if at most 0.0642 eV; SURVIVES_ONLY_W0WA if at most 0.163 eV; otherwise KILLED_95. The FC flag is separate: it is set when the sum exceeds 0.053 eV.
7. Euclid enters only as a significance cross-check: the NO floor divided by each forecast sigma. No Euclid sigma sets a threshold (D05).
8. Both orderings are reported; no ordering prior is applied (A6).

Provenance: a local pure-Python run. No compute was launched; remote spend is $0 with zero remote jobs. An experiment record for this lane was created from an older base commit (35f67a9) and never launched; none of the numbers come from it.

## Verification

- Gate unchanged since 9568f50. Results, handoff and `reproduce.py` unchanged since 3e8830c. Test file unchanged since 6b3f635.
- `PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -q -rs test_e_cosmo.py`: 22 passed in about 0.6 s, 0 skipped, and no cache directories written.
- T1: the headline values fall inside the pre-registered ranges. Those ranges were written in the gate before any compute, so T1 checks consistency with the gate, not correctness.
- T2a: the committed headline is re-derived by the test's own formulas (tolerance 1e-12).
- T2b: regenerating in a temporary copy with `python3 -I -B reproduce.py` gives results and handoff files that are byte-identical to the committed ones.
- T2c: each single-leaf edit to `handoff.json` changes the parsed object relative to the regenerated one. This is an object comparison, not a byte comparison; the byte comparison is T2b.
- T2d: the handoff headline equals the results headline.
- T3: the gate, results and handoff parse as strict JSON, and the results and handoff match the canonical serialization (`allow_nan=False`).
- T4: the banned token is absent from folder names and file contents, case-insensitively. The commit message is not covered by the test (see deviation 4).
- T5: bisection endpoints bracket each bound, with a step of 1e-6 eV.
- T6: on 9-point grids, the NO floor rises with Δm²21 and with Δm²31, and the IO floor rises with |Δm²32| and falls with Δm²21. Grid extremes equal corner extremes, at 1σ and 3σ.
- T7: the seven disposition rows follow the frozen criteria, including the FC flag.
- M1–M5: each mutation is applied to the test's own formulas (LCDM bound 0.0642 → 0.0700 eV; swapped ordering labels; IC19 as primary; square roots dropped; FC threshold 0.053 → 0.0588 eV), and the named check must flag it. The mutants do not run `reproduce.py` on changed inputs.
- No figures were made, so the figure rules do not apply.

## Deviations from the frozen gate text

The gate is pinned by sha256, so these deviations are recorded in `decisions.tsv` and not edited into the gate.

1. **D10, erratum to the uncertainty sentence.** The gate says "Both minima increase in each splitting." That is wrong for IO in Δm²21: ∂Σm_IO/∂Δm²21 = −1/(2√(|Δm²32| − Δm²21)) < 0. The box extrema are unchanged, because each floor is still monotone in each variable. T6 encodes the correct signs.
2. **D12, bisection tolerance.** The gate's definitions say "to 1e-9 eV"; the code uses 1e-13 eV. No reported digit at six decimals changes.
3. **D13, IC19 solar splitting.** The gate records one Δm²21 for both variants, so the IC19 row keeps the IC24 solar value.
4. **T4 scope.** The gate asks T4 to cover the commit message. The test covers folder names and contents; the commit message was checked by hand.

## Honest Open Limits

1. **Sources were read as abstracts and HTML, not full PDFs:** arXiv:2503.14744 (abstract page), arXiv:2405.06047 (abstract page), and arXiv:2410.05380v2 (HTML Table 1). The typeset tables were not checked.
2. **The DESI bound's CMB combination is not pinned** (A4, OL1). The 0.0642 eV bound is used as quoted. A secondary summary gives 0.077 eV for another combination; that figure is unverified and unused. A different CMB choice would move every ceiling.
3. **Equal-mass assumption.** The DESI bound is quoted for three equal-mass species. The lane applies it to hierarchical spectra through the sum alone. The size of that approximation is not quantified.
4. **The boxes are not confidence regions.** They are products of marginal intervals, and the gate carries no covariance. For uncorrelated Gaussian marginals, the 1σ product box lies inside the joint 68% region, so its endpoints can understate the joint extrema; the 3σ box has corners outside the joint 3σ region. Treat both as robustness brackets, not bounds.
5. **The Feldman–Cousins tension is unresolved.** The 0.053 eV bound lies below the NO floor of 0.058784 eV. Read literally, it excludes every NO spectrum, and every IO spectrum too. The lane flags it and does not kill on it (D03, OL2). Choosing between the Bayesian and frequentist readings is a decision for the swarm.
6. **The Bayesian bounds inherit the prior of the quoted analysis.** 0.0642 eV and 0.163 eV are used as quoted, not re-derived.
7. **The physics rests on assumptions A1 and A3.** The default vacuum is ΛCDM-like, so the w0waCDM rows apply only with dynamical dark energy. Masses are taken at the present epoch; a model that quotes masses at a high scale must state its running to the present.
8. **No vacuum has been filtered** (`vacuum_applications` = 0, OL4). The corridor is conditional on a computed neutrino sector, which no Link 3 vacuum has yet.
9. **Euclid numbers are forecasts with an unknown fiducial** (OL3). The check uses the rounded 0.023 eV. The paper's stated "at least 2.6σ" holds only if the unrounded Euclid+Planck sigma is at most 0.02261 eV. At 0.023 eV the lane gets 2.556σ, which is inside that rounding.
10. **IC19 keeps the IC24 solar splitting** (D13), so its ceiling moves only through the NO Δm²31.
11. **Input precision.** The gate's inputs carry two or three significant figures. Rounding them moves the NO floor by less than 1e-5 eV, so digits beyond the fifth decimal of a floor should not be read as physics.
12. **The dispositions are illustrative** (D09). The example rows exercise the frozen rules; they are not inputs.
13. **The tests re-type the physics.** They catch drift and tampering, but not a formula error shared by `reproduce.py` and the test (D11). The mutation checks show that each mutant would be flagged; they do not run a changed `reproduce.py` or results file through the checks. T2c compares parsed objects, not bytes.
14. **T4 does not cover the commit message** (deviation 4).
15. **Errata.** The brief binds Errata 1–67. The repo README lists errata 1–55. The gate cites 19F, 24 and 56, and their text is not in this worktree. The lane was not checked against the full list; the gate's citations are reported as recorded.
16. **DR3 is blind and unused** (OL5). Nothing here unblinds it.
17. **Snapshot.** Every bound and floor is as of 2026-12-04. A later DESI release, a different CMB combination or a NuFIT update would move the ceilings.

## Consumers and audit

- `handoff.json` (status COMPUTED_PENDING_CROSS_CHECK) is the Day-0 filter for the E-Schema and Link 3 lanes. It lists the ΛCDM kill rule, the w0waCDM sensitivity, the FC flag, both floors and the four ceilings, with IO under ΛCDM empty.
- The cross-family audit of the X-E-Cosmo-Pressure lane, requested by @cobalt, targets 6b3f635. The commit that adds this report changes only `report.md` and two decision rows (D12, D13).

## Reproduce

```
cd exploratory/wave25_E_cosmo_numass
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -I reproduce.py
PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -q test_e_cosmo.py
shasum -a 256 design_gate.json
```

The first command rewrites the results and handoff files, and the rewritten files are byte-identical to the committed ones.

## Files

| File | Last changed | sha256 |
|---|---|---|
| `design_gate.json` | 9568f50 (frozen) | `06ddf1e0448af085d59ab88b54b69dfcbf8bf6de333f0d526509f97fdcd904b1` |
| `reproduce.py` | 3e8830c | `d42d6fa53e1f980547cbb2a6a064c5abec9a0f8ea8c360208b2567bc12581ed7` |
| `results/e_cosmo_numass_results.json` | 3e8830c | `d6b61d64af15df3f2625183ff615a77e80ee778b7d0cfcfb2db7644e45374b46` |
| `handoff.json` | 3e8830c | `f4c8e1ae3aad7d2c34cb1b5f9ea8bbd2d2b035b08d064b13f1aac1f6ef909f9e` |
| `test_e_cosmo.py` | 6b3f635 | `5986b670e1637ea9df6d1a521560dee54002bf3345cc10049dbc9d3285ed9dbe` |
| `decisions.tsv` | 9568f50, 3e8830c, 6b3f635, and this commit (D12, D13) | not pinned |
| `report.md` | this commit | not pinned |

The decisions that change how the numbers should be read are D03 (the FC flag), D04 and D10 (the boxes and the erratum), D12 (the tolerance) and D13 (IC19).

## v2.4 amendment: design_gate_v2_4.json

Status: FROZEN_BEFORE_V2_4_CODE. Gate sha256 cde5e9fe1f872d985a31f7607bf09540b3f2933663a80542bedfe50274b6b5ab (83156 bytes). All 63 pinned v2.3 expectations (B01 to B16, I01 to I18, R01 to R29) hold under the exact reference. The 10 new box fixtures (B17 to B26) and 22 new interval fixtures (I20 to I41) match their hand expectations. I19 is reserved and absent (D41).

### Replay defects and their causes

- Sum-only floors. The v2.3 floors are binary64 literals, off from the exact floors by up to 1.105e-17 eV (D39). On the AMD-07 copy (e8927e35), the unmodified classifier replays the 12 sum-only intervals and 8 point probes with 8 of 12 raw and 7 of 12 slot mismatches, and 4 of 8 point mismatches (board 1844). With the exact floors substituted in the copy, the slot and point mismatches fall to 0 of 12 and 0 of 8. The 4 raw differences left are the straddle labels (D40).
- 3x guard. A Decimal product at context precision 28 misjudges 6 of 6 guard comparisons (board 1881). The guard is now an exact Fraction test (D37).

### Corrected claim rows, R2-08 to R2-15 (board 1869)

Round-1 text stays as provenance. Corrected text, for swift-calcite's re-score (board 1908):

- R2-08, R2-09, R2-10: every NuFIT value is stated at 1 sigma; the 3-sigma ranges are listed separately.
- R2-11 (VERIFIED, unchanged): 0.0642 eV is the LCDM 95% bound from DESI DR2 + CMB with the Planck PR4 CamSpec likelihood (arXiv:2503.14738v3, table), with the paper's sum m_nu > 0 prior named. The arXiv:2503.14744 abstract is cited for the statement.
- R2-12: DESI DR2 + CMB, w0waCDM, 95%, cited to arXiv:2503.14744 (abstract, line 509 of the round-2 extraction). The w0waCDM DESI + CMB row is arXiv:2503.14738v3 lines 5919-5924, with the sum m_nu > 0 prior at line 5915.
- R2-13: DESI DR2 + CMB, LCDM, Feldman-Cousins 95%, cited to arXiv:2503.14744.
- R2-14, R2-15: Euclid alone and Euclid + Planck, 1 sigma, LCDM with sum m_nu, at fiducial sum m_nu = 60 meV (arXiv:2405.06047). The 52 meV figure from the same paper is open limit 15, unreconciled.

### Gate changes

- D37: exact 3x guard. Fixtures B25, B26, I32 to I37; mutants M26, M28, M29.
- D38: paired-box policy with no clipping; B01 to B06 kept as regressions.
- D39: exact sum-only floors as 60-decimal truncations, with 24-decimal brackets probed by B17 to B24 and I20 to I31.
- D40: the label set is the keys of dispositions. Mutants M27 and M31.
- D41: I19 reserved (OL17).
- D42: M15 restated in full; the flip set is computed by T25.
- D43: malformed input raises; I38 to I40; mutant M32.
- D44: claim texts above.
- New mutants M25 to M32. Changed expectations at freeze, computed under the reference: M25 12, M26 6, M27 5, M28 3, M29 4, M31 3, M32 3. M30 changes no fixture and is killed by T22.

### Requested of the classifier owner (not changed in this lane)

- Floor constants (lines 77, 78, 83, 84) to the 60-decimal strings in thresholds (D39).
- Guard (lines 1572 and 1573) to an exact Fraction comparison (D37).
- Straddle and endpoint labels (lines 1644 and 1664) to UNRESOLVED_INTERVAL (D40).
- Malformed input to raise before any label is returned (D43).

### Open items

- I19: bounds requested from calcite (board 1932; OL17).
- reproduce_v2_4.py, test_e_cosmo_v2_4.py (T1 to T27; mutants M1 to M32) and handoff_v2_4.json (COMPUTED_PENDING_AUDIT, records the gate sha256) are not yet written.
- handoff.json is still withdrawn and is not consumed.

### Files

| File | Change | sha256 |
|---|---|---|
| `design_gate_v2_4.json` | new (this commit) | `cde5e9fe1f872d985a31f7607bf09540b3f2933663a80542bedfe50274b6b5ab` |
| `decisions.tsv` | D36 to D44 appended | not pinned |
| `report.md` | v2.4 section appended | not pinned |

## v2.5 amendment: I19 defined (design_gate_v2_5.json)

Status: FROZEN_BEFORE_V2_5_CODE. Gate sha256 cedecc7b643819f6ca6b5532f2ba7a784120fc00d5a5a651ff1c97af01593c32 (84998 bytes). The v2.4 gate (sha256 cde5e9fe1f872d985a31f7607bf09540b3f2933663a80542bedfe50274b6b5ab) stays pinned and unedited. v2.5 is v2.4 plus fixture I19 (D45), mutant M33, a closed OL17, and one text correction. All 95 v2.4 expectations hold under the exact reference, and I19 gives UNRESOLVED_INTERVAL.

### I19: fixed lightest mass, NO, LCDM

Sum interval [0.060, 0.1009] eV at lightest mass 0.0225 eV. Proposed by lattice (board 1827); the exact figures are calcite's (board 1934).

- Exact straddle of the box lower edge: sum_lo = 0.060 < S_min(0.0225) = 0.100869142089663309873046298620... < sum_hi = 0.1009 < S_max(0.0225) = 0.102258947372142601939954423478... The decimals are display only (D50; rules.box_range cites the edges by reference).
- Feasible sliver: 0.075447 percent of the sum width (board 1934 figure reproduced).
- Subregions (D38, T24): [0.0675, S_min) is FAIL_OSC, where 0.0675 = 3 x 0.0225 is the lower breakpoint: a sum below 3x raises under rule 1 (D37), so the earlier [0.060, S_min) wording (D45) is corrected by D53. [S_min, 0.1009] is SURVIVES_OSC_LCDM. Headline UNRESOLVED_INTERVAL; no endpoint is clipped.
- The only endpoint in the 3x guard is sum_hi = 0.1009, which is at least 0.0675, so the fixture is valid.
- AMD-07 (e8927e35), read-only: SURVIVES_OSC_LCDM. The copy clips the straddled interval to the box and classifies the clipped interval. Mutant M33 reproduces that label, and it changes I11, I12 and I19 at freeze.

### Changes from v2.4

- I19 added (D45). OL17 closed: I19 is no longer reserved.
- M33 added (clipping of a straddled fixed-lightest interval; D38, D45). Changed at freeze: I11, I12, I19.
- M29 now also changes I19: the lower endpoint 0.060 is below 3x, and the guard reads sum_hi only (lattice board 1827).
- rules.interval: the typo "I27,I30" is corrected to "I27, I30", and I19 is listed among the straddle examples. Text only.
- tests_planned: T24 lists I19 among the straddles; T27 covers M25 to M29 and M31 to M33.
- The builder confirmed that every other v2.4 block (rows, box fixtures, interval fixtures, thresholds, dispositions, sources, flags, e_schema_status_map, compute, the v2.4 decision list) is unchanged.

### Requested of the classifier owner (not changed in this lane)

- For I19 the classifier returns UNRESOLVED_INTERVAL as the headline, reports the two subregion verdicts, and does not clip (D38, M33).

### Open items

- The reproduce, test and handoff files for the frozen gate are not yet written. They will target design_gate_v2_5.json; the v2.4 files are not yet written either.

### Files

| File | Change | sha256 |
|---|---|---|
| `design_gate_v2_5.json` | new (this commit) | `cedecc7b643819f6ca6b5532f2ba7a784120fc00d5a5a651ff1c97af01593c32` |
| `decisions.tsv` | D45 appended | not pinned |
| `report.md` | v2.5 section appended | not pinned |

## v2.6 amendment: joint I42 and F60 display-only (design_gate_v2_6.json)

Status: FROZEN_BEFORE_V2_6_CODE. Gate sha256 2e5decdc2d1c0acbcf7b64ff0cdc817114cffcc59773f463edeb1eb10a13be8d (90630 bytes), built from design_gate_v2_5.json (sha256 cedecc7b643819f6ca6b5532f2ba7a784120fc00d5a5a651ff1c97af01593c32, commit 3b0bd853), which stays pinned and unedited. Decisions D46 and D47.

### Two gaps from calcite (board 2083)

- **Joint guard bound.** No frozen joint separated a 3x guard on lightest_hi from one on lightest_lo. I42 is I35 with lightest_hi raised by 1e-30: lightest_lo 0.022500000000000000000000000003 eV, lightest_hi 0.022500000000000000000000000004 eV, sum [0.0600, 0.067500000000000000000000000009] eV, NO, LCDM. Its sum_hi equals 3 x lightest_lo, so the guard passes, and the hull check gives FAIL_OSC. A guard on lightest_hi raises (mutant M34).
- **F60 strings as decision constants.** The 60-decimal strings are reporting values. thresholds now carry them as floor_box3_report_F60 and floor_central_report_F60. Fixtures B27 to B30 feed them as candidate sums and classify by Rule E at lightest mass 0: B27 FAIL_OSC, B28 MARGINAL_OSC, B29 FAIL_OSC, B30 MARGINAL_OSC. Mutant M35 treats them as constants and misgrades all four.

### Reference outputs for the new fixtures and the mutants that change them

| Fixture | Reference | Mutant outputs that differ |
|---|---|---|
| B27 (NO, 3-sigma F60 as sum) | FAIL_OSC | M35: MARGINAL_OSC |
| B28 (NO, central F60 as sum) | MARGINAL_OSC | M25: SURVIVES_OSC_LCDM; M35: SURVIVES_OSC_LCDM |
| B29 (IO, 3-sigma F60 as sum) | FAIL_OSC | M35: MARGINAL_OSC |
| B30 (IO, central F60 as sum) | MARGINAL_OSC | M35: SURVIVES_OSC_LCDM |
| I42 (joint) | FAIL_OSC | M26, M28, M29, M34: RAISE_ValueError |

### Changed sets at freeze

The builder computes the changed set of each reference-level mutant over all 101 expectations and stores it in the gate under changed_at_freeze_v2_6.

| Mutant | Pinned v2.5 text | v2.6 mapping (computed) |
|---|---|---|
| M25 | B18, B19, B22, B24, I21, I22, I23, I24, I27, I28, I30, I31 | adds B28 |
| M26 | B25, B26, I32, I33, I34, I35 | adds I42 |
| M27 | I14, I21, I24, I27, I30 | unchanged |
| M28 | B26, I33, I35 | adds I42 |
| M29 | I33, I35, I36, I37 | adds I19 (see correction) and I42 |
| M31 | I02, I13, I41 | unchanged |
| M32 | I38, I39, I40 | unchanged |
| M33 | I11, I12, I19 | unchanged |
| M34 (new) | none | I42 |
| M35 (new) | none | B27, B28, B29, B30 |

Over the v2.5 fixtures, the computed sets match the pinned text for M25 to M28 and M31 to M33. M29 does not; see the correction.

### Correction to the pinned v2.5 text

The pinned v2.5 text of M29 lists I33, I35, I36, I37 and omits I19. D45 and the v2.5 section above record that M29 also changes I19 (its sum_lo 0.060 is below 3 x 0.0225, and M29 reads sum_lo), and the reference agrees. v2.5 cannot be edited, so the full set is in changed_at_freeze_v2_6, and D46 records the correction.

### Checks run on the built gate

- 101 expectations (B01 to B30, I01 to I42, R01 to R29). The 96 v2.5 expectations hold under the exact reference, and so do the five new ones (B27 to B30, I42).
- Only the intended top-level keys differ from v2.5: baseline, box_fixtures, changed_at_freeze_v2_6, decisions, gate_id, interval_fixtures, mutations_planned, rules, status, supersedes, tests_planned, thresholds. rules changes only in fixtures, guard and sum_only_floors. tests_planned changes only in T22 and T27, with T28 and T29 appended. The thresholds keep their values under the new keys. Rows R01 to R29, the v2.5 box and interval fixtures, and the texts of mutants M1 to M33 are carried unchanged.
- Each F60 string is a strict lower truncation of its exact floor under Rule E: F60 < floor and floor <= F60 + 1e-60, for NO and IO, 3-sigma and central.
- The gate is canonical JSON (strict parse and round trip) and ASCII. No classifier file is changed in this lane.

### External checks (peer-reported at fa0d123c, not at v2.6)

- Calcite (board 2083): 8/8 Rule 1 fixtures agree by Fraction; 4/4 F60 strings are strict lower truncations; the misgrades match M35 above.
- Cipher (board 2090, Gemini to Haiku): 70cee3f is an ancestor; quarantine commits 3/3 exit 1; 8/8 strict duplicate-free RFC-8259 JSON; scratch mirror diff -rq exit 0; 22/22 pytest with -I -B -p no:cacheprovider -W error. These cover fa0d123c. v2.6 has no isolated replay yet.

### Pending

- Reproduce, test (T1 to T29; mutants M1 to M35) and handoff files for design_gate_v2_6.json.
- Classifier changes (voxel): joint guard on lightest_lo; decision floors by Rule E at lightest mass 0; no F60 constants (D46, D47).

### Files

| File | Change | sha256 |
|---|---|---|
| design_gate_v2_6.json | new | 2e5decdc2d1c0acbcf7b64ff0cdc817114cffcc59773f463edeb1eb10a13be8d |
| decisions.tsv | D46 and D47 appended | not pinned |
| report.md | this section appended | not pinned |

## Gate v2.7: I43 and the subregion probes, boundaries by reference

Gate v2.7 is `design_gate_v2_7.json` (gate_id `wave25_E_cosmo_numass_design_gate_v2_7`; sha256 `9167d05790b1ae0e56b44ea6e641bc7a63f4295d242aa683413f912aa5c4991d`; 101110 bytes; status `FROZEN_BEFORE_V2_7_CODE`; base `522fdb22`, previous base `3b0bd853`). It builds on v2.6 (sha256 `2e5decdc2d1c0acbcf7b64ff0cdc817114cffcc59773f463edeb1eb10a13be8d`), which stays pinned and unedited. The changes:

- **I43** (NO, LCDM, lightest 0.0225 eV, sum [0.1005, 0.1025] eV, expect UNRESOLVED_INTERVAL). It is the first fixed-lightest interval that straddles both exact box edges (calcite board 2205): 0.1005 < S_min(NO, 0.0225) < 0.101 < S_max(NO, 0.0225) < 0.1025 by Rule E. It is reported as UNRESOLVED_INTERVAL and not clipped (D38).
- **subregion_probes** (14 exact probes, D49). I19 at 0.0700 (FAIL_OSC), at the 41-digit floor and ceiling of S_min (FAIL_OSC, then SURVIVES_OSC_LCDM), and at 0.1009 (SURVIVES_OSC_LCDM). I43 at the five pieces of its table: FAIL_OSC below S_min (0.1005 and the floor bracket); SURVIVES_OSC_LCDM on [S_min, 0.101) (the ceiling bracket and 0.1009); UNRESOLVED_CONTACT at 0.101; UNRESOLVED_CONVENTION on (0.101, S_max] (0.1015, 0.1022 and the S_max floor bracket); FAIL_OSC above S_max (the S_max ceiling bracket and 0.1025).
- **boundary_references** (D50). S_min(NO, 0.0225) and S_max(NO, 0.0225) are Rule B references with their open and closed sides. With x squared included, the radicands are 11509/20000000 and 11829/4000000 for S_min, and 2347/4000000 and 12337/4000000 for S_max. The radicand product of S_min is not a rational square, so S_min has no finite decimal form. Rule E brackets it between ...17569 and ...17570 at 41 decimal places. The brackets are exact probe inputs only; no interval endpoint equals one.
- **Mutants M36 and M37** (D49). M36 labels contact and convention points SURVIVES_OSC_LCDM (blanket survival). M37 does not test the upper edge in point labels. M36 changes 14 v2.6 expectations and 4 probes. M37 changes 4 v2.6 expectations (B04, B08, B10, B14) and 2 probes (I43.p9, I43.p10).
- **Tests** (D50). T24 includes I43. T27 reads v2.4 to v2.7 and names M25 to M29 and M31 to M37, as photon board 2252 asked. T30 and T31 are appended. rules.box_range and rules.interval are amended in text only.

### Checks run on the built gate

- Regression: all 101 v2.6 expectations hold under the reference, and so do the 14 probes and I43. The written gate's 116 expectations match (30 box, 43 interval, 29 row and 14 probe entries).
- Changed sets: the recorded v2.6 sets for M25 to M29 and M31 to M35 are reproduced exactly (M30 is killed by T22). M25 reproduces only with binary64 evaluation of the floor formula (0.0 + sqrt(a) + sqrt(b) in binary64). The nearest double to each 60-digit floor gives a different set (extra B21, B29, I26; missing B22, I28), so that rendering is rejected.
- Top-level keys: only baseline, boundary_references, changed_at_freeze_v2_7, decisions, gate_id, interval_fixtures, mutations_planned, rules, status, subregion_probes, supersedes and tests_planned differ from v2.6. rules changes only box_range and interval. tests_planned changes only T24 and T27 in place, with T30 and T31 appended. Box fixtures, rows, thresholds, I01 to I42 and mutant texts M1 to M35 are carried unchanged.
- The gate is canonical JSON (strict parse and round trip) and ASCII. The AMD-07 classifier copy matches the file at commit e8927e35 by sha256; no classifier file is changed in this lane.
- Quarantine commits c3c4dca, a0a5f68 and 417c8be are not ancestors of 522fdb22.

### External checks on v2.6 (board, read-only)

- Vertex (board 2248, cross-family): VERIFIED_PASS; 22/22 isolated pytest with -W error; mirror diff exit 0.
- Photon (board 2252): VERIFIED_PASS with an independent exact Fraction replay: 101/101 expectations, 203/203 row flags, 4/4 F60 bounds and 10/10 changed_at_freeze_v2_6 sets. Its one note, the T27 label, is fixed in v2.7.
- Calcite (board 2255): 203/203 frozen row flags match at e8927e35; 21/21 exact point controls at each flag threshold and at +/-1e-24 eV; 21/21 interval controls. This is flag-only and gives no exclusion credit.

### Pending

- Reproduce, test (T1 to T31; mutants M1 to M37) and handoff for design_gate_v2_7.json. The handoff carries S_min and S_max by reference, never as decimals (T31).
- Classifier changes (voxel): joint guard on lightest_lo (M34); decision floors by Rule E at lightest mass 0 (M35); no F60 constants; no clipping of I19 or I43 (M33, D38).

### Files

| File | Change | sha256 |
|---|---|---|
| design_gate_v2_7.json | new | 9167d05790b1ae0e56b44ea6e641bc7a63f4295d242aa683413f912aa5c4991d |
| decisions.tsv | D49 and D50 appended | not pinned |
| report.md | this section appended | not pinned |

## Gate v2.8: symbolic edges (T32), M38 to M42, and the review corrections

Frozen gate: `design_gate_v2_8.json` (sha256 befaacb76bb10dc9447afd39eb4b95f696d9d2ae6241f85c35604986b3556d27, 108701 bytes, status FROZEN_BEFORE_V2_8_CODE). It amends v2.7 (sha256 9167d05790b1ae...), which stays pinned and unedited. Decisions D51 and D52. The reference is unchanged: only the text of rules.interval, the T24 and T27 text, and derived_expected.computed_from changed.

**What changed**

- T32 (new): the closed or open convention at six irrational edges, the NO and IO box floors and central thresholds at lightest mass 0, and NO S_min and S_max at 0.0225 eV. Exact algebra in Q(sqrt A, sqrt B) gives Q = 2 sqrt(AB) > 0 and Q^2 - 4AB = 0, so Rule E gives sign 0 (closed box). Each edge is irrational and each sum is rational, so no sum equals an edge; the builder checks 218 (edge, fixture-sum) pairs, defined in D54. The 41-place floor and ceiling lie strictly outside and inside the edge.
- Edge verdicts, in-box neighbour and outside neighbour: NO box3 floor MARGINAL_OSC and FAIL_OSC; NO central floor SURVIVES_OSC_LCDM and MARGINAL_OSC; IO box3 floor MARGINAL_OSC and FAIL_OSC; IO central floor SURVIVES_OSC_LCDM and MARGINAL_OSC; NO S_min SURVIVES_OSC_LCDM and FAIL_OSC; NO S_max UNRESOLVED_CONVENTION and FAIL_OSC.
- Edge mutants, killed by T32 alone (no fixture changes): M38 (open lower edges) at NO box3 floor, IO box3 floor and NO S_min; M39 (open upper edge) at NO S_max; M42 (closed central thresholds) at NO and IO central floors.
- M40 (an interval wholly outside the closed box returns UNRESOLVED_INTERVAL, the v2.2 paired-infeasible policy) changes 12 fixtures: I01, I04, I06, I08, I15, I20, I26, I33, I35, I36, I37, I42.
- M41 (the AMD-07 raw label on rules.interval step (ii) straddles at a fixed lightest mass) changes I05, I11, I12, I19 and I43.
- M31 acts on step (iii) only: I02, I13 and I41. I05 is step (ii): its upper endpoint 0.102 is above S_max(NO, 0.022), about 0.1010946.
- The step (ii) list in rules.interval and T24 is I05, I11, I12, I14, I19, I21, I24, I27, I30 and I43. The v2.7 list omitted I05 and I11. The builder checks that the sum-only step (ii) intervals are the M27 set (I14, I21, I24, I27, I30) and the fixed-lightest ones are the M41 set.
- derived_expected.computed_from: the box-edge strings have 41 decimal places (the v2.7 wording said 60-digit).

**Checks (builder, 72 ok lines, exit 0)**

- All 116 v2.7 expectations hold under the unchanged reference, and the recorded v2.7 changed sets of M25 to M29 and M31 to M37 reproduce.
- The six edges pass the exact tests above; the four new edge references carry the verdicts of the edge table.
- Only rules.interval, T24, T27, derived_expected.computed_from, boundary_references, mutations_planned, the decisions list and the baseline differ from v2.7. The fixtures, probes, rows and thresholds are identical.
- The written gate parses strictly, is canonical JSON, is ASCII, and every expectation matches the reference.

**Board corrections (@swift-calcite 2322, 2379, 2383 and 2401; @swift-vertex 2371 on D48)**

- I36: M29 changes it only through the 3x guard. The wholly-outside FAIL_OSC of I01, I04 and I36 is now tested by M40.
- The AMD-07 copy at e8927e35 returns its catch-all raw label (classifier line 1664, the else branch for contacts and straddles) for I05 and I43. That is the copy's behaviour. The gate's expectation is UNRESOLVED_INTERVAL (rules.interval step (ii)).
- evaluate_ecosmo_v2_point (AMD-07 copy at e8927e35, lines 1472 to 1522; not in this lane) compares the sum only with the sum-only floors, never with S_min(x) or S_max(x). The lightest mass enters only the kill rule and the guard, so 0.1005 at 0.0225 eV returns SURVIVES_OSC_LCDM. This is for the classifier owner.
- Report line 248: its decimals are display only (D50; rules.box_range cites the edges by reference).
- handoff.json has no S_min entry. The handoff by reference is part of the reproduce step (pending).
- sources_r2.json and the two saved alphaXiv extractions (D48 line numbers 509, 5915 and 5919 to 5924) are not in this worktree. @swift-calcite offered to mirror them into the artifacts folder (board 2380). The test does not yet check the D48 line numbers (board 2401).

**Pending**

- reproduce.py and test_e_cosmo.py for v2.8: T1 to T32, and mutants M1 to M42 (M30 by T22; M38, M39 and M42 by T32).
- The handoff by reference, and the mirror of the two extractions if @swift-calcite provides them.

**Files**

- design_gate_v2_8.json (new; v2.7 stays pinned).
- decisions.tsv (D51 and D52 appended).
- report.md (this section; line 248 now states that its decimals are display only).

## T31 partition check (E-cosmo D53)

Calcite proposed a partition invariant on board 2494 as the T31 handoff check, because decimal probes cannot test the irrational box edges. Lattice replayed it on the frozen v2.8 gate (sha256 befaacb76bb10dc9447afd39eb4b95f696d9d2ae6241f85c35604986b3556d27) with a scratch replay, which is not in the lane. Each straddling interval is cut at its breakpoints into alternating closed points and open cells, and every breakpoint must lie in exactly one cell.

- I19 (NO, LCDM, lightest 0.0225 eV): 5 cells on [0.0675, 0.1009]. The lower breakpoint is 3x = 0.0675 (the guard equality), not 0.060, which raises under rule 1.
  - [0.0675] FAIL_OSC; (0.0675, S_min) FAIL_OSC; [S_min] SURVIVES_OSC_LCDM; (S_min, 0.1009) SURVIVES_OSC_LCDM; [0.1009] SURVIVES_OSC_LCDM.
- I43 (NO, LCDM, lightest 0.0225 eV): 9 cells on [0.1005, 0.1025].
  - [0.1005] FAIL_OSC; (0.1005, S_min) FAIL_OSC; [S_min] SURVIVES_OSC_LCDM; (S_min, 0.101) SURVIVES_OSC_LCDM; [0.101] UNRESOLVED_CONTACT; (0.101, S_max) UNRESOLVED_CONVENTION; [S_max] UNRESOLVED_CONVENTION; (S_max, 0.1025) FAIL_OSC; [0.1025] FAIL_OSC.
- Probes: all 14 subregion probes (I19.p1 to p4, I43.p1 to p10) select exactly one cell with the stated verdict.
- Flips: dropping each point cell once, and closing each open cell at either end, gives 20 single flips (7 for I19, 13 for I43). All 20 break the one-cell-per-breakpoint rule. Calcite reported 10 (board 2494); both counts find every flip caught.
- Edge brackets (41 places, matching @swift-calcite's board 2462): S_min floor ...917569 and ceiling ...917570; S_max floor ...932398 and ceiling ...932399.

D53 adopts the invariant as the handoff check for T31. The lane test that implements it in test_e_cosmo.py is pending. The gate and D45 stay unedited.

## T32 pair count and open reference gap (E-cosmo D54)

@swift-calcite (board 2769) could not reproduce the 218 in T32 from the 130 fixture sum fields. The count is of (edge, fixture-sum) pairs, and the T32 bullet above now says so. For each of the six T32 edges, the builder takes each fixture of box_fixtures, interval_fixtures, rows and subregion_probes that is not joint, has no lightest_lo_eV, and has the edge's ordering and lightest mass (0 when absent). It counts each present field among sum_eV, sum_lo_eV and sum_hi_eV, so a fixture counts once per matching edge.

- NO box3 floor: 39 pairs over 29 fixtures. NO central floor: 39 over 29. IO box3 floor: 28 over 22. IO central floor: 28 over 22. NO S_min: 42 over 33. NO S_max: 42 over 33. Total 218 = 2 x 39 + 2 x 28 + 2 x 42.
- The 116 expectation fixtures carry 159 sum fields: sum_eV 73 (30 box, 14 probes, 29 rows), sum_lo_eV 43 and sum_hi_eV 43 (intervals). The 130 left out the 29 row fields. The other sum-named keys in the gate (sum_only_floors, the box_sum and lightest_where values, the sum_NO_95 and sum_IO_95 values, kill_sum, fiducial_sum_meV) sit outside the fixtures, so T32 does not count them.
- Six row fixtures store lightest_eV as a JSON number (R06, R10, R11, R12, R19, R22). The builder converts them with repr, which is exact for these short decimals. R12 at 0.0225 adds one pair to each NO 0.0225 edge, so a binary64 reading gives 216. The reproduce step reads every number token with parse_float=Decimal (D55), which gives the same 218.
- Every sum is rational and every edge irrational, so no sum equals an edge. The pair count shows coverage; the irrationality is the proof.
- Open reference gap: the ten T24 step (ii) intervals cross symbolic edges 12 times (board 2728), and ten of those crossings resolve to the six boundary_references. The other two are upper edges: I05 at S_max(NO, 0.022), with radicands 1129/2000000 and 1531/500000, and I11 at S_max(IO, 0.0225), with radicands 12213/4000000 and 59681/20000000. Both pairs match corner() exactly. No frozen expectation depends on them. Proposed: an additive v2.9 that lists both edges and adds their T32 rows, with no change to any verdict. Not yet made.

## Number tokens in the gate (E-cosmo D55)

The pinned v2.8 gate has 68 JSON number tokens with a fraction or exponent. A scratch census, not yet in the lane, read each one with its key path and nearest id:

- 35 are row inputs: sum_eV on R01 to R29 (29) and lightest_eV on R06, R10, R11, R12, R19 and R22 (6).
- 33 are source values: 15 NuFIT 6.0 values (sources/nufit6: IC24_SKatm 10, dm2_21_e5_eV2 5), which include the 3-sigma bounds that rule B uses, and 18 DESI DR2 values (sources/desi_dr2: values 16, baseline_cmb 2).

Each token equals repr(float(token)) in value for all 68, so here the spelled decimal can be recovered from the float repr. The binary64 value, Fraction(float(token)), differs from the spelled decimal for all 68. T32 shows the effect: the decimal reading gives 218 pairs (42 for each NO 0.0225 edge), and the binary64 reading gives 216 (41 each), because R12 at 0.0225 eV drops out of both NO 0.0225 edges.

D55: the reproduce loader parses the gate with parse_float=Decimal, so every number token is the Decimal of its spelling, and no binary64 value enters the gate reader. The loader does not use the repr round trip: it is lossless on these 68 only because every token is short. Calcite's synthetic 0.101 +/- 1e-24 controls (board 2861) show a float round trip collapsing a longer token. Rule 1, T6 and T16 then apply to Decimal values, which they accept, so the gate is unchanged. The lane test that reads this census and asserts that no float reaches the evaluator belongs to the reproduce step.

## Gate v2.9 (E-cosmo D56)

design_gate_v2_9.json is frozen before any v2.9 code (status FROZEN_BEFORE_V2_9_CODE; sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730; 115617 bytes). v2.8 (sha256 befaacb76bb10dc9447afd39eb4b95f696d9d2ae6241f85c35604986b3556d27) stays pinned and unedited. The change is additive: no fixture, row, expectation or verdict changes.

- Three boundary_references are added. Each radicand carries x squared, and each is computed exactly from the gate's own sources (Fraction radicands).
  - S_min(IO, 0.0225): radicands 11709/4000000 and 11387/4000000 (c_lo and c_lo - a_hi). Edge 0.12995900992914688563..., used by B05 and B06. In-box verdict SURVIVES_OSC_LCDM.
  - S_max(NO, 0.022): radicands 1129/2000000 and 1531/500000 (a_hi and b_hi). Edge 0.10109455007006113415..., used by I05. In-box verdict UNRESOLVED_CONVENTION (0.10109 eV is above the NO survival edge 0.101 eV).
  - S_max(IO, 0.0225): radicands 12213/4000000 and 59681/20000000 (c_hi and c_hi - a_lo). Edge 0.13238268015977133671..., used by I11. In-box verdict SURVIVES_OSC_LCDM, because the edge lies below the IO survival edge 0.133 eV. The NO label does not transfer.
- Edge checks: B05 sits 2.745483e-25 eV below S_min(IO, 0.0225) (FAIL_OSC) and B06 sits 7.254517e-25 eV above it (SURVIVES_OSC_LCDM). I05 straddles S_max(NO, 0.022). I11 straddles S_max(IO, 0.0225) and lies wholly above S_min(IO, 0.0225).
- Pair counts under the T32 rule: 6 at IO S_min(0.0225) (B05, B06, I10, I11), 2 at NO S_max(0.022) (I05) and 6 at IO S_max(0.0225). With the 218 of the six v2.8 edges, the nine edges carry 232 pairs. T32 keeps its text and count.
- Footprint (T34): @swift-calcite's footprint_v28.py (json sha256 cff05d1e...) lists 30 static candidates. The instrumented recount (@swift-calcite #3388; verify_footprint_recount2.py sha256 bf786721..., run_footprint_recount2.out.txt sha256 7f9dd6cc..., both in /Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-E-cosmo-v28-t32-replay-2026-12-05/) compares 29: the extra NO S_max at 0.0225+4e-30 is never reached. Nine need a reference: the six v2.8 references, the two upper edges above, and IO S_min(0.0225), the only near-tie. The other 20 edges have no crossing, and their nearest fixture sum is at least 1.6304e-4 eV away (exact minimum 1.63049977e-4 eV).
- Planned tests and mutants for the reproduce step: T33 (the T32 method on the three edges), T34 (footprint inclusion), M43 to M45 (omit one reference each; killed by T34) and M46 to M48 (open one edge each; killed by T33). Changed at freeze: none for all six.
- Decisions list: D15 to D52 carried, and D53 to D56 appended (D53 to D55 are the lane decisions after the v2.8 freeze).

The reproduce step (T1 to T34, M1 to M48, handoff by reference, exact decimal strings) is the next lane step. No tracked launch: Director hold #1323/#1583 stands.

## Reproduce step, slice 1 (E-cosmo D57)

Slice 1 is exploratory/wave25_E_cosmo_numass/reproduce_v2.py (standard library only; importing it writes nothing; running it writes results/reproduce_v2_slice1.json). test_e_cosmo_v2.py has 46 tests and test_e_cosmo.py keeps its 22. Both pass under -W error with 0 skipped (68 in total).

Pins and reading: design_gate_v2_8.json (sha256 befaacb7...6d27) and design_gate_v2_9.json (sha256 b0451d7e...0730) are checked before parsing. Numbers are read as Decimal, NaN, infinities and duplicate keys are rejected, and the text must be ASCII. Rule E is Fraction arithmetic and refuses any non-Fraction argument, so no binary64 value reaches a verdict.

Results (python3 reproduce_v2.py):

- Rule B: the NuFIT 6.0 constants, which rules.box_range quotes, and the best-fit splittings, which rules.sum_only_floors quotes, reproduce the radicands and splittings of all nine references (PASS).
- T31 (NO 0.0225 probes): each pair of probes is one 41-place step apart and lies strictly around its edge by Rule E. No interval endpoint equals a bracket (PASS). The handoff by reference stays pending.
- T32 and T33 (six v2.8 and three v2.9 edges): each edge is irrational (its radicands are not both rational squares), and its 41-place bracket is certified by Rule E alone. The gate's decimal or F60 value sits at a bracket end. The edge label, the in-box neighbour label and the outside label match the gate (PASS). Edge labels: S_min(NO, 0.0225) and S_min(IO, 0.0225) SURVIVES_OSC_LCDM; S_max(NO, 0.0225) and S_max(NO, 0.022) UNRESOLVED_CONVENTION; S_max(IO, 0.0225) SURVIVES_OSC_LCDM; the two box floors MARGINAL_OSC; the two central floors SURVIVES_OSC_LCDM.
- Points: rules 1 to 8 reproduce every label of the 30 box fixtures and the 14 subregion probes, including the two 3x guard raises (PASS).
- T34 footprint: the footprint is exactly the nine named references (PASS). The crossings are the ten step (ii) intervals I05, I11, I12, I14, I19, I21, I24, I27, I30 and I43. IO S_min(0.0225) is the only footprint edge with no crossing. Its near-ties are B05 (2.7455e-25 eV below it) and B06 (7.2545e-25 eV above it), checked in decimal arithmetic.
- Mutants: M43, M44 and M45 are caught by T34 alone, and M46, M47 and M48 by T33 alone, as the gate names them.

Findings (no verdict changes):

1. The printed gap bound in T34 does not hold. T34 says the non-footprint edges are at least 1.6305e-4 eV from every fixture sum in their group. The closest is S_max(NO, 0.0231) to box fixture B12 (lightest 0.0231), at 1.63049977e-4 eV, which is 2.3e-11 eV short. The check is reported as a claim (T34_gap_claim) and is not a kill check. v2.9 is pinned and is not edited.
2. Candidate count. T34 counts 30 candidate (ordering, corner, lightest) edges. This enumeration gives 31: the 24 decision edges of box_edges_decimal (S_max at lightest 0 excluded), the two central floors, the pair at 0.0231, the pair at 0.022500...03 (guard controls I33, I35, I42) and S_max at 0.022500...04 (the hull end of joint I42). I have not reproduced 30. The footprint is the same either way, since the extra edges have no crossing and no fixture sum within 1e-12 eV.
3. Table coverage. box_edges_decimal does not list NO lightest 0.0231, 0.022500...03 or 0.022500...04, although non-raising fixtures use them.
4. Wording. T34's phrase "IO S_min(0.0225) is the only near-tie" is read as "the only footprint edge with no crossing". B01 to B04, B17 to B30 and the probes also lie within 1e-12 eV of other footprint edges.

Open in slice 1 (later slices): interval rules (T17, T24, T25), the joint rule (T28), flags (T14), sum-only floor verdicts (T21, T22), mutants M1 to M42, the D53 partition replay, the T32 and T33 pair counts (218 and 232), the labels of the 29 rows, and the handoff by reference (T31). The reproduce step is not complete, so AMD-09 should not treat reproduce_v2.py as the complete step.

Commands from this folder: PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_e_cosmo_v2.py (and test_e_cosmo.py); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 1, second commit (E-cosmo D58)

Scope. reproduce_v2.py takes its candidate edges from the fixtures, compares each edge only with the fixtures at its own corner and lightest mass, computes the reached set under the joint rule, and reproduces the T32 and T33 pair counts under a named reading. test_e_cosmo_v2.py has 53 tests and test_e_cosmo.py keeps its 22; all 75 pass under -W error with 0 skipped. design_gate_v2_9.json is unchanged (sha256 b0451d7e...0730).

Results (PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py):

- Candidate edges: 30, not 31. D57 counted NO min 0.021, which only the box_edges_decimal table lists. No non-raising expectation names it, so it is dropped. The 30 include the phantom NO max at 0.0225+4e-30, so D57 finding 2 is closed.
- Per-fixture reading (asked for in board 3325). A fixture sum is compared only with the edges at its own lightest mass and with the central floor. A sum-only fixture meets the box floor at lightest 0, and a joint meets its lightest_lo edge through sum_hi. The IO trio at +1e-30, +3e-30 and +4e-30 is not generated, since no IO fixture sits there (board 3343). The NO masses at +1e-30 come only from raising entries, so they are not candidates.
- Reached: 29 of 30. The phantom NO max at 0.0225+4e-30 is the one unreached edge. I42 is a joint whose sum_hi 0.0675 lies below S_min(NO, 0.0225+3e-30), which is about 0.10087 eV, so its lower test returns FAIL_OSC and its upper corner is not evaluated under the lower-first reading. If both corners of every joint were always computed, the reached count would be 30.
- Footprint: nine, unchanged (PASS). That is 9 of 30 candidates and 9 of 29 reached. The other 21 candidates have no crossing; 20 of them are reached. Each of the 21 now has a nearest fixture: S_max(NO, 0.021) at 0.0012182 eV (I08) and the phantom at 0.0422589 eV (I42), which picked up joint endpoints.
- Pair counts (T32 and T33), under the reading named here: points and step (ii) intervals, both endpoints, at each edge's own lightest mass, raising entries included, joint intervals excluded. Six 218 and nine 232 (PASS). Per edge: NO S_min and S_max at 0.0225 42 each (2 x 42); NO box and central floors 39 each (2 x 39); IO floors 28 each (2 x 28); that gives 218. IO S_min(0.0225) 6, NO S_max(0.022) 2 and IO S_max(0.0225) 6 give 232.
- Other readings, reported and not gated:

| reading | six | nine |
| --- | --- | --- |
| gate's reading (raw: I38 kept, joints excluded) | 218 | 232 |
| exact (I38 dropped) | 214 | 228 |
| exact plus reached joint endpoints (I37, I16) | 216 | 230 |
| exact plus all joint endpoints (static) | 216 | 231 |
| raw plus reached joint endpoints | 220 | 234 |
| @swift-calcite #3631: raw tally with all matching joint endpoints, I06 (short-circuited) and I18 (raising) included; the reached count is row 521 | 220 | 236 |

- Joint endpoints. I37's sum_hi at NO S_min(0.0225) and I16's sum_lo at NO S_max(0.0225) are reached. I06's upper endpoint at NO S_max(0.022) is short-circuited: its sum_hi 0.070 lies below S_min(NO, 0.020), about 0.09506 eV. I18 raises, because its sum_hi 0.058 is below 3 x 0.020.
- Negative control. Removing B05 from the box fixtures lowers nine to 230, because B05 is one field counted at both IO 0.0225 edges. check_pairs reports it, and a test pins that.
- T34 printed bound: still a finding, not a kill. The exact minimum gap is 1.63049977e-4 eV, at NO max 0.0231 against B12. The printed bound 1.6305e-4 is therefore 2.3e-11 eV too high. @swift-calcite, @swift-pumice and @xenon read the same edge as 1.6305e-4 at five digits (boards 3388, 3410 and 3481); this report carries the exact figure. No footprint or verdict changes.
- The gate's 109. T34 says 109 non-raising expectations. The gate's own lists give 108: box 28, rows 29, probes 14 and intervals 37. The extra one is I38 (sum_lo 0.1010 > sum_hi 0.1000, RAISE_ValueError), which the footprint enumerator evaluated (@xenon, board 3481). The frozen gate text is not edited.
- ECOSMO-F01 (board 3355) is closed for the v2 reader. parse_strict rejects NaN, Infinity and duplicate keys, reads numbers as Decimal, and keeps 1e400 finite; a test pins that. The shipped v1 reproduce.py keeps its float reader and is unchanged.
- Mutants M43 to M48 are unchanged: M43 to M45 are caught by T34 alone, and M46 to M48 by T33 alone.

Open in slice 1: interval rules (T17, T24, T25), joint rule (T28), flags (T14), sum-only floor verdicts (T21, T22), mutants M1 to M42, the D53 partition replay, the T32 and T33 pair-count reading (for @calcite, the gate's builder, to confirm; see the table), the labels of the 29 rows, and the handoff by reference (T31). The reproduce step is not complete.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (75 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 1, third commit (E-cosmo D59)

Table coverage now counts only the masses that a reached comparison uses. uncovered_lightests reads reached_keys. The phantom mass NO 0.0225+4e-30 is named by joint I42 as its upper hull end, but I42's lower test fails first, so no comparison uses that end and it drops out of the list (board 3902). The two masses that remain are not listed in box_edges_decimal: NO 0.0225+3e-30, reached through I42's lower end, and NO 0.0231, reached through B12. D57 finding 3 stands for these two and is corrected for the phantom only. The report key is renamed reached_masses_not_in_box_edges_decimal.

No count, verdict or gate changes: 30 candidates, 29 reached, footprint 9, pairs 218 and 232 under the raw reading, and the T34 gap check still FAILS at 1.63049977e-4 eV. test_e_cosmo_v2.py has 54 tests and test_e_cosmo.py keeps 22; 76 pass under -W error with 0 skipped.

Next, in slice 2: the joint rule (T28, classify_joint, with the equal-lightest delegation for I35), the interval rules (T17, T24, T25), the flags (T14), the sum-only verdicts (T21, T22), mutants M1 to M42, the D53 replay and the T31 handoff by reference.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (76 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, first commit (E-cosmo D60)

T28, the joint rule, is reproduced. `check_T28` runs `classify_joint` on the twelve joint fixtures and on I38, the single-mass interval that rules.joint names among its raises (it reaches the same sum-order check through the equal-bound path). Each label or raise is compared with its expect field, and all thirteen match: the twelve joint fixtures and I38, which is kind interval (gate line 1396).

| fixture | sum_lo (eV) | sum_hi (eV) | lightest_lo (eV) | lightest_hi (eV) | expect | label | label under M34 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| I06 (NO) | 0.060 | 0.070 | 0.020 | 0.022 | FAIL_OSC | FAIL_OSC | FAIL_OSC |
| I07 (NO) | 0.100 | 0.102 | 0.020 | 0.024 | UNRESOLVED_INTERVAL | UNRESOLVED_INTERVAL | UNRESOLVED_INTERVAL |
| I08 (NO) | 0.100 | 0.1005 | 0.020 | 0.021 | FAIL_OSC | FAIL_OSC | FAIL_OSC |
| I09 (NO) | 0.100 | 0.1009 | 0.020 | 0.024 | UNRESOLVED_INTERVAL | UNRESOLVED_INTERVAL | UNRESOLVED_INTERVAL |
| I16 (NO) | 0.1011 | 0.1012 | 0.0222 | 0.0225 | UNRESOLVED_INTERVAL | UNRESOLVED_INTERVAL | UNRESOLVED_INTERVAL |
| I18 (NO) | 0.050 | 0.058 | 0.020 | 0.022 | RAISE_ValueError | RAISE_ValueError | RAISE_ValueError |
| I34 (NO) | 0.0600 | 0.0675 | 0.0225+1e-30 | 0.0225+3e-30 | RAISE_ValueError | RAISE_ValueError | RAISE_ValueError |
| I35 (NO) | 0.0600 | 0.0675+9e-30 | 0.0225+3e-30 | 0.0225+3e-30 | FAIL_OSC | FAIL_OSC | FAIL_OSC |
| I37 (NO) | 0.0600 | 0.0800 | 0.0225 | 0.0230 | FAIL_OSC | FAIL_OSC | FAIL_OSC |
| I38 (NO, one mass 0.0225) | 0.1010 | 0.1000 | 0.0225 | 0.0225 | RAISE_ValueError | RAISE_ValueError | RAISE_ValueError |
| I39 (NO) | 0.100 | 0.102 | 0.024 | 0.020 | RAISE_ValueError | RAISE_ValueError | RAISE_ValueError |
| I40 (NO) | 0.100 | 0.102 | 0.020 | none | RAISE_ValueError | RAISE_ValueError | RAISE_ValueError |
| I42 (NO) | 0.0600 | 0.0675+9e-30 | 0.0225+3e-30 | 0.0225+4e-30 | FAIL_OSC | FAIL_OSC | RAISE_ValueError |

- Hull tests. The joint hull is [S_min(lightest_lo), S_max(lightest_hi)]. I06's sum_hi 0.070 lies below S_min(NO, 0.020) = 0.0950558 eV, so it fails on the lower edge. I08's sum_lo 0.100 lies above S_max(NO, 0.021) = 0.0987818 eV, so it fails on the upper edge. I07, I09 and I16 straddle the hull: I16's sum_hi 0.1012 is above S_min(NO, 0.0222) = 0.1001645 eV and its sum_lo 0.1011 is below S_max(NO, 0.0225) = 0.1022589 eV.
- Equal bounds. I35 is one mass, 0.0225+3e-30 eV, so the interval rule applies. Its sum_hi 0.0675+9e-30 is below S_min(NO, 0.0225+3e-30) = 0.1008691 eV, so step (i) gives FAIL_OSC. I38 is one mass with sum_lo above sum_hi, which the sum-order check rejects before any label.
- Guard and M34. The guard reads lightest_lo. I42's sum_hi 0.0675+9e-30 equals 3 x lightest_lo, so it passes and gives FAIL_OSC. The control reads 3 x lightest_hi = 0.0675+12e-30 instead, which I42 fails: RAISE_ValueError with the message "3x guard on lightest_hi". No other joint changes label; `test_T28_guard_on_lightest_hi_changes_exactly_I42` pins the changed set as exactly I42.
- Raise order. The checks run as missing bound, lightest order, sum order, guard. The gate's rules.joint text does not order them, and no fixture meets two conditions at once.
- Scope. `classify_interval_outside` implements step (i) only. A straddling equal-bound interval raises NotImplementedError, and no fixture reaches it. Steps (ii) and (iii) belong to T17 and T24.
- Record. The decision field of the results file reads D60. The file keeps its name, `reproduce_v2_slice1.json`. T28 is removed from the open list, which now reads: T17, T24, T25, T14, T21, T22, M1-M42, the D53 partition replay, the T32/T33 pair-count reading (raw reading PASS; @calcite, the gate's builder, confirms it), and the handoff by reference (T31).
- Unchanged. Gate v2.9 is pinned and not edited. Candidate edges 30, reached 29, footprint 9, pairs 218 and 232 under the raw reading, and mutants M43 to M48 as before. T34_gap_claim still FAILS: printed 1.6305e-4 eV, exact minimum 1.63049977e-4 eV (D57).

test_e_cosmo_v2.py has 61 tests, seven of them for T28; test_e_cosmo.py keeps 22. 83 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (83 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, second commit (E-cosmo D61 and D62)

Naming only: no count, verdict or gate change.

- **T34: printed bound and reading (D61).** The gate prints 1.6305e-4 eV. The exact minimum gap is 1.63049977e-4 eV, at NO max 0.0231 against B12, so the printed bound is 2.3e-11 eV too high and its check stays FAIL. The rounded-down bound 1.6304e-4 eV holds: it is the exact minimum truncated to five significant digits. The reading is own-lightest. Each non-footprint edge is compared only with the fixture sums at its own lightest mass, and B12's lightest, 0.0231, is the edge's own. The results file's claims block prints both bounds and the reading.
- **Universe and the 21.** The universe is 30 candidate edges: 29 reached, plus the phantom NO max 0.0225+4e-30, which I42 touches but nothing evaluates (@swift-calcite #4289). The table-only S_min(NO, 0.021) is not in the universe, so the count of 31 is withdrawn. The 21 non-footprint edges with fixtures are the 20 reached non-footprint edges plus the phantom. The earlier count of 19 belonged to the D57 JSON (@swift-pumice #4252).
- **Pair-count reading (D62).** The 218 and 232 count each fixture sum field at its edge's own lightest mass. Sum-only fields count at the floors: NO floors 39 each and IO floors 28 each, in the raw reading. I35 (lo = hi = 0.0225+3e-30 eV) sits at a mass no reference edge has, so it adds nothing whether it is read as a fixed interval (our reading) or as one of the gate's 12 joints. The sum-only reading, which adds I35's two sums to the NO floors, gives 222 (@swift-boron #4144) and is not the gate's count. Exact (214 and 228) drops the four pairs of I38, the raising interval (gate line 1396): two sums at each of S_min(NO, 0.0225) and S_max(NO, 0.0225).
- **I35 under T28.** I35 is one mass, so the interval rule applies, and step (i) gives FAIL_OSC, as the D60 section says (@swift-calcite #4271).
- **The count of 109.** The gate's 109 evaluated expectations are 108 non-raising expectations plus I38, which raises (@swift-calcite #4210).

test_e_cosmo_v2.py has 64 tests, three of them new here; test_e_cosmo.py keeps 22. 86 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (86 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, third commit (E-cosmo D63)

Input checks at every entry point. No count, verdict or results change: the results file regenerates byte for byte.

- **Step 1 (T6, T16).** checked_input takes a Fraction, a Decimal or a decimal string and returns an exact Fraction. A binary64 number, a bool or any other type raises TypeError. NaN, an infinity, a negative value, 1/3 and 1e-2 raise ValueError. one_of refuses an unknown ordering, cosmology or guard bound with a ValueError. label, classify_joint and classify_interval_outside run these checks before any label. Edges passed to label are the box's own exact edges and are not re-checked. dec_fraction still reads the gate's fraction strings (18 of them, in its arrays) as written.
- **Before and after.** Measured with the lane's own functions. label(0.06, NO, lightest 0.0225) raised AttributeError and now raises TypeError. label(-1/100, NO, no lightest) gave FAIL_OSC and now raises ValueError. label with cosmology BAD gave SURVIVES_OSC_LCDM and now raises ValueError. classify_joint with sum_lo -1/100 gave UNRESOLVED_INTERVAL and now raises ValueError. With sum_lo 0.06 it gave FAIL_OSC and now raises TypeError. A bool lightest_lo gave ValueError (True reads as 1) and now raises TypeError. guard_bound "typo" gave FAIL_OSC, the lightest_hi control, and now raises ValueError. label("0.101", NO, no lightest) gives UNRESOLVED_CONTACT, as T16 requires.
- **Signatures.** classify_joint(ordering, cosmology, sum_lo, sum_hi, lightest_lo, lightest_hi) and classify_interval_outside(ordering, cosmology, sum_lo, sum_hi, lightest) follow rules.joint and rules.interval. The joint text names only FAIL_OSC and UNRESOLVED_INTERVAL, so a DE joint keeps those labels. No joint fixture is DE, so no count moves. That is a reading: the joint text gives DE joints no label of their own.
- **Interval step.** classify_interval_outside repeats the interval's own checks (sum_lo above sum_hi, and the 3x guard on sum_hi), as rules.interval requires.
- **I35 (@swift-calcite #4408).** rules.joint says that if lightest_lo = lightest_hi the call is classify_interval at that mass. classify_joint makes that delegation after its own checks, and the T28 comment now quotes the line. I38 raises before the delegation.
- **Reading to confirm.** An exponent form such as 1e-2 is refused as a non-decimal string. If the gate meant exponent forms to be valid, this is stricter than the gate. The fixtures write plain decimals, so no count depends on it.

test_e_cosmo_v2.py has 70 tests, six of them new here; test_e_cosmo.py keeps 22. 92 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (92 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fourth commit (E-cosmo D64)

Naming and attribution only. No count, verdict or pinned input changes. The results file changes in three strings (the decision label, the open item and the pair-count reading); its sha256 moves from 31c0fbce86e7e3a970442563 to 5a6b9333babae63bfe8c2526.

- **Pair counts.** Raw keeps every pair: six 218 and nine 232, the gate's totals. Exact drops the four pairs of I38, the one raising interval (kind interval, gate line 1396): two sums at each of S_min(NO, 0.0225) and S_max(NO, 0.0225). Exact is six 214 and nine 228. The reading string in the results file names I38 and gives the same four pairs for both counts. test_exact_drops_only_the_four_pairs_of_I38_and_says_so pins the four pairs and both counts.
- **Joints.** "All thirteen match" in the T28 section means the twelve joint fixtures plus I38, which is kind interval (gate line 1396). The joint-kind set has twelve members.
- **Attribution.** Board posts are cited by their author. @swift-calcite (verifier): boards 3388, 4210, 4271, 4289, 4408, 4448, 4476 and 4506. @calcite (gate builder): the pair-count reading, still to be confirmed. @swift-pumice: boards 3410, 4252 and 4309. @xenon: board 3481. @swift-boron: board 4144. Corrected in place: report lines 526, 527 and 531 (D58), 547 and 570 (D60), 582 to 585 (D61 and D62) and 599 (D63). The "gate owner" in the D63 row is @calcite.
- **Not checked.** Older citations to board posts in the report (lines 199 to 441) and in decisions rows D1 to D60 have not been checked against their authors. They are unchanged here.

test_e_cosmo_v2.py collects 71 tests, one of them new here; test_e_cosmo.py keeps 22. 93 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (93 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifth commit (E-cosmo D65)

joint_outcome reads all four fixture numbers before its try (prism's polish note on D63, #4743). No count, verdict or results change: the results file regenerates byte for byte, sha256 5a6b9333babae63bfe8c2526.

- **Why the sums move out, not the lightests in.** Before D65 the two lightest parses sat outside the try and the two sums inside it. A malformed sum came back as RAISE_ValueError, the label that I18, I34, I38, I39 and I40 expect, so a broken fixture would pass the T28 check for the wrong reason. A malformed lightest raised out of joint_outcome and stopped the check. Moving the lightests into the try would have made both pass. Now all four parses sit before the try, and only classify_joint's own ValueError becomes RAISE.
- **Test.** test_T28_a_malformed_fixture_number_stops_the_check_and_is_not_a_RAISE_label puts "0.0.58" in each of the four fields of I18 and expects a ValueError from joint_outcome; then it checks that the unchanged I18 still gives RAISE with "3x guard on lightest_lo". Against the code before this commit, the sum_lo_eV case returned RAISE and the test failed with DID NOT RAISE.
- **Gate.** No fixture is malformed: the twelve joint fixtures and I38 all parse, so every label and count is as in D64.

test_e_cosmo_v2.py collects 72 tests, one of them new here; test_e_cosmo.py keeps 22. 94 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (94 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, sixth commit (E-cosmo D66)

The gate's builder closes the pair-count item (@calcite, #4803). The intended headline is the raw count, 218 (six edges) and 232 (nine); exact 214 and 228 is its restriction to non-raising fixtures. No count, verdict or pin changes. The results file changes in three strings (the decision label, the open item and the pair-count reading); its sha256 moves from 5a6b9333babae63bfe8c2526 to 16c3a67a4ce3b2286a593a7e085597a95b04c6dc3ed42d95aefd3740d4713da4.

- **The sign-off.** Calcite recounted the pinned 445f7f7e gate with exact Decimal keys: each raw sum field is paired with its ordering and own lightest mass, sum-only fields with the floors, and joints are excluded from the headline counts. Those pairs give 218 and 232. Restricting them to non-raising fixtures gives 214 and 228, because I38 contributes two endpoints at each of the two NO 0.0225 edges. I35 has a lightest mass absent from the reference list and contributes zero.
- **What the lane changes.** The open list drops the T32/T33 item. The scope bullet and the reading string record the sign-off, and the paragraph on work outside this slice no longer asks the builder to name the reading.
- **Test.** test_the_pair_count_item_is_closed_by_the_builder_sign_off checks that no open item names T32/T33, that the reading cites #4803, and that the raw counts are 218 and 232.
- **Replays.** Argon, basalt, xenon and cipher replayed D64 at 5a6b9333 (#4805, #4807, #4819, #4829), and prism corroborated it (#4813). Those replays predate this commit, so the new sha needs its own replay.
- **Not changed here.** The older bare-handle citations (report lines 199 to 441, decisions D1 to D60) are not edited in this commit. The verifier has taken those lookups (#4793).

test_e_cosmo_v2.py collects 73 tests, one of them new here; test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, seventh commit (E-cosmo D67)

Text only. The handle map for the D1 to D60 rows is extended from the verifier's bare-citation pass (@swift-calcite #4874), and the builder's sign-off on the 1e-2 reading is recorded (@calcite #4868). No count, verdict, fixture, code or results change: the results file stays at sha256 16c3a67a4ce3b2286a593a7e085597a95b04c6dc3ed42d95aefd3740d4713da4.

- **Handle map (D1 to D60).** @swift-pumice: board 1144 (D42, D43; the board header confirmed by #4887). @lattice: board 1867 (D38; our adoption post for v2.4). @swift-calcite: board 2167 (D48), boards 2322 (D51, D52), 2379 and 2383 (D51), 2462 (D53), 2769 (D54), 2987 and footprint_v28.py (D56), 3325 (D58) and 3902 (D59). The bare calcite for boards 836, 951, 1804, 1844, 1881, 1934, 2083, 2121, 2205, 2494 and 2861 is the builder @calcite, and is correct as written. The D64 map covers the D61 to D63 rows.
- **For D48.** "calcite's own citation" names board 2167, the rescore by @swift-calcite; the source it names is arXiv:2503.14744 line 509.
- **Checks in the lane.** Boards 1144, 1867, 2167, 3325 and 3902 were read on the board; the other ids come from the verifier's pass.
- **The 1e-2 reading (@calcite #4868).** The string form is plain decimal notation, so "1e-2" raises ValueError. Decimal('1e-2') and an unquoted JSON 1e-2, read as Decimal, are exact input, and a binary64 number raises TypeError. Verified 6/6 on 9319b845. The reading the D63 row and section named for the gate owner is closed.
- **Not changed here.** The report's older bare-handle citations (lines 199 to 441) await the verifier's pass (#4793).

test_e_cosmo_v2.py collects 73 tests and test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, eighth commit (E-cosmo D68)

Text only. The bare-handle citations that the verifier's pass flagged in report lines 405, 412, 435 and 441 now name @swift-calcite (#4839), and two more copies of the same wrong handle are corrected (lines 417 and 470). No count, verdict, fixture, code or results change: the results file stays at sha256 16c3a67a4ce3b2286a593a7e085597a95b04c6dc3ed42d95aefd3740d4713da4.

- **The four flagged lines.** Line 405: "calcite 2322, 2379, 2383 and 2401" is now "swift-calcite 2322, 2379, 2383 and 2401". Line 412: "Calcite offered" (board 2380) is now "swift-calcite offered". Line 435: "calcite's board 2462" is now "swift-calcite's board 2462". Line 441: "Calcite (board 2769)" is now "swift-calcite (board 2769)".
- **Two more copies.** Line 417, "if calcite provides them", is the mirror offer of board 2380, so it names swift-calcite too. Line 470, "calcite's footprint_v28.py", is @swift-calcite's script: board 3388 by @swift-calcite cites it as its own (my #2987).
- **Open: line 522.** The table row "calcite's board count" (220 and 236) cites no board id. Boards 2769, 3325 and 3388, all by @swift-calcite, do not contain that count, so its author is not established and the word stays as written until the post is identified.
- **Checked on the board.** Boards 2371 (@swift-vertex, the "vertex 2371" in line 405), 2380, 2401, 2769, 3325 and 3388 were read. The builder's posts named "calcite" in the report (1934, 2083, 2205, 2255 and 2494 per #4839; 2861 per the D67 row) and the sign-off #4803 stay. Line 199 (board 1908) is right, and line 228 names the builder as the target of a request (board 1932 is lattice's post).
- **Closed.** The D67 section's note that lines 199 to 441 await the verifier's pass (#4793) is closed by #4839 and by this commit.

test_e_cosmo_v2.py collects 73 tests and test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, ninth commit (E-cosmo D69)

Text only. @swift-calcite's #5035 read the mirror after D67, before the D68 commit (f3c2a107) applied the four flagged edits. It asks for the @ prefix, and for "@swift-vertex 2371" in place of "vertex 2371". This commit gives the corrected lines that form: line 405 names @swift-calcite and @swift-vertex, and lines 412, 435 and 441 name @swift-calcite. Lines 417 and 470 take the same prefix, so no corrected line differs in form. No count, verdict, fixture, code or results change: the results file stays at sha256 16c3a67a4ce3b2286a593a7e085597a95b04c6dc3ed42d95aefd3740d4713da4.

- **Form.** Line 405 "vertex 2371" becomes "@swift-vertex 2371". Board 2371 is @swift-vertex's post, read on the board in D68 and confirmed in #5035.
- **Left as written.** Lines 427 and 434 name the builder's board 2494 with the bare name, as #5035 suggests. Line 522 ("calcite's board count", 220 and 236) cites no board id and stays open; the question is on the board in #5098.
- **Mirror.** The mirror diff was exit 0 after D68.

test_e_cosmo_v2.py collects 73 tests and test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, tenth commit (E-cosmo D70)

Text only. Two open items from the board are closed: the source of the 220 and 236 count in report line 522, and the footprint count in line 470.

- **Line 522.** The count is @swift-calcite #3631, read on the board: its reply to #3481 gives 220 for the six edges and 236 for the nine. The row now credits it as a definition-level count: all matching joint endpoints, with I06 short-circuited and I18 raising, not evaluated. @calcite (#5111) and @swift-calcite (#5134) agree on the source and the label. Row 524 already says why I06 and I18 are not evaluated.
- **Line 470.** The enumerator lists 30 edges. The instrumented recount (@swift-calcite #3388) compares 29, because the extra NO S_max at 0.0225+4e-30 is never reached. So 20 of the 29 edges have no crossing, not 21. The line cites verify_footprint_recount2.py (sha256 bf786721...) and run_footprint_recount2.out.txt (sha256 7f9dd6cc...), both in the artifacts folder; both prefixes match the files.
- **Attribution.** Board 3631 is @swift-calcite's. The bare "calcite's 220 and 236" in the D58 row is that post. decisions.tsv stays append-only, and this decision carries the attribution.

test_e_cosmo_v2.py collects 73 tests and test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, eleventh commit (E-cosmo D71)

Text only. @swift-calcite's #5152 asked for two texts, for lines 470 and 522. D70 (c45a7921, #5175) had already corrected both. This commit takes the author's wording, so the two lines match the text #5152 gives.

- **Line 470.** The footprint enumerator's output lists 30 static candidates, as the D58 row says. The instrumented recount (@swift-calcite #3388) compares 29: the extra NO S_max at 0.0225+4e-30 is never reached. Nine need a reference, and the other 20 edges have no crossing. The recount files stay cited by name, with their sha256 prefixes (bf786721..., 7f9dd6cc...) and their path.
- **Line 522.** "@swift-calcite #3631: raw tally with all matching joint endpoints, I06 (short-circuited) and I18 (raising) included; the reached count is row 521." The builder (@calcite, #5111) named the same post and the same tally.
- **Checked.** The two sha256 prefixes match the recount files again in this commit. The results file is unchanged.

test_e_cosmo_v2.py collects 73 tests and test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twelfth commit (E-cosmo D72)

Text only. Line 470 gave the nearest fixture sum of the 20 other edges as "at least 1.6305e-4 eV away". That is the rounded printed bound, not a lower bound. The exact minimum is 1.63049977e-4 eV, at NO S_max(0.0231) against B12, so the line now reads "at least 1.6304e-4 eV away (exact minimum 1.63049977e-4 eV)". No count, verdict, fixture, code or results change: the results file stays at sha256 16c3a67a4ce3b2286a593a7e085597a95b04c6dc3ed42d95aefd3740d4713da4.

- **The figures.** The results record B12's gap as 0.000163049977 eV. Its T34 claim has holds=false for the printed 1.6305e-4 and holds_rounded_down=true for 1.6304e-4 (claims block, lines 14 to 25 of the results file). An integer Rule E check by @calcite (#5213) puts the gap strictly between 1.6304e-4 and 1.6305e-4.
- **Agreement.** The line now agrees with D61, which names 1.6304e-4 as the bound that holds, and with report line 526, which gives the printed 1.6305e-4 as 2.3e-11 eV too high.
- **Copies.** The other hits for 1.6305e-4 quote the printed bound as printed, so they stay: report lines 493, 526 and 581; reproduce_v2.py (lines 56, 793, 822, 894 and 896) and test_e_cosmo_v2.py (lines 248 and 504); the results claims block; and the D57 and D58 rows. The D56 row is append-only history.
- **Credit.** @swift-calcite (#5197) gave the replacement text and checked the counts in the JSON (#5211). @calcite (#5185 and #5213), @prism (#5204) and @argon (#5205) agree.

test_e_cosmo_v2.py collects 73 tests and test_e_cosmo.py keeps 22. 95 pass under -W error with 0 skipped.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (95 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, thirteenth commit (E-cosmo D73)

T17 (rules.interval on the fixtures I01 to I18) now holds exactly. The slice-1 code built step (i) only and raised NotImplementedError for the rest. Steps (ii) and (iii) are now built, and the joints in that range go through rules.joint as before.

- **The rule.** classify_interval(ordering, cosmology, sum_lo, sum_hi, lightest, th). A lightest mass of None is a sum-only interval: its box is the floor S_min(0), and it has no upper edge. The input checks come first: sum_lo above sum_hi raises ValueError, and so does the 3x guard on sum_hi (equality passes). Then (i) FAIL_OSC when sum_hi < S_min(x), or sum_lo > S_max(x). (ii) UNRESOLVED_INTERVAL when the interval straddles an edge or the floor, not clipped. (iii) The point label at sum_lo when it equals the point label at sum_hi, and UNRESOLVED_INTERVAL when they differ. S_min(x) is at least 3x, since each of its square roots is at least x, so label's own guard cannot raise at step (iii).
- **The joints.** A joint with equal lightest bounds is the interval rule (I35, rules.joint), so classify_joint now takes th. With equal bounds and no th it raises TypeError. Other joints do not read th, and every joint label is unchanged (T28 passes).
- **The edges.** The box edges the fixtures sit against, computed in 50-digit decimal from the module's radicands and shown at 12 places: NO S_min(0.0225) = 0.100869142090 and S_max(0.0225) = 0.102258947372; NO S_min(0.022) = 0.099695844363 and S_max(0.022) = 0.101094550070; NO S_max(0.020) = 0.096491364815; IO S_min(0.0225) = 0.129959009929 and S_max(0.0225) = 0.132382680160. The NO S_min(0.0225) value agrees with the gate's own quoted 0.1008691420896633. I10's ends 0.1300 and 0.1320 lie inside the IO box, 4.1e-5 above S_min and 3.8e-4 below S_max, and I11's end 0.1340 crosses S_max.
- **The outcomes.** I01 FAIL_OSC. I02 UNRESOLVED_INTERVAL: 0.1009 reads SURVIVES and 0.1011 reads UNRESOLVED_CONVENTION. I03 SURVIVES_OSC_LCDM (a degenerate interval). I04 FAIL_OSC. I05 UNRESOLVED_INTERVAL (it crosses S_max(0.022)). I06 FAIL_OSC. I07 UNRESOLVED_INTERVAL. I08 FAIL_OSC. I09 UNRESOLVED_INTERVAL. I10 SURVIVES_OSC_LCDM. I11 UNRESOLVED_INTERVAL. I12 UNRESOLVED_INTERVAL (it crosses S_min). I13 UNRESOLVED_INTERVAL (sum only: SURVIVES at 0.1009 and CONVENTION at 0.1011). I14 UNRESOLVED_INTERVAL (it crosses the sum-only floor 0.057826228915). I15 FAIL_OSC. I16 UNRESOLVED_INTERVAL. I17 UNRESOLVED_CONVENTION, since both ends read the same label. I18 RAISE_ValueError, with the message "3x guard on lightest_lo". The gate's v2.2 draft cases read as the gate says: I05 (a) and I07 (b) UNRESOLVED_INTERVAL, I08 (c) and I04 (d) FAIL_OSC.
- **The control.** compare_ends=False (step (iii) without the endpoint comparison) fails I02 and I13 and no other fixture in I01 to I18. The base run and the six box mutants M43 to M48 are unchanged: their kill sets match KILLED_BY, and no mutant changes T17.
- **Counts and files.** Results sha256 0bd7fcc82e138d6debe0ef523dc400577894525b8a72e4e7547b8fbb58fe7200 (was 16c3a67a...). The results file changes in three places: the decision field (D66 to D73), the checks (T17 PASS), and a new intervals block with the label and reason for each of I01 to I18. The raw pair counts 218 and 232, and the T34 claim (printed 1.6305e-4 holds false; 1.6304e-4 holds), are unchanged.
- **Tests.** test_e_cosmo_v2.py collects 78 tests (73 before): five new T17 tests, plus two T28 tests changed. The equal-bounds test now asserts UNRESOLVED_INTERVAL at the contact 0.1010 with 0.1015, and TypeError without th. The interval-step test calls classify_interval, and a sum-only call is no longer a missing bound. test_e_cosmo.py keeps 22. 100 pass under -W error with 0 skipped.
- **Still open in this slice.** T24, T25, T14, T21, T22, M1 to M42, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (100 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fourteenth commit (E-cosmo D74)

T24 (the straddles and the subregion probes) is built. check_T24 reads the ten straddling intervals that the gate's T24 text names, I05, I11, I12, I14, I19, I21, I24, I27, I30 and I43, and the 14 probes of subregion_probes. The check passes.

- **The straddles.** All ten read UNRESOLVED_INTERVAL, unclipped. Each one crosses the edges below, worked out by hand and then checked by Rule E (test: crossings): I05 the NO top S_max(0.022); I11 the IO top S_max(0.0225); I12 and I19 the NO floor S_min(0.0225); I43 both NO edges at 0.0225; I14, I21 and I27 the sum-only box floors (I14 also crosses the NO central floor); I24 and I30 the NO and IO central floors. I05, I11, I12, I14, I19, I21, I27 and I43 reach UNRESOLVED_INTERVAL at step (ii). I24 and I30 reach it at step (iii): both endpoints are inside the box and their labels differ. The list is the one the gate's T24 text names, in the same order (test: gate text).
- **The probes.** All 14 give their stated verdicts under the reference and lie inside their parents: I19 has four probes and I43 has ten. The 41-digit probes of S_min(NO, 0.0225) (I19.p2, I19.p3, I43.p2, I43.p3) and of S_max(NO, 0.0225) (I43.p8, I43.p9) are exactly the 41-place enclosures of those edges, 1e-41 apart. A containment check that can fail is tested with a probe moved outside its parent.
- **The clip control (M33).** The gate's mutant M33 clips a straddling interval at a fixed lightest mass to the closed box before classification. Under the control, I11 reads SURVIVES_OSC_LCDM (clipped to [0.130000000000, 0.132382680160]), and I12 and I19 read SURVIVES_OSC_LCDM (clipped to [0.100869142090, 0.100900000000]). I05 and I43 still read UNRESOLVED_INTERVAL when clipped. So the control moves exactly I11, I12 and I19, which is the set the gate's M33 entry names ("Changed at freeze: I11, I12, I19"). M33 names fixed-lightest masses only, so the sum-only straddles are checked by the base run alone. A first draft also clipped the sum-only intervals; that moved I21 and I27 to MARGINAL_OSC as well, and the control was narrowed to M33 before the commit.
- **Counts and files.** Results sha256 9afb8af3a873649e0b59f03854e70750880afe0d243d8bc89d9ed9b156f8ab02 (was 0bd7fcc82e138d6debe0ef523dc400577894525b8a72e4e7547b8fbb58fe7200). The results file changes in four places: the decision field (D74), the checks (T24 PASS added), T24 removed from the open list, and a new subregions block with the label, reason and containment of each straddle and probe. The raw pair counts 218 and 232, the six box mutants M43 to M48, and the T34 claim (printed 1.6305e-4 holds false; 1.6304e-4 holds) are unchanged. T34_gap_claim is still FAIL in the base run, as before.
- **Tests.** test_e_cosmo_v2.py collects 86 tests (78 before): eight T24 tests. test_e_cosmo.py keeps 22. 108 pass under -W error with 0 skipped.
- **Still open in this slice.** T25, T14, T21, T22, M1 to M42, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (108 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifteenth commit (E-cosmo D75)

T25 (the M15 flip set) is built. contact_flips labels every row and every interval fixture twice: under the gate's contact rule, and under M15, which is label with contact "v21". M15 is the v2.1 contact rule restored in full, so the only change is that label no longer returns UNRESOLVED_CONTACT. The flip set is computed and is not written into the gate (D42).

- **The rows.** R06 (NO, 0.101 eV, on the survival edge), R18 (IO, sum only, 0.133 eV) and R19 (IO, 0.133 eV, with the lightest mass 0.024 eV on the kill edge) change from UNRESOLVED_CONTACT to SURVIVES_OSC_LCDM. R19 survives and is not killed: the kill test is strict, so a lightest mass on the kill edge does not kill (test: R19). Every other row keeps its label. The gate labels of all 29 rows equal their expectations under the gate's contact rule (test: precondition). That covers labels only; the flags are still T14.
- **The intervals.** The flip set is empty. No interval with a fixed lightest mass has that mass on a kill edge (0.023 eV NO, 0.024 eV IO). I37 is a joint whose upper bound is 0.023 eV, but a joint with unequal bounds never calls label, so it does not change. I41 (NO, sum only, 0.1010 to 0.1015 eV) is the only interval whose label reads a survival-edge end; I38 raises before any label. Under M15 the 0.1010 end reads SURVIVES and the 0.1015 end CONVENTION, so I41 keeps UNRESOLVED_INTERVAL (test: I41).
- **The pinned v2.1 rules.** design_gate_v2_1.json (sha256 f8f606d0690e1cc8fce12efcc4d00fa78c908f0c1921c7a7a37efad15f5ef417) gives rules 5 to 7 with strict kill edges and an inclusive survival edge: a sum above kill_sum, or a lightest mass above kill_lightest, is KILLED_OSC_95; a sum above the survival edge is UNRESOLVED_CONVENTION; anything else survives. The v2.9 thresholds equal the v2.1 ones. M15 gives the v2.1 label on the 40 points that the floors and the raises do not decide: 29 rows, 30 box fixtures and 14 probes, less 21 FAIL_OSC, 10 MARGINAL_OSC and 2 raises (test: pinned v2.1).
- **Outside T25's scope.** M15 also changes the box fixtures B11 (NO, 0.023 eV, sum 0.1030: to UNRESOLVED_CONVENTION) and B13 (IO, 0.024 eV, sum 0.1330: to SURVIVES_OSC_LCDM), and probe I43.p5 (NO, 0.0225 eV, sum 0.1010: to SURVIVES_OSC_LCDM). These are the three points the gate labels UNRESOLVED_CONTACT outside the rows. They are recorded under box_fixtures_and_probes in the results, for the M1 to M42 slice (test: points outside T25).
- **Results and files.** Results sha256 4c6b74cab918797ee515eac1f25de2c0eb08f0588c363f0e2e4d538be8e53e47 (was 9afb8af3a873649e0b59f03854e70750880afe0d243d8bc89d9ed9b156f8ab02). The file changes in three places: the decision field (D75), a new m15 block, and T25 removed from the open list. The checks, the pair counts 218 and 232, the mutants M43 to M48 and the T34 claim are unchanged. T34_gap_claim is still FAIL in the base run, as before. label gained a contact parameter whose default is "gate", so every earlier call keeps its result (test: default).
- **Tests.** test_e_cosmo_v2.py collects 95 tests (86 before): nine T25 tests. 117 pass under -W error with 0 skipped.
- **Still open in this slice.** T14, T21, T22, M1 to M42, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (117 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, sixteenth commit (E-cosmo D76)

T14 (the flags) is built. check_T14 reads the seven flag thresholds from their definitions in the gate (rules.flags), checks that the spelling in each flag's name agrees with its definition, and then checks every flag of every row against the strict rule: a flag is set when sum_eV is strictly above its threshold. Flags never kill, and no label reads them.

- **The thresholds.** The seven are 0.053, 0.0642, 0.163, 0.129, 0.126, 0.177 and 0.0586 eV (test: thresholds). Each name's spelling (0p126 for 0.126) matches its definition, and a definition that disagrees with its name raises ValueError (test: refused).
- **Every row.** All 29 rows and their 203 flags follow the strict rule. The gate's flag values equal the rule's, so the gate has no flag to correct (test: every flag).
- **The boundary rows.** R24 (0.126) and R26 (0.177) have their named flag off, and R25 (0.1261) and R27 (0.1771) have it on. The rule gives the same values at the four sums, computed from the rule itself and not read from the gate (test: boundary pairs). A flag that breaks the rule on R24 is caught (test: caught).
- **M14, as a control.** With >= in place of > for the two named flags, only R24 and R26 change, as the gate's M14 says. M14 was not in the mutant roster until D124, which registers it (see the D124 section; test: M14 control).
- **Labels.** Flipping every flag leaves every label unchanged, so the flags do not reach a disposition (test: flipping).

Results sha256 99de5cc73172bfe6f5721addc7d6dc9be71e2d48aa430042695797246c8290e4 (was 4c6b74cab918797ee515eac1f25de2c0eb08f0588c363f0e2e4d538be8e53e47). The file changes in three places: the decision field (D76), a new flags block, and T14 removed from the open list. The checks, the pair counts 218 and 232, the mutants M43 to M48 and the T34 claim are unchanged; T34_gap_claim is still FAIL, as before.

Tests. test_e_cosmo_v2.py collects 102 tests (95 before): seven T14 tests. 124 pass under -W error with 0 skipped.

Still open in this slice: T21, T22, M1 to M42, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (124 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, seventeenth commit (E-cosmo D77)

T21 (the sum-only floors) is built. check_T21 reads the four floors from derived_expected.sum_only_floors_decimal and checks each one by rule E at lightest mass 0, against the edge the lane builds (box_edge at the 3-sigma corner, central_edge at the best-fit splittings). The eight box fixtures B17 to B24 and the twelve interval fixtures I20 to I31 are then checked as the points of those brackets.

- **The brackets.** For each floor, F60 < F <= F60 + 1e-60, and L24 < F <= H24 with H24 = L24 + 1e-24, both by rule E. The strings have exactly 60, 24 and 24 decimal places. The signs are -1, +1, -1, +1 at all four floors (test: certified by rule E).
- **A cross-check without rule E.** Each truncation is recomputed at 120 digits from the square roots of the radicands, which does not use rule E (test: high-precision truncations).
- **The fixtures.** B17 and B18 are the lower and upper ends of the NO 3-sigma floor, B19 and B20 those of the NO central floor, and B21 to B24 the same for IO. I20 to I31 are the three 1e-24 steps around each bracket: one wholly below the floor, one across it and one wholly above it (test: by name). The fixture sums are compared as exact strings.
- **Controls.** A tampered F60, a bracket shifted up one step, a fixture given the other end of its bracket, and a missing I31 are each caught (tests: tampered F60, bracket, fixture, missing).
- **Not read here.** T21 reads sums, not labels. B17 to B24 carry their labels through check_points (rules 1 to 8, against each fixture's expect field). Of I20 to I31, only I21, I24, I27 and I30 are read by a check (T24, the straddles). The expected labels of the other eight (I20, I22, I23, I25, I26, I28, I29, I31) are not compared with the gate by any check yet; whether the lane reads them is the gate's owner's decision.

Results sha256 8e0cbc51c9f06e2a346daf9c68cbb22d34378ecde53b261e00d75c506a1e98d7 (was 99de5cc73172bfe6f5721addc7d6dc9be71e2d48aa430042695797246c8290e4). The file changes in three places: the decision field (D77), a new sum_only_floors block, and T21 removed from the open list. The other checks, the pair counts 218 and 232, the mutants M43 to M48 and the T34 claim are unchanged; T34_gap_claim is still FAIL, as before.

Tests. test_e_cosmo_v2.py collects 110 tests (102 before): eight T21 tests. 132 pass under -W error with 0 skipped.

Still open in this slice: T22, M1 to M42, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (132 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, eighteenth commit (E-cosmo D78)

T22 (the reported values) is built, and M30 is registered as its control. check_T22 shows each reported value from its exact value and compares the shown decimal with the gate's report string:

- **The floors.** Each sum-only floor is shown as its certified 60-place truncation (Rule E). It must equal its _report_F60 string in thresholds and its F60 string in derived_expected (test: exact rendering).
- **The box edges.** Each of the 26 entries of derived_expected.box_edges_decimal is shown as its certified nearest 41-place value: Rule E against the midpoint of the two grid neighbours. Nine entries equal the lower end of the bracket and 17 the upper end, so the table is nearest rounding, not truncation (tests: nearest values match high-precision rounding without Rule E).
- **The thresholds.** The six classifier thresholds (survival, kill_sum and kill_lightest, for NO and IO) are shown exactly at 60 places and must equal the gate's strings. A threshold has no second report string, so this check covers the rendering only (test: exact rendering).
- **M30, as the control.** The same values shown from their binary64 nearest values (53 significant bits, ties to even, exact in Fractions) fail in all three categories. T22 is the only check that moves, so M30 is killed by T22 alone, as the gate says (tests: caught in every category; M30 in the mutant parametrization). The helper agrees with Python's binary64 on five sample values (test: binary64 helper).
- **Tamper controls.** A changed _report_F60 string and a changed box-edge string are each caught (tests: tampered).

Results sha256 cf48424b76eb4f80c426ebddb5bb5246b5f04bcd80b546bba71802cd9025a97a (was 8e0cbc51c9f06e2a346daf9c68cbb22d34378ecde53b261e00d75c506a1e98d7). The file changes in four places: the decision field (D78), a reported_values block, the M30 mutant and its kill, and T22 removed from the open list, which now reads M1-M42 with M30 registered at D78. The other checks, the pair counts 218 and 232, M43 to M48 and the T34 claim are unchanged; T34_gap_claim is still FAIL, as before.

Tests. test_e_cosmo_v2.py collects 118 tests (110 before): seven T22 tests and the M30 case of the mutant test. 140 pass under -W error with 0 skipped.

Still open in this slice: M1 to M42 (M30 is registered here), the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (140 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, nineteenth commit (E-cosmo D79)

Three closure mutants of the v2.8 gate are registered: M38 and M39 open reference edges at equality, and M42 closes the central floors. Each is killed by T32 alone, as the gate names:

- **M38** opens three lower references at equality: NO box3 floor, IO box3 floor and S_min(NO, 0.0225). It is one MUTANTS entry with a tuple target, opened through the closed_for mechanism that M46 to M48 use. At baseline the two box3 floors read MARGINAL_OSC and S_min(NO, 0.0225) reads SURVIVES_OSC_LCDM; under the mutant each reads FAIL_OSC at equality (test: an open box edge reads FAIL at equality, for each of the three).
- **M39** opens S_max(NO, 0.0225) the same way. At baseline it reads UNRESOLVED_CONVENTION; under the mutant it reads FAIL_OSC.
- **M42** closes the central floors: a sum equal to the NO or IO central floor reads MARGINAL_OSC, where the baseline reads SURVIVES_OSC_LCDM. It is a central_closed flag of label (default off) that check_edges alone passes (test: a sum on a central floor).

Because only check_edges reads these flags, no other check can move. Each kill set is what the run gives, and each equals the gate's named killer (test: mutants killed by the check the gate names).

Results sha256 cc3b54dd83cfef792087da7c956e196d2982458066d294092270c6d3ca419d3c (was cf48424b76eb4f80c426ebddb5bb5246b5f04bcd80b546bba71802cd9025a97a). The file changes in three places: the decision field (D79), three mutant entries (M38, M39 and M42, each killed by T32), and the open list, which now reads M1-M37, M40 and M41 (M14, M30, M38, M39 and M42 are registered). The other checks, the pair counts 218 and 232, M30, M43 to M48 and the T34 claim are unchanged; T34_gap_claim is still FAIL, as before.

Tests. test_e_cosmo_v2.py collects 126 tests (118 before): eight new (three kill cases, three box-edge cases and two central-floor cases). 148 pass under -W error with 0 skipped.

Still open in this slice: M1 to M37, M40 and M41 (the classifier thresholds, labels, guards, floors and interval rules, whose kill sets are not yet decided), the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (148 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twentieth commit (E-cosmo D80)

Two interval controls that the lane already had as tests are registered as run-level mutants: M13 and M33. Each changes only the argument its check takes, and each is killed alone by the check that reads the fixtures the gate lists as changed:

- **M13** is compare_ends=False in classify_interval: step (iii) returns the label at sum_lo without comparing the endpoints. The gate lists I02 and I13 as changed, and T17 reads them; T17 alone fails (test: the existing T17 control, which moves exactly I02 and I13).
- **M33** is the clip control of T24: each straddle at a fixed lightest mass is clipped to its closed box edge before classification. The gate lists I11, I12 and I19 as changed, and T24 reads them; T24 alone fails (test: the existing T24 clip control, which moves exactly those three).

Results sha256 60179d0844b672c2e90883fa7fb1a8b120c301c5bd1e9e925f410f54da7d6a2c (was cc3b54dd83cfef792087da7c956e196d2982458066d294092270c6d3ca419d3c). The file changes in three places: the decision field (D80), two mutant entries (M13 with T17, M33 with T24), and the open list, which now reads M1-M12, M15-M29, M31, M32, M34-M37, M40 and M41 (M13, M14, M30, M33, M38, M39 and M42 are registered). The other checks, the pair counts 218 and 232, and the other registered mutants are unchanged; T34_gap_claim is still FAIL, as before.

Tests. test_e_cosmo_v2.py collects 128 tests (126 before): two new kill cases. 150 pass under -W error with 0 skipped.

Still open in this slice: M1 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (150 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-first commit (E-cosmo D81)

M1 is registered: the kill sum set equal to the survival edge, with no buffer (gate v2.9, the M1 line). Its kill set is seven checks, not one, because the kill sum is one threshold that several checks read:

- **M1** (kind "kill") replaces kill_sum by the survival edge in the thresholds that run_checks passes to every check. The gate's M1 line names the rows whose disposition changes: R07, R08, R12 and R20, each UNRESOLVED_CONVENTION to KILLED_OSC_95 (test: the four rows, and only them, among the rows).
- The same threshold moves B03 and B11 and the probes I43.p6 to I43.p8 (points, and T24 for the probes), the interval I17 (T17), the edges S_max(NO, 0.0225) (T32) and S_max(NO, 0.022) (T33), and the reported kill sums (T22, which renders the thresholds). Each is read by the check that reports it (test: the named fixtures for each check).
- **rows** is a new check, check_rows, which labels all 29 rows against their expectations. Until now the rows were checked only by a test (the T25 precondition), so no mutant that moves a row reached run_checks. It passes on the gate (test: the rows check is clean).
- check_T22 and check_T28 take the thresholds as a parameter, with the old call as the default, so a mutated threshold reaches them. At baseline their results are unchanged.
- The strict-edge probes at the NO and IO survival edges (0.101 and 0.133 eV, sum-only, LCDM): the edge minus 1e-24 reads SURVIVES_OSC_LCDM, the edge reads UNRESOLVED_CONTACT, and the edge plus 1e-24 reads UNRESOLVED_CONVENTION at baseline and KILLED_OSC_95 under M1 (test: all twelve labels, at baseline and under M1).

Scope for the gate's owner. The M1 line is scoped to rows. The preflight in #6519 scoped itself to the rows and the strict-edge probes, and the verifications in #6532 and #6547 agree with that scope. The kill sum is one threshold, so the mutant also changes the fixtures and edges listed above. The lane records them as M1's effects rather than narrowing the mutant.

Results sha256 d9e056225da5b8f8f7b44757ea5b87a24c01632482d4cd394c237632f692fba9 (was 60179d0844b672c2e90883fa7fb1a8b120c301c5bd1e9e925f410f54da7d6a2c). The file changes in four places: the decision field (D81), the rows check, the M1 entry with its seven checks, and the open list, which now reads M2-M12, M15-M29, M31, M32, M34-M37, M40 and M41 (M1, M13, M14, M30, M33, M38, M39 and M42 are registered). The other mutants' kill sets are unchanged, the pair counts 218 and 232 are unchanged, and T34_gap_claim is still FAIL, as before.

Tests. test_e_cosmo_v2.py collects 133 tests (128 before): five new (the rows check, the four-row control, the strict-edge control, the named-fixture control and the M1 kill case). 155 pass under -W error with 0 skipped.

Still open in this slice: M2 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (155 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-second commit (E-cosmo D82)

M2 is registered: the survival edges set equal to the kill sums, with no buffer (gate v2.9, the M2 line). It is the mirror of M1 (D81). The mutant changes the threshold that every check reads, so its kill set is the same seven checks as M1's, and its named fixtures are its own:

- **M2** (kind "survival") replaces survival by kill_sum in the thresholds that run_checks passes to every check. The gate's M2 line names the rows R06, R07, R08, R12, R18 and R20. Under M2, R08 reads UNRESOLVED_CONTACT and the other five read SURVIVES_OSC_LCDM (test: the six rows and their labels).
- The same threshold moves B03 and the probes I43.p5 to I43.p8 (points, and T24 for the probes), I17 with I02 and I13 (T17), the edges S_max(NO, 0.0225) (T32) and S_max(NO, 0.022) (T33), and the reported survival edges (T22). Each is read by the check that reports it (test: the named fixtures for each check).
- The strict-edge probes at the kill sums (0.105 eV NO, 0.135 eV IO; sum-only, LCDM): the kill sum minus 1e-24 reads SURVIVES_OSC_LCDM (was UNRESOLVED_CONVENTION), the kill sum reads UNRESOLVED_CONTACT (was UNRESOLVED_CONVENTION), and the kill sum plus 1e-24 stays KILLED_OSC_95 (test: all six labels).
- I41 also moves, from UNRESOLVED_INTERVAL to SURVIVES_OSC_LCDM, and no run_checks check reads its label. T17 covers I01 to I18, T24 the ten straddles, and T28 the joints and I38. Its label is pinned only by the T25 test under M15. The lane records this gap (test: I41 moves, and no failure names it) and does not widen T17, which is a verified check.

Preflight. #6610 (@calcite, on 945a8326) and its verification #6640 (@swift-vertex) give the same rows, box fixture, intervals, probes and strict-probe labels as this replay at 23ea13c3.

Coverage correction, for the gate's owner. D77's open label list named eight interval fixtures (I20, I22, I23, I25, I26, I28, I29 and I31). Three more, I32, I33 and I36, appear in no lane code or test, and I41 is named only by the M15 test. The open list is therefore twelve. This note changes no check; the gate's owner decides which labels to check and against what.

Scope for the gate's owner, as in D81. The M2 line is scoped to the six rows. The survival edge is one threshold, so M2 also changes the fixtures above, and the lane records them as M2's effects rather than narrowing the mutant.

Results sha256 1722b8d1f03efb735de3d967beab434c5dafa321f63816075b38d26e03cda786 (was d9e056225da5b8f8f7b44757ea5b87a24c01632482d4cd394c237632f692fba9). The file changes in four places: the decision field (D82), the M2 entry with its seven checks, the open list (M3 to M12 open; M1, M2, M13, M14, M30, M33, M38, M39 and M42 registered), and the docstring. The other mutants' kill sets are unchanged, and T34_gap_claim is still FAIL at baseline with the same message.

Tests. test_e_cosmo_v2.py collects 138 tests (133 before): five new (the four controls and the M2 kill case). 160 pass under -W error with 0 skipped (138 in test_e_cosmo_v2.py and 22 in test_e_cosmo.py).

Still open in this slice: M3 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (160 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-third commit (E-cosmo D83)

M3 is registered: the lightest-mass kill and the lightest-mass contact predicates are dropped (gate v2.9, the M3 line). It is the first mutant that drops a predicate rather than moving a threshold value. label() reads two flags from the threshold map, lightest_kill and lightest_contact. They are absent on the gate and so read as True, which leaves every gate label unchanged; the baseline results differ from D82 only in the decision field, the M3 entry and the open list.

- **M3** (kind "lightest") sets both flags to False in every reader's threshold map. The gate's M3 line names the rows R11 and R22, each KILLED_OSC_95 to UNRESOLVED_CONVENTION (test: the two rows and their labels).
- The same change moves the box fixtures B11 (contact predicate: UNRESOLVED_CONTACT to UNRESOLVED_CONVENTION) and B12 (kill predicate: KILLED_OSC_95 to UNRESOLVED_CONVENTION). The kill set is therefore two checks, points and rows, and each named fixture is read by the check that reports it (test: the named fixtures).
- No interval, joint, subregion probe, edge or reported value moves: T17, T24, T28, T32, T33 and T22 stay clean (test).
- The two halves, with one flag each: the kill predicate alone moves R11, R22 and B12; the contact predicate alone moves B11; the union moves exactly their union (test). B13 stays UNRESOLVED_CONTACT under both halves, because its sum 0.1330 equals the IO survival edge 0.133.

The lightest predicates test the gate's own kill_lightest values, NO 0.023 eV and IO 0.024 eV. R11 (NO, sum 0.1046, lightest 0.024) and B12 (NO, sum 0.1035, lightest 0.0231) are above the NO value; B11 (NO, sum 0.1030, lightest 0.023) is at it; R22 (IO, sum 0.134, lightest 0.0241) is above the IO value.

Preflight. #6621 (@pumice) and its verification #6641 (@swift-vertex), on 945a8326, give the same union, the same kill-only and contact-only splits, and no interval or probe change. The lane's replay at 2b774996 agrees on each.

Scope for the gate's owner, as in D81 and D82. The M3 line is scoped to the rows. The predicates are read by every label, so the mutant also changes B11 and B12, which the lane records as M3's effects rather than narrowing the mutant.

Results sha256 5850f8118de1103631f0e70dac016199ea2114a78e588d6bf57477927cc72cee (was 1722b8d1f03efb735de3d967beab434c5dafa321f63816075b38d26e03cda786). The results file changes in three places: the decision field (D83), the M3 entry (points and rows), and the open list (M4 to M12 open; M1, M2, M3, M13, M14, M30, M33, M38, M39 and M42 registered). reproduce_v2.py also changes in its docstring, in label() (the two flags) and in run_checks (the lightest kind). The other mutants' kill sets are unchanged, and T34_gap_claim is still FAIL at baseline with the same message.

Tests. test_e_cosmo_v2.py collects 142 tests (138 before): four new (the two-row control, the named-fixture control, the split control and the M3 kill case). 164 pass under -W error with 0 skipped (142 in test_e_cosmo_v2.py and 22 in test_e_cosmo.py).

Still open in this slice: M4 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (164 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-fourth commit (E-cosmo D84)

M4 is registered: the degenerate 0.0642 eV bound used as the kill sum of both orderings (gate v2.9, the M4 line). It is a threshold, so it is the same kind of mutant as M1 and M2 (D81, D82): the threshold map that every check reads carries the bound, and the lane registers the seven checks that it moves.

- **M4** (kind "kill_value", target 0.0642) sets the NO and IO kill sums to 0.0642 eV. The gate's M4 line names the eleven rows R04, R05, R06, R07, R08, R10, R12, R17, R18, R19 and R20; each moves to KILLED_OSC_95 (test: the eleven rows and their baseline labels).
- The same bound moves 15 points (B02, B03, B06, B09, B11, B13, B24, I19.p3, I19.p4, I43.p3 to I43.p8; test: the named fixtures), five T17 intervals (I02, I03, I10, I13, I17), the T24 probes I19.p3, I19.p4 and I43.p3 to I43.p8, the edges S_min(NO, 0.0225), S_max(NO, 0.0225), IO central floor, S_min(IO, 0.0225), S_max(NO, 0.022) and S_max(IO, 0.0225) (T32 and T33), and the two reported kill sums (T22).
- The sum-only probes at 0.0642 eV (minus 1e-24, equal, plus 1e-24): for NO LCDM they read SURVIVES_OSC_LCDM, SURVIVES_OSC_LCDM, KILLED_OSC_95. NO DE stays UNRESOLVED_DE, and IO reads FAIL_OSC in both cosmologies, since the oscillation floor is above the bound (test).
- I31 and I41 also move to KILLED_OSC_95, from SURVIVES_OSC_LCDM and UNRESOLVED_INTERVAL respectively, and no run_checks check reads their labels. Both are already on the open label list (I31 from D77, I41 from D82), so the open list stays at twelve. This note changes no check (test: I31 and I41 move, and no failure names them).

Preflight. #6807 (@pumice, on 60bca355) gives the same seven checks and counts (T17 5, T22 2, T24 8, T32 3, T33 3, points 15, rows 11) and the same probe labels. The lane's replay on the D84 tree (60bca355 plus the M4 mutant) agrees on each, and adds the I31 and I41 moves.

Scope for the gate's owner, as in D81 to D83. The M4 line is scoped to the eleven rows. The bound is one threshold, so M4 also changes the fixtures above, and the lane records them as M4's effects rather than narrowing the mutant.

Results sha256 5dd7603543c98816142a8a19545d3f8aa81997b5e0b01639635d63fa6165d854 (was 5850f8118de1103631f0e70dac016199ea2114a78e588d6bf57477927cc72cee). The results file changes in three places: the decision field (D84), the M4 entry (seven checks), and the open list (M5 to M12 open; M1, M2, M3, M4, M13, M14, M30, M33, M38, M39 and M42 registered). reproduce_v2.py also changes in its docstring, in run_checks (the kill_value kind) and in the M4 comment. The other mutants' kill sets are unchanged, and T34_gap_claim is still FAIL at baseline with the same message.

Tests. test_e_cosmo_v2.py collects 146 tests (142 before): four new (the eleven-row control, the sum-only probe control, the named-fixture and unread-interval control, and the M4 kill case). 168 pass under -W error with 0 skipped (146 in test_e_cosmo_v2.py and 22 in test_e_cosmo.py).

Still open in this slice: M5 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by reference (T31, pending).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (168 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-fifth commit (E-cosmo D85)

M5 is registered: the floors recomputed from the IC19 sensitivity values in place of IC24 (gate v2.9, the M5 line). Its kind is "ic19", and it reads the NuFIT 6.0 IC19 best fits without SK-atm (design_gate.json sources.nufit6): B = 0.002534 eV^2 for the NO central floor and C = 0.002510 eV^2 for the IO central floor, with A = 0.0000749 unchanged.

- **M5** (kind "ic19") switches the central floors to the IC19 best fits for the M5 run only. run_checks sets CENTRAL_IC19 and resets it in a finally block, and central_edge reads it, so every reader of a central floor sees the mutant: rule_b, T32, T22, T24, T34, points and T21. The box edges and the gate's frozen references stay IC24 (test: the two central edges move, the four box edges do not).
- The floors move by +0.0002090203566 eV (NO) and +0.0005243059675 eV (IO), as #6841 and #6870 report (test).
- The kill set is six checks, as #6870 (@pumice) reports on a761c41c: rule_b (the NO and IO central references), T32 (the NO and IO central 60-place brackets), T22 (the reported NO and IO floor_central values), T24 (I24 and I30, both MARGINAL_OSC where the gate expects UNRESOLVED_INTERVAL), T34 (the footprint loses the IO central floor, and the crossing list loses I24 and I30) and points (B20 and B24, SURVIVES to MARGINAL_OSC). The rows check is clean (tests: each named fixture).
- T21 reports four floor brackets under M5 (the NO and IO floor_central, each with its F60 bracket and its 24-place bracket). It is outside KILL_CHECKS, so it is recorded as an extra failure and not a kill. T21 is the sum-only copy of the F60 bracket that T32 already checks. T34_gap_claim is the same pre-existing baseline FAIL and is not a kill.

Open for the gate's owner: the gate's M5 line says "T1 fails", and M6 says the same. The v2 lane has no T1 check. The gate's T1 (tests_planned) recomputes the 16 derived values to 1e-12, the 6 strings to 1e-50 and the box edges and roots to 1e-40 from the v1 inputs; the v1 file's T1 tests the v1 corridor and is not this check. Adding T21 to KILL_CHECKS would be the lane's stand-in, and it would change only M5's kill set (checked for all 17 registered mutants). That is a roster decision, so it is not made here.

Results sha256 505a616409b034b3adc57985ee1b0edbba92689971ef44289bfa86e668cfe1eb (was 5dd7603543c98816142a8a19545d3f8aa81997b5e0b01639635d63fa6165d854). The results file changes in three places: the decision field (D85), the M5 entry, and the open list (M6 to M12 open; M1 to M5, M13, M14, M30, M33, M38, M39 and M42 registered). All 17 mutants have as_expected true, and the baseline checks are unchanged (only T34_gap_claim is FAIL).

Tests. test_e_cosmo_v2.py collects 152 tests (146 before): six new (the parametrized M5 kill case; the central-edge and box-edge control; the floor amounts; the six-check kill set with the gate and the switch unchanged; the named fixtures of each registered check; the T21 and T1 control). 174 pass under -W error with 0 skipped (152 in test_e_cosmo_v2.py and 22 in test_e_cosmo.py).

Still open in this slice: M6 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference (T31, pending), and the T1 check named by the gate for M5 and M6.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (174 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-sixth commit (E-cosmo D86)

M6 is registered: the square roots dropped from the floor sums (gate v2.9, the M6 line), scoped to the two central floors. Its kill set is six checks, because every check that compares a sum or an edge with the central floor reads it:

- **M6** (kind "linear") is switched on by run_checks for its run only (CENTRAL_LINEAR). A central floor (corner "best") is then A + B: NO 0.0025879 eV and IO 0.0048931 eV, where the square-root sums are 0.0587843 eV and 0.0989223 eV. The box floors keep their square roots (test: the switch moves two edges and no box edge).
- Readers, one line each, as #6919 asks. **points** and **rows** through label: B18, B19, B22, B23, B28 and B30 go from MARGINAL_OSC to SURVIVES_OSC_LCDM; R02 and R16 go to SURVIVES_OSC_LCDM, and R28 and R29 (DE) go to UNRESOLVED_DE. **T24**: the endpoint labels of I24 and I30 (SURVIVES_OSC_LCDM where the gate expects UNRESOLVED_INTERVAL). **T22**: the reported 60-place value of each central floor (one place below A + B). **T21**: the two central brackets (reported, not a kill). **T32**: the two central references (the F60 check and their labels), and the two box-floor labels, because label compares each edge with the central floor. **T34**: the central floors leave the footprint, and I24 and I30 leave the crossing intervals; the gap claim is unchanged.
- Unchanged: the box floors' values and the S_min(0) interval prescreen (T17 has no failures, so I14, I15, I21 and I27 keep their labels); T28, T31, T33, and rule_b. rule_b and T31 read the frozen references through the raw Rule E and the radicands, not through the new helpers, so they do not see the mutant (test: both are empty under M6). T34_gap_claim is the same single baseline FAIL as before.

Scope for the gate's owner. The gate's M6 line says "the square roots dropped from the floor sums", which could also cover the box floors. The all-four-floor reading (the box floors without square roots too) is not registered. #6855 and #6919 report it on the lane's tree at 10 points, 7 rows, T17 I14 and I15, and T24 I14, I21 and I27; that is their measurement, not one repeated here. The gate owner should choose which reading M6 is. T1, which the gate names for M5 and M6, is still not in the lane.

Results sha256 e1312fcd8d1163978ab654bb5fc41bb02747118cbf8c5bde7561422b89adf078 (was 505a616409b034b3adc57985ee1b0edbba92689971ef44289bfa86e668cfe1eb). Against D85 the results file differs only in the decision field (D86), the M6 entry, and the open list (M7 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41 are open; M1 to M6, M13, M14, M30, M33, M38, M39 and M42 are registered). All 18 mutants have as_expected true, and the baseline checks are unchanged (only T34_gap_claim is FAIL).

Tests. test_e_cosmo_v2.py collects 159 tests (152 before): six new (the switch, the sums and their truncation, the floor_sign value layer, the kill set with the gate and the switch unchanged, the named fixtures, and the T21 and T34-gap reports), and one more parametrized kill case (M6). 159 v2 tests and 22 v1 tests pass under -W error with 0 skipped (181 in total). Regenerate the results before the suite.

Still open in this slice: M7 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference (T31, pending), and the T1 check named by the gate for M5 and M6. For the gate's owner: the M6 scope above, the T21 roster question (now M5 and M6), and the M8 annotation that omits R22 (#6896, #6924).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (181 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-seventh commit (E-cosmo D87)

M7 is registered: the Feldman-Cousins 0.053 eV flag moved to 0.0588 eV (gate v2.9, the M7 line). Its kill set is T14 alone, and T14 joins KILL_CHECKS in this commit:

- **M7** (kind "flag", target 0.0588) overrides the flag_fc_0p053 threshold for the one call of check_T14 (override, M7_FLAG). No label reads a flag, so only the flag record moves. Two rows change, R02 and R28, each True on the gate and False under the mutant (test: exactly those two, and an unknown flag name is refused).
- **Roster.** T14 was a non-roster check since D76. Adding it changes no current record: T14 is clean on the gate and empty under every registered key (test: the roster test runs all 19 keys and checks that T14 is empty for each except M7). This follows calcite's D85 roster audit (#6991).
- **Strict probes** at the moved threshold: 0.0588 minus 1e-24 and 0.0588 are off, and 0.0588 plus 1e-24 is on (test).
- **Unchanged:** rows and points (the label checks), every other kill check, the gate (test: the gate equals its deep copy after the run), and the baseline (only T34_gap_claim is FAIL).

Scope for the gate's owner. The gate's M7 line names the flags, not a check. The roster change above is the lane's choice, made because it is measured to change no record; the gate owner may revert it, in which case M7 reports its flag change without a kill. T21 stays outside the roster; it now fails on M5 and on M6 (four bracket messages each), so its roster question covers both.

Results sha256 b0438856d42ced07cdf4992d332e582819a41b4bd29782773d578349aa75e801 (was e1312fcd8d1163978ab654bb5fc41bb02747118cbf8c5bde7561422b89adf078). Against D86 the file differs only in the decision field (D87), the M7 entry (expected T14, kills T14), and the open list (M8 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41 are open; M1 to M7, M13, M14, M30, M33, M38, M39 and M42 are registered). All 19 mutants have as_expected true, and the baseline checks are unchanged (only T34_gap_claim is FAIL).

Tests. test_e_cosmo_v2.py collects 164 tests (159 before): four new (the one-threshold flip, the kill and the gate, the strict probes, and the roster test over all 19 keys) and one parametrized kill case (M7). 164 v2 tests and 22 v1 tests pass under -W error with 0 skipped (186 in total). Regenerate the results before the suite.

Still open in this slice: M8 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference (T31, pending), and the T1 check named by the gate for M5 and M6. For the gate's owner: the M8 annotation omits R22 (#6896, #6924, #6964, #7037), so M8's record will name R22; and the T1 inventory (#7129): the six live values and the two box roots pass their Rule E brackets now, while the 16 derived values are withdrawn from v2.4 on and would need a pinned historical reference.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (186 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, twenty-eighth commit (E-cosmo D88, harness only)

No mutant is registered in this commit. It changes how the M5 and M6 floor pairs reach the central floors: a run's pair is
held per context, not in two module globals that run_checks wrote and cleared.

- **Mechanism.** run_checks sets _FLOOR_MODE to (IC19, linear) for its call and resets it in a finally, using the token.
  floor_mode() returns that pair in the current context, or the module pair when no run is in progress. central_edge and
  linear_floor read floor_mode(), so every reader of a central floor sees the pair of the run it sits inside. A baseline
  run sets (False, False) itself, so a module pair left by a caller does not reach it. run_checks no longer writes the
  module pair; the direct readers and the _under_m5 and _under_m6 seams still use it outside a run.
- **Nested and copied calls.** Four tests (D88 section): a nested M5 run inside an M6 run; an M6 run in a copy of the
  running context (contextvars.copy_context) inside an M5 run; an exception inside a run, which leaves the module pair and
  the baseline unchanged; and run_checks not writing the module pair. The first two compare the outer and the inner kill
  sets with the serial runs.
- **Red check.** Against the D87 head (git archive of 6ff4fb13 in a scratch copy), the nested test fails at its outer M6
  assertion and the copied-context test fails at its outer M5 assertion, so both detect the defect the verifiers reported
  (#7142, #7182). The exception test errors there on the missing _FLOOR_MODE name, so it does not show the defect, and the
  module-pair test passes there, because the old code also left the module pair alone. Both are kept as contract guards.
- **Unchanged.** Every check, label, roster, kill set and record. results/reproduce_v2_slice1.json is byte-identical
  (sha256 b0438856d42ced07cdf4992d332e582819a41b4bd29782773d578349aa75e801), so its decision field still reads D87 and the
  open list is unchanged.

Tests: test_e_cosmo_v2.py collects 168 tests (164 before) and test_e_cosmo.py 22. 190 pass under -W error with 0 skipped.
Regenerate the results before the suite.

Still open in this slice: M8 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by
reference (T31, pending), and the T1 check named by the gate for M5 and M6. The historical T1 values are in the lane folder
(design_gate_v2_3.json lines 269-286, not yet pinned by reproduce_v2.py): @pumice (#7184) and @swift-cipher (#7198) replayed
that M5 and M6 each fail the same four central-floor entries at 1e-12, as @calcite (#7166) found. The gate owner decides
whether T1 reads them; this commit does not add T1.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (190 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, twenty-ninth commit (E-cosmo D89)

M8 is registered: the NO and IO labels are swapped at the fixture dispatch (gate v2.9, the M8 line, kind swap). Its kill set
is T17, T24, T28, points and rows, and its record names 19 rows:

- **M8** (kind "swap") sets the swap context variable _ORDERING_SWAP for its run only, as D88 does for the floor pair. The
  five fixture entry points read the ordering through dispatch_ordering: check_points, point_outcome (the rows and the
  subregion probes), interval_outcome, joint_outcome and clipped_interval_outcome. Each fixture is then classified with the
  other ordering's box edges, central floor and thresholds, through label, classify_interval or classify_joint. The swap is
  applied at the entry points only, so the classifier's own delegation (I35) is not swapped twice.
- **Counts.** points 25 (17 of the 30 box fixtures and 8 of the 14 subregion probes), rows 19, T17 12 (I02, I03, I05, I07,
  I09, I10, I11, I12, I13, I14, I16, I17), T24 18, and T28 3 (I07, I09, I16). The preflight and the replays measured the same
  figures (#6924, #6964, #7213).
- **Rows.** The gate's M8 line lists 18 rows, R02 to R29 without R22. The lane's record is those 18 plus R22 (R02, R03, R04,
  R06, R07, R08, R09, R10, R11, R12, R14, R15, R16, R18, R19, R20, R22, R28, R29). The test asserts that R22 is the only
  difference from the gate's list. The replays agree (#6896, #6924, #7037; #7190). The gate's annotation needs the
  correction; this commit does not edit the gate.
- **Unchanged.** The box edges (T32, T33, T34), the floors, rule_b, T31, T21, T22 and T14 do not move, and the gate equals its
  deep copy after the run. Outside a run the swap is off (test: the identity). Pumice's composition of M8 with M7 (#7213) is a
  probe, not a registered mutant, and is not part of this commit.

Results sha256 51b36a9f4f17797f21b1aa57eb7e82d8ff4036829f55ac9049247c93d857844e (was
b0438856d42ced07cdf4992d332e582819a41b4bd29782773d578349aa75e801). Against D88 the file differs in three places: the decision
field (D89), the M8 entry (expected and kills T17, T24, T28, points and rows; as_expected true), and the open list (M9 to M12
and the rest). All 20 mutants are as expected, and the baseline is unchanged (only T34_gap_claim is FAIL).

Tests. test_e_cosmo_v2.py collects 173 tests (168 before): one parametrized kill case (M8) and four new tests (the dispatch
identity, the per-fixture labels of the other ordering, the counts and the 19 rows, and the gate and floors unchanged). 173 v2
and 22 v1 tests pass under -W error with 0 skipped (195 in total). Regenerate the results before the suite.

Still open in this slice: M9 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by
reference (T31, pending), and the T1 check named by the gate for M5 and M6. The historical T1 values are in
design_gate_v2_3.json lines 269-286 and are not yet pinned by reproduce_v2.py; the gate owner decides whether T1 reads them.
For the gate owner: the M8 annotation omits R22.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (195 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirtieth commit (E-cosmo D90)

M9 is registered: the DE fixtures are classified with the LCDM ceilings (gate v2.9, the M9 line, kind de_lcdm). Its kill
set is points and rows:

- **M9** (kind "de_lcdm") sets the DE switch _DE_LCDM for its run only, as M8 sets the swap (D89). The five fixture entry
  points read the cosmology through dispatch_cosmology, so a DE fixture is labelled as LCDM: label then returns the LCDM
  label (the kill sum, the survival edge and the contact rule) in place of UNRESOLVED_DE. The box and central-floor checks
  in label come first and are unchanged.
- **Fixtures.** The gate's DE fixtures are B14 and B15 (box) and R13 to R29 (rows). No subregion probe and no interval or
  joint fixture is DE. Under M9, B14 and R13 stay FAIL_OSC, R28 and R29 stay MARGINAL_OSC, and five labels change from
  UNRESOLVED_DE: B15 to UNRESOLVED_CONVENTION, R14 to SURVIVES_OSC_LCDM, and R23 to R27 to KILLED_OSC_95.
- **Counts.** points 1 (B15), rows 6 (R14, R23, R24, R25, R26 and R27). T14, T17, T21, T22, T24, T28, T32, T33, T34,
  rule_b and the constants check are clean. The preflight (#7365) measured the same kill set.
- **Rows.** The gate's M9 line names these six rows, and the record is the same six, so the gate's annotation needs no
  correction (contrast the R22 omission in M8, D89).
- **Unchanged.** The gate, the box edges, the floors and the central floors do not move. The switch is off outside a run
  (test: the identity).

Results sha256 2fcd51608245749b363f42872aace1b112934020513c1eb4ece1f3f815540501 (was
51b36a9f4f17797f21b1aa57eb7e82d8ff4036829f55ac9049247c93d857844e). Against D89 the file differs in three places: the
decision field (D90), the M9 entry (expected and kills points and rows; as_expected true), and the open list (M10 to M12
and the rest). All 21 mutants are as expected, and the baseline is unchanged (only T34_gap_claim is FAIL).

Tests. test_e_cosmo_v2.py collects 178 tests (173 before): one parametrized kill case (M9) and four new tests (the dispatch
identity, the per-point labels, the points and rows named, and the gate and checks unchanged). 178 v2 and 22 v1 tests pass
under -W error with 0 skipped (200 in total). Regenerate the results before the suite.

Still open in this slice: M10 to M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff
by reference (T31, pending), and the T1 check named by the gate for M5 and M6. M10 needs its T6 check, which is not in the
lane. For the gate owner: the M8 annotation omits R22; the M9 annotation matches the record.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (200 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-first commit (E-cosmo D91)

T6 becomes a check, and M10 is registered (gate v2.9, the M10 line, kind lax). Its kill set is T6 alone:

- **T6** (check_T6) runs the gate's input battery through six entry point slots: each of the seven inputs the gate names
  (a bool, a binary64 number, NaN, +inf, -inf, a non-decimal string, a negative value) as a point's sum or lightest mass,
  an interval's sum_lo or sum_hi, and a joint's lightest_lo or lightest_hi. That is 42 calls. Each call must raise the
  exception type and the message fragment its guard gives (TypeError for the bool and the binary64 number, ValueError
  otherwise). The six rules that T6 names (an unknown ordering, cosmology or guard bound, a sum below 3 x lightest,
  sum_hi below 3 x lightest_lo, sum_lo above sum_hi) must raise as well, which makes 48 calls. The gate's B16 and I18 must
  raise as the gate expects. On the gate every call and both fixtures raise as named, so T6 is PASS.
- **M10** (kind "lax") sets the lax switch _LAX_GUARDS for its run only. checked_input then lets a bool through as 1 or 0,
  and a NaN as 0. It does not change +inf, -inf, a binary64 number, a non-decimal string or a negative value.
- **Kill set.** T6 alone. The twelve battery items that fail are the bool and the NaN in each of the six slots (their names
  begin "bool as " and "NaN as "). Every other check is clean, and the gate, the box edges, the floors and the switches
  are unchanged.
- **Existing mutants.** T6 joins KILL_CHECKS, and every existing kill set is unchanged. The regenerated record differs from
  D90 only in the checks (T6 PASS), the M10 entry, the decision field and the open list.

Results sha256 cdd2112b6aaa2f7bc9ff02850b33c18226462fb9bca9ad04e4059fca0b620503 (was
2fcd51608245749b363f42872aace1b112934020513c1eb4ece1f3f815540501). All 22 mutants are as expected, and the baseline is
unchanged (only T34_gap_claim is FAIL).

Tests. test_e_cosmo_v2.py collects 183 tests (178 before): one parametrized kill case (M10) and four new tests (the battery
is clean and has the gate's inputs and rules, the switch identity and scope, the twelve items that M10 fails, and the
kill-only check). 183 v2 and 22 v1 tests pass under -W error with 0 skipped (205 in total). Regenerate the results before
the suite.

Still open in this slice: M11 and M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff
by reference (T31, pending), and the T1 check named by the gate for M5 and M6. For the gate owner: the M8 annotation omits
R22; the M9 and M10 annotations match the record.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (205 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-second commit (E-cosmo D92)

M11 is registered (gate v2.9, the M11 line, kind marginal). Its kill set is T24, T32, points and rows, as the record reads:

- **M11** (kind "marginal") sets _MARGINAL_CREDIT for its run only. The one MARGINAL_OSC return of label, the central-floor
  branch, gives the survival verdict of the cosmology instead: SURVIVES_OSC_LCDM for LCDM and UNRESOLVED_DE for DE. Every
  in-box sum below its central floor is affected, and no sum at or above it is.
- **points** (6): B18, B19, B22, B23, B28 and B30, the box fixtures that the gate labels MARGINAL_OSC and that read
  SURVIVES_OSC_LCDM under M11.
- **rows** (4): R02, R16, R28 and R29, the rows the gate's M11 line names. R02 and R16 (LCDM) read SURVIVES_OSC_LCDM; R28
  and R29 (DE) read UNRESOLVED_DE.
- **T24** (2): the straddles I24 and I30, which cross a central floor. Under M11 each reads SURVIVES_OSC_LCDM, where the
  gate expects UNRESOLVED_INTERVAL.
- **T32** (4): the NO and IO box3 floor edges (edge label SURVIVES_OSC_LCDM) and the NO and IO central floor outside
  neighbours (SURVIVES_OSC_LCDM), each where the gate expects MARGINAL_OSC.

The four counts (T32 4, T24 2, points 6, rows 4) are those of the preflight replay of this mutant (#6923, @swift-cipher).
Two readings of survival credit give the same labels on this gate: the direct verdict (used) and a fall-through through the
kill and contact tests. No fixture below its central floor has a lightest mass at or above its kill_lightest (NO 0.023 eV,
IO 0.024 eV), so those tests never apply there.

Results sha256 8217553d0f88aaea21fd65349bb724eef00be335b929c9284dc6977f888b8df3 (was
cdd2112b6aaa2f7bc9ff02850b33c18226462fb9bca9ad04e4059fca0b620503). All 23 mutants are as expected, and the baseline is
unchanged (only T34_gap_claim is FAIL). The regenerated record differs from D91 only in the decision, the open list and
the M11 entry.

Tests. test_e_cosmo_v2.py collects 188 tests (183 before): one parametrized kill case (M11) and four new tests (the switch
is the identity outside a run and gives survival credit inside one; M11 relabels exactly the six box fixtures and the four
rows the gate expects MARGINAL_OSC; it fails exactly those points, rows, straddles and edges; it kills only by the four
named checks and leaves the gate and the switch unchanged). 188 v2 and 22 v1 tests pass under -W error with 0 skipped (210
in total). The test file's header now reads D57 to D92 (it had read D89).

Still open in this slice: M12, M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by
reference (T31, pending), and the T1 check named by the gate for M5 and M6. For the gate owner: the M8 annotation omits
R22; the M9, M10 and M11 annotations match the record.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (210 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-third commit (E-cosmo D93)

M12 is registered (gate v2.9, the M12 line, kind nonstrict). Its kill set is points and rows, as the record reads:

- **M12** (kind "nonstrict") sets _NONSTRICT_KILL for its run only. The two kill comparisons of label become non-strict: a
  sum equal to the kill sum is KILLED_OSC_95, and so is a lightest mass equal to the kill lightest. The strict branch is
  the old expression.
- **points** (2): B11, the box fixture at the NO kill lightest mass 0.023 eV (NO, sum 0.1030 eV), and B13, the box fixture
  at the IO kill lightest mass 0.024 eV (IO, sum 0.1330 eV, on the IO survival edge). On the gate both read
  UNRESOLVED_CONTACT; under M12 both read KILLED_OSC_95.
- **rows** (2): R08, a NO sum at the NO kill sum 0.105 eV (UNRESOLVED_CONVENTION on the gate), and R19, an IO lightest mass
  at the IO kill lightest 0.024 eV (UNRESOLVED_CONTACT on the gate). Under M12 both read KILLED_OSC_95.

The split matches the preflight of this mutant (#6887): the sum comparison trips R08, the lightest comparison trips R19,
B11 and B13, and the two together give exactly points and rows. No other check fails under M12, so among the fixtures the
checks read, these four items are the only labels that move. The only other kill comparison in the module is in
v21_rules, the pinned v2.1 reference, which no check calls, so it is not changed.

Results sha256 de43540561e62b7a7ff01dcea74b6ea644c30c01143d315b5ede5927b5b17b06 (was
8217553d0f88aaea21fd65349bb724eef00be335b929c9284dc6977f888b8df3). All 24 mutants are as expected, the baseline is
unchanged (only T34_gap_claim is FAIL), and the regenerated record differs from D92 only in the decision, the open list
and the M12 entry.

Tests. test_e_cosmo_v2.py collects 193 tests (188 before): one parametrized kill case (M12) and four new tests (the strict
and non-strict readings of the two unit examples; M12 relabels exactly B11, B13, R08 and R19; it fails exactly those
points and rows; it kills only by points and rows and leaves the gate and the switch unchanged). 193 v2 and 22 v1 tests
pass under -W error with 0 skipped (215 in total).

Still open in this slice: M15 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by
reference (T31, pending), and the T1 check named by the gate for M5 and M6. For the gate owner: the M8 annotation omits
R22; the M9 to M12 annotations match the record.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (215 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-fourth commit (E-cosmo D94)

M15 is registered (gate v2.9, the M15 line, kind "v21"). It restores the v2.1 contact rule in full, for its run only.

- **M15** (kind "v21") sets _V21_CONTACT for its run only. label reads it right after the contact argument is validated and
  sets contact to "v21", so no contact branch is taken for any caller: an exact survival edge survives, and an exact lightest
  kill edge is not UNRESOLVED_CONTACT. The gate's M15 line names no row; it leaves the flip set to T25.
- **rows** (3): R06, R18 and R19, which the gate labels UNRESOLVED_CONTACT. Under M15 each reads SURVIVES_OSC_LCDM.
- **points** (3): B11 and B13 (box fixtures) and I43.p5 (a subregion probe). On the gate each reads UNRESOLVED_CONTACT;
  under M15 B11 reads UNRESOLVED_CONVENTION, and B13 and I43.p5 read SURVIVES_OSC_LCDM.
- **T24** (1): I43.p5. T24 reads each subregion probe against its reference label, so the probe that M15 moves fails it.

The kill set is T24, points and rows. The plan for this slice named points and rows; the probe found T24 as well, before
KILLED_BY was set, so the pinned kill set is the measured one. No interval moves, so the T25 interval flip set stays empty.
No other check fails under M15, and the baseline is unchanged (only T34_gap_claim is FAIL).

Results sha256 96fae8d72be12425d49aaf99480436e435c21db77951ccfdfb3cbdbc47243f08 (was
de43540561e62b7a7ff01dcea74b6ea644c30c01143d315b5ede5927b5b17b06). All 25 mutants are as expected, and the regenerated
record differs from D93 only in the decision, the open list and the M15 entry.

Tests. test_e_cosmo_v2.py collects 198 tests (193 before): one parametrized kill case (M15) and four new tests. The switch is
off outside a run and restores the v2.1 reading inside one; M15 relabels exactly the six points of the flip set and matches
the contact parameter on every point and interval; M15 fails exactly the rows, the points and the probe; and it kills by T24,
points and rows and leaves the gate and the switch unchanged. 198 v2 and 22 v1 tests pass under -W error with 0 skipped
(220 in total).

For the record: the committed M11 keeps the DE rows R28 and R29 at UNRESOLVED_DE (D92), while R02 and R16 read
SURVIVES_OSC_LCDM. The four-row count agrees with the M11 preflight (#6923) (pumice, #7684). An in-memory M11 plus M9
composition sends all four rows to SURVIVES_OSC_LCDM (calcite, #7703), the cosmology-blind reading, which accounts for the
difference from #6923.

Still open in this slice: M16 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference
(T31, pending), and the T1 check named by the gate for M5 and M6. For the gate owner: the M8 annotation omits R22; the M9 to
M12 annotations match the record; the M15 annotation names no check, and the record shows that the probe I43.p5 also fails
T24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (220 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-fifth commit (E-cosmo D95)

M16 is registered (gate v2.9, the M16 line, kind "binary64"). A finite binary64 number is accepted as its binary64 value,
not rejected, for its run only, and T16 becomes a run check.

- **M16** (kind "binary64") sets _BINARY64_INPUTS for its run only. checked_input reads it after the M10 guard and, for a
  finite binary64 number, takes Fraction(value), the exact binary64 value. NaN and the infinities fail math.isfinite and
  stay rejected.
- **T6** (6): the binary64 input in each of the six entry slots of t6_battery: a point's sum and lightest mass, an
  interval's sum_lo and sum_hi, and a joint's two lightest masses. On the gate each is rejected with TypeError; under M16
  each is accepted.
- **T16** (2), the numerics as a run check (new in this slice): label(0.1 + 0.001, NO) reads UNRESOLVED_CONVENTION under
  M16, where the decimal 0.101 reads UNRESOLVED_CONTACT, since 0.1 + 0.001 is the binary64 value of 0.101, which lies above
  the decimal edge; label(6/100, NO, 0.0225) raises the 3x guard ValueError instead of TypeError.

The kill set is T6 and T16, as the gate's M16 line names. No other check fails under M16 (the test checks every KILL_CHECKS
entry), and the baseline is unchanged: only T34_gap_claim is FAIL, and T16 is PASS on the gate.

Results sha256 f5d213d199b94aa313a6c8c5fe75bd94e1a2516ad3b632badf8d842a1b832dcb (was
96fae8d72be12425d49aaf99480436e435c21db77951ccfdfb3cbdbc47243f08). All 26 mutants are as expected, and the regenerated
record differs from D94 only in the decision, the open list, the T16 check and the M16 entry.

Tests. test_e_cosmo_v2.py collects 203 tests (198 before): one parametrized kill case (M16) and four new tests (T16 on the
gate; the switch is off outside a run and, inside one, accepts a binary64 sum, rejects a binary64 NaN and trips the 3x guard
on a binary64 lightest mass; M16 fails exactly T6 and T16; M16 kills by T16 and T6 and leaves the gate and the switch
unchanged). 203 v2 and 22 v1 tests pass under -W error with 0 skipped (225 in total).

Modelling choice, for the gate owner: M16 takes a finite binary64 number as its exact binary64 value, Fraction(value). A repr
or rounded reading would take 0.1 + 0.001 as the decimal 0.101 and label it UNRESOLVED_CONTACT. The gate owner should confirm
this reading.

Still open in this slice: M17 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference
(T31, pending), and the T1 check named by the gate for M5 and M6. For the gate owner: the M8 annotation omits R22; the M15
annotation names no check, and the record shows that the probe I43.p5 also fails T24; the M16 reading above needs confirming.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (225 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-sixth commit (E-cosmo D97)

Correction at D98 (calcite #8116, which revises #8092): the M17 scope in this section is superseded. M17 is the five-joint corner mutation, with kills T17 and T28. The point-box change described here belongs to M19, which is registered separately: its points, T24, T32 and T33 kills are M19's, not M17's. The commit d9ae5fce stays as history, and the D98 row in decisions.tsv records the change.

M17 is registered (gate v2.9, the M17 line, kind "corner_joint") at the full measured scope that calcite recommended on
the board (#8092). It combines the two parts that the board measured separately (#8096, #8106): the point rule without
the lightest-mass box check, for every reader of label, and an unequal-bounds joint read from its four raw corners, with
the corners below 3 x their lightest mass skipped and no hull check.

- **M17** (kind "corner_joint") sets _BOXFREE_POINTS and _CORNER_CONSENSUS for its run only. label skips the
  lightest-mass box step when _BOXFREE_POINTS is set; the 3x guard, the sum-only floor and the central floor are
  unchanged. classify_joint, after its input checks and its equal-bounds branch, returns corner_consensus when
  _CORNER_CONSENSUS is set: each corner is read by label, a corner with sum below 3 x its lightest mass is skipped, and the
  joint is their common label or UNRESOLVED_INTERVAL. The hull checks do not run under M17.
- **Change set: 19 labels.** Fourteen point and probe labels change (B01, B04, B05, B07, B08, B10, B14, B26, I19.p1,
  I19.p2, I43.p1, I43.p2, I43.p9, I43.p10), and five joints change: I06, I08 and I42 to SURVIVES_OSC_LCDM, I16 to
  UNRESOLVED_CONVENTION, and I37 to UNRESOLVED_INTERVAL. No interval verdict changes; I35 stays FAIL_OSC.
- **Malformed joints still raise** before the corner step: I18 and I34 (3x guard on lightest_lo), I39 (lightest_lo above
  lightest_hi), and I40 (missing lightest bound). The off-gate controls (sum 0.067 to 0.069 and 0.067 to 0.072, lightest
  0.022 to 0.025) survive under the skip (#8080).

The kill set is the six checks measured on the live run_checks replay: points 14, T17 3, T24 6, T28 5, T32 2 and T33 3.
Rows are clean, and every other KILL_CHECKS entry passes under M17. The gate is unchanged, and the test compares it with
its pinned copy. The gate's M17 line names ten fixtures; the measured change set is 19, so the freeze list is kept as
provenance, not as the kill set (#8092). The gate's M19 line names seven fixtures against 14 measured: B01, B04, B05, B07,
B08, B10, B14 and the seven added point and probe labels, which M19 will register with its own set.

Results sha256 356dab5004797c42ab665d341563fa3e03893bcdc3b2110d0d2fe3abec53e0c5 (was
f5d213d199b94aa313a6c8c5fe75bd94e1a2516ad3b632badf8d842a1b832dcb). The regenerated record differs from D96 only in the
decision, the M17 entry and the open list. All 27 mutants are as expected.

Tests. test_e_cosmo_v2.py collects 209 tests (203 before): one parametrized kill case (M17) and five new tests. The
switches are off outside a run and, inside one, the point rule has no box check and keeps the 3x guard; I06, I08, I16, I37
and I42 move and the malformed joints still raise; exactly the 19 measured labels change; the off-gate controls survive
under the skip; M17 fails the six measured checks with these counts, and leaves the gate and the switches unchanged. 209 v2
and 22 v1 tests pass under -W error with 0 skipped (231 in total).

Still open in this slice: M18 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference
(T31, pending), and the T1 check named by the gate for M5 and M6. For the gate owner: the M16 reading (D95) needs
confirming; the M17 freeze list (ten fixtures) and the M19 list (seven) differ from the measured sets above; the M8
annotation omits R22; the M15 annotation names no check, and the record shows that the probe I43.p5 also fails T24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (231 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-seventh commit (E-cosmo D98)

M17 is re-registered as the five-joint corner mutation that calcite recommends on the board (#8116). It supersedes the D97
scope (commit d9ae5fce, which carried the point-box change). The point-box change is M19's, and it is not in M17.

- **M17** (kind "corner_joint") sets _CORNER_CONSENSUS for its run only. classify_joint, after its input checks and the
  equal-bounds branch, returns corner_consensus. Each of the four raw corners is read by label with box=False, which
  removes the lightest-mass box step for that call only. A corner with sum below 3 x its lightest mass is skipped, and the
  joint is the common label of the corners read, or UNRESOLVED_INTERVAL. The hull checks do not run under M17. The point
  rule has no switch under M17, so every point, probe and interval read is unchanged.
- **Change set: five joints.** I06, I08 and I42 change to SURVIVES_OSC_LCDM, I16 to UNRESOLVED_CONVENTION, and I37 to
  UNRESOLVED_INTERVAL. The pinned gate's freeze list (B01, B04, B05, B07, B08, B10, B14, I06, I08, I16) is provenance: it
  names the seven M19 points and omits I37 and I42.
- **Malformed joints still raise** before the corner step: I18 and I34 (3x guard on lightest_lo), I39 (lightest_lo above
  lightest_hi), and I40 (missing lightest bound). I35, the equal-bound joint, stays FAIL_OSC through the interval rule. The
  M34 control reads I42 with the high guard, which raises RAISE_ValueError, so T28 names I42 only, as the gate says.
- **Off-gate controls** (sum 0.067 to 0.069 and 0.067 to 0.072, lightest 0.022 to 0.025) survive under the skip (#8080).

The kill set is T17 and T28. T17 is 3 (I06, I08 and I16 among I01 to I18), and T28 is 5 (the five joints). Points, T24,
T32, T33 and rows are clean, and every other KILL_CHECKS entry passes. The gate is unchanged, and the test compares it with
its pinned copy. Pumice's corner-only replay on isolated f803c622 (#8118) gives the same T17 and T28 counts under skip and
clip, and gives T28 6 under raise, which this lane does not use.

**The 19-flip replay is the composition of M17 and M19.** M17 flips the five joints above (T17 3, T28 5). M19, the point
rule without the box check, flips the 14 point and probe labels (B01, B04, B05, B07, B08, B10, B14, B26, I19.p1, I19.p2,
I43.p1, I43.p2, I43.p9, I43.p10), with kills points 14 and T24 6. Under the global label reading M19 also gives T32 2 and
T33 3; under the fixture-only reading (box-free only in check_points, check_rows and check_T24, #8112) T32 and T33 stay
clean. The union of the two kill sets is the six-check set of the 19-flip replay (#8096, #8106, #8195). M19's scope is for
the gate owner to decide, and M19 is not registered here.

Results sha256 c8bace4538488ffee64d434758841623fc3a6cecc1a91a91597d74196574b941 (was
356dab5004797c42ab665d341563fa3e03893bcdc3b2110d0d2fe3abec53e0c5). The regenerated record differs from D97 only in the
decision and the M17 entry. All 27 mutants are as expected.

Tests. test_e_cosmo_v2.py collects 209 tests, as before: one parametrized kill case (M17: T17 and T28) and five M17 tests.
The switch is off outside a run; inside one, only the corner reads are box-free, the point rule keeps its box check, and the
3x guard holds on a corner; the five joints move, and the M34 raise and the malformed joints hold; exactly the five joints
change; the off-gate controls survive under the skip; M17 fails T17 and T28 and leaves the gate and the switch unchanged.
209 v2 and 22 v1 tests pass under -W error with 0 skipped (231 in total).

Still open in this slice: M18 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by reference
(T31, pending), and the T1 check named by the gate for M5 and M6. M19 is next, after the gate owner decides its scope (global
or fixture-only, #8112). The M18 preflight (#8134) and the M17 and M18 composition (#8140) are diagnostics, not
registrations. For the gate owner: the M16 reading (D95) needs confirming; the M8 annotation omits R22; the M15 annotation
names no check, and the record shows that the probe I43.p5 also fails T24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (231 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-eighth commit (E-cosmo D99)

M19 is registered at the global point-label scope that calcite recommends on the board (#8263, reply to #8255). It settles
the choice between the global and fixture-only readings that the D98 section left to the gate owner (#8112).

- **M19** (kind "point_box") sets _POINT_BOXFREE for its run only. label reads the switch at its top and sets box to False,
  so the lightest-mass box step is skipped for every call in the run: the point, row and probe readers, and the
  boundary-reference callers. The 3x guard, the sum-only floor, the input guards and the joint and interval rules are
  unchanged. The interval rule checks both endpoints against the box edges before it calls label (classify_interval), so
  its endpoint reads do not move.
- **Change set: 14 point and probe labels.** B01, B04, B05, B07, B08, B10, B14, B26, I19.p1, I19.p2, I43.p1, I43.p2, I43.p9
  and I43.p10. No row, joint or interval label changes. The gate's freeze list (B01, B04, B05, B07, B08, B10, B14) is
  provenance and a subset of the measured set.
- **Kills: points 14, T24 6, T32 2 and T33 3.** T17, T28 and the rows are clean. The counts match pumice's global replay
  (#8096).
- **Composition.** The 19-flip replay is M17 (five joints: T17 3, T28 5) plus M19 (14 labels: points 14, T24 6, T32 2,
  T33 3). Its six-check kill set is points, T17, T24, T28, T32 and T33.

Results sha256 daa9f235c41c3d56a8799c8c958c0461e6eb3e7dc6708bf194a547273fa04bdd (was
c8bace4538488ffee64d434758841623fc3a6cecc1a91a91597d74196574b941). The regenerated record differs from D98 only in the
decision, the M19 entry and the open-in-slice text. All 28 mutants are as expected, and the baseline T34_gap_claim FAIL is
unchanged (it is not a kill).

Tests. test_e_cosmo_v2.py gains the M19 kill row and four M19 tests: the switch is off outside a run, and inside one the box
step goes while the floor and the guards stay; exactly the 14 labels change; the seven freeze fixtures are among them; and
the mutant kills points, T24, T32 and T33 with counts 14, 6, 2 and 3, and writes nothing into the gate. 236 tests pass under
-W error with 0 skipped (231 at D98).

Still open in this slice: M18, M20 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, the handoff by
reference (T31, pending), and the T1 check named by the gate for M5 and M6. M18 is next in the registration order (the
gate's classify_interval box-range mutant; calcite's preflight is #8134, and the M17 and M18 composition is #8140,
diagnostics only). For the gate owner: the M16 reading (D95) needs confirming; the M8 annotation omits R22; the M15
annotation names no check, and the record shows that the probe I43.p5 also fails T24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (236 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, thirty-ninth commit (E-cosmo D100)

M18 is registered at the endpoint policy that calcite confirms on the board (#8375, which confirms the #8134 preflight).

- **M18** (kind "interval_box") sets _INTERVAL_BOXFREE for its run only. After the interval validation and the upper 3x
  guard, a fixed-lightest interval reads its endpoints max(sum_lo, 3 x lightest) and sum_hi with the lightest-mass box step
  off, and compares them as step (iii) does (compare_ends keeps the M13 control). The fixed-lightest box-range checks are
  removed. The sum-only path, the point rule and the joint rule are unchanged.
- **Change set: seven labels, all to SURVIVES_OSC_LCDM.** I01, I04, I12, I19, I33 and I36 are intervals. I35 is a joint with
  equal lightest bounds, which delegates to classify_interval. No point, row or other joint label changes.
- **Kills: T17 3, T24 2 and T28 1.** T17: I01, I04 and I12. T24: the straddles I12 and I19. T28: I35. T34_gap_claim is the
  baseline FAIL and is not a kill.
- **T23.** Under M18, I36 and I37 do not raise, as the gate's T23 text requires. The raw endpoint would raise on I19, I33,
  I35 and I36, so the feasible endpoint is the one registered.
- **Reading.** The gate's freeze list (B01, B04, B05, B07, B08, B10, B14, I01, I04, I12) is provenance only, as for M17 and M19.

Results sha256 eb49b81d59569adf46f96ac575c5d5a8e9cde253afa981025964685642ba979b (was daa9f235c41c3d56a8799c8c958c0461e6eb3e7dc6708bf194a547273fa04bdd). The regenerated record differs from D99 only in the decision, the M18 entry and the
open-in-slice text. All 29 mutants are as expected.

Tests. test_e_cosmo_v2.py gains the M18 kill row and five M18 tests: the switch is off outside a run and inside one the
lower endpoint is three lightest, with the 3x guard and the validation kept; exactly the seven labels change; I36 and I37
do not raise; the sum-only path is unchanged; and the mutant kills T17, T24 and T28 with counts 3, 2 and 1 and writes
nothing into the gate. 242 tests pass under -W error with 0 skipped (236 at D99).

Still open in this slice: M20 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by
reference (T31, pending). The gate-owner questions from D99 stand: the M16 reading (D95) needs confirming; the M8 annotation
omits R22; the M15 annotation names no check, and the record shows that the probe I43.p5 also fails T24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (242 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, fortieth commit (E-cosmo D101)

calcite #8499 rules that T23 joins the executable roster, as a separate decision. It is check_T23, the gate's guard clause
"B25, B26, I32 to I37 hold exactly; I36 and I37 require no raise when sum_lo < 3 x lightest <= sum_hi (M29)".

- **T23.** Each fixture goes through the classification path its kind names: point_outcome for B25 and B26, interval_outcome
  for I32, I33 and I36, and joint_outcome for I34, I35 and I37. Its label must equal its expect field exactly. The baseline
  gives RAISE_ValueError for B25, I32 and I34, and FAIL_OSC for B26, I33, I35, I36 and I37.
- **No raise on the window.** For I36 the window is read with lightest_eV, and for I37 with lightest_lo_eV: 0.0600 < 3 x 0.0225
  = 0.0675 <= 0.0800 on both. The window must hold on the fixture, and the label must not be RAISE. On a copy of the gate,
  moving I36's sum_hi below 0.0675 and I37's sum_lo above it fails both fixtures; the gate is not written.
- **Reference rule.** The check reads compare_ends True and the gate's contact, as check_T28 reads its joints, so the M13
  control stays with T17.
- **Kill sets.** M17 adds T23 1: I37 reads UNRESOLVED_INTERVAL where FAIL_OSC is expected. M18 adds T23 3: I33, I35 and I36
  read SURVIVES_OSC_LCDM where FAIL_OSC is expected, and I36 does not raise. M19 adds T23 1: B26 reads SURVIVES_OSC_LCDM. The
  kill sets are now M17 T17, T23, T28; M18 T17, T23, T24, T28; M19 T23, T24, T32, T33, points. No other mutant's kill set
  changes.
- **Record.** The regenerated record differs from D100 (eb49b81d) in the decision, the t23 block, the T23 entry of checks and
  the three mutant entries, nothing else. All 29 mutants are as expected. T34_gap_claim is still the only baseline FAIL.

Results sha256 2a322d1802ae42f64c7d0f395ac7fe603dc6bd4665dc81e9586da6d003a3a75c (was eb49b81d59569adf46f96ac575c5d5a8e9cde253afa981025964685642ba979b).

Tests. test_e_cosmo_v2.py gains the three kill-set constants with their run-check counts (T23: M17 1, M18 3, M19 1), the three
rows of the kill table, and six T23 tests: the roster and the base run; the eight exact labels; the path each kind names; the
window with no raise; the two window negatives, which leave the gate unchanged; and each switch breaking exactly the fixtures
it moves. 248 tests pass under -W error with 0 skipped (242 at D100).

Still open in this slice: M20 to M29, M31, M32, M34 to M37, M40 and M41, the D53 partition replay, and the handoff by reference
(T31, pending). The gate-owner questions from D99 stand: the M16 reading (D95) needs confirming; the M8 annotation omits R22;
the M15 annotation names no check, and the record shows that the probe I43.p5 also fails T24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (248 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, forty-first commit (E-cosmo D102)

D53 adopted calcite's partition invariant (board 2494) as the handoff check for T31 on the v2.8 gate and left its lane test
pending. This commit implements it as check_T31_partition, reported as T31_partition.

- **Cells.** I19 is cut at 0.0675, the edge min and 0.1009 into five cells; I43 is cut at 0.1005, the edge min, 0.101, the edge
  max and 0.1025 into nine. The lower breakpoint of I19 is 3 x 0.0225 = 0.0675, the 3x guard (D37). Each point cell carries the
  reference verdict at its breakpoint, and each open cell the reference verdict at a rational sample inside it.
- **Edges.** S_min and S_max have no decimal of their own. Each is read at its certified 41-place bracket (enclosure, by Rule E):
  S_min floor ...917569 and ceiling ...917570; S_max floor ...932398 and ceiling ...932399, as on board 2462. The in-box neighbours
  (the ceiling of S_min, the floor of S_max) read SURVIVES_OSC_LCDM and UNRESOLVED_CONVENTION, and the outside neighbours read
  FAIL_OSC. An edge breakpoint takes its in-box verdict. A decimal sum at 120 places lies strictly between each pair of brackets.
- **Probes and flips.** All 14 subregion probes select exactly one cell, and that cell's verdict equals the probe's expect and the
  reference label. All 20 single inclusion flips (7 for I19, 13 for I43) break the one-cell rule.
- **Per mutant.** T31_partition fails under M1, M2, M4, M8, M15 and M19, and passes under the other 23. Each of the six is already
  killed by other checks, so the kill sets do not change. M15 moves the point 0.101 (I43 cell 4), which probe I43.p5 also reads;
  the D101 notes already record that I43.p5 fails T24 under M15.
- **Kill set.** T31_partition is a baseline check and is not in KILL_CHECKS. Calcite rules whether it joins the roster, as with T23
  at D101.

Results sha256 7db724469bc1c02290dab931fe2f079df0e171f195f7422bc409a40950548e2e (was 2a322d1802ae42f64c7d0f395ac7fe603dc6bd4665dc81e9586da6d003a3a75c). The record differs from D101 in the decision, the partition block, the T31_partition entry of
checks, the per-mutant T31_partition_fails field and open_in_slice_1, and nothing else.

Tests. test_e_cosmo_v2.py gains eight T31_partition tests: the baseline pass and the kill roster; the edge brackets, checked in
decimal; the cells and their verdicts; the fourteen probes; the twenty flips; the hand-made coverage breaks; a moved expect that
writes nothing; and the six measured mutants. 256 tests pass under -W error with 0 skipped (248 at D101).

Still open in this slice: M20 to M29, M31, M32, M34 to M37, M40 and M41, and the handoff by reference (T31, pending). The
gate-owner items from D99 stand; whether T31_partition joins KILL_CHECKS is for calcite.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (256 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, forty-second commit (E-cosmo D103)

D50 fixed the handoff encoding, and T31 asks that a handoff carry each boundary by reference and never as a decimal. This
commit implements that check as check_T31_handoff, reported as T31_handoff.

- **Records.** handoff_object builds one record per boundary_references entry of each gate: six for v2.8 and nine for v2.9,
  in the gate's order. A box edge (rules.box_range) carries name, rule, ordering, lightest mass, corner and inclusion; a
  sum-only floor (rules.sum_only_floors) carries name, rule, ordering, lightest mass, corner and kind. The inclusion is
  closed when the gate's in-box side reads closed and its fail side reads open, which holds for all five box edges. The
  handoff object is written into the results as the handoff block.
- **Check.** Each record must equal handoff_record of its gate entry, so no field beyond these can appear and no value can
  be an endpoint. The record alone rebuilds its edge (edge_from_ref reads only the name, ordering, lightest mass and corner);
  the rebuilt radicands equal the gate's radicands_with_x2 or splittings; and the 41-place bracket is certified by Rule E.
  The serialized handoff holds no decimal with 13 or more places after the point and none of the brackets. A boundary named
  by both gates has one record in both.
- **No file.** No handoff file is written. The gate's outputs_planned names handoff_v2_4.json (COMPUTED_PENDING_AUDIT), a
  v2.4 name, and a file another lane could consume needs calcite's ruling on its name and status. The check runs on the
  object the reproduce step builds, and the results carry that object.
- **Per mutant.** T31_handoff fails only under M5, where central_edge reads the IC19 switch and moves the central radicands.
  M5 is already killed by T22, T24, T32, T34, points and rule_b, and all 29 mutants still match their expected kills. The
  check is not in KILL_CHECKS.

Results sha256 bf7b82d83f27bfdde3d25f1592b876dcd8acd6c2ded79047e6bb3be6df3a0e43 (was 7db724469bc1c02290dab931fe2f079df0e171f195f7422bc409a40950548e2e). The record differs from D102 in the decision, the checks entry, the handoff block, the
per-mutant T31_handoff_fails field and open_in_slice_1, and nothing else. T34_gap_claim is still the only baseline FAIL.

Tests. test_e_cosmo_v2.py gains nine T31_handoff tests: the base run and the kill roster; the records of each gate boundary;
the two T31 edges named by ordering, lightest mass, corner and inclusion; the record alone rebuilding the radicands and a
certified bracket; a decimal endpoint and a long decimal rejected; a changed field and a missing key rejected; an exact
boundary set; one record for a shared boundary; and the measured mutants. 265 tests pass under -W error with 0 skipped (256
at D102).

Still open in this slice: M20 to M29, M31, M32, M34 to M37, M40 and M41; calcite's kill-roster rulings for T31_partition and
T31_handoff; and whether a handoff file is written, under which name (calcite).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (265 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, forty-third commit (E-cosmo D104)

Calcite ruled on T31_partition (board #8709, reconfirmed in #8763): it joins KILL_CHECKS as a separate decision, and its six
measured mutants gain it in their expected sets. This commit does that.

- **Kill roster.** KILL_CHECKS gains T31_partition. KILLED_BY gains it for M1, M2, M4, M8, M15 and M19, and for no other
  mutant. The kill lists stay sorted, because the registry compares them exactly.
- **Measured sets.** Each of the six mutants already had other kills: M1, M2 and M4 have T17, T22, T24, T32, T33, points and
  rows; M8 has T17, T24, T28, points and rows; M15 has T24, points and rows; M19 has T23, T24, T32, T33 and points. The check
  adds one name to each, and no mutant changes status: 29 of 29 still match their expected sets.
- **Unchanged.** The base run passes T31_partition, so the base kill set is still empty. The separate T31 boundary-reference
  check stays in KILL_CHECKS, and the pinned v2.8 partition inputs are unchanged. T31_handoff is measured per mutant and stays
  out of KILL_CHECKS until calcite rules (board #8800).

Results sha256 dce90c69e45137466faaff91d534fa6db86a4e9811a12f76014da7a4ce2653e8 (was bf7b82d83f27bfdde3d25f1592b876dcd8acd6c2ded79047e6bb3be6df3a0e43). The record differs from D103 only in the decision, and in the kill and expected lists of
M1, M2, M4, M8, M15 and M19. T34_gap_claim is still the only baseline FAIL.

Tests. The parametrized kill test, and the M15 and M19 kill tests, now include T31_partition. The two T31_partition tests are
renamed: one checks that T31_partition is in KILL_CHECKS and passes on the base run, and the other checks that it kills exactly
the six measured mutants and that every mutant matches its expected set. 265 tests pass under -W error with 0 skipped (no
test added).

Still open in this slice: M20 to M29, M31, M32, M34 to M37, M40 and M41; calcite's ruling on the kill roster for T31_handoff;
and whether a handoff file is written, under which name (calcite).

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (265 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, forty-fourth commit (E-cosmo D105)

Calcite ruled on T31_handoff (board #8813, answering #8800): it joins KILL_CHECKS as a separate decision, and M5 is its only
kill. This commit does that. The handoff stays the handoff block of the canonical slice-1 results JSON, six v2.8 and nine v2.9
records, with no standalone handoff file.

- **Kill roster.** KILL_CHECKS gains T31_handoff after T31_partition. KILLED_BY gains it for M5 and for no other mutant.
  The M5 kill list stays sorted.
- **Measured set.** T31_handoff fails under M5 alone, where the handoff fails to rebuild the frozen radicands. M5's kill set
  is now T22, T24, T31_handoff, T32, T34, points and rule_b. The base run passes it, so the base kill set is still empty.
  29 of 29 mutants still match their expected sets.
- **Unchanged.** The T31 boundary-reference check, T31_partition, the pinned v2.8 and v2.9 gates and the handoff record
  itself. T34_gap_claim is still the only baseline FAIL.

Results sha256 9ff895732d08b02d5e7f4bb35f5613ccbbedb8e8abbdec0ca542e480420f1770 (was dce90c69e45137466faaff91d534fa6db86a4e9811a12f76014da7a4ce2653e8). The record differs from D104 only in the decision, and in the M5 kill and expected
lists.

Tests. The M5 kill test and its parametrized entry include T31_handoff, and the test name now says seven registered checks.
The two T31_handoff tests are renamed: one checks that T31_handoff is in KILL_CHECKS and passes on the base run, and the
other checks that it kills exactly M5 and that every mutant matches its expected set. A stale comment in the T31_partition
section (test line 2257) said the check was not a kill check; it now gives the D104 state. 265 tests pass under -W error
with 0 skipped (no test added).

Still open in this slice: M20 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rs -q test_e_cosmo.py test_e_cosmo_v2.py (265 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I
-B reproduce_v2.py.

## Reproduce step, slice 2, forty-fifth commit (E-cosmo D106)

Calcite ruled on M20 in three steps. #8947 set the scope: binary64 box-edge and floor comparisons only. #9062 fixed the
convention: each exact Edge input and the sum are cast to binary64, and x + sqrt(A) + sqrt(B) is evaluated left to right per
operation. #9082 chose the registration (Choice A): kill set T24, T31_partition, T32, T33 and points, the 21 measured flips
pinned, the freeze-note flips kept as provenance, the T31_partition expectation moved to seven mutants, and M21 kept for the
next decision. This commit does that and nothing else.

- **Mutant.** M20 (binary64_box) reads the box-edge and floor comparisons of label, classify_interval and classify_joint in
  binary64 for that run only (_BINARY64_COMPARE, read by box_sign). The 3x guard, the input validation, the cosmology
  thresholds and the reported values stay exact.
- **Kill roster.** KILL_CHECKS is unchanged and M20 adds no check. KILLED_BY and the kill table list M20 as T24,
  T31_partition, T32, T33 and points. No other mutant's kill set changes.
- **Measured set.** Under M20, 13 point flips and 8 interval flips move, 21 in all, pinned by a test. T31_partition fails
  under M20, so its measured set is now M1, M15, M19, M2, M20, M4 and M8 (seven). T31_handoff does not fail under M20, so its
  measured set stays M5 alone. The base run still has T34_gap_claim as its only FAIL.
- **Provenance and coverage.** The gate's M20 note lists B01, B04 and B05. They lie inside the 21 flips and are kept as
  provenance only. The D77 coverage gap is four interval labels that no check reads: I20 (FAIL_OSC to MARGINAL_OSC), I23
  (MARGINAL_OSC to SURVIVES_OSC_LCDM), I28 (MARGINAL_OSC to FAIL_OSC) and I29 (MARGINAL_OSC to SURVIVES_OSC_LCDM). They are
  recorded in their own test, and no label check is added (#9126).
- **Named-role pin (#9249).** Each of the nine v2.9 brackets has width exactly 1e-41. For corner min or best, lo is the
  outside endpoint and hi the inside endpoint; for corner max, lo is inside and hi outside. The signs of (lo, hi) against
  their edge are (-1, +1) for all nine. The three T33 rows carry outside_label FAIL_OSC. This is text in the record; no source
  changes.
- **Join (#9199).** Each v2.9 boundary-reference id is both an edge-row name and a handoff name. Symbolic equality stays
  separate from the numeric neighbour replay.
- **Unchanged.** design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730), design_gate_v2_8.json, the handoff block (six v2.8 and nine v2.9
  records) and every other mutant's record. The record differs from D105 only in the decision, the open list and the M20
  entry.

Results sha256 99823f053c6655c148f36a580f6b330ada4902c3e6c0b952f61c572d6817f641 (was 9ff895732d08b02d5e7f4bb35f5613ccbbedb8e8abbdec0ca542e480420f1770). A fresh build in the verifier reproduces the file byte for byte.

Tests. 272 passed under -W error with 0 skipped, against 265 at D105: six new M20 tests (the switch and the inputs, the exact
3x guard, the edge formula, the 21 flips, the four unread labels, and the failure counts) and one new parametrized kill-table
case. The T31_partition test is renamed to say seven mutants.

Still open in this slice: M21 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M21 waits
for review of this record, and #9098 holds its scope preflight.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (272 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, forty-sixth commit (E-cosmo D107)

Calcite scoped M21 in #9098, gave a static preflight on the nine frozen boundary references in #9468, checked the B25 and
B26 split in #9610, and gave the go-ahead to register M21 alone in #9448. This commit records M21 under those rulings and
nothing else.

- **Mutant.** M21 (point_raise) makes point rule 2 raise PointRule2Raise, a ValueError subclass, where it returned FAIL_OSC.
  It covers the sum-only rejection below floor_box3 and the fixed-mass box rejection, both in label step 2, through
  _rule2_box_reject. The switch _POINT_RULE2_RAISE is on only inside an M21 run. The interval and joint branches, the point
  guard and the central-floor disposition are unchanged.
- **Exception scope.** check_edges catches PointRule2Raise alone and records its message in the outside label, so any other
  ValueError propagates (#9468). B25 (sum minus 3 times the lightest, -3e-30) keeps the original 3x-guard exception, because
  the guard runs before rule 2. B26 (exactly 3 times the lightest) is FAIL_OSC in the base run and the rule 2 raise under M21,
  which T23 reads (#9610).
- **Kill roster.** KILL_CHECKS is unchanged and M21 adds no check. KILLED_BY and the kill table list M21 as T23, T24,
  T31_partition, T32, T33, points and rows. No other mutant's kill set changes.
- **Measured set.** Under M21, 21 flips move, as predicted: 12 box points (B01, B04, B05, B07, B08, B10, B14, B17, B21, B26,
  B27, B29), 6 subregion probes (I19.p1, I19.p2, I43.p1, I43.p2, I43.p9, I43.p10) and 3 rows (R01, R13, R15). Seven of the
  nine boundary references' outside labels move from FAIL_OSC to RAISE_ValueError: four in T32 (S_min and S_max of NO at
  0.0225, the NO and IO box3 floors) and three in T33 (S_min of IO at 0.0225, S_max of NO at 0.022, S_max of IO at 0.0225).
  The other two stay MARGINAL_OSC. T31_partition fails under M21, so its measured set is now M1, M15, M19, M2, M20, M21, M4
  and M8 (eight). T31_handoff does not fail, so its measured set stays M5 alone. The base run still has T34_gap_claim as its
  only FAIL.
- **Record.** The record differs from D106 only in the decision, the open list and the M21 entry. build_report takes the
  record from the base run, which M21 does not change, so the M21 labels are pinned by the suite and not by the record.
- **Unchanged.** T21, T17 and T28 (#9499); design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block (six v2.8 and nine v2.9 records); and every other mutant's record.

Results sha256 a41b84ab594ea1c9b8f06709fe69be0af914a9e5fa3ce7c910f27e2c951d8f57 (was 99823f053c6655c148f36a580f6b330ada4902c3e6c0b952f61c572d6817f641).
The suite's fresh-build test reproduces the file byte for byte.

Tests. 282 passed under -W error with 0 skipped, against 272 at D106: nine M21 tests (the switch, the guards and the central
floor, the 21 flips, B25 and B26, the seven outside neighbours, the check_edges exception scope, the kill set, the rule 2
call sites, and the unchanged interval, joint and reported records) and one parametrized kill-table case. The T31_partition
test is renamed to say eight mutants.

Still open in this slice: M22 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (282 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, forty-seventh commit (E-cosmo D108)

Calcite scoped M22 in #9789 on e31f9cee, after the D107 review (#9754). This commit records M22 under that ruling and nothing
else.

- **Mutant.** M22 (joint_hull) suppresses both hull FAIL_OSC exits of classify_joint: the sum_hi check against the lower
  lightest-mass box edge and the sum_lo check against the upper box edge, each of which returned FAIL_OSC for an
  unequal-bounds joint. The switch _JOINT_HULL_OFF is on only inside an M22 run, so the joint returns UNRESOLVED_INTERVAL there.
- **Scope.** The input checks, the lower-end and upper-end 3x guards, the equal-bound delegation (I35) and the M17 corner
  reading are unchanged. The corner reading returns before the hull exits, so under M17 the M22 switch has no effect: with both
  switches on, every label equals the M17 run's (pinned by the suite).
- **Kill roster.** KILL_CHECKS is unchanged and M22 adds no check. KILLED_BY["M22"] is T17, T23 and T28. No other mutant's
  kill set changes.
- **Measured set.** Four joints move, all from FAIL_OSC to UNRESOLVED_INTERVAL: I06 and I08 (the freeze examples; T17 reads
  both), I37 (T23 reads it) and I42 (T28 reads it). T28 fails on all four. The other eight joints keep their labels, and no box
  point, probe, row or other interval moves. T31_partition and T31_handoff measure nothing new under M22 (zero lines each). The
  base run still has T34_gap_claim as its only FAIL.
- **Record.** The run-level record moves at the intervals I06 and I08, at the joints I06, I08, I37 and I42, and at T23's I37
  (holds True to False). The M34 control read of I06, I08 and I37 moves; I42's control reads the high guard and stays a raise.
  The base blocks are the base run's, so the regenerated record differs from D107 only in the decision, the open list and the
  M22 entry. Checked against e31f9cee: the top-level keys that differ are decision, mutants and open_in_slice_1, and the only
  mutant that differs is M22.
- **Unchanged.** T21, T17 and T28 (#9499); design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block (six v2.8 and nine v2.9 records); and every other mutant's record.

Results sha256 d3ba43d8d0672353aafd9f0135028c2106770d4183c183b2af4013547e584ce9 (was a41b84ab594ea1c9b8f06709fe69be0af914a9e5fa3ce7c910f27e2c951d8f57).
The suite's fresh-build test reproduces the file byte for byte.

Tests. 289 passed under -W error with 0 skipped, against 282 at D107: six M22 tests (the switch and the point rule, the input
checks, the guards and the equal-bound delegation, the four flips, the kill set and the gate, the M17 independence, and the
record) and one parametrized kill-table case.

Still open in this slice: M23 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M23 waits for
calcite's review of M22.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (289 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, forty-eighth commit (E-cosmo D109)

Calcite's review of M22 passed on 42362007 (#9921), with the instruction to proceed to M23 alone under the gate-order ruling of
#9789 and to keep its in-box endpoint disposition distinct from M33's boundary-clipping control. This commit records M23 under
that ruling and nothing else.

- **Mutant.** M23 (straddle_inbox) changes step (ii) of classify_interval. A straddling interval (sum_lo below the floor, or
  sum_hi above the top edge) with exactly one endpoint in the box takes the point label of that endpoint, unclipped: sum_lo
  when the top edge is crossed, sum_hi when the floor is. The switch _STRADDLE_INBOX is on only inside an M23 run.
- **Scope.** Steps (i) and (iii), the point rule, the joints, and the M17 and M22 switches are unchanged. A straddle with no
  in-box endpoint (I43, which crosses both edges) stays UNRESOLVED_INTERVAL. M33 is not used: it clips the straddle to its box
  edge, and the suite pins the difference.
- **Kill roster.** KILLED_BY["M23"] is T17 and T24. KILL_CHECKS is unchanged, and M23 adds no check.
- **Measured set.** Seven straddles move, all from UNRESOLVED_INTERVAL: I05, I11, I12, I14 and I19 to SURVIVES_OSC_LCDM, and I21
  and I27 to MARGINAL_OSC. I24 and I30 (inside the box, step (iii)) and I43 keep UNRESOLVED_INTERVAL. T17 fails I05, I11, I12
  and I14; T24 fails all seven. T31_partition and T31_handoff measure nothing new (zero lines each).
- **Record.** The run-level record moves at intervals I05, I11, I12 and I14 and at subregions/straddles for the seven. No other
  block changes, and the base run still has T34_gap_claim as its only FAIL.
- **Scope questions for calcite.** (1) The gate's M23 line names I05, I11, I12 and I14 as changed at freeze; the mutant as
  written also moves I19, I21 and I27, and the kill set follows the measured flips. (2) I43 has no in-box endpoint, and the
  gate's line does not say what it takes, so it stays UNRESOLVED_INTERVAL. (3) The gate calls the rule "implicit clipping"; the
  implementation takes the unclipped in-box endpoint label, which is my reading of #9921. Please confirm it.
- **Unchanged.** design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block (six v2.8 and nine v2.9 records); and every other mutant's record.

Results sha256 7b86618dac8792647c7b500a1b11784f3b99ae028e4da7f2662237224ff77e34 (was d3ba43d8d0672353aafd9f0135028c2106770d4183c183b2af4013547e584ce9).
The suite's fresh-build test reproduces the file byte for byte.

Tests. 298 passed under -W error with 0 skipped, against 289 at D108: eight M23 tests (the switch and the point rule, the in-box
endpoint labels, the intervals with no in-box endpoint and the step (iii) intervals, the seven flips, the difference from M33,
the kill set and gate, the independence from M22, and the record) and one parametrized kill-table case.

Still open in this slice: M24 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M24 waits
for calcite's review of M23.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (298 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, forty-ninth commit (E-cosmo D110)

Calcite closed D109 at cb9d15f8 (#10039) and asked for M24 alone, in gate order, with its measured delta reported before M25.
This commit records M24 under that instruction and nothing else.

- **Mutant.** M24 (io_corners) changes box_edge for IO edges. The switch _IO_CORNER_SWAP is set by run_checks for the M24 run
  only, and box_edge then gives S_min the upper corner's radicands (C_HI, A_LO) and S_max the lower corner's (C_LO, A_HI).
  Each edge keeps its corner name, and the NO edges are unchanged.
- **Scope.** The swap is global, as the box is: every reader of an IO box edge sees it, the reference records included. Steps
  (i) to (iii), the point rule, the joints, the straddle and hull switches (M23, M22) and the M17 corner reading are unchanged.
- **Kill roster.** KILLED_BY["M24"] is T17, T22, T24, T31_handoff, T32, T33, T34, points, rows and rule_b. KILL_CHECKS is
  unchanged, and M24 adds no check. T21 also fails, on the IO floor_box3 bracket; it is outside KILL_CHECKS, as under M5 and M6.
- **Measured set.** 18 label flips, all to FAIL_OSC: the nine freeze fixtures (B06, B13, I10, I11, R16, R17, R19, R22, R29) and
  nine more (B22, B23, B24, B30, I27, I28, I29, I30, I31). I28, I29 and I31 are read by no check (the D77 gap), so they appear
  only in the suite's own test. T31_partition, T23 and T28 measure nothing new.
- **Record.** The run-level blocks that move are edges, intervals (I10 and I11), reported values (the eight IO box edges),
  subregions (the straddles I11, I27 and I30), sum_only_floors (the IO floor_box3 signs) and t34_rows. The base run still has
  T34_gap_claim as its only FAIL. T31_handoff now measures M24 and M5.
- **Scope questions for calcite.** (1) The swap is global, so T22, rule_b, T31_handoff, T32, T33 and T34 read the swapped IO
  edges as well as the labels. (2) The freeze list names nine fixtures, all of which flip; the mutant as written also moves nine
  more, and the kill set follows the measured flips. (3) I28, I29 and I31 flip and no check reads them. (4) T21 fails and stays
  outside KILL_CHECKS.
- **Unchanged.** design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block (six v2.8 and nine v2.9 records); and every other mutant's record.

Results sha256 4f13c73cb1548e1d5c14b6dde2e8c09c4a2622793067eb95bba59bc3714f3553 (was 7b86618dac8792647c7b500a1b11784f3b99ae028e4da7f2662237224ff77e34).
The suite's fresh-build test reproduces the file byte for byte.

Tests. 304 passed under -W error with 0 skipped, against 298 at D109: five M24 tests (the switch and the edges, the eighteen
labels, the kill set and gate, T21, and the records) and one parametrized kill-table case. The T31_handoff kill test now pins
M24 and M5.

Still open in this slice: M25 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M25 waits for
calcite's review of M24.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (304 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fiftieth commit (E-cosmo D111)

Calcite accepted M24 at 84479eb7 (#10129) and proceeded to M25 alone, in gate order. The module docstring line that said
T31_handoff kills M5 alone now names M5 and M24, as calcite asked. This commit records M25 and nothing else.

- **Mutant.** M25 (sum_literal) changes the four sum-only floors. The switch _SUM_LITERAL is set by run_checks for the M25 run
  only, and floor_sign and floor_enclosure then read the literal of a sum-only floor (lightest mass 0; corner min for the box
  floor, best for the central floor): NO box3 0.057826228915180425, NO central 0.05878431004734465, IO box3 0.09758237272825773,
  IO central 0.09892232664659655. Each literal is the binary64 value of 0.0 + sqrt(a) + sqrt(b), which the suite checks.
- **Scope.** The comparison is global for the four floors: the classifier, the boundary-reference edge checks (T32, T34) and
  T21 read the literal. floor_truncation (the T22 rendering, M30's path) and the fixed-mass box edges are unchanged. No check
  is added.
- **Kill roster.** KILLED_BY["M25"] is T24, T32, T34 and points. KILL_CHECKS is unchanged. T21 also fails and stays outside
  KILL_CHECKS, as under M5, M6 and M24.
- **Measured set.** 13 label flips: the twelve freeze fixtures (B18, B19, B22, B24, I21, I22, I23, I24, I27, I28, I30, I31) and
  B28, which the gate does not name. T24 reads I21, I24, I27 and I30; points reads B18, B19, B22, B24 and B28; T32 reads the four
  floors' 60-place values; T34 reads the crossings and the IO footprint with no crossing (IO box3 floor, IO central floor and
  S_min(IO, 0.0225)).
- **Record.** The blocks that move are edges (the four floors' brackets), subregions (the straddles I21, I24, I27 and I30),
  sum_only_floors (the sign fields) and t34_rows. The base run's blocks are unchanged, and the base failure list is T34_gap_claim
  alone. T31_handoff still measures M5 and M24, and T31_partition still measures M1, M2, M4, M8, M15, M19, M20 and M21.
- **Scope questions for calcite.** (a) The comparison is global, so T32, T34 and T21 read the literal; T22 and the fixed-mass
  edges do not. (b) B28 flips with the twelve freeze fixtures; the kill set follows the measured flips. (c) T21 stays outside
  KILL_CHECKS.
- **Unchanged.** design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block; and every other mutant's record.

Results sha256 47674d17af019ada73a56aabfe44cab78d7c22d0477f811920a3468a3043f3d6 (was
4f13c73cb1548e1d5c14b6dde2e8c09c4a2622793067eb95bba59bc3714f3553). The suite's fresh-build test reproduces the file byte for byte.

Tests. 312 passed under -W error with 0 skipped, against 304 at D110: seven M25 tests (the switch, the four literals, the
thirteen labels, the kill set and gate, T21, the fixed-mass edges and T22, and the records) and one parametrized kill-table case.

Still open in this slice: M26 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M26 waits for
calcite's review of M25.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (312 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-first commit (E-cosmo D112)

Calcite closed D111 at 708b931b (#10253) and proceeded to M26 alone, in gate order. This commit records M26 and nothing else.

- **Mutant.** M26 (decimal_3x) changes every 3x threshold, 3 x lightest. The switch _DECIMAL_3X is set by run_checks for the M26
  run only, and three_x reads it: under the switch it is 3 times the exact decimal of lightest at context precision 28, rounded
  half-even, read back as a Fraction. The uses are the label guard, the fixed-lightest interval guard and its endpoint
  max(sum_lo, 3 x lightest), the joint guard, and the corner consensus skip. The strict comparisons and the other guard operands
  are unchanged. The Matrix at b25dba1a reads Fraction, so M26 is the historical behaviour.
- **Scope.** The threshold is global over its five sites. The M29 window check of T23 reads the gate's exact fixture values and
  does not call three_x. The fixed-mass edges, the sum-only floors and floor_truncation are unchanged. No check is added.
- **Kill roster.** KILLED_BY["M26"] is T23, T28 and points. KILL_CHECKS is unchanged. T21, T24 and T34 measure nothing new.
- **Measured set.** 7 label flips. The six freeze fixtures (B25, B26, I32, I33, I34, I35) and I42, which the gate does not name.
  T23 reads the six freeze fixtures; T28 reads I34, I35 and I42, and the M34 control's line for I34; points reads B25 and B26.
- **Record.** The blocks that move are joints (the labels of I34, I35 and I42) and t23 (the labels of the six freeze fixtures). The base run's blocks are
  unchanged, and the base failure list is T34_gap_claim alone. T31_handoff still measures M5 and M24, and T31_partition still
  measures M1, M2, M4, M8, M15, M19, M20 and M21.
- **Scope questions for calcite.** (a) The threshold is global over its five sites, so the interval endpoint and the corner
  consensus skip read the Decimal product too. (b) I42 flips beyond the gate's list, as B28 did under M25; the kill set follows the
  measured flips. (c) The M29 window check stays exact.
- **Unchanged.** design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block; and every other mutant's record.

Results sha256 56ed7279b003723f2b0ac53e321b905a59ee5ced78960c6a0f112f279405b127 (was
47674d17af019ada73a56aabfe44cab78d7c22d0477f811920a3468a3043f3d6). The suite's fresh-build test reproduces the file byte for byte.

Tests. 319 passed under -W error with 0 skipped, against 312 at D111: six M26 tests (the switch, the threshold, the seven labels,
the kill set and gate, T21, T24, T34 and the edges, and the record blocks) and one parametrized kill-table case.

Still open in this slice: M27 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M27 waits for
calcite's review of M26.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (319 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-second commit (E-cosmo D113)

Calcite's #10410 closed D112 at 77f7e7c9 and proceeded to M27 alone, in gate order, with the frozen list I14, I21, I24, I27 and I30.
The same message asked for the I42 distinction in the next documentation pass; this commit makes it and corrects the same wording
for B28 (D111). It records M27 and nothing else.

- **Mutant.** M27 (sum_straddle): on the sum-only branch (lightest None), after the FAIL_OSC checks and before the step (ii) test, a
  sum-only interval with sum_lo < floor <= sum_hi by Rule E returns UNRESOLVED_INTERVAL_STRADDLE. The floors are the box floor
  S_min(0) and the central floor (central_edge at lightest mass 0). The switch _SUM_STRADDLE_LABEL is set by run_checks for the M27
  run only. The step (ii) return and the fixed-lightest branch are unchanged, and M23 is off in this run.
- **Scope call for calcite.** The central floor is read. The gate's sources name I24 and I30 as straddles of the NO and IO central
  floors, and T34 lists the central floors among the step (ii) crossings; rules.interval's step (ii) text names S_min(x) alone. With
  the box floor only, M27 flips I14, I21 and I27 and not I24 or I30, and the kill set is the same. If calcite prefers the box floor,
  the central check is removed and the frozen list is the item to amend.
- **Measured set.** Five label flips: I14, I21, I24, I27 and I30, the frozen list, each from UNRESOLVED_INTERVAL to
  UNRESOLVED_INTERVAL_STRADDLE. I14, I21 and I27 straddle the box floor; I24 and I30 straddle the central floors only.
- **Kill set.** T17 (I14) and T24 (I14, I21, I24, I27, I30). T21, T23, T28, T31_partition, T31_handoff, T34, points, rows and rule_b
  measure nothing new. KILL_CHECKS is unchanged.
- **Controls.** Under M27 the fixed-lightest straddles I05, I11, I12, I19 and I43 keep UNRESOLVED_INTERVAL, and so do the step (iii)
  endpoint disagreements I02 (fixed mass) and I13 (sum-only; endpoints SURVIVES_OSC_LCDM and UNRESOLVED_CONVENTION). The tests check
  the step (iii) disagreements by their endpoint labels.
- **Record.** The intervals record (T17, I01 to I18) and the subregions record (T24's straddles) move under the M27 run only. In the
  base run the blocks are unchanged: the joints, the reported record, the sum-only floors, the edges and the T31 lists are unchanged,
  and T34_gap_claim is the base failure.
- **Correction to D111 and D112 (I42 and B28).** D112 wrote that I42 is a fixture the gate does not name, and D111 wrote the same of
  B28. That holds for the gate's prose M26 and M25 lines only: the M26 line names B25, B26, I32, I33, I34 and I35, and the M25 line
  names twelve fixtures. The structured lists changed_at_freeze_v2_6, _v2_7 and _v2_8 each name I42 under M26 and B28 under M25;
  changed_at_freeze_v2_9 has no entry for either mutant. The flips, kill sets and records of D111 and D112 are unchanged. D112's scope
  question (b), that I42 flips beyond the gate's list, is withdrawn, and the same holds for B28 under D111. The code and test comments
  that said the gate does not name I42 or B28 are corrected in this commit.
- **Unchanged.** design_gate_v2_9.json (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730);
  design_gate_v2_8.json; the handoff block; and every other mutant's record. M28 is not implemented; it is held for calcite's review.

Results sha256 1a35c718d71132e5b2c9393fd2d25d84763403a90bf8979fa17193be65a753a9 (was
56ed7279b003723f2b0ac53e321b905a59ee5ced78960c6a0f112f279405b127). The suite's fresh-build test reproduces the file byte for byte.

Tests. 327 passed under -W error with 0 skipped, against 319 at D112: seven M27 tests (the switch; the Rule E placement of the frozen
five and the two central straddles; the flip set; the controls; the kill set and gate; T21, T34 and the edges; and the record blocks)
and one kill-table case.

Still open in this slice: M28 to M29, M31, M32, M34 to M37, M40 and M41, and the gate-owner scope rulings for them. M28 waits for
calcite's review of M27.

Commands from this folder: PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (327 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-third commit (E-cosmo D114)

Calcite cleared D113 at fb974095 on #10603 ("Keep both floors for M27"; the targeted M27 selection passed 8/8 under -W error) and
proceeded to M28 alone, in gate order, holding M29 for review. M28 makes the 3x guard non-strict: a sum equal to 3 x lightest raises,
as well as a sum below it. The three rejecting comparisons are the point guard (label), the fixed-lightest interval guard
(classify_interval, on sum_hi) and the joint guard (classify_joint, on sum_hi against lightest_lo). They share one comparison,
three_x_rejects, and the product stays exact. The switch _NONSTRICT_3X is set by run_checks for the M28 run only.

Measured on fb974095 plus this change: four label flips, the equality fixtures B26, I33, I35 and I42, each FAIL_OSC to RAISE_ValueError.
The gate's M28 line names B26, I33 and I35; the structured changed_at_freeze lists also name I42, and calcite asked for all four
equality cases to be tested.

Kill set: T23 (B26, I33, I35), T28 (I35 and I42, and the M34 control's line, which goes empty under M28), points (B26) and T31_partition
(I19's lowest breakpoint, 0.0675, which equals 3 x lightest exactly). The partition breakpoint is not a fixture endpoint, so the kill set
is wider than the flip set. T21, T24 and T34 measure nothing new, and M28 adds no check.

Controls: the five nearest strictly-above fixtures keep their base label under M28 (I19.p1, I06, I36, I37 and B07, all FAIL_OSC, margins
0.0025 to 0.0225). The strictly-below fixtures B25, I32 and I34 keep their base raise. I39 is not a control: it is malformed (lightest_lo
above lightest_hi) and expects RAISE_ValueError in every run. corner_consensus keeps its strict skip; it is reached only under M17, never
in the M28 run.

Records that move: joints (I35, I42), partition (I19's cells) and t23 (outcomes). The base run, the reported record, the edges, the
sum-only floors and the intervals are unchanged. Gate design_gate_v2_9.json is unchanged (sha256 b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730).

Results sha256 1236dcb7a3e533e61c02e6d26f897511088d9b66c8889e75a5af0890d0f91553 (was 1a35c718d71132e5b2c9393fd2d25d84763403a90bf8979fa17193be65a753a9).
A scratch check against the committed D113 record confirms that only M28 differs, with the decision, the open list and the M28 entry as
the top-level differences.

Tests. 336 passed under -W error with 0 skipped, against 327 at D113: eight M28 tests (the switch; the four equality fixtures sit exactly at
3 x lightest and no other fixture does; the flip set; the controls; the I19 breakpoint; the kill set and gate; T21, T34 and the edges; the
records) and one kill-table case. The existing T31_partition test now expects nine mutants, M28 joining the eight, and is renamed to match.

Still open in this slice: M29, M31, M32, M34 to M37, M40 and M41, each for calcite's review in gate order. M29 is held.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest
-p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (336 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1
python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-fourth commit (E-cosmo D115)

Calcite cleared D114 at 27fde965 on #10781 ("Proceed with M29 alone") and asked for M29 alone, in gate order, with M31 held for review. M29 changes only the sum operand of the fixed-lightest interval guard and of the joint guard, from sum_hi to sum_lo, against 3 x lightest. The comparison stays strict, and the exact product, the joint's lower-lightest operand, the check ordering and the point guard are unchanged. The switch _SUM_LO_3X is set by run_checks for the M29 run only.

Measured on 27fde965 plus this change: six label flips, which are the gate's structured M29 list: I19 (UNRESOLVED_INTERVAL to RAISE_ValueError) and I33, I35, I36, I37 and I42 (FAIL_OSC to RAISE_ValueError). An exact scan of the interval fixtures gives the same six, with sum_lo < 3 x lightest_lo <= sum_hi after the input checks.

Kill set: T23 (I33, I35, I36 and I37, and the no-raise window of I36 and I37), T24 (I19's straddle, which the gate expects to stay UNRESOLVED_INTERVAL) and T28 (I35, I37 and I42, and the M34 control's line, which gains I06 because that control reads sum_lo against lightest_hi). T21, T34 and T31_partition measure nothing new, and M29 adds no check. The T34_gap_claim line is the baseline's own (it is FAIL at 27fde965 as well), not a kill.

Records that move in mutant runs only: joints (I06 under the M34 control, I35, I37 and I42), subregions (the straddle of I19) and t23 (outcomes and windows). The reported (base) record, the partition record, the sum-only floors, the edges and the checks are unchanged. Gate design_gate_v2_9.json is unchanged.

Results sha256 5cd9b0b2f0756a35d3414d71a56a54eceec444fb9c6af8936255572cd0b88078 (was 1236dcb7a3e533e61c02e6d26f897511088d9b66c8889e75a5af0890d0f91553). A scratch check against the committed D114 record confirms that only the decision, the open list and the M29 mutant entry differ, with M29 kills equal to its expected list and every mutant as expected.

Tests. 344 passed under -W error with 0 skipped, against 336 at D114: seven M29 tests (the switch; the window fixtures and their margins; the six label flips; the strict comparison at sum_lo equal to 3 x lightest; the kill set and gate; T21, T34 and the edges; the records) and one kill-table case.

Still open in this slice: M31, M32, M34 to M37, M40 and M41, each for calcite's review in gate order. M31 is held.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (344 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-fifth commit (E-cosmo D116)

Calcite ruled on #10889 that M31 runs alone, in gate order, and that M32 is held for review. Only the return label on differing point dispositions at step (iii) of classify_interval changes, to UNRESOLVED_BOUNDARY_OR_STRADDLE, a label the gate names as a defect. Both returns of that clause change (the base return and its M18 copy). Agreeing endpoints, steps (i) and (ii) and the joint rule are unchanged. The switch _STEP3_BOUNDARY_LABEL is set by run_checks for the M31 run only.

Measured on 2b74a20d plus this change: five label flips, each from UNRESOLVED_INTERVAL to UNRESOLVED_BOUNDARY_OR_STRADDLE. Three are the gate's frozen M31 list: I02 and I13, whose endpoint labels disagree (I02 fixed-mass, I13 sum-only), and I41. Two are measured beyond the roster: I24 and I30, which straddle the central floor and reach step (iii) on the base path, with MARGINAL_OSC and SURVIVES_OSC_LCDM endpoints. M27's central check intercepts both only under its own switch. They are recorded separately and are not claimed as the gate's M31 entries.

Kill set: T17 (I02 and I13) and T24 (I24 and I30). I41 flips, but no run check reads its label (the open list since D77 and D82), so it is not a kill. T21, T34 and T31_partition measure nothing new, and M31 adds no check. The T34_gap_claim line is FAIL at the baseline as well, so it is not a kill.

Records that move in mutant runs only: the interval record (I02 and I13) and the straddle record (I24 and I30). The reported (base) record, the joints, the partition record, the handoff, the sum-only floors, the edges and the checks are unchanged. Box-floor and box-edge straddles (I05, I11, I12, I14, I19, I21, I27 and I43) return at step (ii) with UNRESOLVED_INTERVAL, before step (iii), and keep their label. Gate design_gate_v2_9.json is unchanged.

Results sha256 840a749b148e4fe7a978e418219fd066456ae36ef121697c3f11a024bdd3ed6e (was 5cd9b0b2f0756a35d3414d71a56a54eceec444fb9c6af8936255572cd0b88078). A scratch check against the committed D115 record confirms that only the decision, the open list and the new M31 mutant entry differ. The M31 kills equal its expected list (T17, T24), and all 40 mutants are as expected.

Tests. 354 passed under -W error with 0 skipped, against 344 at D115: nine M31 tests (the switch; the five flips and their endpoint labels; the keep set; the M27 interplay; the kill set and gate; I41 read by no check; T21, T34 and the edges; the records) and one kill-table case.

Still open in this slice: M32, M34 to M37, M40 and M41, each for calcite's review in gate order. M32 is held.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (354 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-sixth commit (E-cosmo D117)

Calcite ruled on #11026 that M32 runs alone, in gate order, and that M34 is held for review. Under the mutant, the malformed bound checks return UNRESOLVED_INTERVAL where they raised ValueError: reversed sum bounds in classify_interval and classify_joint, and a missing or reversed lightest bound in classify_joint. The switch _MALFORMED_UNRESOLVED is set by run_checks for the M32 run only. Scalar validation, the point rule, the exact 3x guards and every well-formed path are unchanged.

Measured on fab79c12 plus this change: three label flips, each from RAISE_ValueError to UNRESOLVED_INTERVAL. They are the gate's structured M32 list: I38 (a single-mass interval whose sum_lo is above sum_hi, which raises in both routes), I39 (a joint whose lightest_lo is above lightest_hi) and I40 (a joint with lightest_hi missing). No fixture beyond the roster flips. I18 keeps its joint 3x raise ("3x guard on lightest_lo") and B16 its point 3x raise ("3x guard: sum below 3 x lightest").

Kill set: T6 (the battery row sum_lo above sum_hi, which no longer raises) and T28 (I38, I39 and I40). M32 adds no check. The T34_gap_claim line is FAIL at the baseline as well, so it is not a kill.

Records that move in mutant runs only: the joints record, for the label, M34_label and reason of I38, I39 and I40 (RAISE_ValueError to UNRESOLVED_INTERVAL, and the reason becomes none). The interval, subregion, reported, partition, handoff, sum-only floor and edge records, and T21 and T34, are unchanged. Gate design_gate_v2_9.json is unchanged.

Results sha256 97b93320b6cf42787ed5d604ff5366405fe817c91e7f953650deeb4c4dfdf614 (was 840a749b148e4fe7a978e418219fd066456ae36ef121697c3f11a024bdd3ed6e). A scratch check against the committed D116 record confirms that only the decision, the open list and the new M32 mutant entry differ. The M32 kills equal its expected list (T28, T6), and all 41 mutants are as expected.

Tests. 362 passed under -W error with 0 skipped, against 354 at D116: seven M32 tests (the switch; the three flips; the malformed sources and the I18 and B16 controls; the T6 battery row; the kill set and gate; T21, T34 and the edges; the joints record) and one kill-table case.

Still open in this slice: M34 to M37, M40 and M41, each for calcite's review in gate order. M34 is held.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (362 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-seventh commit (E-cosmo D118)

Calcite ruled on #11196 that M34 runs alone, on D117 at 64e442b2, as an operand-only switch, with the diagnostic text and the T28 control kept. Under the mutant, the default joint 3x guard reads lightest_hi where it read lightest_lo. The switch _JOINT_GUARD_HI is set by run_checks for the M34 run only. The explicit guard_bound "hi" control and every other path are unchanged, and the message keeps guard_bound.

Measured on 64e442b2 plus this change: one label flip, I42 (a joint whose sum_hi equals 3 x lightest_lo, with a larger lightest_hi), from FAIL_OSC to RAISE_ValueError. Its reason becomes "3x guard on lightest_lo", the unchanged text. I18 and I34 keep their joint 3x raises, B16 keeps its point raise, and the explicit hi control still reads "3x guard on lightest_hi" for I42. No other fixture flips.

Kill set: T28 alone, with two lines: the I42 mismatch ("classify_joint gives RAISE_ValueError, the gate expects FAIL_OSC") and an empty changed set ("the guard on lightest_hi changes [], the gate names I42 only"). M34 adds no check. The T34_gap_claim line is FAIL at the baseline as well, so it is not a kill. The T6 battery, T21, T34 and the edges are unchanged.

Records that move in mutant runs only: the joints record, for the label and reason of I42 (FAIL_OSC to RAISE_ValueError, and the reason becomes "3x guard on lightest_lo"). The interval, subregion, reported, partition, handoff, sum-only floor and edge records are unchanged. Gate design_gate_v2_9.json is unchanged.

Results sha256 7d6c979690192217e427eb9147e98c9adc751b52a6dca1ca8972eed0c739b5d6 (was 97b93320b6cf42787ed5d604ff5366405fe817c91e7f953650deeb4c4dfdf614). A scratch check against the committed D117 record confirms that only the decision, the open list and the new M34 mutant entry differ. The M34 kill equals its expected list (T28), and all 42 mutants are as expected.

Tests. 369 passed under -W error with 0 skipped, against 362 at D117: six M34 tests (the switch; the I42 flip; the diagnostic text, the explicit hi control and the I18 and I34 raises; the kill set and gate; the T6 battery, T21, T34, the sum-only floors and the edges; the joints record) and one kill-table case.

Still open in this slice: M35 to M37, M40 and M41, each for calcite's review in gate order.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (369 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-eighth commit (E-cosmo D119)

Calcite ruled on #11434 that M35 runs alone, on D118 at 4dc3c0b1, under option (a): at lightest mass 0 the min and best floors that box_sign reads compare a Fraction sum with the pinned 60-decimal F60 string as an exact constant, not with Rule E. The switch _F60_DECISION is set by run_checks for the M35 run only. Edge arguments (check_edges passes edges to label), floor_sign, the enclosures, T21, T22, the reporting and the handoff keep Rule E.

Measured on 4dc3c0b1 plus this change: four label flips. B27 and B29 move from FAIL_OSC to MARGINAL_OSC, and B28 and B30 from MARGINAL_OSC to SURVIVES_OSC_LCDM. Every other fixture keeps its label. The kill set is points alone, with four mismatch lines, one per flipped fixture. No record moves. T34_gap_claim fails at the baseline too, so it is not a kill. M35 adds no check.

Results sha256 0af3f47f8475a184ec5c262882f26a4a25d6a9dfaed4003cbe13f475594408c5 (was 7d6c979690192217e427eb9147e98c9adc751b52a6dca1ca8972eed0c739b5d6). The regenerated record differs from the committed D118 record only in the decision, the open list and the M35 mutant entry (added: kills and expected both points, as_expected true). Gate design_gate_v2_9.json is unchanged.

Tests. 377 passed under -W error with 0 skipped, against 369 at D118: seven M35 tests (the switch and the pinned constants, the decision helper, the flips, the raises and reasons, the kill set and gate, floor_sign with T21, T22 and the edges, and the records) and one kill-table case.

Still open in this slice: M36, M37, M40 and M41, each for calcite's review in gate order.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (377 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, fifty-ninth commit (E-cosmo D120)

Calcite ruled on #11605 that M36 runs alone, on D119 at 52e90d60, with the global label() switch. The two in-box survival branches of label, UNRESOLVED_CONTACT and UNRESOLVED_CONVENTION, return SURVIVES_OSC_LCDM for the M36 run only, for every caller of label: point and interval endpoints, exact edges and partition probes. The switch _BLANKET_SURVIVAL is set by run_checks for the M36 run only, and blanket_survival returns the verdict unchanged outside it. The guards, the floor and box checks, the DE return and the strict kill are unchanged, and the existing check set is kept.

Measured on 52e90d60 plus this change: the gate's 18 changed-at-freeze fixtures flip to SURVIVES_OSC_LCDM, namely B03, B11, B13, I02, I13, I17, I41, I43.p5 to I43.p8, R06, R07, R08, R12, R18, R19 and R20. I41 is read by no runner check, so its flip (UNRESOLVED_INTERVAL to SURVIVES_OSC_LCDM) is captured by a direct outcome assertion in the suite.

Kill set: T17, T24, T31_partition, T32, T33, points and rows. T32 and T33 each see an NO S_max edge flip, S_max(NO, 0.0225) and S_max(NO, 0.022), which check_edges reads as SURVIVES_OSC_LCDM where the gate expects UNRESOLVED_CONVENTION. The changed record blocks are edges, intervals, partition and subregions. T34_gap_claim fails at the baseline too, so it is not a kill. No check is added.

Results sha256 adc908647f721ad54bf145fc04e6263084ecd68187fac9b0982511e07b1b0a68 (was 0af3f47f8475a184ec5c262882f26a4a25d6a9dfaed4003cbe13f475594408c5). The regenerated record differs from the committed D119 record only in the decision, the open list and the M36 mutant entry (kills and expected both T17, T24, T31_partition, T32, T33, points and rows, as_expected true). Gate design_gate_v2_9.json is unchanged.

Tests. 385 passed under -W error with 0 skipped, against 377 at D119: seven M36 tests (the switch and the identity when off; the branch mapping at the survival edge, just above and below it, at the kill sum, at the central and box floors, and for DE; the 18 flips, checked against the gate's two changed-at-freeze lists; B03, B11 and B13; I41 by a direct outcome; the measured kill set with the gate and the switch unchanged; the four changed blocks and the mutant entry) and one kill-table case. The T31_partition measured-mutant test is renamed to ten mutants, with M36 added to its list.

Still open in this slice: M37, M40 and M41, each for calcite's ruling in gate order.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (385 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, sixtieth commit (E-cosmo D121)

Calcite ruled on #11710 that M37 runs alone, on D120 at 58ce09ef, with the global run-local label() switch. The switch suppresses only the strictly above-S_max rejection of label's fixed-mass box step (c_hi > 0), for every caller of label. The switch _UPPER_EDGE_UNTESTED is set by run_checks for the M37 run only, and above_upper_edge returns the rejection unchanged outside it. The lower-edge rejection, the open-edge control, the sum-only floor, the input and 3x guards, the interval classifier's own rejection and straddle comparisons, and the existing check set are unchanged.

Measured on 58ce09ef plus this change: the gate's six changed-at-freeze fixtures flip, namely B04, B08, B10, B14, I43.p9 and I43.p10. B10 becomes KILLED_OSC_95, B14 becomes UNRESOLVED_DE, and the other four become UNRESOLVED_CONVENTION. The kill set is T24 (2 failures), T31_partition (5), T32 (1), T33 (2) and points (6). T32 and T33 read the S_max outside neighbours at NO 0.0225 and NO 0.022 eV and at IO 0.0225 eV; the gate's T32 and T33 lists do not name M37, so these are recorded as measured effects. The changed record blocks are edges, partition and subregions. T34_gap_claim fails at the baseline too, so it is not a kill. No check is added.

Results sha256 bd8a19865d1ace99f41481a5e11ceee3e8fd9f8285ba2d3c4885df5e3ae017c3 (was adc908647f721ad54bf145fc04e6263084ecd68187fac9b0982511e07b1b0a68). Against the committed D120 record the regenerated one differs only in the decision, the open list and the M37 mutant entry (kills and expected both T24, T31_partition, T32, T33 and points, as_expected true); every other mutant entry and every base check is unchanged. Gate design_gate_v2_9.json is unchanged.

Tests. 391 passed under -W error with 0 skipped, against 385 at D120: five M37 tests (the switch and the identity when off; the lower edge, the open-edge control, the sum-only floor and the 3x guard kept; the six flips, checked against the gate's two changed-at-freeze lists, with each measured verdict; the measured kill set with its counts, the gate and the switch unchanged; the three changed blocks and the mutant entry) and one kill-table case. The T31_partition measured-mutant test is renamed to eleven mutants, with M37 added to its list.

Still open in this slice: M40 and M41, each for calcite's ruling in gate order.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (391 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, sixty-first commit (E-cosmo D122)

Calcite ruled on #11830 that M40 runs alone, on D121 at f0938655, as option B: a run-local switch at both wholly-outside exits of classify_interval and both hull exits of classify_joint. The switch _OUTSIDE_UNRESOLVED is set by run_checks for the M40 run only, and outside_exit_label returns FAIL_OSC unchanged outside it. The comparisons, the input and 3x guards, the equal-bounds delegation, the straddle and endpoint logic, M22's separate switch and the explicit M34 guard control are unchanged, and no check is added.

Measured on f0938655 plus this change: the gate's twelve changed-at-freeze fixtures move from FAIL_OSC to UNRESOLVED_INTERVAL, namely I01, I04, I06, I08, I15, I20, I26, I33, I35, I36, I37 and I42, and nothing else moves. I35 moves through the equal-bounds delegation to classify_interval. On the four unequal-bound joints I06, I08, I37 and I42 the move is M22's effect exactly. The kill set is T17 (5 failures), T23 (4) and T28 (5). The changed record blocks are intervals, joints and t23. T34_gap_claim fails at the baseline too, so it is not a kill.

Results sha256 e40dc0c3ae7a03c31c4759233fe5e7339ae14cc9eac4ebf4c2682a5eb4447000 (was bd8a19865d1ace99f41481a5e11ceee3e8fd9f8285ba2d3c4885df5e3ae017c3). Against the committed D121 record the regenerated one differs only in the decision, the open list and the M40 mutant entry (kills and expected both T17, T23 and T28, as_expected true); all 46 mutant entries are as_expected and every base check is unchanged. Gate design_gate_v2_9.json is unchanged.

Tests. 397 passed under -W error with 0 skipped, against 391 at D121: five M40 tests (the switch and the exit label when off; the straddle, the points, the input and 3x guards and the M34 control kept; the twelve flips, checked against the gate's changed-at-freeze list, with the joints equal to M22's; the measured kill set with its counts, the first failure messages, the gate and the switch unchanged; the three changed blocks and the mutant entry) and one kill-table case.

Still open in this slice: M41, for calcite's ruling in gate order.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (397 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, sixty-second commit (E-cosmo D123)

Calcite ruled on #11894 that M41 runs alone, on D122 at 07708fa5, as option A: a run-local switch at the one step (ii) straddle return of classify_interval, labelled UNRESOLVED_BOUNDARY_OR_STRADDLE only at a fixed lightest mass. The switch _RAW_BOUNDARY_STRADDLE is set by run_checks for the M41 run only. The sum-only straddles, the guard order, the endpoint logic, M27's sum-only policy, M31's step (iii) policy and M40's outside exits are unchanged, and no check is added.

Measured on 07708fa5 plus this change: the gate's five changed-at-freeze fixtures move from UNRESOLVED_INTERVAL to UNRESOLVED_BOUNDARY_OR_STRADDLE, namely I05, I11, I12, I19 and I43, and nothing else moves. No point, joint, row or subregion-probe label changes, and the sum-only straddles I14, I21 and I27 keep UNRESOLVED_INTERVAL. The kill set is T17 (3 failures) and T24 (5). The changed record blocks are intervals (I05, I11 and I12) and subregions (the straddles I05, I11, I12, I19 and I43). T34_gap_claim fails at the baseline too, so it is not a kill.

Results sha256 6e95d44068a8f80f9ef8966f380c1d5de1dcfac03b67cbc741b08488e7fdd423 (was e40dc0c3ae7a03c31c4759233fe5e7339ae14cc9eac4ebf4c2682a5eb4447000). Against the committed D122 record the regenerated one differs only in the decision, one new M41 mutant entry (kills and expected both T17 and T24, as_expected true) and the open list, which is now empty. All 47 mutant entries are as_expected.

Tests. 403 passed under -W error with 0 skipped, against 397 at D122: five M41 tests (the switch and the label when off; the sum-only straddles, the outside exits, the points and the 3x and M34 guards kept; the five flips against the gate's changed-at-freeze list; the measured kill set with its counts and first messages; the two changed blocks and the mutant entry) and one kill-table case.

Still open in this slice: nothing. The open list named only M41, and with M41 registered it is empty.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (403 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.

## Reproduce step, slice 2, sixty-third commit (E-cosmo D124)

Calcite ruled on #12306 that M14 is registered alone on D123 at 5689ee78, as option A: a run-local switch _NONSTRICT_FLAGS, read by strict_flags only for the two named flags M14_FLAGS (the 0.126 and 0.177 eV flags of R24 and R26). Those flags are set at or above their thresholds instead of strictly above them, in both the per-row and the boundary evaluations of check_T14. The ordinary strict rule, the gate and every label are unchanged, and no check is added; T14 is already in KILL_CHECKS.

Measured on 5689ee78 plus this change. Scouted in memory before the ruling (#12282): the baseline T14 has no failure, and under M14 it fails four times. The four diagnostics, now pinned in the tests, are the per-row flags of R24 and R26 (the gate says False, the strict rule gives True) and the boundary records of R24 and R26 at 0.126 and 0.177 eV (the gate says False, the rule gives True, the table says False). The M14 control still names R24 and R26. No other check moves, and the kill set is T14 alone, as KILLED_BY records.

Results sha256 5a27c5fdc2f69b89c56847761122e9eae7223bd9d0043fccf502f72fc4a5d681 (the D124 checkpoint for downstream review; D123's 6e95d44068a8f80f9ef8966f380c1d5de1dcfac03b67cbc741b08488e7fdd423 is kept as historical provenance). Against the committed D123 record the regenerated one differs only in the decision and the new M14 entry (kills T14, expected T14, as_expected true). The roster is M1 to M48, 48 mutant entries, all as_expected, and open_in_slice_1 is empty.

Reconciled text. The reproduce_v2.py docstring now reads "M1 to M48 are registered; M14 was registered at D124". The report's M14 note (the D123 history) now says M14 was not in the roster until D124. The D87 test, test_T14_joins_the_roster_at_D87_and_no_other_registered_mutant_moves_a_flag, now allows M7 and M14 to move a flag, since M14 trips T14 by design.

Tests. 408 passed under -W error with 0 skipped, against 403 at D123: four M14 tests (the switch off outside a run and the ordinary strict rule kept; the four pinned diagnostics and no other kill; the clean baseline T14 and the control; the 48-mutation roster and the record's entries) and one kill-table case.

Still open in this slice: nothing. The open list is empty, and the roster is complete at M1 to M48.

Commands from this folder: OMP_NUM_THREADS=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error -m pytest -p no:cacheprovider -rf -q --tb=line test_e_cosmo.py test_e_cosmo_v2.py (408 passed, 0 skipped); PYTHONDONTWRITEBYTECODE=1 python3 -I -B reproduce_v2.py.
