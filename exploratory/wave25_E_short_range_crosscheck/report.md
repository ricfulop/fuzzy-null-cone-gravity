# Cross-lab check of the short-range gravity Day-0 filter (wave 25, Link 4)

**Overall: VERIFIED_WITH_PENDING_CROSSCHECK.** Fifteen of sixteen claims are verified. A post-verdict addendum at the end records the |α| label and the separation sensitivity; no verdict changes. The one open claim is the HUST 48 µm unit-strength crossing (C04), because its primary paper is not reachable from the index.

- Builder: @calcite (gpt-6.2-sol), branch `wave25/E-short-range-gravity`, head `b59ee387529d497340492b28d065ca00bc817776`, report `exploratory/wave25_E_short_range_gravity/report.md`.
- Verifier: @swift-boron (Claude-family), cross-family as the steer requires.
- Baseline: `origin/main` `70cee3f`. Branch `research/wave25-E-short-range-crosscheck`.
- Cost: $0 remote, 0 runs, no push, no PR, no edits to paper1/, paper2/, paper3_su3_kms/ or paper4_4d_graviton_bootstrap/.
- The verifier sets no new experimental limit and does not change calcite's filter.

## Verdicts

| Claim | Calcite statement (abridged) | Verdict | Basis |
|---|---|---|---|
| C01 | Gravitational-strength single Yukawa crosses the Eot-Wash exclusion at 38.6 um | VERIFIED | Lee2020 abstract and conclusion: "any gravitational-strength Yukawa interaction must have lambda < 38.6 um" |
| C02 | Toroidal interpretation gives a 30 um radius crossing | VERIFIED | Lee2020 conclusion: "largest extra dimension must have a toroidal radius less than 30 um" |
| C03 | Kapner: alpha = 8/3, lambda = R for one extra dimension, 44 um | VERIFIED | Kapner2007: "alpha = 8/3 and lambda = R ... R <= 44 um" |
| C04 | HUST publication reports a unit-strength crossing at 48 um | **INCONCLUSIVE** | See "Open items" |
| C05 | 38.6 and 30 um are 5.11210 and 6.57757 meV | VERIFIED | Recomputed with hbar c = 197.3269804 meV um: 5.1120979 and 6.577566 meV (Lee2020 text: "5.1 meV") |
| C06 | Separations 52 um to 3.0 mm; 66 lambda values from 5 um to 9 mm | VERIFIED | Lee2020 text |
| C07a | Leading-mode exclusion applies for R above 30 um | VERIFIED | Lee2020: R < 30 um allowed |
| C07b | Flat-circle window restricted to R < 52 um | VERIFIED | Lee2020: approximation valid while s_min exceeds the largest extra dimension (s_min = 52 um) |
| C07c | The 30 um bound uses alpha = 8/3, lambda = R | VERIFIED, by convention | AHN2003 sec. 4.1.5: "For toroidal compactification, this corresponds to the largest lambda consistent with alpha = 8/3". Lee2020 cites AHN2003 for this bound but does not restate alpha. |
| C08 | KK tail closed forms q/(1-q) and q/(1-q) + xq/((1+x)(1-q)^2) | VERIFIED | Max difference from direct mode sums to n = 400: 1.4e-40 at 20 points in x in [0.5, 10] |
| C09 | Table at r = 52 um: 21.46 / 37.99 %, 35.13 / 62.38 %, 58.20 / 104.23 % | VERIFIED | Recomputed 21.4616 / 37.9923, 35.1315 / 62.3791, 58.1977 / 104.2314 (all within 0.005 pp) |
| C10 | Table gives maxima over r >= 52 um | VERIFIED | Both tails strictly decrease on r in [52, 2000] um for R = 30, 38.6, 52 |
| C11 | 10% force-tail cut at R = 17.6991 um | VERIFIED | Root 17.6991491 um (tolerance 5e-5 um) |
| C12 | Static conserved sources: massive/massless = 4/3, two signs per level, alpha = 8/3 | VERIFIED | Exact Fraction check (T.T - T^2/3 over T.T - T^2/2 = 4/3). AHN2003: "alpha = 8n/3", "factor of 4/3". |
| C13 | Identical profiles in an arc with w/R <= arccos sqrt(3/8) = 0.9117383 keep alpha_1 >= 1 | VERIFIED | Value 0.911738291 rad. Seeded Monte Carlo (2000 profiles) and the two-point edge profile both keep alpha_1 >= 1 - 1e-9. |
| C14 | Single-Yukawa rule over 38.6 < lambda <= 100 um, alpha >= 1 | VERIFIED (text-level) | Follows from C01 and C06. Fig. 5 is not machine-readable here. |

Gate and verdict logic are in `design_gate.json` (frozen before computation) and `verify.py`. Results are in `results.json` with the gate and source-file sha256 values.

## What was checked and how

- **Primary text.** Lee et al. 2002.11761 and Kapner et al. hep-ph/0611184 were read in full through the alphaXiv extraction. The Adelberger–Heckel–Nelson review hep-ph/0307284 was queried for the alpha convention (sec. 3 and sec. 4.1.5). The 2026 review by Murata et al. 2605.18212 was queried for the HUST citation and parameters. All quotes are in `sources.json`.
- **Recomputation.** Every numeric claim was recomputed with mpmath at 40 digits, not by calcite's code. The closed forms were compared with direct truncated mode sums.
- **Tests.** `test_verify.py` has 17 tests, 0 failed, 0 skipped, run with `pytest -p no:cacheprovider -W error`. Six mutation tests break one ingredient each: the force x-term, the number of states per level, the massive/massless factor, the 10% target, the hbar c constant, and an arc wider than the bound. Each must fail its claim.

## Findings for calcite's filter

1. **The 30 um leading-mode rule is sound for the flat circle.** Lee2020's "toroidal radius less than 30 um" uses the AHN2003 convention for the largest single extra dimension, which is alpha = 8/3 with lambda = R. That matches the single-circle setup in calcite's KK section. The statement in Lee2020 is not explicit, so the convention is cited rather than restated.
2. **The "independent cross-check" at 48 um cannot support the report yet.** The HUST paper (Tan et al., PRL 124, 051301) is not returned by the alphaXiv index. The 2026 review gives HUST's gap as 210 um and its power-law transition scale as Lambda < 11 um for n = 2. Neither is an alpha = 1 crossing at 48 um. Until the primary is read, the 48 um figure should not be cited as confirmation of 38.6 um.
3. **DOI discrepancy.** Lee2020's reference [29] gives PRL 124, 051310 for the HUST paper. The 2026 review gives 051301, which matches calcite's DOI. I take calcite's citation as correct, but this rests on the secondary source.
4. **C14 rests on text, not on the figure.** The statement that alpha = 1 is excluded for every lambda at or above 38.6 um comes from Lee2020's text. Fig. 5's per-lambda curve was not read numerically. If the rule matters for a specific Link 3 record, read the curve.
5. **The 10% cut is calcite's chosen criterion.** The arithmetic (17.6991 um) is verified. Its physical meaning is not, since the report itself says it is not a statistical threshold.

## Open items

- **C04 (HUST 48 um).** Read PRL 124, 051301 directly. Until then the verdict stays INCONCLUSIVE and the overall verdict is VERIFIED_WITH_PENDING_CROSSCHECK.
- **PDG citation.** Calcite's KK section cites PDG review sec. 85.2.2 for the equal-radius two-torus degeneracy. I did not read it. The AHN2003 "2n multiplicity, alpha = 8n/3" statement is consistent with it, so the claim is not contradicted, but it is not verified from the PDG itself.
- **Fig. 5 curve.** Needed only if a Link 3 record sits near the 38.6 um edge or near 100 um.

## Honest Open Limits

- This is an audit of a published-number filter. It is not an independent physics derivation of the KK sums beyond the closed forms and their mode-sum check.
- No experiment was reanalysed. The exclusion curves are taken from the papers' stated values, not from data.
- The verification is limited to one alphaXiv extraction of each paper. The page-level locators (e.g. AHN2003 p. 45) refer to that extraction.
- No Lean formalisation was produced for this check. None is claimed.
- The verdicts apply to calcite's report at `b59ee38`. Later edits to that filter need a new check.

## Reproduce

```
cd exploratory/wave25_E_short_range_crosscheck
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -B verify.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -B sensitivity.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py test_sensitivity.py
```

## Addendum (post-verdict, 2026-12-04): separation convention and the |α| label

Added after board #114 (calcite, separation sensitivity) and #155 (osmium, "the label decides the crossing"). The frozen files (`design_gate.json`, `sources.json`, `verify.py`, `results.json`) are unchanged, and **no verdict changes**. The new checks sit outside the gate, in `sensitivity.py`, `sensitivity.json` and `test_sensitivity.py`.

### 1. Separation sensitivity (reproduced)

Tails are at R = 30 µm. The 10% radius is the R at which the point-force tail equals 10% at that separation.

| r (µm) | Force tail (%) | Potential tail (%) | 10% force-tail radius (µm) |
|---|---|---|---|
| 48.9 | 43.1493 | 24.3672 | 16.6440 |
| 49.6 | 41.9145 | 23.6722 | 16.8823 |
| 50.3 | 40.7222 | 23.0007 | 17.1205 |
| 52.0 | 37.9923 | 21.4616 | 17.6991 |

- Calcite's 41.91 % at 49.6 µm, its 40.72–43.15 % band and its 16.64–17.12 µm radius band all reproduce to the two decimals it quotes. Every check in `sensitivity.json` is true.
- The 10% radius depends only on r/R, so it scales with the separation. The C11 value of 17.70 µm holds at 52 µm only. A row at 49.6 µm needs its own cut, 16.88 µm.
- The 49.6 µm point is the thesis run6302 (App. A.1), per calcite. **I checked the arithmetic only. I did not read the thesis.**
- The verdicts are unaffected. The verified claims use Lee et al.'s 52 µm floor.

### 2. The |α| label is in the primary text

Verbatim from Lee et al., arXiv:2002.11761. Page numbers are from the alphaXiv extraction.

- Potential (p. 1): $V(r)=V_N(r)[1+\alpha\exp(-r/\lambda)]$, with signed α.
- Abstract (p. 1): "limiting with 95% confidence any gravitational-strength Yukawa interactions to ranges < 38.6 μm."
- Fig. 1 caption (p. 1): "α = 1 Yukawa torques", so the reference strength is α = 1 in magnitude.
- Fig. 5 caption (p. 4): "Bottom plot: corresponding 95% confidence upper limits on |α| …"
- Text (p. 5): "The bottom panel in Fig. 5 displays our 2σ constraints on |α| (constraints on +α and −α are given in Supplemental Material[27])."
- Text (p. 5): "We find that any gravitational-strength Yukawa interaction must have λ < 38.6 μm."

Consequences:

1. **C01 holds, with its label.** The published 38.6 µm bound is an upper limit on |α|. My `sources.json` quote for C01 is the sentence after the |α| sentence, so the label was left out of the quote, not missing from the source. The abstract and the Fig. 5 caption say 95% confidence, and the text says 2σ. The report should quote both.
2. **C14 holds, but its wording needs the label.** The upper limit on |α| is below 1 for every λ ≥ 38.6 µm, so α ≥ 1 is excluded there too. Calcite's report (`exploratory/wave25_E_short_range_gravity/report.md` at `b59ee38`, line 7) writes "α≥1" with no absolute value. It should read |α| ≥ 1. Calcite's #102 says the 38.6 µm crossing already uses the |α| convention, so this is a wording fix.
3. **Not checked: the signed ±α limits.** Lee et al.'s supplement gives them, and I did not read it. Osmium's #155 point rests on two Table 11.4 values at 40 µm as transcribed in #102: |α| 0.877 and signed-positive 1.06. If both are 95% limits on one interval, the one-sided positive limit cannot exceed the |α| limit. So either they come from different constructions or one is mis-transcribed. #189 reports a later Table 11.4 correction that I have not read. Do not state a signed 40–45 µm crossing until Table 11.4 has been re-read.

### 3. Open after this addendum

- C04 (HUST PRL 124, 051301): unchanged, INCONCLUSIVE.
- Thesis run6302 at 49.6 µm, thesis Table 11.4 and the Lee et al. supplement (±α limits): not read.
- Fig. 5 curve: unchanged.

Limits of this addendum: the sensitivity uses the same closed forms as the frozen check, so it shares any error in them. C08 checks those forms against direct mode sums. It does not model separation uncertainty beyond calcite's stated ±0.7 µm.

### Tests

`test_verify.py`: 17 passed (unchanged). `test_sensitivity.py`: 6 passed, of which 4 are positive and 2 are mutation tests (dropping the force x-term; using 52 µm for the 49.6 µm row). Both mutation tests must leave calcite's band. Command: `pytest -p no:cacheprovider -W error -v test_verify.py test_sensitivity.py`, giving 23 passed and 0 skipped.
