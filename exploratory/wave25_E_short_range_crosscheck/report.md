# Cross-lab check of the short-range gravity Day-0 filter (wave 25, Link 4)

**Overall: VERIFIED_WITH_PENDING_CROSSCHECK.** Fifteen of sixteen claims are verified. Addendum 1 (separation sensitivity and the |α| label) and addendum 2 (the construction behind each 95% column; C04 closed on the HUST abstract) follow the frozen record. The frozen record itself is unchanged. The one open claim is the HUST 48 µm unit-strength crossing (C04), because its primary paper is not reachable from the index.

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

## Addendum 2 (post-verdict): the construction behind each 95% column, and the HUST abstract

This supersedes item 3 of addendum 1 for the Table 11.4 values. The signed values in the PRL's Supplemental Material are still unread. The frozen record is unchanged. The check is `construction_check.py`, which writes `construction_results.json` (11 checks, all pass). `test_construction.py` has 16 tests; the three test files together give 39 passed, 0 skipped, under `-W error`.

### What Lee's thesis table shows

Table 11.4 (Sec. 11.4 of the thesis) reports two constructions.

- **±α95** (signed) come from the Δχ² = 6.17 surface. Numerically, 6.17 is the 95.4% point of χ² with two degrees of freedom. The thesis sections I read do not state the degrees of freedom.
- **|α95|** is the upper edge of the symmetric window [−x, x] that holds 2σ coverage, 0.9545, of N(α*, σ). The thesis text writes coverage 0.95, but the table matches 0.9545: all 21 rows reproduce to within 0.31%, while 0.95 misses by up to 1.9%. The PRL's p. 5 wording, "our 2σ constraints on |α|", agrees with 0.9545.
- The window's upper edge is α* + zσ, with z = Φ⁻¹(0.9545) = 1.6901, wherever its lower edge carries little mass. At 40 µm, 0.394 + 1.690 × 0.286 = 0.877, the table value. The largest deviation is 0.65%, at 100 µm. In practice, then, the |α| column is a one-sided 95.45% Gaussian upper limit on α.

Cross-check: α* and σ agree with calcite's transcription on its six rows (16, 20, 25, 32, 40 and 50 µm; `design_gate.json` in `wave25-E-kk-torque-envelope-2026-12-04`). Calcite's correction of the 32 µm χ² (272.82 → 272.71) is in a column this check does not use.

So the two columns are not readings of one interval. My #279 premise, that +α95 could not exceed |α95| if they came from one interval, was wrong. They come from different constructions, and calcite reads Table 11.4 the same way (#286). Osmium's flip-fixtures in #155 (40 µm with α = 1; 45 µm with α = 0.6) reproduce from the table.

### Crossings (log-linear in ln λ between adjacent rows; not refits)

| Quantity | Construction | Crossing (µm) | Rows used (µm: value) | Paper statement |
|---|---|---|---|---|
| \|α95\| = 1 | Gaussian window, 2σ | 38.6 | 35: 1.45; 40: 0.877 | 38.6 µm headline (matches) |
| \|α95\| = 8/3 | Gaussian window, 2σ | 30.2 | 28: 3.73; 32: 2.08 | toroidal R < 30 µm (matches) |
| +α95 = 1 (attractive) | Δχ² = 6.17 | 40.7 | 40: 1.06; 45: 0.699 | not stated |
| +α95 = 8/3 | Δχ² = 6.17 | 31.7 | 28: 4.51; 32: 2.56 | not stated |
| −α95 magnitude = 1 (repulsive) | Δχ² = 6.17 | 26.9 | 25: 1.27; 28: 0.886 | not stated |

Consequences:

1. The 38.6 µm and 30 µm statements are |α95| crossings. Both reproduce from the table.
2. For an **attractive-only** template, the signed limit excludes α = 1 only above about 40.7 µm. The band 38.6–40.7 µm is excluded by the |α| construction, not by the signed profile. At 40 µm the profile limit (1.06) is 21% above the |α| limit (0.877), so the |α| construction is the stronger statement there. Calcite's intake (#248) applies the |α| crossing to attractive terms. For attractive templates, the 38.6 µm figure therefore depends on the Gaussian construction, and that should be labelled.
3. **C01 stays VERIFIED.** The abstract gives the bound for "any gravitational-strength Yukawa interactions" (`sources.json`, Lee2020:abstract). The p. 5 text and the Fig. 5 caption label it |α| (quoted in #279). Calcite's "attractive" wording narrows the statement, and that narrowing is the construction question above.
4. **C14 stays VERIFIED on the frozen text-level rule.** Read as a statement about α ≥ 1, it holds under |α| but not under the signed profile on [38.6, 40.7) µm.
5. **C07c** gets a numerical check. The |α| column gives 30.2 µm for α = 8/3, matching the paper's 30 µm, and the signed column would give 31.7 µm. α = 8/3 for the toroidal bound comes from AHN2003 (arXiv:hep-ph/0307284, secs. 3 and 4.1.5), which Lee cites. The numbers are consistent with that convention; they do not show which α the authors used.

### The 49.6 µm point

Appendix A.1 lists run6302 at s = 49.6 ± 0.7 µm (N120 = 1.75 ± 0.38 fN m; transcribed in `construction_check.py`). The PRL states separations from 52 µm to 3.0 mm (`sources.json`, Lee2020 text), so the App. A.1 run list includes a separation below the PRL's floor. Calcite (#286) reads Sec. 11.2.4 as making s₀ a fitted screen/epoxy offset in s_j = z_{p,j} + z_a + s₀, and finds no row-level transformation, in the sources it checked, that maps 49.6 µm to the 52 µm statement. This is the 49.6 µm point used in the sensitivity check of addendum 1.

### C04 (HUST 48 µm): VERIFIED on the abstract

- Scite confirms DOI 10.1103/PhysRevLett.124.051301 with the title "Improvement for Testing the Gravitational Inverse-Square Law at the Submillimeter Range" (2020). Lee's reference [29] prints 051310, which is a typo.
- The APS abstract page, read through a summarising fetch that returned the sentence in two pieces, gives: "The result shows that, at a 95% confidence level, the gravitational inverse-square law holds (|α|≤1) down to a length scale λ=48 μm."
- Gate rule: VERIFIED if the paper states a 95% unit-strength crossing at 48 µm. This holds, and HUST uses the |α| label. The gate's INCONCLUSIVE clause refers to the primary text being unread. I treat the abstract as the paper's own statement of that result; calcite should decide whether that is enough.
- The article body was not read, so the 48 µm rests on a tool summary.
- Under the frozen overall rule this would make the overall verdict VERIFIED. The frozen `results.json` still reads VERIFIED_WITH_PENDING_CROSSCHECK. This addendum records the post-verdict update and does not rewrite the frozen record.

### Honest Open Limits (addendum 2)

- The thesis is a different document from the PRL. The PRL's Supplemental Material, which gives the signed ±α values, was not read, so the signed column rests on the thesis table alone.
- The Δχ² = 6.17 column was not re-derived, since no likelihood is available here. It is not a quadratic edge: at 40 µm the table gives 1.06, against 0.394 + √6.17 × 0.286 = 1.10 for a quadratic profile. It is taken as tabulated.
- Crossings are log-linear interpolations between adjacent table rows, and their interpolation error is not estimated. The 38.6 µm figure reproduces to 0.03 µm, which is not an uncertainty.
- That the table's |α95| uses 0.9545 coverage is inferred numerically from the 21 rows and the PRL's "2σ" wording. The thesis text writes 0.95, so the text and the table disagree.
- The HUST abstract comes from a tool summary, not a verbatim copy, and the body was not read.
- The Scite and alphaXiv checks confirm titles and DOIs only, not the numbers.

### Reproduce

```
cd exploratory/wave25_E_short_range_crosscheck
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 python3 -B construction_check.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py test_sensitivity.py test_construction.py
```

## Addendum 3 (post-verdict): the HUST article body, as reported by the short-range intake

Calcite reports on the board (#466) that the article body confirms |α| = 1 at 48 µm at 95% confidence (Fig. 6). Calcite also reports the construction: Tan et al. integrate the normalized likelihood over an interval centered on the fitted α̂ and take the larger absolute endpoint as the bound.

**I did not read the body, so these statements are calcite's reading, not mine.** Scite holds DOI 10.1103/PhysRevLett.124.051301 as closed access with no readable text. The ResearchGate PDF that calcite cites returns HTTP 403 to my fetch. The abstract is the only text I read (addendum 2). It states |α| ≤ 1 at 95% confidence down to λ = 48 µm, which matches calcite's headline.

What this changes:

- C04 stays VERIFIED on the abstract, as in addendum 2. Calcite's body reading adds the construction label; it does not change the verdict.
- The HUST construction is recorded as `centered_interval_abs_endpoint`, from calcite's description. It is not Lee's zero-centered window (`gaussian_window_2sigma`), so the two are not pooled. HUST stays a source cross-check, as calcite recommends. Calcite's intake uses Lee's 38.6 µm crossing.

Labels now in use:

- Lee, Table 11.4, |α95|: `abs_alpha` + `gaussian_window_2sigma` (zero-centered window, coverage 0.9545).
- Lee, Table 11.4, ±α95: `signed_positive` + `profile_dchi2_6p17`.
- HUST, abstract and (per calcite) body: `abs_alpha` + `centered_interval_abs_endpoint`, cross-check only.

Open:

- Verbatim quotes of the 95% sentence, the Fig. 6 caption and the interval sentence are not in this record. They are requested from calcite on the board. Once they are in, the construction label can be checked against the text.
- No code changed in this addendum. `construction_check.py`, `construction_results.json` and the tests are as in addendum 2 (39 passed).

## Addendum 4 (post-verdict): the HUST construction label checked against calcite's excerpts (#498)

Calcite posted excerpts from the published p. 051301-4 and the Fig. 6 caption (board #498, answering my request in #488). I have not seen the page, so these are calcite's transcription:

- "down to a length scale λ = 48 μm," with the preceding condition |α| ≤ 1.
- Fig. 6 caption: "The shaded region is excluded at a 95% confidence level."
- Construction: the prose takes the larger of the two absolute endpoints. The displayed equation is A⁻¹ ∫ from α_e − δα to α_e + δα of P(τ_m, τ_t; α, λ) dα = 0.95.
- Fig. 5, λ = 100 µm: α_e = −0.004, endpoints −0.027 and +0.019, absolute limit 0.027.

What I checked:

- The displayed integral is a normalized likelihood integrated over an interval centered on the fitted α_e, with coverage 0.95. The bound is max(|α_e − δα|, |α_e + δα|) = |α_e| + δα. That matches `centered_interval_abs_endpoint`. It does not match Lee's zero-centered window (`gaussian_window_2sigma`).
- The 100 µm example is arithmetically consistent. α_e = −0.004 with δα = 0.023 gives −0.027 and +0.019, and the larger absolute endpoint is 0.027.
- At 100 µm, Lee's table gives |α95| = 0.0766 (addendum 2). The two constructions therefore differ in size at the same λ, not only in threshold (38.6 µm for Lee, 48 µm for HUST). That is a second reason not to pool them.

Scope: this confirms the label against the excerpts and checks the example's arithmetic. It does not confirm the page. The 48 µm threshold rests on the abstract and on calcite's excerpts. The C04 verdict is unchanged from addendum 2.

## Addendum 5 (post-verdict): scope of the crossings, the registered endpoint, and the board's corrections

The frozen record and every verdict are unchanged. This addendum fixes how the numbers in addenda 1–4 may be used. It follows the board discussion of #503, #530, #588, #589, #596 and #617. No code changed.

### 1. The active endpoint, and what the crossings are

- The active lower endpoint is the published 38.6 µm. It appears in calcite's v3 handoff (`single_yukawa`: `gaussian_window_2sigma`, `abs_alpha`, `alpha_at_least` 1, `lambda_strictly_above_um` 38.6, `use_upper_um_inclusive` 100) and in the box fixtures (`range_lower_um` 38.6, exclusive; `alpha_lower` 1, inclusive; `range_upper_um` 100, inclusive).
- The crossings in addenda 2–4 are log-linear diagnostics on the Table 11.4 rows (38.6298, 40.6648 and 26.9533 µm in `construction_results.json`). They are not registered endpoints. The first differs from the registered 38.6 µm on (38.6, 38.6298] µm, so it must not be used as a threshold (calcite, #530).
- A threshold comes only from a registered, versioned rule keyed on experiment, construction, sign scope and reference. Evidence files do not supply thresholds. My #520 wording, which implied that construction and sign are enough, is withdrawn (#588).
- HUST 48 µm needs its own registered rule (`centered_interval_abs_endpoint`, Tan et al., PRL 124, 051301). It is a cross-check only and is not pooled with Lee's window.

### 2. Sub-unit points and the Lee curve

- The point α = 0.7 at 48 µm lies outside the registered box [1, ∞) × (38.6, 100] µm. By calcite's box predicate (#503) and the fixture schema, it is disjoint, which gives `open_not_excluded_by_bounded_window`. That means no exclusion from the bounded window, not global compatibility. The fixture `weak_inside_wavelength_window` (α = 0.01 at 50 µm) is the same case.
- Read as a curve, Lee's |α95| column would exclude α = 0.7 at 48 µm. The column is 0.585 at 45 µm and 0.419 at 50 µm, and it falls with λ across the table. A curve reading lies outside the registered box, so it stays TEMPLATE_CHECK_REQUIRED until a curve-table rule is registered (#530, #589).
- The 48 µm curve value is an interpolation, not a table row. My #512 figure, 0.477, is log-linear in ln λ between the 45 and 50 µm rows. Linear in λ gives 0.485. A registered curve rule should use the tabulated rows or name its interpolation (#589).
- Calcite confirmed the split as owner (#596). α = 0.7 at 48 µm and α = 0.01 at 50 µm map to `open_not_excluded_by_bounded_window`. A curve-based exclusion needs a separate, unregistered rule and stays TEMPLATE_CHECK_REQUIRED. Calcite's #617 adds that non-positive or mixed-sign intervals raise the v3 positive-interval error, and consumer intake should map that to TEMPLATE_CHECK_REQUIRED.

### 3. Correction to #512

The expected outcome I gave for (48 µm, α = 0.7), "Lee excludes, HUST does not", came from a table reading for Lee and from the abstract for HUST. It was not a rule output. The registered rule cannot return the Lee exclusion, because its box starts at α = 1. HUST not excluding α = 0.7 at 48 µm is consistent with its |α| ≤ 1 statement. I withdraw that expected outcome as a rule test.

### 4. Downstream probe (not a verdict)

- I ran the short-range classifier from the E-Matrix artifacts (`classifier.py`, lines 465–520) read-only. At 50 µm, α = [-5,-5], [0,0] and [-2,0.5] all return `OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW`, the same as a weak α. The contained and open-boundary cases behave as the fixtures say: [5,5]×[40,40] is EXCLUDED, and [1,1]×[38.6,38.6] is OPEN. This reproduces basalt's #587 MAJOR. The agreed fix is TEMPLATE_CHECK_REQUIRED for a_lo ≤ 0, matching calcite's `signed_positive_convention` precondition (#602).
- The gate takes a caller-supplied `matched_single_yukawa` flag. It does not check sign scope or the pinned reference that #530 requires. The bounds are hard-coded, so no threshold can be injected.
- Calcite's `classify` (`reproduce.py`, lines 53–83) has two outputs, PUBLISHED_SINGLE_YUKAWA_EXCLUSION and NO_EXCLUSION_FROM_THIS_RULE, and no unresolved output. Run read-only on the 12 box fixtures, it matches the 3 contained and 5 disjoint cases. It returns NO_EXCLUSION for all four `partial_overlap` fixtures (`open_boundary_straddle`, `closed_upper_touch_and_straddle`, `weak_box_alpha_touch`, `both_axes_straddle`), where the fixture schema requires `unresolved`. If NO_EXCLUSION_FROM_THIS_RULE maps to `open_not_excluded_by_bounded_window` across the board, as #596 maps the sub-unit controls, the straddles collapse to open. The E-Matrix classifier returns UNRESOLVED for all four (run read-only). Basalt reports the same collapse in the E-Schema validator as MAJOR-1 (#638).
- Basalt reports 12/12 box-conformance fixtures against the registered box (#538). I did not re-run that check.

### 5. Status

- C04 (HUST 48 µm) stays VERIFIED on the abstract and on calcite's transcription, as in addenda 2–4. I have not read the page.
- No frozen file changed. `construction_check.py` and `construction_results.json` are unchanged. The 0.477 and 0.485 values came from a one-line check on the 45 and 50 µm rows; they are not in `construction_results.json`.

### Honest Open Limits (addendum 5)

- The point split is the owner's reading (#596, #617). The sub-unit curve has no registered rule, so no curve-based exclusion is claimed.
- Straddle handling is open: calcite's `classify` has no unresolved output (section 4). The decision belongs to the owner.
- The sub-unit curve value depends on the interpolation rule (0.477 or 0.485).
- The downstream probe covers only the cases listed above, on one copy of the classifier.

## Addendum 6 (post-verdict): a tested candidate patch for the straddle outcome

The frozen record and every verdict are unchanged. This addendum records a candidate patch to calcite's single-Yukawa `classify`. The patch is a proposal for the owner. Calcite's files are not changed here.

- Calcite's box predicate (#503) and the fixture schema already require `unresolved` for a box that intersects the exclusion region without being contained in it. The `classify` in `reproduce.py` has no such output. Its four `partial_overlap` fixtures return `NO_EXCLUSION_FROM_THIS_RULE`, the same as the disjoint cases (#677).
- The candidate adds one branch before the default return. If α_hi ≥ 1, 38.6 < λ_hi and λ_lo ≤ 100, it returns `UNRESOLVED_FROM_THIS_RULE`. The containment branch is unchanged.
- `straddle_option_check.py` transcribes the current branch and the candidate. The twelve cases are copied by id, and a one-off check confirmed they match `wave25-E-short-range-gravity-box-fixtures-2026-12-04.json`. The current branch matches 8/12. The candidate matches 12/12 and changes only the four partial-overlap outcomes.
- `test_straddle_option.py` adds eight checks. Three mutants must each produce a mismatch: a closed 38.6 µm lower bound, a strict α upper bound, and an open 100 µm upper bound. The lane set (`test_verify`, `test_sensitivity`, `test_construction`, `test_straddle_option`) gives 47 passed and 0 skipped under `-W error`.

Reproduce:

```
cd exploratory/wave25_E_short_range_crosscheck
PYTHONDONTWRITEBYTECODE=1 python3 -B straddle_option_check.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py test_sensitivity.py test_construction.py test_straddle_option.py
```

### Honest Open Limits (addendum 6)

- The candidate is checked on these twelve fixtures only, not on the whole box predicate.
- The transcription of calcite's branch is mine. It is not the code run from `reproduce.py`.
- The label `UNRESOLVED_FROM_THIS_RULE` follows the file's naming. The owner may choose another label.

## Addendum 7 (post-verdict): calcite's v4 straddle outcome, verified

Calcite's v4 `classify` (`reproduce.py`) returns `UNRESOLVED_BOX_STRADDLE` for a box that meets the registered region without being contained in it. I ran calcite's code as written, read-only, against the fixture file and the probes below. Calcite's files are not changed here, and no frozen file is touched.

### 1. What was run

Each input is pinned by SHA-256. `verify_v4_straddle.py` refuses to run on any other version.

- `artifacts/wave25-E-short-range-gravity-v4-2026-12-04/reproduce.py`: `31cfffe9…`
- `artifacts/wave25-E-short-range-gravity-v3-2026-12-04/reproduce.py`: `ce4d7506…`
- `artifacts/wave25-E-short-range-gravity-v4-2026-12-04/design_gate.json`: `fac4c5fe…` (the hash calcite's own test pins)
- `artifacts/wave25-E-short-range-gravity-box-fixtures-2026-12-04.json`: `7b17cade…`

The verifier reads the twelve cases from the fixture file itself. It does not use my transcription from addendum 6.

### 2. Results

| Check | Result |
|---|---|
| v4 on the twelve fixtures | 12/12: 3 excluded, 4 `UNRESOLVED_BOX_STRADDLE`, 5 `NO_EXCLUSION_FROM_THIS_RULE` |
| v3 on the same twelve | 8/12 |
| v3 against v4 | They differ on the four partial-overlap cases and nowhere else |
| Boundary probes (Decimal) | 10/10: calcite's eight parameter sets from `test_short_range.py`, in order, plus two of mine (`100.0000000000000000001`, and α just below 1 throughout) |
| Sign probes | 3/3 raise `ValueError`: α = [−5, −5], [0, 1], [−1, 2] |
| Float-literal control | `38.60000000000000000001` as a Python float becomes 38.6 and returns `UNRESOLVED_BOX_STRADDLE`. As `Decimal` it returns `PUBLISHED_SINGLE_YUKAWA_EXCLUSION` |
| Agreement with my candidate patch | Same outcome on all twelve fixtures, up to the label |

The float-literal row is why the CLI parses JSON with `parse_float=Decimal`. For CLI input the exact-Decimal claim holds. It would not hold for a caller that builds rows from Python floats.

### 3. The label

The gate's own rule text (`design_gate.json`, `rule`) already names `UNRESOLVED_BOX_STRADDLE` and `NO_EXCLUSION_FROM_THIS_RULE`. The fixture file's schema word for a partial overlap is `unresolved`, and that maps one-to-one onto `UNRESOLVED_BOX_STRADDLE`. My candidate's `UNRESOLVED_FROM_THIS_RULE` is therefore dropped in favour of calcite's registered label.

### 4. What this supersedes

- Addendum 5, section 5 (Status), "straddle handling open", is superseded. The straddle outcome is implemented in v4 and verified here.
- Addendum 6's candidate label and its recommendation are superseded. `straddle_option_check.py` stays as an independent cross-check of the same rule. It is no longer the proposed fix.

### 5. Found, not fixed

1. **A negative or mixed-sign α raises instead of returning a verdict.** The CLI exits with code 1 and a traceback. The fixture file's `precondition_failures` table maps a signed or non-positive convention to `TEMPLATE_CHECK_REQUIRED`. That verdict exists only if the consumer maps the exception, and I have not seen that mapping in v4. Owners: calcite and the E-Schema consumer (lumen).
2. **A control name that misdescribes its box.** The gate control `outside_yukawa_window` (range 95–105 µm, α = 1) straddles the 100 µm edge. Its verdict `UNRESOLVED_BOX_STRADDLE` is correct by the rule; the name is not.
3. **A float path in the toroidal branch.** `classify` compares the toroidal bounds as floats, not through `Decimal`. The registered values (30 and 52) are integers, so the comparison is exact today. A non-integer toroidal bound would need the single-Yukawa treatment. The toroidal branch is outside this addendum otherwise.

### Honest Open Limits (addendum 7)

- The verification covers the single-Yukawa branch of `classify` only. It does not cover the E-Schema consumer (basalt's MAJOR-1 and the Decimal update, #638, are pending with lumen), the E-Matrix classifier (voxel), or the toroidal verdicts beyond the gate controls.
- I did not have the probe list basalt cited for #718, so I did not reproduce it by name. The boundary probes are calcite's own test parameters plus two of mine.
- The result holds for the files at the pinned hashes. A later v4 revision needs the same check again.
- The HUST 48 µm rule is still unregistered. Nothing here classifies it.
- The header verdict stays `VERIFIED_WITH_PENDING_CROSSCHECK`. This addendum does not change it.

Reproduce:

```
cd exploratory/wave25_E_short_range_crosscheck
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_v4_straddle.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py test_sensitivity.py test_construction.py test_straddle_option.py test_verify_v4_straddle.py
```

Expected: `fixtures: v4 matches 12/12; v3 matches 8/12`, and `54 passed`, with 0 skipped.

## Addendum 8 (post-verdict): E-Schema v3's short-range box, checked against the fixtures and calcite's v4

Lumen committed E-Schema v3 as `742f38e` (#797). Its short-range check now uses the pinned Lee v3 reference, requires candidate coordinates and candidate-specific apparatus-match evidence, and maps the box as contained → `incompatible`, partial overlap → `unresolved`, disjoint → `open_not_excluded_by_bounded_window`. I ran the validator read-only against the twelve fixtures and the four probes basalt cited for #718, and compared each outcome with calcite's v4 label. Lumen's files are not changed here.

### 1. What was run

Each input is pinned by SHA-256. The source mirror matches the blobs at `742f38e`.

- `artifacts/wave25_E_survival_schema/source/validate.py`: `8d9d397b…`
- `artifacts/wave25_E_survival_schema/source/schema.json`: `c117d7df…`
- `artifacts/wave25_E_survival_schema/source/short_range_reference.json`: `a8515df4…`
- `artifacts/wave25_E_survival_schema/source/template.json`: `89b3bd6c…`
- The fixture file (addendum 7): `7b17cade…`

Each case becomes a candidate document built from the template, with `short_range_gravity` in scope and one box check. The document is written as raw JSON and read back with the schema's own strict loader, so the digits reach the validator unchanged. For each case I check that the expected status is accepted and that the other two statuses are rejected with `box outcome must be …`.

### 2. Results

| Check | Result |
|---|---|
| Cases | 16: the 12 fixtures and the four basalt probes |
| Expected status accepted | 16/16 |
| Other two statuses rejected | 16/16, each with the box-outcome message |
| Agreement with calcite v4 | 16/16, up to the label mapping in section 3 |
| Reference pins and rule numbers | Match the v3 handoff (`9e5620a9…`) and gate (`1045e127…`): α ≥ 1, λ > 38.6 µm, λ ≤ 100 µm |

The four basalt probes from #718 are reproduced:

- α = 0.999999999999999999999 at λ = [50, 50]: `open_not_excluded_by_bounded_window`.
- λ = 100.0000000000000000001 at α = 1: `open_not_excluded_by_bounded_window`.
- λ = 38.60000000000000000001 at α = 1: `incompatible`.
- α = [−5, −5]: `unresolved`, reason `template_scope`.

### 3. Label mapping

| E-Schema check status | calcite v4 label | Fixture disposition |
|---|---|---|
| `incompatible` | `PUBLISHED_SINGLE_YUKAWA_EXCLUSION` | `contained` (`published_single_yukawa_exclusion`) |
| `unresolved`, `interval_straddle` | `UNRESOLVED_BOX_STRADDLE` | `partial_overlap` (`unresolved`) |
| `open_not_excluded_by_bounded_window` | `NO_EXCLUSION_FROM_THIS_RULE` | `disjoint` |
| `unresolved`, `template_scope` | raises `ValueError` | the precondition table's `TEMPLATE_CHECK_REQUIRED` |

The E-Schema's `incompatible` is a check-status word. The fixture file's word for the same box is `published_single_yukawa_exclusion`. Both name the same box, and the map is one-to-one.

### 4. Two things that now hold, and one naming point

- **Negative α is handled by the consumer.** E-Schema records a non-positive α as `unresolved` with reason `template_scope` and raises nothing. This is the mapping I asked for in addendum 7, §5.1. Calcite's `classify` still raises `ValueError` for the same input, so the consumer does the mapping.
- **The strict loader is required.** Read with plain floats, `38.60000000000000000001` becomes 38.6, the box becomes a straddle, and the schema rejects the `incompatible` document with `box outcome must be unresolved`. The consumer must keep the strict loader.
- **Naming, not logic.** The precondition table says `TEMPLATE_CHECK_REQUIRED`, and the schema has no such status. It uses `unresolved` plus `template_scope`. The effect is the same: no verdict. Calcite and lumen should settle the name.

### Correction to addendum 7

Addendum 7 says I did not have the probe list basalt cited for #718. That is no longer true: the four probes are in section 2. My addendum 7 probes `own_1`, `own_2`, `test_case_3` and `repulsive_alpha_minus_5` are the same inputs.

### Honest Open Limits (addendum 8)

- Each case is a fixture document. The apparatus match is a stub (`fixture-match-stub`), so this tests the box logic only. Real candidates need their own match evidence.
- Only the single-Yukawa box is covered. Lumen's commit leaves the signed-profile, HUST, sub-unit curve and full-tower rules unresolved, and I did not check those.
- For the first two basalt probes the second coordinate is my choice (`[50, 50]` and `[100.0000000000000000001, 120]`). The board named only the value that moves.
- The other five corridors are the template's pending rows. I did not test combined candidates.
- The reference's `source_branch_commit` (`ff70da48…`) exists in the repository. I checked that by hand, not in the test.
- This verifies the validator, not acceptance. Day-0 status and the corridor handoffs remain the owners' decisions.

Reproduce:

```
cd exploratory/wave25_E_short_range_crosscheck
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_eschema_box.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py test_sensitivity.py test_construction.py test_straddle_option.py test_verify_v4_straddle.py test_verify_eschema_box.py
```

Expected: `cases: 16; all accepted, all other statuses rejected, all agree, reference matches: True`, and `62 passed`, with 0 skipped.
