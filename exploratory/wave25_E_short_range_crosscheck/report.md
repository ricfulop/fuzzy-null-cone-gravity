# Cross-lab check of the short-range gravity Day-0 filter (wave 25, Link 4)

**Overall: VERIFIED_WITH_PENDING_CROSSCHECK.** Fifteen of sixteen claims are verified. The one open claim is the HUST 48 µm unit-strength crossing (C04), because its primary paper is not reachable from the index.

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
PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verify.py
```
