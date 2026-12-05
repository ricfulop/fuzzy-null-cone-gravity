# E1a cross-check: dimension-6 p -> e+ pi0 corridor

Independent recomputation from the frozen `design_gate.json` (sha256 `1246a587e38ffa0f84c0dea467e27e9e70be427fa1046153ede7f83bfadac28a`). Stdlib only. Outputs: `verification.json`, `decisions.tsv`.

## Headline

- Flipped by the scaling correction: MSSM_1TeV:alpha1=alpha2.
- Not robust to the assumed x3 normalization band: MSSM_1TeV:alpha1=alpha2, MSSM_1TeV:alpha1=alpha3.
- Triple-unification candidates: MSSM_1TeV:alpha1=alpha2, MSSM_1TeV:alpha1=alpha3, MSSM_1TeV:alpha2=alpha3.
- SM non-SUSY triple meetings: none.

Every headline is conditional on the inherited normalization (`tau_ref`), which is not derived here.

## Scaling audit at M_X = 1e16 GeV

| alpha_G^-1 | tau physical [yr] | tau inverted [yr] | inverted/physical | (38/alpha^-1)^4 |
|---|---|---|---|---|
| 26.0 | 4.6814e+34 | 2.1361e+35 | 4.5629 | 4.5629 |
| 38.0 | 1.0000e+35 | 1.0000e+35 | 1.0000 | 1.0000 |
| 50.0 | 1.7313e+35 | 5.7760e+34 | 0.3336 | 0.3336 |

## One-loop unification anchors

| anchor | M_X [GeV] | alpha_G^-1 | tau physical [yr] | class physical | tau inverted [yr] | class inverted | robust | triple |
|---|---|---|---|---|---|---|---|---|
| SM_nonSUSY:alpha1=alpha2 | 1.0310e+13 | 42.412 | 1.4075e+23 | EXCLUDED_NOW | 9.0705e+22 | EXCLUDED_NOW | yes | NOT_TRIPLE_UNIFIED |
| SM_nonSUSY:alpha1=alpha3 | 2.4299e+14 | 40.350 | 3.9310e+28 | EXCLUDED_NOW | 3.0921e+28 | EXCLUDED_NOW | yes | NOT_TRIPLE_UNIFIED |
| SM_nonSUSY:alpha2=alpha3 | 9.7064e+16 | 47.024 | 1.3593e+39 | BEYOND_HYPERK_10YR | 5.7965e+38 | BEYOND_HYPERK_10YR | yes | NOT_TRIPLE_UNIFIED |
| MSSM_1TeV:alpha1=alpha2 | 9.8492e+15 | 26.030 | 4.4156e+34 | HYPERK_10YR_FALSIFIABLE | 2.0054e+35 | BEYOND_HYPERK_10YR | no | GUT_CANDIDATE |
| MSSM_1TeV:alpha1=alpha3 | 1.4608e+16 | 25.616 | 2.0694e+35 | BEYOND_HYPERK_10YR | 1.0021e+36 | BEYOND_HYPERK_10YR | no | GUT_CANDIDATE |
| MSSM_1TeV:alpha2=alpha3 | 2.5367e+16 | 25.880 | 1.9205e+36 | BEYOND_HYPERK_10YR | 8.9270e+36 | BEYOND_HYPERK_10YR | yes | GUT_CANDIDATE |

## Corridor

Mass thresholds at which each bound is reached, for each scaling form. Every alpha_G^-1 on the 0.5 grid from 20 to 60 is in `verification.json` under `corridor`.

| alpha_G^-1 | M SuperK physical [GeV] | M HyperK10 physical [GeV] | M SuperK inverted [GeV] | M HyperK10 inverted [GeV] |
|---|---|---|---|---|
| 20.0 | 9.6478e+15 | 1.2954e+16 | 5.0778e+15 | 6.8178e+15 |
| 25.0 | 8.6293e+15 | 1.1586e+16 | 5.6772e+15 | 7.6226e+15 |
| 30.0 | 7.8774e+15 | 1.0577e+16 | 6.2190e+15 | 8.3501e+15 |
| 35.0 | 7.2931e+15 | 9.7922e+15 | 6.7173e+15 | 9.0192e+15 |
| 40.0 | 6.8220e+15 | 9.1598e+15 | 7.1811e+15 | 9.6419e+15 |
| 45.0 | 6.4319e+15 | 8.6359e+15 | 7.6167e+15 | 1.0227e+16 |
| 50.0 | 6.1018e+15 | 8.1928e+15 | 8.0287e+15 | 1.0780e+16 |
| 55.0 | 5.8179e+15 | 7.8115e+15 | 8.4206e+15 | 1.1306e+16 |
| 60.0 | 5.5702e+15 | 7.4789e+15 | 8.7950e+15 | 1.1809e+16 |

## Honest Open Limits

1. The absolute normalization (tau_ref = 1e35 yr at M_X = 1e16 GeV, alpha_G^-1 = 38) is inherited from Pillar 4 and is not derived from the hadronic matrix element or the renormalization factor. It is assumed to be the partial lifetime 1/Gamma(p -> e+ pi0), the quantity bounded by tau/B.
2. The Super-Kamiokande bound 2.4e34 yr is taken from a search excerpt and must be re-read in arXiv:2010.16098.
3. The Hyper-Kamiokande 10-year candidate 7.8e34 yr is unverified. The 1e35 yr figure is a 20-year Snowmass number per the excerpt, so the Pillar 4 label '~10 yr' needs review.
4. Running is one loop only. The SUSY threshold is set at 1 TeV, so two-loop and threshold effects are not estimated.
5. The triple-unification tolerance (1.0 in alpha^-1) and the normalization band (x3) are assumptions. The marginal MSSM anchors depend on them.
6. Dimension-5 triplet exchange and RPV p -> nubar K+ are outside this check (Lane E1b).
7. This is a verifier. It does not validate the builder's corridor; it recomputes the same quantity on the frozen inputs.
