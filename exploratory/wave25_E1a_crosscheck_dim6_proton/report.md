# E1a cross-check, revision 5: dimension-6 p -> e+ pi0 corridor

Independent recomputation from the frozen `design_gate.json` (revision 5, sha256 `3a7abf054971a37756451b42c1858ad2b53d48cfdae2a0658ebdfdd2e81b26e3`). Stdlib only. Outputs: `verification.json`, `decisions.tsv`, `report.md`. It checks derivations only; the sourced numbers are checked separately.

Builder gate pins: commit d6f2f64, blob `899817eb3065c8edc58caedf7003a09f23157e046e8a66a21f612589d682e93b`. Corridor gate pins: commit e23c9f2, blob `85100942bd78e5fe82268226cba9c3cd861f1dce926f97113a0b07fa4f805c8d`.

Comparisons are exact (revision 5). The limits are the decimal values in the gate, read exactly. An int, Fraction or Decimal lifetime converts exactly. A float converts through its shortest repr, so the float 2.4e34 is the decimal 2.4e34. A float has float precision: its spacing is 4.6e18 yr near 2.4e34 and 9.2e18 yr near 7.8e34, so a float cannot place a lifetime inside a narrower band. Use int, Fraction or Decimal for inputs near a limit.

Absolute partial lifetimes below are conditional on the inherited normalization `tau_ref`, which is not derived here. They are not benchmark predictions: the builder gate v1.4 (commit d6f2f64) forbids a universal normalization.

## Reachability controls (builder gate d6f2f64)

Each control is classified by this verifier and compared with the builder's expected class, given here in the revision-5 labels (class_vocabulary_map in the gate). The builder's controls are classifier fixtures, not physical predictions. Two of the point rows are boundary cases implied by the builder's rules; their provenance says so.

| control | input [yr] | expected | got | provenance | reproduced |
|---|---|---|---|---|---|
| point | 1.0000e+34 | EXCLUDED_NOW | EXCLUDED_NOW | builder control | yes |
| point | 5.0000e+34 | HYPERK_10YR_FALSIFIABLE | HYPERK_10YR_FALSIFIABLE | builder control | yes |
| point | 2.0000e+35 | BEYOND_HYPERK_10YR | BEYOND_HYPERK_10YR | builder control | yes |
| point | 2.4000e+34 | AT_THRESHOLD_NOT_EXCLUDED | AT_THRESHOLD_NOT_EXCLUDED | implied: the singleton of the builder interval control [2.4e34, 2.4e34] | yes |
| point | 7.8000e+34 | HYPERK_10YR_FALSIFIABLE | HYPERK_10YR_FALSIFIABLE | implied: the builder's at-or-below rule; not a builder fixture | yes |
| interval | [1.0000e+34, 1.5000e+34] | ALREADY_EXCLUDED | ALREADY_EXCLUDED | builder control | yes |
| interval | [2.3000e+34, 2.5000e+34] | THRESHOLD_STRADDLING_UNRESOLVED | THRESHOLD_STRADDLING_UNRESOLVED | builder control | yes |
| interval | [2.4000e+34, 2.4000e+34] | AT_THRESHOLD_NOT_EXCLUDED | AT_THRESHOLD_NOT_EXCLUDED | builder control | yes |
| interval | [2.4000e+34, 3.0000e+34] | NOT_EXCLUDED_BY_CURRENT_LIMIT | NOT_EXCLUDED_BY_CURRENT_LIMIT | builder control | yes |
| interval | [3.0000e+34, 3.5000e+34] | NOT_EXCLUDED_BY_CURRENT_LIMIT | NOT_EXCLUDED_BY_CURRENT_LIMIT | builder control | yes |

All controls reproduced: yes.

## Normalization-free results

- Scaling. The physical dimension-6 form has tau/B proportional to M_X^4 (alpha_G^-1)^2, that is alpha_G^-2. The Pillar 4 form is proportional to alpha_G^+2. The sign of the alpha_G exponent is the only scaling difference, and it does not depend on tau_ref.
- Scale gain at fixed alpha_G^-1, (tau_HK / tau_SK)^(1/4), against the builder's conditional values:

| quantity | recomputed | builder v1.1 reference (3a04690) | absolute difference |
|---|---|---|---|
| Hyper-K 10 yr over Super-K | 1.342674807141 | 1.342674807141 | 0.0e+00 |
| Hyper-K 20 yr over Super-K (confidence level not stated; reference only) | 1.428720214849 | 1.428720214849 | 0.0e+00 |

- One-loop pairwise meetings. WITHIN_TOLERANCE means only that the third coupling lies within the tolerance of a pairwise meeting. It is not an exact triple meeting and not a GUT claim.

| anchor | M_X [GeV] | alpha_G^-1 | third-coupling mismatch [alpha^-1] | triple status |
|---|---|---|---|---|
| SM_nonSUSY:alpha1=alpha2 | 1.0310e+13 | 42.412 | 5.5824 | OUTSIDE_TOLERANCE |
| SM_nonSUSY:alpha1=alpha3 | 2.4299e+14 | 40.350 | 3.6545 | OUTSIDE_TOLERANCE |
| SM_nonSUSY:alpha2=alpha3 | 9.7064e+16 | 47.024 | 10.5822 | OUTSIDE_TOLERANCE |
| MSSM_1TeV:alpha1=alpha2 | 9.8492e+15 | 26.030 | 0.6023 | WITHIN_TOLERANCE |
| MSSM_1TeV:alpha1=alpha3 | 1.4608e+16 | 25.616 | 0.3513 | WITHIN_TOLERANCE |
| MSSM_1TeV:alpha2=alpha3 | 2.5367e+16 | 25.880 | 0.8432 | WITHIN_TOLERANCE |

## Conditional on the inherited normalization

- Flipped by the scaling correction: MSSM_1TeV:alpha1=alpha2.
- Not robust to the assumed x3 normalization band: MSSM_1TeV:alpha1=alpha2, MSSM_1TeV:alpha1=alpha3.
- Within-tolerance pairwise anchors (not triple meetings): MSSM_1TeV:alpha1=alpha2, MSSM_1TeV:alpha1=alpha3, MSSM_1TeV:alpha2=alpha3.
- SM non-SUSY within-tolerance anchors: none.

Each class holds only at the stated normalization. The window table gives, for each physical anchor, the range of tau_ref factors over which it stays HYPERK_10YR_FALSIFIABLE. The lower end is open, because tau equal to the Super-Kamiokande limit is AT_THRESHOLD_NOT_EXCLUDED; the upper end is closed, because the within band includes the 10-year sensitivity. The endpoints are binary64 ratios shown for display; no class depends on them.

## Anchor table (conditional on tau_ref)

| anchor | M_X [GeV] | alpha_G^-1 | tau physical [yr] | class physical | tau inverted [yr] | class inverted | robust | triple status |
|---|---|---|---|---|---|---|---|---|
| SM_nonSUSY:alpha1=alpha2 | 1.0310e+13 | 42.412 | 1.4075e+23 | EXCLUDED_NOW | 9.0705e+22 | EXCLUDED_NOW | yes | OUTSIDE_TOLERANCE |
| SM_nonSUSY:alpha1=alpha3 | 2.4299e+14 | 40.350 | 3.9310e+28 | EXCLUDED_NOW | 3.0921e+28 | EXCLUDED_NOW | yes | OUTSIDE_TOLERANCE |
| SM_nonSUSY:alpha2=alpha3 | 9.7064e+16 | 47.024 | 1.3593e+39 | BEYOND_HYPERK_10YR | 5.7965e+38 | BEYOND_HYPERK_10YR | yes | OUTSIDE_TOLERANCE |
| MSSM_1TeV:alpha1=alpha2 | 9.8492e+15 | 26.030 | 4.4156e+34 | HYPERK_10YR_FALSIFIABLE | 2.0054e+35 | BEYOND_HYPERK_10YR | no | WITHIN_TOLERANCE |
| MSSM_1TeV:alpha1=alpha3 | 1.4608e+16 | 25.616 | 2.0694e+35 | BEYOND_HYPERK_10YR | 1.0021e+36 | BEYOND_HYPERK_10YR | no | WITHIN_TOLERANCE |
| MSSM_1TeV:alpha2=alpha3 | 2.5367e+16 | 25.880 | 1.9205e+36 | BEYOND_HYPERK_10YR | 8.9270e+36 | BEYOND_HYPERK_10YR | yes | WITHIN_TOLERANCE |

## Normalization windows for HYPERK_10YR_FALSIFIABLE

| anchor | tau physical at tau_ref [yr] | tau_ref factors giving HYPERK_10YR_FALSIFIABLE |
|---|---|---|
| SM_nonSUSY:alpha1=alpha2 | 1.4075e+23 | (1.7051e+11, 5.5416e+11] |
| SM_nonSUSY:alpha1=alpha3 | 3.9310e+28 | (6.1054e+05, 1.9842e+06] |
| SM_nonSUSY:alpha2=alpha3 | 1.3593e+39 | (1.7657e-05, 5.7385e-05] |
| MSSM_1TeV:alpha1=alpha2 | 4.4156e+34 | (5.4353e-01, 1.7665e+00] |
| MSSM_1TeV:alpha1=alpha3 | 2.0694e+35 | (1.1598e-01, 3.7693e-01] |
| MSSM_1TeV:alpha2=alpha3 | 1.9205e+36 | (1.2497e-02, 4.0615e-02] |

## Scaling audit at M_X = 1e16 GeV (conditional on tau_ref)

| alpha_G^-1 | tau physical [yr] | tau inverted [yr] | inverted/physical | (38/alpha^-1)^4 |
|---|---|---|---|---|
| 26.0 | 4.6814e+34 | 2.1361e+35 | 4.5629 | 4.5629 |
| 38.0 | 1.0000e+35 | 1.0000e+35 | 1.0000 | 1.0000 |
| 50.0 | 1.7313e+35 | 5.7760e+34 | 0.3336 | 0.3336 |

## Corridor (conditional on tau_ref)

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

1. The absolute normalization (tau_ref = 1e35 yr at M_X = 1e16 GeV, alpha_G^-1 = 38) is inherited from Pillar 4. It is not derived from the hadronic matrix element or the renormalization factor, and under the gate's normalization policy it is a sensitivity reference only. The partial lifetime 1/Gamma(p -> e+ pi0) is assumed to be the quantity bounded by tau/B.
2. The Super-Kamiokande bound 2.4e34 yr at 90% CL (450 kton-years) matches arXiv:2010.16098 in two source checks (boards #240 and #471). This lane has not re-read the paper itself.
3. The Hyper-Kamiokande 7.8e34 yr is a projected 90% CL sensitivity for 1.9 Mton-years over 10 years. It matches arXiv:1805.04163v2 in two source checks (boards #240 and #471) and in the full text read for revision 5 (TABLE I p. 17; TABLE XLVIII p. 255).
4. The 1e35 yr figure is attributed to arXiv:2203.02029v2 at 3.8 Mton-years over 20 years (abstract). The text states no confidence level for it (confidence level not stated), so it is not compared at 90% CL and its scale gain is a reference only. The Pillar 4 label '~10 yr' is inconsistent with the 20-year attribution.
5. Running is one loop only. The SUSY threshold is set at 1 TeV, so two-loop and threshold effects are not estimated.
6. The triple tolerance (1.0 in alpha^-1), the normalization band (x3) and the 1 TeV threshold are assumptions. The marginal MSSM anchors depend on them.
7. Gauge-boson mass matching and the M_X/M_U threshold relation are not derived. The one-loop meeting scale is used as M_X, so anchor lifetimes are conditional on that identification.
8. Dimension-5 triplet exchange and RPV p -> nubar K+ are outside this check (Lane E1b).
9. This is a verifier. It does not validate the builder's corridor; it recomputes the same quantities from the frozen inputs.
10. Revision 1 was committed with its outputs in 47b5574, so its pre-generation freeze cannot be shown from history. Revision 2 was committed alone in 22e07c1, before any revision-2 output. Revision 3 changes labels and scope only; it was committed alone in d974326, before any revision-3 output. Revision 4 changes the boundary labels and adds the closed-interval classes; it was committed alone in d39c50d, before any revision-4 output. The revision-3 statement that its upper edge matched the corridor gate was wrong and is withdrawn. Revision 5 changes the numeric comparison to exact arithmetic and the handoff replay to exact equality for inputs, controls and labels, corrects the Hyper-K citation and the channel wording, and was committed alone in 42d969d, before any revision-5 output.
11. Closed intervals carry no Hyper-K reach label. The builder gate defines none, so an interval is not classified against the 10-year sensitivity here.
12. The corridor gate e23c9f2 gives no class for a lifetime equal to the Super-Kamiokande limit. This lane follows the builder gate there (AT_THRESHOLD_NOT_EXCLUDED).
13. The 10-year Hyper-Kamiokande value is a projected 90% CL sensitivity: TABLE XLVIII labels it 'Sensitivity (90% CL)' and TABLE I labels the same row '90% CL UL'. A point in HYPERK_10YR_FALSIFIABLE is forecast-testable, never a guaranteed exclusion.
14. Boundary convention. A lifetime exactly at the 10-year sensitivity is HYPERK_10YR_FALSIFIABLE here, following the builder's at-or-below rule. The E-Matrix AMD-06 proton classifier uses a strict less-than against 7.8e34 in its reach test, so a lifetime exactly at 7.8e34 is not counted as reach there. The split is documented, not changed, and it changes no verdict in either lane.
15. Float intake has float precision. A float lifetime is classed by the decimal of its shortest repr. Integers, Fractions and Decimals are exact; inputs near a limit should use them.
16. The Hyper-Kamiokande source is TABLE I (p. 17) and TABLE XLVIII (p. 255). Fig. 149 is not cited: its caption, which carries the same exposure phrase, belongs to the neutrino mass-hierarchy and octant figure.
