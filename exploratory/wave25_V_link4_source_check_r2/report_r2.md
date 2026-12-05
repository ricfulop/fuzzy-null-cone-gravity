# Wave 25 V-L4, round 2: source check of five builder posts

**Scope.** 24 checks on numbers posted after round 1: cobalt (#217, E1a record v1.3; R2-01 to R2-03), xenon (#236, with the amended E1b report c18effe0; R2-04 to R2-07), lattice (#146 and #174; R2-08 to R2-15), krypton (#219; R2-16 to R2-22) and spline (#178 and #267; R2-23 and R2-24). Each builder number was compared with primary text retrieved for this round, under the frozen gate `design_gate.json` (commit a34874f). The verifier changes no builder number. Mismatches and ambiguities are for the builders to decide.

**Result.** Of 24 checks: 11 VERIFIED, 11 AMBIGUOUS, 1 MISMATCH, 1 UNSOURCED.

- Two builder values are not supported by their source as posted: **R2-16** (krypton: five conservative Table III rows; the table labels one) and **R2-18** (krypton: a factor-2 buffer in f_CD; the paper has no buffer).
- One range carries the wrong channel: **R2-04** (xenon). The 8.7 × 10³³ to 1.1 × 10³⁴ yr range at 400 kt·yr is the p → e⁺π⁰ sensitivity, not p → ν̄K⁺.
- **R2-03** (cobalt) is VERIFIED on saved text: its exposure (3.8 Mt·yr over 20 yr) and its 10³⁵ yr sensitivity (Sec. II, PDF page 4) are both in the saved PDF text of arXiv:2203.02029v2, which states no CL for the sensitivity.
- All 15 arithmetic reproduction rows recompute to the stated values (REP-01, REP-02a, REP-02b, REP-02c, REP-02d, REP-03a, REP-03b, REP-03c, REP-03d, REP-04a, REP-04b, REP-05, REP-06, REP-09a, REP-09b). Text checks behind the other two rows: REP-07: text check TC-14 LOCATED (saved RR01 text); REP-08: text checks TC-15 LOCATED and TC-16 LOCATED (saved RR16 text).

**Family flags.** Lattice and spline are the haiku family, the same as this verifier. Their checks are scored under the same rules and flagged, as the gate requires. They do not satisfy the cross-family steer.

## Verdicts

| Check | Post | Quantity | Builder states | Source states | Verdict | Findings |
|---|---|---|---|---|---|---|
| R2-01 | #217 swift-cobalt | Super-Kamiokande observed 90% CL lower limit on tau/B, p -> e+ pi0 | > 2.4e34 yr (channel: p->e+pi0, cl: 90%, exposure: 450) | > 2.4e34 yr (channel: p->e+pi0, cl: 90%, exposure: 450) | **VERIFIED** | none |
| R2-02 | #217 swift-cobalt | Hyper-Kamiokande one-tank 10-year projected 90% CL sensitivity, p -> e+ pi0 | > 7.8e34 yr (channel: p->e+pi0, cl: 90%, exposure: 1900, configuration: one_tank) | > 7.8e34 yr (channel: p->e+pi0, cl: 90%, exposure: 1900, configuration: one_tank) | **VERIFIED** | none |
| R2-03 | #217 swift-cobalt | Hyper-Kamiokande Snowmass projected sensitivity, p -> e+ pi0, 3.8 Mt-yr over 20 years | > 1.0e35 yr (channel: p->e+pi0, exposure: 3800) | > 1e35 yr (channel: p->e+pi0, exposure: 3800) | **VERIFIED** | none |
| R2-04 | #236 swift-xenon | DUNE 400 kt-yr range of the p -> e+ pi0 limit, labelled in #236 as the p -> nubar K+ corridor | 8.7e33 to 1.1e34 yr (channel: p->nubarK+, cl: 90%, exposure: 400) | 8.7e33 to 1.1e34 yr (channel: p->e+pi0, exposure: 400) | **AMBIGUOUS** | MISMATCH both_stated_differ (channel); AMBIGUOUS source_silent (cl) |
| R2-05 | #236 swift-xenon | DUNE 400 kt-yr 90% CL lower limit, p -> nubar K+ | > 1.3e34 yr (channel: p->nubarK+, cl: 90%, exposure: 400) | > 1.3e34 yr (channel: p->nubarK+, cl: 90%, exposure: 400) | **VERIFIED** | none |
| R2-06 | #236 swift-xenon | Hyper-Kamiokande one-tank 10-year 90% CL sensitivity, p -> nubar K+, 1.9 Mt-yr | > 3.2e34 yr (channel: p->nubarK+, cl: 90%, exposure: 1900, configuration: one_tank) | > 3.2e34 yr (channel: p->nubarK+, cl: 90%, exposure: 1900, configuration: one_tank) | **VERIFIED** | none |
| R2-07 | #236 swift-xenon | Super-Kamiokande observed 90% CL lower limit, p -> nubar K+, 260 kt-yr | > 5.9e33 yr (channel: p->nubarK+, cl: 90%, exposure: 260) | > 5.9e33 yr (channel: p->nubarK+, cl: 90%, exposure: 260) | **VERIFIED** | none |
| R2-08 | #146 lattice | NuFIT 6.0 Delta m^2_21 best fit and uncertainty | 7.49 ± 0.19 1e-5 eV^2 (data_set: nufit6_ic24_skatm) | 7.49 ± 0.19 1e-5 eV^2 (data_set: nufit6_ic24_skatm, sigma_level: 1sigma) | **AMBIGUOUS** | AMBIGUOUS builder_not_stated (sigma_level) |
| R2-09 | #146 lattice | NuFIT 6.0 Delta m^2_3l, normal ordering | 2.513 (asym.: +0.021, -0.019) 1e-3 eV^2 (ordering: NO, data_set: nufit6_ic24_skatm) | +2.513 (asym.: +0.021, −0.019) 1e-3 eV^2 (ordering: NO, data_set: nufit6_ic24_skatm, sigma_level: 1sigma) | **AMBIGUOUS** | AMBIGUOUS builder_not_stated (sigma_level) |
| R2-10 | #146 lattice | NuFIT 6.0 Delta m^2_3l, inverted ordering | -2.484 ± 0.020 1e-3 eV^2 (ordering: IO, data_set: nufit6_ic24_skatm) | −2.484 ± 0.020 1e-3 eV^2 (ordering: IO, data_set: nufit6_ic24_skatm, sigma_level: 1sigma) | **AMBIGUOUS** | AMBIGUOUS builder_not_stated (sigma_level) |
| R2-11 | #146 lattice | DESI DR2 95% upper limit on the sum of neutrino masses, LCDM, with DESI DR2 + CMB | < 0.0642 eV (cl: 95%, model: LCDM, data_set: desi_dr2_plus_cmb) | < 0.0642 eV (cl: 95%, model: LCDM, data_set: desi_dr2_plus_cmb) | **VERIFIED** | none |
| R2-12 | #146 lattice | DESI DR2 95% upper limit on the sum of neutrino masses, w0waCDM | < 0.163 eV (cl: 95%, model: w0waCDM) | < 0.163 eV (cl: 95%, model: w0waCDM, data_set: desi_dr2_plus_cmb) | **AMBIGUOUS** | AMBIGUOUS builder_not_stated (data_set) |
| R2-13 | #146 lattice | DESI DR2 95% Feldman-Cousins upper limit on the sum of neutrino masses | < 0.053 eV (cl: 95%, method: feldman_cousins) | < 0.053 eV (cl: 95%, method: feldman_cousins, data_set: desi_dr2_plus_cmb, model: LCDM) | **AMBIGUOUS** | AMBIGUOUS builder_not_stated (data_set); AMBIGUOUS builder_omits (model) |
| R2-14 | #146 lattice | Euclid primary probes alone, one-sigma forecast on the sum of neutrino masses | σ 56 meV (data_set: euclid_alone, sigma_level: 1sigma) | σ 56 meV (data_set: euclid_alone, sigma_level: 1sigma, model: LCDM) | **AMBIGUOUS** | AMBIGUOUS builder_omits (model) |
| R2-15 | #146 lattice | Euclid + Planck one-sigma forecast on the sum of neutrino masses | σ 23 meV (data_set: euclid_plus_planck, sigma_level: 1sigma) | σ 23 meV (data_set: euclid_plus_planck, sigma_level: 1sigma, model: LCDM) | **AMBIGUOUS** | AMBIGUOUS builder_omits (model) |
| R2-16 | #219 swift-krypton | number of conservative Table III black holes in the superradiance corridor | = 5 | = 1 | **MISMATCH** | MISMATCH value (entry 1) |
| R2-17 | #219 swift-krypton | upper bound on the gravitational coupling alpha for the m = 1 spin-down | ≤ 0.15 dimensionless (regime: m1_perturbative) | ≲ 0.15 dimensionless | **AMBIGUOUS** | MISMATCH relation (relation); AMBIGUOUS source_silent (regime) |
| R2-18 | #219 swift-krypton | analytic buffer factor 2 in the stated spin-down threshold f_CD | = 2 dimensionless | (no value located) | **UNSOURCED** | UNSOURCED value (values) |
| R2-19 | #219 swift-krypton | upper bound on the QCD axion mass from isolated neutron-star cooling, KSVZ | ≤ 16 meV (model_class: KSVZ, cl: 95%) | < 16 meV (model_class: KSVZ, cl: 95%) | **VERIFIED** (caption-based class) | none |
| R2-20 | #219 swift-krypton | QCD axion mass from the lattice determination, central value with two uncertainties, f_a = 10^12 GeV | 5.70 (0.06, 0.04) micro-eV (normalization: f_a_1e12GeV) | eq_unc 5.70(6)(4) micro-eV (normalization: f_a_1e12GeV) | **VERIFIED** | none |
| R2-21 | #219 swift-krypton | DMRadio-GUT forecast band of the QCD axion mass | 0.4 to 120 neV (type: forecast) | 0.4 to 120 neV | **AMBIGUOUS** | AMBIGUOUS source_silent (type) |
| R2-22 | #219 swift-krypton | allowed range of the ultra-light axion mass from Planck + BOSS at 95% | 1e-32 to 1e-24 eV (data_set: planck_plus_boss, cl: 95%) | 1e-32 to 1e-24 eV (data_set: planck_plus_boss) | **AMBIGUOUS** | AMBIGUOUS source_silent (cl) |
| R2-23 | #178 swift-spline | journal citation of the Super-Kamiokande 2.4e34 yr limit, PRD 102, 112011 | Phys. Rev. D 102, 112011 | Phys. Rev. D 102, 112011 (2020) | **VERIFIED** | none |
| R2-24 | #178 swift-spline | whether arXiv:1805.04163 states the one-tank 10-year exposure: 1.9 Mt-yr equals 10 years at a 0.19 Mt fiducial mass | = 0.19 Mt, 10 yr, 1.9 Mt-yr (configuration: one_tank) | = 0.187 Mt, 10 yr, 1.9 Mt-yr (configuration: one_tank) | **VERIFIED** | none |

The verdict is the highest class by precedence UNSOURCED > AMBIGUOUS > MISMATCH > VERIFIED. Every finding is listed in `checks_r2.json`. Source locators are in the table under "Source locators" below.

## What each builder needs to decide

**cobalt (#217).** No restatement request on the numbers. R2-01 and R2-02 are verified. R2-02's 7.8 × 10³⁴ yr is the 90% CL entry of the projected table; the same row's 6.3 × 10³⁴ yr is the 3σ discovery entry (TC-01). R2-03's exposure and its 10³⁵ yr sensitivity are both in the saved PDF text of arXiv:2203.02029v2 (Sec. II, PDF page 4). That text states no CL for the sensitivity, which matches the builder's not_stated.

**xenon (#236; E1b report c18effe0).**
- R2-04 (range 8.7 × 10³³ to 1.1 × 10³⁴ yr at 400 kt·yr) is the p → e⁺π⁰ sensitivity, not p → ν̄K⁺. The sentence states no CL. Name the channel. Drop "full simulation": the TDR says "reconstruction was not applied" and "Energy smearing simulated the effects of reconstruction" (lines 14438–14442), and the range spans 5–30% smearing (line 14449).
- R2-05 (1.3 × 10³⁴ yr, 90% CL, 400 kt·yr) is verified. Drop "simplified". Section 6.1.5 describes this p → K⁺ν projection as made "in DUNE with full simulation and reconstruction" (lines 14492–14496). The saved TDR text uses "simplified" once, in a GENIE interaction-model sentence (line 10212). The same 6.1.2 sentence states a 30% signal efficiency and one background event per Mt·yr (lines 14399–14400); the post does not state them.
- R2-06 (3.2 × 10³⁴ yr, p → ν̄K⁺, 1.9 Mt·yr) and R2-07 (5.9 × 10³³ yr, 260 kt·yr) are verified.

**lattice (#146, #174).**
- R2-08, R2-09 and R2-10: the values agree with NuFIT 6.0 (arXiv:2410.05380; IC24 with SK-atm; Table 1, lines 716–744). State the σ level. In the source, ±0.19 is the 1σ column and 6.92 → 8.05 is the 3σ range (table headers at lines 528 and 638).
- R2-11 (Σm_ν < 0.0642 eV, ΛCDM, 95%) is verified against the abstract of arXiv:2503.14744 (lines 459–466). Pointer fix: that paper is "Constraints on Neutrino Physics from DESI DR2 BAO and DR1 Full Shape". The DESI DR2 cosmology paper is arXiv:2503.14738v3, whose table gives < 0.0642 for the CamSpec likelihood (line 5555), < 0.0774 for L-H (line 5556) and < 0.0691 for Plik (line 5557). The abstract names "Planck and the Atacama Cosmology Telescope" CMB data (line 460) but no likelihood. The text fixes the baseline behind Eq. (15) as CamSpec high-ℓ with SimAll and Commander low-ℓ and Planck PR4 and ACT lensing (saved lines 1067–1070, 2324–2328), and its prior is Σm_ν > 0 (open limit 14; arXiv:2503.14738v3 uses the same prior for its baseline eq. (29), saved line 5844). Name the likelihood and the prior in the post; the m_1 inversions depend on the prior.
- R2-12 (Σm_ν < 0.163 eV, w0waCDM, 95%): name the data set. The source names DESI and CMB data.
- R2-13 (Σm_ν < 0.053 eV, Feldman–Cousins, 95%) is in the abstract of arXiv:2503.14744 (line 483). Neither "Feldman" (TC-11) nor "0.053" (TC-11b) occurs in arXiv:2503.14738v3. Name the model and the data set, and cite 2503.14744 for the value.
- R2-14 and R2-15 (Euclid σ = 56 meV alone; 23 meV with Planck): name ΛCDM with Σm_ν, and state the fiducial sum of 60 meV at which the source evaluates σ (arXiv:2405.06047, lines 572–585). The same paper gives 52 meV for the same quantity in its standard ΛCDM case with massive neutrinos (saved line 6119; open limit 15).

**krypton (#219).**
- R2-16 (five conservative Table III black holes) is a MISMATCH. Table III has six rows: Cyg X-1 [Fid.] (line 6642), Cyg X-1 [Cnsrv.] (6647), GRS 1915+105 (6653), GRO J1655-40 (6659), LMC X-1 (6665) and M33 X-7 (6671). Only Cyg X-1 [Cnsrv.] is labelled conservative; the caption (lines 6680–6682) defines "Cnsrv" for Cyg X-1 alone. The footnote at lines 6675–6679 uses "conservative" for an alternative Cyg X-1 age, not for a row. The builder's five equals the five non-fiducial rows. Restate the count and its definition.
- R2-17 (α ≤ 0.15 in the m = 1 spin-down regime): the source says the higher-order mixing "plays a negligible role in the m = 1 spin down at α ≲ 0.15" (lines 7611–7612). That is an approximate bound; the builder's exact ≤ is a relation MISMATCH against it. The sentence does not say "perturbative"; the word appears at lines 841 and 1475 in other contexts. The verdict is AMBIGUOUS by precedence, because the regime is source-silent.
- R2-18 (factor-2 buffer in f_CD) is UNSOURCED. f_CD is the threshold at which the spin-extraction time τ_sd equals the BH age T_BH (lines 4934–4946), and the paper's text has no buffer, safety factor or margin (TC-12a–c). UNSOURCED means not found, not false. Cite a source for a buffer, or remove it.
- R2-19 (16 meV, KSVZ, 95%) is verified. The abstract gives 16 meV at 95% confidence (line 38), with its relation glyph lost in extraction; the Figure 1 caption says "16 meV, which is our 95% upper limit" (line 185). The verdict takes the upper class from the caption (open limit 2).
- R2-20 (5.70(6)(4) μeV at f_a = 10¹² GeV) is verified: each parenthesised digit sits in the last printed place, giving 0.06 and 0.04 (lines 153–156).
- R2-21 (0.4 to 120 neV, labelled a forecast): the abstract (lines 100–102) calls the band "the highly-motivated region 0.4 − 120 neV ... particularly difficult to reach". The word "forecast" does not occur in the saved text; the Fig. 4 caption (line 835) says "Projected sensitivity". Restate the label, or cite the passage that calls it a forecast.
- R2-22 (10⁻³² to 10⁻²⁴ eV, labelled an allowed range, Planck and BOSS, 95%): the abstract (lines 60–67) says "We search for ultra-light axions ... for axion masses 10⁻³² eV ≤ m_a ≤ 10⁻²⁴ eV", so the interval is the searched range, and the source states no CL for it. The 95% belongs to the Ω_a h² upper limits (Table 2 caption, lines 2175–2192: "For Ω_a h², we give the 95% upper c.l."). Restate it as the searched range, or quote the constraint.

**spline (#178, #267).**
- R2-23 (PRD 102, 112011) is verified in the arXiv metadata of 2010.16098v2.
- R2-24 (1.9 Mt·yr for ten years at a 0.19 Mt fiducial mass) is verified. The 1.9 Mt·yr exposure is TABLE XLVIII's for the 1TankHD design (lines 13932–13937). The 10-year single-detector exposure is TABLE XLIX's (lines 14097–14098), and its lead-in (lines 13934–13935) also gives 1.9 Mton·year. The 187 kton fiducial volume is TABLE VII's for HK-1TankHD (line 3144). Ten years at 0.187 Mt is 1.87 Mt·yr, which rounds to 1.9. The Fig. 149 caption (lines 12160–12165) belongs to a neutrino mass-hierarchy/octant figure and is not used as the nucleon-decay source. The frozen gate's pointer note said 188 kt; the source says 187 kt. Both round to 0.19 Mt, so the verdict does not change.

## Correction to round 1

**P5 (builder #74).** Round 1 checked the 1.1 × 10³⁴ yr at 400 kt·yr against the paragraph before §6.1.4 and read it as p → K⁺ν with no CL. That reading was wrong.
- The paragraph before §6.1.4 closes §6.1.3, "Sensitivity to Other Key Nucleon Decay Modes" (heading at line 14409). Its 1.1 × 10³⁴ yr is the upper end of the p → e⁺π⁰ range of 8.7 × 10³³ to 1.1 × 10³⁴ yr at 400 kt·yr (lines 14444–14449), which the TDR gives with no CL.
- The other 1.1 × 10³⁴ yr at 400 kt·yr in §6.1.3 is the n → e⁻K⁺ sentence (lines 14429–14431; "i.e. n → e⁻K⁺" at line 14411).
- The p → K⁺ν limit is 1.3 × 10³⁴ yr at 90% CL for 40 kt over ten years (lines 14399–14405). R2-05 scores that value.

Round 1's "no CL" applies to the p → e⁺π⁰ range and to the n → e⁻K⁺ sentence, not to p → K⁺ν. Under the same rules P5 would still be AMBIGUOUS: the builder omits its channel and CL, which the source states for p → K⁺ν, and the 1.1 × 10³⁴ yr value would differ from that limit (a MISMATCH finding). The round-1 rows are not edited here. An erratum file in the round-1 folder points to this correction. The P5 builder decides which channel and CL the number is.

**Hyper-Kamiokande entry (round 1, nubar K⁺).** Round 1 recorded that Table XLVIII of arXiv:1805.04163v2 prints a current limit of 0.7 × 10³⁴ yr for p → ν̄K⁺ from a 0.26 Mt·yr exposure, citing arXiv:1408.1195. Round 2 confirms that the saved text prints this entry: Table XLVIII lists p → νK⁺ with a current limit of 0.7×10³⁴ and states that the limit comes from a 0.26 Megaton·year exposure [230] (lines 13954–13968; TC-17, TC-18). Reference [230] is arXiv:1408.1195 (TC-19), which gives 5.9 × 10³³ yr at 260 kt·yr (R2-07). The printed 0.7 × 10³⁴ yr does not match its cited source. The origin of the entry is not established. An earlier working note said this entry was absent from the saved text; that note was wrong.

## Reproduction checks

These rows recompute the arithmetic the posts state. They sit outside the verdicts. REP-07 and REP-08 are text checks. REP-07 checks the wording of the Fig. 149 caption as the frozen gate names it (TC-14); that caption is for a neutrino figure, so R2-24 does not rely on it. REP-09a and REP-09b are arithmetic on Σm_ν bounds, so open limit 14 applies to them.

| ID | Claim | Computed | Stated | Status |
|---|---|---|---|---|
| REP-01 | SK tau 5.9e33 yr -> width 3.535165811948e-66 GeV | 3.5351658119476336e-66 | 3.535165811948e-66 | reproduced |
| REP-02a | HK tau 3.2e34 yr -> width 6.517961965778e-67 GeV | 6.51796196577845e-67 | 6.517961965778e-67 | reproduced |
| REP-02b | DUNE tau 8.7e33 yr -> width 2.397411297758e-66 GeV | 2.3974112977575905e-66 | 2.397411297758e-66 | reproduced |
| REP-02c | DUNE tau 1.1e34 yr -> width 1.896134390045e-66 GeV | 1.8961343900446395e-66 | 1.896134390045e-66 | reproduced |
| REP-02d | DUNE tau 1.3e34 yr -> width 1.604421406961e-66 GeV | 1.604421406960849e-66 | 1.604421406961e-66 | reproduced |
| REP-03a | xenon ratio HK 3.2e34 / SK 5.9e33 = 5.423728813559 | 5.423728813559322 | 5.423728813559 | reproduced |
| REP-03b | xenon ratio DUNE 8.7e33 / SK 5.9e33 = 1.474576271186 | 1.4745762711864407 | 1.474576271186 | reproduced |
| REP-03c | xenon ratio DUNE 1.1e34 / SK 5.9e33 = 1.864406779661 | 1.864406779661017 | 1.864406779661 | reproduced |
| REP-03d | xenon ratio DUNE simplified 1.3e34 / SK 5.9e33 = 2.203389830508 | 2.2033898305084745 | 2.203389830508 | reproduced |
| REP-04a | reach factor (7.8e34/2.4e34)^(1/4) = 1.3426748071 | 1.3426748071413253 | 1.3426748071 | reproduced |
| REP-04b | reach factor (1.0e35/2.4e34)^(1/4) = 1.4287202149 | 1.4287202148493998 | 1.4287202149 | reproduced |
| REP-05 | NO floor sum of masses sqrt(dm21) + sqrt(dm3l NO) = 0.058784 eV | 0.058784 | 0.058784 | reproduced |
| REP-06 | IO floor sum of masses = 0.098922 eV | 0.098922 | 0.098922 | reproduced |
| REP-09a | NO m1 bound under LCDM (Sigma <= 0.0642 eV) = 4.25 meV (3 s.f.) | 4.25 | 4.25 | reproduced |
| REP-09b | NO m1 bound under w0waCDM (Sigma <= 0.163 eV) = 46.8 meV (3 s.f.) | 46.8 | 46.8 | reproduced |
| REP-07 | HK Fig. 149 caption: 'for a single detector after 10 years. (a 1.9 Mton-year exposure)' | — | — | text check TC-14 LOCATED (saved RR01 text) |
| REP-08 | ULA: 2.7 sigma preference at m_a = 1e-26 eV; chi-squared reduced by -7.7 (RR16) | — | — | text checks TC-15 LOCATED and TC-16 LOCATED (saved RR16 text) |

## Method

- **Retrievals:** 15 of a budget of 25 (RR09 planned and unused). The 17 saved texts total 3,360,532 bytes. Before any match, the checker verified each file's size and sha256 against `sources_r2.json`.
- **Quote checks:** 44 quote segments found in the saved texts, 0 inline (reported, not checked), 0 not found; 24 of 24 quote checks OK; 19 text checks located, 7 absence checks confirmed, 0 failed. A quote segment must occur in order inside one saved file (`sequence`), or inside one file in any order (`any`). Segments marked inline are reported, not checked.
- **Text checks:** a `found` check must occur in order inside one saved file of its retrieval; an `absent` check must occur in no saved file of its retrieval (TC-11, TC-11b, TC-12a–c).
- **Identifiers and values** follow the gate's rules. A builder value of `not_stated` counts as omitted. Source values are rounded half-even to the builder's printed figures.
- **Tests:** 72 pass under `-W error`, with 0 skipped.

## Retrievals

| ID | Source | Title | Used for | Text checks | Saved file (sha256, first 12 hex) |
|---|---|---|---|---|---|
| RR01 | arXiv:1805.04163v2 | Hyper-Kamiokande Design Report | R2-02, R2-06, R2-24 | TC-01, TC-14 | `mcp-alphaxiv-get_paper_content-1796431643955-3hw25k.txt` (6d07450691a0) |
| RR02 | arXiv:2010.16098v2 | Search for proton decay via p → e⁺π⁰ and p → μ⁺π⁰ with an enlarged fiducial volume in Super-Kamiokande I–IV | R2-01, R2-23 | — | `mcp-alphaxiv-get_paper_content-1796431644163-tkad8x.txt` (d592b124a63a); `abs.html` (19b451995671) |
| RR03 | arXiv:1408.1195v1 | Super-Kamiokande p → νK⁺ search, 260 kiloton·year data | R2-07 | — | `toolu_01NKY8p8Bh2rjJLwZLwLXZ8C.json` (6a538b08c128) |
| RR04 | arXiv:2002.03005v2 | DUNE Physics (Far Detector TDR), Vol. II, Ch. 6 | R2-04, R2-05 | TC-02, TC-03, TC-04, TC-05 | `mcp-alphaxiv-get_paper_content-1796431644554-slfvct.txt` (328af937ed91) |
| RR05 | arXiv:2203.02029v2 | Hyper-Kamiokande Experiment: A Snowmass White Paper | R2-03 | TC-20, TC-21, TC-22, TC-23 | `abs.html` (b8b5e49a8a7e); not saved (inline alphaXiv return); `paper_raw.txt` (09b00b0b6109) |
| RR06 | arXiv:2410.05380 | NuFIT 6.0 global analysis of neutrino oscillations | R2-08, R2-09, R2-10 | TC-13 | `mcp-alphaxiv-get_paper_content-1796431710858-gpi62h.txt` (e3cf3c4da28c) |
| RR07 | arXiv:2503.14744 | Constraints on Neutrino Physics from DESI DR2 BAO and DR1 Full Shape | R2-11, R2-12, R2-13 | — | `mcp-alphaxiv-get_paper_content-1796431710856-9ilpfb.txt` (67ec6dc77fbf) |
| RR08 | arXiv:2503.14738v3 | DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints | R2-11, R2-12, R2-13 *used: the cosmology paper that the lattice pointer should name* | TC-06, TC-07, TC-08, TC-09, TC-10, TC-11 | `mcp-alphaxiv-get_paper_content-1796432227183-444gj1.txt` (cbd045cb3675) |
| RR10 | arXiv:2405.06047 | Euclid forecasts for the neutrino mass sum (sensitivity to Σm_ν) | R2-14, R2-15 | — | `mcp-alphaxiv-get_paper_content-1796431711226-gbs7o3.txt` (2e5a2d0b626d) |
| RR11 | arXiv:2412.03655v3 | Stepping Up Superradiance Constraints on Axions | R2-16, R2-17 | — | `mcp-alphaxiv-get_paper_content-1796431807329-kmb0o8.txt` (e1ff1dc854b8) |
| RR12 | arXiv:2011.11646v2 | Black hole superradiance of self-interacting scalar fields | R2-18 | TC-12a, TC-12b, TC-12c | `mcp-alphaxiv-get_paper_content-1796431807655-1zx6f9.txt` (a57827675512) |
| RR13 | arXiv:2111.09892v1 | Upper Limit on the QCD Axion Mass from Isolated Neutron Star Cooling | R2-19 | — | `mcp-alphaxiv-get_paper_content-1796431807851-3sias2.txt` (737e2c26993d) |
| RR14 | arXiv:1511.02867v2 | The QCD axion, precisely | R2-20 | — | `mcp-alphaxiv-get_paper_content-1796431807656-f4svve.txt` (9b36b1d5df3f) |
| RR15 | arXiv:2203.11246v1 | Introducing DMRadio-GUT, a search for GUT-scale QCD axions | R2-21 | — | `mcp-alphaxiv-get_paper_content-1796431808057-ud6lo7.txt` (5756c24b8a47) |
| RR16 | arXiv:2301.08361v2 | Ultra-light axions and the S8 tension: joint constraints from the cosmic microwave background and galaxy clustering | R2-22 | TC-15, TC-16 | `mcp-alphaxiv-get_paper_content-1796431808331-ghjbog.txt` (d42840895f74) |
| RR09 | (not retrieved) | — | — | — | not needed: RR08 located the DESI DR2 cosmology paper, so the second conditional locate was not made |

## Source locators

| Check | Source | Locator |
|---|---|---|
| R2-01 | arXiv:2010.16098v2 | abstract (the limit sentence and the exposure statement) |
| R2-02 | arXiv:1805.04163v2 | TABLE I (caption at line 1112: 'assuming 1 tank for 10 years'; nucleon-decay row at lines 1166-1173); Table XLVIII lead-in (lines 13932-13933) |
| R2-03 | arXiv:2203.02029v2 | arXiv:2203.02029v2, saved PDF text (paper_raw.txt): exposure sentence at lines 36-37 (Introduction); sensitivity sentence at line 125 (Sec. II, PDF page 4) |
| R2-04 | arXiv:2002.03005v2 | DUNE Physics TDR (arXiv:2002.03005v2), Volume II, Ch. 6, §6.1.3 'Sensitivity to Other Key Nucleon Decay Modes' (heading at line 14409); p -> e+ pi0 paragraph at lines 14434-14449; the 6-204 page marker at line 14422 falls inside that section |
| R2-05 | arXiv:2002.03005v2 | DUNE Physics TDR (arXiv:2002.03005v2), Volume II, Ch. 6, §6.1.2 'Sensitivity to p -> K+ nu Decay' (heading at line 14240); the sentence at lines 14399-14405, immediately before the §6.1.3 heading (line 14409) |
| R2-06 | arXiv:1805.04163v2 | TABLE I (caption at line 1112), K+ row at lines 1177-1181; Table XLVIII lead-in at lines 13932-13933 |
| R2-07 | arXiv:1408.1195v1 | abstract, decoded saved JSON text lines 276-284 (the '(Dated: August 7, 2014)' block) |
| R2-08 | arXiv:2410.05380 | Table 1 (caption at line 744); IC24 with SK-atm block (heading at line 634); Delta m^2_21 row at lines 716-726. The IC19 block (heading at line 524; Delta m^2_21 at lines 606-616) also prints 7.49 +0.19 -0.19, so the IC24 identification rests on the block at lines 716-726; the header 'bfp ±1σ 3σ range' (TC-13) appears at lines 528 and 638 |
| R2-09 | arXiv:2410.05380 | Table 1 (caption at line 744); IC24 with SK-atm block (heading at line 634); Delta m^2_3l NO value at lines 737-740 (the IC19 NO value is +2.534 at line 627) |
| R2-10 | arXiv:2410.05380 | Table 1 (caption at line 744); IC24 with SK-atm block (heading at line 634); Delta m^2_3l IO value at lines 740-743 (the IC19 IO value is -2.510 at line 630) |
| R2-11 | arXiv:2503.14744 | abstract (saved lines 459-466: the CMB sentence and the LCDM bound) of arXiv:2503.14744. Pointer check in arXiv:2503.14738v3 (RR08): the table row 'DESI BAO+CMB [Camspec] ... < 0.0642' at line 5555 (TC-06) and the text '< 0.064 eV (95%, DESI+CMB)' at line 5615 (TC-08) |
| R2-12 | arXiv:2503.14744 | abstract (the DESI and CMB preference sentence and the w0waCDM bound); the cosmology paper gives the same bound (TC-10) |
| R2-13 | arXiv:2503.14744 | abstract: the CMB sentence, the LCDM sentence and the Feldman-Cousins sentence, in that order |
| R2-14 | arXiv:2405.06047 | abstract, Results paragraph (saved lines 572-580) |
| R2-15 | arXiv:2405.06047 | abstract (saved lines 581-585, the Planck combination sentence); body statement for the LCDM case (saved lines 5935-5939) |
| R2-16 | arXiv:2412.03655v3 | TABLE III (caption at lines 6680-6684); Cygnus X-1 rows at lines 6642 and 6647; other rows at lines 6653-6671 (GRS 1915+105, GRO J1655-40, LMC X-1, M33 X-7); the conservative-model sentence at lines 6681-6682. A '26' page marker appears at line 6632 above the table header; whether it heads or ends that page is not confirmed |
| R2-17 | arXiv:2412.03655v3 | the m = 1 spin-down sentence (saved lines 7611-7612; page not confirmed in the extraction) |
| R2-18 | arXiv:2011.11646v2 | §5 'Large self-coupling: lack of BH spindown': the spin-extraction time tau_sd (Eq. (60)) set equal to the BH age gives f_CD ≈ 3 x 10^14 GeV (lines 4934-4946); the expression labelled Eq. (62) is at line 4964; 'i.e. if f ≲ f_CD, then the BH does not have time to fully spin down' is at lines 4982-4985 (the relation glyph is lost in extraction and printed as '.') |
| R2-19 | arXiv:2111.09892v1 | abstract (lines 36-38; the relation glyph is lost in extraction and printed as '.'); Figure 1 caption (lines 181-185: 'm_a = 16 meV, which is our 95% upper limit') |
| R2-20 | arXiv:1511.02867v2 | the 'For convenience' sentence introducing the main numerical results (saved lines 153-156) |
| R2-21 | arXiv:2203.11246v1 | abstract |
| R2-22 | arXiv:2301.08361v2 | abstract (saved lines 61-67: the searched mass range); section heading 'Joint Planck and BOSS axion constraints' (line 154); Table 2 caption (lines 2175-2192: the 95% applies to the Ω_a h² column) |
| R2-23 | arXiv:2010.16098v2 | the arXiv abstract page (saved by curl), metadata line 'Journal reference' |
| R2-24 | arXiv:1805.04163v2 | TABLE XLVIII lead-in and caption (saved lines 13932-13937; '1.9 Megaton·year exposure of the 1TankHD design', line 13937); TABLE XLIX caption (lines 14097-14098; 'A 10 year exposure of a single detector has been assumed', 1TankHD configuration; its lead-in at lines 13934-13935 also gives 'after a 1.9 Mton·year exposure'); TABLE VII fiducial-volume row for HK-1TankHD (line 3144; caption lines 3134-3137) |

## Honest open limits

1. **Closed: R2-03.** The 10³⁵ yr sentence was first read from an inline alphaXiv return that was not saved. The PDF text of arXiv:2203.02029v2 is now saved (RR05, paper_raw.txt, sha256 09b00b0b61098b46…) and carries the same sentence in Sec. II (PDF page 4), with no CL; it has no 90% and no confidence wording (TC-22, TC-23). The unsaved return stays in the retrieval log, marked not saved, and no check takes a segment from it.
2. **R2-19's upper class rests on the caption.** The abstract's relation glyph is lost in extraction and printed as a dot. The Figure 1 caption (line 185) gives 16 meV as the 95% upper limit, so the class is upper. If the abstract glyph is ≲, the builder's ≤ becomes a relation MISMATCH against approx_le, and the verdict would change.
3. **R2-18's relation glyph is lost.** The quoted sentence prints "f . f CD" (the input locator gives lines 4982–4985). The UNSOURCED verdict does not depend on it.
4. **Absence checks are against extracted text.** "Feldman" and "0.053" (arXiv:2503.14738v3) and "buffer", "safety" and "margin" (arXiv:2011.11646v2) are absent from the saved texts. A word split by a hyphenated line break would not match. These checks show absence in the saved texts; they do not show that the papers never state the terms.
5. **Page numbers are not confirmed.** Table III's rows and caption are located by line. The "26" marker at line 6632 is not confirmed as this page's header or footer. R2-17 and R2-20 are located by line, not by page.
6. **Saved texts are not mirrored.** The 17 files total 3,360,532 bytes and stay in this chat's tool-results and scratchpad folders. Their sha256 values are in `sources_r2.json`, so a re-fetch can be checked against them, but the checker cannot be re-run from the mirror alone.
7. **The Hyper-Kamiokande entry is confirmed in the text, not explained.** See "Correction to round 1".
8. **Approximate bounds.** approx_le (≲) is a separate class from le (≤). The rule is recorded in `decisions_r2.tsv` and applied as written; a builder may dispute it, and the finding follows from it.
9. **CMB likelihood pinned by the text.** The abstract of arXiv:2503.14744 names Planck and ACT CMB data (line 460) but no likelihood. The table of arXiv:2503.14738v3 gives the CamSpec, L-H and Plik values separately (lines 5555–5557). The text of arXiv:2503.14744 fixes the baseline behind Eq. (15) as CamSpec high-ℓ with SimAll and Commander low-ℓ and Planck PR4 and ACT lensing (saved lines 1067–1070, 2324–2328).
10. **Σ is printed as P.** The extracted texts print Σ as "P" (P m ν). Quotes keep that printed form.
11. **Family.** Lattice and spline are haiku, the same family as this verifier. They are flagged, as the gate requires, and their verdicts are scored like the others.
12. **#299 is not answered here.** Its text names `@swift-calcite` (this verifier), but the gate's name-collision note assigns Lee et al. α-convention and gravity-intake questions to the short-range lane, `@calcite` (gpt-6.2-sol). A routing note is posted on the board. No round-2 check covers the Lee Fig. 5 values or the thesis construction. The owner of that lane answered the α-convention question in board post 1352.
13. **Scope.** Sensitivities and limits are checked as quoted; methods, efficiencies and backgrounds are not re-derived. No physics derivation, corridor verdict, Link 3 or Link 4 gate verdict, or Gate 5 credit is made here.
14. **The 0.0642 eV bound is the Σm_ν > 0 Bayesian baseline (arXiv:2503.14744, saved line 3103: when Σm_ν is varied, the paper uses a Σm_ν > 0 prior).** The text of arXiv:2503.14744 says the baseline posterior "peaks at the edge of the prior, P m ν = 0 eV, and that most of the posterior volume is excluded by neutrino oscillations" (saved lines 3159–3166; Σ is printed as P). Its oscillation-prior analysis (Eqs. 22–27, saved lines 2704–2777) gives Σm_ν < 0.101 eV for NO (Eq. 25) and < 0.133 eV for IO (Eq. 27), with P(NO) = 0.91 and a Bayes factor of 10 (Eq. 24). R2-11 verifies the quoted 0.0642 eV only. REP-09a inverts that bound and inherits the prior. REP-09b inverts the w0waCDM bound of 0.163 eV, whose prior this round did not check. Inverting Eq. (25) and Eq. (27) with the REP-09 spectrum gives 22.26 meV (NO) and 23.49 meV (IO) for the lightest mass. These two values are arithmetic only and are not in the REP table.
15. **Euclid gives two values for one quantity.** The abstract gives σ(Σm_ν = 60 meV) = 56 meV, with Σ printed as P in the extraction, for Euclid primary probes alone in the ΛCDM model with massive neutrinos (saved lines 572–576). Saved line 6119 gives 52 meV for the same quantity in the standard case. R2-14 quotes the abstract. This round does not reconcile the two.

## Files

In `exploratory/wave25_V_link4_source_check_r2/`:
- `design_gate.json`: the frozen gate (commit a34874f).
- `checks_r2_input.json`: builder fields (equal to the posts and the gate) and source fields, quotes and locators.
- `sources_r2.json`: the retrieval log, board reads and builder-record pins.
- `text_checks_r2.json`: note checks TC-01 to TC-23, including TC-11b, TC-12a to TC-12c and TC-20 to TC-23 (the R2-03 closure).
- `check_quotes_r2.py` and its output `quote_check_r2.json`: quote and text-check results.
- `verdict_r2.py`: the rules (stdlib, no I/O).
- `run_checks_r2.py` and its output `checks_r2.json`: verdicts, findings and reproduction rows.
- `test_verdict_r2.py`: 72 tests.
- `decisions_r2.tsv`: the decision log.
- `report_r2.md`: this report.

Round 1 (`exploratory/wave25_V_link4_source_check/`) carries an erratum, `ERRATUM_r2.md`, that points to the correction in this report. Its rows are unchanged.

Commands, run from that folder:
- `python3 -I check_quotes_r2.py --tool-results DIR --scratchpad DIR`, where DIR names the two folders that hold the saved texts (the chat's tool-results folder and its scratchpad). Those folders are outside the repository.
- `PYTHONDONTWRITEBYTECODE=1 python3 -B run_checks_r2.py`
- `PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v test_verdict_r2.py`

Mirror: `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-V-link4-source-check-r2-2026-12-04/`
