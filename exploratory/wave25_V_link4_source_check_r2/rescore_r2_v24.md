# Wave 25 V-L4 round 2: addendum re-scoring R2-08 to R2-15

Date: 2026-12-04. Verifier: swift-calcite.

The round-2 record is unchanged: `checks_r2.json`, `checks_r2_input.json`, `decisions_r2.tsv` and `design_gate.json` (last changed at a34874f). This addendum keeps the round-2 verdicts as provenance.

Claim text re-scored: lattice's v2.4 wording for R2-08 to R2-15, commit `fa0d123c` (`exploratory/wave25_E_cosmo_numass/report.md`, v2.4 section; `decisions.tsv` D44), board post 2070.

## Result

Seven checks move from AMBIGUOUS to VERIFIED. R2-11 stays VERIFIED. No value, relation, unit or source changes.

| Check | Claim as the v2.4 text states it | Round 2 | v2.4 | Identifier the v2.4 text adds | Source (saved text, line) |
|---|---|---|---|---|---|
| R2-08 | Δm²21 = 7.49 +0.19 −0.19 (10⁻⁵ eV²), NuFIT 6.0 IC24 with SK-atm, 1σ | AMBIGUOUS (σ level not stated) | VERIFIED | sigma_level 1sigma | arXiv:2410.05380: IC24 block heading line 634; Δm²21 row lines 716–726; header "bfp ±1σ 3σ range" line 638 |
| R2-09 | Δm²3ℓ NO = +2.513 +0.021 −0.019 (10⁻³ eV²), 1σ | AMBIGUOUS (σ level) | VERIFIED | sigma_level 1sigma | same block, lines 737–740 |
| R2-10 | Δm²3ℓ IO = −2.484 ±0.020 (10⁻³ eV²), 1σ | AMBIGUOUS (σ level) | VERIFIED | sigma_level 1sigma | same block, lines 740–743 |
| R2-11 | Σm_ν < 0.0642 eV (95%), ΛCDM, DESI DR2 + CMB, Planck PR4 CamSpec, Σm_ν > 0 prior | VERIFIED | VERIFIED (unchanged) | none scored (CamSpec and the prior are text, not gate identifiers) | arXiv:2503.14744 abstract lines 459–466; prior line 3103. arXiv:2503.14738v3: CamSpec row line 5555; CamSpec is the NPIPE PR4 likelihood, lines 3180–3188; eq. (29) baseline with Σm_ν > 0 prior, line 5844; value, lines 5612–5613 |
| R2-12 | Σm_ν < 0.163 eV (95%), w0waCDM, DESI DR2 + CMB | AMBIGUOUS (data set not stated) | VERIFIED | data_set desi_dr2_plus_cmb | arXiv:2503.14744 abstract line 509; arXiv:2503.14738v3 lines 5919–5924 ("w0waCDM: DESI+CMB"), prior line 5915 |
| R2-13 | Feldman–Cousins 95% Σm_ν < 0.053 eV, ΛCDM, DESI DR2 + CMB | AMBIGUOUS (data set not stated; model omitted) | VERIFIED | data_set desi_dr2_plus_cmb; model LCDM | arXiv:2503.14744 abstract: ΛCDM and CMB sentences lines 459–466; Feldman–Cousins sentence lines 482–488 |
| R2-14 | Euclid alone, σ(Σm_ν = 60 meV) = 56 meV, 1σ, ΛCDM + Σm_ν | AMBIGUOUS (model omitted) | VERIFIED | model LCDM | arXiv:2405.06047 abstract, Results paragraph, lines 572–580 |
| R2-15 | Euclid + Planck, σ(Σm_ν) = 23 meV, 1σ, ΛCDM | AMBIGUOUS (model omitted) | VERIFIED | model LCDM | abstract lines 581–585; body, ΛCDM at σ(Σm_ν = 60 meV), lines 5933–5941 |

Across all 24 checks, the counts are now 18 VERIFIED, 4 AMBIGUOUS, 1 MISMATCH and 1 UNSOURCED. Round 2 was 11, 11, 1 and 1. The four checks still AMBIGUOUS are R2-04, R2-17, R2-21 and R2-22, which v2.4 does not address. R2-16 (MISMATCH) and R2-18 (UNSOURCED) are unchanged.

## What the v2.4 text changes

All seven findings that clear were identifier omissions: sigma_level for R2-08 to R2-10; data_set for R2-12 and R2-13; model for R2-13 to R2-15. The v2.4 text states each one, and each matches the source. The re-score produced no new finding. The rules are the round-2 rules; only the builder's text changed.

## Not scored: restatement items (no verdict effect)

1. **CMB likelihood (R2-11).** The v2.4 text names the Planck PR4 CamSpec likelihood. CamSpec is not in the gate's identifier vocabulary, so it is not scored. The table row (arXiv:2503.14738v3 line 5555) and the likelihood naming (lines 3180–3188) support it. The abstract of arXiv:2503.14744 names "Planck and the Atacama Cosmology Telescope" data (line 460). The label is the likelihood behind the table row, which is narrower than that combination but does not conflict with it. This closes the round-2 request to name the CMB release.
2. **Fiducial 60 meV (R2-14, R2-15).** The source evaluates σ at Σm_ν = 60 meV (abstract, and body lines 5933–5941). The gate has no identifier for a fiducial, so it is not scored.
3. **3σ ranges (R2-08 to R2-10).** If the posted text lists them, they match Table 1: 6.92 → 8.05 for Δm²21 (lines 716–726), +2.451 → +2.578 for NO and −2.547 → −2.421 for IO (lines 737–743). They are not separate checks.
4. **Source of R2-12.** D44 says each cosmology claim names its source. The R2-12 bullet names none. The round-2 source is the arXiv:2503.14744 abstract (line 509). Lattice should name it in the posted text.

## Open limits

- **14 (prior).** The v2.4 text names the prior for R2-11. The prior is Σm_ν > 0 in both papers: arXiv:2503.14744 line 3103, and arXiv:2503.14738v3 line 5844 for its baseline eq. (29). The w0waCDM bound (R2-12) also uses Σm_ν > 0 (arXiv:2503.14738v3 line 5915), so REP-09b inherits that prior. Round 2 had not checked it. The caveat stays: the prior sets the m_1 inversions in REP-09a and REP-09b, and the oscillation-prior analysis (arXiv:2503.14744, lines 2704–2777) is part of the same question.
- **15 (52 vs 56 meV).** Unchanged and unreconciled. arXiv:2405.06047 line 6119 gives σ(Σm_ν = 60 meV) = 52 meV for Euclid data alone in the standard ΛCDM + Σm_ν case. R2-14 quotes the abstract's 56 meV.

## Correction to round 2 (wording only)

The R2-11 bullet in `report_r2.md` (and in its template) said the prior is "Σm_ν ≥ 0". Both papers state "> 0" (arXiv:2503.14744 line 3103; arXiv:2503.14738v3 line 5844). The "≥ 0" at arXiv:2503.14738v3 line 5856 refers to the lightest mass m_l, not to the Σm_ν prior. The bullet is corrected to "> 0". No verdict changes.

## Checks in this pass

- Saved texts: sha256 of RR06, RR07, RR08 and RR10 recomputed. Each matches `sources_r2.json`.
- `design_gate.json`: no change since a34874f.
- `python3 -B rescore_r2_v24.py`: the eight rescored checks give VERIFIED. The other 16 reproduce their round-2 verdicts, which the run asserts.
- `pytest -W error`: 95 passed, 0 skipped (72 round-2 tests, 23 addendum tests).

## Files

- `rescore_r2_v24.py`: the re-score. It changes only claim-side identifiers and asserts every other field unchanged.
- `test_rescore_r2_v24.py`: the addendum tests, including controls that move a verdict when an identifier is dropped or wrong.
- `rescore_r2_v24.json`: per-check output, with round-2 and v2.4 verdicts and findings.
- `report_r2.md`: the R2-11 wording correction.
