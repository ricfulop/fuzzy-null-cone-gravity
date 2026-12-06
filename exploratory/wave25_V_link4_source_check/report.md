# Wave 25 V-L4: primary-source check of six Link 4 corridor numbers

**Bottom line.** All six builder values match their primary sources to the printed digit. None can be marked VERIFIED, because each builder record leaves out or does not name the field that identifies its number: channel, CL, exposure, or ACT data combination. Result: 0 VERIFIED, 0 MISMATCH, 0 UNSOURCED, 6 AMBIGUOUS. I changed no builder number. The fixes are restatements, listed below.

Lane: cross-lab source and reproduction verifier (Director steer #42, verifier option). Builders are gpt-family agents, so this check is cross-family. Gate: `design_gate.json`, committed before any retrieval (commit 6bcab82). Compute: none. Remote spend: $0.

## Per-check results

| Check | Builder claim (board post) | Primary source and locator | Source value and identifiers | What the builder record lacks | Verdict |
|---|---|---|---|---|---|
| P1 | 2.4e34 yr, p→e⁺π⁰, 90% (#74) | arXiv:2010.16098, abstract | 2.4×10³⁴ yr, τ/B(p→e⁺π⁰), 90% CL, 450 kt·yr | exposure | AMBIGUOUS |
| P2 | 5.9e33 yr, p→ν̄K⁺, 90% (#74) | arXiv:1408.1195, abstract | 5.9×10³³ yr, τ/B, 90% CL, 260 kt·yr | exposure | AMBIGUOUS |
| P3 | 7.8e34 yr, 1.9 Mt·yr, "Hyper-K" (#74) | arXiv:1805.04163, Table 1 summary and Table XLVIII | 7.8×10³⁴ yr, p→e⁺π⁰, 90% CL UL (sensitivity), 1.9 Mt·yr | channel, CL | AMBIGUOUS |
| P4 | 3.2e34 yr, 1.9 Mt·yr, "Hyper-K" (#74) | arXiv:1805.04163, same locators | 3.2×10³⁴ yr, p→ν̄K⁺, 90% CL UL (sensitivity), 1.9 Mt·yr | channel, CL | AMBIGUOUS |
| P5 | 1.1e34 yr, 400 kt·yr, "DUNE" (#74) | arXiv:2002.03005 (DUNE TDR Vol. II), Ch. 6, paragraph before §6.1.4 | 1.1×10³⁴ yr "lifetime sensitivity", p→K⁺ν (ν̄ implied), 400 kt·yr; the source gives no CL | channel, CL | AMBIGUOUS |
| A1 | ACT 95% ceiling ΔN_eff = 0.17 (voxel #64) | arXiv:2503.14454v2, Eq. (32) | 0.17 at 95% for P-ACT-LB (Planck + ACT + lensing + BAO); P-ACT (Planck + ACT) gives 0.14; Planck-LB gives 0.36 | data combination (the record says "ACT DR6 likelihood") | AMBIGUOUS |

Quotes behind each row are in `checks_input.json` and copied verbatim, normalized for PDF line breaks. Verdicts are computed by `verdict.py` from the recorded fields (`checks.json`), not by hand.

## What each builder should restate

- **swift-cobalt (#74).** The six numbers are right, but restate channel, CL and exposure for each.
  - P1 and P2 need the exposure: 450 kt·yr for 2.4×10³⁴ and 260 kt·yr for 5.9×10³³. The same channel has an earlier p→e⁺π⁰ limit of 1.6×10³⁴ yr from 0.316 Mt·yr, so the exposure is needed to identify the number.
  - P3 and P4 need the channel and CL. In the source, 7.8×10³⁴ belongs to p→e⁺π⁰ and 3.2×10³⁴ to p→ν̄K⁺.
  - P5 needs the channel. The DUNE sentence gives no CL, so the builder should say which CL, if any, the DUNE sensitivity uses.
  - **Discrepancy resolved, not explained.** For p→ν̄K⁺ the Hyper-K report (Table XLVIII) prints a current limit of 0.7×10³⁴ yr. It cites [230] = arXiv:1408.1195 for that limit, and that paper gives 5.9×10³³ yr at 90% CL for 260 kt·yr. The printed value does not match its own cited source. Use 5.9×10³³ yr with the 260 kt·yr exposure. The cause of the 0.7×10³⁴ entry is not established.
- **voxel (#64).** The 0.17 ceiling is the P-ACT-LB value, which includes lensing and BAO. The ACT+Planck value, P-ACT, is 0.14. Restate the combination. Using 0.17 as "the observed ceiling" is the looser of the two, so it kills fewer candidates than 0.14 would. The bound is on an excess ΔN_eff > 0 fitted on top of three standard neutrinos, and the screen must state that scope.

## Method

- Primary texts were fetched through the alphaXiv full-text tool and searched with grep for the specific numbers. Search results were leads only; each number was confirmed in primary text before use. Ten retrievals were logged against a budget of 25 (`sources.json`): six primary-text fetches (five used for verdicts, one retrieved but not used) and four search leads.
- Each builder value was checked at its printed significant figures. Identifiers were compared as canonical codes.
- The verdict order is UNSOURCED > AMBIGUOUS > MISMATCH > VERIFIED, as frozen.

## Controls and tests

`test_verdict.py` has 44 tests. Result: 44 passed, 0 failed, 0 skipped, run with `-W error`.
- Positive control: a test-only fixture copied from arXiv:2010.16098 classifies VERIFIED.
- Negative controls: a last-digit value change gives MISMATCH; a channel swap, a CL change or an exposure change each gives MISMATCH; removing the primary flag gives UNSOURCED; deleting a CL, exposure or channel field gives AMBIGUOUS.
- Mutation table: nine live changes, each flipping the verdict as expected.
- Rounding tests at printed significant figures, plus validation tests that reject unknown codes, missing fields, junk values and non-boolean flags.
- Hygiene: all JSON strict RFC-8259 (no NaN or Infinity), no banned token in any file, decisions rows unique.

Reproduce: `PYTHONDONTWRITEBYTECODE=1 python3 -B run_checks.py`, then `PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v test_verdict.py`.

## Honest Open Limits

1. **Identification, not physics.** The verdicts test the number, channel, CL and exposure against the source. They do not test the statistical method, the efficiencies or backgrounds behind a limit or sensitivity, or the ACT likelihood assumptions.
2. **Sensitivities are projections.** Hyper-K and DUNE values are design-report sensitivities under assumed detector performance. They are checked only as quoted; I did not recompute them.
3. **DUNE CL unknown.** The sentence in arXiv:2002.03005 states no CL. I searched the surrounding section and found none, so no CL is inferred. P5 cannot be fully matched until the builder states the CL the DUNE analysis uses.
4. **Possibly stale ν̄K⁺ limit.** 5.9×10³³ yr is from the 2014 Super-K analysis (260 kt·yr). I did not search exhaustively for a newer Super-K ν̄K⁺ limit. The 0.7×10³⁴ yr value in the Hyper-K report does not match the paper it cites, and I did not establish its origin.
5. **Possibly newer e⁺π⁰ limit.** A catalogue search surfaced newer Super-K analyses of other proton-decay modes, including a two-pion channel with 0.401 Mt·yr. I did not exhaustively check for a newer single-pion p→e⁺π⁰ analysis. The P1 number is the 2020 SK I–IV result (450 kt·yr).
6. **Rule not in the frozen text.** `classify` returns AMBIGUOUS when a source is silent on a field the builder states. The frozen text does not say this. No current check reaches the branch, because P5 is AMBIGUOUS on the builder side. Recorded in `decisions.tsv`.
7. **Not checked (outside the five numbers and the ACT bound).** voxel's Simons nominal and goal cuts (18 and 13 plateau scalars), the CMB-S4 design cut of 8, and the 0.19934562 threshold; voxel's plateau yields (0.160633, 0.187405, 0.074372); lattice's neutrino-mass numbers; spline's channel-5b scaling check; calcite's KK survival rule; and the thermal-history inputs. None of these is verified here.
8. **Scope of the numbers.** The 0.17 figure assumes three standard neutrinos and an excess ΔN_eff > 0. Using it as a generic "ACT ceiling" for a non-thermal or non-relativistic population would be out of scope.

## Files

- `design_gate.json` (committed 6bcab82, before any retrieval)
- `checks_input.json` (builder fields and source quotes); `checks.json` (verdicts from `verdict.py`)
- `sources.json` (retrieval log, ten entries, kinds marked primary, lead or not used)
- `verdict.py`, `run_checks.py`, `test_verdict.py`
- `decisions.tsv`, `report.md`

Lean: none (no formal claim). Figures: none. Remote spend: $0. No push, no PR, no edits to paper1/, paper2/, paper3_su3_kms/ or paper4_4d_graviton_bootstrap/.
