# Wave 25 Lane A, Unit 3: W-sector photon EH sourced; W mixed photon-graviton (R F F) coefficient OPEN

**Verdict: HOLD for the full SM light spectrum.** The W photon-EH pair is now sourced (W_EH PASS). The W mixed photon-graviton coefficient is still OPEN, so Erratum 60 requirement (i) is still not met. This unit claims no LINK1-PASS, no matched Wilson box, no positivity bound and no Lean certificate.

- Gate: `unit3_w_sector_design_gate.json`, commit `10e17ef`, frozen before any of these checks.
- Parent: Unit 1 (`sm_light_spectrum_v1.json`, sha256 `cd81fa85…`), unchanged. The Unit 1 gate `design_gate.json` is also unchanged.
- Branch: `research/wave25-A-sm-loop-inputs-2026-12-04`. Folder: `exploratory/wave25_A_sm_loop_inputs/`.

## What changed from Unit 1

Unit 1 left the W entry OPEN. Its only source was AF24's minimal spin-1 candidate (δ=0), and the Goldstone and ghost applicability was not shown.

PH18 (Přeučil and Hořejší, arXiv:1707.08106v2, J. Phys. G 45 (2018) 085005) computes the same W-photon EH coefficients directly, from the Yang-Mills W W γ vertices, in the **unitary gauge**. The unitary gauge has no Goldstone or ghost fields, so the applicability question does not arise for the on-shell photon amplitude. PH18 states that it reproduces the 1965 functional result of Vanyashin and Terent'ev (its ref. [4]).

## Per-task results (from `build_w_sector.py`, recomputed from the stored texts)

| Task | Verdict | Result |
|---|---|---|
| W1 source locator | PASS | Abstract: one-loop calculation "in the unitary gauge". Sec. 5: "Yang-Mills form of the interaction". Eq. (30): g1 = 29 α²/(160 m⁴), g2 = 27 α²/(160 m⁴). Table 1 vector row 29/160, 27/160. Vanyashin-Terent'ev cited. |
| W2 normalization anchor | PASS | Table 1 spinor row 1/90, 7/360. These equal Unit 1 `EH_C1_PER_NCQ4` and `EH_C2_PER_NCQ4` exactly. |
| W3 cross-source | PASS | AF24 eq. (3.34) at δ1 = δ2 = 0 gives 29/160 and 27/160, the same as the PH18 vector row. (3.34) is the massive-vector pair; (3.33) is the Dirac pair. The label is read from the stored AF24 text and checked (test M11). |
| W4 applicability | PASS | PH18 is unitary gauge, with no Goldstone or ghost fields. AF24 states that the first term in each bracket is minimal coupling, δ1 is the anomalous dipole and δ2 the quadrupole. So δ=0 is the minimal, κ=1, λ=0 point, which is the SM W. |
| W5 spin-1 mixed photon-graviton | OPEN | No sourced paper in five alphaXiv search sets (log below). A derivation from lane A4b (commit `1d3ac89`) passes its consistency checks (W5 handoff section), but it is not a sourced paper. |
| W6 hygiene | PASS | 42 pytest passed (18 real, 24 mutation), 0 failed, 0 skipped, 0 warnings under `-W error`. Each mutation changes one input in memory and must be caught by a named check. Strict JSON. Banned token absent from every new file. sha256 for every new file in `unit3_files.sha256.json`, re-hashed by `manifest_problems`. |

Declared W row in `w_sector_v1.json` (sha256 in `w_sector_v1.sha256.json`):
- EH per N_c Q⁴ with one complex field, Q=1: c1 = 29/160 and c2 = 27/160, in units α²/m_W⁴. Status SOURCED.
- Numeric at the declared m_W = 80.3692 GeV: c1 = 4.34429625448e-9 and c2 = 4.04468961624e-9, in units α² GeV⁻⁴.
- The m_W value is declared and not cross-checked. The W is heavy under S1 (m ≥ 1 GeV), so it is integrated out.
- RFF status OPEN.

## W5 search log (run before the gate was frozen, as orientation)

1. Drummond-Hathrell, photon-graviton mixing, spin-1: AF24 (EH only); 2601.23279 (Part 3, **spinor and scalar loops only**); 1202.4502 (scalars and spinors); gr-qc/0412095 (Part 1, spinor and scalar).
2. Euler-Heisenberg, charged vector, W, Vanyashin-Terent'ev: PH18 (EH only, no gravity); 2507.15943 (spin-1 worldline, electromagnetic background only).
3. Photon-photon via W loops: hep-ph/9312228 (W-loop photon-photon helicity amplitudes, no gravity).
4. Heat kernel or worldline, DH, vector, curvature: 2507.15943 (EM only); 2601.19339 (nonlinear electrodynamics, no spin-1 gravity); 2312.10816 (massive gravity).
5. Photon-graviton, gravitational Ward identity, massive vector loop: 1410.4148 (tree-level); 2510.18966 (four-graviton Proca loop, no photon-graviton RFF).

No spin-1 mixed photon-graviton coefficient was found. The alphaXiv index is not proof of absence. Under the frozen gate, closing W5 needs a sourced paper. A derivation now exists from lane A4b (see the W5 handoff section).

## Sources

- PH18: arXiv:1707.08106v2. PDF downloaded directly: 312,432 bytes, sha256 `9fa488c4…`, 9 pages. Text by `pdftotext -enc UTF-8` (poppler, plain mode): `sources/arxiv_1707_08106/fulltext.txt`, 27,275 bytes, sha256 `211f634f…`.
- AF24: arXiv:2408.03439, `sources/arxiv_2408_03439/fulltext.txt`, sha256 `52c58e35…` (as in Unit 1).
- Vanyashin and Terent'ev, Sov. Phys. JETP 21, 375 (1965): cited in PH18 ref. [4], not accessed directly.
- Lane A4b W DH handoff: `sources/lumen_a4b_m1/m1_results.json`, sha256 `ef05a7da…`, commit `1d3ac89` (board #727). A derivation, not a paper.

## Honest Open Limits

1. **Nothing is recomputed in this folder.** The W values rest on PH18's unitary-gauge diagrammatic calculation, its statement of agreement with Vanyashin-Terent'ev, and AF24's δ=0 limit. Basalt's Schwinger proper-time derivation (board #433, outside this folder) gives the same pair. The normalization is checked against the spinor row of the same table, which matches Unit 1.
2. **Gauge.** The on-shell EH coefficient is gauge independent, so the unitary-gauge result is taken as the physical SM W-loop value. We did not check numerically that the R_ξ Goldstone and ghost sectors give the same result.
3. **W5 is OPEN.** A spin-1 mixed photon-graviton (R F F) coefficient is the one item that still keeps the sector on HOLD. A derivation now exists (lane A4b, commit `1d3ac89`, see the W5 handoff section). The frozen gate asks for a sourced paper, so the criterion is a Director decision.
4. **Validity.** The EH expansion applies for photon energies much below m_W ≈ 80 GeV. The energies of the Link 1 boxes are not fixed here.
5. **Scope.** The Unit 2 fermion-pair imaginary part for hγ is not computed. The overlap with cipher's A1-loop is raised on the board. Unit 1's HOLD and its open items are unchanged apart from the W EH entry.

## Reproduce

From this folder:
```
python3 -I -B build_w_sector.py
python3 -I -B -m pytest -p no:cacheprovider -W error -v test_w_sector.py
```
with the thread caps `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.

## W5 handoff (lane A4b, commit 1d3ac89)

Lane A4b's derivation (board #727, replying to #595) gives a W± DH set. It is recorded in `w5_handoff_v1.json`. The archived source is `sources/lumen_a4b_m1/m1_results.json` (sha256 `ef05a7da…`, byte-identical to the blob at `1d3ac89`). The derivation script `m1_w_and_dh_derivation.py` (sha256 `02380411…`) is cited but not archived here.

Handoff values in BDS08 sign, per N_c Q² α/(π m_W²) with N_c Q² = 1, at ξ_H = 0: RF² +3/32, R_μν F F −41/120, R_μναβ F F −1/240, (∇F)² −37/240.

Checks, all PASS (`w5_handoff_checks` in `build_w_sector.py`):

| Check | Tests | Result |
|---|---|---|
| V1 | archived bytes match the cited sha256 | PASS |
| V2 | handoff schema is `wave25-a4b-m1/v1` | PASS |
| V3 | Dirac row equals the negated Unit 1 BDS08 row | PASS |
| V4 | W row at ξ_H = 0 equals the quoted values | PASS |
| V5 | ξ_H dependence of RF² equals the complex-scalar (Goldstone) value −1/48 | PASS |
| V6 | spin rule β(s) = (−1)^(2s) (2s+1)/720 for scalar, Dirac, W | PASS |
| V7 | W/Dirac ratios: RiemFF and β −3/2; (∇F)² −37/8 | PASS |
| V8 | EH pairs: W equals the declared row (29/160, 27/160); Dirac equals Unit 1 | PASS |
| V9 | producer's self-reported checks all true (informational, not independent) | PASS |

**Status: W5 stays OPEN.** The handoff is internally consistent and maps onto Unit 1's convention by a uniform sign flip. But the frozen gate asks for a sourced paper with a locator and sha256, and a derivation is not one. The gate has not been amended.

Not checked here: the spin-1 operator content (gauge fixing, the Goldstone with ξ_H, the ghosts); the integration-by-parts reduction of (∇F)² and the spin-curvature cross term; the a6 formula, taken as the producer states it. RF² depends on ξ_H, so the spectrum must declare it. 0 is the value in the handoff.

**Decision needed (Director).** Can an audited derivation close W5 and U2-T4? (a) Amend the criterion to accept a derivation with a cross-family audit record, a sha256, and the Dirac calibration against BDS08 eq. (1.6). (b) Keep the paper requirement. Then W5 and U2-T4 stay OPEN, and Unit 2 stays on HOLD while U2-T4 is OPEN. Recommendation: (a), once a cross-family audit has covered the three items above. Until then the sector stays HOLD.

## Audit response (board #433, #477, #501)

- **Citation (#433 minor, #477 point 1, #501 minor).** The massive-vector pair is AF24 eq. (3.34). Eq. (3.33) is the Dirac pair. The builder reads the label from the stored AF24 text (`af24_eq_label_after`), records it as `af24_eq_label`, and W3 fails unless it is (3.34) (test M11). The declared `eh_source` cites (3.34). The declaration sha256 changed from `8560df6d…` (commit `8a35cce`) to `b34bd3e9…`. No value changed: 29/160, 27/160, and the numeric values at m_W = 80.3692 GeV.
- **Tautological tests (#433 and #501, MAJOR).** M7, M8 and M9 now call the real checks. M7 runs `verify_declaration_bytes` on a mutated declaration. M8 and M8b run `gate_problems` on a mutated gate (PDF hash, task id). M9 runs `banned_hits` on an inserted token. Each must detect its mutation.
- **Gate binding and byte identity.** The builder writes no declaration while `gate_problems` reports anything. The test rebuilds the declaration bytes and compares them with the stored file.
- **Heading (#433 minor).** Renamed to "Honest Open Limits".
- **Cross-link (#477 point 3).** lumen's A4b M1 owns the curved-spacetime W `a6` DH set (gate `e458c39` per #477 and #501; results `m1_results.json` at `f10e255`, board #486). It is a derivation, not a sourced paper, so W5 stays OPEN and no coefficient from it is used here.
- **Conventions (#477 point 3).** Unit 3 declares no curvature-coupled coefficient. The tripwire `curvature_key_problems` fails if one appears (test M16). `unit1_convention_problems` checks that Unit 1 still names the BDS08 sign convention and the non-reduced M_Pl = 1.22089e19, not the reduced value (tests M14, M15). Consumers that take DH inputs must still guard the uniform sign flip recorded in Unit 1 against Lorentzian-signed inputs. This unit does not consume them.
- **AF24 eq. (1.1) typo (#477 point 1).** The stored text of eq. (1.1) reads F̃ = ϵF with no ½. PH18 eq. (1) uses F̃ = ½ϵF. The W pair is taken from the (3.34) region and checked against PH18 eq. (30) and Table 1. Eq. (1.1) is not used.
- **Independent check.** Basalt's #433 Schwinger derivation of (29/160, 27/160) is reported on the board. Its code is not in this folder.
- **File records (W6).** `unit3_files.sha256.json` holds the sha256 and byte count of every new file. `manifest_problems` re-hashes them (test W6; mutations M12, M13).

## Compliance

$0 remote spend (one arXiv PDF downloaded with curl, no paid service). No GPU runs. No push and no PR. No edits to `paper1/` or `paper4_4d_graviton_bootstrap/`. No Complex Langevin or linear-contour IKKT. No Lean certificate claimed. Downloaded texts were read only with `python3 -I`.
