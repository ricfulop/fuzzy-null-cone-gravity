# Wave 24 Track 24M

**PILOT-FAIL [N2-data].** The frozen nonmaximal observable passed normalization and its pure-GR source is exactly zero. The available inputs did not certify the finite cut and rational remainder in the 24E scheme. C5 v2.2 is READY on the frozen N=8 MHV slice. LINK1-CONDITIONAL remains the program verdict. This track recommends the graviton–photon computation next, subject to its own gate.

| Program link | Status | Track contribution and blocker |
|---|---|---|
| 1 · 4D gravity and the light EFT | PARTIAL | C5 v2.2 replay hardening on the certified slice. N2 blocks the proposed nonmaximal entry. L1-d remains conditional and L1-g remains open. |
| 2 · Emergent spacetime | Outside this track | No new evidence. |
| 3 · Compact Standard Model plus gravity | Outside this track | C5 Link 3 handoff remains NOT-READY. The production registry has no approved matching evidence. |
| 4 · Derived experimental falsifiability | Outside this track | No observable bound advanced. |
| Bonus · Horizon framework | Outside this track | Neither paper regulator enters the calculation. |

| Task | Verdict | Evidence |
|---|---|---|
| 0 · Design | VERIFIED_PASS / MINOR | Frozen SHA verified and design committed at `7c62244ea380b5559ea871c77e7c34c47c6490bf`. Zero pre-freeze float looks. Verdict code was written before scoring and first committed alongside the measurements. |
| 1 · N1 | VERIFIED_PASS | BKZ coefficient −1. Corrected column (313/2500, 629/20000, 0, 0). Exact crossed-residue cancellation for the controls and soft coefficient 5/3. N=8 affine corner comparisons 320/320. |
| 1 · N2 | OPEN / FAIL-data | Exact zero for the pure-GR source. Missing complete, scheme-matched remainder and nonmaximal dressings. |
| 1 · N3–N5 | OPEN / NOT-RUN | No profiled interval, Schur complement or fitted bound on P1–P4. |
| 2 · C5 v2.2 | VERIFIED_PASS / READY | 184 replays per environment including the 122 historical cases, 15 X24J cases, 10 new cases and 37 additional byte-only variants. Three X24J PASS-definition checks reproduced. |
| 3 · Link 1 | OPEN / LINK1-CONDITIONAL | L1-g has no new entry. C5 changes the interface evidence for L1-e on the original slice. |

## Exact pilot controls and stop

The fixed observable combines the two physical nonmaximal helicity entries with a centered $z^{-7}$ moment and one signed Beta transfer weight. The polynomial degree argument and the three exact weight moments establish zero for every retained bare nonmaximal contact. The undressed contact count is four MHV and nine new, together with the two coordinates $a_3,A$ and $A=a_3^2$. Four regular MHV rows and one independent combined row at most give five row constraints. The extra relation reduces the 15 coordinates to 14. If even one dressed new-contact column survives, the fifth row can be satisfied by shifting that coefficient for any $a_3$ in the row model. Identification would need a verified annihilation of all nine columns and the subsequent joint-response test. [Design](design_gate.json) · [Transcription and profile](pilot/transcription.md).

The exact N1 controls detect doubling to −2, deleting a nonzero crossed residue, the refuted swapped channel and circular reuse of boxes obtained at $A=0$. N=8 recovery uses independent rational tree columns and exact replay of the pinned A/B intervals at all four-piece corners. The 83,234 Krawczyk leaves and original loop enclosures are inherited data. The run does not redo their quadratures or tiling. [Pilot measurements](pilot/checks.json) · [Pinned provenance](inputs/manifest.tsv).

The pure-GR F33–F34 source is polynomial in the two phase-normalized entries. Each has zero $z^6$ residue. The one-insertion source is different. Dunbar et al. supply the all-plus triangles and bubbles and the single-minus bubble coefficients. Their four-dimensional cut calculation leaves finite rational data and does not present the full single-minus finite contribution needed to certify the combined contour. The analytic $5/3$ is a local logarithm check on a fixed lip. The C1 remainder on both cuts needs independent certification and a common finite-transfer conversion. It is missing on every piece, so N2 is a data failure. There is no measured structural rank failure for C1. [BKZ v2](https://www.alphaxiv.org/abs/2103.12728) · [Dunbar et al. v2](https://www.alphaxiv.org/abs/1711.05526) · [Cut inventory](pilot/cut_inventory.json).

| Tree comparator | Tree $a_3$ magnitude | $\sqrt{f_{00}}$ | Frozen $10\sqrt{f_{00}}$ | Pilot bound |
|---|---:|---:|---:|---|
| Tachyon-subtracted bosonic | 1 | 2.325 | 23.247 | Undefined |
| Type II | 0 | 1.551 | 15.505 | Undefined |

Both string points satisfy BKZ (6.13) in its tree normalization. The bosonic value uses $3+2\zeta(3)$. The type II value comes from the tree Gamma ratio, $2\zeta(3)$, with vanishing $R^3$. These are reference thresholds, not an N5 evaluation or matched finite-IR string points. [BKZ v2, §§6.1–6.2](https://www.alphaxiv.org/abs/2103.12728) · [D’Hoker–Green–Vanhove v2, §2.2.1](https://www.alphaxiv.org/abs/1502.06698).

| Lambda piece | Profiled linear and quadratic response | Joint Schur and float bound |
|---|---|---|
| P1, 1/1600–1/800 | Unmeasured at N2 stop | Undefined |
| P2, 1/800–1/400 | Unmeasured at N2 stop | Undefined |
| P3, 1/400–1/200 | Unmeasured at N2 stop | Undefined |
| P4, 1/200–1/100 | Unmeasured at N2 stop | Undefined |


## C5 interface and validation

Each classification reports its replay policy, the verified artifact-byte dependency and source-plus-payload authorization. Commit-backed evidence additionally verifies the owning commit and path. The 21 byte-only benchmark qualifications reproduced in both environments, including V02. The 21 commit-backed benchmark qualifications in Git correctly lost that qualification in the archive. Shape checks require exactly four closed intervals in both the submitted conversion box and shift. Empty boxes, three-entry shifts and reversed intervals are INVALID. A correctly shaped large-tail conversion still REJECTs on geometry. The production registry is empty. C5 geometry and the decision to use it are scoped to the original finite-transfer N=8 MHV rectangle. [Git replay](c5/replay_git.json) · [Archive replay](c5/replay_archive.json) · [Classifier](c5_interface_v22.py).

![C5 benchmark qualifications by replay policy](figures/replay_policy.png)

The exact-count figure has no sampling uncertainty. A read-only reproduction command compares existing outputs, optionally checks a mirror before regeneration, and keeps figure regeneration in a temporary directory. Lean checks exact toy residues, normalization, sample slack, unknown counting, vector length and the ordered verdict rule. Three independent source mutations fail compilation. [Reproduction](reproduce.py) · [Lean evidence](lean/status.json) · [CPU ledger](cpu_ledger.json).

## Closing inequality and next computation

I found no scheme-valid $g_0\ge0$ or one-loop replacement for BKZ (6.13) in the screened inputs. The heavy-only forward sum rule uses a subtraction and positive massive spectral measure whose argument would need to be re-established with light nonanalytic terms. A derivation would have to control the IR-regulated forward limit and arcs, fix finite local subtractions and $R^3$-dependent terms in the 24E scheme, and supply an inequality whose residual light part is bounded or sign-controlled. It must also preserve the matched Wilson normalization throughout the cutoff window. CMRS §3.7 explains the stronger high-energy assumption and the D=4 impact-parameter cutoff for (B_1). Those conditions alone do not produce this finite-transfer inequality. The previous four-row null family applies to the algebraic row model, with no implication of large-coupling EFT control. [BKZ v2](https://www.alphaxiv.org/abs/2103.12728) · [CMRS v2, §3.7](https://www.alphaxiv.org/abs/2102.08951) · [Pinned regularity data](inputs/x24j/regularity.json).

**Recommendation.** Pre-register the graviton–photon rows at an estimated 6–12 local CPU core-hours. Freeze the mixed-channel normalization, light spectrum and finite-transfer prescription, then require recovery of the diagonal controls and a common certified heavy-support enclosure after profiling all new contacts. This targets L1-g and the mixed-channel requirement of the Link 1 PASS definition. No continuation of C1 is recommended under its frozen gate.

## Honest Open Limits

- C1’s hard and rational remainder, contact dressing, mixed-helicity spectral target set, joint Schur complement and competitive cutoff bound are all open. The observed scale suppression motivates the pilot. It gives neither a measured bound nor evidence that all nonmaximal choices fail.
- The exact cancellations assume the frozen degree and parity scope. Higher-derivative truncation and the common light spectrum need independent control before making a physical implication from simultaneous MHV and nonmaximal rows.
- The N=8 replay checks input integrity and the archived geometric classification rules. It does not provide a new general-helicity certificate, an L1-d matching enclosure, a Standard Model input or a Link 3 inclusion.
- Figure production, mutation tests and replay ran locally. Remote spend was zero and no push or PR was made.
