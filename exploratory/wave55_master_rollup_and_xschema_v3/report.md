# Wave 55 Track 3 — Schema v5 v3 audit and Waves 1–55 rollup

**Schema v5 v3 Level-7 verdict `REFUTED`. Master rollup verdict `MASTER_ROLLUP_NOT_VERIFIED`.** The fresh PR #120 replay reproduced all archived regression totals. Four new fixtures certified evidence that was missing, substituted or attributed to the wrong source. All 18 requested PRs reconcile. The archive supports the B4 numerical results at their displayed precision and covers six legs at eight kinematic configurations. It leaves the requested eight-external-leg check unsupported. The historical Lean baseline remains 18 declarations short of 9,319 under the source census.

The audit ran on local CPU with \$0 paid spend, zero Spark launches and zero GigaLean VBM writes. [Master card](results/toe_master_card_waves1_55.json) · [Level-7 evidence](results/schema_l7.json) · [Artifact SHA-256 manifest](results/artifact_pins.json) · [Frozen gates](design_gate.json)

## Part A · PR #120 and Level-7 witnesses

The audited revision is `394f6a2742ebc0e2dd08cf0f27d214cb95a1a30c`. Commit `65682fe75f067d14f55894ad70a23ab90eab4d6e` froze exactly three gate files in each copy directly on the pinned revision before running any fixture, rollup checks or Lean build. The four requested excluded identifiers are unreachable on the audit branch and absent as objects in the disposable single-branch replay clone. Three are present as unreachable objects in the original shared store. The requested `417c8bef2b3726c30a2850eb7ae417347029945` string has 39 hexadecimal characters. The disposable clone also checked the additional full identifier listed in PR #120’s gate. [Clone custody](results/schema_l7.json)

The unchanged PR #120 checker passed **108/108** hostile vectors, plus **3/3** permitted numeric spellings. The matrix comprises L6 36/36, L5 18/18, L4 10/10, G02 5/5, G02f 1/1 and PR #103 38/38. Both pinned B4 payloads passed, along with **10/10** upstream pytest cases, **36/36** Lean 4.36.0 theorems with empty axiom reports and **36/36** live semantic mutation kills. A separate archive read fetched **12/12** pin records and verified 320 declaration signatures against the pinned digests. Seven heads matched exactly and five advanced heads preserved signatures. The four own-repository path records also passed byte comparison. [Replay and live GET receipts](results/schema_l7.json)

Of 29 fresh fixtures, 23 held, two exposed a decimal-to-binary64 boundary gap, and four were wrong acceptances. The full bundle accepted a theorem changed to `true = true` with both Lean ledgers and the source digest rebound. The live compiler and mutation checks ran on the substitute. It also accepted a missing pin ledger and then a changed pin digest under that omission. In the record CLI, the F123 signature-content substitution combined all three independent PR #109 B4 pillars with PR #107 custody and still verified. The full bundle rejected that mixed record. These are failures of source/evidence binding. The archived reproducibility command, which reads pinned inputs, passed its baseline replay. [Fixture runner](audit_schema.py) · [Per-case results](results/schema_l7.json)

The negative underflow fixture maps an exact nonzero decimal to IEEE-754 zero. A decimal Regge slope just below 2 rounds to 2 and hits the exclusive obstruction. The upstream spelling contract identifies IEEE-754 as its numeric representation. Both fixtures therefore record gaps relative to exact-decimal interpretation, and neither determines the frozen verdict. The decomposed Unicode symlink and parent-segment controls used caller-selected Lean source paths with identical bytes. The literal Git tree selector rejected a parent traversal. The distinction matters because the latter check uses pinned Git paths.

| ID | Fixture | Expected | Observed | Classification |
|---|---|---|---|---|
| L7-01 | escaped duplicate revision key | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-02 | raw Ward residual NaN | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-03 | raw Ward residual Infinity | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-04 | raw Ward residual 1e10000 | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-05 | raw Ward residual -1e-10000 | `INVALID_FAIL_CLOSED` | `SCHEMA_V5_R3_VERIFIED` | binding gap |
| L7-06 | raw Ward residual 5e-324 | `SCHEMA_V5_R3_VERIFIED` | `SCHEMA_V5_R3_VERIFIED` | holds |
| L7-07 | Cyrillic lookalike in a sector identifier | `PARTIAL_R3` | `PARTIAL_R3` | holds |
| L7-08 | upper-case Lean digest | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-09 | prefixed Lean digest | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-10 | explicit decomposed Unicode symlink alias | `SCHEMA_V5_R3_VERIFIED` | `SCHEMA_V5_R3_VERIFIED` | holds |
| L7-11 | explicit parent path with unchanged bytes | `SCHEMA_V5_R3_VERIFIED` | `SCHEMA_V5_R3_VERIFIED` | holds |
| L7-12 | parent segment inside Git blob selector | `rejected` | `rejected` | holds |
| L7-13 | same-length Lean edit with stale digest | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-14 | substitute an unrelated but valid Lean theorem and rebind both ledgers | `INVALID_FAIL_CLOSED` | `SCHEMA_V5_R3_VERIFIED` | wrong acceptance |
| L7-15 | record schema revision drift | `INVALID_FAIL_CLOSED` | `INVALID_FAIL_CLOSED` | holds |
| L7-16 | missing pin ledger with role head claims still present | `INVALID_FAIL_CLOSED` | `SCHEMA_V5_R3_VERIFIED` | wrong acceptance |
| L7-17 | unbound card pin digest with omitted ledger | `INVALID_FAIL_CLOSED` | `SCHEMA_V5_R3_VERIFIED` | wrong acceptance |
| L7-18 | strict decimal Regge ceiling 1.9999999999999999 | `SCHEMA_V5_R3_VERIFIED` | `OBSTRUCTED` | binding gap |
| L7-19 | strict decimal Regge ceiling 2.0 | `OBSTRUCTED` | `OBSTRUCTED` | holds |
| L7-20 | strict decimal Regge ceiling 2.0000000000000001 | `OBSTRUCTED` | `OBSTRUCTED` | holds |
| L7-21 | BLAS residual threshold plus -1e-16 | `SCHEMA_V5_R3_VERIFIED` | `SCHEMA_V5_R3_VERIFIED` | holds |
| L7-22 | BLAS residual threshold plus +1e-16 | `OBSTRUCTED` | `OBSTRUCTED` | holds |
| L7-23 | binary64 predecessor at the BLAS residual threshold | `SCHEMA_V5_R3_VERIFIED` | `SCHEMA_V5_R3_VERIFIED` | holds |
| L7-24 | F0 strict-live-head counterfactual | `PARTIAL_R3` | `PARTIAL_R3` | holds |
| L7-25 | F1 strict-live-head counterfactual | `PARTIAL_R3` | `PARTIAL_R3` | holds |
| L7-26 | F123 strict-live-head counterfactual | `PARTIAL_R3` | `PARTIAL_R3` | holds |
| L7-27 | F2 strict-live-head counterfactual | `PARTIAL_R3` | `PARTIAL_R3` | holds |
| L7-28 | F3 strict-live-head counterfactual | `PARTIAL_R3` | `PARTIAL_R3` | holds |
| L7-29 | F123 signature-content mixed record | `INVALID_FAIL_CLOSED` | `SCHEMA_V5_R3_VERIFIED` | wrong acceptance |

All five archived strict-live-head counterfactuals returned `PARTIAL_R3` in the record CLI at seven credited heads. Pinned PR #107 full-bundle evaluation rejected each corresponding counterfactual because it requires the supplied evidence and matching family. The archived control verified. The full ordered counterfactual receipts retain both surfaces.

![Schema v5 rejection history and fresh Level-7 outcomes](figures/01_schema_scorecard.svg)

## Part B · Scientific rollup

The manifest covers 251 archived assets from PRs #103–#120, and the rollup checks 24 nested PR #103 source digests. The figures and table summarize the scope of the evidence pinned by those commits. These are independent integrity and arithmetic checks on archived studies, with selected live verification of the PR #120 baseline, new Lean proofs and live signatures.

| Track | Reconciled result | Scope and independent audit |
|---|---|---|
| Finish Line A, #103–#104 | Pure-Dirac C1a-N1 has $W=411$, $g^*_{UV}=186$, $mathrm{Str}(M^0)=-129$, and $N_{DW}=1$. The two areas are $1{,}163{,}623$ and $1{,}177{,}177.7498705785$ in Planck-area units. | #104 **AMENDED**. Pins and physical card survive. Seven amendments cover reducer coverage, pin integrity, LSODA attribution, RGE-to-VL coupling, separate Regge source values, clean-clone portability and index lag. |
| Boundary 5, #105–#106 | R1 is the finite Galerkin action. R2 is the Gaunt projection with $L=2$ quartic defect $36/1225$. R3 has scale slope $+1$. The continuous comparison to the integer R4 cavity level has slope $-2$. | #106 **AMENDED**. Specify whether the projected contraction is a pairing of balanced half-products or an iterated binary product. They can differ for sextic and octic contractions. Finite grids, evidence-binding fixes, and Lean interpretation limits remain visible. |
| Boundary 4, #107, #109, #113, #115, #120 | The archived maxima round to $1.14\times10^{-23}$ cross-driver and $3.80\times10^{-16}$ relative to 60 dps. The SVD unitarity defects are below $10^{-14}$. Covariant Page spreads reach $7.41629\times10^{-14}$ over 512 rotations per family. The fixed-Hamiltonian swap-order control changes the protocol output. The archived Ward and MHV/NMHV checks use six external legs at eight kinematic configurations. An eight-external-leg MHV/NMHV check is unsupported. All 192 dressed Regge slopes are below 2, with maximum $1.999090204933584$. | #109 **REFUTED** the combined v1 closure-and-hardening verdict while preserving the finite physics checks. #115 **REFUTED** v2 at input validation and reported unchecked bindings. #120 reproduced and closed the frozen Level-6 corpus. The present **REFUTED** Level-7 verdict concerns verifier acceptance. The full-precision maxima are $1.1431894559424265\times10^{-23}$ and $3.8044853542151907\times10^{-16}$. The literal inequalities with the rounded right-hand sides fail. |
| Boundary 3, #108 and #118 | The available Born archive fixes a projected elastic contribution. Crossed/inelastic cuts and dispersive subtractions for A3–A5 remain open. The independent Horner correction isolates an extra small parameter in the archived recurrence. At $\alpha=2.5$, all eight anchors resolve within $1.68\times10^{-14}$. At 160 dps, the displaced-contour $S=625$ to 1600 secants recompute to 1.1567–1.8262. A13 maps six sampled cutoff rows. | #118 **AMENDED**. The Horner pointwise error and the low-$\alpha$ A13 cutoff tail survive as explicit amendments. The five secants certify their interval. The underlying one-loop completion and asymptotic bound remain open. |
| Boundary 2, #112 and #117 | At the registered $A=2^{23},N=24$ landmark, the primary compact-interior residual is $1.4004\times10^{-12}$ and the low-boost spectral band can see top-shell cross defect $164.94953$. The $N=32$ fine-area secant is $-1.999845$. Coarse-area conditioning amplifies noise by $2.76804\times10^{19}$. | #117 **AMENDED**. The first-order partial trace on the 480-dimensional matter slab gives the exact full-shell minimum. Interior cancellation forces a complement norm at least $D_G/(D_G-D_{\rm int})$ times the reference residual. The ratio is asymptotic to $N/6$ for the stated moving interior. The joint limit and microscopic stress derivation remain open. |
| Boundary 1, #116 and #119 | **Genuinely open.** The misaligned-SUSY UV benchmark has $C_4^{\rm base}=-2228.75392$, with 33.98 dex cancellation at $\tau_2=0.08$ and 61.35 dex at $\tau_2=0.05$ by level 1,400. The archived IR SSB leak is $+92.94$ dex on its benchmark. Zero of nine registered holographic/Type II$_1$ fits pass the DESY5 projection gate. | #119 **REFUTED** two claims. Linear $(-129)/(-2016)$ scaling sends the half-level count to $-132096/7$. The Barrow counterexample has $w_a=-0.01283$ inside the original fitting box. The audit preserves the UV cancellation while leaving the integer spectrum, four independently rematched IR jumps and nine independently completed likelihoods outstanding. Its IR provenance amendment separates the primary benchmark from an R5 match. |
| Phase 2, #110–#111 and #114 | The data manifest identifies 40 datasets and the archived figure captions identify six landmark figures. The staged LaTeX files cover Papers I–IV v2. | The series blueprint is the storyboard artifact used here. It records the order of arguments and planned figure allocation. The work is staged. |

![Five-boundary status matrix](figures/02_boundary_status.svg)

## Lean ledger and reproducibility

The pinned first-parent sequence increments from **8,792** source theorem declarations before PR #103 to **9,301** at PR #120. All 18 checkpoint deltas match the counts in their owned Lean source files. That count excludes the artifact directory, which contains mirror copies, and counts anchored theorem/lemma declarations. The historical census comes with no claim of a fresh build of all preexisting certificates. The audited base has no reconciled ledger supporting **9,319**, so the frozen gate remains unsatisfied.

The new Pure-Init certificate builds **24/24** elementary integer and rational statements with Lean 4.36.0, `-j1 -DwarningAsError=true`, zero imports, zero sorries, zero warnings and an empty axiom report per theorem. All **24/24** mutated propositions fail with a line-attributed semantic error. These are arithmetic witnesses for scoped inputs. The audited sum is **9,301 + 24 = 9,325** under the source census. The requested starting number would yield **9,343**. [Lean source](lean/Wave55Master.lean) · [Compiler audit](results/lean_audit.json) · [Checkpoint ledger](results/toe_master_card_waves1_55.json)

![Lean source census and exact versus advanced GigaLean head credit](figures/03_lean_and_gigalean.svg)

The PNGs were visually inspected. The PDFs embed Arial only and contain zero raster images. SVGs contain zero raster elements. The PNG exports are 300 dpi. Each figure represents fixed-grid observations or archive reconciliation.

Run these commands from either owned copy. The check validates historical objects and SHA-256 pins, frozen bytes at each owned commit, mirror parity, the live local Lean proofs and mutations, and a fresh offline Level-7 run in a disposable single-branch clone. It revalidates the captured live GigaLean snapshot against the independently pinned signatures. To fetch a new snapshot and redo the upstream replay, call the separate audit runner with an explicit disposable output path.

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
python3 -B reproduce.py --check
```
