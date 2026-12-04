# Audit X23D • Kappl et al. ℤ₂×ℤ₂ heterotic orbifold with ℤ₄^R (Track 23D)

**Verdict: the extra U(1) is CONFIRMED, and the obstruction is SUPPORT-ONLY.**
- **Published support (Eq. 3.2 with D.3 and D.8): KILL.** It leaves a massless U(1) that acts as 5(B−L) − 4Y on matter. Adding any charged SM-singlet component destroys every candidate parity.
- **Model: not killed.** The same model admits leading-order D-flat supports that break all eight non-hypercharge U(1)s. Some of these keep an exact, anomaly-free matter parity; others keep the source's ℤ₄^R.
- **Route recommendation: HOLD for the ℤ₄^R orbifold route.** The next step is to re-vacuum the same model on such a support.

**Explaining the gap.** The source's claim is wrong for its own support: "8 U(1) factors that get broken", 18 D-flat directions, and a remnant G_SM × ℤ₄^R × SU(2). Track 23D transcribed the support correctly. No mass source was missed.

**Core Link 3.** It gains:
- a spectrum benchmark certified by two independent engines;
- a certified scoped obstruction;
- a concrete reopening witness for C2 together with strict tier A.

No C1–C5 gate passes.

**What was audited.** Track 23D at `591e08c949ff337291a8f61a1ec7aa08998abb38`, on branch `research/wave23-track23d-heterotic-z4r-orbifold-preflight-2026-12-04`, read only through `git archive`. The source is [Kappl et al., arXiv:1012.4574v1](https://www.alphaxiv.org/abs/1012.4574): URL `https://arxiv.org/pdf/1012.4574v1`, sha256 `13bac25b3cc57564a044b4f2b8a6268470f248db18bb360d5da279c1d58fd7cf`. No PDF is committed here.

## Verdicts by required task

| Task | Verdict | Key numbers |
|---|---|---|
| 1 • Spectrum, independently | VERIFIED_PASS; E.2 sign MINOR confirmed | New engine, own transcription. 18 roots: SU(3)_C × SU(2)_L × SU(3)_h × SU(2)_y × SU(2)_z × U(1)⁹. 92 irreps / 178 weights. Sectors T01 26, T10 32, T11 22, U1–U3 4 each. k_Y = 5/3. Table E.2 matches on 92/92 rows in q_Y, q_anom, q_X and q_ℤ₄R. t_anom identical to 23D. |
| 2 • Extra U(1) (the CRITICAL) | **CONFIRMED** | The 29 VEV components have rank 10. The unbroken Cartan is 6-dimensional. t_ex = (0,0,0,2,2,2,2,2; 0,0,0,0,5,5,0,0), identical to 23D. Its R-neutral invariant rank is 7. It is orthogonal to t_anom and to Y. Tr Q_ex = Tr Q_ex³ = Tr Q_ex Y² = 0. On all 22 family and Higgs multiplets, Q_ex = 5(B−L) − 4Y. Components with Q_ex = +5 / −5 number 13 / 10. |
| 3 • Support or model | **SUPPORT-ONLY** | Marked support: 0/23 charged components keep any parity (exact). Source parity: locked model-wide; Q_ex ≠ 0 ⇔ odd q_ℤ₄R on all 112 generating invariants (Lean). Parity search: 11/16 runs give D-flat full breaking with an exact parity. ℤ₄^R search: 4/24 runs give D-flat full breaking. Composite route: closed on the marked support. |
| 4 • Mechanism beyond this model | OPEN | 0708.2691 (ℤ₆-II, R parity from B−L = ±2 singlets, no ℤ₄^R) and 1102.3595 (ℤ₄^R × ℤ₂, rank-2 Y_e and Y_d) claim exact parity with no extra U(1). Neither is replayed. The best next model is this one on a new support. |
| 5 • ℤ₄^R and operators | VERIFIED_PASS; anomaly integers MINOR | Universal ℤ₄^R anomaly phase 1/2 on all five factors; its square is anomaly-free. Operator sums mod 4: μ 0, QQQL 0, UUDE 0, LQD/LLE/UDD 3, LH_u 1. Dimension-5 coefficient: 1.687×10⁻³⁴ GeV⁻¹. (3, 1, 28) is a representative choice; the residues agree. |
| 6 • F-flatness, moduli, Yukawas | OPEN (counts verified); Yukawas VERIFIED_PASS | F-gradient rank 7 + 4 + 12 = 23. Flat directions: 29 − 10 = 19, plus 6 moduli = 25. Yukawa ranks (3, 2, 2), with lists identical to 23D's. |
| 7 • Hygiene | 23D replay passes; 2 MINOR | 23D: pytest 86 passed / 0 skipped; Lean 5 theorems; 4 live mutations. Its 77 handoff mutations are self-referential. Its 322,627-byte arXiv PDF should become a URL plus hash. |

**Severity tally** (23 labelled findings): 1 CRITICAL, 2 MAJOR, 5 MINOR, 10 VERIFIED_PASS, 5 OPEN. The CRITICAL is 23D's, confirmed. The two MAJORs are 23D's B−L phenomenology (confirmed) and this audit's scope finding.

## Certified results

These rest on exact rational arithmetic in this folder's own code. Lean 4.36.0 re-checks the parts listed under Lean coverage.

- **Spectrum.**
  - The independent engine (`orbifold.py`, `analysis.py`) works from (E.1)–(E.5).
  - It gives 92 irreps, 178 weights and 18 roots. Every chiral state is integrally charged.
  - Each of the eight printed U(1) columns of Table E.2 (q_X, q_anom, q₁…q₆) is reproduced exactly by a root-orthogonal 16-vector, listed in `outputs/spectrum_match.json`.
  - q_ℤ₄R = q_X + R′₂ + 2n₃ holds on 92/92 rows.
  - t_anom = (−5,1,3,1,1,1,1,1; −2,−2,1,1,−1,−1,−2,−2), with Tr Q_anom = 360. All five mixed SU(N)²–Q_anom traces equal 15 and Tr Y²Q_anom = 25: universal, with 360/24 = 15 and k_Y·15 = 25.
- **Conventions in E.2.**
  - The source's weights are the negatives of this engine's.
  - With Y = (0,0,0,½,½,−⅓,−⅓,−⅓; 0⁸), every printed q_Y matches. That Y is minus the standard hypercharge under the E.1 field names.
  - The hidden slots of E.2 read (z, y), not (y, z). The (y, z) order matches q_X on only 80 of 92 rows.
- **Extra U(1).**
  - The 29 switched-on components have weight rank 10.
  - The canonical generator in the 6-dimensional null space, orthogonal to Y and to the unbroken SU(3)_C, SU(2)_L and SU(2)_z roots and normalised to Q(q) = 1, equals 23D's t_extra exactly.
  - Its level is 2t² = 140. t_BL = (t_ex + 4Y)/5 = (0⁵, ⅔, ⅔, ⅔; 0⁴, 1, 1, 0, 0) has level 20/3.
  - t_ex · t_anom = 0, so no universal-axion Stückelberg mass arises.
  - Tr Q_ex = Tr Q_ex³ = 0, so no other GS term is needed.
- **The marked support cannot be extended.**
  - The parity search runs over the full candidate group: Cartan torus × ℤ₄³ (plane H-momenta) × ℤ₂⁶ (k, l, n₁, n₃, n₅, n₂+n₄+n₆). This group contains every Cartan lift of the source's ℤ₄^R.
  - With the 29 marked VEVs it has 256 parity elements.
  - Adding any one of the 23 Q_ex-charged SM-singlet components leaves **zero**, both with and without the Higgs condition.
  - Solvability is decided exactly through an integer left-kernel basis.
- **The source parity is locked model-wide.**
  - The 112 generating hidden-gauge invariants are SM singlets, SU(3)_h mesons, baryons and antibaryons, and SU(2) bilinears. Each has Q_ex ∈ {0, ±5}.
  - Q_ex ≠ 0 exactly when the printed q_ℤ₄R is odd.
  - Hence no D-flat combination evades the lock under the source's own parity element. Escape requires a different parity element (A01).
- **Composite route.**
  - On the marked support the only unbroken confining hidden factor is SU(2)_z. SU(3)_h and SU(2)_y are broken by the x and y VEVs.
  - Every z doublet has Q_ex = 0, so no SU(2)_z condensate can break U(1)_ex.
- **Discrete anomalies and operators.**
  - The source ℤ₄^R element has the same anomaly phase, 1/2, for SU(3)_C, SU(2)_L, SU(3)_h, SU(2)_y and SU(2)_z; its square has 0.
  - In this audit's printed-representative bookkeeping the mixed coefficients are (SU(3)_C, SU(2)_L, SU(3)_h, SU(2)_y, SU(2)_z) = (−1, −3, 7, 5, 5) with A_grav = −21 + 34 − 7 + 26 = 32. 23D reports (3, 1, 7, 1, 3) and 28. The residues are identical (odd mixed coefficients, even A_grav), so the GS congruences hold. The integers depend on representatives.
  - Operator sums are listed in the task table.

## Numerical results

- **Leading-order D-flatness of the marked support.** An LP over the 33 R-neutral marked invariants, requiring every one of the 27 VEV fields to appear, is feasible. The maximal D-flat cones (`outputs/spot_checks.json`) have abelian rank:
  - 7 for the marked R-neutral set;
  - 7 for all 85 source-parity-even invariants of the model;
  - 8 for all 112 invariants.
  - Only 11 invariants have negative q_anom and can cancel the FI term, and none of them is Q_ex-charged.
- **Strict matter-parity search (`outputs/parity_search.json`).**
  - Method: 16 randomised greedy runs, FI-seeded with the 11 negative-q_anom invariants.
  - Kept element: −1 on the 15 matter multiplets, +1 on the light Higgs pair (h̄₁, h₁), every discrete mixed anomaly phase 0 (512 allowed discrete parts).
  - Result: 11 runs end in a support whose maximal D-flat cone has abelian rank 8 and contains 10 Q_ex-charged invariants. That breaks all U(1)s except Y while keeping an exact, anomaly-free matter parity.
- **ℤ₄^R search (`outputs/z4r_search.json`).**
  - Method: 24 runs.
  - Kept element: a ℤ₄^R with the source's charges (matter 1, (h̄₁, h₁) 0, θ 1) and universal anomaly 0 or ½, so that its square is exact.
  - Result: 4 runs end in a D-flat cone of rank 8 with Q_ex-charged invariants.
  - On the marked support the same group has 128 such elements.
- **Re-verification.** `test_audit.py` re-verifies the best support of each search exactly: solvability with the recorded element, abelian rank 8, the anomaly phases, and the charged count. The D-flat cone is the numerical part.
- **F-gradient ranks** at random integer points: 7 (13 SU(3)_h R = 2 monomials) + 4 (8 SU(2)_y) + 12 (12 singlets) = 23.
- **Yukawa ranks** with random coefficients on the selection-rule-allowed trilinears: (3, 2, 2). The allowed lists are identical to 23D's.

## Findings on 23D

**VERIFIED_PASS — T01.** *Reachability control.* This audit matches the marked model itself, which supersedes the control. 23D's control tests rerun and pass.

**MINOR — T02.** *Benchmark locator: Appendix C, not A.* Accepted, not re-checked; immaterial to the physics.

**VERIFIED_PASS — T03.** *Marked gauge embedding and spectrum.* Reproduced by an independent engine and an independent transcription; see Certified results.

**VERIFIED_PASS — T04.** *Hypercharge and continuous anomalies.* k_Y = 5/3; t_anom identical; 360, 15 (five times) and 25 reproduced.

**MINOR — T05.** *Table E.2 hypercharge signs.* Confirmed: under the E.1 names the printed q_Y is minus the standard Y on every row.

**VERIFIED_PASS — T06.** *Discrete R symmetry and anomaly test.* The formula holds on 92/92 rows. The anomaly is universal, ½; its square is anomaly-free. The source-charge ℤ₄^R survives the marked support. The representative issue is recorded as A05.

**VERIFIED_PASS — T07.** *Leading D terms.* A numerical LP witness agrees. 23D's rational certificate was not re-derived.

**CRITICAL — T08.** *An extra U(1) survives the marked support.* CONFIRMED in every number: rank 10, generator, rank 7, orthogonality, trace, and the 13/10 counts.
- The source's claim is wrong.
- 23D's transcription is right: this audit's independent transcription of the 29 components reproduces the same rank and generator.
- No mass source was missed:
  - The generator is orthogonal to t_anom, so the universal axion does not couple.
  - The traces vanish, so no non-universal GS term exists.
  - The blow-up modes are the VEV'd twisted fields, whose axion couplings are exactly the Higgs mechanism already counted.

**MAJOR — T09.** *B−L phenomenology.* Q_ex = 5(B−L) − 4Y on all 15 matter and 7 Higgs multiplets, and both Higgs types have B−L = 0. The B−L level is 20/3. The Weinberg operator has Q_ex = −10, so it is forbidden. A massless B−L vector with a tree-level unified coupling is excluded by fifth-force bounds by many orders of magnitude. The arithmetic is verified; 23D's MICROSCOPE number was not recomputed. Scope: the marked support only (A01).

**OPEN — T10.** *F-flatness and C1.*
- Counts verified: 23 constraints; 19 + 6 = 25 directions.
- The source's 18 = 29 − 11 rests on the wrong rank.
- With unspecified (D.11) functions and no Hessian, C1 stays OPEN.
- If the constraints are transverse, the generic count leaves 2 flat directions.

**OPEN — T11.** *Perturbative mass selection (Higgs rank 5, triplet rank 3).* Not independently recomputed. 23D's tests rerun and pass. Labelled OPEN, not VERIFIED_PASS, because replay is not verification.

**VERIFIED_PASS — T12.** *Operator charges and the dimension-5 estimate.* All sums are reproduced, and m₃/₂/M_Pl² = 1.687×10⁻³⁴ GeV⁻¹ at 1 TeV with reduced M_Pl = 2.435×10¹⁸ GeV.

**VERIFIED_PASS — T13.** *First Yukawa texture.* Ranks (3, 2, 2), with the same allowed trilinears:
- up: q₁ū₁h̄₃, q₂ū₂h̄₃, q₃ū₃h̄₁;
- down: q₁d̄₃h₆, q₂d̄₃h₅, q₃d̄₁h₆, q₃d̄₂h₅;
- leptons: the same with q, d̄ replaced by ℓ, ē.

**OPEN — T14.** *Tier B and the full low-energy theory.* Agreed.

## New findings of this audit

**MAJOR — A01.** *Scope: SUPPORT-ONLY.*
- In the same model, leading-order D-flat supports exist that break all eight non-hypercharge U(1)s, including U(1)_ex.
- Some keep an exact, anomaly-free matter parity that is even on (h̄₁, h₁): 11/16 runs.
- Others keep a ℤ₄^R with the source's charges whose square is exact: 4/24 runs.
- The surviving element is not the source's. It combines discrete parts with hidden-U(1) rotations under which some Q_ex = ±5 invariants are even.
- This turns the 23D KILL from a model verdict into a support verdict, and is the basis of the HOLD recommendation.
- Best supports for Wave 24 are in `wave24_handoff.json` → `scope.best_parity_support` and `scope.best_z4r_support`.

**VERIFIED_PASS — A02.** *The marked support cannot be extended.* With the marked VEVs fixed, no candidate parity survives the addition of any charged component. The group searched is far larger than 23D's single recorded parity, so 23D's KILL of the published support is robust.

**VERIFIED_PASS — A03.** *The source parity is locked model-wide.* Q_ex ∈ {0, ±5}, and Q_ex ≠ 0 ⇔ odd q_ℤ₄R, on all 112 generating invariants (Lean `parity_lock`, `charge_values`). The maximal D-flat cone of source-parity-even invariants has rank 7.

**VERIFIED_PASS — A04.** *Composite-condensate route.*
- Closed on the marked support: the only unbroken confining factor is SU(2)_z, and z doublets have Q_ex = 0.
- In other supports the question is moot, because elementary breaking exists (A01).
- Non-holomorphic or SUSY-breaking condensates are not computable here.

**MINOR — A05.** *Discrete anomaly integers depend on representatives.* (3, 1, 28) and this audit's (−1, −3, 7, 5, 5; 32) differ only by R-charge representatives. Only the residues modulo η = 2 are physical, and they agree. 23D's headline should quote residues.

**MINOR — A06.** *23D committed the arXiv PDF.* `sources/1012.4574v1/source.pdf` is 322,627 bytes, sha256 `13bac25b…`. Before any PR it should be replaced by the URL and hash, and the history squashed so the blob leaves the branch.

**MINOR — A07.** *23D's handoff mutation tests are self-referential.* All 77 paths are mutated, but each is compared with a recomputation by the same code, not an independent value. Coverage is complete; independence is not.

**OPEN — A08.** *The counterexample supports are not yet vacua.* Unchecked on them:
- F-flatness;
- the masses of exotic vectorlike triplets and doublets;
- whether exactly one Higgs pair stays light;
- Yukawa ranks;
- higher-order D terms.

**OPEN — A09.** *Literature routes are not audited for the extra U(1).*
- [0708.2691](https://www.alphaxiv.org/abs/0708.2691) is ℤ₆-II. Its R parity is a subgroup of B−L broken by B−L = ±2 singlets, and it claims no extra U(1), but it has no ℤ₄^R.
- [1009.0905](https://www.alphaxiv.org/abs/1009.0905) and [1102.3595](https://www.alphaxiv.org/abs/1102.3595) give a ℤ₄^R × ℤ₂ vacuum of the [0911.4905](https://www.alphaxiv.org/abs/0911.4905) model, with rank-2 Y_e and Y_d.
- 1102.3595's footnote 4 credits 1012.4574 with avoiding the extra ℤ₂.
- None was replayed, and erratum 4 forbids trusting their tables.

## Route, best next model and strikes

- **Route: HOLD (recommendation).**
  - The published support is dead for C2 together with tier A.
  - The model is not: the same spectrum, certified twice, carries D-flat supports with full abelian breaking and an exact parity or ℤ₄^R.
- **Best next model.** The Kappl et al. model itself, re-vacuumed on `scope.best_z4r_support`, at about 3 local CPU core-hours. Steps, in order:
  1. an exact rational D-flat certificate;
  2. F-flatness of the R = 2 monomials to degree 6;
  3. Higgs, triplet and exotic mass matrices through degree 6 via the selection rules already coded here;
  4. Yukawa ranks.
  - **Stop rule:** if no support with a single light Higgs pair and no light exotics survives step 3, KILL the model.
- **Secondary model.** The 1102.3595 vacuum of 0911.4905, at about 2 core-hours: transcribe its shifts, then run this folder's rank and remnant tests. It carries ℤ₄^R but a rank-2 C3 handicap. 0708.2691's ℤ₆-II models give parity only, without ℤ₄^R, which is weaker for tier A dimension-5 safety.
- **Strike (recommendation).** One new strike, scoped to the published support of 1012.4574, not to the model or the ℤ₄^R orbifold route.
  - **Pool with BHOP (erratum 40) at the mechanism level only.** The shared physical mechanism: matter parity is locked to an unbroken (B−L)-type U(1) whose charged SM-singlet invariants are all parity-odd, so C2 (no extra vector) and strict tier A exclude each other on that support.
  - In BHOP the lock is structural for the class (3(B−L) ∈ {0, ±3}). Here it is escapable inside the model by a different parity element.
  - **Do not pool with 22B (erratum 43).** Its U(1)_θ has a different origin, following erratum 43's own non-pooling precedent.
- **22D note.** 22D's ℤ₄ block-diagonal mass matrix, with 40 massless exotics and RPV operators allowed after a class-2 VEV, shows the same exclusion pattern: a protecting symmetry also protects unwanted light states. It is a discrete-selection-rule analogue, not the same mechanism, because no continuous vector is involved. This verdict is independent of it.

## Definition-of-Done gates (Core Link 3)

| Gate | Before | After this audit |
|---|---|---|
| C2 | FAIL on the marked support (23D) | FAIL on the marked support, confirmed and shown non-extendable. Model-wide: OPEN, with D-flat full-breaking witnesses. |
| C4 tier A (exact matter parity) | FAIL on the marked support | The same on the marked support. Model-wide: OPEN, with witnesses carrying an exact anomaly-free parity or ℤ₄^R. |
| C1 | OPEN | OPEN (23 vs 25 verified) |
| C3 | PARTIAL | PARTIAL (3, 2, 2 verified) |
| Spectrum benchmark | certified by 23D | certified by two independent engines and transcriptions |

## Lean coverage

`AuditChecks.lean` uses Lean 4.36.0 with pure `Init`. Every theorem is closed by `decide +kernel`: 0 sorry, 0 `native_decide`, 0 warnings. The axioms used are a subset of {propext, Classical.choice, Quot.sound}. Each theorem checks integer data exported by `lean_gen.py`:
- `tex_kills_vev`: t_ex is orthogonal to the 29 VEV component weights.
- `tex_perp_Y`, `tex_perp_anom`: orthogonality to Y and to t_anom.
- `qex_families`: the Q_ex of the 22 family and Higgs multiplets.
- `parity_lock`: Q_ex ≠ 0 ⇔ odd q_ℤ₄R on the 112 invariants.
- `charge_values`: Q_ex ∈ {0, ±5} on the 112 invariants.
- `z4r_universal`, `parity_anomaly_free`: the anomaly phases of the source element and of its square.
- `operator_charges`: the 11 operator sums mod 4.

Four mutations are live and break compilation: one t_ex entry, the parity of one invariant, one adjoint anomaly coefficient, and one operator sum. The Lean checks arithmetic on exported data. It does not derive the spectrum, the weights or the D-flat cones.

## Reproduce

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B reproduce.py          # all outputs, Lean, handoff; about 8 CPU minutes
python3 -B -m pytest -p no:cacheprovider -W error -v test_audit.py
```

- Code:
  - `orbifold.py`: the engine;
  - `model_kappl.py`: transcribed inputs;
  - `analysis.py`: factors, irreps, convention and table match;
  - `vacuum.py`: ranks and t_ex;
  - `singlets.py`: enumeration, remnant test, anomalies, D-flat LPs, searches;
  - `checks.py`: spot checks;
  - `lean_gen.py`: the Lean generator.
- `table_e2_transcription.tsv` is this audit's own transcription of Table E.2.

The runs used about 1.5 (estimate; under 2) CPU core-hours locally, against the 8-hour cap. Remote spend was \$0. Nothing was pushed and no PR was opened.

## Honest Open Limits

- **A01 is existence at leading order, not a vacuum.**
  - The D-flat cones come from a numerical LP with canonical Kähler metric. They have no exact rational certificate.
  - F-flatness, the exotic and Higgs mass matrices, Yukawa ranks, and moduli stabilisation are unchecked on those supports. Any of them can still kill every such support.
- **The searches are randomised greedy, not exhaustive.** Failed runs say nothing about non-existence. Only the successes are evidence, and they are re-verified exactly.
- **The candidate group is the Cartan torus × the discrete plane/space-group charges, with zero discrete torsion.**
  - The hidden nonabelian Weyl group and non-gauge geometric symmetries of the orbifold are not included. Including them can only enlarge the set of parities.
  - The anomaly filter uses this audit's bookkeeping, as in 1009.0905 Eq. (14). The gauge-torus part is treated as gauge.
- **Not independently re-derived:** 23D's Higgs and triplet mass ranks (5, 3); its rational D-term certificate; the Appendix C benchmark locator; the MICROSCOPE coupling comparison.
- **The composite statement covers holomorphic SUSY vacua only.** Non-SUSY or non-holomorphic condensates are not computable with these tools.
- **The literature models (0708.2691, 1009.0905 / 1102.3595, 0911.4905) are not replayed.** Their no-extra-U(1) claims are unverified, and 1012.4574's own claim failed this test.
- **The Lean file checks arithmetic on exported integers.** The spectrum, the transcription and the LPs rest on Python with exact rationals, apart from the LP.
- **The hidden-slot and hypercharge-sign conventions were inferred** from the best match to the printed table (92/92). They are not stated in the source.
