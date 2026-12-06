# Audit X24G: Track 24G's K3a collapse and restriction-rank pilot, and the ranking of C1 routes

- **Auditor:** claude-opus-5.5 (cross-family; 24G was authored by gpt-6.2-sol).
- **Branch:** `research/wave24-audit-x24g-k3a-collapse-restriction-pilot-2026-12-04`, from clean `main` `35f67a9`. 24G was read only through `git show` and `git archive` of `dc2a493` (gate `a5c4454`). None of its code is imported, and nothing of it is merged.
- **Task file:** `audit_x24g.md`, sha256 `c04ae5c0…4652`.
- **Core Link moved:** Link 3, criterion C1 (all moduli stabilized with a positive Hessian; a SUSY AdS point suffices, O113). The audit moves it through two mechanisms:
  - it certifies where the K3a quiver-collapse construction fails (the strict one-D-term stencil);
  - it finds where the construction survives on the same seeds (the ρ = r stencil, with certified point contractions on MMNS orome).
- **Compute:** 1.51 local core-hours at the final build (development run plus one fresh end-to-end reproduction that matched it on every mark), against a 5 core-hour cap (see `compute_ledger.tsv`). The largest single job was the D4 phase at 761 CPU-s. Every job ran one at a time, at most 2 threads, under RLIMIT_CPU = 30 core-minutes, with the 1-minute load read in-process at ≤ 16. Remote spend is $0.

## Verdict

**The strict-stencil exclusion is CONFIRMED-WITH-SCOPE.**
- I recomputed all 1,804 prime marks of the 15 phase records (14 distinct fans) with an independent exact engine. They agree with 24G on every Gram matrix, rank, S³, d_pub and d_all (1,804 of 1,804), and every irreducible mark has restriction rank ≥ 2, each with an explicit nonzero 2×2 minor.
- The scope is the toric marks of the published chambers, with the published condenser support.

**The K3a route is STRIKE-ONE (scoped) for the strict stencil.**
- Two named variants are OPEN, and neither is killed:
  - **K3a-ρ=r:** r quiver D-terms, with h¹¹ − r published condensers disjoint from S.
  - **K3a-P²-other-chamber.**
- The decisive new fact concerns MMNS **orome**:
  - rays 82, 86 (dP₃, r = 4) and 87 (dP₂, r = 3) have zero ρ = r deficit, pass the dP filter, and carry an **exact toric point-contraction certificate** in both orome chambers;
  - the only thing that blocks them is the literal flux margin L − Q = −1 (the K2-type designed anti-D3, O113).

**Recommendation (PASS / HOLD / KILL):** HOLD the strict stencil (strike one). The next C1 computation is route **a2**, at about 1.5 core-hours (judgment):
- a perturbative PFV flux enumeration with Q ≤ L = 50 at orome's published orientifold;
- then the quiver D-term and fractional-charge check on rays 82, 86 and 87.

Route c (CFI §6.2) is a close second.

**Severity tally (23 findings):** 0 CRITICAL / 0 MAJOR / 6 MINOR / 13 VERIFIED_PASS / 4 OPEN. Every verdict above is computed from grades by `verdict_x.py` (erratum 51), and each one has a grade-flip test.

| Task | Verdict | Key numbers |
|---|---|---|
| 1. Restriction-rank certificates | VERIFIED_PASS | 1,804 / 1,804 marks agree with 24G; rank ≥ 2 everywhere (minimum 2); 0 inertia violations; 0 kernel-lemma violations; 282-mark sample (100 random + extremal) with rechecked minors; 6 minors, the minor-independence lemma and 3 kernel-stencil lemmas in Lean |
| 2. Scope of the exclusion | CONFIRMED-WITH-SCOPE | 3 split K1 marks closed (component Gram = G/(g+1)); 18,516 P² triangles, 1,146 strict-ready, all on MMNS (margin −1); ρ = r: 368 zero-deficit marks, 302 weak-dP, 6 with certified contraction (orome), D1-alt ray 115 certified non-isolated, D4 ray 195 open |
| 3. Two-strike accounting | strict count 1, inclusive count 2 | 24G is a certified structural obstruction, scoped (strike one for the strict stencil on DKMMR/MMNS seeds). With K2 counted as literal-flux-specific, the inclusive reading gives two consecutive tracks and a stop for "K3a on the literal MMNS fluxes" only |
| 4. Ranked C1 routes | a2 > c > b > e > a1; d BLOCKED | scores 0.467 / 0.400 / 0.300 / 0.250 / 0.100 (judgment inputs, labelled) |
| 5. Pre-registration and hygiene | VERIFIED_PASS | gate commit holds only the 4 gate files, unchanged to final, 37.2 min earlier; 24G replay byte-identical; 29 passed; Lean 8 theorems, 4 of 4 mutations rejected; figure ArialMT at 300 dpi |

## What is Certified and what is Numerical

**Certified** (exact rational arithmetic, or an exact certificate rechecked in exact arithmetic):
- **The fans.** Each star triangulation from the published heights carries an exact lifting certificate on every cone, per-facet and total volumes, wall pairing and fineness. Floating hulls only propose cells (decision D14). tulkas/AdS needed the affine-reduced strategy on one facet; its plain hull returned a non-lower cell with an exact gap of −3.
- Batyrev Hodge numbers, which match every record.
- Triple intersections from the ambient linear-relation recursion; c₂·D; χ(O_S) against Braun's h• formula (0 mismatches).
- Every Gram matrix, rank, inertia and explicit minor; d_pub, d_all and d_rigid class ranks; the kernel inequality on every mark.
- Split-component divisibility on rays 50–52 of D2.
- The P² triangle screen and strict-ready class ranks.
- The 286 point-contraction certificates on distinct fans (294 counting the aule/dS alias; status CERTIFIED: ambient-nef J with J|_S ≡ 0 and an orbit-finiteness test, all exact).
- The probe's span test: six curves outside S on D1-alt ray 115 are forced to collapse with S.
- Lefschetz sums; curvature budgets; the controls.
- The Lean file: 18 theorems, 0 sorry, permitted axioms only.

**Numerical:**
- The zero-wall sets that the contraction LP finds (HiGHS, 1e-7). A NOT_BIG status is inconclusive, never an obstruction.
- The probe's "ambient J kills 158 / 3 other surfaces" counts.
- Nothing else headline-bearing. The route scores rest on labelled judgment inputs (p_kill, reach, cost) and are not measurements.

## 1. The restriction-rank certificates (main probe A)

**Independent rebuild.** I rebuilt all 15 phase records rather than the required three (decision D01).
- Each record goes through its own Batyrev Hodge numbers, an exactly certified star triangulation from the published heights, and triple numbers from the ambient recursion.
- The aule/dS record is an exact alias of aule/AdS (same record and same fan sha256 `5a5fd079…`), so 14 fans are distinct, as 24G found.
- Agreement with 24G's `stage1_rows.json` (sha256 `f8d4ab88…`) is total: Gram, rank, S³, split, d_pub and d_all match on 1,804 of 1,804 marks, and the rank histograms are equal in 14 of 14 phases.

| Phase | Slot | h¹¹ | h²¹ | Marks | Min rank | Min δ_strict | Min δ_ρ=r | Literal L − Q | Lefschetz N_O3 (list) | P² strict-ready |
|---|---|---|---|---|---|---|---|---|---|---|
| 5-113-4627 main | D1 | 113 | 5 | 117 | 2 | 2 | 0 | 4 | 59 (DKMMR quotes 48) | 0 / 739 |
| 5-113-4627 alternative | D1 | 113 | 5 | 117 | 2 | 2 | 0 | 35/2 | 48 | 0 / 739 |
| 7-51-13590 | D2 (K1, non-favorable) | 51 | 7 | 52 | 2 | 6 | 4 | 5 | – | 0 / 67 |
| 5-81-3213 | D3 | 81 | 5 | 85 | 2 | 4 | 1 | 17/2 | – | 0 / 168 |
| 4-214-647 | D4 | 214 | 4 | 218 | 2 | 2 | 0 | 17/2 | – | 0 / 4,437 |
| aule AdS (= dS) | M1 | 93 | 5 | 97 | 2 | 1 | 0 | −1 | 40 (40) | 300 / 300 |
| orome AdS, dS | M2 | 93 | 5 | 97 | 2 | 1 | 0 | −1 | 34 (34) | 312 / 312 |
| manwe AdS / dS | M3 | 150 | 8 | 154 | 2 | 1 | 0 | −1 | 59 / 60 (59) | 37 / 1,907 |
| lorien AdS / dS | M3 | 150 | 8 | 154 | 2 | 1 | 0 | −1 | 60 / 61 (60) | 37 / 1,907 |
| tulkas AdS / dS | M3 | 150 | 8 | 154 | 2 | 1 | 0 | −1 | 67 / 68 (68) | 37 / 1,907 |

**Sample.** `outputs/sample_marks.tsv` lists 282 marks: 100 drawn at random (seed 24) plus every minimum-rank, minimum-deficit and split mark, and 24G's D1 example. Each carries its explicit minor (rows, columns, entries, determinant), rechecked. 24G's example (D1 main ray 1: diag(−2, −2), determinant 4) and five sampled minors are Lean theorems decided by `decide`.

**Hodge index and its scope.** G_ij = D_i·D_j·S is the Gram matrix of the classes D_i|_S under the intersection form of S.
- **The bound.** rank G ≤ dim span{D_i|_S} ≤ r is elementary: a Gram matrix's rank never exceeds the dimension of the span.
- **Equality.** When the span contains an ample class (the restriction of an ambient ample divisor), Hodge index makes the form nondegenerate of signature (1, dim − 1), so rank G = dim span. I checked inertia (1, r − 1, ·) on every mark, with 0 violations.
- **On non-favorable phases (K1),** toric divisors do not span H¹¹(X). rank G then bounds only the toric part of the restriction from below. That is still a valid lower bound on r, and it is all the exclusion needs.

**The X24A lemma.** A divisor class disjoint from S restricts to zero on S, so condenser classes disjoint from S lie in ker(N¹(X) → N¹(S)), which has dimension h¹¹ − r.
- This holds for any condenser classes, toric or not.
- h¹¹ − 1 independent disjoint condensers therefore force r ≤ 1.
- I checked d_all ≤ (toric dimension − r) and d_pub ≤ d_all exactly on every mark, with 0 violations. The arithmetic form is a Lean theorem (`strict_excluded`, `strict_needs_rank_one`, `generalized_gap`).

**Is the strict stencil the right object?** It is the right object for one D-term, and it is stricter than K3a needs.
- A quiver collapse with r independent curve classes on S is driven by r D-terms (FI terms).
  - Cicoli, Mayrhofer and Valandro (arXiv:1110.3333, §2.3.4) note that "if n = r we would be driven to the quiver locus by the D-term conditions".
  - 1304.0022 and 1706.06128 realize dP₀ quivers collapsed by D-terms, with condensers on divisors that do not meet the visible stack.
- The condensers then need to fix only the h¹¹ − r kernel directions. The natural generalization is d_pub = h¹¹ − r (the ρ = r stencil), which erratum 58's rank amendment anticipates. I screen it in §2.

## 2. Scope of the exclusion

The exclusion covers the toric prime marks of the 14 published chambers against the published condenser support. Each uncovered item is assessed below.

1. **The three split K1 marks (D2 rays 50, 51, 52; g + 1 = 2): closed.**
   - For a 2-face-interior ray, D_s → ℙ¹ is fibred by the dual-edge character χ^{m_e}, and the g + 1 components of S are fibres over the roots. Fibres of one map to ℙ¹ are algebraically equivalent, so every component pairing is κ/(g + 1).
   - All entries are exactly divisible by 2, and the component rank equals rank G ≥ 2. 24G's component-level OPEN is over-conservative (MINOR).
2. **Other chambers: a realistic scope item on MMNS only.**
   - **The screen.** A 2-face-interior s is P² in some fine triangulation of its 2-face iff a lattice triangle of the face has s as its only non-vertex point (s is then the barycentre).
   - **Why the screen is complete.** Let ℓ₁, ℓ₂, ℓ₃ be affine functions that vanish on the edges of such a triangle T and are negative inside it. Heights max(0, ℓ₁, ℓ₂, ℓ₃) + ε|p|² (small ε) give a regular fine triangulation of the polytope in which T is subdivided only by its own points, so the cells abs, bcs and cas form the star of s and D_s ≅ ℙ². X depends only on the 2-face triangulations. So the screen is phase-independent, and an empty result certifies the negative for every fine 2-face triangulation.
   - **Result: 18,516 P² triangles and 1,146 strict-ready.** Strict-ready means the published condensers off {a, b, c, s} span h¹¹ − 1 classes.
     - Every one is on MMNS: all 300 aule and all 312 orome triangles, and 37 per M3 chamber.
     - DKMMR has **zero** strict-ready triangles, a certified negative for these points in every chamber.
   - **The literal margin still binds.** The budget L = (2 + h¹¹ + h²¹)/2 is chamber-independent: N_O3 + Σχ(O7) = 2(2 + h¹¹ + h²¹) holds in every chamber, and Hodge numbers are birational invariants. So the MMNS literal margin of −1 binds in every chamber, and the variant is OPEN, not PASS.
3. **Non-toric (autochthonous) contractible surfaces: OPEN, low prior.**
   - On favorable phases every effective divisor class is a toric combination, but a non-toric prime surface could still be contractible.
   - No such surface is known on these seeds, and finding one needs non-toric Mori-cone data (for example GV invariants).
   - I rate it unrealistic as a reopening route compared with a2 and b.
4. **Higher-codimension collapse walls (simultaneous collapse of several surfaces): realistic, and partly mapped.**
   - D1-alt ray 115 is a certified example of forced simultaneous collapse: six curves outside S have classes in the span of S's curve classes, so no Kähler face shrinks S alone.
   - Treating multi-surface collapses as quiver loci is open, and would be a different stencil.
5. **Intersecting neutral instantons (after the charged-Ext and Freed–Witten tests): low yield.**
   - A prime D_k meeting a projective S has D_k|_S ≠ 0. If the fractional-brane fluxes span NS(S), the E3 is charged under the quiver U(1)s, and only matter-dressed terms survive; these vanish at zero VEV.
   - 1110.3333 §2.2 states this tension, after Blumenhagen, Moster and Plauschinn (0711.3389). Baumann et al. (hep-th/0607050) show that the condenser prefactor A(X) vanishes on the four-cycle's embedding locus, which is the D3-position version of the same effect.
   - Spanning was not checked here (finding X24G-21 is OPEN). This is route a1, rated p_kill 0.9.
6. **D-term and gauged-direction mechanisms: the live reopening.** This is the ρ = r stencil:
   - 368 zero-deficit marks; 302 pass the weak-dP filter;
   - **6 certified point contractions, all on orome (rays 82, 86, 87 in both chambers), all with literal margin −1;**
   - on margin-ok DKMMR phases, two candidates:
     - **D1-alt ray 115 (dP₃): certified non-isolated.** The six forced curves are `D_10·D_108`, `D_10·D_112`, `D_35·D_87`, `D_35·D_100`, `D_40·D_87` and `D_40·D_100`.
     - **D4 ray 195 (dP₂): OPEN.** It is NOT_BIG in the published ambient chamber, where the maximal ambient-nef J also kills 158 other surfaces, but nothing is forced exactly on X.

**The optional Kreuzer–Skarke expansion frozen at zero.** The freeze was defensible for a pilot whose stage specification (`k3a_preflight.md`) audits the published seeds first. It also meant 24G could not see the other-chamber P² walls.

A catalog scan is well posed if it is staged at polytope level:
1. P² triangles in 2-faces (no triangulation needed);
2. strict-ready or ρ = r class ranks;
3. orientifold involutions (2305.06363 gives the enumeration);
4. PFV at Q ≤ L.

Its cost is about 1 core-hour per thousand favorable small-h²¹ polytopes for stages 1–2 (judgment). This audit's seeds suggest the expected geometric yield is high: 612 of 612 P² triangles on the h²¹ = 5 MMNS seeds are strict-ready. The binding stage is the flux margin, not geometry.

## 3. Two-strike accounting (erratum 36, rule 3)

- **24G** is a certified structural obstruction, scoped to the toric marks of the published chambers under the strict stencil. It is neither a catalog miss nor INCOMPLETE: 24G's INCOMPLETE label comes only from its frozen coverage rule (non-toric marks unexplored), which understates its own result (finding X24G-18, MINOR).
- **For "small-W₀ KKLT with a sequestered chiral D3 sector":**
  - K1 is NARROWED, which is not a strike.
  - K2 is UPHELD literally under O113. It is flux-specific (the designed anti-D3), not structural.
  - 24G is a certified structural obstruction.
- **Strict count: 1.** Strike one; no stop.
- **Inclusive count** (literal flux-specific obstructions counted): **2 consecutive** (24A K2, then 24G), so stop drilling **"K3a on the literal MMNS fluxes"**.
- **Either reading leaves the ρ = r stencil alive.**
  - Neither obstruction applies to it: the rank obstruction is specific to r = 1, and the margin obstruction is specific to the literal flux.
  - Route a2 changes both the stencil and the flux. Under rule 3 it is the structurally distinct pivot, not a third drill.

## 4. Ranked C1 routes (main probe B)

Score = (1 − p_kill) · reach / cost. p_kill, reach and cost are judgment inputs, labelled as such in `routes.tsv`. Blocked routes are ranked last.

| Rank | Route | Cost (core-hours) | p_kill (judgment) | Reach | Score | Single next computation |
|---|---|---|---|---|---|---|
| 1 | **a2: K3a-ρ=r** (geometry certified on orome; literal flux margin to repair) | 1.5 | 0.65 | 2 | 0.467 | Perturbative PFV enumeration with Q ≤ L = 50 at orome's published orientifold (h²¹ = 5; aule shares the margin and carries strict-ready P² chambers). Keep rays 82, 86 and 87 off the condenser list. Then quiver D-terms and fractional charges. None of the three is an O7, but each meets two O7 divisors (82: rays 39, 70; 86: rays 3, 70; 87: rays 10, 32), so the quiver is orientifolded as in 1706.06128. Rays 82 and 86 meet each other, so they are alternative collapse loci rather than a pair. Secondary: certify an isolated contraction on X for D4 ray 195 |
| 2 | c: CFI §6.2 metric-flux SUSY AdS (hep-th/0506066) | 1.5 | 0.70 | 2 | 0.400 | Exact rederivation of the minimum (tadpoles, metric-flux Bianchi, quantization) and the full closed+open mass matrix with Stückelberg mixing. The one physical massless RR axion (erratum 58) must be lifted for C1. KK versus AdS scale versus h₀ |
| 3 | b: K3a catalog | 2.0 | 0.70 | 2 | 0.300 | Polytope-level P² plus strict-ready / ρ = r screen over a frozen favorable small-h²¹ KS slice, then orientifolds, then PFV |
| 4 | e: heterotic H1 Pfaffians on 22B | 2.0 | 0.50 | 1 | 0.250 | Pfaffian superpotential on 22B's H1 curves. It cannot fix the M02 m₃/₂ floor (MJ4) |
| 5 | a1: K3a relaxed, intersecting neutral E3 | 1.0 | 0.90 | 1 | 0.100 | Ext and charge table of every published condenser meeting a marked S |
| – | d: ℤ₄^R orbifold C1 (1012.4574) | 3.0 | 0.50 | 2 | BLOCKED | Waits on 24F / X24F F-flatness (erratum 57) |
| – | f: a structurally distinct alternative judged stronger | – | – | – | none | None beyond a2 and c: rigid DGKT A1 is UPHELD and diagonal LVS is closed by D2 |

**Sensitivity.** a2 and c are close. c overtakes a2 if p_kill(a2) > 0.70 or p_kill(c) < 0.65.
- My reason for a2: its first stage is a cheap, sharp kill test on a geometry already certified point-contractible.
- c starts with a known massless axion that C1 forbids unless something lifts it.

**Which outcomes need the user:**
- **Gate ii:**
  - adopting c (IIA CFI) as the primary C1 branch in place of IIB K3a;
  - or, if a2's perturbative stage finds no PFV flux with Q ≤ L on orome (and aule), retiring K3a on the DKMMR/MMNS seeds in favour of b or c.
- **Gate i:**
  - any remote compute for a2's GV / small-W₀ stage;
  - b's PFV / GV stage beyond the local cap.

  Neither first stage needs it.

## 5. Pre-registration and hygiene (24G)

- **Gate commit.** `a5c4454` holds exactly `design_gate.json`, `seeds.tsv`, `test_gate.py` and `verdict.py`. They are unchanged to `dc2a493`, which is 37.2 minutes later. Base `35f67a9` is an ancestor. None of the quarantined commits (`c3c4dca`, `a0a5f68`, `417c8be`) is an ancestor. The gate's restriction rule names the rank-2 minor, and the catalog cap is 0.
- **Replay** (`replay_24g.py`, `git archive` into scratch). 24G's `reproduce.py` regenerates `stage1_rows.json`, `results.json` and `wave24_handoff.json` byte-identically. pytest gives 29 passed, 0 failed, 0 skipped and 0 warnings. Lean gives 8 theorems, 0 sorry, axioms {propext, Quot.sound}, no `native_decide`, and 4 of 4 mutations rejected.
- **Figure.** `prime-inventory.pdf` uses ArialMT only; the PNG is 300 × 300 dpi.
- **Ledger.** 7 jobs, 31.8 CPU-s, maximum load 15.68. No unlicensed data is committed (the arXiv source and MMNS data stay outside the repository).

## Findings on 24G (severities computed in `build_outputs.py`; evidence in `findings.tsv`)

| ID | Item | Severity |
|---|---|---|
| X24G-01 | Design gate frozen before screening | VERIFIED_PASS |
| X24G-02 | Inventory of 1,804 marks, every G rank ≥ 2 | VERIFIED_PASS |
| X24G-03 | Explicit minors certify rank ≥ 2 | VERIFIED_PASS |
| X24G-04 | Hodge-index scope, including the non-favorable lower bound | VERIFIED_PASS |
| X24G-05 | X24A rank lemma; strict stencil is the r = 1 case | VERIFIED_PASS |
| X24G-06 | Split K1 marks left OPEN by 24G are closed by the component argument | MINOR |
| X24G-07 | Rank-one wall proof J = H + tS | VERIFIED_PASS |
| X24G-08 | 24G controls; independent controls here | VERIFIED_PASS |
| X24G-09 | Curvature budgets 60, 30, 44, 110, 50, 50, 80 | VERIFIED_PASS |
| X24G-10 | DKMMR's quoted 48 O3 points against 59 in the main lift (48 belongs to the alternative) | MINOR |
| X24G-11 | Curvature sums are not a fractional-brane charge interval | OPEN |
| X24G-12 | PFV control replay (det N = 107648, \|W₀\| = 6.459e−62) | VERIFIED_PASS (replay, not rederived) |
| X24G-13 | Mirror Kähler-cone membership of the DKMMR p | OPEN |
| X24G-14 | aule m₃/₂ calibration | VERIFIED_PASS (replay) |
| X24G-15 | CPU ledger | VERIFIED_PASS |
| X24G-16 | pytest 29, Lean 8 theorems / 4 mutations | VERIFIED_PASS |
| X24G-17 | Figure Arial-only, 300 dpi | VERIFIED_PASS |
| X24G-18 | Stage-1 INCOMPLETE label understates a certified structural obstruction | MINOR |
| X24G-19 | New: ρ = r stencil screen | OPEN |
| X24G-20 | New: other-chamber P² screen (strict-ready only at margin −1) | MINOR |
| X24G-21 | New: intersecting E3 charged under quiver U(1)s if fluxes span NS(S) | OPEN |
| X24G-22 | New: MMNS lists one O3 set per record, but N_O3 is chamber-dependent (manwe/dS, lorien/dS, tulkas/AdS), budget-neutral | MINOR |
| X24G-23 | 24G's "zero further core-hours on these marks" holds only under the strict stencil | MINOR |

## Methods and controls (independent engine)

- `toric_x.py` holds the exact engine:
  - facet normals;
  - Batyrev Hodge numbers;
  - Braun h•;
  - a per-facet regular star triangulation from the published heights, with exact certificates;
  - triple numbers by linear-relation recursion;
  - class ranks.
- `audit_rank.py` holds the per-mark audit, the P² screen and `contraction_cert`. That certificate proves φ_J restricted to X contracts exactly S to a point:
  - J must be ambient-nef with J|_S ≡ 0;
  - φ_J must be finite on X ∩ O(σ) for every orbit not containing s and meeting X;
  - a 2-face orbit rule (decision D15) handles orbits inside 2-faces without assuming a generic complex structure.
- `contraction_probe.py` holds the exact span test.
- **Controls:**
  - the quintic: (1, 101), κ = 5, c₂·H = 50;
  - ℙ(1,1,1,6,9): (2, 272); P² with S³ = 9 and rank 1; contraction CERTIFIED; P² screen hit; the fibre rays are not weak-dP.
- `Audit.lean` (Lean 4.36.0, pure Init) holds 18 theorems:
  - the minor-independence lemma;
  - the strict-stencil and kernel inequalities;
  - the seven budgets;
  - six explicit minors;
  - the DKMMR Lefschetz identities (main 181 + 59 = 240, against the quoted 48; alternative 192 + 48 = 240);
  - the three MMNS chamber Lefschetz mismatches.

  4 live mutations are each rejected. It covers exact arithmetic only, not geometry.
- Reproduce with `python -I reproduce.py CACHE_DIR G24_CACHE_DIR WORKDIR`, then run the tests through `jobguard.py`; sources and hashes are in `sources.tsv`.

## Honest Open Limits

- **The contraction certificates are sufficient, not necessary.** NOT_BIG means only that no ambient-nef divisor of the published ambient fan contracts S alone. X's Kähler cone can be larger, and other ambient completions with the same 2-face triangulation were not searched. This matters most for D4 ray 195 and for the 294 NOT_BIG zero-deficit weak-dP candidates on MMNS (distinct fans).
- **The P² strict-ready test uses the published phase's condenser list.** In the other chamber, the neighbouring divisors' rigidity can change.
- **The ρ = r stencil is a necessary geometric screen only.** I did not construct:
  - the orome quiver;
  - its orientifold action (each of rays 82, 86 and 87 meets two O7 divisors);
  - fractional-brane charges;
  - D-term solvability inside the Kähler cone;
  - positivity of the full Hessian.
- **No flux with Q ≤ L on orome or aule is known.** The route-a2 claim is conditional on finding one with small W₀.
- **Non-toric surfaces, non-toric curves (GV), and intersecting-E3 charge spanning (X24G-21) were not computed.** The curvature-sum versus fractional-charge question (X24G-11) and DKMMR's mirror Kähler-cone membership (X24G-13) stay OPEN as 24G left them.
- **The PFV control and the aule mass calibration were replayed, not rederived independently.**
- **The chamber-independence of L assumes h¹¹₋ = 0 and the Lefschetz identity per chamber.** The record-level O3 lists match one chamber per M3 record, which is consistent with this but does not prove it.
- **Route costs and p_kill values are judgment, not measurements.** The a2 versus c order flips within plausible ranges.
- **No C1 witness exists here.** Nothing in this audit is a vacuum, and no statement here promotes a limited check into full gravitational consistency.
