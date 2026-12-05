# Wave 24 Audit X24K: Track 24K (C1 route a2, K3a-ρ=r on MMNS orome and aule)

**One-line verdict.** Stage 1 is confirmed: there are PFV fluxes with Q ≤ L = 50 on both seeds, and an independent brute force matches 24K's set row for row. The all-three exclusion is a wording artifact. The per-target stencil at orome rays 82/86/87 is still obstructed, for two independent reasons: the MMNS conifold-divisor deletion leaves it one rank short, and the orientifold FI cap is below r. Route a2 is STOP at the frozen marks and LIVE-CONDITIONAL at zero-slack P², F₀ and dP₁ loci next to D₁ in other chambers. Overall: CONFIRMED-WITH-CORRECTIONS.

- **Auditor:** claude-opus-5.5, cross-family to 24K's gpt-6.2-sol.
- **Audited commit:** `94c337ce0703dd5b7a8ac676de6c5f223de20c14` on `research/wave24-track24k-k3a-rho-r-orome-pfv-and-quiver-2026-12-04`.
- **Audit branch:** `research/wave24-audit-x24k-k3a-rho-r-orome-pfv-and-quiver-2026-12-04`, from clean main `35f67a9b`.
- **How 24K was read:** only through `git show` and `git archive`. None of its code is imported.
- **Code:** everything here is new: `toric_x`, `stencil_x`, `quiver_x`, `pfv_x`, `cone_x`, `chambers_x`, `rerun_x`, `lean_x`, `figure_x` and `verdict_x`.
- **Inputs:** the MMNS public data pickle and the DKMMR arXiv source. Both are pinned by sha256 in `sources.tsv` and neither is committed.
- **Grading:** every verdict below is computed in `verdict_x.py` from item grades, and the tests flip each grade (erratum 51).
- **Provenance:** this audit was started in chat `chat_ed6a7e55-4d79-e975-cab5-66bb4a032634`, which stalled mid-rerun without committing. It was continued in `chat_e89e05ec-cbd7-2a81-c8cb-f3ae30a1ae04`. The draft was copied read-only and every output was regenerated (decisions X24–X27).

## Verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| The exclusion | **ORCHESTRATOR-WORDING-ARTIFACT** | per target 89/89/90 = required 89/89/90; all three 88/88/88 |
| Parity, σ* and traces | σ* = id on H¹¹(X), CERTIFIED (Lefschetz: h¹¹₋ = h²¹₊ = 0 on both seeds); traces −2 (dP₃) and −1 (dP₂) recomputed | N_O3 + Σχ(O7) = 34 + 166 = 40 + 160 = 200 = 4 + 2·93 + 2·5 |
| dP_n orientifold FI lemma | **CERTIFIED (scoped)**: FI rank ≤ unitary image pairs ≤ ⌊(n+3)/2⌋ < r = n+1 for n ≥ 2. 24K's trace step (fixed nodes = 1 − n < 0) is **REFUTED as an obstruction** and is not used | caps 3/3/2 against r = 4/4/3; the cap meets r only for P², F₀ and dP₁ |
| Per-target stencil, rays 82/86/87 | **QUIVER-OBSTRUCTED (certified, scoped)** | D_cf deleted: 88/88/89, one short at every mark; the FI cap is short independently |
| Stage 1 | **A2-PFV-FOUND CONFIRMED** | minimum Q 10 (orome), 11 (aule); all-even minimum Q 24 on both; brute force 237/471 rows, 236/460 PASS, identical to 24K |
| Route a2, orome | **STOP (scoped: rays 82/86/87, published AdS and dS chambers); LIVE-CONDITIONAL at loci 79, 80, 89, 91, 93, 95** | open: an exact point contraction and an orientifold quiver with r FI pairs |
| Route a2, aule | **LIVE-CONDITIONAL at loci 72, 80, 84, 85, 89, 93** | same open questions; aule has no frozen collapse mark |
| X24G's ρ = r marks, D_cf deleted (A10) | **44 of 365 MMNS marks survive; 0 with a certified contraction** | every survivor meets D₁ or D_cf; all 12 other-chamber loci above are among them |
| Other retirement condition | none | Gate ii's condition did not fire, and no other holds |
| Single next C1 computation | **(ii) a P², F₀ or dP₁ point-contraction pilot in other chambers** | about 0.5 core-hours, $0; gate: one locus passes both certificates before the GV pilot (iii) opens |

**Severity tally (20 findings):** 0 CRITICAL, 3 MAJOR, 6 MINOR, 6 VERIFIED_PASS, 5 OPEN.

## Findings

| ID | Grade | Finding |
|---|---|---|
| F01 | VERIFIED_PASS | L = 50 on both seeds and both chambers; Q = −M·K/2; h¹¹ = 93 |
| F02 | VERIFIED_PASS | The published pairs have Q = 51: rejected at 50, accepted at 51. The DKMMR control holds at its inherited scope |
| F03 | VERIFIED_PASS | 24K's bounded exact scan and its minimum-Q witnesses |
| F04 | MAJOR | The compact rank obstruction stands, but its cause is corrected. It comes from the MMNS §4.3 deletion of D_cf, not from the all-three wording |
| F05 | MAJOR | FI image-pair caps 3/3/2 lie below r = 4/4/3. The counting lemma is certified; 24K's trace sub-claim is refuted as an obstruction (A02) and not needed |
| F06 | OPEN | Flux quantization with mixed K parity |
| F07 | OPEN | Projected gauge group, flavour branes, anomalies, FW lift, compact charge |
| F08 | OPEN | g_s, W₀, the Hessian and C1 |
| F09 | OPEN | Finite flux window; aule has no frozen collapse mark |
| F10 | MINOR | Aule's K′ is exactly 17/6. The 17/5 printed in MMNS is off the (1/48)ℤ lattice |
| A01 | MAJOR | D_cf (orome D13) must leave the condenser supply (MMNS §4.3, fn 45). The per-target stencil is then one short at every mark |
| A02 | MINOR | The trace step (fixed nodes = 1 − n < 0) fails as an obstruction. Torus-element orientifolds contradict it: PdP3c has 2 fixed nodes against a predicted −2, and ℂ²/ℤ₂ × ℂ has 2 or 0 against a predicted 0. The counting cap is unaffected |
| A03 | MINOR | The all-three exclusion is a wording artifact of the brief; the per-target ranks 89/89/90 reproduce |
| A04 | VERIFIED_PASS | D12: the post-gate change keeps the filters and the domain, and the independent brute force is identical |
| A05 | VERIFIED_PASS | D11: the control scope is the inherited one, and the new fluxes carry an exact cone certificate (the audit's covering test) |
| A06 | MINOR | 24K prints the period linear shifts with A reduced mod 2. The unreduced AM/2 is integral but nonzero (orome published: 56, 508, 6, 40, 0) |
| A07 | OPEN | P², F₀ and dP₁ loci next to D₁, with zero rank slack, exist in other chambers on both seeds |
| A08 | MINOR | A DKMMR block derived from arXiv-licensed ancillary data is committed in 24K's `inputs/period_geometry.json` |
| A09 | VERIFIED_PASS | The 24K rerun gives pytest 9/9, Lean 38 theorems with 4/4 mutations rejected, a byte-identical reproduction and Arial-only figures. The D15 overlap is real but harmless |
| A10 | MINOR | X24G's 368 ρ = r zero-deficit marks used a support that still held D_cf. With D_cf deleted, 44 of the 365 MMNS marks survive, every one meeting D₁ or D_cf, and none of the six with a certified contraction (orome 82/86/87, both chambers) |

![Neutral ranks and the FI cap](figures/stencil_and_fi_cap.png)

## Probe 1: the stencil

**What I recomputed.** Code: `stencil_x.py`, output `outputs/stencil_ranks.json`.
- From the MMNS points, the heights and the frozen basis I rebuilt both orome chambers (AdS: 442 cones; dS: 443) and both aule chambers. h¹¹ = 93 and h²¹ = 5 on both seeds.
- Rays 82 and 86 are dP₃ (r = 4); ray 87 is dP₂ (r = 3). The 2-face triangulations are fine and unimodular.
- Neighbours:
  - 82: {39, 46, 86, 70, 62, 71}
  - 86: {3, 45, 81, 70, 82, 46}
  - 87: {10, 40, 30, 32, 90}
- Rays 82 and 86 meet each other. Ray 87 meets neither.

**Rank identity.** Let U be the set of rays outside the retained condenser supply, with u = |U|. Then

$$\text{neutral rank} = 93 - u + \operatorname{rank}(v_U).$$

I checked this against exact row reduction on every target and every supply, and rank(v_U) = 4 throughout. Lean pins a nonzero 4×4 minor for each case.

| Supply | 82 | 86 | 87 |
|---|---|---|---|
| required, h¹¹ − r | 89 | 89 | 90 |
| per target | **89** | **89** | **90** |
| all three marks out | 88 | 88 | 88 |
| per target, D_cf deleted | 88 | 88 | 89 |
| all three, D_cf deleted | 87 | 87 | 87 |

**Which exclusion the mechanism needs.**
- Collapsing S, and the fractional branes on S, act only on divisors that meet S.
- A marked ray disjoint from S, such as 87 when S = 82, keeps its gaugino condensate. Nothing in the collapse or the orientifold of S removes it.
- So the per-target exclusion is the right one, and the all-three exclusion is an **ORCHESTRATOR-WORDING-ARTIFACT**.

**The deletion that is physically required.**
- MMNS remove the divisor meeting the conifold, D_cf (orome D13), from the condensers (§4.3 and fn 45, checked through alphaXiv on 2406.13751).
- D13 meets none of 82, 86 or 87, so deleting it costs exactly one rank. The per-target stencil drops to 88/88/89, one short at every mark.
- **Saturation identity.** Take S interior to a 2-face with k neighbours, so r = k − 2. Let e count the active rays that miss S and lie outside the retained supply. Then u = 1 + k + e, and

  $$\text{neutral rank} + r = (h^{1,1} + 4 - 4) - (1 + k + e) + \operatorname{rank}(v_U) + (k - 2) = h^{1,1} - 3 - e + \operatorname{rank}(v_U).$$

  S and its neighbours span only the 3-dimensional cone over the 2-face, so rank(v_U) is 3 or 4. ρ = r therefore holds iff 3 + e ≤ rank(v_U), which needs e ≤ 1 (Lean `saturation_identity`, `saturation_iff`, `saturation_needs_e_le_one`).
- The non-rigid D₁ is never a condenser. With D_cf deleted, e ≤ 1 holds only if D₁ or D_cf meets S. When exactly one of them misses S, that ray must also lift rank(v_U) to 4.
- F04 therefore stands as MAJOR, with this corrected cause (A01).

## Probe 2: the orientifold FI count

**Parity.** Code: `quiver_x.py`, `lean_x.py` and `verdict_x.py`.
- The Lefschetz fixed-point formula for the O3/O7 involution gives
  $$\chi(\mathrm{Fix}) = N_{O3} + \sum\chi(O7) = 4 + 2(h^{1,1}_+ - h^{1,1}_-) + 2(h^{2,1}_- - h^{2,1}_+).$$
  With 34 + 166 = 40 + 160 = 200 and h¹¹ = 93, h²¹ = 5, this forces h¹¹₋ = h²¹₊ = 0 on both seeds (Lean: `lefschetz_orome`, `lefschetz_aule`).
- So σ* = id on H¹¹(X) and every bulk divisor is even.
- Each S is a smooth toric surface whose boundary curves are cut out by its neighbours, so restriction from X exhausts Pic(S). Because σ(S) = S, σ* = id on Pic(S).
- The action (+, −, +) on the (D7, D5, D3) charges is the standard one for O3/O7, since C₂ is odd.
- On K₀(S) ⊗ ℚ = ℚ ⊕ Pic(S) ⊕ ℚ the trace is then 1 − n: −2 for dP₃ and −1 for dP₂ (Lean `trace_dP3_dP2`).

**The trace step: REFUTED as an obstruction.**
- 24K's argument: if the orientifold permuted the fractional-brane nodes without signs, the trace on K₀(S) ⊗ ℚ would count fixed nodes and so be ≥ 0. A trace of 1 − n < 0 would then rule out an invariant quiver for n ≥ 2. The algebra of this conditional is correct.
- Its premises fail in published examples where σ* = id is certain:
  - **Why σ* = id there.** Every control below is a fixed-point (point-reflection) dimer orientifold. These act on the mesons by signs only and keep the mesonic U(1)³ (0707.0298 §3.2; 2007.14749 §4). So they are elements of the torus. Automorphisms in the identity component, torus elements included, act trivially on toric divisor classes (2305.06363, eq. 4.8). Hence each fixes every toric divisor and acts as the identity on Pic of each compact exceptional surface.
  - **PdP3c** (2007.14749, Picard rank 4): Ω₁ gives SO × SU × SU × Sp and Ω₂ gives Sp × SU × SU × SO. Both have 2 fixed nodes and 2 pairs, so the node trace is +2 where 1 − n predicts −2.
  - **ℂ²/ℤ₂ × ℂ** (0707.0298): Table 3 has both nodes fixed (Sp × Sp or Sp × SO). Table 4, a different embedding of the same geometry, pairs them into one U. The prediction is 0 for both, yet the node traces are 2 and 0.
  - C³/ℤ₃ (Table 5) and the compact dP₀ of 1706.06128 agree with the prediction (1 fixed node, trace 1).
- So the fixed-node count is not determined by σ* on K₀. The trace step cannot be used as an obstruction. Signed multiplicities (Wijnholt, hep-th/0212021, eq. 2.2) are one way the premise can fail.
- **Grade: REFUTED-AS-OBSTRUCTION** (A02, MINOR). The verdicts never used it.

**The counting lemma, which does not use the trace.**
- Fixed nodes project to SO or Sp and carry no FI term. Each unitary image pair carries one FI parameter, and Σ N_i ζ_i = 0 holds automatically on a pair.
- The FI rank is therefore at most the number of pairs, which is at most ⌊nodes/2⌋, with nodes = rank K₀(S): n + 3 for dP_n, 4 for F₀ and 3 for P².
- ρ = r needs r = n + 1 independent FI directions, and ⌊(n+3)/2⌋ ≥ n + 1 holds iff n ≤ 1. So only P², F₀ and dP₁ qualify (Lean `cap_iff`, `cap_F0`).
- All five published controls fit the counting. In each, 2·pairs + fixed = nodes = rank K₀ and the FI rank equals the number of pairs: C³/ℤ₃ (0707.0298 Table 5), compact dP₀ (1706.06128), PdP3c (2007.14749), and ℂ²/ℤ₂ × ℂ (0707.0298 Tables 3 and 4).
- **The known escape needs h¹¹₋ > 0.** In 1304.0022 the involution exchanges two dP₀'s (σ(S) ≠ S), and the D-terms get a second FI parameter from the odd modulus b₂. That lies outside the lemma's scope and requires h¹¹₋ > 0, which the Lefschetz count excludes on both seeds.
- **Grade: CERTIFIED**, with this scope:
  - σ(S) = S;
  - the quiver has rank K₀(S) nodes;
  - FI terms come only from unitary image pairs;
  - no D7 U(1) acts on S.
- At rays 82/86/87 the caps are 3/3/2 against r = 4/4/3. F05 is MAJOR.

**The per-target stencil at 82/86/87: QUIVER-OBSTRUCTED (certified, scoped).** The rank shortfall from the D_cf deletion and the FI cap obstruct it independently. Either suffices: the verdict flips to OPEN only if both are removed, which the tests check.

## Probe 3: Stage 1

**L and Q.** Code: `stencil_x.py` and `pfv_x.py`.
- L = (N_O3 + Σχ(O7))/4 = (34 + 166)/4 = (40 + 160)/4 = 50, with matching O7 lists and O3 rows in both chambers.
- Q_O = 2 + h¹¹ + h²¹ = 100 = 2L.
- Q = −M·K/2 matches the Gauss law N_D3 − N̄_D3 + Q = L. The published Q = 51 = L + 1 corresponds to one anti-D3-brane.

**Exact replays.** The cone grade uses the audit's stricter covering certificate.

| Seed | Pair | Q | det N | p | K′ | cone margin | chambers at p |
|---|---|---|---|---|---|---|---|
| orome | published | 51 | 179200 | (0, 1/40, 1/40, 0, 1/8) | 29/10 | 1/40 | 0, 1, 3 |
| orome | minimum Q | 10 | 4096 | (0, 1/8, −1/16, −1/16, 1/8) | 1 | 1/16 | 6, 12 |
| orome | all-even minimum Q | 24 | 30976 | (0, 1/22, 1/11, 0, 2/11) | 4/11 | 1/22 | 0, 1, 3 |
| aule | published | 51 | 36864 | (0, 1/48, 1/24, 1/48, 0) | 17/6 | 1/48 | 4, 7, 11 |
| aule | minimum Q | 11 | 20736 | (0, 1/9, −1/12, 0, −1/12) | 5/9 | 1/36 | 3, 6, 10 |
| aule | all-even minimum Q | 24 | −9216 | (0, 1/12, 1/6, 1/12, 0) | 1/3 | 1/12 | 4, 7, 11 |

- In every row K·p = 0, AM/2 is integral, c₂′·M/24 is integral, K′ > 0 and Q_bulk > 0.
- The published pairs are rejected at L = 50 and accepted at L + 1, as 24K reports.
- DKMMR control (5-113-4627): basis [1..5] reproduces det N = 107648, p = (7/58, 15/58, 101/116, 151/58, −13/116) and Q = 56.

**The cone certificate** (`cone_x.py`).
- 24K certifies p by inward directions that sum to the conifold class. The audit uses a stricter test: the tangent cones at p of all chambers equivalent under the 2-face triangulation must cover the half-space e₀·x ≥ 0. Covering implies the MMNS condition.
- The chambers are found by breadth-first flips: 15 on orome and 14 on aule, the same counts as 24K.
- An outer necessary test runs first, on the 2-face wall curves and the MMNS GV rows.

**Brute force** (`pfv_x.brute_force`).
- Box:
  - M even, with |M_bulk| ≤ 12 and M₀ ∈ {2, …, 12};
  - |K_i| ≤ 5 and |K|² ≤ 49, with K_bulk ≠ 0;
  - Q ∈ [1, 52].
- Orome: 171,366 M vectors, of which 28,899 pass the c₂ condition and 28,491 have N invertible. That gives 414,406 orthogonal pairs, 402 passing the cone test, 237 rows up to L + 2 and 236 PASS.
- Aule: 171,366 M vectors, 28,561 passing c₂ and 27,714 invertible. That gives 521,714 orthogonal pairs, 437 passing the cone test, 471 rows and 460 PASS.
- Both sets are **identical to 24K's**, grades included. No row was left OPEN by the active-wall cap.

**Post-gate changes.**
- **D12.** `design_gate.json`, `verdict.py`, `pfv.py`, `geometry.py`, `ambient.py` and `decoder.py` are byte-identical from the freeze to the track commit. The C++ change adds the cone filter and the throat and bulk filters before serialization, and the Python replay raises on any disagreement. No Stage 1 output exists in any commit before the change. **VERIFIED_PASS.**
- **D11.** The control's cone witness is `None`, graded OPEN, which is the scope inherited from 24G. Every new flux carries an exact certificate. **VERIFIED_PASS.**

**F06.**
- MMNS appendix C.2 says that odd flux components need exotic O3-planes in toroidal cases. No compact statement exists for these seeds.
- The all-even subset is the conservative physical choice. Its minimum Q is 24 on both seeds, still well inside L = 50.
- F06 stays **OPEN**: whether the mixed-parity witnesses are physical is not settled.

**F10.**
- p lies in (1/48)ℤ⁵, so K′ lies on (1/48)ℤ. The exact value 17/6 does; the printed 17/5 does not.
- The leading-order z_cf estimate from 17/6 is 3.10 × 10⁻⁶. The published value is 2.37 × 10⁻⁶, and 17/5 would give 3.5 × 10⁻⁷.
- So 17/5 is a print slip. **MINOR.**

**Stage 1: A2-PFV-FOUND CONFIRMED.**

## Probe 4: route a2 and the next C1 computation

**Flip test.** My own erratum-51 test is in `test_audit.py`:
- every item grade that feeds a verdict is flipped, and the verdict must change;
- key inputs are mutated: ray 87's per-target rank, the published Q, the brute-force agreement flag, the FI-cap flags and the slack of the alternative loci.

**Alternative loci** (`chambers_x.py`).
- I screened every 2-face triangulation of the 24 two-faces for P², F₀ and dP₁ surfaces. The requirements were:
  - zero rank slack after the D_cf deletion (neutral 92 for P² and 91 for F₀/dP₁, as required);
  - adjacency to D₁;
  - extension to a global fine regular star triangulation.
- Orome passes at rays 79, 80, 89, 91, 93 and 95 (93 and 95 are also D_cf-adjacent).
- Aule passes at rays 72, 80, 84, 85, 89 and 93. Ray 93 is already dP₁ in the published AdS chamber.
- This screen is necessary, not sufficient: no exact point contraction and no quiver has been computed there (A07, OPEN).

**X24G's ρ = r marks with D_cf deleted** (`x24g_cross_x.py`, output `outputs/x24g_cf_rescreen.json`; A10).
- X24G (audit commit `dfec09c`, read with `git show`) lists 368 marks with (h¹¹ − r) − d_pub ≤ 0. Its d_pub counts the published pure-rigid support, which still holds D_cf.
- I recomputed d_pub on the 365 marks in MMNS chambers with this folder's own toric code. The three DKMMR marks have no D_cf deletion in the MMNS sense and are skipped.
  - My set-theoretic disjointness test reproduces X24G's d_pub on all 365, although X24G used a Gram-row test.
  - The closed-form ranks were checked against exact row reduction on 27 marks.
- **With D_cf deleted, 44 of 365 survive.** By meeting class:

| S meets | marks | survive |
|---|---|---|
| D₁ and D_cf | 33 | 33 |
| D₁ only | 224 | 11 |
| neither | 108 | 0 |

- No survivor misses both D₁ and D_cf, as the saturation identity requires.
- On the 258 two-face-interior marks, the identity holds mark by mark and predicts every outcome:

| e, rank(v_U) | marks | survive |
|---|---|---|
| e = 0, rank 3 | 7 | 7 |
| e = 1, rank 4 | 17 | 17 |
| e = 1, rank 3 | 12 | 0 |
| e = 2, rank 4 | 222 | 0 |

- **All six marks with a certified point contraction are lost:** orome 82, 86 and 87 in both chambers. Every survivor is NOT_BIG or NOT_RUN in X24G's published-chamber contraction test.
- **The survivors.**
  - 24 two-face-interior marks:
    - orome 79, 80, 89, 91, 93, 95 (both chambers);
    - aule 72, 80, 84, 85, 89, 93;
    - ray 141 on manwe, lorien and tulkas (both chambers).
  - 6 edge-interior marks: orome 50 and 51 (both chambers) and aule 50.
  - 14 marks that are the non-rigid divisors themselves (rays 1 and 2). These cannot shrink to a point.
- **Cross-check.** The six orome and six aule loci from the independent other-chamber screen above are exactly the two-face-interior survivors on those seeds.
- **Grade: MINOR** for 24K, since no verdict here changes. X24G's count of 368 ρ = r marks should be read as 44 after the deletion, and its certified route a2 marks do not survive.

**Route a2 status.**
- Orome: **STOP (scoped: rays 82/86/87 in the published AdS and dS chambers)** and **LIVE-CONDITIONAL** at the loci above.
- Aule: **LIVE-CONDITIONAL** at its loci.
- The open question for both: does some locus admit an exact point contraction together with an orientifold quiver that has r unitary image pairs? P² needs one pair, as in the C³/ℤ₃ fixed-point orientifold.

**Other retirement conditions.** None holds. Stage 1 confirms PFVs with Q ≤ L, and the screen finds loci that pass the rank and cap filters.

**Ranking of the next C1 computations.**

| Rank | Option | Cost | Status |
|---|---|---|---|
| 1 | (ii) P², F₀ or dP₁ point-contraction pilot at the listed loci | about 0.5 core-hours, $0 | Ready. It reuses the Stage 1 PFVs, which are mirror-side and chamber-independent; only Q ≤ L is retested |
| 2 | (iii) 24K's GV pilot | 3.5 core-hours local, $0 | Blocked until a compact stencil reaches full rank, which (ii) must supply first |
| 3 | (i) route b, the catalog scan restricted to P², F₀ and dP₁ loci | about 1 core-hour per 1000 polytopes for stages 1–2 (brief's judgment) | It should adopt the saturation filter: e ≤ 1 and rank(v_U) = 3 + e, so D₁ or D_cf must meet S |
| 4 | (iv) route c (24L) | — | 24L's own handoff (commit 3790efd, not audited here) reports AXION-UNLIFTED and recommends that route c not be primary |

**Single next computation: (ii).**
- Steps:
  1. An exact point-contraction certificate: the Kähler-cone wall of the new chamber on which S shrinks to a point.
  2. The local orientifold quiver at that point, counting unitary image pairs; the count must equal r.
  3. A recheck of Q ≤ L.
- **Pilot gate:** at least one locus passes both certificates. Only then does the GV pilot (iii) open.
- **Cost:** about 0.5 core-hours, $0.

## Probe 5: pre-registration and hygiene

**Rerun of 24K at `94c337ce`.** Code: `rerun_x.py`, run in a temporary archive under the download cache.
- pytest: 9 passed, 0 failed, 0 skipped, 0 warnings.
- Lean: 38 theorems, 0 warnings, 0 sorry, no axioms, 4/4 mutations rejected.
- `reproduce.py`: 22 files compared, all byte-identical.
- Figure fonts: ArialMT only.

**This audit's own checks.** pytest: 351 passed, 0 failed, 0 skipped, with `-W error`. Lean 4.36.0: 54 theorems, 0 warnings, 0 sorry, only the standard axioms, and 8/8 mutations rejected.

**Inputs.**
- The MMNS data is recorded as Apache-2.0 with sha256, and the raw archives are not committed.
- 24K commits a derived DKMMR block (K, L, M, ambient chambers, c₂, cone normals, cubic, curve normals, n_cf) in `inputs/period_geometry.json`. It comes from arXiv ancillary data, which is under the arXiv non-exclusive distribution licence, and no licence copy sits in the folder. These are small derived integers; flagged MINOR (A08), not CRITICAL.

**Ledger and D15.**
- 24K's ledger has 18 rows and 227.2 CPU-seconds (0.063 core-hours).
- The D15 overlap is 6.49 s: a killed pytest that used 5.02 CPU-seconds while another validation job ran. It is logged and harmless.

**This audit's own ledger.** `outputs/compute_ledger.tsv` lists every stage, with child-process CPU counted. Untracked development compute appears as three rows flagged ESTIMATE. The total is far below the 3 core-hour cap, and no job exceeded 30 core-minutes.

## Certified versus numerical

### Certified (exact)

- L = 50 and Q_O = 2L on both seeds.
- The Lefschetz parity: h¹¹₋ = h²¹₊ = 0.
- h¹¹ = 93.
- The neutral ranks under all four supplies, via exact rank and nonzero 4×4 minors (Lean), on both orome chambers.
- The FI counting lemma, within its scope, and the caps 3/3/2.
- The trace values 1 − n under the stated hypotheses (as arithmetic).
- All replays in exact rational arithmetic: N, det N, p, K·p = 0, K′, Q, Q_bulk, AM/2 and c₂′·M/24.
- The cone covering certificates. These use exact rational interior points; LP only proposes candidate points, and every candidate is rechecked exactly.
- The brute-force sets inside the box, with every surviving row regraded exactly.
- F10's lattice argument.
- The X24G rescreen: d_pub reproduced on all 365 MMNS marks, 44 survivors with D_cf deleted, and the saturation identity checked on all 258 two-face-interior marks.

### Numerical (floating point or judgment)

- The z_cf leading-order estimates used to corroborate F10.
- The scipy LP that proposes interior points (its outputs are checked exactly).
- The cost estimates for (i)–(iv).
- The ranking of the next computations.
- The literature reading of the published orientifold quivers (gauge groups and counts as stated in the papers).

## Literature (each ID verified through alphaXiv)

| arXiv | Paper | Used for |
|---|---|---|
| 2406.13751 | McAllister, Moritz, Nally, Schachner, *Candidate de Sitter vacua* | seeds, Gauss law, §4.3 D_cf deletion, C.2 flux quantization, (5.50) |
| 2107.09064 | Demirtas, Kim, McAllister, Moritz, Rios-Tascon, *Small Cosmological Constants in String Theory* | DKMMR control 5-113-4627 |
| 1912.10047 | Demirtas, Kim, McAllister, Moritz, *Vacua with Small Flux Superpotential* | PFV conditions |
| 2305.06363 | Moritz, *Orientifolding Kreuzer-Skarke* | orientifold conventions; identity-component automorphisms fix toric divisor classes (eq. 4.8); Lefschetz form (4.51) |
| 1304.0022 | Cicoli, Krippendorf, Mayrhofer, Quevedo, Valandro, *D3/D7 Branes at Singularities: Constraints from Global Embedding and Moduli Stabilisation* | FI terms and global embedding |
| 1706.06128 | Cicoli, García-Etxebarria, Mayrhofer, Quevedo, Shukla, Valandro, *Global Orientifolded Quivers with Inflation* | dP₀ orientifold quiver |
| 2007.14749 | Antinucci, Mancani, Riccioni, *Infrared Duality in Unoriented Pseudo del Pezzo* | PdP3c fixed-point orientifolds Ω₁, Ω₂ (node trace +2 at Picard rank 4); fixed points keep U(1)³ |
| 0707.0298 | Franco, Hanany, Krefl, Park, Uranga, Vegh, *Dimers and Orientifolds* | C³/ℤ₃ (Table 5); ℂ²/ℤ₂ × ℂ with 2 fixed nodes (Table 3) or 0 (Table 4); meson sign actions (§3.2) |
| hep-th/0212021 | Wijnholt, *Large Volume Perspective on Branes at Singularities* | signed fractional-brane multiplicities (eq. 2.2: some n_i are necessarily negative); Kähler data enter only the D-terms |

## Reproduction

```
export X24K_CACHE=<directory with the two pinned downloads, see sources.tsv>
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 \
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py
python3 -B -m pytest -p no:cacheprovider -W error -v
```

- `reproduce.py` runs the stages one process at a time. Each stage passes the load gate (1-minute load ≤ 16) and appends to the ledger.
- The tests read only committed files.
- Stages, in order: `stencil_x`, `chambers_x`, `x24g_cross_x`, `pfv_x`, `quiver_x`, `rerun_x`, `lean_x`, `figure_x`, `verdict_x`.
- `Audit.lean` (pure Init, Lean 4.36.0) holds the exact arithmetic listed in the header of `lean_x.py`: L, Lefschetz, Q and K·p, minors and neutral ranks, traces, caps, coupled bounds, F10, the saturation identity and the trace controls. Eight mutations (one per family) must each fail to compile.
- Lean does not cover the closed-form rank identity or the cone certificates. Those are checked in Python.

## Honest Open Limits

- **Survivors outside the other-chamber screen.** The rescreen also keeps ray 141 on manwe, lorien and tulkas, and the edge-interior rays orome 50/51 and aule 50. The 2-face triangulation screen covered only orome and aule 2-face interiors, so these have no chamber, surface-type or FI-cap screen yet. For edge and vertex marks I take X24G's r as given and test only the necessary condition.
- **Point contraction at the alternative loci.** These loci passed only the triangulation-level screen: surface type, rank slack, D₁ adjacency and global extension. That a Kähler-cone wall exists on which S shrinks to a point is not certified, and neither is the local orientifold quiver with r unitary pairs. Route a2 stays LIVE only conditionally.
- **The counting lemma's scope.** It assumes:
  - FI parameters arise only from unitary image pairs of the rank-K₀(S) quiver;
  - no D7-brane U(1) acts on S.

  A flavour-brane or D7 contribution to the D-terms could add FI directions. That case is not examined.
- **The trace regrade rests on the torus-element reading of fixed-point dimer orientifolds.** That reading combines three published statements: the meson sign actions printed in 0707.0298, the unbroken mesonic U(1)³ stated in 2007.14749, and the trivial action of identity-component automorphisms on toric divisor classes (2305.06363, eq. 4.8). I did not rederive it for the local resolutions themselves. If a fixed-point orientifold failed to act trivially on Pic, the PdP3c and ℂ²/ℤ₂ × ℂ controls would weaken from refutations to non-confirmations. The verdicts do not depend on it either way.
- **F06 (flux parity) stays OPEN.** No compact statement exists for whether mixed-parity fluxes need exotic O3-planes on these seeds. The all-even witnesses (Q = 24) are the conservative subset.
- **What the cone certificate covers.** It is exact for the 2-face-equivalent chambers found by breadth-first flips (15 and 14, uncapped). It assumes, as MMNS do, that the threefold's Kähler cone contains those ambient cones. It is not a full GV-based effective-cone computation.
- **The brute-force box is finite.** The identity with 24K holds inside the stated box only. Q-minimal fluxes outside it are not excluded.
- **Out of scope.** g_s, W₀, the Hessian, stability, the projected gauge group, anomalies, the FW lift and C1 itself (F07–F09) were not computed. No GV-instanton or small-W₀ computation was run.
- **Literature reading.** The node counts of the published orientifold quivers are taken as the papers state them, through alphaXiv queries, not rederived.
- **The ledger is partly estimated.** Development compute before the ledger existed is entered as estimates. The measured rows and the estimates together stay well below the cap.
- **Not a proof of consistency.** Nothing here is a proof of full gravitational consistency, and it says nothing about Paper I or Paper II's regulators.
