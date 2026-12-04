# Wave 22 Audit X22A | Track 22A, heterotic BHOP SU(4) model with gauged B−L on the ℤ₃×ℤ₃ Schoen threefold

Auditor: claude-opus-5.5 (cross-family). Audited: Track 22A by gpt-6.2-sol, commit `59057df3071b26d4353895ac8c842176f84aeb20`, gate `659a7c375a525109743415f52f5158236ed57bc8`, base `35f67a9beda43ede9f3e26620517ffbb4a975e1b`.

| Core Link | Status after this audit | Evidence and sharpest blocker |
| --- | --- | --- |
| 1, unitary 4D gravity plus matter EFT | OPEN in this audit | No graviton or matter Wilson-coefficient matching was attempted. |
| 2, non-perturbative emergent spacetime | OPEN in this audit | Outside the heterotic calculation. |
| 3, one explicit compact SM-plus-gravity vacuum | PARTIAL | C2 is CONDITIONAL for the consistent (vector-retained) Wilson lift. Tier A of C4 is STOPPED for every B−L-breaking vacuum of this field content, and the obstruction is class-wide for SU(4) bundles with abelian Wilson-line B−L. Physical proton safety is OPEN, plausibly unsafe. C3 has a tree-level rank ≤ 2 obstruction under the published Leray placement. C1 and C5 are OPEN. |
| 4, quantitative experimental falsifiability | OPEN in this audit | No derived proton partial lifetime; the λ′λ″ estimate is assumption-dependent. |
| Bonus, causal-diamond bridge | OPEN in this audit | Not addressed. |

**Recommendation: HOLD.** BHOP stays the program's C2 benchmark, with C2 credit CONDITIONAL. Tier A (strict C4) is structurally obstructed for this sub-family, so BHOP cannot become a strict Link 3 pass. Do not run the 2–8 core-hour Yukawa follow-up as a rank-3 search. The orchestrator decides.

- **S07: CONFIRMED** as a published-data inconsistency, not a convention artifact. Its severity is **MINOR**, not CRITICAL: the printed vector table of hep-th/0512177 Eq. (28) is the intended lift, and no published count depends on the misprinted spinor table of Eq. (24).
- **C2 for the consistent lift: CONDITIONAL.** It rests on four conditions: the published cohomology module Eq. (27), the stability and hidden-sector inputs, the intended-lift reading, and the removal of the extra U(1)_{B−L} vector (finding A05).
- **Tier A STOP: CONFIRMED for all B−L-breaking vacua** of this field content that preserve SU(3)×U(1)_em with Higgs VEVs, for gauge remnants.
- **Physical proton safety: OPEN, plausibly unsafe.** At the central natural-coefficient point, λ′λ″ ≈ 4.2×10⁻²² against a rescaled K⁺ν̄ bound of 9.1×10⁻²⁵ for 3 TeV squarks: a ratio of about 460, still about 4 with M_* = M_Pl.

| Task | Verdict | Key numbers |
| --- | --- | --- |
| 1 Gate integrity | PASS | D06, D07, D11 are genuine corrections. Critical values t³ ∈ {−432, −48} match Eq. (101). D08 is forced, D09 is a labelled post-look control, and D10 is convention-neutral. Reachability is satisfied. |
| 2 Wilson lift | S07 CONFIRMED (MINOR); S08 VERIFIED_PASS | 81 lines, 0 joint realizations of the printed pair, QQT sum (1,0), 5 single-table convention hits and 0 common ones. hep-th/0505041 Eq. (186) fails the same way (9 of 9 components) and is repaired by the same χ₁ inversion. 16 MSSM lines in 8 Weyl classes. The vector-retained and canonical lines are both MSSM lines, related by a (27)-preserving automorphism. |
| 3 Cohomology and bundle | VERIFIED_PASS; S17 CONFIRMED | Dimensions h¹ = 27, 0, 4 and index −27. Slopes reproduce Eq. (36). Ext¹(V₂,V₁) is 2R (published 4R) and Ext² is 6R (published 8R). The moduli bound drops from 13 to 9. |
| 4 Anomaly and hidden sector | VERIFIED_PASS; S05 OPEN | Pairing −3, W = (16,10,0), χ(L) = 8, χ(L²) = 58. The FI witness is exact, but feasible only for λ ≳ 0.4957. |
| 5 Proton safety (C4) | Tier A STOP, class-wide; tier B OPEN, plausibly unsafe | Neutral colourless states have 3(B−L) ∈ {0, ±3} only. Central ratio about 460; safe only with c″ ≲ 2×10⁻³ or ε/μ ≲ 2×10⁻⁹. |
| 6 Couplings and unification | S12 VERIFIED_PASS; S13 OPEN; S14 MAJOR | The filtration forces the lower 2×2 block to zero, so tree rank ≤ 2. The follow-up is mis-framed. Tree k_Y = 5/3. |
| 7 Hygiene | VERIFIED_PASS | 22A replay: 11 passed, 0 failed, 0 skipped, 0 warnings. Lean has 9 theorems and 3 live mutations. The leaf test mutates all 499 handoff leaves. |

## Certified versus numerical

**Certified (exact or rigorous):**
- the geometry identities over ℚ(√−3) (sympy, exact);
- the Wilson-line enumeration and the convention search (finite);
- all Chern, slope, Leray-dimension, Ext and moduli arithmetic;
- the hidden-sector classes and the exact FI witness;
- the charge table, remnant lattices and the exhaustive neutral-state search;
- the Yukawa rank implication.

37 of these facts are also proved in Lean 4.36.0 (pure Init). Two items are certified as implications, not as standalone facts:
- the Leray placement used for the Yukawa bound is a published input;
- S17 is an argument-level proof, checked by hand and by bookkeeping, not by a Čech computation.

**Numerical (labelled):**
- the λ-window threshold (float64 grid maximization plus bisection, grid-limited);
- the λ′λ″ proton estimate (assumptions A1–A8).

## Probe 1 | Gate integrity and the post-freeze amendments

- **[VERIFIED_PASS] S01.** Provenance holds:
  - the task-brief sha256 is `196318f7…2987`, as 22A states;
  - base ⊂ gate ⊂ track ancestry holds;
  - none of `c3c4dca`, `a0a5f68` or `417c8be` is an ancestor of the track or of this branch;
  - the three gate files are byte-unchanged after the gate;
  - the track folder has 15 files.
- **[VERIFIED_PASS] A01.** Each post-freeze amendment was re-transcribed from the rendered hep-th/0410055v2 pages, exactly (geometry_audit.py).
  - **D06** corrects 22A's own design transcription. The printed r³ = i√3/96 gives a section of Eq. (106) for all three cube roots. The design's r³ = 96√3 i and ξ_x = 2t + 1/24 fail. D06's form ξ_x = −t/(3b) + b with b³ = −4/3 is exact.
  - **D07** fixes a genuine source typo. Under the literal permutation [y:z:x], F picks up ω² while G is invariant. The printed base factor ω therefore fails to preserve B; ω² (or the inverse permutation with ω) works.
  - **D11** restores the printed prefactors ∛2 and −(3 + i√3)/36. The pencil's critical polynomial is s⁶ − (10√3 i/81)s³ − 1/243. With a³ = −√3 i/3888 (a⁶ = −3/3888²) its critical values sit at t³ ∈ {−432, −48}, exactly the I₁ and I₃ fibres of Eq. (101) at γ = −1/48.
  - **D08** is forced. Equivariance of O(τ₁ − τ₂) needs equal Heisenberg central characters on the two surfaces. Freeness alone does not select it: the action is free with and without the fibrewise inversion (8 elements × 3 fixed points per surface, 0 compatible pairs either way).
  - **D09** is post-look in timing. The vector-retained control is nevertheless the only reading compatible with the published spectrum Eq. (29) and the "no exotic" statement of hep-th/0512177, so under erratum 32 it counts as a labelled control that coincides with the published intent.
  - **D10** is convention-neutral. A global inversion of characters leaves the self-conjugate module (27) and all regular modules unchanged.
  - **Erratum-33 reachability is satisfied.** The frozen `c2` gate emits PASS on a synthetic regular input, and OPEN and FAIL on others. The tier-A classifier emits PASS on a synthetic even-charge case (22A `test_design.py`).
- **[VERIFIED_PASS] S02.** Independent eigenline/cube tests reproduce the geometry:
  - all 8 nonidentity elements act freely;
  - the base locus is 9 distinct points;
  - surface Lefschetz traces are 1, so the invariant H² rank is 2;
  - Hodge numbers are (19,19) on the cover and (3,3) on the quotient.

## Probe 2 | S07 and S08, the Wilson lift (decisive for C2)

- **[MINOR] S07 (22A: CRITICAL). Verdict: CONFIRMED.** The printed spinor table (Eq. 24) and vector table (Eq. 28) of hep-th/0512177v3, repeated in hep-th/0601204 Eqs. (70) and (72), have no common Spin(10) lift. Each table alone is realized by exactly one of the 81 order-three torus lines; the pair by none. All nine gauge-neutral 16·16·10 components were checked. QQT, ueT, QLT̄, udT̄ and dNT are violated (2q_Q + q_T = (1,0)), while QuH_u, QdH_d, LeH_d and LNH_u hold. No common convention reconciles the tables. The search covered:
  - all 48 GL(2,ℤ₃) relabellings;
  - the dual;
  - H_u↔H_d and T↔T̄ swaps.

  The only hits (5) transform one table alone, and every hit is equivalent to inverting the χ₁ exponent of the spinor table. That is a misprint, not a convention: a pullback or dual convention acts on both tables and on both generators.

  The earlier paper hep-th/0505041v2 Eq. (186), transcribed from its rendered page 41, shows the same pattern with different printed characters; no single relabelling maps its pair to the 0512177 pair. Read with the same rule χ₁^a χ₂^b → (a, b), each of its tables alone is realized by one line and the pair by none. All nine gauge-neutral 16·16·10 components fail there, including the Yukawa components QuH_u, QdH_d, LeH_d and LNH_u. The same search gives 5 single-table hits. Inverting the χ₁ exponent of its spinor table yields exactly one joint lift. The four fields that differ from the spinor table derived from its vector table (Q, u, e, N) all differ by that inversion. So the χ₁-inverted spinor table recurs across the series, which supports the misprint reading.

  The severity is downgraded for three reasons:
  - the order-three lift is unique;
  - Eqs. (27) and (28) reproduce the published Eq. (29) and the "no exotics" claim;
  - families are 3R for every lift, so no count or Leray selection rule depends on the misprinted table.

  22A's `C2_literal = FAIL` is accurate as a literal statement but is not a model failure.
- **[VERIFIED_PASS] S08.** The vector-retained line is ((4,0),(4,2)). Its spinor phases (Q,u,d,L,e,N) = (2,2),(1,2),(1,0),(0,0),(0,2),(0,1). It gives:
  - 3 of each family field;
  - no conjugates;
  - H_u = H_d = 1 and T = T̄ = 0;
  - 8 unbroken root spaces, so SU(3)×SU(2)×U(1)_Y×U(1)_{B−L}.

  The printed-spinor line instead gives one triplet pair. The canonical embedding of arXiv:1203.1325 (generators χ_{T3R} = (0,1), χ_{B−L} = (2,0)) has these properties:
  - it reproduces its own Eq. (29) and Eq. (34), up to a cosmetic 3/3̄ triplet label;
  - it is an MSSM line with 8 roots and the same projected spectrum;
  - translated, its vector table {H_u (0,1), H_d (0,2), T (1,0), T̄ (2,0)} equals 22A's canonical control.

  Of the 81 lines, 48 leave SM×U(1) gauge symmetry. 20 carry the MSSM matter spectrum, 4 of them with a larger gauge group (s = 0). That leaves 16 MSSM lines in 8 Weyl classes (a ~ −a). The 8 lines with a ∈ ±(0,1), the vector-retained and canonical lines among them, put both Higgs doublets in the base summand F¹. The other 8 lines put one doublet in the fibre summand. 8 automorphisms of ℤ₃×ℤ₃ preserve (27), and one maps the vector-retained line to the canonical one. The two controls are therefore equivalent at the character level. Whether that automorphism is realized by a symmetry of X̃ was not checked.
- **Intended lift and C2.** The intended lift is the vector-retained (printed Eq. 28) line. **C2 credit: CONDITIONAL.** The conditions are:
  1. the published module (27) and the Leray data, reproduced here at the dimension level (Probe 3);
  2. the stability chamber and an effective hidden completion (Probe 4);
  3. the intended-lift reading, a labelled post-look control under erratum 32;
  4. removal of the extra U(1)_{B−L} vector (A05).

## Probe 3 | Cover cohomology and the bundle

- **[VERIFIED_PASS] S03.** The Chern data reproduce:
  - c₂(V) = τ₁² + 4τ₁τ₂ + 4τ₂²;
  - ch₃(V₁) = −9 and ch₃(V₂) = −18, so the cover index is −27, ∫c₃ = −54 and there are 3 generations downstairs;
  - the Serre determinant characters are χ₁·χ₁² and χ₂²·χ₂, both trivial, so the determinant descends;
  - the Proposition-1 slopes at J = 6τ₁ + 9τ₂ + 3φ are (−621, −378, −702, −1512, −1269, −594, −918, −27, −675), equal to Eq. (36);
  - c₂(V)·J = 387 and the remainder·J = 153.
- **[MINOR] A02.** hep-th/0602073 Eq. (34) is printed as 3(x₁x₂ + 6y)(a₁x₂ + a₂x₁) + x₁x₂(3a₁ + 3a₂ + 18b), which is cubic in (x₁, x₂, y). With x₁ + x₂ in place of x₁x₂ it reproduces the intersection numbers. All nine expanded lines of Eq. (35) and the Eq. (36) slopes are correct (checked on a grid and in Lean as a polynomial identity). The typo has no consequence.
- **[VERIFIED_PASS] S06.** From the published pushdowns with relative duality on dP9:
  - h¹(V) = 9 + 18 = 27, h²(V) = h¹(V*) = 0;
  - h¹(∧²V) = 3 (base) + 1 (fibre) = 4, with h²(∧²V) = 4, as Serre self-duality requires;
  - the pure squares O(±2D) are acyclic;
  - the characters (χ₂, χ₂², χ₁²χ₂ from the base; χ₁χ₂² from the fibre) give exactly Eq. (27).

  Scope: the dimensions are independent. The characters use the published pushdown characters.
- **[MAJOR] S17. CONFIRMED independently.** The independent argument runs as follows:
  1. c₂(W₁ ⊗ O(2h − f)) = 3 + (2h − f)² = −5 < 0.
  2. A section lifting a conic through the three nodes would vanish on a divisor C.
  3. Removing k exceptional sections gives c₂ = k − 5, so k ≥ 5 would be needed. C = 0 is impossible, and C containing the I₃ fibre contradicts 1 ∉ I₃.
  4. So H⁰(W₁(2h − f)) = 0. The connecting map from the 3-dimensional H⁰(I₃(2h)) into the 6-dimensional H¹(O(2h − 2f)) is injective (consistent with Heisenberg irreducibility).
  5. Hence β₁*(W₁(2t)) = 3O(−1) ⊕ 9O, not 6O(−1) ⊕ 3O ⊕ 3O(1). Both have rank 12 and degree −3.

  Bookkeeping then gives Ext¹(V₂,V₁) = 2R and Ext² = 6R. The published pushdown reproduces Eq. (14)'s 4R and 8R. The invariant extensions drop from 4 to 2. **Beyond the moduli count, no published claim changes:** the spectrum uses the untwisted pushdowns, stability uses Proposition 1, and the Yukawa selection rules use the Leray degrees. The moduli bound is (Ext¹ − 1) + 1 + 1 + Ext¹(V₁,V₂): 13 = 3 + 1 + 1 + 8 with the published data, 9 = 1 + 1 + 1 + 6 corrected.
- **[OPEN] S09.** This agrees with 22A. The corrected upper bound is 9 invariant bundle moduli, the published 0512177 Eq. (30) claims 13, and the lower bound is 1. The full H¹(End V) module needs the connecting-map ranks. A smaller bound only helps C1 bookkeeping.

## Probe 4 | Anomaly and hidden sector

- **[VERIFIED_PASS] S04.** The anomaly and hidden-sector numbers reproduce:
  - the remainder c₂(T) − c₂(V) = 11τ₁² + 8τ₂² − 4τ₁τ₂ has cover pairings (12, 21, −36) and pairs to −3 with (1,1,1);
  - with c₁(L) = τ₁ + 2τ₂ + 3φ, the five-brane class is 30τ₁² + 48τ₂² on the cover, i.e. W = (16,10,0), equal to 1301.6767 Eqs. (56a) and (60);
  - d_{ijk}ℓℓℓ = 42 and χ(L) = 8, χ(L²) = 58;
  - at 22A's witness (a¹, a²) = (109/100, 28/25), λ = 62/125, Eq. (61) gives a³ = 163853/825000 and the FI residual is exactly 0;
  - the margins are 14838741/1953125 ≈ 7.60 (visible) and 503651/21484375 ≈ 0.0234 (hidden), and the largest Proposition-1 slope is −88101/859375 < 0.
- **[OPEN] A03.** *Numerical.* Maximizing the hidden margin (56d) over the visible-stable, a³ > 0 region gives:
  - −76.3 at λ = 0, −7.3 at λ = 0.45, −0.86 at λ = 0.49 and −0.11 at λ = 0.495;
  - +0.047 at λ = 0.496;
  - a feasibility threshold λ* ≈ 0.4957 (grid-limited).

  The hidden completion therefore exists only in a window of width about 0.0043 below the hidden wall λ = 1/2. 1301.6767 also chose λ = 0.496 "close to the hidden wall"; 22A's witness is that point. A five-brane this close to the hidden boundary is at the edge of the thin-brane, one-loop truncation used in Eqs. (41)–(48). This is a control caveat, not an obstruction.
- **[OPEN] S05.** These are standard caveats of the literature: torsion, the higher-order D-terms, and the absence of a no-brane irreducible hidden bundle. A03 adds the fine-tuned five-brane position. No new obstruction was found.

## Probe 5 | Proton safety (C4)

- **[CRITICAL] S10. Tier A STOP CONFIRMED, and extended to every B−L-breaking vacuum.**
  - *Charges.* The integer charges (6Y, 3(B−L)) are (0, −3) for LQd, LLe, udd and LH_u, and (0, 0) for N u d d, QQQL and u u d e.
  - *Anomalies.* All anomaly traces vanish: Y, X, Y³, Y²X, YX², X³, SU(3)²Y/X and SU(2)²Y/X.
  - *Remnant test.* By Pontryagin duality, an SM-singlet operator is protected iff (0,0,x_O) lies outside the integer lattice of the VEV characters (2T₃, 6Y, 3(B−L)). This gives:
    - Higgs only: protected, but U(1)_{B−L} is unbroken and the Z′ is massless;
    - Higgs + Ñ, Higgs + ν̃_L, or both: unprotected;
    - Ñ alone (the intermediate regime): unprotected;
    - a hypothetical charge-6 field: protected, the matter-parity mechanism.
  - **[VERIFIED_PASS] A04.** Certified by exhaustive search: the colourless, Q_em = 0 states of the E₈ ⊃ SU(4)×Spin(10) sectors 1, 45, 16, 16̄ and 10 carry 3(B−L) ∈ {0, ±3} only. The 45 and the bundle-moduli singlets have x = 0. So no field of this spectrum, including the bundle moduli, can break B−L while preserving matter parity. This matches the statement in the abstract and introduction of 0904.4509.
  - *Scope.* These are gauge remnants only. A vacuum with ⟨ν̃_L⟩ and no Higgs VEV would keep a U(1), but it is unphysical. Non-gauge geometric discrete symmetries of X̃ were not screened.
- **[MAJOR] A05.** U(1)_{B−L} ⊂ Spin(10) commutes with the SU(4) structure group and carries no internal flux. It therefore has no Green–Schwarz/Stückelberg mass, and it is non-anomalous, so it has no FI term. Its vector stays massless until 3(B−L) = ±3 fields get VEVs (argument-level). In this model, a C2 reading with no extra light vector and tier A are mutually exclusive. The B−L MSSM literature instead accepts a TeV-scale Z′.
- **[OPEN] S11. Classification: OPEN, plausibly unsafe.** *Numerical estimate under assumptions A1–A8:*
  - **A1.** λ″ comes from c″ N u d d/M_* after ⟨N⟩ = v_R/√2.
  - **A2.** M_* ranges from 2.19×10¹⁶ GeV (the one-loop M_U of 1503.01473) to 2.4×10¹⁸ GeV, and c″ ∈ [10⁻⁶, 1].
  - **A3.** λ′_{i22} = (ε/μ)y_s comes from rotating the bilinear ε_i = Y_ν v_R/√2 (1503.01473 Eq. 19).
  - **A4.** ε/μ ∈ [10⁻⁹, 10⁻⁵], with a neutrino-motivated natural range [3×10⁻⁷, 10⁻⁵] (author estimate).
  - **A5.** m̃ ∈ [1, 10] TeV and tan β ∈ [5, 50].
  - **A6.** m_s(1 TeV) = 0.045 GeV.
  - **A7.** The bound is hep-ph/0406039 Eq. (6.110), |λ′_{i2k}λ″_{11k}| < 3×10⁻²⁷(m̃/100 GeV)² for K⁺ν̄ (derived with the PDG-2004 limit 6.7×10³² yr). Rescaled by √(τ₂₀₀₄/τ_frozen), it becomes 1.01×10⁻²⁷ (K⁺ν̄, 5.9×10³³ yr) and (5.2–7.7)×10⁻²⁸ (e⁺π⁰, 2.4×10³⁴ yr).
  - **A8.** No flavour suppression is assumed beyond y_s.

  Central point (v_R = 5 TeV, M_* = 2.19×10¹⁶ GeV, c″ = 1, ε/μ = 10⁻⁶, tan β = 10, m̃ = 3 TeV):
  - λ′ = 2.6×10⁻⁹ and λ″ = 1.6×10⁻¹³, product 4.2×10⁻²²;
  - the bound is 9.1×10⁻²⁵, a ratio of 461;
  - the ratio is 4.2 at M_* = M_Pl and 138 at ε/μ = 3×10⁻⁷.

  Safety at the central point needs c″ ≲ 2.2×10⁻³, ε/μ ≲ 2.2×10⁻⁹ or m̃ ≳ 64 TeV. On a log grid over the natural sub-range (c″ ∈ [0.1, 1], ε/μ ∈ [3×10⁻⁷, 10⁻⁵]), 11% of points are safe; over the full box, 76%. These fractions are not probabilities. The direct N L Q d/M_* route gives λ′ ~ 10⁻¹³, which is subdominant.

  22A's renormalizable-truncation statement stands: perturbative B survives in that truncation. No coefficient c″ was computed, so tier B is unreachable here (requirement 2 of erratum 32).
- **[OPEN] A06.** QQQL and u^c u^c d^c e^c have (6Y, 3(B−L)) = (0,0), so no gauge remnant can forbid them. Nothing beyond the removal of massless triplets suppresses them. The KK-scale triplet mass matrix and its couplings to zero modes decide the dimension-5 rate. Orbifold-style "no dimension-5" pairing is not established for this smooth compactification. 22A's dimension-6 illustration of about 2×10³⁶ yr (M_X = 2×10¹⁶ GeV, α_U = 1/25) is arithmetically correct and only illustrative.

## Probe 6 | Couplings and unification

- **[VERIFIED_PASS] S12.** This is a graded-level check. In the P¹-Leray picture the mixed product is the fibrewise Serre pairing on E₁ × E₂ (W₁: H¹(W₁(−h))·H⁰(O(h)) → H¹(W₁), then sub-line ∧ quotient → H¹(O); likewise for W₂), composed with H⁰(O)·H⁰(O)·H¹(O(−2) or O(−3)) → H¹(O(−2)). It is generically nonzero, consistent with 22A's three constant and three linear nonzero entries (rerun in the replay). The explicit entries were not independently recomputed.
- **[MAJOR] A07.** Take the Leray filtration of π₂: X̃ → B₂ (fibre E₁):
  - H¹(V₁) has type (0,1), so it lies in F⁰ (one family, 1R);
  - H¹(V₂) has type (1,0), so it lies in F¹ (two families, 2R);
  - the physical Higgs doublets lie in the base summand, F¹.

  Multiplicativity gives F^a·F^b·F^c ⊂ F^{a+b+c}H³(O), and F³H³ = H³(B₂, π₂*O) = 0. So λ_{ij} = 0 for i, j ∈ {2,3}, and the tree-level Yukawa matrices have rank ≤ 2 (generic rank exactly 2, checked symbolically in sympy). This is certified as an implication. The premise, the F¹ placement on the nonsplit extension V, is the published 0601204 assertion and was not recomputed here.
- **[OPEN] S13.** 22A's range 2 ≤ rank ≤ 3 is correct as stated. Rank 3 requires the F¹ placement to fail on V: lifts of H¹(V₂) would have to leave F¹H¹(V) = H¹(B₂, π₂*V) through a nonzero connecting map π₂*V₂ → R¹π₂*V₁.
  - **The 2–8 core-hour follow-up is mis-framed.** "Compute the induced lower Yukawa block … tests the missing rank-three determinant" should be replaced by the cheaper, decisive placement check: compute that connecting map for one invariant extension. If the placement holds, tree rank is exactly 2 and C3 fails at tree level whatever the extension. If not, the block calculation becomes relevant. Estimate: ≤ 2 CPU core-hours (author estimate, unverified).
  - **Recommendation:** do not run the follow-up as proposed. Run the placement check only if the orchestrator wants to close C3 for BHOP. Tier A already blocks a strict Link 3 pass.
- **[MAJOR] S14.** This is fair. The tree level gives g₃ = g₂ = g₁ with k_Y = 5/3. The published running (1503.01473: M_U ≃ 2.19×10¹⁶ GeV, M_I ≃ 1.84×10¹⁶ GeV) is one-loop with assumed high-scale matching. The two-loop and threshold matching required by C4 is absent.
- **[OPEN] S15.** Agreed: C1, C3 and C5 are open. A07 sharpens C3.
- **[MINOR] S16.** Agreed: the normalization notes are accurate. 22A compared against Eq. (35) and did not flag the Eq. (34) typo (A02).

## Probe 7 | Hygiene

- **[VERIFIED_PASS] A08.** Replay of 22A at `59057df` in a throwaway directory:
  - `reproduce.py --check` exits 0;
  - `verify_lean.py` gives 9 theorems, 0 warnings, 0 sorry and an empty axiom set, with 3 of 3 mutations breaking compilation;
  - `pytest -p no:cacheprovider -W error -v` gives 11 passed, 0 failed, 0 skipped, 0 warnings;
  - no bytecode is left behind.

  `test_every_serialized_leaf_is_bound` replaces each of the 499 handoff leaves with `{"altered": true}`, requires the canonical rebuild comparison to fail, and also rejects an extra key. **11 tests do meet the contract.** The binding is code-versus-JSON self-consistency, which is the contract's intent, not an independent check of the physics. This audit supplies the independent check.

## Deliverables of this audit

- **Recomputation scripts:**
  - `common.py`: characters, P¹ cohomology, triple numbers, and Eq. (34)/(35) transcriptions;
  - `geometry_audit.py`: D06, D07, D11 and freeness;
  - `wilson_audit.py`: S07 and S08;
  - `bundle_audit.py`: S03, S04, S06, S09, S17, A02 and A03;
  - `proton_audit.py`: S10, S11, A04–A07;
  - `rerun_22a.py`: S01 and A08.
- **Handoff and checks:**
  - `reproduce.py` builds `wave23_handoff.json` (587 leaves, strict JSON, floats rounded to 6 significant digits);
  - `test_audit.py` checks hygiene, the headline numbers, input mutations, and two mutations per handoff leaf;
  - `AuditCertificates.lean` plus `verify_lean.py` give 37 theorems, 0 warnings, 0 sorry, axioms ⊆ {propext, Classical.choice, Quot.sound} and 6 of 6 live mutations.
- **Lean scope.** The Lean file covers:
  - the 81-line Wilson enumeration from Spin(10) weights, with the unique lift, the printed-table facts, the 16 MSSM lines and the vector-retained and canonical lines;
  - operator charges and the neutral-state search;
  - the index, slopes, the Eq. (34) typo and the corrected identity;
  - Ext and moduli bookkeeping and the S17 numbers;
  - the hidden classes, indices and exact FI witness.

  It does not cover cohomology derivations, pushdowns, stability exhaustion, the proton estimate or EFT matching.
- **Records:** `findings.tsv`, `decisions.tsv` (X01–X18), `sources.tsv` (11 PDFs with URL and sha256) and `run_local.sh`.
- **Resources:** about 0.5 CPU core-hours at most (upper bound), local CPU only, $0 remote spend.

Severity tally (17 re-graded 22A findings plus 8 audit findings): CRITICAL 1 | MAJOR 4 | MINOR 3 | VERIFIED_PASS 10 | OPEN 7.

## Honest Open Limits

**S17 and the Leray inputs.**
- S17 is confirmed by an argument (c₂ sign plus the exceptional-section count plus Heisenberg irreducibility) and by pushdown bookkeeping, not by an explicit Čech or module computation.
- The Leray characters use the published pushdown characters; only the dimensions are independent.
- The F¹ placement behind the rank ≤ 2 statement is a published assertion, not recomputed on the nonsplit extension.

**The Wilson lift.**
- The character-level equivalence of the vector-retained and canonical lifts (a (27)-preserving automorphism) was not shown to be induced by a symmetry of X̃.
- Whether the intended lift is "the published model" rests on reading Eq. (29) and the no-exotics statement as authoritative over Eq. (24).

**Tier A scope.**
- The tier A STOP covers gauge remnants of the 4D gauge group.
- Geometric discrete symmetries of the Schoen quotient acting on zero modes, which could in principle give an exact non-gauge matter parity, were not screened.
- A vacuum whose B−L breaking is driven by composite condensates without elementary odd VEVs is not covered.

**Proton estimate.**
- The λ′λ″ estimate is a labelled order-of-magnitude estimate. c″, ε/μ, the squark spectrum, the hadronic matrix elements (those of hep-ph/0406039) and the flavour structure are all assumptions.
- The bound rescaling by √τ ignores updated lattice matrix elements.
- "Plausibly unsafe" is a classification, not a computed rate. No tier B statement is made.

**The hidden sector.**
- The λ-window threshold is numerical (grid-limited float64), not certified.
- The truncated one-loop FI system, torsion and the higher-order D-terms remain unverified, as in 22A.

**Not done.**
- No two-loop running, threshold matching, moduli stabilization (C1) or Wilson-coefficient matching (C5).
- Nothing here is a proof of full gravitational consistency. Paper II's occupation-budget projector is not Paper I's nonlinear regulator, and neither enters this audit.
