# Wave 20 Track 20A: G05 on the Enriques quotient

**Verdict: G05 is OBSTRUCTED (certified). Recommendation: KILL the G05 line.**

G05 builds its quotient from an involution β̃₄ that exchanges the zero section ζ with the second section τ. Over the GUT surface S, the section τ passes through the A₄ singular point of every I₅ fibre, so it meets an exceptional node (k_τ = 3), while ζ meets the affine node 0.

A holomorphic involution that sends ζ to τ must send node 0 to node 3. The only involutive automorphism of the affine A₄ diagram (the 5-cycle) with 0 ↦ 3 is the reflection j ↦ 3 − j. It has orbits {0,3}, {1,2}, {4}.

So the fibre over the Enriques surface S∨ = S/β₃ is a non-split I₅, and the 7-brane algebra on S∨ is sp(2) ≅ so(5), of rank 2. There is no SU(5), no hypercharge and no chirality.

The same map sends the weights of the **10** onto those of the **10**‾. Every β̃₄-invariant G₄ therefore has χ(**10**) = −χ(**10**) = 0, and no three-family flux descends.

This certificate does not depend on the choice of lift, on the resolution, or on the papers' sign conventions. It uses only:
- the section exchange that defines G05;
- the fact that τ|_S is the A₄ singular point;
- the fact that holomorphic maps permute fibre components and preserve their incidence.

![Folding of the affine A4 diagram and the tau window](figures/g05_folding_and_window.png)

*Figure. **a**, The involution β̃₄ on the I₅ fibre components C0–C4 over S. The zero section meets C0 and the second section meets C3. The forced reflection fixes C4 and swaps {C0, C3} and {C1, C2}, so the folded rank is 2. **b**, τ of the quotient GUT surface on the invariant Kähler ray J = a·h + 2·(−K_dP2). The window 24–26 is crossed at a = 10 to 11, where every quotient curve area is ≥ 1 (unit stretch). Exact values from `results/t1_involution.json` and `results/t4_tau_window.json`.*

## Severity tally

| Label | Count | Items |
|---|---|---|
| CRITICAL | 2 | C-1 forced folding to sp(2); C-2 no descending chiral flux |
| MAJOR | 5 | M-1 (4,6,12) points on S; M-2 nodal Higgs curve; M-3 the papers' fibre map; M-4 bulk exotics persist; M-5 the Weyl-element/conjugation rescue |
| MINOR | 2 | m-1 no invariant section, U(1)_X projected out; m-2 N_D3 = 11 only conditional |
| VERIFIED_PASS | 7 | V-1 to V-7 |
| OPEN | 5 | O-1 to O-5 |

**Certified** means exact symbolic or rational arithmetic, Gröbner bases at two primes with the properness lift, or a Lean proof. **Numerical/model** marks the one model-level computation (the leading-order model at the (4,6,12) points); this track uses no floating point. **CITED** inputs are taken from the papers.

## 0. Scope, base and provenance

- **Branch and inputs.** Branch `research/wave20-track20a-g05-enriques-quotient-flux-2026-12-03`, from `main` at `35f67a9`. `git merge-base --is-ancestor c3c4dca HEAD` fails, as required.
- **No code reused.** No code was copied from earlier waves. The 18A, X18A, X18B and 19B finders were not needed, because the obstruction is upstream of integrality. The X19B point-fibre screen (`06b2b4d`, relayed mid-task) is applied in Task 2.
- **Sources.** The papers and the lines used are listed in `inputs/sources_manifest.tsv`, with download URLs and sha256:
  - arXiv:2308.13102;
  - arXiv:1908.01913 §§1, 5, 9–12;
  - arXiv:1908.01110 §5;
  - arXiv:1906.07238;
  - arXiv:1912.06902;
  - arXiv:2001.10047;
  - arXiv:1206.6132 §3.2 and eq. (5.19).
- **Upstream audits.** The task is defined by X19A (`2ae6e50`) §5 and the 19A catalog row G05.
- **Compute.** Local CPU only, under 1 core-hour in total. `reproduce.py` regenerates every number in about 75 s.

## Task 0. Design gate

**Verdict (Task 0): DONE.**
- D00–D09 were committed (`8b31208`) before any heavy computation. D10 records the X19B relay, and D11–D19 record the later choices.
- **Presentation.** The cover is built explicitly:
  - base B₃ = ℙ¹ × dP₂, with dP₂ = {s² = R(n, m₁, m₂)};
  - Tate form with Σa_j = 0, giving the second section τ = [1 : z² : z³];
  - involution β₃ = C_{u,v} × ([n:m₁:m₂:s] ↦ [n:−m₁:−m₂:−s]).
- **Two members.** All of z and a_j are skew sections. The checks run on:
  - a "generic" member;
  - a "paper_special" member, following 1908.01110 §5.
- **Integrality route.** Cover pull-back necessity (D07). It turned out to be moot: there is no candidate to test.

## Task 1. Reconstruction and published data

**Verdict (Task 1): RECONSTRUCTED; one CRITICAL and three MAJOR discrepancies with the papers.**

### VERIFIED_PASS

- **V-1. Base and freeness** (certified).
  - B₃ numbers: c₁³ = 12, c₁c₂ = 24, h⁰(−K) = 9, h^{1,1}(B₃) = 9.
  - β₃ has 8 isolated fixed points (u₀ = ±v₀, n = s = 0, R(0, m) = 0), each with dβ₃ = −I₃.
  - It is free on S (resultants of z with R(0, m) are nonzero), and the fibres over the fixed points are smooth.
  - Charts of R, B₃, S, the **10** curve and the **5**‾⁽⁴¹⁾ curve are smooth at p = 32003 and p = 32009 for both members, with the properness lift.
  - Sources: `results/t1_geometry.json`, `results/t1_smoothness_raw.json`.
- **V-2. Euler characteristic** (certified algebra). The Esole–Jefferson–Kang push-forward reproduces:
  - 12c₁c₂ + 360c₁³ for a smooth Weierstrass model;
  - 1206.6132 eq. (5.19) exactly for the U(1)-restricted SU(5) model (difference 0).

  At S = c₁ this gives χ(W̃₄) = 432, the papers' value 12(12 + 24) (1908.01913 lines 3149–3157). The orbifold value χ∨ = 432/2 + 8·6 = 264 also matches (lines 3144, 3161). Source: `results/t1_euler.json`.
- **V-3. Matter curves.** The **10** curve {a₅ = z = 0} and the **5**‾⁽⁴¹⁾ curve both have class L|_S with L = −K_{B₃}. Their genus is 7, matching 1908.01913 line 2945.
- **V-7. Resolution sequence.** The resolution behind χ is smooth at generic points: all 10 final charts of the blow-up sequence (x,y,e₀)², (y,e₁), (x,e₂), (y,e₃), (x,y) are smooth at both primes and over ℚ, with exact multiplicities. Source: `results/t1_resolution_smooth_raw.json`.

### CRITICAL

- **C-1. The quotient folds SU(5) to sp(2)** (certified). The argument is a chain of four steps, plus a cross-check.
  1. **Section exchange.** β̃₄ = t_τ ∘ Φ₁ sends ζ ↦ τ and τ ↦ ζ, and it is an involution. This is checked by exact group-law arithmetic over ℚ (`results/t1_involution.json`).
  2. **τ meets an exceptional node.** On S the fibre is wy² = x³ + a₅wxy, and τ|_S = [1:0:0] is its singular point. ζ = [0:0:1] lies on the smooth part (`results/t2_flux.json`, `tau_node`).

     A section meets each fibre once, at a smooth point. So τ meets an exceptional component of the resolved I₅, and not C0. From the branch orders, k_τ = 3.
  3. **The only possible action is a reflection.** All 120 permutations of the 5-cycle were enumerated: 10 are automorphisms. The only involution with 0 ↦ 3 is [3, 2, 1, 0, 4], and it equals the action computed directly from the branch orders. Lean proves the same statement as `unique_reflection`.
  4. **Folded algebra.** The orbits {0,3}, {1,2}, {4} leave an invariant Cartan of rank 2 < 4. The monodromy of the I₅ fibre around the non-contractible loops of S∨ is therefore outer, so the fibre is non-split I₅ and the algebra is sp(2) ≅ so(5).

  **Cross-check.** The twist X ↦ −J Xᵀ J (J symmetric) on sl(5) fixes a subalgebra of dimension 10 and rank 2 (`results/t3_spectrum.json`).

  For any k, SU(5) survives (identity on the diagram) only when k_τ = 0 (`preserves_su5_iff_k_tau_is_0`). In the U(1)-restricted Tate model τ always passes through the A₄ point on S, so k_τ ≠ 0 holds for every member of the family.

  **Independent derivation.** The Calabi–Yau lift Φ₁ swaps the two branches u = y and v = y − a₅x of the I₅ node (k ↦ −k), and t_τ rotates by 3. The composite, j ↦ 3 − j, is the same reflection.

### MAJOR

- **M-1. Non-minimal (4,6,12) points on S** (certified existence; MODEL fibre structure).
  - **Where they are.** The skew system has 4 base points ([1:±1], [1:0:0:±1]) on the cover, which are 2 points on the quotient. They lie on S and on every matter curve, and z and every a_j vanish there to order exactly 1.
  - **Orders.** ord(f, g, Δ) = (4, 6, 12), exactly, at both members (`results/t1_geometry.json`, `base_points`).
  - **Fibres.** In the leading-order weighted-homogeneous model the same blow-up sequence is smooth (all charts, at both primes and over ℚ) but non-flat: there are two-dimensional fibre components over each point (`results/t2_nonminimal_fibre_raw.json`).
  - **Discrepancy.** The papers' premise "W̃₄ is smooth with a (4+1)-split" (1908.01913 line 3146) does not hold for a flat model.
  - **Consequence.** Codimension-3 (4,6) points also signal extra light sectors in the F-theory limit (hep-th/0009228, CITED as recalled).
- **M-2. The Higgs curve is nodal** (certified). h = a₄a₃ + a₅(a₃ + a₀) has ordinary nodes at the 4 points of M-1. The tangent-cone discriminants are nonzero, and Singular finds 4 singular points, all inside the base locus.
  - On the cover: arithmetic genus 25, geometric genus 21.
  - On the quotient: arithmetic genus 13, geometric genus 11.
  - Discrepancy: 1908.01913 line 2944 states a smooth genus 25 (compare erratum 12).
- **M-3. The papers' fibre map** (certified).
  - **Not Calabi–Yau.** The literal map of 1908.01913 lines 3309–3311 (also the dP₉ maps of lines 1420–1427 and 1725) is (x, y) ↦ (x, −y) "before we introduce the translation", i.e. Φ₀. It is anti-Calabi–Yau: its Jacobian on the 4-form is −1.
  - **Not an involution.** t_τ ∘ Φ₀ squares to t_{2τ}.
  - **The papers' own conditions select Φ₁.** Over a fixed point of β₃, the C* rescaling by −1 turns Φ₀ into the identity on the fibre and Φ₁ into the elliptic negation (`fixed_fibre`). So t_τ ∘ Φ₀ has no fixed point on that fibre, and t_τ ∘ Φ₁ has four. The papers' two conditions both select the branch-swapping lift Φ₁:
    - "four fixpoints over each of the eight fixpoints" (lines 3138–3139);
    - dx/y ↦ −dx/y on W₄/B₃ (line 265).

    The reason is that z and the a_j are skew: the sign of y is absorbed by the rescaling.
- **M-5. The rescue by the longest Weyl element and complex conjugation fails** (certified). 1908.01913 lines 773–795 identify the diagram involution with "the longest element of the Weyl group" and invoke the antiholomorphic involution ι.
  - **Not a Weyl element.** On Dynkin labels the computed map δ sends the 10 weights of **10** onto those of **10**‾, and **5** onto **5**‾. An element of W(A₄) preserves every weight set, so δ ∉ W. Lean proves this as `delta_ten_to_tenbar` and `delta_not_weyl`. The diagram involution is −w₀, not w₀.
  - **ι is not a deck transformation.** ι is antiholomorphic, so it cannot serve as a holomorphic deck transformation of a Calabi–Yau quotient. The papers themselves note that the quotients are "only real-analytically equivalent".

### Hodge numbers, π₁ and the Wilson line

- **Hodge counts.** Counting flat divisors (Shioda–Tate–Wazir):
  - cover: h^{1,1} = 9 (base) + 1 (ζ) + 4 (Cartan) + 1 (τ) = 15;
  - quotient: 6 (invariant base classes) + 1 + 2 (invariant fibral) = 9.

  The Lefschetz number of β₃ is 8, which matches the 8 isolated fixed points. Divisors over the non-flat points of M-1 are not counted (O-1).
- **π₁ and the Wilson line.** π₁(S∨) = ℤ₂ and K_{S∨} = ε (Enriques; CITED, standard). The "Wilson line" is realized geometrically as the outer monodromy of C-1, not as an element of SU(5).

## Task 2. Flux, hypercharge, quantization, tadpole

**Verdict (Task 2): OBSTRUCTED.** The set of three-family descending fluxes is empty.

- **C-2. Zero-chirality lemma** (certified). The setting is a G₄ that is β̃₄-invariant, transverse and gauge-invariant. Write χ(R) = G₄·S_λ for λ a weight of R, with S_{−λ} = −S_λ modulo surfaces that G₄ annihilates.

  Invariance gives G₄·S_λ = G₄·β̃₄∗S_λ = G₄·S_{δλ}. Since δλ is a weight of **10**‾, this equals −χ(**10**). Hence χ(**10**) = 0, and likewise χ(**5**‾) = 0.

  The exact linear system has only the zero solution (`zero_chirality`); Lean proves `zero_chirality` and `no_three_families`.

  The papers' flux m(F₊ − F₋) is supported on S ∩ {u₀ = 0} and S ∩ {v₀ = 0}, which C_{u,v} exchanges (1908.01110 lines 1575–1597). Its claimed χ = 3 already shows that it is not invariant, so it does not descend.
- **Three-family candidates.** None, so there is no integrality verdict to report per candidate.
- **Massless hypercharge / Stückelberg kernel.** Vacuous. sp(2) contains no su(3) ⊕ su(2) ⊕ u(1)_Y, so there is no Y generator whose kernel condition G₄·D_Y·π*D_α = 0 could be imposed.
- **Shifted integrality.** The route was set up as D07 (cover pull-back necessity). It was not run, because there is no candidate.
- **Tadpole (MINOR m-2).** With G₄ = 0 and the 32 C⁴/ℤ₂ points (4 over each of the 8 fixed points, M2 charge −1/16 each):

  N_D3 = 432/48 + 32/16 = 11, which is integral and ≥ 0.

  This reproduces the papers' 24 × 11 (lines 3144–3161) as arithmetic only. It is conditional on two things:
  - 432 being χ of the true resolution (M-1 makes it the χ of a non-flat resolution at model level);
  - G₄ = 0 being allowed, which requires c₂/2 to be integral; this was not tested (O-2).

  The papers' "G² = 0" refers to the non-descending flux of C-2.
- **X19B point-fibre screen (`06b2b4d`).**
  - **Applicable.** G05 has tunable two-dimensional fibres at the (4,6,12) points of M-1. These sit where every stack and matter curve meets, and on the quotient as well. The leading-order model shows the two-dimensional components explicitly (MODEL).
  - **Not run as a pairing test.** There is no three-family descending G₄ whose x = G₄ + c₂/2 could be paired.
  - **Transport conditions fail.** No G05 member is smooth and flat.
  - **The G₄ = 0 version** (c₂/2 paired with those surfaces) is left OPEN (O-2). It is moot for G05.

## Task 3. Parity, exotics, Higgs sector

**Verdict (Task 3): OBSTRUCTED.** Bulk exotics persist, and the parity and Higgs questions have no object on the quotient.

- **M-4. Bulk zero modes** (certified, with the BHV/DW counting rule CITED). Enriques cohomology:
  - h^i(O) = (1, 0, 0) and h^i(ε) = (0, 0, 1);
  - h⁰(K) = 0 and h⁰(K ⊗ ε) = 1.

  This is consistent with the K3 cover, h^{0,i}(K3) = (1, 0, 1).

  | Twist | ad₊ (dim) | ad₋ (dim) | Vectors | Chirals | Content |
  |---|---|---|---|---|---|
  | **outer** (forced, C-1) | 10 | 14 | 10 | 14 | so(5) vector multiplet plus one 14 of so(5) |
  | inner (1206.6132 Wilson line) | 12 | 12 | 12 | 12 | SU(3)×SU(2)×U(1) plus (3,2)_{−5/6} ⊕ (3‾,2)_{5/6} |

  The inner row reproduces 1206.6132 line 771 (VERIFIED_PASS, V-6). The two-section translation does **not** remove the exotics, contrary to 1908.01913 lines 144–160:
  - h⁰(S∨, K ⊗ ε) = 1 is topological, and it does not see the sections;
  - the translation only turns the inner twist into the outer one, which also breaks SU(5).
- **R-parity and ℤ₄^R.** CITED only:
  - U(1)_X charges **10**: +1, **5**‾: −3, Higgs ±2 (1908.01913 lines 164–178);
  - ℤ₄^R in the semi-stable limit.
- **U(1)_X on the quotient (MINOR m-1).** β̃₄ sends τ − ζ to ζ − τ, so U(1)_X is odd and is projected out.
  - Exact group law: υ = −τ maps to 2τ, so υ is not invariant. This contradicts the "invariant global section υ" of 1908.01913 line 971.
  - No section nτ is invariant, since n ≠ 1 − n (Lean `no_invariant_section`). The quotient has only a bisection, with at most a ℤ₂ remnant (Morrison–Taylor 1404.1527, CITED).
- **LQD/LLE/UDD, dimension 5, doublet–triplet splitting, N_H, μ.** Not applicable: the quotient has no SM gauge group, and so(5) contains no su(3) ⊕ su(2).

## Task 4. Tree coupling and the Kähler window

**Verdict (Task 4): VERIFIED_PASS as geometry (V-5), moot as physics.**

- **Volume formula** (certified, exact rationals). J = a·h + t·(−K_dP2) is β₃-invariant and ample for a, t > 0. On it:
  - τ_S = ½ S·J² = 2t² + 2at;
  - τ_{S∨} = t² + at.
- **Unit-stretch condition.** Cover curve areas are ≥ min(a, t), so quotient curve areas are ≥ min(a, t)/2. Unit stretch therefore holds when min(a, t) ≥ 2.
- **Results.**
  - At (a, t) = (2, 2), τ_{S∨} = 8. This is an upper bound on the unit-stretch minimum, because only one ray was searched.
  - The window 24–26 (erratum 19, α⁻¹ = τ) is reached at t = 2 for a ∈ [10, 11]: τ_{S∨}(21/2, 2) = 25.
- **Erratum 10.** τ_K ≥ 84c² is a P₃₉ statement and is not applied here. Nothing here says that C1 fails in general.
- **Thresholds.** Not computed. For an inner hypercharge Wilson line the KK threshold is a twisted analytic-torsion term on S∨. 1908.01913 lines 108–112 cite the orbifold-GUT threshold literature. On the actual (outer) quotient there is no SU(5) whose thresholds would matter.

## Verdict, criteria and recommendation

**G05: OBSTRUCTED.**
- **Certificate.** C-1 (forced non-split I₅, sp(2), rank 2) together with C-2 (no invariant chiral flux).
- **Inputs.** Section exchange, τ|_S at the A₄ singular point, and the automorphisms of the 5-cycle.
- **How it is certified.** Exact computation plus Lean.

| Criterion (Wave 16 scoreboard) | What this track establishes | Label |
|---|---|---|
| C1 moduli / Kähler window | τ_{S∨} = 24–26 is reachable inside the invariant Kähler cone at unit stretch (t = 2, a = 10–11). There is no SM coupling to match, because the algebra is sp(2). | CERTIFIED (geometry); moot |
| C2 spectrum | No SU(5), rank 2, χ = 0 for every descending G₄. Bulk 10 vectors + 14 chirals. N_D3 = 11 only conditional. | CERTIFIED FAIL |
| C3 Yukawas | Not reached (no SM matter). The Higgs curve is nodal (geometric genus 21 / 11). | CERTIFIED (nodes); not applicable |
| C4 proton safety + unification | No SM gauge group, so LQD/LLE/UDD and the tree relation have no object. The ℤ₄^R / R-parity claims are CITED only and do not survive (U(1)_X is projected out). | CERTIFIED FAIL (no SM); CITED (charges) |
| C5 scales / thresholds | Not computed. | OPEN (moot) |

**Recommendation: KILL the G05 line.** Two qualifications:
- The defect is structural. It comes from the section exchange that is G05's defining feature, and no choice of fibre sign, member or resolution evades it.
- Keeping SU(5) needs a lift that acts trivially on the diagram. That requires either no section exchange, which brings back the inner Wilson line of 1206.6132 with its unavoidable (3,2) ⊕ (3‾,2), or k_τ = 0, which is impossible while τ|_S is the A₄ point.

**Single most decisive next UV computation.** A global-embedding screen of the 1512.09148 Klein-monodromy semi-local SU(5) model. It should test whether a compact base, for example a τ_* hit base, carries:
- the V₄ spectral-cover monodromy;
- a hypercharge flux in the Stückelberg kernel;
- a three-family, shifted-integral G₄.

It is the only listed route whose matter parity does not come from the Mordell–Weil structure that failed in Waves 18–20.

**What remains open in the F-theory matter-parity landscape.** The chance estimates below are judgments, not computations.

| Route | Status | Chance of a C2 + C4 pass in one wave |
|---|---|---|
| 1512.09148 Klein-monodromy semi-local model | Semi-local only. A global lift, hypercharge-flux masslessness and flux quantization are all untested in this program. | ≈ 10% |
| Rank-two alternatives (two U(1)s or U(1) × ℤ₂ with a new charge or geometry assignment; erratum 25) | Published assignments lose the down-type Higgs at tree equality (the 1406.6071 possibility 5). A new assignment is needed. | ≈ 10–15% |
| G01 on non-nef movable or non-toric GUT divisors (erratum 25 OPEN) | The nef proof closes smooth toric weak-Fano bases. Non-nef divisors remain constrained by the flatness bound. | ≈ 5–10% |
| Non-minimal F2 tops (erratum 25, item ii) | Needs a precise change of geometry or gauge rank. The minimal-top 11/5 bound does not apply automatically. | ≈ 5% |
| 1206.6132-type inner Wilson line | Exotics (3,2) ⊕ (3‾,2) are topological (h⁰(K ⊗ ε) = 1). They would need a non-perturbative lift. | ≈ 3% |
| Any G05 variant with section exchange | Closed by C-1 for every member of the U(1)-restricted family. | ≈ 0% |

## Lean

`lean/G05Fold.lean` uses Lean 4.36.0 with pure `Init`. It contains 23 theorems, with 0 warnings, 0 `sorry` and no `native_decide`. `#print axioms` ⊆ {propext, Classical.choice, Quot.sound}.

**What it covers:**
- the 5-cycle automorphism and uniqueness statements of C-1;
- reflections and rotations of ℤ/5;
- the weight map of M-5 (with the weight lists cross-checked against Python in the tests);
- the zero-chirality and no-invariant-section lemmas;
- headline arithmetic: bulk counts, 432, 11, h^{1,1} counts and the τ formula.

**What it does not cover.** The geometric inputs (k_τ = 3, the section exchange, the push-forward, the Enriques cohomology) are computed in Python or cited.

**Live mutations.** Five mutations, each of which breaks compilation:
1. a == 3 → a == 0;
2. fixed count 1 → 2;
3. δ replaced by the identity;
4. 432 → 431;
5. the zero-chirality hypothesis weakened to chi = chi.

## Honest Open Limits

- **O-1. True resolution at the (4,6,12) points.** The (4,6,12) fibre structure was computed on the leading-order model (linear parts of z and a_j, rank 3), not on the full G05 polynomials.
  - Whether the true resolution is smooth there, the number of non-flat divisors, and therefore χ and h^{1,1} of a resolved G05 cover are OPEN.
  - The verdict does not depend on them.
- **O-2. The X19B pairing at G₄ = 0.** The pairing of c₂/2 with the non-flat surfaces was not computed. It decides whether G₄ = 0 is even allowed, and with it N_D3 = 11.
- **O-3. Exact Kähler minimum.** Only the invariant ray a·h + t·(−K_dP2) was searched. The exact unit-stretch minimum of τ_{S∨} over the 6-dimensional invariant cone is not computed; 8 is an upper bound.
- **O-4. Thresholds.** Wilson-line KK thresholds were not computed, and the threshold literature was not re-read; the citations come from 1908.01913.
- **O-5. Variants with k_τ = 0.** A G05 variant in which τ meets the affine node would need non-generic coefficients (an earlier probe found an I₂* enhancement along the **10** curve). It was not constructed.
- **Inputs taken without recomputation.**
  - k_τ = 3 and the group-law checks were computed on explicit rational test points of the generic fibre, not as identities in the function field. The τ|_S argument for k_τ ≠ 0 is symbolic.
  - The bulk-mode counting rule, the Enriques cohomology, Esole–Jefferson–Kang Theorem 1.8, the −1/16 M2 charge of a C⁴/ℤ₂ point, Morrison–Taylor and hep-th/0009228 are CITED as recalled and were not re-derived.
  - arXiv:1408.6831 was not used.
- **Scope of the verdict.** The OBSTRUCTED verdict covers the G05 construction: the U(1)-restricted Tate SU(5) model on ℙ¹ × dP₂ with a section-exchanging involution. It is not a statement about Wilson-line breaking in F-theory in general, nor about other Enriques GUT surfaces.
- **Regulators.** Nothing here bears on the Paper I and Paper II regulators, and nothing is a check of full gravitational consistency.
