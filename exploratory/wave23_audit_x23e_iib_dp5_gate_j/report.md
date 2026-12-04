# Wave 23 Audit X23E · Gate J for the type IIB dP5 route (Model I of arXiv:2106.11964)

**Verdict: pilot NO-GO.** 23E's fluxed-E3 result and its scoped KILL of the published T-brane dS/Minkowski endpoint are confirmed. The AdS target is **FAIL**, not OPEN. Under 23E's own frozen gate (96276c1), FAIL/FAIL means STOP. **Recommendation (the user decides): scoped KILL of the Model I route.**

- Audited commit: 69abfc49f7ba804c6ef7c3dbcf6ee5e40d7adde4 (design 96276c15c98f8c10edf651588af1f5830b10572e), read through `git show` and a scratch clone only.
- Auditor: claude-opus-5.5 (cross-family to the gpt-6.2-sol author). Local CPU only; about 0.1 core-hours used.

| Definition-of-Done link | Effect of this audit |
|---|---|
| Link 3 · C1 (all moduli stabilized, positive Hessian) | No advance. The only open C1-first route (Model I) fails Gate J on both endpoints for a geometric reason fixed by χ̂ = −56. Link 3 C1 stays OPEN with no live candidate route from this family. |
| Links 1, 2, 4, bonus | Not touched. No Paper I/II regulator is used or equated. |

| Task | Audit verdict | Key numbers |
|---|---|---|
| 1 · fluxed E3 | CONFIRMED; root sum OPEN, with a new named cancellation risk | 24 roots per dP5 (complete), Ext (0,0,0,0) for every map, self-Ext¹ = 0, O(1) and Freed–Witten pass, roots split 8:8:8 onto the 3 even spin structures of C |
| 2a · dS endpoint | scoped KILL **CONFIRMED** | V_s ceilings 0.0085962 / 4.4013 (χ̂) and 0.014736 / 7.5450 (χ); Table 4 replayed at V_s = 3.15–5.97 |
| 2b · AdS target | **FAIL** (23E: OPEN) | g_sτ_s = 0.2801 / 0.3988 at g_s = 0.1; ≤ 0.53 in every scan; unit stretch needs \|χ̂\| ≥ 1100.6 |
| 2 · PFV budget | OPEN, disfavoured | best published ρ = r₁/Q = 2.16×10⁻³ → r₁ ≤ 0.086 at Q ≤ 40; needed r₁ ≥ 0.48 (g_s ≤ 0.3) |
| 3 · solver control | VERIFIED (complete, public, genuinely replayed) | exact PFV data; \|W₀\| = 6.458976×10⁻⁶² (D_τW = 0); anc W_0 reproduced to 7.7×10⁻⁷ by ∂_τW = 0; T_b ∈ Sp(12, ℤ) |
| 4 · hygiene | 23E PASS | pytest 78/0/0/0, 70 handoff-node mutations, 3 Lean theorems (no axioms), 3 Lean mutations; full archive replay byte-identical |
| Pilot | **NO-GO** | none of the three FAILs depends on W₀ or on the period frame |

## Severity tally

The labels grade 23E's findings: VERIFIED_PASS means the claim survives, and CRITICAL, MAJOR or MINOR mark a defect, ranked by its impact on the gate. New auditor findings are A01–A07.

| CRITICAL | MAJOR | MINOR | VERIFIED_PASS | OPEN |
|---|---|---|---|---|
| 1 | 2 | 3 | 9 | 4 |

## Task 1 · fluxed E3 on the dP5 slices

**J00 · VERIFIED_PASS.** design_gate.json is byte-identical between 96276c1 and 69abfc4. Its synthetic PASS/FAIL/OPEN and GO/STOP branches are all reachable. The gate is sound; the defect lies in how it was applied (A01).

**J01 · VERIFIED_PASS.** Smoothness of the generic invariant dP5 slices is inherited from X23C (985ce89), which checked it independently. Here the Picard data are recomputed. The involution σ* = (x·B)A + (x·A)B − x fixes A = h − e₁ and B = 2h − e₂ − … − e₅, has Gram matrix [[0,2],[2,0]], and satisfies A + B = −K_S.

Certified results, exact and also checked in Lean:
- **The odd lattice.** {A, B}^⊥ ≅ D₄(−1), with discriminant 4. On it x² = −(x₂² + … + x₅²), so a root has \|x_i\| ≤ 1. The box [−3,3]⁶ (Python) and [−2,2]⁴ (Lean) therefore both contain every root, and both find exactly **24**.
- **The roots on S.** Every root f has σ*f = −f and f·H = 0. Both O(f) and O(f+K) are acyclic: h⁰ is fixed by the degree against ample H, Riemann–Roch gives χ = 0, and Serre duality gives h².
- **Ext.** Twisting the restricted D7 complex [K_S⁸ → O_S⁸] by O(−f) gives two acyclic terms, so **Ext = (0,0,0,0) for every map**. Unfluxed, it is (0,8,8,0) for every map. Self-Ext¹ = H¹(O_S) = 0, and h⁰(N_S) = h⁰(K_S) = 0.
- **Freed–Witten and O(1).** With F_E3 = H/2 + f, the class F + K/2 = f is integral. Without the H/2 shift it is not. The gauge-invariant flux F − B\|_S = f is σ-odd. The flux cost is e^(−2π/g_s) = 5.16×10⁻²⁸ at g_s = 0.1.

**J02 · OPEN.** The root sum is not settled. A03 below names a concrete cancellation risk.

**A03 · OPEN.** This is a new structural fact with a heuristic consequence.
- **Certified.** Since σ fixes C ∈ \|−K_S\| pointwise, every odd f restricts to Pic⁰(C)[2]. The sequence 0 → O(f+K) → O(f) → O_C(f) → 0 has acyclic outer terms, so H⁰(O_C(f)) = 0 and **f\|_C is nontrivial for all 24 roots**. The kernel lattice (1 − σ*)Pic(S) has index 4 in Λ₋ and contains no root. The roots fall into **3 classes of 8**, both modulo that lattice and modulo the 2Λ₋^∨ pairing, for example {±e₁±e₂, ±e₃±e₄}. Restriction is therefore an isomorphism Λ₋/(1−σ*)Pic → Pic⁰(C)[2] that maps the roots 8:8:8 onto the three nontrivial 2-torsion points, which are the even spin structures of the elliptic curve C.
- **Heuristic, labelled.** If the E3–D7 sector on C contributes like 8 Majorana–Weyl fermions, each class weighs as ϑ_α⁴/η⁴. With GSO-type relative signs, Jacobi's identity ϑ₃⁴ = ϑ₂⁴ + ϑ₄⁴ makes the sum vanish identically. With equal signs the sum is 2ϑ₃⁴ ≠ 0.
- **Exact linear algebra.** In the basis (ϑ₂⁴, ϑ₄⁴), T acts by (α,β) ↦ (β−α, β) and S by (α,β) ↦ (β,α), up to the common −τ² factor. The two T eigenlines (1,0) and (1,2) are both moved by S. So no nonzero combination transforms by a character of SL(2, ℤ).
- **The S and T rules** were verified numerically to 10⁻⁴¹ at τ = 0.3 + 1.1i.
- **Consequence.** If the monodromy of C acts on the three classes through S₃, a nonzero single-valued root sum has to come from somewhere outside these blocks.

## Task 2a · the dS/Minkowski endpoint

**J03 · VERIFIED_PASS.** Junghans' Eq. (3.1) is replayed from its symbols with ξ̂ = \|χ̂\|ζ(3)/(2(2π)³), a = 2π, κ_bbb = 4, κ_sss,eff = 1, (N/2)p_b f_b = 4 and α = 9/8.
- The ceilings are **V_s < 0.0085962** (corrected convention) and **< 4.4013** (source convention, ×N³) for \|χ̂\| = 56.
- For \|χ\| = 96 they are 0.014736 and 7.5450.

**J04 · VERIFIED_PASS.**
- **Table 4 replay.** The potential (5.23)+(5.29), solved for ∇V = 0 and V = 0, reproduces all 10 Table 4 rows. Nine agree to ≤ 0.19%; the tenth is A06.
- **The (5.48) symbolic coefficient.** F_up = c₂/q_φ = 0.182187 from Eq. (5.14). The printed (5.48) expression (1/4π)d^(−1/3) = 0.12883 is low by exactly √2. With it, the g_s = 0.1, χ = −96 row would have 𝒱 = 533.5 instead of 188.6.

**A06 · MINOR.** In Table 4, the row χ = −96, g_s = 0.05 prints W₀/A = 1.05×10⁻¹⁹; the replay gives 1.041×10⁻¹⁹. This is a source rounding slip and changes nothing.

**Scoped KILL confirmed.** Both normalizations cap the string-frame volume at string scale or below. The published Table 4 rows sit at V_s = 3.15–3.66 (χ̂) and 5.36–5.97 (χ), just under the source-convention caps of 4.40 and 7.55: they saturate a string-scale ceiling. The corrected convention moves the caps to 0.0086 and 0.0147.

The kill is scoped to the **published symmetric SO(8) T-brane uplift of Model I (n_b = 1, q_φ = 2), for dS or Minkowski, in both χ conventions.** The Sp(1) variant (F_up = 1.4575, footnote 30) has smaller Minkowski volumes, since 𝒱 ∝ F_up⁻³, but was not replayed.

## Task 2b · the AdS target

**J05 · VERIFIED_PASS.** This is an independent symbolic and 50-digit solve in (ln𝒱, τ₃, τ₄).
- τ_E = **2.80154** (χ̂) and **3.98829** (χ) at g_s = 0.1.
- The Hessian scaled by 𝒱³/W₀² has diagonal 6.62 / 121.79 / 121.79 (χ̂) and 11.25 / 211.41 / 211.41 (χ). The ln𝒱 Schur complements are 0.8147 and 0.9840, and all eigenvalues are positive (minimum 0.777 and 0.938). 23E's numbers are reproduced exactly.
- **Robustness.** With the full potential (5.20)–(5.22) at 𝒱_E = 100–3000, g_sτ_s moves by less than 10⁻³.

**The decisive fact (certified at leading order).** Stationarity gives ζ = 64dτ^(3/2)x(x−1)/(4x−1)² with x = aτ and ζ = ξ/g_s^(3/2). Hence

g_sτ_s = (ξ/(4d))^(2/3) + g_s/(3a) + …,

which depends only on χ̂, not on the fluxes, W₀, g_s or a (Model I (5.36); 2202.04087 Eq. (2.4)).

| | χ̂ = −56 | χ = −96 |
|---|---|---|
| leading g_sτ_s | 0.27463 | 0.39337 |
| g_sτ_s at g_s = 0.1 (exact) | 0.28015 | 0.39883 |
| g_sτ_s over g_s = 0.01–0.5 | 0.275–0.307 | 0.394–0.424 |
| max with unequal A₃/A₄ down to 10⁻⁸ (bound 2^(2/3) × leading) | 0.376 (0.436) | 0.529 (0.624) |
| (−1)-curve area √(g_sτ/2) at g_s = 0.1, in ℓ_s² | 0.374 | 0.447 |
| worldsheet weight e^(−2π·area) | 0.095 | 0.060 |
| χ(S)/24 ÷ g_sτ_s (curvature over tree) | 1.19 | 0.84 |
| g_s·S_E3/2π without flux, τ_str − 1/3 | −0.053 | +0.065 |

- **Unit stretch** (τ_str ≥ 2, the frozen diagnostic) needs ξ ≥ 8/3, that is **\|χ̂\| ≥ 1100.6** for the symmetric pair or ≥ 550.3 for a single cycle. Lean brackets this between 1100 and 1101 from rational bounds on π and ζ(3). Model I is short by a factor of 19.7 (χ̂) or 11.5 (χ).
- **The curvature-induced D3 charge** exceeds the tree action on the χ̂ branch. The sign flips at ξ = 0.18144, which matches Junghans (6.9).
- **More dP cycles make it worse.** Model I Eq. (5.43) gives τ_N ∝ (ζ/(2(N−2)d))^(2/3).

**J06 · MAJOR.** 23E's numbers are right but its grading is not.
- **The inherited-W₀ FAIL is self-inflicted.** Eq. (5.23) is exactly invariant under (W₀, 𝒱) → λ(W₀, 𝒱), so 𝒱 ∝ W₀/A_eff with τ fixed.
  - At the inherited Table 4 ratios the replay gives V_s = 0.22416 (χ̂) and 0.37953 (χ), as 23E found.
  - With W₀ ~ 1, the volume is huge: log₁₀𝒱_E = 24.5 (χ̂, curvature-dressed), giving M_s ≈ 1.4×10⁶ GeV.
  - Small W₀ is therefore a phenomenology requirement (M_s, m_3/2), not a C1 requirement.
- **The parametric stretch failure is decisive.** It holds on the entire leading branch, and 23E itself writes "No parametric improvement". It matches the frozen ads_control FAIL text ("fails the declared parametric stretch diagnostic"), yet 23E reports ads_control as OPEN. The OPEN text ("no complete correction estimates or controlled alternative point") does not fit, because no alternative point exists with a different χ̂.

**J07 · VERIFIED_PASS.** Eq. (5.14) has c₂ ∝ (2n_b − 1), which is nonzero for every integer n_b. In the published D-term plus soft-term truncation the brane moduli stay flat, as Junghans §7 states for dS, Minkowski and AdS alike. This meets the frozen ads_open_sector FAIL text for the claimed truncation. Junghans §8 (non-pullback worldvolume fluxes) is a possible lift outside that truncation.

**J08 · OPEN.** B′ = D₅/2 is **genuine, not a relabelling.** The gauge-invariant hidden-stack flux ℱ = F − B changes from (n_b − ½)D_b + … ≠ 0 to 0, and ℱ is invariant under integral B shifts.
- The E3 restrictions B\|_S = H/2 are unchanged. The tadpole replay gives −χ(D₅)(1/6 + 8/24) = −44 against −48, which **leaves 36 covering units**.
- It **inherits the stretch FAIL**: same CY, same O7, same χ̂, same closed-string Kähler sector.
- It also removes the hidden Stückelberg gauging and leaves the D₂ quiver bookkeeping and the D7 deformations to be redone.
- It is therefore a real open-sector alternative, but it cannot move target b from FAIL.

**A01 · CRITICAL.** 23E's GO recommendation contradicts its own frozen stop rule.
- **Where it comes from.** In 23E's reproduce.py, `"ads_verdict": "OPEN"` is a hard-coded literal. It is not derived from the item grades, which include three FAILs: unit stretch, inherited W₀ and the published hidden-sector Hessian. The recommendation `pilot_gate("FAIL", "OPEN", ...)` then returns GO.
- **What the frozen criteria give.**
  - ads_control is FAIL, because the parametric stretch diagnostic fails.
  - ads_open_sector is FAIL for the claimed truncation (J07).
  - The only alternatives offered are an uncomputed α′ resummation (not a "controlled alternative point") and B′, which inherits the FAIL.
- **The result.** Target b is FAIL. The stop rule reads "If both targets fail, recommend STOP", so **GO is unsupported.**
- **Why 23E's tests missed it.** Its 70 handoff mutations check the file against the same hard-coded logic, so they cannot catch this.

## PFV budget and the pilot

**J09 · OPEN.** 23E states the PFV conditions correctly: an integral odd sublattice of rank 92 with its pairing, p = N⁻¹K in the mirror cone, K·p = 0, and 0 < −M·K ≤ 40 covering units. Reachability is uncertified either way.

**A02 · MAJOR.** This is a labelled estimate, not a no-go. It inverts 23E's "weak evidence for reachability".
- **Why ρ is the right quantity.** For a PFV, r₁ = q₁·p and Q = −M·K are both linear in K and scale as 1/μ and μ under M → μM. So ρ = r₁/Q is a property of the flux direction and is largest for primitive M. This scaling is checked exactly.
- **Comparators, with Q recomputed from the printed vectors:**

| source | r₁ | Q (covering) | ρ |
|---|---|---|---|
| 2107.09064 §6.1 main (exact) | 7/29 | 112 | 2.16×10⁻³ |
| 2107.09064 §6.1 second (exact) | 17/140 | 85 | 1.43×10⁻³ |
| 1912.10047 | 3/10 | 248 | 1.21×10⁻³ |
| 2201.10581 Eq. (3.3) | 19/60 | 970 | 3.3×10⁻⁴ |

- **What the best ρ allows.** At Q ≤ 40, r₁ ≤ 0.086 (0.078 at 36). At g_s = 0.1 that gives \|W₀\| ~ 10^(−2.35) for unit amplitude, which is 21.6–33.6 decades short of the brief's −24 to −36 window.
- **What the AdS branch needs.** A moderate V_s = 100 needs r₁ ≈ 0.77–1.22 at g_s = 0.1, depending on χ and the curvature dressing, and **r₁ ≥ 0.476 anywhere with g_s ≤ 0.3**. That means ρ must be **5.5× (most favourable) to 15× (the brief's window)** above every published comparator.
- **Two further checks.**
  - A KKLT variant would need r₁ ≈ τ_str + 2/3 ≥ 2.67 for unit stretch.
  - Denef–Douglas counting does not apply: L/K = 20/92.
- **Most important.** None of this touches the decisive FAIL, which is independent of W₀.

**J10 · VERIFIED_PASS.** The control is complete, public and genuinely replayed.
- **Exact checks.** The printed κ of Eq. (6.5) gives p = (7/58, 15/58, 101/116, 151/58, −13/116), K·p = 0, −M·K = 112 (4 mobile D3) and e^(K₀) = 1170672/12843563, all matching the print. The flux shifts c·M/24 = 10 and a·M = (12, 8, 0, 0, 4) are integral. Lean checks N(116p) = 116K.
- **Ancillary data.** The anc data (1009 GV rows) satisfy the GLSM relations. The basis (D̃₁…D̃₅) is integral, since det(v₆…v₉) = 1. The leading pair (7/29, 1/4) comes out of the data, and p > 0 on every listed curve.
- **Numerical solve.** A one-field solve with all rows gives \|W₀\| = 6.458976×10⁻⁶² and g_s = 0.01112026 for D_τW = 0. This agrees with 23E's six-F-term value to 1×10⁻⁷.

**A05 · MINOR.** W_0.dat (6.45964×10⁻⁶²) and g_s.dat (0.0111191) equal the **∂_τW = 0** solve to 7.7×10⁻⁷ and to all printed digits. The 1.03×10⁻⁴ offset 23E attributes to the "KKLT g_s" is in fact the Kähler-derivative convention that the paper states.

**A04 · MINOR.** The second §6.1 vacuum has −M·K = **85**. The paper prints −½M·K = 83/2, which contradicts its own "17 mobile D3 and a half" (60 − 85/2 = 35/2). 23E copied 83, an erratum-4 slip; it does not change ρ ordering.

**A07 · VERIFIED_PASS.** Integral monodromy of the control frame was checked exactly. With F_poly of Eq. (2.5) (a_ab = κ_aab/2 for a ≥ b, c̃_a/24) and Π = (F₀, F_a, 1, z^a), each shift z^b → z^b + 1 acts as T_b ∈ Sp(12, ℤ) for b = 1…5, with maximum entry 89. This takes about 1 CPU-second.

**Pilot cost estimate (task 3).** For Model I the computation is cheap: under 1 core-hour once the data exist. The data are the bottleneck:
- a Batyrev–Borisov mirror of the codimension-2 CICY (h²¹ = 52);
- the orientifold-odd sublattice (h²¹₋ = 45, h²¹₊ = 7) and its possibly non-unimodular pairing;
- κ̃ and c̃ on that sector, and GV invariants.

PALP, CYTools and cohomCalg are not installed, and CYTools' GV engine targets toric hypersurfaces. Engineering risk is high.

The value of information for C1 is close to zero. The pilot can only supply a frame for small-W₀ PFVs. Small W₀ is not needed for C1, and no frame changes χ̂.

**J11 · VERIFIED_PASS.** Housekeeping checks out.
- 23E committed 15 files, all inside its folder; the largest is 25 KB. No ancillary data, PDFs or tar files are committed.
- C4 tiers A and B are reported OPEN. The caps (8 and 32 core-hours) are stated.

## Task 4 · hygiene of 23E (replayed)

- **Clone.** A scratch clone at 69abfc4 has no files outside the folder, and design_gate.json is unchanged.
- **pytest** (`-p no:cacheprovider -W error -v`): 78 passed, 0 failed, 0 skipped, 0 warnings. That includes 70 handoff mutations, one per node, which cover all 58 leaves.
- **Lean.** GateJ.lean has 3 theorems with no axioms, and its 3 mutations fail with "is false" and sorryAx.
- **Archive replay.** 23E's `--control-archive` replay reproduces its committed outputs byte for byte; git status is clean afterwards.
- **No quarantined ancestry.** The commit does not descend from c3c4dca, a0a5f68 or 417c8be.

## Route recommendation (recommend, do not decide)

**Recommend a scoped KILL** of Model I of 2106.11964 as a C1 route: its CY, its O7 locus with χ̂ = −56, LVS with dP5 E3 terms for either published hidden stack, and the KKLT variant, which the same slope estimate disfavours.

This is the second independent strike in the sub-family. The first was the control bound on the dS endpoint; the second is the W₀-independent sub-stringy small cycles on the AdS endpoint.

If the user prefers HOLD, the only honest reopen conditions are these:
1. an α′-complete treatment of E3 actions and dP5 curves at string-frame τ ≈ 0.3;
2. a different geometry with \|χ̂\| ≥ 550 per small cycle (1100.6 for a symmetric pair);
3. for J07 only, a non-pullback worldvolume-flux superpotential lifting the brane moduli.

None of these can be computed within Model I today.

## Certified versus numerical

**Certified** (exact integers or Fractions, or Lean):
- the 24 roots, the 8:8:8 classes and the index-4 kernel;
- the Ext and Freed–Witten parity checks;
- the unit-stretch threshold bracket \|χ̂\| ∈ (1100, 1101] (given π and ζ(3) brackets);
- the 2107.09064 PFV data, the 85 versus 83 charge and the Sp(12, ℤ) monodromy;
- the scaling symmetry 𝒱 ∝ W₀;
- the gauge-invariant ℱ argument for B′.

**Numerical** (50-digit Newton, sympy derivatives):
- the Table 4 replay;
- AdS τ, the Hessian and the scans;
- the full-potential robustness check;
- the one-field control solve;
- the theta identities.

**Estimate**: the ρ transfer to Model I (A02). **Heuristic**: the root-sum cancellation mechanism (A03).

**Lean coverage** (GateJAudit.lean, pure Init, 8 theorems, 0 warnings, 0 sorry, no native_decide, axioms within {propext, Classical.choice, Quot.sound}):
- the D₄ root count (24), the 8:8:8 classes and the empty trivial class;
- σ-oddness, H-degree 0 and χ(f) = χ(f+K) = 0 for every root lifted to Pic(S);
- the norm bound used for completeness;
- the unit-stretch threshold brackets (given decimal bounds on π and ζ(3));
- N(116p) = 116K, K·p = 0 and −M·K = 112 for the main §6.1 vacuum, and the same with −M·K = 85 for the second.

Six live mutations each break compilation with "is false": 23, a nonempty trivial class, χ = 2, 1101, κ₁₁₃ = 17, and the printed 83. κ₁₁₁ was rejected as a mutation target because M¹ = 0 makes it dead. Lean does not cover any cohomology beyond Riemann–Roch arithmetic, the potential, or numerics.

## Honest Open Limits

- **Leading order only.** The AdS small-cycle size is computed from the leading LVS potential and the full (5.20)–(5.22) form. Loop corrections, log-loop corrections and higher F⁴ terms are not included. If an α′-complete treatment showed sub-stringy dP5 cycles are controlled, the FAIL would become OPEN. Nothing here proves that cannot happen.
- **The unit-stretch threshold is the frozen diagnostic, not a theorem.** Two convention-independent signals support it: curvature term ≥ tree term, and worldsheet weights of 6–10% per (−1)-curve. The area units follow ℓ_s = 2π√α'.
- **A03 is heuristic.** That each class contributes ϑ_α⁴/η⁴ and that the monodromy acts as S₃ are physics assumptions, not computations. The root sum remains OPEN.
- **A02 is an estimate.** It transfers ρ from other geometries. Model I's mirror κ̃ on the odd sublattice could in principle allow a larger ρ; no certified bound is given.
- **Inherited and unreplayed inputs.**
  - J01's smoothness and the restricted complex come from X23C, not recomputed here.
  - The comparator r₁ values for 1912.10047 and 2201.10581 are as printed; only their Q is recomputed.
  - The Sp(1) uplift variant and the D₂ quiver after B′ were not replayed.
- **The bulk axion.** In the published model the bulk axion is listed with mass ~M_P e^(−𝒱^(2/3)) (Table 5). Whether an exponentially light axion counts as "stabilized" for C1 is a definition question this audit does not settle.
- **Possible misprint in Eq. (5.22).** The printed cross-term phase in (5.22) looks inconsistent with (5.24), so it was evaluated with cosine +1 (decisions D07). It is 1/𝒱-suppressed.
