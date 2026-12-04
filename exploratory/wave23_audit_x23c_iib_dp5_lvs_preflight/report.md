# Audit X23C: independent cross-family audit of Track 23C (IIB dP5 LVS pre-flight, Cicoli et al. Model I)

- Auditor: claude-opus-5.5. Audited work: gpt-6.2-sol, Track 23C, commit `9d647f0214d6e46dbe0d868229cd668ea4af1c53`, read only through `git archive`.
- Branch `research/wave23-audit-x23c-iib-dp5-lvs-preflight-2026-12-04` from `main` `35f67a9`. Brief sha256 `1a1e3144…d48e`.
- Spend: local CPU about 0.3 core-hours (cap 8); `$0` remote; no push, no PR.
- Every number below is produced by `reproduce.py` (about 1 core-minute; the dP6 solver needs `--gv` or `--fetch`). A rerun reproduced every output file byte for byte.

## Verdict

**HOLD**, with these parts:
- The geometry, orientifold, tadpole and Freed–Witten inputs are **CONFIRMED**.
- The E3 obstruction is **CONFIRMED, scoped to the unfluxed O(1) E3**. It holds for every holomorphic D7 VEV. However, an exact fluxed E3 witness removes it.
- The dP6 solver is **NOT REPRODUCED**. The cause lies in the source, not in a 23C convention error.
- The 6 core-hour mass-matrix computation is **NO-GO**. Its outcome is forced, and the replacement witness is already executed here at under 0.01 core-hours.
- The T-brane dS endpoint of Model I is a **scoped KILL recommendation** unless Gate J rebuts arXiv:2609.35985. That paper analyses this exact model.

Severity tally over F01–F10 and the audit's new findings A01–A10 (findings.tsv): **0 CRITICAL / 5 MAJOR / 4 MINOR / 6 VERIFIED_PASS / 5 OPEN**.

| Task | Verdict | Key numbers |
|---|---|---|
| 1 Geometry and orientifold | CONFIRMED | (h11,h21) = (4,52), χ = −96, κ_iii = 4, c2·J = (40,4,4,4), O7 χ = 88, O3 = 0, h11± = (4,0), h21± = (7,45), dim H3− = 92 |
| 2 Tadpole and Freed–Witten | CONFIRMED | −48 + 8 = −40 covering, so N_flux + N_D3 = 40 covering (20 quotient); the source's 40 is covering; all lifts integral |
| 3 E3 obstruction | CONFIRMED (scoped) | Unfluxed: Ext = (0,8,8,0) on D3 and D4 for every map. Fluxed by any of 24 odd roots: Ext = 0 |
| 3 6 core-hour computation | NO-GO | Rank 0 is forced for every holomorphic VEV; replacement executed in < 0.01 core-h |
| 4 dP6 solver | NOT REPRODUCED | 23C's frame reproduced exactly (max\|F\| = 522.78); best of 72 variants is 42.71; 6 source issues |
| 5 Cost and anti-drift | HOLD; gated order | 80–200 core-h is ungrounded; proposed cap 42 core-h behind Gate J; no Modal candidate |
| 6 Hygiene | PASS with 3 MINOR | 23C reruns clean (67 pytest, 5 Lean theorems, 3 mutations, 47/47 handoff mutations); GV file licence; stored-JSON Lean test |

## Certified versus numerical

**Certified** (exact rational or integer arithmetic, exact cohomology, Lean-checked where marked):
- Probes 1–2:
  - toric fan, intersection ring, c2, χ, Hodge numbers;
  - divisor cohomology, the orientifold fixed locus and h±;
  - complex-level D3 charges and Freed–Witten integrality.
- Probe 3:
  - every Ext dimension;
  - the trivial curve bundles;
  - the D7 deformation analysis;
  - the 24-root odd lattice;
  - h^0(T_S(1)) = 10, via a full mod-p rank.
- Lean (`lean/AuditX23C.lean`, 7 theorems):
  - the topology arithmetic and Lefschetz split;
  - the SO(8) and Sp(1) tadpole closed forms and the visible sum;
  - the Ext dimensions from the cohomology table;
  - the root count and Gram determinant.

**Numerical** (floating point or literature formulas):
- the dP6 solver control and the GV diagnostics;
- the LVS replays;
- the Junghans bound evaluation;
- the instanton-action and suppression numbers;
- the small-W0 enumeration heuristic.

**Literature-conditional:**
- The extra action 1/g_s of a fluxed E3, normalized as in 2609.35985 Eq. (6.9) and 1105.3193 Eq. (17).
- The control bound of 2609.35985 Eq. (3.1).

## Probe 1: geometry, rebuilt independently (F01–F03, F10)

The code is `toric_core.py` and `geometry_audit.py`, with output `outputs/geometry_audit.json`. The fan comes from the Table 3 GLSM charges and the SR ideal by Gale duality: 20 unimodular cones, 50 two-sided walls, degree 1. The CY is the complete intersection of two sections of L = (4,2,2,2) = 2D5.

- **Intersection ring.** In the basis (D_b = D1+D2+D3+D4, D2, D3, D4), κ_bbb = κ_222 = κ_333 = κ_444 = 4 and all others vanish.
  - c2·J = (40,4,4,4), so c2 = 10D_b² + D2² + D3² + D4², and χ = −96.
  - D_i³ = (−8,4,4,4,20,20,−4,−4,−4) and c2·D_i = (28,4,4,4,68,68,32,32,32).
- **Hodge numbers.** Toric line-bundle cohomology (exact lattice counts) and Koszul give h^0(O_X(L)) = 38 and Σ h^0(O_X(D_i)) = 28. Then h21 = 2·38 + 4 − 28 = 52 and h11 = 52 − 48 = 4.
  - **Who is right:** the source prints (52, 4) in the order (h21, h11), and 23C reads it correctly.
  - The divisor types match the source: NdP17, dP5×3, SD1×2, SD2×3.
- **Orientifold** x5 ↦ −x5:
  - L's vertex monomials are even in x5, and a generic invariant member exists (32 invariant monomials).
  - All 9 candidate fixed strata off D5 are empty: each equation restricts to a single monomial.
  - So O3 = 0 and the O7 is D5 with χ = 88 (D5³ = 20, c2·D5 = 68).
  - Lefschetz with σ* = +1 on H^{1,1} gives h11± = (4,0), h21± = (7,45) and dim H3− = 92.
  - The slices D2, D3, D4 are smooth (2,2) complete intersections in P⁴, that is dP5, and each fixed curve is a smooth quartic.
- **Swiss cheese (F03).** The diagonal κ gives V = (τ_b^{3/2} − τ_2^{3/2} − τ_3^{3/2} − τ_4^{3/2})/(3√2).
  - The character (2,2,1,1) is nef with restriction degrees (0,1,1) on (D2, D3, D4), so it contracts D2 to a point.
  - Note: it also vanishes on two further ambient Mori generators, (−1,0,1,1) and (1,0,−2,0). Whether those classes carry curves of X is not decided here.
- **Kähler chamber (note).** This chamber's ambient nef cone is a proper subcone of the printed Kähler cone, which the source's footnote says is a union over triangulations. The source sample point t = (3,−1,−1,−1) lies outside this chamber, while the character (5,4,2,4) is ample. 23C and this audit both certify one chamber only (F10 OPEN).

F01, F02 and F03 are **VERIFIED_PASS**.

## Probe 2: tadpole and Freed–Witten (F04, F05)

The code is `charges_audit.py` and the closed forms are in Lean.

- **Charge computation.** Γ_D7 = e^{−B}(ch cod − ch dom)(1 + c2/24) is applied to the Eq. (4.26) tachyon complexes, plus Γ_O7, with a brane-by-brane cross-check. The D7 and D5 charges cancel.
- **SO(8) closed form.** Q_D3 = −(48 + 16n2 − 16n2² − 16n3² − 16n4²) for n_b ∈ {0,1}. This gives −48 at (1,0,0,0), (0,0,0,0) and (1,1,0,0), −16 at n2 = 2 or −1, and −32 at n3 = 1.
- **Visible sector.** Eq. (2.13) with the App. C.2 multiplicities (12, 8, 13, 7, 12, 8, 7, 13) gives rank 0, c1 = H − 5E1 − E2 − E3 + 5E4 − E5 with K·c1 = 0, and ch2 = +8.
- **Normalization.** The net is −40 covering, so N_flux + N_D3 = 40 in covering units (20 in the quotient). The source's 40 is covering: it adds the visible +8 to its covering −48.
- **Sp(1) branch** (Eq. 4.39): −(144 + 32m_b² − 16m2²) gives −176, −272, −160 and −208, so the covering room is 184, 280, 168 and 216.
- **Freed–Witten.** B = (D_b − D3 − D4)/2.
  - Every D7 lift (n_b − 1)D_b + n2D2 and its image −n_bD_b + (1 − n2)D2 is integral.
  - On D3 and D4, B|_S = H/2, so F + c1/2 is integral for F = B and for F = B + f with any integral odd f.

F04 and F05 are **VERIFIED_PASS**.

## Probe 3: the E3 obstruction, the MAIN probe (F06, A01, A02, A04)

The code is `e3_ext_audit.py`.

### Unfluxed E3: the obstruction is real

- **Ext formula.** RHom(i_*O_S, G) = RΓ(S, Li*G ⊗ O_S(S))[−1] for the two-term complex G = [dom → cod] of Eq. (4.26).
- **Restriction.** On S = D3 (D4 is symmetric), the restricted complex is [K_S⁸ → O_S⁸]:
  - h(source) = (0,0,8) and h(target) = (8,0,0);
  - no degree q has both h^q nonzero;
  - so every differential of the hypercohomology spectral sequence vanishes, whatever the map.
- **Ext** = (0, 8, 8, 0) on both D3 and D4, **for every holomorphic tachyon map** with this domain and codomain. That includes the T-brane VEV φ_{6+2}, a section of O(D_b − D3 − D4)|_{D5} with h^0 = 2 (sections x9 and x1x2). (Lean `extChecks`.)
- **The Pic⁰ class is exactly trivial.** The relevant curve bundles are trivialized by monomials that do not vanish on S:
  - on D3: x2x8 and x2x4x8²;
  - on D4: x2x7 and x2x3x7².

  Footnote 21's argument ("a generic degree zero bundle on T² has no sections") therefore does not apply to the stated configuration. Its own cited mechanism is Katz–Sharpe, hep-th/0208104v4 (zero modes = Ext groups), which this computation uses directly.
- **Orientifold.** The covering 8 + 8 pair into 8 physical charged modes forming 4 ⊕ 4̄ of U(4). They are vector-like (index 0), so the E3 is neutral but still cannot contribute to W alone. 1105.3193v2 states exactly this caveat: "vector-like charged zero modes may still prevent a superpotential contribution, but this must be analysed in concrete examples".

### A01: the 6 core-hour mass matrix is forced to rank 0 (MAJOR, NO-GO)

Every holomorphic VEV of a D7 field is a first-order deformation of G, so it is a class in Ext¹(G,G).

- **Only map deformations exist.** All h¹(End dom), h¹(End cod) and h²(Hom(cod, dom)) vanish on X, and no H¹-type D7–D7 class exists. So Ext¹(G,G) consists only of deformations of the tachyon map Hom(dom, cod), and every H⁰ class is an ambient tachyon entry.
- **The mass term is identically zero.** The charged modes in Ext¹(O_S, G) come from the codomain. A map deformation composes them through G → dom[1] → cod[1], which is zero on the codomain part. So the quadratic coupling λ̄Φλ vanishes identically. By map-independence the dimension stays (8,8) along the whole family, so higher orders vanish too.
- **Conclusion.** The rank of 23C's proposed mass matrix is 0 for every allowed holomorphic VEV. 23C's own success alternative, "an exact missing-rank witness", is the statement above.
- **Recommendation: NO-GO as specified.** The computation as described would spend 6 core-hours to rediscover a forced answer. Non-holomorphic or bulk-flux lifting lies outside its scope (A09).

### A02: exact counter-witness, odd-flux O(1) E3 (MAJOR against the unscoped FAIL)

- **The lattice.** Each dP5 slice S is a double cover of a rank-4 quadric P¹×P¹ under σ, with invariant classes:
  - A = h − e1 and B = 2h − e2 − … − e5;
  - A·B = 2 and A + B = −K;
  - Lefschetz on S gives h²± = (2,4).
- **The odd lattice** is {A,B}^⊥ ≅ D4(−1). Its 24 roots f satisfy f² = −2, f·K = 0 and σ*f = −f. They lie in [−1,1]⁶; this box is complete because f·K = 0 and Cauchy–Schwarz force |a| ≤ 1 and |c_i| ≤ 1. The Gram determinant is 4, and ⟨A,B⟩ is saturated. (Lean `oddLatticeChecks`.)
- **Properties of the fluxed E3** (S, f), for each of the 24 roots on both D3 and D4:
  - O(1)-invariant: the image of (S, f) is (S, −σ*f) = (S, f), and only odd flux is allowed for O(1), as in 1105.3193v2.
  - BPS for every Kähler class: f·H = 0.
  - Freed–Witten integral.
  - Rigid: ext¹ = 0.
  - h(O_S(f)) = 0 and h⁰(O_C(f)) = 0: the flux restricts to a **non-trivial** point of Pic⁰ of the elliptic curve C = S ∩ D5. This is exactly footnote 21's mechanism, realized by odd flux rather than by the stated background.
  - **Ext(i_*O_S(f), G) = 0 in all degrees**, for every tachyon map: no charged modes at all, chiral or vector-like.
- **Cost.** The extra action is −½∫f²/g_s = 1/g_s in S/(2π) (literature-conditional normalization). That is a factor e^{−2π/g_s}: 3.9×10⁻¹⁰ at g_s = 0.29 and 5.2×10⁻²⁸ at g_s = 0.1.
- **Scope.** 23C's handoff field `E3.verdict = FAIL` must read "FAIL for the unfluxed E3". The holomorphic charged-mode obstruction to W_np is removed.

### A04 / X22E A16(c): the Sp(1) branch makes the E3 question worse (MAJOR)

With B = 0, the rank-2 E3 of Eq. (4.14), E = Ω_S, meets the D7 complex restricted to S as [O(−3H)² → O(H)²]:

- **Cohomology:** h^0(T_S(1)) = 10 and h^1 = 0, certified (P⁴ normal sequence with a full mod-p rank of 50).
- **Ext = (0, 20, 20, 0)** for any map, on both slices.
- **Intersection curve:** C' ∈ |4H| has genus 25.
- **Neutral moduli:** ext¹(E,E) ≥ 25 before projection, since χ(End T_S) = −24.
- **Escape condition:** an invariant E escapes the robust bound only if ch2(E) ≤ −16.

The 4–6× tadpole room therefore comes with 20 charged pairs per instanton instead of 8. Demote Sp(1) to the last step or drop it.

## Probe 4: the dP6 solver control (F07, F08, A06)

The code is `solver_control.py`, with the GV file fetched by `fetch_sources.py` and not committed.

- **Reproduced (F07):**
  - flux D3 charge Q = 18;
  - the leading LVS estimates from the published g_s = 0.29 and |W0| = 126.5 (ζ = 0.31984, τ_s = 2.41906, V·A = 2.55057×10⁷).
- **Not reproduced (F08):**
  - 23C's baseline frame (gradient K_ij, W sign −1, order (0,1,4)) is reproduced exactly: W = −72.613 − 59.185i and max|F| = 522.78.
  - Over 72 frame, sign and ordering variants at the published point, the minimum is max|F| = 42.71, and the closest W is 13.68 from W0.
  - τ from Eq. (4.3) gives max|F| = 1483.
  - A 12-variant × 40-start multistart (seed 11) converges 117 times to 29 distinct roots, 36 of them physical. None matches within 5%; the closest is g_s = 0.1476, |W| = 21.58.
- **Cause: the source, not 23C.** Six issues (`solver_control.json` `source_issues`):
  1. F_i uses a nonsymmetric K_ij, which is not ∂F/∂u^i.
  2. The appendix flux superpotential has the opposite relative sign to Eq. (2.9).
  3. A commented author note in the TeX flags that sign.
  4. The GV sum omits (2πi)⁻³.
  5. C_0 is printed with 1/6! instead of 1/3!.
  6. K_ij is shifted by 8 for the conifold period.
- **A06 (MINOR).** The printed instanton ratios (0.014 / 0.0257) favour the (2πi)⁻³ normalization (0.0119 / 0.0208) over 23C's literal variant (0.748 / 1.306). 23C's 743.49 residual uses the disfavoured one.
- **Consequence.** No validated period solver exists for the follow-up. Step 3 below requires either a documented correction of the source or an independent integral frame.

## Probe 5: cost and anti-drift (F09, A03, A08); X22E A16; A19

- **A03 (MAJOR): the published dS endpoint is outside control.** arXiv:2609.35985v1 (Junghans, verified via alphaXiv) treats this Model I in §6, with χ̂ = −56, r_b = 2, κ = 4 and two effective small cycles (κ_sss = 1).
  - Its bound is V_s < 0.00860 with the corrected T-brane uplift (factor N) and V_s < 4.40 with the source's uplift normalization. It notes the latter "is consistent with the Einstein-frame volumes listed in [Table 4]".
  - This audit's replay of Eq. (3.1) reproduces both numbers, and gives 0.0147 / 7.55 with the full |χ| = 96.
  - Table 4 string-frame volumes are V_s = g_s^{3/2} V = 3.15–5.96, at the string scale.
  - The curvature-corrected bare E3 action τ_s − χ(dP5)/(24g_s) is negative on every χ_eff row (−0.103 at g_s = 0.1). With odd flux it is positive (+9.90 at g_s = 0.1).
  - §7 adds that a T-brane vacuum leaves 2·dim H²₊(D_T, L⁻²) − 1 real brane moduli unstabilized under the scenario's assumptions, **for dS, Minkowski and AdS alike**. For Model I this space contains h^0(D5, O(D_b − D3 − D4)) = 2 sections per entry of the 6; the projected count is OPEN.
  - 23C does not cite this paper. The dS endpoint is therefore not a controlled C1 target as published.
- **A08 (MINOR) and X22E A16(a): small W0.** Table 4 needs |W0|/|A| = 3.6×10⁻⁶ (χ_eff) to 2.9×10⁻⁹ (χ_full) at g_s = 0.1, with V = 116–189.
  - With the odd-flux E3 as the only clean W_np, the target becomes log10(|W0|/|A|) = −32.7 to −35.8 at g_s = 0.1.
  - A random [−2,2] flux enumeration cut at 10⁵ expects about 1.3×10⁻⁶ hits for the bare target (|W|_typ = 1) and about 10⁻⁶⁰ for the odd-flux target.
  - It cannot certify a STOP. Agree with X22E: only a perturbatively-flat-vacuum (PFV) search on an integral period frame is meaningful.
  - The 80–200 core-hour estimate presupposes an integral frame for the 45 h21− moduli that does not exist yet, so it is not grounded.
- **X22E A16(b), the E3 zero modes:** settled at the holomorphic level (Probe 3).
- **X22E A16(c), Sp(1):** it changes the E3 question, for the worse (A04).
- **X22E A16(d), two-loop unification of the left-right quiver:** OPEN, untouched (C4).
- **A19, dark radiation.** LVS reheating by the volume modulus gives ΔN_eff = (3.12–3.48)κ with κ = (1 + 9n_a/16)/(n_H Z²) (arXiv:1208.3562v2). That is 1.56–1.74 for one shift-symmetric Higgs pair (Z = 1). This becomes a Link 4 channel only once Model I's Higgs sector and Giudice–Masiero coupling Z are derived. It is conditional and not computed here.
- **Proposed order and STOP rule** (X22E A16(e); `wave24_handoff.json` `next`). Each step needs its own authorization.
  1. **DONE: E3–D7 zero modes** (this audit). Remaining analytic item: the one-loop prefactors of the 24-root sum.
  2. **Gate J** (≤ 2 core-h, mostly analytic). Choose the C1 target.
     - For dS or Minkowski: STOP unless the 2609.35985 bound is rebutted for Model I.
     - For AdS LVS (C1 asks for a positive Hessian, not dS): show that the T-brane brane moduli of 2609.35985 §7 are stabilized, or that the T-brane D-term sector can be avoided.
  3. **Integral period pilot** (≤ 8 core-h). Build an integral symplectic frame on the invariant locus, validated on 1312.0014 Table 2 or on a documented source correction. STOP if no frame is found in 8 core-h.
  4. **PFV small-W0 search** (≤ 32 core-h, own authorization). Target |W0|/|A| scaled by e^{−2π/g_s}. STOP if there is no perturbatively flat vacuum with covering N_flux ≤ 40 and g_s ≤ 0.3. Never substitute a random enumeration.
  5. **Sp(1)** last or dropped.

  The cap is 42 core-h, against 23C's 80–200.
- **70/30.** Steps 3–4 are positive construction on Link 3 C1, which is the ~70% side. This audit and Gate J are audit and obstruction work. Gating 40 core-hours behind a ≤ 2 core-hour analytic gate keeps the obstruction share small. No certified structural strike against the sub-family is recorded here: the unfluxed-E3 obstruction is scoped and bypassed, and the control bound is literature-numerical.
- **Modal.** No candidate. Every step is exact algebra or CPU-parallel period and flux work with no GPU kernel. Spec only, nothing launched.

## Probe 6: hygiene (A05, A07)

`rerun_23c.py` reruns 23C from a `git archive` of its commit:
- pytest gives 67 passed, exit 0;
- its 47 handoff field paths are all mutated, and all 47 mutation tests pass;
- its 5 Lean theorems and 3 mutations rerun identically to the committed `lean_validation.json`.

Two MINOR findings:
- **A05.** The committed GV file is an arXiv ancillary file under the non-exclusive licence, with no redistribution grant. It is also whitespace-normalized: sha256 `272fadcb…` against the arXiv original `6f155698…`. Replace it with a fetch script plus a sha256 manifest, as `fetch_sources.py` does here.
- **A07.** 23C's pytest Lean test only reads stored JSON, and its split h0/h1 values are hard-coded.

Erratum 4 (never trust a printed table) is applied throughout: Table 3, Table 4, Eq. (2.13) and 1312.0014 Table 2 were recomputed, never copied.

This audit's own hygiene:
- `tests/test_audit.py` checks strict JSON, the banned token, unique decision rows, report sections and labels, the headline numbers (recomputed live), every handoff leaf (one mutation each) and the live Lean mutations.
- The Lean file has 7 theorems, 0 warnings and 0 sorry; its axioms are ⊆ {propext, Classical.choice, Quot.sound}; 6 mutations are live.
- The Lean file covers: topology from the diagonal κ and c2, the Lefschetz split, the tadpole closed forms, the visible sum and budget, the Ext dimensions from the cohomology table, and the 24 roots with their Gram determinant.
- It does not cover: toric integration, line-bundle cohomology, the mod-p rank, box completeness, or any floating-point statement.

## Core Link moved (erratum 36)

**Link 3, criterion C1** (all moduli stabilized, positive Hessian). The mechanism has three parts:
1. It turns 23C's unscoped E3 FAIL into an exact, scoped statement. The unfluxed E3 is obstructed for every holomorphic D7 VEV.
2. It supplies an exact gauge-neutral, vector-like-free, rigid O(1) instanton on both small dP5 cycles: 24 odd-root fluxes each, with Ext = 0. That restores a holomorphic W_np, the first prerequisite for LVS Kähler stabilization in Model I, at a quantified cost of e^{−2π/g_s}.
3. It identifies the binding blockers as control (2609.35985) and brane-moduli stabilization, not zero modes, and orders the follow-up so that a ≤ 2 core-h gate decides before any period or flux compute.

Link 4 is touched only conditionally (A19).

## Honest Open Limits

- **Fluxed-E3 action.** The normalization 1/g_s is literature-conditional (DBI convention), and the one-loop prefactors of the 24 equal-action root contributions are not computed. A cancellation in the sum (a theta-function zero) is not excluded. With h11−(X) = 0 there are no G_a moduli to tune it.
- **Holomorphic scope.** The NO-GO for the mass matrix and the unfluxed obstruction are statements about holomorphic (F-term) couplings. Lifting of the vector-like pair by bulk G3 flux, D-terms or other non-holomorphic effects is not addressed.
- **Sp(1).** Only E = Ω_S was computed. Other invariant bundles with ch2 ≤ −16 and the orientifold projection of the ≥ 25 neutral moduli are open.
- **Junghans bound.** It is replayed with the paper's own formula and Model I data. This audit does not re-derive the T-brane uplift term (factor N) or check the paper's warping proxy. The brane-moduli count of its §7 for Model I is open.
- **Solver.** It is not reproduced. The six source issues are identified, but no corrected frame is shown to reproduce Table 2. The cause is attributed to the source by elimination over 72 variants and 480 starts, not by a proof.
- **Chamber.** Geometry is certified in one toric chamber, as was 23C's. Other triangulations of the printed Kähler cone are unchecked, and so are the curves of X behind the two extra zero classes of (2,2,1,1).
- **Hodge numbers.** h21 = 52 uses the standard CICY Euler-sequence formula with exact toric cohomology inputs. No independent Hodge-diamond computation, such as a resolution or a Groebner basis, was done.
- **Unaddressed criteria.** C2–C5 for Model I, two-loop unification (A16d) and the dark-radiation channel (A19) are untouched.
- **No proof of consistency.** Nothing here is a proof of full gravitational consistency. Paper I's nonlinear regulator and Paper II's occupation-budget projector are not involved.
