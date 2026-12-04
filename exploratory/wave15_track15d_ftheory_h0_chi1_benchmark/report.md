# Wave 15 Track 15D: F-theory h^0 − χ = 1 benchmark (parallel UV hedge)

**Recommendation: HOLD.** This is a recommendation only; the decision belongs to the user. Track 15D does **not** produce an explicit, globally consistent F-theory benchmark with SU(5) → SM, three generations, no exotics and N_H = 1. What it does provide:

- A validated exact-arithmetic engine for SU(5)×U(1)_X four-folds.
- Certified obstructions (Lean-checked where they are integer statements) that block the U(1)-restricted Tate SU(5)×U(1)_X route on every explicit base examined.
- Conditional phenomenology, a moduli-stabilisation sector and a gravity sector, each labelled with what it depends on.

## 1. What was built

**Model.** The U(1)-restricted global Tate SU(5)×U(1)_X model (a6 = 0), following Grimm–Weigand (arXiv:1006.0226) and Krause–Mayrhofer–Weigand (KMW, arXiv:1109.3454). The matter content is:

| Field | Representation | Locus |
|---|---|---|
| Matter | 10_{−1} | a1 = w = 0 |
| Matter | 5̄_3 | a32 = w = 0 |
| Higgs | 5_2 + c.c. | a1 a43 − a21 a32 = w = 0 |
| Singlets | 1_{−5} | a32 = a43 = 0 |

**Resolution.** The blow-up sequence is (x,y,e0|e1)², (y,e1|e2), (x,e2|e3), (y,e3|e4), (x,y|s). It is computed by exact pushforward intersection theory (`pushforward.py`, Esole–Jefferson–Kang arXiv:1703.00905 plus Aluffi's blow-up Chern class), with `Fraction` arithmetic throughout.

**Symbolic invariants** (`fourfold_invariants.py`, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/fourfold_invariants.json). Here L = c1(B):

- χ(Y4) = 144L³ − 264L²S + 162LS² − 30S³ + 12L·c2
- ∫c2² = 48L³ − 88L²S + 54LS² − 10S³ + 24L·c2
- π_*c2(Y) = 12L
- U(1)_X generator: w_X = 5(s − Z − c1) + 2e1 + 3e2 + 4e3 + 6e4. Its height pairing is b = 50c1 − 30S, which gives KMW's tadpole F²(15S − 25c1). It also satisfies π_*(w_X·s) = 6S − 10c1.

**Validation:**

- *Todd identity.* 3∫c2² − χ = 60 L·c2 = 1440.
- *6D anomaly.* χ(Y3) = −36L² + 46LS − 18S² gives H − V = 273 on P² with S = H.
- *KMW three-generation model, reproduced exactly from their intersection form (4.25)* (file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/kmw_reference.json):
  - χ/24 = 45/2
  - ½G² = 15/2
  - χ(10, 5̄, 5_H) = (−3, −3, 0)
  - 315 singlets
  - their D-term coefficients, up to an overall factor 2 and a label shift.

## 2. Certified obstructions

**(a) Explicit P¹-bundle bases** (`base_geometry.py`, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/candidate_scan.json).

*Scope of the scan:*
- Bases: B = P(O ⊕ O(T)) over P², F0–F3, dP2 and dP3.
- GUT divisors, two families:
  - "graph" surfaces S = ζ + T + σ = Bl_N X, where the hypercharge root e1 − e2 is explicit;
  - ample non-toric S with p_g = 0 and ρ(S) > ρ(B), where a root exists because Lefschetz vanishing cycles have self-intersection −2.
- Tate classes required nef (a generic Tate model).
- Flux requirements: 3-generation flux with F + S/2 integral, ½G·G ≥ 0 (self-duality), and the D-term solvable inside the nef cone (LP).

*Results:*
- 127 geometries; 33 admit 3-generation fluxes.
- **None** satisfies the D3 tadpole, even before adding hypercharge flux. The best case is N_D3 = −86 (F0, T = (1,0), σ = (0,2): χ/24 = 79 against a minimal tadpole of 165).
- Of the 12 LVS-ready bases (shrinkable del Pezzo D_u, ED3 χ(O) = 1), 3 admit 3-generation flux. Their minimal tadpoles are 1200 and 3675 against χ/24 = 93 and 105.

**(b) Hypercharge quantisation** (file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/kmw_reference.json; Lean `five_adic`, `twisting_obstruction`).

The KMW GUT divisor is a dP4. Its restriction lattice has rank 4 and det −2, so a hypercharge root M with M² = −2 provably exists.

For G4 = F∧w_X + (m/5)Σt_i e_i∧M, the necessary integrality conditions are:
- pairings with s·D, s·s, Z·D and e_i·e_j;
- Γ² ∈ Z with Γ = G + c2/2;
- N_D3 ∈ Z.

Searching all U(1)_X fluxes with denominator dividing 50 in a box of 3.2×10³ per free coordinate:

| Hypercharge unit | Outcome |
|---|---|
| m = 0 | Only KMW's own flux survives (N_D3 = 15) |
| m = 1, 2 | **Zero** points have integral N_D3 or Γ². MPW-type "twisting" with U(1)_X fails here. |
| m = 5 (integral S[U(3)×U(2)] class) | ½G_Y² = 30, so N_D3 = 45/2 − 15/2 − 30 = **−15** |

For m = 5, every flux that reaches N_D3 ≥ 0 is non-self-dual. The general 5-adic lemma (5 | 12m² ⇒ 5 | m) excludes m ≢ 0 mod 5 for every U(1)_X flux whose denominator is coprime to 25.

**(c) Gauge thresholds** (`pheno.py`, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/unification_proton.json). This is not a proof but a sign mismatch.

Hypercharge flux on S[U(3)×U(2)] shifts α_a⁻¹ = (2/g_s)(v − ½∫c1(L_a)²). This preserves α1⁻¹ = (3/5)α2⁻¹ + (2/5)α3⁻¹ and gives α2⁻¹ − α3⁻¹ = m²|M²|/(5g_s) > 0. That is 0.4/g_s for m = 1 and 10/g_s for m = 5.

Two-loop MSSM data instead require −0.14 at the scale where the tree relation holds (10^16.14 GeV). **The sign is wrong**, so other thresholds would have to compensate by ≥ 1.3 (m = 1) or ≥ 33 (m = 5).

## 3. N_H = 1 from h^0 − χ = 1 (conditional; `higgs_yukawa.py`, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/matter_and_yukawa.json)

On the KMW dP4, the matter curves are:

| Curve | Genus | Zero modes |
|---|---|---|
| 10 | 2 | degree-4 bundle, h⁰ = 3, h¹ = 0 |
| 5̄ | 21 | degree 23, h⁰ = 3 generically |
| Higgs | 69 | degree 68 = g − 1 |

Three generations force χ(5_H) = 0 (Lean `higgs_vectorlike`). The Higgs count is therefore N_H = h⁰(P_D):

- **Generic point:** N_H = 0.
- **On the theta divisor Θ** (codimension one in Pic^{68}): N_H = 1.
- **Singular locus of Θ:** codimension ≥ 4. This is where N_H ≥ 2.
- **μ:** vanishes exactly on Θ. The μ-problem *is* this tuning.

Triplets are lifted at a generic point of Θ iff τ⁵ ≠ O (for m = 5), because Θ of a ppav has trivial translation stabiliser. A sufficient condition is that Σ_H − 5M is nef; its square is 115 > 0, but nefness is not verified.

No explicit moduli point on Θ is exhibited. The h^{3,1} ≥ 77 complex-structure moduli and the G4 data that fix P_D are not solved.

## 4. Yukawas, proton decay, unification (conditional)

**Yukawas:**
- Up-type: 16 E6 points.
- Down-type: 23 SO(12) points.
- Rank 3 generically, by injectivity of evaluation (Lean `yukawa_rank_three` for the Vandermonde model). The textures are anarchic, so no hierarchy is explained.

**Proton decay:**
- Dimension 4: forbidden by U(1)_X. The operator 10·5̄·5̄ has charge +5.
- Dimension 6: τ(p → e⁺π⁰) = 8.4×10³⁵ yr at M_X = 1.47×10¹⁶ GeV, above Super-K's 2.4×10³⁴ yr. This uses A_R = 2.5 and W0 = 0.131 GeV². The bound requires M_X > 6.0×10¹⁵ GeV.
- Dimension 5: QQQL has U(1)_X charge 0, so it is allowed through triplet KK exchange. **No bound is claimed.**

**Two-loop MSSM unification** (M_SUSY = 1 TeV and tan β = 10 are inputs):
- M_GUT = 1.47×10¹⁶ GeV
- α_GUT⁻¹ = 25.10
- α_s(M_Z) needed for exact unification: 0.1208, against 0.1180 measured
- sin²θ_W predicted: 0.23188, against 0.23121 measured

## 5. Moduli (`moduli_lvs.py`, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/stabilized_moduli_handoff.json)

**Kähler sector (illustrative only).** This is shown on the explicit Swiss cheese Bl_pt P³, with V = (√2/3)(τ_b^{3/2} − τ_s^{3/2}), ED3 on D_s = P², and Sen-limit χ(X3) = −260. The full N = 1 F-term potential is minimised at 60 digits.

At g_s = 0.2 and W0 = 1:

| Quantity | Value |
|---|---|
| V | 4.05×10⁹ |
| τ_s | 3.88 |
| Hessian eigenvalues (in units of \|V_min\|, log τ) | 20.4, 5.6×10⁴ — positive |
| V_min | −1.6×10⁻³¹ M_P⁴ — **AdS** |
| M_s | 4.5×10¹³ GeV |
| m_3/2 | 1.9×10⁸ GeV |

No uplift is constructed or claimed.

**GUT on the big cycle.** Requiring α_GUT⁻¹ = 2τ_GUT = 25.1 forces V = 17.4 and W0 = 5.2×10⁻⁹, with ξ̂/V = 0.41: the α′ expansion is **not controlled**.

**Complex structure and τ:** statistical only.
- h^{3,1} ≥ 77 on KMW.
- Flux budget: 15 units for m = 0, and −15 for m = 5.
- Denef–Douglas estimate: ~10³⁹ vacua.
- P(g_s < 0.3) ≈ 0.29.
- **No explicit G4 flux fixing U and τ is constructed.**

## 6. Gravity (`gravity_cone.py`; file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/wilson_coefficients.json, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/cone_membership.json)

**Wilson coefficients** (8πG = 1, M_gap = 1). Type II/F-theory tree values are (g0, g2, g3) = (2ζ(3), 2ζ(5), 2ζ(3)²), with f0 = 0.

**Why a3 = 0.** a3 = 0 follows **only** from unbroken 4D N = 1 SUSY: the Ward identity, plus exactly vanishing one-loop supertraces over the massive chiral, vector, gravitino and spin-2 multiplets. Photon LIV data are not used (orchestrator erratum). After SUSY breaking, |a3| ≲ 2×10⁻¹¹ at the representative LVS point.

**Attack 1 cone** (MODE_COUPLED, Gate 4 grids, Gate 0 verifier):

| Truncation | Tree point status | Gate 0 dual margin | g0 certified-excluded above | a3 window |
|---|---|---|---|---|
| R = 6 | Solved | −0.171 | 37.2 | \|a3\| < 1.28 |
| R = 8 | AlmostSolved | −0.026 | 36.3 | \|a3\| < 1.32 |

A negative dual margin means no exclusion certificate. Exact raw-fraction infeasibility certificates exist at |a3| = 3. The R = 6 and R = 8 grids differ, so the two windows need not be nested.

**Missing from the gravity sector:**
- KK-graviton exchange (M_KK < M_s in LVS) is not computed.
- The species scale is 5.7×10¹⁶ GeV from the field count (1836 states, including 315 singlets) at the GUT-on-big-cycle point. At the LVS point it is 4.3×10¹³ GeV, dominated by the KK tower.

## 7. Lean (`lean/Track15D.lean`, `lean_mutations.py`, file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15d-ftheory-benchmark-2026-12-02/lean_status.json)

- 18 theorems, pure `Init`, 0 warnings, 0 `sorry`, no `native_decide`.
- Axioms ⊆ {propext, Classical.choice, Quot.sound}.
- All 8 live mutations are rejected: tadpole, quantisation parity, anomaly coefficient, Yukawa rank, Euler characteristic, Todd identity, 5-adic lemma, twisting.

## Honest Open Limits

1. **No explicit benchmark exists here.** Every base examined fails the D3 tadpole once three generations, self-duality, the D-term and hypercharge are imposed. The scan covers only P¹-bundles over toric surfaces in finite boxes, plus the KMW base. Larger toric databases and non-P¹-bundle bases are not scanned.
2. **The quantisation checks are necessary, not sufficient.** They test pairings with products of divisors and Γ² only. H^4(Y4, Z) and the full vertical lattice (including matter-surface classes) are not computed. Fluxes outside {w_X∧F, Σt_i e_i∧M} are not included.
3. **The m = 1 exclusion on KMW is box-limited** (denominators | 50, |F| ≲ 32). The general proof covers only denominators coprime to 25.
4. **N_H = 1 is a codimension-one tuning** with no explicit point on it. The nontriviality of τ⁵ rests on an unverified nefness condition. h^{2,1}(Y4) and the intermediate-Jacobian (Wilson-line) data are not computed.
5. **The LVS illustration uses a different base** (Bl_pt P³) from the GUT reference (KMW). The other Kähler moduli of KMW, its D-term-induced FI terms and its singlet vevs are not stabilised. Complex structure and τ are statistical only. The vacuum is AdS, and no uplift is shown.
6. **The thresholds use a weak-coupling D7 DBI formula** with g_s as an input. KK and heavy-string thresholds are not computed. The SUSY scale is an input, not derived from m_3/2.
7. **Dimension-5 proton decay is not bounded.** It depends on uncomputed triplet couplings and soft masses.
8. **The gravity cone is a finite-truncation test**, not a proof of consistency. KK exchange is missing from the Wilson coefficients. Paper I and Paper II nonlinear regulators are not used or equated.

## Wave 16 handoffs

| Consumer | File | Use |
|---|---|---|
| Track 15B / gravity gates | wilson_coefficients.json, cone_membership.json | (g0, g2, g3, a3 = 0, f0 = 0), the a3 window and the g0 threshold |
| Moduli and cosmology | stabilized_moduli_handoff.json | Illustrative AdS LVS point; the GUT-on-big-cycle control failure |
| Base-search track | candidate_scan.json, kmw_reference.json, fourfold_invariants.json | χ/tadpole/quantisation formulas and filters for a larger base search: need χ/24 ≥ 30 + U(1)_X tadpole and a non-toric GUT divisor |
| Unification and proton | unification_proton.json | Two-loop data and the threshold sign mismatch |
| Cross-audit (gpt-6.2-sol) | all of the above plus test_wave15_track15d.py | Full reproduction |

## Reproduction

All commands run from this folder with `OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1`. The run time follows each command.

1. `python3 fourfold_invariants.py` — 2 s
2. `python3 kmw_reference.py` — 5 s
3. `python3 base_geometry.py` — 30 s
4. `python3 higgs_yukawa.py`
5. `python3 pheno.py` — 3 s
6. `python3 moduli_lvs.py` — about 4 min
7. `python3 gravity_cone.py` — about 5 min
8. `python3 make_figures.py`
9. `python3 lean_mutations.py` — 1 min
10. `python3 -m pytest -p no:cacheprovider -W error test_wave15_track15d.py`
