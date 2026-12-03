# Audit X16B · Track 16B (F₁₁ over P₃₉: moduli, α′ control, thresholds, proton decay)

Auditor: claude-opus-5.5 (cross-family audit of gpt-6.2-sol). Audited commit `8b739c2ef7e5b89cfa3e622a19634064a185147b`, folder `exploratory/wave16_track16b_ftheory_p39_moduli/`, read with `git show` and rerun in a separate shared clone. Track 16A data (`6bf5e882…`, `p39_geometry_handoff.json`) were folded in as same-family comparison data, not as ground truth.

**One-line verdict.** The stretched-cone obstruction is correct and now has a closed Lean proof: on this P₃₉ triangulation every class with all curve areas at least c·ℓ_s² has τ_K ≥ 84c². Equality holds only on the ray cJ_*. The obstruction excludes unit stretch at tree matching α⁻¹ = τ_K ≤ 26, so I grade it **CONFIRMED_CERTIFIED** within that scope. It depends on the choice c = 1: at α⁻¹ = 26 the best attainable c is √(13/42) = 0.556, which still gives worldsheet suppression e^{−2πc} = 0.030. I therefore recommend **HOLD** for QSM-on-P₃₉, not KILL. The main problems with 16B are elsewhere. The N_D3 = 22 statement needs a flux-quantization label. The proton-decay item understates the problem: LQD and LLE are realized geometrically at the same loci as the Yukawa couplings.

## Verdicts

| Item | Verdict |
|---|---|
| (a) Obstruction | **CONFIRMED_CERTIFIED**. Scope: Einstein-frame curve areas at least c·ℓ_s² (ℓ_s = 2π√α′) on all torus-invariant curves of this triangulation, with tree matching α⁻¹ = τ_K ≤ 26. Every consistent gauge normalization keeps the bound or makes it stronger. It holds for c = 1 and fails for c ≤ 0.535–0.556 across the window α⁻¹ = 24–26. |
| (b) Does it certify that C1 fails for QSM on P₃₉? | Only for the operational form "unit-stretched Kähler cone plus tree matching at α⁻¹ ≤ 26" on this triangulation. It does not certify failure of C1 itself: a curve threshold c ≲ 0.55, a divisor-volume criterion (satisfiable at τ_K = 15, numerical), threshold corrections, other triangulations of polytope #39 and other QSM bases all remain open. |
| (c) Severity tally (audit findings) | CRITICAL 0 · MAJOR 2 · MINOR 3 · VERIFIED_PASS 12 · OPEN 6. Counts are the labeled finding paragraphs below; the per-task table gives the labels per 16B claim |
| (d) Wave 17 | A per-base stretched-minimum scan: compute τ_*(B) = min{½K̄J² : J·C ≥ 1} over the P₃₉ flops and over the QSM bases with K̄³ ∈ {6, 10, 18, 30}. Brief below. |

Recommendation to the orchestrator: **HOLD** QSM-on-P₃₉. Treat the "unit-stretched tree-matched KKLT/LVS" sub-regime as closed on this triangulation (certified). Do not close the route; C1 stays HOLD. C4 should be graded as failing generically unless a new symmetry is found.

![Stretched-cone window, conventions and GKSW ratio](fig_x16b_control.png)

The figure has three panels.
- **a**: the exact largest attainable minimum curve area √(τ_K/84) against α⁻¹ = τ_K, with SLSQP cross-checks at τ_K = 24, 26 and 84 (60 starts each).
- **b**: the smallest α⁻¹ compatible with c = 1 under each convention, plus the divisor criterion (numerical).
- **c**: the infimum over the Kähler cone of the GKSW c₃ ratio, 45/(8s²τ_K), for three base-volume conversions.

All values are deterministic. There are no seeds, except the SLSQP and divisor multistarts (seeds 7 and 11).

## Per-task table

| Task | 16B claim | X16B result | Label |
|---|---|---|---|
| 1 Geometry | K̄³ = 18, h¹¹(B) = 8, χ = 558, Hodge (13, 4, 76, 392) | Reproduced independently from the verbatim B.46–B.47 excerpt: 18 unimodular cones, 27 walls, 17 curve classes, 10 Mori and 22 Kähler generators, c₁c₂ = 24, ∫c₂² = 666, h¹¹ from Shioda–Tate–Wazir and Batyrev both 13. Agreement 16A = 16B = X16B on 26 of 26 compared rows | **VERIFIED_PASS** |
| 2a Mori cone and bound | J_* = (1,1,3,1,3,3,4,6), τ_K ≥ 84λ², equality on J_* | J_* derived as the unique solution of J·C = 1 on the extremal rays. The 7 other walls are nonnegative integer combinations. The bound is proved in Lean by an exact copositive certificate, with no appeal to Kleiman. Equality forces J = cJ_* | **VERIFIED_PASS** |
| 2b Normalization | α⁻¹ = τ_K in Einstein frame | Bound for c = 1: 84 (Einstein, DBI/E3), 84/g_s (string frame), 2π·84 = 527.8 (QSM formula read literally). Only a mixed-unit reading removes it | **VERIFIED_PASS** |
| 2c Criterion | unit stretch is the control criterion | The criterion is conventional. 1808.01282 eq. (1.1) leaves c free and gives suppression e^{−2πc}. With c_max(26) = 0.5563 the suppression is e^{−2πc} = 0.030 ((p,q)-string bound 0.023). The divisor criterion τ_D ≥ 1 needs only τ_K ≈ 15.0 (numerical). 16B gives √(13/42) but not this context | **MINOR** |
| 2d c₃ ratio, χ_eff | inf r = 0.0054801 at τ = 26; χ_eff = −12 | The exact core 45/208 agrees. The conversion v_b = 2πJ should be v_b = (2π)²J: GKSW eq. (2.16) gives l_M⁹ = (2π)³, not l_M = 1. The corrected inf is 1.39 × 10⁻⁴ and the conclusion is unchanged. χ_eff = −84 + 72 = −12 is correct | **MINOR** (ratio), **VERIFIED_PASS** (χ_eff) |
| 3 Instantons | D2, D6, D11; rank 3; ≥ 5 flat axions | Same three vertical divisors with h^{0,q} = (1,0,0,0), χ = 1; 3×3 minor −2 ≠ 0; 8 − 3 = 5. 16A agrees | **VERIFIED_PASS** |
| 3 Tadpole | 93/4, 5/4, N_D3 = 22; tadpole-conjecture inference conditional | Arithmetic exact. The tadpole-conjecture inference is correctly labeled conditional. N_D3 = 22 itself needs a quantization label: QSM checked only necessary conditions, and 16A finds G₄ + c₂/2 ∉ L_Z | **VERIFIED_PASS** (arithmetic, conjecture label), **MAJOR** (missing quantization label) |
| 4 Running | Δ₃ − Δ₂ = +0.03565 at 1.234 × 10¹⁶ GeV; sign flips over the scan | Own RK4: +0.0356468 at 1.23362 × 10¹⁶ GeV; scan −0.3847 to +0.2531; α_s for exact unification 0.118519 | **VERIFIED_PASS** |
| 4 Z₆ and RPV | Z₆ rule; renormalizable B/L violation allowed; λ′λ″ < 3.51 × 10⁻²⁵ | Z₆ rule holds on all 7 fields (Lean). It is vacuous on every gauge-invariant operator (Lean z6_vacuous), so it forbids nothing. Bound reproduced: 3.506 × 10⁻²⁵ (pion), 2.43 × 10⁻²⁴ (kaon). LQD and LLE are geometrically realized at the Yukawa loci and cannot be tuned away (1503.02068 eq. pdecay); QSM itself flags this (1903.00009 p. 4) | **VERIFIED_PASS** (arithmetic), **MAJOR** (understated: C4 fails generically; only UDD is tunable) |
| 5 Hygiene of 16B | pytest, Lean, mirror | Clean clone of 8b739c2: pytest 10 passed / 0 failed / 0 skipped / 0 warnings. Lean: 19 theorems, 0 warnings, standard axioms. reproduce.py and lean_audit.py leave git clean. Mirror identical. c3c4dca not an ancestor. Mutations: 4 of 9 caught | **VERIFIED_PASS** (rerun), **MINOR** (mutation coverage) |

## Task 1 · Independent geometry (probe 1)

**VERIFIED_PASS** [Certified, exact integer arithmetic]
- The fan is rebuilt from the 8×11 grading and the 28 SR pairs of arXiv:2102.10115 (B.46)–(B.47), quoted verbatim with the e-print digest in `source_excerpt_2102_10115.tex`.
- Checks run: unimodularity, two-sided walls, Euler number 2, and a covering test on generic directions.
- Triple intersections come from one exact linear solve. Line-bundle cohomology uses Cox–Little–Schenck Thm 9.1.3.
- Results: K̄³ = 18, c₁c₂ = 24, ∫c₃(B) = 18; χ(Y₄) = 12·24 + 15·18 = 558; Hodge numbers (13, 4, 76, 392). Both the Batyrev and Shioda–Tate–Wazir counts give h¹¹ = 13.
- h²¹ = 4 comes from the four rays interior to facets of Δ_B°: D4, D5, D7 and D9. K̄ restricts trivially on these divisors, so D̂ = D × E. All three tracks agree on this.

**VERIFIED_PASS** [Three-way agreement] <file path="exploratory/wave16_audit_x16b_ftheory_p39_moduli/x16b_comparison.json" />
- All 26 compared rows agree: c₂·D_i, K̄²·D_i, K̄·D_i², vertical h^{0,q}, divisor classes, Mori generators, wall classes, Kähler generators, the K̄·B_a·B_b matrix, J_*, loose weights, χ, Hodge numbers, ∫c₂² = 666, χ/24, ½G₄² = 5/4, N_D3 = 22, χ_eff and the exact GKSW core 45/208.
- 16A's lattice basis differs, but its classes agree with mine because D1 ~ D3.
- Two 16A rows are 16A-only and were not reproduced by me: G₄ + c₂/2 ∈ L_Z, and N_D3 for the certifiably quantized flux.

## Task 2 · Control

### 2a Mori cone, nef H, the 84λ² bound and its equality ray

**VERIFIED_PASS** [Certified, Lean]
- The Mori cone of a complete toric variety is generated by torus-invariant curves (Cox–Little–Schenck Thm 6.3.20, cited, not formalized).
- The 27 walls give 17 distinct classes. Ten are extremal; the other seven are nonnegative integer combinations (Lean `loose_are_combinations`).
- J_* is the unique class with J·C = 1 on all ten (Lean `jStar_tight`). So J·C ≥ c on every curve is equivalent to J − cJ_* being nef, and S_c = cJ_* + Nef.
- The bound is a closed theorem (`tau_lower_bound`). Write L_i = J·C_i − c. The identity

  K̄·J·J = 168c² + 2c·Σ μ_i L_i + Σ p_ij L_i L_j

  holds with μ = (25, 17, 9, 9, 13, 21, 15, 27, 23, 9) and 25 nonnegative integers p_ij.
- The positive vector μ also shows that K̄·J_* is interior to the Mori cone (`kbar_jStar_interior`). Hence equality forces J = cJ_* (`tau_equality_ray`).
- 16B's proof cites "nonnegativity of mixed nef intersections" (Kleiman). That is correct; the certificate removes the dependence. All 484 Kähler-generator pairs give K̄·k_a·k_b ≥ 0, consistent with it.
- Seven of the ten binding curves have K̄·C = 0 (Lean `kbar_on_extremal`). Whether they carry nonzero genus-0 Gopakumar–Vafa invariants is OPEN, below.

### 2b Normalization τ_K ↔ α⁻¹ under several conventions

**VERIFIED_PASS** [Certified arithmetic; physics conventions cited] The table lists the smallest α⁻¹ compatible with all curve areas ≥ 1·ℓ_s² (c = 1), with ℓ_s = 2π√α′.

| Convention | α⁻¹ in terms of the volume | Bound for c = 1 | Source (page, equation) |
|---|---|---|---|
| E: 10d Einstein frame g_E = e^{−φ/2}g_s, tr_f = ½ | α⁻¹ = τ_K = vol_E(K̄)/ℓ_s⁴. The E3 action 2πT with T = (1/2ℓ_s⁴)∫J∧J and f_G = T give 8π²/g² = 2πτ | 84 | Grimm 1008.4133 p. 11 eq. (2.13), p. 49 eq. (A.20) |
| S: perturbative IIB string frame, uniform g_s | α⁻¹ = τ_K,s/g_s | 84/g_s (280 at g_s = 0.3) | follows from E with J_s = √g_s J_E (16B states the same) |
| E′: Einstein frame normalized at the vacuum | α⁻¹ = τ_K/g_s | 84/g_s | same physics as S |
| Q: QSM g² = 2/vol(K̄) read with vol in ℓ_s⁴ | α⁻¹ = 2π·vol(K̄) | 527.8 | QSM 1903.00009 p. 4 eq. (12) and footnote 4 (tr_f = ½ versus Cartan normalization) |
| M: mixed units, curve criterion A ≥ α′ | α⁻¹ = τ_K, c = 1/(4π²) | 0.054 (obstruction gone) | not a consistent reading; DLMS 1808.01282 p. 4 eq. (1.1) define c via ℓ_s² |

The QSM formula is consistent with E only if vol_QSM = τ_K/(2π). Taken literally it makes the obstruction stronger, so no consistent reading weakens the bound. Gauge-coupling and curve-area units are fixed together by the E3 action and by eq. (1.1) of 1808.01282.

### 2c Is curve area ≥ 1·ℓ_s² the right criterion?

**MINOR** [Interpretation] Robust in frame and units, but the threshold is a convention.
- 1808.01282 eq. (1.1) states Vol(Σ) ≥ (2π)²cα′ ≡ cℓ_s² "with c a dimensionless constant", so that worldsheet instantons give corrections ≲ e^{−2πc}. The choice c = 1 is a convention.
- At α⁻¹ = 26 the best attainable c is 0.5563, which gives e^{−2πc} = 0.030 (0.023 with the self-dual (p,q) tension factor). Across α⁻¹ = 24–27, c_max runs from 0.535 to 0.567 and the suppression from 0.035 to 0.028.
- Numerical: under the divisor criterion "every toric divisor volume ≥ 1", the minimum is τ_K ≈ 15.0 (SLSQP, 80 starts). There the smallest curve is about 0.20·ℓ_s².
- The Einstein-frame bound does not depend on g_s, so strong coupling does not help.
- Matching at c = 1 would need threshold corrections of −58 units in α⁻¹ or more, which is implausible.
- 16B reports √(13/42) correctly but frames the result as a regime exclusion without saying that c is conventional. That framing is fine for "unit-stretched" and too strong for "control".

### 2d c₃ ratio and χ_eff

**MINOR** [Conversion factor] The exact core matches 16B (inf = 45/208 times the conversion), but 16B's base-volume conversion is off by a factor of 2π.
- Khovanskii–Teissier gives inf over the cone of |χ_b|/(96V_b⁰) = 45/(8s²τ_K) for v_b = s·J_E.
- 16B takes s = 2π by setting ℓ_M = 1 in the M5 tension 1/((2π)³ℓ_M⁶).
- GKSW eq. (2.16) on p. 7 fixes 2κ₁₁² = (2π)⁵l_M⁹ = (2π)⁸, i.e. l_M⁹ = (2π)³ and l_p = 1.
- In those units T_M5 = (2π)⁻⁵. GKSW eq. (3.14) on p. 16 gives Re T = (2π)²·½K_α(v_b). Matching S_M5 to the E3 action 2πτ_K gives v_b = (2π)²J_E: the base area in α′ = 1 units, consistent with the footnote to eq. (2.16).
- The infimum at τ = 26 is therefore 1.39 × 10⁻⁴, not 5.48 × 10⁻³. Both are far below 0.2, so 16B's conclusion stands.
- With s = 1 (areas in ℓ_s units) the ratio would be 0.216 > 0.2. The conclusion therefore rests on using a consistent conversion.

**VERIFIED_PASS** [Certified arithmetic] χ_eff for the smooth Sen double cover (Minasian–Pugh–Savelli 1506.06756):
- χ(X) = 2χ(B) − χ(S_O7) = 36 − 120 = −84, with S_O7 ∈ |2K̄| giving χ = 48 − 72 + 144 = 120.
- ∫D_O7³ = 36, so χ_eff = −84 + 72 = −12, matching 16B.
- The relative size of ξ̂ at the volume supremum is 0.088 at g_s = 0.05 and 0.031 at g_s = 0.1 (the MPS shift is half of this).

## Task 3 · Instantons and tadpole

**VERIFIED_PASS** [Certified, exact cohomology]
- The rigid vertical divisors with h^{0,q}(D̂) = (1,0,0,0) and χ = 1 are exactly D2, D6 and D11, using Leray with the CLS cohomology. This agrees with 16A and 16B.
- Their classes (−2,1,2,−1,1,−1,0,−1), e₃ and e₈ have a 3×3 minor equal to −2 (Lean `instanton_rank3`), so the charge matrix has rank 3. At least 8 − 3 = 5 axions stay flat in the restricted toric ansatz.
- Full stabilization is **OPEN**: nontoric rigid divisors, flux-induced zero modes and the Hessian are not computed by any track.

**VERIFIED_PASS** [Certified arithmetic] χ/24 = 93/4; ½G₄² = 45/(2K̄³) = 5/4; N_D3 = 22 (Lean `tadpole`). There are 66 D3 position moduli (22 × 3).

**VERIFIED_PASS** [Label check] 16B labels the comparison with the tadpole conjecture (Bena–Blåbäck–Graña–Lüst 2010.10519, Conjectures 1–2) as conditional and extrapolated. That is honest: the conjecture is asymptotic, for large h³¹ at generic points.

**MAJOR** [Missing quantization label] N_D3 = 22 assumes that the three-family flux is properly quantized.
- QSM states that verifying G₄ + c₂/2 ∈ H^{2,2}(Y₄, ℤ) is difficult and that they "content [themselves] with the usual necessary consistency checks" (1903.00009 p. 2).
- 16A finds that G₄ + c₂/2 is not in the image lattice L_Z (an order-3 element of L_Z*/L_Z, discriminant 46656000).
- Within L_Z the certifiably quantized fluxes have chirality in 9ℤ. Chirality 9 gives N_D3 = 12; integer identity 93 − 4·12 = 45 (Lean `tadpole_alt`).
- Three-family integrality reduces to 3-divisibility of 6G₄ in H⁴(Y, ℤ), which toric data cannot decide.
- I did not reproduce 16A's lattice computation. The QSM caveat alone already requires the label.
- Required wording: "N_D3 = 22, conditional on G₄ quantization (3-divisibility of 6G₄ in H⁴(Y₄, ℤ)); undecided by toric data".

## Task 4 · Couplings and proton decay

**VERIFIED_PASS** [Numerical, own code] Two-loop MSSM running with an independent RK4 integrator.
- Setup: MS-bar → DR-bar conversion at M_SUSY = 2 TeV, tan β = 10, α_s = 0.1180.
- Result: M₁₂ = 1.23362 × 10¹⁶ GeV and α⁻¹ = (25.5888, 25.5888, 25.6245), so Δ₃ − Δ₂ = +0.0356468. A step-refined run agrees to 10⁻¹².
- Over M_SUSY ∈ {1, 2, 10} TeV × α_s ± 1σ the scan runs from −0.3847 to +0.2531, so the sign flips as 16B states. Exact unification at 2 TeV needs α_s = 0.118519.
- Sensitivities: one-loop −0.740; no Yukawas +0.075; no DR conversion +0.021; tan β = 50 −0.011; M_SUSY = 5 TeV −0.169.

**VERIFIED_PASS** [Certified, Lean]
- The Z₆ generator acts as exp(2πi(2t + 3w + 6Y)/6) and is trivial on all seven MSSM fields (`z6_rule_fields`). I checked 141 gauge-invariant monomials up to degree 4.
- For any gauge-invariant operator, t ≡ 0 mod 3, w ≡ 0 mod 2 and Y = 0 force a trivial phase (`z6_vacuous`). The quotient therefore imposes no selection rule.
- UDD (ΔB = −1), LQD and LLE (ΔL = 1) are gauge invariant (`rpv_allowed`).

**VERIFIED_PASS** [Numerical arithmetic] Single-coefficient benchmark with lattice W₀ (2111.01608, Table tab:ff_results):
- Pion: |C₆| < 8.764 × 10⁻³² GeV⁻², so |λ′λ″| < 3.506 × 10⁻²⁵ at 2 TeV (W₀ 1σ band 2.87–4.51 × 10⁻²⁵). Equal couplings must be below 5.92 × 10⁻¹³.
- Kaon: |λ′λ″| < 2.43 × 10⁻²⁴.

**MAJOR** [Understated C4 problem] 16B writes "gauge-allowed RPV" and "no verified additional matter parity". The situation is stronger than that.
- In F₁₁, L and H_d live on the same (1,2)₋₁/₂ curve. So LQD and LLE arise at the same codimension-3 loci as the down-type and lepton Yukawas: s₃ = s₉ = 0 = s₁s₆ − s₂s₅ and s₁ = s₅ = s₃ = 0.
- UDD arises at s₅ = s₆ = s₉ = 0 (1503.02068, Table tab:poly11_yukawa and eq. pdecay).
- 1503.02068 states that λ⁽⁰⁾ and λ⁽¹⁾ cannot be suppressed by tuning moduli "as their geometric origin is the same as that of the Yukawa couplings". QSM itself notes these operators "will in general be present" (1903.00009 p. 4).
- F₁₁ has a rank-one Mordell–Weil group, no torsion and no extra U(1) or discrete gauge symmetry. The Z₆ quotient is vacuous (above).
- Inference (labeled): at generic moduli all three couplings are present with Yukawa-sized coefficients. The bound needs equal couplings below 5.9 × 10⁻¹³, so C4 fails generically.
- Tuning the UDD locus away, which 1503.02068 allows, would remove dimension-4 proton decay. It would leave Yukawa-sized LQD and LLE, which then face neutrino-mass and flavor bounds.
- A field redefinition can remove the leading rank-one coupling at one Yukawa point, but not at all of them.

## Task 5 · Rerun and mutations of 16B

**VERIFIED_PASS** [Rerun from a clean shared clone of 8b739c2] <file path="exploratory/wave16_audit_x16b_ftheory_p39_moduli/hygiene_audit_16b.json" />
- pytest `-p no:cacheprovider -W error -v`: 10 passed, 0 failed, 0 skipped, 0 warnings.
- `reproduce.py` and `lean_audit.py` leave `git status` empty.
- `Bookkeeping.lean`: exit 0, 0 warnings, 19 theorems, 0 sorry, axioms {propext, Classical.choice, Quot.sound}.
- 16B's mirror is byte-identical. `git merge-base --is-ancestor c3c4dca HEAD` exits 1 and 35f67a9 is an ancestor.

**MINOR** [Test coverage] Of nine mutations, the suite catches four:
- caught: M1 geometry JSON K3 → 19, M4 handoff τ_min → 85, M5 wall-certificate weight, M9 SR pair (1,3) dropped;
- missed: M2 frozen Δ₃ − Δ₂, M3 frozen pion RPV bound, M6 report headline 84 → 48, M7 sources.tsv digest digit, M8 central α_s 0.1180 → 0.1181.

The frozen phenomenology fields beyond M₁₂, the KK structure and the operator list are never compared. The report and source digests are not tested.

## Certified versus numerical

| Kind | Content |
|---|---|
| Certified (exact or Lean) | Fan, intersections, cohomology, Hodge numbers and χ; Mori and Kähler generators; J_*; τ_K ≥ 84c² with unique equality ray; window c² ≤ 13/42; conventions table arithmetic; GKSW core 45/208; χ_eff = −12; instanton rank 3; tadpole arithmetic; Z₆ rule and its vacuity; RPV gauge invariance |
| Numerical | SLSQP max–min curve areas (agree with exact to 3 × 10⁻¹⁵); divisor-criterion minimum τ_K ≈ 15.0; two-loop running; proton-decay lifetimes and bounds; double-cover ξ̂ ratios |
| Cited, not formalized | Toric Mori cone generated by invariant curves (CLS 6.3.20); line-bundle cohomology theorem (CLS 9.1.3); E3/DBI normalization; GKSW conventions; F₁₁ Yukawa loci; Kleiman (made unnecessary by the certificate) |

## Lean

<file path="exploratory/wave16_audit_x16b_ftheory_p39_moduli/X16BAudit.lean" /> uses pure Init on Lean 4.36.0.
- Status: 36 theorems, 0 warnings, 0 sorry, no `native_decide`, no imports. Axioms are a subset of {propext, Classical.choice, Quot.sound}, printed for every theorem.
- `lean_check.py` compiles 8 live mutations; each breaks the build at its target theorem: J_* entry, a μ weight, a Q coefficient, the unit-stretch threshold, a copositive coefficient, N_D3, a hypercharge and a window decimal.
- What it covers:
  - the finite Mori/Kähler certificates;
  - the Rat-valued theorems `tau_lower_bound`, `tau_attained`, `tau_equality_ray`, `unit_stretch_excluded` and `window_c_squared`;
  - the quadratic form's agreement with the matrix M_K on all 36 polarization points;
  - the bookkeeping arithmetic, the instanton rank, the GKSW inequalities (with rational bounds on π² and π⁴ as hypotheses), and the Z₆/RPV facts.
- What it does not cover: the intersection numbers themselves (Python exact solve), toric Mori-cone generation, the physics identification α⁻¹ = τ_K, and anything numerical.

## Definition-of-Done gate movement

- Geometry inventory: confirmed by three-way agreement; no change.
- C1 (moduli and α′ control): stays HOLD. The unit-stretch, tree-matched sub-regime on this triangulation is now certified closed by a Lean proof; the general gate is open.
- C4 (proton decay): moves from HOLD toward "fails generically". Dimension-4 B/L violation is geometric, not merely gauge-allowed.
- Tadpole and flux: N_D3 = 22 is downgraded to quantization-conditional.
- C5 and scales: unchanged (no track computes them).

## Wave 17 brief (verdict d)

The single most promising way to restore control is a stretched-minimum scan over bases. The question is whether any QSM base admits a unit-stretched Kähler class at α⁻¹ ≤ 26.

1. Define τ_*(B) = min{½K̄·J² : J·C ≥ 1 for every torus-invariant curve}. Here τ is nondecreasing along nef directions, by the same certificate argument as in 2a. Unit stretch at tree matching requires τ_*(B) ≤ 26 (≤ 24 for margin).
2. First pass: the other fine regular star triangulations of polytope #39, which are flops of this base. Their Mori cones differ, and the P₃₉ bound is per triangulation.
3. Second pass: QSM bases from 3D reflexive polytopes with K̄³ ∈ {6, 10, 18, 30} (h⁰(K̄) = K̄³/2 + 3 ∈ {6, 8, 12, 18}). Small polytopes come first; sample triangulations where the count explodes.
4. Per base, compute:
   - the invariant curves, the extremal rays and τ_*;
   - when a ray-tight J_* exists (J_*·C = 1 on all extremal rays), the closed form τ_* = ½K̄J_*², with a copositive Lean certificate as here;
   - otherwise a nonconvex QP with an exact rational certificate.
5. Pass and kill rules:
   - Any base with τ_* ≤ 24 goes to a Wave-18 spectrum and moduli track.
   - If none, the unit-stretched QSM regime is closed on all scanned bases (a stronger result).
   - Rank the rest by c_max = √(25/τ_*).
6. Note: smooth toric Fano threefolds have K̄³ ≥ 36, so every QSM base has non-ample K̄. τ_* is governed by the K̄-trivial curves, 7 of the 10 binding rays here.
7. Fallback track: genus-0 GV invariants of Y₄ for the 10 binding classes, to decide whether the leading corrections at c ≈ 0.556 are actually present.

## How to rerun

Set the environment (OMP/OPENBLAS/MKL = 2, TORCH = 4, ELAN_OFFLINE = 1, PYTHONDONTWRITEBYTECODE = 1), then run from this folder:
1. `python3 reproduce.py` (about 30 s);
2. `python3 x16b_figures.py`;
3. `python3 lean_check.py` (about 70 s);
4. `python3 -m pytest -p no:cacheprovider -W error -v`.

`python3 x16b_hygiene_audit.py <scratch_dir>` reruns 16B's suite in a clone outside the repository, in several minutes. The tests check its frozen output. Downloads are listed with URL and sha256 in `sources.tsv` and were read as untrusted data. Remote spend was zero, with no push and no PR.

## Honest Open Limits

- **OPEN** 16A's lattice result (G₄ + c₂/2 ∉ L_Z) was not reproduced. 3-divisibility of 6G₄ in H⁴(Y₄, ℤ) is undecided by toric data, so the three-family flux and N_D3 = 22 remain conditional.
- **OPEN** Genus-0 GV invariants of the 7 K̄-trivial binding curve classes are not computed. If they vanish, the c = 1 requirement on those curves would be moot.
- **OPEN** Only this triangulation was studied. The Mori cones of the other FRSTs of polytope #39 and of other QSM bases are not computed, so no claim extends beyond this base.
- **OPEN** The c₃ conversion v_b = (2π)²J_E is my derivation from GKSW eqs. (2.16), (3.13)–(3.14) and the E3/M5 match. No independent source states it in these words. The 16B conclusion does not depend on it, but the s = 1 reading would.
- **OPEN** Full moduli stabilization, the Hessian, threshold corrections, the vacuum g_s and the C5 matching gap are not computed by any track.
- **OPEN** The proton-decay inference "fails generically" assumes O(Yukawa) coefficients at several codimension-3 points. A dedicated flavor and wave-function computation could find a protected texture.
- The divisor-criterion minimum τ_K ≈ 15.0 and the max–min curve cross-checks are numerical (multistart SLSQP), not certified.
- Lean proves the stated algebra from the integer data. It does not derive the intersection numbers, toric Mori-cone generation or the physical normalization α⁻¹ = τ_K.
- Page numbers come from the arXiv PDFs (sha256 in `sources.tsv`); journal versions may paginate differently.
- 16A shares my model family, so the three-way agreement is not fully independent of me. 16B (a different family) is the independent leg.
