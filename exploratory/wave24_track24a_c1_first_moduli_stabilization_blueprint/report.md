# Wave 24 Track 24A: C1-first controlled moduli-stabilization blueprint

- **Branch:** `research/wave24-track24a-c1-first-moduli-stabilization-blueprint-2026-12-04`, from `main` `35f67a9beda43ede9f3e26620517ffbb4a975e1b`.
- **Task 0 commit (gates frozen before any scoring):** `d8c297f`. Hashes are pinned in decision D01 and the tests.
  - `design_gate.json` sha256 `25e432b6…d2d60`.
  - `rubric.json` sha256 `67089e68…ca99e`.
- **Spend:** `$0` remote. Local CPU about 0.31 core-hours of the 16 core-hour cap (`compute_ledger.tsv`).
- **Scope:** small-W₀ KKLT, heterotic stabilization on 22B and BHOP, and type IIA / non-geometric vacua outside Class 3. Leading-order diagonal IIB LVS appears only as the negative control L0 (user decision D2).

## One-line verdict

**No candidate reaches C1.** From `verdict.py`, the mechanism verdicts are KKLT **HOLD**, heterotic **HOLD** and IIA/non-geometric **HOLD**. There is no GO and no C1 witness. The recommended Wave 25 route is K3: small-W₀ KKLT on a *favorable* geometry, with a sequestered chiral sector of D3-branes at a singularity (`wave25_blueprint.md`).

This is a blueprint with targeted checks, not a vacuum. No mechanism-level grade in this folder is a C1 witness, and no limited check here is a statement of full gravitational consistency.

## Verdict per task

| Task | Verdict (from `verdict.py`) | Basis |
|---|---|---|
| 0. Design gate | VERIFIED_PASS | Gates and rubric frozen in `d8c297f` before any score. Reachability controls behave: the positive KKLT toy is GO; KKLT with W₀ = −0.5 and both dP5 Model I rows are NO-GO. |
| 1. Small-W₀ KKLT | **HOLD** | K1 NO-GO (scoped, G4); K2 NO-GO (scoped, literal G3; HOLD under the anti-D3 flip); K3 HOLD (G1 OPEN). K1x, a cross-check only, is HOLD. |
| 2. Heterotic (22B, BHOP) | **HOLD** | H1 HOLD (G4 OPEN); H2 HOLD (G4 OPEN); H3 HOLD (all OPEN). Flip: B = 0 gives H1 NO-GO. |
| 3. IIA / non-geometric | **HOLD** | A1 NO-GO (scoped, G5); A2 NO-GO (scoped, G4); A3 NO-GO (scoped, G1); A4 HOLD (G1 OPEN). |
| 4. Synthesis | Best route K3, HOLD | CPU pre-flight about 6 core-hours (cap 10), with a stop rule. No GPU spec is justified. |

## Scored rubric

Grades G1–G4 are computed by `verdict.grade_g1..g4` from the numbers in `results/`. G5–G8 are assigned with evidence in `scores.py`. Every verdict comes from `verdict.verdict_for_grades`. The full record per candidate and gate is in `scores.tsv`: number, evidence, missing computation, and whether the grade is certified, numerical, literature or estimate. The score maximum is 51. Candidates are ranked by verdict, then score (`verdict.rank_key`).

| Candidate | Family | G1 | G2 | G3 | G4 | G5 | G6 | G7 | G8 | Score | Verdict | Uplift / dS status |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| H1 22B | HET | PASS | COND | PASS | OPEN | COND | OPEN | FAIL | OPEN | 29 | HOLD | AdS only, no uplift known |
| H2 BHOP | HET | PASS | COND | COND | OPEN | COND | FAIL | FAIL | OPEN | 26 | HOLD | AdS only, no uplift known |
| A4 asym. orbifold | IIA_NG | OPEN | OPEN | PASS | OPEN | OPEN | OPEN | OPEN | OPEN | 21 | HOLD | OPEN |
| K3 KKLT + chiral D3 | KKLT | OPEN | OPEN | OPEN | OPEN | OPEN | OPEN | COND | OPEN | 19 | HOLD | OPEN |
| H3 non-Kähler | HET | OPEN | OPEN | OPEN | OPEN | OPEN | OPEN | OPEN | OPEN | 17 | HOLD | OPEN |
| A1 DGKT T⁶/ℤ₃² | IIA_NG | PASS | COND | PASS | PASS | FAIL | OPEN | COND | OPEN | 33 | NO-GO (scoped) | AdS only, no uplift known |
| K2 MMNS aule | KKLT | PASS | COND | FAIL | COND | OPEN | OPEN | COND | OPEN | 27 | NO-GO (scoped) | dS candidate (published), control open |
| A2 DGKT-CFI | IIA_NG | PASS | COND | COND | FAIL | COND | OPEN | OPEN | OPEN | 26 | NO-GO (scoped) | AdS only, no uplift known |
| K1 DKMMR (7,51) | KKLT | PASS | COND | COND | FAIL | OPEN | OPEN | FAIL | OPEN | 21 | NO-GO (scoped) | AdS only, uplift named |
| A3 LG 2⁶ | IIA_NG | FAIL | OPEN | PASS | OPEN | OPEN | OPEN | FAIL | OPEN | 17 | NO-GO (scoped) | not applicable (Minkowski) |
| K1x DKMMR (5,113), cross-check | KKLT | PASS | COND | COND | COND | OPEN | OPEN | FAIL | OPEN | 27 | HOLD | AdS only, uplift named |
| L0 dP5 Model I, negative control | LVS | PASS | FAIL | OPEN | OPEN | OPEN | OPEN | OPEN | OPEN | 18 | NO-GO (scoped) | not applicable |

Named computation for each HOLD or NO-GO:
- K1: a superpotential term for the D51 relative modulus, or a favorable geometry.
- K2: orchestrator decision on whether an intended anti-D3 counts in G3.
- K3: an explicit small-W₀ vacuum that contains the chiral sector.
- H1: the bundle-singlet potential (14–34 singlets).
- H2: the bundle and hidden-matter potential, plus membership in the slope-stability region.
- H3: an explicit Strominger-system solution and its 4D EFT.
- A1: reopen only through chirality on a non-rigid geometry that keeps a positive Hessian.
- A2: lift the h²¹ sector.
- A3: none inside Landau–Ginzburg flux vacua.
- A4: an N = 1 asymmetric model with two condensates.

Uplift and de Sitter status are a separate field and enter no grade.

## Findings

**Tally:** 0 CRITICAL, 8 MAJOR, 8 MINOR, 9 VERIFIED_PASS, 8 OPEN. Each finding is one bullet. Inferences are labelled.

### CRITICAL

None.

### MAJOR

- **[MAJOR] MJ1. DKMMR (7,51) leaves one Kähler modulus without a superpotential term (inference). This gives K1 G4 FAIL and NO-GO (scoped).**
  - The orientifold is non-favorable: h¹¹ = 51, but only 52 − 4 = 48 toric classes. The published Kähler data and KKLT basis have 48 entries.
  - Three prime toric divisors split into two components each: D50, D51 and D52.
    - D50 and D52 are in the KKLT basis with c = 2, so their component instantons lift the relative moduli at the KKLT scale.
    - D51 is not in the basis. Its string-frame volume is 23.6. Even with the most favorable c = 6, the action of one component is 297.6 = 6.34 log(1/W₀).
  - The relative modulus of D51's two components therefore gets no W term at the KKLT scale. At a SUSY AdS point such a field has m²L² ≤ 0 (massless axion; saxion at best BF-allowed), which FAILs G4 under decision D04.
  - Inference assumption: every effective divisor charged under that relative class contains a D51 component.
  - DKMMR count 53 = h¹¹ + 2 rigid prime toric divisors, consistent with D51's two components being the non-rigid ones. Their autochthonous-divisor argument (§3) covers extra instantons, not a modulus with no instanton.
  - The favorable (5,113) cross-check (K1x) has no split divisor and a positive Hessian on all 113 Kähler moduli.
  - Source: `results/k1_7-51-13590.json` (`nonfavorable`), `kklt_k1.nonfavorable_sector`.
- **[MAJOR] MJ2. The frozen G3 text makes K2 a literal FAIL. This needs an orchestrator decision.**
  - MMNS aule has Q_flux = −M·K = 102 and Q_O = 2 + 93 + 5 = 100, so N_D3 = −1 (Lean `k2_nD3`). The single anti-D3-brane is the intended uplift (MMNS Eq. 5.51).
  - G3 counts mobile D3-branes ≥ 0 and does not mention anti-branes, so the literal grade is FAIL and K2 is NO-GO.
  - Counting the anti-D3 as part of the configuration makes G3 CONDITIONAL and K2 HOLD. This is the K2 flip in `tests/test_scores.py` and Lean `k2_grade_flip`.
  - The KKLT mechanism verdict is HOLD either way. Decision D13.
- **[MAJOR] MJ3. Heterotic: without worldsheet instantons there is no controlled vacuum, and 22B is exactly the case where they are conjectured to cancel.**
  - Setting B_i = 0 reproduces 1304.1809 Eqs. 3.44–3.46 in our conventions.
    - SUSY forces the threshold β_i = −2sV_i/V. Then Re f_vis = −2s < 0 and the one-loop/tree ratio of the hidden coupling is 3 (computed: −4.000 and 8.000 at s = 2). So ε_loop = 3 > 1 and G2 FAILs.
    - The thresholds-only points are also tachyonic: −0.116 |V₀| for 22B, −0.231 |V₀| for BHOP.
    - A 32-start non-SUSY search on 22B finds no minimum.
  - Beasley–Witten cancellation is proved for favorable CICYs and conjectured for their quotients (1707.07214); 22B is such a quotient. H1's HOLD therefore rests on B ≠ 0, which is unproven. The H1 flip (B = 0) gives NO-GO.
  - BHOP's Schoen quotient is non-favorable, the case where 1707.07214 (Example 1) exhibits non-vanishing instantons.
- **[MAJOR] MJ4. Heterotic m₃/₂ sits 3 to 5 decades above the M02 window at every in-control point.**
  - Over the assumption grid with W₀ ∈ [−0.1, −0.005] and A, B ∈ [0.1, 12], the points with t_min ≥ 1 and g_s < 1 give:
    - 22B: m₃/₂ from 1.05×10¹⁵ to 6.99×10¹⁶ GeV;
    - BHOP: m₃/₂ from 1.73×10¹⁵ to 6.6×10¹⁶ GeV.
  - W₀ cannot be small. 22B line bundles stay holomorphic for every complex structure (h^{2,0} = 0), so all 20 complex-structure moduli need H-flux or fractional Chern–Simons W₀: 0.01–0.1 from fractional CS (1304.1809), |W₀| = O(1) from H-flux (2605.04148).
  - Strict tier A is a scoped STOP for both bundle classes (errata 40, 43). G7 therefore FAILs (scoped) for H1 and H2.
  - The reopening route is a holomorphy-fixed complex structure with W₀ = 0 plus a hidden racetrack. Neither exists for 22B or BHOP in the record.
- **[MAJOR] MJ5. KKLT control and the M02 window meet only at moderate W₀, where throat control is marginal.**
  - The best-controlled DKMMR vacua have W₀ = 4.1×10⁻²¹ and 6.5×10⁻⁶². That gives m₃/₂ = 7.8×10⁻¹¹ GeV (K1) and about 10⁻⁵⁴ GeV (K1x), 20 or more decades below the window.
  - At aule's geometry the M02 band needs W₀ ∈ [6.65×10⁻³, 0.665]. aule itself has W₀ = 0.0539 and m₃/₂ = 7.89×10¹⁰ GeV, inside the window, at g_s = 0.040 with all-orders GV control of the bulk (t_min = 0.795 on potent curves).
  - The cost is in the throat and warping: g_sM = 0.808 < 1, so the tip curvature radius² is about 0.8 ℓ_s², and max g^ω = 0.363.
  - So small-W₀ control and M02 are not incompatible. They are compatible only where MMNS themselves call throat α′ corrections "a risk in all our examples".
- **[MAJOR] MJ6. Chiral magnetized D7-branes collide with KKLT stabilization in every prime toric divisor of K1 and K1x.**
  - From exact triple intersections, every prime toric divisor meets at least 3 (7,51) or 2 (5,113) KKLT-basis divisors other than itself (median 6, maximum 17 and 25), and none meets zero (`results/k1_chirality_tension.json`).
  - A magnetized stack on any toric divisor therefore has charged zero modes on at least 2 condensing divisors (inference: generic pulled-back flux). This removes or dresses those W terms and adds FI terms.
  - The cheapest chirality path is D3-branes at a singularity sequestered from every condensing divisor (K3).
- **[MAJOR] MJ7. DGKT is caught in a chirality–positivity bind (A1, A2).**
  - **Rigid branch.** On the rigid T⁶/ℤ₃² (h²¹ = 0, b₃ = 2), every supersymmetric D6 class is proportional to the O6 class, so all chiral intersection numbers vanish (Lean `rigid_chiral_index`; scoped to supersymmetric D6-branes on that orbifold). That gives G5 FAIL. Its closed-string spectrum is fully positive: m²L² ∈ {88, 70, 18, 10} (Lean `dgkt_rigid_positive`).
  - **Non-rigid branch.** With h²¹ > 0, every h²¹ multiplet brings m²L² = 0 (C₃ axions) and −2 (BF-allowed). That gives G4 FAIL; DGKT-CFI's untwisted sector has 3 of each. Such a branch also fails the 2607.00789 holographic cubic-coupling test.
  - A1's NO-GO rests entirely on G5. A1's grades with G5 = CONDITIONAL give GO (`tests/test_scores.py`), so that scoped chirality no-go is load-bearing.
- **[MAJOR] MJ8. Landau–Ginzburg flux vacua are strongly coupled (certified), so A3 is NO-GO (scoped).**
  - Flux quantization puts τ in the SL(2,ℤ) orbit of ω (2407.16758). Then g_s = |cω + d|²/Im ω, and the minimum over integers (c, d) ≠ (0, 0) gives g_s ≥ 1 for 2⁶ and g_s ≥ 2/√3 for 1⁹ (Lean `lg_gaussian`, `lg_eisenstein`).
  - These vacua are also W = 0 Minkowski (m₃/₂ = 0) and have no chiral sector.
  - They do confirm the tadpole conjecture's linear growth (exponent up to 3.4 in 2407.16758).

### MINOR

- **[MINOR] mn1. DKMMR's printed Einstein-frame volumes for (7,51) and (5,81) do not match the paper's own definition.**
  - From V_E = V^[0] g_s^(−3/2): 1.75×10⁴ for both, against printed 2.4×10⁵ (ratio 13.7) and 1.7×10⁵ (ratio 9.7). (5,113) and (4,214) agree (1.005 and 0.997).
  - The printed g^X = 0.045 for (7,51) matches our string-frame 0.0446, so the slip is expository and no control quantity changes (`results/k1_volume_check.json`).
- **[MINOR] mn2. H1 and H2 pass G1 at one grid point each.** That is 1 of 28 converged 22B points and 1 of 16 BHOP points with g_s ≤ 0.3 and t_min ≥ 1 (figure 1). W₀ = −0.005 already gives g_s = 0.316 (G1 CONDITIONAL). The verdict is unchanged because G4 is OPEN.
- **[MINOR] mn3. 22B models m4 and m5 are not D-flat at the symmetric stabilized point.** Their tree-level slopes are ±24 t², each from two bundles (Lean `b22_slopes`). This is consistent with the 22B record that m4 and m5 are polystable only on t ∝ (1, 1, 2+√7, 2+√7). They need a non-symmetric stabilization branch.
- **[MINOR] mn4. Tree-level α_GUT⁻¹ at the in-control heterotic points is 48.4 (22B) and 29.0 (BHOP), against about 25.** Gauge matching belongs to Track 24C, so this is flagged and not graded.
- **[MINOR] mn5. K2 throat and uplift numbers.**
  - g_sM = 0.808 and max g^ω = 0.363 > 0.1, which keeps G2 at CONDITIONAL.
  - √g_s M = 4.0, against the uplift-runaway estimate √g_s M ≳ 6.8 of Bena, Dudas, Graña and Lüst. MMNS impose an alignment condition Ξ ≈ 1 in the leading-order EFT instead (not re-derived here).
  - The uplift field stays "dS candidate (published), control open".
- **[MINOR] mn6. G7 for a fixed vacuum (decision D14).** For K1 and K1x the computed W₀ fixes m₃/₂ and there is no chiral sector, hence no strict tier A path, so G7 is FAIL. This is verdict-neutral, since G7 is downstream.
- **[MINOR] mn7. The BHOP hidden E₇ carries eight 56s (X22A record).** λ = 8π²/18 assumes they are massive. Massless 56s change b₀ from 54 to 6 and suppress the condensate further. This is verdict-neutral: G7 gets worse and G4 is already OPEN.
- **[MINOR] mn8. The DGKT-CFI metric-flux branch and twisted sectors are named, not scored (decision D16).** A2's G4 FAIL is scoped to the untwisted ℤ₂×ℤ₂ sector without metric flux.

### VERIFIED_PASS

- **[VERIFIED_PASS] vp1. DKMMR (7,51) reproduced from public data.**
  - Our toric rebuild matches published small-curve volumes to 4.6×10⁻¹⁴ and KKLT-basis divisor volumes to 8.8×10⁻⁵ (relative).
  - N_D3 = 30 − 25 = 5 matches the text's "five mobile D3-branes" (Lean `k1_nD3`). g^X = 0.0446 against printed 0.045.
  - The Kähler Hessian on the 48 toric moduli is positive in all 11 evaluations, with and without GV terms over B-field sign patterns (minimum 0.089 |V₀|). The α′ series is convergent on the published GV data (maximum ratio 0.0165).
- **[VERIFIED_PASS] vp2. DKMMR (5,113) is favorable.** N_D3 = 60 − 56 = 4 (Lean `k1x_nD3`). The Kähler Hessian over all 113 moduli is positive (minimum 5.2×10⁻⁴ |V₀|) in all 7 evaluations, and the volume ratio is 1.005.
- **[VERIFIED_PASS] vp3. MMNS aule reproduced.** Our Batyrev code gives Hodge numbers (93, 5) and a favorable geometry. −M·K = 102 matches MMNS Eq. 5.51. g^X = 0.177 matches Table 7. m₃/₂ = 7.89×10¹⁰ GeV is inside the window (Lean `k2_in_window`).
- **[VERIFIED_PASS] vp4. 22B geometry and Bianchi.** The tetraquadric quotient has Hodge numbers (4, 20) and χ = −128/4 = −32. The five-brane class is effective on the four Mori generators for all 7 C2-PASS models, with margins 0, 4, 0, 10, 8, 10, 6 (Lean `b22_margins`, `b22_effective`).
- **[VERIFIED_PASS] vp5. BHOP topology.** The cover pairings of c₂(TX), c₂(V) and the hidden L ⊕ L⁻¹, recomputed from the triple intersections (3, 3, 9), give the five-brane class (144, 90, 0) on the cover and the integral (16, 10, 0) on the quotient (Lean `bhop_pairings`, `bhop_fivebrane`). Effectiveness against the full Mori cone is OPEN.
- **[VERIFIED_PASS] vp6. 22B D-flatness at the symmetric stabilized point.** Tree-level slopes vanish for bcl_v0, m1, m2, m7 and m8 (Lean `slopeSym_eq`, `b22_slopes`), so these line-bundle sums are polystable there at tree level.
- **[VERIFIED_PASS] vp7. CdAW thresholds-only relations reproduced numerically.** Re f_vis = −2s and Re f_hid^(1-loop)/tree = 3 (−4.000 and 8.000 at s = 2).
- **[VERIFIED_PASS] vp8. The verdict code behaves as frozen.** The reachability controls behave as in Task 0. Lean `verdicts_match` re-derives all 12 verdicts from the scored grade vectors, and a test checks that the Lean list equals `results/summary.json`. Lean `k2_grade_flip` checks the erratum-51 flip.
- **[VERIFIED_PASS] vp9. DGKT spectrum values.** m²L² = Δ(Δ−3) for Δ ∈ {11, 10, 5, 6, 3, 2}, and every value is above the BF bound (Lean `dgkt_spectrum`, `dgkt_bf`).

### OPEN

- **[OPEN] op1. Genuine N = 1 string-loop corrections to K are uncomputed** for every KKLT candidate, for curves meeting seven-branes (2107.09064 §4; MMNS §6). G2 stays CONDITIONAL.
- **[OPEN] op2. Quantization of odd flux quanta in Calabi–Yau orientifolds is unknown** (MMNS §6). aule's K and (7,51)'s M contain odd entries.
- **[OPEN] op3. The heterotic worldsheet-instanton Pfaffians (B_i), the bundle-moduli potential and one-loop FI terms are uncomputed** for 22B and BHOP. Whether the BHOP point lies in the slope-stability region is also open.
- **[OPEN] op4. K3 has no explicit construction yet:** a favorable small-W₀ PFV geometry with an orientifold-invariant collapsible del Pezzo or orbifold point carrying a three-family quiver.
- **[OPEN] op5. No soft-term spectrum is computed for any candidate.** G7 PASS needs the soft scale.
- **[OPEN] op6. No candidate has a named Link 4 observable.** G8 is OPEN everywhere.
- **[OPEN] op7. A4 and H3 are still missing their construction.** A4 needs an N = 1 asymmetric orbifold outside Class 3 with a dilaton racetrack. H3 needs an explicit compact torsional (Strominger-system) vacuum with a 4D potential.
- **[OPEN] op8. The tadpole share of a K3 chiral sector is not computed.** In K1 and K1x the tadpole is not binding (N_flux = 25 of 30 and 56 of 60, h²¹ = 7 and 5).

## What is certified and what is numerical

**Certified** (exact integers or Fractions, re-checked in Lean in `lean/W24A_exact.lean`: 26 theorems, 8 of 8 mutations killed):
- **Flux tadpoles:** K1 = 5, K1x = 4, K2 = −1.
- **22B:**
  - χ = −32;
  - Bianchi margins;
  - tree-level slopes on the symmetric ray (12 Σk t², proved for all integer charges);
  - D-flatness for 5 of 7 models.
- **BHOP:** pairings and five-brane class.
- **DGKT:** Δ(Δ−3) values, BF bound, and the rigid chiral index = 0.
- **Landau–Ginzburg:** g_s bounds via |cω+d|² ≥ 1.
- **The M02 window** as exact rationals.
- **The verdict rule** on all 12 grade vectors, and the K2 flip.

**Numerical** (floating point or mpmath, reproducible by `reproduce.py`):
- **DKMMR and MMNS reproductions:**
  - curve and divisor volumes;
  - the α′ and GV corrections;
  - the Kähler Hessians over B-field sign patterns.
- **The non-favorable-sector actions** for (7,51).
- **Every heterotic SUSY point:**
  - its Hessian;
  - g_s and t_min;
  - m₃/₂;
  - the thresholds-only no-go;
  - the non-SUSY search.

**Literature, re-read rather than re-derived:**
- the MMNS mass spectra and uplift;
- the DGKT spectrum table and holographic test;
- the localized-O6 corrections;
- the LG claim that all moduli are massive;
- the 1707.07214 Beasley–Witten status;
- the 2605.04148 W₀ floor;
- the Wave 22 C2 and tier A records.

**Estimates:** the DGKT parametric scalings with unit prefactors (g_s ∼ N^(−3/4), t ∼ N^(1/2)), and the G8 entries.

## Task 1. Small-W₀ KKLT

### Control quantities

| Quantity | K1 DKMMR (7,51) | K1x DKMMR (5,113) | K2 MMNS aule (93,5) |
|---|---|---|---|
| g_s | 0.0403 | 0.0111 | 0.0404 |
| W₀ | 4.1×10⁻²¹ | 6.5×10⁻⁶² | 0.0539 (dS), 0.0525 (SUSY) |
| Volume | V^[0] = 141.4; V_E = 1.75×10⁴ (printed 2.4×10⁵, mn1) | V_E = 8.06×10⁵ | V_E = 1.34×10⁴; V_str = 108.7 |
| Divisor volumes | KKLT basis a·τ/log(1/W₀) ∈ [0.77, 1.23] | [0.68, 1.24] | n/a |
| Q_D3 vs N_flux | 30 vs 25, N_D3 = 5 | 60 vs 56, N_D3 = 4 | Q_O 100 vs 102, N_D3 = −1 (anti-D3) |
| Smallest curve | small curves 4.9×10⁻⁴; potent rays 1.06 | 8.2×10⁻³; 1.19 | potent 0.795 |
| α′ (ξ) shift | 1.5×10⁻³ | 5.2×10⁻⁴ | about 2×10⁻³ |
| GV ratio test | 0.0165 | 0.0128 | all orders (MMNS) |
| Warping / singular bulk | g^X = 0.0446 | 0.0069 | g^X = 0.177, max g^ω = 0.363 |
| Hessian | positive on 48 of 51 moduli; D51 relative modulus unlifted (MJ1) | positive on all 113 (Kähler) | min mL = 18.4 (AdS), m/H = 26.2 (dS), 196 masses |
| m₃/₂ | 7.8×10⁻¹¹ GeV | about 10⁻⁵⁴ GeV | 7.89×10¹⁰ GeV |

- **Singular-bulk critique.** The warping ratio g^X = g_s Q_D3 / V_str^(2/3) is 0.0446 for K1, 0.0069 for K1x and 0.177 for K2 (MMNS Table 7 maximum g^ω = 0.363).
- **Higher instantons.** The two-instanton terms are of order W₀, hence negligible.
- **Loops.** Uncomputed (op1).

### C2 in KKLT

- The chirality–stabilization tension is quantified in MJ6: every toric divisor meets at least 2 condensing divisors.
- The so(8) stacks in K1 and K1x are non-chiral, so neither vacuum hosts a chiral sector (G5 OPEN).
- The cheapest path is D3-branes at an orientifolded singularity, sequestered from the condensing divisors (K3). Its obstacles:
  1. the PFV geometry must contain a collapsible, orientifold-invariant del Pezzo or orbifold point that meets no condensing divisor;
  2. the blow-up mode is fixed by the D-term at the quiver locus, so its FI term must vanish there;
  3. the fractional-brane D3 charge must fit inside N_D3 (5 or 4 in K1 and K1x);
  4. the quiver must give three families with N_H = 1 and no exotics.

### G7: the W₀ window against the small-W₀ requirement

m₃/₂/M_P = √g_s W₀ / (4 V_E ‖Ω‖) (MMNS Eq. B.1). The M02 band [4.1×10⁻⁹, 4.1×10⁻⁷] M_P maps to the W₀ window below. Each cell is the window for 10¹⁰–10¹² GeV; the full grid, including ‖Ω‖² = 1, is in `results/k2_aule.json`.

| V_E | g_s = 0.01, ‖Ω‖² = 40 | g_s = 0.04, ‖Ω‖² = 40 | g_s = 0.1, ‖Ω‖² = 40 |
|---|---|---|---|
| 10³ | 1.0×10⁻³ – 0.10 | 5.2×10⁻⁴ – 0.052 | 3.3×10⁻⁴ – 0.033 |
| 10⁴ | 1.0×10⁻² – 1.0 | 5.2×10⁻³ – 0.52 | 3.3×10⁻³ – 0.33 |
| 10⁵ | 0.10 – 10 | 0.052 – 5.2 | 0.033 – 3.3 |

The window sits at W₀ of about 10⁻³ to 1. That is incompatible with DKMMR-type W₀ ≲ 10⁻²⁰, and compatible with MMNS-type W₀ of about 10⁻², at the throat-control price stated in MJ5.

## Task 2. Heterotic stabilization on 22B and BHOP

Conventions are those of 1304.1809 (decision D15): K = −ln(2s) − ln V(t), g_s² = V/(4πs), W = W₀ + A e^(−λ(S − β·T/2)) + Σ B_i e^(−2πT_i), with λ = 8π²/30 (E₈) and 8π²/18 (E₇).

1. **Complex structure.**
   - 22B line bundles impose no holomorphy constraint, so all 20 complex-structure moduli need W₀ from H-flux or fractional Chern–Simons. H-flux SUSY vacua have no small |W₀| at large complex structure (2605.04148).
   - BHOP extension bundles may fix some moduli through jumping of the extension class. This is not computed (op3).
2. **Dilaton and Kähler moduli.**
   - The hidden sectors are consistent with the Bianchi identity in the same vacuum.
     - 22B keeps an unbroken hidden E₈, with five-branes W ≥ 0 (vp4).
     - BHOP's hidden L ⊕ L⁻¹ gives E₇ × U(1) with the integral five-brane class (16, 10, 0) (vp5).
   - Two branches:
     - **Thresholds-only branch (B = 0):** fails (MJ3).
     - **Worldsheet-instanton branch:** gives SUSY AdS points with a positive dilaton+Kähler Hessian at every converged grid point. The minimum is 1.54 |V₀| for 22B (28 of 36 converged) and 8.0 |V₀| for BHOP (16 of 36).
   - α′ corrections: ε_α′ = ζ(3)|χ| / (2(2π)³ · 2V) = 0.0099 at the 22B point, and 0 for BHOP (χ = 0).
   - Non-Kähler torsion is named (H3) and not scored.
3. **The explicit potential.** Built in `heterotic_potential.HetEFT`. Every uncomputed input (W₀, A, B) is an assumption with a stated range, and each candidate carries a `flip_if` (decision D11).
   - **Best in-control points:**
     - 22B: W₀ = −0.01, A = 10, B = 1, giving s = 3.85, t = 1.252, V_str = 3.92, g_s = 0.285, Hessian minimum 4.21 |V₀|, m₃/₂ = 3.6×10¹⁵ GeV.
     - BHOP: s = 2.31, t = 1.179, g_s = 0.281, Hessian minimum 11.5 |V₀|, m₃/₂ = 6.0×10¹⁵ GeV.
   - **The minimum is the SUSY AdS point.** The non-SUSY search found no other minimum.
4. **Compatibility with the VEVs that physical C2 needs (errata 40, 43).** Not established.
   - At tree level the symmetric stabilized point is D-flat for 5 of 7 22B models (vp6), but not for m4 and m5 (mn3).
   - The singlet VEVs that physical C2 needs, and the charged-singlet dependence of the B_i Pfaffians, enter the unknown bundle sector. G4 therefore stays OPEN.
   - For BHOP, the slope-stability region and the bundle moduli are unchecked.
5. **G7.** FAIL (scoped) for both models (MJ4).

## Task 3. IIA flux vacua and minimal-modulus non-geometric constructions

- **DGKT on T⁶/ℤ₃², rigid (A1).**
  - Control parameters in the F₄ flux N: g_s ∼ N^(−3/4), t ∼ N^(1/2), V_str ∼ N^(3/2), with unit prefactors.
  - Smeared against localized O6: first-order localized corrections are computed and suppressed (2003.06274, 2003.13578). The O6 core is not controlled, so G2 is CONDITIONAL.
  - The D6 tadpole is cancelled by m₀h with no D6-branes; F₄ is unbounded.
  - G4 PASS, with BF and positivity stated separately: all m²L² > 0.
  - G5 FAIL (MJ7).
  - AdS only, no uplift known.
  - G7: m₃/₂ = 1/L_AdS falls with N, so the window is reachable at large N (scaling only).
- **DGKT-CFI (A2).** The chiral D6 tadpole is satisfied in the source models (hep-th/0506066). The untwisted h²¹ = 3 sector fails G4 (MJ7).
- **Fully stabilized Landau–Ginzburg (A3).** These vacua have all moduli massive, but g_s ≥ 1 exactly, W = 0 Minkowski and no D-brane chiral sector (MJ8).
- **Asymmetric orbifolds outside Class 3 (A4).**
  - The N = 0 branch fails G1 by the single-source dilaton runaway (erratum 44).
  - Class 3 cannot give three generations (erratum 49), and no model outside Class 3 is in the record.
  - HOLD, with an N = 1 two-condensate model named.
- **Tadpole conjecture.**
  - **Minimal moduli count:** the minimal-modulus route (LG, h¹¹ = 0) escapes the tadpole problem but fails G1 and has no chiral sector.
  - **Small h²¹ KKLT:** in K1 and K1x (h²¹ = 7 and 5), the PFV stabilizes all h²¹ + 1 complex moduli well inside the bound (25 ≤ 30, 56 ≤ 60). The conjecture does not bind there.
  - **Answer:** no candidate yet combines few moduli, three generations, and controlled coupling and volume. The chiral sector's tadpole share is OPEN (op8).

## Task 4. Synthesis

- **Mechanism verdicts:** KKLT HOLD, heterotic HOLD, IIA/non-geometric HOLD. Each is the best candidate verdict in its family (`verdict.mechanism_verdict`). No mechanism-level grade is a C1 witness.
- **Best route against Blocker 1:** K3. The details, the costed CPU pre-flight (about 6 core-hours, cap 10) and the stop rule are in `wave25_blueprint.md`.
  - Why K3 rather than the higher-scoring H1: H1's score comes from C2-adjacent gates, but its C1 rests on unproven worldsheet instantons (MJ3) and its G7 is a scoped FAIL with tier A STOPped (MJ4).
  - KKLT is the only family with an explicit vacuum whose Kähler sector is fully controlled and positive (K1x), and a published point with m₃/₂ inside the M02 window (K2).
  - Its missing gate is G5 in the same compactification. That is what K3 targets.
- **Tier compatibility:**
  - **M02:** K2 (computed in the window, soft scale open) and K3 (through the W₀ window); A1 by scaling only.
  - **Incompatible inside control:** H1 and H2 (MJ4); A3 (m₃/₂ = 0); K1 and K1x as fixed vacua.
  - **Strict tier A:** none.
    - Heterotic is a scoped STOP (errata 40, 43).
    - KKLT and IIA are not assessable, since no chiral sector is built. K3's quiver would need an exact matter parity, a named computation for Wave 25.
- **GPU or Modal:** not justified. The largest single job here took 103 CPU-seconds. A Wave 25 scan over favorable polytopes is CPU work at pre-flight scale, so no GPU spec is written.
- **Track 24C:** not duplicated. No M02 C4 amplitude or gauge matching is computed here; mn4 only flags α_GUT for 24C.

## Grade flips and sensitivities (all in `tests/test_scores.py`)

| Flip | Changes | Verdict change |
|---|---|---|
| K2 anti-D3 counted in G3 | G3 FAIL → CONDITIONAL | NO-GO → HOLD |
| H1 with B = 0 (Beasley–Witten) | G2 → FAIL | HOLD → NO-GO |
| H1 at W₀ = −0.005 | G1 PASS → CONDITIONAL | none (HOLD) |
| A1 if chirality existed | G5 FAIL → CONDITIONAL | NO-GO → GO |
| K1 if D51's modulus were lifted | G4 FAIL → CONDITIONAL | NO-GO → HOLD |

## Reproduction

- **Command:** `python3 reproduce.py` from this folder. It checks the public data against the sha256 values in `sources.tsv`, reruns every result file, the scores, the figures and the Lean check, and compares the outputs.
- **Lighter subset:** `python3 reproduce.py --no-download` reruns everything that needs no download.
- **Tests:** `PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v tests`.
- **Figures** (Arial only, 300-dpi PNG plus PDF):
  - `figures/fig1_heterotic_control`: g_s against t_min on the heterotic grid;
  - `figures/fig2_gravitino_window`: m₃/₂ against the M02 window;
  - `figures/fig3_scores`: scores by verdict.

## Honest Open Limits

- This is a blueprint with targeted checks. No vacuum here satisfies C1, and no grade in this folder is a C1 witness or a statement of full gravitational consistency.
- **MJ1 is an inference.** It assumes every effective divisor charged under the D51 relative class contains a D51 component. A rigid autochthonous divisor with that charge and a small volume would reopen K1.
- **The heterotic grades sit at an assumption point.** W₀, A and B are not computed. One grid point per model passes G1 with t_min ≥ 1, and every heterotic number depends on the 1304.1809 conventions and on ‖Ω‖² = 1.
- **Several sectors are unscored.** The heterotic bundle-moduli sector, the B_i Pfaffians, one-loop FI terms, BHOP's stability region and complex-structure fixing by extension bundles are uncomputed. G4 for H1 and H2 is OPEN for that reason, not because it was shown to be positive.
- **K2 was re-read, not re-derived.** Its spectra, uplift and dS energy are the published values. Its G3 grade depends on a rule-text reading that the orchestrator must settle (MJ2).
- **IIA and non-geometric grades rest on literature spectra and unit-prefactor scalings.** The rigid chiral-index argument is scoped to supersymmetric D6-branes on T⁶/ℤ₃². The metric-flux and twisted sectors of DGKT-CFI are not scored.
- **Corrections that are uncomputed everywhere:**
  - string loops;
  - α′ corrections to the anti-D3 potential;
  - odd-flux quantization;
  - soft terms;
  - Link 4 observables.
- **Two CPU jobs broke the light-load rule.** Both started above the back-off threshold of 16 for the 1-minute load: the 7.4-second chirality job at 18.6 (ledger J17), and the full reproduction run of 263 core-seconds at 17.3 (ledger J21). Neither exceeded 2 threads or 30 core-minutes.
