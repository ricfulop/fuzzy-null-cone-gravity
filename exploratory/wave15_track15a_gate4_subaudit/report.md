# Wave 15 Track 15A: adversarial sub-audit of Wave 14 Gate 4 (heterotic Z12 branch)

**Bottom line.** The Gate 4 headline, "one visible Higgs pair and no colour triplets on the (3,4,4) branch", does not survive. Every intermediate number in the published construction reproduces exactly, including the raw kernel {10, 11}. The disagreement is one sign. With one convention fixed end to end, ∧²V* = ∧²V_u* ⊗ χ(−2ñ), not the +2 of BCDD Eq. (4.16). That turns the Higgs pair into **0 Higgs pairs plus 1 vectorlike colour-triplet pair** at k = 4, and leaves **no** MSSM model in BCDD's Table 3 search. Grade: **CRITICAL**. I recommend **HOLD** on the (3,4,4) visible-sector branch; whether to KILL it is the user's decision.

The other checks hold up:

- characters and Table 2;
- the Smith form and torsion;
- the E8' → D8 projection;
- the two-loop running arithmetic;
- the no-scale algebra;
- Lean compilation, axioms and mutations.

Probe 2 (cone membership) stays **undecided at the exact level**. The heterotic tree point is within about 1e-8 (relative) of main's finite Attack 1 cone on all three grids. No exact certificate exists either way, and the numerical signs favour the closed cone.

Audited object: commit `4d63c022111e30aba61ed7f966c549e4509c4330`, folder `exploratory/wave14_gate4_heterotic_z12_ftheory/`. It was read only through `git archive` / `git show`; nothing from it is imported. Source paper: Braun, Candelas, Davies, Donagi, arXiv:1112.1097v1 (JHEP 1205 (2012) 127), the only arXiv version.

## Verdict table

| id | probe | severity | one-line evidence | evidence file |
| --- | --- | --- | --- | --- |
| A15-01 | P1 Higgs count H^1(∧²V*) | CRITICAL | Raw kernel {10,11} confirmed. Twist on ∧²V* is −2ñ, giving {8,9}: 0 Higgs pairs and 1 triplet pair at k = 4. No Table 3 model survives. | [cohomology_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/cohomology_results.json) |
| A15-02 | P1 evidence quality | MAJOR | spectrum.py and Gate4.lean hard-code the paper kernel and the +2 shift. Lean mutation M2 (the −2 rule) breaks the theorem. | [lean_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/lean_results.json) |
| A15-03 | P1 characters / Table 2 | VERIFIED_PASS | Table 2 recomputed: all 43 entries match. H^1(V) extras for (3,4) match. Under the paper rule, Table 3 matches the paper. | [cohomology_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/cohomology_results.json) |
| A15-04 | P1 18→21 map | VERIFIED_PASS | Map derived and evaluated exactly in Z[ζ12]. Kernel {10,11} and target S²(W*) match §4.4. | [cohomology_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/cohomology_results.json) |
| A15-05 | P1 Smith form / π1 | VERIFIED_PASS | SNF(g − I) = (1^7, 0): H_2 coinvariants are Z, torsion-free, and H^4 = Z. Gate 4's action matrix equals mine up to transpose. | [cohomology_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/cohomology_results.json) |
| A15-06 | P1 E8' → D8 | VERIFIED_PASS | 240 roots → 112 surviving (D8) and 128 projected; order 2; 480 / 992 helicities. Kac census 270 / 262 / 236 / 7. Λ/M = 0.0237543. | [cohomology_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/cohomology_results.json) |
| A15-07 | P1 two-loop RGE | VERIFIED_PASS | Own coefficients and own RK4 give α_s(M_Z) = 0.1207482 (Δ = 1.8e-7) and a crossing at 1.56128e16 GeV. The control's inputs are assumptions. | [rge_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/rge_results.json) |
| A15-08 | P1 no-scale | VERIFIED_PASS | sympy Wirtinger derivation from K and W: V = F/(2t)³ with F ≥ 0, flat only at F = 0, otherwise a runaway. The dilaton log-derivative matches. | [noscale_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/noscale_results.json) |
| A15-09 | P1 no-scale evidence | MINOR | Gate 4's code posits V = u/(2t)³, yet decision G4-04 cites "exact T derivatives". | [noscale_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/noscale_results.json) |
| A15-10 | P2 near-feasibility | VERIFIED_PASS | Phase-1 distance / \|b\| ≤ 3.1e-8 on R6, R8-fine and R8-default. The g0 = 50 control is exactly outside on all three grids. | [sdp_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/sdp_results.json) |
| A15-11 | P2 RHS | MINOR | Gate 4's RHS omits main's massless-dilaton vector v_dil, which is 3.5–8.6 % of \|b\|. Both RHS are equally near-feasible. | [sdp_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/sdp_results.json) |
| A15-12 | P2 inside vs outside | OPEN | No exact Farkas certificate and no exact primal. τ* < 0, and the Farkas optimum → 0⁺ linearly in η. | [sdp_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/sdp_results.json) |
| A15-13 | P3 Lean mechanics | VERIFIED_PASS | Compiles offline (v4.36.0) with 0 warnings and 0 sorry. Axioms ⊆ {propext, Quot.sound}. 10 / 10 mutations killed. | [lean_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/lean_results.json) |
| A15-14 | P3 integral_chern_anomaly | MINOR | The Int hypotheses 12·x = 0 encode x = 0, so the geometric input is assumed (A15-05 supports it). | [lean_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/lean_results.json) |
| A15-15 | side: string scale | MINOR | G_N = α'g²/(8π) should be α'g²/(32π). Correct values: M_s = 8.63e17 GeV (not 1.73e18) and v < 25 (not 6.25). | [string_scale_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/string_scale_results.json) |

Severity counts: 1 CRITICAL, 1 MAJOR, 4 MINOR, 8 VERIFIED_PASS, 1 OPEN. OPEN is not a grade. Gate 4 made no inside/outside claim; it said "numerical near-feasibility", which is correct.

![Gate 4 sub-audit figure](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/figures/gate4_subaudit.png)

Figure: [PDF](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/figures/gate4_subaudit.pdf).

- **Panel a.** The doublet and triplet pairs from H^1(∧²V*) for the (3,4) kernel at each Wilson-line choice k, under the two twist rules. With the +2 rule, k = 4 gives a clean pair; with the −2 rule it gives a lone triplet.
- **Panel b.** The phase-1 distance of each right-hand side to main's finite cone. The tree points sit at the 1e-8 floor; the g0 = 50 control is at 1e-2 with an exact separator.

## Probe 1: the BCDD construction

### Convention, fixed end to end (lead requirement a)

- **Generator.** g permutes the toric divisors by BCDD Eq. (2.6) (1→9→2→10→3→11→4→12→5→7→6→8), so A_N v_i = v_σ(i). It acts on sections by (g·s)(x) = Ψ(s(g⁻¹x)).
- **Characters.** "Character n" means g·s = e^{iπn/6}·s.
- **Operations on characters.**
  - Dualisation negates characters (contragredient).
  - Tensor products and ∧² add characters.
- **Determinant character.** Computed from the defining sequences, not assumed:
  - The 12-cycle on the six-plus-six line-bundle summands is an odd permutation, so the summands contribute the sign character 6.
  - The Euler characters E8 = {0,2,3,4,6,8,9,10} sum to 6 mod 12.
  - Together these give det V_u = n1 + n2 on every Table 2 branch.
- **Twist.** Hence V = V_u ⊗ χ(ñ) with ñ = 7(n1+n2) is SU(5) on every branch (5ñ + n1 + n2 ≡ 0).
- **Consequence.** ∧²V* = ∧²V_u* ⊗ χ(−2ñ).

### +2 or −2 (lead requirement b)

**I agree with −2ñ, not the +2 of BCDD Eq. (4.16).** Two independent reasons:

1. **The determinant.** V carries +ñ, and dualising then taking ∧² gives −2ñ. For (3,4), ñ = 1, so the shift is −2 ≡ 10, and the raw characters {10, 11} become {8, 9}.
2. **The Serre-duality cross-check.** The dual-side 10-sector computation must reproduce the H^1(V*) extras that Serre duality requires: {1, 2, 3, 5, 9, 11} for (3,4).
   - With the −ñ twist on V* it gives exactly {1, 2, 3, 5, 9, 11}.
   - With +ñ it gives {1, 3, 4, 5, 7, 11}.

   This test does not use Eq. (4.16) at all.

### Consequences at k = 4

Wilson charges: doublet 3k, triplet 10k.

| | +2 (paper, Gate 4) | −2 (this audit) |
| --- | --- | --- |
| ∧²V* characters | {0, 1} | {8, 9} |
| Higgs-doublet pairs | 1 | 0 |
| colour-triplet pairs | 0 | 1 |
| full 5-sector (d^c-like, L/H_d, H_u, triplets) | (3, 4, 1, 0) | (4, 3, 0, 1) |
| BCDD Table 3 models | reproduced exactly | none |

Under the −2 rule the doublet-only split moves to k ∈ {1, 5, 9}. At those k the rest of the spectrum fails, so no Table 3 model survives. Gate4AuditTwist.lean pins this arithmetic for both rules; Lean does not settle the sign.

### Independence (lead requirement c)

I finished my own twist-sign computation and fingerprinted cohomology_results.json (sha256 `79adba51…`, 2026-12-03T01:11Z) before opening the Track 15C report. I read that report only afterwards. It agrees with me:

- raw kernel 10 ⊕ 11;
- det character 7;
- V twisted by χ1;
- χ(−2) giving {8, 9}: 0 Higgs pairs and 1 triplet pair.

Later additions to cohomology_results.json, made after the fingerprint, are:

- the full 5-sector rows;
- the per-k table;
- the transpose flag.

I did not audit the 15C report beyond this comparison.

### Other probe-1 items

**Characters, Table 2, H^0(F), H^1(V).** All recomputed from Eq. (2.6) and the Q' relations:

- Q' is a Z-basis of the relation lattice (SNF 1^8).
- The H^{1,1} characters are {0,2,3,4,6,8,9,10}.
- All 43 Table 2 rows match.

**Smith form.**

- The integral action on H_2 of the toric lattice has order 12.
- SNF(g − I) = SNF(g⁻¹ − I) = SNF(gᵀ − I) = (1^7, 0). So the coinvariants are Z with no torsion, and Cartan–Leray gives H_2(X, Z) ≅ Z and H^4 ≅ Z.
- Gate 4's stored action matrix is the transpose of mine. It is the same map, written with column images instead of row images.

**E8' → D8.**

- All 240 roots are enumerated. The shift (0^7, 1) has order 2 and keeps 112 roots, which are the D8 roots; 128 are projected out.
- That gives 120 generators, 480 D8 helicities and 992 E8 helicities.
- Kac labels with marks (1,2,3,4,6,5,4,3,2): 270 classes, 262 with a U(1), 236 faithful, 7 nontrivial semisimple; D8 has the best min h∨ = 14.
- Λ/M = 0.0237543 (D8) and 0.1745875 (E8) at α = 1/25.

**Two-loop running.**

- **Method.** Coefficients re-derived from field content (b_SM = (41/10, −19/6, −7), b_MSSM = (33/5, 1, −3)), plus the standard two-loop B and C matrices. Own fixed-step RK4; step halving changes the result by 4e-14.
- **Recomputed values.**

  | Quantity | Gate 4 | This audit |
  | --- | --- | --- |
  | α_s(M_Z) | 0.120748 | 0.1207482 |
  | sin²θ_W | 0.231225 | 0.2312251 |
  | α1–α2 crossing (GeV) | 1.5613e16 | 1.56128e16 |
  | a3⁻¹ − a1⁻¹ | 0.19457 | 0.1945685 |

- **Assumptions (not outputs of the vacuum).** Boundary data α_em⁻¹ = 127.955, sin²θ_W = 0.2312, α_s = 0.1180; one common 1 TeV SUSY threshold; tan β = 10; approximate M_Z Yukawas (0.99, 0.016, 0.010); one-loop MSbar → DRbar shift; tree Yukawa matching; no string, KK, Wilson-line or hidden thresholds; three-way equality imposed at the field-theory crossing.
- **Sensitivity.** α_s ranges over 0.1104–0.1230. One-loop gauge running gives 0.1104; M_SUSY from 0.5 to 10 TeV gives 0.1230–0.1137.
- **Reading.** This is a correct control calculation, not a prediction of the Z12 vacuum.

**No-scale.**

- **Setup.** sympy treats S, S̄, T, T̄, U, Ū as independent symbols. K = −log(S+S̄) − 3log(T+T̄) + k(U,Ū) with a generic k; W = W(S,U) is generic.
- **Derived results.**
  - The metric is block-diagonal.
  - The T block gives exactly +3|W|².
  - V·(T+T̄)³ is T-independent and equals F = e^k[(S+S̄)|D_SW|² + k^{UŪ}|D_UW|²/(S+S̄)] ≥ 0.
  - ∂_tV = −3V/t, so a stationary point needs F = 0, where ∂²_tV = 0. Hence there is no positive-definite Hessian, and the T axion is absent.
  - For W = A e^{−aS} with U frozen, V ∝ e^{−2as}(1+2as)²/(2s) and d log V/ds = −(4a²s²+1)/[s(2as+1)] < 0. This matches Gate 4 exactly.
- **Scope.** Tree K with one overall T, W independent of T, no D-terms, and no T-dependent α' or threshold corrections.

## Probe 2: Attack 1 cone membership

**Setup.**

- **Systems.** Built with main's `exact_sum_rules_4d.py` (sha256 `71261fff…`, checked at run time) in coupled mode, with p_IR = 0.01 and p_max = 0.995, then equilibrated by main's own routine.

  | Grid | Source | n_m2 | n_b | j_max | Scalars | 2×2 PSD blocks | Equations |
  | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
  | R = 6 | Gate 4's grid | 6 | 8 | 8 | 1867 | 783 | 45 |
  | R = 8 | Gate 4's fine grid | 48 | 72 | 40 | 4523 | 2111 | 57 |
  | R = 8 | main's default | 100 | 160 | 40 | 5543 | 2591 | 57 |

- **Formulations** (own Clarabel code, main's SOC convention for the blocks):
  - the phase-1 distance;
  - the uniform margin τ*;
  - a strict Farkas LP with exact Fraction verification;
  - an exact rational correction of the phase-1 point.

| grid | RHS | phase-1 / \|b\| | τ* | Farkas min b̂·y (η = 1e-9) | exact correction / weight |
| --- | --- | --- | --- | --- | --- |
| R6 | Gate 4 (no dilaton) | 1.18e-8 | −2.2e-5 | +1.6e-7 | 22 (fails) |
| R6 | with v_dil (main) | 1.09e-8 | −2.0e-5 | +1.6e-7 | 13 (fails) |
| R8 fine | Gate 4 | 1.35e-8 | −7.2e-4 | +6.7e-7 | 348 (fails) |
| R8 fine | with v_dil | 7.4e-9 | −7.1e-4 | +8.3e-7 | 526 (fails) |
| R8 default | Gate 4 | 1.18e-8 | −5.4e-4 | +6.3e-7 | 151 (fails) |
| R8 default | with v_dil | 4.9e-9 | −5.5e-4 | +6.3e-7 | 47 (fails) |
| all three | g0 = 50 control | 1.5e-2 – 2.0e-2 | −0.04 to −0.07 | < 0 | exact Farkas: b·y = −45.56 / −86.59 / −104.6 |

**Reading.**

- **Positive control works.** The exact-certificate machinery certifies the g0 = 50 control outside on every grid. All checks run in Fractions over the float64 data, read as exact dyadics:
  - every scalar row is ≥ 0;
  - every 2×2 block passes A, B ≥ 0 and 4AB ≥ C²;
  - b·y < 0.
- **No separator for the tree points.** The strict Farkas optimum is positive and falls roughly linearly to 0 as η → 0, which is the behaviour expected for a point in the closed cone (field farkas_eta_scan).
- **No interior point either.** The uniform margin is negative. The tree RHS has b = 0 on rows whose coefficients are almost sign-definite (for example db3: every scalar and 0p coefficient is ≤ 0, and the largest 4p coefficient is +3.3e-3). That pins feasible points to a near-face.
- **The exact correction fails.** Projecting the float phase-1 point back onto E x = b in exact arithmetic needs corrections 13–526 times larger than the basis weights.

**Verdict.** **Undecided: boundary-degenerate, with no exact certificate either way.** The numerical signs favour membership in the closed cone within about 1e-8. Gate 4's own wording ("numerical near-feasibility, not exact primal witnesses") is accurate.

**Mislabelled RHS (A15-11).** Gate 4's RHS, v_pole + g0·v_g0, omits main's massless-dilaton vector v_dil. The heterotic UV point in `build_heterotic_uv_mp` carries this vector (c1 += ∫p²/2, c5 += 1). Its norm is 3.5 %, 8.6 % and 7.3 % of |b| on the three grids. It changes no verdict here, but the tested point is not main's heterotic point.

## Probe 3: Lean

**Compilation.**

- Gate4.lean (sha-pinned via `git show`) compiles offline with Lean v4.36.0: return code 0, 0 warnings, no sorry, no native_decide.
- `#print axioms` gives:
  - no axioms for 6 theorems;
  - propext for coinvariant_integral_basis and eft_control_yukawas_rank_three;
  - propext and Quot.sound for integral_chern_anomaly.

**Mutations.** Each mutation is a single textual edit and breaks its target theorem (10 / 10 killed): kernel, −2 rule, basis inverse, Chern roots, dropped hypothesis, twist, Euler characters, hypercharge, Yukawa rank, D8 count.

**Content review.**

- **doublet_triplet_splitting** decides arithmetic on a hard-coded kernel and a hard-coded +2(n1+n2) shift. It therefore certifies the input choice, not the Higgs count (A15-02). Gate 4's prose does say "given the published cohomology data". Its decision G4-01 and its headline still state the Higgs pair as established.
- **integral_chern_anomaly** is satisfiable (instantiated at 0), so it is not vacuous. But its Int hypotheses 12·x = 0 already force x = 0, so the integral content, that H^4 is torsion-free and ℓ² is 12-torsion, is assumed rather than proved. A15-05 independently supports that input.
- **hidden_d8_counts** is arithmetic only; the projection itself is checked in Python (A15-06).
- **eft_control_yukawas_rank_three** checks the rank of chosen control textures, not of Yukawas computed from the vacuum.

**This audit's own Lean file.** Gate4AuditTwist.lean compiles (pure Init, 0 warnings, no axioms at all) and states the counts under both twist rules, including split_ks = [4, 8] for +2 and [1, 5, 9] for −2.

## Report wording

| Gate 4 wording | Assessment |
| --- | --- |
| "verified" (G4-01, Higgs pair) | Not supported (A15-01, A15-02). |
| "verified" (G4-02, integral anomaly) | Supported for the integral class, given A15-05. Gate 4 itself says the differential / B-field matching is open. |
| "exact T derivatives" (G4-04) | The conclusion is right, but the code posits the potential (A15-09). |
| "proof", "certified" | Not found in the Gate 4 report; "derived" appears only as "float-derived matrices" (Gate 0 verifier). |

The probe-2 paragraph is correctly hedged.

## Release blockers

1. **The (3,4,4) visible spectrum.** Gate 4's headline Higgs pair rests on the +2 twist of BCDD Eq. (4.16). One end-to-end convention gives −2, which yields 0 Higgs pairs and 1 triplet pair. Nothing downstream should cite "one visible Higgs pair" until one of the following is done:
   - an explicit equivariant computation of H^1(X, ∧²V*) with the Z12 linearisation written out in a second, independent convention;
   - a fix from the BCDD authors or an erratum;
   - an adjudication of Track 15C.
2. **Decision G4-01** must be downgraded from "verified".

My recommendation is HOLD on the branch. Declaring it killed is the user's call (escalation gate ii).

## Honest Open Limits

1. **The sign.** I settled it within one convention, cross-checked by the determinant and by Serre duality on the 10 sector. I did not recompute H^1(∧²V*) directly as an equivariant sheaf-cohomology group on the quotient (for example with a computer-algebra Čech complex). If BCDD's Eq. (4.16) uses a different linearisation of ∧²V_u* that is not the one induced from V_u, the +2 could be consistent. I found no such convention that also passes the Serre test.
2. **The 18→21 map.** I derived it as c_ij ↦ λ_ij ℓ_iℓ_j from the Koszul and connecting maps and checked it against every published intermediate number. It is still a model of BCDD's map, not their code.
3. **Probe 2.** The exact question is open. Both exact routes (rational Farkas, rational primal correction) fail for the tree points. A face-restricted exact primal, which identifies the near-face and solves on it, is the next step. Every statement concerns main's finite sampled cone at R = 6 and R = 8, not the continuum.
4. **RGE.** I verified the arithmetic, not the physics. No Z12-specific thresholds were computed.
5. **No-scale.** Tree-level only. No statement about α', threshold or non-perturbative T dependence.
6. **Lean.** It certifies the arithmetic it is given; no geometric input is formalised.
7. **Paper version.** Only arXiv v1 was consulted; no erratum is listed. I did not contact the authors.
8. **Overall scope.** This audit says nothing about full gravitational consistency. Paper I's and Paper II's nonlinear regulators were not touched or compared.

## Reproduction

All commands run from this folder with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`:

```
python3 probe_cohomology.py                      # ~3 s
python3 sdp_build_cache.py --cache CACHE         # ~100 s, main's builder
python3 probe_sdp.py --cache CACHE               # ~5 min
python3 probe_rge.py ; python3 probe_noscale.py ; python3 probe_string_scale.py
python3 probe_lean.py --work WORKDIR             # ~40 s, offline Lean v4.36.0
python3 build_ledger.py ; python3 make_figures.py
python3 -m pytest -p no:cacheprovider -W error test_wave15_track15a_gate4.py
```

Files: [audit_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/audit_results.json), [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/decisions.tsv), [Gate4AuditTwist.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate4-subaudit-2026-12-02/Gate4AuditTwist.lean).
