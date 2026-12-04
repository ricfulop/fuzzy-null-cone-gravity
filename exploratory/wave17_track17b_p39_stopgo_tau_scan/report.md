# Wave 17 Track 17B: P₃₉ stop/go (6G₄ mod 3) and the τ_* base scan

Author model claude-opus-5.5 (effort xhigh). Date 2026-12-03. Branch `research/wave17-track17b-p39-stopgo-tau-scan-2026-12-03`, from clean `main` 35f67a9beda43ede9f3e26620517ffbb4a975e1b. Brief `task_17b.md`, sha256 56fd9909d5f7b5c142ed860a3094913b22d168f26550f34f3b91ddcc74933250. Local CPU only; $0 remote spend.

## Verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| Task 1: stop/go, 6G₄ ∈ 3(H⁴(Y,ℤ)/tors) on the pinned P39 | **OPEN** | x = G₄ + c₂/2 ∈ L^#, x ∉ L, order 3 mod L, x ≡ S_Q/3 mod L. Every cycle we can write down pairs integrally with x. The remaining test is exactly the 3-torsion of H₅(X₅∖Y; ℤ). Cheapest decisive route: R1, 5–10 agent-days, < 10 CPU core-hours |
| Task 2: τ_* over the FRSTs of polytope #39 | **COMPLETE**: τ_* = 84 on the unique FRST | 4 facets, fine triangulation counts [1,1,1,1] (two independent enumerations), 1 fine star triangulation, which is regular and is the pinned 16A fan. τ_* = 84 is exact for both the Mori and the all-curve variant; 10 of 10 Mori generators bind at J_* |
| Task 3: τ_* over the QSM bases (K̄³ ∈ {6,10,18,30}) | **PASS** | 3 bases certified with τ_* ≤ 24, all K̄³ = 30, h¹¹ = 6: KS410_T2 = 21, KS356_T0 = 24, KS420_T2 = 24. Global minimum 21. Lean-certified; necessary three-family flux checks pass (N_D3 = 30) |
| Task 4: GV / rigidity fallback for the 10 P39 binding curves | **NOT TRIGGERED** | The brief runs it only if no base reaches ≤ 24 |

The τ_* PASS is a statement about the toric quantity τ_*(B) only. It does not make any of these bases a working model: G₄ integrality on the hit bases is undecided (order 5 mod L), and the dimension-4 operators of erratum 13 stay on any base.

## Findings by severity

| Label | Finding |
|---|---|
| MAJOR | **P39 cannot be re-triangulated below 84.** Its polytope (Sage polytopes_db index 744; polar of 743) has exactly one fine star triangulation, which is regular and is the pinned fan. τ_*(P39) = 84 is certified both ways for the Mori generators and for all 17 torus-invariant curve classes. Any route to τ ≤ 24 needs a different base (scope: the J·C ≥ 1 normalisation of the brief; erratum 10). |
| MAJOR | **Three certified bases with τ_* ≤ 24, all K̄³ = 30**: Sage 410 (FRST T2) τ_* = 21, Sage 356 (FRST T0) τ_* = 24, Sage 420 (FRST T2) τ_* = 24. Each is an exhaustively enumerated polytope. The value is exact (vertex + Handelman certificate), re-derived from the stored fan, and proved in Lean. Necessary three-family flux conditions pass on each (λ = 3/5, χ = 3 for all five matter curves, N_D3 = 30, x ∈ L^#, Wu parity). |
| MAJOR | **Stop/go stays OPEN**, with an exact reduction. Integrality ⟺ [x] ∈ Sat(L)/L ⟺ S_Q · z ≡ 0 mod 3 for all z ∈ H₄(Y,ℤ). tors(H⁴(Y)/L) ≅ tors H₅(X₅∖Y; ℤ), and the affine part contributes no torsion (Hamm/Karčjauskas). Any 3-torsion must therefore come from the exceptional strata of X₅ → X₅'. |
| MAJOR | **A τ PASS does not carry C4 or integrality.** On every hit base x has order 5 mod L (not 3 as on P39), so G₄ integrality there is a new open problem. Erratum 13 still applies: the dimension-4 operators LQD, LLE and UDD are realized in the plain QSM, and a different base keeps that problem. |
| MINOR | QSM "polytope #39" is not Sage index 39. The P39 fan polytope is Sage 744 via [[0,−2,−1],[0,−3,−2],[1,0,0]]; Sage 39 has vertices (1,0,0),(0,1,0),(2,1,0),(0,0,1),(−2,−2,−1). |
| MINOR | The exact upper-bound walk stopped at a non-global vertex on 16 of 8492 FRSTs (q is indefinite). The exact lower bound was tight on 15 of them, and recover() closed each one with an exactly feasible candidate, the walls minimiser (Sage 1832 T6: 132 → 124, Sage 2186 T9: 142 → 141, Sage 2187 T1: 136 → 134, Sage 2222 T1: 170 → 158, Sage 2570 T7: 175 → 174, …). Sage 4294 T2 (K̄³ = 10) remains an exact bracket 7636/3 ≤ τ_* ≤ 2548: recover() (walls minimiser, then seeds 1–3 with 32 starts each) and an exploratory probe (further seeds with 64 starts each, about 4 minutes, not part of the pipeline) all return 2548, so the degree-2 certificate is probably not tight there. All of these values are far above every threshold (D21). |
| MINOR | Process: a stale scan runner (loaded with the pre-fix sampler) ran concurrently with the restart for about 20 minutes. It was killed, all family-18 rows were dropped, and families 18, 10 and 6 were re-run with one runner (D12). The test suite checks that every polytope appears exactly once. |
| VERIFIED_PASS | The all-curve ('walls') variant gives the same τ_* as the Mori generators on all 8491 certified scanned FRSTs, on P39 and on every hit; on the bracketed row both upper bounds are 2548. The brief's quantity is the Mori one. |
| VERIFIED_PASS | P39 reproduces Wave 16 exactly: K̄³ = 18, c₁c₂ = 24, h¹¹ = 8, χ(Y) = 558, N_D3 = 22 (conditional), three families. L has rank 33, Smith invariants [2,2,2,2,6,6,30,30,90], disc 46,656,000 and 3-part [3,3,3,3,9]. x·x = 148, x·c₂ = 312, G₄² = 5/2. |
| VERIFIED_PASS | The facet enumerator matches a brute-force subset search on all P39 facets and gives 64 triangulations of the 3×3 grid. Family sizes are 274/373/54/7 = 708, and every polytope is visited exactly once. The scan's own row for Sage 744 reproduces τ_* = 84 independently. |
| VERIFIED_PASS | Lean 4.36.0, pure Init: 37 theorems, exit 0, 0 warnings, 0 sorry, no native_decide, axioms {propext, Classical.choice, Quot.sound}, 8/8 mutations live. |
| VERIFIED_PASS | 8491 of 8492 projective scanned FRSTs have exact τ_* (upper bound = Handelman lower bound); the remaining 1 is an exact bracket far above 84. The global minimum 21 is certified against every row's exact lower bound (global_min_is_certified = True). |
| OPEN | Task 1 verdict (above); integrality on the hit bases (order 5); sampled polytopes are not exhaustively enumerated (608 of 708 polytopes sampled). |
| CRITICAL | None. |

## Task 1: stop/go (6G₄ mod 3) on the pinned P39

**Set-up (exact).** Y is the F11 hypersurface in X₅ = B × F11 over the pinned fan (B.46)–(B.47). G₄ = 5/6·(matter flux) + 1/6·K̄·Shioda, which equals (B.7)/18; (B.6) has a sign typo (erratum 11). Flux quantization asks that x = G₄ + c₂/2 be integral. Because 3x ∈ L ⊂ H⁴(Y,ℤ) and c₂ is integral, 6G₄ ∈ 3(H⁴/tors) ⟺ x ∈ H⁴(Y,ℤ)/tors. L is the ℤ-span of the 171 products D_I·D_J restricted to Y.

**Computed (exact; `p39_stopgo.py`, `fourfold.py`).**
- L has rank 33, Smith invariants [2,2,2,2,6,6,30,30,90] and |disc| = 46,656,000. The discriminant group has 3-part ℤ/3⁴ × ℤ/9.
- x ∈ L^# (pairs integrally with every toric product), x ∉ L, 3x ∈ L, and the order of x mod L is 3. G₄ has order 6 mod L.
- x ≡ S_Q/3 mod L exactly, with S_Q = (K̄ − e₁)·e₄, and likewise for all five matter surfaces. S_Q ∉ 3L, while S_Q/3 ∈ L^#.
- Necessary conditions inside L: x·x = 148 ∈ ℤ, x·c₂ = 312, and x·x − x·c₂ is even (Wu). G₄² = 5/2 and N_D3 = 558/24 − 5/4 = 22.

**Route (a): integral 4-cycles outside L.** Each pairing is reported in `p39_stopgo.json`.
1. The 36 split Cartan surfaces c_k × ℙ¹_j over D8 and D10 (j = u, e₂ over the SU(3) stack V(s9); j = e₁ over the SU(2) stack V(s3)): every pairing with x is 0.
2. Cartan bundles σ × ℙ¹_j for every σ ∈ H₂(S_j, ℤ): x·(σ × ℙ¹_j) = α_j·σ with α_j = 0. This is exact on a nondegenerate rank-14 span (23 generators) containing the hyperplane class. The analytic step (α_j lies in the image of H²(B,ℚ), Hodge index) extends it to all σ, transcendental classes included.
3. All of H₄(π⁻¹(D_i), ℤ) for i = 1..11: S_Q|_{W_i} = (K̄²·D_i)·c_Q with K̄²·D_i ∈ {0, 3, 6}, so every pairing is a multiple of 3. This includes the p_g = 5 transcendental part over D8 and D10.
4. The five matter surfaces and their fibral split components are toric products in L, so their pairings are integral.

Every cycle we can write explicitly therefore pairs integrally with x. This is X16A §1's "zero reduction" side, but only on the subgroup these cycles generate. It is not a proof of integrality, because those cycles need not generate H₄(Y,ℤ).

**Route (b): integral representative.** x is not exhibited as an integral class: S_Q/3 would have to be integral, and no integral class congruent to x mod L appears among the products, the Cartan surfaces or the matter surfaces.

**Route (c): saturation via unimodularity.** H⁴(Y,ℤ)/tors is unimodular, and Sat(L)/L ⊂ L^#/L is isotropic for the discriminant form. That is consistent with [x] ∈ Sat(L)/L (x·x = 148 ∈ ℤ, isotropic), but it does not decide membership.

**Route (d): finite field / étale.** Not feasible: b₄ = 546, and point counts give no integral cycle-class information without a separate torsion argument.

**Exact remaining gap.** Topologically, tors(H⁴(Y,ℤ)/L) ≅ tors H₅(X₅∖Y; ℤ), from the long exact sequence of (X₅, Y), H⁵(X₅) = 0 and Lefschetz duality. X₅∖Y resolves the affine variety X₅'∖Y' (anticanonical model), whose H₅ is free (Hamm/Karčjauskas). So:

- **STOP** iff H₅(X₅∖Y; ℤ) has no 3-torsion containing the image of [x];
- **GO** iff it does.

Any such 3-torsion lives over the singular strata of X₅' = B' × F': the A₂ along the v6–v11 edge, the A₂ and A₁ points of F', and the four facet-interior points.

**Cheapest remaining route.** R1: a stratified Mayer–Vietoris computation of tors H₅(X₅∖Y; ℤ)₃ over those exceptional strata. It is decisive both ways and costs about 5–10 agent-days of exact integer homology bookkeeping, under 10 CPU core-hours, $0 GPU. The alternatives are R2 (Leray with I₂/I₃ monodromy coinvariants, 2–4 agent-weeks), R3 (thimbles, which can only certify STOP) and R4 (étale, not feasible).

**Recommendation.** Keep P39 on HOLD for the stop/go. Neither GO nor STOP is certified, so no KILL is recommended on this evidence. N_D3 = 22 stays conditional (erratum 11).

## Task 2: τ_* over the FRSTs of the P39 polytope

- **Definition.** τ_*(B) = min{½K̄·J² : J·C ≥ 1 for all Mori generators C}. Variant 'walls': the same with all torus-invariant curve classes.
- **Enumeration (complete).** The P39 polytope has 4 facets:
  - {1..6}, normal (−1,−1,−1);
  - {1,2,3,7,9,11};
  - {1,6,8,10,11};
  - {3,6,8,10,11}.

  Each has exactly one fine triangulation, according to both the advancing-front search and the independent brute-force subset search. So there is 1 fine star triangulation; it is regular (ample witness found exactly) and equals the pinned 16A fan. The polytope has 4 lattice automorphisms.
- **Result.**
  - τ_* = 84 exactly, for both the Mori (10 generators) and the walls (17 classes) variants, by exact double description and by the Handelman certificate.
  - P has a single vertex, J_* = D3 + D5 + 3D6 + D7 + 3D8 + 3D9 + 4D10 + 6D11, equal to 16A's (1,1,3,1,3,3,4,6) on D1, D5, …, D11 since D1 ∼ D3. All 10 Mori generators bind, i.e. J_* is the apex of P = J_* + Nef.
  - Binding curves (1-based 2-cones): {1,5}/{3,5}, {1,7}/{3,7}, {1,11}/{3,11}, {1,10}/{3,10}, {1,9}/{3,9}, {1,2}/{2,3}, {1,8}/{3,8}, {1,6}/{3,6}, {1,4}/{3,4}, {2,4}/{2,7}.

## Task 3: τ_* over the QSM bases

**Families.** In the Kreuzer–Skarke 3D list (Sage polytopes_db-20170220), K̄³ = 2·|∂(polar)| − 4 gives 274 polytopes for K̄³ = 30, 373 for 18, 54 for 10 and 7 for 6 (708 total). Every one is visited.

**Sampling rule (fixed, seeded).**
- Fine facet triangulations are enumerated exhaustively, up to 2000 per facet.
- **Exhaustive mode.** If the product of facet counts is ≤ 48 and no facet hits the cap, every fine star triangulation is built and its regularity decided exactly, giving a complete per-polytope result.
- **Sampled mode.** Otherwise, 300 seeded height draws are made (seed = Sage index), with h(p) = s·10⁴·|p|² + U[0,10⁶) and s ∈ {8,16,32,64,128,512}. The first KEEP automorphism classes are kept, KEEP = {30: 12, 18: 12, 10: 6, 6: 6}.
- Every kept FRST gets an exact τ_* (upper bound = lower bound), except one exact bracket (Sage 4294 T2, 7636/3 ≤ τ_* ≤ 2548).

| K̄³ | polytopes | exhaustive / sampled | FRSTs analysed (projective) | min τ_* (argmin) | per-polytope min: median, q90 | polytopes with min ≤ 24 / ≤ 26 / ≤ 84 | status |
|---|---|---|---|---|---|---|---|
| 30 | 274 | 84 / 190 | 3719 (3713) | 21 (Sage 410 T2) | 146, 713 | 3 / 3 / 70 | HIT: certified tau_* <= 24 on at least one FRST |
| 18 | 373 | 16 / 357 | 4413 (4413) | 30 (Sage 768 T0) | 198, 727 | 0 / 0 / 38 | all analysed FRSTs certified tau_* > 26 (exact lower bounds) (scoped: enumeration incomplete on sampled polytopes) |
| 10 | 54 | 0 / 54 | 324 (324) | 161 (Sage 4006 T0) | 1883/4, 1242 | 0 / 0 / 0 | all analysed FRSTs certified tau_* > 26 (exact lower bounds) (scoped: enumeration incomplete on sampled polytopes) |
| 6 | 7 | 0 / 7 | 42 (42) | 306 (Sage 4283 T5) | 399, 2949 | 0 / 0 / 0 | all analysed FRSTs certified tau_* > 26 (exact lower bounds) (scoped: enumeration incomplete on sampled polytopes) |

Non-projective (non-regular) fine star triangulations met in exhaustive mode: 6 (K̄³ = 30), 0 (K̄³ = 18), 0 (K̄³ = 10), 0 (K̄³ = 6). Facet cap hit on 102 polytopes (all sampled).

![τ_* per family](figures/tau_star_distribution.png)

*Figure: (a) τ_* of every analysed FRST (grey) and per-polytope minimum (colour), log scale; dashed: target 24, dotted: P39 value 84. (b) Empirical CDF over polytopes of the per-polytope minimum. Exact values; one deterministic sample per sampled polytope.*

**Hits (τ_* ≤ 24), all certified, all from exhaustively enumerated polytopes.** Divisor indices are 0-based into the stored points; full data are in `tau_star_scan.json` → `hits_le_24` and `results/hit_bases.json`.

| Base | Sage idx / FRST | h¹¹, c₁c₂ | Mori gens / wall classes | τ_* | J_* (divisor form) | binding gens | χ(Y) | λ | N_D3 | x mod L | Lean |
|---|---|---|---|---|---|---|---|---|---|---|---|
| KS410_T2 | 410 / T2 (exhaustive) | 6, 24 | 11 / 13 | **21** | D3 + D4 + 2D5 + 2D6 + 3D7 + 3D8 | 10 | 738 | 3/5 | 30 | order 5 | yes |
| KS356_T0 | 356 / T0 (exhaustive) | 6, 24 | 8 / 8 | **24** | D2 + D3 + D5 + 2D6 + 3D7 + 3D8 | 6 | 738 | 3/5 | 30 | order 5 | yes |
| KS420_T2 | 420 / T2 (exhaustive) | 6, 24 | 9 / 15 | **24** | D3 + D4 + 2D5 + 2D6 + 3D7 + 3D8 | 9 | 738 | 3/5 | 30 | order 5 | yes |

- **Stack volumes.** The SU(3) and SU(2) stacks V(s9) and V(s3) are both in |K̄|, so at J_* their volume is ½K̄·J_*² = τ_*. The per-divisor volumes ½J_*²·D_a are listed in the JSON.
- **Three-family flux (necessary pairings only).** On each hit, the X16A flux g gives chirality 5 at λ = 1. The three-family line is G₄ = (3/5)·g (λ = 18/K̄³), which gives χ = 3 for Q, L/H, u, d and e, N_D3 = 12 + 5K̄³/8 − 45/(2K̄³) = 30, transversality, x ∈ L^# and the Wu parity. x has order 5 mod L, and x − S_Q/3 ∉ L. So G₄ integrality on these bases is a separate open question, not settled by anything here.
- **Lattice data.** L has rank 37 on all three bases. KS356 and KS410 share Smith invariants [2⁹,10⁶,50,150]; KS420 has [3⁴,15,135³,1350].

## Certified (exact or rigorous)

- **P39 FRST enumeration.** Complete: two independent facet enumerations, and exact regularity.
- **τ_* values.**
  - Every τ_* value in this report and in the handoff is exact, with upper bound = lower bound, except the one bracketed row (Sage 4294 T2). The upper bound is an exact feasible vertex and the lower bound is an exact Handelman/copositive identity in rationals.
  - P39 and the three hits are re-derived from the stored fans in `tau_certify.py` and proved in Lean: feasibility, value and the certificate identity, which implies ½K̄·J² ≥ τ_* for every rational J satisfying the listed constraints.
  - 8491 of 8492 projective scanned FRSTs carry exact upper = lower bounds, and one carries an exact bracket. Certificates are recomputable by tau_scan.py and are stored for P39 and the hits. Every 'no FRST ≤ 26' statement uses exact lower bounds.
- **Stop/go lattice facts.** Rank, Smith invariants, discriminant, x ∈ L^#, x ∉ L, the order of x mod L, x ≡ S_Q/3, x·x, x·c₂ and Wu parity are exact (FLINT HNF/SNF and Fractions). The L-pairings are also in Lean on an exported ℤ-basis.
- **Route (a) cycle pairings.** The split Cartan and matter-surface pairings and the K̄²·D_i values are exact integer computations.
- **Analytic steps.** These are rigorous but not machine-checked: α_j in the image of H²(B,ℚ) (Hodge index on the rank-14 span), NS(W_i) toric when h^{2,0} = 0 and c_Q homologous in W_i, and the reduction tors(H⁴/L) ≅ tors H₅(X₅∖Y).

## Numerical (float-assisted or sample-based)

- Floats (scipy HiGHS) only *propose* LP vertices and certificate supports. Every accepted number is reconstructed and verified in exact rationals; no float enters a stated value.
- The family distributions (quantiles, fraction of polytopes below 84) depend on the sampling rule for the sampled polytopes. They describe the kept FRSTs, not all FRSTs.
- Absence of hits in the K̄³ = 18, 10 and 6 families is scoped to this enumeration (K̄³ = 18: 16 exhaustive, 357 sampled, min 30; K̄³ = 10: 0 exhaustive, 54 sampled, min 161; K̄³ = 6: 0 exhaustive, 7 sampled, min 306).

## Lean

- **File.** `lean/Track17B.lean`, generated by `make_lean.py` and checked by `lean_check.py`: 37 theorems, 0 warnings, 0 sorry, axioms = {propext, Classical.choice, Quot.sound}, 8/8 live mutations: P39 tau_* 84 -> 85 in the headline lower bound; P39 J_* first entry +1; P39 certificate mu_0 + 1; x.x = 148 -> 149; tx3 first entry + 1; KS356_T0 tau_* 24 -> 25; KS410_T2 tau_* 21 -> 22; KS420_T2 tau_* 24 -> 25.
- **What it proves.**
  - **Stop/go.** The Gram matrix GL on an exported ℤ-basis of L is 33×33 and symmetric. 3x is integral on that basis with GL·(3x) ≡ 0 mod 3, so x ∈ L^#, and 3x ≢ 0 mod 3, so x ∉ L. Also 3x − S_Q ≡ 0 mod 3, S_Q/3 ∈ L^# \ L, (3x)·GL·(3x) = 9·148, (3x)·GL·c₂ = 3·312, and Wu parity.
  - **τ_*.** For P39 and every hit: J_* is feasible on the listed Mori generators, K̄·J_*² = 2τ_*, and the expanded quadratic matches the matrix MK. The Handelman identity holds with μ, p ≥ 0, hence ½K̄·J² ≥ τ_* for all rational J with J·C_i ≥ 1.
- **What it does not prove.** The intersection numbers themselves, that the listed generators span the Mori cone, the discriminant of GL, and anything about cycles outside L. The OPEN verdict is not a Lean statement.

## Reproduction

- `python reproduce.py` re-runs every stage, with pinned packages and thread caps, and compares each regenerated JSON with the committed one (ignoring wall-clock `seconds`). `--no-scan` skips the ~30-minute scan.
- A full run of `python reproduce.py` on 2026-12-03, about 45 minutes on local CPU with the scan included, regenerated every output. All 9 compared files MATCH: results/p39_frst.json, results/p39_stopgo_raw.json, p39_stopgo.json, results/tau_scan_raw.jsonl, results/tau_certificates.json, results/hit_bases.json, results/lean_check.json, tau_star_scan.json and lean/Track17B.lean.
- Tests: `uv run --isolated --no-project --with pytest==9.0.1 --with numpy==2.5.5 --with scipy==1.18.1 --with python-flint==0.9.0 python -m pytest -p no:cacheprovider -W error -v test_track17b.py`.
- Provenance and downloads are in `data/MANIFEST.tsv`; methodological choices are in `decisions.tsv`.

## Honest Open Limits

1. **Stop/go is not decided.** The decisive object, tors H₅(X₅∖Y; ℤ)₃ over the exceptional strata, was not computed. N_D3 = 22 and the three-family QSM on P39 remain conditional on it.
2. **The τ_* hits are toric-geometry statements.** τ_* ≤ 24 says the stack volume can be ≤ 24 with every Mori curve of volume ≥ 1. It says nothing about moduli stabilisation, α_GUT, the full QSM spectrum, G₄ integrality (order 5 on the hits) or proton decay. A different base keeps the dimension-4 operators (erratum 13).
3. **Sampled polytopes are incomplete.** For sampled polytopes only up to KEEP FRST classes were analysed, so a lower τ_* on an unsampled FRST of a family-18/10/6 polytope is not excluded. Any "no hit" statement is scoped to the enumeration.
4. **The τ_* definition follows the brief** (Mori generators, J·C ≥ 1), which normalises curve volumes in string units. Another normalisation (e.g. c ≠ 1 in erratum 10's τ_K ≥ 84c²) rescales every number by c². These results never support "C1 fails in general".
5. **Lean covers arithmetic only.** It checks the certificate arithmetic on exported integers. The Mori cones, intersection numbers and lattice data come from exact Python (localization, FLINT) and are not formalised.
6. **One scanned row is only bracketed.** For Sage 4294 T2 (K̄³ = 10) we have 7636/3 ≤ τ_* ≤ 2548. The degree-2 Handelman certificate is not tight there, and no higher-degree certificate or full vertex enumeration was attempted (h¹¹ = 27, 47 Mori generators). It is far from every threshold.
7. **Yukawa-point surfaces were not built.** Route (a) did not separately construct surfaces over the Yukawa points. A flat fibration has none, because the fibres over points are curves, but flatness of the F11 fibration at those codimension-3 points was not re-verified here. The Lean file formalises the x·L pairings only; the zero pairings with the split Cartan surfaces and the Cartan-bundle classes α_j are exact Python results, not Lean theorems.
8. **Hit flux checks are necessary conditions only.** Chirality, tadpole, x ∈ L^# and Wu parity do not establish an actual QSM vacuum on these bases (root bundles, Higgs/d^c curve geometry and vector-like spectra were not computed).
