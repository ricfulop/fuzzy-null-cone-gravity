# Audit X23F | Independent audit of Track 23F (re-vacuum of the Kappl et al. ℤ₄^R orbifold, arXiv:1012.4574)

**Verdict.** Track 23F's S1 obstruction is **CONFIRMED** and strengthened to the whole symmetry group of X23D's search. X23D's A01 is **AMENDED**.

- **The escape exists but is no use.** Aligned component-level strata do escape D1 and S1: 7 ℤ₄^R and 130 parity witnesses, each verified exactly. Every one of them fails C2.
- **The recommendation (not a decision) is KILL_SCOPED, the model's second strike,** scoped to aligned component supports in X23D's group.
- **The strike is search-scoped, not structural.** The remnant group itself still allows a C2 pattern (one light Higgs pair, no light triplets).

| | |
|---|---|
| Auditor | claude-opus-5.5 (cross-family). Branch `research/wave23-audit-x23f-heterotic-z4r-revacuum-2026-12-04` from clean `main` `35f67a9` |
| Audited | Track 23F `aa6aabaeba29520d56e95413e45a57d36bdc1dc8` (design gate `24abaf6`, controls `f98c9bf`). X23D `6030ce7` (data only) |
| Compute | Local CPU only, about 1.0 core-hour of the 6 allowed. One process at a time, 2 threads, load below 6. $0 remote spend |

## Verdicts

`verdict.py` computes these from per-item grades and measured counts (erratum 51). Flipping a grade or a count moves them; the tests check this.

| Item | Verdict |
|---|---|
| S1 obstruction | **CONFIRMED** |
| X23D A01 | **AMENDED**: exact D-flat, fully breaking supports with an exact remnant do exist, but only at component level and with corrected supports. None passes C2. |
| Component-level search | Witnesses found: 7 ℤ₄^R (3000 runs, seeds 0–2999) and 130 parity (1500 runs, seeds 0–1499). C2-open: 0. Two C2-targeted ℤ₄^R campaigns found 0 witnesses in 2 × 1500 runs (seeds 0–1499 each). |
| The model (1012.4574) | **KILL_SCOPED** (recommended second strike). The scope is stated in §4c. |
| Track 23F overall | **UPHELD_SCOPE_AMENDED**: F04 is regraded, and the frozen class is 3 distinct strata, not 15. |

| Probe | Result | Label |
|---|---|---|
| 1 · S1 independently | All four contrasts reproduced on all 15 runs with integer certificates. The x fields all sit at one SU(3)_h triplet weight set. Both baryons are listed in all 15. | certified (exact integers) |
| 2 · Soundness | The eigenvector step is sound. X23D missed invariants that are nonzero automatically (forced by Plücker relations). On these strata the elementary formulation and the complete-invariant formulation agree. Weyl, centre and D4 actions cannot rescue the strata. | certified + argument |
| 3a · Escape strata | Aligned component witnesses exist; all 137 fail C2. The remnant-level screen allows C2 patterns, and the targeted searches found none. | exact checks on a randomised search |
| 3b · Other discrete actions | None supplies a strict parity outside X23D's group. | argument + literature |
| 3c · Two-strike | KILL_SCOPED recommended. The one in-model step left is a non-aligned support search, about 3 core-hours. | computed |
| 4 · D1 and controls | 15/15 D1 certificates verified, and the auxiliary-singlet step is valid. Published control: 7 / 5 / 3. F04's degree-7 triplet mass is confirmed. | exact; ranks mod two primes |
| 5 · Fallback 1102.3595 | Rank-2 Y_d and Y_e are protected at all orders by the exact ℤ₂, so that vacuum fails C3. The two-baryon risk is absent. Deprioritise the replay (about 2 core-hours). | printed-table reading + argument |
| 6 · Hygiene | 23F replay: 142 passed, Lean 4/4 theorems, 3/3 mutations rejected, outputs byte-identical. Its verdict is computed, not literal. | replay |

## Grades of Track 23F's findings

Audit tally: **1 CRITICAL / 0 MAJOR / 3 MINOR / 2 VERIFIED_PASS / 2 OPEN** (23F's own tally was 1/1/2/3/1).

| ID | 23F | Audit grade | Status | Note |
|---|---|---|---|---|
| F01 | CRITICAL | CRITICAL | CONFIRMED_STRENGTHENED | Holds for every element of X23D's group, not only the recorded ones |
| F02 | VERIFIED_PASS | VERIFIED_PASS | CONFIRMED | 15/15 certificates recomputed with this audit's own charges |
| F03 | VERIFIED_PASS | VERIFIED_PASS | CONFIRMED | Abelian rank 7, Higgs rank 5, triplet rank 3 |
| F04 | MAJOR | MINOR | REGRADED | The fact is confirmed and matches the source's (3.5). Its only consequence is moot. |
| F05 | MINOR | MINOR | CONFIRMED | Exact positive certificate on the 40 remaining invariants, rank 8 |
| F06 | VERIFIED_PASS | OPEN | NOT_REDERIVED | Replayed through 23F's tests only; moot |
| F07 | OPEN | OPEN | CONFIRMED | Narrowed by A04–A06 |
| F08 | MINOR | MINOR | CONFIRMED | Process breach as reported |

This audit's own findings (A01–A08) are listed in `findings.tsv`. The two MAJOR ones:

- **A01** (against X23D): its remnant test missed the invariants that Plücker relations force to be nonzero.
- **A04**: escape strata exist, but every witness fails C2.

The fallback finding A07 is also MAJOR.

## 1. Independent engine

The orbifold data come from Eqs. (E.1)–(E.5) of 1012.4574 v1.

- **Shifts, Wilson lines and twists.** V₁ = (−½,−½,0⁶)(0⁸) and V₂ = (0,½,−½,0⁵)(0⁸), with W₂ = W₄ = W₆ and W₁ = 0. The free action is τ = (e₂+e₄+e₆)/2.
- **Twisted vacuum.** The vacuum coefficient is ½. The light-cone momentum shift is R/2, with doubled R = (0,1,1), (1,0,1), (1,1,0) in the three twisted sectors.
- **Spectrum.** 92 irreps and 178 weights: U 12, T₁₀ 32, T₀₁ 26, T₁₁ 22.
- **Match to the printed table.** Every printed U(1) column of Table E.2 is reproduced with one global sign (E.2 weights are the negatives of this engine's).
- **Anomalous direction.** The trace T of all chiral weights, normalised by q_anom(φ₁) = 4. Under that normalisation q_anom = T/6 and q_X = (3.12) exactly.
- **Data file.** `table_e2_x23f.tsv` is this audit's own transcription of the quantum numbers (facts) from Table E.2. No PDF or source text is committed.

## 2. S1 independently (probe 1)

For a discrete part e and a Cartan lift u, the phase of field f is α_f = e·geo(f)/N + p_ab(f)·u.

- **Contrasts are lift-independent.** A contrast α_xᵢ − α_x₁ is the same for every compatible lift exactly when p_ab(xᵢ) − p_ab(x₁) lies in the integer span of the constraint rows. The rows are the listed invariants, the 15 matter multiplets and (h̄₁, h₁).
- **Certificates.** `s1_phases.contrast` returns the integer combination and asserts it exactly. Lean re-checks them for the 3 distinct strata (§7).

| Strata (recorded element) | x₂ | x₃ | x₄ | x₅ | {0,x₄,x₅} vs {0,x₂,x₃} |
|---|---|---|---|---|---|
| ℤ₄^R runs 8, 15, 19 | ¼ | ¾ | 0 | 0 | (0,0,0) ≠ (0,¼,¾) |
| ℤ₄^R run 10 | ¾ | ¼ | ½ | ½ | (0,½,½) ≠ (0,¼,¾) |
| 11 parity runs | ½ | ½ | 0 | 0 | (0,0,0) ≠ (0,½,½) |

- **Representation check.** x₁…x₅ all carry the same three SU(3)_h weights, and x̄₁…x̄₅ carry the conjugate set. All five are fundamentals at matched hidden weights.
- **Both baryons listed.** x₁x₄x₅ and x₁x₂x₃ appear in all 15 lists.

**Full-group scan (A03).** For each distinct stratum and both prescriptions, all 4096 discrete parts were tested, with all Cartan lifts at once through the exact integer left-kernel criterion. The stratum and element counts are tabulated after the next point.

**Only 3 distinct strata (A02).** z4r-8/15/19 are one (support, element) stratum and the 11 parity runs are one more. X23D's "11/16" and "4/24" and 23F's "15/15" therefore overstate how independent the witnesses are; 23F's Lean grouping already shows this.

| Stratum | Prescription | θ-compatible parts | Solve the listed constraints | Also solve a forced cross pair |
|---|---|---|---|---|
| z4r-8 (and 15, 19) | ℤ₄^R / parity | 1024 / 2048 | 128 / 256 | 0 / 0 |
| z4r-10 | ℤ₄^R / parity | 1024 / 2048 | 128 / 256 | 0 / 0 |
| parity-0 (and 10 more) | ℤ₄^R / parity | 1024 / 2048 | 0 / 256 | 0 / 0 |

## 3. Is the argument sound? (probe 2)

**The eigenvector step.**

- A remnant element acts on xᵢ as λᵢ·h with h ∈ SU(3)_h. h is unitary, hence diagonalisable. Fixing the VEV means h xᵢ = λᵢ⁻¹ xᵢ.
- When a baryon is nonzero, its three triplets form a basis of eigenvectors of h. The eigenvalue multiset of h is then {λ₁⁻¹, λ₂⁻¹, λ₃⁻¹}, and likewise {λ₁⁻¹, λ₄⁻¹, λ₅⁻¹} from the other baryon.
- The two multisets must coincide. Relative to x₁ they are {0, c₂, c₃} and {0, c₄, c₅}, and the table shows they differ.
- The premises hold: unitary h, nonzero baryons on the stratum, and lift-independent contrasts.

**The gap in X23D (A01).**

- X23D required only the listed invariants to be neutral, treating them as independent coordinates.
- For triplets sharing x₁, the three-term Plücker relation holds: [123][145] = [124][135] − [125][134] (Lean `pluecker`).
- So on the stratum, x₁x₂x₄·x₁x₃x₅ or x₁x₂x₅·x₁x₃x₄ is nonzero automatically (Lean `cross_pair_forced`).
- Invariants separate closed orbits, so a vacuum is fixed up to gauge exactly when every nonzero invariant is neutral.
- With a forced pair added, no element of the group survives (table above). X23D's check missed these forced invariants.

**Equivalence.** On every frozen stratum the elementary formulation (23F) and the complete-invariant formulation (cross pairs) give the same answer: no element survives either test. As stated in the S1 section, the full-group scan proves this for all lifts.

**Other symmetry actions.**

| Action | Status | Effect |
|---|---|---|
| SU(3)_h Weyl elements | Gauge | Covered by the general h. The eigenvector step allows any unitary h. |
| SU(3)_h centre | Gauge | Multiplies every triplet by one phase, so the contrasts are unchanged. |
| D4 permutations of fixed points (W₁ = 0; source §3) | Exact orbifold symmetry, not gauge, outside both frozen classes | Cannot rescue the strata or supply a new parity (see below). |

On the D4 permutations: a strict matter parity or ℤ₄^R acts as one scalar on all 15 matter multiplets, including the D4 doublet families. A permutation times a diagonal matrix is never scalar, so such an element has trivial permutation part and lies in X23D's abelian group.

## 4. Escape routes (probe 3)

### 4a. Component-level search (A04)

**Group.** The same as X23D's: Cartan torus R¹⁶ × ℤ₄³ (plane R-charges) × ℤ₂⁶ (k, l, n₁, n₃, n₅, n₂+n₄+n₆).

**Search space and method.**

- The support takes one weight component per field from the 91 components of Y-neutral SM-singlet fields. Hidden triplets and doublets are included, with their components.
- The search is a randomised greedy. With probability 0.7 the components with negative anomalous charge are seeded first; the seeds are recorded.

**Exact witness conditions (`search.verify_witness`):**

1. Some (e, u) gives every support component phase 0, every matter multiplet the prescribed phase (parity ½, ℤ₄^R ¼) and (h̄₁, h₁) phase 0, with the θ-condition. u is solved exactly in rationals.
2. Σ a_c w_c = −T with every a_c > 0, verified exactly in rationals. LP proposes the point. With one component per field the off-diagonal D-terms vanish, so this is exact leading-order D-flatness with the FI term.
3. Exactly one unbroken U(1), which is hypercharge.

**Results.** All witnesses pass 1–3 exactly.

| Campaign | Runs (seeds) | Witnesses | All-order bounds (Higgs, triplet, μ) | C2 status |
|---|---|---|---|---|
| ℤ₄^R | 3000 (0–2999) | 7 | (4, 2, forbidden) ×7 | 7 FAIL_ALL_ORDERS |
| parity | 1500 (0–1499) | 130 | (4,1) ×8, (5,2) ×84, (6,3) ×38 | 92 FAIL_ALL_ORDERS, 38 FAIL_GENERIC |
| ℤ₄^R, target T1 | 1500 (0–1499) | 0 | — | — |
| ℤ₄^R, target T2 | 1500 (0–1499) | 0 | — | — |

**Shape of the witnesses.**

- All 7 ℤ₄^R witnesses use e = R₁ (the first plane rotation). x₁, x₄, x₅ sit in three different SU(3)_h components and x₂, x₃ are absent, so only one baryon is nonzero and S1 cannot apply.
- 83 of the 130 parity witnesses keep all five x fields with S1-compatible alignments.

**C2 grading, exact at all orders (`couplings.stabilizer_allowed`).**

- The vacuum stabiliser is H = {(e, u) fixing every support component}.
- An entry a·b·(dressing) is allowed at some order only if its character minus W's is an integer combination of the support characters (Pontryagin duality, decided by Hermite normal form).
- Non-membership forbids the entry at every order. The structural rank of the H-allowed pattern then bounds the rank at all orders.
- In one ℤ₄^R witness (seed 11), a single explicit element forbids 18 entries: the δ₁ column, and every entry of rows h̄₁, h̄₃, h̄₄ except h₂. Hence Higgs rank ≤ 4 and triplet rank ≤ 2. This certificate is checked in Lean.
- For a Higgs bound of 6, the dressed mass matrix (selection rules, dressing degree ≤ 6, two primes) already has rank 6. No Higgs pair is light unless det M = 0 is tuned (FAIL_GENERIC).

**Controls on the same code.**

- On the published support the bounds are (5, 3, μ forbidden), as the source states, and the dressed ranks reach them at degree 5.
- The published support is alive for both prescriptions (128 ℤ₄^R and 256 parity elements) and exactly D-flat. It leaves 2 unbroken U(1)s (U(1)_ex), as erratum 50 states.

**Remnant-level screen (`g_screen.py`, A05).**

- Any vacuum, with any support or components, that keeps g has its allowed entries inside g's own allowed set.
- For ℤ₄^R, all 512 prescribed discrete parts admit a lift allowing a 5-matching that leaves (h̄₁, h₁) light, plus a triplet perfect matching. There are 1632 joint patterns, and 528 of the 624 Higgs 5-matchings that pass the prefilter are allowable.
- So the symmetry group does not forbid C2. The failures above come from the supports.
- The targeted campaigns T1 and T2 force the remnant to allow two such patterns. In 3000 runs they found no D-flat, fully breaking aligned support.

### 4b. Other discrete actions (1012.4574 §§3–4, 1009.0905)

- **Higher-order R-symmetries.** The orbifold's R-symmetries are the three plane ℤ₄'s (source §3, "discrete remnants of the Lorentz symmetry"). Any remnant mixes these with gauge and space-group elements, so its θ-phase lies in ¼ℤ. A ℤ_M^R with M = 8, 12 or 24 (the other viable orders of 1009.0905 / 1102.3595 Table 2.1) would need a θ-phase 1/M, so it is not available.
- **Non-abelian flavour.** The D4 flavour symmetry (W₁ = 0) cannot supply a strict parity, as §3 shows.
- **Conclusion.** No other discrete action escapes inside this model.

### 4c. Two-strike recommendation

**KILL_SCOPED, as the model's second strike.**

**Scope:**

- X23D's symmetry group, with the prescribed charges for matter and (h̄₁, h₁);
- aligned, one-component-per-field supports reachable by the FI-seeded greedy (7500 runs in four campaigns);
- leading-order D-flatness;
- C2 judged by Higgs and colour-triplet masses.

**What it does not show.** It is not a structural no-go: the remnant-level screen allows C2.

**The one in-model step left.** A non-aligned (multi-component) support search seeded by the remnant elements that allow C2, with off-diagonal D-terms. Estimated at about 3 local core-hours. The orchestrator decides whether that is worth running before adopting the strike. Any pivot of the heterotic branch is the user's decision.

## 5. D1 and the controls (probe 4)

**D1 certificates.**

- All 15 of 23F's certificates were checked with this audit's charges (`d1_check.py`; source sha256 `15e66e13…`).
- In each: same support, positive integer exponents, Σ eᵢ q(Iᵢ) = −T (−2T for z4r-10), invariant-charge rank 8, all Y-neutral. Maximum exponents are 33, 114 and 53 by stratum.
- The z4r-10 sum (41 invariants, maximum exponent 114) is re-checked in Lean.

**The auxiliary-singlet argument is valid.**

- P = Π Iᵢ^{eᵢ} has weight −c·T. An auxiliary s of weight +c·T makes P·s an invariant that is nonzero on the support.
- Its closed orbit meets μ = 0 (Kempf–Ness and Luty–Taylor). Rescaling gives a solution with the FI term.

**F05.** With the 40 invariants of z4r-8 that do not contain n₁, an exact positive certificate of rank 8 remains.

**Published control (own selection rules).**

- Abelian rank 7 (weight rank 10, minus 3).
- The Higgs minimum-degree pattern equals the source's (3.3). Higgs rank 5 from dressing degree 1.
- Triplet rank 2 up to dressing degree 4 and 3 at degree 5, on two primes and the matching bound.

**F04 is confirmed.** δ̄₁δ₁ first appears at dressing degree 5 (total 7), consistent with the source's φ̃⁵ in (3.5). It is regraded MINOR: the only consequence is that 23F's frozen total-degree-6 M2 rule would fail the source's own control, and that is moot because S1 fails first.

## 6. The fallback: the 1102.3595 vacuum of 0911.4905 (probe 5)

This section is read from the paper's text (pp. 15–19); erratum 4 applies to Table 3.2.

**Baryon-type risk.**

- The VEV set (3.11) contains X̄₄, X̄₅, X₃, X₄, X₅. That is only one hidden triplet triple and two antitriplets.
- So the two-baryon contrast of S1 cannot arise.
- Antitriplet mesons X̄ⱼ·Xᵢ are forced to be nonzero once X₃X₄X₅ ≠ 0, which is a similar but untested risk (OPEN).

**Rank-2 Y_d and Y_e kill C3 at all orders (A07).**

- The unbroken ℤ₂ splits the matter fields into two classes:
  - even: Q₁, U₁, D₇, D₈, L₆, L₇, E₁;
  - odd: Q₂, Q₃, U₂, U₃, D₃, L₂, E₂, E₃.
- Every Higgs candidate is even.
- Y_d (Q × D) is therefore block 1×2 ⊕ 2×1, and the same holds for Y_e. Rank ≤ 2 at every order in the VEVs.
- Higher-order VEV-induced terms cannot lift it, since the ℤ₂ is an exact symmetry of the vacuum. Lifting needs a different vacuum that breaks the ℤ₂, which the authors report they cannot find.
- So that vacuum fails C3 (rank-3 Yukawas) by symmetry.

**Replay cost.** About 2 local core-hours, which would only re-confirm a C3 failure. Recommendation: deprioritise.

## 7. Hygiene (probe 6) and Lean

**Track 23F replay.** Serial, in a throwaway clone at `aa6aaba` with `WAVE23F_SOURCE_REPO` set.

- `reproduce.py` exit 0 (7 s) and `lean_replay.py` exit 0 (63 s).
- Lean: 4 theorems, 0 warnings, 0 sorry, standard axioms; the 3 mutations (FI exponent, phase equation, mixed anomaly) were all rejected.
- `pytest -p no:cacheprovider -W error -v`: 142 passed, 0 skipped, 0 failed.
- `git status` was clean afterwards, so the outputs are byte-identical.

**Other 23F checks.**

- Its recommendation is computed by `classify()` from per-witness gate rows, with synthetic flip tests (erratum 51 met).
- Its handoff fields are checked against independently specified expected rows.
- No PDF or source text is committed (18 files).

**This audit's Lean file** (`X23FChecks.lean`, pure Init) contains 50 theorems:

- 24 contrast certificates and values;
- 3 multiset inequalities;
- the Plücker identity (`grind`) and its forced-cross-pair consequence;
- the z4r-10 D1 sum and positivity;
- one forbidding element, shown to fix all 28 components of the seed-11 support, plus 18 forbidden-entry theorems.

The file has 0 warnings, 0 sorry and no native_decide; its axioms are within {propext, Classical.choice, Quot.sound}. Five live mutations are all rejected: a contrast coefficient, a contrast value, a D1 exponent, a Plücker sign and a lift coordinate. As in 23F, Lean checks arithmetic on exported data. The physical meaning of the rows is established in Python and in this report.

## Core Link 3 and gates

| Gate | Status after this audit |
|---|---|
| C1 (moduli stabilised) | OPEN |
| C2 (3 generations, N_H = 1, zero light exotics) | Frozen W not reached (S1). All 137 aligned component witnesses FAIL (99 at all orders, 38 generic). The remnant group allows C2, so the scoped strike rests on the search. |
| C3 (rank-3 Yukawas) | Not reached for 1012.4574. The fallback vacuum of 1102.3595 FAILS at all orders (ℤ₂-protected rank 2). |
| C4 tier A (exact parity, proton) | No witness passes C2, so tier A has nothing to stand on in scope. Tier B OPEN. |
| C5 | OPEN |

## Reproduction

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B reproduce.py            # S1, D1, controls, remnant screen, Lean, verdict, handoff (~2 CPU-min)
python3 -B reproduce.py --search   # plus the four component campaigns (~40 CPU-min)
python3 -B -m pytest -p no:cacheprovider -W error -v
```

The pinned objects `6030ce7` (X23D run records), `24abaf6` (design gate) and `aa6aaba` (23F witnesses) must exist in the repository. Only their data files are read, through `git show`.

## Honest Open Limits

- **The search is randomised and aligned (A05).** Supports take one weight component per field, so non-aligned configurations of several hidden triplets are unsearched. Failed runs prove nothing, and the strike is scoped to the class searched. The remnant-level screen shows the symmetry group allows C2.
- **No witness is a vacuum.** Each passes leading-order D-flatness with the FI term only. F-flatness, the moduli and non-perturbative effects are unchecked.
- **C2 is graded only on Higgs doublets and colour triplets.** The all-order verdicts hold for the perturbative superpotential under the string selection rules. Other exotics were not graded. FAIL_GENERIC assumes generic coefficients; a tuned det M = 0 is the μ-problem, which parity alone does not solve.
- **ℤ₄^R is not exact non-perturbatively.** It breaks to its ℤ₂ there, so masses forbidden only by ℤ₄^R would appear at about m₃/₂, which is still light.
- **The symmetry group is taken from X23D.** Matter identification and the light pair (h̄₁, h₁) follow X23D's prescription. Among non-abelian flavour symmetries, only D4 is assessed.
- **F06 is not re-derived.** The anomaly residues of 23F's lifts were replayed only. The anomaly freedom of the component remnants is not computed; they fail C2 regardless.
- **Fallback limits.** The 1102.3595 charges come from its printed Table 3.2, not recomputed (erratum 4). The forced-meson risk is untested.
- **Scope of the Lean file.** It checks integer arithmetic on exported data. The rank bounds follow from the forbidden entries by elementary linear algebra and are not formalised.
- **The engine matches the table, not an independent second derivation of it.** The spectrum engine is this audit's own and matches the printed Table E.2. It was not compared with a third engine.
