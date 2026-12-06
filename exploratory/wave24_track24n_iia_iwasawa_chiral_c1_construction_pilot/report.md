# Track 24N: IIA Iwasawa chiral C1 construction pilot

**Verdict (computed by the frozen `verdict.py` from measured gate checks): SEED-PARTIAL [I3:massless_zero], recommendation HOLD.**

I1 PASS (9/9 controls), I2 PASS at the first pre-registered pair P1, I3 FAIL on `massless_zero` only, and I4 NOT_RUN under the stop rule. This is the outcome the Task 0 freeze (commit `b2688c5`) predicted.

The frozen integral candidate is the Iwasawa twist k = 2 with fluxes (f1, f2, f3, e0) = (12, -20, 20, 400). With X24L's calibrated cover pair it is chiral (I_ab = 1, I_ab' = -1), Freed-Witten clean, calibrated and tadpole-free. Every closed-string direction is massive and BF-stable once the three Stueckelberg D-terms act. Two things block a SEED-FOUND:

- 15 certified-flat open-string moduli: per stack, one central translation and two harmonic Wilson lines.
- 48 theta-type fixed 2-tori whose twisted moduli are not computed.

Whether this becomes the primary C1 branch is the user's decision (Gate ii). This report recommends only.

## Continuation provenance

Task 0 (design gate and verdict code) was frozen and committed as `b2688c5c9fefbd13911dce3497de0a2504945865` by chat `chat_54ffd9e7-1050-035e-1c1d-0cc5d7a08d8e`, which then stalled. This chat continued from that commit:

- `design_gate.json` (sha256 `2e6afd56...`) and `verdict.py` (sha256 `0febc8a8...`) are byte-identical to the freeze; a test enforces this.
- The predecessor's two debug ledger rows (130.192 core-s) are kept and count against Stage A.
- The predecessor worktree was read only.

See the continuation row in `decisions.tsv`.

## Per-task verdicts

| Task | Verdict | Key numbers |
|---|---|---|
| 0. Freeze | VERIFIED_PASS (unchanged) | design gate and verdict code hashes equal the `b2688c5` files |
| 1. Stage A (I1, I2) | **PASS** | I1 9/9 PASS; P1 passes all 7 I2 items; P2, P3 NOT_RUN (pair rule) |
| 2. Stage B (I3, I4) | **I3 FAIL** (`massless_zero`), I4 NOT_RUN | closed massless after eating 0; open certified-flat 15; twisted uncomputed 48; min physical m²L² = -1.756 > -9/4 |
| 3. Verdict and next step | **SEED-PARTIAL [I3:massless_zero] -> HOLD** | next: rigid fractional-D6 version on the Z2xZ2 orbifold with discrete torsion, ≤ 1 local core-hour |

CPU: Stage A 135.315 core-s, including the predecessor's 130.192 s of debug rows. Stage B 0.836 core-s. The caps were 2,700 core-s per stage. Verification runs (pytest, Lean, figures) are ledgered under stage V. Remote spend: \$0.

## The candidate (exact, `seed.json`)

The inverse flux map of 2107.00019 eqs. (3.21)-(3.25), written for twist k, is exact and round-trips:

- L_T = 5^(3/4) sqrt(6)/5 = 1.638.
- L_2 = L_3 = 5^(3/4) sqrt(6)/3 = 2.730.
- g_s = 3 · 5^(3/4) sqrt(6)/100 = 0.2457.
- L_H = 5 · 5^(3/4) sqrt(6)/9 = 4.550.
- In the EFT: t = (6√5/5, 10√5/3, 10√5/3) and Re Φ = 200√5/9.

The spin-2 (scalar Laplacian) gap is m²L_H² = 100π²/9 = 109.66.

The family (f2, f3, e0) = (-20p, 20p, 400p⁴), with n = p⁴, reproduces the exponents of eq. (3.28) exactly (`fig_n_dependence`):

| Quantity | Exponent in n |
|---|---|
| g_s | -1/8 |
| L_T | 1/8 |
| L_2 | 1/4 |
| L_H | 3/8 |
| L_KK²/L_H² | -1/4 |

## Findings

### CRITICAL

None.

### MAJOR

- **M-1 (gate failure, pre-registered): I3 `massless_zero` FAIL.**
  - Each of the five stacks carries 3 certified-flat real open-string directions. These are 1 central (isometric) translation, from dim z − dim(z ∩ h), and 2 harmonic Wilson lines, from b1 of the wrapped subalgebra. That gives 15 in total.
  - These directions are exact symmetries of the leading-order D6 action, so the count of 15 is a certified lower bound on the massless open spectrum.
  - The 48 θ-type fixed 2-tori (16 per sector) carry twisted moduli that have no leading-order term and are not computed.
  - The closed sector itself has 0 massless directions after eating.
  - This is the named failure behind the HOLD.

### MINOR

- **m-1: pre-run sign error in the cohomological index, caught before any job.**
  - The draft converted the smeared-PD pairing (dvol6 = e123456 orientation) to the CSU torus-formula convention with the product-orientation sign o = −1 alone. That gave I_ab = −1 against the torus formula's +1 for P1, so `chiral_index` would have failed by mistake.
  - The Lean build caught it before Stage A ran any job.
  - The correct conversion multiplies by the reorder sign as well. The reorder sign is r = (−1)^(n(n−1)/2) = −1 for n = 3: it takes the (a1, a2, a3, b1, b2, b3) frame to the interleaved frame in which the torus formula is a product of per-torus indices.
  - Both signs are computed from permutations, in `iwasawa.torus_reorder_sign` / `torus_orientation_sign` and in the Lean `reorder` / `orient`; neither is fitted.
  - The cohomological and torus matrices now agree on all 45 ordered stack/image pairs of P1 (Python), and on all 50 ordered pairs, self-pairs included, in Lean `index_agrees_all`.
  - A Lean mutation that drops r is live.
- **m-2: the k = 1 sensitivity counts 6 O6 sheets, but they form only 4 connected components.**
  - The frozen wording ("k = 1 merges components to 6") is right for the charge: 6 transverse sheets over a generic base point, which is the de Rham class weight.
  - The monodromy of those sheets around the parallel circles has orbits of sizes (1, 1, 2, 2). Two components are therefore double sheets.
  - The k = 2 candidate is unaffected: 8 sheets = 8 components per species at two generic base points.
- **m-3: Stage A's first launch was stopped while held in the load guard.** It was stopped to apply the m-1 fix and had started no job. Its process CPU (0.6 s, estimated from the measured import cost) is ledgered.

### VERIFIED_PASS

- **V-1: I1 controls, 9/9 PASS** (`control.json`).
  - **P1:** the 10D SU(3)-structure equations hold exactly at general k: dJ = 2m̃ ReΩ, dΩ, W2 primitive, the (3.25) Bianchi identity, and Jacobi.
  - **P2:** the 14-field EFT spectrum {−2×3, 0×3, 10×3, 18×3, 70, 88} holds at dps 100.
    - Max deviation 1.4e-46 at the candidate and at an independent generic k = 1 point.
    - |F| ≤ 7.3e-99.
    - The fermion route (μ = 1, 4, 9) agrees.
  - **P3:** the scaling exponents follow exactly from the symbolic inverse map.
  - **P4:** the Laplacian is checked exactly.
    - The frame/coframe and brackets are verified.
    - The lowest Landau level is 4π²/L_T² + 4πk/(L_2L_3).
    - λ1 = 6√5π²/25; the floor for nonzero central characters is (25/9) λ1.
  - **P5:** the verbatim 24L DGKT replay deviates by 5.3e-49.
  - **N1:** the plane (E6, E2, E3) is not closed (FW = [0, 2, 0, 0]).
  - **N2a:** [E2,E3] = E1, [E1,E4] = E5 violates Jacobi.
  - **N2b:** f1 = 13 fails the tadpole by −2 per species.
  - **N3:** the CFI §6.2 replay gives m²L² = 3.9358 < 4, matching the 24L number.
- **V-2: P1 passes I2 exactly** (`d6_sector.json`).
  - All 10 stack/image planes are closed subalgebras.
  - They are calibrated: J|=0, ReΩ|=0, and ImΩ/vol = 1 (stacks a, e) or 2 (b, c, d).
  - All Freed-Witten vectors vanish.
  - I_ab = 1 and I_ab' = −1, integral and equal to the torus formula.
  - Species charges Q = (4, 4, 4, 4) with n_O6 = 8 give 2Q − 4n = −24 = −k f1, so f1 = 12, and the net charge is O6-like.
  - dH = 0, and H restricts to zero on every stack.
  - Fluxes are integral on subalgebra tori.
  - The smeared PDs are closed.
  - The χ vectors b = (1,−1,0,0), c = (0,−1,1,0) and d = (1,0,0,−1) have rank 3 and Σχ = 0.
- **V-3: the closed sector with D-terms (Stage B, `spectrum.json`).**
  - |F| = 7.3e-99 and D_s = 0 for all stacks.
  - W is exactly gauge invariant.
  - The numerical eater rank is 3, and the F-flat axions lie in the Goldstone span (residual 2.4e-100).
  - The physical closed spectrum (11 real fields) is {−1.756, −1.167, −0.577, 10×3, 18×3, 70, 88}.
  - The massive vectors have m_V²L² = {0.244, 0.833, 1.423}.
  - The multiplet relation m_s² = m_V² − 2 holds to 1.2e-46.
  - Since m_V² ≥ 0, every eaten-sector saxion has m²L² ≥ −2 > −9/4 for any D-term normalisation. This is Lean `vector_multiplet_bf`.
  - The strict positive Hessian is false, as expected for AdS: BF-allowed negative masses.
- **V-4: fixed loci and symmetries.**
  - k = 2: 8 O6 sheets = 8 components per species, at two generic base points.
  - 16 θ-type fixed 2-tori per sector, 48 in total.
  - σ, θ, θ' and their products are lattice automorphisms (a symbolic polynomial identity) and Lie-algebra automorphisms.
  - J, ReΩ, ImΩ, F2 and F6 pull back correctly.
- **V-5: I4 diagnostics.** These are reported but not graded, because of the stop rule.
  - g_s = 0.246 ≤ 0.3.
  - The smallest volume is t_T = 2.683 ≥ 1. The calibrated 3-cycle volumes are 12.21 and 24.42.
  - The exact spin-2 gap is 109.66 ≥ 100.
  - The n-exponents match exactly.

### OPEN

- **O-1: all-field KK lower bound.** λ1 is certified as the lowest nonzero eigenvalue of the scalar Laplacian, from the exact base spectrum plus the central-character floor. For the other KK towers (forms, spinors, the coupled fluctuation operator) the spin-2 value is only an upper bound on the gap, so I4.kk_lower_bound would be OPEN even without the stop rule.
- **O-2:** twisted-sector moduli at the 48 fixed tori.
- **O-3:** the D-term normalisation (see Honest Open Limits).
- **O-4:** C2-C5, M02 and the uplift.

## Certified versus numerical

- **Certified** (exact sympy rational/radical arithmetic or integer arithmetic; much of it re-proved in Lean):
  - I1 items P1, P3, P4, N1, N2a and N2b.
  - Every I2 item.
  - The inverse flux map and seed.
  - Fixed-locus counts and monodromy.
  - Automorphisms and pullbacks.
  - Open-moduli counts.
  - The eater rank and χ vectors.
  - The n-exponents (exact ratios).
  - The spin-2 value 100π²/9.
- **Numerical** (mpmath, dps 100; all thresholds frozen):
  - P2, P5 and N3.
  - The Stage B Hessians: F-term by finite differences at dps 100; D-term from the exact formula, checked by finite differences to 1e-62.
  - The physical spectrum, the vector masses and the multiplet relation.

### What the Lean file covers

`lean/Iwasawa24N.lean`: 25 theorems in pure Init, Lean 4.36.0. It has 0 warnings, 0 sorry and no `native_decide`, and `#print axioms` for every theorem is within {propext, Classical.choice, Quot.sound}. It covers:

- Structure constants and Jacobi for k = 1, 2, plus rejection of the N2a algebra.
- The orientation and reorder signs.
- The Plücker intersection index for P1, and its agreement with the torus formula for every ordered pair among the 5 stacks and 5 images.
- Freed-Witten vectors: P1 all zero, N1 = [0, 2, 0, 0].
- Species charges Q = [4, 4, 4, 4], the tadpole with f1 = 12 (and rejection of 13), and the O6-like net charge.
- The sheet count of σ-fixed points (8 for k = 2, 6 for k = 1).
- χ vectors, Σχ = 0 and a nonzero 3×3 minor (eater rank 3).
- Rational identities of the inverse flux map.
- spin-2/π² = 100/9, with 100π²/9 ≥ 100 under the hypothesis π² ≥ 9.8696.
- The AdS N = 1 multiplet masses (μ = 1, 4, 9).
- The BF statement m_V² − 2 > −9/4.

Seven mutations are live; the tests check that each breaks compilation. They change Q, I_ab, fw_N1, o6_k2, the jacobi_bad statement, stack d and the reorder sign.

The Lean file does not formalise the forms calculus, calibration, the Laplacian or any numerical spectrum.

## Recommendation (Gate ii is the user's decision)

**HOLD.** Keep the Iwasawa branch as a live C1 route behind its named failure, `massless_zero`.

The construction clears every chirality, consistency and closed-sector test it was given. What remains is the open and twisted spectrum, which is a known, targeted problem: rigid fractional branes remove the Wilson-line and translation moduli, and the twisted moduli are fixed by the orientifold projection. It is not a structural obstruction.

Promoting the route to primary C1 now would rest on moduli that are not yet stabilised, so this report does not recommend it.

**Single next computation.** Build the rigid fractional-D6 version of the Stage B configuration on the Iwasawa Z2×Z2 orbifold with discrete torsion:

- the exceptional 3-cycles at the θ, θ' and θθ' fixed 2-tori;
- fractional charges and twisted tadpoles;
- the projected open moduli (central translation, Wilson lines);
- keeping eater rank 3.

Exact integer arithmetic, ≤ 1 local core-hour, \$0.

## Files

- `design_gate.json`, `verdict.py`: frozen at `b2688c5`.
- `seed.json`: the exact candidate.
- `control.json`: I1.
- `d6_sector.json`: I2, with sector counts.
- `spectrum.json`: Stage B.
- `results.json`: measured values, grades and verdict.
- `wave24_handoff.json`: the handoff.
- `reproduce.py` (`A`, `B`, `assemble`).
- `stagea.py`, `stageb.py`, `iwasawa.py`, `handoff.py`, `common.py`, `replay_child.py`.
- `replay24l/`: verbatim 24L code (see `provenance.tsv`).
- `make_figures.py` and `figures/fig_spectrum.{png,pdf}`, `figures/fig_n_dependence.{png,pdf}`.
- `cpu_ledger.tsv`, `decisions.tsv`, `sources.tsv`, `provenance.tsv`.
- `test_track24n.py`, `conftest.py`, `lean/Iwasawa24N.lean`.

## Honest Open Limits

- **Smeared sources.** O6-planes and D6-branes are smeared, as in 2107.00019 and the Iwasawa EFT. Localised backreaction is not computed. Junghans' analysis (2003.06274) of O6 backreaction concerns the massive DGKT branch and is not established for this massless Iwasawa branch, so it is a caveat, not a check.
- **Leading order only.** There are no α' or string-loop corrections. g_s = 0.246 at the p = 1 candidate is moderate; it falls only as n^(-1/8). The scale separation at p = 1 is modest: L_KK²/L_H² = 0.0091 for spin-2.
- **Flux quantisation conventions.** Fluxes are integers in the convention l_s = 2π√α' = 1, with Page and Maxwell charges equal (H = 0, Romans mass 0). An independent check of the 2π-normalisation of the F2 periods on the nilmanifold, beyond 2107.00019's conventions, is not done.
- **Family count.** The cover index |I_ab| = |I_ab'| = 1 is not three families. The CSU quotient counts are assumed to carry over from the torus orientifold to the Iwasawa orbifold. No C2 credit is taken.
- **Twisted sector.** The 48 θ-type fixed 2-tori are counted, but their twisted moduli and orientifold projection are not computed, and they have no leading-order potential.
- **Stacks on O6 components.** Stacks a (species 0) and e (species 1) lie on O6 components through the identity coset, so their gauge group is USp(2), not U(1). Their open moduli follow the antisymmetric (CSU) rule. They have χ = 0 and do not enter the Stueckelberg rank.
- **Open moduli are a lower bound.** The 15 open-moduli count is certified only as a lower bound: Wilson-line partners beyond the harmonic ones, torsion Wilson lines (Marchesano hep-th/0603210) and their possible superpotential lifts are not computed.
- **D-term normalisation (assumption).** V = 8 V_F + Σ ½ (Re f_s)^-1 D_s² is the Villadoro-Zwirner form mapped to this W. It is not derived independently for the Iwasawa orbifold. The vector masses {0.244, 0.833, 1.423} and the three lifted saxion values depend on it. The massless count, the eater rank and BF stability (m_s² = m_V² − 2 ≥ −2) do not.
- **No all-field KK lower bound** (O-1). The 109.66 is the exact scalar-Laplacian gap, not a bound on every KK tower.
- **Charged matter.** Intersection scalars (m²L² = −2 at leading order in the frozen statement) are not computed or gated.
- **k = 1 is a sensitivity only** (finding m-2).
- **Still OPEN:** uplift, C2-C5 and M02. Nothing here promotes a limited check into a statement of full gravitational consistency.
