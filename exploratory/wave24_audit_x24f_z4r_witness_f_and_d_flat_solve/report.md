# Audit X24F | Joint F- and D-flatness of the Kappl ℤ₄^R witness (Track 24F)

**Verdict: V1 CERTIFIED-WITH-SCOPE, V2 PLAUSIBLY-OBSTRUCTED, recommendation (b): refer the model to the user for closure (Gate ii).** 24F's certificates 1 and 2 fail as stated (each MAJOR). V1 rests on certificate 3, which holds for independent generic coefficients and has an all-order deficit of 1. Under the known string coefficient relations it holds numerically only. The proposed C1 preflight cannot be run from published formulas (MAJOR).

Cross-family audit by claude-opus-5.5 of Track 24F (gpt-6.2-sol). Base `35f67a9`. Engine: the X24B engine at `52a50ba`, copied byte-identically ([provenance](engine/PROVENANCE.md)). 24F was read at gate `551730e` and final `7df2ba5` as data only, and replayed in a throwaway `git archive` copy. Every verdict and severity below is computed from [grades.json](grades.json) by [verdict.py](verdict.py) (erratum 51), with flip tests in [test_audit.py](test_audit.py).

## Task verdicts

| ID | 24F claim | Severity | Audit evidence |
|---|---|---|---|
| F1 | Design: 57 operators, 22 cores, 2 Ward identities, 16 equations, orbit 13, moduli 15/21 | MINOR | Counts reproduce. The 49 operators through order 4 match exactly. The 8 above order 4 are 8 of 51 minimal-order ties, one per core, so the D4 pairing is broken. Rule 5 forbids 32 of the 57 |
| F2 | D-flatness by moment-map convexity; x₄, x₅ orthogonal with equal norms | VERIFIED_PASS | Exact: the aligned witness has Cartan residual 0 with all 26 chart norms > 0. Numerical: convex minimisation reaches D = 0 at 5 seeded points |
| F3 | V1 certificate 1: F_φ̄₂ is a single monomial; unit ideal | MAJOR | F_φ̄₂ has 4 order-11 dressings with 4 distinct chart monomials, all Rule-5 allowed. It vanishes on the torus (for example at φ₁₁ = ±φ₁₂ under the D4 ties) |
| F4 | V1 certificate 2: the 11-row block has exponent rank 5, deficit 6 | MAJOR | Rank 5 is a truncation artifact. At all orders the rank is 15, so the block has deficit −4 and all 16 rows have deficit 1 |
| F5 | V1 certificate 3: distinct pivots give codimension 16 on a 15-dim quotient (independent coefficients) | VERIFIED_PASS | Valid. Rank 16 at every torus point of every finite truncation; "generic" is defined in §2.3 |
| F6 | V2: six T/U offsets close the deficit; no certified root; no exclusion | OPEN | The 11-row deficit was itself a truncation artifact. The affine jet gives T/U slopes to couplings that are moduli independent (A04) |
| F7 | Next step: 4-core-hour C1 preflight, starting with the 8-equation block | MAJOR | All 32 degree-5 operators (trilinear × neutral product) are Rule-5 forbidden. The integrated ≥ 9-point ℤ₂ couplings the preflight needs are unpublished |

Audit findings (not claims of 24F):

| ID | Item | Severity | Evidence |
|---|---|---|---|
| A01 | Independent recount of the fixed space, orbit, Ward identities and moduli | VERIFIED_PASS | R0 28, R2 18, orbit 13, Ward rank 2 (only the two SU(2)_y roots), 16 equations, 15/21 moduli; no extra redundancy or moduli |
| A02 | Rule 5 and H-momentum on the frozen 57 | MINOR | 32 of 57 forbidden, including the untwisted-only quintics: N̄_R = 2 in a plane with t_i ≤ 2 (no instantons) |
| A03 | D4 coefficient ties and σ-odd vanishing | MINOR | Tied rank 15 at the 57-term truncation with Rule 5 (W043 vanishes); 16 at the augmented truncation; ≥ 10 on all 4,096 components of the 9-dim D4 locus (numerical) |
| A04 | V2 moduli structure | OPEN | 13 of 16 rows are led by moduli-independent trilinears, 11 of them by a single one. In those 11 rows the next non-vanishing Rule-5 term has degree 9 and is already T/U dependent (instanton planes 1, 2, 3; planes 2, 3 for φ̄₇). The rows φ̄₂ (degree 15), x₃ (degree 13) and x̄₃ (degree 11) are led by instanton-dependent terms |
| A05 | Pre-registration | VERIFIED_PASS | All 8 frozen files are unchanged from gate 551730e (11:56:15) to final 7df2ba5 (12:04:59), and the gate held no result file |
| A06 | Controls | VERIFIED_PASS | Krawczyk positive control F-FLAT-WITNESS (3 boxes); negative control F-OBSTRUCTED with basis [1]; residual trap 1/2000000000000 rejected; witness D exactly 0 and not generically F-flat |
| A07 | Replay of pytest, Lean and reproduce | VERIFIED_PASS | Fresh replay: pytest 130 passed / 0 failed / 0 skipped / 0 warnings; Lean 60 theorems, 3 of 3 mutations rejected, no axioms; every regenerated file byte-identical |
| A08 | Hygiene of 24F | VERIFIED_PASS | 36 files; mirror diff -r empty; figure ArialMT only at 300 dpi; no banned token |
| A09 | Audit process | MINOR | One exploratory read (about 6 CPU-s) ran at 1-minute load 26 before the load guard existed; every later job ran through [guard.py](guard.py) |
| A10 | Other strata | OPEN | Scope only (§4); a search needs the user |

**Tally** 0 CRITICAL / 3 MAJOR / 4 MINOR / 7 VERIFIED_PASS / 3 OPEN (17 findings: 7 on 24F claims, 10 audit findings).

**Model verdicts.**
- V1: **CERTIFIED-WITH-SCOPE**.
- V2: **PLAUSIBLY-OBSTRUCTED**.
- Recommendation: **(b) refer the model to the user for closure (Gate ii)**.

![Exponent-lattice rank of the 11-row block and of all 16 rows](figures/exponent_ranks.png)

## 1. The counts (probe A)

**Certified (exact rational arithmetic, engine at `52a50ba`).** [fixed_space.py](fixed_space.py) builds the joint fixed space of the parity P and the odd lift O. All 16 Cartan directions and every root of the 4D gauge algebra are scanned. [counts.json](outputs/counts.json):

- R0 (phases (0, 0)) has 28 components, equal to the witness VEV components. R2 (phases (0, 1/2)) has 18.
- The centraliser of the fixed space has dimension 28, the stabiliser of the witness 15, so the orbit has dimension 13. The orbit rank is 13 at random rational fixed-space points as well.
- Ward identities. Only generators with an R2 entry in (A·φ) give a nontrivial identity. Of the 34 generators scanned, only the root class qualifies: the two SU(2)_y roots, which identify y₁[0] and y₂[1]. No Cartan or abelian direction (including the anomalous U(1)), no hidden SU(3)_h root and no other SU(2) root adds one. The Ward rank is 2, giving 18 − 2 = 16 equations.
- Moduli: 28 − 13 = 15 (V1), and 15 + 6 untwisted T/U = 21 (V2).
- W has O-phase 1/2. On the fixed space W and every F-term of a phase-0 component vanish, so F_T = F_U = 0 identically and T/U enter only through the coefficients of the 16 F_R2 rows.

There is no additional gauge or Ward redundancy and no additional modulus. A01 is VERIFIED_PASS, and 24F's counts (F1) are correct.

## 2. The V1 obstruction (probe B)

The chart is the 26-coordinate aligned chart (torus rank 11). The 27 active invariants are signed monomials on it; 22 linear cores multiply the 16 retained rows. Every exponent question below is an exact integer-lattice question.

### 2.1 Certificate 1 at all orders (F3: MAJOR)

**Certified (MILP enumeration, each solution re-checked exactly; Lean-checked for the charge sums).** The minimal dressing order of the φ̄₂ core is 11, and there are exactly 4 minimal dressings ([v1_probe.json](outputs/v1_probe.json), `phib2`):

| Dressing (degree 15) | D4 image |
|---|---|
| n₃ φ₁₁ φ₁₂³ φ₃³ φ₆ (x₁x̄₁)(x₁x₄x₅) | the next row, sign −1 |
| n₃ φ₁₁³ φ₁₂ φ₃³ φ₆ (x₁x̄₁)(x₁x₄x₅) | the row above, sign −1 |
| n₃² φ₁₁³ φ₁₂ φ₃² φ₆ (x₁x̄₂)(x₁x₄x₅) — 24F's W019 | the next row, sign −1 (absent from the 57) |
| n₃² φ₁₁ φ₁₂³ φ₃² φ₆ (x₁x̄₂)(x₁x₄x₅) | W019, sign −1 |

All four pass H-momentum and Rule 5 and give four distinct chart monomials. So F_φ̄₂ is not a single monomial even at its minimal order, and the unit-ideal argument does not apply. With the D4 ties c(σt) = −c(t) (§2.4), the order-11 part is

$$F_{\bar\phi_2} \propto (\phi_{11}^2-\phi_{12}^2)\,n_3\phi_{11}\phi_{12}\phi_3^2\phi_6\,(x_1x_4x_5)\,\big(c_2\,n_3\,x_1\bar x_2 - c_1\,\phi_3\,x_1\bar x_1\big),$$

which vanishes on the torus at φ₁₁ = ±φ₁₂. Higher orders add more monomials. For example, W019·φ₁φ₂ and W019·φ₆φ₇ are allowed at order 13 and pass Rule 5. Certificate 1 depends on the truncation and fails. It is MAJOR, not CRITICAL, because certificate 3 carries V1 on its own (§2.3).

### 2.2 Certificate 2 at all orders (F4: MAJOR)

**Certified (exact integer lattices; rank lower bound in Lean).**

- The exponent differences of all allowed neutral products span a lattice E(Λ₀) of rank 15. This is the full character lattice of the 15-dimensional quotient (image ⟂ the 11-dim torus inside the 26-dim chart).
- A strictly positive neutral vector exists (order 80, re-verified exactly). The neutral monoid therefore generates Λ₀ as a group, and each row's all-order exponent differences span E(Λ₀).
- The 11-row block therefore has all-order exponent rank 15 and deficit 11 − 15 = −4; it is not overdetermined. All 16 rows have deficit 16 − 15 = 1, which is the real V1 count.

| Truncation | 11-row block | 16 rows |
|---|---:|---:|
| 24F's 57 terms | 5 | 12 |
| 24F's 57 terms with Rule 5 | 3 | — |
| Augmented (1,568 terms; Rule 5 keeps the rank) | 8 | 14 |
| All orders | 15 | 15 |

Certificate 2's deficit of 6 is a property of the truncation, so the certificate fails. It is MAJOR, not CRITICAL, for the same reason as F3.

### 2.3 Certificate 3 and the meaning of "generic" (F5: VERIFIED_PASS)

The F-system is linear in the coefficients. Take any finite truncation with N independent complex coefficients and consider the incidence variety I ⊂ ℂᴺ × Q, where Q is the 15-dimensional quotient torus. At a point x ∈ Q, the 16 rows are 16 linear forms in the coefficients, of rank 16 whenever each row has a coefficient that appears in no other row and multiplies a monomial nonzero at x. Each row has such a pivot (24F's list, re-derived here), and every monomial is nonzero on the torus. The fibres of I → Q therefore have codimension 16, and dim I = N + 15 − 16 = N − 1 < N. The projection of I to ℂᴺ is not dominant. Its closure is a proper Zariski-closed subset, and coefficients outside it give no root on the stratum.

**"Generic" here means outside a proper Zariski-closed subset of each finite truncation's coefficient space, at fixed generic T/U, on the open torus of the aligned chart (the witness's orbit-type stratum).** For the full power series it means outside a countable union of such sets: measure zero, not Zariski-closed. Rule 5 removes terms but not pivots, so the independent-coefficient rank stays 16 (numerical check at random points: 16 in every truncation tested). Certificate 3 is valid as 24F stated it, for independent coefficients.

### 2.4 Coefficient relations (A02, A03)

The audit checked the four relation classes the task names. Literature reads are in §3.4.

1. **Space-group rule and point group.** These are in the additive character: 16 exact entries plus 9 torsion entries mod (4,4,4,2,2,2,2,2,2). Every enumerated term satisfies them.
2. **H-momentum with oscillators, and Rule 5** (1107.2137; restated in 1301.2322 Eq. 2.25 and its algorithm item 4; 1401.6162). No stratum field carries oscillators, so H-momentum fixes N̄_R^i = Σ_α q^i_sh − 1. A ℤ₂ plane has worldsheet instantons only if t_i ≥ 3 fields are twisted in it. Without them Rule 5 needs N̄_R^i = 0. That forbids:
   - the untwisted quintics (Kappl et al. Eq. 3.30);
   - every trilinear dressed by φ₁φ₂ or φ₆φ₇.

   **32 of 24F's 57 operators are forbidden** (A02: MINOR, because V1's pivots survive; its effect on V2 is graded under F7).
3. **Rule 4.** It applies only when every twisted field of a coupling sits at the same fixed point of a plane with instantons. In a ℤ₂ plane with generic radii the lattice automorphism group is ℤ₂, and Rule 4 adds nothing beyond R-charge conservation. Only at the square point U = i (ℤ₄) can it add zeros. Kappl et al. use six orthogonal lattice vectors with free radii. Rule 4 is therefore flagged, not applied, and is moduli-special (Honest Open Limits). Rule 6 needs two non-prime planes and does not apply to ℤ₂ × ℤ₂.
4. **Correlators that vanish by symmetry.** The D4 swap σ (n₁ ↔ 1 − n₁, exact because W₁ = 0) pairs:
   - n₇/n₈, φ₁₁/φ₁₂, φ₁₃/φ₁₄, x₄/x₅, y₃/y₅, y₄/y₆ and x̄₄/x̄₅;

   It forces two kinds of relation:
   - ties: c(σt) = s·c(t) between paired terms;
   - vanishing: a term mapped to minus itself has coefficient 0. This is W043 (x₃x₄x₅·…) in the 57 and 21 terms in the augmented set.

**Do these relations make the 16 equations dependent?** Numerical, not certified ([v1_probe.json](outputs/v1_probe.json), `coefficient_rank.d4_tied`):
- In terms of the independent D4 classes, the coefficient matrix has rank 15 at random points of 24F's 57-term truncation with Rule 5. There, certificate 3 does not hold under the string relations.
- At the augmented Rule-5 truncation (1,388 terms, 697 classes) the rank is 16 at random torus points.
- On the D4-symmetric locus Z (dimension 9, all 4⁶ = 4,096 sign components) the rank is between 10 and 16.

The stratified incidence argument then gives:
- dim I ≤ N′ + 15 − 16 off Z;
- dim I ≤ N′ + 9 − 10 on Z;

both less than N′, so the D4-tied coefficients are generically obstructed too. Because the ranks are floating-point SVD values at sampled points, this part is numerical (A03: MINOR).

### 2.5 V1 grade

**V1: CERTIFIED-WITH-SCOPE.** Scope:
- **Certified:** no F-flat point on the open torus of the witness stratum at fixed generic T/U, for independent coefficients outside a proper Zariski-closed set of every finite truncation. The deficit is 1 at all orders.
- **Numerical only:** the same under the known string relations (D4 ties, σ-odd zeros, Rule 5 zeros).
- **Not covered:** special T/U points (Rule 4 at U = i, enhanced lattice symmetry); relations among integrated correlators beyond D4; the boundary strata of the chart (other orbit types).

24F's frozen rule (`verdict.variant`) returns F-OBSTRUCTED only if both `exact_elimination` (certificate 1) and `genericity` pass. With certificate 1 failing at all orders, that rule would return UNDECIDED for V1, and its scoring would still say HOLD. This audit grades V1 with its own pre-stated rule ([verdict.py](verdict.py)), which rests on certificate 3, the all-order deficit and the D4 check.

## 3. V2 and the C1 input preflight (probe C)

### 3.1 Which couplings depend on T/U (A04)

**Certified structural statement.**
- A coupling depends on (T_i, U_i) holomorphically only through worldsheet instantons in plane i, which exist only if t_i ≥ 3 fields are twisted there (1301.2322 §2.3; hep-th/9211027).
- Every trilinear has t_i ≤ 2 in every plane: a ℤ₂ × ℤ₂ trilinear is T₁T₂T₃, twisted–twisted–untwisted or purely untwisted. So **every trilinear is a moduli-independent constant**:
  - U₁U₂U₃ is the gauge coupling;
  - T₁T₂T₃ couplings are O(1) on the factorisable lattice (hep-th/0612044 §5.2).
- The T-dependence of the Kähler normalisation is non-holomorphic, so it cannot move a zero of W.

Per row ([v2_probe.json](outputs/v2_probe.json)). The leading terms are the lowest-order non-vanishing terms: Rule-5 allowed and not σ-odd.

| Row | Leading degree | Leading terms | Instanton planes (leading) | σ-odd terms skipped (degree) | First T/U-dependent term (degree; planes) | 24F pivot |
|---|---:|---:|---|---|---|---|
| n1[0] | 3 | 2 | none (constant) | — | 9; 1, 2, 3 | — |
| n2[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W007 |
| phib12[0] | 3 | 3 | none (constant) | — | 9; 1, 2, 3 | — |
| phib2[0] | 15 | 4 | 1, 2, 3 | — | the leading term | W019 |
| phib3[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W020 |
| phib4[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W023 |
| phib7[0] | 3 | 1 | none (constant) | — | 9; 2, 3 | W026 |
| x2[0] | 3 | 1 | none (constant) | 11 | 9; 1, 2, 3 | — |
| x3[0] | 13 | 20 | 1, 2, 3 | 7, 9, 11 | the leading term | W040 |
| xb3[0] | 11 | 2 | 2, 3 | — | the leading term | W029 |
| xb4[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W030 |
| xb5[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W033 |
| y3[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W044 |
| y4[1] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | W050 |
| y5[0] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | — |
| y6[1] | 3 | 1 | none (constant) | — | 9; 1, 2, 3 | — |

24F's pivots W019 (φ̄₂) and W029 (x̄₃) carry instanton planes; so does W040 (x₃, degree 15). In the x₃ row the lower-order x₃x₄x₅ terms of degree 7, 9 and 11 (W043 among them) are σ-odd and vanish, so that row is led by 20 instanton-dependent terms of degree 13. The other eight pivots (W007, W020, W023, W026, W030, W033, W044, W050) are constant trilinears. Summary: 13 of 16 rows are led by moduli-independent trilinears, 11 of them by a single one. In those 11 rows the next non-vanishing Rule-5 term has degree 9 and is already T/U dependent (instanton planes 1, 2, 3; planes 2, 3 for φ̄₇). The rows φ̄₂ (degree 15), x₃ (degree 13) and x̄₃ (degree 11) are led by instanton-dependent terms.

### 3.2 Is the V2 escape physically plausible?

**Inference, not a certificate.**
- In each of the 11 rows led by a single moduli-independent trilinear, F_r = c₀ m₀ (1 + Σ_k (c_k(T,U)/c₀) m_k/m₀).
- Here m_k/m₀ is a product of at least 6 further fields in string units, and c₀ is a T/U-independent constant.
- The instanton sums c_k(T,U) stay O(1) or smaller throughout the fundamental domain (the quantum parts are ratios of Γ-functions with O(1) arguments, 0711.4894 §4).
- For such a row to vanish, the higher-order terms must cancel an O(1) constant.
- X24B-A11 (`52a50ba`) found that on this stratum the smallest possible largest squared norm is 24.0κ, i.e. 0.16–0.52 M_str depending on the FI and M_str conventions. So the expansion parameter ε is not parametrically small here. With the 6-field gap between the trilinear and the first T/U-dependent term, ε^6 is at most about 2×10⁻⁵ to 0.02 (the bound assumes every extra field sits at the largest VEV).
- This leaves a dichotomy:
  - Where the expansion is controlled (ε near its lower end), the constant leading term dominates and the row cannot vanish.
  - Where it is not (ε → O(1), the regime in which Kappl et al. flag loss of control), a cancellation is conceivable, but the truncated superpotential no longer describes the vacuum, which is a C1 control failure rather than a vacuum.
- T/U cannot make some c_k anomalously large instead: that does not happen inside the fundamental domain, and a T-dual image is the same point.

A V2 root would also pin T and U by matter F-terms at the string scale, with no separation of scales. At the self-dual point, extra lattice symmetry adds Rule-4 zeros (U = i), which can only remove terms.

The deficit itself does not obstruct V2 (16 rows against 21 moduli, all-order deficit −5). The obstruction is the leading-order structure, so the grade is **PLAUSIBLY-OBSTRUCTED** rather than certified.

### 3.3 24F's eight-equation block (F7: MAJOR)

24F's next step tests "the eight-equation block involving two neutral matter products and six T/U offsets" in an affine jet where every operator coefficient gets six T/U slopes (24F `algebra.coefficient_draw`, read as data). Two facts make that block moot:
- The neutral matter products enter the trilinear-led rows only through the 32 degree-5 operators (trilinear × degree-2 neutral product). All 32 are Rule-5 forbidden, so their coefficients are zero.
- The six T/U slopes multiply trilinear coefficients that are moduli independent at tree level (§3.1), so the slopes are zero.

Inference: the block's projected elimination tests a coefficient model that the string selection rules contradict. 24F did state that "computing string amplitudes … has no validated cost here".

### 3.4 What the preflight needs and whether it is published

**Data needed.** For each of the 16 rows, the holomorphic tree-level coefficients c_t(T_i, U_i) up to the first T/U-dependent term. In the trilinear-led rows that term has degree 9 (11 to 15 in the three rows led by instanton terms). These are integrated L-point heterotic correlators with:
- L ≥ 9 in the trilinear-led rows, up to L = 15 (φ̄₂);
- up to t_i = 14 ℤ₂ twist fields in one plane;
- picture-changing insertions (N̄_R^i = 2 in instanton planes);
- L − 3 ≥ 6 integrated worldsheet positions.

**Published (each read through alphaXiv):**

| arXiv | Content relevant here | Covers the preflight? |
|---|---|---|
| [hep-th/9211027](https://www.alphaxiv.org/abs/hep-th/9211027) | ℤ_N × ℤ_M four-twist correlator and three-point couplings with T/U dependence | No: L ≤ 4 |
| [0711.4894](https://www.alphaxiv.org/abs/0711.4894) | Choi–Kobayashi L-point framework (classical action, quantum part, normalisation "up to … Kähler potential"); explicit only for L = 2, 3, 4 | Partially: for ℤ₂ (k = N/2) the authors call the area rule "somehow ambiguous" (near Eq. 53). Their polygon condition M = L − 2 holds in a ℤ₂ plane only for t = 4 twist fields; for t = 6, 8, 14 the non-polygon case is treated heuristically |
| [hep-th/0310257](https://www.alphaxiv.org/abs/hep-th/0310257) | Abel–Owen N-point twist correlators for intersecting D-branes | No: open strings, no heterotic picture changing; the orbifold case needs a modified polygon count |
| [hep-ph/9504371](https://www.alphaxiv.org/abs/hep-ph/9504371) | Selection rules (H-momentum, oscillators) for nonrenormalisable ℤ_N couplings | Rules only, no magnitudes |
| [1107.2137](https://www.alphaxiv.org/abs/1107.2137), [1301.2322](https://www.alphaxiv.org/abs/1301.2322), [1401.6162](https://www.alphaxiv.org/abs/1401.6162) | Rules 4, 5, 6 and R-charge conservation | Rules only. Derived without discrete Wilson lines |
| [hep-th/0612044](https://www.alphaxiv.org/abs/hep-th/0612044) | ℤ₂ × ℤ₂ lattices; only T₁T₂T₃ trilinears, all O(1) | Trilinears only |
| [1012.4574](https://www.alphaxiv.org/abs/1012.4574) | The model (Kappl et al.) | — |

**Not verified:**
- hep-th/9207049 (Erler–Jungnickel–Spaliński–Stieberger, Nucl. Phys. B397 (1993) 379): alphaXiv could not retrieve the PDF.
- Burwick–Kaiser–Müller (Nucl. Phys. B355 (1991) 689) and Lauer–Mas–Nilles (Nucl. Phys. B351 (1991) 353): pre-arXiv, seen only through citations in hep-th/9211027 and hep-th/0612044. Those citations place them among three-point (Yukawa) results.

**Conclusion.**
- The general L-point framework is published (0711.4894).
- The integrated ℤ₂-plane couplings with 7–15 fields and picture changing that the preflight needs are not.
- The 8-equation block cannot be tested with published formulas.
- The preflight has **no validated cost**: it is an analytic calculation (multi-twist ℤ₂ correlators, their Pochhammer-cycle normalisation, integration over at least 6 worldsheet positions), not a CPU job. 24F's 4 core-hours cover only the elimination after that data exists.
- Grade: `preflight_route_published = PARTIAL`.

### 3.5 V2 grade

**V2: PLAUSIBLY-OBSTRUCTED.** It is not UNDECIDED-WITH-ROUTE, because no published, costed route exists (§3.4). It is not OPEN, because 11 rows are led by a single moduli-independent constant on the torus. A root therefore needs string-scale VEVs or an out-of-domain coupling (§3.2).

## 4. Other strata (probe D, scope only, no search)

- **The parity-only fixed space.** It is larger (no odd-lift condition), but it loses the light-Higgs protection: X24B F04 found Higgs mass rank 6, so C2 fails. It is not a candidate.
- **Other R-element lifts that keep the exact parity.** Candidates:
  - other lifts of the X23D group (4,096 discrete parts × lifts);
  - the 1,023 unresolved parity parts.

  A search would:
  1. enumerate lifts that keep P exact and the Higgs pair massless;
  2. recompute each joint fixed space, the orbit and the Ward rank with this audit's [fixed_space.py](fixed_space.py);
  3. keep the strata with more moduli than equations and an all-order lattice deficit ≤ 0;
  4. only then run the F/D analysis of §2.

  **Estimated cost:** 2–4 local core-hours for steps 1–3, $0 remote. The estimate scales this audit's 4.4 CPU-s per fixed-space count by about 2–3 × 10³ lifts and adds the lattice checks. Step 4 is costed per surviving stratum.
- **Boundary strata of the aligned chart.** Points with some chart coordinates zero have larger stabilisers. They are different orbit types and are not covered by V1.
- **Decision.** Erratum 55 (D3) made 24B the last strict-tier-A search on this model. Any of these is a new search and needs the user (option (c) if the user wants it).

## 5. Pre-registration, controls, replay and hygiene of 24F (probe E)

[replay_24f.py](replay_24f.py) extracts 24F at `7df2ba5` twice with `git archive` into the session scratchpad (one copy replayed, one kept pristine). It runs 24F's documented sequence and compares every regenerated file with the committed bytes. [replay_24f.json](outputs/replay_24f.json):

- **Pre-registration (A05).** All 8 frozen files (`design_gate.json`, `superpotential_terms.tsv`, `verdict.py`, `solver.py`, `controls.py`, `algebra.py`, `model.py`, `freeze_terms.py`) are byte-identical from gate `551730e` (11:56:15) to final `7df2ba5` (12:04:59). The gate held no results file, no solutions and no figure. 24F's `test_grade_flip` flips draw and genericity grades and passes in the replay. VERIFIED_PASS. The decision rule and controls were in the gate commit (`verdict.py`, `controls.py`, `solver.py`).
- **Controls (A06).** The positive control gives F-FLAT-WITNESS (strict Krawczyk inclusion on 3 toy boxes). The negative control gives F-OBSTRUCTED with saturated basis [1]. The residual trap at 1/2000000000000 = 5×10⁻¹³ is rejected. The exported witness has D exactly 0 and is not generically F-flat (trilinear source in F_n₁). VERIFIED_PASS.
- **Replay (A07).** The documented sequence (`freeze_terms.py`, `reproduce.py stage1`, `lean_replay.py`, `figures/plot_counts.py`, pytest) exits 0 at every step. pytest: 130 passed, 0 failed, 0 skipped, 0 warnings. Lean: 60 theorems, 0 warnings, 0 sorry, no axioms, and the 3 mutations (superpotential charge, modulus count, strict toy inclusion) all rejected. Every regenerated file is byte-identical to the commit. Replay CPU about 51 s. VERIFIED_PASS.
- **Hygiene (A08).** 36 files; `diff -r` against the mirror is empty; the figure uses ArialMT only at 300 dpi; no banned-token hit in names or bytes. VERIFIED_PASS. 24F uses no external data beyond the transcribed Kappl et al. tables (cited, derived values).

## 6. Definition-of-Done gates

- **Link 3 (C1, strict C4 tier A).** The audited result banks a scoped obstruction for the Kappl ℤ₄^R witness stratum:
  - V1: certified for independent generic couplings, numerical under the string relations;
  - V2: plausibly obstructed.

  This meets the O118 trigger at V1 scope ("a certified absence … for generic couplings"). It moves the model's status to the user under Human Escalation Gate ii. No Core Link moves toward PASS.
- **Gate 5, Links 1, 2 and 4:** unaffected.

## 7. What the Lean file covers

[lean/Checks.lean](lean/Checks.lean) (Lean 4.36.0, pure Init, generated by [lean_gen.py](lean_gen.py) from this audit's data) proves, by kernel `decide`:
- the count arithmetic: 28 − 13 = 15, 18 − 2 = 16, 15 + 6 = 21, and the all-order deficits 1 (V1) and −5 (V2);
- the 11-row block is not overdetermined;
- the F_φ̄₂ charge sums: each of the four order-11 dressings and W019·φ₁φ₂, W019·φ₆φ₇ satisfy the W character (16 exact entries plus torsion);
- the four dressings have order 11 and give pairwise distinct chart monomials;
- the exponent-lattice rank is at least 15, via a 15 × 15 integer minor M with M·adj(M) = det(M)·I and det(M) ≠ 0;
- the image vectors are orthogonal to the torus directions, and the torus rank is at least 11 (second minor);
- the chart has 26 coordinates.

The upper bound rank ≤ 26 − 11 = 15 follows by rank–nullity; Lean does not formalise it. The positive-neutral-vector argument and all D4 numerical ranks are outside Lean. Status: 22 theorems, 0 warnings, 0 errors, no sorry, no native_decide, no imports. `#print axioms` gives at most {propext, Classical.choice, Quot.sound}; 11 theorems use none. 5 of 5 recorded mutations break compilation: r0 count 28 → 27, W019·φ₁φ₂ dressing, an extra factor in an order-11 dressing, an adjugate entry, and image rank 15 → 14.

## 8. Reproduction and budget

- `python3 -B reproduce.py <scratch_dir>` runs every step serially through [guard.py](guard.py): 1-minute load ≤ 16, thread caps 2/2/2/4, CPU logged to [cpu_log.tsv](outputs/cpu_log.tsv).
- Total CPU: below 0.1 (exact value: `cpu_core_hours` in the handoff) core-hours of the 5-hour cap. $0 remote.
- Methodological choices: [decisions.tsv](decisions.tsv). Findings: [findings.tsv](findings.tsv). Handoff: [wave24_handoff.json](wave24_handoff.json).

## Honest Open Limits

1. **The string-relation part of V1 is numerical.**
   - The D4-tied ranks are floating-point SVD values at sampled points: random torus points, plus one random point on each of the 4,096 components of Z.
   - A rigorous stratified argument needs dim{x : rank(x) ≤ k} < k for every k. Sampling cannot exclude lower-dimensional rank-drop loci off Z or inside Z.
2. **Only the D4 relations are imposed.** Further relations among integrated correlators were not derived. Candidates include modular-symmetry relations at special T/U, Rule 4 at U = i, and relations from the freely acting ℤ₂. They could lower the rank further.
3. **Rule 5's derivation (1107.2137, 1301.2322) assumes no discrete Wilson lines.**
   - Using it here assumes Wilson lines (W₂ = W₄ = W₆) and the freely acting ℤ₂ change only gauge momenta, γ-phases and global cosets, not the local monodromy that decides instanton existence. That is an inference.
   - Rule 5 is a statement about the tree-level holomorphic superpotential. Effective couplings induced through the Kähler potential (1301.2322 §5) are not considered.
   - V1 does not depend on Rule 5; V2's grade and F7 do.
4. **V2 is a plausibility argument.**
   - No certificate excludes roots with string-scale VEVs, or at special T/U where Rule 4 or enhanced symmetry changes the coefficient pattern.
   - The stratum's VEVs are at least 0.16–0.52 M_str (X24B-A11), so the leading-order dominance it relies on holds only at the controlled end of that range.
5. **Scope of the stratum.** V1 covers the open torus of the aligned chart, the witness's orbit type. Boundary strata and other lifts (§4) are not covered.
6. **Completeness of the enumerations relies on a floating-point MILP.** The claims that there are exactly 4 minimal φ̄₂ dressings, exactly 51 minimal ties and the leading-term tables depend on it. Every statement of existence (at least 2 distinct monomials, allowed order-13 multiples) is exact and Lean-checked.
7. **Literature not read:**
   - Erler–Jungnickel–Spaliński–Stieberger (hep-th/9207049, PDF not retrievable);
   - Burwick–Kaiser–Müller and Lauer–Mas–Nilles (pre-arXiv).

   Their content is inferred from citing papers. If any gives integrated ℤ₂ L ≥ 9 couplings, the V2 grade would move to UNDECIDED-WITH-ROUTE.
8. **"Generic" for the full series** is a countable intersection of Zariski-open sets, not one Zariski-open set (§2.3).
9. **Process (A09).** One exploratory read ran at load 26 before the guard existed (about 6 CPU-s).
