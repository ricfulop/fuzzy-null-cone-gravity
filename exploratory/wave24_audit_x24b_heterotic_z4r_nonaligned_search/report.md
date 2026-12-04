# Audit X24B · Track 24B non-aligned Kappl orbifold witness

**Verdict: WITNESS CONFIRMED-WITH-CORRECTIONS.** The exact parity is CONFIRMED and the auxiliary lift is CONFIRMED as a symmetry. C2 completeness: PASS. Strict tier A at the operator level: PASS. Model: **REOPEN** (recommended, not decided).

The witness passes every frozen criterion on an independent spectrum engine. The corrections do not change any 24B grade. The first concrete obstruction lies outside the frozen criteria, in F-flatness. At the exported point, trilinear superpotential terms allowed by the frozen selection group give nonzero F-terms. A Nelson–Seiberg count in the joint fixed space is tight: 16 equations against 15 matter moduli, or 21 once the six untwisted moduli enter.

The single next computation is the joint F- and D-flatness solve on the joint fixed space, about 2 local CPU core-hours, $0.

Audited: 24B gate `a3a58637a959ccd7642ceeb7d218cfc58fe10602`, result `a629f322bcc12dcc50f5a15f42f97969387ea51c`. Base `35f67a9`. No 24B code is imported. The only 24B input is the witness certificate's numbers, copied to `data/witness_24b.json` with its sha256.

## Verdict per task

| Task | Verdict | Severity | Result |
|---|---|---|---|
| 1 · D-terms, FI sign, rank, stabilizer | PASS | VERIFIED_PASS | Exact Cartan residual zero; rank 8; hypercharge is the only unbroken U(1); complex stabilizer of dimension 15 = SU(3)c × SU(2)L × SU(2)_z × U(1)_Y. Neither stratum depends on the FI sign. |
| 2 · Exact ℤ₂ parity | CONFIRMED | MINOR ×2 | Order 2, fixes every VEV, −1 on all 15 matter multiplets, anomaly-free, forbids LQD/LLE/UDD/LH_u at all orders. Corrections: it is −1 on (h̄₄,h₄) and (δ̄₁,δ₁). Its R part does not reduce to gauge × abelianized space group. |
| 3 · Auxiliary odd-θ lift | CONFIRMED | VERIFIED_PASS | In the frozen group and the stabilizer; θ phase 1/4; matter phases (1/6,1/3,1/3,1/2,0); universal mixed phase 1/2 (Green–Schwarz). QQQL, ūūd̄ē and μ are forbidden perturbatively. |
| 4 · C2 completeness | PASS | VERIFIED_PASS | Full 6×9 and 6×3 blocks: ranks 5 and 3 (upper = lower), 20 exact dressings, D4-tied numeric ranks 5 and 3. All 33 SM-charged fields accounted for; N_H = 1; three generations. |
| 5 · Consistency | PASS | VERIFIED_PASS | Gauge-equivalent to an aligned support; only x₁x₄x₅ is a nonzero baryon, so S1 does not apply. X23F's miss was a sampling miss. Erratum 54 amendment below. |
| 6 · Pre-registration | PASS | VERIFIED_PASS | Gate precedes result; frozen files unchanged; witness and odd lift inside the frozen class; WITNESS computed from grades; flip test works. |
| 7 · Robustness | OPEN | OPEN ×5 | F-terms nonzero at the point (trilinear). VEVs up to 0.29–0.93 M_str (0.16–0.52 at the stratum optimum). A nonperturbative dimension-5 channel at 0.0026–0.59 of the bound. C3 rank-3 patterns allowed. |
| 8 · Hygiene | PASS | VERIFIED_PASS | 24B: 79 passed, Lean 6 theorems, 5 live mutations, Checks.lean regenerated identically, exact replay WITNESS. No PDFs; quarantine-free. |

### 24B findings

| 24B finding | Grade | Basis |
|---|---|---|
| F01 controls | VERIFIED_PASS | Published support: rank 7, two unbroken U(1)s, recomputed in this audit's engine |
| F02 remnant cover | VERIFIED_PASS | Exact replay only (not recomputed) |
| F03 R-type exclusion | VERIFIED_PASS | Exact replay only (not recomputed) |
| F04 maximal parity ranks (6,3) | VERIFIED_PASS | Replay. At the witness, removing the odd lift also gives Higgs rank 6 |
| F05 F-flatness and higher orders | OPEN | Upheld and sharpened (A10) |
| F06 M02, C1, C3, Link 4 | OPEN | Upheld; costed below |
| F07 joint witness | VERIFIED_PASS | Every number recomputed independently; corrections A04 and A05 |

Tally over all 23 rows of `findings.tsv`: 0 CRITICAL, 0 MAJOR, 2 MINOR, 14 VERIFIED_PASS, 7 OPEN.

## Certified results (exact arithmetic)

**Spectrum (A02).** This audit's engine (`spec_engine.py`) reconstructs 178 left-chiral states, 92 irreps, from (E.1)–(E.5). They are identical to the dumps of X23D's engine (`6030ce7`) and of the X23F engine 24B uses. `labels.py` re-derives all nine printed U(1) columns as exact root-orthogonal vectors. The table weights are the negatives of the engine weights, and the hidden slot order is (z, y).

**FI sign (A01).** The FI convention is $D=\sum_i p_i|v_i|^2+\kappa T$ with $\kappa=c\,g^2M_P^2/192\pi^2>0$ ([hep-th/0606187](https://www.alphaxiv.org/abs/hep-th/0606187) Eq. 6.1; [0708.2691](https://www.alphaxiv.org/abs/0708.2691) App. B).

- T is root-orthogonal and equals −6 × the printed q_anom generator.
- The printed Tr q_anom is +360 (q_anom(φ₁) = 4).
- The witness norms solve the Cartan equation with −T and fail with +T.
- **Both supports are sign-neutral.** Kappl's published support and the witness support (directions fixed, x₄/x₅ off-diagonal cancellation imposed) each admit exact, strictly positive rational solutions for both signs (`fi_sign.py`, `probe_robust.support_sign_test`). The active set, rank, stabilizer and C2 depend only on the support and the directions, so no conclusion of 24B depends on the FI sign. 24B's "flipped sign rejected" control is a statement about norms only.

**Vacuum (A03).**

- The SU(3)_h moment is 5·I, SU(2)_y is 26·I and SU(2)_z is 0. The x₄/x₅ off-diagonal entries are +12/5 and −12/5 and cancel.
- 27 of the 112 invariant generators are nonzero: 15 singlets, x₁x̄₁, x₁x̄₂, x₁x₄x₅ and 9 y-brackets.
- Their U(1) charges have rank 8; hypercharge is orthogonal to all of them and is the unique survivor.
- **Complex stabilizer.** The Lie-algebra annihilator of the VEV has dimension 15. Its root rank per factor is SU(3)c 6, SU(2)L 2, SU(3)_h 0, SU(2)_z 2 and SU(2)_y 0, plus 5 Cartan directions. That is SM × SU(2)_z × U(1)_Y.

**Parity (A04, A05).** e = (0,1,3;0⁶), θ phase 1 ≡ 0, so it is non-R.

- 2·phase ≡ 0 on all 178 weights.
- Phase 0 on all 28 VEV components, including both components of x₄ and x₅.
- Phase 1/2 on all 15 matter multiplets.
- All five mixed instanton phases are 0, and it commutes with SU(3)c, SU(2)L and SU(2)_z.
- **Correction A04.** It is −1 on h̄₄, h₄, δ̄₁, δ₁ and +1 on the other 5+5 doublets and 2+2 triplets, including the marked pair (h̄₁, h₁). 24B says "even on the marked Higgs fields", which is right. The brief's "+1 on all Higgs-type fields" is not. The odd pairs are massive vector-like states, a fourth lepton-like doublet pair and a d̄-like triplet pair. They change neither C2 nor tier A, but they feed A09.
- **Correction A05.** The R part R′₂R′₃³ is the H-momentum of the twist θ. It is not a character of (gauge weight, six ℤ₂ charges) on the spectrum: the exact HNF of [12w | ℤ₂ | R′₂+3R′₃ mod 4] leaves an obstruction generator 2 mod 4. The parity is therefore a gauge × internal-Lorentz (H-momentum) element, not gauge × abelianized space group. It is exact exactly as far as the frozen H-momentum rules are, the same footing as the whole X23D group and Kappl's own ℤ₄^R. It is anomaly-free and non-R.
- Odd Y = 0 singlets (N^c candidates): n5, n6, n9, n̄1, n̄2, φ4, φ9, φ10 and φ̄1, φ̄5, φ̄6, φ̄8, φ̄9, φ̄10, φ̄11.

**Auxiliary lift (A06).** e = (0,0,1;0⁶) is R′₃, the plane-3 ℤ₄^R of the frozen group: "three ℤ₄^R symmetries at the orbifold point, stemming from the three ℤ₂ orbifold planes" (Kappl et al. §3; [1012.4574](https://www.alphaxiv.org/abs/1012.4574)).

- It fixes all 28 VEV components. Its θ phase is 1/4, so W has phase 1/2.
- Matter phases are (1/6, 1/3, 1/3, 1/2, 0), and the marked h̄₁, h₁ have phase 0.
- **Convention check.** QQQL = 3/6 + 1/2 ≡ 0 and ūūd̄ē = 2/3 + 1/3 + 0 ≡ 0, both ≠ 1/2, so both are forbidden. μ (0) is forbidden. Yukawas (1/2) are allowed. LH_u (1/2) is allowed by this lift alone and forbidden by the parity.
- The mixed phases are 1/2 for all five factors, a universal anomaly cancelled by Green–Schwarz (the same status as Kappl's ℤ₄^R, App. A.1).
- None of the five instanton characters lies in the stabilizer lattice L. Adding them removes the lift and keeps the parity. The extra allowed edges are exactly 24B's 11 Higgs edges (including h̄₁h₁), plus h̄₄ℓᵢ and d̄ᵢδ₁ outside the 6×6 and 3×3 blocks.
- At order m₃/₂ this leaves μ (desired), QQQL and ūūd̄ē with coefficients ∝ m₃/₂/M_P² (negligible), and h₄–ℓ and δ̄₁–d̄ mixing (A09).

**C2 (A07).**

- L is the Z-span of the 27 active characters plus torsion.
- **Higgs block.** The all-order L̄(6) × L(9) pattern has exactly 24B's 15 Higgs edges, with no h̄–ℓ entry. The even block has rank 4 and the odd block h̄₄ × {h₄, ℓ} rank 1, so the total is 5.
- **Triplet block.** D̄(6) × D(3) has exactly 24B's 5 edges (rank 3); d̄ᵢδ₁ is forbidden perturbatively.
- **Dressings.** Every one of the 20 upper entries has an explicit nonnegative dressing in active invariants, found by MILP and re-verified exactly, so it is nonzero at the witness. Degrees: 1 for 12 entries, 3 for 6, 7 for h̄₄h₄ and δ̄₁δ₁.
- **Generic rank.** Random coefficients with D4-tied partners, for both tie signs, give ranks 5 and 3.
- **SM-charged states.** The full list is 33 fields: q 3, ū 3, d̄ 3, ℓ 3, ē 3, h̄ 6, h 6, δ̄ 3, δ 3, all with standard hypercharge. None is hidden-charged or fractionally charged; there are no other exotics.
- The light Higgs pair is h̄ ∈ span(h̄₁, h̄₃) and h ∈ span(h₁, h₃, h₅, h₆), both even, so N_H = 1.
- Light leptons are exactly ℓ₁..₃ and light d̄ exactly d̄₁..₃ perturbatively (the odd lift forbids h̄₄ℓ and d̄δ₁). The parity forbids L–H_d mixing.

**Tier A (A08).** LQD, LLE, UDD and LH_u lie outside L and outside L plus instanton characters, for every generation and also with h₄ and δ̄₁ as lepton or d̄ candidates. T·Y = 0, so hypercharge has no GS mixing and stays massless. k_Y = 2|Y|² = 5/3.

**Consistency (A14).** Rotating x₄ → √5 e₂ and x₅ → √5 e₃ gives an aligned, one-component-per-field point with the same Cartan sums, a zero hidden off-diagonal, the same 27 active invariants and stabilizer dimension 15. The only nonzero baryon is x₁x₄x₅; x₁x₂x₃ = 0 because x₂ and x₃ carry no VEV.

- **S1.** Erratum 54's S1 (x₁x₄x₅ and x₁x₂x₃ forcing incompatible eigenphase multisets) needs both baryons, so it does not apply.
- **X23D's group.** The witness lies inside X23D's group.
- **Why X23F missed it.** The point lies in exactly the aligned class X23F sampled. Its stabilizer needs an odd-θ element whose matter phases are not the prescribed ℤ₄^R ones. X23F's targeted campaigns required the prescribed phases, and its 1,500 untargeted parity runs never drew this 26-field support. This is a sampling miss, not a structural one.

**Pre-registration (A15).**

- **Gate order.** Gate `a3a5863` (parent `35f67a9`) is an ancestor of `a629f32`. `design_gate.json`, `verdict.py` and `test_gate.py` are byte-unchanged.
- **Class and target.** The class is "fixed spaces of the X23D group … all components and their superpositions". The witness is a point of the parity's fixed space. The parity is the frozen target type: even θ, matter phase 1/2, marked Higgs phase 0.
- **The odd lift.** It is not an added assumption. It is an element of the point's stabilizer, which the frozen C2 rule ("all-order upper bounds use the stabilizer character lattice") already includes.
- **Decisions.** D18–D22 are search-strategy refinements inside the class. `decisions.tsv` did not exist at the gate; all 22 decisions were logged after it, which is allowed.
- **Verdict rule.** WITNESS is computed by `class_grade`/`decide` from four PASS grades. Both flip tests pass: the synthetic one and the real witness with C2 → OPEN, which gives CLOSED-COVERAGE.

**Hygiene (A16).** Replayed by `replay_24b.py` in a scratch `git archive`:

- pytest: 79 passed, 0 failed, 0 skipped.
- `lean_replay.py`: 6 theorems, 0 warnings, 0 sorry, axioms ⊆ {propext, Classical.choice, Quot.sound}, 5 mutations rejected, Checks.lean regenerated byte-identically.
- `reproduce.py`: "WITNESS [512, 1536]"; `--verify-witness` gives WITNESS with C2, D1, S1 and rank all PASS.
- The 41 committed files contain no PDFs.
- `c3c4dca`, `a0a5f68` and `417c8be` are not ancestors.

## Numerical results and estimates (not certificates)

**F-flatness (A10).** The term lists are exact; that their F-terms are nonzero assumes generic couplings.

- **Allowed terms.** Generators that vanish at the point but have nonzero gradient there, dressed by MILP, give 22 linear F-term sources allowed by the frozen group. The trilinear ones are n₁n₈φ₁₂, n₂n₃φ₂, φ̄₁₂φ₂φ₈, φ̄₃φ₁φ₅, φ̄₄φ₂φ₆, φ̄₇φ₁φ₇, x₁x̄₄φ₁₁, x₁x̄₅φ₁₂, x₂x̄₁φ₂, and y₁y₃φ₁₁, y₁y₅φ₁₂, y₂y₄φ₁₁, y₂y₆φ₁₂. With generic couplings F ≠ 0 at the exported point.
- **No VEV-only superpotential.** No monomial in the active invariants has the superpotential's character. A neutral monomial φ₆φ₇ exists, so cancellations between orders are possible only at O(1) values of φ₆φ₇/M_str².
- **Nelson–Seiberg count.** In the joint fixed space of (parity, odd lift), the R-charge-0 components are exactly the 28 VEV components. The gauge orbit inside them has dimension 13 (centralizer 28 − stabilizer 15), which leaves 15 moduli. There are 18 R-charge-2 components, less 2 identities from the SU(2)_y raising and lowering generators, so 16 equations.
- **Reading.** 16 > 15 is overdetermined unless the couplings depend on the six untwisted T and U moduli (21 ≥ 16), which would then be fixed at the string scale. This is the Kappl D.13 style of counting, not a proof either way.

**Small VEVs (A11).**

- **Conversion.** $\langle\phi\rangle/M_{\rm str}=\sqrt{c\,n^2/192\pi^2}/\eta$, which is independent of g. It is evaluated for c ∈ {1/2, 1} and M_str = η g M_P with η ∈ {0.216, 0.354, 0.5}.
- **At the witness.** The largest VEV is φ₁₁ with n² = 77, giving 0.29–0.93 M_str.
- **Stratum optimum.** An LP over the stratum (directions fixed, all fields nonzero) lowers the largest norm² to 24.0, giving 0.16–0.52 M_str, carried by φ₁₁ = φ₁₂. With every norm² ≥ 1 the minimum is 35.
- **Verdict.** Small-VEV control is marginal at best.

**Mass scales (A13).** These are coefficient-one estimates.

- (h̄₄,h₄) and (δ̄₁,δ₁) share one degree-7 dressing (φ₁₂²φ₅φ₆φ₈(y₁y₂)², 9 fields). Their masses are 2.4×10⁷–4.5×10¹¹ GeV.
- Together they form a complete 5+5̄, so the one-loop unification shift is universal.
- The other Higgs and triplet masses are 0.03–0.24 M_str.

**Dimension-5 channel (A09).** The terms are exact; the size is coefficient-one.

- qqq·h₄ and ūū·δ̄₁·ē are allowed at all perturbative orders, since h₄ and δ̄₁ carry odd-lift phase 0. Light QQQL and ūūd̄ē stay forbidden perturbatively, because the odd lift forbids h̄₄ℓ and d̄δ₁ mixing.
- Instantons allow h̄₄ℓ and d̄δ₁ at O(m₃/₂). The induced coefficient is C₅ ≈ λ m₃/₂/(M₄₄ M_str).
- The estimate is 0.0026–0.59 of the 10⁻⁷/M_P dimension-5 bound. The ratio is roughly independent of m₃/₂ if m_soft ~ m₃/₂.
- This is a live tier-B risk, not a tier-A failure.

**C3 screen (A12).** The all-order up, down and lepton Yukawa patterns with the light Higgs components have upper rank 3. Every pattern entry also has an explicit dressing, so the lower rank is 3. Several entries are trilinear. Hierarchies and CKM depend on worldsheet-instanton factors that were not computed.

## Robustness costs and the next computation

| Item | Status | Next step and cost |
|---|---|---|
| F-flatness | Obstructed at the exported point; NS count tight | **Single next computation:** joint F = D = 0 solve in the joint fixed space. Truncated W through degree 4 in the active invariants plus the 18 R-charge-2 directions, random O(1) and T/U-dependent couplings, Newton/homotopy with all 28 components nonzero. Then rerun `probe_vacuum`, `probe_masses` and `probe_phases` on the solution and minimize the largest VEV. ≈2 core-h, $0. |
| Small-VEV control | Marginal (0.16–0.93 M_str) | Folded into the F-flat solve (minimize the max VEV), 0 extra |
| C3 | Rank-3 patterns allowed | Light-Higgs Yukawa matrices with Kappl's worldsheet-instanton textures, ≈1 core-h |
| C1 | Unassessed | S, T, U and blow-up modes on the F-flat point; needs a nonperturbative W model; ≥ 4 core-h, after F-flatness |
| C4 tier B | Dimension-5 channel at 0.0026–0.59 of the bound; dimension 6 via the even δ̄₂,₃ at 0.03–0.1 M_str | Couplings of h₄ and δ̄₁ to qqq and ūūē, plus M₄₄ and M₁₁ at the F-flat point, ≈1 core-h |
| Link 4 | None yet | p → e⁺π⁰ from even-triplet exchange near 10¹⁶ GeV is the candidate handle (Hyper-K reach); it needs the tier-B numbers first |

## Erratum 54 amendment (recommended text)

> Erratum 54's second strike is withdrawn as a model-level strike and recorded as a sampling miss.
>
> Keep:
> - S1 for supports containing both x₁x₂x₃ and x₁x₄x₅;
> - the 137 X23F component witnesses failing C2.
>
> Replace the strike sentence with: "24B found, and X24B confirmed with corrections, a leading-order D-flat, rank-8 point with only hypercharge unbroken, an exact anomaly-free non-R ℤ₂ matter parity and perturbative C2 on the full SM-charged spectrum (Higgs rank 5, triplet rank 3, N_H = 1). It is gauge-equivalent to an aligned one-component-per-field support, inside the class X23F sampled, so the miss was a sampling miss of a randomized search whose targeted campaigns required prescribed ℤ₄^R matter phases. F-flatness, small-VEV control, C1, C3, C4 tier B and Link 4 are open."
>
> The two-strike rule no longer blocks this model; any further step is the user's decision under erratum 55 (D3).

**Definition of Done.** Core Link 3 is advanced at the C2 plus strict-C4-tier-A checkpoint, at leading order only. It is not complete: C1, C3, C4 tier B and F-flatness remain open.

## Files

- **Engine and labels:** `spec_engine.py` (own engine), `model_input.py` (E.1–E.5, 3.12), `labels.py` (Table E.2 labels, all columns re-derived), `audit_core.py`.
- **Probes:**
  - `fi_sign.py`: probe 1, FI sign.
  - `probe_vacuum.py`: probe 1, vacuum.
  - `probe_phases.py`: probes 2–3.
  - `probe_masses.py`: probe 4 and operators.
  - `probe_robust.py`: probes 5 and 7.
- **Verdict and handoff:** `verdict.py` (grades → verdict), `handoff.py`, `reproduce.py` (regenerates `outputs/audit_results.json`; `--check` compares).
- **Lean and replay:** `lean_export.py` and `Checks.lean` (6 theorems, 4 live mutations), `replay_24b.py`.
- **Tests:** `test_audit.py`.
- **Data:** `data/` holds the copied Table E.2 transcription, the engine dumps and the 24B witness extract (with sha256 provenance).

Tests: `pytest -p no:cacheprovider -W error -v` gives 124 passed, 0 failed, 0 skipped, 0 warnings. The suite includes one mutation per handoff field (97), the grade flips and the live Lean run.

Resource use: local CPU only, at most 2 threads, one process at a time, about 0.6 core-hours in total:
- Lean runs with mutations: about 0.3;
- two 24B replays: about 0.1;
- this audit's pytest: about 0.1;
- probes and earlier engine work: the remainder.

Remote and cloud spend: $0.

## Honest Open Limits

- **F-flatness is not established.** It is the first obstruction found, and it is concrete. With generic couplings the exported point is not F-flat at trilinear order. Whether an F-flat point exists in the same joint fixed space, and so keeps the parity, the odd lift and C2, is undecided. The Nelson–Seiberg count is a heuristic.
- **Selection-rule scope.** All symmetry statements are relative to the frozen X23D selection group: gauge, the six ℤ₂ space-group charges and the three ℤ₄ H-momenta. Rules outside it could forbid more couplings; exact coupling values (worldsheet instantons) could vanish accidentally. The parity's exactness rests on the H-momentum rule (A05), as does every R statement here, and Kappl et al. state the geometric interpretation of these symmetries is left open.
- **Not recomputed.** The 24B cover and exclusion counts (F02–F04) were replayed, not recomputed. The 1,023 unresolved parity parts are untouched.
- **Normalizations.** FI and string-scale normalizations are uncertain by O(1) factors, so the VEV ratios, mass scales and dimension-5 ratio are bands. The coefficient-one dressing estimates ignore worldsheet suppression and Kähler normalization.
- **Not computed:** the D4-tied rank test uses minimal dressings only. Gravitational discrete anomalies were not evaluated. The Kähler potential beyond leading order, moduli stabilization and the nonperturbative W were not modelled.
- **Unassessed:** C1, C3 hierarchies and CKM, C4 tier B lifetimes, two-loop unification, M02 and Link 4.
