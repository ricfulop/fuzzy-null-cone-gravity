# Wave 22 Audit X22C · Compact chiral G₂ stop/go (audit of Track 22C)

**Verdict: STOP CONFIRMED (scoped). Recommend HOLD for the G₂ Link 3 route.** No compact G₂ construction meets criterion (a), in 22C's screen or in an independent 2017–2026 search of 29 further sources. Two structural reasons are certified. First, the screened compact orbifold classes cannot supply isolated chiral points on an SU(5) locus: orbifold singular sets are never isolated points in dimension seven, orbifold-TCS strata contain no points, and flat T⁷ quotients have no A₄ stratum. Second, in the uniform-lift Witten/AKKL charge class, any residual symmetry that allows μ also allows QQQL. All 10 of 22C's claims stand with the severities 22C gave. Three of them gain notes, one is generalized and one is amended.

- Auditor: claude-opus-5.5. Audited: gpt-6.2-sol, Track 22C.
- Design gate `4eb8e94987b5d6c0b1f3375c54337dca554447dd`; results `1311fad0dbd270aa6a4dfb5e96a31ed1533254e8`.
- Base `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. Local CPU only: under 0.1 of the 6 core-hours. $0 remote spend.

## Core Link statement

**Core Link 3: no positive advancement; one sub-family strike recommended.** The audit moves no Definition-of-Done gate toward PASS. It recommends banking one G₂ strike under erratum 36 rule 3, with the scoped wording below.

| Item | Status after audit |
|---|---|
| C1 (moduli, positive Hessian) | OPEN |
| C2 (three families, one Higgs pair) | UNESTABLISHED |
| C4 tier A | UNESTABLISHED |
| C4 tier B | UNDECIDED |

Core Links 1, 2 and 4 and the bonus link are untouched. Gate passes earned: 0. New conditional falsifiers: 0.

**Scoped STOP wording for the ledger.**

> G₂ strike one, literature-scoped. Through 2026-12-03 no compact G₂ space with a proven torsion-free structure is known (smooth, orbifold or conically singular) that carries a codimension-four SU(5) or SM gauge locus together with codimension-seven chiral conical points on it. Sources: 22C's screen of 34 arXiv sources plus 2 originals, and X22C's re-check with 29 further sources.
>
> Two structural sub-obstructions are certified:
> - The screened compact orbifold classes cannot supply the chiral points. Orbifold singular sets are never isolated points in dimension seven, orbifold-TCS strata contain no points, and flat T⁷ quotients admit no A₄ stratum.
> - In the uniform-lift Witten/AKKL charge class, any residual symmetry that allows μ also allows QQQL.
>
> This is not a no-go theorem for compact singular G₂ compactifications.

**Recommendation: HOLD** (the orchestrator decides).
- **Not PASS.** Zero constructions meet (a).
- **Not KILL.** No theorem excludes compact non-orbifold G₂ conifolds with ADE strata, and a named mathematical route exists (A08).
- **Reopen on:** a proven compact torsion-free G₂ space with an SU(5), SO(10) or SM codimension-four locus, codimension-seven chiral cones on it, and the flat-connection or symmetry data.
- **First computation if reopened:** charts, links and gauge-locus topology (b₁ and π₁ of Q), then the Wilson-line commutant and the charge identity. About one researcher-day and at most 8 local core-hours.

## Per-task verdicts

| Probe | Verdict | Key numbers |
|---|---|---|
| 1 · design-gate integrity and reachability | VERIFIED_PASS, with MINOR notes (A02, A10) | Freeze parent = base. 3 frozen files byte-identical at results. Synthetic GO reached, and flipping a, b or c breaks it. Existence theorems and freely acting quotients both pass (a) as worded. |
| 2 · completeness of the search (decisive) | VERIFIED_PASS: nothing missed (A07); certified sub-obstructions (A05, A06); OPEN route (A08) | 29 new IDs (9 opened, 20 abstracts). 0 meet (a). Lattice-compatible cyclic orders ≤ 12 are {2, 3, 4, 6}. |
| 3 · the closest case (Barbuta M₂₇,₂₇) | VERIFIED_PASS, with MINOR omission (A04) and OPEN inference (A11) | A₄ with 2 K3 crossings; A₁ with 1. Jump circles of order 10 and 4, both of codimension 6. No isolated codimension-7 points under any resolution, quotient or deformation in the source. |
| 4 · literature claims | VERIFIED_PASS, with one MINOR correction (A03) | 14 of 34 IDs opened through alphaXiv; 13 cross-checked via reference lists; 7 by title and ID. 2 of 2 originals re-read. 1 row corrected. |
| 5 · physics findings F06–F08 | VERIFIED_PASS on arithmetic; F07 generalized (A09, MAJOR) | 14 of 14 22C exact checks reproduced. q(QQQL) ≡ −q(μ) mod N: 60,709 tuples and 828 subgroup cases, 0 counterexamples. |
| 6 · hygiene | VERIFIED_PASS (A01), with MINOR test weaknesses (A02) | 22C pytest 62/0/0. Lean: 4 theorems, 4/4 mutations rejected. Every handoff field consistent with the report; 2 fields are not stated there. |

## Per-claim verdicts (22C findings)

| Claim | 22C severity | Audit severity | Status | Audit note |
|---|---|---|---|---|
| F01 | VERIFIED_PASS | VERIFIED_PASS | CONFIRMED | Rule exercised by a reachable synthetic GO. Flags are reviewer judgments; `search_closed` is hard-coded (A02). |
| F02 | VERIFIED_PASS | VERIFIED_PASS | CONFIRMED_WITH_NOTE | Three clauses are stricter than physics; no relaxation flips the STOP (A10). |
| F03 | CRITICAL | CRITICAL | CONFIRMED | Independent search agrees. Scope wording amended as above. |
| F04 | VERIFIED_PASS | VERIFIED_PASS | CONFIRMED_WITH_NOTE | Re-derived from the thesis. A₁ curve and P₄ circle omitted (A04). |
| F05 | MINOR | MINOR | CONFIRMED | Joyce original: 12 tori, (b₂, b₃) = (12, 43). |
| F06 | MAJOR | MAJOR | CONFIRMED_WITH_NOTE | (3, 4, 2) → index 2, displayed cubic anomaly 1. Author list of hep-th/0111179 corrected (A03). |
| F07 | MAJOR | MAJOR | CONFIRMED_GENERALIZED | A property of the uniform-lift mechanism class, not of the example (A09). |
| F08 | MAJOR | MAJOR | CONFIRMED | No compact singular G₂ Hessian exists in either screen. |
| F09 | OPEN | OPEN | CONFIRMED | Without a geometry, neither tier can be evaluated. |
| F10 | OPEN | OPEN | AMENDED | The known chiral cones are non-orbifold. The nearest route is Joyce–Karigiannis gluing with zeros of λ, beyond A₁ (A06, A08). |

**Tallies.**

| Severity | 22C claims (unchanged; 0 changed) | New audit findings A01–A11 |
|---|---|---|
| CRITICAL | 1 | 0 |
| MAJOR | 3 | 1 |
| MINOR | 1 | 4 |
| VERIFIED_PASS | 3 | 4 |
| OPEN | 2 | 2 |

## Probe 1 · Design-gate integrity and reachability

Verdict: VERIFIED_PASS, with MINOR notes.

- **Gate integrity.** In a clone at `1311fad`, the gate's parent is the base. `criteria.json`, `screen.py` and `test_design.py` are byte-identical between gate and results. The gate-to-results diff stays inside the 22C folder, and neither 22C commit descends from the quarantined commits.
- **Existence theorems.** A compact space with a rigorous existence theorem but no explicit metric passes (a). The frozen wording is "explicit or proven to exist".
- **Freely acting quotients.** A construction whose Wilson lines come from a freely acting quotient also passes. The wording "freely acting symmetry and/or flat Wilson lines" covers it, provided the chiral points sit on the same associative gauge locus.
- **Synthetic GO.** The witness is L(7,1) with W = diag(z², z², z², z⁻³, z⁻³). It has det W = 1 and commutant S(U(3)×U(2)), since z⁵ ≠ 1; both are recomputed in `reproduce.py`. Setting a, b or c false turns GO into STOP or OPEN, so the rule is genuinely exercised (erratum 33).
- **The rule cannot decide alone.** The flags are human adjudications, and `search_closed` is a hard-coded `True` (A02). The STOP therefore rests on the literature evidence, which probe 2 re-checks.

**A10 · MINOR · criteria stricter than the physics.** None of the three changes the STOP: under every relaxation, no screened or new compact space has codimension-seven chiral points.
1. "G₂ holonomy on the regular locus" is stricter than one parallel spinor. Restricted-holonomy orbifolds (1812.04008, 1512.05114) already give N = 1.
2. Clause (c) asks for dimension-five control, while tier A needs only dimension four.
3. Only SU(5) or SM gauge loci count, which excludes SO(10) routes such as 1502.01727.

## Probe 2 · Completeness of the search

Verdict: VERIFIED_PASS. No construction meeting (a) was missed. Two sub-obstructions are certified, and one reopening route remains OPEN.

**A07 · VERIFIED_PASS · independent search.** Every lead the orchestrator named was searched through alphaXiv. Nine papers were opened in full:
- Halverson–Morrison 1507.05965 and 1412.4123: smooth TCS. Singular limits are unproven, the theories are nonchiral, and singular TCS is left to future work.
- Acharya–Foscolo–Najjar–Svanes 2011.06998: noncompact FHN orbifolds with A_(p−1) on lens spaces; pure SYM, no chiral matter.
- 1812.04008: compact K3-involution orbifolds; strata only, restricted holonomy.
- 2106.03886: the T⁷/ℤ₂³ orbifolds "cannot produce" chiral matter.
- 2304.03300: asymptotically conical, so noncompact.
- Chiu–Platt–Spicer 2606.31224: the newest Joyce–Karigiannis examples, smooth and still requiring a nowhere-vanishing 1-form.
- 1502.01727: SO(10) on an assumed G₂; extra vector-like states and RPV.
- 2603.23731: noncompact Spin(7).

Twenty more were screened by abstract. They are smooth, torsionful, nearly-G₂, Spin(7) or noncompact; the list is in `literature_audit.tsv`. The Braun–Cizel–Hübner–Schäfer-Nameki Higgs-bundle line is already in 22C's screen (1812.06072) and stays local.

**A05 · VERIFIED_PASS · certified.** No flat quotient of T⁷ has an A₄ stratum.
- Suppose a G₂ element fixes a 3-plane. Then it acts on the complementary 4-plane through SU(2), with exponents {k, −k, k, −k}.
- To preserve a lattice, its characteristic polynomial must be rational. That needs every primitive residue mod n to appear equally often.
- For orders up to 12 this leaves only n ∈ {2, 3, 4, 6}; order 5 never occurs.
- Equivalently, the complex weight sums of the rational ℤ₅ 4-plane are {1, 2, 3, 4} mod 5, never 0.
- So SU(5) cannot arise from any Joyce-type flat orbifold. Lean: `allowed_cyclic_orders`.

**A06 · VERIFIED_PASS · certified geometry.** Orbifold singular sets in dimension seven are never isolated points, and the screened compact orbifold classes supply no chiral points.
- Every element of SO(7) has eigenvalue +1, so every nontrivial isotropy element fixes a line or more.
- A point whose full isotropy group fixes only 0 is possible only for non-cyclic Γ (Joyce Prop. 11.1.3, quoted as Barbuta Prop. 3.12). Such a point is a junction of positive-dimensional strata, not an isolated singular point. Sá Earp–Stein p. 1 states the same.
- In orbifold TCS the strata are S¹, S¹ × curve or T² × interval (Barbuta Remark 3.10, p. 62).
- Each screened compact orbifold class fails in its own way:
  - orbifold TCS has no point strata;
  - flat T⁷ quotients have no A₄ strata (A05);
  - K3 × T³ quotients have restricted holonomy and no chiral data.
- This last part is literature-supported, not certified. Acharya–Witten's chiral cones have links that are not quotients of S⁶, so they are non-orbifold cones. No screened source derives chiral matter from an orbifold junction point.
- A compact chiral model therefore needs a gluing theorem for conifolds with ADE strata, and none exists.

**A08 · OPEN · nearest reopening route.** Joyce–Karigiannis list zeros of the harmonic 1-form λ as future work: §8 item (vi), where a zero looks like the cone over ℂP³ and would be treated via Karigiannis–Lotay. They also list other Γ as future work, item (i).
- No such theorem was found through 2026-12-03, and 2606.31224 still needs λ nowhere zero.
- Acharya–Baldwin (2309.12869 §3.1) show that zeros on an A₁ locus give U(1)-charged chirals, not SU(5) 10 and 5̄.
- So an A₁ zero theorem alone would not meet (a). The trigger names the A₄ (or SO(10)) generalization.

## Probe 3 · The closest case: Barbuta's M₂₇,₂₇

Verdict: VERIFIED_PASS for F04, with a MINOR omission and an OPEN inference.

The thesis was downloaded from the Cambridge repository; the sha256 is in `downloads_manifest.tsv`. Sections re-read: Table 4.1 row 27, Proposition 4.9 (p. 75), Remark 3.10 (p. 62), §3.2, and the concluding remarks.

Exact enumeration of the strata of ℂP(1,4,5,10) and of the degree-20 monomials gives:
- **C = {x₁ = x₄ = 0}.** Isotropy gcd(5,10) = 5, transverse weights (1, 4) with sum ≡ 0 mod 5: **A₄**. The anticanonical polynomial restricts to a quadratic in x₁₀/x₅², so there are **2 K3 crossings**.
- **E = {x₁ = x₅ = 0}.** Isotropy 2, transverse weights (1, 1) mod 2: **A₁**. The restriction is x₄⁵ + x₁₀², so there is **1 crossing**. Together with C this reproduces the thesis entry "A₁, 2 × A₄".
- **Coordinate points.** None lies on the generic K3, because pure powers of every coordinate occur in degree 20.
  - P₁₀ = C ∩ E is ¹⁄₁₀(1,4,5).
  - P₄ = ¹⁄₄(1,1,2) lies on E.
  - Both are isotropy jumps. Each × S¹ is a circle of **codimension 6**.
  - P₅ has a zero transverse weight, so it is not a jump.
- **Gauge strata.** Each is a curve in the ACyl threefold times S¹, of codimension 4.

**F04 is confirmed** for the transverse A₄ type, the two neck crossings, and the weight-10 circle of codimension six.

**A04 · MINOR.** 22C did not record the A₁ curve E or the P₄ circle. The verdict is unchanged.

**Does any resolution, quotient or deformation in the source produce isolated codimension-7 points? No.**
- Remark 3.10 fixes the singular locus of every orbifold TCS as disjoint S¹, S¹ × curve, or S¹ × S¹ × [−T, T].
- §3.2 handles global quotients through Prop. 3.12 and Cor. 3.12.1, whose singular sets have codimension greater than 3 and are not isolated (A06).
- The concluding remarks discuss orbifold holonomy, not resolutions or deformations that would create cone points.
- The thesis introduction (p. 5) states that no compact G₂ example with isolated conical singularities is known.

**A11 · OPEN · inference, not certified.** Each block contributes S¹ × (ℙ¹ minus 2 points) to the A₄ locus Q. The two puncture loops carry opposite complex orientations, so the glued monodromy is −I.
- Q would then be the T² mapping torus of −I, with b₁(Q) = 1 and H₁ torsion (ℤ₂)².
- In Acharya's counting that means one massless adjoint chiral and an infinite π₁, unlike Witten's lens-space template.
- The A₁ locus would be S³.
- The thesis's gluing orientation conventions were not re-derived, so this is an inference.

## Probe 4 · Literature claims

Verdict: VERIFIED_PASS, with one MINOR correction.

**Sampling.** 14 of the 34 IDs were opened through alphaXiv (`ALPHAXIV_ORIGINAL_READ`):
- hep-ph/0201018, 1707.09325, 1512.05114, 2309.12869, 2604.14704, 2506.15482, hep-th/0302021;
- hep-th/0111179, 1812.06072, 2203.10102, 1708.07215, 1811.00063, 2608.21238, 1102.0556.

Both institutional originals were re-read. Joyce 1996 (Oxford author PDF) gives 12 tori and (12, 43). Barbuta is covered in probe 3.

Thirteen more IDs were matched against the reference lists of opened papers, and 7 by title and ID only.

**Rows of `literature.tsv` and `candidates.tsv`.** All 36 literature rows and all 16 candidate cases state correctly what the source proves and assumes, with these notes:
- **A03 · MINOR.** hep-th/0111179 is by Cvetič, Shiu **and Uranga**. The original and 1412.4123 reference [32] confirm it, while 22C's row, F06 and §(a) say "Cvetič–Shiu".
- 1811.00063's explicit examples also have restricted holonomy, which strengthens the 22C row.
- The 1204.2795 title is shortened.
- The `orbifold_TCS_A4` case should also list the A₁ curve (A04).
- The `jk_A1` case should name the λ-zero future work (A08).

No row overstates a proof.

## Probe 5 · Physics findings F06–F08

Verdict: VERIFIED_PASS on every number. F07 belongs to the mechanism class (A09, MAJOR).

**Recomputed charges** (AKKL 1102.0556 eqs. 3.1–3.4 and 5.9, re-read). The fields carry 10 → σ, 5̄ → τ, H_u and T_u → α, T_d → γ, H_d → δ.

| Operator | ℤ₄, σ = 1 | ℤ₆, σ = 1 | Residual ℤ₂ |
|---|---|---|---|
| μ | 1 | 4 | 0 |
| QQQL | 3 | 2 | 0 |
| L H_u | 2 | 3 | 1 |
| 10 5̄ 5̄ | 1 | 5 | 1 |

All 14 of 22C's `exact_checks` equal the independent recomputation.

**A09 · MAJOR · F07 generalized.** Let matter come in complete SU(5) multiplets, so lifts are uniform, and let both Yukawas be allowed. Then

$$q(QQQL) = q(10\,10\,H_u) + q(10\,\bar5\,H_d) - q(\mu) \pmod N$$

holds for every N, every R-charge and every subgroup. Hence q(QQQL) ≡ −q(μ).
- Lean proves it symbolically (`charge_identity`, `mu_allowed_forces_d5_allowed`).
- An exhaustive scan over 60,709 charge tuples and 828 AKKL subgroup cases finds 0 counterexamples.
- A residual symmetry that allows μ therefore always allows QQQL. "The illustrative residual parity permits dimension five" is a property of Witten's uniform-lift mechanism and of AKKL's whole family, not only of the ℤ₆ → ℤ₂ example.
- **Escapes.** One is non-uniform, hypercharge-twisted matter lifts, which shift the identity by (5/6)(θ₁₀ − θ₅̄) (Lean `twisted_deviation`). The other is quantitative suppression of the allowed coefficient. Neither has been constructed or computed.
- AKKL eqs. 5.5–5.8 add that moduli-generated μ also induces RPV at λ ~ μ/m_pl ~ 10⁻¹⁴. Against λ''λ''' ≲ 10⁻²⁴ this demands an extra R-parity, and their ℤ₆ → ℤ₂ remedy is self-described as "non-generic".
- Tier A for this route therefore rests on an assumed geometric R-parity, and QQQL control is necessarily tier B.

**F06 and F08 are confirmed.** For F06, (3, 4, 2) gives index 2 and displayed cubic anomaly 3 + 2 − 4 = 1. For F08, every stabilization result is conditional on an assumed EFT.

## Probe 6 · Hygiene

Verdict: VERIFIED_PASS (A01), with MINOR weaknesses (A02).

**A01 · VERIFIED_PASS.** In a clone at `1311fad` with git metadata present:
- `pytest -p no:cacheprovider -W error -v`: 62 passed, 0 failed, 0 skipped. The git-scope test ran its checked branch.
- `verify_lean.py`: 4 theorems with no axioms; 4 of 4 mutations rejected; `lean_verification.txt` identical to the rerun.
- Every handoff field the report states agrees with it. Two fields are not stated (A02 item 5).

**A02 · MINOR.**
1. Without git metadata the git-scope test returns early, so it passes silently in the mirror.
2. The handoff mutation test sets fields to `None` and compares against a rebuild from the same hand-entered tables. Two exact checks are constants (`7 - 1`, `20 // 10`) rather than enumerations.
3. The banned-token check scans file contents but not paths.
4. `search_closed = True` is hard-coded.
5. `report.md` never states `base_sha` or the $0 spend.

No number changes.

## Certified, numerical and judgment results

- **Certified (exact or rigorous).**
  - Lean 4.36.0, pure Init, 10 theorems:
    - the charge identity, its divisibility form and the μ ⇒ QQQL corollary;
    - the twisted deviation 5(θ₁₀ − θ₅̄)/6;
    - the AKKL ℤ₄, ℤ₆ and residual ℤ₂ tables;
    - the lattice-compatible orders {2, 3, 4, 6};
    - the ℂP(1,4,5,10) counts;
    - Joyce's (12, 43).
  - `reproduce.py`, with exact integers and fractions:
    - stratum enumeration;
    - the 60,709-tuple and 828-case scans;
    - SO(7) fixed-line sign patterns;
    - 22C's 14 checks.
- **Numerical.** None. No numerical simulation, floating-point fit or sampling was performed.
- **Inference (labelled OPEN).** The topology of the M₂₇,₂₇ gauge loci (A11).
- **Judgment.** Literature completeness (A07), what each source proves or assumes, criterion-strictness relevance (A10), and the HOLD recommendation.

## Files

| File | Role |
|---|---|
| `report.md` | This report |
| `findings.tsv` | 10 per-claim rows (F01–F10) and 11 audit findings (A01–A11) |
| `literature_audit.tsv` | 65 rows: 34 22C IDs, 2 originals, 29 new IDs, each with its check route |
| `decisions.tsv` | 16 methodological decisions |
| `wave23_handoff.json` | Strict RFC 8259 handoff, regenerated byte-for-byte by `reproduce.py` |
| `reproduce.py` | Every handoff number. `--verify-download` checks the thesis sha256. |
| `Audit.lean`, `verify_lean.py`, `lean_verification.txt` | 10 theorems, 8 live mutations through `lean --stdin` |
| `test_audit.py`, `conftest.py` | pytest suite with a per-node handoff mutation and hygiene scans; teardown removes bytecode |
| `downloads_manifest.tsv` | URL, size and sha256 of the one download, kept outside the repository |

## Honest Open Limits

- **Scope of the STOP.** It is a literature-scoped STOP, not a no-go theorem. A compact non-orbifold G₂ conifold with ADE strata and chiral cones is not excluded by anything here. The certified statements exclude only the screened orbifold classes (A05, A06) and the uniform-lift charge class (A09). This audit does not settle whether a non-cyclic orbifold junction point on an A₄ locus could carry chiral matter; no screened source claims it.
- **Search coverage.** The search is bounded, with judgment in it. Of 29 new sources, 20 were assessed from abstracts only. Of 22C's 34 IDs, 20 were not reopened in full: 13 were checked through reference lists and 7 by title and ID.
- **F04 and A11.** The Barbuta analysis certifies chart data for row 27 only. The gauge-locus topology in A11 is an inference, since the thesis's gluing orientation conventions were not re-derived. The other 34 rows of Table 4.1 were not re-derived.
- **Escapes from A09.** Non-uniform matter lifts and the quantitative size of an allowed QQQL coefficient are not computed. Tier B is UNDECIDED, not failed.
- **Relaxed criteria.** A10's relaxations were assessed qualitatively. The frozen criteria were not edited.
- **Not claimed.** No Hessian, spectrum, threshold or proton lifetime is computed or claimed for any compact G₂ space. No limited check here is promoted to a proof of full gravitational consistency.
- **Untouched.** Nothing here involves Paper I's nonlinear regulator or Paper II's occupation-budget projector, and the two are not equated. No paper folder was touched.
