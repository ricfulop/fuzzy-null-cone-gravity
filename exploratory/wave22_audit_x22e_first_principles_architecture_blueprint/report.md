# Wave 22 Audit X22E: first-principles architecture review and Wave 23 blueprint

Auditor claude-opus-5.5 (effort xhigh), cross-family to the author gpt-6.2-sol. Audited commit `3cbcee38af8f54159252ccf9cab969f2c3227d5f`, rubric gate `0f00834`, read through `git show` only. Branch `research/wave22-audit-x22e-first-principles-architecture-blueprint-2026-12-04`, from clean `main` `35f67a9`. Spend: 0 USD remote, under 0.5 local CPU core-hours of the 8-hour cap.

**Verdict: blueprint AMENDED.** 22E's arithmetic, rubric integrity, Pillar 1 matching scales and starting-point transcriptions all reproduce. Its top three need re-ranking:
- **CICY-GS (rank 1): NO-GO** as an independent track. It is the same tetra-quadric model as 22B's BCL, and the 22B continuation should absorb it.
- **Asymmetric heterotic (rank 2): NO-GO** as a construction track. 22E's own dilaton argument (M03) grades this control's C1 as obstructed.
- **IIB dP5 (rank 3): GO WITH CORRECTIONS.**

A missed route, a heterotic Z2×Z2 orbifold MSSM with an anomaly-free Z4^R (arXiv 1009.0905, 1012.4574), scores 18 under the frozen rubric with conservative grades, above every 22E row. These are recommendations; the orchestrator and the user decide.

## Scoreboard

| Core Link | Status | This audit | Sharpest blocker |
|---|---|---|---|
| 1. Unitary 4D gravity with matter EFT | PARTIAL | No change. | X21G: no physical sign discrimination in the one-loop island method. |
| 2. Non-perturbative 4D emergence | OPEN | No change. | Large-N IKKT emergence without complex-Langevin bias. |
| 3. Compact SM-plus-gravity vacuum (C1–C5) | OPEN | Redirects Wave 23 construction compute: away from a repeat (CICY-GS) and a near-certain C1 kill (asymmetric-Het), toward IIB dP5 and a Z4^R orbifold replay. | No row clears C1–C5. dP5 needs an exponentially small W0 on a 45-modulus odd period lattice. |
| 4. Derived falsifier | OPEN | Derived negative results: the all-heavy 4D-GUT reading is excluded, the split d = 6 rate is beyond Hyper-K, and the 1 TeV split gluino is excluded. Adds two conditional channels. | No surviving vacuum, hence no derived prediction above 5σ in 2026–2035. |

**Core Link mechanism.** No Core Link moves to PASS. The Link 3 advance is a corrected route ranking with two independent positive-construction mechanisms:
- dP5's native closed-string stabilization (C1);
- the Z4^R discrete R-symmetry, which forbids μ and dimension-4 and -5 proton operators at the perturbative level and leaves exact matter parity (C4 tier A).

## Probe verdicts

| Probe | Verdict | Key numbers |
|---|---|---|
| 1. Rubric integrity | PASS, with 2 MINOR | 20/20 scores, ranks and eligibilities reproduced. Top six 17, 17, 16, 13, 12, 12 and extrema 75 / −62 checked in Lean. |
| 2. Pillar 1 physics | PASS, with 3 MINOR | All-heavy 9.4576e10 GeV (22E 9.4583e10); split 1.2121e8 GeV (22E 1.2046e8). m_t ±0.58 GeV gives 1.4e10–1.3e12 GeV. BHOP unity point 64.45 TeV. |
| 3. Starting points | Executable; 1 MINOR | 1404.2767 Eq. (4.20) and 2106.11964 Table 3 and Eqs. (4.15), (4.30) match 22E. 2604.07950 also needs Table 14 row 2 and Table 15 row 1. |
| 4. Stop criteria and anti-drift | 3 MAJOR | CICY-GS repeats 22B (score 15, or −9 if X22B confirms). Asymmetric-Het C1 is inconsistent (score 1 or 13). dP5's pipeline cannot certify a STOP. |
| 5. What was missed | 1 MAJOR, 3 MINOR | Het-orbifold-Z4R scores 18. Missed falsifiers: d = 6 rates, gluino lifetime, LVS dark radiation. 15 alphaXiv IDs checked. |
| 6. Modal pipelines | PASS | 511.76 USD (unrounded 511.80). Peak job 38.15 USD. Pre-flights 8 / 8 / 6 core-hours. Probabilities are labelled subjective estimates. |
| 7. Hygiene | PASS | 22E: pytest 138 passed; Lean 7 theorems with 3 live mutations; reproduce.py byte-identical. |

Severity tally of this audit: 0 CRITICAL, 4 MAJOR, 7 MINOR, 9 VERIFIED_PASS, 1 OPEN.

## Per-claim verdicts on 22E's findings

| 22E finding | 22E label | Audit verdict | Evidence |
|---|---|---|---|
| V01 | VERIFIED_PASS | VERIFIED_PASS | A01; caveat A02 |
| V02 | VERIFIED_PASS | VERIFIED_PASS | A04; inputs and band A05; freeze A03 |
| M01 | MAJOR | VERIFIED_PASS | A04, A07. A one-loop truncation above 1 TeV moves the split scale to 3.97e7 GeV (×0.33), confirming the stated limit. See also A06. |
| C01 | CRITICAL | VERIFIED_PASS | A09. Restates erratum 40; no new strike. |
| O01 | OPEN | OPEN | Concur |
| M02 | MAJOR | VERIFIED_PASS | A10 |
| M03 | MAJOR | VERIFIED_PASS | Argument correct, but not applied to asymmetric-Het (A14) |
| V03 | VERIFIED_PASS | VERIFIED_PASS | Lean `flipped_anomalies` |
| O02 | OPEN | OPEN | Concur |
| V04 | VERIFIED_PASS | VERIFIED_PASS | A11, A15; Lean `dp5_capacity`, `dp5_intersections`, `tetra_c1_c2` |
| M04 | MAJOR | VERIFIED_PASS | Structure correct; plan corrections in A16 |
| O03 | OPEN | OPEN | Concur; 1312.0014 Table 2 not re-read |
| O04 | OPEN | MAJOR | Facts concur; the CONDITIONAL grade contradicts M03 (A14) |
| V05 | VERIFIED_PASS | MINOR | The IIB flux window cannot certify a STOP (A16) |
| O05 | OPEN | VERIFIED_PASS | A17 |
| M05 | MAJOR | VERIFIED_PASS | Zero derived tests above 5σ confirmed |
| V06 | VERIFIED_PASS | MAJOR | Two of the three starts are not distinct positive construction (A12, A14) |
| m01 | MINOR | VERIFIED_PASS | Author list confirmed |

## Amended ranking (exact re-ranking)

Re-grades are applied as named scenarios in `rescore.py`. The frozen weights are unchanged.

| Rank | 22E as published | Audit minimum (now) | If X22B confirms 22B M1/M3 |
|---|---|---|---|
| 1 | CICY-GS 17 | Het-orbifold-Z4R 18 (added) | Het-orbifold-Z4R 18 |
| 2 | asymmetric-Het 17 | IIB-dP5-global 16 | IIB-dP5-global 16 |
| 3 | IIB-dP5-global 16 | CICY-GS 15 | IIB-dP0-global 13 |
| 4 | IIB-dP0-global 13 | IIB-dP0-global 13 | PS-Het-smooth 12 |
| 5 | PS-Het-smooth 12 | PS-Het-smooth 12 | SS-super-no-scale 12 |
| 6 | SS-super-no-scale 12 | SS-super-no-scale 12 | flipped-Het-smooth 11 |

Asymmetric-Het falls to 1 with C1 obstructed, or 13 with C1 open. CICY-GS becomes −9 and ineligible if X22B confirms 22B's M1/M3.

Recommended Wave 23 dispatch:
1. IIB dP5 pre-flight, with the corrections in A16.
2. Het-orbifold-Z4R replay pre-flight, at most 8 core-hours. This first needs a logged post-freeze amendment (user decision).
3. CICY-GS work only as the 22B/X22B instanton-Pfaffian continuation.
4. Asymmetric-Het only as a CFT control already covered by X23B.

## Findings

### Probe 1: rubric integrity

**[VERIFIED_PASS A01]** The commit order is 0f00834 (01:04:39, freeze), 629e42d (01:05:45, dP6 row), 51925d6 (01:07:40, dP5 row and frozen EFT inputs), then 3cbcee3 (01:23:24, scoring).
- `git diff 0f00834 <c>` is empty for `rubric.json`, `rubric_reachability.py` and its test at every later commit.
- `c3c4dca` is not an ancestor of 3cbcee3.
- My scorer (`rescore.py`) does not import 22E code. It reproduces all 20 scores, ranks and eligibilities from 22E's inputs, with 0 mismatches.
- Lean `top6_22e` and `synthetic_extrema` certify 17, 17, 16, 13, 12, 12 and 75 / −62.

**[MINOR A02]** The reachability sort test compares two synthetic rows that differ in both eligibility and score.
- Sorting by score alone gives the same order, so the test would still pass with the eligibility key removed (`rescore_results.json`, `synthetic_order_unchanged_without_eligibility_key = true`).
- The C4-points and id tie-breaks are also unexercised.
- The production ranking happens to be unaffected: no ineligible row outscores an eligible one.

**[MINOR A03]** `pillar1/rge.py` was frozen in 51925d6 but edited in the results commit 3cbcee3 (+40 lines).
- The edit adds the degenerate ino finite thresholds and moves the all-heavy headline from 3.20e10 to 9.46e10 GeV.
- The physics is right: 1407.4081 includes these terms.
- `amendments.md` discloses the change, but it should have been its own commit before any results.

### Probe 2: Pillar 1 physics

My scheme follows 22E's, implemented independently (`rge/rge_spotcheck.py`):
- weak-scale matching by the 1307.3536 affine fits at μ = M_t;
- SM running at two loops (three-loop variant), with g3 at four loops;
- 1407.4081 boundary conditions at tan β = 1, in the λ_BGSS = 2λ_SM convention;
- split running with the Giudice–Romanino two-loop gauge matrices and one-loop split terms, plus SM two-loop yt and λ pieces;
- ino couplings solved by root-finding.

**[VERIFIED_PASS A04]** At 22E's inputs (m_t 172.57, α_s 0.1180, m_h 125.10, M_W 80.384):

| Quantity | This audit | 22E |
|---|---|---|
| All-heavy matching scale | 9.4576e10 GeV | 9.4583e10 GeV (0.007%) |
| Split matching scale | 1.2121e8 GeV | 1.2046e8 GeV |
| Split, two-loop stop term dropped | 1.2043e8 GeV (0.03%) | — |
| SM quartic zero | 2.64e10 GeV | 2.64e10 GeV |

22E's split value omits the two-loop stop term (cost 0.6%). The tan β = 1.5, 2 and 3 rows also reproduce.

Calibration against 1407.4081, which used older inputs (173.34, 0.1184, 125.15) and three-loop running:

| Case | This audit | 1407.4081 |
|---|---|---|
| All-heavy | 1.80e10 GeV | ≲ 2e10 GeV |
| Split | 6.92e7 GeV | ≲ 6e7 GeV |

The 15% high split value is attributed (inference) to the hybrid split RGEs.

**[MINOR A05]** The 3-significant-figure headline has no uncertainty band.

| Variation | All-heavy (GeV) | Split (GeV) |
|---|---|---|
| m_t ± 0.58 GeV (22E's σ) | 1.41e10 to 1.31e12 (−1.86 dex/GeV) | 6.70e7 to 2.30e8 (−0.46 dex/GeV) |
| α_s ± 0.0009 | 3.07e10 to 3.73e11 | — |
| Three-loop SM running | 1.41e11 (+49%) | 1.28e8 |
| m_h = 125.20 (PDG 2024; 22E used PDG 2020's 125.10) | 1.16e11 (two-loop), 1.76e11 (three-loop) | — |

So at tan β = 1 the all-heavy scale is known to within about one decade, and the split scale to within a factor of about 3.

**[MINOR A06]** 22E's split benchmark puts all inos, including the gluino, at 1 TeV. That point is excluded.
- At M_S = 1.21e8 GeV, hep-ph/0506214 Eq. (63) gives τ_g̃ ≈ 8.6e-4 s (cτ ≈ 259 km, N = 1). The gluino is detector-stable.
- ATLAS 2502.06694 excludes detector-stable gluino R-hadrons below 2.20 TeV (τ > 200 ns).
- Lean `gluino_detector_stable` checks the endpoint (M_S = 1e8 GeV, m_g̃ = 2.2 TeV): τ > 200 ns. Since τ scales as M_S⁴/m_g̃⁵, this extends to every lighter gluino and larger M_S (argued, not certified).
- Moving all inos to 2.3 TeV gives a split scale of 1.252e8 GeV (+3.3%), so the headline survives.

**[VERIFIED_PASS A07]** The unification statements reproduce:

| Case | M12 (GeV) | δ3 | Share of 1/α |
|---|---|---|---|
| All-heavy, at its matching scale | 5.58e13 | −3.79 | 9.8% of 38.7 |
| Split, at its matching scale | 1.498e16 | −0.331 | 1.13% of 29.34 |
| All-heavy, M_S = 1e9 GeV | 2.26e14 | −2.80 | — |
| Split, M_S = 1e9 GeV | 1.466e16 | −0.416 | — |

The 4.6 inverse-coupling shift needed to raise the all-heavy M12 to 1e16 GeV also reproduces.

**[MINOR A08]** Derived d = 6 statements 22E did not state:
- **All-heavy, read as a 4D GUT.** X bosons at M12 = 5.6e13 GeV with 1/α = 38.7 give τ(e⁺π⁰) ≈ 0.85e27–2.6e27 yr (A = 3.5–2). Super-K excludes this by about 7 orders and needs M_X ≥ 4.3e15 GeV (α = 1/25, A = 2.5). The all-heavy route therefore needs string-scale unification with δ3 ≈ −3.8 supplied by thresholds.
- **Split.** At M12 = 1.5e16 GeV the rate is 2.5e36–7.8e36 yr, 40–120× beyond the Hyper-K 3σ design reach of 6.3e34 yr. It is not a 2026–2035 falsifier.

**[VERIFIED_PASS A09]** The BHOP arithmetic matches erratum 40:

| Quantity | Value |
|---|---|
| λ′λ″ ratio to bound at 3 TeV | 461.5 |
| Squark mass at ratio 1 | 64.45 TeV (Lean bracket 64.44–64.46) |
| Squark mass at ratio 4 | about 6 TeV |
| Ratio at 1e9 GeV | 4.15e-9 |
| Ratio at the all-heavy matching scale | 4.6e-13 |
| Ratio at the split matching scale | 2.8e-7 |

The tier A obstruction (3(B−L) ∈ {0, ±3}) is algebraic and independent of the scalar scale, as 22E says. C01's CRITICAL label restates erratum 40 and is not a new strike.

**[VERIFIED_PASS A10]** M02 frames the high-scale C4 option correctly as the user's decision.
- It is stricter than "heavy sfermions solve proton decay".
- It discloses the LSP and tuning costs (m_h²/M_S² = 1.6e-14 to 1.6e-22).
- Suggestion: cite erratum 36's C4 definition (real proton safety plus two-loop unification, tiers for reporting) next to decision O56 (strict C4 frozen).

### Probe 3: starting points

**[VERIFIED_PASS A11]** 1404.2767 matches 22E's pre-flight data:
- Eq. (4.20) prints L1…L5 = (−1,0,0,1), (−1,−3,2,2), (0,1,−1,0), (1,1,0,−2), (1,1,−1,−1), identical to 22E's `TETRA`.
- c2(TX) = (24,24,24,24) (Eq. 4.3) and c2(V) = (24,8,20,12) (Eq. 4.11) give (0,16,4,12).
- The Z2×Z2 generators (Eq. 5.1), monad map (4.9) and equivariant structures (5.11–5.12) are printed, so computation can start without guessing.

**[MINOR A13]** 2604.07950 v2, Class 3, Model 3:
- Table 14 row 1 (Λ/M⁴ = −0.0280, 3,337 models) is the right matrix for the vacuum-energy claim.
- The paper's explicit three-family walkthrough (§11.3, Eq. 11.14) uses row 2 (−0.0372).
- Table 15 row 1 (triplet-free subset) prints a second, independent −0.0280 representative with the same partition function.
- The starting point should name all three. 23B (unaudited) finds six families on row 1; under erratum 4, a misprint or a non-representative row is plausible, and Table 15 row 1 is the natural fallback.

**[VERIFIED_PASS A15]** 2106.11964 Model I matches 22E's replay:

| Item | Printed value |
|---|---|
| Table 3 | (h²¹, h¹¹) = (52, 4), χ = −96 |
| Eq. (4.1) | I3 = 4(Db³ + D2³ + D3³ + D4³) |
| Eq. (4.2) | c2 = 10Db² + D2² + D3² + D4² |
| O7 divisor | D5 = 2Db − D2 − D3 − D4, D5³ = 20, χ(O7) = 88 |
| Eq. (4.15) | B = −D3/2 − D4/2 + Db/2 |
| Eqs. (4.16)–(4.18) | Flux with n3 = n4 = 0 |
| Eq. (4.30) | Q_D3 = −(48 + 16n2 − 16n2²) |
| Large Model I | +8, leaving 40 or 8 units |
| Odd complex-structure moduli | h¹²₋ = 45 |

All match 22E's replay (Lean `dp5_capacity`, `dp5_intersections`).

### Probe 4: stop criteria and anti-drift

**[MAJOR A12]** CICY-GS is not a structurally new handle.
- The tetra-quadric is CICY 7862, and 1404.2767 is exactly 22B's BCL-V0/BCL-NA.
- 22B's M1 (every tier A PASS rests on a massless U(1)_θ) and M3 (BCL-NA: Z5 remnant, matter parity not exact, Lean) are what the "Green–Schwarz and VEV remnant mechanism" produced.
- 22E's blueprint defers construction to "a structurally new integral remnant/VEV mechanism" but names none.
- Without the +2 handle bonus the score is 15. If X22B confirms M1/M3 (C4 obstructed within the seed's scope, strike 1, structural stop), it is −9 and ineligible.
- Under the anti-drift rule, this is the same narrow mechanism 22B is drilling. **NO-GO** as an independent track; fold into the 22B/X22B instanton-Pfaffian test.

**[MAJOR A14]** Asymmetric-Het's C1 grade is "plausible", but 22E's own M03 grades SO16 and the non-SUSY orientifold "obstructed": a single nonzero one-loop source has no finite dilaton stationary point. The marked Class 3 N = 0 control:
- has no geometric moduli (no volume to balance against);
- has one nonzero term, Λ = −0.0280 M⁴;
- per the source, has a dilaton that typically runs away (Λ < 0 pulls it toward strong coupling; 23B, unaudited, concurs).

A second microscopic source, such as hidden gaugino condensation, would still leave an AdS vacuum with |Λ| ≈ 3e-2 M_s⁴, about 120 orders above observation. My subjective estimate is that this marked control fails C1 with probability ≥ 0.95. Consistent grading gives 1 (C1 obstructed; eligible only through the new-handle exemption) or 13 (C1 open). **NO-GO** as a construction track; at most a ≤ 2 core-hour CFT control, already covered by X23B.

**[MAJOR A16]** dP5 is **GO WITH CORRECTIONS**:
- **(a) Small W0.** 2106.11964 Table 4 Minkowski points need |W0|/|A| = 3.6e-6 to 2.9e-9 at g_s = 0.1, with volume only 116–189: numerical, not parametric, control. The IIB pipeline instead enumerates flux coefficients in [−2, 2], cut at the first 1e5 by norm. That window is unlikely to reach exponentially small W0, and because it never exhausts the space it cannot certify a STOP. It can only return GO on a hit, or HOLD. Replace it with a perturbatively-flat-vacuum search.
- **(b) E3 zero modes.** The paper asserts no E3–D7 non-chiral zero modes only "generically" (footnote 21). 23C (unaudited) reports Ext¹ = Ext² = 8. Settle this first: it gates W_np.
- **(c) Tadpole fallback.** The Sp(1) branch (Eq. 4.39: 176 or 272 minus 16m2² units, rank-2 instantons, B = 0) has 4–6× the SO(8) tadpole room.
- **(d) Unification.** Two-loop unification of the D3-at-singularity left–right quiver is not automatic. State it as an open C4 requirement.
- **(e) Budget.** The 32–100 core-hours are positive construction toward C1, so under the 70/30 rule they count on the 70% side. They exceed the 8 core-hour pre-flight cap and need a separate authorization with an explicit STOP rule.
- **Cross-check.** The paper's Table 4 line 1 (m3/2 ≈ 1e10 GeV) is, by the paper's own remark, compatible with m_h only for tan β ≈ 1. That agrees with this audit's all-heavy band of 1.4e10–1.3e12 GeV.

### Probe 5: what was missed

**[MAJOR A18]** The heterotic orbifold MSSM with an anomaly-free Z4^R is absent from the 20 candidates. Sources:
- 1009.0905: Z4^R is the unique anomaly-free choice; it forbids μ and dimension-4 and -5 proton operators perturbatively and leaves exact Z2 matter parity.
- 1012.4574: an explicit Z2×Z2 orbifold with the exact MSSM spectrum and most moduli fixed supersymmetrically. Drawbacks: SU(5) relations for the light generations and a hidden sector of only SU(2).
- 0708.2691: the mini-landscape context.
- 1110.5229: the orbifolder tool.

Grades (conservative, nothing replayed): C1 open, C2 plausible, C3 open, C4 plausible, C5 open; compact; 8 core-hours; 0 USD; new handle. That scores 18 (Lean `audit_regrades`), ranking first. Admitting it needs a logged post-freeze amendment. The first stage is a replay of the published shifts and Wilson lines: spectrum, Z4^R charges, and μ, QQQL and LQD forbidden.

**[MINOR A19]** Missed conditional falsifier for the dP5/LVS route:
- Volume-modulus decay into its axion gives ΔN_eff = 1.56–1.74 for Z = 1 with only Higgs channels (1208.3562), and 2106.11964 §6 names axionic dark radiation as a signature.
- Planck already forces larger Z or more decay channels.
- Once the visible-sector couplings are computed, this becomes a derived CMB test.

Together with A06 and A08, this leaves M05's "zero derived tests above 5σ" unchanged.

Literature: 15 IDs checked through alphaXiv, listed in `literature.tsv`.

### Probe 6: Modal pipelines

**[VERIFIED_PASS A17]** The pipeline arithmetic and limits hold:
- 16 × 7.85 + 16 × 5.06 + 8 × 38.15 = 511.76 USD. 22E rounds per job; the unrounded total is 511.80 USD, and HET is exactly 125.5919616 USD (Lean `het_cost_exact`).
- Every job is ≤ 250 USD and the total ≤ 1,000 USD.
- Each pipeline has a CPU pre-flight (8, 8 and 6 core-hours).
- The 0.3%, 0.2% and 10% figures are labelled "subjective estimate", with reasons.
- The rates match Modal list prices as recalled; the pricing page was not re-fetched.

### Probe 7: hygiene

**[VERIFIED_PASS A20]** 22E's hygiene reproduces:
- pytest 138 passed (0 failed, 0 skipped, 0 warnings);
- Lean `verify_lean.check()`: 7 theorems, 0 warnings, no axioms, 3 live mutations;
- `reproduce.py` byte-identical;
- every handoff field covered by a test.

**[OPEN A21]** Pending audits decide three points:
- X22B: whether CICY-GS takes a strike;
- X23B: the Table 14 row 1 six-family conflict and the GGSO consistency check (not rerun here);
- X23C: dP5 E3 charged zero modes and the 1312.0014 control.

## Certified versus numerical

**Certified** (exact integer arithmetic in Lean 4.36.0, pure Init, `decide`; `Audit.lean`: 11 theorems, 0 warnings, no axioms, 5 live mutations):
- rubric scores of 22E's top six, the extrema and the audit re-grades;
- Modal totals;
- the dP5 tadpole capacity and intersection numbers;
- the tetra-quadric c1 sums and c2 difference;
- the BHOP unity-mass bracket;
- the flipped SU(5) anomaly sums and k_Y;
- the gluino detector-stability inequality.

The independent rescoring (`rescore.py`) is exact integer arithmetic in Python.

**Numerical** (floating-point ODE integration, DOP853 with rtol 1e-11, root-finding to 1e-12): every matching scale, band, unification crossing and lifetime in probe 2. The physics scheme is a hybrid, not the full two-loop split RGEs.

**Literature or judgment**: probes 3–5 grades, the re-ranking, the missed route's grades and the probability estimate in A14.

## Files

- `report.md`, `findings.tsv`, `verdicts_22e.tsv`, `decisions.tsv`, `literature.tsv`: written from `audit_tables.py`.
- `wave23_handoff.json`: built by `build_handoff.py`. Tests check it field by field.
- `rge/rge_spotcheck.py`, `rge/rge_spotcheck_results.json`: the RGE spot-check.
- `rescore.py`, `rescore_results.json`, `inputs_22e/`: byte copies of 22E's scoring inputs from 3cbcee3.
- `Audit.lean`, `verify_lean.py`, `lean_status.json`.
- `test_audit.py`, `conftest.py`, `reproduce.py`.

## Honest Open Limits

- **Hybrid split RGEs.** The split running is not the full two-loop split system of 1108.6077. The truncation variant moves the split scale by ×0.33, and the 2014 calibration is 15% high. The all-heavy side has no full two-loop matching beyond 1407.4081's leading terms. The PDG 2024 inputs are as recalled, not tool-verified.
- **Gluino lifetime.** It uses Eq. (63) with N = 1. The gluino-limit variant moves all inos to 2.3 TeV rather than only the gluino; it brackets the shift and does not compute it.
- **Proton rates.** The d = 6 lifetimes are one-operator illustrations, uncertain by factors of a few (A from 2 to 3.5, W0 = 0.131 GeV²).
- **Re-grades are judgment.** The Het-orbifold-Z4R grades rest on published claims I read through alphaXiv but did not replay; the orbifold spectrum, Z4^R charges and moduli claims are unverified here (erratum 4). Its score of 18 could fall if a replay fails.
- **A14's probability is subjective.** The "≥ 0.95" C1 kill probability for the asymmetric control is a subjective estimate. I did not compute the one-loop potential or any second source.
- **CICY-GS conditional.** The −9 scenario depends on X22B confirming 22B's M1/M3, which are unaudited here.
- **Not rerun here:** the 2604.07950 GGSO matrices (modular consistency, families), the 1312.0014 Table 2 flux control, and the E3 zero-mode question. They sit with X23B and X23C.
- **Lean scope.** It certifies integer identities only, not physics.
- **Modal prices** were not re-fetched.
