# Wave 24 Audit X24C: Track 24C M02 high-scale SUSY tier

Audited commit: 24C `a52a69b8a7e3fded14c5124961e6089502ddfe5e` (design gate `fdb499e`, sheets `80df7b1`).
Base: clean `main` `35f67a9`. Every number below is produced by `reproduce.py` in this folder from
this audit's own code (`rge.py`, `thresholds.py`, `proton.py`, `yukawa_types.py`, `higgs.py`,
`bhop_dflat.py`, `verdict.py`). 24C code was run only inside a scratch archive for the hygiene replay
and is never imported.

## One-line verdict

HOLD BHOP (M02-CONDITIONAL, gauge gate not decided: it needs anisotropic log coefficients c >= 1.53);
recommend M02-FAIL (scoped) for m2, m4, m5, m7, m8 and BCL-V0, whose gauge gate is certified
INFEASIBLE IN THESE VACUA (exact Farkas bound ell_XY >= 107431/18000 = 5.968 against <= 3.86 suppliable).

## Severity tally

17 relabelled 24C findings plus 15 new audit findings (A01-A15):
CRITICAL 0, MAJOR 5, MINOR 6, OPEN 9, VERIFIED_PASS 12. The tally is computed from `findings.tsv`.

## Verdict per target and gate

Grades come from evidence through `verdict.py` (erratum 51); the M02 verdict comes from the grades.

| Target | freeze | operators | lifetimes | gauge | Higgs | M02 verdict |
|---|---|---|---|---|---|---|
| BHOP | OPEN | OPEN | OPEN | OPEN (needs c >= 1.53) | OPEN | M02-CONDITIONAL (HOLD) |
| m2 | OPEN | OPEN | OPEN | FAIL (scoped) | OPEN | M02-FAIL (scoped) |
| m4 | OPEN | OPEN | OPEN | FAIL (scoped) | OPEN | M02-FAIL (scoped) |
| m5 | OPEN | OPEN | OPEN | FAIL (scoped) | OPEN | M02-FAIL (scoped) |
| m7 | OPEN | OPEN (renormalizable RPV exactly zero) | OPEN | FAIL (scoped) | OPEN | M02-FAIL (scoped) |
| m8 | OPEN | OPEN | OPEN | FAIL (scoped) | OPEN | M02-FAIL (scoped) |
| BCL-V0 | OPEN | OPEN | OPEN | FAIL (scoped) | OPEN | M02-FAIL (scoped) |

24C graded all seven M02-CONDITIONAL. The difference is the gauge gate for the six 22B tetraquadric
sheets (A01). m8 also fails C3 (no quark Yukawas, 24C MAJOR, confirmed); that criterion is outside the
five M02 gates.

**Gauge gate.** 22B: INFEASIBLE IN THESE VACUA (certified bound, scope below). BHOP: FEASIBLE only if
the character-resolved log coefficients reach c >= 1.53. It is infeasible at c = 1, and the
fixed-point bound allows up to c = 7/3. The deciding computation is the next step (Task 6).

## Task verdicts

### Task 1. Gauge matching (main probe A): offsets VERIFIED; 22B INFEASIBLE (FAIL scoped); BHOP NOT DECIDED

**Offsets (numerical, VERIFIED_PASS, A04).** These come from my own two-loop SM running from M_Z
(route A matches at m_t with Buttazzo et al. two-loop conditions; route B starts at M_Z). Then come
MSSM two-loop running from M_S, the DR-bar conversion alpha^-1_DR = alpha^-1_MS - C_A/(12 pi), and
M_str = 5.27e17 g_str at g_str = 0.7. The offsets relative to SU(2), (rel1, rel3), are:

| M_S (GeV) | route A, 2-loop SM | route A, 3-loop SM | route B | 24C claim |
|---|---|---|---|---|
| 1e10 | (-7.289, 2.011) | (-7.283, 2.021) | (-7.255, 1.910) | (-7.283, 2.020) |
| 1e11 | (-7.916, 1.964) | (-7.910, 1.974) | (-7.882, 1.863) | (-7.910, 1.974) |
| 1e12 | (-8.542, 1.916) | (-8.536, 1.927) | (-8.508, 1.815) | (-8.536, 1.926) |

- **3-loop SM route.** It reproduces 24C to 0.001.
- **Validation.** Running the SM couplings to the Planck scale reproduces Buttazzo et al. Eq. 61 to 6e-5.
- **String-loop units.** At 1e11, 4 pi delta = (-99.5, 24.7).
- **g_str scan.** Over g_str 0.5-1.2, (rel1, rel3) moves from (-7.62, 1.75) to (-8.39, 2.31).
- **M12 and the alpha_s dependence.** M12 = 4.82e13 GeV and delta_3(M12) = -3.80 at 1e11, reproduced (24C MAJOR confirmed). alpha_s +-1 sigma moves rel3 by +-0.06.

**What the vacua can supply (A01, A03, A05).** The matching condition, in units of t = 2 pi (delta1 - delta2, delta3 - delta2), is

    sum_c v_c ell_c - sum_s w_s x_s = t ,   ell_c = ln(M_str/M_c) >= 0 ,  |x_s| = |ln(m_s/M_S)| <= ln 10.

- **Missing-partner classes.** These are XY, X'Y', U3 and W_R for BHOP, and XY plus the Higgs triplets for 22B. Each has v = (b1 - b2, b3 - b2) with b = -3T, and -2T as a sensitivity. The BHOP broken T sums are (8, 6, 5) over 32 generators (exact).
- **Species splits.** The w_s are the exact MSSM-minus-SM one-loop vectors, summing to (5/2, 25/6, 4).
- **Linear-in-volume threshold.** It is universal for flat Wilson-line breaking (Lukas-Ovrut-Waldram hep-th/9710208, Eq. 126). The hep-th/0504232 caveat concerns line-bundle U(1)s only.
- **Kinetic mixing.** It has no effect: the massless generator is Y and the breaking VEVs are Y-neutral.
- **Intermediate states.** The frozen light spectra are complete families plus exactly one Higgs pair, so there are none (A05).

**22B, certified (A01, MAJOR).** Two exact Farkas certificates, rechecked in Lean:

- *No splits.* y = (1, 2) has y.v_XY = 0 and y.v_triplet = 6/5 > 0, but y.t <= -9333/500 < 0 everywhere in the frozen t box. No ell >= 0 solves the system.
- *Splits anywhere in [1e10, 1e12] GeV.* y' = (-1, 2/5) annihilates the triplet direction and gives y'.v_XY = 36/5 and sum |y'.w_s| = 4. Over the whole input envelope:

  ell_XY >= (130471/2500 - 1152/125)/(36/5) = **107431/18000 = 5.968**

  for any triplet threshold. The LP optimum is 6.40-6.44 with the triplet thresholds at their actual minimum of 0.

**Supply bound for 22B.** The largest log the Z2 x Z2 quotient can supply with one large complex direction is ell_max = ln(kappa pi rho_max / sin pi theta) = 1.929 (g_s <= 1, Kaplunovsky kappa = 0.4324). At c <= 2 that gives 2 x 1.929 = 3.86. The margin survives g_s <= 2 with a generous kappa = 0.6 (c x ell_max = 5.90 < 5.97). The single-state D6 cap ell_XY <= 4.45 (M_X >= 4.3e15 GeV) is also exceeded. Recommend **FAIL (scoped)**.

**Scope of the FAIL:**
- weakly coupled heterotic, g_s <= 1;
- M_str by the design-gate formula;
- smooth-CY Kaehler limits (at least one large complex direction, no real-1D limit);
- anisotropic log coefficient within the fixed-point bound (c <= 2 for Z2 with 4 fixed points);
- torsion/Wilson-line integer offsets F of order one.

**BHOP, numerical (A03, OPEN).** The min-max LP needs ell >= 3.39 (central, 1e11) or >= 3.171 (minimum over the input envelope, at g_str = 0.5) in XY, U3 and W_R *simultaneously*. The splits help only by 0.2-0.5.
- *Supply under uniform scaling:* 2.07 (Z3 complex-1D, g_s <= 1); 2.77 at g_s <= 2; 3.09 with g_s <= 2 and kappa = 0.6. All are below 3.17.
- *Feasibility:* requires anisotropic log coefficients c >= 3.171/2.072 = 1.53. The fixed-point bound for Z3 with 3 fixed points allows up to 7/3. So the gate is not decided. I do not certify it either way.

### Task 2. BHOP D-flatness (main probe B): 24C MAJOR VERIFIED; C2 only through SUSY breaking (OPEN)

**Certified (bhop_dflat.py, Lean section 3).**
- *Charges and traces.*
  - x = 3(B - L) per 16 is (Q, u, d, L, e, N) = (1, -1, -1, -3, 3, 3).
  - Tr x = Tr x^3 = 0 and Tr (6Y) x = 48.
  - The massless trace of x is 0 and there is no 16-bar (h1(V*) = 0), so there is no FI term.
- *Charged singlets.* The only massless SM-singlet with x != 0 is N, with x = +3. All charged singlets therefore have the same sign, and no SM-preserving D-flat VEV exists (24C's MAJOR confirmed).
- *Operator charges.* They equal 22A's (59057df).
- *Z3 remnant.* x is congruent mod 3 to colour triality on every field, so the Z3 left by a charge-3 VEV is the centre of SU(3)_c. It acts trivially on SM invariants and gives no matter parity.

**Soft route (A06, OPEN).** C2 (erratum 40) becomes possible only through SUSY breaking:
- *Breaking:* a tachyonic sneutrino m_N^2 < 0 at about M_S, with M_Z' = sqrt(2) |m_N| (1.4e11 GeV for |m_N| = 1e11).
- *D-term shifts:* Delta m_f^2 = (x_f/x_N) |m_N^2|.
- *Stability:* needs m_L^2 > |m_N^2| and m_u^2, m_d^2 > |m_N^2|/3.
- *Induced RPV:* from N/M_str it is lambda'lambda'' ~ 7.3e-14 at 1e11, far below the 3.2e-10 bound.

Inside M02 this is admissible as a mechanism, but the soft spectrum is not derived, so the gate stays OPEN.

**A15 (OPEN, inference).** With no x = -6 field, two N stay without a Majorana mass after sneutrino breaking. Dirac neutrino masses y_nu v_u then need y_nu below about 1e-12, or another Majorana source. This is outside the five gates, but it lowers the value of the soft route.

### Task 3. Proton decay: isolated targets VERIFIED; m7 OPEN defensible; D5 a likely killer below 1.4e11 if unsuppressed

**Numerical (proton.py, A10, VERIFIED_PASS).**
- *Inputs.* Lattice matrix elements are from Yoo et al. arXiv:2111.01608 Table VIII (continuum, MS-bar at 2 GeV). The "max" column uses |central| + quadrature error.
- *Amplitude bounds:* 9.854e-33 (e+ pi0), 2.691e-32 (nubar K+, published 5.9e33 yr) and 2.283e-32 (8.2e33 yr, preliminary) GeV^-2.
- *C6 maxima:* 7.17e-32 (e pi, LR) and 2.10e-31 / 1.78e-31 (nu K).
- *Single |lambda'lambda''|:* 3.38e-12 / 8.41e-12 at 1e10 and 3.10e-8 / 7.72e-8 at 1e12, against 24C's 3.28e-12 / 8.16e-12 and 2.98e-8 / 7.41e-8 (3-4 %, A-factor convention).
- *D5 wino stress point* (|c5| = 3, M_T = M_str, 1e11, lattice max): 1.54e33 yr (24C 1.57e33). With the reduced-Planck cutoff it is 5.82e34 yr (24C 6.63e34).

**D5 for BHOP (A09, OPEN).**
- *Allowed size.* With M_T = M_str the largest allowed c5 (M_str/M_T) is 0.070 / 0.76 / 8.2 for e pi at 1e10 / 1e11 / 1e12 GeV (lattice max; nu K is weaker by 2.7-3.1x).
- *BHOP triplets.* They are massive Wilson-line or KK modes with M_T <= M_str, so M_str/M_T >= 1.
- *Vertices.* Their couplings to light families are overlap integrals that the doublet-triplet split does not tie to the light Yukawas. An unsuppressed vertex (c5 ~ g^2 ~ 0.5) therefore exceeds the bound at 1e10 and sits at the edge at 1e11.
- *Higgs cap.* The Higgs gate restricts M_S to at most 1.41e11 (central).
- *Conclusion.* D5 is a likely M02 killer in the lower half of the band unless the triplet vertices carry light-Yukawa suppression, which is needed to bring c5 (M_str/M_T) below 0.07 at 1e10. It is safe at 1e12, where the Higgs fails.
- *24C's choice.* 24C's choice of the string cutoff as M_T is not conservative.

**m7 (A07 VERIFIED_PASS, certified; A08 MINOR).**
- *Classes.* m7's only perturbatively allowed renormalizable RPV classes are QLd x2, udd and LLe, on the bundle classes O(0,1,1,-2), O(0,1,-2,1) and O(0,-2,1,1) (10_2, 5b_03, 5b_14).
- *Vanishing.* All are type 1 in the sense of Blesneag-Buchbinder-Candelas-Lukas arXiv:1512.05322: H^1 is non-zero (no -1 entry, exactly one <= -2) and the Koszul twist by N* has an entry -1, so H^2 vanishes. The holomorphic Yukawa therefore vanishes identically.
- *Other trilinears.* The same holds for the m5/m7 L Hu S trilinears behind the order-1 bilinears.
- *Verdict on m7.* OPEN is defensible, not FAIL.
- *24C's count.* 24C's "QLd 18/18, LLe 9/9, udd 9/9 at VEV order 0" counts the axion/instanton charge lattice. Perturbatively only 2/27 QLd sector classes are allowed, and they vanish (A08 MINOR).
- *Screen.* Every target was screened; no target has a surviving low-order perturbative trilinear.

**Completeness and inputs.**
- *Inventory.* 24C's charge inventory has dimension 4 including bilinears (LHu), dimension 5 (QQQL, uude, QQQHd, QueHd) and the dimension-6 gauge, KK and RPV-squark channels. It is complete at the charge level.
- *Super-K limits.* 2.4e34 yr (e pi, arXiv:2010.16098) and 5.9e33 yr (nu K, arXiv:1408.1195) are correct.
- *Preliminary kaon update.* The 8.2e33 yr value (proceedings) sets 24C's single_LEFT_C6_max for nu K. That is 15 % in amplitude and moves no grade (24C MINOR confirmed).
- *Future reach.* Hyper-K 7.8e34 / 3.2e34 yr (90 %, 10 yr, arXiv:1805.04163) and DUNE 1.3e34 yr (arXiv:2002.03005) are correct.
- *Citation slip.* The lattice table is Table VIII of 2111.01608v1, not Table IV (MINOR).

### Task 4. Higgs matching: VERIFIED (A11)

Own BGSS (arXiv:1407.4081) one-loop matching with a degenerate spectrum and X_t = 0, with SM running at 2 and 3 loops:

| inputs | M_S at tan beta = 1 (3-loop) | M_S at tan beta = 1 (2-loop) |
|---|---|---|
| central | 1.408e11 GeV (24C 1.410e11) | 9.42e10 (24C 9.44e10) |
| m_t -1 sigma / +1 sigma | 5.02e11 / 4.81e10 | 3.10e11 / 3.41e10 |
| alpha_s -1 sigma / +1 sigma | 4.25e10 / 6.19e11 | 3.06e10 / 3.71e11 |

- tan beta(1e10) = 1.329 and tan beta(1e11) = 1.098.
- 1e12 GeV is unreachable at central inputs.
- d log10 M_S / d m_t = -1.76 per GeV by finite difference, against 24C's regression slope of -1.64 (24C MINOR confirmed).

### Task 5. Pre-registration and erratum 51: VERIFIED_PASS, with one MINOR (A12, A02)

- *Task 0 items.* The design gate at fdb499e holds every one: five criteria, targets and the primary rule, inputs, running and matching, the string formula, coefficient ranges, and positive and negative controls.
- *No tuning after 80df7b1.* design_gate.json and the vacuum sheets are byte-identical from 80df7b1 to a52a69b.
- *Primary rule.* It was applied: BHOP received all five gates.
- *Verdict code.* 24C's verdict.py computes M02 from grades, and its flip test works in the replay.
- *Hard-wired grades (A02 MINOR).* 24C's reproduce.py hard-wires the gauge and Higgs grade inputs (gauge_grade('incomplete', None, None), higgs_grade(None, ...)) and appends a literal OPEN to the operator evidence. Its classifier has no bound-based FAIL class, so a certified infeasibility could not be expressed. This audit's verdict.py adds that class and keeps every PASS class reachable (erratum 33, tested).

### Task 6. Next step: one computation, then HOLD or a scoped FAIL

| candidate | kill probability (judgment) | cost | status |
|---|---|---|---|
| gauge feasibility, 22B | decided | 0 (done here) | certified infeasible in scope: FAIL (scoped) |
| gauge feasibility, BHOP | about 0.6 | <= 2 local core-hours plus analysis | needs c >= 1.53 in XY, U3, W_R at g_s <= 1 |
| BHOP D5 c5 | about 0.5 for M_S <= 1.4e11 | selection-rule screen <= 1 core-hour; magnitudes need a CY metric (GPU-scale) | allowed c5 (M_str/M_T) <= 0.76 at 1e11 |
| BHOP soft B-L phase | about 0.3 (plus A15) | needs an underived soft spectrum | conditions stated |
| BHOP LH_uN bilinear | < 0.1 for proton decay | <= 2 core-hours after the marked extension | lambda'lambda'' ~ 7e-14 vs 3.2e-10 |
| m7 trilinear kill | 0 (vanishes perturbatively) | 0 | m7 already gauge-FAIL |

**Recommended single next computation.** The BHOP character-resolved log-scaling coefficients:
- what: the equivariant fixed-point data of the Z3 x Z3 action for the XY, U3 and W_R classes in each Kaehler degeneration of the Schoen quotient;
- cost: at most 2 local CPU core-hours plus analysis, $0;
- decision rule: c_max < 1.53 at g_s <= 1 gives BHOP gauge FAIL (scoped) and would stop the M02 route on these vacua; c_max >= 1.53 promotes the gate to a quantitative matching test.

**Recommendation (the user decides).** HOLD BHOP. Scoped FAIL for BCL-V0, m2, m4, m5, m7 and m8.

### Task 7. Hygiene replay of 24C: VERIFIED_PASS (A14), one MINOR (A13)

24C was run from a `git archive` of a52a69b:
- pytest: 11 passed, 0 failed;
- the handoff-mutation test and the Lean mutation test pass;
- Lean: 8 theorems, return code 0, 0 sorry, 0 native_decide;
- the figure uses ArialMT and Arial-BoldMT only;
- the only PDF is its own figure, and there is no unlicensed data.
- Lean theorem `dimensional_reduction_shift` restates its own definition and certifies nothing (A13 MINOR).
- 24C's handoff has 228 JSON leaves; its "294 mutations" counts mutation positions (see Honest Open Limits).

## Findings

### Relabelled 24C findings

| # | 24C label | 24C finding | audit label | basis | note |
|---|---|---|---|---|---|
| F01 | VERIFIED_PASS | design_control_reachability | VERIFIED_PASS | replayed | controls present at fdb499e; all-PASS reachable |
| F02 | VERIFIED_PASS | historical_rge_and_gut_controls | VERIFIED_PASS | numerical | own 2-loop root 9.42e10 vs 9.46e10 |
| F03 | VERIFIED_PASS | primitive_level_one_hypercharge | VERIFIED_PASS | certified | adjoint T sums (8,8,8); broken (8,6,5) |
| F04 | VERIFIED_PASS | marked_operator_charge_arithmetic | VERIFIED_PASS | certified | own counts equal 24C's; BHOP charges equal 22A |
| F05 | VERIFIED_PASS | superk_limits_and_lattice | MINOR | certified | values right; Table VIII, not Table IV |
| F06 | VERIFIED_PASS | synthetic_negative_controls | VERIFIED_PASS | replayed | fitted and unsuppressed-RPV controls fail |
| F07 | MAJOR | bhop_no_massless_Dflat_singlet_direction | MAJOR | certified | only N (x = +3); no FI |
| F08 | MAJOR | m8_remnant_forbids_both_quark_yukawas | MAJOR | certified | Yu, Yd forbidden at every order |
| F09 | MAJOR | M12_residual_is_not_the_string_scale_threshold | MAJOR | numerical | M12 = 4.82e13, delta_3 = -3.80 |
| F10 | MINOR | historical_top_derivative_is_a_regression_slope | MINOR | numerical | -1.76 vs -1.64 decades/GeV |
| F11 | MINOR | preliminary_365_kt_SK_kaon_update_separate | MINOR | certified | 15 % in amplitude, no grade moves |
| F12 | OPEN | broken_phase_and_complete_spectra | OPEN | judgment | confirmed |
| F13 | OPEN | vacuum_higgs_boundary | OPEN | numerical | M_S <= 1.41e11, tan beta in [1, 1.33] |
| F14 | OPEN | two_loop_matching_with_physical_thresholds | MAJOR | certified | 22B certified infeasible: FAIL (scoped) |
| F15 | OPEN | matched_operator_tensors | OPEN | certified | m7 RPV exactly zero; D5 open |
| F16 | OPEN | both_physical_lifetime_envelopes | OPEN | judgment | confirmed |
| F17 | OPEN | derived_falsifier | OPEN | judgment | confirmed |

### New audit findings

| id | label | basis | summary |
|---|---|---|---|
| A01 | MAJOR | certified | 22B gauge gate INFEASIBLE IN THESE VACUA: ell_XY >= 5.968 for any split and triplet threshold, against <= 3.86 suppliable |
| A02 | MINOR | certified | 24C hard-wires grade inputs; its classifier cannot express a bound-based FAIL |
| A03 | OPEN | numerical | BHOP needs ell >= 3.17 in XY, U3, W_R at once; uniform supply 2.07; feasible only if c >= 1.53 |
| A04 | VERIFIED_PASS | numerical | offsets and string-loop units reproduced; g_str scan |
| A05 | VERIFIED_PASS | certified | kinetic mixing irrelevant; universal linear-in-volume term; no intermediate states |
| A06 | OPEN | certified | BHOP C2 only through SUSY breaking; stability conditions; Z3 remnant is the colour centre |
| A07 | VERIFIED_PASS | certified | m7 renormalizable RPV classes are type 1 and vanish (1512.05322); m7 OPEN defensible |
| A08 | MINOR | certified | 24C's m7 18/18 count is the charge lattice; perturbatively 2/27 allowed, both vanish |
| A09 | OPEN | numerical | D5: c5 (M_str/M_T) <= 0.070 / 0.76 / 8.2; likely killer below 1.4e11 if unsuppressed |
| A10 | VERIFIED_PASS | numerical | proton amplitude bounds, C6, lambda'lambda'' and D5 points reproduced |
| A11 | VERIFIED_PASS | numerical | Higgs: tan beta = 1 root 1.408e11 (3-loop) vs 1.410e11 |
| A12 | VERIFIED_PASS | certified | pre-registration complete; nothing tuned after 80df7b1; primary rule applied |
| A13 | MINOR | certified | one 24C Lean theorem is a tautology |
| A14 | VERIFIED_PASS | replayed | 24C replay clean |
| A15 | OPEN | inference | two N without Majorana mass after sneutrino breaking (Dirac neutrino issue) |

## Certified versus numerical

**Certified** (exact rational arithmetic in Python, rechecked in Lean `AuditX24C.lean` where marked L):
- one-loop beta differences equal the species sum (L);
- the Spin(10) adjoint index sums, broken (8, 6, 5) and the class vectors (L);
- the BHOP charge traces and the triality congruence (L);
- both 22B Farkas certificates, including the Rat-level statement that every solution has ell_XY >= 107431/18000 (L);
- the m7 Bott/Koszul type-1 pattern (L);
- the perturbative charge screens of all six 22B sheets;
- the pre-registration byte identity.

**Numerical** (floating point, quoted to about 4 digits):
- the RGE offsets, t box, LP optima and ell_max values;
- the proton amplitudes and lifetimes;
- the Higgs matching roots and sensitivities;
- the D6 cap.

The supply bound ell_max = ln(kappa pi rho / sin pi theta) is a closed-form float, and the coefficient bound c <= 1 + 2 n_fix (N^2 - 1)/(12 N) is a heuristic (see the limits section). So the 22B FAIL is certified *given* that scope.

**Lean coverage (exactly).** The file `AuditX24C.lean` (pure Init) covers:
1. beta coefficients x 30;
2. adjoint index sums x 5 and the class vectors;
3. BHOP charge traces and the triality congruence;
4. the two 22B Farkas statements over Rat, with the frozen t box and window as hypotheses;
5. the m7 Bott/Koszul pattern.

It proves nothing about logarithms, the supply bound, species content or physics inputs. The status of the file (theorem count, warnings, sorry, axioms and live mutations) is written by `verify_lean.py` to `lean_results.json` and checked in `test_audit.py`.

## Definition-of-Done gates moved

- *Core Link 3 / C4 tier M02.* Not passed. The 22B tetraquadric family leaves the M02 route (scoped FAIL recommended), so the route narrows to BHOP. BHOP's gauge gate is reduced to one decidable, $0 local computation (the c >= 1.53 test).
- *BHOP soft route.* Its C2 status is pinned to explicit stability conditions.
- *Other gates.* No gate moves to PASS.

## Reproduction

    python3 reproduce.py --figures   # results.json, wave24_handoff.json, findings.tsv, figures/
    python3 verify_lean.py           # lean_results.json
    python3 -m pytest -p no:cacheprovider -W error -v

- `inputs/frozen_inputs.json` was produced by `extract_inputs.py` (git show of the pinned commits, with sha256 per blob).
- `inputs/replay_24c.json` was produced by `replay_24c.py <scratch dir>`.

## Figure

`figures/x24c_audit.png` (300 dpi) and `figures/x24c_audit.pdf`, Arial only.
- (a) The required log lengths (22B LP minimum and Farkas bound; BHOP min-max and envelope minimum) against the Z3 and Z2 supply at c = 1, c = 7/3 and c = 2, and the D6 XY cap.
- (b) The largest allowed c5 (M_str/M_T) against M_S for e pi and nu K (published and preliminary), and with the reduced-Planck cutoff. The region without a 125 GeV Higgs (all heavy, central inputs) is shaded.

## Hygiene of this audit

- **pytest** (`-p no:cacheprovider -W error -v`): 35 passed, 0 failed, 0 skipped, 0 warnings. A session-teardown fixture removes bytecode. The suite includes:
  - results.json reproduced exactly from code;
  - all 89 handoff leaves, each mutated once and each mutation rejected;
  - semantic handoff checks;
  - a key-input mutation (shifting the t box moves the exact Farkas bound and flips the m2 verdict to CONDITIONAL);
  - erratum-51 grade-flip tests and erratum-33 reachability of M02-PASS and of every FAIL class;
  - Lean-to-Python constant linkage;
  - the banned token in every path and byte, strict JSON, the report contract, decisions.tsv uniqueness, the PDF/data allowlist, an own-code-only import check, and figure fonts and dpi.
- **Lean** (`AuditX24C.lean`, Lean 4.36.0, pure Init): 28 theorems, 0 warnings, 0 sorry, no native_decide. Axioms are {propext, Classical.choice, Quot.sound}. 7 of 7 mutations are live: beta coefficient, N charge, Tr (6Y) x, XY index, Farkas sharpness, no-split box, and an m7 bundle class.
- **Compute.** Local CPU only, under 0.5 core-hours in total (estimate), with jobs paused while the 1-minute load exceeded 16. $0 remote spend.

## Honest Open Limits

- **Coefficient bound.** The anisotropic coefficient bound c <= 1 + 2 n_fix (N^2 - 1)/(12 N) is a heuristic from the scalar heat-kernel fixed-point term, not a theorem for the full KK spectrum of the gauge bundle. The 22B FAIL is certified only inside that bound (c <= 2). BHOP's open window (1.53 <= c <= 7/3) rests on the same heuristic.
- **Loopholes.**
  - Real-1D (non-CY) degenerations and strong coupling (heterotic M-theory, g_s > 2) are outside the scope.
  - Z2 real-1D at c = 2 would supply 7.1 > 5.97.
  - Integer torsion or Wilson-line offsets F are bounded only as order one, not rigorously.
- **Splits versus the Higgs check.** The 22B Farkas bound allows arbitrary superpartner splits inside the window, while the Higgs check assumes a degenerate spectrum. The two are not jointly self-consistent, but the infeasibility only gets stronger without splits (no solution at all).
- **D5 prior.** The c5 prior is a judgment: no BHOP triplet-vertex overlap integral is computed, and the kill probabilities in Task 6 are judgments.
- **m7.** Its renormalizable RPV vanishes perturbatively. Non-perturbative (instanton) charge violation and higher-order corrections to the type-1 vanishing are not bounded. m7 is gauge-FAIL in scope anyway.
- **A15** (two N without Majorana mass) is an inference from the frozen charges. The marked extension and any vector-like x = -6 states are not examined.
- **Preliminary Super-K.** The 8.2e33 yr kaon limit is a proceedings value that I did not find in a refereed publication. It is used only as a labelled sensitivity.
- **Operator screen.** For the 22B sheets it covers QLd, udd, LLe, Yu, Yd, LHu, mu and QQQL. The RRRR operator uude is not screened per sheet; it is higgsino-dressed and subleading at tan beta near 1, but not bounded here.
- **24C mutation count.** 24C's "294 handoff mutations" could not be matched to a field count: its handoff has 228 JSON leaves. The test passes, but the extra positions were not traced.
- **Two-loop matching.** It uses one-loop BGSS threshold corrections with X_t = 0; finite stop mixing or non-degenerate spectra move the tan beta = 1 root by factors of a few.
- **BHOP min-max.** It uses b = -3T for missing vectors; -2T raises the requirement to 4.96-5.00 (worse for BHOP).
