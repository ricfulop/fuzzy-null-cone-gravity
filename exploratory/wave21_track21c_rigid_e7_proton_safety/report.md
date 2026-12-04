# Wave 21 Track 21C: rigid E7 (arXiv:2401.00040), exact remnant and proton safety

Branch `research/wave21-track21c-rigid-e7-proton-safety-2026-12-03` from clean main 35f67a9. Design gate 92fa997 (decisions.tsv frozen before any coupling or rate), tier A 9e52038, tier B and the rest in the final commit. Local CPU only.

## Verdict summary

| Item | Verdict | Recommendation (X006) | Key evidence |
|---|---|---|---|
| Tier A (exact rule) | **PASS** (via the box-8 cosets B45, C45; the paper's own flux P0 is STOP) | PASS, CONDITIONAL on G003, F002, vertical-only instanton charges and the three flagged checks | Exact Z4 remnant forbids QLd, LLe, udd, LH_u and allows mu, the Yukawas and QQQL (Lean); P0 has Z6 with class(RPV) = class(mu) |
| Tier B (calculable safety) | **UNDECIDED** for P0, B45 and C45 | HOLD | tau_lo = 0 by R009, because the colour-triplet masses (S005), and hence dimension 5 (R011), are NOT-COMPUTED; tau_hi is far above Super-K (4.2e+44 yr for e+ pi0), so no FAIL |
| Observable map (O58) | **NOT-READY** | no prediction JSON frozen | tau_hi exceeds every multiplicity-corrected kill reach (HK e+ pi0 1.9e+34 yr) and tau_lo = 0 is below every 90% sensitivity |

A tier B PASS would carry its tier label and is never a strict pass; none was found here anyway.

## Severity tally

| Label | Count | Findings |
|---|---|---|
| CRITICAL | 1 | F2 |
| MAJOR | 8 | F4, F5, F6, F7, F8, F9, F10, F11 |
| MINOR | 4 | F12, F16, F18, F19 |
| VERIFIED_PASS | 4 | F1, F3, F13, F14 |
| OPEN | 2 | F15, F17 |

## Task 0. Design gate (verdict: DONE, 92fa997)

decisions.tsv (51 frozen rows plus a header; AMD001 to AMD004 appended later) was committed before any coupling, instanton action, mass scale or rate was computed. D002 discloses what the author derived by hand before the freeze: the P0 Theta, the index-6 lattice and the class(RPV) = class(mu) coincidence, plus an unverified M_KK ~ 1e17 GeV guess. AMD001 (tier B scope: P0, B45, C45) was written after the tier A scan and before any tier B number. AMD004 records tier B implementation choices written after exploratory least-action probes. It changes no rule, input or threshold.

## Task 1. Tier A: exact Cartan-remnant lattice (verdict: PASS, CONDITIONAL; P0 STOP)

- **Geometry and flux (F1, VERIFIED_PASS, CERTIFIED where Lean applies).**
  - The toric 4-fold X and the base B (iterated P1 bundle over dP2) are built from the paper's data.
  - The intersection ring is computed by two routes: Stanley-Reisner reduction and the projective-bundle relations. They give 0 mismatches.
  - The Gram matrix M = [[-2,1,1,0],[1,-1,0,1],[1,0,-1,1],[0,1,1,-1]], K_Sigma.D = (0,-1,-1,-1), K_Sigma^2 = 3 and C56 genus 0 all agree with the paper.
  - Theta = -C phi M reproduces rows 4 to 6 = (3,-4,-5,6), (-6,3,5,-5), (6,0,2,-2). All 36 Table 1 multiplicities match.
  - The tadpoles are vertical 32 plus remainder 4. The chiral indices of S1, S2 and nu^c are 6, 6 and 3.
- **P0, the paper flux (F2, CRITICAL, CERTIFIED).**
  - The charge lattice L has Smith form diag(1,1,6), so the remnant is Z6.
  - mu has class 2. QLd, LLe and udd also have class 2, and LH_u has class 4 = 2 class(mu).
  - Lean proves that mu and every RPV operator lie outside L, and that QLd - mu and 3 mu lie inside L (explicit witnesses).
  - So any mu source dresses R-parity violation, and the exact rule forbids nothing once mu exists. P0 is tier A STOP: the paper vacuum does not meet strict C4 by its own remnant.
- **Scan of the frozen family (A1).**
  - Box 8 (|phi| <= 8, |n| <= 4) gives 339 cosets on the F003 constraints:
    - 253 are rank-2 OFF-TARGET (AMD003);
    - 28 fail the coincidence check;
    - 56 leave some dimension-4 operator or LH_u exactly allowed;
    - 2 PASS.
  - Box 10 gives 428 cosets with 6 passes. The exploratory boxes 12, 14 and 14 (n7) give 462 cosets each, with 6 passes (AMD002).
  - Every passing coset has n = (0,-1/2,2,-3/2), vertical tadpole 45 and u = (2,6,2/3,1).
- **B45 and C45 (F3, VERIFIED_PASS, CERTIFIED).**
  - Smith form diag(1,1,4), so the remnant is Z4.
  - QLd, LLe, udd and LH_u are in class 2: Lean proves them outside L, and 2 QLd and 2 LH_u inside L.
  - mu, the three Yukawas and QQQL are in L (Lean witnesses). No spurion is needed for mu.
  - The SNF agrees with sympy.
- **Conditions on the PASS (F4, MAJOR).**
  - G003: the axion and instanton lattice is spanned by the toric divisors of B.
  - F002: App. B quantization coset only.
  - Charges are the vertical E3 charges; fibral or other sectors could enlarge L.
  - The three flagged checks (Task 4) were not run.
  - The passing cosets saturate the tadpole (45 + 4 = 49 = chi/24, so N_D3 = 0).
  - The witnesses are not the paper's flux. They are other cosets of the same frozen family.

## Task 2. Couplings: dimension 4, dimension 5, triplet masses (verdict: PARTIAL; dimension 5 NOT-COMPUTED)

Instanton actions S = 2 pi tau_D are normalized by tau_Sigma = alpha_GUT^-1 in [23, 26] (M001). The exact LP lower bound (LB) over the outer cone holds for any effective divisor with the required charge. The ILP upper bound (UB) over toric divisors is conditional on zero modes. Both signs are evaluated. Shape points: rho = k/25 plus the closure points 0 and 1 (AMD004).

- **P0 dimension 4 (F6, MAJOR, NUMERICAL with exact per-point LPs).**
  - In P0, mu S1 S2 has charge exactly zero, so mu is perturbative given <S1 S2> (F16).
  - QLd, LLe and udd need the spurion monomial S2^2 times an E3 of charge (1,-4,2) (or its negative). The least action is S_LB = 22.91 (closure rho = 0, alpha^-1 = 23), with interior minimum 28.91, and S_UB = 72.89 for the cheapest toric divisor.
  - With R010 (A <= 1e3, eps <= 1) and the worst squark mass (1 TeV), Super-K safety needs S >= 35.76.
  - The rigorous bound is therefore not enough: |lambda'| <= 1.1e-7 and tau_4 >= 1.2e12 yr only.
  - If the cheapest toric divisor carries the instanton, |lambda' lambda''| <= 1e-57 and tau_4 ~ 1e99 yr (safe). That statement is conditional on the zero modes.
  - LH_u (times S2^4) has S_LB = 20.03 and S_UB = 72.13.
- **B45 and C45 dimension 4 (CERTIFIED forbidden).** Exactly forbidden by Z4, conditional on the tier A conditions and on zero singlet VEVs: S1, S2 and nu^c carry classes 1, 2 and 3, and an S2 VEV would make LH_u S2 perturbative (F12).
- **mu in B45 and C45 (F5, MAJOR).**
  - mu requires an E3 of charge (1,-1,1) (B45). S_LB = 5.15, while the cheapest toric divisor has S_UB = 311.97, which gives mu <= 1e-114 GeV.
  - mu = 1 to 100 TeV needs S between 22.39 and 41.70.
  - No computed mechanism supplies it. The discrete class test of T002 (iii) passes, but the magnitude is open. The m T_u T_d mass has the same charge and the same problem.
- **Dimension 5 (F7, MAJOR).**
  - Colour-triplet mass terms:
    - M T_u T_d' and M T_u' T_d have charge exactly zero in all three cosets, so they are perturbatively allowed but their values are not computed;
    - m T_u T_d: P0 via <S1 S2>, B45 and C45 via an E3 with the mu charge.
  - No mechanism fixes a number, so all triplet masses are NOT-COMPUTED (S005), and dimension 5 is NOT-COMPUTED (R011).
  - The direct instanton-generated QQQL coefficient is bounded only from above: C5 <= 4.9e-29 GeV^-1 (P0, from S_LB = 31.30) and C5 <= 1.1e-17 GeV^-1 (B45). It has no lower bound. The R011 dressing was not run because dimension 5 as a whole is NOT-COMPUTED.
- **Neutral E3 meeting Sigma (F18, MINOR).** LB S between 2.13 and 12.14 (dP6 line bound) and toric UB between 330.8 and 555.4 (P0). The LB is too weak to say anything about triplet masses.

## Task 3. Lifetimes against Super-K, Hyper-K and DUNE (verdict: UNDECIDED; observable map NOT-READY)

Dimension-6 rates follow R001 and R002 (2003.03285 Eqs. 45 and 50), with RBC/UKQCD 2111.01608 matrix elements at plus or minus 2 sigma, A_L plus or minus 10%, A_S from the module's own two-loop running, and kappa_X in [1/3, 3]. Super-K bounds are 2.4e34 yr (e+ pi0) and 5.9e33 yr (nubar K+).

| Band (years) | e+ pi0 | nubar K+ |
|---|---|---|
| BU route (M_X = kappa M_GUT, M_SUSY 1 to 100 TeV) | 2.0e+31 to 3.0e+38 | 1.4e+33 to 1.2e+40 |
| TD route P0 (M_X = kappa M_KK over R_P0) | 2.5e+38 to 4.2e+44 | 1.8e+40 to 1.7e+46 |
| TD route B45/C45 | 2.7e+38 to 4.0e+44 | 1.8e+40 to 1.6e+46 |
| Tier B band P0 (R009) | 0 to 4.2e+44 | 0 to 1.7e+46 |
| Tier B band B45/C45 (R009) | 0 to 4.0e+44 | 0 to 1.6e+46 |

- **Tier B (X001).** tau_lo = 0 (dimension 5 NOT-COMPUTED). tau_hi lies above both Super-K bounds, so no FAIL. The verdict is UNDECIDED for every coset.
- **Observable map (X004, X005).**
  - alpha_local = 0.0027/(10 x 3) = 9.0e-5. Background-free kill reaches: HK e+ pi0 1.9e+34 yr, HK nubar K+ 7.9e+33 yr, DUNE nubar K+ 3.2e+33 yr.
  - tau_hi exceeds every kill reach, and tau_lo is below every 90% sensitivity, so the map is NOT-READY.
  - Missing pieces:
    - triplet masses;
    - a P0 dimension-4 action bound above 35.76;
    - a mu source in B45/C45;
    - moduli stabilization;
    - reconciliation of the BU and TD scales.
  - No prediction JSON was frozen.
- **Route tension (F8, MAJOR, NUMERICAL).**
  - TD gives M_KK = 2.3e17 to 6.1e17 GeV over R_P0. BU gives M_GUT = 3.5e15 to 1.5e16 GeV, a ratio of 15 to 172 (C2 tension, M001).
  - The BU alpha_GUT^-1 at the crossing leaves [23, 26] for M_SUSY >= 5.6 TeV (25.06 at 1 TeV, 28.55 at 100 TeV).
  - Read alone, TD dimension 6 would put the lifetime above Hyper-K's reach, a "no signal" prediction. The frozen rule uses the envelope and tau_lo, so this is informational only.
- **Dimension 6 alone is not safe across the BU envelope (F9, MAJOR, NUMERICAL).** At central inputs and kappa = 1, tau(e+ pi0) falls below Super-K for M_SUSY >= 31.6 TeV (1.6e34 yr at 31.6 TeV, 4.0e33 yr at 100 TeV). The envelope's lower edge is 2.0e+31 yr.
- **Control (F10, MAJOR).** M002 is CONTROL-FAIL at every sampled point of R_P0 for all cosets: some toric curve meeting B has volume < 1. The volumes are 10.6 to 67.9 (l_s units) and the minimum divisor tau is 1.33 (P0), 0.75 (B45).
- The cross-check (F14, VERIFIED_PASS) is described under "Cross-checks" below.

## Task 4. C2-side checks (verdict: hypercharge CERTIFIED, unification CITED, exotics OPEN, LSP conditional)

- **Massless hypercharge (F13, VERIFIED_PASS, CERTIFIED).** The restricted classes embed in Pic(dP6) as:
  - F_sigma -> 2h - sum x_i;
  - F_E1 -> x1, F_E2 -> x2;
  - F_F -> h - x1 - x2;
  - sigma_A -> -(4 F_sigma + 3 F_E1).

  This embedding reproduces the Gram matrix and the K pairings. C_rem = x3 - x4 is orthogonal to all five images and to K, with C_rem^2 = -2 (Lean: dp6_gram, dp6_canonical, hypercharge_massless).
- **Tree-level unification (CITED).** All SM factors come from the single E7 stack on Sigma (2401.00040). Flux-induced thresholds were not computed.
- **Vector-like exotics (F11, MAJOR, CERTIFIED counts).**
  - HRR on the 36 Table 1 slots gives 180 same-slot SM vector-like pairs for P0 and 246 for B45/C45. There are also 3 (P0) or 4 (B45, C45) SM-vector-like but U(1)-chiral family pairs.
  - The same-slot pairs are not complete SU(5) multiplets: Delta b1 - Delta b2 = 38/5 and Delta b2 - Delta b3 = -1 for all three cosets.
  - Their masses are NOT-COMPUTED. Below M_KK they would ruin one-loop unification, and they would hit a Landau pole for Delta b of about 117 to 165.
  - So the CITED tree-level unification holds only if all exotics sit near the KK scale. The paper says no precise statement on vector-like masses is possible.
- **LSP stability (F15, OPEN; stated separately per T003 item 7).**
  - In B45 and C45, every checked R-parity-odd operator has class 2 and every checked even operator class 0. The Z4 acts as matter parity on the checked MSSM operators, so an MSSM LSP is stable while Z4 is unbroken (no singlet VEVs).
  - In P0, Z6 is broken by <S1 S2> and the LSP is not protected by an exact symmetry.
- **Flagged, not run (F17, OPEN):**
  - shifted G4 + c2/2 integrality;
  - the point-fibre screen (erratum 26);
  - the D3 tadpole beyond the count (N_D3 = 13 for P0, 0 for B45/C45).

## Task 5. Verdicts, C1-C5 table and recommendations

| Criterion | Status | Label |
|---|---|---|
| C1 moduli / Kahler window | tau_Sigma = 23 to 26 reached on each coset's primitivity ray (one shape parameter). Kahler moduli are not stabilized, and M002 is CONTROL-FAIL everywhere. | NUMERICAL (exact volumes per point); CONDITIONAL |
| C2 spectrum, unification, hypercharge | Three families from the 56 (chiral indices certified). Massless hypercharge certified. Tree-level unification cited. 180/246 vector-like pairs not in complete SU(5) multiplets, masses unknown. BU vs TD scale tension. | CERTIFIED (indices, hypercharge, counts); CITED (tree unification); NUMERICAL (running) |
| C3 Yukawas | Q u^c H_u, Q d^c H_d and L e^c H_d are exactly allowed (class 0) in all three cosets. Values not computed. In B45/C45 the Dirac neutrino Yukawa is forbidden (class 1). | CERTIFIED (selection rules) |
| C4 proton safety | Tier A PASS via B45/C45 (Z4), P0 STOP (Z6, coincidence). Tier B UNDECIDED (dimension 5 NOT-COMPUTED; P0 dimension 4 not bounded; mu source missing in B45/C45). | CERTIFIED (tier A); NUMERICAL (tier B bands) |
| C5 scales / thresholds | M_s = 5.2e17 to 1.3e18 GeV, M_KK = 2.3e17 to 6.1e17 GeV over R_P0, against BU M_GUT = 3.5e15 to 1.5e16 GeV. Thresholds not computed. | NUMERICAL |

Recommendations (the orchestrator decides):

- **Tier A: PASS** (CONDITIONAL) for rigid E7 via B45 and C45. For the paper's own flux P0 the evidence is a STOP. Scoped to the frozen family, so recommend KILL of the P0 claim only.
- **Tier B: HOLD.** Inputs that would move it:
  - a triplet-mass mechanism with a number and an uncertainty;
  - a zero-mode and rigidity analysis of the cheapest E3 for RPV x S2^2 (P0) and for mu (B45/C45);
  - Kahler stabilization;
  - resolution of BU versus TD.
- **Observable map: NOT-READY.** No CONDITIONAL prediction JSON was frozen. Any later prediction would test the named vacuum (coset, moduli region, soft spectrum), never the program's postulates as a whole.

## Findings

- **F1 VERIFIED_PASS.** Geometry and flux reproduce the paper: ring by two routes, Gram matrix, Table 1 (36/36), tadpoles, chiral indices.
- **F2 CRITICAL.** The paper flux P0 has a Z6 remnant with class(QLd) = class(LLe) = class(udd) = class(mu) and class(LH_u) = 2 class(mu). Tier A STOP.
- **F3 VERIFIED_PASS.** B45 and C45: a Z4 remnant forbids all dimension-4 RPV and LH_u and allows mu, the Yukawas and QQQL (Lean).
- **F4 MAJOR.** The tier A PASS rests on G003, F002, vertical-only charges and three unrun checks, and every passing coset has N_D3 = 0.
- **F5 MAJOR.** B45/C45 have no computed mu source. The toric E3 gives S >= 311.97, so mu <= 1e-114 GeV, while mu = 1 to 100 TeV needs S between 22.39 and 41.70.
- **F6 MAJOR.** P0 dimension 4: rigorous S_LB = 22.91 against 35.76 needed for Super-K safety at the R010 maximum. Safe only if the toric divisor (S_UB = 72.89) is the least-action instanton.
- **F7 MAJOR.** Triplet masses and dimension 5 are NOT-COMPUTED, so tau_lo = 0 and tier B is UNDECIDED for all cosets.
- **F8 MAJOR.** M_KK/M_GUT = 15 to 172. BU alpha_GUT^-1 leaves [23, 26] for M_SUSY >= 5.6 TeV (C2 tension, no re-freeze).
- **F9 MAJOR.** The BU dimension-6 band reaches 2.0e+31 yr. The central tau(e+ pi0) falls below Super-K for M_SUSY >= 31.6 TeV.
- **F10 MAJOR.** M002 control fails everywhere (CONTROL-FAIL). Every tier B number is CONDITIONAL on the uncontrolled region R_P0.
- **F11 MAJOR.** 180 (P0) and 246 (B45/C45) vector-like pairs, not complete SU(5) multiplets (Delta b1 - Delta b2 = 38/5), masses unknown.
- **F12 MINOR.** B45/C45 singlets carry Z4 classes 1, 2, 3. Any singlet VEV breaks Z4. The Dirac neutrino Yukawa is forbidden.
- **F13 VERIFIED_PASS.** Massless hypercharge certified on dP6.
- **F14 VERIFIED_PASS.** Erratum-20 cross-checks pass (rates 7.6e-16, running 3e-12, SNF, ring, kill reach).
- **F15 OPEN.** LSP stability: B45/C45 conditional on unbroken Z4; P0 unprotected.
- **F16 MINOR.** In P0, mu S1 S2 is perturbatively allowed (charge zero). The mu problem moves to <S1 S2>.
- **F17 OPEN.** G4 + c2/2, the point-fibre screen and the D3 tadpole: flagged, not run.
- **F18 MINOR.** The neutral-E3 lower bound (dP6 line bound) is weak (S >= 2.1 against toric 331).
- **F19 MINOR.** The paper's alternative coset P20 does not meet the F003 chirality constraints.

## Certified versus numerical

- **CERTIFIED (exact integers, Lean 4.36 pure Init, 40 theorems):**
  - Theta for P0, B45 and C45, and the lattice generators;
  - operator charges;
  - (non-)membership in L for mu, QLd/LLe/udd, LH_u and QQQL, with witnesses;
  - the P0 Smith certificate (U A V = diag(1,1,6), det U, det V = plus or minus 1);
  - order 2 of the RPV class in B45 and C45;
  - tadpoles, remainder tadpole and 56 chiral indices;
  - explicit primitive Kahler points and the quantization coset;
  - the dP6 embedding and massless hypercharge.
- **Lean axioms (`#print axioms`, all 40 theorems).** 12 use no axioms, 16 use [propext], 8 use [propext, Quot.sound] and 4 use [propext, Classical.choice, Quot.sound]. There is no sorry, no native_decide and no custom axiom. The build gives 0 warnings, and 4 live mutations each break compilation.
- **What Lean does NOT cover:**
  - the toric intersection numbers (Python, two routes);
  - scan completeness;
  - G003, F002 and G4 integrality;
  - any instanton action, mass scale, running or rate.
- **EXACT but in Python (Fractions):**
  - every LP lower bound (vertex enumeration, checked against HiGHS);
  - every ILP upper bound (re-verified exactly);
  - volumes;
  - HRR multiplicities.
- **NUMERICAL:** running, A_S, lifetimes, kill reach.
- **CITED:** tree-level unification, matrix elements, experimental bounds and sensitivities.

## Cross-checks (erratum 20)

- **Rates.** A second implementation (xcheck.py, mpmath at 50 digits, amplitude-organized as in X15D lines 67 to 70) agrees with proton.py to 7.6e-16 relative on all 243 BU rows and 200 TD rows.
- **Running.** Own DOP853 running against the verbatim X16B RK4 copy: M_GUT to 3e-12 and alpha_GUT^-1 to 4e-13.
- **Lattice.** Own Smith form against sympy on P0, B45 and C45: match.
- **Intersection ring.** Fan against bundle relations: 0 mismatches.
- **Kill reach.** mpmath root solve: match to 2e-16.

## Reproduction, tests and compute

- **Reproduce.** `python3 -B reproduce.py` regenerates tier_b.json, xcheck.json, task4.json, the figures and handoff_21c.json (about 200 CPU s). `--tier-a` also re-runs the tier A scans.
- **Tests.** `python3 -B -m pytest -p no:cacheprovider -W error -v test_track21c.py`. The suite covers:
  - hygiene;
  - headline numbers;
  - live recomputation;
  - three Python mutations and four Lean mutations;
  - Lean axioms;
  - every handoff field.
- **Compute.** About 0.4 CPU core-hours in total, against a 32 core-hour cap (compute_ledger.tsv). There was no remote spend.

Figures (figures/, 300 dpi PNG and PDF, Arial):

- fig_lifetime_bands: route bands against Super-K, Hyper-K and DUNE and the kill reach.
- fig_instanton_actions: least-action LB and UB against rho for P0 and B45.
- fig_bu_running: BU dimension-6 lifetime and alpha_GUT^-1 against M_SUSY.

## Honest Open Limits

- Tier B is UNDECIDED because the triplet masses are NOT-COMPUTED. This is the frozen rule working as designed, not a near miss: no number in this folder bounds dimension-5 decay from below.
- The tier A PASS is for cosets that are not the paper's flux, and it rests on unproven integral Lefschetz (G003), a single quantization coset (F002), vertical-only instanton charges and three compact checks that were flagged and not run. A fibral or non-toric instanton sector could enlarge L and destroy the Z4.
- The lower bounds on instanton action are rigorous only for the vertical charge assignment and the outer-cone relaxation. The upper bounds assume that a toric divisor carries an E3 with the right zero modes, which was never checked. The gap between them (for example 22.91 to 72.89 for P0 RPV, 5.15 to 311.97 for B45 mu) is the whole uncertainty.
- The prefactor band A in [1e-3, 1e3] (R010) and eps <= 1 are assumptions.
- The moduli are not stabilized. R_P0 is one shape parameter on a primitivity ray with tau_Sigma fixed by hand, and the control criterion fails everywhere.
- The BU and TD routes disagree on the unification scale by a factor of 15 to 172. Neither route includes the KK or flux threshold corrections of the 180 to 246 vector-like pairs, whose masses are unknown.
- Dimension-4 rates use X16B's bound-scaling (squark mass = M_SUSY, single coupling product). LH_u rates through mixing were not computed.
- The rho grid gives exact values at 26 points per coset. The infimum over the continuous region is approximated by the closure point rho = 0, where every lower bound attains its minimum.
- The LSP statement covers only the checked MSSM operators and assumes no singlet VEVs.
- Nothing here bears on full gravitational consistency. The checks are field-theory and geometry checks on one named vacuum family.
