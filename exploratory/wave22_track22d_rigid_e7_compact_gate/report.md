# Wave 22 Track 22D: rigid E7 compact gate

- Branch `research/wave22-track22d-rigid-e7-compact-gate-2026-12-03`, from `main` 35f67a9beda43ede9f3e26620517ffbb4a975e1b. Design gate commit dc60693 (Task 0 and the Task 1 tooling).
- Brief sha256 1335a901f9e2344f0a49676b80ac5c2a741991812c7933a6df372c2f711dcc6f. Author claude-opus-5.5; cross-family audit X22D (gpt-6.2-sol).
- Local CPU only, $0 remote spend. Measured and bounded CPU use is in `compute_ledger.tsv`.
- Inputs were read with `git show` only: 21C f82aad1 (four modules vendored in `vendor21c/`, verbatim apart from a first-line provenance comment) and X21C cf34fdc. Sources are in `sources.tsv`.

## Verdict

**Literal reading (frozen lift class L1-L3): every coset is STOP on a certified C01 FAIL. This is the second strike, and the rule outputs KILL. Amended reading (AMD001, lifts Lk+): B45 and C45 are TIER-A-CONDITIONAL on C08, C12 and G01, P0 is STOP, and the rule outputs HOLD. Under both readings, C2 FAILS for B45 and C45: 40 exotics stay massless whenever the Z4 is exact.**

| coset | tier A, literal | tier A, amended (L1+) | conditions (amended) | C2 | Z4 (C12) | mu, frozen point |
|---|---|---|---|---|---|---|
| P0 | STOP (C01; T002 charge rule) | STOP (T002 charge rule: mu/RPV coincidence) | none | OPEN (0 protected exotics) | CONDITIONAL, group Z6 | not posed |
| B45 | STOP (C01) | TIER-A-CONDITIONAL | C08, C12, G01 | FAIL (40 certified massless) | CONDITIONAL | BRACKET-OVERLAPS-WINDOW |
| C45 | STOP (C01) | TIER-A-CONDITIONAL | C08, C12, G01 | FAIL (40 certified massless) | CONDITIONAL | BRACKET-OVERLAPS-WINDOW |

- **Second strike under rule V004:**
  - literal reading: yes;
  - amended reading: no, because CONDITIONAL is not a strike.
- **Recommendation under rule V005:**
  - literal reading: KILL;
  - amended reading: HOLD.
- **My recommendation: KILL rigid E7 as a Link 3 candidate.** The orchestrator decides. The reasons:
  1. Under the frozen class, the rules already give KILL.
  2. Under the amended class, the B45/C45 witnesses fail C2 through a mechanism that cannot be avoided:
     - the 40 exotics can get mass only from Z4 class-2 terms;
     - a class-2 VEV leaves a Z2 under which every RPV operator is neutral (Task 4);
     - so lifting the exotics removes the RPV protection that made B45/C45 worth pursuing.
  3. C08 is OPEN in the way that blocks the most: x lies in L* but not in L.
  4. C09 finds no Z4-keeping correction in the frozen family.
- **If the orchestrator keeps the amended reading,** the decisive open computation is the saturation of L_amb along x (Honest Open Limits, item 1):
  - a certified obstruction there turns C08 into FAIL;
  - with C09 empty, both witnesses are then STOP on L1+.

## Certified versus numerical

- **Certified** means one of:
  - exact arithmetic over Z or Q (Fractions, Smith and Hermite forms, an exact simplex);
  - a unit-ideal Groebner certificate over GF(32003) for a seeded integer member, valid over Q;
  - a Lean 4.36.0 kernel check.
- **Why the GF(32003) certificates hold over Q:** the singular scheme is proper over Z_(p), so emptiness mod p implies emptiness over Q for that member. Smoothness is an open condition, so the generic member is smooth as well.
- **Numerical results:** the instanton actions S = 46 pi tau / tau_Sigma.
  - Each tau is an exact rational; S is printed as a float only because of the factor pi.
  - Every comparison with the window is made on these values; the smallest margin to a window edge is 4.40 in S.
- **Nothing in the verdict rests on floating-point linear algebra.**

## Task 0. Design gate

- **The freeze (commit dc60693):**
  - `decisions.tsv` rows D000-V008;
  - `design_gate.json` and the pure-logic rules in `verdict.py`;
  - `test_gate.py`, which reaches each of TIER-A-PASS, TIER-A-CONDITIONAL, STOP and OPEN on synthetic inputs.
- **Amendments:** four rows were appended afterwards with status AMENDMENT. No frozen row was edited; the git diff of `decisions.tsv` is four added lines.
  - AMD001: the lift class is extended to Lk+, and the literal outcome is stated first.
  - AMD002: the J2 implementation of C04.
  - AMD003: the C012 wording ("eight ambient classes") is corrected to 10 classes on the lift.
  - AMD004: the implementation of the V007 mu bracket.
- **Files changed after the gate:**
  - `base.py` gained the AMD001 rays r4 and r5;
  - `task1_sing.py` gained the three-seed Task 1 run. Task 1 may run before the gate.

## Task 1. Independent check of X21C's forced singularity: CONFIRMED (VERIFIED_PASS)

- **Method:** own toric fan, exact forced factorization (`task1_lin.py`), and Groebner bases over Q on every chart for three seeded members 22041, 22042 and 22043 (`task1_sing.py`, `task1_sing.json`).
- **Claim by claim, all CONFIRMED on all three seeds:**
  - P_D vanishes cubically on sigma: P = u6^3 u4^2 R is forced.
  - The transverse type along Gamma3 = {wA = u6 = Q = 0} is A2 (xy + s^3).
  - E1 is a fixed component of multiplicity 2, which gives an A1 curve Gamma2 = {wA = u4 = Q = 0}.
  - On every chart, Sing(B) = Gamma3 u Gamma2 inside {wA = 0}. It is disjoint from zA = 0, and hence from Sigma and the seven Appendix B centres, which all lie over zA = 0.
  - Sigma is a weak dP3 with six points on one conic and the (-2)-curve 2h - x1 - ... - x6.
- **Special points:** Gamma3 n C_R has 1, Gamma2 n C_R has 2, Gamma3 n Gamma2 has 1. All are reduced, and Gamma3, Gamma2, C_R and Sigma are smooth.

## Task 2. A smooth compact lift

- **CRITICAL (literal reading): the frozen lift class leaves four structural nodes.**
  - The frozen lifts L1, L2 and L3 are star subdivisions with rays r1 = wA+u6, r2 = 2wA+u6 and r3 = wA+u4.
  - They are crepant (every multiplicity is 1, so C02 PASS) and every centre lies in {wA = 0} (C03 PASS).
  - Each one leaves exactly four ordinary double points of B~ (J1, seed 22041, zero-dimensional Jacobian ideals with Tjurina length equal to the point count on every chart):
    - one over Gamma3 n C_R on {wA = r2 = 0};
    - two over Gamma2 n C_R on {wA = r3 = 0};
    - one over Gamma3 n Gamma2 on {wA = r2 = r3 = 0}.
  - The nodes sit on fixed strata created by the forced factorization of P, so no choice of coefficients removes them. C01 is therefore a certified FAIL on L1-L3, and rule V001 gives STOP on every frozen lift.
- **Amended lifts Lk+ (AMD001): smooth.**
  - Lk+ adds the toric small resolutions (wA, r2 | r4 = wA + r2) and (wA, r3 | r5 = wA + r3).
  - The centres lie in {wA = 0} with multiplicity 1, so C02 and C03 are unchanged.
  - J1 returns unit ideals on all 43 charts of L1+, L2+ and L3+: **C01 PASS**.
- **C04 Y4 smooth: VERIFIED_PASS on L1+, L2+ and L3+.**
  - Jobs per lift: J2A 20, J2B 30, J2E 52, 54 and 54, and J3 150.
  - Across the three lifts there are 280 distinct charts. Every ideal is the unit ideal over GF(32003). Worker CPU was 3350.4 s; the longest chart took 431 s.
  - Control: the J2E ideals return in under 0.01 s, so `task2_j2e_control.py` checks that they are not vacuous. In all 80 distinct J2E charts:
    - B~ n E_k has dimension 3 and (B~, W1, r_k) has dimension 2;
    - so Y4 meets every exceptional divisor in every chart, and the unit ideal comes from the Jacobian minors.
- **C05 fibres over the base exceptional divisors: VERIFIED_PASS.**
  - f and g have multiplicity 0 along every centre, and ord_E(f, g, Delta) = (0, 0, 0).
  - The generic fibre over each exceptional divisor is smooth.
  - There are no new non-flat fibres and no new codimension-3 loci.

## Task 3. The three global checks on L1+

- **C06 Euler number: VERIFIED_PASS.**
  - Route E1 (ambient pushforward on the smooth toric ambient) gives chi(Y4) = 1176 on L1+, L2+ and L3+.
  - Route E2 (the Esole-Jefferson-Kang generating function) gives 1176 on X, L1, L1+, L2+ and L3+.
  - chi/24 = 49 exactly. This equals the published 1176 (2401.00040), which was computed for the singular phase.
  - Lean `chi_eq` and `chi_div_24` recompute the polynomial and the division.
- **C07 D3 balance: VERIFIED_PASS.** The vertical half-squares 32, 45 and 45 were re-derived on the lift by ambient integration, and the remainder 4 on the Sigma lattice. This gives N_D3 = 49 - 32 - 4 = 13 (P0) and 49 - 45 - 4 = 0 (B45, C45). These are non-negative integers. B45 and C45 saturate the tadpole with no spare D3-branes.
- **C08 shifted quantization: OPEN (MAJOR).**
  - x = G_vert + c2/2 is tested against L_amb, the span of the 171 ambient products on Y4 (Gram rank 49).
  - For P0, B45 and C45:
    - every pairing of x with L_amb is an integer;
    - but x is not in L_amb, which takes 96 half-integral coefficients;
    - so x lies in L_amb* \ L_amb.
  - Both mutations fail as they must:
    - halving one Cartan component makes the pairings non-integral;
    - dropping the c2/2 shift leaves a non-member.
  - The pairings integral and x not a member is exactly the OPEN case of rule C008. Integrality holds iff x lies in the saturation of L_amb in H^4(Y4, Z), which is not computed here. Every pairing table that C008 requires (vertical, Cartan, remainder, point-fibre, exceptional-divisor surfaces) is integral.
  - **Pivot:** a non-ambient integral 4-cycle T with x.T in Z + 1/2 would make C08 a certified FAIL. With C09 empty (below), that would make B45 and C45 STOP on L1+.
- **C09 correction search (run because C08 is not PASS): no correction keeps the Z4 (MAJOR, certified within the frozen family).**
  - **Mod-2 reduction (`c09.py`).**
    - In Lambda/2Lambda = F2^49, [c2] is nonzero, and the 12 F001 generators span rank 12.
    - The C08-passing condition has a unique parity solution: 2n odd on (sigma, E2, F), 2phi6 odd on (sigma, E2, F), and 2phi5 even. The solution is compatible with F003.
    - P0, B45 and C45 all fail the mod-2 test, consistent with the membership result.
  - **Box search (`c09_scan.py`).**
    - Ranges: |n_a| <= 4, |phi5_a|, |phi6_a| <= 8, copies A, B and C, restricted to the required parity.
    - 194 candidates meet F003, F004 and the half-tadpole <= 45.
    - Their Smith invariants are (1,1,0), (1,1,2) and (1,3,0). None is (1,1,4), so 0 corrections keep the Z4.
    - Control: on the 21C parity the same code reproduces the 21C box-8 census of 339 cosets, including B45, and two of them keep the Z4.
- **C10 point-fibre screen: VERIFIED_PASS.**
  - Over the 25 (4,6,12) points, routes A and B agree: chi_S = 5, c2.S = 0 and x.S = 0 for the two-dimensional component.
  - All 48 T_jk pairings per coset are integers.
  - No new codimension-3 locus arises over the exceptional divisors (C05).
- **C11 verticality and transversality: VERIFIED_PASS.**
  - int G_vert D_a D_b = 0 and int G_vert Z D_a = 0 for all 14 base divisors, including r1-r5.
  - G_rem pairs to zero with every ambient class.
- **C13 hypercharge massless on the lift: VERIFIED_PASS.** x3 - x4 pushes forward to zero in H_2(B~+, Z).

## Task 4. Does the Z4 survive? CONDITIONAL

- **New axions and instantons: VERIFIED_PASS.** The rows of Theta for wA and r1-r5 vanish, so the new divisors are uncharged. The ruled surface E_R = {R = Q = 0} has Theta_456 = (5, -3, -13) for B45 and (5, -16, 13) for C45. Its Z4 class is 0 in both, as it must be, since its charge lies in L.
- **G003 on the lift: VERIFIED_PASS (AMD003).**
  - h^{1,1}(B~+) = 10 and the Euler defect is 0.
  - On the fibre-component curves, the degree matrix has Smith form all ones, the Gamma3 and Gamma2 blocks have determinant -1 and 1, and the forced incidence matrix is unimodular.
  - So H^2(B~+, Z) is generated by the 10 ambient restrictions (Lean `deg_smith_ones`, `forced_incidence_unimodular`, `block_dets`).
- **Smith form and characters:**
  - B45 and C45 have Smith invariants (1, 1, 4), with characters y = (2, 1, 3) and (2, 1, 2).
  - P0 has (1, 1, 6), with y = (0, 2, 1).
  - All three match the 21C generators (Lean `smith_*`, `char_*`).
- **Class table for B45 and C45** (Lean `classes_*`):

  | classes | operators |
  |---|---|
  | 2 (forbidden) | QLd, LLe, udd, LH_u |
  | 0 (allowed) | mu, the four Yukawas Y_QuHu, Y_QdHd, Y_LeHd and the triplet entries, and the dimension-5 QQQL and uude |
  | 1 (forbidden) | Y_LHunu |

- **Open sector: fluxed and fibral M5 instantons.**
  - Martucci-Weigand (1507.06999) treat M5-branes on fibral (vertical) divisors as configurations that do not become 4d spacetime instantons in the F-theory limit, and give the Bianchi-identity selection rule for fluxed M5s (1506.06764).
  - Their charges outside L are not derived here, so C12 is CONDITIONAL.
  - The stakes: the fibral divisors D4, D5 and D6 would carry Z4 classes (3, 1, 1) for B45 and (3, 2, 3) for C45. Any of them contributing as a 4d instanton would break the Z4 or, at class 2, remove the RPV protection.
- **MAJOR: correction to the brief.** The brief says that enlarging L by class 2 "leaves a Z2 that still forbids RPV". That is wrong.
  - An extra charge v of class 2 leaves the characters k y with 2k = 0 mod 4, so k is 0 or 2.
  - Under 2y, every class-2 operator has charge 0 mod 4.
  - QLd, LLe, udd and LH_u are all class 2, so all of them become allowed.
  - Any even or odd enlargement therefore removes the RPV protection. The frozen rule V006 already encodes this (Lean `rpv_class2`; test `test_class2_correction_logic`).

## Task 5. Exotics and mu

- **Vector-like pairs: C2 FAIL for B45 and C45 (CRITICAL, certified).**
  - **Count.** Per representation, the bulk slots give R = Rbar:

    | representation | pairs |
    |---|---|
    | (1,1)_1 | 33 |
    | (1,2)_-1/2 | 84 |
    | (3,2)_1/6 | 32 |
    | (3b,1)_-2/3 | 37 |
    | (3b,1)_1/3 | 80 |

    The total, 266, equals 21C's 246 same-slot pairs plus its 20 (4 per representation) U(1)-chiral family pairs.
  - **Blocks.** With an exact Z4 the mass matrix is block-diagonal in the Z4 residue of the slot weight. A block's net index is topological.
    - For each representation the blocks carry bulk indices -4 and +4 in residues two apart, plus the 3 chiral families on the 56 curve.
    - So at least 11 states per representation stay massless, 8 more than the MSSM's 3.
  - **Result.** 40 certified massless exotics, which form complete SU(5) multiplets 4 x (10 + 10b) + 4 x (5 + 5b) with Delta b = (16, 16, 16).
  - **Masses.** The remaining pairs can be lifted by class-0 masses: per representation 29, 80, 28, 33 and 76 states, in the table order.
  - **Why the 40 stay massless.** A mass term between the two imbalanced blocks has Z4 class 2. It needs a class-2 VEV, and that leaves the Z2 under which all RPV operators are allowed. So not every non-GUT pair can be lifted without a Z4-breaking VEV.
  - **P0:** 0 protected exotics; every block is balanced under the Z6. P0's C2 stays OPEN, since its masses are not computed and N_H = 1 is not certified. P0 is STOP by the charge rule anyway.
- **Triplet masses.**
  - The triplet mass matrix of B45/C45 is Z4-diagonal: every triplet entry (TuTd, TuTd', Tu'Td, Tu'Td', TdQL, TuQQ) has class 0.
  - TuTd carries exactly mu's U(1) charge (1, -1, 1), so it is generated only together with mu, by the same instanton.
  - Tu'Td and TuTd' have charge 0 and are allowed perturbatively, for example by moduli-dependent couplings.
  - So the Z4 neither protects nor forbids doublet-triplet splitting. A computation at one specified vacuum needs the perturbative couplings, which are not within reach here.
- **mu bracket (rule V007, AMD004, `mu.py`).**
  - **Correction to X21C.** B is singular, and Cl(B) has rank 7, while the restricted ambient classes span only rank 5. The extra Weil classes are the ruled surfaces Pi6 and Pi4 over Gamma3 and Gamma2. X21C's 5-class relaxation therefore does not bound every effective divisor:
    - the relaxation is reproduced here as S = 5.15 at w = 0, 15.52 at the frozen point and 16.75 at w_max;
    - the certified lift bound at the frozen point is lower.
  - **Lower bound (certified, exact simplex over Q).**
    - Variables: all of H^2(B~+, Q) (10 classes) plus the Sigma multiplicity.
    - Constraints: nefness of the pulled-back Kaehler generators, the 78 extremal nef rays of Sigma (the dual of its 22 negative curves, including the (-2)-curve), and the exact charge.
    - Results:
      - frozen point: tau = 469/192, S = 9.53;
      - over the region (16 pieces): S >= 0.00, on the piece w in [0, 1/24].
    - Why the region bound is 0: as w -> 0 the ruled surfaces Pi6, Pi4 and E_R shrink to zero volume. The relaxation can then build mu's charge from rational combinations of nearly zero volume.
    - So no lower bound away from 0 is certified near that Kaehler-cone boundary. The pointwise bound rises to S = 1.50 at w = 1/48 and to 9.53 at the frozen point. The exact integer minimum over the nine generators is S >= 120.25 at every grid point.
  - **Upper bound (explicit).** The exact minimum over all non-negative integer combinations of D_u1, D_u2, D_u3, D_u5, D_u7, Sigma, Pi6, Pi4 and E_R. The multiplicity cap is certified not to bind.
    - Frozen point: S = 436.14 (tau = 671/6) for D = 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4.
    - Over a 33-point w grid: the minimum is S = 120.25 at w = 0 for D = 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4.
    - No explicit divisor falls in the window at any grid point.
    - Zero modes are not checked, so this is an upper bound on the least action, not a proof that mu is generated.
  - **Verdict:** BRACKET-OVERLAPS-WINDOW at the frozen point and BRACKET-OVERLAPS-WINDOW over the region (B45; C45 is identical: same numbers, as the node-6 Weyl reflection relating the two predicts).
    - The window 22.39-41.70 is neither excluded nor reached. It lies strictly inside the bracket: the certified lower bound peaks at 17.99 at w_max, and the explicit upper bound bottoms out at 120.25 over the 33 grid points.
    - Every explicit charged divisor lies above it.
    - The ruled-surface volumes vanish at w = 0, and the certified lower bound there falls to 0.
  - **Profile** (selected grid points; the full profile is in `mu.json`):

  | w | LB S (certified) | UB S (explicit) | UB divisor | verdict |
  |---|---|---|---|---|
  | 0 | 0.00 | 120.25 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 1/48 | 1.50 | 138.01 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 1/24 | 2.59 | 156.04 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 1/12 | 3.53 | 192.88 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 1/6 | 5.45 | 269.74 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 1/3 | 9.53 | 436.14 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 1/2 | 13.90 | 619.44 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |
  | 2/3 | 17.99 | 819.63 | 11 D_u3 + 9 D_u5 + Pi6 + 4 Pi4 | BRACKET-OVERLAPS-WINDOW |

- **Gauge-coupling equality and C4.**
  - G01 is OPEN. No method is known for the tree-level equality of the three SM gauge kinetic functions of strongly coupled E7 with remainder flux (2401.00040 section 4.7, erratum 35).
  - Two-loop unification (C4) cannot be posed here, for two reasons:
    - the threshold structure of the flux-split couplings is unknown;
    - the 40 certified massless exotics shift every beta coefficient by 16.

## Task 6. Verdicts

- `verdicts.json` applies the frozen rules (`verdict.py`) to the JSON outputs. `handoff_22d.json` carries the headline numbers and the sha256 of every file.
- **Literal reading** (the lift class as frozen in L002):
  - every lift of every coset is STOP on the C01 FAIL;
  - the second strike holds;
  - the recommendation is KILL.
- **Amended reading** (AMD001):
  - L1+ carries the full check set, so B45 and C45 are TIER-A-CONDITIONAL (C08, C12 and G01 open).
  - P0 is STOP by the T002 charge rule.
  - No second strike; the recommendation is HOLD.
  - On L2+ and L3+ only the geometry checks, chi and N_D3 are run, so their quantization checks enter as OPEN (rule L002).
- **C2:**
  - FAIL for B45 and C45, from the certified massless exotics;
  - OPEN for P0.
- **No C09 correction exists,** so no extra witness enters V004.

## Findings by severity

- **CRITICAL**
  1. The frozen lift class L1-L3 leaves four structural nodes on every lift, so C01 FAILs (certified). Read literally, that is a second strike and KILL.
  2. C2 FAILs for B45 and C45: 40 certified massless exotics, in complete SU(5) multiplets with Delta b = 16. They can be lifted only by class-2 VEVs, which also remove the RPV protection.
- **MAJOR**
  1. C08 is OPEN with x in L_amb* \ L_amb for all three cosets. It becomes FAIL if L_amb is saturated along x.
  2. C09: within the frozen family, no correction keeps the Z4 (194 parity-compatible candidates, Smith invariants (1,1,0), (1,1,2) and (1,3,0) only).
  3. The brief's claim that a class-2 enlargement keeps RPV forbidden is wrong: class 2 already allows all four RPV operators.
  4. The X21C mu relaxation is not a certified lower bound on the lift: it ranges over 5 of the 7 Weil classes. The certified bound at the frozen point is S = 9.53, against X21C's 15.52. The window lies strictly between the certified lower bound (at most 17.99, at w_max) and the explicit upper bound (at least 120.25 on the 33-point grid).
- **MINOR**
  1. C012's wording ("eight ambient classes") is corrected to 10 on the lift (AMD003).
  2. The J2 implementation was changed for budget (AMD002). A non-vacuity control was added.
  3. Y_LHunu has class 1, so it is forbidden by the Z4. Neutrino Dirac masses need another route.
  4. The Z4 does not protect doublet-triplet splitting (TuTd shares mu's charge).
- **VERIFIED_PASS:**
  - Task 1 (all claims, three seeds);
  - C01-C05 on Lk+, with C04 over 280 charts;
  - C06 (chi = 1176 by two routes);
  - C07 (N_D3 = 13, 0, 0);
  - C10, C11 and C13;
  - G003 on the lift;
  - new-divisor charges 0;
  - Smith forms and characters matching 21C.
- **OPEN:**
  - C08;
  - C12 (fluxed and fibral M5 sector);
  - G01;
  - the mu bracket (BRACKET-OVERLAPS-WINDOW);
  - N_H = 1;
  - P0's C2;
  - the quantization checks on L2+ and L3+.

## Definition-of-Done gates (Core Link: Link 3, C2, C4)

- **Link 3 (one explicit compact SM-plus-gravity vacuum passing C1-C5).**
  - Not met by rigid E7.
  - The amended lift is a smooth compact Y4 with chi = 1176 and an integral, non-negative D3 count. That is the first smooth compact lift for these cosets, but quantization is OPEN and C2 FAILs.
- **C2 (three generations, N_H = 1, zero light exotics).**
  - FAIL for B45 and C45 (certified);
  - OPEN for P0.
- **C4 (proton safety and two-loop unification).**
  - Tier A cannot be claimed: C08, C12 and G01 are open.
  - Two-loop unification cannot be posed.
  - The dimension-4 protection holds only while the Z4 is exact, and the exotics need it broken.

## Reproduction and tests

- `python3 -I -B reproduce.py` runs the light stages: mu, Lean generation and compile, verdicts, and the tests.
- `--full` reruns every stage: Task 1 and Task 2 under passagemath-singular 10.8.15, and Task 3 and C09 under python-flint.
- The thread caps are OMP/OPENBLAS/MKL = 2 and TORCH = 4.
- Tests: `python3 -m pytest -p no:cacheprovider -W error -v test_gate.py test_track22d.py`.
- **Lean:** `lean/Track22D.lean` is generated by `leangen.py` from the same data and checked in sync by a test.
  - It holds 36 theorems in pure Init, with no sorry and no native_decide.
  - Axioms are a subset of {propext, Classical.choice, Quot.sound}.
  - Six live mutations are tested.

Paper II's occupation-budget projector and Paper I's nonlinear regulator are not equated anywhere in this track; neither enters it.

## Honest Open Limits

1. **C08 is undecided.** Deciding it needs the saturation of L_amb in H^4(Y4, Z) along x, or an explicit non-ambient integral 4-cycle T with x.T = 1/2 mod 1.
   - The natural candidates are the matter surfaces over the 56 curve and the surfaces over the 25 (4,6,12) points beyond the ambient span.
   - They were not constructed. If one obstructs, B45 and C45 are STOP on L1+.
2. **The Z4 is CONDITIONAL.**
   - The charges of fluxed and fibral M5 configurations are argued from the literature, not derived.
   - The fibral classes at stake, (3, 1, 1) for B45 and (3, 2, 3) for C45, would break the Z4 or its RPV protection.
3. **The mu bracket is wide.**
   - The lower bound uses necessary conditions only: the nef pairings and the Sigma nef cone. It is not the effective cone of B~+.
   - The upper bound ranges over nine toric generators and checks no zero modes.
   - The frozen point uses pi^*J on the boundary of the lifted Kaehler cone. The O(epsilon) interior corrections are not computed.
4. **The quantization checks (C08, C10, C11, C13) and the exotics ran on L1+ only.**
   - On L2+ and L3+ only C01-C04, chi and N_D3 were run.
   - The Lk+ are related by flops, and the flux lattice was not compared across them.
5. **Generic members are certified through seeded integer members.**
   - Task 1 used three seeds; Task 2 used seed 22041.
   - Smoothness is open, so the generic member follows. Special members are not covered.
6. **C2 used a necessary condition.**
   - The certified count uses only the block index under an exact Z4.
   - The class-0 masses of the remaining pairs are allowed but not computed, and N_H = 1 is not certified.
   - The FAIL does not depend on either.
7. **G01 has no known method,** so C4 cannot be posed for this geometry.
8. **The amended lift class is an amendment made after Task 2's first result.** The orchestrator decides whether the literal or the amended reading applies.
