# Wave 24 Track 24E: Link 1 one-loop inclusion island

Branch `research/wave24-track24e-link1-one-loop-inclusion-island-2026-12-04`, based on clean
main `35f67a9`. Design gate frozen at `1ac1d37` (Task 0) before any new certificate was
computed; gap ledger at `a9bc7a0` (Task 1). Scope: Core Link 1 under the D5 inclusion-only
C5 re-scope. No sign discrimination is attempted (erratum 41). Nothing here is tied to the
pinned Paper I or Paper II drafts, and the two papers' regulators are not compared.

## Verdict

**LINK1-CONDITIONAL** (computed by the frozen `verdict.py` from `results.json["evidence"]`).
Core Link 1 status: **PARTIAL**. C5 inclusion interface ready: **True**.

| Criterion | Grade | What settles it |
| --- | --- | --- |
| L1-a | CERTIFIED | Arb all-spin support bounds N_f for R1-R4; exact Krawczyk bounding boxes tiling all 4 lambda pieces x the frozen ln E window |
| L1-b | CERTIFIED | PC1-PC4 PASS with exact corner enclosures inside the rational inner box B1/lambda_hi on the frozen window |
| L1-c | CERTIFIED | Arb A/B enclosures (l = 2 ln E) of source and dressings, 4 rows; W1 (Arb) and W2 hold; corner lemma |
| L1-d | CONDITIONAL | Delta g0 = Delta g2 = 0 analytic; Delta g3, Delta g4 HYPOTHESIS_BOUND, propagated (budget 64) |
| L1-e | CERTIFIED | all frozen controls as pre-registered; PASS/REJECT/UNDECIDED/INVALID reachable |
| L1-f | CERTIFIED | map computed by code; 2610.36728, 2103.12728, 1502.06698 verified on alphaXiv |
| L1-g | OPEN | a3, f0, non-maximal-SUSY basis and general light content absent |

Single next computation: L1-g step 1. Add the all-plus and one-minus capped dispersive rows,
using the rational, IR-finite pure-GR one-loop sources of BKZ eqs. F33-F34. This gives
certified (a3, f0) boxes and extends the C5 interface off the maximally supersymmetric slice.
Cost: about 8 local CPU core-hours, no GPU, one track.

## Severity tally

| Label | Count |
| --- | --- |
| CRITICAL | 0 |
| MAJOR | 2 |
| MINOR | 5 |
| VERIFIED_PASS | 6 |
| OPEN | 3 |

### CRITICAL

None. No certified obstruction was found, no certificate failed its replay, and no frozen
control returned an unexpected class.

### MAJOR

- **M1 (L1-d, CONDITIONAL).** The genus-one scheme conversion was not computed for g3 and g4.
  - A mass-dimension argument (assumptions A1-A3 in `results/matching.json`) gives
    Delta g0 = Delta g2 = 0 exactly.
  - Delta g3 is the finite part of Einstein x g2. Delta g4 is the finite parts of
    Einstein x g3 and g0 x g0.
  - The size used for both, 21 |c_log| from 17C, is a HYPOTHESIS_BOUND: X17C showed that
    |rho| <= 21 is unproved and that finite constants are unbounded.
  - The interface carries the tolerance. T6 stays PASS for any (g3, g4) shift up to the
    certified budget 64, which is 5.04e+05 times the hypothesized shift.
- **M2 (L1-g, OPEN).** Every certificate lives on the N8 maximally supersymmetric MHV slice
  with W = (g0, g2, g3, g4).
  - Missing: a3, f0, the non-maximal-SUSY (t <-> u only) contact basis, and SM or other
    light content.
  - The interface returns INVALID for such records. It never passes them silently.
  - A Link 3 vacuum with Standard Model light content cannot be tested by Link 1 yet.

### MINOR

- **m1.** The window bounding boxes are very loose. Largest certified half-widths:
  |g0| <= 9.035e+04, |g2| <= 1.139e+06, |g3| <= 8.41e+07, |g4| <= 3.945e+07, all from piece P1.
  - They certify that the capped outer set has no unbounded direction on any point of the
    window.
  - They are not a tight island.
  - REJECT starts only at |g| lambda of order 10 to 100 (X21G floor 0.313/lambda per row
    direction; NC1-NC3 here).
- **m2.** The inner box B1 is built from equal-helicity densities with even J <= 20 and mass
  cells on [1, 4] only.
  - It is a certified inner box, not the inscribed maximum.
  - Inner half-widths at lambda = 1/800: (73.83, 171.39, 53.12, 129.05).
- **m3.** The window bounding boxes are replayable by deterministic exact recomputation
  (`island24e.piece_box`; test `test_bounding_box_replay_first_piece` replays P1). The
  83234 leaf preconditioners are not stored.
- **m4.** The degree argument for Delta g0 = Delta g2 = 0 is analytic and not machine-checked.
  Assumption A2 says the IR scale enters the finite-transfer amplitude only logarithmically.
- **m5.** Inclusion is necessary only. Real-part unitarity is not imposed; the 17C
  real-part linkage stays NUMERICAL. PASS therefore never means "consistent".

### VERIFIED_PASS

- **V1.** Row R1's support bound (128-bit Arb) equals the vendored 21G `raw_upper` exactly:
  N_R1 = 40512868429/2000000000 = 20.2564.
- **V2.** One-loop R1 enclosures reproduce X21G to < 1e-9 per lambda at E = 1/100:
  - S_A = -15.8259536, S_B = -6.8755016;
  - nominal source 47.4997561;
  - g0 dressing -4.7345166.
  - The hard GR + N8 matter combination vanishes identically (exact sympy zeros) and in
    float (< 2e-17).
- **V3.** All 17 frozen C5 runs return their pre-registered class, and all four
  classes (PASS, REJECT, UNDECIDED, INVALID) are reachable.
- **V4.** The inner box replays exactly: 16 vertex witnesses with theta in [0, 1] and exact
  4x4 re-solves. A 1e-9 perturbation of one witness is detected.
- **V5.** The Lean 4.36 pure-Init file re-checks, independently of the Python interval code:
  - the verdict rule, the grade flip and the fail rule;
  - the corner lemma over Rat;
  - PC1 and PC4 PASS and NC1-NC3 REJECT at lambda = 1/800 on both ends of the frozen
    l window.
  - 10 theorems, exit 0, 0 warnings, 0 sorry, axioms ['Classical.choice', 'Quot.sound', 'propext'], 5/5 live mutations.
- **V6.** The cited sources were re-verified on alphaXiv:
  - 2610.36728, Table III: 17.1 / 11.1 / 18.3 km;
  - 2103.12728, eq. F35, with F33-F34 rational;
  - 1502.06698, eq. 2.9.
  - The X21G statement "no Link 1 falsifier above about 1e-18 GeV" is confirmed by code.

### OPEN

- **O1.** L1-g: a3, f0, non-maximal SUSY, general light content (see M2).
- **O2.** L1-d: the finite parts of Delta g3 and Delta g4 (see M1).
- **O3.** Attack 1 (main tree-level R = 8 system): the exact exposing face on rows 45-56 stays
  recorded under L1-g (D10). It is off the D5 critical path.

## Task 1: gap ledger

`gap_ledger.tsv` has 27 rows over 16C, X16C, 17C, X17C, 21G and X21G. Every commit and file
pair resolves in git, which a test checks. The ledger's OPEN items on the critical path were:

- L1-a: a bounded joint island with continuum all-spin outer certificates over an E window.
- L1-c: a rigorous A/B split of every row over the window. Only the 21G cf3 enclosure at
  E = 1/100 existed.
- L1-d: the matching shifts.
- L1-e: a validatable interface. X21G called the 21G one "unsatisfiable" because it had no
  E, perturbativity or cap-normalization records.

## Task 2: closing the gaps

### 2.1 Continuum mass for the joint outer boundary (L1-a, CERTIFIED)

**Support bound.** For each row, an all-spin Parseval/Cauchy-Schwarz bound on the capped
continuum (x >= 1, every J), computed with Arb at 128 bits.

- Rows R1 and R2 use the cf3 Wigner d^J_44 Sturm-Liouville potential, as in 21G.
- Rows R3 and R4 use the cf5 generalization (D13): h_44 = w / (2 x^3 den^7) and mass
  integral x^-6.
- By the reflection lemma (X21G), the same bound holds for either sign.

| Row | moment, bump | N_f (certified, x lambda) | numerical estimate |
| --- | --- | --- | --- |
| R1 | cf3, [1/2500, 1/4] | 40512868429/2000000000 = 20.2564 | 6.430 |
| R2 | cf3, [1/2500, 1/16] | 51916810971/1000000000 = 51.9168 | 18.043 |
| R3 | cf5, [1/2500, 1/4] | 172733946741/10000000000 = 17.2734 | 5.316 |
| R4 | cf5, [1/2500, 1/16] | 8220012279/250000000 = 32.8800 | 11.463 |

**Window bounding boxes.** Preconditioned Krawczyk in exact rationals (D11) over every
(lambda, l) point of each lambda piece and the whole frozen ln E window [-10, -42587/10000].

- Method: adaptive bisection, rho bound <= 1/4 per sub-box, and an exact area-tiling check.
- Any island point satisfies g = R(t - S) + (I - R C) g with |t_f| <= N_f / lambda.
- Hence |g| <= (I - D)^-1 v once D d < d for a positive rational d.

| Piece | lambda | sub-boxes | worst rho bound | half-widths (g0, g2, g3, g4) |
| --- | --- | --- | --- | --- |
| P1 | [1/1600, 1/800] | 4096 | 0.23509358 | 9.04e+04, 1.14e+06, 8.41e+07, 3.95e+07 |
| P2 | [1/800, 1/400] | 12673 | 0.24999930 | 8.95e+04, 5.57e+05, 3.9e+07, 1.83e+07 |
| P3 | [1/400, 1/200] | 20492 | 0.24999811 | 7.4e+04, 2.63e+05, 1.67e+07, 7.87e+06 |
| P4 | [1/200, 1/100] | 45973 | 0.24999997 (< 1/4 exactly) | 5.2e+04, 1.2e+05, 6.4e+06, 3.04e+06 |

No direction is unbounded on any piece, so `certified_unbounded_direction` is False.

### 2.2 The E scan (L1-c, CERTIFIED)

The four rows' one-loop source and the g0..g4 dressings are enclosed as X(l) = X_A + l X_B,
with l = 2 ln E.

- Arb `acb.integral` at 96 bits, tolerance 1e-11, outward-rounded rational bounds of radius
  < 1e-7.
- The worst float cross-check difference is 1.1e-13.

Per lambda, midpoints (A, B):

| Row | source | g0 | g2 | g3 | g4 |
| --- | --- | --- | --- | --- | --- |
| R1 | (-15.825954, -6.875502) | (1.806665, 0.710200) | (0.797707, 0.410268) | (0.016099, 0.023752) | (0.830412, 0.425507) |
| R2 | (-96.057363, -25.505837) | (1.623686, 0.670140) | (0.857579, 0.415926) | (-0.053592, 0.006495) | (1.102953, 0.481603) |
| R3 | (-5.806919, -2.623630) | (-0.346131, -0.710581) | (4.475088, 1.604379) | (0.232030, 0.089802) | (2.291409, 0.966145) |
| R4 | (-32.730817, -8.759429) | (-0.221847, -0.652390) | (4.004550, 1.396641) | (-0.068283, 0.021301) | (2.071782, 0.838671) |

**Why the window is safe.** Targets are bilinear in (lambda, l), and for N >= 0,
A + B lambda - N/lambda is concave in lambda. So every PASS and REJECT check at the four
(lambda, l) corners covers the whole box. The corner lemma is proved in Lean over Rat.

**Window criteria, frozen before computing.**

- W1-IR (erratum 2): 2 E^2 <= a_min = 1/2500. An Arb check gives
  2 exp(2 x (-42587/10000)) < 1/2500.
- W2-PT: lambda ln(1/E) <= 1/10 at lambda_hi = 1/100.

The certified window is ln E in [-10, -42587/10000], i.e. E from 4.5e-5 to 1.41e-2 of the gap.

### 2.3 Inclusion witnesses (L1-b, CERTIFIED)

**Inner box B1.** A rational zonotope Z1 = {V theta : theta in [0, 1]^440}.

- It is built from capped equal-helicity densities 2(2J+1) theta / (pi_hi lambda x^3), with
  pi_hi > pi so the density stays under the cap.
- Spins are even J <= 20, and there are 40 mass cells on [1, 4].
- 16 exact vertex witnesses: a HiGHS basis on [1e-6, 1 - 1e-6], then an exact 4x4 re-solve.
- Z(lambda) = Z1/lambda contains B1/lambda_hi for every lambda <= lambda_hi.
- r = (0.092286, 0.214239, 0.066395, 0.161314) in units of lambda times the row value.

Every positive control passes on the whole frozen window, with exact corner enclosures:

| Control | lambda | class |
| --- | --- | --- |
| PC1_T6 | 1/800 | PASS |
| PC2_T6_box | 1/800 | PASS |
| PC3_string_tree_box | 1/200 | PASS |
| PC4_origin | 1/800 | PASS |

### 2.4 Scheme-conversion constants (L1-d, CONDITIONAL)

**Mass powers:** Einstein 2, g0 6, g2 10, g3 12, g4 14. Also sigma_1 = 0.

- A g0 shift would need a power-4 contact; none exists.
- A g2 shift would need power 8 (which vanishes) or 6 + 6 + 2 = 14 (which is not 10).
- Hence Delta g0 = Delta g2 = 0 (ANALYTIC_ZERO).
- This removes the X17C concern that zero c_log for g0 and g2 left room for finite analytic
  shifts.

**g3 and g4: HYPOTHESIS_BOUND.** The hypothesized tolerances are 21 |c_log| =
(0, 0, 0.000127, 2.95e-06), from 17C at `3b8bac9`.

- They are propagated through the interface's scheme tolerance.
- T6 with the hypothesized tolerance: PASS.
- Certified budget on (g3, g4): 64 (ladder 1/4: PASS; 1: PASS; 4: PASS; 16: PASS; 64: PASS; 256: UNDECIDED).

## Task 3: interface, observable map, Link 4

### C5 interface (`c5_interface.py`, L1-e CERTIFIED)

**Record format.** Each record gives:

- a lambda range;
- ln E (or E) bounds;
- the N8 light content, contact basis, mass powers, units and x^-3 cap normalization;
- the slice (a3 = f0 = 0, maximal SUSY);
- a scheme and four nonnegative tolerances;
- four [lo, hi] coefficient intervals as exact rationals. Floats are rejected.

**Classes.**

- **INVALID**: a frozen convention differs, or the record falls outside lambda in
  [1/1600, 1/100], W1 or W2.
- **PASS**: all corner targets of the widened box lie inside B1/lambda_hi.
- **REJECT**: one row and one sign exceed N_f/lambda at every corner.
- **UNDECIDED**: anything else, returned with per-row brackets.

Every outcome carries the exact data needed to replay it. Runs on the frozen controls and
probes (`results/c5_runs.json`):

| Run | expected | got |
| --- | --- | --- |
| I1_E_above_W1 | INVALID | INVALID |
| I2_lambda_outside | INVALID | INVALID |
| I3_cap_x4 | INVALID | INVALID |
| I4_light_SM | INVALID | INVALID |
| I5_off_slice | INVALID | INVALID |
| NC1_strong_negative_g0 | REJECT | REJECT (row R1, sign -1, min margin 6.255e+04) |
| NC2_minus_1e6_T6 | REJECT | REJECT (row R1, sign -1, min margin 2.096e+04) |
| NC3_plus_1e6_T6 | REJECT | REJECT (row R1, sign +1, min margin 2.096e+04) |
| PC1_T6 | PASS | PASS |
| PC2_T6_box | PASS | PASS |
| PC3_string_tree_box | PASS | PASS |
| PC4_origin | PASS | PASS |
| U1 | UNDECIDED | UNDECIDED |
| X1_T6_E_form | PASS | PASS |
| nearby_negative_g0_eighth | PASS | PASS |
| nearby_negative_g2_only | PASS | PASS |
| nearby_reverse_T6 | PASS | PASS |

The sign-reversed nearby points PASS, as the reflection lemma requires (erratum 41).
They are not negative controls.

### Observable map (`observable_map.json`, L1-f CERTIFIED)

- The certified lambda window [1/1600, 1/100] corresponds to gaps of 3.05e+17 to
  1.22e+18 GeV, using lambda = G M_gap^2 with M_Pl = 1.22089e19 GeV.
- The GW230627 curvature limits of 2610.36728 could bite on a coefficient of mass power p
  only for gaps M_gap <= (hbar c / l) |c|^(1/p). Even at the outer box maximum this is below
  7.2e-20 GeV.
- So the certified gaps lie 36.6 orders of magnitude above any reach.
- This confirms X21G: no Link 1 coefficient can supply an experimental falsifier for a gap
  above about 1e-18 GeV.

### What Link 4 can and cannot get from Link 1

Link 4 can get:

- an exact necessary-condition test for any Link 3 vacuum's (g0, g2, g3, g4) on the N8 MHV
  slice, with its own lambda and ln E inside W1 and W2;
- certified outer magnitudes (REJECT only at strong coupling) and certified inner sizes;
- the operator, mass-power and dimensionful map of each coefficient.

Link 4 cannot get:

- an experimental falsifier;
- a sign test (reflection lemma);
- sufficiency;
- anything about a3, f0, non-maximal-SUSY contacts or SM light content (L1-g OPEN).

## Task 4: grades, verdict, status change

- `results24e.py` reads only certificates and result files and calls the frozen `verdict.py`.
- The erratum-51 tests show the following.
  - Flipping the non-certified grades (L1-d, L1-g) to CERTIFIED gives LINK1-PASS.
  - Reverting either one gives LINK1-CONDITIONAL.
  - Setting any grade to OBSTRUCTED gives LINK1-FAIL.
  - Mutating a positive control to an exact REJECT gives LINK1-FAIL.
  - Removing the exact facet checks of one piece turns L1-a NUMERICAL.
- Every handoff field has its own mutation test.

**Core Link status change (recommendation; the orchestrator and the user decide).**

- Core Link 1 moves from OPEN to PARTIAL.
- The C5 inclusion interface is ready for Link 3 records on the N8 MHV slice.
- Link 4 should record "no experimental falsifier from Link 1" as certified, not pending.

## Certified versus numerical

**Certified** (exact rationals, or Arb balls converted to outward rationals):

- the one-loop A/B enclosures;
- the support bounds N_f;
- the inner-box vertex witnesses;
- the window bounding boxes;
- every C5 classification;
- the W1 check;
- the Lean re-checks.

**Numerical only:**

- the float cross-checks;
- the support numerical estimates (a sanity floor N_f > estimate);
- the HiGHS basis search that proposes the witnesses (each is then re-solved exactly);
- the float Perron vector that proposes d in the Krawczyk test (D d < d is then checked
  exactly);
- the observable map's GeV conversions, which are order-of-magnitude statements.

**Hypothesis:** the size of Delta g3 and Delta g4.

## Reproduction and hygiene

- `./py.sh reproduce.py` runs in about 1 CPU-minute plus the Lean mutations. It replays the
  inner box and regenerates every result, figure and the Lean file.
- `./py.sh reproduce.py --full` also recomputes:
  - the Arb enclosures (279 CPU-s);
  - the supports;
  - the inner box;
  - the bounding boxes (463 CPU-s).
- Every stage waits for the 1-minute load average to drop to 16 or below, and runs one
  process with at most 2 BLAS threads.
- Total local CPU for this track is about 0.21 core-hours in the committed certificate jobs (one-loop Arb 279 CPU-s, bounding boxes 463 CPU-s, supports and inner box 4 CPU-s), under 1 core-hour including exploratory box runs, Lean and tests, against a cap of 8 core-hours. Remote and GPU
  spend is zero (USD 0).
- Tests: `./py.sh -m pytest -p no:cacheprovider -W error -v test_wave24e.py`.

## Honest Open Limits

1. Inclusion only. PASS means the coefficients lie in a capped linear outer relaxation of
   unitarity on four IR-safe rows. It is a necessary condition, not consistency.
2. The slice is N8 maximal supersymmetry with four MHV contacts. a3, f0, other contact bases
   and SM light content are not covered (L1-g OPEN), and SM records are INVALID by design.
3. The scheme shifts of g3 and g4 are bounded only by an unproved hypothesis. The
   Delta g0 = Delta g2 = 0 argument is analytic and not machine-checked.
4. The bounding boxes are certified but loose (up to 8e7 for g3). REJECT is reachable only at
   strong coupling, and no sign can be discriminated.
5. The inner box is a certified box, not the largest one. Spins above 20, masses above 4 and
   the opposite-helicity channel were not used, so true PASS regions are larger.
6. The window is fixed: lambda in [1/1600, 1/100] (gaps of 3e17 to 1.2e18 GeV) and
   ln E in [-10, -4.2587]. Records outside it are INVALID. A wider lambda window needs a new
   W2 bound and new bounding boxes.
7. The bounding boxes are replayed by recomputation, not by stored per-leaf certificates.
   The Lean file re-checks the five controls and the logic, not the Arb enclosures or the
   Krawczyk boxes.
8. There is no experimental falsifier. Link 1 gives Link 4 nothing testable for any gap in
   the certified window.
