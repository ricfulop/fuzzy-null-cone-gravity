# Track 24J report: Link 1 a3-quadratic MHV pilot, H10 closure, C5 v2.1

Branch `research/wave24-track24j-link1-a3-quadratic-mhv-pilot-2026-12-04`, from main `35f67a9`. Design gate committed first at `4424097`. Every grade below was computed by `verdict.py` (sha256 pinned in `design_gate.json`) from the measurement files. No grade is typed in by hand (erratum 51).

## Verdict

**PILOT-FAIL [G2-structural, G4-structural].**
- The sensitivity verdict, with the channel-correct G2', is **PILOT-FAIL [G4-structural]**.
- **H10 is closed (G0 PASS).**
- **C5 v2.1 is READY** on 85 records.
- **L1-g stays OPEN** (NO-A3-ENTRY: a scoped structural obstruction is banked).
- **Link 1 v2 stays LINK1-CONDITIONAL.**
- **Recommended next computation:** the R5 lift. Add one more cf3 row on q in [1/2500, 1/64] and run a 5x5 joint Krawczyk with the a3^2 column. Estimated cost 0.3 to 0.5 CPU core-hours.

The frozen four rows cannot bound a3. The a3^2 term is a fifth unknown that enters only the two cf3 rows. On every lambda piece the 4x4 contact matrix [C] is certified regular. So the direction (g, A) = (-A C^-1 c, A), with A = a3^2, leaves all four row targets unchanged. Because the pure-GR origin is certified inside the inner set, every a3 is realized. This holds in either transcription of the a3^2 channel. Recommendation only; the decision rests with the orchestrator.

## Per-task verdicts

| Task | Verdict | Basis |
|---|---|---|
| 0 Design gate | DONE, committed `4424097` before any certificate | rows, gates G0-G4, margin 1e-8, stop rule, verdict code, C5 v2.1 expected classes |
| 1 H10 closure (G0) | **PASS** | arb enclosure; minimum origin slack 53.06 / 26.44 / 13.04 / 6.153 on P1-P4 |
| 2 a3 pilot (G1-G4) | **PILOT-FAIL [G2-structural, G4-structural]** | G1 PASS, G2 FAIL-structural (G2' PASS), G3 PASS, G4 OPEN-structural on P1-P4 |
| 3 C5 v2.1 | **READY** | 85/85 records in their pre-registered class, 0 crashes, X02/X03/X04/X06 measured |
| 4 Verdicts, next step | L1-g OPEN; Link 1 LINK1-CONDITIONAL; next = R5 lift, 0.3-0.5 core-h | `verdict.l1g_grade`, `verdict.link1`, `verdict.next_step` |

## Gate results

### G0: H10 closed (certified)

`h10/h10_enclosure.py` encloses the F35 hard remainder in each frozen row with arb/acb balls on 256 x 2048 dyadic (t, theta/pi) cells. That is 524,288 cells per row and kernel, at 80-bit precision, with outward rational sums. On the upper arc, log(s - q) is evaluated as log(-i(s - q)) + i pi/2, so the principal cut is never crossed.

| Row | H_f, kernel s^-k (primary) | float value | H_f, kernel s^-(k+2) (24H/X24H) | X24H float |
|---|---|---|---|---|
| R1 | [-3.8886, 0.8021] | -1.5432 | [-3.7667, 1.9621] | -0.9023 |
| R2 | [-3.8135, -0.3683] | -2.0909 | [-2.8253, 0.7640] | -1.0306 |
| R3 | [-3.7667, 1.9621] | -0.9023 | [-4.4315, 2.9026] | -0.7644 |
| R4 | [-2.8253, 0.7640] | -1.0306 | [-2.6429, 1.2183] | -0.7123 |

- Every float value lies inside its enclosure.
- The s^-(k+2) floats reproduce X24H's `h10_numeric` table to within 1.1e-16.
- Origin test: slack = r_f/lambda_hi - lambda_hi max_l |S_A + l S_B + H_f|. The minimum over rows is 10611081453/200000000 (53.06), 2643652653/100000000 (26.44), 13035909061/1000000000 (13.04) and 3076623061/500000000 (6.153) on P1-P4. All are far above the margin 1e-8.
- The certified max |H| is 3.89, against X24H's admissible |H| of 42,446 / 10,577 / 2,609 / 617.
- With the diagnostic kernel the slacks are 53.05 / 26.43 / 13.03 / 6.144, also PASS.

### G1: transcription (certified, exact)

`pilot/transcription.py` (sympy, exact) checks the following:
- The stripped BKZ (4.1) term |beta_R3|^2 s_B u_B/t_B has unit coefficient. In 24E labels it is a3^2 t u/s.
- The soft part matches 24E's f_A.
- The row residues are q for cf3 and 0 for cf5.
- BKZ (6.12) is applied as (1/m^2 + d/ds) Res_{t_B} f/t_B at s_B = 0. It gives f00 - a3^2, so the a3^2 coefficient is exactly -1, as in (6.13).
- The bosonic string point (6.7), a3^2 = 1 and f00 = 3 + 2 zeta(3), satisfies (6.13). The slack is at least 4.404, using a zeta(3) enclosure with an integral-test tail.
- On the N=8 slice, accepted 24E records carry a3 = 0, and the adversary I5_off_slice (a3 = 1/1000) is INVALID.

The factor-2 negative control (coefficient -2) fails G1, as pre-registered.

### G2: channel (certified; the brief's premise refuted)

The a3^2 pole sits in the dispersion channel s = t_B. Under the frozen 24E/16C convention (t_B -> s), the exact smeared coefficients are:

| | R1 (cf3, b = 1/4) | R2 (cf3, b = 1/16) | R3 (cf5) | R4 (cf5) |
|---|---|---|---|---|
| c_f | **313/2500** = <q> | **629/20000** = <q> | **0** | **0** |
| X24H X01, swapped map | 0 | 0 | <1/q> = 9.953 | <1/q> = 39.29 |

- The G2 literal wording ("nonzero in R3, R4; R1 = R2 = 0") therefore grades **FAIL-structural**.
- The diagnostic G2' grades PASS: a3^2 enters at least one frozen row.
- The X24H pattern, fed to the same grader, passes. That is the grade-flip control.

### G3: a3 = 0 replay (certified)

`pilot/replay_g3.py` loads 24E's `island24e.piece_box` and 24H's `wilson.widths` verbatim from the `git show` copies. It feeds them the pinned certificates and compares the output strings exactly.
- All four 24E Krawczyk boxes reproduce exactly: 4,096 + 12,673 + 20,492 + 45,973 = 83,234 leaves, all tiled, worst rho bound 0.2500 or below. So [C] is certified regular on every piece.
- 24H's Wilson widths reproduce on all five compared keys.
- N=8 recovery control: with a3 = 0 and the hard remainder cancelled by N=8 matter, the pilot row model equals 24H's `exact.Model` on all 240 corner targets of the archived 24E C5 records.

### G4: joint |a3| bound (certified obstruction)

`pilot/g4_bounds.py` encloses y = C^-1 c by a Krawczyk step at the four (lambda, l) corners of each piece. Every corner is certified. With G3 (regular [C]), G0 (origin inner) and c != 0, the null ray (g - A y, A) is certified for every A >= 0. G4 is **OPEN-structural on P1, P2, P3 and P4**.
- Witnesses are recorded at A = 1, 1e2, 1e4, 1e6 and 1e8.
- The ray leaves 24E's a3 = 0 bounding box at |a3| of a few hundred. This is visible in `figures/fig_null_ray.pdf` and does not matter, because the box is an a3 = 0 object.
- Lean proves the algebra for any rational C and y: the targets are unchanged along the ray, so no finite B bounds A among island points (`no_finite_bound`).

Diagnostics. These are certified statements about **slices**, not joint bounds. They are never graded.

| Piece | g = 0 slice, outer upper on \|a3\| (via R1) | g = 0 slice, certified inner reach \|a3\| | 24E-box-conditional upper \|a3\| (circular) |
|---|---|---|---|
| P1 [1/1600, 1/800] | 508.8 | 24.26 | 2027.7 |
| P2 [1/800, 1/400] | 359.8 | 17.10 | 1969.4 |
| P3 [1/400, 1/200] | 254.4 | 11.94 | 1820.0 |
| P4 [1/200, 1/100] | 179.9 | 7.995 | 1589.4 |

On the g = 0 slice, every |a3| up to the inner reach is certified to put all four targets inside 24E's inner set at every (lambda, l) of the piece. These are the certified inner witnesses. Along the null ray, A = 1e8 (|a3| = 1e4) is certified realizable as well.

**Comparison with X24H's indicative 52.7-13.2.** That figure is (N_R3/(lambda <1/q>))^(1/2) on the g = 0 slice under the swapped map. With N_R3 = 17.273 it gives 52.7 at lambda = 1/1600 and 13.2 at 1/100. Under the frozen convention the same slice runs through R1 and gives 508.8 to 179.9. That is weaker by about 10x, because <q> = 0.125 replaces <1/q> = 9.95. Neither number is a joint bound.

## Controls (all as pre-registered)

| Control | Observed |
|---|---|
| NC factor 2 (G1) | FAIL as expected |
| NC X24H pattern (G2 literal) | PASS as expected: the grade flips on the measured coefficients |
| N8 recovery | RECOVERED (240 corner targets) |
| NC beyond slice, P1-P4 | A = 2 x slice bound EXCLUDED piecewide; margins 32,410 / 16,205 / 8,103 / 4,053 |
| NC on null ray, P1-P4 | NOT-EXCLUDED (structural witness) |
| PC bosonic and PC DGV (conditional), P1-P4 | SATISFIED |
| PC bosonic / PC DGV / NC beyond against a *certified* bound | NOT-APPLICABLE: no certified bound exists, and this is reported rather than passed silently |

## C5 v2.1 (Task 3)

`c5_interface_v21.py` changes four things relative to 24H's v2.
- **X02:** a conversion admission needs a declared shift, and the reviewed box must contain the submitted box plus the shift.
- **X03:** E is decided against 256-bit exp enclosures of e^-10 and e^-4.2587 with no log series. An inseparable endpoint is INVALID; a record just inside the window classifies without crashing.
- **X04:** provenance binds (commit, repo_path), verified by `git show`, or uses an explicit sha256-only binding. Every class carries its scope: REPLAY-BENCHMARK, REVIEWED-ADMISSION or REVIEWED-CONVERSION.
- **X06:** Link 1 v2 fails closed on an empty role table, an `ir_scheme` that is not a string, two schemes, or a definition digest mismatch.

| Group | Records | Classes |
|---|---|---|
| 24E archived (reviewed) | 17 | 8 PASS, 3 REJECT, 1 UNDECIDED, 5 INVALID |
| X24E archived (reviewed) | 20 | 3 PASS, 2 REJECT, 5 UNDECIDED, 10 INVALID |
| 24H adversaries | 15 | 9 UNDECIDED, 6 INVALID |
| X24H adversaries | 25 | 6 PASS, 10 UNDECIDED, 9 INVALID |
| V-series (new) | 8 | 4 PASS, 3 UNDECIDED, 1 INVALID |

- All 85 records meet the class frozen in `design_gate.json`.
- The 37 raw (unreviewed) archived records also meet their raw classes: 22 UNDECIDED and 15 INVALID.
- Measured fix checks:
  - X02: A08 is UNDECIDED, A09 is PASS[REVIEWED-CONVERSION], and V04 (no shift) is UNDECIDED.
  - X03: A14 and A25 are PASS with no crash.
  - X04: 24H's path `inputs/24e/c5_runs.json` does not exist at `1c9930b`, while the true repo path's sha256 matches. V01 is UNDECIDED and V02 is bound sha256-only. Replay classes carry REPLAY-BENCHMARK.
  - X06: synthetic reachability gives LINK1-PASS. Production, an empty role table, a list scheme, two schemes, a digest mismatch, or one OPEN grade each give LINK1-CONDITIONAL.

**C5 v2.1: READY**, scoped to the N=8 MHV slice on the frozen 24E rows. Replay benchmarks are literal only.

## Task 4: Link 1

- **L1-g: OPEN** (NO-A3-ENTRY: a scoped structural obstruction is banked). There is no Standard Model content and no certified a3 entry.
- **Link 1 v2:** inputs are L1-a/b/c CERTIFIED, L1-d CONDITIONAL, L1-e CONDITIONAL (C5 READY), L1-f CONDITIONAL and L1-g OPEN. Production approvals are empty, so the result is **LINK1-CONDITIONAL**.
- **Next step (by rule):** the binding failure is G4. The cheapest candidate with its precondition met that addresses G4 is the **R5 lift**: one cf3 row on [1/2500, 1/64] and a 5x5 joint Krawczyk with the a3^2 column, 0.3 to 0.5 core-hours.
  - It needs R5's one-loop columns (S_A, S_B, D_A, D_B), its hard remainder H5 and its support N5 first.
  - The NUMERICAL tree-level float probe (N5 assumed = max N_f = 51.92) gives a condition number of 1.7e4 and indicative |a3| bounds of 2,818 at lambda = 1/1600 and 705 at 1/100. That is not a certificate.
- Alternatives:
  - 24H route (a): 4 to 8 core-hours; addresses L1-g and G4.
  - graviton-photon rows: 6 to 12 core-hours.
  - L1-d finite parts: precondition not met.

## Findings

| ID | Severity | Finding |
|---|---|---|
| F01 | MAJOR | a3^2 enters the dispersion channel. cf3 rows carry <q> (313/2500, 629/20000) and cf5 rows vanish exactly. X24H X01 and the brief's G2 premise (R3/R4 = 9.95/39.3, R1/R2 = 0) use the swapped map, so G2 as worded FAILS (structural). |
| F02 | MAJOR | No finite joint \|a3\| bound exists on the frozen four rows on any lambda piece. The null ray is certified on P1-P4, in either transcription. |
| F03 | VERIFIED_PASS | H10 is closed: the pure-GR origin is strictly inside the inner set on P1-P4 (G0 PASS). |
| F04 | MINOR | 24H `controls.hard_numeric` and X24H `h10_numeric` use the kernel s^-(k+2), while the 24E rows use s^-k. Their R1/R2 numbers are our R3/R4 primary values. Both kernels close H10. |
| F05 | VERIFIED_PASS | G1: exact transcription; BKZ (6.12) coefficient -1; the bosonic point lies inside (6.13); the factor-2 control fails. |
| F06 | VERIFIED_PASS | G3: the 24E boxes (83,234 leaves) and the 24H widths replay exactly; the N=8 recovery holds. |
| F07 | VERIFIED_PASS | C5 v2.1 meets every pre-registered class on 85 records, and X02/X03/X04/X06 are each verified by a measured check. |
| F08 | MINOR | X04 is confirmed: 24H's replay provenance path is absent at `1c9930b`, and v2.1 binds (commit, repo_path) or an explicit sha256. |
| F09 | OPEN | The conditional \|a3\| ranges (slice, box) are diagnostics, not certificates. |
| F10 | OPEN | L1-g stays OPEN. |
| F11 | MINOR | X24H's indicative 52.7-13.2 becomes 508.8-179.9 on the same slice under the frozen convention (inner reach 24.3-8.0). None of these numbers is a joint bound. |

Tally: 2 MAJOR, 3 MINOR, 4 VERIFIED_PASS, 2 OPEN, 0 CRITICAL.

## Certified versus numerical

**Certified** (exact rationals or arb balls with outward rounding):
- the G0 enclosures and slacks;
- the G1 checks (sympy exact; zeta(3) by enclosure);
- the G2 coefficients;
- the G3 replay;
- the G4 null directions at all 16 corners, the slice outer bounds and the inner reach;
- every C5 class;
- the Lean theorems.

**Numerical only:**
- the Gauss-Legendre float cross-checks of H_f;
- the swapped-map <1/q> values 9.953 and 39.29 (mpmath);
- the X5 float probe;
- the float witness coordinates in `fig_null_ray`.

## Lean

`lean/Pilot24J.lean` uses Lean 4.36.0 with pure Init and no imports. It has 17 theorems. Results: 0 warnings, 0 errors, no sorry, no native_decide. Axioms are within {propext, Classical.choice, Quot.sound}. 6 of 6 live mutations are killed. `lean/status.json` records the file sha256.

It covers exactly:
1. The Beta(3,3) mean, giving 313/2500 and 629/20000.
2. The Laurent bookkeeping: q for cf3, 0 for cf5.
3. The rank lemma: targets are unchanged along (g - A y, A) whenever C y = c, so no finite bound on A exists.
4. The bosonic slack, at least 4.4041138, given the hypothesis zeta(3) >= 1.2020569.
5. X02 containment soundness, and X03 separation and inseparability.
6. A hand model of `pilot_verdict` (measured, sensitivity, stop rule, CERTIFIED and PARTIAL flips).

It does not cover the arb enclosures, the Krawczyk tiling, the sympy transcription, the zeta(3) enclosure, or the classifier code. The verdict model is written by hand, not extracted.

## Budget

- In-process CPU: Part A 262 s, Part B 487 s, Part C 0.35 s; Lean (children) 5.8 s.
- Total 0.21 core-hours, against a 2 core-hour cap. No job exceeded 271 s.
- At most 2 threads. One compute process ran at a time.
- The in-process guard waited before G0 (380 s at a 1-minute load of 26.6) and before later jobs.
- $0 remote. No GPU.

## Honest Open Limits

- **No a3 bound.** The pilot shows the four frozen rows cannot bound a3. It does not show that a3 is unbounded in nature. A fifth independent row, or other observables, can break the degeneracy. Whether the R5 lift yields a finite bound is untested; only a tree-level float probe has been run.
- **Scope.** The pure-GR row model takes 24E's one-loop (A, B) columns and adds the F35 hard remainder and the a3^2 column.
  - It inherits 24E's lnE window [-10, -4.2587], its lambda pieces and its supports N_f, plus 24H's conventions.
  - Nothing here tests gravitational consistency beyond these four smeared rows.
  - This track is not tied to the Paper I or Paper II drafts and does not equate their regulators.
- **G2 wording.** G2 fails because of the brief's literal wording, which encodes the swapped map. The channel-correct G2' passes, and the sensitivity verdict is still PILOT-FAIL [G4-structural]. Under either reading the pilot fails on G4.
- **H10 width.** The G0 enclosures are wide (widths 3.4 to 5.7 against true values of order 1-2), because ball evaluation does not see the cancellation between the three F35 terms. They suffice for G0 by a factor of about 160 at P4. They are not a precision determination of H_f.
- **Pointwise rank lemma.** The obstruction is proved pointwise in (lambda, l) at the four corners of each piece. Regularity across the whole piece comes from G3's replayed tiling. The Lean lemma takes C y = c as a hypothesis, and that hypothesis is certified in Python, not in Lean.
- **Slices are not bounds.** The slice and box numbers restrict g by assumption. The box-conditional bound is circular, since it uses 24E's a3 = 0 boxes.
- **Post-gate change to a check (D14).** The first G1 run graded `n8_slice_a3_zero` False because the check counted 24E's adversarial I5 record. The check, not the data, was corrected and the job rerun. The ledger keeps only the rerun.
- **CPU ledger.** It counts in-process CPU per guarded job. Git subprocesses inside the C5 replay and the small unguarded debug probes before the runs are not counted; together they are well under one CPU-minute.
- **C5 v2.1 READY is scoped.** It covers the N=8 MHV slice on the frozen rows. Replay benchmarks are literal. Admissions in the tests are synthetic, and production approvals stay empty.
- **X5 not run (D16).** The optional R5 extension was deferred to the recommended next step.
- **Sources.** Both arXiv identifiers cited in this folder were checked by reading the papers through alphaXiv during this track:
  - BKZ 2103.12728: (4.1), (6.7)-(6.13), App. F (F35);
  - D'Hoker-Green-Vanhove 1502.06698: eqs. (2.6)-(2.9), the PC_DGV point inherited from 24E's PC3.

  The equation numbers follow the versions served there.
