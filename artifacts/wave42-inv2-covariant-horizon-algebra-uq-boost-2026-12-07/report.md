# W42-INV2 report: covariant, quantum-group and state-dependent horizon algebras against the boost-compression wall

* Branch: `research/wave42-inv2-covariant-horizon-algebra-uq-boost-2026-12-07`, created from baseline
  `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. None of the three quarantined commits is an ancestor.
* Task-0 freeze commit: `ecffb66bafb2f228d96361fc96e0b3e53bd8a639`. That commit added only
  `design_gate.json`, `verdict.py`, `test_gate.py` and the T0 rows of `decisions.tsv`, before any sweep
  ran. The first three files are byte-identical to their Task-0 versions (`freeze_record.json`).
* Compute: local CPU only, single-threaded, Python warnings as errors, Lean `-j1` offline. Remote and
  GPU spend: $0.

## Verdict

**Frozen label: PARTIAL_BREAKTHROUGH + STRONGER_NOGO_PROVED** (results/verdict.json lines 41-46). The
frozen reducer `verdict.py` produced it from results/summary.json; the label matches the label
preregistered at Task-0 (`design_gate.json` line 171).

* **No invention breaks the wall in the frozen sense.** WALL requires PARTIAL and KMS_DEFECT_OK.
  KMS_DEFECT_OK fails for 2A, 2B and 2C (results/verdict.json lines 7, 19, 31).
* **2B and 2C pass PARTIAL.** At the top area the probe and IR defects are below 1e-3. The declared
  KMS states are exact, the gating sewing Grams have no ghosts, the area law holds
  (|alpha - 1| <= 0.01), the declared rule does not signal, and 2C passes the scalar-stress test.
* **2A fails PARTIAL.** Its probe defect is zero for A >= 256, but only because the defect moved.
  An IR graviton at the top of the register keeps the full shell defect E = 2 at every area. The
  stationary geometric KMS state pins the probe at the mirror floor 7.4573617793, which is the wall up
  to e^(-6 pi) corrections.
* **STRONGER_NOGO_PROVED.** Theorem A holds at every numeric rung of all three inventions, and its
  algebraic core and inequality steps are proved in pure-Init Lean 4.36.0. The theorem says: if a
  finite-dimensional state commutes with the boost generator X, then ||D||_rho >= ||L_z||_rho. For a
  single spin-2 graviton, when the state also commutes with L_x, ||L_z||_rho >= 1. The 2A mirror
  floor holds at every area A >= 256 for both dressing signs.

The result has two parts. q-deformation (2B) or state-dependent coding (2C) can remove the 50/7 and
7.457 defect on the probe and on the IR graviton. No finite, positive-metric, rotation-covariant
construction can remove the defect in its own boost-stationary (Bisognano-Wichmann) state. In that
state the defect is at least the rotation charge ||L_z||_rho, and at least 1 for a single spin-2
graviton.

## Question and setup

The wall is the Paper II Prop 3 compression of the spin-2 Gel'fand-Naimark (GN) boost algebra
(k0 = 2, c = 0) to the cost ceiling Q <= 9. Here Q = omega(j1) + omega(j2) and
omega(j) = 1 + (j - 1)(j + 2)/2. On the probe |2,+-2;3,+-3> the defect operator
D = [P K_x P, P K_y P] + i P L_z P has norm ||D psi|| = 5 sqrt(109)/7 = 7.457361792 and diagonal
|<psi, D psi>| = 50/7. Both values are reproduced exactly with sympy: the depth profile is 2725/49
(depths 0 to 2), 1296/49 (depth 3) and 0 (depth >= 4). See results/s0_baseline.json lines 2-23.

The generators come read-only from Paper II's
`paper2/verification/projection_and_constraint_defects.py`. The cross-check against Paper II agrees to
8.9e-16 (results/s0_baseline.json lines 96-102). Paper II's (K_x, K_y) are minus the standard vector
components (a rotation by pi about z), and D is unchanged by that rotation (decision row S0).

Ten horizon areas are scored: A = 128, 256, ..., 65536 in Planck units. All three inventions and the
corners share one level and one root of unity:

* level k(A) = floor(A/4) (k ~ A/(4 G hbar)), with p = k + 2 and q = exp(i pi/p);
* Brown-York ceiling n_F(A) = floor(A/(4 pi));
* corner cells N_cell(A) = 2 floor((floor(sqrt A) + 1)^2/2) spin-1/2 punctures.

## Inventions

### 2A: dynamical horizon-area ceiling register

The two-graviton space is tensored with a register |b>, b = 0..n_F(A). The register is the
spin-(n_F/2) irrep of U_q(sl_2) at the common q (code: `s1_inv2a.py`). The ceiling is dynamical:
admissible states satisfy Q <= b. Each boost cost step Delta is dressed with the exact truncated
register shift S^Delta, which is the polar part of E^Delta. With the primary enlarging response
(gamma = 1), every dressed generator conserves the slack s = b - Q.

* **Relocation lemma.** Each slack sector is the static compression at ceiling n_F - s. The numerical
  check finds relocation_max_abs = 0 and cross-slack leakage 0 on every BW rung (results/s1_inv2a.json
  lines 6-212). In Lean: `slack_conserved`, `admissible_preserved`, `truncation_equiv`.
* **Probe.** The probe sits at its own ceiling, b = 9. At A = 128 the room above it is one unit
  (n_F = 10), so it sees the full wall: P_op = 7.457361792 and P_diag = 50/7. From A = 256
  (n_F = 20) on, P_op = 1.4e-15 (results/summary.json lines 75-98).
* **IR.** Register-top states exist at every area. There the boost step Delta = 3 of |2,m1> cannot be
  dressed (Lean `ir_frozen_at_top`), so E_2A = 2.0 at all ten areas (results/summary.json lines 20-31).
  IR_CLEAN fails.
* **Stationary KMS state.** rho is proportional to exp(-2 pi (Q - b)). It is a function of the
  conserved slack, so it commutes with every dressed boost; its stationarity residual is at rounding
  level. It weights the depth d = n_F - b by e^(-2 pi d). The probe defect is then
  sqrt((2725/49)(1 - e^(-6 pi)) + (1296/49)(e^(-6 pi) - e^(-8 pi))) = 7.457361779323. This value
  matches the extracting-clock floor of Route III-B, and it holds at every area A >= 256 for both
  dressing signs (results/summary.json lines 41-64; Lean `mirror_floor`, `mirror_floor_ratio`).
* **Controls.** The gamma = 2 dressing gives probe 3.03 (A >= 256) and IR 2. The extracting clock
  gives IR 2.
  The static hard edge at 9 reproduces 7.457361792 and IR 2 (results/s1_inv2a.json lines 2-5 and
  332-673). The register diagnostics are not gating. The register Gibbs state exp(-pi b) gives a
  probe value of 1.8e-5, but its stationarity is 0.019, so it is not stationary under the dressed
  boost (lines 214-235).

### 2B: q-Gel'fand-Naimark deformed Lorentz algebra at a root of unity

The rotations stay classical. The boost couplings become C_j = i sqrt(w_j/(4 j^2 - 1)) with
w_j = [j - 2]_q [j + 2]_q, and K_x = i[L_y, K_z], K_y = -i[L_x, K_z] (code: `s2_inv2b.py`).

* **Closure.** The Chebyshev identity [a + 1][b + 1] - [a][b] = [a + b + 1] gives
  [K_a, K_b] = -i eps_abc L_c Phi_p(J) with Phi_p(j) = [2j + 1]_q/(2j + 1). The module ends at shell
  p - 3 because w_(p-2) = [p - 4]_q [p]_q = 0, so the closure is exact on a finite unitary space.
  The closure is checked to 3.7e-13 relative (results/s2_inv2b.json lines 470-576). In Lean: `cheb`,
  `qgn_structure`, `truncation`, `qn_classical`.
* **Probe and IR.** Two closed forms, evaluated at 40 digits, agree with the numerics to 1.5e-15:
  P_2B = 2(1 - [5]_q/5) + 3(1 - [7]_q/7), asymptotically 32 pi^2/(k + 2)^2, and
  E_2B = 2(1 - [5]_q/5), asymptotically 8 pi^2/(k + 2)^2. At A = 65536 (k = 16384) the values are
  P_op = P_diag = 1.1763e-06 and E = 2.9407e-07 (results/s2_inv2b.json lines 296-467). Both fall
  like A^(-2).
* **BW state.** rho = exp(-2 pi X)/Z, with X the q-GN K_x on the finite module, gives
  ||D||_rho = 17.43 >= ||L_z||_rho = 17.06 at p = 48 (results/summary.json lines 133-157).
  KMS_DEFECT_OK fails, as Theorem A predicts.
* **Hopf channel (diagnostic only).** Finite unitary lowest-weight modules of Drinfeld-Jimbo
  U_q(su(1,1)) are built with [J_+, J_-] = -[2 J_0]_q (results/s2_inv2b.json lines 212-294; Lean
  `su11_relation`).

### 2C: state-dependent complexity-graded modular code

For a reference state rho, the code C_l(rho) is the direct sum of all full (j1, j2) shell blocks
within l boost steps of supp(rho). The operators are X = Pi K_x Pi, Y = Pi K_y Pi and L = Pi L_z Pi,
and the code budget is l(A) = 1 + log2(A/128) (code: `s3_inv2c.py`). The declared rule uses only the
system's reduced density matrix.

* **Probe and IR.** The 2-step components cancel inside the full commutator, so D psi = 0 on any
  state whose one-step neighbours lie in the code. The measured values are P_op <= 1.4e-15 and
  E <= 2.0e-15 at every area, with each IR configuration in its own code (results/summary.json lines
  204-266). The probe's fixed code applied to the IR graviton gives E = 2. That case is a diagnostic
  (results/s3_inv2c.json lines 361-492).
* **Signaling.** Under the reduced-state rule the maximum change is 2.35e-38 (40-digit branch
  weights). The branch-wise rule signals at word length 4 (l = 1, change up to 358) and at word
  length 6 (l = 2), as preregistered (results/s3_inv2c.json lines 1055-1134).
* **Scalar stress.** The test uses the W34-B jumps rho(q) = diag(q, 1 - q) x I_m/m. With the modular
  area response A_hat_rho = A_0 - 4 G K_rho, |Delta S_gen| <= 1.8e-15 and the same-stress gap is
  1.8e-15. With a stress-only (linear scalar) response, the same-stress coherent gap
  0.145839613919 nats remains (results/s3_inv2c.json lines 493-1054).
* **BW state on the code.** ||D||_rho = 11.63 >= ||L_z||_rho = 4.99 at budget 6. KMS_DEFECT_OK fails.

### Corners and area law (shared)

The corner is SU(2)_k fusion at the same q, the compact gating form (code: `s4_corner.py`).

* **Sewing.** Two-diamond Temperley-Lieb link-state Grams with loop value [2]_q on n = 2..14
  interface points have no ghosts at any area. The chain T_N = sym(G exp(-H_S)^N), N = 1..8, has
  minimum relative eigenvalue -1.08e-16. 2C's code-overlap Grams are projectors (minimum 0).
* **F-blocks.** F-block orthogonality holds to 1.4e-11, while a classical (q = 1) 6j cut at
  j_max = 2, 3, 4 deviates by 0.60, 0.57 and 0.56 (results/s4_corner.json lines 199-221).
* **Area.** The area S_tot(A) is the log of the SU(2)_k singlet-path count of N_cell punctures plus
  the invention's bulk log-dimension. It agrees with Verlinde to 5.8e-11. Subdivision gluing holds to
  8.0e-11 nats. The local exponent alpha between A = 32768 and 65536 is 0.99586 (2A), 0.99504 (2B),
  0.99581 (2C) and 0.99608 for the corner alone (results/s4_corner.json lines 2-44 and 213-221).
* **Twisted diagnostic.** The twisted non-compact form with loop value -[2]_q has the Gram
  (-1)^floor(n/2) times the compact one. It shows 1, 2, 5, 14, 42, 132 and 429 ghosts at
  n = 2, 3, 6, 7, 10, 11 and 14, which is 625 per area (results/s4_corner.json lines 1316-1517).

## Quantitative table

Top area A = 65536 (k = 16384, n_F = 5215) and top numeric rung. Reference values: the wall value
of ||D psi|| is 7.45736179 (5 sqrt(109)/7) and the diagonal value is 50/7 = 7.14285714. All entries
are copied from the cited records.

| Quantity (gate metric) | 2A register | 2B q-GN | 2C modular code | Source |
| --- | --- | --- | --- | --- |
| Probe P_op at A = 128 vs 7.45736 | 7.45736179 (wall) | 0.26850 | 8.9e-16 | results/summary.json lines 87-98, 170-181, 255-266 |
| Probe P_op at A = 65536 vs 7.45736 | 1.4e-15 | 1.1763e-06 | 1.4e-15 | same lines |
| Probe P_diag at A = 65536 vs 50/7 | 8.9e-16 | 1.1763e-06 | 8.9e-16 | results/summary.json lines 75-86, 158-169, 243-254 |
| IR leak E at A = 65536 | **2.0** (every area) | 2.9407e-07 | 2.0e-15 | results/summary.json lines 20-31, 121-132, 204-215 |
| W34-B slack at top (negative: outside W34-B class) | -7.142857 | -7.142854 | -7.142857 | results/summary.json lines 106, 189, 274 |
| Stationary probe defect (2A) vs 7.457 | 7.4573617793 (A >= 256) | not defined | not defined | results/summary.json lines 41-64 |
| BW defect \|\|D\|\|_rho at top rung (KMS_DEFECT_OK needs <= 1e-3) | 20.96 | 17.43 | 11.63 | results/summary.json lines 32-40, 133-143, 216-227 |
| Theorem A floor \|\|L_z\|\|_rho at same rung | 7.55 | 17.06 | 4.99 | results/summary.json lines 66-74, 147-157, 231-242 |
| Theorem A identity residual (max, relative) | 1.1e-15 | 1.5e-15 | 6.7e-16 | results/summary.json lines 105, 188, 273 |
| KMS residual / stationarity (max) | 1.8e-16 / 3.3e-16 | 7.3e-17 / 3.3e-16 | 8.0e-17 / 4.6e-16 | results/summary.json lines 65, 103, 146, 186, 230, 271 |
| T_sew minimum relative eigenvalue, ghosts | -1.08e-16, 0 | -1.08e-16, 0 | -1.08e-16, 0 | results/summary.json lines 100-101, 183-184, 268-269 |
| Area exponent alpha_loc (needs abs(alpha - 1) <= 0.01) | 0.99586 | 0.99504 | 0.99581 | results/summary.json lines 10, 109, 192 |
| Signaling (declared rule) | 2.4e-38 | 2.9e-39 | 2.4e-38 | results/summary.json lines 102, 185, 270 |
| Scalar-stress modular residual | n/a | n/a | 1.8e-15 | results/summary.json line 267 |
| KMS_EXACT / KMS_DEFECT_OK | true / **false** | true / **false** | true / **false** | results/verdict.json lines 7-8, 19-20, 31-32 |
| PARTIAL / WALL | false / false | true / false | true / false | results/verdict.json lines 10, 14, 22, 26, 34, 38 |

Area ladder (P_op is the probe defect, E the IR leak; rows in results/s1_inv2a.json lines 332-673,
results/s2_inv2b.json lines 296-467, results/s3_inv2c.json lines 361-492):

| A | k | n_F | 2A P_op | 2A E | 2B P_op | 2B E | 2C l | 2C P_op | 2C E |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 128 | 32 | 10 | 7.457 | 2 | 2.685e-01 | 6.764e-02 | 1 | 8.9e-16 | 4.4e-16 |
| 256 | 64 | 20 | 1.4e-15 | 2 | 7.217e-02 | 1.808e-02 | 2 | 1.4e-15 | 2.0e-15 |
| 512 | 128 | 40 | 1.4e-15 | 2 | 1.867e-02 | 4.669e-03 | 3 | 1.4e-15 | 2.0e-15 |
| 1024 | 256 | 81 | 1.4e-15 | 2 | 4.743e-03 | 1.186e-03 | 4 | 1.4e-15 | 2.0e-15 |
| 2048 | 512 | 162 | 1.4e-15 | 2 | 1.195e-03 | 2.988e-04 | 5 | 1.4e-15 | 2.0e-15 |
| 4096 | 1024 | 325 | 1.4e-15 | 2 | 3.000e-04 | 7.501e-05 | 6 | 1.4e-15 | 2.0e-15 |
| 8192 | 2048 | 651 | 1.4e-15 | 2 | 7.515e-05 | 1.879e-05 | 7 | 1.4e-15 | 2.0e-15 |
| 16384 | 4096 | 1303 | 1.4e-15 | 2 | 1.881e-05 | 4.702e-06 | 8 | 1.4e-15 | 2.0e-15 |
| 32768 | 8192 | 2607 | 1.4e-15 | 2 | 4.704e-06 | 1.176e-06 | 9 | 1.4e-15 | 2.0e-15 |
| 65536 | 16384 | 5215 | 1.4e-15 | 2 | 1.176e-06 | 2.941e-07 | 10 | 1.4e-15 | 2.0e-15 |

## Theorem A and the generalized no-go

**Theorem A.** Let L and X be Hermitian on a finite-dimensional Hilbert space. Set Y := -i[L, X] and
D := [X, Y] + i L. Let rho be a density matrix with [rho, X] = 0. Then

Tr(rho L D) = i (Tr(rho Y^2) + Tr(rho L^2)),  hence  ||D||_rho >= ||L||_rho,  where ||A||_rho = sqrt(Tr(rho A^dagger A)).

*Proof.* Cyclicity and [rho, X] = 0 give Tr(rho L Y X) = Tr(X rho L Y) = Tr(rho X L Y). Hence
Tr(rho L [X, Y]) = Tr(rho L X Y) - Tr(rho X L Y) = Tr(rho [L, X] Y) = i Tr(rho Y^2), because
[L, X] = i Y. Adding Tr(rho L (i L)) = i Tr(rho L^2) gives the identity. By Cauchy-Schwarz in the
rho-weighted Hilbert-Schmidt product, the norms satisfy the chain
Tr(rho Y^2) + Tr(rho L^2) = |Tr(rho L D)| <= ||L||_rho ||D||_rho, and the left side is at least
the square of ||L||_rho.

**IR corollary.** Take a single spin-2 graviton (shells j >= 2) and let rho also commute with L_x.
This holds for the BW state of any x-component of a vector operator. A rotation by pi/2 about x then
gives Tr(rho L_y^2) = Tr(rho L_z^2). On every shell, L^2 - L_x^2 has eigenvalues
j(j + 1) - m^2 >= j >= 2. So Tr(rho L_z^2) >= 1 and ||D||_rho >= 1.

The condition KMS_DEFECT_OK (||D||_rho <= 1e-3 in the BW state at the top rung, a single-graviton
rung) therefore cannot hold for any finite, positive-metric construction in which the boost
generator X is the x-component of a vector operator under classical rotations. This covers the
q-deformed (2B) and state-dependent (2C) constructions as built here. For the two-graviton rungs the
general bound ||D||_rho >= ||L_z||_rho still holds, but the floor ||L_z||_rho >= 1 is not proved; the
measured two-graviton values are at least 2.5. The measured BW defects are 2.8 to 21 times the floor
of 1, and every rung satisfies ||D||_rho >= ||L_z||_rho (results/summary.json, all three blocks).

**2A mirror floor and relocation.** For the exactly covariant enlarging dressing, the slack s = b - Q
is conserved, so the dressed algebra is a direct sum of static compressions at ceilings n_F - s. The
boost-stationary geometric state pins the probe at 7.4573617793. The register therefore relocates the
wall; it does not remove it.

Interpretation (formal, not proved here): with exact Lorentz relations D = 0, the identity would
force Tr(rho Y^2) = Tr(rho L^2) = 0. A normalizable state commuting with a boost generator would then
have to be rotation-invariant. This is consistent with the boost KMS state of the Rindler wedge not
being a density matrix. A finite horizon algebra has a trace, and it pays for it with the defect
floor shown above.

**Lean formalization** (lean/Wave42Inv2.lean; pure Init, no imports, no Mathlib, no sorry, no axiom
declarations, no native_decide):

| Statement | Lean name | Lines |
| --- | --- | --- |
| Trace identity in any ring with a central unit I and a cyclic, I-linear trace | `trace_identity`, `centralizer_of_commuting`, `theorem_A` | 36-92 |
| Cauchy-Schwarz on finite rational vectors, and the floor from the identity | `cross_bound`, `cauchy_schwarz`, `floor_of_identity` | 129-213 |
| Shell gap j(j + 1) - m^2 >= j (>= 2 for j >= 2) and IR floor | `shell_gap`, `shell_gap_two`, `ir_floor` | 217-227 |
| Mirror floor with the hypothesis e^(-2 pi) <= 1/535 | `floor_numerator_identity`, `mirror_floor`, `mirror_floor_ratio` | 232-272 |
| q-number Chebyshev identity, q-GN structure, truncation, U_q(su(1,1)) and register relations, classical limit | `cheb`, `qgn_structure`, `truncation`, `su11_relation`, `register_comm`, `qn_classical` | 289-355 |
| Exact baseline rationals (50/7, 2725/49 = 25 * 109/49, 1296/49, wall above floor) | `baseline_*` | 359-365 |
| Relocation lemmas | `slack_conserved`, `admissible_preserved`, `truncation_equiv`, `ir_frozen_at_top`, `clock_total_is_ceiling` | 367-371 |

The verifier `lean_verify.py` compiles the file with Lean 4.36.0 (`-j1`, offline). It finds 39
theorems, 0 errors, 0 warnings and 0 sorry. Every theorem's axioms lie in {propext, Classical.choice,
Quot.sound}. All 16 mutations are killed; examples are a sign flip in the trace identity, dropping the
commuting-state hypothesis, a strict Cauchy-Schwarz, raising the mirror floor value, and shifting
Chebyshev indices (results/lean_status.json lines 2-308).

## Figures

* figures/fig1_probe_ir_vs_area.pdf (and .png): (a) probe defect against area for 2A, 2B (with the
  closed form) and 2C, with the static wall and the 2A stationary KMS value; (b) IR leak against
  area, including the C0 static control and 2C's fixed-code diagnostic.
* figures/fig2_theorem_a_kms_floor.pdf: (a) BW defect ||D||_rho against ||L_z||_rho for every
  numeric rung, with the excluded region below the diagonal and the spin-2 floor at 1; (b) BW defect
  against the Hilbert-space dimension of each numeric rung. In panel (a) the 2A single-graviton points
  at b_max = 10, 20 and 40 lie within 0.015 of the 2C points at budgets 2, 3 and 6, because the 2A
  graviton factor and the 2C code contain the same shells (j <= 4, 5 and 8; dimensions 21, 32 and
  77). They are hidden under the 2C markers; panel (b) separates them by dimension.
* figures/fig3_corner_area_sewing.pdf: (a) S_tot against A with the local exponents;
  (b) compact-Gram minimum relative eigenvalue against n at A = 128 and 65536; (c) ghost counts of
  the twisted diagnostic.
* figures/fig4_2c_signaling_scalar_stress.pdf: (a) signaling under the reduced-state and branch-wise
  rules; (b) modular |Delta S_gen| against the stress-only gap 0.1458 nats.

All figures use Arial only (ArialMT, Arial-BoldMT; no mathtext). The PNGs are 300 dpi. Every plotted
number is read from the result JSON files, and every figure was inspected visually after rendering.

## Verification

* `python3 -B -m pytest -p no:cacheprovider -W error`: 47 passed, 0 skipped. The suites are
  test_gate.py (11, frozen), test_physics.py (16), test_lean.py (4) and test_hygiene.py (16).
* `python3 reproduce.py --check`: CHECK PASSED. All eight results files, eight figure files and
  `decisions.tsv` rebuild byte for byte. The Task-0 freeze is intact, no quarantined commit is an
  ancestor, and the artifacts mirror is identical.
* Lean: 39 theorems, 0 errors, 0 warnings, 0 sorry, 16/16 mutations killed.
* Mirror: `artifacts/wave42-inv2-covariant-horizon-algebra-uq-boost-2026-12-07/` is byte-identical to
  this folder (`diff -r` empty).
* Spend: $0. Everything runs on the local CPU; no GPU and no remote service is used.

## Literature anchors

* Jafferis, Lewkowycz, Maldacena and Suh, arXiv:1512.06431, eq. (1.2), write the boundary modular
  Hamiltonian as the extremal area over 4 G_N plus the bulk modular Hamiltonian. They note that for
  Rindler space "the modular Hamiltonian is simply given by the boost generator". This motivates the
  2C area response and the BW states used for KMS_DEFECT_OK.
* Steinacker, arXiv:hep-th/9705211: "if q is a suitable root of unity, there exist finite–dimensional,
  unitary representations corresponding to essentially all the classical one–particle
  representations with (half)integer spin, with the same structure at low energies as in the
  classical case", with "an intrinsic high–energy cutoff if q ≠ 1, which goes to infinity as q → 1".
  This is for the anti-de Sitter group U_q(so(2,3)), not the Lorentz algebra. It is the closest
  precedent for the 2B truncation at shell p - 3.
* Harlow, arXiv:1405.1995, on the Papadodimas-Raju mirror operators: they "are defined in a
  “state-dependent” manner, which is not allowed in ordinary quantum mechanical measurement theory".
  The same objection applies to the 2C code (Honest Open Limits, item 3).
* Han, arXiv:2402.08176, defines "a family of infinite-dimensional irreducible ∗-representations" of
  the Hopf algebra U_q(sl_2) ⊗ U_q~(sl_2), read as a quantum deformation of the Lorentz algebra. The 2B
  construction is different: a finite, non-Hopf GN-type deformation with classical rotations.

## Honest Open Limits

1. **Finite toy models only.** Every construction is a finite-dimensional model of two GN gravitons,
   a register or a code, plus an SU(2)_k corner. Nothing here establishes four-dimensional
   gravitational consistency, and the limited checks are not promoted to such a claim. The Paper I
   occupation cost is used only as the budget unit of the Paper II probe; the Paper I and Paper II
   regulators are not identified.
2. **KMS_EXACT is automatic for finite Gibbs states.** The frozen KMS residual tests each declared
   state against its own modular flow. Any finite Gibbs state passes up to rounding, so KMS_EXACT
   checks the implementation, not the physics. Boost closure in the thermal state is carried by
   k_bw and k_probe_stationary, and those fail.
3. **2C is nonlinear.** The code depends on the reduced density matrix, so the encoding is not a
   linear map on the Hilbert space, and no single observable implements it on superpositions or
   mixtures (Harlow's measurement-theory objection). Zero signaling holds under the declared
   reduced-state rule only. The branch-wise rule signals at word length 4. The signaling test covers
   words of length up to 6 in X and Y, three mixing weights and budgets l = 1, 2; for the
   reduced-state rule, no-signaling also holds structurally.
4. **2B is not a Hopf deformation of the Lorentz group.** Rotations stay classical and the
   two-particle generators use the primitive coproduct. The two-particle algebra therefore closes
   particle by particle, not as one deformed algebra of total generators. It is not U_q(so(4,1)) or
   U_q(sl_2(C)) as a Hopf algebra; the Drinfeld-Jimbo U_q(su(1,1)) channel is only a diagnostic. Its
   finite unitarity is checked numerically here and is not an instance of a published Lorentz-algebra
   theorem: Steinacker's finite unitary representations concern AdS, and Han's Lorentz deformation
   is infinite-dimensional.
5. **The 2A probe break is a relocation, not a removal.** The probe value of zero at A >= 256 comes
   from slack sectors. The stationary geometric state restores the wall up to e^(-6 pi) corrections,
   and register-top IR states keep E = 2.
6. **The C0 static Brown-York control** has IR leak 0 for A >= 2048. That is a lattice effect: no
   single-spectator cost lands within one boost step (3) of n_F(A). It is not a physical
   improvement, and the 2A register supplies every ceiling value anyway.
7. **The twisted corner is a sign flip.** Its ghosts (625 per area) follow from
   (-1)^floor(n/2) times the compact Gram. They are reported as a diagnostic, not as evidence about
   non-compact corners.
8. **Lean scope.** pi and exp enter only through the rational hypothesis e^(-2 pi) <= 1/535. Two
   steps are done by hand, not in Lean: identifying the abstract ring with matrix algebras, and
   passing from complex matrices to the real rational vectors of `floor_of_identity`. The numerical
   checks are double precision with residuals at rounding level. Exact sympy arithmetic is used only
   for the baseline; the closed forms and the signaling weights use 40 digits.
9. **Area law scope.** alpha_loc is a two-point local slope between A = 32768 and 65536. The bulk
   log-dimensions, the pixelization N_cell(A) and the Brown-York ceiling n_F(A) are declared inputs
   inherited from Route III-B.
10. **The scalar-stress cancellation is close to a definition.** The modular area response
    A_hat_rho = A_0 - 4 G K_rho is built to cancel the matter entropy change at first order, and
    along the running path for finite jumps. The vanishing residual (two independent numerical
    routes) checks consistency; it is not evidence that geometry responds this way. The
    stress-only response keeps the W34-B gap of 0.1458 nats.
11. **Theorem A needs a trace.** It assumes a finite dimension (or a trace-class state that commutes
    with X exactly). It does not apply to infinite-dimensional representations such as Han's, or to
    type III wedge algebras, where the exact Lorentz relations hold with D = 0.

## Reproduction

```
cd exploratory/wave42_inv2_covariant_horizon_algebra_uq_boost
python3 reproduce.py            # stages s0..s4, Lean verification, s5 summary and verdict, figures
python3 reproduce.py --check    # temporary rebuild, byte-for-byte comparison, freeze, ancestry, mirror
python3 -B -m pytest -p no:cacheprovider -W error
```

Prior tracks were read only: Route III-B (Task-0 21541e5b, final 776c6af8) and W34-B (Task-0
dfe99f37, final dd487c39). See `sources.json` and the decision log `decisions.tsv`.
