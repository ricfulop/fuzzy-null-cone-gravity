# W29-R3B: compact and quantum-group-deformed corner-algebra sewing

Route III-B asks whether a compactified or q-deformed corner algebra can cure two Paper II obstructions at once:
- the undeformed bosonic gluing bound `ln D_rad ~ (A/G hbar)^(3/4)`, which falls short of the area law;
- the Prop 3 boost-compression defect `7.46`.

It must do so while the sewing transfer operator stays positive (`T_sew >= 0`, no negative-norm states). The track also audits whether Wave 12's infrared lock `k_dS ~ 1.191e123` is derived or re-encoded.

- **Branch:** `research/wave29-route3b-deformed-corner-typeii1-sewing-2026-12-06`, from `1dcaa9a6`. None of the three quarantined commits is an ancestor.
- **Task-0 freeze:** `21541e5b`. The frozen files are [design_gate.json](design_gate.json), [verdict.py](verdict.py) and [test_gate.py](test_gate.py), and the gate fixed every binary criterion before any sweep. [freeze_record.json](freeze_record.json) holds their hashes.
- **Compute:** local CPU only, single-threaded, Python warnings as errors, Lean 4.36.0 pure `Init`. No remote or GPU spend ($0).
- **Scope:** all statements are about finite models: matrices, fusion-path counts, finite clocks and rational arithmetic. Model sizes are given with each number. Nothing here proves four-dimensional quantum-gravitational consistency.
- **Regulators:** Paper I's total occupation budget appears only as the control C0. It is never equated with the Paper II corner constructions A, A_cyc, B_q and B_cl.

## Verdict (frozen reducer)

**`ROUTE_III_B_PARTIAL + TAUTOLOGICAL_REENCODING`** ([verdict.json](verdict.json))

- **The area-law gluing failure is cured.** The SU(2)_k corner B_q at `q = exp(i pi/(k+2))` gives exponent `alpha = 1`, and its gluing is exactly subdivision invariant. Its sewing Gram has zero ghosts and Verlinde rank, and its F-moves are orthogonal to 2e-15. The cyclic clock A_cyc does the same.
- **The boost-compression defect is not cured.** Two mechanisms block it:
  1. *The Brown-York ceiling.* Paper II's finite-ball total-energy ceiling leaks the IR graviton's own boost at the energy edge, with leakage exactly `E = 2` at every scale. The corner deformation acts on angular and boost-charge labels and never touches this ceiling. B_q and B_cl reproduce the undeformed control C0 to 2.2e-15.
  2. *The thermal floor.* Dressing the ceiling with a periodic KMS clock (Construction A) moves the leak onto the clock floor. There detailed balance pins the 7.46 probe at `7.457361779`, within 1.3e-8 of `5 sqrt(109)/7`. This holds for any exactly covariant reservoir, whatever its size.

  The only defect-free variant, A_cyc, gives up the gravitational constraint covariance: its dressed boosts change `omega + h` by multiples of `n`.
- **The Wave 12 lock is a re-encoding.** Through the surviving corner algebra, `k_lock = A_dS / (4 gamma_BI) = 3 pi / (gamma_BI Lambda)` exactly.
  - Its elasticity is −1 to 1.7e-34 over 20 decades.
  - With every Lambda-type input removed, every level stays solvable.
  - The only unique Lambda-free root, `ln D_k^2 = k/2`, sits at `k ~ 7.8`, 122 decades below `k_dS`.

### Quantitative table

Values are at the top of the ladders: `A = 65536` Planck areas, `n_F = 5215`, `k = 512`. The baseline is `b = 5 sqrt(109)/7 = 7.457362`.

| construction | T_sew min eigenvalue (relative) / ghosts | S_max exponent alpha (local / fit) | subdivision | probe defect P vs b | IR leakage E | KMS-weighted defect K | defect label |
|---|---|---|---|---|---|---|---|
| A (periodic KMS clock, bounded charges) | > 0 / 0 | 0.9958 / 0.9933 | not invariant (+77.6 nats) | 7.457361779 (KMS); ≤ 3.3e-8 only off-KMS | 2 (every clock law) | 2.0000000445 ≥ trace bound 2.0000000091 | CONSTANT_O1_OBSTRUCTION |
| A_cyc (cyclic Z_n clock) | > 0 / 0 | 0.9957 / 0.9927 | invariant (exact) | 0 | 0 | 8.2e-16 | KMS_BREAK (constraint commutator = n) |
| B_q (U_q(sl_2), q = exp(i pi/(k+2))) | ≥ −1.2e-15 / 0; rank = Verlinde; F-moves ≤ 2.0e-15 | 0.9961 / 0.9946 | invariant (exact) | 0 (A ≥ 256; b at A = 128) | 2 | ≤ 10^(−6954) (rigorous bound) | CONSTANT_O1_OBSTRUCTION |
| B_cl (classical SU(2), cutoff j_max) | ≥ −8e-17 / 0; truncated F-move defect 0.993 | 0.9961 / 0.9946 | not invariant (down to −7.7e-4 nats) | 0 | 2 | ≤ 10^(−6954) | CONSTANT_O1_OBSTRUCTION |
| C0 (Paper I budget, control) | — | — | — | 0 (A ≥ 256; b at A = 128) | 2 | ≤ 10^(−6954) | CONSTANT_O1_OBSTRUCTION |

- **IR lock:** `TAUTOLOGICAL_REENCODING`.
- **Lean:** 23 theorems; 0 errors, 0 warnings, 0 `sorry`; 9 of 9 mutations killed.

## 1. The 7.46 baseline is exactly `5 sqrt(109)/7`

On Paper II's spin-2 Gel'fand-Naimark generators (two gravitons, shells 2..5, 1024 states), the baseline is the largest singular value of `D_xy(P_9)` restricted to the `(j1, j2) = (2, 3)` columns ([m1_baseline_prop3.py](m1_baseline_prop3.py); [results/m1_baseline.json](results/m1_baseline.json)).
- It equals `5 sqrt(109)/7 = 7.457361792078965` exactly.
- It is doubly degenerate, on the stretched states `|2, ±2>|3, ±3>` (total `M = ±5`).
- On this probe, sympy gives the exact budget profile `||D(P_B) psi||^2 = 2725/49, 2725/49, 2725/49, 1296/49, 0, 0, 0` for `B = 9, ..., 15`.
- The IR graviton's own leakage constant, the one-graviton `j_cut = 2` shell defect, is exactly 2.

Paper II's own script, imported read-only, reproduces the generators bit for bit and the block norms `50/7` (B = 9) and `36/7` (B = 12).

## 2. Constructions

- **A: periodic Euclidean boost and KMS edge clock.**
  - *Clock:* an integer boost charge `h` conjugate to `eta_E in [0, 2 pi)`, cut off at `n_F(A) = floor(A/(4 pi))`, the Brown-York ceiling `E_max R / hbar`.
  - *Dressing:* Paper II's boosts are dressed by exact `Z` shifts and compressed by `1(h >= 0) 1(omega + h <= n_F)`. This is a finite crossed product with normalized trace `tau(1) = 1`.
  - *Geometric KMS clock:* `p(h) ~ exp(-2 pi h)`.
  - *Corner cells:* `N_cell` compact boost charges `h_c in {0, 1}`.
- **A_cyc:** both `eta_E` and `h` are discrete and cyclic (a `Z_n` Weyl pair). Gravitons are cut per particle, because a cyclic clock cannot express a total ceiling.
- **B_q:** SU(2)_k edge spins at `q = exp(i pi/(k+2))`, with `k(A) = 2 floor(sqrt A)` and fixed-`k` controls.
  - *Corner:* `N_cell = (floor(sqrt A) + 1)^2` spin-1/2 punctures in the Gauss-law (singlet) sector.
  - *Two-graviton window:* SU(2)_k fusion admissibility `|j1 - j2| <= J <= min(j1 + j2, k - j1 - j2)`, intersected with the Brown-York ceiling.
- **B_cl:** classical SU(2) with every corner label `<= j_max`.
- **C0:** Paper I's undressed total budget, the Prop 3 control.

## 3. Test 1: sewing positivity

The data are in [results/m4_sewing_entropy.json](results/m4_sewing_entropy.json) and [m4_sewing_entropy.py](m4_sewing_entropy.py).

- **Two-diamond sewing.** Gluing two half-diamond states pairs them through the Temperley-Lieb link Gram `G_ab = delta^loops(a,b)`, with `delta = [2]_q`.
  - At the Jones values `delta_k = 2 cos(pi/(k+2))`, for `k = 1..10` and up to 14 interface points, there are 0 ghosts and the rank equals the SU(2)_k Verlinde number. For example, `k = 2, 3, 4` give 64, 233 and 365 at 14 points.
  - Generic `delta` gives ghosts: 216 at 1.2, 143 at 1.5, 53 at 1.7 and 11 at 1.8. At 1.9 the first indefinite size lies beyond 14 points, as the Chebyshev zero predicts.
  - Classical `delta = 2` is positive definite with Catalan rank.
- **N-diamond chains.**
  - `T_sew^(N) = sym(G exp(-H_S)^N)` with `H_S = sum_i (1 - e_i/delta)`, which is G-self-adjoint, gives `lambda_min / max|lambda| >= −1.2e-15` for N up to 8.
  - Generic `delta` gives −1.13e-4.
- **Three-diamond associativity.**
  - SU(2)_k F-matrices are orthogonal to ≤ 2.0e-15 for `k = 2..8` (33 to 2241 F-matrices).
  - Classical F-matrices truncated at `j_max = 2, 3, 4` violate orthogonality by 0.96, 0.98 and 0.993.
- **A and A_cyc.** Fourier modes of the periodic boost angle are orthonormal (Gram error 8e-17). The matching projector has eigenvalues {0, 1}, and the KMS chain weights are positive.

## 4. Test 2: area law across multi-diamond interfaces

The data are in [results/m4_sewing_entropy.json](results/m4_sewing_entropy.json).

- **Exponents.** On `A = 2^6 .. 2^16`, every finite-dimensional corner has an area-law exponent.

  | model | alpha (local / fit) |
  |---|---|
  | A | 0.9958 / 0.9933 |
  | A_cyc | 0.9957 / 0.9927 |
  | B_q, k(A) | 0.9961 / 0.9946 |
  | B_q, k = 2 | 0.9957 / 0.9928 |
  | B_cl | 0.9961 / 0.9946 |

  The 0.4% shortfall is the pixel offset `N_cell / A = 1 + 2/sqrt(A) + ...`.
- **Undeformed baseline.** Bulk radiation at the Brown-York ceiling gives exactly `A^0.75`. The pipeline control is the closed form. Dirichlet cavity mode sums give 0.80 to 0.78 for `R = 4..32`, approaching 3/4 from above.
- **Subdivision.** Gluing a 16- to 128-cell outer boundary through 1 to 7 internal interfaces of 2 to 16 cells each:
  - It is exactly invariant for B_q (the SU(2)_k fusion category, which is Turaev-Viro-type gluing) and for A_cyc (the `Z_2` fusion category).
  - It fails for A. Bounded charges cannot satisfy a closed Gauss law, so matching leaves one free label per internal cell (up to +77.6 nats = 112 ln 2). Under fine subdivision this is volume-law contamination that would breach the Double Entropic Bound.
  - It fails for B_cl. Interface spins cut at `j_max` lose states (down to −7.7e-4 nats).
  - Removing B_q's flatness projector (the entangling product) also breaks invariance: from −10.3 to +56.5 nats.
- **Coefficient.** At the literal Planck pixelization, `S_max / (A/4) = 2.79` for A, A_cyc, B_q(k(A)) and B_cl, and 1.40 for B_q at `k = 2`. Saturating the Double Entropic Bound needs a calibrated pixel area `a_0* = 4 S/N = 2.77` (about `4 ln 2`). The exponent is structural; the coefficient is calibrated, not derived.

## 5. Test 3: boost-compression defect against 7.46

The data are in [results/m2_construction_A.json](results/m2_construction_A.json) and [results/m3_construction_B_defect.json](results/m3_construction_B_defect.json).

**The clock floor plays the role of the budget edge (Construction A).** The dressed boosts conserve `H_mod = omega + h` (commutator 0.0). Inside each sector, the dressed compression therefore equals Paper I's budget projector `1(omega <= Q)`, and the probe's clock depth `delta` reproduces the exact budget profile. An explicit tensor-product construction agrees with this fibre law to 8.9e-16 at `n_F = 12, 20`.

**Thermal floor theorem** (Lean `floor_bound`, `probe_pinned`):
- *Statement.* For any reservoir with a dressing shift `W` raising `H` by one,

  `Tr(e^{−beta H} W^D W^{D†}) = e^{−beta D} Tr(e^{−beta H} W^{D†} W^D) <= e^{−beta D} Tr e^{−beta H}`.

  So in the geometric KMS state, the probability of clock headroom `>= 3` is at most `e^{−6 pi} = 6.5e-9`.
- *Checks.*
  - Over 300 random chain structures, the worst ratio to the bound is 0.81.
  - The operator identity holds to 4e-16.
  - An extensive edge reservoir of `N = 10 .. 10^5` qubit cells saturates the bound, with `P(depth >= 3) = 6.5124e-9`, and gives probe defect `7.457361779` at every N.
- *Consequence.* The probe defect is `7.457361779` at every `n_F >= 20`, against `b = 7.457361792`.

**Defect versus entropy cost.** Off-KMS clocks lower the probe defect only at a Type II_1 entropy cost `S_rel(clock || KMS)`. This is the observer term of `S = −S_rel(Phi || Psi) − S_rel(f || f_max)`.

| clock law (non-KMS) | probe defect | entropy cost (nats) |
|---|---|---|
| Boltzmann, beta = 2 | 7.4519 | 0.53 |
| Boltzmann, beta = 1 | 7.3264 | 2.62 |
| Boltzmann, beta = 1/2 | 6.7473 | 7.98 |
| Boltzmann, beta = 1/8 | 4.4189 | 44.1 |
| Boltzmann, beta = 1/32 | 2.3912 | 193.5 |
| uniform (tracial fibre) | 0.193 | 16 347 |
| Gamma `h^28 e^{-h}` | 9.9e-9 | 179.1 |
| Gaussian at 20 | 3.3e-8 | 123.6 |

Every entry satisfies the headroom bound, cost `>= (P(depth >= 4)) 8 pi − ln 2`, which approaches 24.4 nats when the defect vanishes. The β = 2 and β = 1 Boltzmann rows reproduce the prior bare-Boltzmann values 7.4519 and 7.3264.

**IR leakage at the energy ceiling.** The IR graviton's own leakage `E = max ||D^(11) phi||` stays exactly 2 at every scale for C0, B_q, B_cl, and A under every clock law. The cause is the same in each case: states next to the Brown-York ceiling have no room for the `+3` boost step. Spectators are taken as `k = 1` multi-graviton configurations, whose integer costs cover every integer ≥ 18.

**B equals the undeformed control.** On the admissible ladder, B_q and B_cl coincide with C0 to 2.2e-15:
- The probe is `b` at `A = 128` and 0 for `A >= 256`.
- `E = 2`.
- The KMS-weighted defect is `5.3e-4` (exact) at `A = 128` and `3.3e-13` at 256. Beyond that it is bounded rigorously by `10^(−27)` and lower.

The non-admissible window-only diagnostics, which drop the Brown-York ceiling, show:
- the U_q window removes the probe defect for `k >= 12` (7.53 at `k = 10`, 7.66 at `k = 11`);
- truncated fusion `J <= k − j1 − j2` adds its own edge leakage of 2.07 to 2.12 for `k >= 8`;
- only a per-particle cutoff with unbounded channels is IR-clean (`E < 1e-14`), and that cutoff admits no finite associative sewing.

**Trace no-go** (Lean `trace_nogo_identity`, `trace_nogo_defect_ne_zero`, `hs_defect_lower_bound`):
- *Statement.* In any finite positive-metric truncation commuting with `L_z`, with a trace `tau` tracial on the compressed boosts,

  `tau(L_z i D) = −tau(A_y^2) − tau(L_z^2)`.

  Hence `||D||_{2,tau} >= ||L_z||_{2,tau}`: the tracial (maximal-entropy) defect cannot vanish.
- *Checks.*

  | case | tracial RMS defect | trace bound |
  |---|---|---|
  | A, `n_F = 10` | 3.03 | 2.25 |
  | A, `n_F = 18` | 5.00 | 2.76 |
  | C0, `B = 18` | 6.19 | 3.04 |
  | B_q window, `k = 10` | 5.04 | 2.06 |
  | A, KMS trace | 2.0000000445 | 2.0000000091 |

**A_cyc** removes the probe and IR defects exactly (`P = E = 0`, `K = 8e-16`). Its dressed generators, however, fail to commute with `H_mod`: the commutator is `n` relative to the generator (8, 16), because the dressing conserves `(omega + h) mod n` only.

## 6. Test 4: Wave 12 IR holographic lock

The data are in [results/m5_ir_lock.json](results/m5_ir_lock.json) and [m5_ir_lock.py](m5_ir_lock.py).

**The lock reproduces `k_dS`.** Pass the de Sitter horizon area `A_dS = 12 pi / Lambda` through B_q:
1. Double-Entropic-Bound saturation fixes the pixel area `a_0 = 4 ln d_{1/2}`.
2. The corner entropy is then `S_max = A/4 + O(1)`.
3. Wave 12's identification `S = gamma_BI k` gives `k_lock`.

This reproduces `k_dS = 1.19074e123` (log10 123.0758).

**It is a re-encoding:**
- Symbolically `d ln k / d ln Lambda = −1` and `k Lambda = 3 pi / gamma_BI`. Numerically the elasticity deviates from −1 by at most 1.7e-34 over `Lambda in [1e-130, 1e-110]` (50-digit arithmetic).
- After every Lambda-type input is removed, the system is underdetermined by exactly one equation. Every trial level `k = 1 .. 10^200` solves it.
- Three Lambda-free locks were solved:
  - `ln D_k^2 = k/2` (total quantum dimension, Kodama level) has the unique root `k ~ 7.78` (implied `Lambda ~ 2.4` Planck), 122 decades off.
  - The spin-1/2 N-bound has no solution.
  - Level self-consistency has three roots, so no unique one.

None reproduces `k_dS`, so the frozen label is `TAUTOLOGICAL_REENCODING`.

## 7. Lean 4.36.0 core

[lean/Wave29Route3B.lean](lean/Wave29Route3B.lean) is pure `Init`, with 23 theorems: 0 errors, 0 warnings, 0 `sorry`, no `axiom`, no `native_decide`. `#print axioms` gives at most `[propext, Classical.choice, Quot.sound]`.

The theorems cover:
- the noncommutative trace no-go and its Hilbert-Schmidt bound;
- the detailed-balance floor bound and the pinned probe (`>= (2725/49)(1 − 535^−3) > 7.457^2` under the hypothesis `e^{−2 pi} <= 1/535`);
- the Temperley-Lieb ghost at `delta = 6/5` (`v^T G v = −36/25`), the exact LDL certificate at `delta = 2`, and rank one at `delta = 1`;
- the Ising counts `2^(m−1)` and exact SU(2)_k gluing for `k = 2, 3, 4`;
- the classical cutoff losing states;
- the bounded-charge matching gain;
- the lock's scaling covariance, solvability for every level, and the area independence of the calibration.

All nine mutations are killed. [lean_verify.py](lean_verify.py) writes [results/lean_status.json](results/lean_status.json).

## 8. Reproduction and verification

| check | command (from this folder) | result |
|---|---|---|
| full run | `python3 reproduce.py` | 6 stages, verdict, figures (~40 s) |
| replay | `python3 reproduce.py --check` | results, verdict, decisions and figures reproduce byte for byte; mirror identical |
| tests | `python3 -m pytest -p no:cacheprovider -W error` | 46 passed, 0 skipped, 0 warnings |
| Lean | `python3 lean_verify.py` | 23 theorems, 9/9 mutations killed |

Figures (Arial only, PDF + 300-dpi PNG + SVG):
- [figures/fig1_area_law_entropy.pdf](figures/fig1_area_law_entropy.pdf): `S_max/A` versus `A` and subdivision excess.
- [figures/fig2_boost_defect_vs_746.pdf](figures/fig2_boost_defect_vs_746.pdf): probe defect, IR leakage, KMS-weighted defect, and the defect versus entropy-cost trade-off, all against `5 sqrt(109)/7`.
- [figures/fig3_sewing_positivity_ir_lock.pdf](figures/fig3_sewing_positivity_ir_lock.pdf): sewing Gram versus `delta`, N-diamond chains, and the IR lock.

## Honest Open Limits

1. **Finite models only.** The defect tests use Paper II's two-graviton `k = 1` sector, with Paper I costs as the budget unit. The entropy tests count corner states at a declared pixelization. None of this is four-dimensional quantum gravity, and no claim of full gravitational consistency is made.
2. **Declared inputs.** Three inputs are declared, not derived:
   - the Planck pixel density `j_max = floor(sqrt A)`;
   - the identification of one budget unit with one clock quantum `hbar kappa`, `kappa = 1/R`;
   - the ceiling `n_F = floor(A/(4 pi))`.

   The area-law exponent follows from a finite local dimension at that density. The coefficient needs a calibrated pixel area.
3. **Spectator interpretation (verdict-sensitive).** The gate defines the IR leakage `E` as a maximum over all admissible spectator states. Here that means `k = 1` multi-graviton configurations, declared in [decisions.tsv](decisions.tsv) before the `E` sweep.
   - With a single `k = 1` spectator, the at-edge set is empty whenever no shell cost lies in `(B − 6, B − 3]`. That single-spectator `E` falls to 0 at the top of the ladder (the series is stored alongside).
   - Under that narrower reading, the frozen reducer labels C0, B_q and B_cl `DEFECT_ELIMINATED`, A and A_cyc `KMS_BREAK`, and the route `ROUTE_III_B_CURES_BOTH` ([results/verdict_sensitivity_single_spectator.json](results/verdict_sensitivity_single_spectator.json)).
   - That reading would also let Paper I's own budget "eliminate" Prop 3 merely by growing the budget. This contradicts Paper II's statement that the leakage occurs whenever spectators approach the budget. It is therefore not adopted.
4. **Exact covariance assumed.** The floor theorem covers every exactly covariant dressing, meaning power-partial-isometry shifts. Approximate dressings that use the degeneracy of an extensive reservoir non-unitarily were not studied. Paper I costs with radial `k >= 2` have non-integer steps, which an integer clock cannot dress exactly.
5. **B_q bulk window uses classical recoupling.** It applies classical Clebsch-Gordan total-J projectors with SU(2)_k fusion admissibility; q-deformed Clebsch-Gordan coefficients are not used for the bulk. On the admissible ladder the result equals C0, so the verdict does not depend on this choice; the window-only diagnostic does.
6. **Upper bounds, not values.** For C0, B_q and B_cl at `A >= 512`, the KMS-weighted defects are rigorous upper bounds.
7. **Bulk radiation is a proxy.** It uses two polarizations times the scalar Dirichlet spectrum (`l >= 2`). The finite mode sums approach `3/4` slowly (0.78 at `R = 32`).
8. **Scope of the lock audit.** Three explicit Lambda-free forms were solved. The re-encoding verdict concerns the Wave 12 lock as formulated, not every conceivable dynamics.
9. **Lean takes analytic facts as hypotheses.** π and `exp` enter only through the stated rational hypothesis `e^{−2 pi} <= 1/535`. The Gram and fusion certificates are exact checks at fixed sizes.

## Literature anchors

Read through PDFs; [sources.json](sources.json) gives the pages and equations.
- Chandrasekaran, Longo, Penington and Witten (arXiv:2206.10780): the observer `q >= 0`, the Type II_1 trace, and the maximal-entropy thermal clock law (eqs. 2.5-2.13).
- Jensen, Sorce and Speranza (arXiv:2306.01837): KMS at `beta = 2 pi/kappa` and `S = −S_rel − S_rel` (eqs. 2.6, 2.15-2.17, 5.46).
- Freidel, Geiller and Pranzetti (arXiv:2007.03563): the corner `sl(2,R)` with the area as its Casimir (eqs. 6.29-6.31).
- Donnelly and Freidel (arXiv:1601.04744): the entangling product and TQFT gluing (eqs. 1.5, 2.55).
- Engle, Noui and Perez (arXiv:0905.3168): SU(2)_k horizon counting and the −3/2 log correction.
- Smolin (arXiv:hep-th/0209079): `k = 6 pi/(hbar G Lambda)` and the N-bound (eqs. 58, 134, 153-156).
- Kirillov (arXiv:q-alg/9508017): positivity and unitary F-moves at `q = exp(i pi/(m kappa))` (Thms. 2.4, 7.4, 7.6).
