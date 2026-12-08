# W44-LORENTZ3D report: a six-generator 3+1D q-Lorentz Hopf algebra with Koszul-graded chiral matter

Branch `research/wave44-lorentz3d-uq-so31-chiral-matter-2026-12-08` started at baseline
`9a62ab4147278e8bb5a6a19fb6c58462354e852f`. The Task-0 freeze commit is `b010ac5132db8516928dff36324feb5bd962b2b6`;
it contains `design_gate.json`, `verdict.py` and `test_gate.py`, committed before any production sweep.

The W43-FUSION-B 2+1D Drinfeld-Jimbo model U_q(su(1,1)) has three generators (L_z, K_x, K_y). This lane
upgrades it to all six Lorentz generators using the q-Lorentz Hopf algebra U_q(sl2)_A (x) U_q(sl2)_B. The
generators are built as L_i = A_i + B_i and K_i = -i (A_i - B_i). The coproduct is the symmetric Drinfeld-Jimbo
coproduct in each factor, and the R-matrix is the quantum double R = R_A (R_B)_21^(-1).

Two parameterizations are compared at k = floor(A/4) and p = k + 2:

- **3D-A**: q = exp(i pi/p), [x]_q = sin(pi x/p)/sin(pi/p).
- **3D-B**: q = exp(-pi/p), [x]_q = sinh(pi x/p)/sinh(pi/p).
- **3D-B1**: q = exp(-1/p). Recorded for comparison and never gating.

Every number below comes from `results/*.json` at the final commit. The frozen reducer turns them into the label.

## Verdict

**OBSTRUCTED_3D_EXACT_NOGO.** The frozen reducer `verdict.py:234-253` was applied to `results/summary.json`, and
the result is recorded in `results/verdict.json`. It is the label preregistered in `design_gate.json`
(`predictions_preregistered.expected_label`).

Both designs pass every constructive criterion: Hopf structure, all 15 commutators, chirality, sewing, area law
and the 3+1D Theorem A. Neither design is unitary.

- **UV unitarity fails exactly.** No declared module of either design, at any rung, has a positive-definite inner
  product invariant under the Lorentz star.
- **The no-go is proved formally.** The isotropic-vector certificate holds at every rung for both designs, and
  Lean proves the weight-shift no-go for every module on which a root vector acts.
- **IR unitarity fails too.** The Hermiticity defect of the boosts has a lower bound that holds in every positive
  inner product and does not depend on p: 1, 4, 5 and 8 for f, g, g (x) f and g (x) g. Its scaling exponent in 1/p
  is 0.

The PARTIAL label would need a design that is unitary in the IR, so the reducer returns the no-go label. The
obstruction is the real form, not the q-deformation. At q = 1 the finite-dimensional (j_A, j_B) modules of
so(3,1) already have imaginary K_z eigenvalues. Deforming q neither removes that nor makes it worse.

All of this concerns finite constructions. Nothing here claims four-dimensional quantum-gravitational
consistency.

| flag | 3D-A | 3D-B | 3D-B1 (not gating) |
| --- | --- | --- | --- |
| HOPF6, COMM15, CHIRAL, SEW, AREA | pass | pass | pass |
| CONSTRUCTIVE (with THEOREM_A_3D_OK) | true | true | true |
| UV_UNITARY | false | false | false |
| IR_UNITARY | false | false | false |
| NOGO_CERT | true | true | true |
| COMMON, LEAN_OK, NOGO_EXACT | true | true | (n/a) |

## Quantitative table

The top rung is A = 65536, where p = 16386. "Worst" means the largest operator norm over the 15 defect
operators on the module, which is the worst case over all of its states.

| quantity | 3D-A | 3D-B | 3D-B1 |
| --- | --- | --- | --- |
| 11 exact commutators, max over modules, rungs | 5.0e-16 | 6.3e-16 | 5.3e-16 |
| numeric vs 40-digit closed form, max | 1.0e-15 | 1.2e-15 | 1.1e-15 |
| worst deformed defect on g (x) g, top | 1.5438428e-6 | 1.5438432e-6 | 1.564e-7 |
| worst deformed defect on g (x) f, top | 3.676e-7 | 3.676e-7 | 3.72e-8 |
| defect on f (Weyl fermion) | 0 | 0 | 0 |
| log-log slope, top 4 rungs (g (x) g) | -1.9992 | -1.9992 | -1.9992 |
| p^2 x defect on g (x) g, top | 414.523 = 42.000 pi^2 | 414.523 = 42.000 pi^2 | 42.0000005 |
| Hopf closure / coassociativity / R / QYBE | 9.0e-16 / 6.3e-16 / 5.9e-16 / 2.2e-16 | 6.8e-16 / 7.7e-16 / 4.9e-16 / 2.2e-16 | 8.9e-16 / 7.6e-16 / 5.0e-16 / 2.2e-16 |
| Lorentz star: orientation (residual) | anti-compatible (0) | compatible (0) | compatible (0) |
| Lorentz star: other orientation, worst (top rung) | 1.03 (2.2e-3) | 1.06 (2.2e-3) | 0.33 (6.9e-4) |
| positive-definite Lorentz-star form, any rung | none | none | none |
| isotropic certificate | 10/10 rungs | 10/10 rungs | 10/10 rungs |
| best Lorentz-star margin, max over modules | -1.8e-17 | -6.7e-17 | -5.1e-15 |
| compact-star positive form, min margin over rungs | 0.0377 | 0.0847 | 0.0845 |
| IR bound 2 max abs(a - b): f, g, gf, gg | 1, 4, 5, 8 | 1, 4, 5, 8 | 1, 4, 5, 8 |
| IR bound slope in A | 0 | 0 | 0 |
| compact inner product, g (x) g rotation defect, top | 1.8e-3 (slope -1.0) | 0 | 0 |
| mirror components / Weyl intertwiners | 0 / 0 | 0 / 0 | 0 / 0 |
| Casimir gap C_A(f) - C_A(fbar), min | 0.7495 | 0.7500 | 0.7500 |
| graded / full-word / naive ghosts per area | 0 / 484 / 1012 | 0 / 484 / 1012 | 0 / 484 / 1012 |
| mixed graviton + fermion ghosts (graded / full-word / naive) | 0 / 48 / 102 | 0 / 48 / 102 | 0 / 48 / 102 |
| alpha_loc at the top pair of rungs | 0.995653 | 0.995653 | 0.995653 |
| subdivision deviation (nats) | 8.0e-11 | 8.0e-11 | 8.0e-11 |

Theorem A does not depend on the design. It was checked on 144 instances: 84 in the Bisognano-Wichmann state and
60 in the trace state.

- Identity residual: at most 1.5e-15.
- min ||D||/||L|| = 1.0305, and min(||D|| - ||L||) = 0.183.
- The transverse sum exceeds its floor by at least 11.
- Stationarity: 3.1e-16. KMS residual: 6.1e-17.
- Spread over the six (boost, rotation) instances: 5.2e-15.

On the Lean side, 81 theorems compile with 0 sorry and 0 warnings, and all 39 of 39 mutations are rejected.

## 3D-A versus 3D-B

| aspect | 3D-A, q = exp(i pi/p) | 3D-B, q = exp(-pi/p) |
| --- | --- | --- |
| q-number | sin(pi x/p)/sin(pi/p), level-k truncation (2j <= k holds for every declared particle) | sinh(pi x/p)/sinh(pi/p), no truncation |
| Hopf algebra | exact: closure, coassociativity, R intertwining, QYBE at rounding level | the same |
| 15 commutators | 11 exact; 4 deformed by delta(x) = x - [2x]_q/2 > 0 | the same 11 exact; delta(x) < 0 (opposite sign, same modulus to O(p^-4)) |
| p^2 delta(4)/pi^2 approaching 42 | from below (40.9 at A = 128) | from above (43.1 at A = 128) |
| Lorentz star (E_A^* = F_B, A_z^* = B_z) | a *-structure for the co-opposite coproduct (anti-compatible, residual 0); the compatible orientation fails by O(1/p) | Hopf-compatible (residual 0), the Podles-Woronowicz real form |
| compact star (E^* = F) | anti-compatible as well | compatible |
| positive-definite Lorentz-star inner product | none: every module with a nonzero root vector has isotropic weight vectors | none, for the same reason |
| invariant forms, top rung | Dirac 2, graviton 2, vector 1, Dirac (x) Dirac 10, g (x) Dirac 6, g (x) g 16 | identical counts |
| best Lorentz-star margin (Dirac, g, v, g (x) Dirac) | -0.5, -0.316, -0.5, -0.158 | identical |
| best margin on Dirac (x) Dirac and g (x) g | ~0: positive semidefinite, rank 2 on the two singlets | identical |
| IR Hermiticity bound (every positive inner product) | 8 on g (x) g at every rung, slope 0 | identical |
| compact inner product, two-particle rotation defect | 0.854 at A = 128 down to 1.8e-3 at the top, slope -1.0 (O(1/p)) | exactly 0 |
| Weyl chirality | Gamma_B = +1 on every left-handed product, 0 mirror components, f and fbar inequivalent | identical |
| Koszul sewing and area | graded form ghost-free; alpha_loc = 0.99565 | identical |

The two parameterizations agree on everything the verdict uses. They differ only in how the stars meet the
coproduct. At real q, both the Lorentz star and the compact star are Hopf *-structures. This is the classical
quantum Lorentz group of Podles and Woronowicz, which is real-q. At |q| = 1, both stars are *-structures for the
co-opposite coproduct Delta^op.

This has a practical consequence. On products of 3D-A modules, the naive tensor-product inner product makes the
rotations Hermitian only up to O(1/p): 1.8e-3 at the top rung. In 3D-B they are exactly Hermitian. Neither
parameterization helps the boosts, because the obstruction sits in the Cartan sector: K_z = -i (A_z - B_z) has
eigenvalues -i (a - b) on weight vectors.

## The 15 commutators

**Construction.** The Cartesian generators A_x = (E_A + F_A)/2 and A_y = (E_A - F_A)/(2i) are built in
`common.py:208-218`. The 15 defect operators D_XY = [X, Y] minus the classical right-hand side are in
`common.py:227-253`. The closed forms, at 40 digits, are in `s1_hopf_comm15.py:47-72`. The per-rung driver is
`s1_hopf_comm15.py:74-95`.

**The deformation.** In each factor, [A_x, A_y] = (i/2)[2 A_z]_q. Writing this as i (A_z - dA) gives
dA = delta(A_z), with delta(x) = x - [2x]_q/2, and likewise dB = delta(B_z). Lean proves the full table in any
ring with a central I satisfying I^2 = -1 (`lean/Wave44Lorentz3D.lean:150-315`):

- [L_x, L_y] = i L_z - i(dA + dB)
- [K_x, K_y] = -i L_z + i(dA + dB)
- [L_x, K_y] = i K_z - (dA - dB)
- [L_y, K_x] = -i K_z + (dA - dB)
- The other eleven relations hold exactly.
- `classical_limit`: everything reduces to so(3,1) when dA = dB = 0.
- `LxLy_defect_ne`: the deformation is visible whenever dA + dB != 0.

**Where the defect is largest.** On weight vectors the defects are diagonal. Their norms are
max |delta(a) + delta(b)| for the LL and KK pairs and max |delta(a) - delta(b)| for the two LK pairs. Spin 1/2 is
undeformed because [1]_q = 1 (`spin_half_undeformed`), so the Weyl fermion f has defect exactly 0 at every rung.
The worst case on g (x) g is |delta(4)|, from total A-weight 4. On g (x) f it is |delta(5/2)|.

Because the operator norm is the worst case over every state of the module, it covers both kinds of state that
W43 tracked separately: the highest-weight probe states, where the maximum is attained, and the IR states.

**Scaling.** Expanding the q-numbers gives |delta(x)| = x(4x^2 - 1) c/(6 p^2) + O(p^-4), with c = pi^2 for 3D-A
and 3D-B and c = 1 for 3D-B1. That predicts 42 c/p^2 on g (x) g and 10 c/p^2 on g (x) f.
Figure `figures/fig1_comm15_scaling.png` (panel b) shows p^2 times the defect settling on these constants. The
log-log slopes over the top four rungs are -1.9992 in every design: beta = 2 in A^(-beta) at the primary level.

The secondary level p2 = floor(sqrt(A)) + 2 is a 3D-A diagnostic and never gating. There the slope is about
-0.99.

**Link to W43.** The 3D-A two-graviton defect at total A-weight 4 reproduces the committed W43-FUSION-B 2+1D IR
series to 1.6e-15 relative (`s0_baseline.py:90-161`). The 2+1D model therefore sits inside the 3+1D construction
as its (L_z, K_x, K_y) part.

Stage s0 also recomputes the W42-INV2 2B closed forms from this lane's q-GN generators: the largest deviation is
2.9e-15 from the 40-digit closed forms and 9.1e-16 from the committed W42-INV2 values. It checks the construction
itself as well. The 15 defining relations of U_q(sl2) (x) U_q(sl2) on f, fbar, g and v, and the Hermiticity,
vector relations and deformed boost closure of the q-GN model, hold to 8.2e-14 relative.

![Fifteen-commutator scaling](figures/fig1_comm15_scaling.png)

**Hopf structure** (`s1_hopf_comm15.py:101-205`). The following hold at rounding level, at most 9e-16, on every
declared two- and three-particle module at all ten rungs of both designs:

- closure of the 15 defining relations under Delta
- coassociativity, comparing ((1 2) 3) with (1 (2 3))
- R Delta = Delta^op R on g (x) g, g (x) f, f (x) f and f (x) fbar
- QYBE on three triples

The ff braid has no eigenvalue -1. As the preregistered rule says, Fermi statistics comes from the Koszul
grading, not from the braiding.

## Unitarity

**UV: weight-shift no-go.** An inner product G invariant under the Lorentz star satisfies X^dagger G = G X^* for
the six generators. For the Cartan pair (A_z^* = B_z) this says a_u G_uv = G_uv b_v, so G_uv = 0 unless
a_u = b_v.

A positive-definite G therefore needs a_u = b_u on every weight vector. A root vector E_A changes a by one and
leaves b fixed, so any module on which E_A acts nontrivially has a weight vector with a != b. That vector is
isotropic for every invariant form. The argument holds for every q, so for 3D-A, 3D-B and 3D-B1 alike.

Lean proves each step (`lean/Wave44Lorentz3D.lean:317-386`):

- `cartan_support`
- `posdef_forces_equal_weights`
- `root_vector_isotropic`
- `weight_shift_nogo`
- `psd_isotropic_row`: a positive-semidefinite invariant form vanishes on every isotropic row.

Numerically (`s2_unitarity.py:72-97`, `common.py:315-405`), every declared module has isotropic weight vectors at
every rung of every design. At the top rung the counts are Dirac 4 of 4, graviton 8 of 10, vector 2 of 4,
Dirac (x) Dirac 8, g (x) Dirac 40 and g (x) g 80.

The invariant forms that exist are indefinite. A random combination of them at the top rung has inertia Dirac
(2,2), graviton (5,5) and g (x) Dirac (20,20) in every design. On Dirac (x) Dirac it is (8,8), (10,6) and (8,8)
in 3D-A, 3D-B and 3D-B1, and on g (x) g it is (50,50), (50,50) and (55,45). The vector (1/2,1/2) carries a single
invariant form, of signature (3,1) up to overall sign: the q-Minkowski metric.

The best margins are negative on Dirac, graviton, vector and g (x) Dirac. On Dirac (x) Dirac and g (x) g they
are about 0: the best form there is positive semidefinite of rank 2, supported on the two Lorentz singlets.

**Control.** The compact star E^* = F admits positive-definite invariant forms (min margin 0.0377 in 3D-A and
0.0847 in 3D-B). It is the star of su(2) (+) su(2), under which K_i is anti-Hermitian. Positivity is therefore
available only for the compact real form.

**IR: a p-independent Hermiticity bound.** K_z = -i (A_z - B_z) has eigenvalue lambda = -i(a - b) on weight
vectors. For any positive inner product and unit psi, <psi, (K_z - K_z^dagger) psi> = lambda - conj(lambda), so
Cauchy-Schwarz gives ||(K_z - K_z^dagger) psi|| >= 2 |a - b|.

This is `herm_defect_lower_bound` (`lean/Wave44Lorentz3D.lean:405-412`). The exact maxima, proved by `decide`, are
`lb_f` = 1, `lb_g` = 4, `lb_gf` = 5 and `lb_gg` = 8 (`lean/Wave44Lorentz3D.lean:414-417`). The weights carry no
p, so the bound is the same at every rung. The measured series is 8 at all ten rungs for both designs, which gives
IR_UNITARY = false.

On 16 random positive inner products per module, the measured defect is at least 1.0047 times the bound (code at
`s2_unitarity.py:99-128`).

Two quantities do decay as 1/p in 3D-A, and both vanish in 3D-B:

- the compact-inner-product rotation defect, 1.8e-3 on g (x) g at the top
- the residual of the compatible coproduct orientation of the Lorentz star, 2.2e-3 at the top

Both measure how far the |q| = 1 coproduct is from the classical *-compatible tensor product. Neither touches the
boost bound.

**Finite-dimensional trace no-go.** The same algebra appears in Theorem A. If the exact relation D = 0 held on a
finite-dimensional module, taking rho = 1 in Theorem A would give tr(Y^2) = -tr(L^2) (`trace_nogo`). That is
impossible for Hermitian Y and nonzero Hermitian L (`trace_nogo_positivity`, at
`lean/Wave44Lorentz3D.lean:540-562`). Stage s4 checks it on the Hopf modules f, g and Dirac of both designs,
at the smallest and largest rung, in the two boost-z instances. There both commutators of Theorem A are
undeformed, so D = 0 exactly, and tr(K_c^2) = -tr(L_b^2) holds with residual 0. The other four instances contain
a deformed commutator. On g the identity then fails at O(p^-2): tr(K_z^2) + tr(L_x^2) is -0.357 in 3D-A and
+0.361 in 3D-B at A = 128, and -1.54e-6 and +1.54e-6 at the top rung. On f and Dirac the deformation vanishes.

![Unitarity](figures/fig2_unitarity.png)

## Chirality, sewing and area

**Chirality** (`s3_chirality_sewing_area.py:42-97`). A_z and B_z are primitive, so Gamma_A = exp(2 pi i A_z) and
Gamma_B = exp(2 pi i B_z) are group-like and central (centrality residual at most 1.3e-15). Their product,
exp(2 pi i L_z) = (-1)^F, is the Koszul grading.

A mirror (0, 1/2) component would need an odd doubled B-weight. Every product of left-handed Weyl fermions and
gravitons has even doubled B-weights, so Gamma_B = +1 throughout. The chiral products f f, f f f, g f, g f f and
g g f have 0 mirror components at every rung of every design. Lean proves this as `sum_even` and `no_mirror`
(`lean/Wave44Lorentz3D.lean:664-678`).

There is no intertwiner f -> fbar: the intertwiner space has dimension 0, matching `weyl_no_intertwiner`. The
Casimir gap is 0.7495 in 3D-A and 0.7500 in 3D-B.

**The 48 fermions.** Stage s3 parses FIELD_CHARGES from the INV-1 `algebra.py` with `ast`, without executing it,
and finds three families of 16 (Q, u^c, d^c, L, e^c, nu^c). These anomaly sums all vanish:

- sum Y and sum Y^3
- sum (B-L) and sum (B-L)^3
- sum Y^2 (B-L) and sum Y (B-L)^2

This is confirmed by `components_48` and the `anomaly_*` theorems (`lean/Wave44Lorentz3D.lean:688-705`).

**Koszul-graded sewing** (`s3_chirality_sewing_area.py:259-367`). The doubled corner uses the Gram
G_TL(n_L) (x) G_TL(n_R) on link states, with n_L, n_R <= 8, at loop value delta = [2]_q of each design.

- The graded tensor-product sign (-1)^(tri(n_L) + tri(n_R)) cancels the Fermi-loop sign in every sector. Lean
  proves this as `koszul_eq_fermi_loop` and `graded_sign_cancels`.
- It gives 0 negative-norm states in all 80 sectors and in every mixed graviton + fermion sector
  (n_L, n_R <= 6), which uses Jones-Wenzl P_4.
- The graded chains have minimum relative eigenvalue -5.8e-17.
- The full-word Koszul sign differs from the graded one by (-1)^(n_L n_R) (`fullword_cross_sign`,
  `cross_odd_iff`). It produces 484 ghosts per area, exactly the sectors where both n_L and n_R are odd.
- The naive Fermi-loop form produces 1012 ghosts per area.
- The mixed sectors give 48 ghosts (full-word) and 102 (naive).

Lean recomputes 1012, 484 and 0 by `decide` from the Catalan dimensions 1, 1, 1, 2, 2, 5, 5, 14, 14
(`lean/Wave44Lorentz3D.lean:577-651`).

**Area law.** The entropy is S_tot = 2 log(singlet paths) + 48 N_cell log 2 - log 2 + log 100. At the top pair of
rungs, alpha_loc = 0.995653, within 0.0044 of 1. Exact path-concatenation gluing agrees to 8.0e-11 nats. The
result is the same in every design to the printed precision from A = 256 upward. At A = 128 the level-k
truncation of 3D-A removes paths worth 9.8e-6 nats of S_tot. Those paths have relative weight of order
exp(-2 k^2/N_cell), so the difference vanishes at larger areas.

The local exponent oscillates at small A, from 0.875 at A = 512 to 1.044 at A = 1024. This comes from the inherited
cell count N_cell = 2 floor((floor(sqrt A) + 1)^2/2), which rounds sqrt(A) at odd powers of 2. The top three local
exponents lie within 0.007 of 1.

![Sewing and area](figures/fig3_sewing_area.png)

## Theorem A in 3+1D

Theorem A needs Hermitian X, Y and L and a boost-stationary state. On the Hopf modules K_a is not Hermitian in any
positive inner product, as the Unitarity section shows. Theorem A is therefore evaluated on the six-generator
Hermitian q-Gel'fand-Naimark comparison model of W42-INV2: graviton k0 = 2, Weyl fermion k0 = 1/2, and their
primitive two-particle products, all in the standard vector convention (`common.py:458-532`).

The instances cover every boost direction a in {x, y, z} and every transverse rotation b != a:

- Y = eps_bac K_c, so that [L_b, K_a] = i Y exactly.
- D = [K_a, Y] + i L_b.
- rho_a = exp(-2 pi K_a)/Z.

The identity Tr(rho L D) = i(Tr rho Y^2 + Tr rho L^2) gives ||D||_rho >= ||L||_rho. It holds to 1.5e-15 in all 144
instances (`s4_theorem_a_3d.py:27-58`). The minimum ratio ||D||/||L|| is 1.0305.

The six (a, b) instances agree to a relative spread of 5.2e-15 because of rotation covariance. Stationarity is
3.1e-16 and the KMS residual at beta = 2 pi is 6.1e-17. On single particles, the transverse sum
Tr rho (L^2 - L_a^2) exceeds the floor k0 by at least 11.

Lean proves the abstract identity `theorem_A` (`lean/Wave44Lorentz3D.lean:448-477`) and its six 3+1D instances
`theorem_A_zx` through `theorem_A_yz`, using the exact vector relations of `VectorOps`
(`lean/Wave44Lorentz3D.lean:479-538`). It also proves the transverse floor j(j+1) - m^2 >= j
(`transverse_floor`, `lean/Wave44Lorentz3D.lean:566-575`).

Boost-stationary KMS states therefore carry O(1) defects in every boost direction. At p = 32, in the
Bisognano-Wichmann state, ||D|| = 11.75 against ||L|| = 11.40 for the graviton and 11.76 against 11.40 for the
Weyl fermion.

![Theorem A](figures/fig4_theorem_a.png)

## Honest Open Limits

1. **Finite models only.** Every statement concerns finite-dimensional modules at finite p, finite corners and
   finite sewing chains. Nothing here shows four-dimensional quantum-gravitational consistency. The Paper I and
   Paper II regulators are not identified with each other or with the level k, and no paper folder was read or
   edited.
2. **The no-go is about finite-dimensional modules with the Lorentz star.** Unitary representations of the
   quantum Lorentz group exist in the infinite-dimensional (principal-series-type) harmonic analysis of
   Podles-Woronowicz and Buffenoir-Roche. They are not modeled here and do not fit the truncated sector at
   finite p. A constructive 3+1D route would have to replace the truncated sector by such representations.
3. **Theorem A runs on a comparison model.** The q-GN model is Hermitian but is not a module of the Hopf
   algebra. On the Hopf modules the trace form is the only version available, and there it gives the no-go of the
   Unitarity section.
4. **The IR bound uses K_z on weight vectors only.** It already rules out IR unitarity. Lower bounds for the other
   boost components are not computed.
5. **Margins are certified lower bounds of a maximum.** They come from SLSQP with fixed starts. Lorentz-star
   margins are computed at three rungs (one for 3D-B1); compact-star margins at every rung. The no-go does not
   rest on the margins: the structural isotropy certificate holds at every rung and is proved in Lean.
6. **The two-particle Theorem A ladder stops at p in {7, 8}.** Dense complex eigh of dimension 3240 failed inside
   LAPACK, as recorded in the T0 rows of `decisions.tsv`.
7. **The chain test cannot see the naive convention.** On the frozen chain sectors (4,4), (4,5) and (5,5) the
   naive Fermi-loop sign is +1, because floor(n_L/2) + floor(n_R/2) is even there. Those chains therefore separate
   only the full-word convention, whose (5,5) chain is negative definite. The sector Grams separate both.
8. **The area exponent comes from a model entropy.** It counts singlet paths plus free fermion modes with the
   inherited cell count. Only the top pair of rungs is gated, and the small-A oscillation is explained above.
9. **The Lean core proves algebraic skeletons:**
   - relations in an abstract ring with central I, I^2 = -1
   - weight-level statements over Rat
   - exact finite counts by `decide` (with `decide +kernel` for the larger ones)

   The floating-point matrices are not verified in Lean. Facts about pi, Hilbert spaces or Cauchy-Schwarz enter as
   hypotheses. Hopf closure, coassociativity and QYBE rest on standard results and on numerical checks on the
   declared modules, not on a Lean proof.
10. **Chirality is representation-theoretic.** The absence of mirror components is a statement about the Gamma_B
    grading of products of left-handed modules. The INV-1 mirror sector, gauge dynamics and anomaly inflow are
    not modeled. From INV-1, only the charge table is used.
11. **3D-B1 is not gating.** It is recorded next to 3D-B, and its flags come from the same frozen functions.
12. **Sewing uses link modules with zero or one through-line.** The link states carry n mod 2 through-lines, as
    in W43-FUSION-B. Channels with two or more through-lines, such as a spin-one outgoing channel of g f f, are
    not tested, and the ghost counts above say nothing about them.

## Verification

| check | result |
| --- | --- |
| `python3 -m pytest -W error -p no:cacheprovider -q` | 60 passed, 0 skipped, 0 failed (gate 18, physics 21, Lean 4, hygiene 17) |
| Lean 4.36.0 (pure Init, `-j1`) | 81 theorems, 0 errors, 0 warnings, 0 sorry, no `native_decide`, no axiom declarations |
| `#print axioms` | only `propext`, `Classical.choice` and `Quot.sound`: 37 theorems use all three, 23 only `propext` and `Quot.sound`, 21 none |
| mutation kills (`lean_verify.py`) | 39 of 39 mutants rejected |
| `python3 reproduce.py --check` | CHECK PASSED: results, decisions, figures and verdict rebuild byte for byte; Task-0 freeze intact; no quarantined ancestor; mirror identical |
| frozen files | byte-identical to `git show b010ac5132db8516928dff36324feb5bd962b2b6:<lane>/<file>` (`freeze_record.json`) |
| quarantined commits | none is an ancestor of HEAD |
| figures | ArialMT and Arial-BoldMT only, 300 dpi PNG plus PDF, no metadata; every PNG inspected |
| JSON | strict RFC 8259 (no NaN or Infinity); results carry no timings |

The decision log `decisions.tsv` holds the 7 frozen T0 rows followed by 13 stage rows in pipeline order (S0 to
S4, then L and S5), 20 rows in all, with no duplicates. Prior lanes were read read-only; `sources.json` lists the
files used and their SHA-256 digests.

## Reproduction

```
python3 reproduce.py            # results/, figures/, decisions.tsv stage rows
python3 reproduce.py --check    # byte-for-byte rebuild in a temporary directory, freeze, ancestry, mirror
python3 -m pytest -W error -p no:cacheprovider -q
```

Everything runs on a local CPU, single-threaded, with no GPU and \$0 remote spend. The stages, in order, are:

1. `s0_baseline.py`
2. `s1_hopf_comm15.py`
3. `s2_unitarity.py`
4. `s3_chirality_sewing_area.py`
5. `s4_theorem_a_3d.py`
6. `lean_verify.py`
7. `s5_summary.py`
8. `make_figures.py`

The artifacts mirror `artifacts/wave44-lorentz3d-uq-so31-chiral-matter-2026-12-08/` is byte-identical to this
folder.
