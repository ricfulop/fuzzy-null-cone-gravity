# W45-PRINCIPAL3D report: unitary truncated principal-series 3+1D U_q(so(3,1)) with outgoing-sign Koszul chiral matter

Branch `research/wave45-principal3d-unitary-uq-so31-2026-12-08`. Baseline
`3241bf0a5cd758179e5495d98673a57e67ecb6e3`. Task-0 freeze `3f5afd8bdb97e983d88049e231b46af256c01503`. The
freeze holds `design_gate.json`, `verdict.py` and `test_gate.py` (20 synthetic reducer tests), all committed
before any production sweep.

## Verdict

**PRINCIPAL3D_UNITARY_BREAKTHROUGH**, the preregistered expected label. All eight preregistered predictions
hold (`results/verdict.json`).

The frozen reducer (`verdict.py:204-304`) sets COMMON, LEAN_OK, CORE_A, CONTROL_B, UV_EDGE_B and NOGO_CERT.
It also sets every component flag of design A:
- SINGLE_UNITARY, TWO_UNITARY;
- COMM15_SINGLE, COMM15_TWO;
- HOPF, DEFORMED, CHIRAL, SEW, AREA, THEOREM_A.

Two flags are false, and both are expected:
- **HERM_EXACT_ZERO_A.** Design A is Hermitian to rounding (at most 1.4e-14), not to exactly 0.0.
- **DEFORMED_B.** Design B is the undeformed q = 1 control.

The label rule (`design_gate.json:195-201`) is: LEAN_OK and CORE_A and CONTROL_B give the breakthrough label.

**The escape.** W44-LORENTZ3D proved that a finite (j_A, j_B) module with a weight basis carries no
Lorentz-star-invariant positive-definite form. As a result its IR boost Hermiticity defect has the p-independent
floor 2 max |a - b|, which is 1, 4, 5 and 8 on f, g, g (x) f and g (x) g. Stage S0 recomputes those floors and
matches the committed W44 series exactly (max deviation 0.0).

This lane leaves finite modules behind. It compresses the unitary Gel'fand-Naimark principal series of so(3,1),
which is infinite-dimensional, to the K-types j <= J_max. A compression of Hermitian generators is Hermitian at
every cutoff (Lean `compression_hermitian`, `lean/Wave45Principal3D.lean:405-409`). Under the Curtright-Zachos
map at real q, the Lorentz star E_A^dagger = F_B survives (`cz_star`, `lean/Wave45Principal3D.lean:428-433`). The
IR boost Hermiticity defect falls accordingly:

| | IR boost Hermiticity defect |
| --- | --- |
| W44 (two gravitons) | 8 |
| P3D-A | at most 7.1e-16 at every rung |
| P3D-B | exactly 0.0 |

**Scope.** The label describes the declared finite truncations of infinite-dimensional principal-series
representations. These truncations have exact or rounding-level Hermiticity at every cutoff, and their IR
commutator and Hopf defects decay. The label is not a claim of four-dimensional quantum-gravitational
consistency (`design_gate.json:213-221`). The Paper I and Paper II regulators are not identified with each other
or with any level k, and no paper folder was read or edited.

## Quantitative table

Ladder: A = 2^7 ... 2^16 Planck units, p = floor(A/4) + 2 = 34 ... 16386, N(A) = floor(log2 A) - 2 = 5 ... 14
shells. Unless a row says otherwise, values are at the top rung (A = 65536) or the worst rung, as stated.

| quantity | P3D-A (q = exp(-pi/p), Curtright-Zachos, Drinfeld-Jimbo) | P3D-B (q = 1 control) | W44 finite modules |
| --- | --- | --- | --- |
| IR boost Hermiticity, single / two particles (all rungs) | <= 5.3e-16 / <= 7.1e-16 | 0.0 / 0.0 | floor 1, 4, 5, 8 |
| Hermiticity, single (full truncation) / two (IR norm and full-space bound), all rungs | <= 1.2e-15 / <= 1.4e-14 | 0.0 / 0.0 | no positive invariant form |
| spectral lower bound 2 max abs(Im) of the K_z spectrum (all rungs) | <= 1.1e-14 | <= 1.1e-14 | 8 (g x g) |
| worst IR commutator defect, single (A = 128 to 65536) | 8.49e-2 to 3.65e-7, slope -1.9992 | 3.3e-15 | |
| worst IR commutator defect, two (A = 128 to 65536) | 2.72e-1 to 1.16e-6, slope -1.9992 | 3.2e-15 | |
| eleven undeformed pairs on IR, single (top four rungs) | <= 6.6e-14 | 3.3e-15 (all 15 pairs) | |
| deformed pairs minus closed forms, single (top four rungs) | <= 4.7e-16 | <= 9.5e-17 | |
| relative deviation from the (pi/p)^2 cubic law, single / two | 3.2e-8 / 5.4e-8 | 0 | |
| UV-edge norm of [K_x, K_y] + i L_z (J = 7 to 16) | | 28.4375 to 138.66, law residual 5.3e-16 | |
| Hopf closure / R factor tests / QYBE on IR (top rung) | 5.6e-14 / 1.3e-15 / 6.3e-16 | 2.8e-15 / 1.2e-15 / 5.1e-16 | |
| Lorentz star compatibility of Delta (all rungs) | <= 7.0e-15 | 0.0 | |
| coassociativity | <= 1.8e-14 | 0.0 | |
| non-cocommutativity on g x g IR (times p) | 1.67e-3 (27.36 to 27.42 on all rungs) | 0.0 | |
| chirality Casimir gap, f versus fbar | 0.99609 at p = 34; 1 - gap = 4.52/p^2 | 1.0 exactly | |
| Casimir centrality on Delta(ff), Delta(gf) (16-shell factors) | <= 1.3e-13 | <= 4.8e-15 | |
| Weyl intertwiner f to fbar (rho = 1) / control (rho = 0) | 0 / 1 at every rung | 0 / 1 | |
| outgoing-sign ghosts: 48 f^n sectors, 26 non-empty mixed, 255 doubled corners | 0 | 0 | |
| charged gff norm (rank 1, outgoing sign) | [5]_q/[3]_q: 1.70468 (p = 34) to 1.6666668 | 5/3 | |
| relative error of the charged norm | <= 1.5e-15 | 0.0 | |
| local area exponent alpha (top) | 0.995649 | 0.995649 | |
| Theorem A identity residual (360 instances) | <= 1.3e-15 | <= 1.7e-15 | |
| min ||D||_rho / ||L_b||_rho | 1.894 | 1.894 | |
| spread across the six (a, b) directions | 0.381 (not gated) | <= 9.8e-15 | |
| Lean: theorems / mutations killed | 124 / 73 of 73 (shared certificate) | | |

## P3D-A versus P3D-B

Both designs start from the same compressed principal series (`common.py:170-238`). The representation data are:
- the graviton g = (k0 = 2, rho = 1);
- the left-handed Weyl fermion f = (1/2, 1);
- its mirror fbar = (-1/2, 1);
- the controls (+-1/2, 0).

The construction has four ingredients:
- **Shells.** Each truncation keeps j = |k0| ... |k0| + N, where N = N(A) is the physical cutoff.
- **Rotations.** L_i are the spin-j matrices.
- **Boosts.** K_z and K_+ carry the Gel'fand-Naimark coefficients A_j = -k0 rho/(j(j+1)) and
  |C_j|^2 = (j^2 - k0^2)(j^2 + rho^2)/(j^2 (4 j^2 - 1)).
- **Adjoints.** The adjoints of the upper entries are assembled explicitly, so each generator is Hermitian
  bit for bit.

Stage S0 checks the construction (`s0_baseline.py:129-184`, `results/s0_baseline.json`):
- **P3D-B.** The lower K_z entries and K_- are compared with their formula values. C2 = L.K = k0 rho is checked
  on the whole truncation, and C1 = L^2 - K^2 = k0^2 - rho^2 - 1 below the top shell.
- **P3D-A.** The U_q(sl2) relations and the A-B commutation are checked on IR states at 16 shells, together
  with the star and the q-Casimir F_A E_A + [A_z]_q [A_z + 1]_q = [j_A]_q [j_A + 1]_q.

The worst construction-validity residual is 4.9e-14.

**P3D-B (q = 1)** is the exact control.
- **Coproduct and R-matrix.** The coproduct is primitive and R = 1.
- **Hermiticity.** Every Hermiticity defect is exactly 0.0, single-particle and two-particle, full space and IR.
- **IR commutators.** All 15 commutators are exact on IR states (3.3e-15). Compression commutes with L, and K moves
  j by at most one, so only the top shell leaks (Lean `compression_commutator` and `edge_confinement`,
  `lean/Wave45Principal3D.lean:411-426`).
- **UV edge.** On the top shell the leak is real and follows a closed form, derived below. P3D-B therefore
  isolates exact Hermiticity from the UV-edge commutator defect, as the control was meant to.

**P3D-A (q = exp(-pi/p))** applies the Curtright-Zachos map factorwise (`common.py:253-302`):
- **Map.** E_A = A_+ phi_A(A_z) and F_A = phi_A(A_z) A_-, and likewise for B. Here
  phi_A(x)^2 = [j_A - x]_q [j_A + x + 1]_q / ((j_A - x)(j_A + x + 1)) and j_A = (k0 + i rho - 1)/2.
- **Normal operators.** A_z and B_z stay undeformed. They are normal and are diagonalized by the eigenvectors of
  K_z inside each L_z sector.
- **Star.** At real q the Taylor coefficients of phi are real, so phi_A(A_z)^dagger = phi_B(B_z) and
  E_A^dagger = F_B to 2.1e-15 (live test at p = 34, 16 shells).
- **Undeformed boost.** K_z = -i(A_z - B_z) stays the classical compressed boost, so its IR Hermiticity defect is
  rounding.
- **Coproduct and R-matrix.** The Drinfeld-Jimbo coproduct is Delta(Y) = Y (x) q^(X_z) + q^(-X_z) (x) Y. The
  R-matrix is R = R_A (R_B)_21^(-1) (`common.py:529-550`, `common.py:612-639`).

**The |q| = 1 variant A1** is recorded but never gated (`s1_unitarity_comm15.py:205-217`). It keeps the
single-particle star exact (5.7e-16). The coproduct, however, is star-anti-compatible: the star exchanges
q^(A_z) with q^(-B_z) (Lean `coproduct_star_unit_circle`, `lean/Wave45Principal3D.lean:522-528`). As a result,
the two-particle IR Hermiticity defect is 0.574, 0.295, ..., 1.19e-3, with slope -0.9996, which is O(1/p). By
contrast, at real q the star maps q^(A_z) to q^(B_z) and Delta(E_A)^dagger = Delta(F_B) (Lean
`coproduct_star_real`, `lean/Wave45Principal3D.lean:515-520`). This is why design A sits at real q.

## The 15 commutators

For each pair (X, Y) of the six generators, D_XY = [X, Y] minus its classical right-hand side (target
`common.py:337-352`), measured on IR columns (`s1_unitarity_comm15.py:45-155`).

**P3D-B.** Every pair is exact on IR to 3.3e-15 (single particle) and 3.2e-15 (two particles).

On the top shell, [K_x, K_y] + i L_z = i (2J + 3) |C_(J+1)|^2 L_z P_top. Two exact polynomial identities give it:
- (J + m + 1)(J + m + 2) - (J - m + 1)(J - m + 2) = 2m(2J + 3), which is Lean `edge_law_z`,
  `lean/Wave45Principal3D.lean:437-441`;
- (J + m + 2) + (J + 1 - m) = 2J + 3.

The resulting edge norm is J (2J + 3) |C_(J+1)|^2 for the graviton. It equals 28.4375, 36.683, 45.928, 56.175,
67.421, 79.669, 92.916, 107.16, 122.41 and 138.66 at J = 7 ... 16. These are exactly the rational numbers that Lean
checks in `edge_rung_values` and `edge_rungs_increasing` (`lean/Wave45Principal3D.lean:487-492`). They grow like
J^2/2, and the measured edge-law residual is 5.3e-16 (`s1_unitarity_comm15.py:173-199`).

**P3D-A, the eleven undeformed pairs.** These are the pairs other than [L_x, L_y], [K_x, K_y], [L_x, K_y] and
[L_y, K_x]. On IR states they are exact up to leakage from the cutoff. The leakage is visible at small A:
2.9e-4 at A = 128, 4.7e-6 at A = 256, 5.4e-10 at A = 512 and 5.9e-13 at A = 1024. It stays at or below 6.6e-14
from A = 2048 on. The gate reads the top four rungs.

**P3D-A, the four deformed pairs.** These equal their functional-calculus closed forms i(dA + dB), -i(dA + dB),
dA - dB and -(dA - dB), with dX = ([2 X_z]_q - 2 X_z)/2 (`common.py:366-368`). The match holds to 4.7e-16 on the
top rungs. Their size follows the leading law [n]_q = n + eps (n^3 - n)/6 with eps = q + 1/q - 2 = (pi/p)^2 + ...
(Lean `qn_first_order` with eps^2 = 0, `lean/Wave45Principal3D.lean:91-103`). The resulting operators are:
- (pi/p)^2 (L_z^3 - 3 K_z^2 L_z - L_z)/6 for [L_x, L_y] and [K_x, K_y];
- (pi/p)^2 (3 K_z L_z^2 - K_z^3 - K_z)/6 for the mixed pairs.

Lean proves these as `cubic_law_sum` and `cubic_law_diff`, together with the undeformed K_z
(`boost_z_undeformed`), at `lean/Wave45Principal3D.lean:105-121`.

At the top rung the worst deformed IR norm deviates from this law by 3.2e-8 (single particle) and 5.4e-8 (two
particles). The worst defect therefore falls as p^-2. It goes from 8.49e-2 to 3.65e-7 (single particle) and from
0.272 to 1.16e-6 (two particles), with log-log slope -1.9992 over the top four rungs. The frozen ZERO_OR_DECAYS
rule asks for a slope <= -0.99 and for top-rung values <= 1e-3.

![15 commutators](figures/fig2_comm15_scaling.png)

Figure 2 (`figures/fig2_comm15_scaling.pdf`).
- **(a)** The worst IR commutator defect of P3D-A falls with slope -1.9992 on one and two particles. P3D-B and
  P3D-A's eleven undeformed pairs sit at rounding level on the top rungs.
- **(b)** The relative deviation of the worst deformed pair from the leading (pi/p)^2 cubic law falls like p^-2
  (slopes -1.85 to -2.12 on f, g, g x f and g x g), from about 1e-2 at A = 128 to 3e-8 to 5e-8 at the top. This
  is the size expected of the next order, (pi/p)^4, relative to the leading term.

## Unitarity

![Unitarity and UV edge](figures/fig1_unitarity_uv_edge.png)

Figure 1 (`figures/fig1_unitarity_uv_edge.pdf`).
- **(a)** IR boost Hermiticity of P3D-A on one and two particles stays at rounding level, 3.4e-16 to 7.1e-16, on
  all ten rungs. The two-particle Drinfeld-Jimbo generators stay within 1.4e-14 of Hermitian; that metric is the
  IR defect together with a full-space bound built from the single-particle star residuals. The W44
  finite-module floor of 8 and the |q| = 1 diagnostic (slope -1) are drawn for comparison. P3D-B is exactly 0.0
  and cannot appear on the log axis.
- **(b)** The P3D-B UV-edge defect follows J (2J + 3) |C_(J+1)|^2 exactly and grows like J^2/2. P3D-A's worst
  full-truncation defect has the same size: 28.98 against 28.44 at A = 128, and equal to five digits
  (138.66) at the top.

The P3D-B defects are exactly 0.0 because every generator is a compression of a Hermitian operator. This is a
property of the construction, not a dynamical result.

The P3D-A defects are rounding errors of the eigendecomposition-based functional calculus. The single-particle
Hermiticity defect on the full truncation is at most 1.2e-15. The spectral lower bound, 2 max |Im lambda| over the
eigenvalues of K_z on f, g, g (x) f and g (x) g, is the W44 bound for every positive inner product. It is at
most 1.1e-14 for both designs, against 8 in W44.

The two-particle Hermiticity test covers g (x) g, g (x) f and f (x) f at the two-particle cap
N2 = min(N(A), 10). It uses the Kronecker-term operators of `common.py:387-591`.

## Hopf layer

![Hopf layer](figures/fig3_hopf_layer.png)

Figure 3 (`figures/fig3_hopf_layer.pdf`).
- **(a)** For P3D-A, the residuals on IR states fall to rounding level:
  - Hopf closure (the 15 defining relations on Delta images) by A = 1024;
  - QYBE by A = 2048;
  - the R-matrix factor tests by A = 16384.

  Lorentz star compatibility holds at every rung.
- **(b)** Delta - Delta^op on g x g IR states is O(1/p), so the coproduct is genuinely non-cocommutative. The dense
  R^dagger R - 1 is a diagnostic: it reaches 4.0e-15 on IR states at the top rung, but it is not small at
  p = 34.

**Closure** (`s2_hopf.py:43-79`). The 15 relations of U_q(sl2)_A (x) U_q(sl2)_B are checked on the Delta images
for g (x) g, g (x) f and f (x) f. The residual is 8.9e-5 at A = 128, 4.9e-8 at A = 256 and 1.2e-10 at A = 512, then at most
5.6e-14 from A = 1024.

**R-matrix** (`s2_hopf.py:118-146`). The factorwise intertwining tests run on g (x) g and g (x) f without matrix
inverses. They give 3.7e-2 at A = 128 and fall by a factor approaching 64 per doubling of A (about p^-6). They
reach 6.1e-11 at A = 4096 and rounding (1.5e-14) at A = 16384, ending at 1.3e-15 at the top.

**QYBE** (`s2_hopf.py:149-172`). Tested on f x f x f, it gives 6.1e-5 at A = 128 and 6.3e-16 at the top.

**Coassociativity** (`s2_hopf.py:85-112`) is at most 1.8e-14 on f x f x f and g x f x f.

**Star compatibility.** ||Delta(X)^dagger - Delta(X^*)|| is at most 7.0e-15 on the full two-particle spaces
g (x) g and g (x) f at every rung. Here X^* is the Lorentz star image of X.

**Non-cocommutativity** is 1.67e-3 at the top rung. Multiplied by p it stays between 27.358 and 27.423 on all ten
rungs.

**P3D-B.** The coproduct is primitive and cocommutative, and R = 1. Closure is 2.8e-15 and the other tests are at
rounding.

## Chirality, sewing and area

![Chirality, sewing, area and Theorem A](figures/fig4_chirality_sewing_area_theorem_a.png)

Figure 4 (`figures/fig4_chirality_sewing_area_theorem_a.pdf`).
- **(a)** Ghost fraction per number of Fermi strands n at the top rung:
  - Under the inherited sign rev(n), a sector is negative definite exactly when t mod 4 is 2 or 3: 923 of the 1911
    link states.
  - Under the outgoing sign rev(n) rev(t) there are no ghosts.
- **(b)** The charged gff norm under the outgoing sign is [5]_q/[3]_q for P3D-A and 5/3 for P3D-B.
- **(c)** The local area exponent alpha reaches 0.995649 at A = 65536.
- **(d)** Theorem A: ||D||_rho >= ||L_b||_rho in all 720 instances, 360 for each design.

### Chirality

The work is done in `s3_chirality_sewing_area.py:39-163`.

**The chirality Casimir.**
- **Formula.** The per-particle Casimir -i(F_A E_A + [a]_q[a + 1]_q - (F_B E_B + [b]_q[b + 1]_q)) equals
  2 Im([j_A]_q [j_A + 1]_q). This is k0 rho for B, giving +-0.5 for f and fbar. For A at p = 34 it gives
  +-0.49805.
- **Agreement.** The formula agrees with the matrix to 3.1e-15. The Casimir is a scalar on IR states to 2.8e-14.
- **Gap.** The gap between f and fbar is exactly rho = 1 for B (Lean `casimir_gap`). For A it is 0.99609 at p = 34,
  with 1 - gap = 4.52/p^2 at every rung.
- **Lean.** `casimir_separates` (`lean/Wave45Principal3D.lean:933-942`) shows that the Casimir separates +k0 from
  -k0 only when rho != 0.

**Intertwiners.** On the first three K-types, a solve of all six intertwining equations gives:
- dimension 0 for f to fbar at rho = 1;
- dimension 1 for the rho = 0 control at every rung.

This control is the Gel'fand-Naimark equivalence (k0, rho) ~ (-k0, -rho), Lean `gn_equivalence`
(`lean/Wave45Principal3D.lean:948-953`). No mirror component appears.

**Centrality.** The Casimir commutes with Delta(E), Delta(F) and Delta(X_z) on Delta(ff) and Delta(gf) to 1.3e-13
(A) and 4.8e-15 (B). This is measured on 16-shell factors; see the open limits.

**Matter content.** The anomaly table covers the 48 left-handed Weyl components, three families of 16 including
nu^c. Each component carries a multiplicity, 6Y and 3(B - L). The table:
- cancels every abelian, mixed and non-abelian sum (`common.py:901-911`, `s3_chirality_sewing_area.py:112-128`);
- matches the W42-INV1 field charges (`sources.json`);
- matches the Lean `family` list. Lean proves eleven anomaly sums zero, 48 components and four doublets per family
  (`lean/Wave45Principal3D.lean:955-984`).

### Sewing with the outgoing Koszul sign

The work is done in `s3_chirality_sewing_area.py:173-305`, and the link-state code is at `common.py:682-818`.

**The sign identity.** The Fermi corner carries loop value -delta. The outgoing sign is
eps(n_f, t) = rev(n_f) rev(t) = (-1)^((n - t)/2). It satisfies eps(n, t) G(-delta) = S G(delta) S, with S the
diagonal loop-parity signs. The identity residual is exactly 0.0 (Lean `outgoing_sign_identity`,
`lean/Wave45Principal3D.lean:795-804`). Because G(delta) is positive definite for delta >= 2, the outgoing-sign
form is positive definite in every sector.

**Ghost counts at every rung, for both designs.** All of these have no outgoing-sign ghosts:
- the 48 f^n sectors with n <= 12, totalling 1911 link states;
- the 30 mixed (graviton, n_f, t) labels, of which 26 are non-empty, 124 states;
- the 255 doubled corners with n_L, n_R <= 6, 1848 states.

The minimum relative eigenvalue among the outgoing-sign f^n and mixed sectors is 1.5e-6 > 0. Lean
`outgoing_no_ghost_sector` (`lean/Wave45Principal3D.lean:852`) proves that the outgoing sign leaves no f^n sector
with n <= 12 negative definite.

**The inherited sign rev(n_f)** is kept as a diagnostic. It makes a sector negative definite exactly when
t mod 4 is 2 or 3:
- in the f^n sectors: 21 sectors, 923 states;
- in the doubled corners: 120 corners, 912 states;
- in the mixed sectors: 61 states.

The 21-sector list and the counts 923, 1911, 255/1848 and 120/912 are Lean literals (`inherited_sectors`,
`doubled_inherited_ghosts`, `lean/Wave45Principal3D.lean:845-870`), and `test_physics.py` compares them with the
JSON.

**Charged gff** (two Fermi strands with the graviton, two through-lines).
- **Result.** At every rung, for both designs, the sector has rank 1, 0 outgoing-sign ghosts and 1 inherited
  ghost.
- **Norm.**
  - The norm is v^T G v = (delta^4 - 3 delta^2 + 1)/(delta^2 - 1) = [5]_q/[3]_q.
  - With y = delta^2 - 4 this equals (y^2 + 5y + 5)/(y + 3), which is positive for y >= 0. Lean proves this as
    `charged_y_shift` and `charged_norm_pos` (`lean/Wave45Principal3D.lean:881-902`).
  - P3D-A: 1.70468 at p = 34, falling to 1.6666668 at p = 16386, with relative error at most 1.5e-15 against
    mpmath.
  - P3D-B: exactly 5/3 (Lean `charged_norm_q1`).
- **Audit reproduction.** S0 reproduces the W44 audit amendment at p in {7, 8, 9, 34} with zero mismatches.

### Area

The work is done in `s3_chirality_sewing_area.py:337-375`. The entropy is
S_tot = 2 log Catalan(N_cell/2) + (48 N_cell - 1) log 2 + log D_gg(A). The terms are:
- **N_cell** = 2 floor((floor(sqrt A) + 1)^2 / 2) punctures;
- **two chiral corner sectors**, which give the factor 2 on log Catalan;
- **one mode per Weyl species per cell**;
- **D_gg** = dim_g^2, the truncated two-graviton dimension, with dim_g = (N + 3)^2 - 4. This is 285 at the top
  (Lean `dimG_closed`, `dimG_top`).

Gluing across every split (halves, quarters, thirds and half-quarter) reproduces Catalan(N_cell/2) as an exact
integer at every rung (Lean `ballot_gluing` for 2m <= 24). The subdivision deviation is 0 nats.

The local exponent alpha = d log S / d log A runs 1.0007, 0.875, 1.043, 0.960, 0.997, 0.971, 1.007, 0.993,
0.99565. It reaches 0.995649 at the top rung, against the gate |alpha - 1| <= 0.01.

The area model does not depend on q, so both designs give the same values.

## Theorem A in three boost directions

The work is done in `s4_theorem_a.py:26-134` with `common.py:860-894`.

**The identity.** For each boost K_a and transverse rotation L_b (b != a), set Y = -i[L_b, K_a] and
D = [K_a, Y] + i L_b. For every state rho with [rho, K_a] = 0, Tr(rho L_b D) = i (Tr rho Y^2 + Tr rho L_b^2). By
Cauchy-Schwarz this gives ||D||_rho >= ||L_b||_rho. Lean proves the identity as `theorem_A`
(`lean/Wave45Principal3D.lean:632-662`), and all six (a, b) instances as `theorem_A_zx` ... `theorem_A_yz`
(`lean/Wave45Principal3D.lean:730-751`).

**Instances.** Each design has 360 instances:
- f and g on single-particle truncations, with the Bisognano-Wichmann state exp(-2 pi K_a)/Z and the trace state;
- g (x) g and g (x) f, with the Bisognano-Wichmann state;
- ten rungs and six (a, b) pairs.

**Results.**
- The identity residual is at most 1.3e-15 (A) and 1.7e-15 (B).
- The minimum ratio ||D||/||L_b|| is 1.894 for both designs.
- The KMS residual is at most 1.6e-16 and the stationarity residual at most 5.4e-16.
- The transverse sums exceed their floors by at least 21.9.

**Direction dependence.**
- For B, the six directions agree to 9.8e-15 and D lies entirely on the top shell: its weight there is 1.0 in
  every Bisognano-Wichmann state.
- For A, the top-shell weight is at least 0.943 and the direction spread reaches 0.381, on two particles at
  A = 128. That spread is not gated.

**Why the bound survives.** No finite truncation can make D vanish. Exact relations with Hermitian generators would
force tr(Y^2) = -tr(L^2), which positivity rules out (Lean `nogo_trace_finite` and `nogo_trace_positivity`,
`lean/Wave45Principal3D.lean:664-686`). The principal-series truncation does not remove D. It pushes D to the UV
edge, which is exactly where the Theorem A bound is paid.

## Honest Open Limits

1. **Finite truncations are not modules.**
   - The truncated spaces are compressions of infinite-dimensional representations.
   - Hermiticity is exact at every cutoff, but the algebra relations fail on the UV edge. That failure grows like
     J^2/2 for P3D-B: 28.4 at J = 7 and 138.7 at J = 16.
   - Lean `nogo_trace_finite` and `nogo_trace_positivity` show that no finite truncation can carry exact relations
     with Hermitian generators.
   - Nothing here constructs the infinite-dimensional q-deformed representation or settles its domain questions.
2. **Exact Hermiticity is a construction property.** P3D-B is Hermitian because compressions of Hermitian
   generators are Hermitian. P3D-A is Hermitian because the Curtright-Zachos map with real Taylor coefficients
   keeps E_A^dagger = F_B. Neither result is derived from dynamics.
3. **The Curtright-Zachos map is one choice.** It is a deformation of the principal series and is not the
   Podles-Woronowicz quantum Lorentz group. Other deformations, and equivalence to the Podles-Woronowicz
   representation theory, were not examined.
4. **The R-matrix is not unitary at small p.** The dense R^dagger R - 1 was evaluated on 4-shell truncations
   (`s2_hopf.py:175-202`):

   | A | p | full truncation | IR states |
   | --- | --- | --- | --- |
   | 128 | 34 | 190 | 2.8 |
   | 4096 | 1026 | 6.2e-3 | 4.2e-9 |
   | 65536 | 16386 | 2.4e-5 | 4.0e-15 |

   The gated R tests are the intertwining factor tests and QYBE, not unitarity.
5. **The low rungs carry real leakage.** At A = 128 the exact-pair defect is 2.9e-4, Hopf closure 8.9e-5 and the R
   factor tests 3.7e-2. Every gate reads the top four rungs, as frozen at Task-0. At these values the low rungs
   show convergence, not exactness.
6. **Centrality is gated on 16-shell factors.** The frozen metric fixes no truncation for this algebraic identity,
   and the lane evaluates it like the construction-validity checks.

   With the literal two-particle cap N2(A) instead, the residual falls with A:

   | A | residual |
   | --- | --- |
   | 128 | 8.1e-4 (would fail CHIRAL_A) |
   | 256 | 1.4e-7 |
   | 512 | 1.3e-9 |
   | 1024 and above | at most 6.3e-14 |

   The decision is recorded in `decisions.tsv` (S3).
7. **Metric definitions are bounds and maxima.**
   - Coassociativity is a triangle bound.
   - The two-particle closed-form check uses Kronecker norm bounds.
   - The asymptotic law metric is a per-pair maximum relative deviation.
   - Two-particle checks stop at N2 = min(N(A), 10) shells, R and QYBE at N_R = N_Q = min(N(A), 6), and the
     two-particle Theorem A ladder at min(N(A), 3).
8. **Theorem A direction dependence is unresolved.** P3D-A's direction spread of up to 0.381 is not gated. P3D-B's
   Bisognano-Wichmann states weight the UV edge completely, so its Theorem A instances measure a truncation
   artifact. That artifact is forced to exist by the trace no-go.
9. **The area law is a counting model.** Both designs share it unchanged: alpha = 0.9956, two chiral corners and
   one mode per Weyl species per cell. It is not a dynamical entropy computation.
10. **Matter is kinematic.**
    - The 48-component content is checked for anomaly cancellation and Weyl chirality only.
    - No interactions, masses or mixing are constructed.
    - All particles sit at rho = 1. That value is a modeling choice.
11. **Lean scope.** The certificate proves:
    - algebraic skeletons over abstract rings: the Lorentz relations from the A/B split, compression Hermiticity,
      star compatibility, the no-go chain and Theorem A;
    - exact identities, for example the edge law, the charged norm and the Koszul sign identity;
    - finite enumerations, for example sectors with n <= 12, doubled corners up to 6 per side, ballot gluing up to
      2m <= 24 and the ten edge rungs.

    It does not prove:
    - the analytic step eps = q + 1/q - 2 = (pi/p)^2 + O(p^-4), since pi is not in pure Init;
    - the first-order law, which it handles as algebra with eps^2 = 0;
    - any floating-point measurement.
12. **No exact big-integer library.** python-flint is not installed and was not used. Exact checks use Python
    integers, fractions, sympy and mpmath.
13. **No consistency claim.** This lane does not claim four-dimensional quantum-gravitational consistency. It
    does not equate the Paper I and Paper II regulators or identify either with a level k.

## Verification

- **pytest.** `python3 -m pytest -W error -p no:cacheprovider -q` passes 61 tests with 0 skipped:

  | file | tests |
  | --- | --- |
  | `test_gate.py` | 20 |
  | `test_physics.py` | 19 |
  | `test_lean.py` | 5 |
  | `test_hygiene.py` | 17 |

  The physics tests also recompute small cases live:
  - the principal-series compression and the central L.K;
  - the UV-edge law;
  - the Curtright-Zachos star, closed forms and cubic law at p = 34;
  - the Koszul identity and the inherited ghosts for n <= 8;
  - Theorem A in six directions;
  - the anomaly table against the Lean literals.
- **Lean 4.36.0, pure Init** (`lean/Wave45Principal3D.lean`, `results/lean_status.json`).
  - The file has 124 theorems, 0 sorry, 0 warnings, 0 imports and no axiom declarations or native_decide.
  - All 73 of 73 mutations are rejected (`lean_verify.py:24-201`).
  - The axioms used are at most propext, Classical.choice and Quot.sound, and 40 theorems use none.
  - The five no-go theorems are:
    - `nogo_weight_shift`;
    - `nogo_finite_module_floor`;
    - `nogo_unit_circle_star`;
    - `nogo_trace_finite`;
    - `nogo_trace_positivity`.
- **Reducer.**
  - `results/summary.json` is the exact reducer input, and `results/verdict.json` records its SHA-256.
  - `test_physics.py` re-applies the frozen reducer and gets the same label and flags.
- **Byte-for-byte rebuild.** `python3 reproduce.py --check` rebuilds results/, figures/ and decisions.tsv in a
  temporary directory, and they match byte for byte. It also checks:
  - the frozen files against `git show 3f5afd8b...`;
  - the ancestry baseline -> Task-0 -> HEAD;
  - that no quarantined commit is an ancestor;
  - the mirror.
- **Hygiene.**
  - Figures use Arial only, as PDF and 300-dpi PNG with no metadata.
  - JSON is strict and the results hold no timing fields.
  - No banned token appears, no host paths, and the decision log is canonical.
  - Every file:line reference in this report resolves.

## Reproduction

```
python3 reproduce.py            # about 45 minutes on one CPU thread
python3 reproduce.py --check
python3 -m pytest -W error -p no:cacheprovider -q
```

Stage order and decision rows: T0 (Task-0), S0 baselines and validity, S1 unitarity and 15 commutators, S2 Hopf,
S3 chirality, sewing and area, S4 Theorem A, L Lean, S5 summary and verdict (`decisions.tsv`). Figures are drawn
last (`make_figures.py`).
