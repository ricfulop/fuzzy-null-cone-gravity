# W43-FUSION-B report: multi-particle Hopf q-Lorentz upgrade of 2B with 48-Weyl chiral matter

Branch `research/wave43-fusion-b-multiparticle-qlorentz-chiral-matter-2026-12-07`, baseline
`41c9103d4139b2107d9999b92626c6f3e0ee792d`, Task-0 freeze `4de67bcbf5b4270e329fe3649d4c89f56d94ad34`
(thresholds, rules and the reducer were committed before any production sweep and are unchanged).

Scope. Every model here is finite. The genuine Hopf model deforms only the so(2,1) subalgebra
(L_z, K_x, K_y) that carries the commutator defect, not the full so(3,1), whose nontrivial unitary
representations are infinite dimensional. Nothing here claims four-dimensional quantum-gravitational
consistency. The Paper I and Paper II regulators are not identified with each other or with the level k
used here, and no paper folder was read or edited. Conventions: M_P = 1, k(A) = floor(A/4), p = k + 2,
q = exp(i pi/p), [x]_q = sin(pi x/p)/sin(pi/p); the secondary level k2 = floor(sqrt A) is diagnostic only.

## Verdict

**PARTIAL_HOPF_ONLY + OBSTRUCTED_EXACT_NOGO**, equal to the preregistered expected label
(`results/verdict.json:233-258`; reducer `verdict.py:141-213`).

| Flag | Value | Meaning |
| --- | --- | --- |
| COMMON | true | W42-INV2 closed forms (2.9e-15), construction validity (4.3e-14), W42-INV3 root (1.2e-11) |
| B1_HOPF_SCALING, B1_CLOSURE, B1_SEW_OK, B1_AREA_OK, B1_THEOREM_A_OK | all true | B1_PASS |
| B2_PASS | false | ghosts at every area rung |
| O1_B2_INTERLACING | true | exactly n_max ghost poles with negative residues and the sum rule, every rung |
| O2_B1_FULL_HOPF | true | the untruncated Hopf product has no positive invariant metric, every rung |
| O3_B2_ANGULAR | false | literal sum of squared moduli of q-Clebsch-Gordan coefficients is not 1 (diagnostic; no label uses it) |
| LEAN_OK, NOGO_EXACT | true, true | 35 theorems, 27/27 mutations killed |

In words:

1. **The multi-particle Hopf upgrade works on the states that were asked about.** The Drinfeld-Jimbo
   coproduct Delta(J_pm) = J_pm (x) q^(J_0) + q^(-J_0) (x) J_pm closes exactly on two-graviton and
   graviton + Weyl products (closure residual 6.1e-15, coassociativity 3.3e-15, R-matrix intertwining
   1.5e-15). Its commutator defect depends only on the total weight M:
   ||([K_x, K_y] + i L_z) psi|| = |M - [2M]_q/2| ~ M (4M^2 - 1) pi^2/(6 p^2). It falls as A^-2 at k = A/4
   (fitted slope -1.9992 on both gated series) and as A^-1 at k = floor(sqrt A) (slope -0.989).
2. **The price is a positivity obstruction.** At every area the untruncated two-graviton Hopf product
   contains a lowest-weight vector v at M* = floor(p/2) + 1 with Delta(J_-) Delta(J_+) v = [2M*]_q v and
   [2M*]_q < 0. Any invariant Hermitian form h then has h(J_+ v, J_+ v) = [2M*]_q h(v, v), so none is
   positive definite. Only the truncated physical sector (lowest weights M < p/2) is unitary.
3. **Braiding does not supply Fermi statistics.** The R-matrix exchange eigenvalues on the lowest-weight
   components are (-1)^n q^(+-(c(M) - c(kappa_1) - c(kappa_2))), c(x) = x(x - 1). They differ from the
   classical exchange sign by O(1/p). For two Weyl fermions the lowest channel gives q^(+-1/2), which
   tends to +1 and is never -1. The Fermi sign has to be a Z_2 (Koszul) grading. With that grading the
   sewing is ghost-free with the 48 chiral edge species present. With the naive pairing there are 625
   ghosts per area and 101 more in the graviton + fermion sector. This statistics obstruction is
   formalized in Lean.
4. **B2: no zero-pole bridge.** A finite level gives a finite discrete spectrum. In the W42-INV3 literal
   convention F = Pi - 1/s is then a rational Pick function, and D(s) = -s + s^2 Pi(s) has exactly n_max
   further real zeros, one in each gap below Lambda_q^2 = M_P^2/k. Each zero is a massive ghost pole of
   G = -1/D with negative residue: 16 at A = 128 rising to 8192 at A = 65536, and no complex pair,
   tachyon or hard singularity. The ghosts are weakly coupled. Their residues sum to 1/W - 1, which is
   -9.4e-7 at the top rung. W42-INV3's LEFT and UPPER boxes give winding 0 and do not see them.

## Quantitative table

Test B1 (genuine Hopf H, unbraided primitive U, W42-INV2 2B q-GN G). The defect is
||([K_x, K_y] + i L_z) psi|| on unit states. Slopes are least-squares fits in log A over the top four rungs.

| Quantity | A = 128 (p = 34) | A = 65536 (p = 16386) | Slope or criterion | Source |
| --- | --- | --- | --- | --- |
| H probe, two gravitons, M = 5 (gated) | 0.6756 | 3.0325e-6 | -1.9992; top <= 1e-3 | `results/summary.json:34-45` |
| H IR max, lowest pair M = 4 (gated) | 0.3493 | 1.5438e-6 | -1.9992; top <= 1e-3 | `results/summary.json:22-33` |
| H graviton + Weyl, M = 5/2 | 8.456e-2 | 3.6758e-7 | -1.9992 | `results/verdict.json:72-100` |
| closed-form ratio at the top (probe; graviton + Weyl) | | 0.99999982; 0.99999996 | defect x p^2/(82.5 pi^2); x p^2/(10 pi^2) | `results/verdict.json:70-71` |
| U primitive probe / IR | 0.1897 / 8.488e-2 | 8.2706e-7 / 3.6758e-7 | -1.9992; no closure | `results/verdict.json:72-100` |
| G 2B q-GN probe / IR | 0.2685 / 0.1353 | 1.1763e-6 / 5.8813e-7 | -1.9992; no closure | `results/verdict.json:72-100` |
| H probe / IR at k2 = floor(sqrt A) | 3.614 / 2.047 | 1.2224e-2 / 6.2246e-3 | -0.989 / -0.990 (diagnostic) | `results/verdict.json:72-100` |
| first action, ||Delta(K_a) psi - K_a^prim psi|| | 0.4359 | 9.195e-4 | -0.9996, O(1/p) | `results/verdict.json:72-100` |
| naive Hermiticity, ||(Delta K_x - h.c.) psi|| | 0.8662 | 1.839e-3 | -0.9996, O(1/p) | `results/verdict.json:72-100` |
| Hopf closure (p = 7..16), coassociativity, R-matrix | | 6.1e-15, 3.3e-15, 1.5e-15 | <= 1e-10 | `results/summary.json:8-9` |
| non-closure, U and G | | 2.41-2.77 (U), 2.51-2.91 (G) | [2 J_0]_q target | `results/verdict.json:64-68`, `results/verdict.json:101-102` |
| full-Hopf certificate | M* = 18, [2M*] = -1.9915 | M* = 8194, [2M*] = -1.99999996, N = 8191 > 8190 | all 10 rungs | `results/verdict.json:41-47` |
| physical sector, two gravitons | 13 modules, dim 195 | 8189 modules, dim 67,076,099 | Shapovalov norms positive | `results/verdict.json:56-63` |
| braiding p x abs(lambda - classical), p = 32 | | gg 24.49, ff 1.5706, gf monodromy 12.49 | tends to 8 pi, pi/2, 4 pi | `results/verdict.json:4-40` |
| graded fermion ghosts; graded chain min | 0; -1.1e-16 | 0; -1.1e-16 | 0; >= -1e-12 | `results/summary.json:47-53` |
| naive Fermi-loop ghosts (diagnostic) | 625 per area; 101 mixed | 625; 101 | n = 2, 3 mod 4 | `results/verdict.json:104-136` |
| Koszul identity residual; F-block orthogonality | | 0.0; 1.40e-11 | <= 1e-12; <= 1e-10 | `results/summary.json:47-53` |
| alpha_loc (total entropy with 48 edge species) | 1.0004 (first pair) | 0.99564 | abs(alpha - 1) <= 0.01 | `results/summary.json:3-6` |
| subdivision deviation | | 8.0e-11 nats; fermion graded 0, ungraded 2 log 2 | <= 1e-9 | `results/verdict.json:104-136` |
| Theorem A identity / stationarity / KMS (43 rungs) | | 1.96e-15 / 6.1e-16 / 7.8e-16 | <= 1e-9 / 1e-10 / 1e-10 | `results/summary.json:100-192` |
| min(||L||_rho - kappa_tot) on H; min(||D||_rho - ||L||_rho) | | 1.59; 0.208 | >= 0 | `results/verdict.json:137-149` |

Test B2. The gating q-lattice has levels t_n = 4 mu^2 [n]_q^2, n <= n_max = floor((p - 1)/2), and the top
level t_(n_max) = 1/k. The literal convention is D = -s + s^2 Pi and G = -1/D.

| Quantity | A = 128 | A = 65536 | Criterion | Source |
| --- | --- | --- | --- | --- |
| zeros of D besides s = 0 (ghost poles) | 16 | 8192 | 0 for B2_PASS; = n_max at every rung | `results/summary.json:195-224` |
| top level Lambda_q^2 = M_P^2/k | 3.125e-2 | 6.104e-5 | task map | `s4_b2_spectral.py:56-78` |
| largest ghost residue | -4.13e-6 | -3.46e-14 | all negative | `results/summary.json:210` |
| ghost residue sum versus 1/W - 1 | -4.813e-4 | -9.405e-7 | relative error <= 4.25e-11 | `results/verdict.json:198-199` |
| largest zero offset (t_n - z_n)/(t_n - t_(n-1)) | 4.8e-4 | 9.4e-7 | one zero inside every gap | `s4_b2_spectral.py:105-151` |
| min F on s < 0; max F above t_max | 0.032; -0.032 | 16.4; -16.4 | > 0 and < 0: no other real zero | `s4_b2_spectral.py:179-186` |
| upper-half-plane winding (A <= 2048) | 0 | (not run) | no complex pair | `results/verdict.json:212-218` |
| W42-INV3 LEFT / UPPER windings | 0 / 0 | 0 / 0 | blind to the real ghost window | `results/verdict.json:179-184` |
| IR log slope ratio | 0.684 | 0.9835 | abs(r - 1) <= 0.02 at the top only | `results/verdict.json:185-196` |
| spectral weight above t_max | 0 | 0 | 0 | `results/summary.json:224` |
| Weyl-only and B2Phi ghost counts | 16 | 8192 | equal to n_max | `s4_b2_spectral.py:319-323` |
| unitary convention W', task map | 4.8e-4 | 9.4e-7 | < 1: no tachyon | `results/verdict.json:200-211` |
| unitary convention W', horizon map mu = 1/R | 0.705 | 321.5 | > 1 from A = 256: tachyonic ghost | `results/verdict.json:166-178` |
| angular q-Clebsch-Gordan, naive / bilinear | 0.471 / 8.9e-16 (j = 5/2 x 5/2) | 1.78e-6 / 4.4e-16 | O3 gate 1e-12 (naive fails, p^2 x dev constant) | `results/summary.json:196` |

## Test B1

Constructions (all in `common.py`). Helicity modules D^+_kappa have weights kappa..p - kappa and
J_+|n> = sqrt([n + 1]_q [2 kappa + n]_q)|n + 1> (`common.py:86-101`). The coproducts are Hopf,
opposite Hopf and primitive (`common.py:108-125`), and the universal R-matrix is truncated at the root of
unity (`common.py:132-152`). The graviton has kappa = 2 with both helicity signs. The chiral Weyl fermion
has kappa = 1/2 and only D^+. The W42-INV2 q-GN generators are rebuilt in `common.py:268-322`.

Defects. The probe and IR states touch at most four basis vectors per operator step, so the H and U
defects are computed by exact sparse action in 40-digit arithmetic up to A = 65536, where the dense
dimension is 2.7e8 (`s1_b1_hopf.py:39-70`). They agree with the closed forms |M - [2M]_q/2| for H and
sum_i (m_i - [2 m_i]_q/2) for U to 1.2e-34 relative. The G defects reproduce the W42-INV2 closed forms on
small patches (`s1_b1_hopf.py:73-106`). The three models decay at the same rate on these states. Only H
closes: U and G do not reproduce [2 J_0]_q on two-particle states (`s1_b1_hopf.py:308-319`), so they are
not representations of a deformed algebra on the product. H is a different algebra acting on different
modules. It is not a coproduct for the W42-INV2 q-GN module, which is not a Hopf-algebra module.

Full-Hopf certificate (`s1_b1_hopf.py:123-137`, live witness `s1_b1_hopf.py:208-223`). The weight
multiplicities of D^+_2 (x) D^+_2 jump from N(M* - 1) to N(M*) = N(M* - 1) + 1 at M* = floor(p/2) + 1.
Rank-nullity then gives a nonzero lowest-weight vector there, and [2M*]_q < 0 because p < 2M* < 2p.
The weight window, the multiplicity jump and the sign argument are Lean theorems
(`lean/Wave43FusionB.lean:181-214`). The physical sector is the direct sum of D_M with
kappa_1 + kappa_2 <= M < p/2 (`s1_b1_hopf.py:140-156`). Its Shapovalov arguments stay in (0, p)
(`lean/Wave43FusionB.lean:218-223`), and the next factor contains [p]_q = 0.

Braiding (`s1_b1_hopf.py:226-274`). The flip composed with R acts on lowest-weight components with
eigenvalues (-1)^n q^(+-(c(M) - c(kappa_1) - c(kappa_2))), up to 1e-15 at p = 8..32. The deviation
from the classical exchange sign is O(1/p) = O(A^-1), one power of A slower than the defect. By the same
eigenvalue formula it is not small at A = 128 (p = 34): about 0.72 for the lowest two-graviton channel. The two-Weyl lowest channel
gives q^(+-1/2), with real part 0.9988 at p = 32. It equals -1 only if 1 = 2p(2m + 1), which is
impossible (`lean/Wave43FusionB.lean:273-274`). The braid group therefore carries anyonic phases but no
Fermi sign.

Sewing (`s2_b1_sewing_area.py:187-233`). The Temperley-Lieb link-state Grams on n = 2..14 points satisfy
G_naive(-delta) = (-1)^floor(n/2) S G_b(delta) S exactly (residual 0.0), with
S_aa = (-1)^(nested arcs + floor(d_a/2)) (`s2_b1_sewing_area.py:104-108`). The Koszul sign of
reversing n odd points is (-1)^(n(n-1)/2), which has the same parity as floor(n/2)
(`lean/Wave43FusionB.lean:139-150`). The graded pairing is therefore congruent to the bosonic one and
has no ghosts, while the naive pairing is negative definite exactly for n = 2, 3 mod 4. That gives
1 + 2 + 5 + 14 + 42 + 132 + 429 = 625 ghosts per area (`lean/Wave43FusionB.lean:171-173`). One spin-2
puncture (Jones-Wenzl P_4 on four strands) plus n_f fermion points keeps the same parity rule
(`lean/Wave43FusionB.lean:158-160`). The graded forms have 0 ghosts for n_f = 0..10 and the naive forms
have 101. Chains T_N = sym(G exp(-H_S)^N), N = 1..8, have minimum relative eigenvalue -1.1e-16 for the
graded form and -1.0 for the naive form.

Area (`s2_b1_sewing_area.py:391-437`). S_tot is log(singlet paths of N_cell spin-1/2 punctures)
+ 48 N_cell log 2 - log 2 + log dim(physical two-graviton sector). The local exponent between the top
two rungs is alpha_loc = 0.99564; with the corner term alone it is 0.99608. Path-concatenation gluing
agrees to 8.0e-11 nats, and exactly in integers for A <= 4096. Parity-graded gluing of the fermion
modes is exact, while ungraded gluing is off by up to 2 log 2.

## Theorem A

Theorem A states Tr(rho L D) = i(Tr(rho Y^2) + Tr(rho L^2)) whenever [rho, X] = 0. It is proved in Lean
for any ring with a central unit I (`lean/Wave43FusionB.lean:289-339`). Delta is an algebra
homomorphism, so it applies to Delta(J_0), Delta(K_x) and Delta(K_y) unchanged. With the helicity floor
(`lean/Wave43FusionB.lean:354-366`) it gives ||D||_rho >= ||L||_rho >= kappa_tot on lowest-weight
sectors. The numerics cover Bisognano-Wichmann states rho = exp(-2 pi X)/Z on 43 rungs
(`s3_b1_theorem_a.py:67-116`): the H physical sectors at p = 8..64, the U full products at p = 8..32
and the G q-GN products at p = 7, 8, 9. The two-graviton physical sector at p = 8 is empty and is
recorded as such. Identity residual <= 1.96e-15, stationarity <= 6.1e-16 and KMS residual <= 7.8e-16 on
every rung. The norms track p/2: at p = 64, ||D||_rho = 32.59 and ||L||_rho = 32.16 for two gravitons.

So the genuine coproduct is compatible with Theorem A and removes no KMS defect. The A^-2 decay holds
on fixed low-weight IR states. In a boost-stationary KMS state the defect stays at least the helicity
floor (4 for two gravitons, 5/2 for graviton + Weyl).

## Test B2

Model. The B2Q lattice in `s4_b2_spectral.py:56-78` has single-particle q-momenta P_n = mu [n]_q,
pair levels t_n = 4 P_n^2 up to n_max = floor((p - 1)/2), and weights
r_n = (kappa/pi)(t_n - t_(n-1)) = (kappa/pi) 4 mu^2 [2n - 1]_q. The telescoping form is a Lean theorem
(`lean/Wave43FusionB.lean:67-71`, `lean/Wave43FusionB.lean:232-237`). The top level is fixed at
Lambda_q^2 = M_P^2/k and kappa = 73/(480 pi). Pi_q(s) = sum r_n/(t_n - s) is finite and needs no
subtraction.

Exact obstruction. F = Pi_q - 1/s is a rational Pick function: its poles sit at 0 and the t_n with
positive weights. Between consecutive poles it decreases from +infinity to -infinity, so it has exactly
one zero in each gap (0, t_1), ..., (t_(n_max - 1), t_(n_max)). It is positive on s < 0, negative above
t_max, and has no non-real zeros. Each zero z is a pole of G = -1/(s^2 F) with residue -1/(z^2 F'(z)) < 0
(`lean/Wave43FusionB.lean:240-246`), and the residues sum to 1/W - 1 < 0 with W = 1 + sum r_n
(`lean/Wave43FusionB.lean:249-255`). The solver (`s4_b2_spectral.py:105-151`) works in the shifted
variable delta = t_n - z with closed-form differences 4 mu^2 [m - n]_q [m + n]_q, because near the top
the offset is far below the double-precision resolution of z. It certifies every zero by a sign change of
the defining equation at delta/2 and 2 delta. It finds 16, 32, ..., 8192 zeros, all with negative
residue, and the sum rule holds to 4.25e-11. The Weyl-only weights (144/292 of kappa) and the B2Phi form
factor give the same counts. So this is not a soft UV roll-off into the winding-0 class. The finite
discrete cutoff leaves n_max real massive ghosts, but no complex pair, no tachyon and no hard singularity.

Size of the effect. The ghosts sit just below the pair levels, offset by at most 9.4e-7 of the gap at the
top rung. Their total residue is 1/W - 1 = -9.4e-7 at A = 65536 and falls as A^-1, while their number
grows as A/8. The obstruction is exact but weakly coupled. W42-INV3's LEFT box [-128, -1] x [-4, 4] and
UPPER box [3, 11] x [3, 11] give winding 0 at every rung because the ghost window (0, 1/32] lies outside
both (`lean/Wave43FusionB.lean:265-267`). Above t_max, Pi_q ~ W'/(-s), so the q-lattice also removes
W42-INV3's matter-only Euclidean zero at x = 21.24.

IR log. Inside the band [100 t_1, t_max/100], the slope of Pi_q(-x) against log x divided by
-kappa/pi is 0.9835 at A = 65536. That passes the 2% criterion, but at A = 128 it is only 0.684
(`results/verdict.json:185-196`). The 73/30 running is kept only well below Lambda_q = 2 M_P/sqrt(A),
which is M_P/128 at the top rung.

Diagnostics. Continuum envelopes with a hard edge are pole-free in the literal convention (all windings
0), but their cut has Im Pi = kappa, the wrong Kallen-Lehmann sign stated by W42-INV3, and a logarithmic
branch point at t_max (`s4_b2_spectral.py:234-252`). In the Kallen-Lehmann-consistent convention
E = 1 - s Pi_u with Pi_u = -Pi, the finite spectrum has only positive-residue real poles iff W' < 1
(`s4_b2_spectral.py:200-223`). The task map has W' = 4.8e-4 down to 9.4e-7, with no tachyon. The horizon
map mu = 1/R has W' = 0.705 at A = 128 and 1.33 to 321.5 from A = 256 on, with a Euclidean tachyonic ghost
whose position falls from x* = 123.2 to 8.30 and whose residue goes from -4.31 to -1.15.

Angular q-truncation (`s4_b2_spectral.py:270-291`). At |q| = 1 the transpose, not the adjoint, maps
Delta(J_+) to Delta(J_-) (identity residual 0). The q-Clebsch-Gordan vectors are therefore orthonormal
for the invariant bilinear pairing (deviation <= 1.8e-15) but not for the Hermitian one. The literal
preregistered metric, the sum of squared moduli minus 1, is 0.471 at p = 34 for j = 5/2 x 5/2 and
1.78e-6 at the top rung, with p^2 x deviation constant. O3 is false as specified, and no label uses it.
In the bilinear normalization the channel weight is exactly 1. The angular truncation alone then leaves
the persistent floor kappa in place, as preregistered, so W42-INV3's theorem applies to it. That
consequence follows from the weight and was not computed separately.

## Lean core

`lean/Wave43FusionB.lean` is pure Init with no imports. It contains 35 theorems, 0 sorry, 0 warnings, no
axiom declarations and no native_decide. The only axioms are propext, Classical.choice and Quot.sound
(`results/lean_status.json:1-336`). All 27 targeted mutations fail to compile (`lean_verify.py:20-102`).
The core proves:

- the q-number identities over any commutative ring: Chebyshev product, lattice weights, closed-form
  level differences, the U_q(su(1,1)) module relation and Hopf weight closure;
- the Koszul / Fermi-loop parity and its mixed graviton version;
- the 625 count;
- the full-Hopf sign window and multiplicity jump;
- the B2 residue and sum-rule signs and the INV-3 box blindness;
- the braiding parity lemma;
- the trace identity and Theorem A;
- the helicity floor.

Facts about pi, sin and the numerical spectra enter only as rational hypotheses or as recorded numerics.

## Figures

![B1 defect scaling](figures/fig1_b1_hopf_defect_scaling.png)

Figure 1 (`figures/fig1_b1_hopf_defect_scaling.pdf`). (a) Two-particle defects at k = A/4 for H, U and G:
slopes -2.00, with the 1e-3 gate. (b) The secondary level and the O(1/p) Hopf diagnostics: slope -1.

![B1 sewing and area](figures/fig2_b1_sewing_area.png)

Figure 2 (`figures/fig2_b1_sewing_area.pdf`). (a) Naive Fermi-loop ghosts (625) against Koszul-graded
ghosts (0) per interface size. (b) Graviton + fermion Grams (101 against 0). (c) alpha_loc between
consecutive rungs, inside the 1% band at the top.

![Theorem A](figures/fig3_b1_theorem_a.png)

Figure 3 (`figures/fig3_b1_theorem_a.pdf`). (a) ||D||_rho >= ||L||_rho above the helicity floors on the
Hopf physical sectors. (b) Identity, stationarity and KMS residuals on all 43 rungs.

![B2 spectral](figures/fig4_b2_spectral.png)

Figure 4 (`figures/fig4_b2_spectral.pdf`). (a) IR log at the top rung. (b) One zero strictly inside every
gap at A = 128, 4096 and 65536. (c) Ghost count = n_max and the total ghost weight 1 - 1/W. (d) W' for
the task and horizon maps.

## Honest Open Limits

- **The so(2,1) Hopf algebra is not so(3,1).** H deforms only (L_z, K_x, K_y). K_z and the other
  rotations are not deformed, and no unitary finite model of the full Lorentz algebra exists.
- **Unitarity holds only after truncation.** The truncated physical sector is a quasi-Hopf (Mack-Schomerus)
  object. Coassociativity was checked only on the untruncated triple product; the associator on the
  truncated product was not computed.
- **The A^-2 decay is state-specific.** It holds for fixed low-weight probe and IR states. In
  Bisognano-Wichmann states the defect norm stays near p/2, as Theorem A requires. At the secondary
  level k = floor(sqrt A) the decay is A^-1, and the top value 1.2e-2 would fail the 1e-3 gate.
- **Exchange statistics are anyonic at finite level.** The O(1/p) braiding phases are large at the
  bottom rungs. Fermi statistics is imposed through the Koszul grading, not derived from the
  deformation.
- **The area law is a counting model.** The area term counts one mode per Weyl species per cell plus
  the corner singlet paths and the physical two-graviton sector. It has no dynamics. alpha_loc
  oscillates between 0.875 and 1.043 at the lower rungs, and only the top pair is gated.
- **The B2Q lattice is a modelling ansatz.** Its q-momenta P_n = mu [n]_q, its pair levels and the
  task map Lambda_q^2 = M_P^2/k are modelling choices for 48 chiral Weyl fermions on the 2B background.
  The ghost count does not depend on them: any finite positive discrete spectrum in the literal
  convention gives exactly one ghost per gap. A continuous softened cut can avoid the poles, but a
  finite-level spectrum is discrete, and the coarse-grained envelope keeps W42-INV3's wrong-sign cut.
- **The unitary-convention result is a different condition.** With the task map W' < 1, the KL
  convention has only positive-residue poles, but that is not W42-INV3's zero-pole condition. The
  horizon map fails it from A = 256 on.
- **O3 fails as preregistered.** The naive q-Clebsch-Gordan normalization fails at O(1/p^2); only the
  bilinear normalization is exact.
- **Most of the numerics are not formally certified.** The gap zeros are certified by floating-point
  sign changes, not interval arithmetic. The upper-half-plane winding was run only for A <= 2048. The
  dense pieces use double precision; only the H and U defects use 40 digits.
- **The Lean core covers the algebra only.** The Pick interlacing theorem, real analysis and the
  spectra themselves are not formalized.

## Verification

- `python3 -B -m pytest -p no:cacheprovider -W error -q`: 51 passed, 0 skipped, 0 warnings, in four files:
  `test_gate.py` (14, frozen), `test_physics.py` (16), `test_lean.py` (4) and `test_hygiene.py` (17).
- Lean 4.36.0, `lean -j1`: 0 errors, 0 warnings, 0 sorry. 35 theorems, clean `#print axioms`, 27/27
  mutations killed.
- `python3 reproduce.py --check`: results, `decisions.tsv`, figures and the verdict rebuild byte for byte
  in a temporary directory. The Task-0 frozen files are byte-identical to
  `4de67bcbf5b4270e329fe3649d4c89f56d94ad34`, no quarantined commit is an ancestor, and the artifacts
  mirror is identical.
- Hygiene:
  - strict RFC-8259 JSON everywhere and no timings in pinned results;
  - Arial-only PDFs (ArialMT) with no metadata, and 300-dpi PNGs without text chunks;
  - no mathtext in the figure code;
  - no host paths and no excluded token in any file, PDF stream or path;
  - `decisions.tsv` has no duplicate rows and keeps the T0 rows verbatim.
- Compute: local CPU only, one numerical thread, no remote or GPU jobs, USD 0.

## Reproduction

```
python3 reproduce.py            # stages s0..s4, Lean verification, s5 summary and verdict, figures
python3 reproduce.py --check    # rebuild into a temporary directory and compare byte for byte
python3 -B -m pytest -p no:cacheprovider -W error -q
```

Stage order and decision rows: T0 (Task-0), S0 baselines, S1 Hopf, S2 sewing and area, S3 Theorem A,
S4 B2, L Lean, S5 verdict (`decisions.tsv`).
