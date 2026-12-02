# Wave 13 Track 1: Paper II common-regulator master action

**Branch.** `research/wave13-track1-common-regulator-2026-12-02`.
**Folder.** `exploratory/wave13_track1_paper2_common_regulator/`, mirrored to the scratch artifact folder `wave13-track1-paper2-common-regulator-2026-12-02`.
**Compute.** Local CPU only, thread caps `OMP/OPENBLAS/MKL = 2`, `TORCH = 4`. No remote GPU. Offline Lean 4.36.0 with pure `Init` (no imports).

This track takes the four blockers named in [paper2/GOAL.md](../../paper2/GOAL.md) and in [the common-regulator bridge report](../../paper2/reports/common-regulator-bridge.md). They are the spin-2 vertex source, the four-graviton amplitudes, dynamical corner states, and the Euclidean-Lorentzian relation. It turns each one into finite, checkable computations with explicit positive and negative controls.

It goes beyond the two earlier waves as follows:

- **Wave 9.** That wave mapped the three regulators onto bootstrap islands and ran scalar and axial loop prototypes. This track works with spin-weighted (helicity) data throughout.
- **Wave 10.** That wave imposed a q-deformed corner stiffness. This track derives corner statistics by pulling back the linearized gravitational state, and compares them with Wave 10's numbers.

The regulators of Papers I and II are kept distinct throughout. No result here is a proof of full gravitational consistency.

## 1. Verdict

1. **Complete spin-2 Gaunt contractions remove the repeated-projection defect exactly. The surviving obstruction is the finite-L flux Q(fg).**
   - In the scalar control, the defect is the bridge report's missing 12/35 of the quartic term (36/1225 of 3/35).
   - The spin-2 analogues are 1/70, 16/1225 and 269/4130 in the spin-0 channel. The whole spin-4 channel is lost below L = 4.
   - These vanish identically once the complete tensors are used.
   - The Ward identities W_n = delta_0 S_{n+1} + delta_1 S_n hold exactly at finite L for n = 1, 2 (through the cubic vertex). The quartic identity W3 is non-zero at finite L, but W3 + Q-flux = 0 exactly.
   - Diffeomorphism closure needs the full tensor (area density plus shear). It fails on the trace-free part alone.
2. **One-loop helicity amplitudes:**
   - A partial-wave cutoff L keeps the optical theorem exactly (defect 8e-13) and keeps t-u crossing.
   - For the all-plus sector it breaks s-t crossing at L = 0, 1 and restores it exactly at L >= 2, because the amplitude is a J <= 2 polynomial.
   - U_q(sl_2)_k weights violate the optical identity at O(1e-2) to O(1e-4).
   - In Wave 12's R = 8 dispersive SDP, those weights either lose the sign of the graviton pole or make the system Farkas-infeasible.
3. **Pulled-back corner states are not Wave 10's corner states.**
   - The TT vacuum pulled back to a round corner has a white-noise area spectrum, C_l^nn = 4G/(3R^2) for every l >= 2.
   - Its monopole and dipole area fluctuations are exactly zero.
   - Every area-expansion corner mode is mixed, with nu_l > 1 (proved in Lean for every l). The entropy per mode is S = 0.0976 nats as l grows large.
   - Wave 10 put all of its stiffness into the l = 0 area mode. The pullback leaves that mode exactly empty, so Wave 10's gamma_J = 4 is not derived.
4. **One generator for both Euclidean and Lorentzian evolution:**
   - On the Fock truncation it gives an exact semigroup, reflection positivity and unitarity on constraint slices.
   - Two generators produce the predicted BCH errors (slopes 1.98 and 2.98).
   - Mismatched constraint windows leak at O(g3^2).
   - Constraint-violating Krein terms produce negative Krein norms or non-unitary growth.
   - This is a toy truncation, not gravity.

## 2. Module 1: spin-2 common Galerkin-Gaunt action

Code: [module1_spin2_gaunt_master_action.py](module1_spin2_gaunt_master_action.py). Output: [module1_results.json](module1_results.json). The exact engine uses sympy spin-weighted 3j symbols (Goldberg convention) on band-limited fields `ExactField(s, {(l, m): c})`. The numerical engine is a Gauss-Legendre x uniform-phi grid with spins up to 4.

- **Positive controls.**
  - The scalar Paper II identities are reproduced by an independent Fraction implementation: u^2 = P0/5 + 2P2/7 + 18P4/35, <u^4> = 3/35, projected 69/1225, missing 12/35.
  - The sextic values are reproduced too: 53/1001, 289/5929, missing 324/77077.
  - Engine self-checks: orthonormality 2.6e-14; exact-vs-quadrature Gaunt 9.2e-16; Goldberg-vs-Jacobi harmonics to l = 12 9.6e-14.
- **Exact spin-2 channels.** Quartic |C|^4 is split into the spin-0 channel |C|^2 |C|^2 and the spin-4 channel C^2 conj(C)^2.

  | Corner datum C | band L | spin-0 missing | spin-4 missing |
  |---|---|---|---|
  | 2Y20 | 2 | 1/70 | 1 |
  | 2Y22 | 2 | 16/1225 | 1 |
  | 2Y20 + i 2Y30 | 3 | 269/4130 | 1 |
  | 2Y20 | 4 | 0 | 0 |

  - The complete spin-0 and spin-4 channels agree exactly for all 625 index tuples at L = 2.
  - The truncated channels disagree on 75 tuples, by up to 0.218.
  - Negative control: at L = 4 the quartic term agrees, but the sextic term is missing 1/495, which equals the Q-tail norm exactly.
- **Diffeomorphism and constraint closure.** Test fields: sigma = 2Y20 + 2Y21/2 + i 2Y2-2/3, at L = 2.
  - Closure is exactly 0 on the full tensor (area density plus shear).
  - On the trace-free shear alone it fails by 2.10.
  - It fails by 16.1 when the area coupling has the wrong sign (negative control).
  - The rotation subalgebra acts on sigma alone exactly.
  - Ward hierarchy W_n = delta_0 S_{n+1} + delta_1 S_n: W1 = W2 = 0 at finite L. The quartic W3 = (-749736 + 227657 sqrt 6)/(9335088 pi) at finite L, and W3 + Q-flux = 0 exactly.
- **Monotone convergence in L** (numeric, L = 2..16, reference L = 26).
  - All four relative errors fall monotonically.
  - Fitted rates: complete-action error d ln/dL = -3.22, projected -2.99.
  - Worst residuals: |W3 + Q-flux| <= 3.3e-13, closure defect + flux <= 1.7e-11.
  - Corner area functional at L = 4: the complete tower error scales as eps^8.01; the repeated projection only as eps^4.04.

![Figure 1](figures/fig1_spin2_common_regulator.png)

**Figure 1. Complete Gaunt contractions close the spin-2 action; repeated projection leaves an exact, input-fixed defect.**
- **(a)** Exact missing fractions of the spin-0 and spin-4 channels under repeated projection.
- **(b)** Relative quartic error against band L, for both projected channels and for the complete and projected actions against L = 26.
- **(c)** Third-order Ward residual at band L, the Q-flux, their sum (round-off) and the continuum residual.
- **(d)** Norm of the projected closure defect, with and without the flux.
- **(e)** Corner area-functional error against amplitude: slopes 8.01 (complete) and 4.04 (projected).
- **(f)** Exact closure residuals: trace-free only, rotation, full tensor, and full tensor with the wrong-sign area coupling.

Single deterministic evaluation; no seeds involved.

## 3. Module 2: one-loop four-graviton helicity amplitudes

Code: [module2_helicity_amplitudes_crossing_positivity.py](module2_helicity_amplitudes_crossing_positivity.py). Output: [module2_results.json](module2_results.json). Conventions:
- M = 16 pi sum_J (2J+1) T_J(s) P_J(z), with Im T_J = |T_J|^2/2.
- G s = 0.05.
- Screening mass mu^2 in the t and u channels; the IR limit is not taken.

- **Optical theorem.**
  - At every cutoff L the forward Im M equals the angular integral, to at most 8.1e-13.
  - Every partial-wave Im T_J >= 0.
  - U_q(sl_2)_k weights at L = 64 give relative optical defects of 0.030, 0.057, 0.033, 0.012, 0.0034 and 0.00023 at k = 4, 8, 16, 32, 64 and 256.
  - Up to 16 even J carry negative weight.
  - The unitary truncation 2J+1 <= k+1 has the same defect, to three digits, for k >= 16.
  - Negative control: a wrong-sign Pauli-Villars ghost drives Im M(s, 0) below zero above s_PV = 4, down to -255.
- **Lehmann-ellipse convergence.** Fitted vs predicted d ln|M_L - M|/dL:

  | mu^2/s | fitted | predicted |
  |---|---|---|
  | 0.02 | -0.269 | -0.282 |
  | 0.05 | -0.427 | -0.444 |
  | 0.2 | -0.839 | -0.867 |

  - Convergence is monotone in L.
  - Outside the ellipse, the predicted growth rates are matched to within 2e-4.
  - t-u symmetry holds to 2e-13.
- **Crossing.**
  - Truncation in J preserves t-u crossing at every L.
  - For the all-plus amplitude (a J <= 2 polynomial):
    - L = 0, 1 leaves an exact s-t defect 5(s-t)(s+t)/3.
    - L >= 2 restores 2(s^2 + st + t^2) exactly.
  - Negative control: a t-channel-only form factor breaks t-u crossing (0.013 to 1.05 at z = 0.5, L = 21). Even-J projection removes the break.
- **Helicity sector and SDP.**
  - a3^2 <= a3sq and the 2x2 helicity matrix is positive semidefinite for the classical weights and for k = 64, 16, 8, 6 and 4.
  - A uniform sign flip passes the SOC test but violates S11 >= 0, so only the optical condition detects it.
  - Wave 12's Clarabel R = 8 system reproduces exactly: a3sq_max = 8.170890 and a3_max = 2.830341 (difference 0).
  - Without the impact-parameter tail, both pole signs are Farkas-infeasible at every L = 4..40, with certificates. The no-tail system also stays infeasible for p_IR = 0.01..0.045 at L = 8..40.
  - U_q weights:
    - k = 6: both signs feasible, so the sign of the graviton pole is no longer determined.
    - k = 10: correct sign only, but a3sq is unbounded.
    - k = 16: only the inverted pole is feasible.
    - k >= 24: infeasible.
  - Wrong-sign PV: m^2 = 4 leaves a3sq unbounded. At m^2 = 60 and 500 Clarabel stops with InsufficientProgress, so those runs are inconclusive.

![Figure 2](figures/fig2_amplitudes_crossing_positivity.png)

**Figure 2. A classical angular cutoff keeps unitarity and t-u crossing; U_q weights and wrong-sign regulators break dispersive positivity.**
- **(a)** |M_L - M| at z = 0.5 against cutoff L for three screening masses (dots), with the Lehmann-ellipse rates (lines).
- **(b)** Optical-identity defect against level k for U_q weights and for the unitary truncation. The dotted line is the classical cutoff at any L.
- **(c)** Forward Im M for the physical sign and for the wrong-sign PV ghost (symmetric-log axis).
- **(d)** s-t crossing of the all-plus amplitude against L.
- **(e)** SDP outcome for each system: feasible or bounded, Farkas-infeasible, unbounded, inconclusive, or not run.
- **(f)** Helicity-sector moments against level k.

Deterministic; single run.

## 4. Module 3: pulled-back corner states

Code: [module3_pulled_back_corner_states.py](module3_pulled_back_corner_states.py). Output: [module3_results.json](module3_results.json).

Setting: linearized gravity in the Minkowski vacuum, TT gauge, with the coordinate sphere r = R at t = 0 as the corner. The pulled-back fields are:
- area density n = -h_rr/2;
- expansion kappa = -(1/2) d_t h_rr;
- shear sigma = eth^2 (eps + i beta).

All 19 checks pass in 3.3 s.

- **Area spectrum.**
  - Exactly C_l^nn R^2/G = 4/3 for every l >= 2, and C_0 = C_1 = 0. Equivalently, C_l^rr R^2/G = 16/3.
  - This is verified three ways:
    - the Weber-Schafheitlin integrals of j_l^2 x^-p (p = 1, 2, 3);
    - plane-wave projection;
    - a direct position-space Hadamard check, to 4.4e-15.
- **Cap variance.**
  - Exact form: Var(dA_cap) = (4/3) G R^2 [Omega - Omega^2/(4 pi) - (3 pi/4) sin^4 alpha].
  - Special values: small caps give white noise (4/3) G A_cap, the hemisphere gives pi G R^2/3, and the full sphere gives exactly 0.
  - Band-L partial sums converge monotonically, with error O(1/L) (fitted slope -0.98).
- **Area-expansion pairs.**
  - Symplectic eigenvalue: nu_l^2 = (2l-1)^2 (2l+1)^2 (2l+3)^2 / (6 pi^2 (l-1) l^2 (l+1)^2 (l+2)).
  - Values: nu_2 = 1.1371, decreasing to sqrt(32/(3 pi^2)) = 1.0396, independent of G and R.
  - Every mode is mixed. Lean proves pi^2 nu_l^2 > 32/3 for all l >= 2, and (22/7)^2 < 32/3.
  - Band-L corner entropy is S_L = sum (2l+1) S(nu_l), with S_L/(L+1)^2 falling to 0.1003 at L = 40 (limit 0.0976 nats).
- **Shear and chirality.**
  - The B-mode shear is pure sdiff gauge at linear order: 21 of 21 B directions at L = 4 are gauge, with exact zeros.
  - The only invariant of the pulled-back intrinsic data is Phi = n - Lap(eps).
  - n is UV-finite. E/B and Phi grow logarithmically with R/eps.
  - The vacuum has C_eb = 0 by parity. A helicity imbalance gives C_eb linear in chi (defect 4.7e-16), but that chirality is a gauge direction.
- **Negative controls.**
  - A non-TT conformal (trace) mode makes C_0 nonzero and log-divergent (growth 8.0015 per ln(1/eps), expected 8). With the conformal mode's wrong sign the variance is negative.
  - The Coulombic monopole gives dA = 8 pi G M R in isotropic gauge and 0 in areal gauge.
- **Corner algebra.**
  - Band-L Poisson truncation: the Jacobiator equals minus the cyclic Q-flux exactly.
    - Quadrupole data at L = 2 close: an 8-dimensional Lie algebra.
    - A generic band-3 triple fails at L = 3 and L = 4, with |J|^2 = (72000 sqrt 10 + 353250)/(49 pi^2) and (989625 - 42000 sqrt 10)/(121 pi^2). It closes at L = 5.
  - Numerically, the relative Jacobiator falls from 2.4e-2 (L = 3) to 6.2e-9 (L = 12).
  - The fuzzy sphere keeps Jacobi to 2e-17 and deforms the bracket at O(N^-2) (slope -2.02).
  - The q-fuzzy su(2) defect is O((k+2)^-2) (slopes -1.999 and -1.994).
  - U_q coproduct homomorphism 3.9e-15. Fusion within the level is semisimple; 11 of 21 products beyond the level are not.
- **Wave 10 comparison.**
  - Re-running Wave 10's imposed ladder (k = 8, gamma_J = 4) gives a monopole variance proportional to R^2.0003. It equals 0.076 of the pulled-back hemisphere variance at every R.
  - Matching the hemisphere would need gamma_J = 0.023. Matching the pulled-back monopole would need gamma_J = infinity.
  - Both constructions are scale free.

![Figure 3](figures/fig3_pulled_back_corner_states.png)

**Figure 3. The pulled-back TT vacuum puts white-noise area fluctuations in l >= 2, leaves the monopole empty, and makes every corner mode mixed.**
- **(a)** C_l^nn: exact 4/3 for l >= 2, exact 0 for l = 0, 1, and regulated pipelines at eps/R = 0.04, 0.02, 0.01. The trace-mode control is annotated.
- **(b)** Position-space correlator: the flat l >= 2 spectrum (line) against the direct TT Wightman function (dots).
- **(c)** Cap-area variance:
  - the exact pullback, with the small-cap white-noise limit;
  - band-L partial sums at L = 4 and 16;
  - Wave 10's imposed monopole variance as a star at alpha = pi, where the pullback gives 0.
- **(d)** Symplectic eigenvalue nu_l and its limit.
- **(e)** Corner entropy per mode against band L.
- **(f)** Closure deformation against corner resolution: band-L Jacobiator (x = L), fuzzy-sphere bracket (x = N), q-fuzzy su(2) defect (x = k+2).

Deterministic; single run.

## 5. Module 4: single-Hamiltonian Euclidean-Lorentzian transfer operator

Code: [module4_euclidean_lorentzian_transfer.py](module4_euclidean_lorentzian_transfer.py). Output: [module4_results.json](module4_results.json).

The model is a one-mode axisymmetric (l = 2) corner reduction:
- H_L = H2 + g3 c3 H3 + g4 c4 H4, with the exact common-regulator couplings c3 = 2/35, c4 = 3/35 (complete) or 69/1225 (projected).
- Fock truncation N = 80, cross-checked at 100.
- A two-mode Gupta-Bleuler toy with Krein metric J = (-1)^N_0 and constraint C = b_L - b_0.

All 125 named checks pass in about 1 s.

- **One generator, T(z) = exp(-z H), with z = tau + i t.**
  - Semigroup residual 2.4e-13; unitarity 1.2e-12; minimum eigenvalue of T(tau) -1.1e-17.
  - The reflection-positivity Gram matrix is positive semidefinite (min/max +8.0e-15).
  - Analytic continuation C(z), by expm against the spectral sum: 1.4e-13.
  - Paper II area-packet control: closed forms are matched to 3e-16, and the exact Fraction Cauchy determinant equals the closed form.
- **Two generators.** T_E = exp(-d H_E) and T_L = exp(-i d H_L), with H_E = H_L at g3 = 0.
  - Lie-Trotter error slope 1.979; Strang slope 2.980.
  - Ratio to the leading BCH commutator term: 0.992 (Lie-Trotter) and 0.993 (Strang) at d = 1e-4. It tends to 1 linearly in d||H_L||; the extrapolation gives 0.9997.
  - The single-generator control is exact to 1e-15.
  - Section B uses N = 20, so that d||H_L|| is about 0.01 at the smallest step. The N = 16..40 sensitivity is recorded in the JSON.
- **Constraint slices.** Area windows are spectral projectors of the generator used to define A = A0 + 8 pi G R H_gen; evolution is always by H_L.

  | Window from | max leakage (t <= 10) | dependence on g3 |
  |---|---|---|
  | H_L (matched) | 1.1e-15 | none |
  | H_E | 3.0e-5 | slope 2.0000 |
  | H2 | 2.3e-3 | present at g3 = 0, from the quartic term alone |

  - Slice-unitarity defects follow the same order.
- **Ground energy against truncation.**
  - The complete and projected quartic actions converge to E0 = 0.5518368 and 0.5360399, a difference of 0.0158. Both are unchanged up to N = 40960, with banded-Cholesky certificates.
  - Negative controls:
    - The wrong-sign quartic is unbounded below: E0 is roughly -N^2.005.
    - The cubic-only action sits on a metastable plateau 0.4995947 (Bender-Wu to 7e-11) up to N = 320, then runs away as N^1.50.
- **Krein / Gupta-Bleuler.**
  - The positive control keeps the physical slice null and positive at round-off.
  - Constraint-violating frequencies drive the Krein norm of T(tau) v1 to -0.0962. This matches the analytic value to 1e-16. Lorentzian evolution leaves the physical slice: ||C U v1|| reaches 1.995.
  - A Hermitian but not J-self-adjoint generator gives a J-unitarity defect of 1.999.
  - A J-self-adjoint but non-Hermitian generator gives complex eigenvalues 1 +- 0.2i, growth exp(n eps t) and a Krein norm of -0.146.
  - The 3x3 Krein block is cross-checked in Lean in integers.

![Figure 4](figures/fig4_transfer_operator.png)

**Figure 4. One generator gives exact Euclidean-Lorentzian consistency on the truncation; two generators or constraint-violating terms break it at the predicted orders.**
- **(a)** Splitting error against step d: Lie-Trotter (slope 1.98), Strang (2.98), and the single-generator control at round-off.
- **(b)** Ratio to the leading BCH commutator term.
- **(c)** Area-window leakage against Lorentzian time, for windows of H2, H_E and H_L.
- **(d)** Maximum leakage against g3.
- **(e)** Ground energy against Fock truncation (symmetric-log axis). The dotted line marks the switch from the dense grid to the certified banded scan.
- **(f)** Krein norm of T(tau) v1: Gupta-Bleuler control, constraint-violating frequencies, and the J-self-adjoint non-Hermitian control, against analytic curves.

Deterministic; single run.

## 6. Lean certificates

[wave13_track1_common_regulator_theorems.lean](wave13_track1_common_regulator_theorems.lean) has 47 theorems in pure `Init`. Compiled with `ELAN_OFFLINE=1`: exit 0 in about 2.4 s, 0 warnings, no `sorry`, `native_decide`, `import` or `axiom`.

- **Section A.** Band-projector identities for all masks and vectors: Parseval split, flux identity, cubic agreement, nonnegative defect, tail monotonicity, idempotence and complementarity.
- **Section B.** Transfer semigroup and slice preservation.
- **Section C.** Exact Legendre/Gaunt identities, including 3/35 = 69/1225 + 36/1225, missing 12/35, and the sextic budget.
- **Section D.** Krein metric, J-unitary boost with a negative control, Gupta-Bleuler null vector, second-order BCH, and the 3x3 J-self-adjoint block.
- **Section E** (new in this wave):
  - Module 1's channel fractions 1/70, 16/1225 and 269/4130, derived independently from the Legendre expansions of |2Y20|^2 ~ (1-x^2)^2, |2Y22|^2 ~ (1+x)^4 and |2Y20 + i 2Y30|^2 ~ (1-x^2)^2 (1+7x^2).
  - The corner identity 3[(2l-1)(2l+1)(2l+3)]^2 - 192(l-1)l^2(l+1)^2(l+2) = 144l^4 + 288l^3 + 180l^2 + 36l + 27, proved for every integer l with the core `grind` ring solver.
  - Hence pi^2 nu_l^2 > 32/3 for every l >= 2.

Axioms (36 `#print axioms` lines):
- 21 theorems use none;
- 6 use `[propext]`;
- 7 use `[propext, Quot.sound]`;
- the two `grind` theorems use `[propext, Classical.choice, Quot.sound]`.

## 7. Controls

| Item | Positive controls | Negative controls |
|---|---|---|
| Module 1 | scalar Paper II fractions; L -> infinity monotone scan; exact rational Gaunt vs quadrature | repeated projection (1/70, 16/1225, 269/4130, spin-4 = 1); sextic at L = 4 (1/495); trace-free-only and wrong-sign closure |
| Module 2 | optical identity at every L; L -> infinity Lehmann rates; Wave 12 SDP reproduced exactly | wrong-sign PV ghost (Im M < 0); t-channel-only form factor; uniform sign flip |
| Module 3 | flat-spectrum Hadamard check; free-graviton Weber-Schafheitlin; fuzzy-sphere Jacobi | conformal-mode monopole with both signs; Coulombic monopole; band-L Jacobi failure |
| Module 4 | single-generator semigroup, RP and slice unitarity; Gupta-Bleuler positive control | two generators; mismatched windows; wrong-sign quartic; cubic-only runaway; three constraint-violating Krein generators |

## 8. Reproduction

From this folder:

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 module1_spin2_gaunt_master_action.py                  # about 30 s
python3 module2_helicity_amplitudes_crossing_positivity.py    # about 30 s (Clarabel SDPs)
python3 module3_pulled_back_corner_states.py                  # about 3 s
python3 module4_euclidean_lorentzian_transfer.py              # about 2 s
python3 make_track1_figures.py
/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean wave13_track1_common_regulator_theorems.lean
python3 -m pytest -p no:cacheprovider -v test_wave13_track1.py   # about 40 s
```

Shared helpers live in [track1_common.py](track1_common.py). Every decision is logged in [decisions.tsv](decisions.tsv). The modules import Wave 10 and Wave 12 code read-only, through an isolated importer that writes no bytecode.

## Honest Open Limits

1. **No proof of full gravitational consistency.** Every result is a finite algebraic identity, a finite truncation, or a linearized-gravity computation with stated conventions. None establishes a consistent finite-N quantum theory of gravity. Paper II's GOAL items 1-5 remain open.
2. **Regulators stay distinct.**
   - The Galerkin-Gaunt band L, the partial-wave cutoff L, the U_q(sl_2)_k weights, the fuzzy-sphere rank N and Pauli-Villars masses are separate regulators.
   - Agreement of one observable under two of them is not evidence that they are equivalent.
   - Paper I's archived regulators are not used.
   - The U_q deformations are algebraic regulators only. Nothing here is a spin-foam or loop-quantum-gravity amplitude.
3. **Module 1 is angular algebra on S^2.**
   - It has no radial or time dependence, boundary terms, measure or canonical reduction.
   - Its Ward and closure checks use specific test fields at small L.
   - The numerical scan stops at L = 16 (reference L = 26).
4. **Module 2:**
   - The amplitudes are partial-wave models with screening mass mu^2. The IR limit mu -> 0 is not taken, and no Einstein one-loop benchmark with IR subtraction is matched.
   - The SDP is Wave 12's R = 8 system. The no-tail infeasibility is certified only on the J <= 40 grid and p_IR = 0.01..0.045.
   - The two PV runs that ended with Clarabel InsufficientProgress (m^2 = 60, 500) are inconclusive, not bounds.
5. **Module 3:**
   - It covers linear order only, with a TT-gauge coordinate-sphere corner in the Minkowski vacuum. The statistics are gauge dependent until the corner is defined invariantly, and graviton self-interaction is ignored.
   - Corner edge modes are not quantized and no gluing constraint is imposed.
   - Shear, E/B and Phi spectra are UV log-divergent without smearing. The chirality signal is a gauge direction at linear order.
   - The Wave 10 comparison tests one imposed ladder (k = 8, gamma_J = 4). It does not refute q-deformed corners in general.
6. **Module 4:**
   - The models are toy truncations: a one-mode l = 2 reduction and a two-mode Gupta-Bleuler system.
   - Reflection positivity, slice unitarity and Krein positivity are shown on these truncations only, not for interacting gravity.
   - BCH ratios carry an O(d||H_L||) correction. The section uses N = 20 because the ratio at fixed d degrades as N grows (0.970 at N = 40).
7. **Lean scope.**
   - The certificates cover finite algebra and two polynomial identities. They do not cover limits, analysis, or the physics mapping from code to theorem.
   - `integD` is exact only up to degree 12.
   - The bound nu_l > 1 also uses pi < 22/7, which is not proved in the file.
8. **Single deterministic runs.** No stochastic sampling is involved, so there are no seeds. Numerical tolerances are stated in the JSON check records. Some were chosen in this wave where the brief gave none; Module 4's truncation tolerances are an example.
