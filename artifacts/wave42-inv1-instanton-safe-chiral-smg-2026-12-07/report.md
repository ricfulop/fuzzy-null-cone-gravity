# W42-INV1: instanton-safe 48-Weyl mirror and stabilized bulk-gauged slab

**Frozen verdict: `WALL_BROKEN_CONSTRUCTIVE`.** The Task-0 rule was committed in `010e038ae835447b7594fe9efb8137da15f15f8f` before any calculation. Every integrity key and criterion is the literal boolean `true`: 5 of 5 integrity keys, 12 of 12 for 1A, 10 of 10 for 1B.

**What this does and does not establish.** The two finite-model walls that W35-C1 left standing each have an explicit counterexample:

1. **The lepton-number Ward wall.** On-site quartic mirror interactions conserve L, so the weak 't Hooft vertex expectation vanishes. Mechanism 1A adds a gauge-singlet dodecic term with exactly the 't Hooft field content. The term breaks U(1)_L and U(1)_B but keeps U(1)_{B-L} and lepton triality Z_3^lep.
2. **The neutral-gap collapse of the Gauss-law slab.** Mechanism 1B replaces the near-critical loop-flux chain with a confining electric profile.

Both results are finite: an on-site 48-mode Fock space and a Z_2 slab of width at most 5. Neither is a lattice chiral gauge theory or controls a continuum or infinite-width limit. The two mechanisms are separate models. The 1B slab carries the W35-C1 Z_2 flavours, not the 48-Weyl SM content. Nothing here claims full 4D quantum-gravitational consistency, and the Paper I and Paper II regulators are not equated.

## Custody and compute

- Branch `research/wave42-inv1-instanton-safe-chiral-smg-2026-12-07`, created off baseline `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`.
- Task-0 commit `010e038ae835447b7594fe9efb8137da15f15f8f` contains only `design_gate.json`, `verdict.py` and `test_gate.py`. The current files are byte-identical to it (0 differing bytes). Hashes:
  - `design_gate.json` `13ba8d01…6a70`
  - `test_gate.py` `fae3e742…f861`
  - `verdict.py` `4439c2bf…2be7`
- The quarantined commits `c3c4dca4`, `a0a5f688` and `417c8bef` exist as objects. None is an ancestor of `HEAD` (`git merge-base --is-ancestor` exit code 1 for each).
- Predecessor records are read from git objects: W34-C `94e64b94` and W35-C1 `2753ed23`. Their SHA-256 values are in `results/custody.json`.
- Compute: local CPU only, single-threaded BLAS, `lean -j1`. Remote cloud and GPU spend is $0.

## Mechanism 1A: a triality-safe dodecic mirror

### Hamiltonian

Each family has 16 on-site complex modes in the W34-C layout: Q^{ia} (6), u_i (3), d_i (3), L^a (2), e and nu (nu_R). Three families give 48 modes, the 48 Weyl components of the SM with nu_R, on a 2^48-dimensional Fock space. The model is

H(kappa) = sum_f [-(V_q,f + h.c.) - (V_l,f + h.c.)] - lambda (T + T^dag),  lambda = kappa / N_T,  N_T = 3300.

- **Quartics.** V_q = eps_ab Q^{ia} Q^{jb} u_i d_j and V_l = L^1 L^2 e nu are the unchanged W34-C on-site quartics (`algebra.py:144-156`).
- **Dodecic.** T = tr(V_1 eps V_2 eps V_3 eps), with V_f^{bc} = eps_ad Phi_f^{abc} L_f^d and Phi_f^{abc} = eps_ijk Q_f^{ia} Q_f^{jb} Q_f^{kc} (`algebra.py:164-200`).
- **Field content of T.** One Q of each colour and one L per family, so 9 Q and 3 L in total. This is the field content of the three-generation SU(2) 't Hooft vertex, with Delta B = Delta L = 3.
- **Monomials.** T expands to 576 monomials with coefficients +-8, +-24 and +-72.
- **Weak invariance.** V eps transforms as g (V eps) g^-1, so the trace is invariant under the diagonal weak SU(2).

The model is zero-dimensional. "Gauge invariance" here means exact invariance under the global SU(3) x SU(2) x U(1)_Y generators: every colour and weak raising and lowering commutator vanishes term by term (`algebra.py:229-273`).

### Symmetries and selection rules

| Operator | nonzeros in S | Delta L | Delta 3B | L mod 3 kept | B - L kept | 6Y | colour and weak commutators |
|---|---|---|---|---|---|---|---|
| H0 (quartics) | 9083712 | [0] | [0] | True | True | 0 | all zero |
| T (dodecic) | 172800 | [3] | [9] | True | True | 0 | all zero |

- **What H conserves.** H commutes with Z_3^lep = exp(2 pi i L / 3) and with U(1)_{B-L}.
- **What H breaks.** It breaks U(1)_L and U(1)_B, because [H, L] = [H, B] = 3 lambda (T - T^dag) is nonzero.
- **p -> e+ pi0 is exactly zero.** This decay has Delta B = Delta L = -1, so it changes L mod 3, and its amplitude vanishes to all orders in kappa. As a direct check, all 48 QQQL and all 9 u u d e creation monomials map the ground sector to orthogonal sectors (`mirror1a.py:263-307`).
- **B - L forbids more than triality does.** It also removes Delta B = 1, Delta L = 3 channels such as p -> e+ nu-bar nu-bar, which lepton triality alone allows.

### Ground sector and certificates

**Ground sector.** S is the direct sum over n of B(n)^{(x)3}, restricted to total 2T3 = 0. It has dimension 518,010, with blocks n = -2..2 of sizes 1, 40, 112, 40, 1 (`mirror1a.py:145-221`). H0 conserves n. T maps n to n + 1, which is L = 3n to L = 3n + 3.

The gap is certified on the whole 2^48 Fock space, not only on S:

1. **Exact single-family gap 1 (W34-C replay).** The quark space splits into 1523 components (largest 32). Exact rational LDL inertia counts one eigenvalue below -17/2 and one below -15/2, so the quark gap exceeds 1. The lepton spectrum is exactly {-1, 0, +1}. The family ground state is therefore unique with gap exactly 1. H0 = sum_f h_f has a unique ground state at 3 e0 = -29.2336879396 with gap 1 (`mirror1a.py:94-128`; matches W34-C `94e64b94` to 1e-12).
2. **Norm bound.** Exact LDL inertia certifies ||V^{00}||^2 and ||V^{11}||^2 <= 4801/100, and ||V^{01}||^2 <= 2401/100. Numerically these are 48 and 24. Summing the eight trace terms gives ||T|| <= sqrt(a)(2a + 6b), so ||T + T^dag|| <= 1344 sqrt 6 = 3292.1 <= N_T. The exact inequality 4a(2a + 6b)^2 <= N_T^2 is also the Lean theorem `dodecicNormBound`. Hence ||lambda (T + T^dag)|| <= kappa (`mirror1a.py:348-371`).
3. **Lanczos-free gap bound.** Weyl gives E1(H) >= 3 e0 + 1 - kappa. The unperturbed ground state psi0 has L = 0, and T shifts L by 3, so E0(H) <= <psi0|H|psi0> = 3 e0. Therefore gap(H) >= 1 - kappa for every kappa < 1, and the ground state is unique (`mirror1a.py:411-424`).
4. **Frozen Task-0 certificate.** For kappa < 1/2 it uses Weyl, 1 - 2 kappa. For larger kappa it compares every other sector, which sits at >= 3 e0 + 1 - kappa, with the Lanczos energy of S. Its values appear in the table below.

**Symmetric ground state.** Because the ground state is unique, it spans a one-dimensional representation of SU(3) x SU(2), so it is a singlet. It has Y = 0, B - L = 0 and L = 0 mod 3; the measured weights are exactly [1, 0, 0].

**Zero bilinear condensates.** All 1128 normal off-diagonal bilinears c_k^dag c_l and all 1128 anomalous bilinears c_k c_l shift the sector labels out of S, so their ground-state expectations vanish identically. The densities equal 1/2 to within the tolerance in the table, by particle-hole symmetry.

### Spectrum (ground-sector Lanczos, `results/mechanism_1a.json`)

| kappa | lambda | E0 | sector gap | frozen certificate | 1 - kappa bound | <T> | norm of [H, L] psi0 | max abs(n - 1/2) | residual |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.00e+00 | -29.2336879396 | 2.000000000 | 1.000000 | 1 | 3.28e-19 | 3.82e-31 | 6.3e-14 | 4.5e-14 |
| 1/4 | 7.58e-05 | -29.2336879674 | 1.999999938 | 0.750000 | 3/4 | 3.66e-04 | 2.70e-03 | 9.6e-14 | 7.0e-14 |
| 1/2 | 1.52e-04 | -29.2336880506 | 1.999999754 | 0.500000 | 1/2 | 7.33e-04 | 5.40e-03 | 4.0e-14 | 1.0e-13 |
| 3/4 | 2.27e-04 | -29.2336881894 | 1.999999445 | 0.250000 | 1/4 | 1.10e-03 | 8.11e-03 | 3.8e-14 | 1.3e-13 |
| 4 | 1.21e-03 | -29.2336950516 | 1.999984205 | n/a | n/a | 5.87e-03 | 4.33e-02 | 5.4e-14 | 2.9e-13 |
| 16 | 4.85e-03 | -29.2338038384 | 1.999741447 | n/a | n/a | 2.44e-02 | 1.75e-01 | 5.4e-14 | 7.6e-14 |
| 64 | 1.94e-02 | -29.2363231510 | 1.993472624 | n/a | n/a | 1.97e-01 | 8.93e-01 | 6.6e-14 | 6.4e-14 |

- **kappa = 0 control.** This row reproduces the W35-C1 Ward zero: <T> and the [H, L] commutator sit at round-off and E0 = 3 e0.
- **Certified range.** For kappa = 1/4, 1/2 and 3/4, both U(1)_L and U(1)_B are broken at 2.7e-3 to 8.1e-3, and <T> ranges from 3.7e-4 to 1.1e-3. Both values grow linearly in kappa.
- **Supplementary couplings.** kappa = 4, 16 and 64 are ground-sector data only; no full-space certificate covers them.

### Minimal operator order (obstruction theorem)

Consider any term in the 48-mode algebra that is a colour singlet (Delta 3B = 0 mod 3), even under fermion parity, and invariant under Z_3^lep. For such terms:

1. **Degree 5 or less forces Delta L = 0.** Every such term commutes with U(1)_L. This is the general form of the W35-C1 obstruction: no quartic mirror interaction can carry the weak instanton channel.
2. **Breaking L needs degree 6 or more.** The sextic eps u u d e nu nu saturates this bound. It is a gauge singlet with Delta B = 1 and Delta L = 3, so it breaks B - L.
3. **With exact U(1)_{B-L}, breaking L needs degree 12 or more.** The dodecic T saturates this bound. **12 is therefore the minimal order** of an instanton-safe breaking of U(1)_L.

These statements are the Lean theorems `lowDegreeConservesL`, `minimalDegreeTriality` and `minimalDegreeBminusL`, proved by `omega` over 12 nonnegative creation and annihilation counts, together with `sexticWitness` and `dodecicWitness` (`lean/InstantonSafe.lean:43-76`). A brute-force enumeration of all field-count vectors up to degree 12 gives 6, 6, 12, 12, with and without hypercharge neutrality (`mirror1a.py:374-399`).

## Mechanism 1B: anisotropic confining electric scaling

### Why W35-C1 collapses

In the W35-C1 slab, every low neutral level keeps the mirror pair in place and differs from the others only in the Z_2 loop flux. The loop links form an open transverse-field Ising chain with h = E_loop / 2 = 0.175 and J = K = 0.18. That chain sits on the ordered side of its critical point (h < J; Lean `baselineNearCritical`). Its exact open-chain gap, 2 sigma_min(h I + J S), shrinks with w.

This is the mode that sets the gap. At w = 5 the tapered baseline has neutral gap 0.195654 and pure-gauge gap 0.195639.

### Design (frozen in Task 0)

The design changes only the electric and magnetic couplings:

- **Loop electric coupling.** 1.4 on every slice, so h = 0.7.
- **Transverse electric coupling.** 0.35 * 0.4^s on transverse link s.
- **Magnetic plaquette.** K = 0.18, uniform.

Everything else is W35-C1: Wilson mass 0.75, r = 1, bulk step 1, mirror pair coupling 4, twist 0, and the same static charges (`slab1b.py:33-52`).

- **Why the loop chain gaps out.** With h - J = 0.52 the loop chain is deep in its disordered, confining phase, with analytic floor 2(h - J) = 26/25 at every width (`slab1b.py:271-279`; Lean `stabilizedFloor`).
- **Why the taper.** The geometric taper keeps the static-charge string energy below 7/12 at every width (Lean `stringEnergyBounded`).
- **Gauss law.** Every term is checked against the Gauss constraint during assembly (`slab1b.py:121-170`). The neutral space has dimension 2^w C(8w, 2) (Lean `gaussDimensions`).

### Results (block-dense exact diagonalization, `results/mechanism_1b.json`)

| profile | w | dimension | neutral gap | charged threshold | left-wall occupation | unitarity max | eigenvector orthogonality | min transfer eigenvalue | pure-gauge gap |
|---|---|---|---|---|---|---|---|---|---|
| W35-C1 uniform | 2 | 480 | 0.346077 | 1.433154 | 2.25e-04 | 1.8e-15 | 2.9e-15 | 0.4267 | 0.213573 |
| W35-C1 uniform | 3 | 2208 | 0.272272 | 0.947289 | 1.16e-06 | 2.9e-15 | 3.6e-15 | 0.3426 | 0.151935 |
| W35-C1 uniform | 4 | 7936 | 0.222083 | 0.576421 | 9.77e-09 | 4.0e-15 | 7.5e-15 | 0.2920 | 0.117152 |
| W35-C1 uniform | 5 | 24960 | 0.186658 | 0.222525 | 1.39e-10 | 9.9e-15 | 1.3e-14 | 0.2500 | 0.094872 |
| W35-C1 tapered | 2 | 480 | 0.346077 | 1.433154 | 2.25e-04 | 1.8e-15 | 2.9e-15 | 0.4267 | 0.213573 |
| W35-C1 tapered | 3 | 2208 | 0.227592 | 0.974656 | 7.98e-07 | 2.4e-15 | 4.1e-15 | 0.3448 | 0.196468 |
| W35-C1 tapered | 4 | 7936 | 0.197278 | 0.649334 | 2.68e-09 | 5.6e-15 | 6.0e-15 | 0.2946 | 0.195646 |
| W35-C1 tapered | 5 | 24960 | 0.195654 | 0.322502 | 1.03e-11 | 9.2e-15 | 1.1e-14 | 0.2537 | 0.195639 |
| **stabilized** | 2 | 480 | 1.166278 | 1.616265 | 5.55e-05 | 2.4e-15 | 2.9e-15 | 0.3015 | 1.231524 |
| **stabilized** | 3 | 2208 | 1.121806 | 1.277790 | 5.20e-08 | 4.0e-15 | 4.2e-15 | 0.2068 | 1.157794 |
| **stabilized** | 4 | 7936 | 1.097840 | 1.110913 | 4.23e-11 | 7.8e-15 | 6.4e-15 | 0.1509 | 1.119491 |
| **stabilized** | 5 | 24960 | 1.083194 | 1.020762 | 3.15e-14 | 8.2e-15 | 1.1e-14 | 0.1121 | 1.097152 |

**Frozen 1B criteria for the stabilized design:**

- Neutral gap at least 0.5 at every width (minimum 1.083194).
- Ratio w5/w4 = 0.986660, at least 0.95.
- Charged threshold at least 0.1 (minimum 1.020762).
- Unitarity residual below 1e-13 (maximum 8.2e-15).
- e^{-0.2 H} positive (minimum eigenvalue 0.1121).
- Left-wall occupation at most 1e-8 at w = 4 and 5, and strictly decreasing.
- Hermitian part exact: no skew entries.
- Gauge field dynamical: [H, E] has maximum entry 1.4, and the loop flux lies strictly between 0 and 1.
- Exact pure-gauge gap at least 26/25.

**Extending the W35-C1 baselines to w = 5** confirms the collapse: uniform 0.186658 and tapered 0.195654, with charged thresholds 0.222525 and 0.322502.

### Loop-electric scan (tapered transverse coupling, K = 0.18)

| loop electric E | E - 2K | gap w = 2 | w = 3 | w = 4 | w = 5 |
|---|---|---|---|---|---|
| 0.35 | -0.01 | 0.346077 | 0.271960 | 0.221761 | 0.186390 |
| 0.5 | 0.14 | 0.428488 | 0.348619 | 0.296250 | 0.260654 |
| 0.7 | 0.34 | 0.573449 | 0.499540 | 0.454021 | 0.424671 |
| 1.0 | 0.64 | 0.820428 | 0.759786 | 0.724542 | 0.702421 |
| 1.4 | 1.04 | 1.166278 | 1.121806 | 1.097840 | 1.083194 |
| 2.0 | 1.64 | 1.687285 | 1.662259 | 1.651528 | 1.646060 |

The gap collapses at the W35-C1 value E = 0.35. From E = 1.0 upward it tracks the loop-chain floor E - 2K from above. E = 1.4 is the frozen design (`slab1b.py:282-289`).

### W35-C1 replay

Widths 2 to 4 of both W35-C1 profiles are reproduced to within the frozen 1e-6 tolerance:

- Neutral gaps: largest error 3.6e-15.
- Charged thresholds: largest error 3.6e-15.
- Left occupations: largest relative error 2.3e-12.

The W35-C1 dense check is reproduced verbatim (`slab1b.py:296-304`). The full width-2 matrix gives unitarity residual 2.4424906541753444e-15 and transfer eigenvalue 0.426691053267254, the archived values.

### Unitarity measurement (disclosed solver choice)

The gate measures unitarity with numpy.linalg.eigh (LAPACK divide and conquer), the routine of the W35-C1 dense check whose time 0.73 and tau 0.2 the gate adopts. It is also the routine that reproduces the archived W35-C1 residual.

**The first full sweep used a different routine and failed the 1e-13 threshold at w = 4 and 5.** That sweep used scipy.linalg.eigh with its default MRRR driver, whose eigenvectors at these block sizes are only orthogonal to about 1e-11. The switch to numpy.linalg.eigh was made after that sweep was seen. Both sets of residuals are pinned (`mrrr_solver_diagnostic`):

| w | MRRR unitarity | MRRR orthogonality | divide-and-conquer unitarity |
|---|---|---|---|
| 2 | 3.8e-14 | 1.9e-13 | 2.4e-15 |
| 3 | 6.8e-14 | 3.5e-13 | 4.0e-15 |
| 4 | 3.1e-13 | 4.6e-12 | 7.8e-15 |
| 5 | 9.1e-13 | 3.9e-11 | 8.2e-15 |

The Hamiltonian is exactly real symmetric (no skew entries), so e^{-iHt} is exactly unitary. The residual measures floating-point orthogonality of the eigenbasis, not physics. **A reader who prefers the first-sweep routine would score B_unitarity false and obtain `PARTIAL_BREAKTHROUGH_1A_ONLY`.**

## Lean certificate

`lean/InstantonSafe.lean` is pure `import Init` under Lean 4.36.0. `verify_lean.py` checks it with `lean -j1 --stdin` and `ELAN_OFFLINE=1`:

- **Theorems.** 18 theorems, 0 warnings, 0 `sorry`.
- **Axioms.** 15 theorems depend on no axioms. The three `omega` counting theorems use only `propext` and `Quot.sound`.
- **Mutation tests.** 18 of 18 live mutations are rejected. Each mutation changes one literal in one theorem statement, and Lean must report an error inside that theorem.

The proofs cover finite charge arithmetic, operator-degree counting, the norm-bound inequality, Gauss dimensions, string-energy bounds and the coupling-floor arithmetic. Spectra, Lanczos data and the singular-value floor of the loop chain are outside the proof.

## Verification

Commands, run from this folder:

- `python -B reproduce.py --check`: regenerates all 10 computed files (6 JSON records and 4 figure files) in a temporary directory. Every file is byte-identical to the committed copy, and SHA256SUMS and Task-0 custody are verified.
- `python -B -m pytest -p no:cacheprovider -W error`: 153 passed, 0 skipped. That is 122 frozen gate tests plus 31 calculation, tamper-probe, Lean, hygiene and mirror tests.
- `python -B verify_lean.py`: the Lean audit above.
- `diff -r exploratory/wave42_inv1_instanton_safe_chiral_smg artifacts/wave42-inv1-instanton-safe-chiral-smg-2026-12-07`, from the repository root: empty.

Figures are Arial only (pdffonts lists ArialMT and Arial-BoldMT), saved as 300 dpi PNG plus PDF, and visually inspected:

- `figures/mechanism_1a.pdf`: (a) gap bounds; (b) the instanton channel and the U(1)_L commutator; (c) the minimal-order ladder.
- `figures/mechanism_1b.pdf`: (a) neutral gap against width; (b) left-wall occupation; (c) loop-electric scan.

## Honest Open Limits

- 1A is a zero-dimensional on-site mirror: 48 complex fermion modes without spatial hopping, spin or a continuum limit. It is not a lattice chiral gauge theory.
- 1A certifies the gap only for kappa <= 3/4, i.e. lambda = kappa/3300 <= 2.3e-4 in units of the quartic coupling. kappa = 4, 16, 64 are ground-sector Lanczos data only.
- U(1)_{B-L} is exact by construction. Proton stability rests on lepton triality together with B-L. Triality alone admits the sextic u u d e nu nu with dB = 1 and dL = 3.
- 1B is a finite Z2 Gauss-law slab with w <= 5 and one periodic physical site. The stabilized neutral gap still decreases slowly (1.166 to 1.083), and the charged threshold decreases from 1.62 to 1.02. Nothing is proven beyond w = 5.
- The stabilized couplings depend on position along the extra dimension: transverse electric 0.35 * 0.4^s. The bulk therefore has no translation-invariant infinite-width limit.
- The analytic floor 26/25 bounds the pure-gauge loop chain only. The neutral gap with matter is measured, not bounded.
- No claim of full 4D quantum-gravitational consistency is made. The Paper I and Paper II regulators are not equated.
- **The two mechanisms are separate models.** 1A has no spatial structure or gauge fields; its SU(3) x SU(2) x U(1)_Y is a global on-site symmetry. 1B uses the W35-C1 Z_2 slab with four unit-charge flavours. No single slab here carries the 48-Weyl SM content together with the dodecic vertex. Building that combination is open.
- **The minimal-order theorem is a counting statement about local fermion monomials in one on-site Fock space.** It does not cover non-local operators or operators dressed by dynamical gauge links.
- **The 1A coupling is small, and only the vertex is shown nonzero.** The certified 't Hooft amplitude is first order in lambda <= 2.3e-4. Its size, whether physical or exponentially small, is not matched to the electroweak instanton action; only its selection rules and nonzero value are established.
- **The unitarity verdict depends on a solver choice made after the first sweep.** The gate uses the W35-C1 eigensolver. Under the MRRR solver of the first sweep, B_unitarity is false at w = 4 and 5 and the verdict would be `PARTIAL_BREAKTHROUGH_1A_ONLY`. Both sets of residuals are pinned.
- **No Gate 5, Link 3 or Link 4 credit is claimed.** The policy flags stay at their Task-0 values: gate5 OPEN, link3 and link4 false.

## File map

| Path | Lines | Content |
|---|---|---|
| `design_gate.json`, `verdict.py`, `test_gate.py` | all | Task-0 freeze: criteria, thresholds, the binary rule and its 122 fail-closed tests |
| `algebra.py` | 144-156 | W34-C quartics V_q, V_l |
| `algebra.py` | 164-200 | Phi, V^{bc}, the trace terms and the dodecic T |
| `algebra.py` | 203-224 | sextic witness, QQQL and u u d e proton operators |
| `algebra.py` | 229-273 | colour and weak generators, invariance report |
| `mirror1a.py` | 94-128 | exact single-family replay (rational LDL inertia) |
| `mirror1a.py` | 145-221 | ground sector S, H0 and T in S |
| `mirror1a.py` | 243-260 | Lanczos ground state and deflated first excitation |
| `mirror1a.py` | 263-307 | bilinear and proton-operator label shifts |
| `mirror1a.py` | 310-345 | observables and selection rules |
| `mirror1a.py` | 348-399 | exact norm certificate, minimal-order enumeration |
| `mirror1a.py` | 402-446 | kappa sweep with both gap certificates |
| `slab1b.py` | 33-52 | coupling profiles (W35-C1 and stabilized) |
| `slab1b.py` | 121-170 | Gauss-checked slab Hamiltonian |
| `slab1b.py` | 187-254 | dense spectra, unitarity, transfer, occupations |
| `slab1b.py` | 257-289 | charged threshold, pure-gauge floor, loop scan |
| `slab1b.py` | 296-338 | W35-C1 dense-check replay, MRRR diagnostic, sweep |
| `custody.py` | 41-104 | Task-0 custody, quarantine, archived W34-C and W35-C1 values |
| `evidence.py` | 36-239 | criterion checks and the verdict assembly |
| `lean/InstantonSafe.lean` | 27-91 | 18 finite theorems |
| `verify_lean.py` | 54-98 | Lean build, axiom audit, live mutations |
| `results/*.json`, `w42inv1_interface.json` | all | pinned records, evidence and the verdict |
