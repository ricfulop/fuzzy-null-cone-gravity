# W43-XINV1 independent audit of the instanton-safe mirror and stabilized slab

**Frozen verdict: `AMENDED`.** Both finite constructions pass their physical checks. The first SciPy sweep exceeds the frozen numerical ceiling at widths 4 and 5. The full-space gap argument also needs the signed-coupling correction below.

The two finite constructions are independently reconstructed below. Mechanism 1A has 48 fermion modes and a full Fock dimension of $2^{48}$. It is a zero-dimensional model with global colour, weak and hypercharge symmetries. Mechanism 1B is a separate open Z₂ slab with one periodic physical site. Its finite-width gap data cover widths 2 through 5. The analytic slab floor applies to the pure loop-gauge chain. The coupled infinite-width and continuum limits remain open.

## Probe 1. Custody and scoring

The audit starts at `41c9103d4139b2107d9999b92626c6f3e0ee792d`. It checks the W42 Task-0 files from `010e038ae835447b7594fe9efb8137da15f15f8f` and the audit target at `f159fb345e431e90adbe01d18fabfbcd9ffb16f7`. The independent verdict criteria were committed at `929c211dce48f8b9a0385783e59e09c004cf99a0` before any live replay or independent probe. The frozen decision requires physical verification and scores the first-sweep numerical criterion separately. The first-sweep result remains subject to its original entrywise ceiling after a solver change.

All three frozen W42 files are byte-identical to the pinned freeze, and all 25 target files are byte-identical to the committed mirror. The manifest and hygiene scan passed. Each quarantined ancestry check exited 1. The live target replay regenerated 10/10 files byte for byte. Target pytest passed 153/153 under warnings-as-errors, and target Lean passed 18 theorems with zero warnings or `sorry` and 18/18 rejected mutations. The preserved subprocess receipts are in [results/target](results/target/).

The independent calculations use local CPU with one BLAS thread and Lean with `-j1`. Cloud and GPU spend were zero. The independent Python code reads W42 output records and Git blobs as data and can execute the pinned target entry points in subprocesses.

## Probe 2. On-site mirror

### Exact algebra and degree

For a monomial, write $b=3\Delta B$, $\ell=\Delta L$ and $d=d_q+d_\ell$, where $d_q,d_\ell$ count its quark and lepton operators. Then $|b|\le d_q$, $|\ell|\le d_\ell$, and $d\equiv b+\ell\pmod 2$. Colour neutrality gives $b=0\bmod 3$, lepton triality gives $\ell=0\bmod 3$, and even fermion parity gives $d=0\bmod 2$. A nonzero odd $\ell$ requires at least three lepton operators and an odd multiple of three in $b$, which requires at least three quark operators. A nonzero even $\ell$ alone needs at least six operators. Thus $d\le5$ conserves $L$. The gauge-singlet sextic built from $u^cu^cd^ce^c\nu^c\nu^c$ spans two families in its neutrino factors and has $(b,\ell)=(-3,-3)$. Its adjoint realizes the opposite charges. Exact $B-L$ instead imposes $b=3\ell$, giving $d\ge12$. The dodecic attains this bound.

The three-family trace was expanded by colour-ordering each weak tensor, then contracting the three weak tensors. It gives 576 distinct exterior monomials with absolute coefficients 8, 24 and 72. Each of the six colour root generators and two weak root generators gives an identically zero signed exterior polynomial. The two colour diagonal weights and the weak diagonal weight vanish. The monomials carry $6Y=0$, $b=9$, $\ell=3$. The quartics have zero $b$ and $\ell$, so both $B-L$ and lepton triality are exact at finite coupling. All 48 same-family `QQQL` and 9 `uude` monomials and their adjoints have zero projection within the triality-zero sector. The same selection rule applies when the family indices vary. A transition with $|\Delta B|=1$ needs $|\Delta L|=1$ by $B-L$, which violates triality.

### Full-space bound and signed coupling

On the 256-state active local Fock space for each weak tensor component, exact rational congruences show $48I-V^*V\succeq0$ for the two weak diagonal tensors and $24I-V^*V\succeq0$ for the two off-diagonal tensors. Each upper bound is attained on a constant vector in a connected Gram block. Even degree makes the embedding into each complete family norm-preserving. In the trace two terms have three off-diagonal tensors and six terms have one off-diagonal and two diagonal tensors. The triangle bound for $T+T^*$ is
$$
2\sqrt{24}(2\cdot24+6\cdot48)=1344\sqrt6<3293<3300.
$$

Rational inertia on the full 4096-state quark operator counts one eigenvalue below each of $-17/2$ and $-15/2$, across 1,523 components with maximum dimension 32. The quark gap is strictly greater than one. The local lepton term couples the empty and fully occupied lepton states, giving a simple ground state at $-1$ and excited levels at $0$ and $+1$. The full unperturbed three-family Hamiltonian has a unique ground state of energy $s=3e_0$, definite $L=0$ and gap one. The perturbation norm is at most $|\kappa|$. Weyl bounds $E_1(H)\ge s+1-|\kappa|$. The unperturbed ground state is a trial vector with unchanged mean energy because $T$ shifts $L$ by three. Thus $E_0(H)\le s$, and the global gap is at least $1-|\kappa|$ on $|\kappa|<1$.

**Signed-coupling amendment.** The published $1-\kappa$ inequality holds on $0\le\kappa<1$. For a negative $kappa$, take the two-dimensional span of the unperturbed ground state and an unperturbed excitation of energy $s+1$ obtained by replacing a family lepton ground state with one occupied $L$ mode. The vectors carry $L=0,1$. The compression of $T+T^*$ to this span is zero, so min-max gives $E_1(H)\le s+1$. Weyl gives $E_0(H)\ge s-(3293/3300)|\kappa|$. Consequently the gap is at most $1+(3293/3300)|\kappa|<1-\kappa$ for every negative $kappa$. Rotation by $\exp(i\pi L/3)$ also establishes that the spectrum is even in $kappa$.

### Independent sector spectrum

The direct bitstring wedge action yields 518,010 invariant states, with single-family block sizes $1,40,112,40,1$. There are 9,083,712 nonzeros in $H_0$ and 172,800 in the raising triangle $T$. The block containing the unperturbed ground state is included. Its complementary sectors have energies at least $s+1-|\kappa|$, whereas the unperturbed trial state belongs to the reconstructed sector and bounds its ground energy by $s$. Lanczos finds the ground state and, after shifting only that state, the lowest orthogonal level. All 1,128 independent off-diagonal normal and 1,128 anomalous bilinears shift the sector labels out of the sector. Their expectations and those of their adjoints vanish identically. The diagonal occupations are checked separately.

| Coupling | E0 | Sector gap | Full gap floor | abs(T expectation) | Lepton commutator norm | Max centered occupation |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | -29.2336879396 | 2.000000000 | 1.00 | 3.885e-19 | 2.995e-30 | 3.11e-15 |
| 0.25 | -29.2336879674 | 1.999999938 | 0.75 | 0.0003663 | 0.002702 | 2.22e-15 |
| 0.5 | -29.2336880506 | 1.999999754 | 0.50 | 0.0007326 | 0.005404 | 6.44e-15 |
| 0.75 | -29.2336881894 | 1.999999445 | 0.25 | 0.001099 | 0.008106 | 4.44e-15 |

The largest eigenpair residual across both levels and all couplings is 1.72e-12. The ground-state residuals are smaller than the full-space gap floors by more than eleven orders of magnitude. This separates the smallest nonzero Ward observables from eigenvector error on these checks.

## Probe 3. Gauss-law slab

The loop electric coefficient is $7/5$, the transverse profile is $(7/20)(2/5)^s$, and the plaquette coefficient is $9/50$. Each two-particle Slater determinant fixes every transverse electric link by the unique solution of the open-chain Gauss recursion with the prescribed endpoint charges. Each of the $w$ loop flux bits remains free. The exterior-power lift of the Wilson hopping graph, wall-pair exchange, plaquette flips and diagonal electric terms give an exactly symmetric integer-scaled matrix. Each term was checked against the divergence equation at every slice. The loop-number commutator has nonzero entries, so loop flux evolves dynamically. The coupled neutral gaps come from all flavour blocks, and the charged threshold is the centered one for the prescribed addition/removal flavour sectors.

After a local basis rotation the pure-gauge chain has transverse field $h=7/10$ and nearest-neighbour Ising coupling $J=9/50$. Using open-chain Majoranas $a_s=(\prod_{r<s}Z_r)X_s$ and $b_s=(\prod_{r<s}Z_r)Y_s$ reduces this chain to a quadratic coupling with off-diagonal block $hI\pm JS$, where $S$ is the open shift. Its many-body first gap is $2\sigma_{\min}(hI\pm JS)$. The reverse triangle inequality gives $\|(hI\pm JS)x\|\ge(h-J)\|x\|$ since $\|S\|\le1$. This proves the pure-gauge floor $2(h-J)=26/25$. Transfer positivity follows from real eigenvalues and $\min\operatorname{spec}(e^{-0.2H})=e^{-0.2E_{\max}}$.

| Width | Basis dimension | Neutral gap | Charged threshold | Left occupation | Min. transfer eigenvalue | Pure-gauge gap |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 480 | 1.166277860 | 1.616265182 | 5.554e-05 | 0.301514069 | 1.231523999 |
| 3 | 2,208 | 1.121806145 | 1.277790338 | 5.197e-08 | 0.206799698 | 1.157793753 |
| 4 | 7,936 | 1.097839707 | 1.110912532 | 4.23e-11 | 0.150925832 | 1.119490923 |
| 5 | 24,960 | 1.083194192 | 1.020762244 | 3.152e-14 | 0.112053456 | 1.097151829 |

The width-5 to width-4 neutral gap ratio is 0.986659696.

### Eigensolver test

The same independently assembled flavour blocks and diagonal rounding order were given to the default SciPy and NumPy solvers. Both used $U=VDV^{\mathsf T}$ at time $t=0.73$, with $D_{jj}=e^{-itE_j}$. We record the maximum absolute entry of $U^*U-I$, the corresponding metric for $V^{\mathsf T}V-I$, and the Frobenius norm as an upper bound on the spectral norm of the Gram defect. The exact identity for any real square $V$ and unit-modulus $D$ is
$$
U^*U-I=(VV^{\mathsf T}-I)+VD^*(V^{\mathsf T}V-I)DV^{\mathsf T}.
$$
The identity was checked on seven spread columns of each block, together with the full Frobenius eigenpair equation residual normalized by $\|H\|_F$. A separate sparse exponential action and its inverse were checked on seven spread basis columns of each solver's worst block. Exact symmetry on the complete Gauss basis proves that $\exp(-itH)$ is unitary. The finite precision defects characterize spectral reconstruction in a numerically nonorthogonal eigenbasis plus rounding of the propagation operations.

The solver change was disclosed after the first sweep. In the archived SciPy results, the width-4 and width-5 values $3.0708768861\times10^{-13}$ and $9.0690988088\times10^{-13}$ fail the fixed $10^{-13}$ ceiling. The archived NumPy maximum is $8.2156503822\times10^{-15}$. Exact unitarity and a first-sweep numerical miss are therefore compatible.

| Width | SciPy unitarity | SciPy Gram max entry | NumPy unitarity | NumPy Gram max entry |
|---:|---:|---:|---:|---:|
| 2 | 3.81171e-14 | 1.92847e-13 | 2.44249e-15 | 2.88658e-15 |
| 3 | 6.82496e-14 | 3.52063e-13 | 3.9968e-15 | 4.21885e-15 |
| 4 | 3.07088e-13 | 4.64541e-12 | 7.77156e-15 | 6.43929e-15 |
| 5 | 1.35407e-12 | 6.30463e-11 | 8.54872e-15 | 1.33227e-14 |

The two independent LAPACK sweeps use the sparse rounded matrix. At width 4 the matrix agrees byte for byte in its entries with the pinned target. At width 5 SciPy sparse division by 2,500 multiplies by a floating reciprocal. This shifts each of the 99,840 plaquette entries by one ULP, or 2.7755575616e-17. Rounding the coefficient -9/50 once gives zero entry differences against the target matrix. The independent width-5 residual is 1.35407e-12 with SciPy and 8.54872e-15 with NumPy. These values differ from the pinned width-5 values on account of the input rounding. Both measurements preserve the same decision on the 1e-13 ceiling. Repeating the full width-5 paired eigensolver audit on the entry-matched independent matrix reproduced the pinned numbers exactly. SciPy gave residual 9.069098808838788e-13 and Gram defect 3.893932478115879e-11. NumPy gave residual 8.215650382226158e-15 and Gram defect 1.132427485117660e-14.

The maximum normalized eigenpair equation residual is 6.88e-15. The maximum Gram identity error on the checked columns is 6.49e-15, and the maximum independent exponential round-trip error is 1.71e-15. At width 5 the SciPy Gram defect reaches an entrywise maximum of 6.3e-11 and a Frobenius norm of 1.09e-10.

The replay environment used Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, Matplotlib 3.10.6, pytest 8.4.2 and Lean 4.36.0. On this build the real symmetric SciPy default is LAPACK `evr` (MRRR), and NumPy uses `_syevd` (divide and conquer).

## Reproduction

Run the commands from this directory within the repository. The independent replay sets the BLAS thread limits and compares its five result records and four figure exports byte for byte. Its custody record parses the saved transcripts from the pinned W42 subprocesses. The pytest suite checks the input-rounding audit and the frozen rule. The target replay command can separately regenerate those transcripts. The Lean verification covers charge counting, charge witnesses, norm and gap arithmetic, and Gauss dimensions. The Python checks and the derivations above provide the exterior-algebra, finite spectra and operator results.

```sh
python3 -B reproduce.py --check
python3 -B -m pytest -p no:cacheprovider -W error
python3 -B lean_verify.py
python3 -B rounding.py --paired
python3 -B reproduce.py --target-live
```

The independent check regenerated 9/9 computed files byte for byte. Its warnings-as-errors suite passed 36/36 tests. The independent Lean 4.36.0 verifier checked 11 pure-Init theorems, with zero warnings or `sorry` and 11/11 rejected live mutations. Both figures were visually inspected in raster and PDF renderings. The PNG exports are 300 dpi and both PDFs embed only Arial.

The figures show deterministic finite-matrix results. The first figure's Ward observables omit the zero-coupling control shown in the table. The second shows the finite neutral gap, the pure-gauge gap, and the paired numerical residuals against the original ceiling.

[Mirror gap and Ward observables](figures/mirror-gap-and-ward.pdf) · [Slab gaps and eigensolver defects](figures/slab-gap-and-solvers.pdf)
