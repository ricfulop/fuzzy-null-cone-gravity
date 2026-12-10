# Wave 54 Boundary 2 — finite shells and conditional matter back-reaction

**BOUNDARY2_PARTIALLY_SCOPED.** Sharp classical commutator error is exactly supported on the top compact type. The finite real-$q$ prescription recovers on fixed low compact inputs at large area, although a growing interior band has measurable leakage at finite area. A low longitudinal boost-energy projector retains top-shell states. The conditional, dynamical INV-1 insertion scales exactly as $A^{-1}$. Identifying the finite exchange with the quantum-group intertwiner and deriving a microscopic stress coupling remain open.

## B2a — compact and boost spectral bands

We used $s=2,\frac12$, $\rho=1$, $J=s+N-1$, and $h=-\pi/(A/4+2)$. The Spark grids contain every combination of $A=2^{10},2^{14},2^{18},2^{21},2^{23}$, $N=4,8,12,16,24$, and four profiles. A profile multiplies the boost link ending at zero-based compact shell $i$ by a function of $x_i=\min(1,(N-i)/3)$. The sharp profile is one. The Friedrichs profile is the smooth step $e^{-1/x_i}/(e^{-1/x_i}+e^{-1/(1-x_i)})$. Tukey uses $(1-\cos(\pi x_i))/2$. The Fejér profile is the operator-level Cesàro mean of the three cuts $N,N-1,N-2$, embedded with the same diagonal. Deformation and exchange are applied after this tapering.

Let $P$ retain the sharp truncation and $Q=I-P$. On the algebraic finite-support core,
$$
[PXP,PYP]-P[X,Y]P=PYQXP-PXQYP .
$$
For nearest-neighbor generators these paths have their input and output in the top compact type. The GN boost identity is
$$
[K_x^{(J)},K_y^{(J)}]+iL_z
=i(2J+3)c_{J+1} L_z P_J,\qquad
c_j=\frac{(j^2-s^2)(j^2+1)}{j^2(4j^2-1)} .
$$
Its norm is $J(2J+3)c_{J+1}\sim J^2/2$. The opposite-chiral cross commutator has half that boundary norm. The exact sharp classical exponents are $+2$ in depth and $0$ in area for the edge. The sharp classical interior error vanishes.

For real $q$, the ladder deformation is $\Phi_h(Z)=\sqrt{r_h(l-Z)r_h(l+Z+1)}$ with $r_h(z)=[z]_q/z$. Its $h^{2k}$ coefficient is a polynomial of degree at most $2k$ in $Z$. The two undeformed chiral triples commute before truncation, as do their formal polynomial corrections across chiralities. On the sharp growing band $j\le J-3$, a path visiting the omitted space and returning requires at least five links. The $h^2$ cross-commutator term contains words of length at most four and vanishes on this band. At fixed depth the sharp cross residual is thus $O(h^4)$ on those input columns. At $N=24$ the first two area rungs give slope −3.99 before roundoff. Its fixed lowest-type cross norm stays near $4\times10^{-14}$ across those areas, so this measurement cannot resolve an exponent.

| Graviton commutator statistic | Area slope at $N=24$ | Depth slope at $A=2^{10}$ |
|---|---:|---:|
| Sharp cross, top-three output types | −0.00000470 | +1.80 |
| Sharp cross, growing-band input | −3.99, first two rungs | +5.83 |
| Sharp boost, lowest compact input | −1.99990 | approximately 0 |
| Sharp boost, growing-band input | −1.99985 | +3.68 |
| Sharp boost, edge output from interior inputs | −1.99983 | +3.17 |
| Smooth profiles, cross on growing-band inputs | −1.99986 to −1.99984 | +4.05 to +4.15 |

The table uses the final four area and depth rungs except for the marked two-rung result. Fits are deterministic and the saved summary includes adjacent-rung secant ranges. The sharp edge growth and taper-dependent near-edge leakage make the depth and area limits different questions.

At $A=2^{23}, N=24$ the finite graviton projector $P_{\lvert K_z\rvert\le 1}$ has rank 52, top-shell overlap norm 1, and cross defect 164.94953. The growing compact band has cross norm $1.4\times10^{-12}$ at that point. The stretched state $|J,J\rangle$ is an exact finite eigenvector of $K_z$ with eigenvalue $s\rho/(J+1)$. It supplies a direct example of a top-shell state in the low-energy band. The compact-band and boost-energy projections answer different localization questions.

![Compact and boost spectral projections](figures/commutator_localization.png)

### Exchange

The implementation reconstructs the Wave 46 convention $R=R_A(R_B)_{21}^{-1}$ followed by the flip. Each chiral factor is a diagonal factor times a finite triangular series in a block of conserved total magnetic weight. Triangular substitution implements its exact finite inverse. Pair norms are evaluated in every magnetic block at $N=4,8$, with all-row Gram-column norms for the lowest type and the growing compact band. All depths have a fixed-seed pair witness, near-stretched block lower bounds, and analytic full-space upper bounds. The triple word is the adjacent exchange sequence $010$. It has near-stretched block norms at every depth and full-output Gram-column witnesses on fixed seeds at $N=4,8$. There are no exact full triple norms, exact full pair norms at $N\ge12$, or fixed-seed triple Gram columns at $N\ge12$ in this sweep. The independent Wave 46 regression at $A=128,N=5$ reproduces the full mixed defect near 189.89.

At $N=8,A=2^{10}$, sharp $gf$ has full defect 0.77514, growing-band defect 0.0020063, and lowest-type defect $9.56\times10^{-12}$. At $A=2^{23}$ its full norm is $8.72\times10^{-9}$. At the small area the sharp $ggf$ seed has Gram-column norm $4.86\times10^{-11}$. At $N=24,A=2^{10}$ the sharp $gf$ and $ggf$ lower bounds are $2.8143\times10^4$ and $1.3320\times10^9$. The $gf$ bound falls to $3.1883\times10^{-7}$ at $A=2^{23}$. Last-four area slopes are −2.00532 and −2.01334 for sharp $gf$ and $ggf$, and −2.00153 and −2.00200 with the Friedrichs taper. At the coarse area and depth 24 the fixed $gf$ seed Gram-column defect is $8.92\times10^{-8}$. At the terminal area it is $1.84\times10^{-16}$, at roundoff. The large finite defect occurs on edge inputs. These measurements do not certify a nonzero strict-interior limit.

The first exchange derivative at $h=0$ is skew adjoint, since the two unflipped chiral derivatives are adjoints. At fixed depth this gives a Gram defect $O(h^2)$. A sufficient joint path is $J^2/A\to0$. For bounded $|h|J$, the ladder and Cartan norms are $O(J)$ and the prefactor is within $O(|h|J^2)$ of the identity. The $q$-factorial bound $[n]_q!\ge n!$ and the bound on $q^{nZ}$ give $\|S-I\|\le \exp(C|h|J^2)-1$ for the triangular factor. Neumann inversion controls the inverse along the path. Consequently the finite pair exchange and its fixed-length triple composition have full Gram defects $O(J^2/A)$ on that path. The sharp classical interior identity and $\|\Phi_h-I\|=O(h^2J^2)$ give a sharp interior algebra bound $O(h^2J^4)$. This is a result for the given matrix prescription and joint path. The fixed-$q$ limit, path independence and identification with the genuine quantum-group exchange remain open.

![Full pair norms and edge witnesses](figures/exchange_full_and_interior.png)

### Jacobi measure

In the baseline deformation $K_z$ itself is area independent. In the positive Jacobi gauge its highest-weight lowest-type seed uses $b_j=s^2/[j(j+1)]$ and $a_j=\sqrt{(j^2-s^2)c_j}$. Put $a=s+\frac12$, $b=\frac12$. The normalized radial wavefunction in $u=\log r$ is proportional to $e^{(2a-i\rho)u}(1+e^{2u})^{-(a+b-i\rho)}$. Substitution of $t=e^{2u}$ in the Fourier transform gives the seed density
$$
\frac{|B(a-i(\rho+\lambda)/2,b+i(\lambda-\rho)/2)|^2}{4\pi B(2a,2b)}.
$$
This is a rescaled continuous Hahn weight. The first five moments agree with the sharp tridiagonal calculation within $1.5\times10^{-14}$. Since $a_j\sim j/2$, the Carleman reciprocal sum diverges. The finite compressions agree eventually on each finite-support vector, so they converge in the strong resolvent sense to the essentially self-adjoint Jacobi operator. The measured error compares the discrete eigenvector-weighted seed measure at five fixed nonreal resolvent arguments. [DLMF Hahn weights](https://dlmf.nist.gov/18.19), [DLMF recurrences](https://dlmf.nist.gov/18.22).

Sharp resolvent error falls from 0.32138 to 0.07131 for the graviton and from 0.29297 to 0.06215 for the fermion. The Friedrichs graviton error reaches 0.00475 at depth 16 and rises to 0.00995 at depth 24. The quantum-Lorentz Haar Plancherel density is a measure on representation labels. The tensor product decomposition also has an Askey–Wilson measure. Identifying either with an observable of these truncated matrices requires an operator and intertwiner correspondence. [Haar Plancherel theorem](https://arxiv.org/abs/q-alg/9710022), [Tensor product decomposition](https://arxiv.org/abs/math/9910147).

## B2b — dynamical Hamiltonian insertion

The stabilized width-two INV-1 Gauss block has dimension 480. Its integer reconstruction separates fermion hopping and mirror terms $F$, electric flux $E$, and plaquette dynamics $B$. The Gauss constraint and Hermiticity hold exactly. The Hamiltonian $H=F+E+B$ reproduces the stabilized neutral gap 1.166277859729. Choose the finite lapse family $H(\ell)=H+\ell(F+2E+3B)$. Its derivative $T=F+2E+3B$ has norm 8.788626737872. The integer commutators $[H,T]$ and $[F,E+B]$ each have max-entry magnitude 14000 in units where the Hamiltonian matrices are multiplied by 100. This is a noncommuting matter/gauge operator insertion on the finite slab.

We added $(4\pi/A)I_{\rm geom}\otimes T$ to the longitudinal boost at each site of the geometry word, with one shared matter block. The operator increment norm is exactly $4\pi |w|\|T\|/A$ in all five words. The change in the $L_x,K_y$ relation is the same magnitude, since only its $K_z$ term changes. The fitted exponent is −1.000000, in agreement with exact factorization. For this fixed placement, a nonzero $T$ makes the first-order deformation a non-cocycle on the classical interior. It remains open whether another lapse or a coordinated deformation of the other generators cancels that term.

The INV-1 slab has $\mathbb Z_2$ gauge dynamics. The Standard Model trace check separately lifts $T$ by the identity on three complete left-handed 16-component multiplets. The operator-valued sums for $SU(3)^3$, $SU(3)^2Y$, $SU(2)^2Y$, $Y^3$ and the mixed gravitational $Y$ vanish exactly. The perturbative $SU(2)$ cubic invariant vanishes and the doublet count is even. Removing $e^c$ produces nonzero $Y$ and $Y^3$ sums. These checks establish the cancellation for the representation lift. A microscopic $SU(3)\times SU(2)\times U(1)$ stress-energy insertion, the gravitational trace anomaly and full Ward identities remain outside this test.

![Jacobi spectral error and conditional matter scaling](figures/seed_spectrum_and_matter.png)

## Verification and custody

Lean 4.36.0 checked 27 Pure-Init theorems with zero imports, admissions, warnings or axiom dependencies. All 27 false-conclusion mutations failed in their targeted declarations. The mechanical results concern signed-path compression identities, product and cut bounds, permutation and shear Gram tests, and exact multiplet arithmetic. The analytic GN, spectral and real-$q$ statements above are outside the finite Lean model.

The [read-only Lean reference record](results/lean_reference_pins.json) pins three source slices. Physlib relates essential self-adjointness to the closure and implements state-dependent spectral measures. TauCeti's finite spectral measure gives the normalized empirical trace measure, whereas this calculation uses a single cyclic seed. The references were consulted without writes or imports into the Pure-Init module.

Spark run **36124769-4095-4bb7-84da-77f80549dddc** took 44 s using snapshot **e163b208d173b9cf91091341479fcc7413bd4c64**. Run **13f7bb57-0176-40c9-a532-540aeb9b9346** took 4 min 58 s using snapshot **18a513b0052707fa031c7d21b0e7c2d416f8935a**. Both were single-parent slim snapshots, 26188 and 26338 gzip bytes, and remained outside the research ancestry. Peak RSS was respectively 228304 and 449524 KiB. Minimum available host memory was 114680300 and 111375748 KiB. Both used one CPU worker, two threads per BLAS/OpenMP setting, and zero paid spend. Both full stdout completions and compressed and decoded SHA-256 digests were verified.

The local branch is **research/wave54-b2-sl2cq-decoupling-dynamical-2026-12-10**, based at **b50525048a8bd52d5964c599cd2cb1967f596fcb**. The Task-0 freeze is **9f0c84c3314f22e4bcfab7dc60ff62ff786bafcc**. The specified quarantine ID containing **a2850** is absent as an object and absent from reachability. The near-match containing **a28f50** from the older INV-1 record was also checked and is outside the branch ancestry.

[Initial grid](results/sweep.json) · [Supplement](results/supplement.json) · [Fits and verdict](results/summary.json) · [Formal audit](results/lean.json) · [Figure audit](results/figure_audit.json)
