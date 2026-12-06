# Derivations and primary-source checks

## Exact classical saddle for a signed quadratic mass

Take mostly-plus target signature and normalize the soft bosonic action by
$$
S_0 = g^{-2}\operatorname{Tr}\left(
-\tfrac14[X_A,X_B][X^A,X^B]+\tfrac{m^2}{2}X_AX^A\right),
\qquad m^2=-3\Omega^2,\quad \Omega=R^{-1}>0 .
$$
The unmodified Lorentzian IKKT fermions vanish on the background. The bosonic term breaks the maximally supersymmetric action. The parameters and the classical real Hermitian section are fixed before varying. This branch uses the momentum projection, as in the four-coordinate construction of Sperling and Steinacker. [Sperling–Steinacker, Eq. (4.7), p. 25](https://www.alphaxiv.org/pdf/1901.03522?page=25)

Choose a unitary $\mathfrak{so}(4,2)$ doubleton $\mathcal H_n$ with $n\ge 5$, and two nontrivial compact irreps $V_{j_1},V_{j_2}$, with either $j_i$ a positive half-integer. Let
$$
\bar X^\mu=\Omega M^{\mu4}\otimes1\otimes1,\qquad
\bar X^{3+i}=a\,1\otimes J_i\otimes1,\qquad
\bar X^{6+i}=a\,1\otimes1\otimes L_i,\qquad
a^2=\tfrac32\Omega^2,\quad i=1,2,3.
$$
The Hilbert space is the untruncated doubleton tensor the two finite compact factors. The operator EOM are identities on the common invariant core of algebraic doubleton vectors tensored with the compact irreps. The classical variational statement can be defined by finite-rank Hermitian variations supported on that core, taking trace differences relative to the background. Trace manipulations with a variation involve finite rank and are legitimate on this core. The background action itself is extensive and its absolute trace is left formal. A hard truncation of the noncompact generators would introduce commutator boundary terms, so no such truncation is used. This prescription specifies the classical variational problem. It supplies no quantum trace regulator or boundary prescription across the bounce. [Doubleton representation and Hermitian generator conventions, p. 9](https://www.alphaxiv.org/pdf/1806.05907?page=9)

For distinct $\nu,\mu$, the metric-contracted nested bracket $[M_{\nu4},[M^{\nu4},M^{\mu4}]]$ equals $M^{\mu4}$ with no sum. The contribution vanishes at $\nu=\mu$. Each compact triple has $\sum_i[J_i,[J_i,J_k]]=2J_k$, and mixed commutators vanish identically. Consequently the quartic contribution is $3\Omega^2\bar X^A$ in all ten directions, including time. The quadratic term cancels it exactly. Relative residual zero holds coefficient by coefficient in the Lie algebra as well as for every tested matrix element on the invariant core. The first two rows of the numerical ledger use exact integer and rational arithmetic.

At $\Omega=0$, the static commuting product instead obeys $\sum_i[K_i,[K_i,K_j]]=0$. Pairing each equation with $K_j$ and taking the finite trace gives a sum of Hilbert–Schmidt squares of all compact commutators. Every commutator must vanish. This argument has no bearing on the classically rotating compact solutions of Manta–Steinacker. Their Eqs. (3.16)–(3.18) are semiclassical coupled equations with a time-dependent compact factor, and their quantum stabilization discussion leaves the full matrix residual to be established. Battista–Steinacker obtain stabilization and background evolution in a reduced late-time Lagrangian and potential treatment. [Manta–Steinacker, p. 9](https://www.alphaxiv.org/pdf/2509.24753?page=9) · [Manta–Steinacker, pp. 26–27](https://www.alphaxiv.org/pdf/2509.24753?page=27) · [Battista–Steinacker, pp. 20–21](https://www.alphaxiv.org/pdf/2310.11126?page=20)

## Exact alternative for the bosonic polarized continuation

Wick rotate a target direction within the unpolarized seven and keep the Myers triple purely spatial, with real $\Omega$. The specified classical model uses the resulting Lorentzian bosonic polynomial on Hermitian matrices. The quartic and unpolarized mass contractions acquire the Lorentz metric. With the convention of the polarized matrix action, the EOM coefficient in the seven is $m_U^2=\Omega^2/32$. In the compact triple it is $m_K^2=3\Omega^2/32$ and the extra term is $(i\Omega/2)\epsilon_{ijk}[X_j,X_k]$. The Euclidean saddle and the dual Euclidean spacetime in the polarized paper carry different signature conditions. [Hartnoll–Liu, Eqs. (3), (8)–(15)](https://www.alphaxiv.org/pdf/2409.18706?page=6) · [Lorentzian continuation discussion, p. 32](https://www.alphaxiv.org/pdf/2409.18706?page=32)

Set four of the seven unpolarized directions to $rM^{\mu5}\otimes1$ with $r^2=\Omega^2/96$, and set the other three to zero. Take the compact triple $1\otimes aJ_i$ in a nontrivial irrep. As $\eta^{55}=-1$, the quartic coefficient in the four directions is $-3r^2$ and the unpolarized mass cancels it. The compact equation reduces to
$$
\left(2a^2-\Omega a+\tfrac{3\Omega^2}{32}\right)X_i=0,
\qquad a=\tfrac{3\Omega}{8}\ \text{or}\ \tfrac{\Omega}{8}.
$$
The cross terms and the three inactive EOM vanish. The position-projected fiber-averaged probe metric is Lorentzian for $\cosh^2\eta>3$. This supplies an algebraic stationary point and a late Lorentzian region, with the same classical finite-rank prescription. The metric of the projected scalar probe alone does not determine the propagation of all components of $X$. [Sperling–Steinacker, Eq. (6.14), p. 49](https://www.alphaxiv.org/pdf/1806.05907?page=49)

## Quadratic matrix action and the two Ward identities

Use $D_A=\operatorname{ad}\bar X_A$, $C^{A}{}_{B}=[\bar X^A,\bar X_B]$, and $\Box=D_BD^B$. Linearizing the nested bracket by Leibniz and Jacobi gives the full signed-mass tree operator before gauge fixing
$$
(\mathcal H a)^A=(\Box+m^2)a^A
+2[C^{A}{}_{B},a^B]-D^A D_B a^B .
$$
The norm pairing for the quadratic action is the target-metric trace form $\tfrac{1}{2g^2}\operatorname{Tr}a_A(\mathcal H a)^A$. The gauge fixing $D_Ba^B=0$ removes the last term from the background Feynman gauge kernel $B$. The Faddeev–Popov operator is $\Box$ and the tree chiral fermion operator is $Q=\Gamma^A D_A$. For the polarized bosonic continuation, substitute the direction-dependent masses in $\mathcal H$ and add $i\Omega\epsilon_{ijk}[a_j,\bar X_k]$ for a compact output $i$. This is the variation of the full bosonic Myers term. Index contractions and the metric are fixed by the action, so the formulas keep all target components.

Conjugation covariance gives $\mathcal H([\Lambda,\bar X])=[\Lambda,E(\bar X)]$, which vanishes at the saddle. This is an exact matrix Ward identity, with no large-$n$ replacement in its derivation. The corresponding identity at one loop requires a consistently regulated gauge-invariant effective action, background stationarity, and gauge-compatible source and operator reductions. The metric response has its own test. In a local flat limit the conserved-source pole must have numerator proportional to $T^{\mu\nu}T'_{\mu\nu}-TT'/2$ and project to the two radiative helicities. In particular the presence of the matrix Ward identity does not determine the trace coefficient. The projected gauge transformations in the tree metric sector of the momentum solution have the volume-preserving restriction. [Sperling–Steinacker, §§5–6, p. 39](https://www.alphaxiv.org/pdf/1901.03522?page=39)

## Tree spectrum and source overlap

For the momentum saddle, the mixed background flux vanishes. Write $a^\mu=A^\mu\otimes1\otimes1$. Compact derivatives, compact flux terms and tree mixings with $a^i$ vanish on this spacetime block. The trace inner product equals the four-dimensional pairing times the positive compact dimension. The gauge-fixed kernel, constraint and null-gauge quotient therefore restrict exactly to the four-dimensional calculation of Sperling–Steinacker and Steinacker. The latter gives physical towers, including generically two mode families parametrized by wave functions with $\Box\phi^{(s)}=0$ (with exceptional cases and the finite fiber cutoff). This equation is a statement about tree representation modes on FLRW. There is no exact time-translation-invariant pole mass to assign to it on the whole background. The known solution exhibits the two Ricci-flat wave modes, other physical metric modes including a scalar, and light higher-spin degrees of freedom. The positive-norm result concerns the reduced tree modes, under the published mode-space assumptions. A Faddeev–Popov ghost or the sign of an unreduced frame inverse slope is not a gauge-invariant ghost test. [Sperling–Steinacker, §6](https://www.alphaxiv.org/pdf/1901.03522?page=39) · [Steinacker, §§6.3–7](https://www.alphaxiv.org/pdf/1910.00839?page=29)

There are also six exact compact-trace scalar fluctuation directions $a_i=\varphi_i\otimes1\otimes1$ on the soft branch. For each compact output the partial trace of $[\Lambda,\bar X_i]$ vanishes, so this block is gauge invariant at linear order. It obeys $(\Box_4-3\Omega^2)\varphi_i=0$, has the spatial target-sign kinetic term, and has zero direct vertex for the compact-neutral scalar probe below. The negative bare coefficient is present on shell. Its cosmological effect and loop shifts require the corresponding boundary-value problem. These compact trace scalars are distinct from the extra spacetime metric scalar.

For compact harmonics of the soft branch, the scalar internal Laplacian is $a^2[\ell_1(\ell_1+1)+\ell_2(\ell_2+1)]$. This follows from the two adjoint $\mathfrak{su}(2)$ Casimirs. Its singlet eigenvalue and the internal flux superoperator both vanish independently of the fiber spin. This exact tree statement also applies when $s=3,4$ are included in the four-dimensional tree mode analysis. It gives no value for an interacting physical pole. The position embedding in the polarized branch has a different kinetic operator. The momentum-embedding mode classification is not applied to it.

For a minimal, compact-neutral scalar probe with action $-\tfrac12\operatorname{Tr}[X^A,\phi][X_A,\phi]$, the linear matrix source is $J_A=-[\phi,[\bar X_A,\phi]]$. Its compact components vanish exactly for $\phi=\varphi\otimes1\otimes1$. In the semiclassical momentum projection, $\{t^\mu,\varphi(x)\}=(x^4/R)\partial^\mu\varphi$ is fiber degree zero and the base Poisson tensor has fiber degree one. The outer bracket of the two base functions then has fiber degree one. The fiber trace projects the direct linear vertex onto $A^\mu\in\mathcal C^1$. This gives a leading selection rule for a specified probe. Physical spin labels arise after resolving the frame constraints and are not identical to fiber polynomial degrees. Finite noncommutative effects, arbitrary matter couplings and one-loop operator mixing are outside this selection rule. [Steinacker, Eqs. (7.1)–(7.5)](https://www.alphaxiv.org/pdf/1910.00839?page=29) · [Steinacker–Tran, soft and gravitational couplings](https://www.alphaxiv.org/pdf/2311.14163)

## One-loop operator and the missing physical calculation

At fixed regulator, write the formal soft-mass one-loop determinant in terms of $B$, $C=\Box$ and $Q$. Up to the contour-dependent phases and prefactor, its logarithms carry weights $(1/2,-1,-1/2)$ for the real vector determinant, complex Faddeev–Popov determinant and chiral Pfaffian of the first-order antisymmetric fermion operator. If the latter is expressed via a squared spin operator, the weight becomes $-1/4$ with the phase tracked separately. The gradient and Hessian of each $\operatorname{Tr}\log L$ follow by differentiation on the specified invertible subspace:
$$
\delta_a\operatorname{Tr}\log L=\operatorname{Tr}(L^{-1}\delta_aL),\qquad
\delta_b\delta_a\operatorname{Tr}\log L=
\operatorname{Tr}\big(L^{-1}\delta_b\delta_a L-
L^{-1}\delta_b L\,L^{-1}\delta_a L\big).
$$
Add these Hessian terms to the tree action at the shifted background, and then reduce the gauge and constraint directions. If $U$ is the conserved-stress-to-matrix source map, the relevant exchange is the boundary-prescribed $U^\dagger K_{\rm phys}^{-1}U$. On FLRW one needs a specified curved-space Green function or a controlled local spectral approximation with its time window and scale hierarchy.

The loop cancellation used for the commonly quoted induced Newton coefficient assumes undeformed IKKT operators. In our signed bosonic mass model the vector determinant is shifted by $m^2$ but the ghost and fermion determinants are not. At high virtuality the linear mass insertion is $\tfrac12\operatorname{Tr}_{10}\operatorname{Tr}(m^2\Box^{-1})=-15\Omega^2\operatorname{Tr}\Box^{-1}$, apart from the common contour factor and with further insertions omitted. This checks the mismatch in the determinant, not the sign of the induced Einstein term. It provides no regulator-independent value of the trace or of the shifted Newton coefficient. [Steinacker, one-loop determinant and induced gravity](https://www.alphaxiv.org/pdf/2303.08012) · [Manta–Steinacker–Tran, Eq. (3.49) and its approximations, p. 21](https://www.alphaxiv.org/pdf/2411.02598?page=21)

Steinacker's local effective analysis includes extra non-Ricci-flat branches and studies additional terms that can stabilize their dispersion. Its illustrated kernel is not a complete evaluation of the regulated operator and source map for either exact saddle here. Kumar–Steinacker derive modified Einstein equations with additional geometric terms, without supplying this pair of reduced sourced spectra. A positive induced Einstein term, a light tree tower, and a zero compact Casimir cannot decide the quantum pole question separately. [Steinacker, §§3.3 and 4.2](https://www.alphaxiv.org/pdf/2601.08031?page=25) · [Kumar–Steinacker, modified Einstein equations](https://www.alphaxiv.org/pdf/2312.01317)

The missing inputs are a quantum trace and contour prescription for the noncompact background, a stationary one-loop background with certified residuals, and the compatible constraint and stress-source reduction including the compact and higher-spin sectors. The frozen evidence table leaves the associated physical quantities absent. The exact classical saddle predicate is true for the signed soft deformation with finite-rank domain variations. Retiring the entire class would additionally require an obstruction covering other admissible quantum saddles and deformations.

## Prior tracks and verification scope

The W26-2C report in the shared artifacts matches the report at `1f496948` (SHA-256 `33d403a93adae01d3bb7a9da4b66523347d021b257625f1dc26941e01e24b11e`). Its positive mixed term, flat-space Fierz–Pauli control, and rigid-product zero internal Laplacian contribution are conditional baselines. Its scalar Laplacian proxies are not used as pole data. Primary paper identities and passages above were checked against alphaXiv full PDF excerpts. W26-1's coupled-channel positivity certificate is scoped to a separate weakly coupled tree-level dispersion problem, with the full Link 1 pass open.

Lean verifies finite Lie-bracket coefficients, the polynomial cancellations and the decision predicates shown in its source. It does not verify analytic properties of the unitary representation, completeness of the physics mode basis or a quantum pole computation. The replay uses exact Python integer and rational arithmetic for the coefficients. It checks all off-diagonal coefficients of the two spacetime brackets, compact contractions, both polarized radii and the frozen file hashes.
