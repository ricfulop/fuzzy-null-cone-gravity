# W26-3B · Smooth heterotic tetraquadric and moduli

**OBSTRUCTED for the published split BCL candidate with a trivial hidden bundle and the frozen single-condensate potential.** This model gives canonical hypercharge, three chiral families and one cohomologically massless Higgs pair. An extra visible Abelian vector remains massless at the split point. The single-condensate potential has at least two continuous physical axion directions and admits no isolated all-moduli vacuum in the audited domain. The non-Abelian BCL deformation, different hidden bundles and extra superpotential terms are outside this verdict.

## Candidate

The visible pair is the smooth tetraquadric, of degree $(2,2,2,2)$ in $(\mathbf P^1)^4$, divided by the freely acting group $\Gamma=\mathbb Z_2\times\mathbb Z_2$, and the five linearized line bundles of BCL Eq. (5.5). The generators are simultaneous sign flip and simultaneous swap. The five equivariant twists are trivial in the natural tensor-product lifts. The Wilson characters are $W_2=(0,1)$ and $W_3=(0,0)$. The hidden bundle is trivial and the Bianchi deficit is assigned to effective five-brane curves. The same explicit 41-term invariant polynomial, seed 20261203, is used throughout. [BCL, §§4–6](https://www.alphaxiv.org/abs/1404.2767v2)

Primary PDF pages were read through alphaXiv. BCL pp. 9, 13–15 and 18–19 specify the cover, quotient, visible charges, Wilson projection and scope of the perturbative proton statement. Anderson–Gray–Lukas–Palti give the line-bundle construction and axionic charge matrix. The Braun–He–Ovrut–Pantev Schoen model was checked for context. It has a different visible bundle, an extra $U(1)_{B-L}$ and two Higgs pairs in the source consulted. [AGLP scan](https://www.alphaxiv.org/abs/1106.4804v2), [AGLP effective theory, §§2–3](https://www.alphaxiv.org/abs/1202.1757v1), [BHOP, §1](https://www.alphaxiv.org/abs/hep-th/0502155v3)

| Gate | Exact result or evidence | Status |
| --- | --- | --- |
| Visible spectrum | $h^\bullet(Y,V)=(0,3,0,0)$, three MSSM families, one Higgs pair, zero Higgs triplets and other chiral SM-charged exotics | Pass |
| Effective integral Bianchi identity | Cover pairings $(24,24,24,24)=(24,8,20,12)+(0,0,0,0)+(0,16,4,12)$ | Pass |
| Interior slope polystability | $t=\lambda(1,1,1,1)$ with $\lambda>0$ | Pass |
| Eliminate extra visible $U(1)$ | A massless generator $\theta=(-4,1,6,1,-4)$ survives | Fail |
| Matter parity and proton safety | A matter-parity element of $U(1)_\theta$ and perturbative proton-operator exclusions. Nonperturbative dimension-five rate unresolved | Unverified |
| Coupled moduli stabilization | Visible Atiyah rank zero. At least two physical flat axions in the frozen potential | Fail |
| Weak coupling and large volume | No calibrated vacuum values for $g_s$ or volume | Unverified |
| Link 4 | Physical scales and corridor scores unavailable. No fabricated proxy spectrum used | Withheld |

## Exact geometry and spectrum

The cover and its quotient have Hodge numbers $(4,68)$ and $(4,20)$. Freeness was recomputed at all 48 ambient fixed points. Smoothness uses the pinned certificates from commit **fb2cdb0348f5c82142ed27c3f734984e63bfa016** of the earlier tetraquadric audit. The saved chart results give unit singular ideals on 16 charts at each of the primes 32003 and 1000003. A smooth special fiber of this projective model rules out a generic singular fiber by properness of the projection of its singular locus. This track inherits the Gröbner computations. Its two pinned data files are byte-identical copies of the earlier seed polynomial and geometry checks.

The cover class $J_i$ comes from the hyperplane of factor $i$. The intersections are $d_{ijk}=2$ for pairwise distinct indices and zero otherwise. The natural lifts on the determinant tensor to the trivial character, so $c_1(V)=0$ on the quotient. On the cover $c_2(TX)=4\sum_{i<j}J_iJ_j$ and $c_2(V)=-\tfrac12\sum_a c_1(L_a)^2$. Pairing with the four $J_i$ gives the deficit in the table.

For each projection forgetting one $\mathbf P^1$, the three quadratic coefficients in that factor are sections of $\mathcal O(2,2,2)$ on $(\mathbf P^1)^3$. The top Chern number of their rank-three sum is 48, so they share a zero. There is thus a full fiber curve in each axis class $e_i$. The axis curves and the nef $J_i$ give the exact real Mori orthant. A group element stabilizing such a $\mathbf P^1$ would have a fixed point on it, in conflict with freeness. The quotient curve therefore pulls back to the orbit of four translates, with class $4e_i$. Multiplicities $(0,4,1,3)$ of these quotient curves give the required pullback class.

Integral descent can be checked without a torsion assumption. Lefschetz gives $H_2(X,\mathbb Z)=\mathbb Z^4$ and $H_1(X,\mathbb Z)=0$. The action on $H_2$ is trivial. The homology Cartan–Leray sequence gives
$$
0\longrightarrow H_2(X,\mathbb Z)\xrightarrow{\pi_*}H_2(Y,\mathbb Z)
\longrightarrow H_2(\Gamma,\mathbb Z)=\mathbb Z_2\longrightarrow0.
$$
The only possible incoming differential from $H_3(\Gamma,\mathbb Z)$ into $\mathbb Z^4$ vanishes because the source is finite. The two lifts on a cover line bundle anticommute precisely for odd total degree. Rescaling the lifts cannot change their commutator. Thus the pullback image on $H^2$ is exactly the index-two even-degree lattice, using the exponential sequence and $H^1(\mathcal O)=H^2(\mathcal O)=0$ on both spaces. Universal coefficients then give index two for $\pi_*$ on the free lattices. Since the full index is already two, $H_2(Y,\mathbb Z)$ is torsion-free. Poincaré duality and transfer give injectivity of $\pi^*$ on $H^4(Y,\mathbb Z)$. The effective quotient cycle therefore satisfies the integral Bianchi equality.

The slope equations are $k_a\cdot s=0$ with $s_i=d_{ijk}t^jt^k$. The exact kernel is $s_1=s_2=s_3=s_4$. For positive $t$, $s_i-s_j=4(t_j-t_i)\sum_{\ell\ne i,j}t_\ell$. The split polystability locus is therefore precisely the positive diagonal ray inside the geometric Kähler cone. On the ray with cover hyperplanes as pullback coordinates, $\mathcal V_X=8\lambda^3$ and $\mathcal V_Y=2\lambda^3$. This is the classical slope locus. Loop-corrected FI terms, five-brane positions and a dynamical vacuum point are unassigned.

Cohomology was recomputed through the hypersurface Koszul sequence over $\mathbb Q$. The group generators act as signed permutations of ambient polynomial and Laurent Čech bases. Exact rational elimination gives the polynomial multiplication ranks in each character. All 45 summand tables agreed with the earlier exact rational audit. Both Higgs sources give the $H^1$ multiplicity vector $(0,1,1,1)$ in the order $(00,01,10,11)$. The Wilson projection keeps one doublet from each and zero triplets. The five nonzero downstairs singlet multiplicities are $(3,5,3,3,1)$ in channels $21,23,25,41,43$. These 15 off-diagonal states are infinitesimal bundle deformations at the split point. The result leaves their nonlinear unobstructed dimensions open. Canonical normalization follows from $2\mathrm{tr}_{\bf 5}Y^2=5/3$ with $Y=\mathrm{diag}(-1/3,-1/3,-1/3,1/2,1/2)$.

## Gauge symmetry and proton operators

The Stückelberg charge matrix has rank three in a trace-zero Abelian gauge algebra of dimension four. Its primitive kernel generator is $\theta=(-4,1,6,1,-4)$. The conventional universal-axion shifts contract the same Chern vectors with threshold coefficients. Standard five-brane curve-charge couplings also vanish on a zero combination of Chern classes. The Wilson line commutes with $\theta$, and all charged singlet VEVs vanish at the frozen split point. The $\theta$ vector therefore remains massless. Its mixed non-Abelian, cubic and gravitational anomalies vanish in the computed spectrum. [AGLP effective theory, §§2–3](https://www.alphaxiv.org/abs/1202.1757v1)

The element $\exp(i\pi\theta)$ acts as matter parity on the MSSM fields. All 15 off-diagonal singlets are odd, so Higgsing through any of them changes this statement. The perturbative charge test forbids all 8 charge assignments of $10\,\bar5\,\bar5$ and all 16 assignments of $10^3\,\bar5$. Each operator has total charge 5 and zero first component. Invariance requires the vector $(1,1,1,1,1)$. Every available singlet has a nonpositive first component and zero total charge, excluding the operators even with arbitrarily many perturbative holomorphic insertions. Bare $LH_u$ is forbidden for both lepton types. The coupling $S_{25}L_{45}H_u$ is allowed and would induce a bilinear if this odd singlet condenses. At vanishing odd VEVs the gauged matter parity forbids the dimension-four trilinears and the bilinear. It allows dimension-five proton operators in principle. BCL's perturbative selection rule gives no nonperturbative coefficient or lifetime. [BCL, §6](https://www.alphaxiv.org/abs/1404.2767v2)

## Moduli obstruction

At the split holomorphic point the curvature is block diagonal, so the visible Atiyah map factors through
$$
H^1(TY)\longrightarrow\bigoplus_{a=1}^5 H^2(\mathrm{End}\,L_a)
=\bigoplus_{a=1}^5 H^2(\mathcal O_Y)=0.
$$
Its rank is zero on all 20 complex-structure deformations. The trivial hidden bundle contributes zero to this map too. Holomorphic Chern–Simons F-terms can have higher-order bundle obstructions. The rank calculation does not assign masses to the 15 charged infinitesimal deformations. The five-brane moduli are outside this mass calculation. [Atiyah-class method](https://www.alphaxiv.org/abs/1107.5076v1)

The frozen hidden $E_8$ contributes one simple factor. Take one condensate
$$
W=A(z,\phi)\exp[-a(S+\beta_iT^i)],\qquad a>0
$$
with a gauge-invariant completion if required, no additive term in $W$ on the branch, and a shift-symmetric Kähler potential and D-term potential in the $S,T$ axions. Under any constant shift of those axions, the single term and its covariant derivatives acquire the same phase. It cancels in
$$
V_F=e^K\left(K^{I\bar J}D_IW\,\overline{D_JW}-3|W|^2\right).
$$
The D-term potential is also invariant. If gauge invariance instead forces the condensate term to vanish on this branch, it supplies no lifting. The five $S,T$ axions lose at most three directions to gaugings. The physical axion Hessian block along two independent shift directions is exactly $0_{2\times2}$. At any stationary point with a regular kinetic metric the exact shifts give null directions of the canonically normalized mass operator. Thus even a saxion extremum inside the stability cone would fail strict all-moduli stabilization in this potential. A full vacuum Hessian and a dilaton runaway conclusion are unavailable.

The Init certificate checks the charge and orbit arithmetic, linear slope and gauge kernels, Higgs projection, zero diagonal Atiyah target, residual axion count and proton charge inequality. It also verifies both polynomial identities for the common-phase cancellation and the abstract mixed second-difference identity under the analytical shift-invariance premise. The geometry, integral descent, differential Atiyah map and supergravity action are argued analytically in this report.

A different hidden bundle would require a new integral Bianchi check, hidden light spectrum, shift-invariant threshold vectors and a coupled critical-point calculation. The published $S(U(4)\times U(1))$ deformation differs from the split branch, so the split gauge and Atiyah ranks are not transferred to it. No physical spectrum was submitted to the Link 4 corridors.

## Reproduction

From this directory run the following commands with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and PYTHONDONTWRITEBYTECODE all set to 1.

    nice -n 19 python3 reproduce.py --check
    PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 nice -n 19 pytest -p no:cacheprovider -W error
    nice -n 19 python3 verify_lean.py

The deterministic outputs are the exact JSON and both summary figures. The graphics use Matplotlib 3.10.6 and installed Arial. The certificate requires Lean 4.36.0, discoverable on PATH or through LEAN_BIN. All checks used local CPU with zero remote launches and spend.

![Summary of the split model](summary.png)

The figure reports exact counts and a flat-direction bound for the stated potential. There is no sampling uncertainty.
