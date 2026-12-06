# W26-3B2 · Non-split tetraquadric and hidden racetrack

**OBSTRUCTED for the explicit BCL monad and hidden line embedding.** The visible deformation removes the extra massless vector in the visible gauge calculation and retains the holomorphic MSSM spectrum. Its Atiyah map has rank zero on all 20 quotient complex-structure deformations. The hidden bundle cancels the remaining integral Bianchi charge with two effective quotient curves, but forces a proper visible subbundle onto a slope wall. Its four hidden SU(2) doublets invalidate a pure-SYM racetrack at the massless point. Even a hypothetical two-exponential truncation leaves at least two physical axion directions flat.

| Gate | Exact result or scope | Status |
| --- | --- | --- |
| Visible vector | Three independent Higgs charges lift the split degeneracy. The remaining visible commutant U(1) has a nonzero Stückelberg charge | Pass, component calculation |
| Visible spectrum | Three families, one cohomologically massless Higgs doublet pair, zero triplets and zero chiral SM exotics, hypercharge level $5/3$ | Pass, holomorphic spectrum |
| Proton safety | 8 trilinear and 16 quartic charge assignments forbidden perturbatively. Exact discrete gauge remnant and nonperturbative rates unresolved | Unverified |
| Visible Atiyah rank | $0/20$ for both the monad branch and its BCL rank-five extensions on the pinned open geometry locus | Fail |
| Hidden Bianchi | $(24,24,24,24)=(24,8,20,12)+(0,12,0,12)+(0,4,4,0)$ on the cover. Equality descends integrally | Pass |
| Hidden dynamics | $E_6$ and $SU(2)$ have dual Coxeter numbers 12 and 2. There are 0 charged $E_6$ multiplets and 4 $SU(2)$ doublets | Two calibrated condensates unverified |
| Common classical slope stability | $mu(E_{34})=0$ whenever both Abelian slope conditions hold | Fail |
| Physical axions and full Hessian | At least 2 physical null directions for two exponentials. At least 1 with one additional flux term | Fail in the stated truncations |
| Link 4 | Scale derivation and corridor scoring withheld. No proxy spectrum used | Withheld |

## Geometry and non-split calculation

The cover $X$ and quotient $Y$ are the W26-3B tetraquadric and free $Gamma=mathbb Z_2^2$ quotient from commit `c1a16f58`. This audit reuses its 41-term degree-(2,2,2,2) polynomial and both sets of 16 smoothness chart certificates. It checks the pinned hashes, polynomial invariance and the 48 ambient group-fixed points again. Smoothness is inherited from the cited certificates. The invariant hypersurface linear system has 21 coefficients. The invariant polynomial directions modulo its defining equation give 20 tangents. The ambient infinitesimal projective automorphisms have zero $Gamma$-invariant Lie algebra, so these directions span the 20 quotient complex-structure moduli.

Use BCL's $0	o U	o Boverset f	o C	o0$, with $V=Uoplus L_5$, monad summands and characters from Eqs. (4.8) and (5.10)–(5.13), and their Wilson characters $W_2=(0,1)$ and $W_3=(0,0)$. The explicit map uses $a_1=b_1=c_3=d_1=d_2=d_3=d_4=1$ with the other parameters zero. The two independent anchor pairs $x_0^2+x_1^2,x_0x_1$ and $z_0^2+z_1^2,z_0z_1$ have no common zeros on their respective projective lines. Their columns are disjoint across rows. Thus $f$ is everywhere surjective on the ambient space, including on the pinned threefold and all nearby invariant hypersurfaces. Its determinant descends with the trivial character after tensoring with $L_5$. [BCL, §§4–5](https://www.alphaxiv.org/abs/1404.2767v2)

Projection onto the $L_1,L_3$ columns gives
$$
0longrightarrow A=L_2oplus L_4 longrightarrow U
longrightarrow D=L_1oplus L_3longrightarrow0.
$$
The connecting classes in channels 21 and 41 are nonzero because the relevant maps from $L_1$ into the paired source columns have no holomorphic sections, while their target sections are nonzero. In channel 43 the only possible lifts from $L_3$ to the paired columns have degree zero in $z$. Their images have equal $z_0^2$ and $z_1^2$ coefficients, while the prescribed section has opposite coefficients. All these target sections restrict injectively to $X$, as the defining equation cannot divide a form with a component of multidegree below 2. Distinct associated graded lines have vanishing $H^0$ of every off-diagonal Hom. Every endomorphism preserves $A$ and acts diagonally on $A,D$. The three nonzero extension classes connect all four vertices and force their four diagonal endomorphism entries to be equal. Since $mathrm{Hom}(D,A)=0$, this proves simplicity and indecomposability of $U$.

The filtration by $A,D$ computes the exact equivariant spectrum. The five summands in $Aotimes D$ and $wedge^2 D$ are acyclic on the pinned polynomial by rational Koszul ranks. It follows that $H^q(wedge^2 U)=H^q(L_2otimes L_4)$, and Serre duality gives the dual exterior-square cohomology. For $U$, $Uotimes L_5$ and $Uotimes L_5^*$ the graded piece cohomologies are concentrated in degree one. Each contributes in total $3R$, where $R$ is the regular representation. The Higgs sector has character multiplicities $(0,1,1,1)$ for each of the two conjugate degree-one groups. Wilson projection yields one doublet on each side and no triplets. This calculation applies to the classical holomorphic spectrum before nonperturbative masses or mixing.

The simultaneous family $(Y,Uoplus L_5)$ extends every quotient complex-structure tangent with $f$ held fixed in ambient coordinates. The Atiyah connecting map vanishes on that full tangent space. For the further extension $0	o U	o V' 	o L_5	o0$, the invariant $mathrm{Ext}^1(L_5,U)$ has dimension 3 and the relevant groups in degrees 0, 2 and 3 vanish at the pinned polynomial. They remain zero on an open neighborhood by semicontinuity. The equivariant $mathrm{Ext}^1$ therefore has constant dimension there by the index, so any chosen extension class lifts locally over the full base. The rank-five extensions of this form also have Atiyah rank zero. The result computes the differential via a family and leaves the full dimension and Kuranishi obstructions of $mathrm{End}_0 V$ bundle moduli open. [Atiyah interpretation, §§3–5](https://www.alphaxiv.org/abs/1107.5076v1)

## Visible selection rules

The three nonzero monad channels carry charges $(5,5,-5)$ under the split massless generator $	heta=(-4,1,6,1,-4)$ and their charge matrix has rank three. They are neutral under $X=(-1,-1,-1,-1,4)$. The surviving commutant direction $X$ has weighted Chern vector $5c_1(L_5)$ and therefore a Stückelberg mass. In the combined candidate the additional hidden Stückelberg column is independent in the Kähler sector, so it does not restore a massless visible combination. The old parity generated by $	heta$ is broken by the monad VEVs, while $(-1)^X$ gives the perturbative matter-parity action on the monad branch. The analysis does not fix the global axion charge lattice or an exact nonperturbative discrete remnant. [Abelian gaugings and masses, §§2.4–2.7](https://www.alphaxiv.org/abs/1202.1757v1)

The perturbative superpotential charge test includes $LLe$, $QLd$, $udd$ and the $QQQL$, $uude$ proton operators. Each charge pattern is inherited from the split $10,ar5,ar5$ or $10^3ar5$. It has total charge 5 and first component 0, while every holomorphic singlet insertion has charge sum 0 and nonpositive first component. Invariance requires all five components to be 1, excluding all 8 and 16 ordered charge-source assignments even with the available singlets inserted. These are counts of charge assignments, independent of flavor antisymmetrization. Both bare $LH_u$ assignments are forbidden, and the permitted singlet insertions for a bilinear reduce to $S_{25}L_{45}H_u$. Gauge symmetry permits that coupling. It vanishes as a bilinear on the monad branch with $S_{25}=0$.

The further rank-five branch uses a nonzero element of the three-dimensional $S_{25}$ sector. It breaks $(-1)^X$ since the charge is $-5$. The allowed bilinear can mix $H_u$ with the lepton sector. BCL reports loss of the Higgs pairs for their generic extension. This audit fixes the rank for the monad and its Atiyah map. It assigns no specific bilinear coefficient or Higgs rank on a tuned rank-five extension, and no proton lifetime. [BCL, §§5.4 and 6](https://www.alphaxiv.org/abs/1404.2767v2)

## Hidden embedding and the common slope wall

Let $M=mathcal O_X(1,0,-1,0)$ with the natural equivariant lift. It descends since its total degree is even. Extend its $U(1)$ structure group into $E_8'$ with cocharacter $h=(2,1,1,0,0,0,0,0)$ in the even integral sublattice and use no hidden Wilson line. Root lengths squared are two. The embedding has $lVert hVert^2/2=3$ and normalized characteristic class $c_2(widetilde V)=-3c_1(M)^2$. In the standard integral and half-integral realization of all 240 roots, the 74 uncharged roots form connected components of ranks 6 and 1 with 72 and 2 roots respectively. The commutant Lie algebra is $mathfrak e_6oplusmathfrak{su}(2)oplusmathfrak u(1)$. [Line embeddings and quantization, §3](https://www.alphaxiv.org/abs/1601.00676v2)

The visible characteristic class from $[B]-[C]+[L_5]$ agrees with the split bundle and stays fixed on the extension branch. The Bianchi remainder has pullback class $(0,4,4,0)$ in the basis of axis fiber curves. The fibers exist because forgetting any factor has three quadratic coefficients whose joint top Chern number on $(mathbf P^1)^3$ is 48. Every full fiber over a common zero is a rational curve. Its group stabilizer is trivial by freeness, so the pullback of its quotient cycle contains four translates. The effective class is one such quotient curve in direction 2 and one in direction 3.

Integral descent follows the W26-3B argument. Lefschetz gives $H_2(X,mathbb Z)=mathbb Z^4$ with trivial group action and $H_1(X,mathbb Z)=0$. The degree-two Cartan–Leray filtration gives $0	o H_2(X,mathbb Z)	o H_2(Y,mathbb Z)	o H_2(Gamma,mathbb Z)=mathbb Z_2	o0$. A potential map from the finite $H_3(Gamma,mathbb Z)$ to the free cover lattice vanishes. The pullback image of $H^2(Y,mathbb Z)$ on the cover is exactly the index-two even-total-degree lattice because the two lifts anticommute for odd total degree. Universal coefficients imply index two for the homology map on free lattices. This exhausts the full cokernel, so $H_2(Y,mathbb Z)$ has no torsion. Poincaré duality and transfer imply injective pullback on $H^4(Y,mathbb Z)$. Hence the cover equality is an integral equality downstairs.

On the monad branch define $s_i=d_{ijk}t^jt^k$, $ell=c_1(L_5)=(1,1,-1,-1)$ and $k=c_1(M)=(1,0,-1,0)$. The visible and hidden classical HYM conditions require $ellcdot s=kcdot s=0$. Restrict the monad to the three columns $B_4,B_5,B_6$. These land entirely in $C_2$ and still surject onto it. Their kernel $E_{34}subset U$ is a rank-two subbundle with $c_1(E_{34})=c_1(L_3)+c_1(L_4)=2ell-k$. Thus
$$
2mu(E_{34})=(2ell-k)cdot s=0
$$
on the entire simultaneous slope locus. The strict inequality for stability fails, and simple $U$ cannot be polystable there. This proves an empty common classical stability region for the explicit pair, even at parameters that meet both strict inequalities displayed in BCL Eq. (4.15). For example, $t=(2,1,2,1)$ gives $s=(20,32,20,32)$ and displayed margins $(12,12)$, yet $E_{34}$ has slope zero. The subbundle inclusion supplies the additional necessary inequality for this monad. Loop-corrected FI terms and changed hidden charged VEVs are outside the classical wall proof.

## Condensate and axion tests

The root charges of the hidden cocharacter have multiplicities $(2,27,54,74,54,27,2)$ for $-3$ through $3$. At positive charge one the line cohomology vanishes. Charge two has 27 root weights, all $SU(2)$ singlets, with no invariant $H^1(M^2)$ or $H^2(M^2)$. Charge three has one $SU(2)$ doublet, with invariant $h^1(M^3)=h^2(M^3)=2$. By Serre duality there are two doublets of each sign downstairs. The one-loop matter-content coefficients are $b_0=(36,4)$ in the normalization with $T(mathbf2)=1/2$. In the limit of massless doublets without additional interactions the $SU(2)$ sector has the quantum-modified $N_f=N_c=2$ moduli space. A pure-gauge condensate description would need evidence that the doublets decouple, including a gauge-invariant mass matrix and scale matching. [Seiberg, §4](https://www.alphaxiv.org/abs/hep-th/9402044)

The hidden gauge kinetic functions share the dilaton at tree level. The universal topological one-loop couplings in the same ten-dimensional $E_8'$ give proportional threshold vectors, since the non-Abelian directions are orthogonal to the flux. The root audit gives the same normalized adjoint trace moments $(120,0,144)$ for the quadratic, mixed quadratic and mixed quartic contractions for every unbroken non-Abelian root direction. It does not compute group-dependent matching thresholds from massive spectra or matter masses. No independent calibrated $eta_1,eta_2$ or gauge-invariant condensate prefactors were obtained. [Axion couplings, §§4–5](https://www.alphaxiv.org/abs/2410.03820v1) [Heterotic effective action, §§2–3](https://www.alphaxiv.org/abs/1304.1809v3)

For a conditional check, let $S,T^i$ provide five real axions $a$. At most two Abelian gaugings act on them. Assume the Kähler and D-term potentials are shift symmetric in these directions. A superpotential of $m$ terms with fixed linear phase covectors $p_j$ and prefactors independent of $a$ gives a potential depending on at most $m-1$ independent differences $p_j-p_1$. Indeed each phase cancels in the corresponding diagonal F-term contraction. A translation annihilating all differences multiplies all terms and their covariant derivatives by the same phase, so it leaves the full potential invariant for all values of other fields. The physical shift kernel has dimension at least $5-2-mathrm{rank}{p_j-p_1}$. At a stationary point with regular kinetic metric this gives null vectors of the full canonically normalized real Hessian, including its cross terms.

| Conditional superpotential | Maximal relative phase rank | Minimum physical nullity |
| --- | ---: | ---: |
| One condensate | 0 | 3 |
| Two condensates with arbitrary linear phases | 1 | 2 |
| Those two plus one flux term | 2 | 1 |
| Two proportional exponent covectors plus one flux term | 1 | 2 |

Thus even arbitrary independent threshold vectors cannot make the two-condensate physical axion Hessian full rank. Two exponents and a flux term also fall short. The proof allows other terms with new phase directions to change the conclusion. It assigns no instanton Pfaffians, flux periods, gauge-invariant threshold masses, saxion extremum or vacuum eigenvalues. The classical slope obstruction already excludes the specified joint background. The phase test does not claim a runaway or exclude a different pair of bundles or a richer effective action.

## Reproduction and scope

From this directory, with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1` set, run

    nice -n 19 python3 reproduce.py --check
    PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 nice -n 19 pytest -p no:cacheprovider -W error
    nice -n 19 python3 verify_lean.py

The JSON, 300-dpi PNG and PDF reproduce byte-for-byte using Matplotlib 3.10.6 and installed Arial. Lean 4.36.0 with only Init checks the integer charge and slope identities, Bianchi arithmetic, phase budget and common-phase and mixed-difference identities. The certificate's scope does not include the analytical subbundle construction, spectral sequence, differential Atiyah map or supergravity reduction. Those arguments are given above, with independent rational and root arithmetic in the replay. Work used single-threaded local CPU, zero tracked cloud runs and zero remote spend.

![Exact visible and hidden results](summary.png)

The figure uses exact cohomology and obstruction bounds on one geometry, with no sampling uncertainty.
