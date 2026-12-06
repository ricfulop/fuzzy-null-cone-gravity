# Wave 26 Track 3C — Massive IIA and non-blowup F-theory

**SCOPED_OBSTRUCTION.** Every one of the 15 audited cases has a demonstrated failure in its stated scope. Romans mass alone leaves the diagonal Iwasawa shape locked. Changing the F-theory normal bundle removes the previous point-blowup argument, but the tested bases hit a positive non-flat intersection, a missing section, or a vanishing massless hypercharge kernel. The generalized massive-Iwasawa and marked non-vertical F-theory routes remain open. The audit uses no proxy spectrum and claims no full Link 3 pass.

![Exact Romans source shift and F-theory case counts](summary.png)

Panel a fixes the Iwasawa metric and varies the mass ratio in the strict-SU(3) equations. It is an algebraic sensitivity calculation with no fitted parameters or statistical uncertainty. Panel b counts 13 exact geometric or gauge checks, grouped by their decisive failure. Both panels show deterministic quantities.

## I. Massive IIA

### I.1. The Romans-only deformation preserves the shape lock

In the smeared, constant-dilaton, strict-SU(3) AdS ansatz, use $g_s F_0=5m$, $H=2m\,\mathrm{Re}\Omega$, $g_s F_2=(\tilde m/3)J+iW_2$ and $dJ=2\tilde m\,\mathrm{Re}\Omega$. The independent Iwasawa twist is $k>0$. For positive diagonal lengths $L_i$ the equality of the four orientation-matched coefficients still requires

$$
\frac{kL_1}{L_4L_5}=\frac{kL_1}{L_2L_3}
=\frac{kL_6}{L_3L_4}=\frac{kL_6}{L_2L_5}.
$$

Comparing the first pair and the last pair gives $L_4L_5=L_2L_3$ and $L_3L_4=L_2L_5$. Multiply and cancel positive factors to get $L_4=L_2$, then $L_5=L_3$, then $L_6=L_1$. This gives $\tau_1=\tau_2=\tau_3=1$ at any $m$, with $\tilde m\ne0$ on this twisted branch. The exact ratio check covered 4,096 tuples with $L_i\in\{1,2,3,4\}$, of which all 64 solutions were locked. The argument covers all positive real lengths. [Cribiori et al., pp. 11–13](https://www.alphaxiv.org/pdf/2107.00019?page=11)

For this same torsion, $i\,dW_2=-(32/3)\tilde m^2\mathrm{Re}\Omega$. With $dF_2=F_0H+j_3$,

$$
g_s j_3=-10(\tilde m^2+m^2)\,\mathrm{Re}\Omega,\qquad
H=(m/\tilde m)\,dJ.
$$

The mass term increases the magnitude of the common source coefficient in these conventions. The smooth invariant $H$ is exact in this ansatz, so its contribution vanishes in real cohomology and the free D6 homology condition stays in force. Torsion and Page charge still need an integral calculation. In a global smooth choice $B=(m/\tilde m)J$, the Page two-form away from sources is $F_2-F_0B$. Its $e^{16}$ coefficient shifts relative to that of $F_2$. A massless lower bound on a particular flux integer requires a fresh quantization argument before use in the massive orientifold, including on exceptional cycles. [Cribiori et al., Eqs. 3.2–3.9 and 3.21–3.25](https://www.alphaxiv.org/pdf/2107.00019?page=11)

| $m/\tilde m$ | $g_s j_3/(\tilde m^2\mathrm{Re}\Omega)$ | Fixed-metric squared length-ratio multiplier |
|---:|---:|---:|
| 0 | −10 | 1 |
| 1/4 | −85/8 | 17/16 |
| 1/2 | −25/2 | 5/4 |
| 1 | −20 | 2 |
| 2 | −50 | 5 |

The last column holds the reference internal KK length fixed and uses $L_{\rm AdS}^{-2}=\tilde m^2+m^2$. The five mass ratios are probes of the equations. Establishing a solution family would also require flux quantization, source balance and control of metric changes. [Cribiori et al., Eq. 3.8](https://www.alphaxiv.org/pdf/2107.00019?page=11)

### I.2. Tadpoles, rigid D6 branes and light fields

D9(b) at `ada32a68317e1d594e7eac4fa2d7d2d9e6b8e679` ruled out the massless discrete-torsion stencil using the equal-weight calibration cone over 68 lattices and 544 odd-exotic sign assignments. For its tight unit-area BBB control the massless target vector is $(-2,8,8,8)-(x/2)(1,1,1,1)$ with $x=k f_1$. The dual $(9,1,1,1)$ gives $6-6x$, requiring $x\le1$, while the lattice minimum is 4. At $x=0,1,2,4$ the margins are $6,0,-6,-18$. This uses the archived executable target convention, which gives the published $(-3,7,7,7)$ at $x=2$ and the $-18$ margin at $x=4$. Adding a positive common subtraction to an unchanged calibrated brane target lowers all such positive-dual margins. Carrying the D9(b) quantized exclusion to the generalized massive problem would require recomputing the source lattice, brane calibration and the allowed integral Page fluxes. The demonstrated failure here is the proposed Romans-only unlock.

24N at $k=2$ gave one cover pair with $I_{ab}=1$, $I_{ab'}=-1$, zero closed flat directions in its truncated eaten EFT sector, at least 15 cover open flat directions, and 48 fixed tori with twisted modes uncomputed. These are controls from `wave24-track24n-iia-iwasawa-chiral-c1-construction-pilot-2026-12-04` and `wave25-iwasawa-rigid-d6-discrete-torsion-2026-12-05`. To certify the proposed massive model would require the fractional orbifold and Chan–Paton projections, intersections including images and O6 sectors, free and torsion Bianchi and K-theory charges, worldvolume flux quantization and Freed–Witten cancellation on each D6, massless hypercharge and the complete projected open/closed mass operator. Rigidity can remove geometric deformations and continuous Wilson lines for a particular cycle, but the spectrum and mixed Hessian depend on the actual bound state and compactification. Neither archived control supplies three SM generations or proves zero combined flat directions in a massive vacuum.

### I.3. Localized sources and scale separation

The explicit DGKT parent cancels the integrated O6 tadpole with $F_0H$ and stabilizes geometric moduli in the flux EFT. Its explicit example has no visible D6 stacks. In the large common four-form flux limit $N$, its leading estimates are $\mathcal V_6\sim N^{3/2}$, $g_s\sim N^{-3/4}$, $L_{\rm KK}\sim N^{1/4}$ and $L_{\rm AdS}\sim N^{3/4}$ in string frame. This gives $L_{\rm KK}/L_{\rm AdS}\sim N^{-1/2}$ at fixed shape and tadpole. For $N=1,4,16,64,256$ the scaling factors relative to the reference are $1,1/2,1/4,1/8,1/16$. These are parametric bulk factors, with no numerical prefactor or spectral gap assigned to a chiral Iwasawa candidate. [DGKT, §§3, 5](https://www.alphaxiv.org/pdf/hep-th/0505160?page=10) [Cribiori et al., Eq. 3.13](https://www.alphaxiv.org/pdf/2107.00019?page=12)

Junghans solves the first subleading bulk equations with delta sources about massive CY orientifold parents and obtains warping, dilaton gradients and nonclosed RR fields. The local expansion loses uniform validity near O6 cores, and the paper leaves matching to the string-resolved near-source region open. Marchesano–Quirant–Zatti recover the smeared branches at zeroth order and localize to first order in the expansion, including a generalized SU(3) × SU(3) description in the supersymmetric case. The localized Bianchi correction is sourced by the difference between localized and smeared charge, with vanishing harmonic projection. Their membrane tests find superextremal channels in most nonsupersymmetric AdS cases and leave a subset open. Cribiori et al. separately derive leading backreaction for a massless branch on Iwasawa. [Junghans, §§3, 5 and 7](https://www.alphaxiv.org/pdf/2003.06274?page=38) [Marchesano–Quirant–Zatti, §§3.2, 4 and App. A.2](https://www.alphaxiv.org/pdf/2207.14285?page=11) [Cribiori et al., §4](https://www.alphaxiv.org/pdf/2107.00019?page=25)

A massive chiral construction would need localized intersecting sources with the same fractional cycles, vanishing harmonic residuals for the corrected Bianchi problems, a solution to the coupled pure-spinor or field equations, control of bulk and core error, and a hierarchy in the physical mode spectrum. At finite flux, the relevant comparison uses the lightest relevant KK mass with the corrected $L_{\rm AdS}$, including potentially localized modes. The 24N scalar-Laplacian spin-2 proxy and the strict fixed-metric formulas do not bound this spectrum.

### I.4. De Sitter

For a classical Ricci-flat CY reduction with standard $H$, RR fluxes and D6/O6 sources, let $\rho=\mathcal V^{1/3}$ and $\tau=e^{-\phi}\sqrt{\mathcal V}$. The potential terms scale as $V_H\sim\rho^{-3}\tau^{-2}$, $V_{F_p}\sim\rho^{3-p}\tau^{-4}$ and $V_{6}\sim\tau^{-3}$. Consequently $(-\rho\partial_\rho-3\tau\partial_\tau)V=9V+\sum_p p V_{F_p}\ge9V$, excluding a positive-energy stationary point in that ingredient set. Negative internal curvature would add a positive $V_R\sim\rho^{-1}\tau^{-2}$, which contributes $-2V_R$ to the difference from $9V$. This restricts the no-go to its stated assumptions. The strict supersymmetric Iwasawa background is AdS by its own curvature equation. The literature calculations provide neither a metastable dS continuation of the putative rigid-D6 vacuum nor a controlled uplift in the same tadpole and moduli solution. [Hertzberg et al., §2](https://www.alphaxiv.org/pdf/0711.2512) [Cribiori et al., Eq. 3.8](https://www.alphaxiv.org/pdf/2107.00019?page=11)

## II. Smooth non-blowup F-theory

### II.1. Necessary flatness and Picard-one Fanos

Use $K=\bar K_B$, $S$ for the GUT divisor and $L=[b_2]$. The $\tau_{4,1}$ locus $S\cap\{b_1=0\}\cap\{b_2=0\}$ requires $SKL=0$ for generic proper intersections. The continued top uses $[b_1]=K$, $[c_0]=4K-2L-3S$ and $[c_4]=2(L-S)$. Let $K=rH$, $S=sH$, $L=bH$ on a Picard-one Fano, with $s\ge1$ and $b\ge s$ required by the effective nonzero $c_4$ coefficient. Then $SKL\ge rH^3$. It is at least $4,6,6$ on $\mathbb P^3$, $Q_3$ and a smooth cubic threefold, respectively. A common component of the two restricted divisors only makes the non-flat locus larger. Turning off $c_4$ changes the top through the un-Higgsing described in §4. These are smooth non-blowup bases, but the absence of blowups alone leaves the obstruction intact. [Mayrhofer et al., §4 and Eq. 4.3](https://www.alphaxiv.org/pdf/1408.6831?page=26)

### II.2. Removing the fixed component without gaining a hypercharge class

For $B=\mathbb P_{\mathbb P^2}(\mathcal O\oplus\mathcal O(n))$ take the section $S$ with $S|_S=-nh$ and set $L=a(S+nH)$ for $a=1,2$. Here $K=2S+(3+n)H$, $K|_S=(3-n)h$, $H^3=0$, $SH^2=1$, $S^2H=-n$ and $S^3=n^2$. The coefficient line bundles are globally generated when $xS+yH$ has $x\ge0$ and $y\ge nx$. The same construction on $(\mathbb P^1)^3$ takes $S$ to be the first projection's fiber and $L=aS$. Each of the eight cases has all eight coefficient bundles generated and $L|_S=0$, so one can make $b_2$ nowhere zero on $S$ and avoid the named non-flat locus. This is a check of those geometric conditions. Establishing a particular resolved flat fourfold with the required split Higgs matter surfaces would require a total-space calculation.

| Base and $S$ | $S|_S$ | $K|_S$ | Cases with all coefficient bundles generated | $\operatorname{rank}\ker\iota_*$ | Formal $\chi(Y)/24$ at $a=1,2$ |
|---|---:|---:|---:|---:|---:|
| Split bundle $n=0$, P² section | $0$ | $3h$ | 2/2 | 0 | $183,\ 129$ |
| Split bundle $n=2$, P² section | $-2h$ | $h$ | 2/2 | 0 | $469/2,\ 349/2$ |
| Split bundle $n=3$, P² section | $-3h$ | $0$ | 2/2 | 0 | $1083/4,\ 867/4$ |
| $(\mathbb P^1)^3$, quadric fiber | $0$ | $(2,2)$ | 2/2 | 0 | $164,\ 116$ |

The formal Euler values use the universal C1b pushforward with $Kc_2(B)=24$ and are conditional on the smooth top construction. The hypercharge flux mechanism uses a nonzero curve class on $S$ that vanishes under $\iota_*:H_2(S)\to H_2(B)$ to keep the hypercharge gauge boson massless. Here the ambient Picard group restricts onto all of $\operatorname{Pic}(S)$, so its annihilator is zero. For $n=3$, $b_1|_S$ is also constant and a generic choice gives no 10 curve. These checks rule out the standard hypercharge-breaking mechanism on the eight entries. A different gauge realization would require its own topology and flux calculation.

### II.3. Keeping a hypercharge kernel without generating $c_0$

Take a general smooth ample hypersurface of bidegree $(2,d)$ in $\mathbb P^1\times\mathbb P^3$ for $d=2,3$. Write $T,H$ for the two hyperplane classes and take $S=T$, a smooth quadric or cubic surface fiber. Adjunction gives $K=(4-d)H$ and the normal bundle on $S$ is trivial. Lefschetz identifies the ambient restrictions on $S$ with the hyperplane line. The pushforward kernel has rank 1 for the quadric and rank 6 for the cubic, with square-$-2$ classes given by the difference of the two rulings or the difference of two disjoint lines on the cubic. Here $SKL=b(4-d)d$ for $L=aT+bH$, so the flatness equation forces $b=0$ and $c_4$ effectivity requires $a\ge1$.

Then $c_0$ is a section of $\mathcal O_B(-(2a+3),4(4-d))$. For a regular sequence of degree-$d$ coefficients $A,B,C$ of the binary quadratic defining $B$, the hypersurface exact sequence computes this space as the kernel of the $H^1$ map induced by multiplication with $As^2+Bst+Ct^2$. At $a=1$ the exact rational ranks are:

| $d$ | Kernel of $\iota_*$ rank | $H^1$ map (target × source) | Rank | $h^0(c_0)$ |
|---:|---:|---:|---:|---:|
| 2 | 1 | $660\times504$ | 504 | 0 |
| 3 | 6 | $140\times24$ | 24 | 0 |

The rank witness uses $(A,B,C)=(x^d,y^d,z^d)$, a specialization to demonstrate full column rank. Upper semicontinuity then gives zero kernel on a nonempty open set that meets the smooth locus. For $a>1$ a nonzero section of $\mathcal O_B((2a-2)T)$ would multiply any nonzero $c_0$ section into the $a=1$ space, so zero persists. The controls at $\mathcal O_B(-1,d)$ have two sections in each degree case. Since $c_0$ vanishes identically, the generic fiber at $v=0$ has the two rational roots of $w(w+b_0u^2)$. The corresponding degree-two divisor splits or becomes nonreduced when the two roots coincide. The calculation leaves non-generic smooth hypersurfaces outside its rank argument. [Mayrhofer et al., Eq. 4.3](https://www.alphaxiv.org/pdf/1408.6831?page=25)

### II.4. Wall 2 and a three-family comparison

The input atlas `wave25-C1b-nontoric-z2-bisection-atlas-2026-12-05` at `53d352c870adfeebe914fa39c2b3f69ca72e13dc` tested 615 point-blowup IDs with 144 admissible cases. It found 0 geometric escapes and 0 integral tadpoles in the restricted test. Its flat $\tau_{4,1}$ divisor-product calculation yields vertical transversal rank at most 2, independently of the point-blowup normal bundle. The further arithmetic obstruction uses the specific point-blowup intersection and matter split: the seven reduced denominators of $1170/(1760-312m-13r)$ are $1123,37,811,133,157,499,27$, all coprime to 20. Changing $S|_S$ invalidates that polynomial's derivation. The sibling C1b search at `4c4cf0f32ce33651155a0585ecb9c1aa395eab90` reported 0/4,254 chirality-clean and 0/14,698 anomaly-completed choices satisfying the restricted algebraic screen. Its alternative B7 rational norm $360/77$ is conditional on marked geometric matter classes and the orthogonal repair requires a physical fourfold marking. These prior arithmetic exclusions do not answer the new non-vertical problem.

A physical shift obeys $x=G_4+c_2(Y)/2\in H^4(Y,\mathbb Z)$ on a smooth compact CY fourfold. The degree-four Wu relation is $x^2\equiv x\,c_2(Y)\pmod2$, and HRR gives $3c_2(Y)^2=\chi(Y)+720\chi(\mathcal O_Y)$. Hence

$$
N_{\rm D3}=\frac{\chi(Y)}{24}-\frac{G_4^2}{2}
=\frac{x\,c_2(Y)-x^2}{2}-30\chi(\mathcal O_Y)\in\mathbb Z.
$$

A fractional value is a decisive quantization veto on the proposed flux in its geometry. An integer value is compatible with quantization but cannot supply the marking. For a flux addition $h$ the D3 cost changes by $G_0\cdot h+h^2/2$. Imposing $G_0\cdot h=0$ is an extra hypothesis. A genuine escape requires the shifted integral class in the physical $H^4$, the same chiral integrals on all matter surfaces, transversality and gauge constraints, type $(2,2)$ and full primitivity in the Kähler cone, plus a nonnegative residual D3 charge. This audit has zero marked non-vertical flux witnesses. [Cvetič et al., §3.5](https://www.alphaxiv.org/pdf/1807.01320?page=14)

There is a relevant direct SM benchmark on smooth $\mathbb P^3$, built with a different genus-one fibration and the gauge group $SU(3)\times SU(2)\times U(1)$ with matter parity. Cvetič–Lin–Liu–Oehlmann report five three-family choices for each of two matter-parity tops. Each top's reported D3 residuals are $33,43,38,44,39$. The paper derives the chiral indices and tests continuous anomalies, mixed non-Abelian discrete anomalies, and integrality pairings. Its §3.5 explicitly stops short of checking the full shifted integral cohomology class, and its chiral indices leave vector-like multiplicities open. These use vertical flux and a direct SM top. They show that the two $\tau_{4,1}$ walls need not constrain a direct construction. A same-base, marked non-vertical extension with the necessary stabilization has yet to be supplied. [Cvetič et al., §§3.3–3.5 and Tables 3.2, 4.3](https://www.alphaxiv.org/pdf/1807.01320?page=14)

### II.5. Stabilization on the same geometry

At tree level the complex-structure superpotential is $W=\int_Y\Omega_4\wedge G_4$. The periods include the F-theory data encoding the varying axio-dilaton. A vertical algebraic class that stays of type $(2,2)$ throughout a family gives $W=0$ and vanishing first derivatives there. A complex-structure-dependent Hodge locus for an additional class could lift directions. Establishing this requires the period map and rank of the mass operator on the same marked class, with the remaining D3 budget and chirality checked in the same compactification. For Kähler moduli the leading flux potential has no-scale structure. Primitivity and D-term equations are homogeneous in $J$ and leave at least its overall scaling direction at a solution. The tested flux ingredients therefore do not establish zero closed flat directions. [Gukov–Vafa–Witten](https://www.alphaxiv.org/pdf/hep-th/9906070)

For a vertical M5 candidate over a smooth base divisor $D$, a useful restricted check is $\chi(\mathcal O_{\widehat D})=-KD^2/2$. It assumes a flat genus-one Calabi–Yau fibration with $\pi_*\mathcal O=\mathcal O$ and $R^1\pi_*\mathcal O=K_B$, followed by the divisor RR calculation. On the $n=0,2,3$ bundles the section indices are $0,1,0$, and the pullback $H$ has index $-1$ in each. For $n=2$, $KD^2=-2x^2+2xy+2y^2$ on $D=xS+yH$, which is positive for any nonzero movable effective class with $x\ge0$, $y\ge2x$. The index-one section is the visible GUT divisor. The index alone leaves charged zero modes, background flux restrictions, and the M5 prefactor undetermined. For the direct $\mathbb P^3$ comparator the same index screen gives $-2d^2$ for $D=dH$. Fluxed instantons, other divisors, hidden gauge sectors and corrections need their own existence and control checks. There is no demonstrated same-base Kähler/axio-dilaton minimum or controlled uplift in the evidence. [Witten, Non-Perturbative Superpotentials in String Theory](https://www.alphaxiv.org/pdf/hep-th/9604030)

## Verification and scope

The frozen verdict accepts a positive claim only on a single row with all checks passing. The Lean certificate checks exact integer consequences of the Iwasawa equations and source coefficient, the limit of the BBB target, base intersection conditions, shifted-charge arithmetic and selected numerical controls. The Koszul ranks and table calculations are independently executable in Python. Lean's certificate uses the physical equations, intersection ring and Wu/HRR inputs as mathematical premises. It does not construct the supergravity solution, fourfold or flux. See the verification JSON for the compiler and mutation counts. All work was local CPU with one thread, zero tracked cloud runs and zero remote spend.
