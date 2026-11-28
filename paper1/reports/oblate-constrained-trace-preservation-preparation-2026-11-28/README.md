# First constrained trace-preservation test on the oblate shell

**Analytical derivation; constrained shell test unexecuted.** For the original linearized coefficient action at $N=3$, $\epsilon=1/100$, $I=[1,2]$, full metric Dirichlet values, Dirichlet lapse values $\alpha=0$, and the free-shift momentum annihilator imply a new necessary condition for first trace preservation: in the odd axisymmetric polar sector, both $X_1'$ and the lapse-coefficient slope $\alpha_1'$ must vanish separately at each endpoint. This follows by an exact weighted Cauchy-Schwarz argument below. It settles those momentum rows, while the metric-velocity rows and bulk compatibility remain to be solved for the same smooth constrained data. The spatial Gram and shift-complement inverses exist throughout this shell. [Fixed-shell manuscript](../oblate-shift-boundary-manuscript-integration-2026-11-28/sources/sections/oblate_spatial_domain.tex) | [Shift-complement certificate](../oblate-shift-complement-pass-2026-11-28/README.md)

## Boundary traces in canonical coordinates

Use coefficient vectors $q,p$ in dual bases with radial pairing $\int p^*q\,dr$, including the angular density in the matrices. All formulas below use real harmonics. Write $c=W^{-1}p$, $P=Tc$, $K=2W^{-1}$, $\vartheta(P)=\gamma^{AB}P_{AB}$. At each end impose full metric Dirichlet values $q=0$, lapse values $\alpha=\delta a=0$, and allow independent values of the full retained shift descriptors when defining the shift adjoint. Its momentum annihilator is $c_V=0,\ \Pi_2\vartheta(P)=0$. Metric normal derivatives are free in the individual curvature-Hessian Green form. Here $\alpha$ denotes the lapse **coefficient perturbation** of the quadratic Hamiltonian. [Domain definitions](../oblate-linearized-domain-compatibility-preparation-2026-11-28/README.md) | [Curvature Hessian, Eqs. (1)-(3)](../oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md)

There is a convenient dual-coordinate implementation. Let $Y_i$ be retained scalar harmonics and $v_j^A$ retained vector harmonics, $d\Omega=dx\,d\phi$, $\lambda=\Sigma/\rho$. Pairing $P$ with the actual $\lambda$ and $V$ tangent columns in $p=T^*GP$ gives
$$
p_{\lambda i}=-\frac{\rho}{4\pi}\int Y_i\vartheta(P)\,d\Omega,\qquad
p_{Vj}=\frac{\rho}{2\pi}\int v_j^A P_{rA}\,d\Omega .
$$
Thus the free-shift boundary pairing is $[2p_\lambda^* b+p_V^*\omega]_1^2$ in the corresponding descriptor bases. Since $P_{rA}=\gamma_{AB}c_V^B$ and $\gamma$ is positive, the original momentum condition is equivalently $Bp=(p_\lambda,p_V)=0$ at each end. This use of $B$ depends on the dual pairing and the actual mixed embedding. [Shift-adjoint derivation](../oblate-shift-adjoint-traces-2026-11-28/README.md)

## First time derivative and radial jets

Primes denote $d/dr$ at fixed $\epsilon$, including at the inner end. In radial coefficient coordinates write $J_Rs=D_0s+D_1s'$, $J_ku=E_0u+E_1u'$. If a kernel basis moves with $r$, $E_0$ includes its derivative. The compact-test adjoint and the complementary shift give
$$
g=J_R^*p=D_0^*p-(D_1^*p)',\qquad
s_R=-A_R^{-1}g,\qquad
s_R'=-A_R^{-1}(g'+A_R's_R).
$$
In particular $g'= (D_0^*p)'-(D_1^*p)''$. Even when $D_1^*p=0$ at the endpoints its derivative can contribute there. Free endpoint descriptor values introduce no condition $s_R=0$; the secondary fixes its actual values and slopes from $p,p',p''$.

Put $z=Kp+D_0s_R+D_1s_R'=K_{\rm eff}p$, $h=V''q+L^*\alpha$, with $V''$ the formal bulk coefficient Hessian. The static coefficients have no time derivative. The required endpoint rows are exactly
$$
z+E_0u+E_1u'=0,\qquad Bh=0. \tag{1}
$$
The first comes from $\dot q=z+J_ku$, the second from $\dot p=-h$. Here $u$ is the remaining shift coordinate in the linearized Hamiltonian. Its primary rate does not enter (1). If the complementary secondary is differentiated, it fixes $\dot s_R=A_R^{-1}J_R^*h$, involving $h,h'$. Free shifts impose no extra zero trace on this rate. For a time-differentiable Dirichlet lapse its primary rate also has zero endpoint value. [Linearized canonical chain](../oblate-constraint-stabilization-preparation-2026-11-28/README.md)

The momentum rows further reduce. Let $t=\partial_r\alpha|_{\partial I}$ and $v=V''q$. At $\alpha=0$, the angular and mixed Hessian components are $r q^\circ_{AB}t/\lambda$ and $\partial_A t-\tfrac12(\partial_A\log\lambda)t$, with $q^\circ$ the unit round metric. Since $L^*\alpha=\tfrac12 T^*G\nabla^2\alpha$, define
$$
M_{ij}=\frac{\rho r}{8\pi}\int Y_iY_j
       \frac{\gamma^{AB}q^\circ_{AB}}{\lambda}\,d\Omega,\qquad
(N_\partial t)_j=\frac{\rho}{4\pi}\int v_j^A
 \left(\partial_A t-\tfrac12(\partial_A\log\lambda)t\right)d\Omega .
$$
Then (1) requires $Mt=v_\lambda,\ v_V+N_\partial t=0$. The weight of $M$ is strictly positive, so the scalar rows determine a unique retained slope at each end. The vector rows test $v_V+N_\partial M^{-1}v_\lambda=0$. Neither $\alpha''$ nor an independently tunable boundary value of $\alpha$ occurs in these rows. The bulk covector $h$ still requires the second jets of $q,\alpha$. In $Bv$ the pure $q''$ terms cancel: $V''$ pairs the linearized Einstein tensor with the tangent columns, and the normal principal symbol of that tensor has zero contraction with the normal in either index by the linearized Bianchi identity. The $\lambda,V$ columns each test a radial index. With $q=0$, the resulting boundary rows can use $q'$ and its angular derivatives. [Bulk Hessian and its linearization](../oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md)

## Smallest coupled calculation

At this static background azimuthal rotations and the equatorial and azimuthal reflections commute with the linear maps and traces. Projection onto each real $m=0$ parity sector therefore gives necessary rows even if other multiplier components are allowed. The smallest polar test involving $A_R^{-1}$ uses the equatorially odd sector: three spatial coefficients $(\lambda_1,X_1,V_{{\rm p},1})$, two complementary shifts $(b_1,\omega_{{\rm p},1})$, one lapse harmonic, and no polar kernel shift. Equation (1) reduces to all three components of $z=0$ at each end, one scalar slope equation and one vector compatibility equation. Pure axial sectors do not exercise complementary shift elimination at $m=0$. [Magnetic block construction and selected columns](../oblate-shift-complement-preparation-2026-11-28/README.md)

### Exact odd-sector momentum condition

The odd momentum rows admit a complete analytical reduction. Use the increasing-$r$ normal $n=\lambda^{-1/2}\partial_r$ at both ends, the induced connection $D_A$, and the second fundamental form $k_{AB}=r q^\circ_{AB}/\sqrt\lambda$, with $k=\gamma^{AB}k_{AB}$. Let $\mathcal G$ denote the spatial Einstein tensor. Full metric Dirichlet values give $U=Tq=0$ and zero tangential derivatives on the endpoint sphere, so
$$
\delta k_{AB}=\frac{U'_{AB}}{2\sqrt\lambda},\qquad
\delta\mathcal G_{nn}=k\,\operatorname{tr}_\gamma\delta k-k^{AB}\delta k_{AB},\qquad
\delta\mathcal G_{rA}=\sqrt\lambda\left(D_B\delta k^B{}_A-D_A\operatorname{tr}_\gamma\delta k\right).
$$
These are the linearized Riemannian Gauss and Codazzi identities with the induced metric held fixed. Thus the radial-index curvature rows depend only on $U'_{AB}$; neither $q'_\lambda$ nor $q'_V$ enters.

In the basis $Y_1=x$, $v_1^A\partial_A=(1-x^2)\partial_x$, set $a=X_1'$ and $t=\alpha_1'$ at the chosen endpoint. Then $U'_{AB}=axq^\circ_{AB}$. The mixed diagonal entries of $\delta k$ are $ax/(2\sqrt\lambda\,\Sigma)$ and $ax/(2\sqrt\lambda\,\rho)$. Substitution gives
$$
\delta\mathcal G_{nn}=\frac{arx}{\Sigma^2},\qquad
\delta\mathcal G_{rx}=-\frac{a}{2\rho},\qquad
v_\lambda=a\rho r\int_0^1\frac{x^2}{\Sigma^2}\,dx,\qquad
v_V=-\frac{2a}{3}.
$$
The covector formulas use the positive $1/(4\pi)$ bulk Einstein pairing for $V''$ and both symmetric mixed entries in the vector test. They are bulk covector values at an endpoint, so no outward-flux sign is inserted.

For dimensionless $\delta=\epsilon/r^2>0$, write $s=1+\delta x^2$, $R=1+\delta$ and define
$$
A=\int_0^1\frac{x^2}{s^2}\,dx,\quad
C=\int_0^1\frac{x^2}{s}\,dx,\quad
D=\int_0^1\frac{1-x^2}{s}\,dx,\quad
E=\int_0^1\frac{1+x^2}{s}\,dx .
$$
The scalar matrix and vector coefficient in (1) are now scalars,
$$
M=\frac{rR}{2}(RA+C)>0,\qquad N_\partial=r^2RD.
$$
Integrating the derivative of $x(1-x^2)/s$, whose endpoint values vanish, gives $D=2RA$ and
$$
E=2(RA+C)=2\int_0^1\frac{1-x^2}{s^2}\,dx .
$$
The two momentum rows consequently reduce to
$$
\rho t=\frac{2aD}{E},\qquad
0=-\frac{2a}{3}+\rho Dt
  =a\left(\frac{2D^2}{E}-\frac23\right).
$$
Weighted Cauchy-Schwarz is strict because $1/s$ is nonconstant on the support of $(1-x^2)dx$ when $\delta>0$:
$$
D^2<\left(\int_0^1(1-x^2)dx\right)
       \left(\int_0^1\frac{1-x^2}{s^2}dx\right)=\frac{E}{3}.
$$
Therefore the odd-sector momentum rows hold **if and only if** $X_1'=\alpha_1'=0$ at that endpoint, given full metric Dirichlet values $q=0$ and Dirichlet lapse values $\alpha=0$. This applies separately at $r=1$ and $r=2$. Equality returns at $\delta=0$, so the round case cannot replace this finite-deformation test. This equivalence concerns the momentum rows alone: the metric-velocity rows, all bulk consistency equations, and actual time evolution remain separate obligations. No constrained shell datum violating this condition has been supplied.

### Even sector and shell tests

The smallest test that *also* allows a polar kernel coordinate to restore a failed metric trace uses the even sector. Its six spatial coefficients are $\lambda_0,\lambda_2,X_0,X_2,V_{{\rm p},2},C_{{\rm p},2}$. Keep both complementary shifts $b_2,\omega_{{\rm p},2}$, both lapse scalars, and the radial kernel shift $b=\lambda u,\ v^r=u(r)$.

The kernel Lie variation has $rr=\lambda' u+2\lambda u'$, zero $rA$, and $AB=2ru\,q^\circ_{AB}$. In the basis $Y_0=1,\ Y_2=P_2(x)$ the full metric rows in (1) therefore require
$$
 z_{V_{{\rm p},2}}=z_{C_{{\rm p},2}}=z_{X,2}=0,\qquad
 u=-z_{X,0}/(2r),\qquad z_\lambda+\lambda' u+2\lambda u'=0 .
$$
In the last equation $z_\lambda,\lambda,\lambda'$ are two-component harmonic coefficient vectors. The component transverse to $\lambda$ must vanish; the component parallel to $\lambda$ fixes the single slope $u'$. The relation for $u$ holds at two isolated endpoints and cannot be differentiated there to prescribe $u'$. In this sector $M$ is $2\times2$ and there is one polar vector row. These endpoint tests can be assembled independently of any claim about radial solvability.

First try the momentum channel $q=0$. Seek a smooth **nonzero shell profile** $p$ with $Bp|_{\partial I}=0,\ J_k^*p=0,\ L K_{\rm eff}p=0$ in the interior. For such a profile, $\alpha=u=0$ satisfies the displayed instantaneous bulk equations through $\dot{\mathcal T}_f=0$ for compact lapse tests. At that instant $h=0$ and $\dot p=0$. Later stabilization, including solvability for the lapse rate on the chosen realization, remains to be checked. In particular a further differentiation can require $L_fK_{\rm eff}(V''z+L^*\dot\alpha)=0$ with Dirichlet $\dot\alpha$; the cited weak coercivity theorem supplies no explicit deformation bound covering $\epsilon=1/100$. An unavoidable metric-row residual above would test the endpoint restriction only if the same profile also meets every bulk requirement of the chosen realization. A local endpoint jet satisfying a truncated list of equations is insufficient. The complementary configuration channel $p=0$ permits $u=0$ in the displayed instantaneous equations; it tests bulk lapse solvability together with the endpoint slope requirements, which under full metric Dirichlet values and Dirichlet lapse values $\alpha=0$ require $X_1'=\alpha_1'=0$ in the odd sector.

## Admissibility and decision rule

For any proposed pair require $Lq=0,\ J_k^*p=0,\ \mathcal T(p)=LK_{\rm eff}p=0$ on the shell and the starting traces above. Use compact radial smears for interior equalities. For the **same pair**, form the set of smooth choices $(u,\alpha)$ with the stipulated lapse values satisfying all bulk consistency equations, including
$$
 L(z+J_ku)=0,\qquad J_k^*h=0,\qquad
 \dot{\mathcal T}_f=-L_f K_{\rm eff}h=0
 \quad\text{for every compact lapse test } f .
$$
Keep redundant lapse secondaries. For $K_{\rm eff}h$, the analogous intermediate shift uses $h,h',h''$; expanded strongly these require up to fourth jets of $q,\alpha$. A subsequent strong $L$ can add up to two radial derivatives before cancellations. Compact testing can avoid moving those derivatives onto the profiles. Extension to endpoint smears requires the actual Green terms, including the two-Hessian flux for Dirichlet lapse tests with free slopes. If the realization requires separate adjoint domains for $V''q$ and $L^*\alpha$, check their intermediate images separately; cancellation in $Bh$ alone establishes only the combined trace. The reduced $H^1_0$ form supplies no slope trace or strong solvability result. [Lapse consistency](sources/lapse-consistency.md) | [Endpoint Green forms](../oblate-common-domain-preparation-2026-11-28/README.md)

A first-order endpoint obstruction requires a nonempty bulk-compatible set and failure of (1) for **every** member. A solution of (1) for one pair gives compatibility only for that pair. Even solvability for all smooth admissible pairs would be formal tangency; evolution invariance also requires a specified operator domain, well-posed constrained evolution and propagation of its compatibility conditions.

The pinned sources supply the metric, projections, formal differential operators and both algebraic inverses. The remaining calculation is to assemble the three-component odd block first, then the six-component even block for the kernel-coordinate test, including $D_0,D_1,V'',L,L^*$ and their needed radial derivatives in a common dual basis. A conclusion needs a solution of the constrained shell problem or a compatibility proof for its solution space. The shift certificate stores bounds for augmented matrices; it does not tabulate these physical differential maps. No admissible counterexample, invariant domain, or physical boundary condition has been established here.
