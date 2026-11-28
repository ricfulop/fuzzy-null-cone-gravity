# A local certificate for the second compact compatibility condition

**Independently reviewed analytical method preparation.**
Work in the original, static, linearized $N=3$, $m=0$, equatorially odd
polar sector at $\epsilon=1/100$ on $[1,2]$. This note reduces the first
unevaluated time-jet condition to a local six-column calculation. It
specifies a sufficient point certificate; it does not evaluate that
certificate or predict its sign.

## The condition and the invariant point test

Use the operators and compact-support induction of the
[accepted finite-time-jet note](../oblate-compact-time-jet-preparation-2026-11-28/README.md):
$$
 H=V'',\quad K=K_{\rm eff},\quad \mathcal B=LKL^*,\quad
 D=\mathcal B_D^{-1},\quad
 \mathcal A=H-L^*DLKH,\quad \mathcal E=K\mathcal A.
 \tag{1}
$$
The scalar $D$ is the smooth odd Dirichlet inverse; no common realization
of all original generators is assumed. On the compact constrained space
$\mathcal Q_c=\{q\in C_c^\infty(1,2)^3:Lq=0\}$, put
$$
 P=r^4k,\quad F_*=r\int_1^r P(t)^{-1}\,dt,\quad
 w_0=HKL^*(F_*x),\quad \mu(q)=\langle w_0,q\rangle .
 \tag{2}
$$
The [accepted compact-source derivation](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md)
and [point certificate](../oblate-compact-residual-point-pass-2026-11-28/README.md)
give $\mu\ne0$ and compactness of $\alpha[q]=-DLKHq$ exactly when
$\mu(q)=0$. Consequently $\mathcal E q\in\mathcal Q_c$ on this kernel.
The next question is whether $\mu(\mathcal E q)=0$ is automatic there.

For $\chi_D=D LK w_0$, the accepted compact adjoint argument proves
$$
 \mu(\mathcal E q)=\langle w_1,q\rangle,\qquad
 w_1=HK(w_0-L^*\chi_D),\qquad q\in\ker\mu.
 \tag{3}
$$
Equation (3) uses compactness of both $q$ and $\alpha[q]$. It is not a
boundary-free adjoint identity on unrestricted generator arguments.
The pairing with $w_1$ extends to all $\mathcal Q_c$; the next condition
is automatic precisely when that extension is a constant multiple of
$\mu$.

For a smooth coefficient covector $v$, define
$$
 R_\lambda[v]=v_\lambda-\beta_\lambda v_V/\beta_V,\qquad
 \Delta[v]=\beta_Vv_\lambda-\beta_\lambda v_V,
 \qquad \beta_V>0.
 \tag{4}
$$
On the free $X=0$ slice of the full compact parametrization,
$\langle v,q\rangle=\int R_\lambda[v]u\,dr$.
For any representative $\widetilde w_1=w_1+c w_0$ with one constant $c$,
write $\Delta_i=\Delta[w_i]$, using $\widetilde w_1$ in the second slot.
The target is
$$
 \Omega=\Delta_0\Delta_1'-\Delta_0'\Delta_1
 =\beta_V^2\bigl(R_\lambda[w_0](R_\lambda[w_1])'
                  -(R_\lambda[w_0])'R_\lambda[w_1]\bigr).
 \tag{5}
$$
Primes mean increasing-$r$ derivatives at fixed $\epsilon$.
The constant ambiguity cancels. A certified $\Omega(r_0)\ne0$, with
$\Delta_0(r_0)\ne0$, makes the ratio of the two residuals nonconstant
on an interior neighborhood. Compact bump tests then show that the two
functionals are linearly independent on $\mathcal Q_c$. In particular
the second condition cuts $\ker\mu$ by exactly one further scalar
condition. This gives codimension two in $\mathcal Q_c$, and also for
profiles supported in a sufficiently small interval around $r_0$.
A zero-containing enclosure is inconclusive.

## Six columns and the full Einstein dual

Use hats for components in $(dr,r\,dx,r\,d\phi)$. Put
$\delta=\epsilon/r^2$, $s=1+\delta x^2$, $R=1+\delta$, and $d=1-x^2$.
The normalized metric has diagonal $(s/R,s/d,Rd)$ and volume density
$s$. The normalized angular DeWitt pairing $G_\delta$ includes this
single density and the angular average used in the frozen checkers.
Its physical radial extension is
$$
 G(U,V)=\int r^2G_\delta(\widehat U,\widehat V)\,dr.
 \tag{6}
$$
The common $1/(4\pi)$ convention is included in this angular average.
The [odd-lapse construction](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md)
provides the ordered columns
$$
 (B_0,\ldots,B_5)=
 (T_{\lambda_1},T_{X_1},T_{V_{\rm p},1},
  \widetilde D_{b_1},\widetilde D_{W_{{\rm p},1}},C).
$$
Here $C=-x^2E$ with $E_{rx}=E_{xr}=1$ and other entries zero;
the two tilded columns use the accepted finite tangent subtraction and
division by $\delta$. Let $\Gamma_5,\Gamma_6$ be the five/six Gram
matrices, $\Pi_5,\Pi_6$ their DeWitt orthogonal projections, and
$$
 C_\perp=C-\Pi_5C,\qquad g=G_\delta(C_\perp,C_\perp)<0.
$$
The accepted sign certificate makes both projections well defined on
the shell. Although DeWitt is indefinite, these nondegenerate subspaces
still admit orthogonal projections.

The old witness has the physical metric representative
$$
 \widehat z_0=\frac{4}{\epsilon g}C_\perp
 =\sum_{j=0}^5 (a_0)_j B_j,\qquad
 \Gamma_6 a_0=\frac4\epsilon e_5.
 \tag{7}
$$
Indices here are zero based. The block inverse identity gives
$\Gamma_6^{-1}e_5=(-\Gamma_5^{-1}h,1)/g$, where
$h=G_\delta((B_0,\ldots,B_4),C)$, proving the equivalence in (7).
The physical tensor $z_0$ differs from $TKL^*(F_*x)$ by metric Lie
variations. Their linearized spatial Einstein tensors vanish on this
flat background.

Restore the physical coframe before applying the full covariant
linearized Einstein operator:
$$
 E_0=\delta G[z_0],\qquad
 F_0=E_0-\tfrac12\sigma\,\operatorname{tr}_\sigma E_0.
 \tag{8}
$$
In three spatial dimensions this trace reversal is the inverse DeWitt
map: $G(U,F_0)=(4\pi)^{-1}\int U^{ij}(E_0)_{ij}\,dV$.
Thus $w_0=T^*GF_0$. All angular as well as radial components of $E_0$
are required for (8) and the next projection. The old radial-only
certificate output is insufficient to construct $F_0$.

## Eliminating the scalar particular solution modulo the old witness

Let $\Pi$ be the retained metric projection,
$n_s=(1-\Pi)\mathcal L_{v_s}\sigma$, and $\Pi_{\mathcal N}$ the
projection onto the nondegenerate complementary shift-normal image.
Then $\Pi_5=\Pi+\Pi_{\mathcal N}$ in this odd sector. The flat
linearized Bianchi identity implies
$G(F_0,\mathcal L_v\sigma)=0$ for compact vector fields. With
$A_R=-n_R^*Gn_R/2$ and $\tau=A_R^{-1}J_R^*w_0$, this gives
$$
 J_R^*w_0=-n_R^*GF_0,\quad n_\tau=2\Pi_{\mathcal N}F_0,\quad
 TKw_0=2\Pi_5F_0-\mathcal L_{v_\tau}\sigma.
 \tag{9}
$$
These identities use compact testing for the shift adjoint. They do
not impose new endpoint conditions on $w_0$.

For a compact odd scalar test $f(r)x$, set
$$
 Z_f=(1-\Pi_5)\nabla^2(fx),\qquad
 \widehat Z_f=b_f C_\perp,\qquad
 b_f=\frac{\delta(rf'-f)}{2r^2},\qquad
 t=G_\delta(C_\perp,\widehat F_0).
 \tag{10}
$$
Two flat identities are needed: the Hessian is DeWitt orthogonal to
every compact metric Lie variation, and
$G(\nabla^2(fx),F_0)=0$ by the Bianchi identity for $E_0$.
Using $L_fq=G(\nabla^2(fx),Tq)/2$ in (9) therefore gives
$$
 L_fKw_0=-G(Z_f,F_0).
 \tag{11}
$$
Let $\chi$ be any smooth particular solution of
$\mathcal B\chi=LK w_0$ on a connected interval. The reduced bracket
$\mathcal B(f,\chi)=-G(Z_f,Z_\chi)/2$, (6), and (10)--(11) yield
$$
 \int(rf'-f)\Lambda\,dr=0,\qquad
 \Lambda=\frac\delta2(gb_\chi-2t).
 \tag{12}
$$
The compact-test annihilator is $(r\Lambda)'+\Lambda=0$, so
$\Lambda=c/r^2$. Since $r^2\delta=\epsilon$ is fixed,
$gb_\chi-2t$ is a spatial constant. Also
$b_{F_*}=-4/(\epsilon g)$. It follows that, for one constant $d_0$,
$$
 \widehat Z_\chi=2\Pi_{C_\perp}\widehat F_0
                  +d_0\widehat Z_{F_*}.
 \tag{13}
$$
The other homogeneous solution is $r$, whose Cartesian Hessian
vanishes. The coefficient $d_0$ must be constant on the connected
interval; treating it as a radius-dependent choice would invalidate
the Wronskian cancellation.

The accepted metric identity $TKL^*\chi\equiv-Z_\chi$ modulo Lie
variations, together with (9) and (13), now gives
$$
 \widehat{TK(w_0-L^*\chi)}
 \equiv 2\Pi_6\widehat F_0-d_0\widehat z_0
 \quad\hbox{modulo metric Lie variations}.
 \tag{14}
$$
Consequently it suffices to restore and apply the Einstein operator to
$$
 \widehat z_1=2\Pi_6\widehat F_0=\sum_j(a_1)_jB_j,
 \qquad \Gamma_6a_1=2f_0,\quad
 (f_0)_i=G_\delta(B_i,\widehat F_0).
 \tag{15}
$$
The resulting retained covector $\widetilde w_1$ differs from (3) only
by a constant multiple of $w_0$. Equations (5) and (14) remove the need
for a global scalar quadrature in this point test. They do not remove
the Dirichlet inverse from the physical evolution problem.

## Radial Taylor data and the eight validated solves

Take $r_0=3/2$, $\delta_0=1/225$, $a=1/15$, and write $t_r=r-r_0$.
All stored grades are normalized Taylor coefficients, $v_j=v^{(j)}/j!$,
at fixed $\epsilon$. The source must differentiate the coframe,
columns, density, contractions and Gram entries before specializing
to this point.

For a general six-amplitude tensor $\widehat z=\sum u_jB_j$, define
the normalized full Einstein pairings $f_i=G_\delta(B_i,\widehat F[z])$.
They have a second-order radial stencil
$$
 f=\sum_{\ell=0}^2 C_\ell(r)u^{(\ell)}(r).
 \tag{16}
$$
The source must prove that rows $0,2$ of $C_2$ vanish identically as
rational functions, reflecting the absence of pure second normal
derivatives in radial Einstein rows. Those entries are exported as
empty zero term lists at every grade.

Enclose the Taylor coefficients $\Gamma_j$ through grade four and
$(C_\ell)_j$ through grade two. The same grade-zero preconditioner
serves all solves. First solve (7) at grades $j=0,\ldots,4$:
$$
 \Gamma_0(a_0)_j=d_j-\sum_{i=1}^j\Gamma_i(a_0)_{j-i},\qquad
 d_0=4e_5/\epsilon,\quad d_j=0\ (j>0).
 \tag{17}
$$
Then assemble $f_0$ through grade two by
$$
 (f_0)_j=\sum_{\ell=0}^2\sum_{i=0}^j
 (C_\ell)_i\frac{(j-i+\ell)!}{(j-i)!}(a_0)_{j-i+\ell}.
 \tag{18}
$$
Solve (15) at grades $j=0,1,2$ with right-hand side
$2(f_0)_j-\sum_{i=1}^j\Gamma_i(a_1)_{j-i}$.
Finally assemble the radial rows of $f_1$ through grade one using (18)
with $a_1$ and only $\ell=0,1$. Thus five plus three validated linear
solves suffice; no fourth-order global differential solve is performed.

The normalized basis columns have different physical retained scales.
Restoring the radial volume and actual coefficient embedding gives
$$
 (w_\lambda,w_X,w_V)=(r^2f_\lambda,f_X,r^3f_V).
 \tag{19}
$$
In particular the radial contractions reduce to the old anchors
$w_\lambda=\langle\rho x\,\delta G_{nn}\rangle_x$ and
$w_V=2\rho\langle(1-x^2)\delta G_{rx}\rangle_x$.
Use Taylor convolution with $r^2,r^3,\beta_\lambda,\beta_V$ through
grade one to form (4)--(5). First grades equal ordinary first
derivatives, so (5) needs no extra factorial.

## Exact interval evidence and decision rules

The implementation contract is
`n3_odd_compact_second_condition_wronskian_v1`. Each differentiated
angular integrand is reconstructed exactly as a finite rational linear
combination of $x^{2n}(1+\delta_0x^2)^{-k}$. Its angular integral is the
corresponding sum of $J_{n,k}=\int_0^1x^{2n}(1+\delta_0x^2)^{-k}\,dx$.
Export every term, including its rational coefficient, and every distinct
moment bracket.
Use 24 alternating terms and the adjacent partial sum when $k>0$,
with the strict tail guard $k\delta_0<1$; $k=0$ is exact.

Each angular integral is rounded outward once to the $2^{-128}$ grid.
With $Q=\operatorname{mid}\Gamma_0$ and exact $M=Q^{-1}$, require
$$
 \eta=\|I-M\boldsymbol\Gamma_0\|_\infty<1.
$$
Both exact inverse products are checked. For each interval right-hand
side $b$, take $v=M\operatorname{mid}b$ and enclose the correction by
$$
 \|a-v\|_\infty\le
 \frac{\|M(b-\boldsymbol\Gamma_0v)\|_\infty}{1-\eta}.
 \tag{20}
$$
Right-hand sides and solution boxes are rounded outward componentwise;
use the stored lower-grade boxes in (17). Centers, correction radii and preconditioner evidence remain exact
rationals; residual intervals retain exact rational endpoints. Round final
stencil sums, each physical covector convolution, each $\Delta$ grade,
and $\Omega$ outward; all internal arithmetic between these declared
sites is exact interval arithmetic.

The certificate stores eleven evidence fields in dependency order:
`specs`, `moments`, `angular`, `preconditioner`, `solve_a0`, `f0`,
`residual0`, `solve_a1`, `f1`, `residual1`, `omega`. Unavailable later
fields are null. The supervisor independently replays the arithmetic
from the differentiated integrand specifications; constructing those
specifications from geometry remains the authenticated source and its
controls' obligation.

Before using the new result, require $\beta_V(r_0)>0$ and strict
containment of the re-evaluated $\Delta_0(r_0)$ in the accepted open
coarse band $(-5292/1000,-5291/1000)$. The new representation need not
reproduce the old tiny interval byte for byte. Partial overlap with
the open band is unresolved; disjointness is a structural contradiction.
Either strict sign of $\Omega$ accepts. A zero-containing interval
leaves independence open. Other clean unresolved outcomes are an
inconclusive moment tail, unseparated $\beta_V$, singular midpoint or
nonstrict Neumann bound. Failed identities, controls, authentication
or malformed evidence are structural errors.

Eight required control groups cover fixed-$\epsilon$ frame Taylor
data; full Einstein conformal and gauge fixtures; radial Gauss--Codazzi
and the zero principal rows; DeWitt dual, density and projection
factors; Gram/stencil Taylor product rules; validated Taylor solves;
constant homogeneous shifts and either Wronskian sign; and moment,
rounding and large-rational handling. The run uses a single bounded
invocation, 300 seconds, 2 GiB sampled process-group RSS, one thread,
Python 3.12 and SymPy 1.14.0. Runtime is unmeasured. A clean unresolved
certificate exits zero with acceptance zero; operational failures
exit nonzero. The configured launch cutoff is 15:00 UTC on 2026-11-28.

## Scope of a possible pass

A strict point separation would establish independence of
$\mu\circ\mathcal E$ on $\ker\mu$ at zero initial momentum, in this
fixed odd sector. Some data satisfying the first compact condition
would then fail the second lapse derivative / third momentum
derivative trace condition. The twice-compatible space would still
be infinite dimensional. A miss would not establish automaticity.

No pass would prove independence of every later condition, nonzero
all-orders data, convergence of formal time jets, well-posed evolution,
a common invariant generator domain, nonlinear stabilization, final
Dirac classification or a physical degree-of-freedom count. No new
scientific evaluation, controls or experiment were executed to write
this note. Existing accepted sources and manuscript files are unchanged.
