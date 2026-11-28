# Compact constrained data and odd lapse compatibility

**Independently reviewed analytical result; no new scientific execution.** For the original
$N=3$, $m=0$, equatorially odd polar linearization at $\epsilon=1/100$
on $I=[1,2]$, the two lapse-source conditions reduce to one on compactly
supported metric data. Its kernel is infinite dimensional. With zero
initial momentum, those configurations admit a compact lapse and compact
instantaneous canonical velocity satisfying the compact-bulk equations
through $\dot{\mathcal T}=0$. This establishes nontrivial instantaneous
data with all endpoint jets zero. It does not establish an invariant
domain or an evolution on that domain.

The remaining functional is identified exactly below. Whether it vanishes
on every compact constrained configuration is still undetermined. The
conclusion does not contradict the earlier
[first-tangency failure for the value traces](../oblate-odd-dirichlet-first-tangency-preparation-2026-11-28/README.md):
that witness has a nonzero metric endpoint slope and is not compactly supported.

## Setting and the full compact scalar kernel

Use $\rho=r^2+\epsilon$, $\Sigma=r^2+\epsilon x^2$, $d=1-x^2$,
and $\langle f\rangle_x=\frac12\int_{-1}^1f\,dx$. Write the retained
metric coefficients as $q=(u,X,V)=(\lambda_1,X_1,V_{{\rm p},1})$.
Their covariant tensor is
$$
(Tq)_{rr}=ux,\qquad (Tq)_{rx}=\Sigma V,\qquad
(Tq)_{xx}=Xx/d,\qquad (Tq)_{\phi\phi}=Xxd.
$$
The accepted scalar row, including its lapse-secondary factor $1/2$, is
$$
Lq=\frac12\big[(aX)''-\mathcal C(q)'-\mathcal C(q)/r\big],
\qquad \mathcal C(q)=\beta_\lambda u+\beta_X X+\beta_V V,
\tag{1}
$$
where
$$
\begin{aligned}
a&=-\langle x^2(1+\rho/\Sigma)\rangle_x<0,\\
\beta_\lambda
 &=-\langle r\rho x^2(\epsilon d/\Sigma^2+2/\Sigma)\rangle_x,\\
\beta_X&=\langle rx^2(\rho/\Sigma^2-2/\Sigma-1/\rho)\rangle_x,\\
\beta_V&=\langle 2r^2\rho d/\Sigma\rangle_x>0.
\end{aligned}
$$
All coefficients are smooth on a neighborhood of the closed shell.

Let
$$
\mathcal Q_c=\{q\in C_c^\infty((1,2);\mathbb R^3):Lq=0\}.
$$
Integrating (1) once gives
$\mathcal C=(aX)'-aX/r+C_0/r$. Compact support forces $C_0=0$.
Consequently the map
$$
\mathcal P(u,X)=
\left(u,\ X,\
\frac{(aX)'-aX/r-\beta_\lambda u-\beta_X X}{\beta_V}\right)
\tag{2}
$$
is a linear bijection from $C_c^\infty(1,2)^2$ onto $\mathcal Q_c$.
Its inverse takes the first two components. In particular the slice
$u=0$ is not needed to exhaust this space. The map is local and
preserves support.

## One source condition vanishes identically

All adjoints here are formal compact-test adjoints. With the accepted
smooth pointwise inverses $W^{-1}$ and $A_R^{-1}$, put
$$
K_{\rm eff}=2W^{-1}-J_RA_R^{-1}J_R^*,\qquad
b_q=-LK_{\rm eff}V''q.
\tag{3}
$$
The source is normalized by $\int F b_q\,dr=-L_{Fx}K_{\rm eff}V''q$.
The [linearized reduction](sources/lapse-consistency-README.md)
and the [fixed-shell inverses](../oblate-shift-complement-pass-2026-11-28/README.md)
make every operator in (3) local with smooth coefficients. Thus compact
$q$ gives compact $b_q$.

For every such $q$, even before imposing $Lq=0$,
$$
M_1(q):=\int_1^2 r b_q(r)\,dr=0.
\tag{4}
$$
Indeed $L_fv=\frac12G(\nabla^2f,Tv)$ and the Cartesian function $rx$
has zero Hessian. Formally $L^*(rx)=0$. To use only the original
compact-test identity, multiply $r$ by a compact cutoff equal to one
on a neighborhood of the support of $K_{\rm eff}V''q$.
No endpoint Green identity is required.

The [accepted odd lapse form](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md)
and its [fixed-shell sign certificate](../oblate-odd-lapse-sign-pass-2026-11-28/README.md)
give
$$
\mathcal B(F,H)=\int_1^2 k(r)(rF'-F)(rH'-H)\,dr,\qquad k(r)>0.
$$
Write $P(r)=r^4k(r)>0$ and
$$
B_q(r)=\int_1^r t b_q(t)\,dt,\qquad
M_2(q)=\int_1^2\frac{B_q(r)}{P(r)}\,dr.
\tag{5}
$$
The unique smooth Dirichlet lapse $\alpha_1=ry$ satisfies
$$
-(P y')'=r b_q,\qquad y(1)=y(2)=0,\qquad
y'=\frac{c_0-B_q}{P},\qquad
c_0=\frac{M_2(q)}{\int_1^2P^{-1}\,dr}.
\tag{6}
$$
Since $B_q(1)=B_q(2)=0$ by (4), both endpoint slopes vanish exactly
when $M_2(q)=0$.

For compact $b_q$, this is also equivalent to $\alpha_1$ being compact.
On endpoint collars the equation in (6) is homogeneous. Zero value
and zero slope at the adjacent endpoint force $y=0$ throughout each
collar. The converse follows from compactness. More locally, if $q$
is supported in an open interval $J$ with compact closure in $(1,2)$
and $M_2(q)=0$, both $b_q$ and $\alpha_1$ are compactly supported in $J$.

## A nontrivial instantaneous compatibility space

The map $M_2:\mathcal Q_c\longrightarrow\mathbb R$ is linear. Therefore
$$
\mathcal Q_c^0:=\ker M_2
\tag{7}
$$
has algebraic codimension zero or one in $\mathcal Q_c$ and is infinite
dimensional. The same conclusion holds after restricting the two free
profiles in (2) to any fixed open $J$ with compact closure in $(1,2)$.
This existence statement does not require evaluating $M_2$.

For $q\in\mathcal Q_c^0$, take initial $p=0$ and null-shift coordinates
$u^k=0$. The lapse from (6) is compact, and
$$
\dot q=0,\qquad
\dot p=-h,\qquad h=V''q+L^*\alpha\in C_c^\infty(1,2)^3.
\tag{8}
$$
The initial constraints $Lq=0$, $J_k^*p=0$, and
$\mathcal T_f(p)=L_fK_{\rm eff}p=0$ hold. Equation (6) gives
$LK_{\rm eff}h=0$, hence $\dot{\mathcal T}_f=0$.
There is no kernel shift in this odd polar block; symmetry separates
the other kernel rows, as in the accepted first-tangency argument.
Thus their instantaneous preservation also holds. The complementary
shift satisfies $s_R=0$ initially and its rate can be chosen as the
compact expression $\dot s_R=-A_R^{-1}J_R^*\dot p$.

All endpoint jets of the canonical velocity in (8) vanish. This proves
first tangency to zero endpoint jets for an infinite-dimensional family
of configurations, at zero initial momentum, with the stated
instantaneous compact-bulk consistency. It is not a claim of tangency
to the slice $p=0$: $\dot p$ need not vanish.

## Exact local test for automatic compatibility

Define the unrestricted smooth homogeneous lapse profile
$$
F_*(r)=r\int_1^r P(t)^{-1}\,dt.
\tag{9}
$$
It has $rF_*'-F_*=1/(r^2k)$ and
$\mathcal B(H,F_*)=\int(H/r)'\,dr=0$ for compact $H$.
It is used as a formal test, not as a Dirichlet multiplier.
Integration by parts in (5), using both zero endpoint values of $B_q$,
gives
$$
M_2(q)=-\int_1^2F_* b_q\,dr
=\langle w,q\rangle,\qquad
z_*=K_{\rm eff}L^*(F_*x),\quad w=V''z_* .
\tag{10}
$$
The adjoint moves in (10) are valid because $q$ and its local images
are compact. Equivalently cut off $F_*$ outside a neighborhood of that
support. The [curvature-Hessian Green form](../oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md)
then contributes no boundary term. Also $Lz_*=0$ as a formal interior
equation; that statement alone gives no identity for $V''z_*$.

Write $w=(w_\lambda,w_X,w_V)$, $h_*=w_V/\beta_V$. Substituting (2)
into (10) and moving the derivative off $(aX)'$ yields
$$
\begin{aligned}
M_2(\mathcal P(u,X))&=\int_1^2(R_\lambda u+R_X X)\,dr,\\
R_\lambda&=w_\lambda-\beta_\lambda h_*,\\
R_X&=w_X-(a/r+\beta_X)h_*-a h_*'.
\end{aligned}
\tag{11}
$$
There is no $a'h_*$ term, since $\int h_*(aX)'=-\int a h_*'X$.
The fundamental lemma shows that $M_2$ vanishes on all of $\mathcal Q_c$
if and only if both residual functions in (11) vanish identically.
Otherwise (7) has codimension exactly one. A nonzero residual at one
interior point permits a compact bump in the corresponding free
profile and gives a constrained datum failing the lapse-slope test.
No such nonzero value is asserted here.

The identity criterion can also be written
$$
V''K_{\rm eff}L^*(F_*x)\in\operatorname{im}L^*
\quad\hbox{on unrestricted smooth odd scalar profiles}.
\tag{12}
$$
Indeed solve $\chi'-\chi/r=2h_*$, with no endpoint condition. The
normalized adjoint of (1) has components
$$
L^*(\chi x)=
\bigl(\beta_\lambda h_*,\
\beta_Xh_*+a(h_*'+h_*/r),\
\beta_Vh_*\bigr).
$$
Thus it equals $w$ exactly when (11) vanishes. The ambiguity
$\chi\mapsto\chi+cr$ changes no component.

## A local representative for a future residual calculation

This section identifies an unevaluated calculation; it reports no new
coefficient or interval certificate. Let $\Pi$ project onto the retained
metric tangents, $n_s=(1-\Pi)\mathcal L_{v_s}\sigma$, and $P_{\mathcal N}$
project onto the normal shift image. Put $H=\nabla^2(F_*x)$ and
$\tau=A_R^{-1}J_R^*L^*(F_*x)$. The flat compact identity
$G(H,\mathcal L_{v_s}\sigma)=0$ and $A_R=-n_R^*G n_R/2$ give
$$
n_\tau=P_{\mathcal N}(1-\Pi)H,\qquad
Tz_*=H-\mathcal L_{v_\tau}\sigma-Z_{F_*x},
\quad Z_f=(1-P_{\mathcal N})(1-\Pi)\nabla^2 f.
\tag{13}
$$
The first two terms on the right are continuum metric Lie variations.
Their linearized spatial Einstein tensors vanish. Consequently $w$ can
be calculated from the metric representative $-Z_{F_*x}$.

Use the five columns $U$, their Gram $\Gamma_5$, and sixth column $C$
of the odd-lapse certificate. In the normalized coframe
$(dr,r\,dx,r\,d\phi)$ define
$$
C_\perp=C-U\Gamma_5^{-1}\langle U,C\rangle_\delta,\qquad
g=\langle C_\perp,C_\perp\rangle_\delta<0.
$$
Since $\delta=\epsilon/r^2$ and $k=-\delta^2g/(8r^2)$, the accepted
Hessian factorization gives the local representative
$$
-\widehat Z_{F_*x}=\frac{4}{\epsilon g(\delta)}C_\perp(\delta,x).
\tag{14}
$$
Thus the future calculation need not integrate $F_*$ explicitly.
It must restore both physical coframe indices, differentiate at fixed
$\epsilon$, apply the linearized spatial Einstein tensor, and pair
with the actual retained tangent columns in the density $\Sigma$.
The formal bulk Hessian has the positive normalization $1/(4\pi)$.
$R_\lambda$ uses only the radial-index Einstein rows and no derivative
of $w_V$; a certified nonzero value would already settle the
nonautomatic branch. Automatic compatibility requires both identities
in (11) throughout the shell.

## Limits and next question

The infinite-dimensional space (7) and the exact residual criterion are
analytical consequences of the accepted original-model coefficients
and fixed-shell inverses. The residuals themselves remain unevaluated.
No conclusion chooses between codimension zero and one.

Neither outcome alone establishes invariance. In particular, a compact
instantaneous velocity does not prove that subsequent derivatives
remain in the compatibility space or that a well-posed constrained
evolution exists. This note does not define a common closed domain for
all original generators and intermediate operators. It does not give
a physical null-boundary theory, nonlinear stabilization, a final
Dirac classification, or a physical degree-of-freedom count.

No project module was imported, no scientific checker or manufactured
control was run, and no experiment was launched for this hand derivation.
