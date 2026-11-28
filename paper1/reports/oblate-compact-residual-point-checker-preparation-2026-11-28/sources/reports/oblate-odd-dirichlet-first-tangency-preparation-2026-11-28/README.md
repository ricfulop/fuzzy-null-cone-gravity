# Odd Dirichlet first-tangency preparation

**Independently reviewed analytical result; no new scientific execution.** On the original $N=3$, $m=0$, odd polar shell at $\epsilon=1/100$, there are smooth nonzero data satisfying the instantaneous compact-bulk constraints and consistency equations through $\dot{\mathcal T}=0$, together with full metric Dirichlet values and the free-shift momentum traces, for which no Dirichlet lapse preserves the momentum traces to first order. This rules out first tangency of that specified value-trace class on all such data. It does not rule out a stronger domain that excludes the constructed datum, and does not establish a common invariant domain, nonlinear stabilization, a final Dirac classification or a physical mode count.

The proof combines an explicit global scalar-constraint profile with the accepted [odd-lapse Dirichlet inverse](../oblate-odd-lapse-sign-pass-2026-11-28/README.md) and the [odd momentum-row identity](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md). The latter requires full metric Dirichlet values, Dirichlet lapse values $\alpha=0$, and the free-shift momentum annihilator $Bp=(p_\lambda,p_V)=0$. These hypotheses are retained throughout.

Use the exact oblate background
$$
\rho=r^2+\epsilon,\qquad \Sigma=r^2+\epsilon x^2,\qquad d=1-x^2,
$$
and coefficient variations
$$
U_{rr}=\lambda_1(r)x,\qquad
U_{xx}=\frac{X_1(r)x}{d},\qquad
U_{\phi\phi}=X_1(r)x\,d,\qquad
U_{rx}=\Sigma V_{{\rm p},1}(r).
$$
These are the $\lambda_1$, $X_1$, and $V_{{\rm p},1}$ columns in the
retained metric embedding used by the all-mode oblate verifier.

## Exact scalar row

Let
$$
\langle f\rangle_x=\frac12\int_{-1}^1 f(x)\,dx .
$$
For a compact odd lapse test $f=F(r)x$, the Cartesian identity
$\nabla^2(rx)=0$ gives
$$
\nabla^2(Fx)=xF''\,dr^2+(F'-F/r)\left(x\nabla^2r+dr\odot dx\right),
$$
where derivatives are taken at fixed $\epsilon$ and
$dr\odot dx=dr\otimes dx+dx\otimes dr$.  Pairing this expression with
$U$ in the covariant DeWitt density, including the single
$\sqrt{\det\sigma}=\Sigma$ factor, yields
$$
\langle Fx,Lq\rangle
=\frac12\int_1^2\left[a(r)X_1F''+B(q)(F'-F/r)\right]\,dr . \tag{1}
$$
The outer factor $1/2$ is the actual lapse-secondary normalization $L_fq=\tfrac12G(\nabla^2f,Tq)$. The functions below are coefficients of $G$, with its normalized angular average. The exact coefficient functions are
$$
a(r)=-\left\langle x^2\left(1+\frac{\rho}{\Sigma}\right)\right\rangle_x,
$$
$$
\beta_\lambda(r)=
-\left\langle r\rho x^2
\left(\frac{\epsilon d}{\Sigma^2}+\frac2\Sigma\right)\right\rangle_x,
$$
$$
\beta_X(r)=
\left\langle r x^2\left(
\frac{\rho}{\Sigma^2}-\frac2\Sigma-\frac1\rho\right)\right\rangle_x,
\qquad
\beta_V(r)=
\left\langle \frac{2r^2\rho d}{\Sigma}\right\rangle_x,
$$
and
$$
B(q)=\beta_\lambda\lambda_1+\beta_X X_1+\beta_VV_{{\rm p},1}.
$$
The signs needed below are qualitative and elementary on this shell:
$a(r)<0$ because its integrand is strictly positive off $x=0$, and
$\beta_V(r)>0$ because its integrand is nonnegative and positive on an
open angular set.  Integrating (1) by parts against compact $F$ shows
that the retained scalar-curvature row is
$$
Lq=\frac12\left[(aX_1)''-B'-B/r\right] . \tag{2}
$$

## A smooth shell profile with $Lq=0$

Set $\lambda_1=0$.  Equation (2) is solved exactly by forcing
$$
B=(aX_1)'-\frac{aX_1}{r}+\frac{C_0}{r}. \tag{3}
$$
Choose a nonzero constant $A$ and
$$
X_1(r)=(r-1)(2-r)\left(A+\eta(r-1)\right),\qquad
\eta=-A\left(1+\frac{a(1)}{2a(2)}\right).
$$
Then
$$
X_1(1)=X_1(2)=0,\qquad
X_1'(1)=A,\qquad
2a(2)X_1'(2)=a(1)X_1'(1).
$$
With
$$
C_0=-a(1)X_1'(1)
$$
define
$$
V_{{\rm p},1}(r)=
\frac{(aX_1)'-aX_1/r-a(1)X_1'(1)/r-\beta_X X_1}{\beta_V}. \tag{4}
$$
The denominator is smooth and positive.  At $r=1$ the numerator in
(4) vanishes by the definition of $C_0$; at $r=2$ it vanishes by the
slope relation above.  Hence
$$
q=(0,X_1,V_{{\rm p},1})
$$
is a smooth, nonzero profile on the shell satisfying
$$
Lq=0,\qquad q(1)=q(2)=0,\qquad X_1'(1)=A\ne0 .
$$
The angular fields are smooth retained harmonics; singular component factors at the chart poles are only coordinate factors. The profile therefore defines a smooth metric variation on the entire shell. No numerical evaluation of the angular integrals is needed for this existence proof.

## Instantaneous compact-bulk compatibility

Let the candidate value-trace class consist of smooth retained $(q,p)$ with
$$
q|_{r=1,2}=0,\qquad Bp|_{r=1,2}=(p_\lambda,p_V)|_{r=1,2}=0,
$$
and restrict the lapse coefficient perturbation to smooth Dirichlet values $\alpha|_{r=1,2}=0$. Bulk equalities below mean the formal differential equations tested against compact radial smears. No endpoint extension of a compact Green identity is assumed.

At the fixed static background, elimination of the nondegenerate complementary shift gives
$$
s_R[p]=-A_R^{-1}J_R^*p,\qquad
K_{\rm eff}=2W^{-1}-J_RA_R^{-1}J_R^*,
$$
$$
\dot q=K_{\rm eff}p+J_ku^k,\qquad
\dot p=-h,\qquad h=V''q+L^*\alpha,\qquad
\mathcal T_f(p)=L_fK_{\rm eff}p .
$$
Here $u^k$ are the null-shift coordinates, not their primary multiplier rates. The accepted [spatial Gram proof](../oblate-spatial-gram-regularity-2026-11-28/README.md) and [shift-complement certificate](../oblate-shift-complement-pass-2026-11-28/README.md) give smooth algebraic inverses on a neighborhood of the closed shell. The operators $L,L^*,J_R,J_R^*,V''$ are finite-order differential expressions with smooth radial coefficient matrices. Consequently $K_{\rm eff}$ is also local and preserves smoothness. No inverse of a radial differential operator is hidden in its definition at this fixed background.

For the explicit $q$ in (4), take $p=0$ and $u^k=0$. The starting constraints
$$
Lq=0,\qquad J_k^*p=0,\qquad \mathcal T_f(p)=0
$$
all hold. Also $s_R=0$, $\dot q=0$ and $L\dot q=0$, so the metric value traces are tangent for this choice at this instant.

The remaining compact lapse-consistency equation is
$$
\mathcal B_{\rm odd}(f,\alpha)
=L_fK_{\rm eff}L^*\alpha
=-L_fK_{\rm eff}V''q
\quad\hbox{for every compact odd lapse test }f. \tag{5}
$$
The right side is represented by a smooth radial source $b_q$: apply the local smooth-coefficient expressions to the smooth $q$ and move derivatives off compact test functions. An explicit formula for $b_q$ is unnecessary for existence. In the convention $f=F(r)x$, define it by
$$
\int_1^2 F(r)b_q(r)\,dr=-L_{Fx}K_{\rm eff}V''q .
$$
The accepted sign certificate and [factorization](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md) give
$$
\mathcal B_{\rm odd}(F,H)=\int_1^2 k(r)(rF'-F)(rH'-H)\,dr,
\qquad k(r)>0 .
$$
Thus (5) has a unique smooth odd Dirichlet solution $\alpha(r,x)=\alpha_1(r)x$: write $\alpha_1=ry$ and solve
$$
-(r^4ky')'=r b_q,\qquad y(1)=y(2)=0.
$$
This is the source of nonemptiness of the bulk-compatible multiplier set for the **same** constructed datum.

To transfer the compact bracket identity to this smooth Dirichlet second argument, fix any compact test $f$. Choose a smooth cutoff equal to one on a neighborhood of its support, and multiply $\alpha$ by that cutoff. Locality makes both the original differential pairing and the reduced form unchanged on the test support. The identity proved for two compact arguments therefore applies to $(f,\alpha)$. This proves (5), hence $\dot{\mathcal T}_f=0$, without using a two-Hessian identity for endpoint smears with free slopes.

The background, retained angular spaces and operators preserve magnetic number, equatorial reflection and azimuthal reflection. The three spatial coefficients $(\lambda_1,X_1,V_{{\rm p},1})$ form the axisymmetric equatorially odd polar sector. Its two shift directions are the complementary $b_1,W_{{\rm p},1}$; it has no kernel shift. Thus $h=V''q+L^*\alpha$ lies in that sector and pairs to zero with every other kernel row. Equivalently the formal compact identities $V''J_k=0$ and $LJ_k=0$ imply $J_k^*h=0$. Together with $p=0$, this gives instantaneous preservation of all null-shift secondaries. The complementary shift rates can be set to the smooth derivative $\dot s_R=-A_R^{-1}J_R^*\dot p$, preserving their eliminated secondary relation at this instant. No kernel direction in another symmetry sector is required to solve (5).

## Failure of first tangency for the stated value traces

For these very data, the set of smooth multipliers with Dirichlet lapse values satisfying the displayed instantaneous compact-bulk equations through $\dot{\mathcal T}=0$ is nonempty. Nevertheless the first momentum trace would require
$$
B\dot p=-B(V''q+L^*\alpha)=0 .
$$
Under the stated endpoint values, its two odd rows hold if and only if
$$
X_1'=\alpha_1'=0
$$
at each endpoint. The explicit profile has $X_1'(1)=A\ne0$ (and also a nonzero outer slope). Hence **every** smooth Dirichlet lapse fails at least one of these two rows at the inner endpoint, independently of its slope and irrespective of whether it solves the bulk equation. Other lapse or shift symmetry sectors cannot cancel this odd projection. In particular every member of the nonempty same-data bulk-compatible set fails the momentum trace. Computing the two reduced source functionals is not needed for this witness.

This proves that full metric Dirichlet values, the free-shift momentum annihilator and Dirichlet lapse values, combined with instantaneous compact-bulk constraints through $\dot{\mathcal T}=0$, do not define a trace class tangent to the formal constrained Hamiltonian velocity on all such data. The witness is a smooth shell profile, not merely an endpoint jet or arbitrary off-constraint datum.

## Exact scope

The conclusion is an instantaneous linearized first-tangency failure for this specified value-trace class. A stronger domain can exclude this datum, for example by requiring the derived metric slope condition $X_1'=0$. The argument does not determine whether such a stronger domain is nontrivial, invariant or well posed.

It does not construct a history satisfying all subsequent consistency equations, and does not claim that the datum lies on a final dynamically admissible nonlinear constraint surface. No physical null-boundary variational principle, common generator domain, nonlinear stabilization, final Dirac classification or physical degree count follows. Separate endpoint domains for the intermediate operators, and extension from compact smears to endpoint smears, remain obligations for any stronger realization. Their absence does not obstruct this test of instantaneous compact-bulk compatibility; imposing them as extra restrictions can remove the datum from the proposed domain.

This is a hand derivivation using previously accepted inverse certificates. No project module was imported, no new symbolic checker or numerical test was run, and no new experiment was launched. The coefficient row, global profile and compact-to-smooth transfer have been independently checked analytically; the mathematical statement and proof passed final independent review.
