# Compact odd stationary configurations with a Dirichlet lapse

**Independently reviewed analytical result; no scientific checker was executed.** Fix the original
static, linearized odd polar $N=3$, $m=0$, $\ell=1$ sector on $1\le r\le2$
at $\epsilon=1/100$. Let $q=(\lambda_1,X,V)$ denote the three retained
coefficients, with $X=X_1$ and $V=V_{{\rm p},1}$, and let $\alpha$ denote
the radial lapse coefficient multiplying $x$. Write $H=V''$ for the formal
bulk curvature Hessian and $L$ for the scalar constraint row. The equations
are tested against compact radial smears, with coefficient pairing $dr$.

**Theorem.** Suppose $q\in C_c^\infty((1,2);\mathbb R^3)$, $Lq=0$, and
$\alpha\in C^\infty([1,2])$ has $\alpha(1)=\alpha(2)=0$. Then
$$
 Hq+L^*\alpha=0\quad\Longrightarrow\quad q=0,\quad\alpha=0 .
 \tag{1}
$$
This excludes a compact stationary metric configuration with a compensating
Dirichlet lapse at zero initial momentum. The
[zero-lapse stationary Hessian analysis](../oblate-odd-stationary-radial-block-preparation-2026-11-28/README.md)
supplies the invertible radial block and a strict scalar sign. The additional
step is to retain the lapse and impose $Lq=0$ in the same elimination.

## Rows and formal adjoint

Use $y=(\lambda_1,V)^{\mathsf T}$ and define
$$
 \delta=\epsilon/r^2,\quad R=1+\delta,\quad s=1+\delta x^2,\quad
 \rho=r^2R,\quad \Sigma=r^2s,\quad
 I_j=\int_0^1 x^2s^{-j}\,dx,\quad D_{\rm ang}=\int_0^1(1-x^2)s^{-1}\,dx .
$$
The radial rows and the principal coefficient of the angular row of $H$ are
$$
 \begin{aligned}
 (Hq)_y&=By+bX'+cX,\\
 B&=\begin{pmatrix}
 -R^2I_3 & 2rR I_1\\
 2rR I_1 & -2\rho(2D_{\rm ang}-2/3)
 \end{pmatrix},&
 b&=\binom{R I_2/r}{-2/3},\qquad C=I_1/r^2 .
 \end{aligned}
 \tag{2}
$$
Here $c(r)$ is a smooth column. Compact-test symmetry of $H$ makes the
$y$ contribution to $(Hq)_X$ equal to $-(b^{\mathsf T}y)'+c^{\mathsf T}y$.
The $X$ contribution is $CX''$ plus smooth terms of order at most one.
The pinned radial-block proof gives $B<0$ and
$$
 A=C+b^{\mathsf T}B^{-1}b<0
 \tag{3}
$$
on the entire closed physical shell.

Put $\beta=(\beta_\lambda,\beta_V)^{\mathsf T}$ and
$U=\beta^{\mathsf T}y+\beta_X X$. The
[compact scalar-row derivation](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md)
gives $Lq=((aX)''-U'-U/r)/2$. Moving derivatives onto a compact scalar
test, or off a compact coefficient test, gives the formal adjoint
$$
 (L^*\alpha)_y=\tfrac12\beta(\alpha'-\alpha/r),\qquad
 (L^*\alpha)_X=\tfrac12\big[a\alpha''+\beta_X(\alpha'-\alpha/r)\big] .
 \tag{4}
$$
In particular the sign of the first-derivative lapse coupling in the
radial rows is positive. The term $(aX)''$ moves both derivatives onto
$\alpha$ before multiplication by $a$.

The physical scalar coefficients simplify to
$$
 a=-\tfrac13-RI_1,\qquad
 \beta_\lambda=-rR(I_1+RI_2),\qquad
 \beta_V=2\rho D_{\rm ang}>0 .
 \tag{5}
$$
For $\beta_\lambda$, substitute $\epsilon(1-x^2)=\rho-\Sigma$ into
$-r\rho\int_0^1 x^2[\epsilon(1-x^2)/\Sigma^2+2/\Sigma]\,dx$.
The other two coefficients follow from their angular integrands
$-x^2(1+\rho/\Sigma)$ and $2r^2\rho(1-x^2)/\Sigma$.

## The coupled principal matrix

The radial rows of (1) determine $y$ everywhere:
$$
 y=-B^{-1}\!\left[bX'+cX+\tfrac12\beta(\alpha'-\alpha/r)\right].
 \tag{6}
$$
Substitute this expression in the $X$ row of (1) and in $Lq=0$, in
that order. The derivative of $y$ enters these rows through
$-(b^{\mathsf T}y)'$ and $-(\beta^{\mathsf T}y)'/2$, respectively.
Together with $CX''$, $a\alpha''/2$ and $aX''/2$ in the corresponding
rows, these terms give the following matrix multiplying $(X'',\alpha'')$:
$$
 M=\begin{pmatrix}
 A & (a+b^{\mathsf T}B^{-1}\beta)/2\\
 (a+\beta^{\mathsf T}B^{-1}b)/2 & \beta^{\mathsf T}B^{-1}\beta/4
 \end{pmatrix}.
 \tag{7}
$$
Every derivative of a coefficient in (6) contributes only to lower-order
terms. These terms are smooth and linear homogeneous in $X,\alpha,X',\alpha'$.

For $e_V=(0,1)^{\mathsf T}$ and $b_V=-2/3$, (2) and (5) give
$$
 \beta+\rho b
 =\binom{-rR I_1}{\rho(2D_{\rm ang}-2/3)}
 =-\tfrac12 B e_V,\qquad
 a+\rho C=-\tfrac13=\tfrac12 b_V .
 \tag{8}
$$
It follows that $a+b^{\mathsf T}B^{-1}\beta=-\rho A$. For the last entry
of (7), expand the square using $\beta=-\rho b-Be_V/2$:
$$
 \begin{aligned}
 \beta^{\mathsf T}B^{-1}\beta
 &=\rho^2 b^{\mathsf T}B^{-1}b+\rho b_V+B_{VV}/4\\
 &=\rho^2 A-\rho(RI_1+D_{\rm ang}+1/3)
 =\rho^2 A-4\rho/3 .
 \end{aligned}
 \tag{9}
$$
The last equality uses $D_{\rm ang}+RI_1=1$, since
$(1-x^2)/s=1-Rx^2/s$ pointwise. Hence
$$
 M=\begin{pmatrix}
 A & -\rho A/2\\
 -\rho A/2 & \rho^2 A/4-\rho/3
 \end{pmatrix},\qquad
 \det M=-\rho A/3>0 .
 \tag{10}
$$
Its quadratic form is $A(\xi-\rho\eta/2)^2-\rho\eta^2/3$. Thus $M$ is
negative definite and, by continuity on the compact shell, uniformly
nonsingular. Equation (7) therefore yields a regular homogeneous system
of two second-order ODEs for $(X,\alpha)$.

## Endpoint support and uniqueness

For a compact $q$ satisfying the stationary rows, the Dirichlet
condition on a smooth lapse is equivalent to compact support of that
lapse in $(1,2)$. Indeed $q$ and its derivatives vanish on both outer
collars. The $V$ row of (4) there gives $\beta_V(\alpha'-\alpha/r)=0$,
so $\alpha=c_i r$ on each collar. Each endpoint value forces the
corresponding $c_i=0$. The converse follows because a compact lapse
has zero endpoint values. This argument concerns the outer collars
and requires no hypothesis about interior gaps in the support of $q$.

Choose a point on either collar. Both $X,\alpha$ and their first
derivatives vanish there. Uniqueness for the regular linear ODE with
principal matrix (10) forces $X=\alpha=0$ throughout $[1,2]$. Equation
(6) then gives $y=0$, proving (1).

## Consequence for the eliminated stationary equation

Let $\mathcal Q_c=\{q\in C_c^\infty((1,2);\mathbb R^3): Lq=0\}$, write
$K=K_{\rm eff}$, and let $D=(LKL^*)_D^{-1}$ be the accepted
[smooth scalar Dirichlet inverse](../oblate-odd-lapse-sign-pass-2026-11-28/README.md).
The [compact time-jet equations](../oblate-compact-time-jet-preparation-2026-11-28/README.md)
define $\alpha[q]=-DLKHq$ and $\mathcal A=H-L^*DLKH$.
Applying $LK$ to $Hq+L^*\alpha=0$ gives $(LKL^*)\alpha=-LKHq$ in
the interior. Uniqueness with zero Dirichlet values identifies
$\alpha=\alpha[q]$. Conversely, for $q\in\mathcal Q_c$ with $\mathcal A q=0$,
this smooth Dirichlet lapse satisfies the full coefficient equation
$Hq+L^*\alpha[q]=0$. Thus (1) gives
$$
 \mathcal Q_c\cap\ker\mathcal A=\{0\}.
 \tag{11}
$$
A conclusion about $\ker\mathcal E$ for $\mathcal E=K\mathcal A$ would
require additional control of $\ker K$ on the image of $\mathcal A$.
The [finite-closure criterion](../oblate-compact-all-orders-closure-preparation-2026-11-28/README.md)
concerns successive compatibility tests for possibly nonstationary
data. Its residual identity and the existence of nonzero all-orders
formal data remain open. Equation (11) supplies neither a common
invariant Hamiltonian domain nor a well-posed flow. Nonlinear
stabilization, final Dirac classification and the physical degree count
also remain open.
