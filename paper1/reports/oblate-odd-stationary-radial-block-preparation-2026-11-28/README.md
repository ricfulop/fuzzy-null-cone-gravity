# The compact kernel of the odd stationary Hessian is trivial

**Independently reviewed analytical result; no scientific checker was executed.** Work in the
original static, linearized $N=3$, $m=0$ equatorially odd polar sector at
$\epsilon=1/100$ on $1\le r\le2$. This note analyzes the formal bulk stationary equation
$$
  Hq=V''q=0
$$
for the retained odd coefficients
$$
  q=(\lambda_1,X_1,V_{{\rm p},1}).
$$
It first proves that the zero-order radial block coupling
$(\lambda_1,V_{{\rm p},1})$ is uniformly invertible on the fixed shell. It then
eliminates those radial variables from the remaining $X_1$ row and proves that
the resulting scalar principal coefficient is strictly negative. Consequently
the formal bulk curvature Hessian $H=V''$ has trivial kernel on
$C_c^\infty((1,2);\mathbb R^3)$ in this retained odd sector, without imposing
the scalar row $Lq=0$.

The calculation uses the physical coordinate representatives
$$
  U_{rr}=\lambda_1 x,\qquad U_{rx}=\Sigma V,
$$
with
$$
  \rho=r^2+\epsilon,\qquad
  \Sigma=r^2+\epsilon x^2,\qquad
  d=1-x^2,\qquad
  \lambda=\frac{\Sigma}{\rho}.
$$
The compact curvature Hessian pairs a test tensor with the linearized Einstein
tensor by
$$
  \langle u,V''v\rangle_{\rm bulk}
  =\frac1{4\pi}\int U^{ij}\delta G_{ij}[\widetilde V]\,dV .
  \tag{1}
$$
The normalized point-gate radial rows use the same contractions
$$
  w_\lambda=\langle \rho x\,\delta G_{nn}\rangle_x,\qquad
  w_V=2\rho\langle d\,\delta G_{rx}\rangle_x .
  \tag{2}
$$
These conventions match the
[compact-residual point preparation](../oblate-compact-residual-point-preparation-2026-11-28/README.md),
the
[full-Einstein point-gate preparation](../oblate-compact-second-condition-preparation-2026-11-28/README.md),
and the
[curvature-Hessian boundary derivation](../oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md).

## Physical radial rows

The full Gauss-Codazzi formulas for the radial-index Einstein variations have
no pure normal second derivatives. More specifically, for a general
axisymmetric variation
$$
  U_{rr}=A,\qquad U_{rx}=B,\qquad
  U_{xx}=P,\qquad U_{\phi\phi}=Q,
$$
their normal-derivative dependence in the two radial rows enters only through
the first derivatives $P_r,Q_r$ of the tangential components. The normal and
mixed components $A,B$ appear algebraically and through angular
$x$-derivatives. Specializing to the $X_1=0$ slice therefore produces a
zero-order block in $\lambda_1,V$; this is a stronger statement than the
vanishing $C_2$ check in the frozen full-Einstein stencil.

The resulting entries are
$$
\begin{aligned}
 \delta G_{nn}[\lambda_1]
   &=-\lambda_1\,\frac{r^2\rho x}{\Sigma^3},&
 \delta G_{nn}[V]
   &=\frac{2rVx}{\Sigma},\\
 \delta G_{rx}[V]
   &=-V\,\frac{r^2-\epsilon x^2}{\Sigma}.
\end{aligned} \tag{3}
$$
With $\langle f\rangle=\int_0^1f(x)\,dx$, (2) gives
$$
\begin{aligned}
H_{\lambda\lambda}
  &=-r^2\rho^2\left\langle\frac{x^2}{\Sigma^3}\right\rangle,&
H_{\lambda V}
  &=2r\rho\left\langle\frac{x^2}{\Sigma}\right\rangle,\\
H_{VV}
  &=-2\rho\left\langle
      \frac{(1-x^2)(r^2-\epsilon x^2)}{\Sigma}
    \right\rangle .
\end{aligned} \tag{4}
$$

The transposed entry is the same. Directly computing the
$\lambda_1\mapsto\delta G_{rx}$ integrand, subtracting the
$V\mapsto\delta G_{nn}$ integrand, and removing the common scalar factor
$rR$ leaves the normalized angular total derivative
$$
 \frac{d}{dx}\left(\frac{x(1-x^2)}{1+\delta x^2}\right)
 =
 \frac{(1-x^2)(1-\delta x^2)}{(1+\delta x^2)^2}
 -\frac{2x^2}{1+\delta x^2}. \tag{5}
$$
The primitive $x(1-x^2)/(1+\delta x^2)$ vanishes at $x=0,1$, so
$H_{V\lambda}=H_{\lambda V}$, as also required by formal compact Hessian
symmetry.

## Determinant reduction

Put
$$
  \delta=\frac{\epsilon}{r^2},\qquad
  R=1+\delta,\qquad
  S=1+\delta x^2,\qquad
  \Sigma=r^2S,\qquad
  \rho=r^2R,
$$
and define
$$
 I_j=\int_0^1\frac{x^2}{(1+\delta x^2)^j}\,dx,\qquad
 D=\int_0^1\frac{1-x^2}{1+\delta x^2}\,dx .
$$
The block (4) becomes
$$
B=
\begin{pmatrix}
 -R^2 I_3 & 2rR I_1\\
  2rR I_1 & -2r^2R\,K
\end{pmatrix},\qquad
K=\int_0^1\frac{(1-x^2)(1-\delta x^2)}
                  {1+\delta x^2}\,dx .
\tag{6}
$$
Since
$$
  1-\delta x^2=2-(1+\delta x^2),
$$
one has
$$
  K=2D-\frac23.
$$
Thus
$$
 \det B
 =2r^2R^2T(\delta),\qquad
 T=RI_3\left(2D-\frac23\right)-2I_1^2 .
 \tag{7}
$$

The Taylor series around $\delta=0$ are
$$
 RI_3
 =\sum_{n\ge0}(-1)^n
   \frac{(n+1)^2}{(2n+1)(2n+3)}\,\delta^n,
 \tag{8}
$$
and
$$
 K:=2D-\frac23,\qquad
 K_0=\frac23,\qquad
 K_n=(-1)^n\frac4{(2n+1)(2n+3)}\quad(n\ge1).
 \tag{9}
$$
Also
$$
 I_1=\sum_{n\ge0}\frac{(-1)^n}{2n+3}\delta^n,\qquad
 [I_1^2]_n=(-1)^n\frac{S_n}{n+3},\qquad
 S_n=\sum_{i=0}^n\frac1{2i+3}.
 \tag{10}
$$
The first two grades cancel:
$$
  [RI_3K]_0=\frac29=[2I_1^2]_0,\qquad
  [RI_3K]_1=-\frac4{15}=[2I_1^2]_1.
$$
At grade two,
$$
\begin{aligned}
 [RI_3K]_2
 &=\frac9{35}\frac23+\frac{16}{225}+\frac13\frac4{35}
   =\frac{442}{1575},\\
 [2I_1^2]_2
 &=2\frac{71}{525}
   =\frac{426}{1575}.
\end{aligned}
$$
Therefore
$$
  T_0=T_1=0,\qquad
  T_2=\frac{16}{1575},
$$
and the corrected near-round determinant is
$$
  \det B
  =\frac{32}{1575}r^2\delta^2+O(\delta^3).
  \tag{11}
$$

## Uniform positive determinant on the shell

Equation (8) gives
$$
  |(RI_3)_n|\le\frac13
$$
for every coefficient. From (9),
$$
\sum_{n\ge0}|K_n|
=\frac23+\sum_{n\ge1}\frac4{(2n+1)(2n+3)}
=\frac43 .
$$
For (10), $S_n/(n+3)\le1/6$: the cases $n=0,1$ are direct, and for
$n\ge2$ the numerator grows by at most $1/7<1/6$ while $(n+3)/6$ grows
by $1/6$. Hence every coefficient of
$$
T=RI_3K-2I_1^2
$$
obeys
$$
  |T_n|\le \frac13\cdot\frac43+\frac13=\frac79.
$$
Since $T_0=T_1=0$ and $T_2=16/1575$, for $0<\delta\le1/100$,
$$
T(\delta)
\ge
\delta^2\left(
  \frac{16}{1575}
  -\frac79\sum_{m\ge1}\delta^m
\right)
=\delta^2\left(
  \frac{16}{1575}-\frac{7\delta}{9(1-\delta)}
\right).
$$
The bracket is strictly positive because
$$
  \frac{7\delta}{9(1-\delta)}
  \le\frac7{891}
  <\frac{16}{1575}.
$$
Therefore $T(\delta)>0$ on the closed fixed-shell range
$\delta\in[1/400,1/100]$.

The leading principal entry is negative:
$$
  B_{11}=-R^2I_3<0.
$$
Together with $\det B>0$, this proves that the algebraic
$(\lambda_1,V_{{\rm p},1})$ block is negative definite and uniformly
invertible throughout the shell.

## Scalar principal coefficient

Restore the $X_1$ profile and write
$$
  y=(\lambda_1,V_{{\rm p},1})^{\mathsf T}.
$$
Because the radial Einstein rows contain no $y'$ term, their contribution to
the formal Hessian has the local form
$$
  H_y=B\,y+bX_1'+cX_1 . \tag{12}
$$
To isolate the $X_1'$ coefficient, set $X_1=0$ at the radius and take
$U'_{AB}=X_1' x\,q^{\rm round}_{AB}$. With radial lapse $N_r=\sqrt{\Sigma/\rho}$ and increasing-$r$ unit normal
$n=N_r^{-1}\partial_r$, the variations of the two mixed-index second
fundamental curvatures are
$$
  \delta k_x{}^x=\frac{X_1'x}{2N_r\Sigma},\qquad
  \delta k_\phi{}^\phi=\frac{X_1'x}{2N_r\rho}.
$$
The Gauss and Codazzi rows give
$$
  \delta G_{nn}=\frac{rx}{\Sigma^2}X_1',\qquad
  \delta G_{rx}=-\frac{1}{2\rho}X_1',
$$
where the derivative of $N_r^{-1}$ in the Codazzi row cancels the angular
connection term proportional to $\epsilon x^2/\Sigma$. Pairing with the
weights in (2) gives
$$
  b=\begin{pmatrix} R I_2/r\\ -2/3\end{pmatrix}.
  \tag{13}
$$

The $X_1''$ coefficient comes only from the angular row. Put
$U^X_{AB}=xq^{\rm round}_{AB}$ and $M=\gamma^{-1}U^X$. Its eigenvalues are
$x/\Sigma$ and $x/\rho$. The pure second-radial variation of the angular
Einstein tensor is
$$
  \frac{-U^X+\gamma\,\operatorname{tr}M}{2\lambda}\,X_1''.
$$
Contracting with the physical $X_1$ test and density gives the positive
coefficient
$$
\begin{aligned}
  C
  &=\int_0^1\frac{\Sigma}{2\lambda}
      \left((\operatorname{tr}M)^2-\operatorname{tr}(M^2)\right)\,dx\\
  &=\int_0^1\frac{x^2}{\Sigma}\,dx
   =\frac{I_1}{r^2}.
\end{aligned} \tag{14}
$$

Under the coefficient pairing with measure $dr$, the formal adjoint of
$b\partial_r+c$ is
$$
  y\longmapsto -(b^{\mathsf T}y)'+c^{\mathsf T}y.
$$
Substituting the radial-row solution
$$
  y=-B^{-1}(bX_1'+cX_1)
$$
therefore leaves
$$
  A X_1''+a_1X_1'+a_0X_1=0,\qquad
  A=C+b^{\mathsf T}B^{-1}b .
  \tag{15}
$$
No explicit formulas for the smooth lower coefficients $a_0,a_1$ are needed
for the uniqueness argument.

Evaluate (15) by eliminating $\lambda_1$ first. The intermediate $X_1''$ coefficient,
the $X_1'$--$V$ coupling, and the $V$ diagonal coefficient become
$$
  \frac{I_1I_3-I_2^2}{r^2I_3},\qquad
  \frac{2Q}{I_3},\qquad
  -\frac{2r^2T}{I_3},
  \tag{16}
$$
where
$$
  V_v=I_1I_3-I_2^2,\qquad
  Q=I_1I_2-\frac{I_3}{3}.
$$
Eliminating $V$ then gives
$$
  A=\frac{V_v-2Q^2/T}{r^2I_3}. \tag{17}
$$

To prove the sign, set
$$
  t_x=\frac1{1+\delta x^2},\qquad d\mu=x^2\,dx.
$$
Expanding symmetric double integrals gives the exact identities
$$
  V_v
  =\frac12\int_0^1\!\!\int_0^1
     t_xt_y(t_x-t_y)^2\,d\mu_x\,d\mu_y,
  \tag{18}
$$
and
$$
  -Q
  =\frac12\int_0^1\!\!\int_0^1
     (t_x+t_y)(t_x-t_y)^2\,d\mu_x\,d\mu_y .
  \tag{19}
$$
Since $0<t_x,t_y\le1$,
$$
  t_x+t_y\ge2t_xt_y,
$$
so (18)--(19) imply $-Q\ge2V_v$. Also,
$$
\begin{aligned}
V_v
&\ge
\frac{\delta^2}{R^6}
\frac12\int_0^1\!\!\int_0^1 x^2y^2(x^2-y^2)^2\,dx\,dy\\
&=\frac{\delta^2}{R^6}
\left(\frac13\frac17-\frac1{5^2}\right)
=\frac{4\delta^2}{525R^6}
>\frac{2\delta^2}{525},
\end{aligned} \tag{20}
$$
because $R^6=(1+\delta)^6<2$ on $0\le\delta\le1/100$.

The same tail estimate used above gives a two-sided bound
$$
 \left|\frac{T}{\delta^2}-\frac{16}{1575}\right|
 \le\frac{7\delta}{9(1-\delta)}
 \le\frac7{891}
 <\frac{16}{1575}.
$$
Thus
$$
  0<T<\frac{32}{1575}\delta^2<8V_v.
$$
Combining this with $-Q\ge2V_v$ gives
$$
  \frac{2Q^2}{T}
  \ge\frac{8V_v^2}{T}
  >V_v,
$$
and therefore
$$
  A<0
$$
throughout the closed physical shell. Continuity gives a uniform separation
from zero.

The scalar equation (15) is consequently a regular smooth second-order linear
ODE. If $q$ is compactly supported in $(1,2)$ and $Hq=0$, then $X_1$ and
$X_1'$ vanish on an interior collar. Cauchy uniqueness gives $X_1\equiv0$,
and the invertible radial block then gives $y\equiv0$.

## Scope

This proves
$$
  q\in C_c^\infty((1,2);\mathbb R^3),\quad Hq=0
  \quad\Longrightarrow\quad q=0
$$
in the fixed original odd $N=3$, $m=0$, $\epsilon=1/100$ retained sector.
It rules out only the compact zero-lapse stationary shortcut $Hq=0$.

In particular, this note does **not**:

- exclude stationary configurations with a nonzero compensating lapse
  satisfying $(H-L^*DLKH)q=0$;
- exclude $\ker\mathcal E$;
- prove nonzero all-orders compact formal data;
- prove invariant Hamiltonian evolution or a common strong generator
  domain;
- classify the final Dirac surface or physical degree count.

It is also separate from flat continuum gauge. In this odd polar sector
the $b_1,W_{{\rm p},1}$ directions are complementary shift columns, not
kernel-shift directions. The zero-lapse exclusion above is proved directly for the retained Hessian.
