# Compact residual point-gate preparation

**Mathematical proof-method contract; no new scientific execution.** This note
records the smallest proposed point certificate for the remaining compact
odd-source residual at original $N=3$, $m=0$, $\epsilon=1/100$ on the shell
$1\le r\le2$. It works at the single physical radius
$$
r_0=\frac32,\qquad \delta_0=\frac{\epsilon}{r_0^2}=\frac1{225},
\qquad a_0=\sqrt{\delta_0}=\frac1{15}.
$$
The sign to separate is
$$
\Delta_\lambda(r_0)
=\beta_V(r_0)w_\lambda(r_0)-\beta_\lambda(r_0)w_V(r_0).
$$
Since the accepted scalar row has $\beta_V>0$ on the shell, either strict
sign of $\Delta_\lambda$ proves that the compact-source functional
$M_2$ is not identically zero on the constrained compact family. An
interval containing zero leaves the result unresolved. This is a
preparation contract only: no interval enclosure, candidate sign, runtime,
runner schema or source of nonzero residual is certified here.

The [compact source-compatibility note](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md)
parametrizes all compact odd scalar-row solutions as
$$
q(u,X)=\left(
u,\ X,\
\frac{(aX)'-aX/r-\beta_\lambda u-\beta_X X}{\beta_V}
\right).
$$
For
$$
z_*=K_{\rm eff}L^*(F_*x),\qquad w=V''z_*,
$$
it shows
$$
M_2(q(u,X))=\int_1^2(R_\lambda u+R_X X)\,dr,
$$
with
$$
R_\lambda=w_\lambda-\beta_\lambda h,\qquad
R_X=w_X-(a/r+\beta_X)h-ah',\qquad h=w_V/\beta_V .
$$
The point gate below targets $\Delta_\lambda=\beta_VR_\lambda$ at
$r_0$. It avoids the final division by $\beta_V$ and uses only the two
radial-index curvature rows needed for $w_\lambda$ and $w_V$. A pass
would decide the nonautomatic branch for the compact-source functional;
it would not supply a common invariant domain or a physical degree count.

## Local representative from the odd-lapse Gram data

Use the normalized coframe $(dr,r\,dx,r\,d\phi)$ and let $C$ be the sixth
mixed column from the [odd-lapse factorization](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md).
Let $U_1,\ldots,U_5$ be the five old odd columns and write
$$
\Gamma_{ij}=G_\delta(U_i,U_j),\qquad
h_i=G_\delta(U_i,C),\qquad
c=G_\delta(C,C).
$$
Solve
$$
\Gamma p=h,\qquad C_\perp=C-\sum_i p_iU_i,\qquad
g=c-h^{\mathsf T}p .
$$
The accepted odd-lapse certificate already proves the Schur sign on the
shell. The point gate must still compute a local interval for $g(r_0)$
and require it to be strictly negative before forming the normalized
residual representative
$$
\bar U=-\widehat Z_{F_*x}
=\frac4{\epsilon\,g}\,C_\perp .
$$
A $g$ interval containing zero is unresolved; a strictly positive
interval contradicts the accepted negative Schur sign and is a
structural failure.

All radial derivatives are taken at fixed $\epsilon$ before substituting
$\epsilon=1/100$ and $\delta=\epsilon/r^2$. The angular moments depend on
$\delta$, so
$$
\Gamma p_\delta=h_\delta-\Gamma_\delta p,\qquad
g_\delta=c_\delta-2p^{\mathsf T}h_\delta+p^{\mathsf T}\Gamma_\delta p .
\tag{1}
$$
For the moment
$$
J_{n,k}(\delta)=\int_0^1\frac{x^{2n}}{(1+\delta x^2)^k}\,dx
$$
the derivative identity is
$$
\frac{d}{d\delta}J_{n,k}=-k\,J_{n+1,k+1}.
\tag{2}
$$

The checker should assemble only the six basis values and first
$\delta$-jets. If $B_1,\ldots,B_5=U_1,\ldots,U_5$ and $B_6=C$, then
$$
\partial_\delta C_\perp
=B_{6,\delta}-\sum_i\left(p_{i,\delta}B_i+p_iB_{i,\delta}\right).
$$
Together with (1), this gives $\partial_\delta(C_\perp/g)$. The
physical first radial jet follows by applying
$$
\partial_r\big|_\epsilon=-\frac{2\delta}{r}\partial_\delta
$$
to quantities whose $r$-dependence enters only through
$\delta=\epsilon/r^2$, and by differentiating the explicit coordinate
coframe factors separately:
$$
U_{rr}=\bar U_{00},\quad
U_{rx}=r\,\bar U_{01},\quad
U_{xx}=r^2\bar U_{11},\quad
U_{\phi\phi}=r^2\bar U_{22}.
$$
Therefore
$$
\partial_rU_{rx}=\bar U_{01}+r\partial_r\bar U_{01},\qquad
\partial_rU_{AA}=2r\bar U_{AA}+r^2\partial_r\bar U_{AA}
$$
for $A=x,\phi$, and $\partial_rU_{rr}=\partial_r\bar U_{00}$.
This finite value/first-jet strategy avoids forming the full symbolic
function $\Gamma(r)^{-1}h(r)$.

## Radical-free Gauss-Codazzi rows

For an axisymmetric covariant perturbation
$$
U_{rr}=A,\qquad U_{rx}=B,\qquad U_{xx}=P,\qquad U_{\phi\phi}=Q,
$$
put
$$
E=\frac{\Sigma}{d},\quad G=\rho d,\quad
\lambda=\frac{\Sigma}{\rho},\quad N=\sqrt\lambda,\quad
D=\sqrt{EG},\quad
k_x=\frac{r}{N\Sigma},\quad k_\phi=\frac{r}{N\rho},
$$
where $\rho=r^2+\epsilon$, $\Sigma=r^2+\epsilon x^2$ and $d=1-x^2$.
Let
$$
v=\frac{B}{E},\qquad
h_\gamma=\frac12\left(\frac{P}{E}+\frac{Q}{G}\right).
$$
The first variations of the two angular principal curvatures are
$$
\delta k_x=
\frac{P_r-vE_x-2Ev_x}{2NE}
-\frac{A}{2\lambda}k_x-k_x\frac{P}{E},
$$
$$
\delta k_\phi=
\frac{Q_r-vG_x}{2NG}
-\frac{A}{2\lambda}k_\phi-k_\phi\frac{Q}{G}.
$$
With
$$
S_x=N\,\delta k_x,\qquad S_\phi=N\,\delta k_\phi,
$$
all square roots cancel from the curvature rows:
$$
\delta G_{nn}
=\frac{r}{\lambda}\left(\frac{S_x}{\rho}
                     +\frac{S_\phi}{\Sigma}\right)
 -\frac12\delta R_\gamma, \tag{3}
$$
$$
\delta G_{rx}
=-\partial_xS_\phi
 +\frac{\epsilon x}{\Sigma}S_\phi
 +\frac{G_x}{2G}(S_x-S_\phi)
 +\frac r2\left(\frac1\Sigma-\frac1\rho\right)
     \partial_x\left(\frac QG\right). \tag{4}
$$
The induced two-curvature variation can also be written without $D$:
$$
\delta R_\gamma=
-h_\gamma\frac{2r^2}{\Sigma^2}
-\frac{
Q_{xx}-G_{xx}h_\gamma-G_x\partial_xh_\gamma
-\frac{\epsilon x}{\Sigma}(Q_x-G_xh_\gamma)}
{\rho\Sigma}. \tag{5}
$$
Equations (3)--(5) are equivalent to the unexpanded Gauss-Codazzi form
$$
\delta R_\gamma=
-h_\gamma\frac{2r^2}{\Sigma^2}
-\frac1D\partial_x\left(\frac{Q_x-G_xh_\gamma}{D}\right),
$$
$$
\delta G_{nn}=k_\phi\delta k_x+k_x\delta k_\phi
              -\frac12\delta R_\gamma ,
$$
$$
\delta G_{rx}=
N\left[-\partial_x\delta k_\phi
 +\frac{G_x}{2G}(\delta k_x-\delta k_\phi)
 +\frac12\partial_x\left(\frac QG\right)(k_x-k_\phi)\right].
$$
All $r$ derivatives in these expressions use the fixed-$\epsilon$ jet
assembled above. All $x$ derivatives are taken before the angular moment
normalization. Flatness removes normal-variation terms multiplying the
background Einstein tensor.

The coefficient covector components are normalized as
$$
w_\lambda=\left\langle\rho x\,\delta G_{nn}[U]\right\rangle_x,\qquad
w_V=\left\langle2\rho d\,\delta G_{rx}[U]\right\rangle_x,
\qquad
\langle f\rangle_x=\int_0^1 f(x)\,dx ,
$$
with the same one-density convention as the accepted compact-source
and curvature-Hessian notes.

## Exact point certificate

The proposed method identifier is `n3_odd_compact_residual_point_v1`.
A successful certificate at $r_0=3/2$ must:

1. normalize every angular entry in the value and $\delta$-jet of
   $\Gamma,h,c$, the scalar functions $\beta_\lambda,\beta_V$, and the
   two curvature weights $w_\lambda,w_V$ into replayable even moment
   specifications;
2. serialize enough scalar numerator and denominator polynomial data that
   denominator values are reproducible from the fixed point
   $\delta_0=1/225$;
3. enclose all moments with exact 24-term alternating bounds at
   $a_0=1/15$, using the guard $k\delta_0<1$ and the exact branch
   $J_{n,0}=1/(2n+1)$;
4. carry the final rational intervals through 128-bit outward dyadic
   rounding, widening only after exact rational enclosure;
5. solve $\Gamma p=h$ and $\Gamma p_\delta=h_\delta-\Gamma_\delta p$
   by a validated rational Neumann solve;
6. prove the resulting interval for $g$ is strictly negative; and
7. prove the interval for
   $\Delta_\lambda=\beta_Vw_\lambda-\beta_\lambda w_V$ excludes zero.

For a matrix interval $\Gamma$ and right-hand side $b$, choose the exact
rational midpoint $Q$ of the enclosed entries, compute $Q^{-1}$, and
require
$$
\eta=\|I-Q^{-1}\Gamma\|_\infty<1.
$$
With the approximate vector $v=Q^{-1}\operatorname{mid}(b)$, the exact
correction bound
$$
\rho_v=
\frac{\|Q^{-1}(b-\Gamma v)\|_\infty}{1-\eta}
$$
gives a componentwise enclosure $v\pm\rho_v$ for the true solution. The
same certified inverse is reused for the $\delta$-derivative solve, whose
right-hand side depends on the already enclosed $p$.

The stored certificate should contain the point, source-replayable angular
specifications, exact moment enclosures, rounded angular entry intervals,
midpoint matrices, exact inverses, residual row bounds, enclosed
$p,p_\delta,g,g_\delta$, the assembled curvature weights and the final
$\Delta_\lambda$ interval. Denominator values should be reproducible from
the serialized polynomials and fixed-point coefficients, rather than
claimed only as an opaque evaluation field. Replay must be deterministic
from the frozen source and authenticated inputs.

## Manufactured controls for a future checker

The preparation requires active controls that do not depend on the
physical candidate:

- compare the radical-free rows (3)--(5) with a direct three-dimensional
  covariant linearized Einstein calculation for a conformal perturbation
  $U=2\psi\sigma$ with $\psi=r^2x$;
- check that a pure gauge Lie derivative has zero linearized Einstein
  tensor in the same radial rows;
- mutate the single density factor, the two symmetric mixed entries, the
  coframe restoration powers, and the fixed-$\epsilon$ radial derivative
  order, with each mutation rejected;
- exercise the certified solve on an indefinite rational system with a
  nontrivial derivative right-hand side;
- reject singular $Q$, $\eta=1$, a $g$ interval touching zero, a
  positive $g$ interval, a $\Delta_\lambda$ interval touching zero, a
  scalar denominator pole, an unsupported angular denominator, and a
  false rational zero;
- check that the exact moment derivative uses
  $J_\delta=-kJ_{n+1,k+1}$, including the $k=0$ zero branch.

The planned invocation is a single local 300-second, 2 GiB bounded child,
owned separately by the runner preparation. Its wall time is unmeasured
and no production control has been executed for this point gate.

## Scope

A positive point certificate would prove that the residual
$R_\lambda$ is nonzero at $r_0$, hence $M_2$ is not identically zero
on the compact scalar-row kernel. It would leave the infinite-dimensional
kernel of $M_2$ from the compact-source note intact. It would not show
that a particular subsequent Hamiltonian velocity preserves compact
support, that the compatibility space is invariant, or that no stronger
common boundary domain exists.

This preparation also does not establish a common invariant generator
domain, a nonlinear function-space inverse, physical null-boundary
conditions, nonlinear stabilization, a final Dirac classification, or a
physical degree-of-freedom count. No module was imported, no scientific
checker or control was run, no experiment was launched, and no runtime
was measured while writing this contract.
