# Exact field method for the compact graph identity

**Independently reviewed method preparation; graph identity untested.** In the fixed real odd polar
$N=3,\ m=0,\ \epsilon=1/100$ sector, the accepted
[local constraint projection](../oblate-local-constraint-projection-2026-11-28/README.md)
identifies the original Dirichlet-lapse acceleration on the first compatible
compact space $E_1$ with the local operator
$$
 \mathcal E_{\rm loc}=K_cH,
 \qquad K_c=K-K\mathscr C^*P^{-1}\mathscr CK .
 \tag{1}
$$
This note records a proposed exact symbolic method for the sufficient graph
gate
$$
 (1,-\mathscr T)\,\mathcal E_f\binom{\mathscr T}{1}=0,
 \qquad \mathcal E_f=\mathcal P^{-1}\mathcal E_{\rm loc}\mathcal P,
 \tag{2}
$$
where $\mathcal P$ is the accepted parametrization of the compact scalar-row
kernel by two free profiles from the
[compact-source analysis](../oblate-compact-source-compatibility-preparation-2026-11-28/README.md).
The graph identity, the graph coefficients and the cost of computing them are
unevaluated. The method is not a runnable checker schema.

## Exact angular field

Let
$$
 \delta=\frac{1}{100r^2},\qquad R=1+\delta,\qquad
 S=1+\delta x^2,\qquad
 \tau=\frac{\arctan\sqrt\delta}{\sqrt\delta}
      =10r\arctan\frac1{10r}.
 \tag{3}
$$
Use the even angular moments
$$
 J_{n,k}=\int_0^1\frac{x^{2n}}{(1+\delta x^2)^k}\,dx .
 \tag{4}
$$
They are generated in the differential field
$$
 \mathbb F=\mathbb Q(r,\tau).
$$
The base values are
$$
 J_{n,0}=\frac{1}{2n+1},\qquad J_{0,1}=\tau .
$$
For $k\ge2$, integrating
$\partial_x[x(1+\delta x^2)^{1-k}]$ gives
$$
 R^{1-k}=(2k-2)J_{0,k}-(2k-3)J_{0,k-1},
$$
and hence
$$
 J_{0,k}=\frac{R^{1-k}+(2k-3)J_{0,k-1}}{2(k-1)} .
 \tag{5}
$$
For $n,k\ge1$, the identity $\delta x^2=(1+\delta x^2)-1$
gives
$$
 J_{n,k}=\frac{J_{n-1,k-1}-J_{n-1,k}}{\delta}.
 \tag{6}
$$
Thus every individual $J_{n,k}$ is affine over $\mathbb Q(r)$ in $\tau$.
Matrix inverses and projections may then introduce rational functions of
$\tau$.

The derivation also closes in $\mathbb F$:
$$
 \tau'=\frac{\tau-R^{-1}}{r}.
$$
Equivalently,
$$
 \mathfrak d=\partial_r+\frac{\tau-R^{-1}}{r}\partial_\tau
 \tag{7}
$$
is the fixed-$\epsilon$ radial derivation on exact coefficients. All
differential-operator products below must be normal ordered with
$$
 \partial_r\circ a=a\,\partial_r+\mathfrak d a .
 \tag{8}
$$

## Variable-radius angular kernels

The prior [second-condition preparation](../oblate-compact-second-condition-preparation-2026-11-28/README.md)
restored the six physical odd columns, formed the full covariant linearized
Einstein tensor, took all six Gram and curvature pairings, and then reduced
angular kernels to powers of $1+\delta_0x^2$ after Taylor expansion at
$r_0=3/2$. That point workflow is not enough for (2): a graph certificate must
reconstruct every primitive angular weight at variable $r$ before specializing
the radius.

The structural family to prove is
$$
  \sum_{n,k} c_{n,k}(r)\frac{x^{2n}}{(1+\delta x^2)^k},
  \qquad c_{n,k}\in\mathbb Q(r),
  \tag{9}
$$
after completing each scalar contraction. Before integration, the elementary
six columns, physical metric, inverse metric and radical-free Einstein formulas
lie componentwise in
$$
 \mathbb Q(r)[x,(1-x^2)^{-1},S^{-1}] .
$$
Fixed-$\epsilon$ radial and angular derivatives preserve this ring. The pole
regularity argument applies only after summing a completed scalar contraction:
boundedness at $x=\pm1$ for generic physical $r$ removes the powers of
$(1-x^2)^{-1}$ from the completed weight, and equatorial parity leaves an even
polynomial numerator. A source must still check this exact cancellation for
each Gram, shift, curvature and residual weight. Individual coordinate
components may have genuine chart poles.

The future symbolic source should therefore integrate elementary basis-pair
and derivative-stencil weights first. Their entries lie in $\mathbb F$ after
using (5)--(6). Only then should it compose Gram inverses, Schur projections,
shift eliminations, $K_cH$, and radial differential operators over
$\mathbb F$. Projected amplitudes may already contain $\tau$, but are
independent of $x$ and factor out of later angular integrals.

## The local operator to assemble

Use only the local operator from (1). The full Dirichlet acceleration has the
rank-one form
$$
 \mathcal E q=\mathcal E_{\rm loc}q+\frac{\mu(q)}{J_0}z_*
 \tag{10}
$$
on compact data; this global weighted mean is absent from the graph test.
On the graph one imposes $\mu=0$, so (10) agrees with the ordered compact
tests exactly as in the [finite closure criterion](../oblate-compact-all-orders-closure-preparation-2026-11-28/README.md).

The assembly must include the full physical shift operator in
$$
 K=2W^{-1}-J_RA_R^{-1}J_R^* .
$$
The derivative terms $b'$ and $\omega'$ in the physical shift columns drop out
of the normal Gram $A_R$, but they contribute to $J_R$ and to the formal
adjoint $J_R^*$ with respect to the radial pairing $dr$. They must be restored
before constructing $K_cH$, as anticipated in the
[shift-complement normalization](../oblate-shift-complement-preparation-2026-11-28/README.md).

The residual map also needs the full retained curvature covector, not only the
two radial rows used in the accepted point Wronskian. Restoring the physical
coefficient normalization from the normalized pairings gives
$$
 (w_\lambda,w_X,w_V)=(r^2 f_\lambda,f_X,r^3 f_V),
$$
as in the second-condition preparation cited above. For any retained
covector $w=(w_\lambda,w_X,w_V)$ put
$$
 h=w_V/\beta_V,\qquad
 \rho[w]=
 \left(
   w_\lambda-\beta_\lambda h,\,
   w_X-(a/r+\beta_X)h-a h'
 \right).
 \tag{11}
$$
Here $a,\beta_\lambda,\beta_X,\beta_V$ are the compact scalar-row
coefficients and $\beta_V>0$ on the shell. The $X$ residual includes both
$\beta_X$ and the derivative term $-a(w_V/\beta_V)'$; omitting either would
change the annihilator on the second free compact profile.

With $\rho_i=(f_i,h_i)$ and the accepted nonzero Wronskian
$$
 W=f_0f_1'-f_0'f_1
$$
on a neighborhood of $r=3/2$ from the
[second-condition certificate](../oblate-compact-second-condition-pass-2026-11-28/README.md),
the graph coefficients are
$$
 d_g=\frac{f_0h_1-f_1h_0}{W},\qquad
 e_g=\frac{h_0f_1'-h_1f_0'}{W},
 \tag{12}
$$
and
$$
 \mathscr T X=(d_gX)'-e_gX
              =d_g\partial_r X+(\mathfrak d d_g-e_g)X .
 \tag{13}
$$
The scalar differential operator in (2) is finite but noncommutative. A
candidate certificate has to expand it in normal form
$$
 \sum_j A_j(r,\tau)\partial_r^j,\qquad A_j\in\mathbb F.
 \tag{14}
$$

## Exact zero and nonzero tests

The logarithmic representation
$$
 \arctan z=\frac{1}{2i}\log\frac{1+iz}{1-iz},
 \qquad z=\frac{1}{10r},
$$
shows that $10r\arctan(1/(10r))$ has logarithmic branch points at
$r=\pm i/10$. Repeated continuation from a generic base point around the branch point $r=i/10$
adds nonzero integer multiples of $10\pi r$. An algebraic function over
$\mathbb C(r)$ has finitely many branches. Therefore $\tau$ is
transcendental over $\mathbb C(r)$, and substituting the physical branch
$\tau(r)$ embeds $\mathbb Q(r,\tau)$ into the field of meromorphic germs.

A coefficient $A_j\in\mathbb F$ in (14) vanishes on a real open interval
if and only if its reduced numerator is the zero polynomial in the two
independent formal variables $r,\tau$. A positive symbolic result must
normal-order (2), reduce every coefficient in $\mathbb Q(r,\tau)$, clear
denominators, and prove every numerator is the zero polynomial.

There is also an exact off-curve rejection test. If one reduced coefficient
$N/D$ has
$$
 D(\widehat r,\widehat\tau)\ne0,\qquad
 N(\widehat r,\widehat\tau)\ne0
 \tag{15}
$$
at any rational formal pair, then (2) is not the zero operator. If the
evaluation is propagated through the assembly instead of a final reduced
fraction, every division on that path must be regular at
$(\widehat r,\widehat\tau)$. Derivatives must be taken before
specializing, or exact local jets must be propagated with
$\mathfrak d\tau=(\tau-R^{-1})/r$. Ordinary partial differentiation with
$\widehat\tau$ held fixed gives the wrong operator. A pole makes the chosen
witness unusable. Zeros at finitely many formal pairs are inconclusive unless
a degree bound and a sufficient interpolation scheme have also been proved.

A regular off-curve witness proves that the coefficient cannot vanish
identically on any physical open interval where it is defined. It supplies
no physical point value, sign, or quantitative enclosure.

## Real neighborhoods and scope

If all coefficients in (14) vanish symbolically, the graph construction still
needs one common real open interval. The accepted Wronskian already provides
a neighborhood of $r=3/2$ for (12). The accepted inverses, $P>0$, and
$\beta_V>0$ supply the structural denominators. All additional nonzero
analytic denominators introduced by $K_cH$, $\mathcal E_f$, and $d_g,e_g$
must be avoided on a smaller interval.

On such an interval, a proved identity (2) lets any
$X\in C_c^\infty(U)$ define a compact graph pair
$(u,X)=(\mathscr T X,X)$. One integration by parts gives
$\mu(\mathcal P(u,X))=0$, and graph invariance makes every local iterate pass
the same test. This would construct an infinite-dimensional compact family in
$E_\infty(U)$. For any compact support interval $K\Subset U$ with nonempty
interior, bumps supported in $K$ would disprove weak-star totality on $K$.

No such identity has been evaluated. A nonzero off-curve witness would reject
only this graph. No variable-$r$ source assembly, graph coefficient computation,
identity test, or runtime measurement has been performed. This method does not
decide arbitrary all-orders data, does not provide finite stabilization, and
does not address convergence of formal jets, a common invariant Hamiltonian
domain, well-posed evolution, nonlinear stabilization, a final Dirac
classification, or a physical degree count.
