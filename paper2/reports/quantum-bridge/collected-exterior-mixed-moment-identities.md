# Mixed Gaussian moments: an analytic reference representation

**Analytic preparation, 2026-11-28. No numerical implementation or evaluation.**
The identities below give a prospective second representation of the exterior
moments in the [collected Simpson protocol](collected-third-response-protocol.md).
They do not change that protocol or its prepared provider. Certified master
integrals, cancellation-aware arithmetic and independent numerical comparisons
would still be needed before using this representation as a reference.

The representation acts on the same computed exterior surrogate. It does not
supply an independently computed gravitational source, replace matched
coefficients, or certify core finite-difference errors.

## Definitions and the existing source convention

For $a,b,c>0$ and $R>0$, define

$$
 U_b(R)=\int_R^\infty e^{-bt^2}\,dt,\qquad
 G_n(c;R)=\int_R^\infty r^n e^{-cr^2}\,dr,
$$

$$
 I_n(a,b;R)=\int_R^\infty r^n e^{-ar^2}U_b(r)\,dr.
$$

All these integrals converge for every finite real $n$ when $R>0$. The
normalization is
$U_b(R)=\sqrt\pi\,\operatorname{erfc}(\sqrt b R)/(2\sqrt b)$,
using the standard complementary-error-function convention.
[NIST DLMF, equation 7.2.2](https://dlmf.nist.gov/7.2.E2)

The collected regular source has the finite Laurent form

$$
 F(r^2)=A(r)e^{-r^2/2}+E(r)e^{-3r^2/2}
             +U(r)e^{-r^2/2}U_1(r).
$$

Writing $A(r)=\sum_p A_p r^p$, and similarly for $E,U$, its weighted
moment is exactly

$$
 \int_R^\infty r^k F(r^2)\,dr
 =\sum_p A_pG_{p+k}(1/2;R)
  +\sum_p E_pG_{p+k}(3/2;R)
  +\sum_p U_pI_{p+k}(1/2,1;R).
$$

The four weights are $k=1,3,2\ell+2,2\ell+4$ for $B,C,T,T_1$.
These are source moments in the existing raw harmonic convention. The scalar
factor $1/8$, York inverse factors and harmonic contractions remain in the
response wrapper; this formula introduces no additional inverse normalization.
All retained modes and all computed Laurent coefficients remain central.

## Reduction of the mixed moments

Differentiate before integrating:

$$
 \frac{d}{dr}\left[r^{n-1}e^{-ar^2}U_b(r)\right]
 =(n-1)r^{n-2}e^{-ar^2}U_b(r)
  -2ar^ne^{-ar^2}U_b(r)
  -r^{n-1}e^{-(a+b)r^2}.
$$

The boundary at infinity vanishes. Hence

$$
 \boxed{2a I_n=(n-1)I_{n-2}-G_{n-1}(a+b;R)
                 +R^{n-1}e^{-aR^2}U_b(R).}
$$

For integer indices this is a finite reduction:

- Positive even indices reduce to $I_0$.
- Positive odd indices reduce to
  $I_1=[e^{-aR^2}U_b(R)-G_0(a+b;R)]/(2a)$.
- For $n\le-2$, use the nonsingular descending recurrence
  $$
  I_n=\frac{2a I_{n+2}+G_{n+1}(a+b;R)
                    -R^{n+1}e^{-aR^2}U_b(R)}{n+1}.
  $$
  Negative even indices reach $I_0$; negative odd indices reach $I_{-1}$.

Thus $I_0$ and $I_{-1}$ are sufficient mixed masters for every retained
integer Laurent exponent. In the $n=1$ equation the coefficient of $I_{-1}$
is exactly zero. That equation cannot be inverted to eliminate $I_{-1}$.

The companion Gaussian recurrence is

$$
 2cG_m(c;R)=(m-1)G_{m-2}(c;R)+R^{m-1}e^{-cR^2}.
$$

All integer Gaussian indices reduce to

$$
 G_0(c;R)=\frac{\sqrt\pi}{2\sqrt c}\operatorname{erfc}(\sqrt c R),
 \quad G_1(c;R)=\frac{e^{-cR^2}}{2c},
 \quad G_{-1}(c;R)=\frac12 E_1(cR^2),
$$

where $E_1(x)=\int_x^\infty e^{-t}\,dt/t$. The last equality follows
directly from $t=cr^2$. No further negative-power Gaussian masters are needed.
The restriction $R>0$ is essential to these unrestricted-index statements;
an origin limit needs separate integrability and boundary analysis.

## The even master and Owen's T

Use the convention

$$
 T(h,k)=\frac{1}{2\pi}\int_0^k
       \frac{e^{-h^2(1+t^2)/2}}{1+t^2}\,dt.
$$

This is equation (1) of Patefield and Tandy, *Fast and Accurate Calculation
of Owen's T-Function*, Journal of Statistical Software 5(5), 2000, p. 1.
[Original paper](https://www.jstatsoft.org/article/view/v005i05/620#page=1)
Only its definition is used here; its numerical algorithm is not an enclosure
certificate for the present calculation.

Set $h=\sqrt{2a}R$ and $k=\sqrt{b/a}$. With $\phi,\Phi$ the standard
normal density and distribution function, substitution gives

$$
 I_0(a,b;R)=\frac{\pi}{\sqrt{ab}}
                \int_h^\infty\phi(x)\Phi(-kx)\,dx.
$$

The derivative of this last integral with respect to $k$ is
$-e^{-h^2(1+k^2)/2}/[2\pi(1+k^2)]$, and its value at $k=0$ is
$\Phi(-h)/2$. Therefore

$$
 \boxed{I_0(a,b;R)=\frac{\pi}{\sqrt{ab}}
               \left[\frac12\Phi(-h)-T(h,k)\right].}
$$

An independent identity follows by integrating the derivative of
$U_a(r)U_b(r)$:

$$
 I_0(a,b;R)+I_0(b,a;R)=U_a(R)U_b(R).
$$

For equal rates, $I_0(a,a;R)=U_a(R)^2/2$. The actual collected rates
$a=1/2,b=1$ are unequal, so that simplification does not apply to them.

## When the odd negative master cancels

Let $L(r)=\sum_n c_n r^n$ be the finite Laurent polynomial multiplying
$e^{-ar^2}U_b(r)$ in one weighted integrand. Exact recurrence reduction gives
the coefficient of $I_{-1}$ as

$$
 \boxed{\gamma_{-1}(L)=\sum_{j\ge0}
                     c_{-2j-1}\frac{(-a)^j}{j!}.}
$$

The sum is finite. It is the coefficient of $r^{-1}$ in the formal Laurent
expansion of $e^{-ar^2}L(r)$. Positive odd powers contribute zero to this
master; even powers contribute to the even sector. For $a=1/2$ the test is
exact rational arithmetic on the signed source coefficients.

A sufficient structural condition is $L=(D_r-2ar)Q$ for a finite Laurent
polynomial $Q$: then $e^{-ar^2}L=D_r(e^{-ar^2}Q)$ has zero residue. Exact
source or angular cancellations can also make $\gamma_{-1}$ vanish.
Power support alone cannot establish the signed cancellation. Regularity of
the full source at the origin is also insufficient: singular pieces in its
three different radial factors can cancel jointly.

For example, if the unweighted $U$ map has exclusively odd powers, the odd
$B,C$ weights make its weighted powers even; the even $T,T_1$ weights can
retain the odd negative master. This is a conditional parity observation,
not an audit of the actual coefficient maps. No such maps were evaluated for
this note.

## Numerical obligations and scope

Owen's-T subtraction and both directions of the moment recurrence can
cancel strongly. Large negative powers or large lower endpoints can make
separate boundary and Gaussian terms much larger than their difference.
The existence of a finite reduction proves neither a useful error bound
nor a faster calculation.

A future implementation would first collect the exact coefficients of the
masters, Gaussian tails and boundary terms. It would then enclose the master
values and propagate their absolute errors through those collected
coefficients, adding actual arithmetic error. For a fixed exact linear form
$M=\sum_j d_j Z_j$, the elementary transfer is
$E_M\le\sum_j|d_j|E_{Z_j}+E_{\rm arithmetic}$. Inherited matching-coefficient
errors require their separate signed sensitivities and bounds; they cannot
be absorbed by replacing the computed central coefficients.

Independent hand reviews checked the recurrence signs, all-integer reduction,
Owen normalization, swap identity and negative-odd master coefficient. No
special-function implementation, source evaluation, quadrature, field solve
or numerical control was run for this derivation. The prepared Simpson
provider and its tracked acceptance requirements remain unchanged.
