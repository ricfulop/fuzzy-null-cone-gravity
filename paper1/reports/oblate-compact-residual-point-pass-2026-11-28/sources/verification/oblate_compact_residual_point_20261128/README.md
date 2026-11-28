# Odd compact-source residual at one physical radius

**Source preparation.** This checker tests the original oblate model at
$N=3$, $m=0$, $\ell=1$, $r_0=3/2$, $\epsilon=1/100$. Its target is
$\Delta_\lambda=\beta_V w_\lambda-\beta_\lambda w_V$ at
$\delta_0=1/225$, $a_0=1/15$. Since $\beta_V>0$, a strictly signed
interval would establish that $R_\lambda$ is nonzero at this point.
Continuity would then permit a compact bump of one sign in the free
$u$ coordinate. On the full compact scalar-row kernel, the configurations
annihilated by this one source functional would have codimension one.
The other local residual, subsequent trace preservation and the common
invariant domain remain open. The checker and its controls are unexecuted
at preparation.

## Geometry and first jet

In the [mathematical contract](../../reports/oblate-compact-residual-point-preparation-2026-11-28/README.md),
the first five odd Gram columns span the space removed by the projections.
Appending $C=-x^2 E$, where $E_{rx}=E_{xr}=1$ in the normalized coframe,
gives the block matrix with diagonal blocks $\Gamma$ and $c$ and coupling
column $h$. The checker solves $\Gamma p=h$ and
$\Gamma p_\delta=h_\delta-\Gamma_\delta p$. It requires an enclosure
strictly below zero for $g=c-h^T p$, in agreement with the
[accepted odd-lapse sign](../../reports/oblate-odd-lapse-sign-pass-2026-11-28/README.md).
It uses $g_\delta=c_\delta-2h_\delta^T p+p^T\Gamma_\delta p$.

The radial Einstein rows act on the representative with normalized
coefficients $4(-p,1)/(\epsilon g)$. For each basis matrix $B_j$ the
physical coordinate matrix is $V_j=S_r B_j S_r$, $S_r=\mathrm{diag}(1,r,r)$.
Its radial derivative differentiates both frame factors and uses
$\partial_r B_j=(-2\delta/r)\partial_\delta B_j$ at fixed $\epsilon$.
The value fixture feeds $(V_j,V_{j,r})$ to the curvature rows. The slope
fixture feeds $(0,V_j)$. Equations (3)–(5) of the contract supply
$\delta G_{nn}$ and $\delta G_{rx}$ for these jets. The two angular
averages carry weights $\rho x$ and $2\rho(1-x^2)$ respectively. The
scalar coefficients use the [compact-source constraint normalization](../../reports/oblate-compact-source-compatibility-preparation-2026-11-28/README.md).

## Evidence and outcomes

The child interface is

```text
python check_compact_residual.py --config CONFIG --output outputs/compact-residual-certificate.json
```

The method is `n3_odd_compact_residual_point_v1`. Before using either
historical helper, the child authenticates its source bytes and the three
report pins at revision `a15cfd87d6add0c71228e1d541e3b7a3a1ec7a79`.
The config and checker also have recorded SHA-256 digests.

The certificate stores 21 upper-triangle Gram specifications, 24 physical
curvature-weight specifications and two scalar coefficient specifications.
Each is a sum of exact multiples of
$J_{n,k}=\int_0^1x^{2n}(1+\delta x^2)^{-k}\,dx$. In a Gram term the
coefficient is a ratio of polynomials in descending powers of $\delta$.
Its jet differentiates both that coefficient and the moment, using
$\partial_\delta J_{n,k}=-kJ_{n+1,k+1}$. The moment table retains the
exact rational bounds from the adjacent 24- and 25-term alternating
sums, or the exact elementary value for $k=0$. Thus a reviewer can
reproduce the angular enclosures from the exported specifications.
Checking how the geometry produces those specifications requires the
source derivation.

For the interval matrix enclosing $\Gamma$, the checker forms the rational
entrywise midpoint $Q$, verifies both products with $M=Q^{-1}$, and
bounds $\eta=\|I-M\Gamma\|_\infty$ by interval row sums. Each solve
uses the center $v=M\,\mathrm{mid}(b)$ and componentwise correction
radius $\|M(b-\Gamma v)\|_\infty/(1-\eta)$ with $\eta<1$.
The export retains both right-hand sides, centers, residuals, corrections
and solutions. Outward rounding to a $2^{-128}$ grid occurs after
each angular integral, each solution enclosure, the derivative right-hand
side, the two Schur enclosures, the value and slope amplitudes, the two
curvature rows and the final residual. Moment endpoints, midpoint
inverses and correction radii remain exact rationals.

The eight sequential phases are `input_verification`, `gram_specs`,
`curvature_specs`, `manufactured_controls`, `moment_enclosures`,
`validated_solves`, `residual_evaluation` and `final_export`.
Eight control groups cover conformal and pure-coordinate variations
using a separate three-dimensional Christoffel/Ricci linearization,
the angular-slope anchor $w_V=-2/3$, density and mixed multiplicity,
physical coframe differentiation, the Gram jet and round Schur limit,
validated indefinite solves, signed interval decisions, moment bounds
and large-rational serialization.

Both strict residual signs pass. A tail-ratio failure, unseparated
$\beta_V$, singular midpoint, nonstrict Neumann bound, Schur enclosure
containing zero, or residual enclosure containing zero yields
`unresolved` with a null sign. The export retains the evidence through
the deciding step and sets later fields to null. A strictly positive
Schur enclosure contradicts the pinned theorem and raises a structural
error. Malformed input, a failed control or a failed identity also raises.
The child publishes terminal JSON atomically without replacing an existing
output. A point certificate carries no physical inverse-norm, Dirac or
degree-of-freedom conclusion.
