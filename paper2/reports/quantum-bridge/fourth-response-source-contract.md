# Fourth-source interface after the explicit third responses

Status: analytic design, not implemented or numerically validated. Sources
were inspected at `a0fb6bf4e1a573853ee30d903a0e9a4474ec4166`. This note
extends the [unreduced reference design](unreduced-sixth-order-reference.md)
and [canonical input contract](fourth-response-canonical-interface.md).
It changes neither the running third-response snapshot nor its acceptance
criteria. Actual u3/W2 acceptance and refinement remain separate obligations.

The later [implementation-boundary review](fourth-response-implementation-boundary.md)
identifies the current two-radius provider restriction, live-field handoff,
isolated quadratic operation and numerical canonical/energy interfaces that
must be supplied before this full source can be attached.

## Preserve the original pointwise source

Use the existing `fourth_point` with the computed u, W1, u3, W2 jets and
`ec` equal to the physical 3x3 tensor evaluated at that point from all ten
canonical coefficients. Its source is

$$F_4=s_4-R_4+8D_1u_3+8D_2u-B_2u,$$
$$s_4=\operatorname{tr}(U_1^2)+2\operatorname{tr}(SU_2).$$

The central source must retain the raw U1/U2 construction. T1 means L1 W1;
it is distinct from L0 W2. The trace of U1 squared is not its Frobenius norm.
No reduced bilinear, production g vector or precomputed production tail is
an input to this spatial reference.

A minimal later builder can expose

```python
prepare_fourth_source(
    grid, angular, *, oracle, first_fields,
    third_fields={"u3": u3, "W2": W2},
    origin_contracts, exterior_contracts,
    canonical, origin_degree, source_band, guard_band,
    tail_options, budget, progress=None,
)
```

Here `canonical` retains the raw basis, physical coefficients kappa,
coefficient errors and provenance. Return one F4 source spec, the raw point
source callable and complete JSON records; feed the spec to the existing
`solve_scalar_source(..., inverse="C")`. This does not require another York
inverse or a new scalar inverse algorithm.

## Angular support and required capacity

Use computed-field bounds, not the smaller support that an exact physical
solution might have. The ten raw basis fields have component ell<=4:
electric modes have degree four, while the highest-degree magnetic part has
an r^2 factor and orbital degree at most three. This property must also be
anchored by exact source decomposition before use.

| Quantity | Conservative component ell ceiling |
| --- | ---: |
| Q, S, E_c | 4 |
| u, W1 | 4, 7 |
| u3, W2 | 12, 15 |
| T0=L0 W1, T1=L1 W1, L0 W2 | 8, 12, 16 |
| U1, U2 | 8, 16 |
| tr(U1^2), 2 tr(S U2) | 16, 20 |
| D1 u3, D2 u | 18, 14 |
| R4, B2 u | 18, 14 |
| F4 | 20 |

The R4 ceiling here follows the raw Cartesian-degree bound; no sharper
rotational cancellation is needed. Plan for source band 20 and independent
guard band 21 unless exact closure establishes a smaller support; this does
not assert that the actual source reaches ell=20. Regular derivatives F,F_s,F_ss keep that
source band. Separately projected Cartesian source gradients/Hessians could
reach 21/22, whereas direct Cartesian field jets need no such reprojection.

Current `MAX_ELL=16`, `SourceAlgebra`'s ell clamp and the localized provider's
mode guards do not support this full source. Their capacities must be
extended coherently on a later source snapshot, with exact reconstruction
and explicit work preflight. Cartesian degree 32 already accommodates the
angular products through degree 20; radial Taylor arrays must remain
separate. Higher-band quadrature table construction and cumulative projection
costs need new prospective accounting; no existing runtime/work allowance
is assumed sufficient. All nonzero channels survive until exact closure and
guard checks have passed.

## Separate algebraic and localized exterior sources

Write the complete computed exterior continuation as W1=W_A+W_G. W_A is
the matched Cartesian Laurent vector from `W1.exterior_data()['components']`, retaining
all coefficients and subleading powers. Construct

$$D_{ij}=\partial_i(W_A)_j,\qquad
(T_A)_{ij}=D_{ij}+D_{ji}-\tfrac23\delta_{ij}\sum_kD_{kk},$$
$$F_{4,\rm alg}=T_A:T_A
 =\sum_i(T_A)_{ii}^2+2\sum_{i<j}(T_A)_{ij}^2.$$

Use exact rational arithmetic on the computed coefficient surrogates, merge
the six products, then project their union once. This is exact algebra of
the supplied numerical coefficients, not proof of their physical accuracy.
The current first-field band gives T_A<=8 and F4_alg<=16. Its log-free
radial powers fall within p=4 through 18. The actual exact mode/power map,
including any additional allowed terms in a more general input, is authoritative.

Outside R, assemble the remaining source directly as all the localized
terms plus 2*T_A:T_G+T_G:T_G. Avoid obtaining this remainder by subtracting
nearly equal full-source and algebraic values. Its envelopes retain strictly
positive Gaussian rates. Inside R use the full regular original source;
the singular Laurent part is an exterior decomposition, not an origin
representation to extend through zero.

Attach F4_alg through `ExteriorSource.modes` and the localized remainder
through an explicit correction provider. Samples, origin and tail metadata
must use the union of both supports; an absent contribution can be explicitly
zero, but an unmatched mode cannot be discarded. The existing scalar solver
already supports forced power/log tails and resonances. A homogeneous Robin
condition would omit their nonzero interior effect.

The current linear-expression guard rejecting two Green primitives remains
useful. Add only the necessary bounded quadratic strain product or an
isolated strain-square operator, with full derivative/product error rules.
No cubic or unrestricted expression algebra is required for this source.
Second-field exterior regular derivatives through G4 follow from their
localized source jets through order two and the scalar ODE; differentiate
the complete matched Laurent part directly. No second derivative-provider
closure or nested inverse quadrature is required.

## Algebraic coefficient errors are not Gaussian tails

Keep exact surrogate Laurent coefficients, central binary64 coefficients,
their conversion errors and inherited first-field coefficient errors in a
separate algebraic ledger. `ExteriorSource`'s float conversion does not make
those errors vanish. A positive-beta Gaussian envelope cannot bound a
nonzero power-law tail uniformly to infinity.

For one exterior-supported source c*r^(-p)*log(r/R)^q in harmonic ell,
write alpha=1/8, d=2ell+1, a=p+ell-2>0, b=ell+3-p and L=log(r/R).
The attachment API requires p>=2, nonnegative integer q and p+ell>2;
p=2 additionally requires ell>=1 and q=0. The present p>=4 tails satisfy
these conditions. With the coefficient c factored out, define

$$B(r)=r^{-a}\sum_{j=0}^q
 \frac{q!}{(q-j)!}\frac{L^{q-j}}{a^{j+1}},$$
$$J(r)=\int_R^r\rho^{\ell+2-p}\log(\rho/R)^q\,d\rho.$$

For b nonzero,

$$J(r)=r^b\sum_{j=0}^q
 \frac{(-1)^j q!}{(q-j)!}\frac{L^{q-j}}{b^{j+1}}
 -R^b\frac{(-1)^q q!}{b^{q+1}};$$

for b=0, J=L^(q+1)/(q+1). The exterior-only response is

$$\delta u_\ell(r)=\frac{\alpha c}{d}
 [r^{-\ell-1}J(r)+r^\ell B(r)],\quad r\ge R,$$
$$\delta u_\ell(r)=\frac{\alpha c}{d}\,
 r^\ell R^{-a}\frac{q!}{a^{q+1}},\quad r<R.$$

These are modal radial kernels. For physical Cartesian bounds reconstruct
each contribution as H_lm(x)*[delta u_l(r)/r^ell], differentiate with the
full Leibniz rule, and multiply absolute kernel derivatives by the
coefficient-error bounds before summing all modes and powers. Radial bounds
alone do not account for the unnormalized harmonic factors. Exact anchors
prevent a rational-versus-binary64 matching-radius ambiguity. No fitting of
H4 or an all-space monopole replaces the computed matching coefficients.

Values and first radial derivatives match at R. Right-minus-left jumps are

$$[u'']=-\alpha f(R^+),\qquad
[u''']=-\alpha f'(R^+)+2\alpha f(R^+)/R.$$

For G=u_ell/r^ell and source F=f_ell/r^ell,

$$[G_{ss}]=-\frac{\alpha F(R)}{4R^2},\qquad
[G_{sss}]=\frac{\alpha(\ell+5/2)F(R)}{4R^4}
          -\frac{\alpha F_s(R)}{4R^2}.$$

Thus the interior formula evaluated at R is the left trace. Right Hessian
and third-derivative bounds must include the local forced-source terms.
These are bounds for exterior-supported source errors, not the unknown
whole-core F4/FD error.

## Origin and inherited-error boundary

Substitute every computed u3/V2/chi2 origin coefficient, including provider
shifts and a0, into the raw source in H-mode radial arrays. Check the
regular-expression identity against raw source shells before regularizing
samples near zero. Quadratic error propagation includes epsilon_A*epsilon_B
as well as the two linear error terms, with full Leibniz derivatives.

Physical source bounds through F,F_s,F_ss need second-field regular
derivatives through G4. Accordingly the F3/r origin-source bounds need
extension through derivative three. The r bound at that order needs the
first chi1 error through derivative six and original b1 PG source bounds
through derivative five. The PG provider supports that request, but the
current specialized first-origin contract supplies only source order four
and primitive order five; it needs generalization before claiming these
propagated bounds.

Exact first-PG anchors do not supply independent global a0 errors for u3
or W2. Keep those errors unavailable unless separately established, never
zero. This does not prevent constructing the nominal computed source; it
prevents promoting its surrogate bounds to physical whole-field accuracy.
Return separate nominal-origin, inherited first/second/a0, algebraic-tail,
localized-quadrature, canonical and unresolved-core ledgers. The central
u4 solve and the nine-family original energy integral remain explicit.

All implementation, work/time/memory sizing and acceptance thresholds are
still prospective. This design establishes no u4, H6, loop, corner-state or
large-N numerical result.
