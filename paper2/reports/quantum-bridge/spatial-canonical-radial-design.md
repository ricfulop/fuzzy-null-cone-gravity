# Spatial canonical pairings from the computed first response

Status: implementation design, not a numerical canonical result. This note
specifies the radial integration following the independent exact source
catalogue. No quadrature, field constructor or source evaluator was executed
for this derivation. The [canonical contract](fourth-response-canonical-interface.md)
continues to define physical units, all-ten component retention and separate
error ledgers.

## Exact preparation and held-out values

`prepare_spatial_canonical(local, basis, *, budget, caps, progress=None)`
prepares the ten supplied raw tensors, a full normalized Gram matrix,
metric-derived b1(Q,e_alpha), and the raw commutator integrands. It does not
compute the York pairings, physical kappa or E_c. The supplied geometry is
anchored through first order, and the direct covariant b1 expression is
checked against the separate compact TT identity. No additional York solve
or geometry reconstruction is needed.

For a beta-two raw polynomial P that already includes -1/12, its rational
Gaussian moment J obeys

$$\int P(x)e^{-2|x|^2}\,d^3x
 =\frac{\pi^{3/2}}{2\sqrt2}J
 =\frac{\pi^{3/2}}{\sqrt2}\frac{J}{2}.$$

The Gram matrix is G=pi^(3/2) Gbar. These are normalization identities, not
extra factors to apply to later physical spatial integrals.

`spatial_canonical_reference.json` is an extraction of the archived
`sixth-energy-results.json`, retaining both directions and all ten raw, York,
total g and E_c entries with their normalization and provenance. It is a
held-out comparison fixture only. Neither the source catalogue nor an
integration kernel may use these values to form a central answer. The
mixed direction has q coordinate E1=1 and s coordinate B3=1 in the declared
raw basis; its expected zero components must still be computed and retained.

## Exact angular contraction

Project each component of b1(Q,e_alpha) exactly into the unnormalized solid
harmonics, without truncating a nonzero remainder:

$$b_{\alpha i}(x)=e^{-s}\sum_{L,M}H_{LM}(x)P_{\alpha iLM}(s),\qquad s=r^2.$$

Write the computed W1 component as sum H_LM(x) G_Wi,LM(s). With
h_LM=integral H_LM(n)^2 dOmega/(4 pi), orthogonality gives

$$g^{\rm York}_\alpha
 =8\pi\sum_{i,L,M}h_{LM}\int_0^\infty
 r^{2L+2}e^{-r^2}P_{\alpha iLM}(r^2)G_{Wi,LM}(r^2)\,dr.$$

Retain the complete source and field mode lists. A mode absent from one
factor contributes an explicitly recorded zero to the contraction; that
does not authorize deleting the source from its catalogue.

For chi=sum H_lm G_lm, define exact harmonic derivative channels

$$\partial_i H_{\ell m}=\sum_M d^i_{\ell m,M}H_{\ell-1,M},$$
$$x_iH_{\ell m}-\frac{s}{2\ell+1}\partial_iH_{\ell m}
 =\sum_M a^i_{\ell m,M}H_{\ell+1,M}.$$

The lower derivative channel multiplies
G+2s G_s/(2 ell+1), and the upper channel multiplies 2 G_s.
Thus W1=-V-grad(chi)/4 can be assembled with public V regular values and
chi regular derivatives through one. The required elementary harmonic
couplings already have exact construction in `SourceAlgebra.derivative_channels`.
No Cartesian angular projection is needed at every production radius.

Let L_b be the largest exact source degree and
L_W=max(max ell(V_i), 1+max ell(chi)). A held-out angular integral can use
Gauss-Legendre polar nodes and uniform azimuthal nodes satisfying
2 n_mu-1 >= L_b+L_W and n_phi > L_b+L_W. This tests the full pointwise
contraction, not a projection onto an insufficient output band. Full
product-mode reconstruction would need its own angular support declaration.
For the current electric Q and supplied E/B basis, the conservative raw
source-polynomial degree is ten, and current first-field declarations give
L_W <= 7. A smaller source band must follow from exact decomposition; it
cannot be assumed from the existing single b1(Q,S) source or ideal symmetry.

## Integrating the actual nominal core representation

The existing base radial value and first derivative between the origin
patch and R come from a four-node cubic Lagrange interpolant. Its second and
third public derivatives are instead supplied by the source ODE. These higher
jets are not generally derivatives of the value interpolant. Consequently
public gradient/Hessian data cannot automatically certify either second- or
fourth-derivative quadrature bounds for the interpolated value integrand.

An alternative is to integrate that actual piecewise polynomial exactly
against enclosed Gaussian moments. `ScalarModes.values` exposes the raw FD
arrays. On each interval reproduce the stencil selected by `_sample_jet`,
respecting source joins and explicit sides, and differentiate the same cubic
for chi. Inside each origin patch retain the complete matched polynomial.
Outside that patch but inside R, add the exterior correction's harmonic
contribution to the base cubic. Do not add the same shift a second time to
the complete origin polynomial. Do not
infer that correction by dropping or replacing a computed a0.

For a chi mode c_l(r)=r^ell G_l(r²), the lower-channel radial integrand (ell>=1),
including its York factor but excluding the common 8 pi, is

$$-\frac{h_{\ell-1,M}d^i_{\ell m,M}}{4(2\ell+1)}
 e^{-r^2}P_{\alpha i,\ell-1,M}(r^2)r^\ell
 \big[(\ell+1)c_\ell(r)+rc'_\ell(r)\big].$$

The upper-channel contribution is

$$-\frac{h_{\ell+1,M}a^i_{\ell m,M}}4
 e^{-r^2}P_{\alpha i,\ell+1,M}(r^2)r^{\ell+2}
\big[rc'_\ell(r)-\ell c_\ell(r)\big].$$

The lower channel is absent for ell=0.

The direct V contribution is

$$-h_{LM} e^{-r^2}P_{\alpha iLM}(r^2)r^{L+2}v_{iLM}(r).$$

Every resulting core monomial has nonnegative radial power, including the
origin and harmonic pieces. After exact collection on each interval, the
required integrals are finite differences U_n(a)-U_n(b), where
U_n(r)=integral from r to infinity of t^n exp(-t²) dt. The existing public
`GaussianRadialSource.moment_enclosures` supports these only for 0<=n<=68;
preflight the complete requested index set before numerical work. Reuse a
bounded moment cache across the ten pairings and charge all work, including
finite-difference cancellation and signed accumulation.

This would integrate an explicitly declared rational reconstruction of the
stored polynomial/interpolant, not certify the physical field. Capturing
binary64 nodal values as Fractions removes no FD error. Differences from
the field's binary64 evaluation order, stored origin-sum rounding, and
provider arithmetic need separate enclosures or labelled diagnostics.
Reconstruction checks at held-out radii must precede using this route as a
reference for the public field values. No such checks have run yet.

## Exterior and final assembly remain separate

Outside R retain the complete computed W_A plus W_G. Multiplication by the
beta-one b1 source leaves a localized integrand even for W_A. The first-PG
recurrences allow a collected radial form

$$A(r)e^{-r^2}+E(r)e^{-2r^2}+U(r)e^{-r^2}U_0(1,r).$$

Exact radial collection must precede absolute bounds. Do not assume the
weighted powers are nonnegative, or that a mixed master cancels, until the
complete signed maps establish it. The equal-rate identity for the mixed
zeroth moment does not resolve every possible Laurent power. The public
Gaussian engine's negative-power limitation remains; a positive tail
majorant is not a signed central moment. A direct certified exterior
quadrature is an alternative, with its own finite-node, derivative, tail and
rounding contract. No exterior rule or sufficient cap is selected here.

After both regions are complete, combine the raw and York parts for all ten
physical g components, solve the full Gram system, construct E_c, and add the
Gram square only in the original energy ledger. Quadrature/arithmetic,
matched-coefficient, origin, first-field FD and unresolved physical errors
remain distinct. Quadratic Gram-error propagation must include cross terms
between error ledgers. Refinement differences remain diagnostics.

The next tracked integration must include complete source/Gram and modal
reconstruction gates, held-out angular and field-value checks, exact-zero
and sign/scaling controls, region-specific numerical evidence and all-ten
held-out comparisons. The source catalogue and saved targets alone establish
neither an independently integrated E_c nor an independent H6 or four-point result.
