# Fourth-response implementation boundary

Status: source inspection and analytic preparation at
`209f74f35462791a4a580551eac6ebb9d82d3ed9`, 28 November 2026. No fourth-source
constructor, field evaluation or integration was executed for this note.
The running accepted-query continuation is a separate, frozen calculation.
Its eventual outcome cannot by itself establish the requirements below.

This supplements the [fourth-source contract](fourth-response-source-contract.md)
and [canonical interface](fourth-response-canonical-interface.md). The raw
recursion and error transfers in those notes remain unchanged. In particular,
the sole additional central inverse is `solve_scalar_source(..., inverse="C")`
for u4. The absence of another inverse in the mathematical chain does not
mean the current numerical interfaces already supply every required input.

## Existing pointwise and core interfaces

`UnreducedPointOracle.fourth_point` already consumes the required local
geometry. The current driver constructs R2 through R4, L6, and b1 through b3;
no higher local metric expansion is needed for F4 or the nine energy densities.
For nominal core samples use u/u3 jets through order two, W1 through order two,
W2 through order one, and the physical 3-by-3 E_c at that point. These are
computed fields, including their matched continuation and origin shifts.
Preserve explicit left/right choices at each patch, source join and R trace.

For nominal origin arrays use `u3.origin_series_data()` and the complete
`W2.V[i]` and `W2.chi` origin arrays. Reconstruct
W2 = -V2 - grad(chi2)/4 in H-mode radial arrays. Retain every computed a0 and
provider shift; do not substitute a three-jet point sample for a full series.
`origin_taylor` already accepts a derivative order. The physical-error
hierarchy in the original contract remains necessary: F3/r source errors
through order three, first chi1 through six, and original b1 source through
five. `first_origin_contract` currently fixes source/primitive orders at
four/five. Unknown second-response global a0 and core errors stay unavailable.
A zero remainder for a nominal polynomial is not a zero physical a0 error.

There is also a driver data-flow boundary. `third_response_check.main` keeps
the fields, geometry, oracle and preparation objects local; its JSON records
are not a field-restoration API. A later driver needs an explicit live response
context or a shared preparation helper. Likewise, `prepare_third_sources`
currently does not return its exact expression bundle. Exposing that existing
bundle would permit charged reuse of the closure, rather than reconstructing
the same source algebra for F4.
The current typed moment replay binds its declared driver dependencies and
complete scientific settings. A later handoff or configuration change needs
an explicit compatibility/binding review before those records can be reused;
the present import does not authorize reuse under arbitrary future changes.

## Exterior values at general radii are still missing

The present `CollectedSimpsonExteriorTail._all_moments` and
`_public_source_callback` explicitly reject radii outside their declared set.
The continuation pilot declares only 4 and 5. Authenticating a completed
query restores that query; it does not supply second-field values at all
exterior quadrature nodes. Full F4 exterior sampling and energy integration
therefore need an additional radial continuation interface. Expanding the
allowed-radius list and repeating an 8192-panel integral at every node is
not covered by the current work or memory plan.

For regular source F_lm(r²), the existing four moments have powers

| Moment | k in M_k(r) = integral from r to infinity of t^k F_lm(t²) dt |
| --- | ---: |
| B | 1 |
| C | 3 |
| T | 2 ell + 2 |
| T1 | 2 ell + 4 |

They satisfy the exact finite-interval transfer

$$M_k(r)=M_k(R)-\int_R^r t^k F_{\ell m}(t^2)\,dt.$$

One bounded implementation route is a preregistered common radial mesh:
enclose its panel integrals and the tail beyond its upper endpoint, then form
all required node moments by a backward cumulative sweep. Compare the
resulting R moments with the separately authenticated R enclosures. Preserve
the original matched Laurent coefficients; an overlap check must not silently
refit those coefficients or replace their prior error records. An anchored
forward transfer is another exact identity, but its subtractions and growing
relative cancellation need their own directed absolute-error accounting.
In particular, a fixed anchor-error interval does not decay with r and
cannot by itself certify a Gaussian remainder at infinity. Keep a backward
tail enclosure or uniform source-derived remainder bound, with explicit
reconciliation of the R trace.

Interval overlap alone does not establish central matching. If the old
Laurent coefficient is fixed while new B(R), T(R) centers differ by
Delta B, Delta T (new minus old), the regular-tail representation changes the modal value
and first radial derivative by

$$\Delta u=\frac{\alpha}{d}
 (R^\ell\Delta B-R^{-\ell-1}\Delta T),$$
$$\Delta u'=\frac{\alpha}{d}
 (\ell R^{\ell-1}\Delta B+(\ell+1)R^{-\ell-2}\Delta T),
 \qquad d=2\ell+1.$$

Require an anchor-consistent central continuation or explicitly enclose and
gate these matching defects. Matching and decay are separate obligations;
neither follows merely from overlap of the two R moment intervals.

The interface must declare the finite query-node set or supply an explicit
partial-panel enclosure for additional radii. It must retain all modes and
B/C/T/T1, exact anchors, source/dependency identity, central values and directed
intervals, cumulative work, and separate historical and new errors. Shared
panel error and anchor error cannot be counted as independent evidence.
Preserving every fine-mesh family jet would incur substantial container as
well as scalar storage; cumulative allocation counters do not bound retained
bytes. No table size, runtime or sufficient error allowance is established here.

Once G and its lower derivatives are available, the exterior scalar ODE
supplies the fourth regular derivative without a new inverse. With s=r²,

$$4sG_{ss}+(4\ell+6)G_s=-\alpha F,$$
$$G_{ssss}=-\frac{(4\ell+14)G_{sss}+\alpha F_{ss}}{4s}.$$

Use r>0 and the correct one-sided source at R. For chi, F is its own scalar
source, including the derivative-channel construction, rather than a vector
parent source substituted directly. Differentiate every matched Laurent term
and propagate the local source errors as well as the moment errors.
The ODE may use full G with full F, or a subtracted Gaussian remainder with
its correspondingly subtracted source. For chi_G the forcing is h_G; using
the full h after separately differentiating the Laurent part double-counts
that part of the source.

## Only one nonlinear source operation is necessary

For symmetric Q, S and T0, set A=(SQ-QS)/2. Then A is antisymmetric and
U1=A-T0, so tr(U1²)=tr(A²)+T0:T0. Substitution into the raw U2 formula yields

$$s_4=T_0:T_0+2\operatorname{tr}(SQT_0)
 -2S:(L_0W_2+T_1+E_c)-\frac1{12}\operatorname{tr}([Q,S]^2).$$

This identity permits a bounded six-component symmetric strain-square
operation. All other F4 terms are local Gaussian polynomials times at most
one first- or second-response primitive. Keep the existing general
`LinearField.multiply` rejection of Green-times-Green products. The raw U1/U2
point oracle remains the independent implementation target for the rearranged
source; the identity alone is not a numerical reconstruction check.

`CartesianLaurent.derivative`, `multiply` and `project_exterior` already
provide the algebra for T_A:T_A. A cumulative-budget wrapper must reserve
derivative/scatter and six-square pair counts before calls, merge exactly,
and project once. The off-diagonal weight two adds no multiplication pairs.
Projection support errors remain errors. Exact coefficients, binary64
conversion errors and inherited coefficient errors require distinct records.

The localized nonlinear part is 2 T_A:T_G + T_G:T_G. The existing fixed
A exp(-s/2) + E exp(-3s/2) + U exp(-s/2) U0 collector does not represent
T_G² or second-field moment primitives. F4 must not be relabelled as another
`CollectedFamily`. Its product/error envelopes need full Leibniz rules and
the quadratic error term, retaining strictly positive Gaussian rates.

A source contract through F_ss is sufficient for the present midpoint
second-derivative bound. It does not justify Simpson integration of F4:
that would need fourth radial derivatives of each weighted integrand and
the corresponding higher field/source-jet error contract. The quadrature
choice and its finite resource plan remain to be established.

Coordinated angular capacity remains another prerequisite. The current
solid-harmonic, source-algebra and localized-provider ceilings are 16; plan
source/guard capacity 20/21 unless exact closure establishes smaller support.
Degree 32 suffices for the declared angular products, but actual Laurent
numerator degrees need a separate preflight: differentiation can raise that
degree even when the final angular support is smaller. For a naive
differentiate-then-square route require 2(d_max+1) <= MAX_DEGREE, or perform
an exact representation reduction first. Radial origin arrays stay separate
from those Cartesian polynomials. The new F4 path need not widen unrelated
third-source collector or PG guards. Scalar `ExteriorSource` and
`ScalarSourceSpec` already support modes beyond 16; the coordinated changes
belong to solid harmonics, `SourceAlgebra` and localized-provider guards,
including the derivative-provider output guard.

## Canonical and final energy inputs

A new spatial canonical module can construct all ten supplied raw basis
tensors, their full Gram matrix, and b1(Q,e_alpha) from the covariant-divergence
formula in the canonical contract. It can then integrate each raw and York
part of g with the existing W1, without ten additional York solves. Physical
kappa=G^-1 g, E_c and the Gram square must come from these integrations.
Production `sixth_canonical_terms` coefficients remain held-out comparisons;
they cannot fill the missing spatial values. This numerical module and its
quadrature/error contract are not yet implemented.

The nine-family integrator can reuse `UnreducedPointOracle.energy_point`.
It needs u/u3 through Hessians, W1 through Hessians, W2 through gradients,
E_c values, and only the u4 value for its central densities. The separate
scalar-flux diagnostic additionally needs the u4 gradient. Integrate with
the full r² dr dOmega measure, retain each signed family, and call
`assemble_integrated_energy` with the global Gram square exactly once.
No production canonical-cross term or reduced triple-tail replacement is
added. Size angular quadrature for the density products themselves; the F4
source band is not automatically a bound for their angular support.

Among the nine original densities, only scalar_B4_u has a purely algebraic
exterior contribution:

$$-7u_A\,(T_A:T_A).$$

Retain every subleading matched term in this product. The other contributions
have a positive Gaussian factor, including terms containing the Gaussian
remainder of u. Nevertheless the algebraic F4 source changes u4 inside R,
so omitting it from the u4 inverse cannot be repaired by adding only this
energy tail afterward.

The next implementation can be divided into a live-context handoff and
spatial canonical module; an exact core/origin source compiler with one
bounded strain square; a reusable exterior moment continuation and algebraic
error attachment; and the original nine-family integrator. Full F4 attachment
waits for these interfaces and exact support/resource gates. Nominal core
construction can proceed separately, with unavailable physical bounds
reported explicitly. None of these preparations establishes u4, independent
mixed H6 accuracy, a four-point amplitude, or a controlled physical large-N
limit.
