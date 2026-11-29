# Collected Simpson corrections in the original response chain

**Historical N=128 prelaunch protocol.** The
[initial result](collected-third-initial-result.md) accepted all R=4 parent
moments and constructed u3/W2, then failed the independent u3 residual gate.
The [256-interval child](collected-third-radial-refinement.md) changes the
radial grid and its explicitly required projection allowance; the settings
below describe the original preparation.

This stage
continues the [complete exterior budget assessment](collected-exterior-complete-result.md)
and the [original u3/W2 pilot](third-response-pilot-protocol.md). It asks whether
enclosed numerical exterior moments allow the existing computed first fields
to feed the original third-source and second-response chain under fixed gates.
The calculation is for the fixed ten-mode reduction-first candidate. It does
not identify that candidate with the original coefficient-Galerkin regulator.

## Why this changes the integration method

The completed assessment covered 1,324 anchor-interval moment budgets. Four
remained unresolved with its declared 4,096-panel ceiling. On the same
128-cell partition of [4,12], the Simpson remainder bound is

$$
 E_N\le \frac{h_N^4}{2880}
 \sum_c |c|\sup_c|g^{(4)}|,\qquad h_N=(12-4)/N.
$$

Doubling the aligned panel count divides this bound by 16. Applying that
inequality to the saved upper bounds gives a sufficient prospective 8,192-panel
candidate for all 1,324 moments, with largest total upper budget
1.573480048032726e-9 against the unchanged 1e-8 absolute allowance. The same
tail bound and the unverified positive 1e-10 arithmetic reserve are retained.
This is an inference from saved bounds, not an executed integration. It does
not transfer the [4,12] certificate to another lower endpoint.

## Fixed fields and source construction

The direction, raw harmonic conventions, matching radius R=4, patch 0.5,
first grid N=1024, source grid N=128, angular grids, origin degree 24 and
all existing physical/reproduction/support/PDE/partial-response tolerances
are unchanged. The old first-response comparison fixture remains held out.
The complete u3/W2 pilot still constructs first fields and raw third sources,
retains both patch and matching-radius traces, and attempts the explicit
u3=C F3 and V2 → div(V2) → chi2 → W2 chain.

An optional source-builder factory runs after the existing source sampling
and continuation checks. It receives the already constructed exact source
expressions and actual first-field diagnostics. It collects the exterior once;
it neither repeats exact operator closure nor supplies another first inverse.
The default legacy path remains available in its original selector.

For each retained mode, the collected regular source is

$$
 F(r^2)=A(r)e^{-r^2/2}+E(r)e^{-3r^2/2}
       +U(r)e^{-r^2/2}U_0(r),\qquad
 U_0(r)=\int_r^\infty e^{-t^2}\,dt.
$$

The Laurent maps retain every computed matching coefficient and every
structural mode, including exact-zero nominal channels with nonzero inherited
uncertainty. Signed terms merge before envelopes are formed. Independent
coefficient anchors quantify errors; they never replace central coefficients.
Explicit regular-jet identity checks at radii 4 and 5 compare this continuation
with the legacy expression at tolerance 1e-10. Those two checks are consistency
tests, not uniform core error estimates.

## Actual numerical moment contract

The new provider keeps the existing response and single derivative-provider
algebra. It replaces the parent moment backend with composite Simpson panels.
Only exact lower endpoints 4 and 5 are allowed in this pilot; interior requests
reuse the matching-radius query. The upper endpoint is 12 and the declared
panel count is 8,192. Each query has 16,385 exact rational nodes. It evaluates
only the requested family's order-zero regular source at quadrature nodes.
Public source and response jets still obtain the derivatives they require.

For every mode and each B, C, T and T1 moment, the provider independently
constructs bounds on the actual interval [r,12]. It uses exact weighted fourth
derivatives, signed Mills choices 0/4/8, 128 bounding cells and a Gaussian tail
bound beyond 12. It may reuse the audited private bound arithmetic by obtaining
the valid 4,096-panel bound and scaling it outward by 1/16. The old feasibility
module's ceiling and historical result stay unchanged; this provider explicitly
declares its own 8,192-panel rule and pins the bound implementation's source.

Each accepted moment must satisfy both requirements:

- Actual weighted point, accumulation and conversion error is at most 1e-10.
- Simpson remainder, tail and actual arithmetic error together are at most
  1e-8 + 1e-8 times the absolute computed moment center.

Records retain the central value, interval endpoints, each error component,
reserve verification and tolerance decision. A cap or unmet accuracy gate
preserves partial evidence and stops the calculation. No refinement difference
is substituted for a proved remainder bound. Query construction is lazy;
creating the source specification does not hide numerical integration.

## Resource declarations and evidence

The [saved-support resource plan](data/collected-third-resource-plan.json)
uses only map lengths and integer powers from the complete assessment. It does
not evaluate coefficients or sources. For four families and two queries each,
the order-zero plan has 131,080 node callbacks and 21,693,740 output-value/error
allocations. Assuming cold radius caches gives these collector-only bounds:

| Counted resource | Upper bound for prescribed quadrature callbacks |
|---|---:|
| Interval-operation charges | 87,791,720 |
| Cumulative stored-value charges | 29,298,160 |
| Persistent scalar-constant entries | 394,130 |
| External U0 series steps, excluding earlier work/pi | 268,451,840 |

The last row uses the existing hard 2,048-step series guard per cold U0 query.
At most two additional such series cover cold Machin-pi initialization.
Public Gaussian moment requests also charge their point counter on cache hits.
The live adapter must recount the actual maps and separately budget identity
and later order-two queries, existing work and remaining PG-u point/step caps.
These integration-only figures exclude compilation, provider accumulation,
bound arithmetic and later field diagnostics. They are logical accounting
units, not CPU instructions or a measured runtime prediction.

The new moment accumulator has a separate helper-call plan of 114,069,388
for these eight queries. Its four family totals are 22,301,744, 31,289,076,
31,289,076 and 29,189,492. These are not collector/shared charges and exclude
public response/derivative helpers and bound construction. Completed queries
check this count against the declared loop formula.

Prospective collector ceilings are 5m exact operations, 300m interval
operations, 40m cumulative stored terms, 1m terms per map and 200k points.
Shared ceilings are 420m exact products and 60m stored values. Collector exact
and interval charges both consume the shared exact budget. The unchanged
100m source-algebra ceiling is therefore not independent of those allowances;
remaining shared work is checked before use. The first-PG moment-step setting
is 300m **per source**, with its existing precision and series algorithm.
Only the u source supplies the newly required U0 requests. Every PG source's
separate counters remain visible.

Provider quadrature, interval arithmetic, bounds, channels and records have
their own explicit finite caps in the prospective configuration. Wall time
stays at 1,800 seconds and sampled memory at 8 GiB, within the existing absolute
authorization deadline. These declarations do not establish that all other
caps or the wall clock suffice.

Routine per-node collector events are summarized with exact counts, the last
radius and periodic work snapshots. Full compile, identity, moment and failure
records are retained. Each provider emits progress at bounded node intervals;
completed rows are flushed before dependent work. No node-event suppression
may suppress a cap or accuracy failure.

## Acceptance and scope

The original algebra, localized-provider, transfer and point-oracle controls
remain required. The eight collected-expression groups and six fixed
Simpson control groups also run inline. The latter reuse one small signed-PG
fixture for actual moments, public corrections and derivative transfer, then
exercise inherited uncertainty, arithmetic rejection and resource guards.
Direct collected-source controls also compare regular derivatives zero through
two at radii 4, 5 and 12 against independent Gaussian-response formulas,
including the nonzero U0 evaluation branch and arbitrary matched coefficients.
Expected rejection controls retain
explicit names and are counted by their passing control result. Extra suite
counts are isolated by active phase and cannot reuse a legacy counter.

The existing raw-grid PDE and Cartesian partial-response gates still apply
after the actual solves. Parent moment acceptance alone cannot establish a
York response bound: cancellation in the derivative moments, Cartesian
contractions and the induced interior divergence response must be treated
separately. The full interior B/C transfer applies through the left trace at R;
right-trace derivatives retain local source forcing.

Final metadata checks inspect already completed provider records without
triggering queries. They first verify provider-family identity, then compare
the exact family/mode/radius/moment key set,
reject duplicates or missing records, require all 2,648 parent records to pass
both tolerance and arithmetic-reserve gates, and compare work counters before
and after inspection. All declared inline groups and required rows must pass.

A successful result establishes this single-grid chain and its named partial
diagnostics. Core FD/interpolation error, full propagated origin error,
second-response convergence, u4, the independent mixed H6 functional and
finite-N scattering remain open. Dynamical gravitational corner multiplicities,
the common-model reconstruction and the controlled physical large-N limit
are not conclusions of this pilot.
