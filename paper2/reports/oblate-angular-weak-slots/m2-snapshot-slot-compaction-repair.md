# Preparation: synthetic-slot compaction for the m=2 snapshot retry

This is an unrun repair on the same provisional experiment `d42977d4-658e-4790-bf13-d501c48374c5`, using `m2-single-snapshot-probe`. The [preserved first attempt](m2-single-snapshot-first-attempt/README.md), run `6cd93770-95f4-4e9e-ae25-19c52d3bd0d4` at `a577b1e49f98e33a74921fb7fd1e1c519cc87891`, stopped at the 300-second wall cap while potential-density slot 10 was active. No complete slot family, phase result or snapshot was saved. Its independently audited archive is checkpoint `5d0685e68447ca22f210a03addace7c3e04e74d3`.

## Narrow source change

Retain the fixed L=2, m=2, r=3/2, epsilon=1/4 scope, six spatial labels, one lapse label and all four 00/01/10/11 density/flux slot families. Add a default-off synthetic-jet compaction option to `fixed_density_and_flux_slots`; only this snapshot mode enables it. All previous callers retain the uncompacted path.

Build exactly the same synthetic radial jets with value/derivative slots (1,0) and (0,1). Apply exact radius/epsilon substitution only after `tensor_jet`. Then apply the existing QQ(i)(x) component compactor to each of the 12 spatial jets and prove all 43 components equal before any density/flux contraction. Require exactly 516 component identities. Preserve slot ordering, left conjugation and radial basis derivatives. Lapse harmonics are unchanged; no new lapse or half-root compactor is introduced.

The four scalar matrices remain independent synthetic-slot formulas. Their component representation is now normalized; this is not a repeat of the old uncompacted expression shape. The actual-profile phase core is unchanged and still differentiates actual profile-weighted fields independently. The slot arm must not consult its values, matrices or jets. Keep the same 16 reconstruction comparisons against that core.

The 516 synthetic-slot identities are separate from the phase core's 1,036 per-column plus 176 dense identities, giving 1,728 component identities in a completed retry. Keep the accepted 336 guarded actual-profile pair terms, 16 complex and 64 real quadrature ladders, 64 pointwise channel identities, 64 real-channel imaginary-zero checks and actual imaginary-function wrong-sign control. These counts do not include the 336 independent synthetic-slot matrix entries.

## Evaluation, partials and progress

Use a snapshot-only slot evaluator with explicit slot, quadrature-order, row and entry timing. It must call the unchanged `FixedChartEvaluator.integrate` and retain the original 24/48/96 matrix evaluation, refinement scaling and gate. Leave `evaluate_slot_family`, scalar normalizers, physics modules and the phase core unchanged.

After all three orders and the refinement gate pass for one derivative slot, persist a diagnostic partial before beginning the next slot. Include family, derivative slot, labels, dimensions, fixed parameters, quadrature results, source hashes and synthetic-compaction metadata. A partial has no snapshot-pass claim. Completed-slot counters may advance independently; the four-family counter advances only after a whole family passes. Main stages remain setup 1, controls 3, slots 4, realfield 16, reconstruction 16, export 1.

Record `synthetic_spatial_slot_compaction=QQ(I)(x)`, `lapse_harmonics_compacted=false`, 12 transformed jets and 516 equalities in partials and final outputs. Preserve the phase-only scope flags inside the nested phase payload. Keep quadrature errors separate from reconstruction errors. No failed-run partial is reused.

## Unchanged gates and bounds

All assembled scalar real/imaginary functions must still be rational over QQ[x], with exact denominator-root exclusion on [-1,1], and all numerical values finite. Component coordinate poles remain allowed only before scalar assembly. Preserve 24/48/96 quadrature, scaled refinement and reconstruction tolerance 2e-10, potential Hermiticity 2e-9 absolute, structural zeros 1e-11 and the phase matrix gate 1e-9. Numerical refinement is an empirical indicator, not a rigorous integration bound.

The wrapper, isolated Python 3.12 / NumPy 2.3.5 / SymPy 1.14.0 environment, fixed command, 300-second wall cap and sampled 2-GiB memory ceiling remain unchanged. The memory ceiling is not a hard OS limit. Same-machine completion time is unknown because synthetic-slot compaction has not been measured. Do not describe the timeout as a memory failure or promise a speedup before a result.

Standing user approval is the literal “you dont need to ask me for approval till 10am”, ending 2026-11-28T15:00:00Z / 10:00 America/New_York. The stored reference `msg_908bb84e` can expand to a following assistant message; the literal quote and cutoff remain authoritative metadata. No GPU, remote or additional spending budget is added.

## Scope

A pass would establish one original metric-coefficient Galerkin angular snapshot with independent actual-profile reconstruction and pointwise real-field checks. It would not establish the remaining snapshots, a radial operator or boundary domain, finite K/E/D, kernel preservation, rank/spectrum, an admissible seed, nonlinear consistency or equivalence to the distinct reduction-first Gaunt candidate. The accepted phase archive `999de480d8f2ab490247520affcc987e611b085c`, failed run source and all prior archives remain unchanged.

Author diagnosis/design `msg_cd51ada6` and independent archive/design review `msg_bf542c8c` support this repair. Final independent source review `msg_7faf22d9` is GO for exporter SHA-256 `c654095fb51db897f39a5f07801bbe345c124b512b336876e53f7a6f72f804f1`. Static preflight is recorded in `m2-snapshot-retry-preflight.json`; the nine prior mocked supervisor tests remain applicable because both supervisor and test bytes are unchanged. Preparation-package authentication remains required before launch.
