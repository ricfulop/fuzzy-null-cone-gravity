# Refined response checks passed; the run reached its time limit

Run `c8f535ba-fd40-4a7e-b4d1-c94a87fad89c`, source
`48b31d6556714795deecc7e879dcacc9c4e1a15c`, passed all five independent
raw-grid residual gates on the 256-interval source/second-response grid.
It then reached the declared 1,800-second limit during the last of ten
response probes. Overall execution and response acceptance remain incomplete.
The terminal record contains **3,998 required completions, zero failed
comparisons**, five accepted parent-moment queries, and nine complete
response points. A timeout is not a successful final acceptance.

The [prepared refinement](collected-third-radial-refinement.md) changed
only the radial interval count and projection-work allowance relative to
the [preserved coarse run](collected-third-initial-result.md). All accuracy
thresholds, first fields, angular bands, matching radii, arithmetic reserves,
Simpson panels, cache size, wall limit and memory limit were retained.
Here 256 counts radial intervals; it is not an increase of the gravitational
free-mode regulator, which remains the same ten-mode candidate.

## Independent interior checks and saved-operand replay

The unchanged scaled residual threshold is 0.003. The independent
fourth-order stencil and the separate native three-point diagnostic use
the six fixed physical radii declared before the run.

| Field | Independent maximum | Refined/parent maximum | Native maximum |
|---|---:|---:|---:|
| u3 | 0.0012280175402309412 | 0.25024809 | 2.60292e-12 |
| V2 component 0 | 0.00023917606876322698 | 0.25026675 | 9.18410e-13 |
| V2 component 1 | 0.0004359010376973157 | 0.25030138 | 9.17859e-13 |
| V2 component 2 | 0.00027287450913939535 | 0.25039967 | 2.27635e-12 |
| chi2 | 0.00015165894157129605 | 0.24958731 | 2.25597e-13 |

All 3,336 retained rows pass solver-free replay of their binary64 operation
order, exact rational stencil identity, normalization and aggregate gate.
Expected coverage comes from the saved field-mode lists, not merely the
observed sample rows. All five neighboring operands are present for this
run; the parent retains only normalization evidence, with its missing
neighbors explicitly unavailable. The
[replay record](data/collected-third-refinement-stencil-replay.json.gz)
uses the [reviewed replay utility](../../verification/quantum_bridge/replay_raw_grid_diagnostics.py).

The near-quarter decrease of the five maxima is consistent with
second-order truncation. It does not establish a uniform convergence rate
or a global solution-error bound. Individual tiny-component ratios need
not follow that pattern. The u3 and V2 source samples at the fixed probes
are unchanged; 720 of 1,350 chi2 source samples change because its forcing
depends on the refined V2. Native residuals diagnose satisfaction of the
discrete equations and are not substitute acceptance tests. Exact replay
roundoff bounds concern arithmetic on saved floats, not solver, origin,
interpolation, boundary or physical-source errors.

## Accepted moments and partial propagated checks

All four R=4 query records reproduce the coarse run exactly, including
their work records. F3 at R=5 also completed, giving **1,576 accepted
B/C/T/T1 moments** in five queries. Independent replay reconciles all
4,728 candidate-bound calculations, directed endpoint errors, upward
displays and the separate full-tolerance/arithmetic-reserve gates.
F3/R5's largest nominal bound is 3.836883520893639e-11 and largest actual
arithmetic bound is 9.285775752284401e-16, against its 1e-10 reserve.
Nominal moment acceptance excludes inherited matching-coefficient and
core FD errors.

The r0/R5 query completed its 368 bound records and 6,612 quadrature nodes,
then timed out during the next callback. Those partial sums are not
accepted moments. Its accepted cache contains R=4 only. No complete r0/R5,
r1/R5 or r2/R5 query exists, and the final eight-query/2,648-record gate
was unreached. Earlier source identities at R=5 are not moment acceptance.

Nine response points completed, through both R=4 traces. Their 456
comparison rows contain 3,352 scalar budget entries; all recorded
arithmetic, flags and exact coverage reconcile:

| Partial error category | Rows | Largest bound/allowance |
|---|---:|---:|
| Direct nominal | 180 | 1.1287842603586124e-7 |
| Direct inherited | 180 | 0.0009726638718688492 |
| Full-interior nominal transfer | 48 | 5.6153283759496586e-8 |
| Full-interior inherited transfer | 48 | 0.0003322390068570611 |

The eight interior/left-trace points each have 52 rows. R=4 right has 40;
the interior-only transfer is correctly absent there. All 45 scalar-bound
snapshots and nine complete point records match their checkpoint events.
The R=5 point and final phase assertion did not complete. These bounds
cover the declared exterior-source contributions, not total field error.

## Source identity, resource stop and forecast correction

All 3,252 structural source checks passed; the largest residual is
1.27675647831893e-14. All 1,652 parent checks, 131 common shells and 17
common origin records reproduce exactly. Full origin, tail, support and
eight continuation-identity contracts are unchanged. The complete
catalogue, signed collected coefficient/sensitivity maps and 50 anchor
bounds also reproduce. First-field records differ from the parent only
in seven projection-limit metadata leaves, each 300m to 600m; no first
field value was replaced.

The driver records 1,799.1058802921325 seconds and sampled peak RSS
3,129,131,008 bytes. Its alarm accounts for setup within the 1,800-second
contract. Shared counts were 212,592 FD unknowns, 701,786 points,
98,614,314 exact operations, 20,583,935 stored allocations, 1,373,269
Cartesian calls and 518,198,136 projection products. These logical
counters remained within their declared limits. The exception and alarm
establish a time-limit stop; `bounded_resource_failure=false` merely
indicates absence of the separate local custom-cap exception marker.

The historical [resource plan](data/collected-third-refinement-resource-plan.json)
underestimated later response-probe work by omitting repeated measured
scalar jets in two ledger loops. Ten complete probes add 150 shared
point evaluations and 200 Cartesian calls, not 50 and 100. The corrected
conservative point upper is **809,897**, and the Cartesian upper is
**1,373,288**, both within the unchanged 1m/3m caps. The observed Cartesian
count exceeds the old forecast by 81 and is consistent with nine complete
points plus one u3 evaluation at R=5. The historical plan is preserved;
this correction concerns resource bookkeeping, not source formulas or
tolerances. The earlier partial-storage forecast remains partial.

## Preserved evidence and next bounded question

The [terminal result](data/collected-third-refinement-results.json.gz),
[checkpoint ledger](data/collected-third-refinement-checkpoints.jsonl.gz)
and replay record are deterministic gzip archives. Their decompressed
bytes match the durable originals. The complete raw log is also preserved;
the [manifest](data/collected-third-refinement-provenance.json) records
hashes, source/configuration pins, counts, work and report copies.
All 16,450 checkpoint payloads match the raw log byte-for-byte. All 30
pins match the frozen commit/runtime, all 73 group objects and 660 check
objects match their completion events. Relative to the parent, the control
suites differ only in one expected-rejection traceback's run path.

A continuation may reuse only the five authenticated complete queries
after independently reconstructing and matching the exact source and
numerical contract. It must recompute the partial r0/R5 query from node
zero, complete the other R5 queries, and rerun the inverses and all response
and coverage gates. Imported evidence and newly executed work must remain
distinct. No continuation or runtime success is asserted by this report.

Core FD/origin error certification, global radial convergence, u4,
independent mixed H6 validation, finite-N four-graviton amplitudes and
the physical large-N/corner/reconstruction obligations remain open.
