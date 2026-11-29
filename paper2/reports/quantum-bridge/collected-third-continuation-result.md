# Completed u3/W2 response continuation

Run `b9c840cc-3a02-4aaf-8b26-54390d152314`, source
`ce708441923f79bdea25cba89454020e97809b00`, completed the declared response
pipeline with **4,044 required checks and zero failures**. All eight logical
parent-moment queries, ten response probes and final coverage gates completed.
Elapsed driver time was 1,483.932717 seconds under the unchanged 1,800-second
limit. Process peak RSS was 3,653,812,224 bytes under the 8-GiB limit; this is
`RUSAGE_SELF.ru_maxrss`, not process-group sampling.

This accepts the stated single-grid execution and partial-error diagnostics
for the fixed ten-mode reduction-first candidate. It does not certify total
field error, second-response convergence, independent mixed H6 or a
four-graviton amplitude. The 256 intervals are a radial discretization,
not the physical angular/free-mode regulator N.

## What changed from the timed-out parent

The [parent refinement](collected-third-refinement-result.md) remains a
failed run: it exhausted its wall limit during r0/R5, after completing
five queries. The [continuation protocol](collected-third-accepted-query-continuation.md)
imports only those five complete query records. It restores their exact
Decimal endpoints and original binary64 centers after fresh source,
configuration and dependency checks. It discards the parent's 6,612
partial r0/R5 nodes.

The full first-field construction, exact source closure, 259 source shells,
u3/W2 inverses, five raw-grid diagnostics and ten response probes ran again.
No field or FD inverse was restored. The numerical configuration is exactly
the parent's after removing the new replay subsection: first grid 1,024,
second/source grid 256, R=4, probes through r=5, upper endpoint 12, 8,192
Simpson panels, 128 bounding cells, Mills orders 0/4/8, cache 32 and all
tolerances and resource limits unchanged.

## Complete parent-moment coverage

| Family | Imported complete queries / moments | New R5 queries / moments | Logical moments |
|---|---:|---:|---:|
| F3 | 2 / 504 | 0 / 0 | 504 |
| r0 | 1 / 368 | 1 / 368 | 736 |
| r1 | 1 / 368 | 1 / 368 | 736 |
| r2 | 1 / 336 | 1 / 336 | 672 |
| Total | 5 / 1,576 | 3 / 1,072 | 2,648 |

The final inspection compares the exact family/mode/radius/moment key set,
not only a row count. It finds no missing, duplicate, unexpected or rejected
records. Provider-family identity and the inspection's zero-evaluation
condition also pass.

Every cached imported record matches its frozen fixture, including endpoint
strings and binary64 center. Every new cached record matches its production
completion event. Saved-data arithmetic independently reproduces all 3,216
new candidate bound scalings/selections and all 1,072 new endpoint-error,
arithmetic-reserve and full-tolerance comparisons.

The largest new full-error/allowance ratio is
`5.322507670657747e-4`, at r1(6,0), T1. The largest new actual arithmetic
bound is `1.114602910258742e-14`, at r1(4,0), T1, or
`1.114602910258742e-4` of the separate `1e-10` reserve. The reserve was
verified against actual enclosed arithmetic; it was not substituted for
the arithmetic error. Nominal moment acceptance excludes inherited
matching-coefficient and core FD errors, which retain separate ledgers.

The three new queries used exactly 49,155 nodes. Their quadrature helper
increments are 15,644,538, 15,644,538 and 14,594,746, totaling 45,883,822,
as planned. These are logical interval-helper calls, not machine FLOPs.
Imported historical quadrature and bound work are not charged or reported
as new work.
Total current-process provider work is 54,887,420 interval-helper calls:
45,883,822 for those quadratures and 9,003,598 for public source/response
arithmetic. Current bound work includes 956,289 envelope visits, 80,986
exact operations and 4,149,597 Decimal-helper calls. The Decimal counter is
explicitly not separately capped; finite structural schedules and the
declared work, wall and memory limits bound its execution scope.

## Field diagnostics and partial-error gates

All five unchanged independent fourth-order stencil gates pass:

| Raw base field | Maximum scaled residual | Gate |
|---|---:|---:|
| u3 | 0.0012280175402309412 | 0.003 |
| V2_0 | 0.00023917606876322698 | 0.003 |
| V2_1 | 0.0004359010376973157 | 0.003 |
| V2_2 | 0.00027287450913939535 | 0.003 |
| chi2 | 0.00015165894157129605 | 0.003 |

The saved-stencil utility independently replays all 3,336 five-operand
records, their binary64 operation order, exact rational defect identities
and normalizations. Record integrity, operand coverage and the recorded
scientific gate are separate conclusions, and all three pass here. The
native three-point residual remains a diagnostic, not a replacement gate.
The result reproduces the parent's passing refined stencil evidence; it
does not add another resolution or establish a global error bound.

All ten response points completed, including r=5. The 496 required
partial-bound rows contain 3,632 component inequalities:

| Partial contribution | Rows | Largest bound / allowance |
|---|---:|---:|
| Direct nominal | 200 | 2.8143212887172257e-7 |
| Direct inherited | 200 | 0.0009726638718688492 |
| Full interior nominal exterior-source transfer | 48 | 5.6153283759496586e-8 |
| Full interior inherited exterior-source transfer | 48 | 0.0003322390068570611 |

The previous 456 rows and 3,352 component comparisons reproduce the
parent exactly. The new r=5 point contributes 40 rows and 280 comparisons.
All 960 combined W2/L0 entries independently reproduce their exact-sum and
upward-rounding rules. The retained evidence includes 50 direct scalar
tables, 20 combined York ledgers and eight interior/left-trace B/C transfers.
The full-interior transfer is correctly absent at R-right and r=5.

These gates bound specified contributions only. Direct provider bounds
exclude induced interior h propagation; the separate full B/C transfer
covers its continuum exterior-source contribution. Core FD/interpolation,
origin and other unresolved first-field errors are not thereby certified.

## Controls, coverage and work provenance

The authoritative aggregate is

$$76+199+3252+8+1+3+5+496+4=4044.$$

These terms are, respectively, control groups; geometry/first-field
prechecks; source checks; source identities; replay-import aggregate;
new-query aggregates; raw PDE gates; partial-bound rows; and final metadata
gates. All pass. The three replay groups include 1,576 exact cached-record
round trips with poisoned scientific callbacks and preserve the pristine
production replay object. All 843 Simpson detail rows also pass.

All 3,252 source checks, 259 shells, both traces and 33 origin records
reproduce the parent. The full computed coefficient maps and all error
anchors are retained; replay does not supply a new source evaluation.
The full saved first-field object is identical to the parent. Every saved
second-field base diagnostic, origin/exterior coefficient series and nine
common point fields/sources also agrees. Second-field differences are
work/replay metadata; this does not prove identity of unsaved FD arrays.

The terminal shared ledger records 212,592 FD unknowns, 75,235,002 exact
work units, 13,228,535 cumulative stored values, 662,416 point evaluations,
1,373,288 Cartesian calls and 518,198,136 projection products. These are
declared logical counters with separate provider/collector/PG ledgers,
not whole-process hardware-operation counts. All declared local and shared
caps remain in force. Completing this run is not a future runtime guarantee.

All 12,592 checkpoint payloads match the canonical raw-log payloads byte
for byte. All 76 saved group objects, 704 check objects, ten final and ten
early point snapshots, 50 scalar-bound snapshots and the source result
match their completion events. The 32 source/fixture pins match the frozen
commit and runtime files. Active and prospective configuration bytes match;
the effective configuration appears at log line 5 and FINAL at line 13,977.

The terminal pass signal is present at log line 13,976 and collected as 1.
The initial completion notice's missing signal was collection lag, not a
missing final gate. A stale stall flag was resolved against advancing node
reports while the outer probe count stayed at nine. The run-card text was
updated to describe completed declared gates; scientific code and settings
were not changed.

## Preserved evidence and remaining work

The [provenance manifest](data/collected-third-continuation-provenance.json)
records original and durable bytes, deterministic compressed archives,
source pins and review scope. The [result](data/collected-third-continuation-results.json.gz),
[checkpoint ledger](data/collected-third-continuation-checkpoints.jsonl.gz)
and [saved-stencil replay](data/collected-third-continuation-stencil-replay.json.gz)
are preserved without changing the failed parent archives.

The source/Gram [canonical preparation](spatial-canonical-preparation.md)
is the next independent ingredient; its numerical controls and all-ten
York pairings remain pending. Full F4/u4 still needs the reviewed
[exterior continuation and assembly interfaces](fourth-response-implementation-boundary.md).
The current second-response provider accepts only radii 4 and 5, and saved
diagnostics do not constitute a field-restoration interface.

The independent nine-density H6 integration, full physical error budget,
remaining four-point loop contractions and physical large-N control remain
open. No integrated scalar/York flux or four-graviton amplitude was evaluated
here, and this reduction-first candidate has not been equated to the
original coefficient-Galerkin model. The global dynamical corner-state and
common-theory Euclidean–Lorentzian obligations are unchanged.
