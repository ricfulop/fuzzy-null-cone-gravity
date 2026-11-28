# Collected exterior assessment: partial coverage and three unresolved budgets

Run `2f2b96d3-8793-4338-bae5-2ccc226a4330` at source
`7d86ecdc00039bda74a01a302e18e6ea01095113` stopped at the declared
envelope-work cap after completing **1,056 of 1,324 moment assessments**.
The incomplete-coverage gate failed correctly. Of the completed moments,
1,053 have a conditional feasible budget and three remain unresolved under
every declared candidate. No production integral center, source-point value,
U0 value or inverse field was evaluated by this assessment.

This follows the [declared protocol](collected-exterior-feasibility-protocol.md).
The [complete saved result](data/collected-exterior-initial-results.json),
[checkpoint ledger](data/collected-exterior-initial-checkpoints.jsonl), and
[provenance manifest](data/collected-exterior-initial-provenance.json) preserve
the failure and every completed candidate. The raw log is retained with the
durable project artifacts; its hash and original path are in the manifest.

## What completed

All eight inline control groups and their 103 detail rows passed, including
17 named expected rejections. Exact source closure reproduced the archived
mode sets and expression-term counts; this is a support check, not an
independent comparison of every gravitational source coefficient.

The collector retained all 331 source modes, including 152 whose nominal
collected maps vanish exactly. Its four families have 63, 92, 92 and 84 modes
and respectively 186, 227, 282 and 193 collected A/E/U terms. Complete
computed Laurent coefficients remain central. All 50 coefficient-error
anchors survive, including zero-central slots with positive uncertainty.
An independent persisted-data audit reconstructed every nominal A map from
the saved signed sensitivities and computed Laurent coefficients exactly;
that identity does not independently rederive the E/U source physics.

| Family | Completed moments | Feasible budgets | Unresolved budgets | Coverage |
|---|---:|---:|---:|---|
| F3 | 252 | 251 | 1 | Complete |
| r0 | 368 | 368 | 0 | Complete |
| r1 | 368 | 366 | 2 | Complete |
| r2 | 68 | 68 | 0 | Partial |

The complete r0 family admits the common declared Simpson schedule at 4,096
panels, with a separate recorded Mills choice per moment. This is a sufficient
nominal bound budget conditional on later arithmetic verification. It is not
an accepted numerical quadrature or a bound on the full response field.

The other three completed unresolved moments have the following minimum
recorded total budgets across all 54 declared candidates:

| Moment | Rule / panels / Mills terms | Total budget | Absolute allowance |
|---|---|---:|---:|
| F3 (6,0), T1 | Simpson / 4096 / 4 | 1.914169025527372e-8 | 1e-8 |
| r1 (4,0), T1 | Simpson / 4096 / 8 | 2.367568076842312e-8 | 1e-8 |
| r1 (6,0), T1 | Simpson / 4096 / 4 | 2.332350196514632e-8 | 1e-8 |

Each total includes the unchanged prospective arithmetic reserve 1e-10.
The Simpson remainder dominates; the respective tail bounds are below
5.65e-22, 6.70e-21 and 1.54e-22. These are minima of the declared schedule,
not global minima or measurements of actual quadrature error. The stricter
absolute-only sufficient test does not use the available relative tolerance.
Increasing the visit cap alone cannot turn these already completed budgets
into feasible ones.

## Why the run stopped

The feasibility counter had used 1,999,762 of 2,000,000 envelope-term visits.
The next bound, r2 (4,-3), B, Simpson fourth derivative with zero Mills terms,
required 7 terms times 128 cells = 896 visits. Only 238 remained, so the
preflight rejected the batch before executing it. Its projected cumulative
count was 2,000,658. The partial 1,057th moment retains 27 candidate budgets.

The terminal record reports 22 required checks, one failed: complete coverage.
It contains 57,051 candidate budgets, including the partial moment; independent
audits found no discrepancy in their directed total sums or acceptance flags.
This work-cap interruption is separate from the three completed unresolved
budget assessments. The final saved and live assessment/all-feasible flags
are both false.

Measured wall time was 56.6765273748897 seconds and sampled peak RSS
621,740,032 bytes. Neither the 1,800-second limit nor the 8-GiB limit caused
the stop. Source algebra used 18,489,651 of 100 million work units;
collection used 160,277 of 5 million exact operations. Feasibility used
185,920 exact operations, with 8,802,316 separately reported Decimal helper
operations. These are declared logical counters, not hardware FLOPs.

## Evidence and scope

All 11,207 checkpoint events match the raw-log events in order. The 17 source
and fixture hashes match the frozen run files and their commit blobs; active
and prospective configurations are byte-identical. Every completed production
moment and the stopped feasibility object match the saved result. Terminal
shared, collector, PG and feasibility counters confirm zero source-point,
inverse, U0 and integrand evaluations. The final post-assessment zero check
was not reached; the terminal counter snapshots are retained separately.

One diagnostic snapshot defect is preserved explicitly: the first seven
saved control-group records share a mutable cumulative
`work.public_feasibility_work` list. The earlier callbacks contained zero
entries (groups 1–6) or two (group 7), while the final result contains ten in
each. All detail values, pass flags and other work fields agree. The raw
callbacks remain intact; full group-object equality is not claimed. A later
unrun source repair deep-copies this list without changing calculations.

Inherited matched-coefficient uncertainty remains outside nominal quadrature
budgets. Arithmetic-reserve verification, full provider acceptance, corrected
u3/W2, core FD error, convergence, u4, independent mixed H6 and the four-point
amplitude remain unresolved. This assessment neither derives gravitational
corner multiplicities nor establishes the physical large-N or
Euclidean–Lorentzian limit.
