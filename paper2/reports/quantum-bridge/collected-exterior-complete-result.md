# Complete collected-exterior budget assessment

Run `6c244a50-c041-4976-b5c5-0dd2ecd9821d`, source
`15c768a3e26d418c85be58a00ee3993d656406bf`, completed all **1,324 moment
assessments** with 23 required checks passed and none failed. There are
**1,320 conditionally feasible budgets and four unresolved budgets** under
the declared schedule. Thus assessment completion is true and the
all-moments-feasible flag is false. No production integral center or inverse
field was evaluated.

The [initial interrupted assessment](collected-exterior-initial-result.md)
and [reviewed coverage repair](collected-exterior-coverage-repair.md) remain
preserved. This repeat changed the envelope-term-visit allowance from two
million to five million and deep-copied historical control-work snapshots.
The source formulas, fixture coefficients, accuracy gates, radii, panel
schedule and other limits were unchanged.

## Complete coverage and remaining budgets

The F3/r0/r1/r2 families completed 252/368/368/336 moments. All eight inline
control groups and 103 detail rows passed. Every one of the 331 original
modes remains represented, including exact nominal-zero maps and separate
zero-central uncertainty slots. The r0 family has a common Simpson/4096
schedule; the other families contain the following unresolved moments:

| Family / mode / moment | Best declared rule | Mills terms | Total budget |
|---|---|---:|---:|
| F3 / (6,0) / T1 | Simpson / 4096 | 4 | 1.914169025527372e-8 |
| r1 / (4,0) / T1 | Simpson / 4096 | 8 | 2.367568076842312e-8 |
| r1 / (6,0) / T1 | Simpson / 4096 | 4 | 2.332350196514632e-8 |
| r2 / (4,-1) / T1 | Simpson / 4096 | 8 | 1.419332667340646e-8 |

The absolute allowance is 1e-8. Every total includes the prospective
arithmetic reserve 1e-10. The Simpson remainder dominates these totals;
their tail terms are below 6.70e-21. These are the minima among the 54
declared candidates per moment, not measurements of actual integration
error or a proof against all possible quadrature schemes. The relative
tolerance remains 1e-8 but was not used to enlarge the sufficient allowance.

## A mathematical consequence for the next integration step

The saved bounds use a fixed 128-cell partition of [4,12]. For an aligned
uniform Simpson mesh with panel width h, the bound is

$$E_N\le\frac{h_N^4}{2880}
       \sum_{c=1}^{128}|I_c|\sup_{r\in I_c}|g^{(4)}(r)|.$$

Consequently, doubling 4096 to 8192 panels divides the certified remainder
upper bound by 16 while keeping its tail term and arithmetic reserve.
This follows from the cell-coverage inequality; it is not an extrapolation
of observed quadrature differences. Applying this transformation to the
saved Simpson/4096 candidates gives a sufficient candidate for every
moment. The largest transformed budget is below **1.574e-9**, at
r1 (4,0), T1, Mills 8, leaving the unchanged 1e-8 allowance intact.

This is post-run arithmetic on saved upper bounds. The executed schedule
and its hard ceiling stopped at 4096; an 8192-panel rule was not executed.
It would require 16,385 distinct endpoint/midpoint nodes per family for a
single common interval. Actual point, U0, summation and conversion errors
must be evaluated and shown to fit their reserve; inherited coefficient
errors remain separate. Bounds at a new lower radius or cutoff must cover
that actual interval, not be copied from [4,12] without justification.

The next useful stage is therefore an actual bounded Simpson moment backend
feeding the existing scalar/York correction chain, with inline arithmetic
and reconstruction checks. The original central sources and computed
matching coefficients must remain unchanged. A second bound-only scan is
not needed to infer the displayed fixed-cell scaling.

## Work and evidence reconciliation

The scan used **2,363,095 envelope-term visits**, below both the five-million
cap and the independently derived conservative upper 4,315,967. It retained
71,496 candidate budgets and made 3,972 derivative requests. Wall time was
58.343713083071634 seconds; sampled peak RSS was 847,314,944 bytes. Collection
used 185,617 exact work units and source algebra 18,489,651. These are logical
work counters, not hardware instruction counts.

All 13,882 checkpoint events match the raw log. All 17 source/fixture hashes
match the run snapshot and committed source. Every one of the initial
1,056 completed moment objects and its next 27 partial candidates reproduced
exactly. Complete collected maps, source support and all 103 control detail
rows are unchanged. The snapshot repair works: all eight final control-group
objects now match their own completion callbacks. Independent audits
reconciled every candidate sum, acceptance flag and upward float display.

Both before- and after-assessment gates checked all 24 declared shared,
collector and PG zero counters, including source-point, inverse, U0 and PG
moment evaluations. Separately, the four terminal feasibility counters for
field, source-point, inverse and integrand evaluations are all zero; those
four counters are retained evidence, not entries in the 24-counter gates.

The full [result](data/collected-exterior-complete-results.json.gz) and
[checkpoint ledger](data/collected-exterior-complete-checkpoints.jsonl.gz)
are stored in deterministic gzip form in the repository. Their decompressed
bytes match the original files exactly. The raw JSON, JSONL and log are also
preserved as durable project artifacts; the
[provenance manifest](data/collected-exterior-complete-provenance.json)
records both raw and compressed hashes and sizes.

Arithmetic-reserve verification, provider acceptance, corrected u3/W2,
interior FD error, convergence, u4 and independent mixed H6 remain pending.
The finite-N four-graviton loop, controlled physical large-N limit,
dynamical gravitational corner-state count and common Euclidean–Lorentzian
reconstruction are not established by this finite-source budget assessment.
