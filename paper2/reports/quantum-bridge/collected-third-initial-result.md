# Actual collected exterior moments and a failed interior residual gate

Run `469b40c7-ff18-4f4d-82fd-4fbada6d1dfa`, source
`69fe68829245205c92de1a2dac3978af4d97d4e3`, constructed both corrected
original-recursion responses, u3 and W2. All four exterior parent queries
at R=4 completed, covering 1,324 nominal B/C/T/T1 moments with separately
verified arithmetic reserves. The run then **failed the independent
raw-grid u3 residual gate**. The other four raw-grid diagnostic fields
passed. Overall acceptance is false.

This is an actual integration and response-construction result, following
the [bound-only assessment](collected-exterior-complete-result.md) and
[declared Simpson protocol](collected-third-response-protocol.md). It does
not establish complete response accuracy, radial convergence or the
independent mixed H6 value.

## Interior diagnostic that stopped the run

The source and second-response grid has 128 intervals on [0,4], with the
origin patch ending at 0.5. The diagnostic applies an independent
five-point fourth-order stencil to the raw finite-difference unknowns,
away from the patch and declared joins. It evaluates

$$
\mathcal R_{\ell m}=D^{(4)}_2 u_{\ell m}
 +\frac{2}{r}D^{(4)}_1 u_{\ell m}
 -\frac{\ell(\ell+1)}{r^2}u_{\ell m}
 +\alpha f_{\ell m},\qquad
 e=\frac{|\mathcal R_{\ell m}|}{\max(1,|\alpha f_{\ell m}|)}.
$$

Here alpha=1/8 for u3 and alpha=1 for V2 and chi2. The source values are
the stored modal samples, and the test uses no ODE-generated derivatives.
The exterior-only correction is harmonic inside R, so it does not change
the continuum interior forcing equation for this test. The declared
threshold remains 0.003 for every field.

| Field | Largest scaled residual | Gate |
|---|---:|---|
| u3 | 0.0049072004107376666 | failed |
| V2, component 0 | 0.000955684542858386 | passed |
| V2, component 1 | 0.001741504697846599 | passed |
| V2, component 2 | 0.0010897558539657826 | passed |
| chi2 | 0.0006076388364797631 | passed |

Exactly two u3 sample rows exceed the threshold. The largest is mode
(2,0), radius 1.5625, with raw value 0.9891230170005524, stored source
6.844073672683515 and residual 0.0049072004107376666. Mode (2,2) at
radius 0.75 has scaled residual 0.003317121032829466. These are numerical
residual diagnostics, not direct solution-error bounds. One grid cannot
establish their convergence rate or prove that refinement will resolve
the failure.

The saved rows retain center values, source values and residuals, but do
not retain the four neighboring raw stencil values. Accordingly, the
stored normalization and acceptance arithmetic can be replayed; the full
stencil evaluation cannot be independently reconstructed from those rows
alone. A subsequent refinement should retain the stencil operands and
compare the same physical probe radii. Static review found no concrete
stencil-sign, inverse-normalization or join-crossing defect. Every u3
base exterior moment and Robin right-hand side is zero; these raw-base
residuals therefore do not depend on the new Simpson moment values.
The earlier interrupted run's central u3 base diagnostics reproduce
exactly, apart from exterior omission-bound metadata that does not enter
the solve.

## Completed work and remaining gates

The result records 1,941 required completions and one failure. This count
includes 73 completed control groups, 199 earlier required rows, 1,652
structural source checks, eight continuation identity rows, four accepted
parent-query rows and five raw-grid diagnostic rows. The source assembly
retains 131 shells, both patch/matching traces and 17 origin
regularizations. The original computed first fields and matching
coefficients remain central.

The accepted R=4 queries cover 252 F3, 368 r0, 368 r1 and 336 r2 moments.
Each uses 8,192 full Simpson panels and 16,385 exact endpoint/midpoint
nodes. Actual weighted callback, summation and conversion errors are
tested against the 1e-10 arithmetic reserve separately from the complete
nominal tolerance 1e-8 + 1e-8 times the absolute computed center. These
accepted nominal moments exclude inherited matching-coefficient errors
and interior FD errors.

The largest accepted nominal moment bound is 1.4736191226571488e-9,
at r1 (4,0), T1. The largest error/allowance ratio is
0.0039249978778237286, at r1 (6,0), T1. The largest actual arithmetic
bound is 1.3907462442289986e-13, or 0.0013907462442289986 of its
reserve. Independent saved-record replay reconciles all 1,324 moment
rows and 3,972 candidate bound computations. No production provider
failure occurred. Earlier R=5 continuation source identities are not
R=5 moment queries.

The run stopped before the ten response/error probe points, the R=5
parent queries and the final metadata gate for all 2,648 parent moment
records. It therefore supplies no completed propagated partial-response
gate, total W2 error bound, origin/core FD certificate or radial
convergence test. Later u4, the independent mixed H6 comparison, the
finite-N four-graviton loop and the full corner/reconstruction goals
remain open.

Wall time recorded by the driver was 1,159.7326681250706 seconds; sampled
peak RSS was 580,190,208 bytes. The stopping condition was the numerical
residual assertion, not a work, wall-time or memory limit. All completed
events were flushed before the exception. There were 65,540 quadrature
nodes, 65,544 provider callbacks and 65,552 adapter callbacks, the last
count including eight continuation identity calls. Provider quadrature
used 57,034,694 interval-helper operations; the total including other
public-API work was 58,084,470. These are declared logical counters,
not hardware instruction counts. All finite resource limits remained
satisfied.

## Preserved evidence

The terminal [result](data/collected-third-initial-results.json.gz) and
[checkpoint ledger](data/collected-third-initial-checkpoints.jsonl.gz)
are stored as deterministic gzip archives. Their decompressed bytes
match the original files exactly. The raw JSON, JSONL and complete log
are preserved as durable project artifacts. The
[provenance manifest](data/collected-third-initial-provenance.json)
records the source/configuration pins, raw and compressed sizes and
hashes, terminal counts and work limits.

Independent audits reconciled all 11,871 checkpoint payloads with the
raw log, all 30 source/configuration/fixture pins with the frozen commit,
all 73 completed control-group objects and all 204 stored check objects
with their completion events. Source structural records reproduce the
earlier run; collected coefficient/sensitivity maps and all 50 anchor
bounds reproduce the bound-only assessment. The new Simpson suite's six
groups and 843 detail rows passed, with deliberately rejected fixtures
labelled as expected. Some structural fixture rows retain booleans rather
than all operands; their records and source were audited, without claiming
a fresh reconstruction of every assertion.

No tolerance change or new scientific evaluation follows from archival
arithmetic alone. The next scientific question is whether a finer source
and response grid resolves the interior diagnostic under the same gates.
