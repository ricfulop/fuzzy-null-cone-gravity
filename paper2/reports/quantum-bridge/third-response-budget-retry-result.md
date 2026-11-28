# Third-source assembly completed; exterior correction remains unresolved

Run `d49d48f4-e78d-4f9a-9c6e-31222b445e3d`, source
`a0fb6bf4e1a573853ee30d903a0e9a4474ec4166`, completed structural
third-source construction and then stopped at its local operation cap during
the first exterior correction. Corrected u3 did not return; W2 was unreached.
The overall result is **failed**, despite zero failed required comparisons.

This was the [declared cap-only retry](third-response-operation-budget.md)
of the [preserved initial interruption](third-response-initial-result.md).
Only the local operation allowance changed from 10 to 100 million and the
shared allowance from 20 to 120 million. All 22 scientific source/fixture
hashes, accuracy gates, grids, matching radius, 1,800-second wall limit and
8-GiB memory limit remained unchanged.

## Completed evidence

The saved result contains 1,910 required comparisons with zero failures:
59 control groups, 199 pre-source rows and 1,652 structural source checks.
The live headline stopped at the earlier 258 count; the saved ledger is
authoritative. All four control suites and all 199 pre-source rows reproduce
the initial attempt exactly.

Source construction completed 131 radial shells, 17 origin regularizations
and both outer traces. Every recorded support, reconstruction and
origin-identity gate passed. The largest structural residual is approximately
1.1831e-14 against its 1e-10 gate. These compare the declared computed sources;
they do not certify the physical error of the first inverse fields.

| Source | Exact expression terms | Retained modes | Maximum expression ell |
| --- | ---: | ---: | ---: |
| F3 | 869 | 63 | 7 |
| r0 | 2,713 | 92 | 9 |
| r1 | 2,996 | 92 | 9 |
| r2 | 1,724 | 84 | 9 |

All structurally nonzero channels were retained, including those arising
from computed first-field coefficients. A smaller physical symmetry band
was not imposed. Assembly ended at 21,854,109 local operation units, with
2,758 cached couplings below the unchanged 4,096 cache cap.

A 63-mode base scalar FD solve completed and was checkpointed. Construction
of its nonzero exterior correction then failed at the origin-shift query.
Thus the base solve is not an accepted u3 field. W2, the independent raw-grid
PDE diagnostics, propagated response bounds and final gates were unreached.

## Work and quadrature obstacles

The first F3 exterior query used the declared annulus [4,10]. Its 16-, 32-,
64- and 128-panel levels all remained unaccepted. At 128 panels, 33 of 252
moment entries still exceeded their allowances; zero complete production
moment queries were accepted. The cap was reached during the twelfth
callback of the 256-panel level.

The largest error-to-allowance ratio at 128 panels was approximately
9.404915e7 for ell=6, m=0, moment T1. Its enclosure radius was
92.53145323569929, compared with allowance 9.838627250587196e-7. Almost all
of the bound came from the midpoint remainder, about 92.53145323569814.
The positive tail bound was about 1.1222e-12 and point-arithmetic contribution
about 5.7937e-15. These are conservative uncertainty bounds, not observed
errors against an independently evaluated integral.

After source assembly, another 78,145,891 charged Decimal interval
operations brought the local total to 100 million. This exception came
directly from an interval-operation charge, unlike the earlier Fischer
failure's unused reservation charge. Counters remain declared accounting
units rather than hardware FLOPs. The shared total was 100,111,503 of
120 million.

Each F3-only callback also evaluated all three vector-source families:
7,433 additional expression terms. Family-selective evaluation and shared
radial factors can remove avoidable work, but do not by themselves establish
quadrature acceptance. The next repair must improve rigorous bounds as
well as cost; increasing RAM does not resolve either obstacle.

Wall time was 550.5384584579151 seconds and sampled peak RSS was
414,711,808 bytes, below their respective limits. The F3 provider recorded
252 callback attempts, 251 completed quadrature nodes and 561,709 of
2 million envelope-work units; its point/envelope caps had not been exhausted.

## A bound-only obstruction at the declared panel cap

The saved positive envelopes permit a stronger conclusion than an
extrapolation. For this T1 moment, g(r)=r^16 F(r^2). One term in its declared
second-derivative envelope is c r^11 exp(-r^2/2), where

$$c=\frac{575291602308996535}{12384898975268864}>46.$$

It comes from the saved power -7 term in 4*r^18*E_Fss. At N=4096 uniform
panels on [4,10], h=3/2048. The first 32 panels lie in [4,259/64]. Throughout
this interval r^11>=4^11 and exp(-r^2/2)>3^(-9), since r^2/2<9 and e<3.
The declared midpoint remainder, which sums nonnegative envelope terms,
therefore satisfies

$$E_{\rm mid}\ge
 \frac{32h^3\,46\,4^{11}}{24\,3^9}
 =\frac{23}{559872}>4\times10^{-5}.$$

The saved 128-panel enclosure lies within [-190,0], so the nominal integral
obeys |I|<190, conditional on the declared envelopes and arithmetic bounds.
Any accepted center y and enclosing error E under the unchanged tolerance
would satisfy E<=1e-8*(1+|y|) and |y|<=190+E, hence

$$E\le\frac{191\times10^{-8}}{1-10^{-8}}<2\times10^{-6},$$

a contradiction. The same lower-bound interval comprises N/128 panels at
every dyadic N from 128 through 4096, giving a bound at least as large.
The smaller scheduled levels are already recorded as unaccepted.

Thus the current midpoint/envelope combination cannot meet this moment's
gate at the declared panel limit. This is a hand-derived consequence of
persisted rational metadata, independently checked, with no new source or
quadrature evaluation. It does not prove a large actual integration error.
A different certified bound or quadrature rule is necessary; another
operation-cap-only retry would not close this obstacle.

## Immutable evidence and scope

- [Complete result](data/third-response-budget-retry-results.json):
  44,720,630 bytes, SHA-256
  `e396f6084042032d92a44c297636a21bfcbb6193b8b3837e18187f5017508d29`.
- [Checkpoint ledger](data/third-response-budget-retry-checkpoints.jsonl):
  888 events, 27,384,768 bytes, SHA-256
  `10e8470ff821afa90b71f7dfcd7dc535c8f735b0dd593d1b2158e95e328e942b`.
- [Provenance](data/third-response-budget-retry-provenance.json) preserves
  configuration, source hashes, output paths and work ledgers.
- Durable raw-log artifact `paper2-quantum-bridge/third-response-budget-retry.log`:
  27,437,794 bytes, SHA-256
  `2d66fb26e9fb39178eefbe00f1c3ffc5b9ff7f4bad79ced1767555754a7b9bc4`.

All 888 checkpoint objects equal the raw-log events in order. Archived
outputs are byte-identical to the run output; all 22 source hashes match the
frozen files and pinned commit blobs. Independent review reconciled the
structural residual/threshold flags and intermediate moment flags.

This is a structural source-construction milestone for the fixed ten-mode
reduction-first candidate. It establishes no completed corrected u3/W2,
second-response convergence, full-field error certificate, u4, independent
mixed H6 comparison, four-graviton loop or controlled large-N limit. The
distinct Paper I coefficient-Galerkin regulator remains distinct.
