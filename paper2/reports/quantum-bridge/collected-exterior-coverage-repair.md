# Completing collected-exterior assessment coverage

The [initial assessment](collected-exterior-initial-result.md) stopped at its
two-million envelope-term-visit ceiling. It retained 1,056 complete moments
and a partial next moment. The proposed repeat aims to complete the same declared
1,324-moment assessment. It does not seek to erase the three already completed
unresolved budgets.

The only numerical configuration change is
`feasibility_caps.max_envelope_term_visits: 2000000 -> 5000000`.
Matching radius 4, cutoff 12, panel schedule 16 through 4096, 128 bounding
cells, Mills orders 0/4/8, both rules, atol/rtol 1e-8 and prospective arithmetic
reserve 1e-10 remain fixed. Wall, memory, exact-work, storage, coefficient,
mode and panel ceilings remain fixed.

One separate diagnostic repair deep-copies the cumulative
`public_feasibility_work` list when recording each inline control group.
The earlier raw callbacks are preserved; the repair prevents later groups
from changing a saved earlier work snapshot. It changes no control formula,
target, acceptance gate, charged count or production calculation. The repeat
therefore has one source-file change as well as the visit-cap change; it is
not described as an identical-source cap-only repeat.

## Conservative work bound from saved support

The entire collected A/E/U power support is already persisted, including all
331 modes. A data-only recount propagates these integer power sets through
the declared radial weights and derivative orders, without evaluating a
coefficient, field, source value or integral. For A/E terms at power p, radial
differentiation can produce powers p-1 (unless p=0) and p+1. For U terms it
also produces an E term at p. Apply these support rules twice or four times
after shifting by each moment weight.

For a Mills expansion retaining n terms, every U power p can add E powers
p-1-2j for 0 <= j < n, together with the positive remainder power p-1-2n.
Retain the original E support and the distinct Gaussian rate of the A terms.
Ignore all exact signed cancellation and assume every envelope-cache query
misses. This overestimates positive-envelope support and bound work.

| Family | Panel term visits | Tail term visits |
|---|---:|---:|
| F3 | 930,048 | 2,364 |
| r0 | 1,114,368 | 2,748 |
| r1 | 1,324,800 | 3,456 |
| r2 | 935,808 | 2,340 |
| Total | 4,305,024 | 10,908 |

Panel visits are 128 times each positive derivative-envelope support size.
The same cell bounds serve all nine panel counts, so this cost is not
multiplied by nine. Tail envelopes use derivative order zero. Their Gaussian
recurrence cache never evicts, and at most 35 distinct recurrence slots are
needed. The complete conservative visit bound is therefore

$$4,305,024+10,908+35=4,315,967 < 5,000,000.$$

The largest support contains 32 envelope terms; all resulting powers lie in
[-33,26]. The complete schedule has 11,916 envelope batches, 3,972 derivative
requests and 71,496 candidate-budget records. Independent recounts agree;
the [machine-readable support plan](data/collected-exterior-support-work-plan.json)
records the source hash, exact counting rules and qualifications.
These counts concern the fixed saved source and declared schedule only.

This establishes sufficiency of the new allowance for the envelope-visit
counter under those assumptions. It is not a minimum-work result, a runtime
prediction, or a guarantee about other caps, correct completion or feasible
budgets. The actual initial usage benefited from cache reuse and exact
cancellation; no such savings are needed for this upper bound.

## Acceptance remains unchanged

Every original control and source-retention check must pass. All 1,324 moments
must complete, and all actual no-evaluation counters must remain zero. A
complete assessment may correctly report `all_moments_feasible=false`; the
three already assessed unresolved moments require that result under the
unchanged schedule. The unassessed r2 moments may reveal further unresolved
budgets. Previous completed candidate records will be reconciled against the
repeat, preserving the historical work-list qualification separately.

The next tracked invocation is still a data-only bound assessment, bounded by
1,800 seconds and 8 GiB on the local CPU. Actual arithmetic verification,
provider acceptance, inverse accuracy and all higher gravitational claims
remain pending. No run result is claimed by this prospective repair note.
