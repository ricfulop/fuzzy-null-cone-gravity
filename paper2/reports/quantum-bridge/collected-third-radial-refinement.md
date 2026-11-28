# Radial refinement after the independent u3 residual failure

**Prospective bounded test; no refined result is claimed.** The
[preserved N=128 run](collected-third-initial-result.md) constructed both
corrected responses and accepted all 1,324 R=4 parent moments, but failed
two independent u3 residual samples. A child calculation doubles the
source and second-response radial grid to **N=256**, with the first-field
grid fixed at N=1024. It attempts the same complete response pipeline and
all later gates. The parent node and source snapshot remain frozen.
Here N counts radial mesh intervals; the gravitational free-mode regulator
remains the same fixed ten-mode candidate.

## Hypothesis and unchanged acceptance

Static review found no sign, scalar 1/8 normalization, source-unit or
join-crossing defect. The u3 raw base has zero exterior source moments and
zero Robin forcing, and reproduces the earlier pre-Simpson central base diagnostics.
The failing raw-base test therefore does not depend on the new exterior
moment values.

For a smooth resolved surrogate, the second-order solver stencil and
fourth-order independent stencil differ at leading order, with orientation
L_fourth minus L_native, by

$$
-h^2\left(\frac{u^{(4)}}{12}+\frac{u^{(3)}}{3r}\right)+O(h^4).
$$

This is a truncation mechanism consistent with the observed coarse-grid
failure, not a measured convergence law or a guarantee that N=256 passes.
The independent residual threshold stays **0.003**. Source/physical,
reproduction, continuation, quadrature, arithmetic-reserve and propagated
partial-error thresholds all stay unchanged. The raw-grid test remains an
acceptance gate; a small native solver residual cannot replace it.

The six probe radii remain exactly
0.75, 1.15625, 1.5625, 2.28125, 2.84375 and 3.3125. The refined indices are
48, 74, 100, 146, 182 and 212. Each row now records all five raw stencil
operands, their indices, the two independent derivatives, grid spacing
and inverse factor. It also records the native three-point matrix residual
as a separate, ungated solver-consistency diagnostic. These additions
allow later saved-data reconstruction without a field evaluation. Work
accounting charges 48 rather than 24 operations per sample; no residual
formula or acceptance comparison changes at N=128.

The collected selector permits only integer source grids 128 and 256;
the original legacy selector remains fixed at 128. All four collected
source families, first-field matching coefficients, exact radial closure, origin
degree, harmonic bands, angular grids and one-sided traces are retained.
The radius cache stays 32. The eight prescribed moment queries still use
exact endpoints 4 and 5, cutoff 12 and 8,192 Simpson panels.

## Explicit work budget

The only two configuration changes from the failed run are
`source_intervals: 128 -> 256` and
`shared_work_caps.max_projection_products: 300000000 -> 600000000`.
The [resource derivation](data/collected-third-refinement-resource-plan.json)
uses saved mode counts and the existing loop formulas, without a source
or field evaluation.

There are 259 source shells, 33 origin regularizations and 258 divergence
shells for the second York solve. The projection accounting is

$$
\begin{aligned}
P_{\rm source}&=(16\cdot259+4\cdot33+8)\,450\,225
               =433{,}755{,}000,\\
P_{\rm York2}&=2\cdot256\cdot512\cdot258=67{,}633{,}152,\\
P_{\rm first}&=16{,}809{,}984,\\
P_{\rm total}&=518{,}198{,}136<600{,}000{,}000.
\end{aligned}
$$

Thus the old 300-million ceiling cannot cover the planned refinement;
the new projection ceiling leaves 81,801,864 units. This proves coverage
for that counter and schedule, not all resources or runtime. The derived
FD total is 212,592 unknowns below 500,000. Oracle term visits including
the later ten point probes are bounded by 126,174,527 below 200 million.
Other existing counters remain separately enforced; no other allowance
is increased. The cold Simpson resource plan remains conservative, since
the nominal exterior maps and prescribed moment-node sets do not change.

Source-completion metrics now report their already-counted structural
checks immediately. The accepted-query metric starts at zero and advances
only after an actually accepted production query. The u3 independent
residual is reported as its own measure. These reporting changes do not
alter acceptance.

## Runtime and scope

The parent took 1,159.73 seconds before its raw-grid gate failed. It did
not time R=5 moment integration or the later response-error probes. The
refined run retains **1,800 seconds, 8 GiB and the existing authorization
deadline**. There is no full-runtime or completion guarantee, and an
unreached later gate remains unresolved if any finite limit stops the run.

After the raw-grid checks, the child still attempts all ten response/error
points, both parent-query radii, the exact 2,648-record final coverage gate
and the separate nominal/inherited partial-response budgets. The native
three-point diagnostic introduces no substitute acceptance route. A pass
would establish this refined-grid execution and its declared partial
diagnostics. It would not certify whole-field FD/interpolation or origin
errors, establish a radial convergence rate, compute u4 or validate mixed
H6. The full finite-N amplitude, physical large-N limit and gravitational
corner/reconstruction obligations remain open.
