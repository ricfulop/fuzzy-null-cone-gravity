# Exact phase-moment certificate from adjacent-bin ratios

**VERIFIED_PASS (analytic).** Simultaneous adjacent-bin ratio bounds can retain a
positive sign even when the marginal mass boxes allow a negative mean. This
extends D5 to an input that a density-of-states reconstruction can supply.

| Task | Verdict | Evidence |
|---|---|---|
| Sharp normalized real-phase bounds | VERIFIED_PASS | Exact suffix minimization and finite termination |
| Positive synthetic control | VERIFIED_PASS | Ratio interval [1/7, 3/10], marginal-box interval [−3/11, 5/8] |
| Independent benchmark | OPEN | Frozen 128-case Cartesian endpoint comparison in the tracked run |
| Physical massless IKKT | OPEN | Requires audited jointly valid ratio bounds, cosine bounds and tail coverage |

## Derivation

Take the unnormalized first-bin mass as one. With $r_i=m_{i+1}/m_i$ strictly
positive, write $m_j=\prod_{i<j} r_i$. Let $c_j$ be a conditional cosine mean.
Minimizing the normalized real phase uses all lower cosine endpoints.
Maximizing is equivalent to minimizing the negated upper endpoints.

For a trial mean $t$, the minimum residual $\sum_j m_j(c_j-t)$ has the
backward recursion $F_j(t)=c_j-t+\min_{r_j} r_j F_{j+1}(t)$, with
$F_{k-1}(t)=c_{k-1}-t$. For a positive suffix choose the lower ratio, and
for a negative suffix choose the upper ratio. The minimizing suffix can be
reused for every positive choice of the current ratio. At a zero suffix the
lower endpoint is a tie convention. Recompute the trial from the extremizing
vertex's normalized mean. Since the starting value $1$ bounds every phase
mean above, the trial decreases strictly until the minimum residual is zero.
Every $F_j$ is strictly decreasing in $t$ because it is the minimum of
affine residuals with masses at least one after suffix normalization. Thus as
the trial falls, each selected ratio can switch from upper to lower at most
once. After at most $k+1$ backward passes the exact minimum is reached for $k$
bins. The maximum follows by reflection.

In the sign-rescue control, the scores are $(0,-1,1)$ and the adjacent ratios
are $r_0\in[1,3]$ and $r_1\in[3/2,2]$. The unnormalized real numerator is
$r_0(r_1-1)>0$ throughout this box. Projecting to independent marginal masses
loses that constraint, allowing $m_1=3$ together with $m_2=3/2$.

Run `python3 reproduce.py --check` to replay the handoff and
`pytest -p no:cacheprovider -W error -v` for the frozen controls, input mutation,
and handoff tamper tests. The tracked entry point
`python3 reproduce.py --benchmark` compares the fast certificate to the
Cartesian endpoint oracle on the 128 frozen synthetic cases.

The audit follow-up accepts a single bin in the marginal-box control and
rejects nonfinite JSON tokens and duplicate object keys. The design and
scientific handoff are byte-identical to the tracked snapshot.

## Honest Open Limits

Ratios must be certified simultaneously on positive, ordered mass bins with
coverage of the full domain. Estimated log slopes must include reconstruction
error and any cross-window normalization uncertainty before conversion to
rational ratio bounds. A missing radial tail cannot be dropped. The existing
mass-box certificate accepts a catch-all bin when tail mass is bounded within
one common scale. No formalization was attempted. These controls provide Link
2 method credit with no phase sampling or large-N claim.
