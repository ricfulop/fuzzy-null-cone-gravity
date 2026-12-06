# Minimum conditional sample count for a synthetic phase sign test

**VERIFIED_PASS (analytic).** Two densities with opposite real phase means can
be hard to distinguish when queries are restricted to narrow cosine windows,
even if draws are independent and a query can use a tilt chosen from its past.

| Task | Verdict | Evidence |
|---|---|---|
| Per-query information bound | VERIFIED_PASS | Likelihood-ratio envelope with a two-point extremizer |
| Exact calibration | OPEN | Frozen benchmark of 512 finite mixtures and 20 equality cases |
| Physical IKKT limitation | OPEN | Requires an admissible indistinguishable pair in a physical class |

## Two alternatives and permitted observations

The synthetic densities on the phase circle are
$p_\pm(\theta)=(1\pm 2\epsilon\cos\theta)/(2\pi)$ with
$0<\epsilon<1/2$. Their real first phase moments are $\pm\epsilon$. At a fixed
transcript history, a query chooses any common nonnegative weight function
supported in a cosine interval of width at most $w$ and receives one
independent conditional draw. The transcript includes the sample and the
query, but no query normalization, acceptance statistics, or samples outside
the chosen support.

With $x=\cos\theta$, let $L(x)=(1+2\epsilon x)/(1-2\epsilon x)$. For the two
conditional distributions $P_+,P_-$, the likelihood ratio is
$L/\mathbb E_- L$. If $m\le L\le M$ on the query, then
$\chi^2(P_+\Vert P_-)=\operatorname{Var}_-(L)/(\mathbb E_- L)^2$.
The inequality $(L-m)(L-M)\le0$ bounds this by
$(M-m)^2/(4mM)$ after maximizing over the mean in $[m,M]$. The optimizing
two-point distribution gives $L=m$ probability $M/(m+M)$. The derivative of
$\log L$ is even and increases in $|x|$. Its integral over a fixed-length
interval is largest at an endpoint of $[-1,1]$. Thus the largest $M/m$ can
be evaluated using $x=1-w,1$. The two-point controls attain the algebraic
bound. For densities with finite query weights, concentrating mass near the
endpoints approaches it.

Let $C(\epsilon,w)$ be this uniform upper bound. Since
$D_{\rm KL}\le\log(1+\chi^2)\le \chi^2$, the KL chain rule bounds the divergence
of transcripts from $n$ adaptive queries by $n C$. Two errors at most $\alpha$
require total variation at least $1-2\alpha$. Pinsker's inequality therefore
gives the necessary condition
$n\ge \lceil 2(1-2\alpha)^2/C(\epsilon,w)\rceil$. At small $\epsilon$,
$C\sim 4\epsilon^2 w^2$. This quantifies the effect of narrowing a cosine window
when the sampler has to learn the first harmonic from these draws alone.

## Reproduction

`python3 reproduce.py --check` verifies the frozen exact output.
`python3 reproduce.py --benchmark` checks the 512 mixtures and 20 extremizers.
The JSON handoff records the rational information cap and integer draw floor
for four phase magnitudes and five maximum cosine widths.

The audit follow-up requires rational numeric inputs, checks mixture
normalization, and rejects nonfinite JSON tokens and duplicate object keys.
The design and scientific handoff are byte-identical to the tracked snapshot.

## Honest Open Limits

The lower bound concerns guaranteed sign discrimination for a fixed draw
budget, with both alternatives admissible and both error probabilities
bounded. It does not bound the number of Pfaffian evaluations, constrained
Markov-chain mixing, or the sample size for any specified IKKT model.
Additional observations such as a noisy absolute normalization, rejection
counts, non-phase observables, or analytic relations between windows could
invalidate this observation model. The constant is a necessary lower bound
from Pinsker. The per-query bound is sharp for the larger conditional
mixture class and the derivation is analytic. No Lean formalization was run.
