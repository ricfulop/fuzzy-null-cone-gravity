# Exact phase-moment bounds for a density-of-states preflight

**VERIFIED_PASS.** A rational interval calculation certifies the sign of the real
first phase moment whenever every admissible combination of bin masses and
conditional phase means gives the same strict sign. The four synthetic controls
include a case where accounting for omitted mass removes a positive certificate.

| Task | Verdict | Evidence |
|---|---|---|
| Compute the sharp interval over independent bounds | VERIFIED_PASS | Exact threshold argument and 128 comparisons with Cartesian endpoint enumeration, using up to six bins |
| Distinguish a robust sign from cancellation | VERIFIED_PASS | Four frozen rational controls |
| Use a density-of-states estimate from massless IKKT | OPEN | Awaiting audited simultaneous bin bounds and a tail budget |
| Measure large-N 4D emergence | OPEN | Requires conditioned observables, scaling, and independent physical checks |

## Conditional certificate

Let $m_i$ be a bin's mass under the phase-quenched measure, on a common
unnormalized scale, and let $c_i$ be its conditional expectation of
$\operatorname{Re}(\mathrm{Pf}/|\mathrm{Pf}|)$. Assume simultaneous bounds
$\ell_i \le m_i \le u_i$ and $a_i \le c_i \le b_i$ with $-1\le a_i\le b_i\le 1$,
$\ell_i\ge0$, and $\sum_i\ell_i>0$. A zero-mass bin contributes zero, so its
conditional value can be arbitrary. With the full measure accounted for, the
real phase mean is $R=\sum_i m_i c_i/\sum_i m_i$.

For the lower endpoint, set $c_i=a_i$ since all masses are nonnegative. At a
minimizing ratio $r$, $\sum_i m_i(a_i-r)$ has minimum zero on the mass box. If
$a_i<r$, choose $m_i=u_i$. If $a_i>r$, choose $m_i=\ell_i$. Ties have zero
coefficient and can all take the lower endpoint. Thus some minimizing assignment
sets exactly a sorted prefix to upper mass and the rest to lower mass. Evaluate
the $k+1$ prefixes by updating the numerator and denominator after each sorted
bin. The upper endpoint is the negative of the minimum for scores $-b_i$.
This requires $O(k\log k)$ comparisons and $O(k)$ rational accumulator updates
per endpoint. The proof is analytic and the implementation uses exact fractions.

If the input enclosures hold jointly with probability at least $1-\alpha$, the
output interval has at least that coverage under the same assumptions. A solver
can partition by phase and use conservative bounds on the cosine over each bin,
or partition directly in the real phase projection with rational bin edges.
Bound omitted mass in a separate row with lower mass zero and cosine interval
$[-1,1]$. Its upper mass bound must share the same scale as the included rows.

## Exact controls

| Control | Lower | Upper | Verdict |
|---|---:|---:|---|
| Robust positive | $2/13$ | $19/24$ | POSITIVE |
| Reflected negative | $-19/24$ | $-2/13$ | NEGATIVE |
| Near cancellation | $-1/2001$ | $1/667$ | UNRESOLVED |
| Positive control plus up to two units of omitted mass | $0$ | $23/28$ | UNRESOLVED |

The two-unit omitted-mass bound exactly saturates the positive control's
worst-case unnormalized real numerator, which is $2$ before the omitted row.
Any strict upper bound below two units leaves that control positive, including
when omitted mass has adversarial phase. The units refer to the synthetic input's
common mass scale.

## Reproduction and handoff

Run from this folder:

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=2
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 reproduce.py --check
pytest -p no:cacheprovider -W error -v
```

`python3 reproduce.py --input bins.json` accepts a JSON array of rows
`[mass_lower, mass_upper, cosine_lower, cosine_upper]`. Encode exact values as
integers or rational strings such as `"2/13"`. The committed `handoff.json`
replays the frozen controls and records the hash of `design_gate.json`. The
test suite independently enumerates endpoints, mutates an input to make the
positive assertion fail, and checks tampering of every serialized headline
field. No simulation or formalization was run.

The audit follow-up pins the original design digest in the tests and scans
artifact bytes for C0 and DEL control characters. Those checks explicitly
exercise a semantically identical edit to the frozen JSON and four control
byte injections. The original audited design and scientific handoff reproduce
byte for byte on this branch.

## Honest Open Limits

The optimization is sharp for the rectangular uncertainty set. Normalization
or covariance constraints may tighten it. The certificate does not estimate
the bin bounds, establish mixing, or turn marginal confidence intervals into a
simultaneous band. Radial truncation, bin normalization, fit error, roundoff in
the producer, and the global Pfaffian phase convention remain inputs for an
audited IKKT use. A real-part interval certifies a real-part sign and, when it
excludes zero, bounds the complex magnitude from below. Interpreting it as an
interval for the complex mean requires a separate reflection argument. The
phase interval also does not bound the numerator of a reweighted quadrupole
without joint observable and phase information. This supplies Link 2 method
credit only, with no physics samples, GPU readiness claim, or remote spend.
