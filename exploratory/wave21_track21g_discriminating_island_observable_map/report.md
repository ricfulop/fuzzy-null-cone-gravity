# Wave 21G | A contact-sensitive complete-spin graviton moment

**PARTIAL. Recommend HOLD for Link 1 / Gate 3. C5 NOT-READY. Modal NOT NEEDED.**

A smooth cf3 reference moment retains the bare $g_0$ coefficient and admits
a summable all-spin tail under the $x^{-3}$ cap. Exact support and density
certificates extend to continuum mass in this one-moment projection.
The projection admits T6, all three nearby sign controls and the origin.
It rejects two far-out stress points. This moves Link 1 on method and leaves
the physical discrimination and joint-island gates open. Link 3 receives a
C5 input and acceptance contract. Link 4 receives a scale and sensitivity
map, with no high-gap experimental falsifier identified.

## Task verdicts

| Task | Verdict | Evidence |
|---|---|---|
| 0 Design | PARTIAL | Frozen before evaluation in cca9bd4. Synthetic retains/cancels systems return PASS/STOP. Three nearby tree controls frozen, with their one-loop physical eligibility open. |
| 1 Diagnosis | VERIFIED_PASS | Class V loses every bare contact. The replacement restores $g_0$ pairing 1 at tree level and 0.99408 after nominal cut dressing. |
| 2 Separators | PARTIAL | Exact projected inside and outside certificates. Nominal binned positive ray bracket [19,675, 433,576]. Zero of three nearby controls excluded. |
| 3 Continuum, helicities, scheme | PARTIAL | All $x\in[1,\infty)$ enclosed for this projected moment. Other helicities and the finite scheme term remain open. |
| 4 Precision | NOT NEEDED | Rational and Arb results decide each nearby projected membership. |
| 5 Observables and C5 | MAP COMPLETE / NOT-READY | Independent amplitudes and reach. C5 requires joint, spectrum-matched membership. |
| 6 Recommendation | HOLD | The current result is limited to a rank-one projection of the MHV equations. |

## Findings

| ID | Severity | Finding |
|---|---|---|
| F1 | VERIFIED_PASS | Exact algebra identifies the reference/contact cancellation in class V. |
| F2 | VERIFIED_PASS | The smooth reference proves a $k=1$ all-spin tail while retaining the bare contact. |
| F3 | VERIFIED_PASS | Rational support inequalities and explicit T6 witnesses extend to continuum mass. |
| F4 | MAJOR | All three nearby controls have exact projected witnesses. Their finite-transfer one-loop physical exclusion is unestablished. |
| F5 | MINOR | The unvalidated numerical support estimate improves resolution only as a guide. |
| F6 | OPEN | A common spectral density for all needed moment, helicity and matter rows has not been certified. |
| F7 | MAJOR | Finite matching and the complete uncertainty budget are open. C5 stays NOT-READY. |
| F8 | VERIFIED_PASS | The independent scale and sensitivity map finds no high-string- or Planck-gap probe of these coefficients. |
| F9 | OPEN | A derived Link 4 falsifier remains to be identified. |

Tally is CRITICAL 0, MAJOR 2, MINOR 1, VERIFIED_PASS 4, OPEN 2.

## Task 0 | Frozen model and controls

The design freezes the S3-Beta22 rank-one successor, two signs of the
same functional, plus pinned class V for diagnosis. It uses the T6 light
multiplet with 70 real scalars, 56 Weyl fermions, 28 vectors, 8 gravitinos
and the graviton, $\lambda=G_N M_{\rm gap}^2=1/800$, $E=p_{\rm min}=1/100$,
and the $x^{-3}$ cap in $x=m^2/M_{\rm gap}^2$. The 16C comparison uses
its own SM light content and $\lambda=0.02173661619638152$. Attack 1 is a
separate tree row system. The 4× binned grid has 82 nodes and the 8× one
has 163, including their geometric extensions from 4,000 to
approximately 62,710.178. The exact binary nodes and widths are in
[island.json](island.json). The independently bounded continuum mass split
is at exactly 62,710.

The normalized reference integration is over $q\in[a,1/4]$, with baseline
$a=4E^2$. Its scan varies $a/E^2=2,4,8,16$. The original fixed-$q_0$
scan and this lower-endpoint scan probe different choices of the infrared
prescription. Every reference transfer in this run satisfies $q\ge2E^2$.
The $\lambda$ scan is at fixed light spectrum and has values from $1/1600$
to $1/100$. The proof bound applies for every nominal spin split $j_0$,
including 500, 1,000 and 3,000. No split changes the projected continuum
row functions or constraints.

Tree Einstein gives no contribution to cf3 or cf5 even at finite
transfer. For cf3 the residues of $-1/[q s^2(q-s)]$ at $0,q$ are
$-1/q^3,+1/q^3$. For cf5 they are $-1/q^5,+1/q^5$. This computes the
tree Einstein pole allowance in these subtracted moments. Under the
additional weak-tree forward massive-dispersion hypotheses in
[controls.json](controls.json), the leading forward massive moments have
nonnegative kernels at $q=0$, giving $g_0\ge0$ and $2g_2\ge0$. The
three nearby controls violate these signs by $309/8192$, $1/8$ and
$17/8192$, respectively. The origin has no such sign violation.
The capped finite-$q$ spectrum has a different range. Its exact negative
inner reach is already −652.225 in the nominal continuum moment and its
absolute support is at most 16,205.148. Before loop dressing, the same
capped spectral range applies. This is a computed finite-transfer
allowance for the one-row relaxation. The nominal one-loop shift in the
source is about +0.059375, before any vacuum-specific matching. None of
the three sign controls has an established physical one-loop violation
in this finite-transfer prescription. The scaled T6 points are scale
stress tests. No candidates were added after the freeze.

## Task 1 | Why class V gives a broad screen

For a crossing-symmetric analytic contact $P$, the 16C tree residue
columns in b2 and b3 obey
$$b_2(P)-q^2b_3(P)=q^2[P(q,-q)-P(0,-q)]=0.$$
In $f_2$ the analytic contour vanishes, and the mixed family carries
no bare MHV contact. With $\Pi_{b3}=-q^2\Pi_{b2}$ and zero cf3/cf5
components, class V pairs to zero with every bare MHV contact. The heavy
reference contribution to each helicity family has common factor
$q^3\Pi_{b2}+q\Pi_{b3}$ and cancels too. The endpoint zero orders control
integration by parts. The contact cancellation comes from the row identity.

1. **Reference avoidance.** This is the structural source of the loss of
   sensitivity. The new $g_0$ entry is $1$ at tree level and about
   $0.99408$ with nominal dressing. X17C's certified excluded endpoint,
   $2.56216\times10^7$ on its ray, is about 59 times larger than the new
   continuum certified excluded endpoint of 431,798. These figures
   compare upper certificates in different tests. They do not establish
   the ratio of the actual boundaries.
2. **Coupling.** At fixed light content, capped support scales as
   $1/\lambda$. A slope supplied entirely by cut dressing scales as
   $\lambda$. Its support-limited contribution to the exit thus scales as
   $1/\lambda^2$, with additional source terms. The ratio of the 16C and
   T6 benchmark couplings is 17.39, giving a factor of about 302 in
   that isolated term. The new N=8 projected continuum upper endpoint
   moves from 860,987 at $\lambda=1/1600$ through 431,798 at $1/800$
   to 56,355 at $1/100$. The restored bare contact makes the low-coupling
   variation closer to inverse-linear.
3. **Finite transfer and IR.** The signed spectrum contributes
   substantial support despite vanishing tree Einstein residues. For the
   frozen $a/E^2$ scan the nominal continuum upper endpoint ranges from
   431,168 to 435,616, about 1.03% over the scan. A comparison to a
   different light subtraction or forward regulator needs matching.
4. **Mass discretization.** The binned 4× and 8× upper endpoints
   differ by 0.273% at nominal parameters. The continuum upper certificate
   is 0.410% below the 4× certificate. X17C's 85,954 lower witness is
   for its pinned model.
5. **Missing helicities.** Their impact on the ray is unresolved.
   Restoring discarded MHV and mixed rows as well as cross-channel
   constraints sharing one density can only tighten feasibility in the
   corresponding matched model.

## Tasks 2–3 | Certificate and stability

[The separator proof](separators/smooth_cf3.md) gives the explicit norm,
telescoping, sign-support reconstruction and $x^{-4}dx$ support
envelope resulting from the $x^{-3}$ cap. The mass loss beyond
$X=62710$ is at most $8.0\times10^{-8}$ in nominal projected moment units,
including upward rounding. This is a bound for the new family.

The pure GR hard terms cancel the N=8 hard matter combination at the
level of the respective coefficients of the log square plus $\pi^2$,
the log, and the rational part. [The symbolic check](n8_identity.py)
verifies this identity. [The validated integral](one_loop.py) encloses the
resulting cf3 source and dressed contacts by nested Arb/Acb integration in
normalized transfer and rational upper-contour angle. It rotates the two
logarithm arguments to continue them from their proper half-planes.
An independent 16C arc quadrature retains the unreduced hard terms and
agrees within $10^{-6}$ before multiplication by $\lambda$. The
nominal source and $g_0$ column are about $0.059374695$ and $0.994081854$.
Certificates use rational interval endpoints.

| Nominal model | Feasible interval in projected moment, rounded | Exact positive T6 ray bracket | Upper for either sign |
|---|---:|---:|---:|
| Binned 4× | [−687.597, 738.453] | [19,675, 433,576] | 16,271.891 |
| Binned 8× | [−679.971, 731.516] | [19,490, 432,392] | 16,227.450 |
| Continuum | [−652.225, 702.018] | [18,704, 431,798] | 16,205.148 |

The finite-spin, 96-node numerical quadrature in the 4× model estimates
a positive exit near 135,771. It uses $J\le\lceil64\sqrt{x}\rceil$ and
has open quadrature and tail errors. There is no measured contraction
ratio relative to the true X17C boundary.

The rational certificate for $+10^6$ T6 uses positive orientation.
The nominal continuum target lower endpoint exceeds its support upper
endpoint by over 21,324.38 moment units. For $-10^6$ T6, negative
orientation gives over 21,324.26. Both remain outside on all 60
combinations of mass model, coupling and IR lower endpoint. Across
that scan, the smaller of the margins is over 4,811.63. A shift in
the paired source plus matched contacts of absolute size below the
relevant rational margin preserves the certificate. The actual
matching-error bound is open.

At the nominal T6 point $J=0$ alone gives an exact symbolic witness with
rational guards. For continuum mass its constant equal-helicity density
on $[1,33/32]$ is $33\,b(\mathrm{T6})$, about 3.198, against a uniform
cap greater than 464. The single-ray binned weights are $b(\mathrm{T6})$.
Here $b$ is the exact contour functional. The guard proves this
formula satisfies the cap for every target in its rational enclosure.

To close the joint island, specify dispersive moment kernels for
$\mathcal A_{++++}$ and $\mathcal A_{-+++}$ after stripping their
helicity factors. Include the local all-plus $R^4$ contact $f_0$,
one- and two-insertion factorization of the cubic $a_3$ coupling where
applicable, and the finite light cuts, rational terms and cut-dressed
contacts in both amplitudes. Complete each crossed partial-wave matrix
on signed helicity-pair states with the resulting off-diagonal
entries. Apply crossing, Wigner bounds and $0\preceq W\preceq cI$
jointly to the same spectral measure with the existing MHV rows.
The statement $a_3=0$ applies only on the unbroken SUSY slice.

Every vacuum comparison requires a finite keyhole-to-finite-transfer
shift $\Delta g_{\rm scheme}$ and an error term from omitted analytic
orders. In this projected equation the matching uncertainty enters as
$C(\lambda)\cdot\Delta g_{\rm scheme}$ plus the source correction
and higher local terms. A cusp-log scale change does not determine
that finite subtraction. The dyadic T6 point is a benchmark in the
specified test. Pinned sources and hashes are in
[vendor/MANIFEST.tsv](vendor/MANIFEST.tsv).

## Tasks 4–6 | Handoff

Task 4 is NOT NEEDED. The analytic replay took 44 seconds wall time and
about 43.5 CPU seconds. The blocker is joint physics and finite
matching. [The observable map](observable_map.md) is analytic and
independent of membership. [C5](c5_interface.json) requires a vacuum's
common-frame gap, light spectrum and interactions, matched coefficients
including matter, the finite scheme conversion and a joint error set.
Its acceptance object is a jointly constrained continuum island.
The next positive step is jointly imposing smooth reference and null
moments and proving physical-scale separation against a control with
quantified scheme and higher-order allowance.

Literature IDs were verified through alphaXiv. The higher-dimensional
smearing and partial-wave papers provide context. The 4D sources give
comparisons for the infrared prescription and massive-cut amplitude
conventions. The genus-one reference concerns the benchmark provenance.
[Sharp boundaries](https://www.alphaxiv.org/abs/2102.08951)
[Graviton causality in 4D](https://www.alphaxiv.org/abs/2201.06602)
[Higher-dimensional companion](https://www.alphaxiv.org/abs/2205.01495)
[Four-graviton EFT islands](https://www.alphaxiv.org/abs/2103.12728)
[Genus-one type II](https://www.alphaxiv.org/abs/1502.06698)

Lean checks rational telescoping, first-cell and aggregate support
arithmetic from the Arb inputs, the positive stress-control Farkas
inequality, and both synthetic reachability cases. Wigner completeness,
the analytic moment hypotheses and Arb enclosures are outside the Lean
proof. Four live mutations break compilation.

~~~sh
source config.sh
uv run --isolated --no-project --with python-flint --with numpy --with scipy --with sympy --with pytest python reproduce.py
python3 observable.py
python3 lean_check.py
uv run --isolated --no-project --with python-flint --with numpy --with scipy python reproduce.py --handoff
uv run --isolated --no-project --with python-flint --with numpy --with scipy --with sympy --with pytest pytest -p no:cacheprovider -W error -v
~~~

## Honest Open Limits

- Rank-one MHV moment only. All three nearby controls survive in this
  relaxation. The origin and large-but-less-extreme inputs can also
  survive. No simultaneous solution for discarded rows is certified.
- Capped density is a unitarity relaxation. Known source and contacts
  are one-loop and truncated. Higher local orders and the fully matched
  physical meaning of the finite IR prescription remain unresolved.
- General $a_3,f_0$, coupled matter rows, compact vacuum matching, the
  finite scheme conversion and whole-band real-part linkage are open.
- No waveform likelihood for the high-derivative island coefficients
  was derived. None of the screened probes reaches a high string or
  Planck gap for the benchmark power counting.
