# X18D independent audit of polarized IKKT Monte Carlo

**Recommendation: HOLD for the polarized finite-N Monte Carlo route.** The
archived protected gates reproduce at all three couplings under D11, with the
Ω = 8 result conditional on irreducible starts. The independent panel tests
start sensitivity directly. The archived A/B agreement does not by itself
establish start-independent equilibrium or a large-N trajectory.

**Core Link 2** advances from protected localization to cross-family finite-N
unprotected trace benchmarks and a measured sector-mobility constraint.
Definition-of-Done **Gate 4 stays OPEN**. The audited model is polarized,
Euclidean and at finite N. Dynamical (3+1)D emergence and the full-phase
unpolarized limit remain beyond this validation.

## Per-task verdicts

| Probe | Verdict |
|---|---|
| 1. Source conventions, gate, one loop | VERIFIED_PASS for the observable map, masses, localization targets and one-loop coefficient. MINOR correction to the order assigned to the next term. |
| 2. Independent Monte Carlo | CONFIRMED for Ω=4.2 gate and both traces at the 4% target. CONFIRMED conditionally at Ω=8. M1 remains unresolved. |
| 3. Archived data, errors and Ward checks | CONFIRMED for all three D11 checks, Ω = 8 conditional on starts. CONFIRMED for the archived trace estimates within recalculated errors. Ward residuals persist and their cause is OPEN. |
| 4. Preregistration | D01–D30 predate SU(3) production. D31 predates affected sampler B production. D32 has no effect on the gate pool. D33/D35/D38 use existing diagnostics or change the analysis retrospectively. One archived gate evaluation is visible. |
| 5. Fig. 8 | VERIFIED_PASS for plotted values to pixel accuracy. MINOR interpolation sensitivity for the Ω = 4.2 transverse trace. |
| 6. SU(4) | HOLD for immediate production. Recommend a 4-core-hour CPU pilot and a conditional 30-core-hour cap including the pilot. |
| 7. Reproducibility and hygiene | VERIFIED_PASS for the archived test/Lean replay, handoff coverage and computed D29 recommendation. |

## Certified algebra and source inputs

[Komatsu et al., arXiv:2411.18678v2](https://www.alphaxiv.org/abs/2411.18678v2)
was verified through alphaXiv and checked against the versioned PDF (SHA-256
b26c0228795b003bf7a3ffa707d9c65922eb53b45512a23ff453e7e2cda5f846).
In the source's Hermitian orthonormal basis, $\operatorname{Tr}(T_aT_b)=\delta_{ab}$,
the bosonic quadratic action has coefficients $3\Omega^2/64$ and $\Omega^2/64$.
The Hessian contributions are twice these values. Counting unordered index pairs,
the quartic action is $-\frac12\sum_{I<J}\operatorname{Tr}[X_I,X_J]^2$.
The cubic action is $i\Omega\operatorname{Tr}(X_1[X_2,X_3])$.
Equation (3.4) on 16 real Grassmann components gives the kernel
$M=-\sum_I\bar\gamma^I\otimes\operatorname{ad}_{X_I}+
i\Omega\bar\gamma^{123}\otimes 1/4$.
With $[X,Y]=i[X,Y]_{\mathbb R}$, the adjoint action contributes an explicit
$i$. This fixes the Myers and fermion-mass convention. The complex phase is
defined relative to the Pfaffian at zero. For the trace observables and W1
the $X_{10}$ reflection conjugates the Pfaffian with unit constant factor
and leaves the observables even. For W2 use the real part of the complex
phase times the complex observable.

Equation (3.9) defines $\phi=X_3-iX_{10}$. In the trace of its square
the mixed term is $-2i\operatorname{Tr}(X_3X_{10})$. A rotation by π in the
(9,10) plane reverses that term, so it averages to zero. $SO(3)\times SO(7)$
then gives $\langle\operatorname{Tr}\phi^2\rangle$ as the difference of the
two averaged block traces, divided by 3 and 7 respectively. There is no
division by rank. $U(1)$ and $SU(N)$ are distinct. The decoupled trace
mode shifts the $U(N)$ result by $-64/(3\Omega^2)$, from the normalized
identity generator's two Gaussian variances.

At the irreducible saddle $X_i=(3\Omega/8)L_i$, $\operatorname{Tr}L_3^2=N(N^2-1)/12$.
For SU(3) this gives $9\Omega^2/32$. A transverse matrix has adjoint spin
1 and 2 Hessian eigenvalues $\Omega^2[(3/8)^2j(j+1)+1/32]$, with degeneracies
3 and 5. Summing their inverses gives $(536/35)\Omega^{-2}$ per transverse
matrix. The irreducible traceless localization sector has no commuting
modulus and contributes exactly the saddle value to the protected trace.
The other saddle sectors are exponentially subleading at fixed N as
Ω grows. Thus the longitudinal one-loop coefficient must equal the
transverse one. The producer's separate $6032/945+1688/189$ sum matches by
exact arithmetic. Under the ordinary saddle expansion, $X=\Omega Y$ gives
$\Omega^4$ as the large action parameter and $\Omega^2$ as the trace scaling.
The next trace coefficient after $\Omega^{-2}$ multiplies $\Omega^{-6}$.
An inferred $\Omega^{-4}$ two-loop coefficient in 18D's discussion has the
wrong power for that expansion. The transverse mismatch at one Ω cannot
measure an asymptotic coefficient.

Weighted sums of X17D's per-sector data at commit `8cdf148` give SU(3)
targets −8.46128485904, 2.36040006537 and 17.9999999852. The two SU(4)
targets are 10.7867059753 and 45 to the quoted precision. The sector table
entry at Ω = 8 yields an SU(3) irreducible weight of about
$1-1.07\times10^{-9}$. These are numerical localization inputs supplied by
the separately audited reference. Lean here checks six rational identities,
including the saddle trace parts and the mode sum. It does not prove the
path-integral derivation or the Monte Carlo checks.

## Independent trajectories and archived gate

`sampler.py` computes $\log|\operatorname{Pf}M|=\frac12\log|\det M|$
and its force by LU/inverse contractions. It obtains the phase by an
independent skew Schur-complement elimination. The target is the original
real integration domain. Random length velocity Verlet followed by the
exact Metropolis correction gives a reversible transition with invariant
phase-quenched weight. Tests check the force, fermion antisymmetry, squared
phase, reflection and numerical reversibility. No producer sampler or
localization code is used. The shot-by-shot arrays contain traces, phase,
two Ward estimators, three Casimir eigenvalues, acceptance and $\Delta H$.
States and RNG are checkpointed. The sample cutoff discards 800
trajectories per chain. Ω = 8 entry uses the frozen sustained Casimir
marker. It is a diagnostic of the irreducible region, with no assumption
that a radial marker exactly identifies integration basins.

| Ω | Archived protected difference | Target | Standard-error residual | Archived X3 | Archived X10 |
|---:|---:|---:|---:|---:|---:|
| 2 | -8.2254 ± 0.1331 | -8.461284859 | +1.77 | 4.5951 ± 0.0394 | 12.8242 ± 0.1768 |
| 4.2 | 2.3509 ± 0.0828 | 2.360400065 | -0.11 | 4.0542 ± 0.0522 | 1.7032 ± 0.0310 |
| 8 | 17.9770 ± 0.0299 | 17.999999985 | -0.77 | 18.2139 ± 0.0289 | 0.2361 ± 0.0017 |

| Ω and independent start | Retained | X3 | X10 | Protected difference | Irreducible-region entry |
|---|---:|---:|---:|---:|---|
| 4.2, four pooled mixed starts | 44,800 | 4.0743 ± 0.0767 | 1.7222 ± 0.0477 | 2.3521 ± 0.1236 | — |
| 8, (3) | 2,200 | 18.2580 ± 0.0480 | 0.2362 ± 0.0025 | 18.0218 ± 0.0495 | 1 |
| 8, (2,1) | 23,200 | 8.2449 ± 2.6630 | 0.7682 ± 0.1417 | 7.4767 ± 2.8052 | 18412 |
| 8, near zero | 23,200 | 11.8424 ± 3.7914 | 0.5737 ± 0.1989 | 11.2686 ± 3.9907 | 12047 |

The independent panel retained 44,800 measurements at 4.2. The trace errors are 1.88% and 2.77%. The gate differs from X17D by -0.07 standard errors. The maximum difference from 18D across the gate and both traces is 0.33 combined standard errors. The Ω = 8 irreducible-start control differs from 18D by at most 0.79 combined standard errors across the same quantities. Its W2 residual is -0.17 standard errors. The archived D32 A tail with 100 samples discarded after the entry gives W1 35.931 ± 0.089 and W2 143.841 ± 0.333. Seed 36802 has a before-entry protected difference of 4.1334 ± 0.0089 and a settled after-entry value of 17.9577 ± 0.0317. Seed 36803 has a before-entry protected difference of 4.1420 ± 0.0101 and a settled after-entry value of 17.9709 ± 0.0208. The Ω = 8 full-window mean of a chain that changed regions mixes both regimes. The independent panel used 99,000 total trajectories and 0.377 local CPU core-hours. The saved series include 5 rejected nonfinite integration energies. No such trial contributed a new configuration.

The original A and B estimators agree on all 33 public comparisons under
our recalculated errors (maximum $|z_{AB}|=1.73$). The independent SU(2)
quadrature of Eq. (4.2) yields −4.48356198110 and −0.00514835481.
All four SU(2) controls agree within 1.6 standard errors. The archived
Ω = 4.2 precision of the combined estimates is about 1.29% and 1.82%.
A supplies 90.6% and 92.0% of their inverse-variance weights. B alone
has 4.21% and 6.39% errors. The archived M2 limitation is confirmed.

For the archive we calculated the ratio of total phase-weighted numerators
to total real phase. Each chain's ratio influence series supplies its
initial monotone positive autocovariance-pair estimate. We independently
formed delete-one-block ratios over 16–4096 measurements and a whole-chain
delete-one ratio. The primary standard error is the larger of the
autocorrelation and whole-chain errors. At Ω = 4.2 B's D35 errors for
$X_3$, $X_{10}$ and the gate are 0.170, 0.110 and 0.280. At 937
measurements the corresponding independent block errors are 0.113, 0.070 and
0.181. At 3750 they grow to 0.136, 0.086 and 0.222, still below the quoted
whole-chain errors. At Ω = 2 B's 3750-block gate error is 0.382, 4% above
the 0.366 whole-chain estimate, while the two trace errors remain lower.
This is mild estimator sensitivity given the small number of blocks.
D35 protects the headline B precision substantially. The Ω = 8 estimates
have only two production chains per sampler. Including between-chain
variation increases the combined gate error from 0.017 to 0.030 and
the combined transverse error from 0.0010 to 0.0017. The transverse
residual against one loop is about −1.9 standard errors with this error
estimate. The two-chain issue is separate from D35.

Independent DOP853 flow on up to 64 archived configurations per chain, using the separately derived bosonic gradient and a terminal-force event, gives the fractions below. Errors are delete-one-chain and reflect the sampling uncertainty of the subsets. At 4.2 localization gives (0.544, 0.311, 0.144), and at 2 it gives (0.024, 0.272, 0.704). Classical flow defines geometric partitions and localization organizes saddle contributions by a supersymmetric deformation. Their weights need not coincide.

| Ω and archived sampler | (3) | (1,2) | (1,1,1) | Other |
|---|---:|---:|---:|---:|
| A:2 | 0.012 ± 0.005 | 0.115 ± 0.011 | 0.874 ± 0.012 | 0.000 ± 0.000 |
| A:4.2 | 0.561 ± 0.039 | 0.276 ± 0.025 | 0.163 ± 0.024 | 0.000 ± 0.000 |
| B:2 | 0.008 ± 0.006 | 0.079 ± 0.024 | 0.913 ± 0.028 | 0.000 ± 0.000 |
| B:4.2 | 0.530 ± 0.048 | 0.311 ± 0.027 | 0.159 ± 0.026 | 0.000 ± 0.000 |

## Ward residuals

For $D=N^2-1$, $X=\Omega Y$ gives $10D$ degrees of bosonic measure
and $8D$ degrees of Pfaffian homogeneity. Therefore
$\Omega\partial_\Omega\log Z=18D-4\langle S_B\rangle$.
Differentiating the localized saddle exponent and moduli Gaussian at
fixed dimensionless moduli gives
$\partial_\Omega\log Z=(3\Omega/32)\langle\operatorname{Tr}\phi^2\rangle$.
Equating them gives W1 with coefficient $3\Omega^2/128$ and target
$18D/4=36$. Scaling only $X$ at fixed Ω yields W2,
$\langle4S_4+3S_3+2S_2+\frac12\operatorname{tr}(M^{-1}M_{\rm mass})\rangle=18D=144$.
The latter is a change-of-variables identity for the full real integral.

The archived Ω = 2 gate, W1 and W2 residuals are +1.77, −2.20 and
−1.71 standard errors. A and B W1 central values agree closely.
The Ω = 8 W2 residual is −2.87 standard errors. The linearized
gate/W1 block correlations at Ω = 2 have different signs in A and B
(+0.11 and −0.26 using block length 256), while W1/W2 are positively
correlated (0.91 and 0.87). These residuals share observations and errors.
The W2 imaginary-fermion contribution changes its Ω = 2 central estimate
by about $3\times10^{-4}$, and is negligible at Ω = 8.
Dropping phase reweighting altogether would move the Ω = 2 gate from
−8.225 to −8.112 and worsen agreement. The preserved SU(2) Gibbs Jacobian
bug changes rank-dependent factors and does not change SU(3) arithmetic.
The corrected SU(2) run and the independent model check the normalization.
The exact Metropolis corrections and agreement across sampling schemes
give no evidence for a common integrator bias. The D32 A trajectory's
settled tail and the new conditional trajectory supply additional controls.
No shared Jacobian, normalization, integrator or phase error was found.
Long-run and between-chain effects remain plausible but unestablished.

## Chronology, D01–D41

| Decisions | Ordering on the available record |
|---|---|
| D01–D21 | `d84cc26`, 12:39 EST, December 3, before the first SU(3) production launch at 13:29:23. |
| D22–D28 | `a31c127`, 13:20:06. First SU(2) validation at 13:20:57. Pilot-driven changes come before production. |
| D29–D30 | `811583e`, 13:24:40. Predate SU(3) production and the formal gate. SU(2) validation was underway. |
| D31 | `5c0a737`, 13:29:40. The first SU(3) A job had launched 17 seconds earlier. The change was rank-specific to B, and no SU(3) dynamics change. The corrected SU(2) B run launched after pass 1. The initial bad run is explicitly superseded. |
| D32–D33 | `870e441`, 13:55:21, after the four original sector-start diagnostic launches and their exits. D32 precedes the 20:17:46 and 20:29:56 extension launches. D33 is post hoc by its own text. |
| D34 | `e635663`, 16:31:41, after first-pass partial precision and cost were available, before extension draws. |
| D35–D37 | `b6b70de`, 20:15:50, after pass 1 completed at 20:14:22. D35 changes the error rule on existing data, prior to the visible formal gate. D36 changes scheduling. D37 uses first-pass diagnostics to assign subsequent work. |
| D38 | `ec4bcfa`, 20:39:17, after the long A extension exit at 20:29:56. Segmentation conditions were motivated by the observed transition. |
| D39 | `68eb81b`, 22:19:20, runner re-encoding recovery on completed output. Decisions and log explicitly retain the existing data. |
| D40 | `49ca9af`, December 4 01:15:31, uses existing pass-3 Ω = 4.2 precision to set pass 4. Pass-3 B at 2 had just started and was handled by its previous allocation. |
| D41 | `4f9bb59`, December 4 03:30:06, after the last output at 03:29:22. Announces the stop. |

The first durable gate output is `6d56f129`, 04:26:50 EST December 4.
Its log contains one three-row check, and the previous extension log
contains no gate-values record. The exact number of private evaluations is
unverifiable from artifacts. ZIP timestamps are normalized to 1980 or
re-encoding metadata and archive mtimes reflect Git snapshots. The
provenance JSON supplies object hashes and the actual run launch timestamps.

D32 added two records with role `sector_start`. D26's production filter
excludes both. In the A record the same protected-difference regime change
is independently visible at sample 7,297 (one-based sustained $X_3>10$)
and the non-irreducible-start B record never enters that trace band. The
D32 and D38 analyses change the exploratory sector narrative, and have zero
weight in the gate and both production trace estimates. The preserved
runner ledger is 12.035 core-hours including pilots. The 50 manifest
records account for 11.599 core-hours. The superseded SU(2) attempt adds
0.029 core-hours to those archived costs. D29 computes
its recommendation in `build_handoff.py` from gate, sampler agreement,
SU(2) validity and the two precision checks. The gate verdicts are derived
numerically in the producer's analysis.

## Literature comparison

AlphaXiv and the original PDF confirm [Najafian, Van Raamsdonk and Vilar
López, arXiv:2611.03807v1](https://www.alphaxiv.org/abs/2611.03807).
Section 10 compares SU(3) unprotected traces and their protected
difference. Fig. 8 is PDF page 56, printed page 54. Its axis is
$\Omega=(8/3)\omega$. It has plotted points at Ω = 2, 4 and 5,
and the domain shown ends near Ω = 6.

Independent extraction from the native 1015×1058 raster gives (4.631,
13.359) at Ω = 2, (3.541, 1.902) at 4 and (7.277, 0.650) at 5.
Those six agree with the producer's raster values within 0.8%.
The archived log-y interpolation at 4.2 can be replicated at approximately
(4.089, 1.534). Interpolating in log-x and log-y gives (4.145, 1.504).
Linear interpolation in both coordinates gives (4.288, 1.651).
The pixel band (±3 rows, about 4.3%) estimates extraction uncertainty.
It neither measures the source's Monte Carlo error nor includes variation
between these interpolants. The transverse literature comparison at
4.2 remains indicative. This source has no point at Ω = 8.
The same paper already reports SU(4) Monte Carlo in Fig. 9. The proposed
pilot would independently test its rank and sampling controls.

## SU(4) design and budget

An independent timing at identical 18-step trajectories gives an N=4/N=3 CPU ratio of 3.05. The skew Pfaffian kernel ratio is 5.21. 18D quotes 3.3× and 4.6× from 30 HMC trajectories and 10 Gibbs sweeps per rank. Their timings are plausible but implementation-dependent. Our kernel timing does not replicate the Gibbs sweep or integration-step retuning. The single-rank linear-algebra workload rises from 128×128 to 240×240. Its leading cubic-factor arithmetic ratio is about 6.6. Memory traffic, BLAS efficiency and gauge/force overhead change the measured ratio. Neither measures cost per effectively independent draw.

Recommend HOLD on immediate SU(4) production and a separately authorized
CPU pilot of at most **4 core-hours** if the orchestrator proceeds.
The remaining 26 core-hours would be contingent on the pilot passing
its mobility and precision-throughput screen, for a **30 core-hour** cap.
A GPU pre-flight lacks a demonstrated bottleneck it would address at this rank.
The 25–30 core-hour estimate from 18D did not measure the cost of additional
replicas, sufficient swaps and round trips, and must not be read as a
guarantee of obtaining both targets.

Use two independent ladders with frozen different distributions of
classical starting partitions, including $(4)$, $(3,1)$, $(2,2)$,
$(2,1,1)$, and $(1,1,1,1)$. Start ladder design at Ω near 4.2, 4.5, 4.8,
5.2, 5.7, 6.3, 7.0 and 8.0. Adapt placements only in the pilot by observed
neighbor log-weight overlap, and add a lower mixing anchor only if 4.2
fails to mix. Swap using the four exact phase-quenched action evaluations
at the two adjacent Ω slots before and after exchanging configurations.
Freeze ladder, step sizes and stopping rules for measurements. Reweight
within each Ω slot. One ladder may use exact-modulus HMC and the other
an independently implemented block-Metropolis kernel. Spend the first
4 core-hours on exact-kernel checks, warm-up and overlap measurements.
Require pilot neighbor swap acceptance above 0.15 on every edge, repeated
full round trips (at least four per ensemble for a feasibility signal),
independent histories of actual basin changes at the mobile end and
arrival of walkers seeded outside the irreducible basin at the high end.
Acceptance without actual sector changes earns no pilot pass.
For the contingent production phase require agreement across ladders
and start classes, phase average and multichain ESS per observable,
jackknives over independent ladders or blocks spanning multiple trips,
and simultaneous two-sided SU(4) controls with the X17D targets. A starting
rule is |z| ≤ 2.24 per target for an approximately 5% family error under the
normal approximation. The proposed target precision is at most 4% on both unprotected traces with
stable estimates as blocks lengthen. Log and halt at the cap with OPEN
if the pilot or measurable precision cannot support those targets.

## Reproduction and provenance

Run `python3 reanalysis.py`, `python3 basins.py`, `python3 provenance.py`, and
`python3 verdict.py` from this folder in the repository. Run
`zsh panel.sh <fresh-directory> <chain slots>` to regenerate fixed-size
chunks for slots 81, 82, 83, 421, 422, 423 and 424, repeating each slot
until its recorded trajectory count. Compare the numeric-row hashes
on the tested Python 3.13.7, NumPy 2.3.3 (Accelerate), SciPy 1.16.2 stack. The replay of the 3,000-trajectory irreducible control agrees
bit-for-bit on its numeric-row digest. Full NPZ hashes also reflect
run timing and lossless compression choices. `producer_checks.py` runs the
original tests on a disposable Git archive. `digitize.py` takes a native
image extracted from page 56 by `pdfimages -f 56 -l 56 -png`. The Fig. 8
PDF hash is in `figure8.json`. No PDFs or original raster images are
included. The producer's folder occupies 76,765,804 bytes. A future PR
should ship the manifest, per-chain hashes, resumption seeds, toolchain
and regeneration commands plus stable artifact references, leaving the
full auditable archive available at its present immutable reference.

`findings.tsv` grades every archived finding and the new probes.
`wave24_handoff.json` computes the verdict from those rows. Its tests
alter every serialized leaf and include both a grade-triggered route flip
and reachable synthetic PASS and KILL inputs. The more stringent audit
rule requires start-independence, which D29 leaves outside its criteria.
Only one sampling job ran at a time. The 4.5-second deterministic archived
test replay overlapped the sampling session.

## Honest Open Limits

The Ω = 8 fixed-coupling runs distinguish starts. They provide no stationary estimate of the very small non-irreducible weight and no repeated exchange between all relevant basins. The independent result at Ω = 2 is a reanalysis of archived data. The Ω = 4.2 literature interpolation has no controlled curvature error.

The archival one-time gate claim is corroborated by the durable record
only. Neither the Ward residuals nor a negative finite-grid comparison
identify a systematic uniquely. No two-loop coefficient, asymptotic
phase-scaling law, unpolarized or Lorentzian limit, or large-N emergent
geometry is established. There was zero remote spend. All work is on
the local audit branch.
