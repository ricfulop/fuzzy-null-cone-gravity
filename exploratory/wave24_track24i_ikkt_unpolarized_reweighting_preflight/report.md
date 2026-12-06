# Wave 24 Track 24I · Full-phase reweighting of massless Euclidean IKKT

**REWEIGHT-GO.** A GO is a recommendation to consider the next frozen CPU pilot. Core Link 2 remains PARTIAL and Definition-of-Done Gate 4 remains OPEN.
The next eligible Link 2 computation is **SU(5) local readiness pilot**, capped at **2 local CPU core-hours**, under separate authorization.

| Core link | Status in this track | Evidence and blocker |
|---|---|---|
| 1 | Unassessed | Outside this preflight. |
| 2 | PARTIAL | Direct massless phase-quenched evidence with the full Pfaffian restored. The grade table reports the achieved scope. |
| 3 | Unassessed | Outside this preflight. |
| 4 | Unassessed | No derived experimental prediction. |
| Bonus | Unassessed | No inference about either paper's regulator. |

## Task grades

| Task | Grade | Evidence |
|---|---|---|
| 0. Freeze | PASS | Committed at `1915194b37e28138fa8b65293c31a72b4fb8b1d3` before any massless numerical work. |
| 1. Stored polarized shape | PASS | Shape distributions at the archived high slot. |
| 2. Massless kernel | PASS | Dense independent force, Pfaffian and path checks. |
| 3. SU(2)/SU(3) calibration | PASS | Small-N Ward and phase controls, plus the projection. |
| 4. SU(4) two-start preflight | PASS | Phase, overlap in sampled radius, Ward, blocking and cutoff sensitivity. |
| 5. Recommendation | REWEIGHT-GO | Computed from the frozen reducer. See [follow-up designs](next_step.md). |

## Frozen conventions and admissibility

The real bosonic coordinates span the traceless Hermitian matrices in a trace-orthonormal basis. The compact SU(N) orbit volume cancels. The quartic normalization is $S_B=-\frac14\sum_{I,J}\operatorname{Tr}[X_I,X_J]^2$. The Euclidean Weyl matrix has spin-first order and $\bar\gamma^{10}=i\mathbf1$. Its Pfaffian uses the finite irreducible spin configuration as unit reference. The kinetic metric is unit Cartesian and the HMC action is $S_B-\log|\operatorname{Pf}M|$. Every eighth sweep refreshes the radius conditionally at fixed angle. The recorded Ward statistic is measured before that refresh. [Komatsu et al., Eq. (3.4) and Appendix A](https://www.alphaxiv.org/abs/2411.18678)

**Certified algebra.** For $d=N^2-1$, the bosonic measure scales as $t^{10d}$ and the degree-$8d$ Pfaffian as $t^{8d}$. Rescaling by $t=\beta^{-1/4}$ gives $Z(\beta)=\beta^{-18d/4}Z(1)$ for the phase-quenched and full weights. With nonzero normalization the Ward targets for $4\langle S_B\rangle$ are 54, 144 and 270. The conditional radial law follows from the same radial change of variables, with $S_B$ Gamma-distributed with shape $18d/4$ at fixed angle. This tests normalization and implementation at the sampled precision. Radius traversals and cutoff sensitivity address different failure modes.

For each of SU(2), SU(3) and SU(4), the absolute-integrability estimate allows growth degree $k<14$. The radius grows with degree 1 and squared radius and ordered inertia eigenvalues with degree 2. The latter have finite second moment by degree 4. Ward grows at degree 4 with a degree-8 second moment. The gaps, normalized commutator ratio and empirical tail/CDF indicators are bounded. All measured quantities therefore admit finite expectations and finite second moments in the phase-quenched measure, and in absolute value with the full measure. The one-matrix density tail prediction $|\lambda|^{-15}$ is about one matrix eigenvalue, separate from the observed inertia and radial histograms. [Austing–Wheater §4](https://www.alphaxiv.org/abs/hep-th/0103159), [Krauth–Staudacher Eqs. (7), (12)](https://www.alphaxiv.org/abs/hep-th/9902113)

$T=xx^\top/N$ implies $\operatorname{rank} T\le\min(10,N^2-1)$. The rank ceilings are 3, 8 and 10. In particular the SU(2) fourth gap is structurally zero. The ordered eigenvalue distributions of radius-matched isotropic finite-color Gaussian matrices already contain gaps. A finite-N ordered spectrum cannot prove spontaneous symmetry breaking.

## Numerical evidence

All uncertainty estimates use blocked jackknife standard errors. The verdict uses the smaller complex-phase SNR from nominal and doubled blocks, with $B\ge\max(50,20\tau_{\mathrm{int}})$ and the common complete doubled-block prefix. The reweighted columns use reflection-improved real ratios. The saved JSON includes complex ratios with uncertainty and denominators for diagnosis. An exact constant unit phase is recorded with zero SE and no finite SNR.

| Chain | Post-burn rows | B | 2B blocks | HMC acceptance | Average phase ± complex SE | SNR | pq Ward | Reweighted Ward |
|---|---:|---:|---:|---:|---|---:|---|---|
| SU(2) | 12,400 | 50 | 124 | 0.947 | 1.000000 -0.000000i ± 0.000000 | ∞ (positive phase) | 54.036 ± 0.151 | 54.036 ± 0.151 |
| SU(3) | 17,400 | 653 | 13 | 0.780 | 0.697844 -0.000000i ± 0.039972 | 17.46 | 144.221 ± 0.303 | 144.101 ± 0.390 |
| SU(4), spread | 23,400 | 117 | 100 | 0.784 | 0.542229 +0.001961i ± 0.016522 | 32.40 | 270.232 ± 0.299 | 269.750 ± 0.525 |
| SU(4), near commuting | 23,400 | 109 | 107 | 0.778 | 0.535480 -0.000994i ± 0.017186 | 31.16 | 270.534 ± 0.312 | 270.977 ± 0.517 |

The nine fixed matrices gave maximum relative force residual **1.38e-14**, log-modulus residual **8.53e-14**, unit-phase residual **1.57e-15**, and reversal residual **4.11e-16**. The largest sampled fixed-path increment was **0.00943 rad**. Dropping the tenth gamma term is detected at every N. The direct Householder and skew Schur routes agree on branch increments and unit phases. The finite paths were sampled at 32 substeps per drift; this is numerical continuity checking.

CPU per fixed-geometry reference sweep (11 force steps, one phase evaluation, excluding HMC path monitoring) was 0.002452 s at SU(2), 0.009191 s at SU(3), 0.04492 s at SU(4). Measured production sweep costs, including path checks and varying lengths, can be reconstructed from the chain metadata. The kernel timing provides the stated throughput proxy for the frozen two-point projection.

Part A joins **1,121** polarized SU(3) and **248** SU(4) snapshots to their contemporaneous top-slot phase by sweep and walker ID. Each archive blob's commit path and hash is recorded. Part A is a method check. The tilted high-deformation shape and the commuting-branch small-deformation limit are different from the direct massless integral. [Komatsu et al., §4.2](https://www.alphaxiv.org/abs/2411.18678), [Chou et al.](https://www.alphaxiv.org/abs/2507.18472)

![Polarized archive cumulative gap and radius distributions](figures/archive_shapes.png)

The two-point projection gives $|m_4|=0.421716$ and SNR **18.79** per full 2.5-core-hour start at the reference timing. The resulting projection grade is **PROCEED**. The fit assumes log-linear decay with color dimension and a specified phase autocorrelation proxy. Using the same model at the configured target of 23,400 post-burn rows gives SNR 6.43. The direct SU(4) estimates take precedence whenever available and qualified.

![Massless SU(4) cumulative gap and radius distributions](figures/massless_su4_shapes.png)

The figures are descriptive empirical cumulative masses, with a single separate series per start. The underlying 64-bin histograms include all ten ordered eigenvalues, both gaps and the commutator ratio. Their raw row data are hashed, and dispersion of each ensemble mean is given in the chain summaries. The synthetic control matches the radius of each observed configuration by construction. For every observable the shape file includes the largest absolute cumulative difference from the control at the common bin edges. The gap examples below are descriptive distances without a significance test.

| Shape data | Gap 3 distance, pq / reweighted | Gap 4 distance, pq / reweighted |
|---|---:|---:|
| Polarized SU(3) | 1.000 / 1.000 | 0.971 / 0.971 |
| Polarized SU(4) | 1.000 / 1.000 | 0.980 / 0.980 |
| Massless SU(4), spread | 0.198 / 0.270 | 0.037 / 0.034 |
| Massless SU(4), near commuting | 0.204 / 0.277 | 0.045 / 0.035 |

| Chain | Split-half traversals | Radius median | Radius 99% | Maximum radius | Max accepted-path step phase |
|---|---|---:|---:|---:|---:|
| SU(2) | [1113, 1089] | 1.8823 | 2.3889 | 3.1228 | 0.000 rad |
| SU(3) | [1338, 1284] | 2.4357 | 2.9617 | 3.4684 | 3.142 rad |
| SU(4), spread | [1258, 1262] | 2.7798 | 3.3439 | 4.0477 | 3.140 rad |
| SU(4), near commuting | [1287, 1218] | 2.7817 | 3.3829 | 4.0079 | 3.134 rad |

Production monitoring found 777 and 766 accepted SU(4) paths with a $\pi/2$ or larger increment between integration nodes. These intervals do not resolve winding. Every measurement uses its directly evaluated endpoint Pfaffian, so the weights do not depend on discrete winding.

Largest defined independent-start discrepancy **1.78 SE** (lambda9). Start, doubled-block and radial-cutoff grades and the per-observable shifts are serialized in [su4.json](su4.json).

- SU(4), spread, $R\le 3.4664$, omitted 110 prefix rows. Out-of-tolerance shifts none.
- SU(4), spread, $R\le 3.7263$, omitted 27 prefix rows. Out-of-tolerance shifts none.
- SU(4), near commuting, $R\le 3.4664$, omitted 119 prefix rows. Out-of-tolerance shifts none.
- SU(4), near commuting, $R\le 3.7263$, omitted 20 prefix rows. Out-of-tolerance shifts none.

The primary Ward control uses the pre-refresh quartic action. The paired cutoff Ward comparison uses the action at the same post-refresh configuration as the radius, reconstructed as four times the saved commutator ratio times $(N R^2)^2$. This coordinate alignment was corrected before inspecting SU(4) estimates and leaves the frozen cutoffs and thresholds intact.

## Findings and Definition-of-Done

| Criterion | Severity | Grade | Finding |
|---|---|---|---|
| design | VERIFIED_PASS | PASS | Pre-measurement design and reducer |
| shape | VERIFIED_PASS | PASS | Stored polarized shape archive, method only |
| kernel | VERIFIED_PASS | PASS | Finite-configuration kernel comparison |
| negative_fermion | VERIFIED_PASS | PASS | Wrong fermion sector detected |
| negative_truncation | VERIFIED_PASS | PASS | Truncated-chain control rejected |
| calibration_ward | VERIFIED_PASS | PASS | Small-N Ward control |
| su2_phase | VERIFIED_PASS | PASS | SU(2) positive phase control |
| projection | MINOR | PROCEED | Heuristic SU(4) stop projection |
| mobility | VERIFIED_PASS | PASS | SU(4) blocked mobility |
| phase | VERIFIED_PASS | PASS | SU(4) phase SNR |
| start | VERIFIED_PASS | PASS | SU(4) start agreement |
| ward | VERIFIED_PASS | PASS | SU(4) Ward test |
| blocks | VERIFIED_PASS | PASS | SU(4) block-size stability |
| cutoffs | VERIFIED_PASS | PASS | SU(4) paired radial-cutoff stability |
| large_n | OPEN | OPEN | Large-N order and Lorentzian dynamics |
| path_substeps | MINOR | LIMIT | HMC-node phase continuity is numerical; finite substeps can miss Pfaffian zeros |

Erratum 62 grants polarized results finite-N method credit. This track supplies the direct massless method test at the available precision. The Definition-of-Done nonperturbative UV gate receives the massless finite-N evidence shown above. The large-N and dynamical emergence requirements remain open.

## Reproduction and accounting

From this folder, set the thread and Lean environment in the brief plus `VECLIB_MAXIMUM_THREADS=1`. Run `python3 -B reproduce.py --check`, `python3 -B -m figures.draw`, `python3 -B lean_verify.py` and `python3 -B -m pytest -p no:cacheprovider -W error -v`. The archived chain chunks store finite arrays, exact checkpoint positions in double precision and PCG64 state. Use `run_preflight.py` for fresh chunks on local CPU, or supply the existing checkpoint directory to resume. The project checkout with the pinned 23H objects must be available for a fresh Part A extraction. Replay from the committed outputs requires no archive extraction.

Metered stage CPU **2.0508 core-hours**, maximum chain chunk **198.80 CPU seconds**. The 8-hour ceiling includes the analysis reserve. Git reads, process startup, and checkpoint encodes add minor overhead outside the per-trajectory timers. Compute ran locally with one serial worker and the frozen load guard. Remote spend \$0. No push or PR.

Lean 9 theorems, 0 warnings, 0 sorry, 4 live failing mutations. Arithmetic covers matrix dimensions, Ward degree counts, the Gram rank cap once the two linear-algebra inequalities are supplied, and the planned and rounded measured budgets. The matrix-factorization rank argument and all stochastic claims are outside the Lean certificate.

## Honest Open Limits

1. The two starts and tail comparisons cover sampled radii and the time scales resolved by blocked estimates. Rare tail events and long mixing times remain open.
2. The phase estimator uses the model's exact reflection symmetry and absolute Pfaffian orientation. Finite path substeps cannot prove absence of intermediate zeros.
3. The SU(2)/SU(3) phase fit assumes a decay law and can be misleading where SU(3)'s real sign becomes a complex phase at SU(4). It has no force as a bound on higher N.
4. Finite-N Euclidean shape and phase behavior leave large-N order, Lorentzian time and dynamical (3+1)D expansion open. There is no inference about the distinct regulators in Papers I and II.
