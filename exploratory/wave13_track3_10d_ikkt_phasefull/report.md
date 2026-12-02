# Wave 13 Track 3. Ten-dimensional IKKT with the full fermion phase

**Decision.** The finite-matrix calculation reproduces the coupled Euclidean Pfaffian phase. The CPU prerequisite for scaling fails. At damped Lorentzian $N=2$, the finest Langevin result for $\operatorname{Re}\langle\operatorname{Tr}X_0^2/N\rangle$ is $0.09082\pm0.00395$, compared with the independent spectral quadrature $0.05383630$. The drift histogram favors a power law in each tested tail window even at the finest step, with fitted density exponents from $6.96$ to $7.61$. Track 3b remains gated. There were zero Modal submissions and zero GPU charges. [Independent small-matrix checks](small_n_checks.json), [Gate decision](gate_decision.json), [Cost ledger](decisions.tsv).

## Models and observables

The gauge group is $SU(N)$ with $\operatorname{Tr}(T_aT_b)=\delta_{ab}$. Define $F_a$ by $(F_a)_{bc}=-i\operatorname{Tr}(T_b[T_a,T_c])$ and $M=\sum_{\mu,a}\Sigma_\mu\otimes F_a\,x_{\mu a}+M_{\rm mass}$. The fermion weight is $F=\operatorname{Pf} M$ in $D=10$ and the Weyl determinant in $D=4,6$. $S_+$ is the positive Euclidean quartic $-N\sum_{\mu\nu}\operatorname{Tr}[X_\mu,X_\nu]^2/4$. The Lorentzian quartic $S_L$ has the opposite sign on the temporal pairs. The pre-flight weights are $e^{-B}F$ with $B_E=S_++N m^2\sum_\mu\operatorname{Tr}X_\mu^2/2$ and $B_L=\epsilon S_+-iS_L+N m^2\sum_\mu\operatorname{Tr}X_\mu^2/2$, at $m^2=1$ and $\epsilon=1$. These regulators make the real-contour integrals absolutely convergent. [Matrix model](ikkt.py), [Lorentzian convention, Sec. 2.1](https://arxiv.org/pdf/2604.19836#page=5).

Write $T_{\mu\nu}=\operatorname{Tr}(X_\mu X_\nu)/N$, $t_2$ for its mean diagonal, and $t_E,t_I$ for the mean diagonal of the chosen exterior and interior blocks. The time extent is $T_{00}$. The reported $s_{\rm YM}$ is the quartic in $B$ divided by $N^2$, so for $L$ it is $(\epsilon S_+-iS_L)/N^2$. The source probes are $C=-i\operatorname{Tr}(X_0[X_4,X_5])/N$ and $I_3=-3i\operatorname{Tr}(X_1[X_2,X_3])/N$. Both are real on the Hermitian contour. A proper rotation reversing one axis in either cubic and one spectator makes each cubic expectation exactly zero in the undeformed ensemble. This also holds with the diagonal split masses used in the $4+6$ ensembles. [Observable implementation](ikkt.py), [Phase moment constraints](phase_sdp.py).

## Parity, phase and stationarity

In the Euclidean real-spatial Weyl convention $\Sigma_0=i\mathbf{1}$ and $\Sigma_i$ are real. Consequently $M(R_0X)=M(X)^*$ for reflection of $X_0$. Wave 11 uses $iM$ and acquires a global minus sign. It drops out because each Pfaffian term has $8(N^2-1)$ factors. Proper rotations relate all individual directional reflections. External triple parity also sends $F$ to $F^*$. Thus $|F|$ is even and each nonzero monomial of $\operatorname{Im} F$ is odd in each of the ten directional groups. Rank at most nine suffices for reality, since a proper rotation can set one row to zero. At $N=2,3$, the color dimensions $3,8$ enforce this rank restriction. Reality permits either real sign. The static $N=4$ check has negative Pfaffian and phase $\pi$ modulo $2\pi$, with zero sine and zero smooth odd phase near the static control. A Pfaffian zero has no logarithm. [Algebra and seeds](saddle_results.json), [Pfaffian reflection, Eqs. 8–10](https://arxiv.org/pdf/hep-th/0003223#page=6).

The independent pivoted Pfaffian matched the squared determinant phase within $1.72\times10^{-14}$ and twice its log magnitude within $6.83\times10^{-13}$ across $N=2,3,4,6$. Space-triplet conjugation agreed within $5.06\times10^{-14}$. Static, missing-direction and commuting-internal controls gave $|\sin\Theta|<10^{-14}$ at their nonsingular points. These checks diagonalize or factor the complete finite fermion operator. A Hamiltonian spectrum or thermal ED benchmark would require a separately specified matrix quantum mechanics, since the IKKT integral here is zero-dimensional. The Wave 12 singlet ED and Yoshida trajectories apply to that separate Hamiltonian setting. [Numerical controls](saddle_results.json).

A full-rank $N=4$ witness has $X_9=X_0^2-\operatorname{Tr}(X_0^2)\mathbf{1}/N$. It has $\|[X_0,X_9]\|_F<5\times10^{-16}$ and $\operatorname{Im}(F/|F|)=0.150983$. This disproves a pointwise necessity of direct time commutation failure with **each** internal coordinate. Occupation of all ten directions and non-factorized color structure are separate tests. The Wave 11 $N=6$ coupled seed has six noncommuting internal coordinates. The run does not embed a product of three fuzzy spheres in those six ambient coordinates. [Witness and paired controls](saddle_results.json).

For an exterior scale $\lambda$ with invertible $M_0=M(0)$, set $A=M_0^{-1}\partial_\lambda M$. The cubic of $\log F(\lambda)$ is exactly $\operatorname{Tr}(A^3)/6$. The imaginary part gives the Euclidean cubic phase. The displayed $\alpha_{\rm local}$ divides this phase coefficient by the Wave 11 unnormalized Myers invariant. The phase at $\lambda=0.10$ agrees with the archived Wave 11 calculation to $4.3\times10^{-14}$ in both coupled cases.

| Background | Euclidean phase at 0.10 (rad) | Euclidean cubic of log phase | $\alpha_{\rm local}$ | Lorentzian cubic of $\log\lvert F\rvert$ |
|---|---:|---:|---:|---:|
| $N=4$, coupled | −1.045512 | −2765.146 | −184.343 | −20.362 |
| $N=6$, coupled | +0.090880 | +153.484 | +34.107 | +53.793 |
| $N=6$, internal time VEV | −0.042333 (absolute) | undefined at $\lambda=0$ | — | undefined at $\lambda=0$ |
| $N=6$, factorized time | within $3\times10^{-14}$ of 0 at 0.10 | undefined at $\lambda=0$ | — | undefined at $\lambda=0$ |

The last two rows have $\sigma_{\min}/\sigma_{\max}<2\times10^{-17}$ at the expansion point. In the real Lorentzian Majorana basis $F$ is real throughout the Hermitian contour. Its cubic here changes the magnitude of the integrand. The archived Lorentzian stencil used $\log|F(\lambda)|-\log|F(-\lambda)|$, which doubles this Taylor coefficient before finite-step corrections. The oscillation of the Lorentzian weight comes from $e^{iS_L}$ with possible real Pfaffian signs. [Exact derivatives](saddle_results.json), [Lorentzian Pfaffian, Eq. 2.6](https://arxiv.org/pdf/2604.19836#page=5).

![Local Pfaffian response and drift histograms](figures/phase_and_drift.png)

*Figure 1.* The coupled configurations have an odd phase about $\lambda=0$. The factorized row shows the absolute phase away from the singular expansion point. Drift densities are Langevin-time-weighted histograms from three starts per point at step ceiling 0.006. Empty bins interrupt the curves.

We tested the full holomorphic residual $\nabla B-\frac12\operatorname{Tr}(M^{-1}\nabla M)$ on both coupled seeds in each signature, at $\Omega=0,0.35$. Its analytic gradient agrees with finite differences within $9.77\times10^{-11}$ on the undeformed configurations. Allowing complex temporal and exterior scales with the six internal matrices fixed gives eight projected roots with residuals below $3\times10^{-11}$. Their full RMS residuals are $1.46$ to $12.81$. Those residuals rule out these points as full saddles. No intersection numbers or saddle dominance estimates were obtained. [Roots and residuals](saddle_results.json).

For the supersymmetric Euclidean polarized action we use its single flux triplet, once with axes $(1,2,3)$ and once with $(0,4,5)$. The deformation adds $N\operatorname{Tr}(\Omega^2 X_A^2/64+3\Omega^2 X_a^2/64+i\Omega X_a[X_b,X_c])$ with the corresponding antisymmetric fermion mass. For an unregulated real **bosonic** stationary configuration, contracting each spectator equation with $X_A$ gives a sum of squared commutators and a strictly positive spectator mass term. Hence all seven spectators vanish. The pure classical positive-radius spheres have $r=\Omega/8$ and $3\Omega/8$. At $N=4$ and $\Omega=0.35$ the small sphere has nine negative Hessian eigenvalues. The large sphere has zero negative eigenvalues and 15 gauge zeros. Both have coordinate rank three. Axis choice can source $C$ or $I_3$ but cannot support a real classical stationary point with all six interior directions active. [Stationary spectra](saddle_results.json), [Polarized action, Eq. 3](https://arxiv.org/pdf/2409.18706#page=5).

In Lorentzian signature we use the spatial-triplet SUSY coefficients of Appendix B, with $\gamma=-\Omega^2/32$, $\zeta=\Omega$, and $m_f=\Omega/4$, before applying the separate damping and soft mass. On the real bosonic contour $\operatorname{Tr}(X_0\partial_{X_0}S)$ is $-N\sum_i\|[X_0,X_i]\|_F^2+N\gamma\operatorname{Tr}X_0^2$. Since the cubic is spatial and $\gamma<0$, real stationarity requires $X_0=0$. This proof leaves complex and fermionic saddle branches open. It also leaves open the positive-$\gamma$ model with independent mass parameters. The ensemble comparisons with damping do not have the unregulated SUSY protection. [Offline check](test_wave13_track3.py), [Lorentzian SUSY coefficients, Appendix B](https://arxiv.org/pdf/2604.19836#page=23).

## CPU pre-flight and independent references

The first run used three chains at each ceiling $0.012$ and $0.006$, warm-up Langevin time 4 and production time 16, with real traceless noise and $\Delta t=\Delta t_{\max}\min(1,3/u)$ for the drift RMS $u$. Holomorphic observables and histograms use actual Langevin time weights. Cooling acts by a determinant-one similarity transformation generated by $\sum_\mu[X_\mu,X_\mu^\dagger]$. An independent finite boost test verifies norm reduction with invariance of the holomorphic traces and Pfaffian. The Euclidean $N=2,3$ real-axis limit requires no nontrivial cooling in exact arithmetic. The other runs recorded aggregate cooling ratios below one. No initial chain ran away. [CPU pre-flight ledger](preflight_results.json), [Cooling and drift tests](test_wave13_track3.py).

$SU(2)$ reduces to squared singular values because $F_E\propto\det(x^Tx)^4$ and $F_L\propto\det(x^T\eta x)^4$ with $\eta_{00}=-1$. For the Lorentzian reference diagonalize the spatial Gram matrix to $\operatorname{diag}(\lambda_a)$ first. The determinant lemma gives $\det G_L=(\prod_a\lambda_a)(1-\sum_a x_{0a}^2/\lambda_a)$. The temporal variables then integrate by finite complex Gaussian moments through degree eight in the measure, with degree-ten insertions for the quadratic observables. The final three-dimensional Gauss–Legendre integration was refined from order 80 with top cutoff 18 to order 104 with cutoff 22. The temporal mean changed by less than $3.3\times10^{-8}$ in complex magnitude. The exact scaling Ward $4\langle S_4\rangle+2\langle S_2\rangle=54$ cross-checks both $SU(2)$ integrals. [Spectral quadratures](exact_su2.py), [Refinement output](small_n_checks.json).

The initial scrambled angular integration was independently accurate at $N=2$. At $N=3,4$ it had raw effective weights near one or below. The secondary sampler uses positive HMC with reweighting. For $N=3$ two sampling regulators $\rho=0.16,0.30$ replace $|F|$ in the proposal by $\det(M^\dagger M+\rho^2\mathbf{1})^{1/4}$. Exact amplitude and phase correction restore the target. The three Euclidean seeds at each regulator recorded 361 to 463 sign crossings. The $\rho=0.16$ Euclidean reference has $\langle t_2\rangle=0.31862\pm0.00358$ while the Langevin result at 0.006 is $0.28413\pm0.00129$. On the rotated Lorentzian contour the signed denominator is resolved under both regulators, while the time-extent uncertainty remains substantial. The contour rotation makes the quartic positive and preserves absolute convergence for the specified soft mass and $\epsilon=1$. For $N=4$ the Euclidean HMC overlap resolves the denominator. On the rotated Lorentzian contour it has a denominator signal of 1.31 standard errors. [Raw angular data](preflight_results.json), [Corrected $N=3$ references](small_n_checks.json).

| Signature | $N$ | Smallest fitted density $p$, 0.012 / 0.006 | Exponential preferred in all windows | Gate |
|---|---:|---:|---|---|
| Euclidean | 2 | 8.23 / 8.82 | Yes | Pass |
| Euclidean | 3 | 4.38 / 4.30 | No | Hold |
| Euclidean | 4 | 5.15 / 5.36 | No | Hold |
| Damped Lorentzian | 2 | 5.82 / 6.88 | No | Hold |
| Damped Lorentzian | 3 | 5.50 / 5.60 | No | Hold |
| Damped Lorentzian | 4 | 4.83 / 4.52 | No | Hold |
| Damped Lorentzian, refined | 2 | 6.95 / 6.96 at 0.003 / 0.0015 | No | Hold |

Gate comparisons require each real and imaginary component to be within the larger of three combined block standard errors and 2% of the reference scale, with combined relative error at most 8%. The gate also checks step halving, resolved references, and cooling. Each row tests density fits above the weighted 90th, 95th, and 97.5th percentiles. Every minimum exceeds 3. The relative likelihoods favor the Pareto tail for the five unvalidated original points. A fitted power above 3 can make the second drift moment finite. The Complex Langevin applicability result of Nagata, Nishimura and Shimasaki requires exponential suppression or faster, which the finite-window fits cannot certify asymptotically. In this case the persistent $N=2$ Lorentzian observable discrepancy supplies independent evidence against accepting the simulation. [Tail records](preflight_results.json), [Refined tail records](small_n_checks.json), [Drift convergence criterion, Sec. 2](https://arxiv.org/pdf/1606.07627#page=5).

## Full-weight Hessian signs

The sign survey uses explicit mass contrast $m_E^2=0.85$, $m_I^2=1.15$ and splits $2+2$, $3+3$, and $4+6$ in $D=4,6,10$, respectively. Four independent HMC chains produce 512 retained draws at $N=4$ and 256 at $N=6,8$. Every Hessian trace is the dense-matrix contraction
$$
h_J=N^{-2}\sum_{\mu\in J,a}\operatorname{Tr}[(M^{-1}(\Sigma_\mu\otimes F_a))^2],
\qquad J=E,I.
$$
The $1/2$ in the $D=10$ Pfaffian score multiplies this trace when forming $\Delta(-\log F)$. It leaves the sign unchanged. The implementation verifies the color contraction against direct products in all three dimensions. The estimator is $\operatorname{Re}\langle wh_J\rangle_{|F|}/\operatorname{Re}\langle w\rangle_{|F|}$ in Euclidean signature with $w=F/|F|$. This product retains $-\operatorname{Im}(w)\operatorname{Im}(h_J)$ in the numerator. Denominator resolution requires at least 16 raw weighted effective draws and five block standard errors from zero. A sign is assigned only when the corresponding three-standard-error interval excludes zero. Effective counts measure weight overlap, with time correlations handled approximately by block jackknife. [Ensemble estimates and errors](ensemble_results.json), [Exact contraction tests](test_wave13_track3.py).

| $D$ | $N$ | $\lvert\langle w\rangle\rvert$ | Denominator signal / SE | Full $h_E$ (SE) | Full $h_I$ (SE) |
|---:|---:|---:|---:|---:|---:|
| 4 | 4 | 1.0000 | constant | −2.028 (0.097) | −2.639 (0.173) |
| 4 | 6 | 1.0000 | constant | −4.108 (0.222) | −4.637 (0.194) |
| 4 | 8 | 1.0000 | constant | −5.025 (0.181) | −5.823 (0.164) |
| 6 | 4 | 0.7701 | 23.89 | −8.422 (0.261) | −10.127 (0.242) |
| 6 | 6 | 0.1645 | 2.27 | unresolved | unresolved |
| 6 | 8 | 0.1210 | 2.45 | unresolved | unresolved |
| 10 | 4 | 0.4811 | 5.88 | −44.04 (4.33) | −75.78 (5.29) |
| 10 | 6 | 0.1661 | 3.03 | unresolved | unresolved |
| 10 | 8 | 0.0861 | 1.33 | unresolved | unresolved |

Both sectors are negative at all five resolved points. The four larger complex-weight points lack a resolved denominator. In particular the $D=10,N=8$ signed phase mean is $-0.0861\pm0.0648$ with raw weighted ESS $3.63$. The full-weight sign closure remains unproved. The numeric ratio outputs at unresolved denominators are retained for audit. [Signed and phase-quenched estimates](ensemble_results.json).

![Reweighting overlap and resolved fermion Hessian traces](figures/overlap_and_trace.png)

*Figure 2.* Four-chain means with block standard errors. Hollow points in panel (a) mark unsettled denominators. Panel (b) uses filled and hollow symbols for the exterior and interior sector estimates at the five resolved points. The color and shape keys for dimension are shared.

The $\Omega=0.35$ pure Euclidean polarized runs have phase-denominator signals of $3.18$ and $4.67$ standard errors for flux on $(1,2,3)$ and $(0,4,5)$ respectively. The damped Lorentzian spatial-flux run has signal $0.56$. The explicitly sourced cubic responds in the phase-quenched controls. For flux $(1,2,3)$, quenched $I_3=0.1059\pm0.0156$. For flux $(0,4,5)$, quenched $C=0.03075\pm0.00344$. The normalized phase-full cubics, their sum, and the real-contour extent ratios remain unresolved at the specified overlap threshold for these deformed points. The action itself selects the flux orientation. [Polarized-ensemble results](ensemble_results.json).

## Phase-sensitive Clarabel moments

Let $v$ be the vector of real polynomial features, $P=\langle vv^T\rangle_{|e^{-B}F|}$, and $W=\langle wvv^T\rangle_{|e^{-B}F|}$ with $|w|=1$. Then the block matrix
$$
\begin{pmatrix}P&W\\W^*&P\end{pmatrix}\succeq0
$$
comes from integrating a sum of squared absolute values. The full moments are off diagonal. A signed diagonal Gram can be negative even with positive normalization, as the Lean two-sample witness shows. The same lift applies with a nonnegative localization factor $t_E$, $t_I$, or $\operatorname{Re}s_{\rm YM}$ in each integrand. These cones use the pointwise unit-circle phase and positivity of the underlying quenched measure. [Conic implementation](phase_sdp.py), [Finite algebra proof](wave13_ikkt_phase.lean).

For homogeneous $F$ at zero flux, real-contour integration by parts gives the exact holomorphic Ward identity for a gauge-invariant homogeneous polynomial $G$ of degree $r$,
$$
0=\big\langle wG\,[D(N^2-1)+\deg F+r-4S_4-2S_2]\big\rangle_{|e^{-B}F|}.
$$
The $R=6,8,10$ lifts include its real and, for $L$, imaginary parts. They also include proper-rotation constraints on odd $C$ and $I_3$. At $R=10$, $G=C^2$ enters the nontrivial Ward rows. Its projected second moment probes the linear response to adding $N^2hC$ at zero $h$. These are holomorphic integration-by-parts identities for the regulated action. The soft-mass survey lacks the unregulated supersymmetry Ward constraints. [Ward rows and degrees](phase_sdp.py).

The solved boxes use bands of five block standard errors for the positive sampling moments and phase normalization. At $N=4,D=10$, the Euclidean reweighted point estimate of $t_E/t_I$ is 1.1364 and the quenched estimate is 1.1550. The SDP results compare outer bounds conditional on those empirical boxes. The Lorentzian projection uses the sample mean phase angle $0.6680$ radians because the normalization is complex. Sign reweighting is unresolved on that real contour. The split preserves $SO(4)\times SO(6)$ in the Euclidean case. Positive damping and mass explicitly break Lorentz boosts in the Lorentzian case, so the comparison concerns the specified contours and split masses. [Moment endpoints](ensemble_results.json).

| $R=10$ model | Quenched $t_E/t_I$ interval | Lower bound on projected $\langle w t_I\rangle$ without full Ward | Lower bound with full Ward | Projected $\langle w C^2\rangle$ interval with full Ward |
|---|---:|---:|---:|---:|
| Euclidean | [1.0133, 1.3112] | −0.05997 | −0.05676 | [−0.004015, 0.004015] |
| Damped Lorentzian | [0.8264, 1.1680] | −0.13791 | −0.08668 | [−0.001668, 0.001668] |

The Ward rows improve the lower bound but leave it below zero in each model. The signed cones therefore do not certify a positive ratio denominator or sharpen the exterior/interior ratio into a symmetry-breaking bound. At $R=10$ the full-Ward internal minima are `Solved` and pass primal residual checks at the $5\times10^{-6}$ audit threshold. The two no-Ward internal minima are `AlmostSolved`. The result is a finite-degree numerical relaxation with empirical input bands. It uses no planar factorization or assumed Hessian sign. [All solver statuses and residuals](ensemble_results.json).

## Provenance and reproduction

The branch starts at Gate 0 commit `c47be51`, which contains the fetched `origin/main` commit `9bc6a7f`. The frozen CPU snapshots are `a7141c0` for the pre-flight, `cba8372` for the saddle and moment survey, and `5d6f790` for the independent small-matrix checks. Initial runtime warnings in NumPy's determinant diagnostic and in rejecting divergent HMC proposals are retained in the survey log. A pivoted LU log determinant and early divergence rejection replaced those paths in the refined snapshot. The recorded outputs keep their original snapshot provenance. [Decision ledger](decisions.tsv).

From this directory in the checkout, the recipes `bash run_preflight.sh`, `bash run_survey.sh`, and `bash run_small_n_checks.sh` use locally cached pinned dependencies with no network or accelerator calls. `final_gate.py` combines their strictly finite JSON records. `figures/make_figures.py` regenerates the plots. Plot inputs summarize the sampled draws and drifts. All 17 offline tests passed. The suite checks the strict JSON, figure fonts and DPI, raw file hygiene, recorded gate, and Lean output. [Verification tests](test_wave13_track3.py).

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
uv run --offline --isolated --no-project --python 3.12 \
  --with numpy==2.5.5 --with scipy==1.18.1 --with clarabel==0.11.1 \
  --with matplotlib==3.11.2 --with pytest==9.2.0 \
  pytest -p no:cacheprovider -v test_wave13_track3.py
```

The pure-Init proof covers even-order Pfaffian matching conjugation, odd support in each reflected direction, positivity of the joint phase Gram contribution, and failure of positivity for signed moments. Lean 4.36.0 reports only core `propext` in the first three results, and no axioms for the signed counterexample. The check uses zero warnings and zero `sorry`. [Lean source](wave13_ikkt_phase.lean).

## Honest Open Limits

- The local log-Pfaffian coefficient applies at an invertible background. A gravitational corner stiffness, a boundary action, a Lorentzian emergent metric, and the selection of a cosmological time direction remain open.
- The soft mass and damping are explicit regulators. A physical Lorentzian regulator removal, contour or thimble comparison, and the large-$N$ limit are separate analytical steps. Langevin simulation time supplies no real-time ordering.
- The sign closures for $D=6,10$ at $N=6,8$ and the planar moment hierarchy remain open. The cited empirical cones supply numerical outer regions under their input boxes. The Lean theorems concern finite algebra and do not certify Clarabel dual endpoints or continuum Langevin convergence.
- The $N=8,12,16,24,32$ GPU chain, blockwise metric measurements, and large-$N$ phase-quenched controls were contingent on the CPU gate. The failed benchmarks left the GPU budget unused. [Gate and spend](gate_decision.json).
