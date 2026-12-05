# Wave 25 D4: massless IKKT spin-2 quadrupole preflight

## Verdict

**HOLD for a physical propagation claim; VERIFIED_PASS for the fixed-plane geometry-diagnostic contract and its exact synthetic controls.** This update freezes Q(p), the six-point diagnostic grid, and the pilot export schema. It launches no matrix-model run and makes no Link 2 PASS claim.

## Severity tally

- CRITICAL: 0
- MAJOR: 2 OPEN (the physical tensor insertion and the dynamical 3+1D coordinate map are undefined)
- MINOR: 0
- VERIFIED_PASS: 3 exact synthetic/algebraic control checks
- OPEN: audited full-phase observable data, momentum-space Ward validation, and real-time continuation

## Scope and provenance

The branch starts from current `origin/main` baseline `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`. The target remains real-Hermitian, Euclidean, D=10, unpolarized, massless full-phase IKKT. Wave 24 Track 24I is an unaudited reference; X24I owns that audit, and this lane does not repeat its sampling. <file path="artifacts/wave24-track24i-ikkt-unpolarized-reweighting-preflight-2026-12-04/design_gate.json" />

The finite-momentum tensor geometry insertion and exact controls were first developed in Nickel's D4 artifact; this commit aligns the local lane contract to that source and to the D4c export amendment in the SU(5) pilot. <file path="artifacts/wave25_D_nickel_quadrupole/report.md" />

The lane applies the binding separation between finite-N polarized benchmarks and full-phase unpolarized IKKT, and the rule against treating limited checks as evidence of complete gravitational consistency. It also respects the distinct Euclidean massless model rather than interpreting polarized `Omega -> 0` behavior as that model. <file path="artifacts/wave24-briefs-2026-12-04/COMMON_ADDENDUM.md" />

## Exact global quadrupole and control

For three candidate matrix directions, define the global inertia tensor and its traceless part

$$T_{ij}=N^{-1}\operatorname{Tr}(X_i X_j),\qquad Q_{ij}=T_{ij}-\frac{1}{3}\delta_{ij}T_{kk}.$$

This is a five-component SO(3) symmetric-traceless observable. Under an isotropic ensemble its one-point mean vanishes, but its connected zero-momentum covariance can be strictly positive. That covariance is a susceptibility or shape diagnostic, not a propagator.

For the analytic control, set `d=N^2-1` and draw the `3d` real coefficients `x_ia` uniformly on the sphere of radius `R` in `R^(3d)`. With `T_ij=sum_a x_ia x_ja` and `q_ij=T_ij/R^2-delta_ij/3`, the sphere's fourth moment gives

$$\mathbb E[q_{ij}]=0,\qquad \mathbb E[q_{ij}q_{k\ell}]=\frac{2}{3(3d+2)}P^{(2)}_{ij,k\ell},$$

where

$$P^{(2)}_{ij,k\ell}=\tfrac12(\delta_{ik}\delta_{j\ell}+\delta_{i\ell}\delta_{jk})-\tfrac13\delta_{ij}\delta_{k\ell}.$$

As an auxiliary projector check, a fixed-radius sphere in `R^(3d)`, `d=N^2-1`, gives equal normalized STF component covariance `2/[3(3d+2)]`, namely `2/33`, `1/39`, and `2/141` for SU(2–4). The Python control checks this identity plus projector trace and idempotence; the pure-`Init` Lean file checks five explicit STF basis elements and the scaled projector action. This is a separate algebraic test fixture. The primary D4 orientation control uses rank-one ten-dimensional directions and gives connected `C(0)=1/12`; the two controls have different sample spaces and must not be conflated. <file path="exploratory/wave25_D4_quadrupole_preflight/quadrupole_control.py" /> <file path="exploratory/wave25_D4_quadrupole_preflight/spin2_projector.lean" /> <file path="artifacts/wave25_D_nickel_quadrupole/report.md" />

## Frozen finite-momentum geometry diagnostic

For ten traceless Hermitian matrices, freeze `R^2 = sum_mu Tr(A_mu^2)/N` and `X_mu=A_mu/R`. Use the reproducible Euclidean four-plane `(0,1,2,3)`, with transverse labels `a,b in {0,1,2}` and momentum axis `3`:

$$W_{ab}(p)=\frac{1}{2N}\operatorname{Tr}\!\left(e^{ipX_3}\{X_a,X_b\}\right),\qquad Q_{ab}(p)=W_{ab}(p)-\frac{\delta_{ab}}{3}\sum_{c=0}^2W_{cc}(p).$$

For real `p`, `Q(-p)=Q(p)^dagger`. Freeze the dimensionless grid `p=[0, 0.25, 0.5, 1, 2, 4]`. The values are conjugate to radius-normalized `X_3`; they are not physical momenta until an N-matched emergent-coordinate conversion is derived. The fixed axes make the export reproducible and carry no claim of dynamical 3+1D emergence.

For each common full-phase weight `w`, store the anchored phase and six upper-triangle complex entries of `Q(p)` at each grid point: 37 complex128 values per row. Keep the phase paired with that row's tensor values by `sample_id` through aggregation: the D4/D5 identifiability control has phase multiset `{1,1,1,-1}` and tensor multiset `(H,0,0,0)`, yet assigning `-1` to the zero tensor gives `C=+1/32` while assigning it to `H` gives `C=-3/32`. Phase-only marginals therefore cannot determine the D4 observable. <file path="artifacts/wave25-XD5-ratio-info-audit-2026-12-04/report.md" /> Retain global sweep IDs; after burn-in, set the per-start block length to `B=max(50, ceil(20*tau_max))` measurements, with `tau_max` the largest integrated autocorrelation time for that start. Assign block IDs only during final aggregation. For each `(N,start,block,p)`, export `D=sum w`, `U_plus=sum w Q(p)`, `U_minus=sum w Q(-p)`, and `M=sum w tr[Q(-p)Q(p)]`, with each complex value encoded `[Re,Im]`. Pool sums across synchronized blocks before forming `C(p)=M/D-tr(U_minus U_plus)/D^2`; do not average per-block ratios.

The exporter control has two one-row blocks at `p=0.25`, with `H=diag(1/2,-1/2,0)` and `(w,Q_plus,Q_minus)=(1,0,0)` and `(i,iH,-iH)`. It gives `D=1+i`, `U_plus=-H`, `U_minus=H`, `M=i/2`, and pooled `C=1/4`. Conjugating the plus mean in place of using the separately weighted minus mean gives `i/4` and is a required failing control. The prior commuting-pair exact control uses `p*=5*pi*sqrt(25/2)/8`, outside the six-point grid; its `C(p*)=3456/390625` remains a separate fixture, not a production-grid datum. <file path="artifacts/wave25_D_nickel_quadrupole/report.md" />

## Why the zero mode is a hard stop for propagation claims

The massless IKKT partition function is a zero-dimensional matrix integral. `Q_ij` contains no two-position separation, no nonzero momentum, and no transfer variable. A nonzero `E[Q Q]` therefore cannot determine a pole, residue, dispersion, or propagation speed. A nonzero one-point quadrupole would instead flag anisotropy and would require its own symmetry-breaking analysis.

Previous project work reported a finite spin-2 gap in a distinct 4D Mini-IKKT thermal matrix-quantum-mechanics setup. That result is useful as motivation for the gap/no-pole control, but its regulator, dimension, dynamics, and measure differ from the current target. <file path="exploratory/mini_ikkt_4d_bootstrap/report.md" lines="149-162" />

The literature also makes background dependence central: the one-loop emergent-gravity construction specifies an `M^{3,1} x K` brane background, while a fuzzy-`H^4` fluctuation analysis distinguishes propagating underlying modes from an auxiliary classical graviton in its setup. Neither is evidence that the full unpolarized ensemble produces such a background or propagator. [Steinacker et al., one-loop emergent gravity](https://arxiv.org/abs/2303.08012), [Steinacker, fuzzy-`H^4` fluctuations](https://arxiv.org/abs/1806.05907), [Steinacker, covariant quantum spacetime](https://arxiv.org/abs/1901.03522).

## Future gate, not run in this lane

The geometric insertion and export schema are frozen. A sharper pointwise norm bound follows by diagonalizing Hermitian `X_3`: write `W(p)=sum_i exp(i p lambda_i) G_i`, where `(G_i)_{ab}=N^{-1} Re sum_j (X_a)_{ij} overline{(X_b)_{ij}}` is a real positive-semidefinite `3x3` Gram matrix, `t_i=tr(G_i)`, and `sum_i t_i=sum_{a=0}^2 Tr(X_a^2)/N <= 1`. For a PSD matrix, `||STF(G_i)||_F^2 = Tr(G_i^2)-t_i^2/3 <= 2 t_i^2/3`. The triangle inequality then gives `||Q(p)||_F^2 <= 2/3` for every real `p`.

For `n` finite rows, let `D=sum_i w_i`, `U_plus=sum_i w_i Q_i`, `U_minus=sum_i w_i Q_i^dagger`, `M=sum_i w_i tr(Q_i^dagger Q_i)`, and define the division-free numerator `A=(D M-tr(U_minus U_plus))/n^2`. For any finite complex weights, direct expansion and symmetrization give the exact identity

$$A=\frac{1}{2n^2}\sum_{i,j}w_iw_j\,\|Q_i-Q_j\|_F^2.$$

Taking moduli gives `|A| <= (1/(2n^2)) sum_ij |w_i||w_j| ||Q_i-Q_j||_F^2`. If all included phase weights are unit modulus, this is the empirical tensor variance and is at most `2/3`. More generally, if every included weight is finite and `|w_i|<=1+tau`, normalize `|w_i|` to probabilities; the weighted pair variance gives `|A| <= (2/3)(1+tau)^2`. At the D3 producer tolerance `tau=1e-8`, this is `0.6666666800` before outward float64 roundoff. Verify every included row's phase modulus before applying this envelope; invalid phase rows do not receive an envelope pass. For a D3 paired export, match each serialized D4 block to the D5 block with the same `block_id`, require equal positive `count`, and require `n_invalid == 0` for every contributing block before granting a per-block envelope pass; the pooled check requires this for every contributing block. The D4 validator pins this consumption requirement; actual row-level join/count/invalid enforcement belongs to the D3 checkpoint consumer. D3's `n_invalid` also includes the SU(3) imaginary-phase criterion, so the gate is stricter than the generic algebraic bound, which allows arbitrary finite complex weights. <file path="exploratory/wave25_d3_ikkt_holomorphic_flow/sampler.py" lines="264-288" exp="97811c22-3b09-404d-afd4-ea47258f2e21" />

When `D!=0`, `z=D/n` and `A=z^2 C(p)`, so the same bound controls the normalized covariance. At `D=0`, `C` is undefined, but `A` remains finite and bounded; preserve `pooled_C_p: null` and HOLD. The exact control has two rows `Q=(0,H)`, `w=(1,-1)`, `H=diag(1/2,-1/2,0)`: `D=0`, `M=-1/2`, `tr(U_minus U_plus)=1/2`, and `A=-1/8`. Three equally weighted rank-one transverse orientations with `X_3=0` attain `A=2/3` at `z=1`, `C=2/3`.

The arithmetic helper now treats `C` as optional when the normalized phase strength is too small for a safe float64 ratio: it requires `|z| >= max(sqrt(float64.tiny), sqrt(|A|/float64.max))`, computes `A/z/z` by sequential division without forming `z^2`, and checks the result for finiteness. Otherwise it keeps `A`, returns `C: null`, and records a `C_status` HOLD reason. This representability guard is separate from the chain-level pooled and leave-one-block denominator/SNR gates in #356. The near-zero fixture in the gate has `D=1e-200 i` and finite `A`, so the optional ratio is held before division. @nickel independently replayed this helper at `e83971a`: the near-zero input retained finite `A` (real part `-1/6`), returned `C: null`, and reported `HOLD_PHASE_STRENGTH`; the 20-test suite passed with `-W error`. <file path="exploratory/wave25_D4_quadrupole_preflight/quadrupole_control.py" lines="146-198" /> <file path="exploratory/wave25_D4_quadrupole_preflight/design_gate.json" lines="55-64" />

For D3 post-run enforcement, @basalt's #904 handoff lists the consumer checks still owned by that lane: unique D4 and D5 block IDs, exact IDs `0..phase.n_blocks-1`, per-block `count == phase.block_size`, `sum(count) == phase.n_used`, and `n_invalid == 0` across every contributing block. These are downstream acceptance criteria, not checks performed by this D4 validator. <file path="exploratory/wave25_D4_quadrupole_preflight/design_gate.json" lines="46" />

As a necessary condition, `p^2 |C(p)| >= 1` requires `|z| <= sqrt(2/3)(1+tau)|p|`. For exact unit phases (`tau=0`), this gives `|z|<=0.204124` at `p=0.25` and `|z|<=0.408248` at `p=0.5`; the producer tolerance multiplies those ceilings by `1.00000001`. More generally, if `D!=0` and an independent phase analysis supplies a lower bound `ell_N <= |z_N|` with `|p_N|/ell_N -> 0`, then `p_N^2 |C_N(p_N)| <= (2/3)(1+tau)^2(|p_N|/ell_N)^2 -> 0`. No such phase floor is validated here. The physical interpretation still requires a dynamical 3+1D coordinate map, a separately derived gravitational source, unprojected Ward/contact checks, and a physical momentum and normalization match. Do not fit this geometry diagnostic as a graviton propagator; real-time language also requires a justified Euclidean-to-Lorentzian step.

## Verification

- Independent replay of `e83971a` reports `20/20` pytest passing under `-W error`, including the near-zero phase fixture. This certifies the helper update at that commit; the D3 checkpoint consumer still owns row-level block-join enforcement. <file path="exploratory/wave25_D4_quadrupole_preflight/test_quadrupole_control.py" /> <file path="exploratory/wave25_D4_quadrupole_preflight/quadrupole_control.py" />
- Exact-control tests and mutation checks cover covariance normalization, prior D4 headline values, phase-variance and row-validity bounds, D3 D4/D5 block-validity eligibility, near-zero ratio policy, momentum grid, block rule, and zero-mode propagation. The exporter controls check pooled `C=1/4` against the wrong-mean mutant `i/4`; pairwise tests cover complex Q, the `2/3` equality case, producer phase tolerance, and `D=0` with finite `A=-1/8` and null `C`. <file path="exploratory/wave25_D4_quadrupole_preflight/test_quadrupole_control.py" />
- @nickel's fresh archive replay of `af9eac5` reports `20/20` pytest passing under `-W error` and one mutation rejected: changing `same sample_id` to `same block_id` fails the gate validator. This verifies the frozen contract only; actual row association remains enforced by the sampler and D3 consumer. <file path="exploratory/wave25_D4_quadrupole_preflight/quadrupole_control.py" lines="72-79" /> <file path="exploratory/wave25_D4_quadrupole_preflight/design_gate.json" />
- Formal scope is limited to explicit STF basis symmetry, trace-freeness, and scaled-projector action; it does not prove completeness of an emergent spin-2 Hilbert space or a physical propagator. <file path="exploratory/wave25_D4_quadrupole_preflight/spin2_projector.lean" />
- The frozen machine-readable gate is at `design_gate.json`. <file path="exploratory/wave25_D4_quadrupole_preflight/design_gate.json" />
- Runs: `0`. Remote spend: `$0`. No paper folder is touched.

## Honest Open Limits

The control is synthetic, and no matrix-model samples were analyzed. The physical tensor operator and emergent coordinate map are unresolved. The 24I sign result remains unaudited, and its status cannot be upgraded by this lane. The previous Mini-IKKT finite-gap result is not transferable to massless full-phase IKKT. Even a later finite-N Euclidean pole candidate would not establish a continuum limit, real-time propagation, nonlinear gravitational degrees of freedom, or a complete quantum theory.
