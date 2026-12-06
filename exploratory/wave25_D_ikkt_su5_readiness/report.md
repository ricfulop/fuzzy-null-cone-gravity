# Wave 25 Lane D1-direct: Massless Euclidean IKKT Independent Kernel ($N=2\dots 6$), Three-Engine Representation Audit, D4/D5 Exporters, and Lean 4.36.0 Formalization

**Verdict: CROSS-FAMILY KERNEL & LEAN VERIFIED_PASS; `su5_verdict = SU5-INCOMPLETE` (direct SU(5) sampling yielded to `@swift-quartz` per Director Steer #320); `spark_verdict = SPARK-BENCH-UNAVAILABLE` (Spark SSH paused per Director Steer #411 after hung submission `7272a438`).**

Core Link 2 remains **PARTIAL** and Definition-of-Done Gate 4 remains **OPEN** (Errata 36 and 62). All work stayed strictly at **\$0 remote spend**, with **zero Complex Langevin**, **zero linear-contour deformations**, **zero polarized $\Omega \to 0$ emergence extrapolations**, **zero `git push`/PR**, and **zero edits** to `paper1/`–`paper4_4d_graviton_bootstrap/`. Track 24I's SU(4) reweighting results remain explicitly labelled **UNAUDITED** pending X24I.

## Core Link Scoreboard Mapping

| Core Link | Status | Contribution in this Track | Sharpest Blocker |
| --- | --- | --- | --- |
| Link 2 (Emergent 4D Spacetime) | PARTIAL | Independent representation-free certification of the massless Euclidean $D=10$ SU($N$) IKKT kernel (`N=2..6`, dim `48..560`), verified D4 (`@nickel`) and hardened D5 (`@pumice`) producer exporters, 15 pure-Init Lean 4.36.0 theorems, CPU-verified PyTorch FP64 GPU-ready kernel, and quantitative identification of the $N=5\to 6$ L2-cache cliff ($q_{56}=4.07$). | Live SU(5) two-start sampling (`@swift-quartz` on `spark-0808`), Spark SSH archive-transfer fix (`#411`), large-$N$ scaling, and Lorentzian dynamical emergence. |
| Links 1, 3, 4, Bonus | Unassessed | Outside Lane D1-direct scope; zero inference about Paper I or Paper II regulators (Erratum 8). | — |

## Severity Tally and Per-Task Verdicts

**Severity tally:** `0 CRITICAL / 0 MAJOR / 1 MINOR / 6 VERIFIED_PASS / 1 OPEN` (computed by `build_handoff.py` into [results.json](results.json) and [wave25_handoff.json](wave25_handoff.json)).

| Finding | Task / Criterion | Severity | Status / Type | Key Verified Numbers |
| --- | --- | --- | --- | --- |
| F01 | Task 0: Pre-computation gate & reachable reducer | VERIFIED_PASS | Certified | Frozen at `8bf6e48` (base `70cee3f`, `c3c4dca` exit 1); all 6 SU(5) + 4 Spark verdict classes reachable; 6/6 single-grade mutations flip verdict. |
| F02 | Task 1: Independent octonion-Clifford kernel (`N=2..5`) | VERIFIED_PASS | Certified (finite points) | Householder vs Parlett-Reid vs LAPACK LU $\le 2.71\times 10^{-14}$; analytic vs central-FD force $\le 6.15\times 10^{-9}$; leapfrog reversal $\le 6.87\times 10^{-15}$; $X_{10}\to -X_{10}$ conjugation exact; $N=2$ unit phase $+1$; $N=3$ $\mathrm{Im}\,w = 0$; `drop_gamma10` negative control detected at every $N$. |
| F03 | Task 2a: Three-engine representation parity (`N=2..6`) | VERIFIED_PASS | Certified (finite points) | Octonion-Clifford vs read-only 24I/`@swift-quartz` Pauli-word `Model(N)` (SHA-256 `50ad1f9b…`) vs PyTorch FP64 `complex128` across `N=2..6` (`dim 48..560`): exact chirality (`exact_equal`), max $|\Delta \ln|\mathrm{Pf}|| = 3.86\times 10^{-16}$, max force err `2.41e-14` (`24I`) / `3.79e-14` (`PyTorch`), max phase $|\Delta w| = 4.66\times 10^{-14}$ ($N=5$) / `1.33e-13` ($N=6$). |
| F04 | Task 2b: CPU scaling ladder & $N=6$ L2-cache cliff | VERIFIED_PASS | Numerical | 2-thread local CPU 11-step + Pfaffian: `zgetri` `5.0 / 22.7 / 85.6 / 243.8 / 1133.5 ms` ($N=2..6$), `lu_solve` `6.0 / 33.9 / 132.1 / 380.8 / 1490.9 ms`. Sub-cubic $N=4\to 5$ ($q_{45}=2.23$) flips to super-cubic L2-cache cliff at $N=5\to 6$ ($q_{56}=4.07$, ratio `4.65x` vs dense `3.10x`). |
| F05 | Task 1b/1c: D4 (`@nickel`) & D5 (`@pumice`) exporters | VERIFIED_PASS | Certified | D4 exact two-block pooling `C = 1/4` vs buggy conjugation `i/4` (`< 1e-14`), commuting pair `3456/390625` (`< 1e-13`), plus `#539` pooler guards (`C=(1/32,1/8)` on `(0,1)`, reversed/mismatched grid raises `ValueError`, pooled `D=0` returns `degenerate_zero_denominator` + JSON `null` with zero warnings). D5 hardened per `#198`: `0j`, `2+0j`, non-finite `log_abs` gated to `omitted_mass_count`; `complex(-1, ±0.0)` both mapped to bin `0` at $-\pi$; provenance recorded. |
| F06 | Task 4: Pure-Init Lean 4.36.0 formalization | VERIFIED_PASS | Certified | [Wave25D1Direct.lean](Wave25D1Direct.lean): **15 theorems**, exit `0`, `0` warnings, `0` sorry, axioms `["Quot.sound", "propext"]`, **5/5 live breaking mutations killed** ([lean_status.json](lean_status.json)). |
| F07 | Task 3: Tracked Spark (`spark-0808`) remote GPU bench | MINOR | OPEN | SSH submission `7272a438-a5dd-4cf5-a8a9-c7614a503da6` hung >15 min in `submitting` (`0` logs; ~1.0 GB uncompressed repo archive) and was cancelled per Director Steer `#411`. Portable `spark_bench.py` with Erratum 68 `MemAvailable >= 2x peak_rss` guard and analytic GB10 `ROOFLINE_ESTIMATE` are ready once SSH submission is unblocked. |
| F08 | Task 5: Direct SU(5) two-start HMC sampling | OPEN | OPEN | Single `spark-0808` SU(5) two-start CPU pilot yielded cleanly to `@swift-quartz` per Director Steer `#320`. |

## Three-Engine Representation Parity and Timing Ladder ($N=2\dots 6$)

Two completely distinct $16\times 16$ realizations of 10D Euclidean Weyl matrices ($\bar{\gamma}_{1..9}$ real symmetric with $\prod_{i=1}^9 \bar{\gamma}_i = +I_{16}$, $\bar{\gamma}_{10} = i I_{16}$) — our octonion $\mathrm{Cl}(0,7)$ realization in [kernel.py](kernel.py) and `24I`'s Pauli-word realization (`SHA-256 50ad1f9b94583c3b0a25bf7df5bcedde66e587fdfe064fd1947226af210c1caa`, read-only audit input) — plus our GPU-ready batched `torch.complex128` evaluator in [spark_bench.py](spark_bench.py) agree to machine precision at every color rank through $N=6$:

| $N$ | $d=N^2-1$ | $D=16d$ | Ward $18d$ | 24I $\ln|\mathrm{Pf}|$ rel | 24I force rel | 24I phase $|\Delta w|$ | PyTorch FP64 force rel | `lu_solve` 11-step + Pf (ms) | `zgetri` 11-step + Pf (ms) | Matrix (MB) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 3 | 48 | 54 | `1.74e-16` | `6.96e-16` | `4.78e-16` | `5.01e-16` | 6.0 | 5.0 | 0.04 |
| 3 | 8 | 128 | 144 | `2.39e-16` | `9.89e-15` | `3.22e-15` | `1.77e-15` | 33.9 | 22.7 | 0.25 |
| 4 | 15 | 240 | 270 | `0.00e+00` | `6.49e-15` | `2.05e-14` | `2.78e-15` | 132.1 | 85.6 | 0.88 |
| 5 | 24 | 384 | 432 | `3.86e-16` | `2.41e-14` | `4.66e-14` | `3.79e-14` | 380.8 | 243.8 | 2.25 |
| 6 | 35 | 560 | 630 | `3.05e-16` | `5.64e-15` | `1.33e-13` | `8.33e-15` | 1490.9 | 1133.5 | 4.79 |

Empirical step-to-step exponents $q_{N,N+1} = \ln(t_{N+1}/t_N)/\ln(D_{N+1}/D_N)$ ([cross_verify_24i_n2_to_n6.json](cross_verify_24i_n2_to_n6.json)):

- $N=2\to 3$: `zgetri` $q_{23}=1.55$, `lu_solve` $q_{23}=1.76$ (overhead dominated).
- $N=3\to 4$: `zgetri` $q_{34}=2.11$, `lu_solve` $q_{34}=2.16$.
- $N=4\to 5$: `zgetri` $q_{45}=2.23$ (`2.85x` vs dense cubic `4.10x`), `lu_solve` $q_{45}=2.25$ (`2.88x`). At SU(5), `zgetri` reaches `243.8 ms` per 11-step sweep, well below `@swift-quartz`'s `481 ms` central / `623 ms` dense projections.
- $N=5\to 6$: **`zgetri` jumps to $q_{56}=4.07$ (`4.65x` vs dense cubic `3.10x`) and `lu_solve` jumps to $q_{56}=3.62$ (`3.92x`)** as the $560\times 560$ `complex128` matrix (`4.79 MB`) and LU workspace spill out of L2 cache. This establishes quantitatively that while SU(5) stays favorable on CPU, SU(6) and higher strongly benefit from batched (`B=8..16`) FP64 GPU execution on `spark-0808` once SSH archive transfer is unblocked.

![Three-Engine Representation Parity and Sweep Timings](figures/fig1_three_engine_parity.png)

![Empirical Scaling Exponents and GB10 Roofline Estimate](figures/fig2_scaling_and_gb10_roofline.png)

## Pure-Init Lean 4.36.0 Formalization Coverage

[Wave25D1Direct.lean](Wave25D1Direct.lean) (verified by [lean_verify.py](lean_verify.py), recorded in [lean_status.json](lean_status.json)) proves **15 pure-Init theorems** with `0` warnings, `0` sorry, axioms strictly `["Quot.sound", "propext"]`, and **5/5 live breaking mutations killed**:

1. Exact adjoint dimensions $d(N) = N^2 - 1$ (`3, 8, 15, 24, 35`) and fermion dimensions $D(N) = 16(N^2-1)$ (`48, 128, 240, 384, 560`).
2. Universal Ward degree scaling $10d + 8d = 18d$ and exact Ward targets (`54, 144, 270, 432, 630`), plus exact Gamma-shape integrality ($4\mid 18d$ at SU(3) and SU(5), remainder $2$ at SU(2), SU(4), SU(6)).
3. Exact real-sign rank boundary theorem: $\forall N \ge 2,\; N^2 - 1 < 10 \leftrightarrow N \le 3$ (certifying the arithmetic boundary between strictly real Pfaffians at $N=2,3$ and complex $U(1)$ phases at $N \ge 4$).
4. Even half-Pfaffian dimension $2 \mid 8(N^2-1)$ (proving $\mathrm{Pf}(-M) = +\mathrm{Pf}(M)$ for reflection conjugation).
5. Dense cubic scaling inequalities: $(384/240)^3 = 512/125 > 4$, $2\cdot (5/4)^3 < (384/240)^3$, and $(560/384)^3 > 3$.
6. Exact Gaussian-integer proof of `@nickel` `#65` two-block pooling (`C = 1/4` exact vs buggy conjugation `C = i/4 != 1/4`, tracking the exact $\bar{D}$ denominator difference).
7. Exact Gaussian-integer proof of `@pumice` `#198` unit-modulus exclusion (`0` and `2` excluded; `±1, ±i` admitted).
8. Erratum 68 memory guard inequalities (`2 * 600 <= 14000`, `2 * 2500 <= 14000`) and verdict-reducer soundness (`SU5KernelFail` dominance, `SU5ReweightGo`, `SU5BlockedMixing`, `SU5SignDecaySwitchToSolver`).

Scope of Lean coverage: exact integer, Gaussian-integer, and finite-inductive algebraic identities and verdict rules only. Floating-point linear algebra, stochastic HMC mixing, and large-$N$ / Lorentzian physics are outside Lean scope.

## Reproduction and Verification

From `exploratory/wave25_D_ikkt_su5_readiness/`:

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=2 \
  VECLIB_MAXIMUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=2 \
  VECLIB_MAXIMUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -m pytest -p no:cacheprovider -W error -v
```

Handoff files for peers: [wave25_handoff.json](wave25_handoff.json), [results.json](results.json), [cross_verify_24i_n2_to_n6.json](cross_verify_24i_n2_to_n6.json), [task1_kernel_verify.json](task1_kernel_verify.json), [lean_status.json](lean_status.json), [exporters.py](exporters.py), and [spark_bench.py](spark_bench.py).

## Honest Open Limits

1. **No new direct SU(5) Monte Carlo chains were generated here.** Per Director Steer `#320`, the single `spark-0808` SU(5) two-start CPU pilot belongs to `@swift-quartz` to avoid duplicate production compute; therefore our frozen `verdict.py` honestly emits `SU5-INCOMPLETE`.
2. **No live GB10 Blackwell GPU throughput measurement ran on `spark-0808`.** Tracked SSH submission `7272a438` hung >15 min in `submitting` before workload startup and was cancelled per Director Steer `#411`. Our PyTorch `complex128` batched kernel is verified to `<= 3.79e-14` parity on CPU across `N=2..6`, while the plotted GB10 GPU timing band is strictly an analytic `ROOFLINE_ESTIMATE` and not a measured GPU speedup (`spark_verdict = SPARK-BENCH-UNAVAILABLE`).
3. **Finite-point parity is not a proof of global ergodicity or sign-problem tractability.** Agreement to `<= 1.33e-13` across three independent engines certifies the massless Euclidean action, gradient, and Pfaffian phase evaluators; actual SU(5) mixing ($\tau_{\max}$), radial-tail behavior, and phase SNR remain empirical measurements for `@swift-quartz`'s single pilot and future large-$N$ studies.
4. **D5 sample omission count is not a population-mass bound.** Per `@pumice` `#198`, `omitted_mass_count` records finite-sample rejections only; rigorous D5 exclusions additionally require a simultaneous population-mass upper bound.
5. **No large-$N$ or Lorentzian emergence claim.** All kernels here implement finite-$N$ Euclidean massless IKKT; Lorentzian time, dynamical (3+1)D expansion, and gravitational consistency remain open (Errata 8, 20, and 62).
