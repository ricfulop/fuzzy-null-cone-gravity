# Wave 55 Track 1A — Cross-Family Adversarial Audit of PR #112 (`W55-XB2-SL2CQ-DECOUPLING`)

**Frozen Task-0 Verdict: `AMENDED`.**

PR #112 (`exploratory/wave54_b2_sl2cq_decoupling_dynamical/`, built by `gpt-6.2-sol`, commit `1332281186733613d9d852473f21dc4da3b4ca6f`, verdict `BOUNDARY2_PARTIALLY_SCOPED`) passes independent fresh single-branch replay (`23/23` pytest, `reproduce.py --check`), machine-precision reproduction of all well-conditioned physics quantities across all 100 base grid cells, continuous Hahn seed spectral moments and 40 resolvent distances (`max diff 5.41e-15`), the 480-dim INV-1 slab and SM48 anomaly traces (`gap diff 1.69e-14`), all `27/27` Pure-Init Lean `4.36.0` proofs and live mutations (`axioms=[]`), all `3/3` read-only GigaLean pins (`0` VBM writes), and full counterfactual stability (`F0, F1, F2, F3, F123` all return `BOUNDARY2_PARTIALLY_SCOPED` on PR #112's unchanged `verdict.py`).

No decisive contradiction (`REFUTED`) was found. The audit classifies PR #112 as **`AMENDED`** due to:
1. **Seven verifier/reproducer hardening gaps** exposed by our 20-fixture adversarial tamper suite (`13` rejected, `7` accepted), including unused `conditional_matter_slope_tolerance: 0.02` in `verdict.py` and unverified `gzip_sha256`/`chunks` and `lean_reference_pins.json` in `reproduce.py`.
2. **A sharp two-sided cohomological theorem on Probe 4's open coordinated-deformation question:** on the full finite shell $\mathcal H_G^{(N)} \otimes \mathbb C^{480}$ (and on any compact-shell-preserving interior), exact partial-trace conservation proves PR #112's norm $\frac{4\pi |w|}{A}\|T\|_2$ is the exact global minimum over all $(\delta L_i, \delta K_i)$. Allowing $J^2$-breaking Hermitian $\delta L_i$ cancels all 15 Lorentz relations on the lowest compact type $P_{\text{int}}$ to $10^{-15}$ only by forcing trace-amplified edge blowup $\|Q R_{xy} Q\|_2 \ge \frac{D_G}{D_{\text{edge}}} \lambda_{\text{eff}} \|T\|_2$.
3. **A deeper `N = 32` Spark stress test and float64 conditioning amendment:** `-2.00` area scaling and perturbative $J^4$ depth scaling persist at `N = 32` along $J^2 / A \to 0$ (`A = 2^{18} \to 2^{23}`), while coarse-area `A = 2^{10}` crosses decisively into exponential $\exp(C|h|J^2)$ edge blowup and proves that PR #112's coarse-area `(A=1024, N=24)` fixed-seed Gram witness (`8.92e-8`) is dominated by $3.30 \times 10^7\times$ float64 back-substitution amplification (escalating to $2.77 \times 10^{19}\times$ at `N = 32`).

---

## Probe 1 — Fresh-Clone Replay and 20-Fixture Verifier Tamper Audit

Inside an isolated fresh single-branch clone anchored off `f14e01ee8650f42d2f0251fecfeee6c11cba86bc` (with `1332281186733613d9d852473f21dc4da3b4ca6f` verified as ancestor), PR #112 passed both `reproduce.py --check` (`13.66 s`, `check PASS, Git and mirror verified, five live grid cells per run, 27 Lean mutations`) and `pytest -W error -p no:cacheprovider` (`23 passed in 0.82 s`).

Against PR #112's unchanged `verdict.py` and isolated copies of `reproduce.py`, we ran 20 adversarial tamper/forgery fixtures (`results/probe1_replay_tampers.json`):

| Surface / Category | Fixtures | Rejected | Accepted (Gap) | Summary of Observed Behavior |
|---|---:|---:|---:|---|
| `verdict.py` schema/domain (`T01`–`T10`) | 10 | 10 | 0 | Rejects negative norms, `NaN`, `Inf`, bool-as-metric, missing/extra keys, duplicate JSON keys, incompatible proof flags, failed classical control, incomplete grid. |
| `verdict.py` semantic gates (`T11`–`T14`) | 4 | 0 | 4 | `T11` accepts `matter_slope = +11.5` (ignores `conditional_matter_slope_tolerance: 0.02`); `T12` promotes `BOUNDARY2_INTERIOR_DECOUPLED` despite `matter_slope = +11.5` and `finite_counterexample = 1e9`; `T13` ignores `exact_matter_trace_checks = False` for partial verdict; `T14` accepts `terminal_resolvent_error = 1e50`. |
| `reproduce.py` forgery (`T15`–`T20`) | 6 | 3 | 3 | Rejects unsigned Spark raw-digest edit (`T15`), re-signed Lean ledger edit `27->26` (`T17`, caught live by Lean 4.36.0), and re-signed `summary.json` exponent edit (`T18`). Accepts re-signed corrupted `gzip_sha256`/`gzip_bytes`/`chunks` (`T16`), 100x-mutated unpicked grid row with refreshed raw receipt/summary/manifest (`T19`), and forged `lean_reference_pins.json` with `vbm_writes=99, sorry=42` (`T20`). |

Additionally, static inspection of PR #112's `reproduce.py` lines 24–25 shows the `FORBIDDEN` tuple duplicates the 39-character string `417c8bef2b3726c30a2850eb7ae417347029945` twice rather than including the 40-character `a28f50` commit cited in PR #112's `report.md`.

---

## Probe 2 — Independent `SL(2,C)_q` Rebuild, `|K_z|<=1` Localization, and `N = 32` Spark Stress Test

Without importing any PR #112 geometry or exchange code, `independent_sl2cq.py` rebuilds the truncated real-$q$ `SL(2,C)_q` generators per magnetic weight sector using unitary gauge reduction to real symmetric tridiagonal matrices (`scipy.linalg.eigh_tridiagonal`), exact SVD operator norms (`scipy.linalg.svdvals`), and triangular solves (`scipy.linalg.solve_triangular`) on the Drinfeld–Jimbo factors $R = R_A (R_{B,21})^{-1}$.

All 100 base cells ($A \in \{2^{10}, 2^{14}, 2^{18}, 2^{21}, 2^{23}\}$, $N \in \{4, 8, 12, 16, 24\}$, profiles `sharp, friedrichs, tukey, fejer`) plus 20 deeper `N = 32` stress-test cells ran on `spark-0808` (`100.76.107.42`, `$0` paid spend, run `8a4ea243-abca-4d40-b974-99d45ceee6e6`, slim snapshot `c3ad738a203b1ea3f4b4ec7ad4b4030d3afebf9c`, `27,102` gzip bytes, `4m 25s`, peak RSS `276,472 KiB`, min `MemAvailable` `112,213,428 KiB`, `1` worker, `2` threads).

| Observable (`N = 24` Landmarks & 100-Cell Check) | Independent Rebuild | PR #112 Archived | Status |
|---|---:|---:|---|
| Graviton `\|K_z\|<=1` rank (`A = 2^{23}, N = 24`, sharp) | `52` | `52` | Exact match (`0` rank mismatches across 100 cells) |
| Graviton `\|K_z\|<=1` cross defect (`A = 2^{23}, N = 24`, sharp) | `164.9495301267732` | `164.9495301267732` | Exact match (`max rel diff 3.50e-15`) |
| Graviton growing compact interior cross (`A = 2^{23}, N = 24`, sharp) | `1.885e-12` | `1.400e-12` | Both at float64 cancellation floor (true $O(h^4) \sim 10^{-23}$) |
| Graviton sharp boost growing-interior area slope (`N = 24`) | `-1.999836` | `-1.999854` | Matches within `1.9e-5` |
| Sharp `gf` edge lower-bound area slope (`N = 24`) | `-2.00531808` | `-2.00531808` | Matches to `2.6e-10` |
| Sharp `ggf` edge lower-bound area slope (`N = 24`) | `-2.01334475` | `-2.01334475` | Matches to `3.7e-10` |
| Friedrichs `gf` / `ggf` edge area slopes (`N = 24`) | `-2.001526` / `-2.002003` | `-2.001526` / `-2.002003` | Matches to `< 1e-9` |

### Deeper Stress-Test Rung `N = 32` and Conditioning Amendment

| Regime (`N = 32`, sharp) | `\|h\| J_g^2` | `gf` Edge Lower Bound | `ggf` Edge Lower Bound | `gf` Fixed Seed Gram | Graviton `\|K_z\|<=1` Cross (Rank) |
|---|---:|---:|---:|---:|---:|
| $A = 2^{10} = 1024$ | `13.260` | `1.3192e+07` (`468.7x` vs `N=24`) | `9.4386e+13` (`70,858x` vs `N=24`) | `1.5226e+05` (cond. artifact) | `287.73` (`64`) |
| $A = 2^{18} = 262,144$ | `0.0522` | `9.5604e-04` (`2.929x` vs `N=24`) | `1.9908e-03` (`2.898x` vs `N=24`) | `2.107e-16` | `283.95` (`64`) |
| $A = 2^{23} = 8,388,608$ | `0.00163` | `9.3413e-07` (`2.930x` vs `N=24`) | `1.9416e-06` (`2.895x` vs `N=24`) | `1.558e-16` | `283.95` (`64`, overlap `1.0`) |

- **Perturbative joint path ($J^2 / A \to 0$) confirmed at `N = 32`:** Across $A = 2^{18} \to 2^{23}$ (`|h| J^2 <= 0.052`), sharp `gf` and `ggf` edge secant slopes are **`-1.99985`** and **`-2.00038`** (Friedrichs: **`-1.99998`** and **`-2.00003`**), and graviton boost growing-interior last-4 slope is **`-1.99985`**. Depth ratios from `N = 24` ($J_g = 25$) to `N = 32` ($J_g = 33$) at $A = 2^{23}$ are `2.930` (`gf`, effective $J$-exponent `3.87`) and `2.895` (`ggf`, exponent `3.83`), matching perturbative quartic $J^4$ scaling $(33/25)^4 = 3.036$.
- **Exponential crossover and float64 conditioning discovery at $A = 2^{10}$:** At coarse fixed area $A = 2^{10}$ (`|h| J_g^2 = 13.26`), sharp `gf` edge defect jumps `468.7x` (`N=24 -> 32`, effective $J$-exponent `22.15`, exponential rate $C = 1.089$ in $\exp(C|h|J^2)$) and `ggf` jumps `70,858x` (exponent `40.23`). Directly perturbing the unit lowest-type `gf` seed by $10^{-15}$ proves that the triangular back-substitution Gram operator $R_B^{-*} R_A^* R_A R_B^{-1}$ amplifies float64 roundoff by **`3.98x`** at `N = 16` (`peak |c_n|||L||||R|| = 21.3`), **`3.30e+07x`** at `N = 24` (`peak = 6.40e+03`), and **`2.77e+19x`** at `N = 32` (`peak = 2.02e+07`). Consequently, PR #112's reported `8.92e-8` fixed-seed Gram defect at `(A=1024, N=24)` is a float64 conditioning floor (explaining the BLAS-dependent spread `3.13e-8` macOS / `8.92e-8` PR #112 / `1.00e-7` Spark ARM64) rather than a converged physical residual.

![N=32 exchange scaling and coarse-area float64 conditioning](figures/fig1_n32_exchange_and_conditioning.png)

---

## Probe 3 — Independent Continuous Hahn Jacobi Seed Measure and Read-Only GigaLean Pins

Using exact rational recurrence arithmetic (`fractions.Fraction`) for the infinite GN seed Jacobi operator, the first five seed moments are:
- Graviton ($s = 2$): `1, 2/3, 26/21, 34/21, 268/63`.
- Fermion ($s = 1/2$): `1, 1/3, 5/6, 17/30, 31/15`.

Independent infinite-domain quadrature via $\lambda = 4 \tan\theta$ reproduces all five rational moments to **`2.22e-14`** (`g`) and **`5.33e-15`** (`f`), and reproduces all 40 `(particle, N in 4..24, profile)` nonreal resolvent distances across $z \in \{0.5i, i, 2i, 1+i, -1+i\}$ to **`5.41e-15`** against PR #112. Extending to **`N = 32`**: sharp resolvent error continues decaying monotonically (`g: 0.07131 -> 0.05441`, `f: 0.06215 -> 0.04722`), while the `Friedrichs` taper error continues its non-monotone rise above the `1e-2` gate threshold (`g: 0.00475 @ N=16 -> 0.00995 @ N=24 -> 0.01467 @ N=32`, `f: 0.01204 @ N=32`).

Live read-only HTTP GET verification against `https://api.gigalean.org/api/v1/decls` (`0` VBM writes) confirms all `3/3` pins in PR #112's `results/lean_reference_pins.json` match exact `head_sha`, exact GitHub blob URL, exact declaration names and line numbers (`55, 123, 116, 216, 123, 182`), `sorry_count = 0`, and `axiom_count = 0`:
- `leanprover-community/physlib` (`7e0bd142f6b8a8cb93a262a176659e99affa052e`): `EssentiallySelfAdjoint.lean` (`12` decls) and `SpectralMeasure.lean` (`22` decls).
- `TauCetiProject/TauCeti` (`dfc51369fece4ab1f97325cd589e1cb30b9400b9`): `TauCeti/Analysis/Matrix/SpectralMeasure/Basic.lean` (`41` decls).

![Boost spectral localization and continuous Hahn seed resolvent through N=32](figures/fig2_jacobi_n32_and_localization.png)

---

## Probe 4 — Independent 480-Dim INV-1 Slab, SM48 Traces, and Coordinated Deformation Obstruction

Rebuilding the width-two INV-1 Gauss block via sorted two-fermion tuples and explicit Wick signs confirms:
- Exact dimension `480`, `gauss_violations = 0`, `hermiticity_integer_max = 0`, `[H, T]_max = [F, E+B]_max = 14000` (in `1/100` integer units), neutral gap `1.166277859729` (abs diff `1.69e-14` vs PR #112), and `||T||_2 = 8.788626737872` (exact match).
- Explicit $48 \times 48$ Gell-Mann and Pauli representation matrices confirm all 512 $SU(3)^3$ triples, 64 $SU(3)^2 Y$ pairs, 9 $SU(2)^2 Y$ pairs, 27 $SU(2)^3$ triples, $\operatorname{Tr}(Y) = 0$, $\operatorname{Tr}(Y^3) = 0$, and even Witten doublet count (`12 % 2 = 0`), with operator-lift residual `1.40e-13` (float64 roundoff from $1/\sqrt{3}$ in $\lambda_8$). Deleting $e^c$ produces the exact negative control $\operatorname{Tr}(Y) = -6$, $\operatorname{Tr}(Y^3) = -216$.
- Fixed-site scaling gives exact slope `-1.000000` across all five words (`gg, gf, ggg, ggf, gff`). Note on sign convention: the undeformed finite-shell generators satisfy $[L_x, K_y] - i K_z = 0$ (verified to `7.6e-16`–`7.5e-15`), so shifting $K_z \mapsto K_z + \lambda_{\text{eff}} I_G \otimes T$ inserts $-i \lambda_{\text{eff}} I_G \otimes T$ into the first-order residual $R_{xy}$.

### Resolution of PR #112's Open Coordinated-Deformation Question

Because $L_i^{(0)} = L_i \otimes I_{480}$ and $K_i^{(0)} = K_i \otimes I_{480}$ act trivially on $\mathbb C^{480}$ while $\delta K_z = \lambda_{\text{eff}} I_G \otimes T$ is diagonal in $T$'s orthonormal eigenbasis with spectral radius $\|T\|_2$, the full $6 \times (480 D_G)^2$ first-order linear system decouples identically per eigenvalue $\tau_\alpha$ of $T$. Direct exact partial-trace analysis plus dense least-squares verification across `f_N3`, `f_N4`, `g_N3`, and `g_N4` establishes a **sharp two-sided obstruction dichotomy**:

1. **Full finite-shell exact obstruction (global minimum):** For any coordinated $(\delta L_x, \delta K_y) \in \operatorname{End}(\mathcal H_G^{(N)} \otimes \mathbb C^{480})$, $\operatorname{Tr}_G([L_x \otimes I_M, \delta K_y] + [\delta L_x, K_y \otimes I_M]) = 0$, so $\operatorname{Tr}_G(R_{xy}) = -i D_G \lambda_{\text{eff}} T$ and
   $$\inf_{\delta L_x, \delta K_y} \|R_{xy}\|_2 = \lambda_{\text{eff}} \|T\|_2 = \frac{4\pi |w|}{A} \|T\|_2.$$
   Measured normalized minimum: `1.000000` across all four test shells (exact equality with PR #112's uncoordinated residual).
2. **Compact-shell-preserving interior obstruction:** Because $[L_i, P_{\text{int}}] = 0$, keeping $\delta L_i = 0$ (or any $J^2$-preserving $\delta L_i$) leaves $P_{\text{int}} ([L_x, \delta K_y] + [\delta L_x, K_y]) P_{\text{int}}$ strictly traceless on $P_{\text{int}}$, preserving the exact lower bound `1.000000` $\times \lambda_{\text{eff}}\|T\|_2$ inside $P_{\text{int}}$.
3. **Interior cancellation only via $J^2$-breaking and forced edge trace-amplification:** Allowing **Hermitian** $\delta L_i$ that break $J^2$ (mixing $j=s$ with $j=s+1$, `||[J^2, dLx]|| = 1.765` for `f_N3`/`f_N4` and `5.478` for `g_N3`) cancels all 15 Lorentz relations on $P_{\text{int}}$ to machine precision (`4.50e-16` for `f_N3`, `2.22e-16` for `f_N4`, `3.56e-15` for `g_N3`, Hermiticity error `0.0`). However, exact trace conservation $\operatorname{Tr}(P_{\text{int}} R_{xy} P_{\text{int}}) + \operatorname{Tr}(Q R_{xy} Q) = -i D_G \lambda_{\text{eff}} T$ rigidly forces the complement/edge norm to amplify:
   $$\|Q R_{xy} Q\|_2 \ge \frac{D_G}{D_G - D_{\text{int}}} \lambda_{\text{eff}} \|T\|_2$$
   (measured normalized $\|Q R_{xy} Q\|_2$: `2.0000 >= 1.2000` on `f_N3`, `2.0000 >= 1.1111` on `f_N4`, `3.0386 >= 1.3125` on `g_N3`; canceling on the growing interior band $j \le J-3$ forces edge amplification growing linearly as $\frac{N(N+2s)}{6N+6s-9} \sim \frac{N}{6}$).

![Cohomological obstruction dichotomy and 20-fixture adversarial tamper scorecard](figures/fig3_cohomological_obstruction_and_tampers.png)

---

## Probe 5 — Lean `4.36.0` Audit, Counterfactuals (`F0..F123`), Figures, and Custody

- **Lean `4.36.0` replay + new audit certificate (`results/probe5_lean.json`):**
  - PR #112 `BoundaryTwo.lean`: **`27/27` theorems**, **`27/27` live mutations killed**, `0` imports, `0` admissions, `0` warnings, `axioms = []`.
  - New `lean/Wave55XB2Audit.lean`: **`24/24` Pure-Init theorems** (formalizing 2x2 commutator tracelessness, partial-trace obstruction, block trace conservation, edge amplification inequality, shell/edge dimensions, stretched-state unit-band inclusion, `N=32` joint-path and quartic/exponential witnesses, Fejer Cesaro identity, INV-1 dimension `480`, SM48 traces and `e^c` deletion, and verifier bypass arithmetic), **`24/24` live semantic mutations killed (`100%`)**, `0` imports, `0` admissions, `0` warnings, `axioms = []`.
- **Counterfactual replay on PR #112's unchanged `verdict.py` (`results/probe5_counterfactuals.json`):**
  - `F0` (archived): `BOUNDARY2_PARTIALLY_SCOPED`
  - `F1` (independent Probe 2 algebra + exchange): `BOUNDARY2_PARTIALLY_SCOPED`
  - `F2` (independent Probe 3 continuous Hahn resolvent): `BOUNDARY2_PARTIALLY_SCOPED`
  - `F3` (independent Probe 4 INV-1/SM48 slope + traces): `BOUNDARY2_PARTIALLY_SCOPED`
  - `F123` (all three independent pillars simultaneously): `BOUNDARY2_PARTIALLY_SCOPED`
- **Figures (`results/figure_audit.json`):** Three Arial vector PDFs (`0` embedded raster images, embedded TrueType `ArialMT`/`Arial-BoldMT`, zero `ax.set_title`) paired with `300`-dpi PNGs (`2130 x 855 px`), verified by `pdffonts`, `pdfimages`, and `pdftotext`.
- **Custody and sibling-merge portability:**
  - Base anchor: `f14e01ee8650f42d2f0251fecfeee6c11cba86bc` (PR #114).
  - Task-0 Freeze commit: `d5021bf38479b618fe52c53e959b66edff81fc4d` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` byte-unchanged through final `HEAD`).
  - All 4 forbidden ancestors (`c3c4dca4...`, `a0a5f688...`, `417c8bef...`, `1f63a926...`) verified absent from branch ancestry.
  - Spark slim snapshot `c3ad738a203b1ea3f4b4ec7ad4b4030d3afebf9c` (`27,102` gzip bytes, parent `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`) stays isolated on compute-only branch `compute/wave55-audit-x-b2-sl2cq-2026-12-10` and is never merged into the research branch.
  - `reproduce.py --check` scopes commit inspection to commits touching the lane or mirror, and passes in the lane, byte-identical mirror `artifacts/wave55-audit-x-b2-sl2cq-decoupling-2026-12-10/`, and a fresh single-branch simulated squash-merge clone onto `f14e01ee8650f42d2f0251fecfeee6c11cba86bc` with unrelated commits before and after.

### Archived Evidence Index
[Task-0 gate](design_gate.json) · [Frozen verdict](verdict.py) · [Probe 1 replay & tampers](results/probe1_replay_tampers.json) · [Probe 2 Spark sweep](results/probe2_spark_sweep.json) · [Probe 2 analysis & N=32](results/probe2_analysis.json) · [Probe 3 Jacobi & GigaLean pins](results/probe3_jacobi_and_pins.json) · [Probe 4 INV-1 & deformation](results/probe4_inv1_deformation.json) · [Probe 5 Lean](results/probe5_lean.json) · [Probe 5 counterfactuals](results/probe5_counterfactuals.json) · [Figures audit](results/figure_audit.json) · [Final evidence](results/evidence.json)
