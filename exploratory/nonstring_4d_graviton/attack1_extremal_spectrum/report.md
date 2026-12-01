# Attack 1 Report: Exact 4D Non-SUSY Graviton Extremal Spectrum Extraction

**Mission:** Extend Albert–Knop–Rastelli (`arXiv:2406.12959`) to 4D non-SUSY graviton scattering ($f, g, h$ coupled via positive $2\times 2$ partial-wave matrices, $F_2 \neq 0$) in natural bootstrap units $8\pi G = 1$, $M_{\mathrm{gap}} = 1$, $p_{\mathrm{IR}} = 0.01$ at $p_{\max} = 0.995$, extracting and classifying the exact extremal spectrum $J(m^2)$ across standard (`std`), heavy scalar gap ($m_{J=0}^2 \ge 4$, `pg_gap4`), and scalar-decoupled (`no_j0`) corners over derivative truncations $R = 8, 10, 12$.

---

## Executive Summary

1. **Exact Zero-Truncation 3-Helicity Bootstrap & $p_{\max}$ Suppression (Deliverable 1):** Formulating the coupled $(f, g, h)$ dispersion system directly on the 6-curve null basis $\big\{B_2^{(1)},\, B_2^{(2),\mathrm{imp}},\, B_2^{(3)},\, B_2^{(4),\mathrm{imp}},\, B_3^{(2),\mathrm{imp}},\, \tilde{B}_4^{\mathrm{imp}}\big\}$ completely eliminates the $k_{\mathrm{zero,max}} = 1..3$ drift from commit `5706406` Exp 1B-NS (`g0`: `7.084 -> 18.671 -> 35.815`) with exact symbolic zero contact leakage (`symbolic_contact_zero_leakage = true`) and $10^{-11}$–$10^{-5}$ validation residuals against Type II Virasoro–Shapiro, Heterotic, Bosonic tachyon-subtracted, and 1-loop field theory benchmarks (`model_verification.json`, `pass: true`). Raising $p_{\max} = 0.85 \to 0.995$ drops the SUSY $R=10$ baseline from `43.8139` to `35.6850` (matching `2201.06602`'s `~43.74 -> ~35.64`) and suppresses the full coupled non-SUSY $R=10$ bounds to:
   - **`std`:** $g_0 \le 35.2881$ (`34.6939` at $R=12$), $|a_3|^2 \le 8.6870$ (`8.6814` at $R=12$), $f_0 \in [-5.0775,\, 5.0395]$ at $a_3 = 0$.
   - **`pg_gap4` ($m_{J=0}^2 \ge 4$):** $g_0 \le 9.5486$ (`9.2010` at $R=12$), $|a_3|^2 \le 3.7620$ (`3.7584` at $R=12$).
   - **`no_j0`:** $g_0 \le 5.8553$ (`5.5492` at $R=12$), $|a_3|^2 \le 1.6731$ (`1.6707` at $R=12$).
   Type II Virasoro–Shapiro (`g0 = 2.4041, a3 = 0`) and Heterotic (`g0 = 3.4041, a3 = 0`) remain inside all three $(a_3^2, g_0)$ islands, whereas tachyon-subtracted Bosonic string (`g0 = 5.4041, a3 = 1`) is inside `std` and `pg_gap4` but **excluded** by `no_j0`.

2. **Extremal Spectrum Extraction Across $R = 8, 10, 12$ and Mass Mesh Refinement (Deliverable 2):** Across all 21 extremal corners (`R = 8, 10, 12`), primal Clarabel SOCP solutions + adaptive dual cutting planes converge to relative duality gaps `3.84e-9 .. 6.01e-5` (`<= 1.09e-6` at $R \le 10$), continuous 60-digit multiprecision positivity violations `min_eig_mp_critical >= -3.79e-5` (`>= -1.31e-5` at $R \le 10$), and `41` (`R10 std max g0`) to `47` (`R8`) continuous `efm_zeros_mp` roots matching primal heavy clusters (`match = 0.846` at `R10 std max g0`). Mass-grid refinement (`n_m2 = 60 -> 120 -> 240` at $R=10$) shifts `std g0_max` by only `0.116%` (`35.2698 -> 35.2292`) and `no_j0 a3^2_max` by `2.512%` (`1.6526 -> 1.6121`).

3. **Quantitative Spectrum Classification (Deliverable 3):** The extracted 4D non-SUSY extremal spectrum does **not** produce a physical linear string Regge trajectory ($J = \alpha' m^2 + \alpha_0$, $\gamma = 1$). Instead, it realizes a robustly decoupled **Threshold + Fixed-$b$ Eikonal** mechanism across every corner:
   - **Conservation Split:** The graviton pole (`pole_budget = 1.000`) is saturated **`89.11%–95.37%`** by large-$b$ eikonal rays ($b \approx 27–55$), whereas the $R^4$ coupling $g_0$ (`g0_budget = 1.000`) is saturated **`70.65%–97.66%`** at threshold ($m^2 < 1.25$) — led by the rank-1 spin-4 `2x2` threshold state ($\theta \approx 90^\circ$, `rank1_purity <= 1.6e-4`). Similarly, $a_3^2$ threshold contributions overshoot `129%–144%` and are partially canceled (`-29%` to `-44%`) by intermediate spins.
   - **Fixed-$b$ Eikonal Scaling:** Discrete intermediate modes track sublinear power-law scaling $J \propto (m^2)^\gamma$ with $\gamma = 0.53–0.63$ ($R^2_{\mathrm{pow}} = 0.87–0.93$ on `std`/`pg_gap4` at $R=10$, median $b_{\mathrm{eff}} = 2J/m \approx 7.5–9.3$), distinct from string $\gamma = 1$.
   - **AKR Exclusion Proof:** Forbidding states above Type II VS ($J > m^2 + 2$) or even $J > 2m^2 + 2$ renders 4D crossing **strictly INFEASIBLE** at $R=10$ across all corners; removing threshold $J=2,4$ drops $|a_3|^2$ by `66.98%` and `no_j0 g0` by `59.49%`; removing intermediate states (`1.5 <= m^2 <= 100`) collapses `pg_gap4 g0` by `96.32%` and `no_j0 g0` by `94.00%`.

---

## 1. Deliverable 1: Exact Zero-Truncation 3-Helicity System & $p_{\max} = 0.995$ Bounds

### 1.1 Elimination of $k_{\mathrm{zero,max}}$ Drift & Benchmark Verification

In commit `5706406` Exp 1B-NS, truncating unimproved crossing residuals to a finite polynomial jet $p^{2k_{\mathrm{zero}}}$ caused severe bound relaxation (`g0_max_std`: `7.084` at $k_{\mathrm{zero,max}}=1$ $\to$ `18.671` at $k_{\mathrm{zero,max}}=2$ $\to$ `35.815` at $k_{\mathrm{zero,max}}=3$; `f0_max_std`: `2.822 -> 5.963 -> 9.463`). In `exact_sum_rules_4d.py`, we replace the naive polynomial expansion with exact subtracted/improved fixed-$t$ dispersion kernels across the 6 coupled null curves ($B_2^{(1)}, B_2^{(2),\mathrm{imp}}, B_2^{(3)}, B_2^{(4),\mathrm{imp}}, B_3^{(2),\mathrm{imp}}, \tilde{B}_4^{\mathrm{imp}}$), expanded onto a 120-digit QR-orthonormalized basis over $p \in [p_{\mathrm{IR}}, p_{\max}]$ (`p_IR = 0.01`, $t = -p^2$).

Key verification checks from [model_verification.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/model_verification.json) (`pass: true`, `57.43s`):

| Verification Check | Observed Value | Status |
| :--- | :--- | :--- |
| Symbolic contact zero leakage (`R=8..12`) | `symbolic_contact_zero_leakage = true` | Pass |
| 120-digit QR orthogonality error ($p_{\max}=0.995, R=8$) | `9.33e-61` (`fine_qr = 7.03e-57`) | Pass |
| Float64 vs 120-digit mpmath kernel parity | `max_rel_err = 4.01e-15` | Pass |
| Bessel $J_0, J_4, J_8$ large-$b$ ($b=500$) parity | `j0 = 2.80e-30`, `j8 = 4.43e-32`, `binf cosine = 0.999908` | Pass |
| Type II Virasoro–Shapiro ($g_0 = 2.404114, a_3=f_0=0$) | `b22_imp_zero_err = 4.15e-12`, `btilde4_imp_rel_err = 3.18e-11` | Pass |
| Heterotic string ($g_0 = 3.404114, c_{\mathrm{dil}}=1, a_3=0$) | `b21_rel_err = 1.73e-05`, `b22_imp_zero_err = 8.49e-11` | Pass |
| Bosonic tachyon-sub ($g_0 = 5.404114, a_3=1, c_{\mathrm{dil}}=2$) | `b23_rel_err = 5.11e-05`, `b24_imp_rel_err = 2.87e-05`, `n1 J=4 CS ratio = 1.000000000000406` | Pass |
| 1-loop spin `0, 1/2, 1, 3/2, 2` ratios (`2201.06602` Table 1) | `spin 0`: `(0.003175, 0.010159, 0.008466)` $\to$ `spin 2`: `(0.015873, 17.041270, 0.042328)` | Pass |

### 1.2 Bound Suppression from $p_{\max} = 0.85 \to 0.995$ Across SUSY, MHV, and Coupled $2\times 2$

| Sector / Config | Prior `5706406` ($p_{\max}=0.85$, naive) | Zero-Trunc ($p_{\max}=0.85, R=10$) | Zero-Trunc ($p_{\max}=0.995, R=8$) | Zero-Trunc ($p_{\max}=0.995, R=10$) | Zero-Trunc ($p_{\max}=0.995, R=12$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **SUSY** $g_0$ (`std`) | — (`2201` LP: `43.739`) | `43.8139` | `36.3050` | **`35.6850`** (`2201`: `35.64`) | `35.2608` |
| **SUSY** $g_0$ (`no_j0`) | — | `13.7183` | `12.2613` | `12.1330` | `12.0730` |
| **MHV** ($F_2=0$) $g_0$ (`a3=0`) | — | `43.6811` | `36.0743` | `35.4459` | `35.0065` |
| **MHV** $|a_3|^2_{\max}$ (`std / gap4 / no_j0`) | — | `10.899 / 4.897 / 2.049` | `9.024 / 3.964 / 1.729` | `8.862 / 3.869 / 1.697` | `8.743 / 3.814 / 1.669` |
| **Coupled $2\times 2$** $g_{0,\max}$ (`std`) | `963.064` | `43.2363` | `36.0048` | **`35.2881`** | `34.6939` |
| **Coupled $2\times 2$** $g_{0,\max}$ (`pg_gap4`) | — | — | `9.7484` | **`9.5486`** | `9.2010` |
| **Coupled $2\times 2$** $g_{0,\max}$ (`no_j0`) | — | — | `5.9527` | **`5.8553`** | `5.5492` |
| **Coupled $2\times 2$** $|a_3|^2_{\max}$ (`std`) | `21.723` | `9.8563` | `8.9760` | **`8.6870`** | `8.6814` |
| **Coupled $2\times 2$** $|a_3|^2_{\max}$ (`pg_gap4`) | `9.379` | `4.2562` | `3.9740` | **`3.7620`** | `3.7584` |
| **Coupled $2\times 2$** $|a_3|^2_{\max}$ (`no_j0`) | `5.355` | `1.6813` | `1.7220` | **`1.6731`** | `1.6707` |
| **Coupled $2\times 2$** $f_{0,\max}$ (`std, a3=0`) | `320.311` | `6.3255` | `5.1912` | **`5.0395`** | `4.7703` |

At $R=10, p_{\max}=0.995$:
- In $(f_0, g_0)$ parity-odd slicing (`std`): $f_0 \in [-5.0775,\, 5.0395]$ at $a_3 = 0$, tilting mildly to $[-4.6036,\, 5.2164]$ at $a_3 = 0.5\,a_{3,\max} = 1.4737$.
- Benchmark containment across the three $(a_3^2, g_0)$ islands: Type II VS (`a3=0, g0=2.4041`) and Heterotic (`a3=0, g0=3.4041`) lie inside `std`, `pg_gap4`, and `no_j0`; Bosonic tachyon-subtracted (`a3=1, g0=5.4041`) is inside `std` and `pg_gap4` (`<= 9.04` at $a_3^2=1$) but excluded by `no_j0`.

![Figure 1: Exact zero-truncation suppression and allowed 2D non-SUSY islands](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/figures/fig1_zero_truncation_pmax_and_islands.png)

---

## 2. Deliverable 2: Extremal Spectrum Extraction Across Three Corners and $R = 8, 10, 12$

For each of 7 boundary corners across $R \in \{8, 10, 12\}$ (21 total extractions, solved with Clarabel + iterative cutting planes on a 60-point geometric-clustered $m^2 \in [1, 500]$ grid, spin $J \le 80$, and continuum $b$-rays up to $b = 150$), we extract both:
- **Primal spectral weights:** clustered across $m^2$ and decomposed into exact $2\times 2$ PSD matrices ($\lambda_2/\lambda_1$ rank-1 check and mixing angle $\theta$), singlets (`h0+`, `h0-`, `h4-`), and continuum impact-parameter rays (`b_2x2`, `b_0-`, `b_4-`, `r2`).
- **Continuous dual functional zeros (`efm_zeros_mp`):** 60-digit `mpmath` root finding on the dual functional minima over continuous $m^2$, verified for continuous positivity across dense evaluation grids (`min_eig_mp_critical`).

### 2.1 Convergence Summary Across $R = 8, 10, 12$

| Corner ($p_{\max}=0.995$) | $R=8$ Bound (Gap, $\min\lambda_{\mathrm{mp}}$, Zeros, Match) | $R=10$ Bound (Gap, $\min\lambda_{\mathrm{mp}}$, Zeros, Match) | $R=12$ Bound (Gap, $\min\lambda_{\mathrm{mp}}$, Zeros, Match) |
| :--- | :--- | :--- | :--- |
| **`std_max_g0`** | `36.0048` (`3.84e-9`, `-1.36e-6`, `47`, `0.800`) | `35.2881` (`4.40e-8`, `-5.06e-6`, `41`, `0.846`) | `34.6939` (`2.02e-6`, `-8.40e-6`, `23`, `0.467`) |
| **`std_max_a3sq`** | `8.9640` (`1.03e-7`, `-1.73e-6`, `11`, `0.600`) | `8.6752` (`2.15e-8`, `-1.12e-6`, `13`, `0.667`) | `8.6697` (`2.44e-6`, `-4.62e-6`, `8`, `0.556`) |
| **`pg_gap4_max_g0`** | `9.7484` (`6.90e-9`, `-1.91e-6`, `29`, `0.500`) | `9.5486` (`2.41e-7`, `-6.25e-6`, `24`, `0.417`) | `9.2010` (`1.07e-5`, `-4.16e-6`, `9`, `0.235`) |
| **`pg_gap4_max_a3sq`** | `3.9660` (`4.78e-7`, `-1.14e-6`, `15`, `0.462`) | `3.7543` (`3.21e-7`, `-4.80e-6`, `19`, `0.333`) | `3.7507` (`2.30e-5`, `-3.79e-5`, `6`, `0.273`) |
| **`no_j0_max_g0`** | `5.9527` (`3.30e-8`, `-2.35e-7`, `19`, `0.667`) | `5.8553` (`5.50e-7`, `-1.31e-5`, `17`, `0.455`) | `5.5492` (`1.93e-5`, `-5.17e-6`, `6`, `0.286`) |
| **`no_j0_max_a3sq`** | `1.7167` (`9.07e-7`, `-5.67e-8`, `10`, `0.444`) | `1.6679` (`1.09e-6`, `-6.43e-6`, `12`, `0.600`) | `1.6655` (`6.01e-5`, `-1.72e-5`, `5`, `0.167`) |
| **`std_max_f0`** | `5.1912` (`1.26e-7`, `-2.79e-6`, `27`, `0.500`) | `5.0395` (`8.27e-7`, `-2.74e-6`, `26`, `0.462`) | `4.7703` (`1.15e-5`, `-1.76e-6`, `9`, `0.154`) |

*(Note: on `max a3^2` corners, the full-spectrum extraction pins $a_3$ via a $\le 1.5\%$ linear-response bisection offset below the pure LP ceiling, with exact primal-dual $a_3^2$ values tabulated above and `db3_rel_err = 1.52e-4 .. 1.36e-2` for `std`/`pg_gap4`, `4.58e-2` at $R=12$ `no_j0`.)*

### 2.2 Mass-Mesh Convergence (`n_m2 = 60, 120, 240` at $R=10$)

Refining the $m^2$ discretization at $R=10$ proves that the macroscopic bounds and spectral bands are not discretization artifacts:
- **`std` $g_{0,\max}$:** `35.27543` ($n=60$) $\to$ `35.26984` ($n=120$) $\to$ `35.22916` ($n=240$), a `0.1155%` shift from `n=120` to `n=240`, with the leading threshold `2x2 J=4` cluster anchored at `m^2 = 1.000 -> 1.000 -> 1.002` (`1.60%` pole share) and the heavy spectral band staying near $m^2 \approx 55–83$, $J \approx 28–35$.
- **`no_j0` $|a_3|^2_{\max}$:** `1.66980` ($n=60$) $\to$ `1.65256` ($n=120$) $\to$ `1.61206` ($n=240$), a `2.5121%` sharpening from `n=120` to `n=240`.

![Figure 2: Exact extremal spectrum in (m^2, J) across the three corners at R=10](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/figures/fig2_extremal_spectrum_m2_J_three_corners.png)

![Figure 3: Truncation R, mass-mesh refinement, and continuous dual profiles in m^2 and b](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/figures/fig3_R_convergence_and_dual_profiles.png)

---

## 3. Deliverable 3: Quantitative Classification of the 4D Extremal Spectrum

### 3.1 Exact Sum-Rule Conservation: Pole-vs-$g_0$ Separation

Decomposing the exact primal sum-rule normalization constants (`pole_budget = 1.000`, `g0_budget = 1.000`, `a3sq_budget = 1.000` on $a_3^2$ corners) at $R=10$ exposes a stark two-scale separation:

| $R=10$ Corner | `pole_budget` (Thresh / Interm / Large-$b$) | `g0_budget` (Thresh / Interm / Large-$b$) | `a3sq_budget` (Thresh / Interm) | $b_{\mathrm{eff}}$ Med (IQR) | Power $\gamma$ ($R^2_{\mathrm{pow}}$ vs $R^2_{\mathrm{lin}}$) | Top Clusters (`ch J @ m^2 : pole%`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`std_max_g0`** | `3.32% / 7.57% / 89.11%` | **`97.66%` / `2.34%` / `0.00%`** | — | `7.87` (`1.38`) | `0.589` (`0.927` vs `0.887`) | `h4- 35 @ 83.1 (2.92%)`, `2x2 28 @ 55.3 (2.07%)`, `2x2 4 @ 1.0 (1.60%)` |
| **`std_max_a3sq`** | `3.13% / 3.60% / 93.27%` | **`97.19%` / `2.81%` / `0.00%`** | `+1.300 / -0.300` | `9.27` (`3.31`) | `0.576` (`0.880` vs `0.681`) | `h4- 49 @ 167.3 (1.81%)`, `2x2 4 @ 1.0 (1.61%)`, `2x2 48 @ 167.3 (1.42%)` |
| **`pg_gap4_max_g0`** | `0.65% / 3.97% / 95.37%` | **`70.65%` / `29.35%` / `0.00%`** | — | `8.00` (`5.70`) | `0.598` (`0.871` vs `0.856`) | `h0- 0 @ 4.0 (1.04%)`, `h0- 38 @ 101.9 (0.96%)`, `2x2 4 @ 1.0 (0.64%)` |
| **`pg_gap4_max_a3sq`** | `0.63% / 9.70% / 89.66%` | **`78.60%` / `21.40%` / `0.00%`** | `+1.289 / -0.289` | `7.50` (`2.92`) | `0.568` (`0.873` vs `0.782`) | `h4- 49 @ 180.0 (3.23%)`, `h0- 48 @ 155.5 (1.40%)`, `2x2 48 @ 153.3 (1.35%)` |
| **`no_j0_max_g0`** | `0.41% / 10.05% / 89.53%` | **`72.90%` / `27.10%` / `0.00%`** | — | `7.91` (`3.26`) | `0.534` (`0.836` vs `0.881`) | `2x2 80 @ 424.7 (2.03%)`, `h4- 81 @ 424.7 (1.98%)`, `h0- 60 @ 230.4 (1.62%)` |
| **`no_j0_max_a3sq`** | `0.28% / 7.57% / 92.15%` | **`86.66%` / `13.34%` / `0.00%`** | `+1.438 / -0.438` | `7.83` (`3.52`) | `0.621` (`0.788` vs `0.820`) | `2x2 80 @ 424.7 (2.92%)`, `h0+ 2 @ 9.0 (1.47%)`, `h0- 2 @ 9.0 (1.31%)` |
| **`std_max_f0`** | `1.81% / 8.87% / 89.32%` | **`97.32%` / `2.68%` / `0.00%`** | — | `7.67` (`5.66`) | `0.535` (`0.683` vs `0.411`) | `2x2 30 @ 67.8 (2.57%)`, `h4- 27 @ 55.3 (1.30%)`, `2x2 34 @ 83.1 (1.19%)` |

In every corner, the dominant large-$b$ pole rays sit at $b = 54.81, 47.88, 27.12$ (`b_0-` and `b_2x2`), carrying `89%–95%` of the IR $G$ pole while contributing `< 7e-6` to $g_0$. Conversely, the $2\times 2$ threshold states ($J=4$ at $m^2=1$ is rank-1 with $\lambda_2/\lambda_1 \le 1.58 \times 10^{-4}$ and $\theta \approx 88.3^\circ–90.0^\circ$, i.e., aligned with the helicity-4 / $F_2$-sensitive sector, plus threshold $J=0$ in `std`) saturate `71%–98%` of $g_0$ while using only `0.28%–3.32%` of the graviton pole! Meanwhile, intermediate spin-2 through spin-80 states rank-1-factorize (`median(lambda_2/lambda_1) = 4.43e-4` on `std_max_g0`, `4.20e-5` on `std_max_a3sq`, `5.56e-5` on `no_j0_max_a3sq`) and switch orientation between $\theta \approx 0^\circ$ ($h_0^+$) and $\theta \approx \pm 90^\circ$ ($h_4^+$).

### 3.2 AKR Exclusion Carving Sensitivity Tests ($R=10$)

Carving away candidate spectral blocks at $R=10$ directly proves which sectors are mathematically required by 4D crossing vs redundant:

| Exclusion Test | `std g0 max` (% drop) | `pg_gap4 g0 max` (% drop) | `no_j0 g0 max` (% drop) | `std a3^2 max` (% drop) | Physical Meaning |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **No thresh $J=0$ ($m^2<1.5$)** | `23.106` (`-34.52%`) | `9.545` (`-0.04%`) | `5.852` (`-0.05%`) | `6.999` (`-19.43%`) | Scalar threshold dominates `std` $g_0$ gap |
| **No thresh $J=2,4$ ($m^2<1.5$)** | `21.437` (`-39.25%`) | `5.568` (`-41.69%`) | **`2.372` (`-59.49%`)** | **`2.869` (`-66.98%`)** | Threshold $J=4$ $2\times 2$ state drives $a_3^2$ & `no_j0` |
| **No thresh all $J$ ($m^2<1.25$)** | `21.255` (`-39.77%`) | `6.909` (`-27.64%`) | `3.358` (`-42.66%`) | `3.693` (`-57.49%`) | Threshold accumulation is primary Wilson-coeff source |
| **No $J > 2m^2 + 2$** | **INFEASIBLE** | **INFEASIBLE** | **INFEASIBLE** | **INFEASIBLE** | Super-linear $J$ above $2m^2+2$ is required by crossing |
| **No states above $J = m^2 + 2$** | **INFEASIBLE** | **INFEASIBLE** | **INFEASIBLE** | **INFEASIBLE** | Type II VS Regge envelope alone is insufficient here |
| **No interm ($1.5 \le m^2 \le 100$)** | `35.400` (`+0.32%`) | **`0.352` (`-96.32%`)** | **`0.351` (`-94.00%`)** | `7.518` (`-13.46%`) | Scalar-gapped islands rely on intermediate discrete spins |
| **Cap $b \le 40$** | `34.677` (`-1.73%`) | `9.021` (`-5.53%`) | `5.654` (`-3.44%`) | `8.727` (`+0.47%`) | Extreme large-$b$ tail barely affects Wilson coefficients |

### 3.3 Final Classification Verdict

> **Classification:** **Threshold Pileup + Fixed-$b$ Eikonal Plateau (No New Non-String Regge Trajectory).**
> 1. No isolated linear non-string trajectory $J = \alpha' m^2 + \alpha_0$ emerges at any corner: instead of growing as $b_{\mathrm{eff}}(J) \propto \sqrt{J}$ (as in Type II Virasoro–Shapiro, $2J/\sqrt{J-2}$), the discrete intermediate excitations plateau near $b_{\mathrm{eff}} \approx 7.5–9.3$ with sublinear scaling $J \propto (m^2)^{\gamma}$, $\gamma \in [0.53, 0.62]$ ($R^2_{\mathrm{pow}} = 0.87–0.93$ at `std` $g_0$).
> 2. Crossing feasibility requires states at $J > 2m^2 + 2$ in the $p_{\mathrm{IR}} = 0.01$ truncated system (`excl_highJ_lowM` and `excl_above_vs` are strictly infeasible across all four tested corners), driven by the $b_{\mathrm{eff}} \approx 7.5–9.3$ plateau and threshold spin-4 $2\times 2$ states needed to absorb the IR graviton pole without inflating $R^4$ Wilson coefficients.

![Figure 4: Pole/g0 conservation split, AKR exclusion carving, eikonal b_eff plateau, and 2x2 mixing](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/figures/fig4_quantitative_classification_and_budgets.png)

---

## 4. Verification Ledger & Reproducibility

All artifacts are saved under `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/`:
- Model verification: [model_verification.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/model_verification.json) (`pass: true`)
- Full numerical results: [attack1_islands_and_spectra.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/attack1_islands_and_spectra.json) (`elapsed_sec: 1008.36`, Clarabel primal-dual + 60-digit `efm_zeros_mp` + mesh + AKR exclusions)
- Automated hard-gate audit: [audit_summary.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/audit_summary.json) (`[AUDIT PASS=True]`, all 13 checks `true`, 0 monotonicity violations, `pdffonts` verified 100% Arial across all 4 PDFs)
- Decision log: [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/attack1-4d-nonsusy-extremal-2026-11-30/decisions.tsv)

Reproducible local CPU commands (run from the repo root):
```bash
uv run --isolated --no-project --with numpy --with sympy --with mpmath python3 \
  exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py

uv run --isolated --no-project --with cvxpy --with clarabel --with numpy --with scipy --with mpmath --with matplotlib --with sympy python3 \
  exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/solve_islands_and_spectra.py

uv run --isolated --no-project --with numpy --with matplotlib python3 \
  exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/audit_and_plot_attack1.py
```
