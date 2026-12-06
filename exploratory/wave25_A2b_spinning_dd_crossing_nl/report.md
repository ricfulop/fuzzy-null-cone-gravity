# Wave 25 Lane A2b Report — Spinning AdS-Glued DD-Strip Positivity & Crossing-Coupled Multi-Spin Nonlinear Unitarity

**Verdict:** **`A2B_PARTIAL_ADVANCE`** (`link1_recommendation: BANK_STRUCTURAL_FINDING_HOLD_C5`, `c5_sign_upgrade_ready: false`)  
**Task Grades:** `M1_LEAN_STRUCTURAL: PASS` | `M2_SPINNING_DD_STRIP: PARTIAL` | `M3_CROSSING_NONLINEAR_MHV: PARTIAL` | `M4_CHANNEL_SYNTHESIS: PASS`  
**Compute & Provenance:** Local CPU `37.245` CPU-s (`<= 2` threads), `$0.00` remote spend, `0` tracked queue jobs. Clean branch `research/wave25-A2b-spinning-dd-crossing-nl` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` verified non-ancestor). Frozen gate commit `07b52aa1fabeef477f297affc15a256183d97d2e` (`design_gate.json` byte-identical). Incorporates full cross-family audit closure (`D09`) from `@pumice` (`#1023`, `#1048`, `#1055`) and `@nickel` (`#1052`).

---

## Executive Summary

Lane A2b attacks the two structural open limits left by Wave 25 Lane A2 (`3e0999f`) and Dong (`arXiv:2610.19149v2` Sec. 4.4, 5.2.2, 7) on Core Link 1 while enforcing strict channel/operator separation (zero $B_2$/$B_4$ conflation), rigorous outward-interval bounds on the 1D large-$s_\parallel$ spinning Blaschke kernel, honest separation of finite-grid checks from continuum certificates, and measured Type II positive control (`T6 = +2.404114`) retention:

1. **CERTIFIED (M1 — Pure-Init Lean 4.36.0 Structural Formalization, Grade `PASS`):** `12` theorems (`0` warnings, `0` `sorry`, axioms strictly `{Quot.sound, propext}` $\subseteq$ standard axioms, `4/4` live mutations killed) proving $(2+1)$D wall-tangent spin-1/spin-2 projector crossing invariance, TE/TM Ward-gauge equivalence, unequal-$k$ canonical boost denominator positivity, $1/b^2$ cusp-tail large-$|b|$ implication, off-diagonal $s\leftrightarrow u$ crossing algebra, nested-cone endpoint monotonicity, and exact $2\times 2$ PSD wall-spin witness. Per cross-family audit (`#1048`, `#1052`), these are abstract algebraic implications from explicit hypotheses and do not by themselves establish continuum spectral tail bounds or finite-$J_{\max}$ grid nesting.
2. **MIXED CERTIFIED / NUMERICAL (M2 — Spinning AdS-Glued DD-Strip, Grade `PARTIAL`):**
   - **CERTIFIED — Exact Unequal-Mode Analytic Boost Identity:** Dong's canonical boost Eq. (4.24) on physical wall-tangent polarizations equals $K_{13}^{\mu\nu} = -\eta_\parallel^{\mu\nu} + \frac{2(k_3 p_{1\parallel} + k_1 p_{3\parallel}^{\text{out}})^\mu (k_3 p_{1\parallel} + k_1 p_{3\parallel}^{\text{out}})^\nu}{k_1 k_3 [(k_1+k_3)^2 - t_\parallel]}$, verified to `1.455e-47` in 50-digit `mpmath` (`5.773e-14` transverse float64; also diagnosing `3.753e-10` float64 longitudinal cancellation in explicit $3\times 3$ boost matrices at $s_\parallel=100$). Strictly pole-free and branch-cut-free in complex $s_\parallel$ with exact $s_\parallel \leftrightarrow u_\parallel$ crossing and unit norm.
   - **CERTIFIED — Smooth-Bump Obstruction & Outward-Interval All-$b$ 1D Large-$s_\parallel$ Blaschke Proof (closes `@pumice #1023` Gap A):** Smooth $C^2$ cubic B-spline bumps violate all-$b$ Thomas–Wigner Blaschke positivity across `16/16` tested $(S, q_{\max}/(2k))$ pairs ($S \in \{1,2,3,4\}$). Pairing Dong Eq. (5.27)–(5.28) cubic cusp $(1-r/q_{\max})_+^3$ with `[3,5]` (`coeffs = [5, -3]`) certifies strict positivity of the 1D large-$s_\parallel$ Blaschke kernel $h_S(b) > 0$ for **all real $b \in (-\infty, +\infty)$** via outward-rounded `mpmath.iv` $C_4$ upper bounds + composite Simpson Peano truncation error `<= 1e-6` + exact global Lipschitz bound $|h_S'(b)| \le q_{\max}/5$ (`compact half-gap <= 5e-4`):
     - **4-photon ($\gamma\gamma$, $F^4$, $S=2$):** `eff_log = 10.064`, candidate moment `100.64`, `b_cert = 88.60`, certified compact lower bound `>= +0.007837 > 0`.
     - **Mixed ($h\gamma$, $W F^2$ / $g_{h\gamma}$, $S=3$):** `eff_log = 22.494`, candidate moment `224.94`, `b_cert = 166.90`, certified compact lower bound `>= +0.009486 > 0`.
     - **4-graviton ($hh$ $B_2$ $R^3$ — strictly NOT $B_4$ $R^4$ $g_0$, $S=4$):** `eff_log = 22.494`, candidate moment `224.94`, `b_cert = 243.08`, certified compact lower bound `>= +0.004356 > 0`.
   - **NUMERICAL / OPEN — Finite-$s_\parallel$ $4\times 4$ Matrix Continuum Bridge (`@pumice #1023/#1048/#1055` Gap B):** All three candidate functionals reproduce independently within `6.79e-12` (Dirichlet Green ODE audit `#1048`) and `<= 3.50e-13` (2D kink-split quadrature), pass Eq. (5.37) and both wall-layer leakages `< 1e-5`, and yield strictly positive eigenvalues across the expanded finite grid $s_\parallel \in \{1, 1.25, 2, 4, 10, 100, 200\}$, $|m| \le 120$ (`0` negative witnesses). Because no uniform continuum bridge across continuous $s_\parallel \in [1, \infty)$ and all $m \in \mathbb{Z}$ is proved yet, `continuum_finite_s_4x4_matrix_certified` stays `false`, M2 grades `PARTIAL`, and `overall_verdict` evaluates cleanly to **`A2B_PARTIAL_ADVANCE`**.
3. **NUMERICAL (M3 — Crossing-Coupled Multi-Spin Nonlinear MHV SOCP, Grade `PARTIAL`):**
   - Exact Lehmann-safe off-diagonal $s\leftrightarrow u$ partial-wave crossing ($x_n \ge x_m$, with diagonal fallback `H_u_diag` for $x_n < x_m$) + 4-row IR-safe Beta family (with free $g_2$) breaks diagonal $J_{\max}$-invariance while retaining both `T6 (+2.4041)` and `bosonic (+5.4041)` (`[-19.6447, +43.7863]` at $J_{\max}=12, N_x=32, x_{\max}=16$, reproduced within `1.12e-9` by `@nickel #1052`; `max_dual_residual = 2.02e-8`, `max_unitarity_violation = 9.13e-9`).
   - **Honest Matched-Grid Comparison & Unsmeared-Null Pitfall:** Comparing against A2's `N_x = 40` primary (`-19.6763`) gives `1.00161x` (`0.16%`, mixing grid resolution and crossing per `#1055`); on the **matched `N_x = 32` grid**, 4-row crossing (`-19.6447`) vs same-grid diagonal (`-19.6007`) has ratio `0.99776x` (`0.22%` wider), confirming zero isolated crossing tightening past A2 and unchanged $O(1/(\lambda x_{\max}^2))$ scaling (`305.27 -> 76.93 -> 19.64` across $x_{\max} = 4, 8, 16$). Naively imposing unsmeared flat-space $t=0$ nulls ($n_4, n_5, n_6$) alongside a 4D graviton Born pole falsely excludes Type II `T6 (+2.4041)` at $J_{\max}=8$ (`[+4.1405, +37.2628]`) and goes `PrimalInfeasible` at $J_{\max}=12$.

---

## Audit & Epistemic Classification Table

| Severity / Status | Domain | Class | Finding & Measured Evidence |
|---|---|---|---|
| `CRITICAL` | None | — | `0` critical defects across M1–M4, `design_gate.json`, or provenance chain. |
| `MAJOR` | Closed (`#1023` Gap A) / Downgraded (`#1023` Gap B) | CERTIFIED / OPEN | `@pumice #1023` flagged two continuum gaps at `0390aba`: (i) 200-node Gauss $C_4$ + unsafeguarded compact-$b$ sampling — **CLOSED** here via outward `mpmath.iv` $C_4$ + Peano Simpson (`<= 1e-6`) + exact $|h_S'| \le q_{\max}/5$ compact cover (`min >= +0.00436 > 0`); (ii) unproved uniform continuum bridge for finite-$s$ $4\times 4$ matrix across all $s_\parallel \ge 1, m \in \mathbb{Z}$ — **ACCEPTED AS OPEN**, clearing continuum flags and grading `M2: PARTIAL` / `A2B_PARTIAL_ADVANCE` (`#1055`). |
| `MINOR` | M3 Solver & Grid Scope (`#1052`, `#1055`) | NUMERICAL | `AlmostSolved` on 3 high-spin Clarabel endpoints (`max_dual_residual <= 2.02e-8`); `x_n < x_m` uses `H_u_diag` fallback; spin-mean subtraction `(spin_mult @ am)/denom_mult` shifts retained first-row coefficients by up to `0.01668` from $J_{\max}=8\to 12$ (non-nested grids); matched `N_x=32` ratio `0.99776x` recorded alongside A2 `N_x=40`. |
| `VERIFIED_PASS` | M1 Lean 4.36.0 (`#1048`, `#1052`) | CERTIFIED | `12/12` pure-Init theorems (`0` warnings, `0` `sorry`, `{Quot.sound, propext}`, `4/4` live mutations killed); abstract implication scope documented. |
| `VERIFIED_PASS` | M2 Boost Identity, 1D Blaschke & Candidate Moments (`#1048`) | CERTIFIED | 50-digit boost identity (`1.455e-47`), 16/16 smooth-bump obstruction, 3/3 outward-interval 1D Blaschke all-$b$ proofs, and 3/3 Dirichlet Green ODE candidate moments (`<= 6.79e-12` audit parity; `<= 3.50e-13` 2D quad parity). |
| `VERIFIED_PASS` | M4 Channel Separation & Provenance | CERTIFIED | Zero $B_2$/$B_4$ operator conflation (`m2_hh_dd_strip_certified = false`), measured `T6` and `bosonic` retention, byte-identical frozen `design_gate.json` (`07b52aa`), every `handoff.json` leaf tamper-tested. |
| `OPEN` | M2 Finite-$s$ $4\times 4$ Continuum Bridge & M3 $B_4$ $g_0$ / C5 Sign Upgrade | NUMERICAL / OPEN | Uniform $4\times 4$ continuum PSD bridge across continuous $s_\parallel \ge 1$ and all $m \in \mathbb{Z}$ remains open; converged M3 MHV $g_0$ stays at `[-19.6447, +43.7863]` (`reverse_T6` unexcluded, `c5_sign_upgrade_ready: false`). |

---

## Task M1 — Pure-Init Lean 4.36.0 Verification (`PASS`, CERTIFIED)

Artifact: [`lean/Wave25A2b.lean`](lean/Wave25A2b.lean), [`stage_M1.json`](stage_M1.json).

- **Verified theorems (`12`):** `wall_proj_crossing_invariant`, `spin2_wall_proj_crossing_invariant`, `te_tm_ward_orthogonal`, `te_tm_unit_norm_invariant`, `coupled_re_breaks_jmax_invariance`, `crossing_cone_monotone`, `offdiag_psd_witness_det_nonneg`, `spin_sum_channel_separated`, `b2_b4_subtraction_distinct`, `t6_control_sign_separated`, `unequal_k_boost_denom_positive`, `cusp_tail_dominates_remainder`.
- **Verification metrics:** `0` warnings, `0` `sorry`, `0` `native_decide`, axioms strictly `{Quot.sound, propext}`, `4/4` live breaking mutations rejected by `lean 4.36.0` (independently confirmed by `@pumice #1048` and `@nickel #1052`).

---

## Task M2 — Spinning AdS-Glued DD-Strip Results (`PARTIAL`)

Artifact: [`spinning_dd_strip.py`](spinning_dd_strip.py), [`stage_M2.json`](stage_M2.json).

### 1. Spinning DD-Strip Candidate Functionals (`[3,5]` odd mode pair, cubic cusp, expanded finite grid $s_\parallel \in \{1, 1.25, 2, 4, 10, 100, 200\}$, $|m| \le 120$)

| Channel | Operator (`B_2` sum rule) | $S$ | $Y_0\Lambda$ | $q_{\max}/(2k_{\min})$ | `eff_log` vs $80\pi$ | Candidate Moment ($8\pi G_N\Lambda^2$) | `leak_g2` / `leak_g3` | Min eig `(++, +-)` on finite grid | Outward 1D `b_cert` / Compact Lower | 2D Quad Diff | $4\times 4$ Continuum |
|---|---|---:|---:|---:|---:|---:|---|---|---|---:|---|
| Scalar `[3,5]` | Scalar $g_2$ | `0` | `95` | `1.60` | `12.565` | `125.65` | `2.17e-8` / `5.29e-6` | `(+5.17e-9, +5.17e-9)` | `6.31` / `>= +0.0464` | — | OPEN |
| **4-photon ($\gamma\gamma$)** | **$F^4$ ($g_2$)** | **`2`** | **`85`** | **`1.60`** | **`10.064`** | **`100.64`** | **`4.73e-8` / `9.26e-6`** | **`(+6.63e-10, +1.14e-9)`** | **`88.60` / `>= +0.00784`** | **`3.50e-13`** | **OPEN** |
| **Mixed ($h\gamma$)** | **$W F^2$ / $g_{h\gamma}$** | **`3`** | **`110`** | **`1.00`** | **`22.494`** | **`224.94`** | **`2.02e-8` / `7.93e-6`** | **`(+6.83e-10, +7.85e-10)`** | **`166.90` / `>= +0.00949`** | **`2.09e-13`** | **OPEN** |
| **4-graviton ($hh$ $B_2$)** | **$B_2$ $R^3$ (NOT $B_4$ $g_0$)** | **`4`** | **`110`** | **`1.00`** | **`22.494`** | **`224.94`** | **`2.02e-8` / `7.93e-6`** | **`(+3.35e-10, +8.20e-10)`** | **`243.08` / `>= +0.00436`** | **`2.09e-13`** | **OPEN** |

### 2. Spin-Stability Phase Transition (`Y0 = 95`, `[3,5]`) & Outward-Interval 1D Proof Details

- **Smooth $C^2$ cubic B-spline obstruction:** `16/16` tested $(S, q_{\max}/(2k))$ pairs yield negative Blaschke Fourier minima (`-4.98e-6` to `-9.36e-2`).
- **Outward-interval 1D Blaschke proof (`mpmath.iv`, 64 subintervals on $[0, q_{\max}]$):** Outward `C4_upper` equals `4.425e5` ($S=2$), `6.589e6` ($S=3$), and `1.483e7` ($S=4$); composite Simpson panels `476 / 436 / 620` keep Peano error `<= 9.92e-7`, and global $|h_S'(b)| \le q_{\max}/5$ with `12,577 / 11,441 / 16,663` compact nodes keeps half-gap Lipschitz allowance `<= 5.00e-4`, certifying `h_S(b) >= +0.00784 / +0.00949 / +0.00436 > 0` across **all real $b$**.
- **Spin-stability threshold at `Y0 = 95`:** $\gamma\gamma$ ($S=2$) stays positive on the finite grid up to `q_max/(2 k_min) = 1.60` (`+1.79e-10`), whereas $h\gamma$ ($S=3$) and $hh$ $B_2$ ($S=4$) transition sharply across `q_max/(2 k_min) = 1.00` ($|\alpha_\infty| = \pi/2$), dropping to `-4.36e-4` / `-7.65e-4` at `1.20` and `-5.15e-3` / `-8.77e-3` at `1.60` (Figure 1).

---

## Task M3 — Crossing-Coupled Multi-Spin Nonlinear MHV SOCP (`PARTIAL`, NUMERICAL)

Artifact: [`crossing_nonlinear_mhv.py`](crossing_nonlinear_mhv.py), [`stage_M3.json`](stage_M3.json).

### 1. $J_{\max}$ Scan at $\lambda = 1/800$, $x_{\max} = 16$, $N_x = 32$ (Bounded UV Tail, Free $g_2$)

| $J_{\max}$ | Diagonal A2 `[g0_min, g0_max]` | Crossing-Only `[g0_min, g0_max]` | 4-Row + Crossing `[g0_min, g0_max]` | `T6 (+2.404)` Retained | Max Dual Res |
|---:|---|---|---|---:|---:|
| `4` | `[-19.6007, +43.6706]` | `[-19.6447, +43.7724]` | `[-12.9965, +13.5082]` | Yes | `9.20e-13` |
| `8` | `[-19.6007, +43.6706]` | `[-19.6447, +43.7810]` | `[-19.6447, +43.7809]` | Yes | `2.75e-9` |
| `12` | `[-19.6007, +43.6706]` | `[-19.6447, +43.7863]` | **`[-19.6447, +43.7863]`** | **Yes** | **`3.95e-9`** |
| `16` | `[-19.6007, +43.6706]` | `[-19.6447, +43.7882]` | `[-19.6447, +43.7882]` | Yes | `2.02e-8` |

### 2. Matched-Grid Comparison, Cutoff ($x_{\max}$), Grid ($N_x$), and Coupling ($\lambda$) Sensitivity

- **Matched-grid (`N_x = 32`) vs A2 baseline (`N_x = 40`):** On the matched `N_x = 32` grid, 4-row crossing negative allowance (`19.6447`) vs diagonal (`19.6007`) has ratio `0.99776x` (`0.22%` wider), while vs A2's `N_x = 40` baseline (`19.6763`) it is `1.00161x` (`0.16%`, confounded with grid resolution per `#1055`). The interval's negative-coupling allowance is `19.6447` (`g0_min = -19.6447`) and its upper ceiling is `+43.7863` (`g0_max`).
- **$x_{\max}$ scan (`J_max = 8, N_x = 32, lambda = 1/800`):** `x_max = 4 -> [-305.2703, +417.8734]` (`neg_100` not excluded), `x_max = 8 -> [-76.9254, +152.3369]` (`neg_100` excluded), `x_max = 16 -> [-19.6447, +43.7809]` (`neg_100` excluded). Overall lane verdict stays `A2B_PARTIAL_ADVANCE` across all 3 cutoffs.
- **$N_x$ grid convergence (`J_max = 8, x_max = 16`):** `N_x = 20 -> -19.4179`, `N_x = 32 -> -19.6447`, `N_x = 48 -> -19.7733` (`< 0.7%` refinement shift).
- **$\lambda$ scan (`J_max = 12, N_x = 32, x_max = 16`):** $\lambda = 1/800 \to [-19.6447, +43.7863]$, $\lambda = 0.01 \to [-3.2051, +4.8353]$ (`T6` retained), $\lambda = 0.05 \to [-1.2774, +0.3203]$ (strong-gravity regime shifts upper endpoint below `T6`).
- **Unsmeared $t=0$ Null Diagnostic (`n4, n5, n6`):** Verified to `< 1e-7 / 5e-6 / 1.5e-4` on non-gravitational $stu$-symmetric control, but with a 4D graviton Born pole at $\lambda = 1/800$: `J_max = 4 -> [+0.0071, +41.0754]`, `J_max = 8 -> [+4.1405, +37.2628]` (falsely excludes `T6`), `J_max = 12 -> PrimalInfeasible` (JSON `null` metrics).

---

## Task M4 — Strictly Channel-Separated Link 1 Map (`PASS`)

| Channel | Operator | Value at $\lambda = 1/800$ | $\lambda$-Independent | IR-Log Free | Epistemic Class |
|---|---|---:|:---:|:---:|---|
| X21G Linear Capped Box | 4-grav MHV $B_4$ $g_0$ | `250.32` | No | No | Upstream baseline |
| A2 M4 Diagonal NL SOCP | 4-grav MHV $B_4$ $g_0$ (`x_max=16, N_x=40`) | `19.68` | No | Yes | NUMERICAL (finite grid) |
| **A2b M3 Crossing NL SOCP** | **4-grav MHV $B_4$ $g_0$ (`x_max=16, N_x=32`)** | **`19.64` (`[-19.64, +43.79]`)** | **No** | **Yes** | **NUMERICAL (finite grid)** |
| A2 M3 Scalar DD-Strip | Scalar $B_2$ $g_2$ ($8\pi G_N\Lambda^2$) | `24.14` | Yes | Yes | Upstream scalar DD-strip |
| **A2b M2 Spinning DD ($\gamma\gamma$)** | **4-photon $F^4$ $B_2$ $g_2$** | **`100.64` (`eff_log 10.06`)** | **Yes** | **Yes** | **1D CERTIFIED / $4\times 4$ OPEN** |
| **A2b M2 Spinning DD ($h\gamma$)** | **Mixed $W F^2$ $B_2$ $g_{h\gamma}$** | **`224.94` (`eff_log 22.49`)** | **Yes** | **Yes** | **1D CERTIFIED / $4\times 4$ OPEN** |
| **A2b M2 Spinning DD ($hh$ $B_2$)** | **4-graviton $B_2$ $R^3$ (NOT $B_4$ $g_0$)** | **`224.94` (`eff_log 22.49`)** | **Yes** | **Yes** | **1D CERTIFIED / $4\times 4$ OPEN** |

---

## Figures (300-dpi PNG + Arial-Only PDF)

- [`figures/fig1_spinning_dd_phase_and_cusp.png`](figures/fig1_spinning_dd_phase_and_cusp.png) / [`.pdf`](figures/fig1_spinning_dd_phase_and_cusp.pdf): M2 spinning finite-grid PSD phase transition (`q_max = 2 k_min`) and cubic cusp $1/b^2$ tail vs smooth $C^2$ B-spline negative dip.
- [`figures/fig2_m3_crossing_jmax_and_xmax.png`](figures/fig2_m3_crossing_jmax_and_xmax.png) / [`.pdf`](figures/fig2_m3_crossing_jmax_and_xmax.pdf): M3 multi-spin $J_{\max}$ scan (breaking diagonal invariance) and $x_{\max} \in \{4,8,16\}$ cutoff scaling.
- [`figures/fig3_link1_channel_separated_map.png`](figures/fig3_link1_channel_separated_map.png) / [`.pdf`](figures/fig3_link1_channel_separated_map.pdf): Strictly channel-separated Link 1 comparison (zero $B_2$/$B_4$ conflation; M2 finite-$s$ $4\times 4$ continuum marked OPEN).

---

## Reproducibility

```bash
# Fast verification of saved artifacts, Lean 4.36.0 proofs + 4 mutations, tamper checks, physics mutations, and Arial PDFs:
python3 -B exploratory/wave25_A2b_spinning_dd_crossing_nl/reproduce.py

# Full deterministic regeneration of M1-M4 sweep, figures, and verification suite (~37 CPU-s, $0):
python3 -B exploratory/wave25_A2b_spinning_dd_crossing_nl/reproduce.py --rerun
```

---

## Honest Open Limits

1. **Finite-$s_\parallel$ $4\times 4$ Continuum Matrix Bridge Remains Open (`@pumice #1023/#1048/#1055` Gap B):** While the 1D large-$s_\parallel$ Blaschke kernel $h_S(b) > 0$ is now rigorously certified for all real $b \in (-\infty, +\infty)$ via outward `mpmath.iv` + composite Simpson Peano + global Lipschitz bounds (`min >= +0.00436 > 0`), and all three candidate functionals pass finite-grid $4\times 4$ PSD checks across $s_\parallel \in \{1, 1.25, 2, 4, 10, 100, 200\}$, $|m| \le 120$ (`0` negative witnesses), a uniform continuum proof bridging all continuous $s_\parallel \in [1, \infty)$ and all partial-wave tails $m \in \mathbb{Z}$ remains open. Accordingly, M2 continuum certificate flags stay `false`, M2 grades `PARTIAL`, and the overall lane verdict is `A2B_PARTIAL_ADVANCE`.
2. **No $B_2$/$B_4$ Conflation — $B_4$ $R^4$ $g_0$ DD-Strip Remains Open:** The M2 spinning DD-strip candidate functionals apply strictly to twice-subtracted $B_2$ dispersion sum rules ($\gamma\gamma$ $F^4$, $h\gamma$ $W F^2$, and $hh$ $B_2$ $R^3$). A four-times-subtracted ($B_4$) spinning DD-strip functional for 4-graviton MHV $R^4$ $g_0$ remains open.
3. **M3 Finite-Model Scope, Cutoff Ceiling, & C5 Sign Upgrade Open (`@nickel #1052`, `@pumice #1055`):** In M3, `K_u_cross` falls back to `H_u_diag` for $x_n < x_m$, and subtracting the retained-spin mean `(spin_mult @ am)/denom_mult` shifts retained first-row coefficients by up to `0.01668` from $J_{\max}=8\to 12$ (so truncated grids are non-nested). On a matched `N_x=32` grid, 4-row crossing (`-19.6447`, upper ceiling `+43.7863`) does not tighten past diagonal (`-19.6007`), and $O(1/(\lambda x_{\max}^2))$ cutoff scaling persists. Hence `reverse_T6 (-2.4041)` remains unexcluded and `c5_sign_upgrade_ready` stays **`false`**.
4. **Abstract Lean Implication Scope (`#1048`, `#1052`):** The 12 Lean 4.36.0 theorems prove exact algebraic and logical implications from explicit hypotheses (remainder inequality, cone endpoint ordering) and do not supply continuum spectral tail bounds or finite-$J_{\max}$ grid nesting.
5. **Zero Paper I / Paper II Regulator Assumptions:** All Lane A2b results use purely standard 4D flat/AdS-glued unitarity and analyticity and do not invoke or equate Paper I or Paper II nonlinear regulators.
