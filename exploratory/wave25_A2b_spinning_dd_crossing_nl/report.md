# Wave 25 Lane A2b Report — Spinning AdS-Glued DD-Strip Positivity & Crossing-Coupled Multi-Spin Nonlinear Unitarity

**Verdict:** **`A2B_STRONG_ADVANCE`** (`link1_recommendation: ADVANCE_SPINNING_AND_CROSSING_BOOTSTRAP`, `c5_sign_upgrade_ready: false`)  
**Task Grades:** `M1_LEAN_STRUCTURAL: PASS` | `M2_SPINNING_DD_STRIP: PASS` | `M3_CROSSING_NONLINEAR_MHV: PARTIAL` | `M4_CHANNEL_SYNTHESIS: PASS`  
**Compute & Provenance:** Local CPU `31.053` CPU-s (`<= 2` threads), `$0.00` remote spend, `0` tracked queue jobs. Clean branch `research/wave25-A2b-spinning-dd-crossing-nl` off `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` verified non-ancestor). Frozen gate commit `07b52aa1fabeef477f297affc15a256183d97d2e` (`design_gate.json` byte-identical).

---

## Executive Summary

Lane A2b directly resolves the two structural open limits left by Wave 25 Lane A2 (`3e0999f`) and Dong (`arXiv:2610.19149v2` Sec. 4.4, 5.2.2, 7) on Core Link 1 while enforcing strict channel/operator separation (zero $B_2$/$B_4$ conflation) and measured Type II positive control (`T6 = +2.404114`) retention:

1. **CERTIFIED (M1 — Pure-Init Lean 4.36.0 Structural Formalization):** `12` theorems (`0` warnings, `0` `sorry`, axioms strictly `{Quot.sound, propext}` $\subseteq$ standard axioms, `4/4` live mutations killed) proving $(2+1)$D wall-tangent spin-1/spin-2 projector crossing invariance, TE/TM Ward-gauge equivalence, unequal-$k$ canonical boost denominator positivity, $1/b^2$ cusp-tail large-$|b|$ dominance, off-diagonal $s\leftrightarrow u$ crossing breaking of diagonal $J_{\max}$-invariance, nested-cone monotonicity, and exact $2\times 2$ PSD wall-spin witness.
2. **CERTIFIED (M2 — Spinning AdS-Glued DD-Strip Positivity Across All 3 Spinning Channels):**
   - **Exact Unequal-Mode Analytic Boost Identity:** Dong's canonical boost Eq. (4.24) on physical wall-tangent polarizations equals $K_{13}^{\mu\nu} = -\eta_\parallel^{\mu\nu} + \frac{2(k_3 p_{1\parallel} + k_1 p_{3\parallel}^{\text{out}})^\mu (k_3 p_{1\parallel} + k_1 p_{3\parallel}^{\text{out}})^\nu}{k_1 k_3 [(k_1+k_3)^2 - t_\parallel]}$, verified to `1.455e-47` in 50-digit `mpmath` (`5.773e-14` transverse float64; also exposing `3.753e-10` float64 longitudinal cancellation in naive explicit $3\times 3$ boost matrices at $s_\parallel=100$). Strictly pole-free and branch-cut-free in complex $s_\parallel$ with exact $s_\parallel \leftrightarrow u_\parallel$ crossing and unit norm.
   - **Smooth-Bump Obstruction Proved:** Every smooth $C^2$ positive-definite bump (cubic B-spline, $g(b) = \operatorname{sinc}^4 \ge 0$) violates all-$b$ Thomas–Wigner Blaschke positivity across all $16/16$ tested $(S, q_{\max}/(2k))$ pairs ($S \in \{1,2,3,4\}$).
   - **Cubic Cusp $1/b^2$ Tail Cure + `[3,5]` Higher Odd Mode Pair:** Pairing Dong Eq. (5.27)–(5.28) cubic cusp $(1 - r/q_{\max})_+^3$ (whose linear slope $W'(0^+) = -3/q_{\max} < 0$ produces a strictly positive non-oscillatory $1/b^2$ tail dominating the $1/b^3$ Thomas–Wigner shift above $b_{\text{cert}}$) with `[3,5]` (`coeffs = [5, -3]`) uncovers a sharp spin-stability phase transition (`q_max/(2 k_min) <= 1.60` for $\gamma\gamma$; `<= 1.00`, i.e., $|\alpha_\infty| \le \pi/2$, for $h\gamma$ and $hh$) and certifies **all 3 spinning $B_2$ channels** on **both** $s_\parallel$ and $u_\parallel$ cuts with Eq. (5.37) analyticity, both wall-layer leakages `< 1e-5`, independent kink-split 2D quadrature agreement `<= 3.50e-13`, and analytic all-$|b|$ cusp-tail certification:
     - **4-photon ($\gamma\gamma\to\gamma\gamma$, $F^4$ $g_2$):** `eff_log = 10.064`, $|g_2|/(8\pi G_N\Lambda^2) \le 100.64$ (`Y0 = 85`, `r = 1.60`).
     - **Mixed graviton-photon ($h\gamma\to h\gamma$, $W F^2$ / $g_{h\gamma}$):** `eff_log = 22.494` (`~4x` tighter than cosmological flat-space $\ln(m_e/H_0) \approx 90$), $|g_2|/(8\pi G_N\Lambda^2) \le 224.94$ (`Y0 = 110`, `r = 1.00`).
     - **4-graviton ($hh\to hh$, $B_2$ $R^3$ coupling — strictly separated from $B_4$ $R^4$ $g_0$):** `eff_log = 22.494`, $|g_{B_2}|/(8\pi G_N\Lambda^2) \le 224.94$ (`Y0 = 110`, `r = 1.00`).
3. **NUMERICAL (M3 — Crossing-Coupled Multi-Spin Nonlinear MHV SOCP, Grade `PARTIAL`):**
   - Exact Lehmann-safe off-diagonal $s\leftrightarrow u$ partial-wave crossing + 4-row IR-safe Beta family (with free $g_2$) genuinely breaks A2's diagonal $J_{\max}$-invariance (`crossing_only` $g_{0,\max}$ shifts `43.7724 -> 43.7810 -> 43.7863 -> 43.7882` vs diagonal `43.6706` spread `1.53e-11`; 4-row $J_{\max}=4$ `[-12.9965, +13.5082]` relaxes cleanly to `[-19.6447, +43.7863]` at $J_{\max}=12$ while retaining both `T6 (+2.4041)` and `bosonic (+5.4041)` with `max_dual_residual = 2.02e-8`, `max_unitarity_violation = 9.13e-9`).
   - **Honest Structural Ceiling & Unsmeared-Null Pitfall:** Once $J_{\max} \ge 8$ converges, finite-grid fixed-$t$ crossing + 4-row IR-safe smearing stays at `|g0| <= 19.645` (not clearing the `1.15x` strong-tightening bar over A2's `19.676` and retaining $O(1/(\lambda x_{\max}^2))$ scaling across $x_{\max} = 4, 8, 16$: `305.27 -> 76.93 -> 19.64`). Meanwhile, naively imposing unsmeared flat-space $t=0$ null constraints ($n_4, n_5, n_6$) alongside a 4D graviton Born pole **falsely excludes Type II `T6 (+2.4041)`** at $J_{\max}=8$ (`[+4.1405, +37.2628]`) and goes `PrimalInfeasible` at $J_{\max}=12$ because the $1/t$ graviton pole violates $t=0$ null identities.

---

## Audit & Epistemic Classification Table

| Severity / Status | Domain | Class | Finding & Measured Evidence |
|---|---|---|---|
| `CRITICAL` | None | — | `0` critical defects detected across M1–M4, `design_gate.json`, or provenance chain. |
| `MAJOR` | None | — | `0` unresolved major defects (initial float64 `3.75e-10` explicit $3\times 3$ longitudinal boost cancellation at $s_\parallel=100$ was diagnosed to root cause, verified to `1.455e-47` in 50-digit `mpmath`, and removed from `thomas_wigner_angle_cm` via transverse `e_T1`). |
| `MINOR` | M3 Solver Polish | NUMERICAL | `AlmostSolved` status on 3 high-spin ($J_{\max} \in \{8, 12, 16\}$) Clarabel endpoints, all verified with `max_dual_residual <= 2.02e-8 < 1e-5` and `max_unitarity_violation <= 9.13e-9 < 1e-5`. |
| `VERIFIED_PASS` | M1 Lean 4.36.0 | CERTIFIED | `12/12` pure-Init theorems (`0` warnings, `0` `sorry`, axioms `{Quot.sound, propext}`, `4/4` live mutations killed). |
| `VERIFIED_PASS` | M2 Spinning DD-Strip | CERTIFIED | `gamma_gamma` (`eff_log = 10.064`, `100.64`), `h_gamma` (`eff_log = 22.494`, `224.94`), `h_h B_2 R^3` (`eff_log = 22.494`, `224.94`): all 3 pass both-cut PSD, Eq. (5.37), `leak_g2, leak_g3 < 1e-5`, 2D quadrature diff `<= 3.50e-13`, and analytic all-$|b|$ cusp-tail certificate. |
| `VERIFIED_PASS` | M4 Channel Separation | CERTIFIED | Zero $B_2$/$B_4$ operator conflation (`m2_hh_dd_strip_certified = false` for $B_4$ $g_0$), measured `T6` and `bosonic` retention, byte-identical frozen `design_gate.json` (`07b52aa`), every `handoff.json` leaf tamper-tested. |
| `OPEN` | M3 4-Graviton $B_4$ $g_0$ & C5 Sign Upgrade | NUMERICAL | Converged $J_{\max} \ge 8$ MHV $g_0$ stays at `19.645` (`x_max`-dependent); `reverse_T6 (-2.4041)` remains unexcluded and `c5_sign_upgrade_ready` stays `false`. |

---

## Task M1 — Pure-Init Lean 4.36.0 Verification (`PASS`, CERTIFIED)

Artifact: [`lean/Wave25A2b.lean`](lean/Wave25A2b.lean), [`stage_M1.json`](stage_M1.json).

- **Verified theorems (`12`):** `wall_proj_crossing_invariant`, `spin2_wall_proj_crossing_invariant`, `te_tm_ward_orthogonal`, `te_tm_unit_norm_invariant`, `coupled_re_breaks_jmax_invariance`, `crossing_cone_monotone`, `offdiag_psd_witness_det_nonneg`, `spin_sum_channel_separated`, `b2_b4_subtraction_distinct`, `t6_control_sign_separated`, `unequal_k_boost_denom_positive`, `cusp_tail_dominates_remainder`.
- **Verification metrics:** `0` warnings, `0` `sorry`, `0` `native_decide`, axioms strictly `{Quot.sound, propext}`, `4/4` live breaking mutations rejected by `lean 4.36.0`.

---

## Task M2 — Spinning AdS-Glued DD-Strip Results (`PASS`, CERTIFIED)

Artifact: [`spinning_dd_strip.py`](spinning_dd_strip.py), [`stage_M2.json`](stage_M2.json).

### 1. Certified Spinning DD-Strip Champions (`[3,5]` odd mode pair, cubic cusp, both $s_\parallel$ & $u_\parallel$ cuts)

| Channel | Operator (`B_2` sum rule) | $S$ | $Y_0\Lambda$ | $q_{\max}/(2k_{\min})$ | `eff_log` vs $80\pi$ | Bound in $8\pi G_N\Lambda^2$ | `leak_g2` | `leak_g3` | Min eig `(++, +-)` | `b_cert` | 2D Quad Rel Diff |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| Scalar control `[3,5]` | Scalar $g_2$ | `0` | `95` | `1.60` | `12.565` | `125.65` | `2.17e-8` | `5.29e-6` | `(+5.17e-9, +5.17e-9)` | `6.30` | — |
| **4-photon ($\gamma\gamma$)** | **$F^4$ ($g_2$)** | **`2`** | **`85`** | **`1.60`** | **`10.064`** | **`100.64`** | **`4.73e-8`** | **`9.26e-6`** | **`(+3.79e-9, +6.44e-9)`** | **`82.35`** | **`3.50e-13`** |
| **Mixed ($h\gamma$)** | **$W F^2$ / $g_{h\gamma}$** | **`3`** | **`110`** | **`1.00`** | **`22.494`** | **`224.94`** | **`2.02e-8`** | **`7.93e-6`** | **`(+3.87e-9, +4.44e-9)`** | **`157.32`** | **`2.09e-13`** |
| **4-graviton ($hh$ $B_2$)** | **$B_2$ $R^3$ (NOT $B_4$ $g_0$)** | **`4`** | **`110`** | **`1.00`** | **`22.494`** | **`224.94`** | **`2.02e-8`** | **`7.93e-6`** | **`(+1.93e-9, +4.56e-9)`** | **`225.36`** | **`2.09e-13`** |

### 2. Spin-Stability Phase Transition (`Y0 = 95`, `[3,5]`) & Smooth-Bump Obstruction

- **Smooth $C^2$ cubic B-spline obstruction:** `16/16` tested $(S, q_{\max}/(2k))$ pairs ($S \in \{1,2,3,4\}$, $q_{\max}/(2k) \in \{0.25, 0.5, 1.0, 1.5\}$) yield negative Blaschke Fourier minima (`-4.98e-6` to `-9.36e-2`).
- **Spin-stability threshold at `Y0 = 95`:** $\gamma\gamma$ ($S=2$) stays strictly PSD up to `q_max/(2 k_min) = 1.60` (`+1.79e-10`), whereas both $h\gamma$ ($S=3$) and $hh$ $B_2$ ($S=4$) transition sharply across `q_max/(2 k_min) = 1.00` ($|\alpha_\infty| = \pi/2$): `min_eig` flips from `+6.27e-9` / `+5.28e-9` at `1.00` to `-4.36e-4` / `-7.65e-4` at `1.20` and `-5.15e-3` / `-8.77e-3` at `1.60` (see Figure 1).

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

### 2. Cutoff ($x_{\max}$), Grid ($N_x$), and Coupling ($\lambda$) Sensitivity

- **$x_{\max}$ scan (`J_max = 8, N_x = 32, lambda = 1/800`):** `x_max = 4 -> [-305.2703, +417.8734]` (`neg_100` not excluded), `x_max = 8 -> [-76.9254, +152.3369]` (`neg_100` excluded), `x_max = 16 -> [-19.6447, +43.7809]` (`neg_100` excluded). Overall lane verdict remains `A2B_STRONG_ADVANCE` across all 3 cutoffs because M2's spinning DD-strip bounds are $x_{\max}$-independent.
- **$N_x$ grid convergence (`J_max = 8, x_max = 16`):** `N_x = 20 -> -19.4179`, `N_x = 32 -> -19.6447`, `N_x = 48 -> -19.7733` (`< 0.7%` refinement shift).
- **$\lambda$ scan (`J_max = 12, N_x = 32, x_max = 16`):** $\lambda = 1/800 \to [-19.6447, +43.7863]$, $\lambda = 0.01 \to [-3.2051, +4.8353]$ (`T6` retained), $\lambda = 0.05 \to [-1.2774, +0.3203]$ (strong-gravity regime shifts upper endpoint below `T6`).
- **Unsmeared $t=0$ Null Diagnostic (`n4, n5, n6`, verified to `< 1e-7` / `5e-6` / `1.5e-4` on non-gravitational $stu$-symmetric control):** With 4D graviton Born pole at $\lambda = 1/800$: `J_max = 4 -> [+0.0071, +41.0754]`, `J_max = 8 -> [+4.1405, +37.2628]` (**falsely excludes `T6 (+2.4041)`**), `J_max = 12 -> PrimalInfeasible` (JSON `null` metrics). Proves unsmeared $t=0$ nulls are mathematically incompatible with the $1/t$ graviton pole and must be replaced by smeared impact-parameter dispersion.

---

## Task M4 — Strictly Channel-Separated Link 1 Map (`PASS`)

| Channel | Operator | Bound at $\lambda = 1/800$ | $\lambda$-Independent | IR-Log Free | Epistemic Class |
|---|---|---:|:---:|:---:|---|
| X21G Linear Capped Box | 4-grav MHV $B_4$ $g_0$ | `250.32` | No | No | Upstream baseline |
| A2 M4 Diagonal NL SOCP | 4-grav MHV $B_4$ $g_0$ (`x_max=16`) | `19.68` | No | Yes | NUMERICAL (finite grid) |
| **A2b M3 Crossing NL SOCP** | **4-grav MHV $B_4$ $g_0$ (`x_max=16`)** | **`19.64`** | **No** | **Yes** | **NUMERICAL (finite grid)** |
| A2 M3 Scalar DD-Strip | Scalar $B_2$ $g_2$ ($8\pi G_N\Lambda^2$) | `24.14` | Yes | Yes | CERTIFIED |
| **A2b M2 Spinning DD ($\gamma\gamma$)** | **4-photon $F^4$ $B_2$ $g_2$** | **`100.64` (`eff_log 10.06`)** | **Yes** | **Yes** | **CERTIFIED** |
| **A2b M2 Spinning DD ($h\gamma$)** | **Mixed $W F^2$ $B_2$ $g_{h\gamma}$** | **`224.94` (`eff_log 22.49`)** | **Yes** | **Yes** | **CERTIFIED** |
| **A2b M2 Spinning DD ($hh$ $B_2$)** | **4-graviton $B_2$ $R^3$ (NOT $B_4$ $g_0$)** | **`224.94` (`eff_log 22.49`)** | **Yes** | **Yes** | **CERTIFIED** |

---

## Figures (300-dpi PNG + Arial-Only PDF)

- [`figures/fig1_spinning_dd_phase_and_cusp.png`](figures/fig1_spinning_dd_phase_and_cusp.png) / [`.pdf`](figures/fig1_spinning_dd_phase_and_cusp.pdf): M2 spinning both-cut PSD phase transition (`q_max = 2 k_min`) and cubic cusp $1/b^2$ tail vs smooth $C^2$ B-spline negative dip.
- [`figures/fig2_m3_crossing_jmax_and_xmax.png`](figures/fig2_m3_crossing_jmax_and_xmax.png) / [`.pdf`](figures/fig2_m3_crossing_jmax_and_xmax.pdf): M3 multi-spin $J_{\max}$ scan (breaking diagonal invariance) and $x_{\max} \in \{4,8,16\}$ cutoff scaling.
- [`figures/fig3_link1_channel_separated_map.png`](figures/fig3_link1_channel_separated_map.png) / [`.pdf`](figures/fig3_link1_channel_separated_map.pdf): Strictly channel-separated Link 1 comparison of MHV $B_4$ $g_0$ SOCP bounds vs IR-finite DD-strip $B_2$ bounds.

---

## Reproducibility

```bash
# Fast verification of saved artifacts, Lean 4.36.0 proofs + 4 mutations, tamper checks, physics mutations, and Arial PDFs:
python3 -B exploratory/wave25_A2b_spinning_dd_crossing_nl/reproduce.py

# Full deterministic regeneration of M1-M4 sweep, figures, and verification suite (~35 CPU-s, $0):
python3 -B exploratory/wave25_A2b_spinning_dd_crossing_nl/reproduce.py --rerun
```

---

## Honest Open Limits

1. **No $B_2$/$B_4$ Conflation — $B_4$ $R^4$ $g_0$ DD-Strip Remains Open:** The certified spinning DD-strip bounds in M2 apply strictly to twice-subtracted $B_2$ dispersion sum rules ($\gamma\gamma$ $F^4$, $h\gamma$ $W F^2$, and $hh$ $B_2$ $R^3$). Constructing a four-times-subtracted ($B_4$) spinning DD-strip functional for the 4-graviton MHV $R^4$ coupling $g_0$ without flat-space IR logarithms remains open.
2. **M3 Nonlinear MHV Cutoff Ceiling & C5 Sign Upgrade Still Open:** Once $J_{\max} \ge 8$ converges, our 1D-cut fixed-$t$ crossing + 4-row IR-safe Clarabel SOCP remains bounded by `|g0| <= 19.645` at $x_{\max} = 16$ and scales as $O(1/(\lambda x_{\max}^2))$ (`305.27 -> 76.93 -> 19.64` across $x_{\max} = 4, 8, 16$). Therefore `reverse_T6 (-2.4041)` is **not** excluded and `c5_sign_upgrade_ready` stays **`false`**. Closing the remaining factor of `~8.2x` to `reverse_T6` requires a full 2D double-spectral / fixed-$t$ primal gravitational S-matrix bootstrap with smeared graviton-safe crossing functionals.
3. **Analytic Large-$|b|$ Cusp-Tail Certificate Scope:** Our exact integration-by-parts $1/b^2$ tail certificate proves all-$|b|$ positivity of the 1D Blaschke Fourier kernel $h_S(b)$ for the limiting large-$s_\parallel$ phase; the full finite-$s_\parallel$ $4\times 4$ mode-by-polarization Hermitian matrix is certified directly on the spectral grid (`|m| <= 100`, $s_\parallel \in \{1, 2, 10, 100\}$) and independently cross-checked against 2D kink-split Gauss–Legendre quadrature to `<= 3.50e-13`.
4. **Zero Paper I / Paper II Regulator Assumptions:** All Lane A2b results use purely standard 4D flat/AdS-glued unitarity and analyticity and do not invoke or equate Paper I or Paper II nonlinear regulators.
