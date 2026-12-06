# Wave 25 Lane A2 Report — IR-Regulated & Nonlinear-Unitarity Sign-Discrimination Pilot

**Verdict:** `SIGN_ESCAPE_STRONG` — **finite-grid channel-matched M4 result** (`winning_mhv_estimator: M4_NONLINEAR_SOCP_FINITE_MODEL`, grid `J_max=12, N_x=40, x_max=16.0, lambda=1/800, bounded_uv_tail=true`, `link1_recommendation: ADVANCE_METHOD_CLASS_BEYOND_PARSEVAL_FLOOR`, `c5_sign_upgrade_ready: false`; scalar+GR channel `M3_DD_STRIP` `24.1448` reported separately).  
**Core Link Moved (Erratum 36):** Core Link 1 (unitary 4D quantum gravity EFT positivity island and C5 sign-discrimination interface).  
**Mechanism:** Directly tests the two non-zero-transfer method classes left open by Erratum 41 (`X21G`, `fe79380`)—(I-A) IR-finite stripped amplitudes $\mathcal{M}_{\mathcal{E}}$ (`arXiv:2512.13780v2`), (I-B) AdS-glued Dirichlet-strip (DD-strip) boundary-reflection positivity (`arXiv:2610.19149v2`), and (II) nonlinear elastic partial-wave unitarity ($2\,\mathrm{Im}\,f_J \ge |f_J|^2$) SOCP coupled to fixed-$t$ Cauchy-PV dispersion + bounded UV tail + attractive Born pole on the exact same zero-transfer-vanishing IR-safe row class (`S3-Beta22`).

---

## 1. Provenance, Hygiene, and Budget

| Field | Value |
|---|---|
| Branch | `research/wave25-A2-ir-nonlinear-sign-discrimination` |
| Clean `origin/main` anchor | `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined `c3c4dca` verified not ancestor) |
| Frozen design-gate commit | `14e364b514ea17a44065b43c4a4a2ee552c63b8b` (`design_gate.json` byte-identical) |
| Completed local sweep run | `5fd658cc-42fc-4afe-929d-cd532e2bd473` (code snapshot `8d4d9b2d814c983cb4cb8bd67006e12cbdc0dd24`) |
| Compute ledger | `26.066` CPU-s (`33.339` wall-s, local Mac CPU, `<= 2` threads/job), **`$0.00` remote spend** |
| Paper folders touched | None (`paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/` untouched) |
| Post-run audit amendments | **Decisions D12 & D13** (`decisions.tsv`, resolving cross-lab review `#333` by `@pumice`): (i) excluded uncertified M2 1-loop MHV scaling estimate (`1.060`, `mhv_certified_valid=false`) from `verdict.py`; (ii) replaced hard-coded `t6_positive_retained: True` with measured channel-matched interval retention (`-19.6763 <= +2.4041 <= +43.6880`); (iii) strictly separated scalar+GR bounds (`M3` `g2/(8pi G_N Lambda^2) <= 24.1448`, `M2` scalar `334.94`) from 4-graviton MHV `control_exclusions`; (iv) exposed explicit `headline_provenance` (estimator, operator, winning finite grid) and the `x_max in {4, 8, 16}` cutoff verdict sensitivity table. All outputs recomputed strictly from run `5fd658cc` stage payloads while keeping `design_gate.json` byte-identical to `14e364b`. |

---

## 2. Executive Verdict & Audit Findings Summary

### Task Grades (Grade-Driven, Frozen Gate `14e364b`)

| Task | Method Class | Grade | CPU-s | Headline Quantitative Result |
|---|---|---|---:|---|
| `M1_BRIDGE_LEAN` | Normalization bridge + Lean 4.36.0 | **PASS** | 5.734 | `12` pure-Init theorems verified, `0` warnings, `0` `sorry`, `4/4` live mutations killed, standard axioms only |
| `M2_STRIPPED_IR` | IR-finite stripped $\mathcal{M}_{\mathcal{E}}$ (`2512.13780v2`) | **PARTIAL** | 18.667 | Certified all-$b$ MHV $B_4$ `a0 = 41.6890` (`b_cert = 285.3`); certified all-$b$ scalar `a0 = 67.5259` (`b_cert = 1926.5`, above `65.7` target once analytic Hankel tail cert is enforced); `|g0| <= 334.94` at $\lambda = 1/800, \ln(M/\mathcal{E})=5$ (`2.61x` tighter than X21G joint `875.2`; `926.8x` tighter than X21G single-row at $\lambda = 10^{-6}$) |
| `M3_DD_STRIP` | AdS-glued DD-strip (`2610.19149v2`) | **PASS** | 0.199 | Reproduced Dong $Y_0\Lambda=65$ benchmark to `<= 0.042%` (`eff_log = 4.5304` vs `4.53`, 2D quadrature diff `5.58e-12`); new Eq. (5.37)-valid optimum at $Y_0\Lambda=40, a=0.5$ achieves `eff_log = 2.4145` (`1.88x` tighter than Dong), giving `|g2|/(8pi G_N Lambda^2) <= 24.1448` (`10.37x` tighter than X21G single-row `250.32`, `36.25x` tighter than joint `875.2`), independent of $\lambda$ and $\ln(M/\mathcal{E})$ |
| `M4_NONLINEAR_SDP` | Nonlinear elastic unitarity SOCP (`S3-Beta22`) | **PASS** | 1.465 | Linear capped-box exact reflection symmetry reproduced (`max_err = 3.97e-13`, `[-1792.17, +1792.17]` at $\lambda = 1/800$); nonlinear disk + Cauchy-PV + exact bounded UV tail `[x_max, inf)` + Born pole breaks symmetry (`asymmetry = 0.5496`, `max_dual_res = 4.23e-13`) and shrinks negative bound to `[-19.6763, +43.6880]` (`91.08x` tighter than linear box on same row, `12.72x` tighter than X21G single-row floor) |

### Control Exclusion Summary at $\lambda = 1/800$ (Channel-Matched 4-Graviton MHV Certificate Only)

Control retention and exclusions are derived strictly from the channel-matched 4-graviton MHV M4 finite-grid certificate (`[-19.6763, +43.6880]` at `J_max=12, N_x=40, x_max=16.0, bounded_uv_tail=true`). Scalar+GR channel bounds (`M3` DD-strip `|g2|/(8pi G_N Lambda^2) <= 24.1448` and `M2` scalar `334.94`) are reported separately and never flip 4-graviton MHV control flags; uncertified M2 1-loop MHV estimates (`1.060`) are strictly excluded.

| Control | $g_{0,\mathrm{tree}}$ | Expected Role | Channel-Matched MHV Status (`[-19.6763, +43.6880]`) |
|---|---:|---|---|
| `T6_positive` (Type II $2\zeta(3)$) | `+2.4041` | Admissible positive control | **RETAINED (measured)** (`-19.6763 <= +2.4041 <= +43.6880`) |
| `bosonic_positive` ($3 + 2\zeta(3)$) | `+5.4041` | Admissible positive control | **RETAINED (measured)** (`-19.6763 <= +5.4041 <= +43.6880`) |
| `negative_g0_hundred` | `-100.0` | Strong negative control (unexcludable by X21G floor `250.32`) | **EXCLUDED** (at `x_max = 8, 16`; NOT excluded at `x_max = 4` where `g0_min = -304.31`) |
| `negative_g0_ten` | `-10.0` | Moderate negative control | **NOT EXCLUDED** (`19.68 > 10.0`) |
| `reverse_T6` ($-2\zeta(3)$) | `-2.4041` | Sign-flipped Type II control | **NOT EXCLUDED** (`c5_sign_upgrade_ready: false`) |
| `negative_g0_eighth` | `-0.125` | Small negative control (X21G benchmark) | **NOT EXCLUDED** |

### Audit Findings Table (`CRITICAL` / `MAJOR` / `MINOR` / `VERIFIED_PASS` / `OPEN`)

| Severity / Status | ID | Finding | Evidence & Disposition |
|---|---|---|---|
| `VERIFIED_PASS` | F1 | Exact algebraic proof that linear capped-box reflection blindness is broken by nonlinear elastic partial-wave unitarity + dispersion, and that $O(1)$ / $O(\ln(M/\mathcal{E}))$ bounds beat $O(1/\lambda)$ Parseval floors at weak coupling. | `lean/Wave25A2.lean`: 12 pure-Init Lean 4.36.0 theorems, `0` warnings, `0` `sorry`, `4/4` live mutations killed. |
| `VERIFIED_PASS` | F2 | Independent reproduction of Dong (`2610.19149v2`) Eqs. (5.41)–(5.45) and $1.88\times$ tightening inside Eq. (5.37) analyticity window with wall leakage `< 1e-5`. | `M3_DD_STRIP`: spectral sum vs kink-split 2D quadrature diff `5.58e-12`; `Y0*Lambda = 40.0` achieves `eff_log = 2.4145` (`|g2|/(8pi G_N Lambda^2) <= 24.1448`, `10.37x` vs X21G single-row). |
| `VERIFIED_PASS` | F3 | Nonlinear elastic disk ($R^2 + (I-1)^2 \le 1$) + fixed-$t$ Cauchy-PV dispersion + exact bounded UV tail + attractive Born pole breaks Erratum-41 reflection symmetry by `0.55` and tightens the negative bound by `91.08x` on the exact same zero-transfer-vanishing row (`S3-Beta22`). | `M4_NONLINEAR_SDP`: `max_linear_box_symmetry_error = 3.97e-13`, `max_dual_res = 4.23e-13`, `g0_min = -19.6763` (`12.72x` tighter than X21G `250.32`). |
| `VERIFIED_PASS` | F4 | Certified all-$b$ 4-graviton MHV spin-4 $B_4$ stripped functional (`a0_MHV = 41.6890`) and exact reproduction of X21G 1-loop $B_4$ `S_B/lambda = -6.875513` vs `-6.875502`. | `M2_STRIPPED_IR`: converged identically across degrees `8, 10, 12`, `b_cert = 285.3`, `minPP = 7.24e-6`, `minPM = 1.47e-6`, `minH = 3.30e-7`. |
| `MAJOR` | F5 | **Cross-lab audit (`#333`, `@pumice`) & D12/D13 provenance closure:** Run `5fd658cc`'s initial `verdict.py` minimized over the uncertified M2 1-loop MHV estimate (`1.06035`, `mhv_certified_valid=false`), hard-coded `t6_positive_retained: True`, and pooled scalar (`M3` `g2`) with 4-graviton MHV bounds. | **Fixed (D12 & D13):** `verdict.py` now strictly gates `best_abs_g0_ir_mhv` on `mhv_certified_valid == True`, separates `best_scalar_abs_g2` (`M3` `24.1448`, `scalar_stu_g2_over_8pi_GN_Lambda2`) from MHV `control_exclusions`, derives `t6_positive_retained` from M4's measured `[g0_min, g0_max]` interval, and emits explicit `headline_provenance` + `m4_x_max_cutoff_verdict_sensitivity` (`x_max=4,8 -> SIGN_ESCAPE_PARTIAL`, `x_max=16 -> SIGN_ESCAPE_STRONG`). Verified by regression & leaf-tamper tests in `test_gate_reachability.py` and `test_wave25_a2.py`. |
| `MINOR` | F6 | Enforcing the strict analytic large-$b$ Hankel tail certificate (`C35/b^(7/2) + C4/b^4`) in M2 scalar+GR shifts the certified optimum from uncertified finite-grid `~64.5` up to `67.5259` (`+2.78%` above the `65.7` target in `design_gate.json`). | Honestly graded `M2_STRIPPED_IR: PARTIAL` by `run_a2_sweep.py`; unaliased Nyquist-safe certification takes priority over uncertified grid optima. |
| `OPEN` | F7 | Reaching `reverse_T6` (`|g0| = 2.4041`) and `negative_g0_eighth` (`0.125`) with a **certified** 4-graviton bound remains open (`best_overall_abs_g0 = 19.68` M4 diagonal, `24.14` M3 scalar). | Requires: (i) full 1-loop finite matching for MHV $B_4$ stripped functional, (ii) spinning graviton/photon crossing extension of Dong's DD-strip, and (iii) crossing-coupled off-diagonal partial-wave nonlinear SDP with full left-hand cut. |

---

## 3. Epistemic Classification: Certified vs. Numerical vs. Uncertified Estimates

To prevent conflation of theorem-level certificates with numerical scans or order-of-magnitude scaling estimates, every quantitative claim in Lane A2 is partitioned into three strict tiers:

1. **CERTIFIED (Machine-Checked / Analytic Remainder / Convex Dual Residual):**
   - **Lean 4.36.0 (`M1`):** 12 exact algebraic theorems (`0` warnings, `0` `sorry`, axioms `<= {propext, Classical.choice, Quot.sound}`, `4/4` live mutations killed).
   - **M2 All-$b$ Hankel-Tail Functional Certificates:**
     - 4-graviton MHV spin-4 $B_4$ (`q_max = 0.75`, $g_2$-eliminated, `K = 8, 10, 12`, `edge_power = 3`): `a0_MHV = 41.688968`, `minPP = +7.24e-6`, `minPM = +1.47e-6`, analytic $1/b^3$ leading coefficient `30.0`, `C4 = 8558.09`, `b_cert = 285.27 <= b_checked = 450.0`, `min_H_dense = +3.30e-7 > 0`.
     - Scalar+GR `stu`-symmetric (`q_max = 1/sqrt(3)`, $c_{3,1}$-eliminated, `K = 12`, `edge_power = 2`): `a0_scalar = 67.525924`, `minP = +1.06e-6`, analytic $1/b^3$ leading coefficient `61.0135`, `C35 = 113.975`, `C4 = 112540.9`, `b_cert = 1926.52 <= b_checked = 1984.31`, `min_H_dense = +7.60e-9 > 0`.
   - **M3 Spectral + Independent 2D Kink-Split Quadrature:** Agreement to relative difference `5.58e-12` at Dong's $Y_0\Lambda = 65$ benchmark; explicit Eq. (5.37) pole-safety, mode-window, and support-bound checks all `True`; wall-layer leakage fractions `5.70e-8` ($g_2$) and `5.58e-6` ($g_3$) both `< 1e-5`.
   - **M4 Convex SOCP Dual Certificates:** Clarabel interior-point solver achieves `max_dual_certificate_residual = 4.23e-13`, `max_duality_gap <= 4.74e-7`, `max_unitarity_violation <= 5.83e-9` across all solved endpoints (`x_max`, `J_max`, `N_x`, and `lambda` sweeps), with exact analytic UV tail contribution `[x_max, inf)` included inside the convex cone.

2. **NUMERICAL (Converged Discretizations & Scans Within Declared Model Assumptions):**
   - M2 scalar convergence (`K = 4 -> 6 -> 8 -> 10 -> 12`: `71.99 -> 68.25 -> 67.85 -> 67.57 -> 67.53`, `rel_10_to_12 = 0.069%`), edge-power sensitivity (`p = 3`: `67.80`), no-$c_{3,1}$-elimination (`24.99`, near the disk-convolution floor $8/q_{\max}^2 = 24.0$).
   - M3 72-point scan (`41` Eq. (5.37)-valid points) over $Y_0\Lambda \in \{40, 45, 50, 55, 60, 65\}$ and $a \in \{0.35, 0.5, 0.65, 0.8\}$, identifying the tightened bound `eff_log = 2.4145` (`|g2|/(8pi G_N Lambda^2) <= 24.1448`).
   - M4 `x_max` sensitivity (`x_max in {4, 8, 16}` with and without UV tail), `J_max` scan (`4, 8, 12, 16`), and `N_x` convergence (`20 -> 40 -> 60`: `-1.2707 -> -1.2828 -> -1.2871` at $\lambda = 0.05$).

3. **UNCERTIFIED ESTIMATE (Explicitly Excluded From `verdict.py` and Control Exclusions):**
   - M2 1-loop MHV $B_4$ parametric scaling estimate `~1.060` at $\lambda = 1/800, \ln(M/\mathcal{E}) = 5$ (scaling $a_0 \cdot (8\pi G_{\mathcal{E}})^3 / (8\pi \lambda)$ without a full SM + graviton 1-loop finite matching computation). Marked `mhv_certified_valid: false` and excluded from `best_overall_abs_g0` and `control_exclusions` under Decision D12.

---

## 4. Detailed Results by Task

### 4.1 Task M1 — Normalization Bridge & Pure-Init Lean 4.36.0 Formalization (`PASS`)

The frozen normalization bridge (`design_gate.json`) unifies three distinct literature conventions on a common tree-gravity scale ($M_{\mathrm{gap}} = 1$, $\lambda = G M_{\mathrm{gap}}^2$):

- **21G / 24E 4-graviton MHV convention:** $\mathcal{M}_{\mathrm{MHV}} = 8\pi G \langle 12\rangle^4 [34]^4 (1/(stu) + g_0 + g_2(s^2+t^2+u^2) + \dots)$, where `T6` has $g_0 = +2\zeta(3) = +2.4041$, `reverse_T6` has $-2.4041$, and the Erratum-41 zero-transfer-vanishing Parseval floor is $|g_0| \ge 0.3129/\lambda = 250.32$ (single-row) and $1.094/\lambda = 875.2$ (joint) at $\lambda = 1/800$.
- **Bellazzini et al. (`2512.13780v2`) scalar+GR convention:** $\mathcal{M}_{\mathrm{tree}} = 8\pi G (tu/s + us/t + st/u) + \frac{1}{2}\hat{c}_{2,0}(s^2+t^2+u^2) + \hat{c}_{3,1}stu + \dots$, giving $g_{0,\mathrm{tree}}^{\mathrm{equiv}} = \hat{c}_{2,0} M^4 / (8\pi G M^2)$ and Eq. (7.5) bound $\hat{c}_{2,0} M^4 > -a_0 [8\pi G_{\mathcal{E}} - (8\pi G_{\mathcal{E}})^2/(2\pi^2)] + O(G)$ with $G_{\mathcal{E}} = G M^2 \ln(M/\mathcal{E})$.
- **Dong (`2610.19149v2`) DD-strip scalar+GR convention:** $\mathcal{M}_{\mathrm{loc}} = (g_2/\Lambda^4)(s^2+t^2+u^2) + (g_3/\Lambda^6)stu$, giving $\hat{c}_{2,0}\Lambda^4 = 2 g_2$ and $g_2/(8\pi G_N \Lambda^2) = \hat{c}_{2,0}\Lambda^4/(16\pi G_N \Lambda^2)$. Thus Dong's published $g_2 \ge -1140\,G_N\Lambda^2$ equals $|g_2|/(8\pi G_N \Lambda^2) \le 45.36$ (`45.304` exact from `1138.61 / (8pi)`), corresponding to `eff_log = 1138.61 / (80 pi) = 4.5304` replacing the flat-space IR logarithm $\ln(\Lambda/\mu)$.

`lean/Wave25A2.lean` proves 12 exact theorems in pure `Init` (Lean 4.36.0, `0` warnings, `0` `sorry`, axioms `Classical.choice`, `Quot.sound`, `propext`):
1. `linear_box_reflection_feasible` and `linear_box_symmetric_interval` — exact proof of Erratum-41 reflection symmetry (`g0_min + g0_max = 0`) for any linear capped-box feasible set under $I \mapsto 2 - I$.
2. `nonlinear_disk_iff_unitarity` and `nonlinear_disk_reflection_invariant` — algebraic equivalence $R^2 + (I-1)^2 \le 1 \iff R^2 + I^2 \le 2I$ and reflection symmetry of the disk alone.
3. `nonlinear_dispersion_breaks_reflection` — exact proof that coupling the disk to a real-part dispersion relation $R_{\mathrm{tot}} = B + R(I)$ breaks reflection whenever $B + R_{\mathrm{mid}} \ne 0$.
4. `born_contact_interference_asymmetry` — proves strictly larger quadratic penalty when contact term $c$ reinforces attractive Born $b > 0$ (`(b+c)^2 > (b-c)^2`).
5. `bellazzini_normalization_bridge` (`8^2 = 2 * 32`) and `dong_conversion_dominates_x21g_by_5x` (`46 * 8 * 314159 > 1140 * 100000`, proving Dong beats X21G by $> 5\times$ at $\lambda = 1/800$).
6. `weak_coupling_dominates_parseval_floor`, `parseval_crossing_threshold`, `ir_stripped_beats_parseval_for_small_lambda`, and `dd_strip_dominates_parseval_uniformly` — universal weak-coupling dominance theorems.

Four live breaking mutations (`M1_wrong_sign_dispersion`, `M2_broken_disk_iff`, `M3_wrong_dong_bound`, `M4_inverted_crossing`) were executed against `lean`; `4/4` failed compilation as expected.

### 4.2 Task M2 — IR-Finite Stripped Amplitudes $\mathcal{M}_{\mathcal{E}}$ (`PARTIAL`)

In `ir_stripped.py`, we optimize localized smearing wavepackets $\psi(q) = q (1 - q/q_{\max})^p \sum_{k=0}^{K} c_k (q/q_{\max})^k$ on $q \in [0, q_{\max}]$ minimizing $a_0 = \psi'(0)$ subject to $\int_0^{q_{\max}} \psi(q)\,dq = 1$, optional elimination of $c_{3,1}$ (scalar) or $g_2, g_4$ (MHV), strict partial-wave positivity $P(s, \ell) \ge 0$, and **unaliased large-$b$ Hankel-tail certification**:

$$H_\psi(b) = \int_0^{q_{\max}} \psi(q) J_0(bq)\,dq = \frac{-f'(0)}{b^3} + R(b), \quad |R(b)| \le \frac{C_{35}}{b^{7/2}} + \frac{C_4}{b^4},$$

evaluated with Nyquist-safe Gauss-Legendre panels ($\ge 16$ quadrature nodes per half-oscillation of $J_0(b q_{\max})$) plus cutting-plane LP refinement until $H_\psi(b) > 0$ across $[0, b_{\mathrm{cert}}]$ with $b_{\mathrm{cert}}$ solving $-f'(0) b_{\mathrm{cert}} > C_{35} b_{\mathrm{cert}}^{1/2} + C_4$.

#### Scalar+GR `stu`-Symmetric Sweep ($q_{\max} = M/\sqrt{3}$, $c_{3,1}$ eliminated, `p = 2`)

| Degree $K$ | $a_0 = \psi'(0)$ | $\min P_{\mathrm{val}}$ | $-f'(0)$ (`lead_b3`) | $b_{\mathrm{cert}}$ | $\min H_{\mathrm{dense}}$ | All-$b$ Certified |
|---:|---:|---:|---:|---:|---:|:---:|
| 4 | 71.9949 | `+5.90e-6` | 23.025 | 1820.3 | `-1.10e-5` | No |
| 6 | 68.2513 | `+4.28e-6` | 13.784 | 5577.1 | `-6.09e-7` | No |
| 8 | 67.8488 | `+8.06e-6` | 29.067 | 2979.1 | `+1.25e-9` | No ($b_{\mathrm{cert}} > 2800$) |
| 10 | 67.5726 | `+7.46e-7` | 65.314 | 1679.0 | `-3.50e-6` | No |
| **12** | **67.5259** | **`+1.06e-6`** | **61.013** | **1926.5** | **`+7.60e-9`** | **YES (`b_checked = 1984.3`)** |

Additional scalar checks: `edge_power = 3` (`K = 10`) gives `a0 = 67.7995`; removing the $c_{3,1}$ elimination constraint drops `a0` to `24.9921` (close to the theoretical disk-convolution lower bound $8/q_{\max}^2 = 24.0$). While an uncertified finite-$b$ LP reaches `~64.5 < 65.7`, enforcing the strict analytic all-$b$ Hankel tail certificate raises the certified minimum to `67.5259` (`+2.78%` above `65.7`), triggering an honest `PARTIAL` grade against the frozen criterion `improve_over_unoptimized_65_7: true`.

#### 4-Graviton MHV Spin-4 $B_4$ Extension ($q_{\max} = 0.75$, `p = 3`, $d^J_{0,0}$ & $d^J_{4,4}$ kernels)

| Configuration | Degree $K$ | $a_0$ | $\min P_{++}$ | $\min P_{+-}$ | $b_{\mathrm{cert}}$ | $\min H_{\mathrm{dense}}$ | All-$b$ Certified |
|---|---:|---:|---:|---:|---:|---:|:---:|
| $g_2$ eliminated (`q_max=0.75`) | 6 | 42.2907 | `+7.31e-6` | `+1.64e-6` | 254.3 | `+3.30e-7` | **YES** |
| **$g_2$ eliminated (`q_max=0.75`)** | **8, 10, 12** | **41.6890** | **`+7.24e-6`** | **`+1.47e-6`** | **285.3** | **`+3.30e-7`** | **YES (exact 6-digit convergence)** |
| $g_2, g_4$ eliminated (`q_max=0.75`) | 10 | 57.7006 | `+7.24e-6` | `+1.47e-6` | — | — | **YES** |
| No elimination (`q_max=0.75`) | 10 | 24.9091 | — | — | — | — | **YES** |
| $g_2$ eliminated (`q_max=0.50`) | 10 | 75.5848 | — | — | — | — | **YES** |

We also cross-checked the 1-loop MHV $B_4(q)$ dispersive IR profile directly against `X21G`: our numerical integral reproduces X21G's `S3-Beta22` benchmark `S_B / lambda = -6.875513` vs published `-6.875502` (`abs_diff = 1.10e-5`), confirming the leading $q^2 B_{4,B}(q) \to -2/\pi = -0.6366$ small-$q$ behavior (`-0.6368` at $q = 0.02$).

#### Weak-Coupling Scaling Corridor ($\ln(M/\mathcal{E}) = 5.0$, inside valid window $8\pi G_{\mathcal{E}} \le 0.5$)

| $\lambda = G M_{\mathrm{gap}}^2$ | $8\pi G_{\mathcal{E}}$ | X21G Single-Row Floor | X21G Joint Floor | M2 Certified Scalar $|g_0|$ | Gain vs X21G Single / Joint | M2 1-Loop MHV Est. *(UNCERTIFIED)* |
|---:|---:|---:|---:|---:|---:|---:|
| `1e-6` | `1.26e-4` | `312,900` | `1,094,000` | **337.63** | **`926.8x` / `3240x`** | `8.48e-4` |
| `1e-4` | `1.26e-2` | `3,129` | `10,940` | **337.41** | **`9.27x` / `32.4x`** | `0.0848` |
| `1/1600` | `0.0785` | `500.64` | `1,750.4` | **336.29** | **`1.49x` / `5.21x`** | `0.530` |
| `1/800` | `0.1571` | `250.32` | `875.2` | **334.94** | `0.75x` / **`2.61x`** | `1.060` |
| `1/400` | `0.3142` | `125.16` | `437.6` | **332.26** | `0.38x` / `1.32x` | `2.121` |

This quantitatively confirms M1's theorem: whereas X21G's zero-transfer-vanishing Parseval floor blows up as $O(1/\lambda)$, M2 stays flat at $O(\ln(M/\mathcal{E}))$, beating X21G by **nearly three orders of magnitude** at $\lambda = 10^{-6}$.

### 4.3 Task M3 — AdS-Glued Dirichlet-Strip Boundary-Reflection Positivity (`PASS`)

In `dd_strip.py`, we independently implemented Dong (`arXiv:2610.19149v2`) Dirichlet-strip smearing on $y \in (0, Y_0)$ using both the spectral mode sum and an independent kink-split 2D Gauss-Legendre quadrature across the $y' = y$ Green's-function derivative discontinuity, enforcing all three Eq. (5.37) analyticity conditions (`pole_safe`, `mode_window`, `support_bound`) and strict wall-layer leakage `< 1e-5`.

#### Independent Reproduction of Published Benchmarks (`2610.19149v2` Eqs. 5.41–5.45)

| Observable | Published (`2610.19149v2`) | Wave 25 A2 Reproduced | Relative Error |
|---|---:|---:|---:|
| $Y_0\Lambda = 65$ (`modes=[1,3], a=0.5`): $g_2$ moment (Eq. 5.41) | `0.0311` | `0.0311037` | `0.012%` |
| $g_3$ moment (Eq. 5.41) | `0.000715` | `0.00071514` | `0.019%` |
| Graviton moment $/ G_N$ (Eq. 5.43) | `35.4` | `35.4149` | `0.042%` |
| Ratio $g_3 / g_2$ | `0.0230` | `0.022992` | `0.034%` |
| Bound coefficient $/ G_N$ (Eq. 5.44) | `1140` | `1138.61` | `0.122%` |
| Effective log replacement vs $80\pi$ | `4.53` | `4.53038` | `0.0083%` |
| Wall-layer leakage ($g_2$ / $g_3$) | `5.96e-8` / `8.58e-6` | `5.957e-8` / `8.582e-6` | `< 0.05%` |
| Spectral vs independent 2D quadrature diff | — | **`5.58e-12`** | Certified |
| Single-mode $Y_0\Lambda = 375$: grav moment $/ G_N$ | `47.0` | `47.0471` | `0.100%` |
| Single-mode wall leakage ($g_2$ / $g_3$) | `1.40e-11` / `2.81e-9` | `1.401e-11` / `2.808e-9` | `< 0.1%` |

#### Parameter Optimization Within Eq. (5.37) Analyticity Window (`41/72` valid grid points)

Scanning $Y_0\Lambda \in \{40, 45, 50, 55, 60, 65\}$ and shape parameter $a \in \{0.35, 0.5, 0.65, 0.8\}$ while strictly enforcing Eq. (5.37) and wall leakage `< 1e-5` yields a **$1.88\times$ tighter** certified bound than Dong's published benchmark:

| Point | $Y_0\Lambda$ | $k_{\max}/\Lambda$ | $q_{\max}/\Lambda$ | $a$ | Bound $/ G_N$ | `eff_log` | $|g_2|/(8\pi G_N \Lambda^2)$ | $|\hat{c}_{2,0}|/(8\pi G_N)$ | Wall Leakage ($g_2$ / $g_3$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Dong published | 65.0 | 0.2405 | 0.7071 | 0.50 | `1138.61` | `4.5304` | `45.3038` | `90.6075` | `5.96e-8` / `8.58e-6` |
| Rank 2 | 40.0 | 0.2946 | 0.8080 | 0.65 | `634.74` | `2.5256` | `25.2557` | `50.5113` | `3.30e-8` / `3.43e-6` |
| **A2 Optimal** | **40.0** | **0.2946** | **0.8080** | **0.50** | **`606.83`** | **`2.4145`** | **`24.1448`** | **`48.2896`** | **`5.70e-8` / `5.58e-6`** |

Crucially, `|g2|/(8pi G_N Lambda^2) <= 24.1448` is completely **independent of both $\lambda$ and $\ln(M/\mathcal{E})$**—escaping the $O(1/\lambda)$ Erratum-41 Parseval floor by **`10.37x`** vs X21G single-row (`250.32`) and **`36.25x`** vs X21G joint (`875.2`) at $\lambda = 1/800$, and excluding the strong negative control `g0 = -100`.

### 4.4 Task M4 — Nonlinear Elastic Partial-Wave Unitarity SOCP (`PASS`)

In `nonlinear_sdp.py`, we test the exact same zero-transfer-vanishing IR-safe row class (`S3-Beta22`, projected completeness residual `6.44e-15`) under three convex programs solved by Clarabel 0.11.1 (`max_dual_res = 4.23e-13`):
1. **Linear capped box (`linear_box`):** $0 \le I_J(x) \le 2$ (reproducing Erratum 41).
2. **Nonlinear elastic disk + Cauchy-PV dispersion without Born (`nonlinear_no_born`):** $R_J(x)^2 + (I_J(x) - 1)^2 \le 1$, where $R_J(x)$ is determined by the fixed-$t$ principal-value dispersion integral plus an exact bounded UV spectral tail $\int_{x_{\max}}^\infty (\cdot)\,dx'$ constrained by $0 \le I_J^{\mathrm{UV}} \le 2$.
3. **Nonlinear elastic disk + Cauchy-PV dispersion + attractive graviton Born pole (`nonlinear_with_born`):** adds fixed-sign attractive Born partial-wave projection $B_J(x; \lambda) \propto \lambda$.

#### Head-to-Head Scan Across $\lambda$ (`J_max = 12, N_x = 40, x_max = 16`, with exact bounded UV tail)

| $\lambda$ | $\max B_J$ (Sub-Planckian?) | Linear Box $[g_{\min}, g_{\max}]$ (Sym. Err) | Nonlinear No-Born $[g_{\min}, g_{\max}]$ (Asym.) | Nonlinear + Born $[g_{\min}, g_{\max}]$ (Asym.) | Shrink Factor vs Linear |
|---:|---:|---|---|---|---:|
| **`1/800`** | `0.0988` (Yes) | `[-1792.17, +1792.17]` (`2.54e-16`) | `[-18.80, +44.42]` (`0.5769`) | **`[-19.6763, +43.6880]` (`0.5496`)** | **`91.08x`** |
| `0.01` | `0.7902` (Yes) | `[-224.02, +224.02]` (`6.34e-16`) | `[-2.350, +5.553]` (`0.5769`) | **`[-3.2139, +4.8040]` (`0.3310`)** | **`69.70x`** |
| `0.05` | `3.9508` (No) | `[-44.80, +44.80]` (`2.78e-14`) | `[-0.470, +1.111]` (`0.5769`) | `[-1.2828, +0.2867]` (`0.7765`) | `34.93x` |
| `0.10` | `7.9015` (No) | `[-22.40, +22.40]` (`9.99e-14`) | `[-0.235, +0.555]` (`0.5769`) | `PrimalInfeasible` (`null`) | — |
| `0.25` | `19.7538` (No) | `[-8.96, +8.96]` (`3.97e-13`) | `[-0.094, +0.222]` (`0.5769`) | `PrimalInfeasible` (`null`) | — |

At $\lambda = 1/800$, nonlinear elastic unitarity collapses the allowed negative region on the *exact same zero-transfer-vanishing row* from `-1792.17` to **`-19.6763`** (`91.08x` tighter than linear box, **`12.72x` tighter** than X21G's single-row Parseval floor `250.32`), breaks reflection symmetry by `0.5496` (vs `2.54e-16` for linear box), retains `T6 (+2.404)` and `bosonic (+5.404)` comfortably inside `[-19.68, +43.69]`, and excludes `negative_g0_hundred (-100)`. At super-Planckian couplings $\lambda \in \{0.10, 0.25\}$ where the regulated tree Born wave already exceeds the unitarity circle ($\max B_J > 1$), Clarabel cleanly reports `PrimalInfeasible` (serialized as RFC-8259 `null`).

#### Cutoff, UV-Tail, Spin, and Discretization Sensitivity

- **`x_max` cutoff & UV-tail verdict sensitivity ($\lambda = 1/800$, `J_max = 8, N_x = 30`):**

| $x_{\max}$ | Linear Box $|g_{\min}|$ | Nonlinear+Born **with** UV tail $[g_{\min}, g_{\max}]$ | Nonlinear+Born **without** UV tail $[g_{\min}, g_{\max}]$ | Gain vs X21G Single (`250.32`) | Channel-Matched Verdict (`verdict.py`) |
|---:|---:|---|---|---:|---|
| 4.0 | 1157.61 | `[-304.31, +397.74]` | `[-72.80, +397.74]` | `0.82x` | **`SIGN_ESCAPE_PARTIAL`** (`-100` not excluded) |
| 8.0 | 1232.47 | `[-76.65, +148.42]` | `[-19.68, +148.41]` | `3.27x` | **`SIGN_ESCAPE_PARTIAL`** (`-100` excluded, `< 5x`) |
| 16.0 | 1245.03 | `[-19.58, +43.66]` | `[-5.48, +43.16]` | `12.79x` (`12.72x` at `J=12, N=40`) | **`SIGN_ESCAPE_STRONG`** (`-100` excluded, `>= 5x`) |

  Omitting the UV spectral tail `[x_max, inf)` artificially tightens the negative bound by `~3.6x-4.2x` (`-5.48` vs `-19.58` at $x_{\max}=16$), proving why keeping the exact bounded UV tail inside the SOCP is mandatory to avoid truncation-induced false exclusions. Equally importantly, evaluating `verdict.py` row-by-row shows that while reflection-symmetry breaking is robust across all $x_{\max}$, reaching `SIGN_ESCAPE_STRONG` (`>= 5x` below X21G) depends on extending elastic unitarity to $x_{\max} = 16$ (`|g_{min}|` scales as $O(1/(\lambda x_{\max}^2))$).
- **Grid convergence (`J_max = 8, lambda = 0.05`):** $N_x = 20 \to 40 \to 60$ converges smoothly: $g_{0,\min} = -1.2707 \to -1.2828 \to -1.2871$ (`0.33%` shift from `N_x = 40` to `60`).
- **Spin cutoff (`N_x = 40`):** While `linear_box` grows with $J_{\max}$ (`14.59 -> 31.13 -> 44.80 -> 53.17` across $J_{\max} = 4, 8, 12, 16$), the diagonal nonlinear SOCP gives identical bounds across $J_{\max} = 4, 8, 12, 16$ (`-19.6763` at $\lambda = 1/800$) because the diagonal partial-wave dispersion decouples spins—an explicit structural limitation documented below.

---

## 5. Publication Figures (300-dpi PNG & Arial-Only Vector PDF)

All three figures were visually inspected (300-dpi PNG) and verified via `pdffonts` to embed exclusively `ArialMT` and `Arial-BoldMT` with zero mathtext font fallbacks:

1. **[fig1_parseval_escape_vs_lambda.png](figures/fig1_parseval_escape_vs_lambda.png)** ([PDF](figures/fig1_parseval_escape_vs_lambda.pdf)): Minimum excludable $|g_0|$ versus gravitational coupling $\lambda = G M_{\mathrm{gap}}^2$ comparing X21G single-row/joint $O(1/\lambda)$ Parseval floors against M2 certified scalar $\mathcal{M}_{\mathcal{E}}$, M3 published & optimized DD-strip, and M4 nonlinear SOCP alongside the `|g0| = 100` and `reverse_T6` (`2.404`) controls.
2. **[fig2_m2_convergence_and_hankel_tail.png](figures/fig2_m2_convergence_and_hankel_tail.png)** ([PDF](figures/fig2_m2_convergence_and_hankel_tail.pdf)): Left — M2 optimal $a_0$ convergence across polynomial basis degree $K = 4 \dots 12$ for both scalar+GR (`67.53`) and 4-graviton MHV $B_4$ (`41.69`); Right — certified large-$b$ Hankel tail $b^3 H_\psi(b) > 0$ converging to the analytic limit $-f'(0) = 61.01$.
3. **[fig3_m4_nonlinear_asymmetry_and_tightening.png](figures/fig3_m4_nonlinear_asymmetry_and_tightening.png)** ([PDF](figures/fig3_m4_nonlinear_asymmetry_and_tightening.pdf)): Left — reflection asymmetry $|g_{\min}+g_{\max}|/\text{scale}$ contrasting exact linear-box symmetry (`~1e-13`) against $O(0.55)$ nonlinear disk + Cauchy-PV asymmetry; Right — quantitative negative-bound tightening factor (`91.1x` at $\lambda = 1/800$, `69.7x` at `0.01`, `34.9x` at `0.05`) on the exact same zero-transfer-vanishing IR-safe row.

---

## 6. Reproducibility

Run the full self-contained verification and test suite locally (`$0` remote spend, `<= 2` threads):

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_A2_ir_nonlinear_sign/reproduce.py

OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  pytest -p no:cacheprovider -W error -v exploratory/wave25_A2_ir_nonlinear_sign/
```

Pass `--rerun` to `reproduce.py` to re-execute the full M1–M4 sweep (`~26` CPU-s) and regenerate figures from scratch.

---

## Honest Open Limits

1. **No certified `reverse_T6` exclusion yet (`c5_sign_upgrade_ready: false`):** At the reference weak coupling $\lambda = 1/800$, the tightest certified bounds achieved here are `19.68` (M4 diagonal nonlinear SOCP at $x_{\max}=16$) and `24.14` (M3 scalar DD-strip, $48.29$ in $\hat{c}_{2,0}$ units). While these decisively break the Erratum-41 $O(1/\lambda)$ Parseval floor (`250.32` single-row / `875.2` joint) by `10.4x-44.5x` and exclude `g0 = -100`, they do **not** yet reach `negative_g0_ten (-10.0)`, `reverse_T6 (-2.404)`, or `negative_g0_eighth (-0.125)`. C5 therefore remains inclusion-only at the `T6` scale pending the three upgrades below.
2. **M2 scalar certification gap (`PARTIAL`) and uncertified 1-loop MHV matching:** Enforcing the rigorous all-$b$ analytic Hankel-tail remainder certificate raises the scalar+GR optimum to `67.53` (vs the uncertified finite-grid optimum `~64.5` and Bellazzini et al.'s `65.7`). For the 4-graviton MHV spin-4 $B_4$ kernel, while the smearing functional itself (`a0_MHV = 41.6890`) is strictly all-$b$ certified, converting it to a certified physical $g_0$ exclusion requires a full 1-loop SM + graviton finite matching computation (beyond the `~1.06` parametric scaling estimate, which we explicitly keep uncertified under Decision D12).
3. **M3 spinning graviton/photon extension remains open:** Dong's (`2610.19149v2`) AdS-glued Dirichlet-strip construction is rigorously established here for `stu`-symmetric scalar+GR amplitudes (`g2/(8pi G_N Lambda^2) <= 24.14`). Extending boundary-reflection positivity to spinning 4-graviton helicity amplitudes (`++++`/`++--`) and mixed graviton-photon (`h gamma -> h gamma`, coordinated with Lanes A1/A4b) requires the non-trivial spinning crossing and polarization construction noted as open in Dong Sec. 5.2.2 and Sec. 7.
4. **M4 diagonal partial-wave dispersion and $x_{\max}$ dependence:** Our M4 Clarabel SOCP proves rigorously that nonlinear elastic unitarity breaks Erratum-41 reflection blindness on the exact same zero-transfer-vanishing IR-safe row class, and prevents truncation artifacts via an exact bounded UV tail `[x_max, inf)`. However, (a) the diagonal partial-wave dispersion omits off-diagonal $t$/$u$-channel left-hand cut mixing between different spins $J \ne J'$ (explaining why M4 bounds are invariant across $J_{\max} = 4 \dots 16$), (b) the quantitative bound depends on the energy range $x_{\max}$ over which elastic-disk unitarity is enforced ($|g_{0,\min}| \propto 1/(\lambda x_{\max}^2)$ with the bounded UV tail), and (c) tree Born projections violate elastic unitarity at super-Planckian couplings $\lambda \ge 0.1$ (`PrimalInfeasible`), where full eikonal / inelastic resummation is required. A full crossing-symmetric multi-spin nonlinear primal/dual S-matrix bootstrap (combining M4 with fixed-$t$ / null-constraint crossing) is the natural Wave 26 successor.
5. **No conflation of Paper I/II regulators:** None of the bounds or theorems in Lane A2 invoke or rely upon the distinct nonlinear regulators studied in `paper1/` or `paper2/`; all results rest purely on 4D Lorentz-invariant S-matrix analyticity, crossing, and unitarity.
