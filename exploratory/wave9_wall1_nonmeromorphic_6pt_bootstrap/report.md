# Wave 9 Wall 1B: Non-Meromorphic Unitarity-Capped 4D Graviton Dispersion and 6-Point Multi-Spin Closure

## Executive Summary and Scope

This investigation tests two open dynamical questions for non-string 4D graviton S-matrix uplifts using purely local CPU computation and Lean 4.36.0 formal checks ([prong1_nonmeromorphic_unitarity_bootstrap.py](prong1_nonmeromorphic_unitarity_bootstrap.py), [prong2_6pt_hodges_and_level4_closure.py](prong2_6pt_hodges_and_level4_closure.py), [wall1_wave9_nonmero_6pt_theorems.lean](wall1_wave9_nonmero_6pt_theorems.lean)):

1. **Prong 1 (Unitarity-Capped Smooth-Continuum & Black-Hole Dispersion Bootstrap):** Replacing discrete zero-width pole spectra with non-meromorphic partial-wave continua `0 <= Im f_J^{(c)}(s) <= 2` (`W_rho = (2J + 1) ds / (pi G_N s^3)`) collapses unbounded 4-curve positivity when the Planck scale approaches the cutoff, yielding Farkas-certified upper ceilings `M_new / M_Pl,std <= 0.3826` (`J <= 40`), `0.4330` (`J <= 60`), `0.4333` (`J <= 80`), and `0.4335` (`full-b`, `no-B3` subsystem), complete Farkas exclusion of pure black-hole continua without eikonal tails across `M_new / M_Pl,std in [0.05, 1.0]`, detached eikonal/BH feasibility windows (`R = 12` BH absorbed `[0.2262, 0.4644]` excluding canonical `8*pi*G_N = 1` at `0.1995`), and a `146.3x` collapse in `(g_0, a_3)` island area at `x = 0.35` relative to the `R = 12` `r_min = 3.0` eikonal slice.
2. **Prong 2 (65-Digit 6-Pt Hodges Audit, Win2 Heterotic SDP, and Level-4 Cauchy Hierarchy):** Direct 65-digit MHV Hodges calculations verify 3-pt pole vanishing (`<= 2.03e-18`), rank-1 `P_{123}^2 M_6` factorization for `R^3`, `S_2,4`, and paired `sigma_2^2 H_3`, and simultaneous double-soft commutativity (`Delta_comm(1e-8) = 6.266e-8` -> `Delta_comm(1e-10) = 6.266e-10`, ratio `0.010000`). Extending the Wave 8 Window (ii) coupled `2x2` SDP through `N_cut = 20` reproduces the analytical Schur bound `|c_g(c_h = 0)| <= 2.303633` to `<= 7.00e-13` (joint extreme `|c_g| <= 2.3836` at `c_h = +12.3810`), while overdetermined (`7159`-row) `n_exact = 4` Cauchy dispersion admits the `SpinCap` non-string `S_2,4` (`6.13e-5`, dual LB `1.03e-5`) and `H_3^(2)` (`7.29e-5`, dual LB `1.35e-5`) channels while keeping `VS - EH` obstructed (`1.000`, or `9.79e-2` when `N1` modes are allowed); lifting to `FullDegen_AllowN1_nExact4` (`1.93x` overdetermined) shrinks `in_max_rel` to `<= 3.85e-6` (`VS - EH`), `5.33e-8` (`S_2,4`), and `4.60e-8` (`H_3_m2`), while negative controls fail in-sample or out-of-sample crossing (`oos_crs_rel = 8.85` for `NEG_DoublePole_n2` under `FullDegen_AllowN1`, `1266.3` for `NEG_Spin2_n2_viol` under `SpinCap_NoN1`).

All work is confined to the Wave 9 Wall 1B folder (`exploratory/wave9_wall1_nonmeromorphic_6pt_bootstrap/`) and leaves Papers I–IV, Wave 10, and sibling exploratory directories untouched. Distinct nonlinear regulators in Papers I and II are never equated, and every bound holds within its stated partial-wave truncation, ansatz, and dispersion-relation basis rather than constituting an unconditional proof of full 4D quantum gravity.

---

## Prong 1: Unitarity-Capped Non-Meromorphic and Black-Hole Continuum Bootstrap

Script: [prong1_nonmeromorphic_unitarity_bootstrap.py](prong1_nonmeromorphic_unitarity_bootstrap.py) -> [prong1_nonmeromorphic_results.json](prong1_nonmeromorphic_results.json), Figure 1: [fig1_strongly_coupled_unitarity_islands.png](figures/fig1_strongly_coupled_unitarity_islands.png).

### Conventions, Normalization, and Benchmark Anchors

- **Planck-scale conventions:** `M_new = 1.0`, `M_Pl,std = G_N^{-1/2}`, `M_Pl,red = (8*pi*G_N)^{-1/2} = M_Pl,std / sqrt(8*pi)`. Canonical `8*pi*G_N = 1` corresponds to `x = M_new / M_Pl,std = (8*pi)^{-1/2} = 0.199471`, `G_N = 0.039789`.
- **Optical unitarity conversion:** The physical measure `W_rho = (2J + 1) ds / (pi G_N s^3) = 8 * (2J + 1) ds / ((8*pi*G_N) * s^3)` has exact prefactor `8.0` at `8*pi*G_N = 1` (`unitarity_conversion_max_rel_err = 0.0`), with partial-wave cap `0 <= Im f_J^{(c)}(s) <= 2` (`0 <= P_J^{(+)} <= 2 I_2`).
- **Linear row parity & tree anchors:** Matching Attack 1 ([audit_summary.json](../nonstring_4d_graviton/attack1_extremal_spectrum/audit_summary.json)) reproduces constraints to `3.44e-15` (`R10_p0995`), `8.13e-15` (`R12_p0995`), and `6.66e-16` (`R10_p085`). Exact tree benchmarks give Type II Virasoro-Shapiro `g_0 = 2.404113806319` (`err = 0.0`), Heterotic `g_0 = 3.404113806319` (`err = 0.0`), Attack 2 eikonal `kappa = 1` pole relative error `2.65e-5`, and `kappa = 4` pole ratio `4.0002`. Black-disk absorption sets `Im f_J = 1.0`, `S_J = 0.0`, `inelasticity = 1.0`.

### Regime (a): Unbounded Linear Positivity

| Configuration | `g0_min` | `g0_max` | `f0` range | `a3` range | `Area(g_0, f_0)` | `Area(g_0, a_3)` | VS / Het Contained |
|---|---:|---:|---|---:|---:|---:|---|
| `R10_p0995_full6` | `0.0065` | `35.1729` | `[-5.253, +5.171]` | `[-2.9143, +2.9253]` | `232.53` | `155.99` | `True / True` |
| `R12_p0995_full6` | `0.0000` | `34.0132` | `[-4.793, +4.698]` | `[-2.5962, +2.8406]` | `215.47` | `147.95` | `True / True` |
| `R10_p085_full6` | `0.0000` | `43.0608` | `[-6.466, +6.390]` | `[-3.1034, +3.0628]` | `350.99` | `215.00` | `True / True` |
| `R10_p085_4curve_J60` | `192.2816` | `8731.8704` | `[-463.511, +463.685]` | `[-26.2226, +26.2194]` | `5701885.93` | `419432.37` | `False / False` |
| `R10_p085_Qkeep_unbounded` | `0.0112` | `DualInfeasible` | unbounded | unbounded | — | — | `VS = True` |

Because removing the `B_3` (`c_6`) constraint leaves 4-curve `Q_keep` unbounded above (`DualInfeasible` at finite `g_0` without `0 <= Im f_J <= 2`), Figure 1 panels (a)–(c) display the full 6-curve Attack 1 `R = 10` envelope (`Area = 232.5`) as the Regime (a) linear baseline while tracking the matched `Q_keep` families under Regimes (b) and (c).

### Regime (b) and Regime (c): Continuum Unitarity Ceilings, Eikonal Windows, and Black-Hole Cuts

Pure smooth-continuum Farkas ceilings (`no-B3` subsystem, zero eikonal/BH cuts) increase monotonically with impact-parameter / spin support and remain sharply bracketed (`<= 2.5e-4` width):

| Certificate Tag | Basis & Model | Certified `[M_min, M_max] / M_Pl,std` | `M_max / M_Pl,red` | `feas_g0_max` at `M_max` | Upper `farkas_atz_rel` | Lower `farkas_atz_rel` |
|---|---|---:|---:|---:|---:|---:|
| `pure_J40` | `no-B3`, `J <= 40` | `[0, 0.3826]` | `1.9179` | `2419.66` | `5.52e-16` | — |
| `pure_J60` | `no-B3`, `J <= 60` | `[0, 0.4330]` | `2.1709` | `4292.12` | `9.24e-17` | — |
| `pure_J80` | `no-B3`, `J <= 80` | `[0, 0.4333]` | `2.1725` | `6648.18` | `2.11e-16` | — |
| `pure_full_b` | `no-B3`, `J <= 40` + `b <= 800` GL | `[0, 0.4335]` | `2.1732` | `249987.79` | `8.64e-17` | — |
| `R10_eik_r3` | `Q_keep` `R=10`, `ir_full_plus_uv`, `r_min=3.0` | `[0.0678, 0.5081]` | `2.5470` | `120.29` | `1.06e-18` | `1.79e-19` |
| `R10_bh_std_r084` | `Q_keep` `R=10`, `ir_rs_plus_uv`, `r_min=0.84` | `[0.0673, 0.4925]` | `2.4688` | `124.24` | `5.45e-18` | `1.44e-19` |
| `R10_bh_absorbed_084` | `Q_keep` `R=10`, BH absorbed `beta=0.84` | `[0.0673, 0.4862]` | `2.4376` | `122.72` | `5.18e-16` | `1.42e-19` |
| `R12_bh_absorbed_084` | `Q_keep` `R=12`, BH absorbed `beta=0.84` | `[0.2262, 0.4644]` | `2.3281` | `113.20` | `5.27e-17` | `5.68e-19` |

Selected points across the `M_new / M_Pl,std in {0.05..1.0}` coupling sweep (`x = 0.05, 0.10, 0.20, 0.35, 0.50` feasible where listed; `x >= 0.60` all Farkas-infeasible; pure BH without eikonal subtraction is **Farkas-infeasible at every coupling `0.05..1.0`** with `atz <= 1.25e-8`):

- **Pure smooth continuum `J <= 60` (`no-B3`):** `g_0` contracts monotonically from `[196.91, 8730.89]` (`x = 0.05`), `[236.85, 8404.90]` (`x = 0.10`), `[362.07, 7065.70]` (`x = 0.20`), `[708.93, 5198.94]` (`x = 0.35`), to Farkas-infeasible at `x >= 0.50` (`atz = 7.59e-13`). On `no-B3` `full-b` (`J <= 40` + `b`-quadrature up to `b_cap = 800.0`), `g_0` enters only through scalar `cf3`, introducing `~1%` numerical conditioning sensitivity at very weak coupling (`g0_max = 599875.3` at `x = 0.05` vs `612730.7` at `x = 0.10`, then contracting sharply to `483816.6` at `x = 0.20` and `348524.2` at `x = 0.35`); by contrast, the strong-coupling Farkas breakdown ceiling `0.4335` is insensitive to that `g_0` direction and bracketed to `1.5e-4`.
- **Eikonal-tailed `Q_keep` (`ir_full_plus_uv`, `r_min = 3.0`):** At `R = 10`, `x = 0.05` is Farkas-infeasible (`atz = 2.80e-19`), `x = 0.10` gives `g_0 in [3.72, 103.96]` (`A_gf = 2063.07`), `x = 0.20` gives `[13.78, 210.63]` (`A_gf = 7789.91`), `x = 0.35` gives `[46.36, 240.76]`, `f_0 in [-30.695, +30.703]`, `A_gf = 8097.67`, `A_ga = 6646.58`, and `x = 0.50` shrinks tightly to `[107.66, 134.39]`, `f_0 in [-4.807, +4.808]`, `A_gf = 190.53`, `A_ga = 574.56`. At `R = 12`, feasible islands appear at `x = 0.10, 0.20, 0.35` (`x = 0.35`: `g_0 in [47.83, 225.88]`, `A_gf = 7133.38`, `A_ga = 5958.48`) and are Farkas-infeasible at `x = 0.05` (`atz = 1.20e-17`) and `x >= 0.50` (`atz = 1.40e-14`).
- **BH core + eikonal (`ir_rs_plus_uv`, `r_min = 0.84`, `beta = 0.84`):** Adding absorptive BH continuum cuts raises the lower cutoff wall at `R = 12` to `M_min = 0.2262`, excluding canonical `8*pi*G_N = 1` (`x = 0.1995`, Farkas-infeasible `atz = 6.20e-16` at `x = 0.20`). At `x = 0.35`, `R12_bh_absorbed_084` restricts `g_0 in [49.81, 217.34]`, `f_0 in [-27.478, +27.478]`, `a_3 in [-0.1507, +0.1507]`, `A_gf = 6368.66`, and `A_ga = 40.73` — a `146.3x` `(g_0, a_3)` area collapse relative to the `R = 12` `r_min = 3.0` `ir_full_plus_uv` eikonal slice (`5958.48`). Because these two `R = 12` slices differ in both `r_min` (`3.0` vs `0.84`) and BH absorption (`beta = 0.84`), the `146.3x` factor measures the combined IR/BH-core restriction relative to the Attack 2 `r_min = 3.0` eikonal baseline; matched `R = 10` comparison (`R10_bh_std_r084` `A_ga = 6309.58` vs `R10_bh_absorbed_084` `A_ga = 4565.08` at `x = 0.35`) isolates a `1.38x` incremental contraction from BH absorption alone at fixed `r_min = 0.84`.

### Controls and Global Solver Audit

- **Positive controls:** The smoothed Virasoro-Shapiro continuum profile satisfies `peak_Im_fJ_8piG1 = 1.6144 <= 2.0` (`g0_smoothed_VS = 0.3739`, zero narrow poles). At `x = 0.20`, the `clarabel_unitarity_box_x0p20` check reaches `g0_max = 7065.696020` (`max_imf_sc = 2.0000`, `max_imf_cp_diag = 2.0000`, `rel_dual_gap = 5.76e-9`, `worst_psd_eig = -2.76e-8`), verified independently from its dual multipliers (`dual_target_dot_g0 = 0.9999999997`, `dual_g0_upper_bound_check = 7065.696007`, `box_dual_margin_VS = 1595.6027`, `box_dual_margin_Het = 1595.3537`).
- **Negative controls:** Just above the `J <= 60` ceiling at `x = 0.4833`, the physical cap `Im f_J <= 2` is Farkas-infeasible (`atz = 1.39e-13`), whereas relaxing to unphysical `Im f_J <= 4` restores feasibility (`g0_max = 5285.11`). At `s = 6.5`, CEMZ causality gives `EH min Re(delta) = +0.4533 > 0` versus uncompleted `R^3 (a_3 = 4)` `-31.9409 < 0`; unsubtracted/strong `kappa = 4` eikonal at `G_N = 0.1` is phase-1 Farkas-infeasible (`farkas_lhs_minus_max_rhs = 8.0374`, `max_eft_viol = 9.49e-20`).
- **Global Clarabel precision (`global_audit`):** Across `63` island maps (`28` feasible, `759` Clarabel solves), worst-case residuals stay within tolerance: `max_rel_dual_gap = 3.92e-05` (`< 1e-4`), `max_rel_eq_res = 4.30e-06` (`< 1e-5`), `worst_psd_eig = -1.73e-05`, `unitarity_capped_worst_psd_eig = -1.73e-05` (`>= -5e-5`), `all_pure_bh_no_eik_farkas_certified = True`.

![Prong 1 non-meromorphic unitarity islands and Farkas intervals](figures/fig1_strongly_coupled_unitarity_islands.png)

---

## Prong 2: 65-Digit 6-Pt Hodges Audit, Win2 Heterotic SDP, and Level-4 Cauchy Hierarchy

Script: [prong2_6pt_hodges_and_level4_closure.py](prong2_6pt_hodges_and_level4_closure.py) -> [prong2_6pt_level4_results.json](prong2_6pt_level4_results.json), Figure 2: [fig2_6pt_hodges_and_level4_closure.png](figures/fig2_6pt_hodges_and_level4_closure.png).

### Part A: 65-Digit 6-Pt MHV Hodges Invariants, `P_{123}^2` Factorization, and Soft Theorems

- **Hodges determinant invariance:** `ref_spinor_rel_err = 0.0`, `max_minor_rel_err = 7.67e-65`, `max_bose_S2xS4_rel_err = 9.72e-65`. All 10 3-particle Mandelstam channels vanish (`max_EH_3pt_pole_residue = 2.03e-18`), and Type II VS has zero 3-pt pole residue (`0.0`).
- **Rank-1 factorization on `P_{123}^2 -> 0`:** Pure `P_{123}^2 M_6^{EH}` vanishes linearly (`1.303e-15` at `1e-18`, `1.303e-19` at `1e-22`, exact ratio `1.000e-4`). Across `2x2` channel probe matrices, second-to-first singular ratios confirm rank-1 factorization for `R^3` (`4.23e-31`), `S_{2,4}` (`9.30e-36`), and paired `sigma_2^2 H_3` (`2.26e-29`), cleanly separated from an unfactorized local contact defect (`0.4677`).
- **Single- and double-soft limits:** Single-soft `6^+` relative errors fall from `2.36e-8` (`S^(0)`) to `8.46e-17` (`S^(0) + S^(1)`) at `eps = 1e-8`, and `2.36e-18` -> `8.46e-37` at `eps = 1e-18`. Simultaneous same-helicity `(5^+, 6^+)` double-soft factorization `|M_6 / (S_0(5) S_0(6) M_4) - 1|` scales from `5.04e-6` (`eps = 1e-6`) to `5.04e-15` (`eps = 1e-15`). Subtracting the leading/subleading symmetric order-swap scalar contribution gives commutator residuals `Delta_comm(1e-8) = 6.266e-8` and `Delta_comm(1e-10) = 6.266e-10` (ratio `0.010000`, distinct from the unsubtracted raw order-swap `S^(1)` asymmetry `4.862e-8`), while opposite-helicity `(2^-, 5^+)` EH-to-`R^3` ratio at `1e-10` is `1.66e-36`.

### Part B.1 & B.2: Window (ii) Heterotic SDP Through `N_cut = 20` and 80-Digit `n <= 40` Positivity

- Extending the coupled `2x2` Clarabel SDP across `N_cut in {2, 4, 6, 8, 12, 16, 20}` (`K_cs = 1.0`): at `N_cut = 2`, `|c_g| <= 7.920055` (`n=2, J=4`); once `N_cut >= 4` activates `(n=4, J=4)`, the bound locks to `|c_g(c_h = 0)| <= 2.303633`, matching the exact Schur complement `2.3036325759699814` within `<= 7.00e-13` for `N_cut = 4..20` and `<= 4.35e-14` for `N_cut = 8..20`. Joint `(c_g, c_h)` SDP ellipses (`N_8` and `N_20`) span `c_h in [-12.3810, +12.3810]`, reaching `|c_g| <= 2.3836` at `c_h = +12.3810` and `<= 2.2208` at `c_h = -12.3810`. Type II VS Window (ii) remains obstructed at `(n=4, J=8)` (Schur `0.0`, Clarabel `3.65e-9`).
- At `n <= 40` in 80-digit arithmetic, the helicity-split all-plus / single-minus check gives `|c_g| <= 3.257828` (`heterotic_massive_single_minus_gS24_max_abs_cg`), consistent with the Wave 7A/8 `c_h` parity-split windows while flagging `VS + 0.01 a_3` (`n=1`) and `VS + gS24` (`n=2`) as obstructed.

### Part B.3: Level-4 (`n_exact = 4`) Global Cauchy Dispersion Hierarchy

All runs evaluate `n_max_cauchy = 36` on the common `7159`-row constraint system (`H_3_m2` uses corrected `gamma = 3.0` matching [Wave 10 Pillar 1](../wave10_pillar1_6pt_multispin_uniqueness/report.md)):

| Run Regime (`n_exact`) | Rows / Cols (`Overdet.`) | `VS_minus_EH` `in` (QR LB) | `S_2_4` `in` (QR LB) | `H_3_m2` `in` (QR LB) | `NEG_DoublePole_n2` `in` (`oos_crs`) | `NEG_Spin2_n2_viol` `in` (`oos_crs`) | Max Dual Orth. |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SpinCap_NoN1_nExact2` | `3109 / 428` (`7.26x`) | `1.000` (`0.753`) | `4.15e-5` (`5.23e-6`) | `3.92e-5` (`4.85e-6`) | `8.13e-5` (`9.84`) | `2.16e-2` (`1381.0`) | `2.85e-16` |
| `SpinCap_NoN1_nExact3` | `4939 / 821` (`6.02x`) | `1.000` (`0.742`) | `6.06e-5` (`9.00e-6`) | `7.19e-5` (`1.12e-5`) | `3.62e-5` (`70.88`) | `4.38e-3` (`1703.5`) | `2.67e-16` |
| `SpinCap_NoN1_nExact4` | `7159 / 1408` (`5.08x`) | `1.000` (`0.743`) | `6.13e-5` (`1.03e-5`) | `7.29e-5` (`1.35e-5`) | `2.34e-5` (`7.91`) | `4.38e-3` (`1266.3`) | `2.82e-16` |
| `SpinCap_AllowN1_nExact4` | `7159 / 2272` (`3.15x`) | `9.79e-2` (`3.14e-2`) | `6.35e-5` (`1.18e-5`) | `7.53e-5` (`1.52e-5`) | `5.46e-6` (`11.77`) | `4.38e-3` (`3936.1`) | `4.78e-16` |
| `FullDegen_NoN1_nExact4` | `7159 / 3493` (`2.05x`) | `1.000` (`0.514`) | `5.38e-8` (`6.02e-9`) | `9.10e-8` (`5.44e-9`) | `8.44e-7` (`16.65`) | `2.65e-7` (`3.86`) | `5.25e-16` |
| `FullDegen_AllowN1_nExact4` | `7159 / 3711` (`1.93x`) | `3.85e-6` (`3.93e-7`) | `5.33e-8` (`5.71e-9`) | `4.60e-8` (`4.91e-9`) | `3.67e-7` (`8.85`) | `2.56e-7` (`4.13`) | `3.13e-16` |

- **Spin-cap vs full-degeneracy discrimination:** Under `SpinCap_NoN1_nExact4` (`5.08x` overdetermined), `VS - EH` fails at `1.000` (`QR LB = 0.743`) while non-string `S_2,4` (`6.13e-5`, `LB = 1.03e-5`) and `H_3_m2` (`7.29e-5`, `LB = 1.35e-5`) fit cleanly; enabling spin-1/`N1` modes (`SpinCap_AllowN1_nExact4`) lowers `VS - EH` to `9.79e-2` (`LB = 3.14e-2`, reflecting `cond = 1e-11` equilibrated `gelsy` conditioning while remaining `> 1200x` above `FullDegen` residuals). Under full string-like spectral degeneracy (`FullDegen_AllowN1_nExact4`, `1.93x`), all physical families (`VS - EH <= 3.85e-6`, `S_2,4 = 5.33e-8`, `H_3_m2 = 4.60e-8`) satisfy dispersion while `NEG_DoublePole_n2` fails out-of-sample crossing (`oos_crs_rel = 8.85`, vs `S_2,4` `0.9715`), and `NEG_Spin2_n2_viol` is rejected by `in_max_rel = 4.38e-3` under all four `SpinCap` runs (`oos_crs_rel = 4.13` under `FullDegen_AllowN1`).

![Prong 2 6-pt Hodges audit, Win2 N<=20 SDP and Level-4 closure](figures/fig2_6pt_hodges_and_level4_closure.png)

---

## Lean 4.36.0 Machine-Checked Algebraic Checks

File: [wall1_wave9_nonmero_6pt_theorems.lean](wall1_wave9_nonmero_6pt_theorems.lean). Compiles cleanly with `ELAN_OFFLINE=1 lean` (`0` errors, `0` warnings, `0` `sorry`, pure `Init`, standard axioms only). Seven theorems over an abstract `OrderedCommRingOps R` typeclass (instantiated concretely on `Int` with non-vacuous examples) plus a 5-`Bool` gate structure verify algebraic prerequisites — **they do not verify IEEE/80-digit floating-point Clarabel, `mpmath`, or LAPACK outputs**:

1. `partial_wave_unitarity_disk_bounds`: `(Re f)^2 + (Im f)^2 <= Im f` implies `0 <= Im f <= 1` and `0 <= 2 Im f <= 2`.
2. `monotone_feasible_set_contraction_under_cap`: shrinking upper spectral cap `U_1 <= U_2` monotonically shrinks box-admissible spectra.
3. `monotone_dual_farkas_exclusion_under_cap`: dual Farkas certificate at cap `U_2` automatically excludes all smaller caps `U_1 <= U_2`.
4. `gn_m2_suppressed_spectral_weight_bound`: non-negative `G_N * w_i <= U * mu_i` weights imply the global ceiling `G_N * v_pole <= U * sum_i c_i mu_i`.
5. `six_pt_three_particle_rank1_factorization_identity`: exact `2x2` factorization determinant vanishing `((L_1 R_1)(L_2 R_2)) - ((L_1 R_2)(L_2 R_1)) = 0` and additive local contact defect `delta * L_2 * R_2`.
6. `simultaneous_double_soft_commutator_identity`: exact `O(1)` and `O(eps)` double-soft commutator cancellation leaving `O(eps^2) [D_5, D_6] M_4`.
7. `strong_coupling_and_6pt_exclusion_conjunction`: logical conjunction blocking `Wave9AllGatesPass` whenever any of the 5 boolean gates fails.

---

## Independent Red-Team and Remediation Summary

Prior to final integration, an independent Pro post-remediation audit verified Prong 2, figures, Lean 4, and test coverage, and identified numerical issues that were remediated and re-run from scratch:

- **Double-soft commutator residual separation:** Distinguished subtracted `Delta_comm(eps) = O(eps)` (`6.266e-8` -> `6.266e-10`) from raw `S^(1)` order-swap asymmetry (`4.862e-8`).
- **Level-4 overdetermination & `gamma = 3.0` consistency:** Raised `n_max_cauchy` to `36` (`7159` rows, `1.93x` overdetermined on `FullDegen_AllowN1`), standardized `H_3_m2` on `gamma = 3.0`, and verified exact reduced-QR dual lower bounds (`orth <= 5.25e-16`).
- **`b`-continuum `k4_0` regression fix:** Fixed `build_smooth_continuum_matrices(..., include_b_continuum=True)` via helper `_b_continuum_k4_0` so `J_0`-free subtraction terms are not scaled by `J_0`, verified to `2.96e-16` parity against Attack 1 `eval_row_mp` in `test_live_prong1_and_prong2_unit_checks`.
- **Clarabel scaling & unbounded-positivity guard:** Scaled nonnegative bounds (`nn_rows`) by `col_scales` on unitarity-capped solves while keeping `-1.0` for `unbounded_positivity=True`, paired with conditional `tol = 1e-10` refinement and `8`-worker parallelization (`1259.26s` total Prong 1 runtime). This reduced global residuals across `759` Clarabel solves to `max_rel_eq_res = 4.30e-6` and `worst_psd_eig = -1.73e-5` while preserving Attack 1 `R10_p085_4curve_J60` at `8731.8704`.

---

## Verification and Honest Limitations

- **Unit & regression suite:** [test_wave9_wall1.py](test_wave9_wall1.py) verifies all Prong 1/2 JSON invariants, Lean 4 compilation, Arial-only PDF fonts, banned-token hygiene, and live Prong 1/2 routines including the `b`-continuum `k4_0` parity check (`2.96e-16`), `S^(0)+S^(1)` soft limits, `N <= 20` Schur/Clarabel parity, and Level-4 matrix/QR consistency.
- **Limitations:** Regime (b) and (c) `b`-continuum / eikonal bounds truncate partial waves (`J <= 40, 60, 80`) or smooth impact-parameter quadrature (`b <= 800`), depend on the chosen `r_min` and BH absorption parameterization (`beta = 0.84`), and show `~1%` weak-coupling `g_0` conditioning sensitivity on the `no-B3` `full-b` subsystem where `g_0` enters only through `cf3` (though the `0.4335` Farkas ceiling is insensitive and sharp to `1.5e-4`). Level-4 `SpinCap_AllowN1_nExact4` (`cond = 1e-11`) carries numerical least-squares conditioning floors even with reduced-QR dual certification, and all Lean theorems formalize algebraic `OrderedCommRingOps`/`Int`/`Bool` models rather than continuum numerical runs.
