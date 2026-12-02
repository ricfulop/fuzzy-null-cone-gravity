# Wave 12 Pillar 2: Loop-Level 4D Graviton Positivity, Genus-1 Modular Integration, and 2-Loop Goroff–Sagnotti Causality Audit

## Executive Summary

Loop-level gravitational corrections preserve all 4D tree-level positivity bounds across the weak-coupling species-scale window established in Wave 10 Pillar 2 (`g_s = 0.4711`, `v_6 = 3.0`, `M_s = 1.869e17 GeV`) and Bridge B (`N_sp = 118`, `M_new in [7.68e17, 1.80e18] GeV`). At string one-loop order (`Module 2a`), exact 70-digit Virasoro–Shapiro (VS) partial-wave optical decay widths (per-channel `J = 0` elastic wall `c_Gamma >= 0.2500`, multi-channel `(d4s, d4d44)` sum `c_Gamma = 11/36 = 0.3056` at `n = 1`) and inclusive Regge string decay rates (`c_Gamma = 6.283` in 4D, `18.85` in 10D) exceed Moonshot 2's crossing-symmetric second-sheet Herglotz floor (`c_Gamma >= 0.2500`), while wrong-sign anti-causal widths create a physical-sheet upper-half-plane ghost pole (winding `W = +1.000`). At genus-1 (`Module 2b`), $(T^2)^3$ compactification breaks 10D Type IIB $D^4 R^4$ non-renormalization (`I_E2 = +0.8619` vs `0` in 10D), yet keeps the Wave 10 `g_s = 0.4711` benchmark (`g_0 = 3.6442`, `g_2 = 2.2388`, `g_3 = 8.2764`) inside all three Attack 1 `R = 10` bounds (which exit at `g_s = 0.7859` in `no_j0` `g_0`) and inside the `R = 8` Clarabel `no_j0` `g_2 <= 3.7932` ceiling (which exits at `g_s = 0.7134`). At 1-loop and 2-loop in 4D QFT + GR (`Module 2c`), Standard Model + GR yields `N_eff = -60` (non-vanishing 2-loop $C^3$ running `delta a_3(H_0) = 2.485e-3 << 0.5` at Bridge B), and direct Clarabel 4D IR-smeared 1-loop SDP solutions tighten UV upper bounds (`g_0 in [0.0141, 22.8865]`, `|a_3| <= 2.4443` at Bridge B) while certifying negative absorptive cuts (`Im M < 0`) `PrimalInfeasible` with full-cone Farkas dual proofs.

---

## 1. Type II Virasoro–Shapiro 1-Loop Widths and Herglotz Positivity (`Module 2a`)

Script [module2a_vs_1loop_widths_herglotz.py](module2a_vs_1loop_widths_herglotz.py) extracts exact partial-wave residues $c_{n,J}^{(0)}$ (`D^4 s`) and $c_{n,J}^{(4)}$ (`D^4 D_4^4`) from the Type II VS tree amplitude at 70-digit `mpmath` precision through mass level $n = 10$ ($J \le 2n+2$). Polynomial reconstruction errors remain below `5.34e-66` (`d4s`) and `1.04e-64` (`d4d44`), with odd-spin and above-Regge leakage bounded by `8.50e-71`.

| Level $n$ | $M_n / M_{\text{gap}}$ | $c_{n,0}^{(0)}$ or Lead $J$ | Lead $c_{\Gamma,\min}$ | Optical 2-$h$ Sum / ($G_N M_{\text{gap}}^2$) | `g_s=0.4711` $\Gamma_{\text{hh}}/M_n$ | 4D Inclusive $\Gamma_{\text{OT}}/M_n$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `n = 1` | `1.000` | `J = 0` | `0.2500` | `11/36 = 0.3056` | `2.863e-4` | `5.887e-3` |
| `n = 2` | `1.414` | `J = 2` | `0.0333` | `0.3370` | `3.157e-4` | `5.887e-3` |
| `n = 3` | `1.732` | `J = 4` | `0.00804` | `0.3807` | `3.567e-4` | `5.887e-3` |
| `n = 4` | `2.000` | `J = 6` | `0.00237` | `0.4255` | `3.987e-4` | `5.887e-3` |
| `n = 10` | `3.162` | `J = 18` | `5.65e-6` | `0.6453` | `6.046e-4` | `5.887e-3` |

* **Herglotz Stability and Positivity:** At `g_s = 0.4711` (`G_N M_gap^2 = 9.369e-4`), the per-channel `J = 0` elastic optical wall is `c_Gamma,min(n=1) = 0.2500`, the multi-channel `(d4s, d4d44)` trace sum is `opt_hh_sum = 11/36 = 0.3056` (`c_Gamma`), and inclusive string decays give `c_Gamma = 6.283` (4D Okada–Tsuchiya) and `18.85` (10D Green–Schwarz), all strictly at or above Moonshot 2's `c_Gamma >= 0.2500` floor. Broadening shifted tree VS couplings `(g_0, g_2, g_3) = (2.4041, 1.0369, 2.8899)` at `g_s = 0.4711` to `(2.3336, 0.9945, 2.7573)` (`-2.932%`, `-4.096%`, `-4.589%`) in the exclusive `4d_optical_hh` branch and `(2.0895, 0.8500, 2.3100)` (`-13.089%`, `-18.026%`, `-20.067%`) in `4d_ot_inclusive`. All 15 `(g_s, branch)` configurations in [module2a_results.json](module2a_results.json) preserve positivity (`g_k > 0`) inside Attack 1 (`std` and `no_j0`).
* **Wrong-Sign Negative Control:** Evaluating the physical-sheet upper-half-plane propagator $D(s)$ along the UHP contour confirms zero winding (`-5.75e-47`) and `min Im Pi_H = +8.49e-3 > 0` (`Im D(1) = +10.00`, `Im D^{-1}(1) = -0.100`) for causal width (`+Gamma`). Flipping to wrong-sign width (`-Gamma`) produces UHP ghost winding `W = +1.0000`, `min Im Pi_H = -7.00e-2 < 0`, and inverted propagator sign (`Im D(1) = -10.00`, `Im D^{-1}(1) = +0.100`).

![Type II VS Widths and Herglotz Stability](figures/fig1_vs_widths_herglotz.png)

---

## 2. Genus-1 Modular Graph Integration in 10D IIB and 4D $(T^2)^3$ (`Module 2b`)

Script [module2b_genus1_modular_graph_integral.py](module2b_genus1_modular_graph_integral.py) evaluates genus-1 modular integrals over the $\mathrm{SL}(2,\mathbb{Z})$ fundamental domain $\mathcal{F} = \{|\tau| \ge 1, |\tau_1| \le 1/2\}$ using adaptive Gauss–Legendre / tanh–sinh quadrature.

* **Positive and Negative Controls:** Fundamental-domain volume matches $\pi/3$ to `4.44e-16`. Modular S/T invariance errors stay below `8.8e-47` (`E_2`, `E_3`) and `5.3e-46` (`C_{1,1,1}`), with direct torus verification $C_{1,1,1}(\tau) = E_3(\tau) + \zeta(3)$ matching to `2.14e-14`. Rankin–Selberg cutoff subtraction on $\mathcal{F}_L$ across `L in {2.5, 4.0, 6.0, 8.0}` cancels $L$-dependence to `4.44e-16`. Removing the $|\tau| \ge 1$ arc reproduces the exact $1/\epsilon - 1/L$ UV divergence (`9.75`, `99.75`, `999.75` for $\epsilon = 0.1, 0.01, 0.001$) and leaves an uncancelled `0.6556` domain mismatch.
* **4D Compactified $D^4 R^4$ Breaking vs 10D:** On the Wave 10 $(T^2)^3$ benchmark (`v_6 = 3.0`, `A = (0.75, 2.0, 2.0)`), Kähler lattice insertions $Z_{T^6}(\tau)$ break 10D Type IIB's vanishing `I_E2 = 0` identity, yielding converged `L = 24` values `(I_0, I_E2, I_E3, I_C111, I_D6R4_total) = (0.88930, 0.86190, 0.55880, 1.62778, 3.86297)`. Volume decompactification (`v_6 = 1000` at `L = 4`) drives `(I_E2, I_E3)` back toward `4.4e-4` while `I_0 -> 1.04735 ~ pi/3`.

| $g_s$ | $G_N M_{\text{gap}}^2$ (4D) | 10D IIB `(g_0, g_2, g_3)` | 4D $(T^2)^3$ `(g_0, g_2, g_3)` | Inside Attack 1 `g_0` `(std, pg_gap4, no_j0)` |
| :---: | :---: | :---: | :---: | :---: |
| `0.10` | `4.222e-5` | `(2.4699, 1.0369, 2.9690)` | `(2.4600, 1.0911, 3.1326)` | `(True, True, True)` |
| `0.25` | `2.639e-4` | `(2.8153, 1.0369, 3.3842)` | `(2.7533, 1.3754, 4.4069)` | `(True, True, True)` |
| `0.4711` | `9.369e-4` | `(3.8643, 1.0369, 4.6451)` | `(3.6442, 2.2388, 8.2764)` | `(True, True, True)` |
| `0.80` | `2.702e-3` | `(6.6151, 1.0369, 7.9518)` | `(5.9802, 4.5029, 18.4238)` | `(True, True, False)` |
| `1.20` | `6.079e-3` | `(11.8789, 1.0369, 14.2792)` | `(10.4503, 8.8353, 37.8412)` | `(True, False, False)` |
| `2.50` | `2.639e-2` | `(43.5275, 1.0369, 52.3225)` | `(37.3268, 34.8838, 154.5882)` | `(False, False, False)` |

Perturbative 4D trajectories recorded in [module2b_results.json](module2b_results.json) exit Attack 1 `R = 10` `g_0` corners at `g_s_cross_no_j0 = 0.7859`, `g_s_cross_pg_gap4 = 1.1308`, and `g_s_cross_std = 2.4259`, while crossing the `R = 8` Clarabel `no_j0` ceiling `g_2 <= 3.7932` at `g_s = 0.7134`. The Wave 10 benchmark `g_s = 0.4711` remains strictly inside both.

![Genus-1 Modular Graph Integrals and Island Trajectories](figures/fig2_genus1_modular_graph_islands.png)

---

## 3. 2-Loop Goroff–Sagnotti Running and 4D IR-Smeared 1-Loop SDP (`Module 2c`)

Script [module2c_2loop_goroff_sagnotti_and_1loop_sdp.py](module2c_2loop_goroff_sagnotti_and_1loop_sdp.py) unifies 1-loop rational `++++` helicity sums, 2-loop $C^3$ RG running vs CEMZ, and direct Clarabel 4D IR-smeared 1-loop SDPs (`max_rel_dual_gap <= 1.48e-6`, `max_rel_eq_res <= 1.27e-6` across all loop runs; `<= 7.78e-7` on tree baselines).

* **Exact Helicity Counts and Goroff–Sagnotti Coefficients:** Pure GR yields `N_eff = +2` (`1/240 * N_eff` `++++` rational piece, matching `-209/2880` 2-loop $C^3$ divergence and `261/30` non-eikonal rational `++--` coefficient). Pure $\mathcal{N}=1,2,4,8$ supergravity and GR + MSSM give `N_eff = 0` identically. Standard Model + GR (`n_2=2, n_1=24, n_{1/2}=90, n_0=4`) breaks cancellation to `N_eff = -60`, flipping the sign of 2-loop RG running `delta a_3(mu) = -N_eff/(160 pi^2) (G_N M_new^2)^2 ln(M_new/mu)`.
* **2-Loop RG vs CEMZ Causality Window:** Across Wave 10 Pillar 2 (`M_s`: `da3(H_0) = 2.838e-7`; `M_gap`: `4.564e-6`) and Bridge B (`M_new = 1.80e18 GeV`: `da3(M_Z) = 6.736e-4`, `da3(H_0) = 2.485e-3`), 2-loop running stays over two orders of magnitude below the CEMZ shockwave ceiling (`c_CEMZ = 0.5`). Scaling along the species bound $G_N M_{\text{sp}}^2 = 1/N_{\text{sp}}$ keeps $|\delta a_3(H_0)| M_{\text{sp}}^4 \propto 1/N_{\text{sp}}$ bounded (`3.76e-4` at `N_sp = 118`, `4.37e-6` at `N_sp = 10^4`). Breaking weak gravitational coupling violates CEMZ at `M_new / M_Pl >= 0.5540` (`G_N M_new^2 >= 0.3069`, `H_0` scale) or `0.7614` (`M_Z` scale).
* **1-Loop IR-Smeared Clarabel SDP (`G_N/(8*pi)` Leading-Log Matching):** Separating the non-local massless graviton eikonal cut `v_eik` from the crossing-symmetric leading-log 1-loop RG vector `dg0 * v_g0` (`dg2 = 0.0` at leading `ln(M_new/mu)` order, with rational pure-GR low-spin proxy `c_gr_lowj = (261/30)/120`) leaves UV ceilings governed cleanly by unitarity saturation (`v_eik` + $\rho_J \le 2$ tightens `g_0,max` from `31.8884` at tree level to `22.8865` at Bridge B `lambda_Pl = 0.0217`) while lifting the IR floor `g_0,min(mu)` to `+0.0141` in SM+GR vs `+0.0003` in Pure GR (and leaving `g_2,min(mu) = 0.0000`).

| Clarabel Case (`R = 8, p_max = 0.995`) | `lambda_Pl` | `mu / M_new` | `g_0(mu)` `[min, max]` | `g_2(mu)` `[min, max]` | `|a_3(mu)|_max` (SOC3) | `rel_dual_gap` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Tree std baseline` | `0` | — | `[0, 31.8884]` | `[0, 14.2463]` | `2.8303` | `4.63e-8` |
| `GR_SM_lam0.005_mu0.1` | `0.005` | `0.10` | `[0.0032, 30.5213]` | `[0.0000, 13.2933]` | `2.8348` | `4.44e-7` |
| `GR_SM_BridgeB_lam0.0217_mu0.5` | `0.0217` | `0.50` | `[0.0042, 22.9873]` | `[0.0000, 8.7164]` | `2.4523` | `3.92e-7` |
| `GR_SM_BridgeB_lam0.0217_mu0.1` | `0.0217` | `0.10` | `[0.0141, 22.8865]` | `[0.0000, 8.6570]` | `2.4443` | `6.06e-7` |
| `GR_SM_BridgeB_lam0.0217_mu0.05` | `0.0217` | `0.05` | `[0.0183, 22.7670]` | `[0.0000, 8.6515]` | `2.4441` | `2.17e-7` |
| `GR_Pure_lam0.0217_mu0.1` | `0.0217` | `0.10` | `[0.0003, 22.8841]` | `[0.0000, 8.6573]` | `2.4440` | `1.48e-6` |
| `GR_SM_lam0.05_mu0.1` | `0.050` | `0.10` | `[0.0324, 12.1386]` | `[0.0000, 4.5092]` | `1.7601` | `9.38e-8` |
| `GR_SM_lam0.10_mu0.1` | `0.100` | `0.10` | `[0.0648, 6.1226]` | `[0.0000, 2.2603]` | `1.2445` | `6.10e-8` |

* **SDP Negative Controls:** Both inverted total absorptive density (`-v_pole`, `Im M < 0`) and inverted unitarity overshoot (`v_pole + 60 * V_IR` at `lambda_Pl = 0.25`) return `PrimalInfeasible` in Clarabel with full-cone verified Farkas dual certificates (`b_dot_z = -0.9983`, `dual_eq_res = 2.64e-8`, `min_nn_z = 4.25e-8`, `min_soc_margin = 2.30e-9` and `b_dot_z = -1.0000`, `dual_eq_res = 4.19e-11`, `min_nn_z = 7.96e-3`, `min_soc_margin = 3.96e-11`, `certified_infeasible = True`), saved in [module2c_results.json](module2c_results.json).

![2-Loop RG Causality and 1-Loop Clarabel SDP](figures/fig3_goroff_sagnotti_1loop_sdp.png)

---

## 4. Formal Verification, Test Suite, and Decision Trail

* **Pure-Init Lean 4.36.0 Proofs:** [wave12_pillar2_loop_modular_theorems.lean](wave12_pillar2_loop_modular_theorems.lean) compiles offline (`ELAN_OFFLINE=1`) with zero `sorry`, zero warnings, and axioms restricted to `[propext, Classical.choice, Quot.sound]`, proving `susy_all_plus_helicity_cancellation`, `sm_plus_gr_non_cancellation_minus_60`, `modular_cutoff_L_cancellation_identity`, `goroff_sagnotti_rg_cemz_window_bound`, `herglotz_positive_width_causal_sign`, `mssm_vs_sm_loop_positivity_window`, and supporting rational lemmas. Scope note: these Lean 4 theorems formalize exact integer/rational algebraic identities and scaled RG bounds, rather than continuous complex-analytic dispersion proofs or numerical SDP dual certificates (verified in Modules 2a–2d).
* **Figures and Font Audit:** [make_pillar2_figures.py](make_pillar2_figures.py) generates 300-dpi PNG, SVG, and PDF triplets in `figures/`, verified by `/opt/homebrew/bin/pdffonts` to contain strictly `ArialMT` and `Arial-BoldMT`.
* **Verification Suite and Logs:** [test_wave12_pillar2.py](test_wave12_pillar2.py) (`pytest -p no:cacheprovider -v`) re-executes partial-wave, modular-quadrature, RG, Clarabel SDP (`R = 8` and `R = 10`), `L = 36` `(T^2)^3`, and `FW-flat` checks live, verifies full-cone Farkas dual certificates, enforces `allow_nan=False` strict JSON, and confirms absence of banned internal CLI tokens across all files. Decisions are logged in [decisions.tsv](decisions.tsv).

---

## 5. Open Caveats and Scope Boundaries

1. **Threshold Spectral Shape (`Module 2a`):** The `FW-B` broadening kernel multiplies the second-sheet Breit–Wigner profile by a threshold square-root weight `sqrt(mu - 1) exp(-0.25*(mu - 1))`, producing $O(\sqrt{\gamma})$ shifts (`-2.93%` exclusive, `-13.09%` inclusive at `g_s = 0.4711`) rather than narrower $O(\gamma \ln(1/\gamma))$ flat-weight shifts.
2. **Moduli Dependence and Strong Coupling (`Module 2b`):** Non-zero 1-loop $D^4 R^4$ breaking (`I_E2 = +0.8619`) depends on $(T^2)^3$ Kähler moduli `A = (0.75, 2.0, 2.0)` and perturbative genus expansion validity ($g_s \ll 1$). Extrapolating 1-loop shifts to $g_s \ge 0.7134$ neglects higher-genus corrections.
3. **1-Loop IR Dispersion Representation (`Module 2c`):** Naive $s'$-channel partial waves encounter overlapping massless $s$- and $u$-channel cuts at $s' = p^2 < p_{\max}^2$. The Clarabel 1-loop SDP therefore separates the $b$-space $K_0(p_{\text{IR}} b)$ eikonal rescattering cut (`v_eik`) from the leading-log SM+GR `R^4` RG shift `dg0 * v_g0` (`dg2 = 0.0` at leading logarithmic order; `c_gr_lowj = (261/30)/120` is a rational pure-GR low-spin proxy) evaluated at `R = 8, m2 <= 2000`. Cross-solve differences up to `9.1e-4` between `|a_3|_max` (`2.4443`) and `sqrt(a3sq_max)` (`2.4434`) reflect the ~300x norm ratio `||v_pole|| / ||v_a3sq||` at `rel_eq_res <= 1.27e-6`, while in-solve `SOC3` constraints satisfy `a_3^2 <= a_3sq` to `< 1e-6`.
4. **Perturbative RG Breakdown (`Module 2c`):** The `G_N M_new^2 >= 0.307` CEMZ crossing marks breakdown of the 1-loop-log-resummed 2-loop perturbative running expansion rather than a non-perturbative IR causality violation.
5. **Rescaled `SOC3` and Grid Refinement Boundaries (`Module 2d`):** Rescaling `SOC3` (`balanced_soc = True`) and filtering `R = 10` (`svd_tol = 3e-5, eq_p_exp = 0.0`, keeping `39/46` crossing rows on equilibrated `A_sc` with `max_rel_eq_res = 3.60e-5`, `Solved`) removes all positive `a_3 > sqrt(a3sq_max)` inversions at `R = 10` (`<= -4.02e-4`) and reduces `R = 8` max positive cross-solve residual 12.4x (`+9.09e-4` in Stage 1 to `+7.31e-5` on `SM_plus_GR` `0.1 M_new`, while 8/9 Bridge B `R = 8` rows sit at `<= -1.58e-6`). Tightening `R = 10` to `svd_tol = 1e-8` (`45/46` rows on Bridge B `SM + GR`, `mu = M_Z`) lowers `rel_eq_res` to `4.12e-7` (`AlmostSolved`) and shifts `(g0_max, g2_max)` cleanly from `(23.0041, 8.6129)` to `(22.7524, 8.5479)` (`-1.09%`, `-0.75%`). Keeping all 38 singular vectors at `R = 8` prevents Clarabel from pushing past `AlmostSolved` on that single corner. At weak Wave 10 coupling (`lambda_Pl ~ 9.4e-4`), linear crossing constraints bound `|a_3|` strictly below `sqrt(a3sq_max)` (`cross_diff ~ -0.01` to `-0.05`).

---

## 6. Stage 2 Follow-Up (`Module 2d`: SM vs MSSM 1-Loop SDP, `R = 10` Refinement, `L = 36` Genus-1 Convergence, and `FW-flat` Bracketing)

Script [module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py](module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py) writes all Stage 2 outputs to [module2d_results.json](module2d_results.json) in `90.60 s`.

### 6.1 SM vs MSSM (`N_sp = 244, M_SUSY = 2 TeV`) vs Pure GR 1-Loop Clarabel SDP (`R = 8` and `R = 10`)

At Bridge B (`M_new = 1.80e18 GeV`, `lambda_Pl = 0.02174`), MSSM (`98` real scalars, `61` Weyl fermions, `12` vectors, plus `N = 1` SUGRA `graviton + gravitino`) achieves exact `N_eff = 0` UV cancellation above `M_SUSY = 2000 GeV`, leaving only `[mu, M_SUSY]` SM running below `2 TeV` (with leading-log `dg2 = 0.0`). Refining the smearing grid from `R = 8` (`38/38` crossing rows) to `R = 10` (`39/46` kept at `svd_tol = 3e-5`, `max_rel_eq_res = 3.60e-5`) shifts certified Bridge B upper bounds by `<= 0.419%` (`<= 0.414%` on `Pure GR` `g_2,max` at `0.1 M_new`, `<= 0.419%` on `MSSM + GR` `g_2,max` at `H_0`) — and shifts the weak-coupling Wave 10 `M_gap` benchmark by `<= 3.17%` in `no_j0 g_0,max` (`10.6665 -> 11.0046`; `std |a_3|` `2.58%`) — while eliminating every positive cross-solve `SOC3` inversion across all `R = 10` solves (`in_solve_soc3_err <= 2.03e-7`).

| Theory (`mu = M_Z`, Bridge B) | `g_0(M_Z)` `[min, max]` (`R = 10`) | `g_2(M_Z)` `[min, max]` (`R = 10`) | `|a_3|_max` (`R = 8` / `R = 10`) | `R = 10` `a_3 - sqrt(a3sq_max)` | 2-Loop `|delta a_3(M_Z)|` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Pure GR (N_eff = +2)` | `[0.0047, 22.7793]` | `[0.0000, 8.6129]` (`dg2_ir=0`) | `2.4427 / 2.4398` | `-4.02e-4` | `2.25e-5` |
| `SM + GR (N_eff = -60, N_sp = 118)` | `[0.2296, 23.0041]` | `[0.0000, 8.6129]` (`dg2_ir=0`) | `2.4421 / 2.4391` | `-1.55e-3` | `6.74e-4` |
| `MSSM + GR (N_eff = 0 UV, N_sp = 244)` | `[0.3216, 23.0960]` | `[0.0001, 8.6129]` (`6.0e-5`, `dg2_ir=0`) | `2.4425 / 2.4393` | `-9.29e-4` | `5.54e-5` |

MSSM lifts the positive 1-loop IR floor `g_0,min(M_Z)` from `0.2296` (SM) to `0.3216` (`C_MSSM = 526/105 = 5.0095` vs `C_SM = 3.4654`) while suppressing `|delta a_3(M_Z)|` by `12.15x` (`6.74e-4 -> 5.54e-5`). Wave 10 benchmarks (`M_s = 1.869e17 GeV`, `M_gap = 3.737e17 GeV`) retain tight 1-loop windows near tree level (`g_0,max ~ 31.61..31.74` at `R = 8`, `|delta a_3| <= 4.56e-6`).

### 6.2 Loop-Shifted Wave 10 Type II String Point Inside 1-Loop SDP Bounds

Combining Type II VS tree values with converged 4D genus-1 `(T^2)^3` shifts (`v_6 = 3.0, g_s = 0.4711`) and 1-loop resonance broadening (`4d_optical_hh` and `4d_ot_inclusive`, across both `FW-B` and `FW-flat` kernels) keeps every combination strictly inside live 1-loop `SM + GR` Clarabel bounds (`mu = M_Z`) across `R = 8` (`std`, `no_j0`) and `R = 10` (`no_j0`: `g_0 in [0.0095, 11.0046]`, `g_2 in [0.0000, 3.7986]`, `|a_3| <= 2.1103`).

| String Branch (`g_s = 0.4711, v_6 = 3.0`) | Kernel | `g_0,total` | `g_2,total` | `g_3,total` | Inside `R = 8 std`, `R = 8 no_j0`, `R = 10 no_j0` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `4d_optical_hh` | `FW-B` | `3.5731` | `2.1960` | `8.1427` | `(True, True, True)` |
| `4d_optical_hh` | `FW-flat` | `3.6349` | `2.2325` | `8.2559` | `(True, True, True)` |
| `4d_ot_inclusive` | `FW-B` | `3.3295` | `2.0519` | `7.6965` | `(True, True, True)` |
| `4d_ot_inclusive` | `FW-flat` | `3.5342` | `2.1667` | `8.0444` | `(True, True, True)` |

### 6.3 `(T^2)^3` Cutoff Convergence to `L = 36`, Anisotropy Factor, and `v_6 = 6.0` Status

Extending the multi-panel fundamental-domain quadrature from `L = 24` to `L = 36` stabilizes all four modular graph integrals (`I_0`, `I_E2`, `I_E3`, `I_D6R4_total`) to `<= 3.64e-10` across all four geometries (`1.16e-10` on Wave 10 `v_6 = 3.0, A = (0.75, 2.0, 2.0)`). Comparing geometries reveals two structural trends. First, at fixed `v_6 = 3.0`, anisotropy `A = (0.75, 2.0, 2.0)` enhances `I_E2` by `3.65x` over isotropic `(3^{1/3}, 3^{1/3}, 3^{1/3})` (`0.8619` vs `0.2358`), shifting the `R = 10` `no_j0 g_2` perturbative exit from `g_s_cross = 1.3693` down to `0.7162`. Second, increasing volume to Wave 10's large-area benchmark (`v_6 = 6.0, A = (1.5, 2.0, 2.0), g_s = 0.7430`) halves `I_E2` to `0.4682`, lifting the exit to `g_s_cross = 0.9717` so `v_6 = 6.0, g_s = 0.7430` (`g_0 = 4.0975, g_2 = 2.6611`) stays strictly inside `no_j0 g_2 <= 3.8149` (`tree R = 10`; `3.7986` at `1-loop R = 10` and `3.7932` at `tree R = 8`) and all three Attack 1 `g_0` corners.

### 6.4 `FW-B` vs `FW-flat` Spectral Broadening Bracket

Evaluating causal flat-width Breit–Wigner profiles (`FW-flat` above threshold) alongside `FW-B` (`sqrt(mu - 1) exp(-0.25*(mu - 1))`) at strictly fixed `v_6 = 3.0` (eliminating any volume-jump artifact along `g_s` in Figure 4C) brackets the spectral-shape uncertainty cleanly. At `g_s = 0.4711, v_6 = 3.0`, `4d_optical_hh` (`gamma = 2.86e-4`) yields `delta g_0 / g_0 = -2.955%` (`FW-B`), `-0.383%` (`FW-flat`, matching the analytic narrow-width estimate `-(6/pi) gamma ln(1/gamma) = -0.446%`), and `+0.062%` (`FW-flat-sym`). For inclusive `4d_ot_inclusive` (`gamma = 5.89e-3`), the bracket spans `-13.089%` (`FW-B`), `-4.573%` (`FW-flat`, analytic `-5.773%`), and `+1.269%` (`FW-flat-sym`). Evaluated separately at Wave 10's large-area point (`v_6 = 6.0, g_s = 0.7430`), `FW-B` vs `FW-flat` spans `-3.299%` vs `-0.464%` (`4d_optical_hh`) and `-14.536%` vs `-5.395%` (`4d_ot_inclusive`).

![Stage 2 SM vs MSSM 1-Loop SDP, L=36 Genus-1 Convergence, and FW-flat Bracket](figures/fig4_sm_vs_mssm_1loop_sdp_and_genus1_convergence.png)
