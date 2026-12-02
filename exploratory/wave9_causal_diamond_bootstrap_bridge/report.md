# Wave 9 Route 3: Causal-diamond to 4D bootstrap bridge and finite-rank 4-point loop prototype

## Goal and scope

This investigation evaluates how the three distinct quantum-gravity regulators across Papers I and II map onto Paper IV's non-supersymmetric `R = 12` 4D graviton bootstrap islands ([audit_summary.json](../nonstring_4d_graviton/attack1_extremal_spectrum/audit_summary.json)) and Moonshot 1's greyzone UV ceilings, and checks finite-rank exterior mixed moments and axial 4-point loop frequency factorization at mode counts `N_modes in {4, 8, 12, 16, 24, 32}`.

All work is local CPU and Lean 4.36.0 only, read-only toward Papers I-IV and sibling branches, and contained in [exploratory/wave9_causal_diamond_bootstrap_bridge](./) with copies mirrored to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-causal-diamond-bootstrap-bridge-2026-12-01/`. The three regulators are never equated, and Prong 2 is explicitly scoped as a finite-rank prototype rather than a continuum Paper II gravitational proof.

## Regulator separation and bootstrap target

Paper IV `R = 12` Attack 1 bounds enforce:
- `std`: `g_0 <= 34.6939`, `a_3^2 <= 8.6814` (bisected), `f_0 <= 4.7703`
- `pg_gap4`: `g_0 <= 9.2010`, `a_3^2 <= 3.7584`
- `no_j0`: `g_0 <= 5.5492`, `a_3^2 <= 1.6707`

Moonshot 1 certificates require a microscopic greyzone gap `M_gap <= 0.6016 M_Pl,std` (`vs128` zero-greyzone elastic ceiling; `0.6022 M_Pl,std` on `R = 12` `hard_spin` at `J_max = 24`) and `M_gap <= 0.3565 M_Pl,std` (`R = 12` absorptive `rho_max = 1.0`), together with universal Farkas exclusion of hard spin caps `J_max,grey <= 12` across all 11 Moonshot 1 configurations (`<= 16` at `R = 12` and `lp96` / `vs96`).

| Regulator | Physical mechanism | Defining scale / parameter | Island status on Attack 1 + Moonshot 1 |
|---|---|---|---|
| (A) Paper II 6-ghost PV | Covariant indefinite-metric Pauli-Villars (`c_r` ghost subtraction) | `M_PV / M_Pl,std in [0.1, 10]`, first threshold `2 M_PV` | Excluded by sign: `g_0 < 0` everywhere (`c_1 = -12/7 < 0`); on valid `x >= 0.5`, `|g_0| <= 1.1102`, `a_3 != 0` |
| (B) Paper II BY + `U_q(sl_2)_k` + Wave 7B | Brown-York cavity + quantum-group corner + smooth `C^\infty` ramp | `k_BY = 782.23`, `c_eff in [1, 12]`, `Delta >= 12` | Macroscopic `M_corr^P2 = 7.3852 M_Pl,std > 1`; imported VS `M_gap = 0.1949 M_Pl,std` passes |
| (C) Paper I fuzzy / `S_FSG` truncation | Finite matrix rank `N` spin cap + `S_FSG` `U(1)` symmetry | `J_max = N - 1`, saturated `E_max = 0.3781 / sqrt(N)` | `N <= 13` universally spin-excluded (`34.19%` `R=8` `G_N=0.35` greyzone deficit); `N <= 17` excluded at `R = 12`; `S_FSG` has `M_3 = 0` |

## Prong 1: Three regulator trajectories

Computation: [prong1_regulator_to_bootstrap_map.py](prong1_regulator_to_bootstrap_map.py) -> [prong1_regulator_bootstrap_results.json](prong1_regulator_bootstrap_results.json), Figure 1: [fig1_causal_diamond_on_bootstrap_island.png](fig1_causal_diamond_on_bootstrap_island.png).

### Regulator (A): Paper II covariant 6-ghost Pauli-Villars

Exact Vandermonde solution for 6 massive ghost species (`r = 1..6`, cancelling polynomial moments `p = 0..5`) yields `c_r = [-12/7, 15/14, -10/21, 1/7, -2/77, 1/462]`, `sum c_r = -1`, `sum c_r / r^2 = -5369/3600`, and `sum c_r / r^4 = -7139587/4320000 = -1.65268218`. Matching `Delta^(2) - 2 Delta^(1) = KK_5 - Proca_3` at threshold `M_th = 2 r M_PV` against `arXiv:2201.06602` Table 1 in fixed `M_Pl,std = 1` units (`G_N * M_gap^2 = 1` at `M_gap = M_Pl,std`) gives:

- `c2_a3_PV = -9.419124e-5`, leading `O(1/M_PV^2)` coupling `a_3^PV(x) = c2_a3_PV / x^2` (`x = M_PV / M_Pl,std`, or constant `4 * c2_a3_PV = -3.7676e-4` when evaluated at `M_gap = 2 M_PV`)
- `c4_g0_PV = -0.0693904885`, `g_0^PV(x) = c4_g0_PV / x^4`
- `c4_f0_PV = -6.95853274e-5`, `|f_0| / |g_0| = 1.0028e-3 <= 1`
- **EFT analyticity domain (`2 M_PV >= M_Pl,std`):** Evaluating the 1-loop EFT at `M_gap = M_Pl,std` is only analytic for `x >= 0.5` (because the first ghost pair cut opens at `2 M_PV`). Naive extrapolations `c4_g0_PV / x^4` that cross `34.69`, `9.20`, or `5.55` at `x in [0.2115, 0.3344]` lie in `x < 0.5` above the cut and are not physical Attack 1 crossings. On the valid domain `M_gap = min(M_Pl,std, 2 M_PV)`, `|g_0^PV|` peaks at `|c4_g0_PV| / 0.5^4 = 1.1102` (at `x = 0.5`), strictly below `no_j0 = 5.5492`.

Wrong-sign residue audit: `c_1 = -12/7 < 0` generates a negative optical imaginary cut above `s = 4 M_PV^2` and enforces `g_0^PV < 0` and `a_3^PV < 0` for all `x > 0`. Sub-ceiling first-ghost thresholds `2 M_PV <= 0.6016` and `<= 0.3565 M_Pl,std` constrain `M_PV <= 0.3008` and `<= 0.1782 M_Pl,std`, confirming that covariant PV regulates IR loop observables without furnishing a reflection-positive UV completion inside `0 <= g_0`.

### Regulator (B): Paper II Brown-York cavity + U_q(sl_2)_k + Wave 7B smooth ceiling

Solving the asymptotic `SU(2)` state-counting equation gives `gamma_SU2_inf = 0.2740668582`. At Bridge A's imported `vs128_VS_cross` benchmark (`M_gap = 0.19487 M_Pl,std`, `alpha_slope = 2.0`, imported Type II VS couplings `(g_0, f_0, a_3) = (2*zeta(3), 0, 0) = (2.4041, 0, 0)`), the Horowitz-Polchinski crossing (`c_log = -3/2`) spans `M_corr^P2 in [2.3785, 7.3852] M_Pl,std` over `c_eff in [1, 12]`, reaching `M_corr^P2 = 7.3852 M_Pl,std` and `k_BY = 782.23` at `c_eff = 12`.

Applying Wave 7B's `C^\infty` monotonic bump ceiling (`E_Nariai = 16*pi`) produces exact mean cutoff shift factors `1 - Delta / (2 E_Nariai)` of `0.8806` (`Delta = 12`), `0.8408` (`Delta = 16`), and `0.7613` (`Delta = 24`) without altering `g_0 = 2*zeta(3)`. This matches the published Frobenius boost-commutator reductions (`219.27 -> 168.63` at `Delta = 12` and `154.75` at `Delta = 16` on `j_max = 8` in [Bridge A report](../toe_bridges/bridgeA_ds_p2_p4/report.md); `302.01 -> 186.54 -> 139.76` on `j_max = 10` and `0.99536` trace survival at `k_clock = 28, Delta = 16` in [Wave 7B report](../wave7_smooth_ceiling_covariance/report.md)). Regulator (B) avoids Moonshot 1 exclusion by scale separation (`M_corr^P2 > 1 M_Pl,std` is a macroscopic horizon-correspondence scale rather than an EFT gap, while the imported microscopic `M_gap = 0.19487 <= 0.3565 M_Pl,std` lies inside the absorptive island), though `(g_0, f_0, a_3)` themselves are imported benchmarks rather than derived directly from `BY + U_q(sl_2)_k`.

### Regulator (C): Paper I fuzzy-resolution and S_FSG truncation

Under Paper I's saturated fuzzy-sphere rank `N_sat = sqrt(pi / ln 3) (R / l_P)` and Route A noncommutative window (`eps_tol = 0.01`), `E_max(N) = 0.378128 / sqrt(N) M_Pl,std` while kinematics enforce `J_max(N) = N - 1` (`J_max,assoc(N) = (N - 1) // 3`). Evaluated on the `R = 8` extremal greyzone spectra (`~bh_mask`, `max j_eff = 19.9935`, `cell_w`-weighted `rho_l1` in `exp2_minimal_greyzone_spectra.npz`) alongside Type II Virasoro-Shapiro partial waves, while keeping `R = 12` hard-spin Farkas exclusions separate:
- At `N = 13` (`J_max = 12`): fails Moonshot 1's universal spin floor across all 11 models, missing `34.19%` (`G_N = 0.35`) and `9.07%` (`G_N = 0.10`) of `cell_w`-weighted `R = 8` greyzone spectral weight and `2.041e-4` of Virasoro-Shapiro weight.
- At `N = 17` (`J_max = 16`): fails `R = 12` and `lp96` hard-spin Farkas feasibility (`5.77%` `G_N = 0.35` and `1.01%` `G_N = 0.10` `R = 8` greyzone deficit).
- At `N = 25` (`J_max = 24`): enters `R = 12` spin feasibility with `E_max = 0.0756 M_Pl,std <= 0.3565`; on `R = 8` (`max j_eff = 19.9935`), `0.00%` of the greyzone weight lies above `J_max = 24` (`1.308e-6` on Virasoro-Shapiro).

Independently of spin truncation, Paper I commit `e5419554` (`S_FSG`) preserves an exact `U(1)` symmetry forcing `M_3 = M_5 = 0` (`100%` tree gravitational pole deficit) alongside modified flat radial speeds `[-1/3, 1]` versus GR `[-1, 1]`.

## Prong 2: Finite-rank exterior mixed moments and axial 4-point prototype

Computation: [prong2_finite_rank_4pt_loop_prototype.py](prong2_finite_rank_4pt_loop_prototype.py) -> [prong2_finite_rank_loop_results.json](prong2_finite_rank_loop_results.json), Figure 2: [fig2_finite_rank_4pt_loop_convergence.png](fig2_finite_rank_4pt_loop_convergence.png).

### Analytic mixed-moment reduction and Gram positivity (Part 2A)

At `R = 4`, `a = 1/2`, `b = 1`, exact recurrence reduction to masters `(I_0, I_{-1})` and `G_m(c; R)` achieves:
- Maximum relative error vs direct 80-digit `mpmath.quad` across `n in [-4, 10]`: `2.47e-70`.
- Owen `T` swap identity residual `|I_0(1/2, 1; 4) + I_0(1, 1/2; 4) - U_{1/2}(4) U_1(4)| = 9.89e-85`.
- Even Mills enclosure `S_4 < I_2 < S_5` holds strictly.
- Exact rational `gamma_{-1}(L) = 0` verified on `(D_r - 2 a r) Q` while generic Laurent source gives `3/2`.
- Composite quadrature convergence exponents on `[4, 12]` (vs exact `[4, inf)` moment; truncated `(12, inf)` tail is `O(e^{-72}) ~ 1e-30`): `p_mid = 1.9093` (midpoint), `p_simp = 3.9657` (Simpson), with Simpson Richardson extrapolation (`16 -> 32`) error `1.63e-8` vs `9.62e-7` raw `N = 32`.

Because the exterior weight `e^{-r^2/2} U_1(r)` decays super-exponentially, the normalized Laguerre Gram matrix `G_N` (`t = r - R`) hits condition number `8.77e20` at `N = 32`, causing IEEE `float64` `eigvalsh` to round `lambda_min` to `-1.14e-16`. In exact 80-digit `mpmath`, `lambda_min(G_N)` remains strictly positive at every rank and obeys nested minor interlacing; the `N -> max(2, N//2)` sub-basis projection `P^T G P` reduces matrix rank by half (tracking `lambda_min(G_{N/2})`, rather than acting as a full-rank `N x N` preconditioner) and remains strictly PSD.

### Finite-rank axial 4-point frequency factorization (Part 2B)

Embedding Paper II's canonical 10-mode `(E, B)` multiplet (`omega_E^2 = 11/2`, `omega_B^2 = 13/2`, exact axial `gamma_i` with per-multiplet zero trace) into an algebraic mode tower `N_modes in {4, 8, 12, 16, 24, 32}` evaluated at target frequencies `Omega = (1/5, -9/20, 4/5, -11/20)` (`e_1 = 0`, `e_2 = -237/400`, `e_4 = 99/2500`) using synthetic `1/omega`-scaled `H_6` (`qq6`, `pp6`) and `H_5` (`a..y`) test coefficients across all modes:

| `N_modes` | 2A `lambda_min(G_N)` [mp80] | 2A `lambda_min(P^T G P)` (`N->N/2`) | 2A Simpson `\|err\|` | 2B `lambda_min(G_kin)` [f64] | 2B `\|T6+P53 - nu_quad\|` rel | 2B rel err vs `N=2048` |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | `3.782e-01` | `7.510e-01` | `2.277e-03` | `3.922e-01` | `2.59e-15` | `1.815e-01` |
| 8 | `1.286e-02` | `3.316e-01` | `2.233e-04` | `3.922e-01` | `2.63e-15` | `6.713e-02` |
| 12 | `7.815e-05` | `8.417e-02` | `4.698e-05` | `3.430e-01` | `2.85e-15` | `2.636e-02` |
| 16 | `1.470e-07` | `1.255e-02` | `1.514e-05` | `2.020e-01` | `3.14e-15` | `1.281e-02` |
| 24 | `4.388e-14` | `8.253e-05` | `3.027e-06` | `9.782e-02` | `5.42e-15` | `4.985e-03` |
| 32 | `1.183e-21` | `1.637e-07` | `9.617e-07` | `6.344e-02` | `6.22e-15` | `2.648e-03` |

- Factorized `T_6 + P_{53}` agrees with direct `128`-node ordered-partition `nu`-line integration (using symmetric `e3_bar` so `omega_r = 0` cases evaluate without division by zero) to `<= 6.22e-15` at every `N_modes`.
- Tail convergence (`N in [12, 32]`) exhibits algebraic slope `p = 2.3408`, and `16 -> 32` Richardson extrapolation reduces error vs `N = 2048` from `2.648e-03` to `1.473e-04` (`18.0x` improvement).

## Lean 4.36.0 machine-checked algebraic checks

File: [wave9_diamond_bootstrap_theorems.lean](wave9_diamond_bootstrap_theorems.lean). Compiled cleanly with `/Users/ricfulop/.elan/bin/lean` (exit `0`, `0` warnings, `0` `sorry`, pure `Init`, standard axioms only). These 9 theorems formalize discrete `Int`/`Bool` algebraic prototypes of the scaling, cone, Gram-projection, and exclusion inequalities (they do not prove the sub-Planckian continuous `Float`/80-digit Python results or continuum Laguerre positivity directly):

1. `distinct_regulator_non_equivalence` (`[propext]`): pairwise distinctness and boolean signature separation of three finite enum/record descriptors.
2. `dimensional_island_bound_inequality` (`[propext, Quot.sound]`): integer equivalence `g_0 <= g0Max <-> c4 <= g0Max * M^4` (`M >= 1`) and `c4 < 0 -> g_0 < 0`.
3. `dimensional_scaling_antitone` (`[propext, Quot.sound]`): integer antitone `g_2 <= g_1` for `M_1 <= M_2` (`M_1 >= 1`) when `c_4 >= 0`.
4. `parity_even_helicity_bound` (`[propext, Classical.choice, Quot.sound]`): integer `a_3 = 0` and `|f_0| <= g_0` imply `f_0^2 <= g_0^2` and `0 <= g_0 +/- f_0`.
5. `quadForm_gram_factor_psd` (`[propext, Quot.sound]`): `0 <= v^T (B^T B) v` for arbitrary finite integer matrices `B` and vectors `v`.
6. `projected_gram_psd` (`[propext, Quot.sound]`): `G >= 0` implies `P^T G P >= 0` for any finite-rank integer projection `P`.
7. `monotone_nested_truncation_bracket` (`[propext, Classical.choice, Quot.sound]`): nested integer brackets give monotone width shrinkage, target enclosure `absInt (approx n - target) <= hi n - lo n`, and Cauchy bound `|a_n - a_m| <= hi_m - lo_m`.
8. `causal_diamond_island_membership` (`[propext, Quot.sound]`): positive membership criterion in integer `InBootstrapIsland`.
9. `three_regulator_exclusion_verdict` (`[propext, Quot.sound]`): negative `c_4` PV, `jMax <= 12` spin truncation, and `mCorr > mCeil` direct identification are each excluded from integer `InBootstrapIsland`.

## Verification summary and honest limitations

- **Lean verification:** `/Users/ricfulop/.elan/bin/lean exploratory/wave9_causal_diamond_bootstrap_bridge/wave9_diamond_bootstrap_theorems.lean` passed (`0` errors, `0` warnings, `0` `sorry`).
- **Pytest verification:** `ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v exploratory/wave9_causal_diamond_bootstrap_bridge/test_wave9_diamond_bridge.py` passed (`6 passed`), directly invoking Prong 1/2 routines (including `omega_r = 0` regression) alongside JSON finite/non-NaN checks, Lean compilation, Arial-only `pdffonts`, and zero occurrences of the banned CLI token.
- **PDF and visual audits:** `/opt/homebrew/bin/pdffonts` (run one PDF per call) reported strictly `Arial-BoldMT` and `ArialMT` on both PDFs; both PNGs were inspected via `read_file` with no text collisions.
- **Limitations:** Prong 1 matching for Regulator (A) computes 1-loop EFT Wilson coefficients from `KK_5 - Proca_3` without non-minimal curvature counterterms and is only analytic at `M_Pl,std` when `x = M_PV / M_Pl,std >= 0.5`. Regulator (B) uses Bridge A's single-saddle horizon crossing (`c_eff in [1, 12]`) and linear Wave 7B `Delta / (2 E_Nariai)` cutoff shift with imported Type II VS / Moonshot 1 benchmark couplings rather than deriving `(g_0, f_0, a_3)` from `BY + U_q(sl_2)_k`. Regulator (C) compares `R = 8` greyzone (`~bh_mask`) spectra (`max j_eff = 19.9935`) alongside separate `R = 12` / universal hard-spin Farkas exclusions. Prong 2 uses synthetic `H_6` and `H_5` weights across all modes (`0..31`) on top of Paper II's canonical `(omega_E^2, omega_B^2)` / `gamma_i` multiplet structure; full continuum 6th-order Gaunt vertices (`reduced-sixth-order-and-loop-kernel.md`) remain uncomputed.
