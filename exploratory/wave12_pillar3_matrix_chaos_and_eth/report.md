# Wave 12 Pillar 3. Finite-N Matrix Quantum Gravity Chaos, Lyapunov Spectra, and Fuzzy-Sphere Quantum Scars

## Scope and Principal Findings

This study measures how gauged bosonic matrix models cross from integrable free dynamics into quantum chaos, classical fast scrambling, and non-thermalizing fuzzy-sphere scar towers, and verifies finite-`N` thermal expectation values against certified `Clarabel` Kubo-Martin-Schwinger (KMS) semidefinite programs. All computations ran locally on CPU/MPS without remote compute budgets (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4`).

| Investigation track | Measured result | Control or reference | Deliverable |
| :--- | :--- | :--- | :--- |
| Gauged `SU(2)` RMT and SFF (`mu = 0..2`) | `<r> = 0.5270..0.5435`, SFF `g_dip / g_plat = 0.008..0.045` | GOE theory `0.5307`, Berry-Tabor `g=0` control `0.3906 +/- 0.0050` | [module3a_gauged_singlet_chaos_sff_otoc.py](module3a_gauged_singlet_chaos_sff_otoc.py) |
| Quantum thermal OTOC vs MSS bound | `lambda_L^QM <= 5.6769` (`<= 0.9035 * 2 pi T` at `T=1..12`) | `g=0` harmonic control periodic to `0.00e+00` (`lambda_L^QM = 0`) | [module3a_results.json](module3a_results.json) |
| Classical `SU(N <= 12)` Benettin Lyapunov | 3-mat `lambda_max = 0.3488`, 4-mat `0.3051` at `N=12` | `g=0` and Cartan controls `<= 4.82e-13`, `max_rel_dE <= 8.71e-9` | [module3b_sun_benettin_lyapunov_mps.py](module3b_sun_benettin_lyapunov_mps.py) |
| GAHS scaling and Myers cliff | Fitted `nu = 0.2328` (`N=4`), `0.2781` (`N=6`); 7x drop at `mu >= 1.0..1.5` | Exact GAHS exponent `0.25`, `||G||_F <= 1.54e-12` across 36 runs | [module3b_results.json](module3b_results.json) |
| Fuzzy-sphere scars vs KMS SDP (`SU(2)`) | 6 bulk-MAD scars (`> 3 sigma`, peak `8.11 sigma`), `F_max = 0.8751` | Matched `p_3=0` control `F_max = 0.2856`; `24/24` ED values inside KMS bounds | [module3c_eth_fuzzy_scars_vs_kms_sdp.py](module3c_eth_fuzzy_scars_vs_kms_sdp.py) |
| Stage 2 scar convergence (`N_cut <= 80`) | `E_v1 - E_v0 -> 17.613`, `7` scars `> 3 sigma`, `BPS` vs `non-BPS` phase boundary | Converged `< 1e-3` from `N_cut=72` to `80`; `3/3` phase KMS SDP contained | [module3d_scar_convergence_and_myers_transition.py](module3d_scar_convergence_and_myers_transition.py) |
| Stage 2 fine Myers cliff collapse | `beta_eps = 0.260 (N=4), 0.212 (N=6)`, `gamma_N = -0.549`, collapse `2.59..2.96` | Saddle bound `128^(1/4) = 3.364`; `max_rel_dE <= 3.53e-9`, `||G||_F <= 1.99e-12` | [module3d_results.json](module3d_results.json) |
| Pure-Init Lean 4.36.0 proofs | 6 theorems compiled with 0 `sorry` and 0 warnings | Verified offline with `#print axioms` | [wave12_pillar3_matrix_chaos_theorems.lean](wave12_pillar3_matrix_chaos_theorems.lean) |

---

## 1. Exact Singlet Quantum Chaos, Spectral Form Factor, and MSS Bound (`module3a`)

[module3a_gauged_singlet_chaos_sff_otoc.py](module3a_gauged_singlet_chaos_sff_otoc.py) builds exact gauge-invariant singlet Fock Hamiltonians for `SU(2)` 2-matrix Yang-Mills (`dim = 2116` at `M_max = 90` in `(J_12 = 0, P = +1)`) and `SU(2)` 3-matrix BMN quantum mechanics (`dim = 1041` in `(J = 0, P = +1)` for `alpha = 0`, and `dim = 1906` in `J = 0` for `alpha = g * mu` where the Myers cubic term mixes parity). Ground-state virial residuals `|2<K> - mu^2<R^2> - 3*alpha<M_3> - g^2<Y_4>|` hold below `4.44e-15` across pure Yang-Mills sectors and below `6.38e-11` at `bmn_mu1.0_a2.0_fuzzy`.

### Symmetry Sector Projection and Negative Controls

Projecting out both `SO(3)` rotation sectors and parity `P = +1` is required to recover clean Wigner-Dyson statistics when `alpha = 0`. Mixing parity blocks in `J = 0` drops the mean adjacent spacing ratio `<r>` from `0.5421` down to `0.4156`.

| Model and sector (`g=1` except controls) | Dim | Ground `E_0` | `<r> +/- SE` | SFF `g_dip / g_plat` | SFF ramp slope | Max `lambda_L^QM / (2 pi T)` |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: |
| Control `g=0` isotropic 3-mat harmonic | 1041 | 4.50000 | `0.0000 +/- 0.0000` | 0.1706 | 0.000 | 0.0000 |
| Control `g=0` 3-flavor `SO(3)^3` Berry-Tabor | 5832 | -- | `0.3906 +/- 0.0050` | 0.1578 | 0.316 | -- |
| Control `J=0` parity-mixed YM (`mu=0`) | 1906 | -- | `0.4156 +/- 0.0161` | -- | -- | -- |
| `SU(2)` 2-mat Pure YM (`mu=0, J_12=0, P=+1`) | 2116 | 2.65932 | `0.5270 +/- 0.0056` | 0.0310 | 1.663 | 0.1219 (`T=1.0`) |
| `SU(2)` 2-mat Massive YM (`mu=1, J_12=0, P=+1`) | 2116 | 3.85364 | `0.5331 +/- 0.0043` | 0.0285 | 1.372 | 0.5952 (`T=1.0`) |
| `SU(2)` 3-mat YM (`mu=0.0, J=0, P=+1`) | 1041 | 5.18674 | `0.5421 +/- 0.0058` | 0.0221 | 1.139 | 0.3822 (`T=1.0`) |
| `SU(2)` 3-mat YM (`mu=1.0, J=0, P=+1`) | 1041 | 6.60201 | `0.5276 +/- 0.0198` | 0.0242 | 1.542 | 0.6767 (`T=1.0`) |
| `SU(2)` 3-mat YM (`mu=1.5, J=0, P=+1`) | 1041 | 8.10857 | `0.5388 +/- 0.0106` | 0.0272 | 1.280 | 0.9035 (`T=1.0`) |
| `SU(2)` 3-mat YM (`mu=2.0, J=0, P=+1`) | 1041 | 9.91003 | `0.5333 +/- 0.0137` | 0.0329 | 1.716 | 0.5886 (`T=1.0`) |
| `SU(2)` 3-mat YM (`mu=3.0, J=0, P=+1`) | 1041 | 13.96270 | `0.4930 +/- 0.0221` | 0.0545 | 0.946 | 0.0400 (`T=12.0`) |
| `SU(2)` 3-mat BMN (`mu=1.0, alpha=1.0, J=0`) | 1906 | 6.24802 | `0.5254 +/- 0.0112` | 0.0100 | 0.994 | 0.3523 (`T=1.0`) |
| `SU(2)` 3-mat BMN (`mu=2.0, alpha=2.0, J=0`) | 1906 | 9.19422 | `0.5435 +/- 0.0077` | 0.0450 | 0.885 | 0.1138 (`T=1.0`) |
| `SU(2)` 3-mat BMN (`mu=3.0, alpha=3.0, J=0`) | 1906 | 13.50019 | `0.5296 +/- 0.0122` | 0.0351 | 0.605 | 0.3502 (`T=1.0`) |
| `SU(2)` 3-mat BMN fuzzy (`mu=1.0, alpha=2.0`) | 1906 | -1.65696 | `0.5200 +/- 0.0244` | 0.0083 | 1.146 | 0.2494 (`T=2.0`) |

All chaotic `mu in {0.0, 0.5, 1.0, 1.5, 2.0}` parity-even sectors and all 6 BMN (`J=0`) sectors produce Gaussian-filtered spectral form factor (SFF) dip-to-plateau ratios below `0.045`, clear Thouless ramps (`t_Th = 0.355..1.167` to `t_H = 11.37..34.96`), and thermally regulated OTOC growth rates `lambda_L^QM(T)` strictly below `2 * pi * T` across `T in {1, 2, 4, 8, 12}`. At `mu = 3.0` (`alpha = 0`), quadratic mass terms begin restoring regularity (`<r> = 0.4930`, `lambda_L^QM = 0` for `T <= 4`).

![RMT level spacing, Spectral Form Factor, and Quantum OTOC vs MSS Bound](figures/fig1_rmt_sff_otoc_chaos.png)

---

## 2. Classical `SU(N <= 12)` Symplectic Lyapunov Spectra (`module3b`)

[module3b_sun_benettin_lyapunov_mps.py](module3b_sun_benettin_lyapunov_mps.py) evolves classical gauged `SU(N)` matrix trajectories and tangent deviation vectors using a 4th-order symplectic Yoshida integrator with periodic QR re-orthonormalization. Across all 36 production trajectories (`N in {2, 3, 4, 6, 8, 12}` for 3-matrix BMN and 4-matrix BFSS/IKKT), energy drift stays within `max_rel_dE <= 8.71e-9` and the Gauss commutator norm stays within `||G(t)||_F = ||sum_i [X_i, P_i]||_F <= 1.54e-12`.

### Negative Controls, `N`-Convergence, and GAHS `1/4` Law

Three negative controls (`free_oscillator_g0`, `cartan_diagonal_free_g0`, `cartan_diagonal_subspace_ym`) give `lambda_max` between `3.300e-13` and `4.816e-13` with `max_G_norm <= 5.30e-14`.

| Matrix rank `N` | 3-mat BMN `lambda_max` | 3-mat `h_KS / N^2` | 4-mat BFSS `lambda_max` | 4-mat `h_KS / N^2` | 3-mat `max_rel_dE` | 3-mat `||G||_F` |
| ---: | ---: | :--- | ---: | :--- | ---: | ---: |
| 2 | 0.3485 | 0.1171 (exact, `K=9`) | 0.2820 | 0.2421 (exact, `K=12`) | `3.80e-09` | `1.12e-13` |
| 3 | 0.4624 | 0.2093 (exact, `K=24`) | 0.3384 | 0.3341 (partial, `K=20`) | `4.49e-09` | `1.62e-13` |
| 4 | 0.3830 | 0.2742 (exact, `K=32`) | 0.3137 | 0.2552 (partial, `K=20`) | `8.71e-09` | `9.82e-14` |
| 6 | 0.3555 | 0.3224 (exact, `K=68`) | 0.3322 | 0.1171 (partial, `K=16`) | `5.54e-09` | `1.38e-13` |
| 8 | 0.3684 | 0.0979 (partial, `K=20`) | 0.3010 | 0.0531 (partial, `K=12`) | `4.54e-09` | `2.40e-13` |
| 12 | 0.3488 | 0.0278 (partial, `K=12`) | 0.3051 | 0.0201 (partial, `K=10`) | `5.43e-09` | `3.32e-13` |

Fitting `lambda_max ~ c * (g^2 N epsilon)^nu` at `'t Hooft` coupling `g^2 N = 1` over `epsilon = E / N^2 in [0.25, 4.0]` yields `nu = 0.2328` (`c = 0.4087`) at `N = 4` and `nu = 0.2781` (`c = 0.3856`) at `N = 6` (`max_rel_dE <= 1.48e-9`), bracketing the Gur-Ari-Hanada-Shenker analytical exponent `1/4 = 0.2500`.

### Fuzzy-Sphere Chaos Suppression and MPS vs NumPy Benchmark

Turning on Myers mass `mu` with `alpha = g * mu` at `epsilon = 0.5` triggers a 6x-8x drop in `lambda_max` once trajectories become trapped inside the fuzzy-sphere well (`N = 4` drops from `0.3171` at `mu = 1.0` to `0.0508` at `mu = 1.5` and `0.0427` at `mu = 4.0`; `N = 6` drops from `0.2989` at `mu = 0.5` to `0.0563` at `mu = 1.0` and `0.0471` at `mu = 2.5`).

Benchmarking 400 Yoshida steps at `N = 8, d = 3` shows PyTorch `MPS` (`float32`) takes `1.0309s` compared to `0.0252s` for vectorized `complex128` NumPy (`41x` slower, with trajectory difference `1.34e-6` and `float32` Gauss drift `2.01e-5` vs `< 1e-12` in NumPy `float64`), because tiny `8 x 8` matrices are launch-latency bound on GPU. All production trajectories therefore ran in `complex128` NumPy.

![SU(N<=12) Benettin Lyapunov Spectrum, GAHS Scaling, and Myers Suppression](figures/fig2_sun_benettin_lyapunov_myers.png)

---

## 3. Eigenstate Thermalization, Fuzzy-Sphere Scars, and KMS SDP Bounds (`module3c`)

[module3c_eth_fuzzy_scars_vs_kms_sdp.py](module3c_eth_fuzzy_scars_vs_kms_sdp.py) evaluates `<E_n | Tr(X^2) | E_n>`, Myers cubic order parameter `<E_n | M_3 | E_n>`, coherent fuzzy-sphere overlaps `|<psi_fuzzy | E_n>|^2`, survival fidelity revivals `|<psi_fuzzy | exp(-iHt) | psi_fuzzy>|^2`, and matched `SU(2)` degree-8 KMS SDP bounds directly in `Clarabel` (`dim_J0 = 2285` at `N_cut = 64`).

### Fuzzy-Sphere Scar Tower vs Microcanonical ETH

At `mu = 1.0, alpha = 2.0` (`bmn_mu1.0_a2.0_fuzzy`), the fuzzy-sphere coherent state (`R^2_coh = 13.6106`) mixes by instanton tunneling across the shallow barrier (`F_max = 0.7698` vs `0.2465` for the matched-energy trivial-well `p_3 = 0` control; `max |z_M3_std| = 3.22` at `n = 0`, `0` bulk-MAD outliers above `3 sigma`). At `mu = 4.5, alpha = 4.5` (`bmn_mu4.5_a4.5_bps`, `E_0 = 20.2500`), tunneling is suppressed and a harmonic-like radial scar tower emerges inside the chaotic bulk.

| State `n` (`bmn_mu4.5_a4.5_bps`) | Energy `E_n` | `<R^2>_n` | `<M_3>_n` | Fuzzy overlap | Bulk-MAD `z(M_3)` | Bulk-MAD `z(R^2)` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 24.537 | 29.128 | -125.46 | 0.5592 | -2.60 | +2.11 |
| 12 | 42.175 | 28.450 | -118.02 | 0.2005 | -3.59 | +4.29 |
| 16 | 46.012 | 26.616 | -108.03 | 0.0513 | -3.82 | +4.21 |
| 20 | 49.430 | 23.452 | -91.27 | 0.0068 | -3.17 | +3.84 |
| 38 | 59.792 | 27.270 | -107.23 | 0.0470 | -5.55 | +8.11 |
| 46 | 63.469 | 24.452 | -91.93 | 0.0223 | -3.99 | +5.67 |
| 78 | 77.599 | 24.954 | -89.76 | 0.0063 | -5.94 | +7.04 |

The primary scar spacings (`E_12 - E_1 = 17.64`, `E_38 - E_12 = 17.62`, `E_78 - E_38 = 17.81`) match the Myers fuzzy-sphere breather frequency `4 * mu = 18.0`. Across `mu = 4.5, alpha = 4.5`, 6 eigenstates with overlap `> 0.005` exceed `3 sigma` (bulk MAD), while time evolution from `|psi_fuzzy>` produces revivals peaking at `F_max = 0.8751` (mean `0.3624` for `t >= 5`, inverse participation ratio `0.3624`) compared to `F_max = 0.2856` (mean `0.0610`, IPR `0.0607`) for the matched-energy `p_3 = 0` trivial control.

### Certified Direct Clarabel KMS SDP Enclosures

At the `g = 0, T = 1.0` benchmark (`rka = 47`, `446` variables), `Clarabel` returns `H` in `[4.5000, 13.1992]` containing exact full-`J` ED `<H>_T = 6.5205` (`eq_res = 1.24e-14`). Across all 8 interacting thermal points (`rka = 79`, `731` variables, `eq_res <= 8.44e-15`), every solver call finishes with `CLARABEL:Solved` and contains all 24 exact ED expectation values.

| Regime | `T` | ED `<H>_T` | KMS `<H>` band | ED `<R^2>_T` | KMS `<R^2>` band | ED `<M_3>_T` | KMS `<M_3>` band |
| :--- | ---: | ---: | :--- | ---: | :--- | ---: | :--- |
| `mu=1, a=2` | 0.5 | -1.6455 | `[-9.3826, 250.0958]` | 11.3298 | `[0.8786, 77.9739]` | -26.7914 | `[-89.4670, 0.0000]` |
| `mu=1, a=2` | 1.0 | -1.1444 | `[-9.3824, 105.5727]` | 11.2691 | `[0.8920, 79.0714]` | -26.4075 | `[-87.4806, 0.0000]` |
| `mu=1, a=2` | 2.0 | 2.5839 | `[-9.3826, 100.2951]` | 10.8787 | `[1.1226, 83.0858]` | -23.5154 | `[-98.3730, 0.0000]` |
| `mu=1, a=2` | 4.0 | 12.7044 | `[-9.3826, 79.1885]` | 10.8011 | `[1.1673, 90.2618]` | -17.5834 | `[-131.4632, 0.0000]` |
| `mu=4.5, a=4.5` | 1.0 | 20.2593 | `[20.2500, 424.3577]` | 1.0255 | `[0.8892, 39.2581]` | -0.1117 | `[-219.8636, 0.0000]` |
| `mu=4.5, a=4.5` | 2.0 | 21.0203 | `[20.2500, 434.7489]` | 1.2168 | `[0.8947, 39.2657]` | -0.6921 | `[-221.3056, 0.0000]` |
| `mu=4.5, a=4.5` | 4.0 | 28.3473 | `[20.2500, 131.5966]` | 2.9296 | `[0.8977, 40.6121]` | -5.6321 | `[-234.2727, 0.0000]` |
| `mu=4.5, a=4.5` | 6.0 | 38.9503 | `[20.2500, 120.1759]` | 4.5202 | `[0.9062, 43.4072]` | -9.2686 | `[-265.3148, 0.0000]` |

![ETH Bulk vs Fuzzy-Sphere Scar Tower, Revivals, and KMS SDP Enclosures](figures/fig3_eth_fuzzy_scars_vs_kms_sdp.png)

---

## 4. Stage 2 Convergence, Phase Diagram, and Universal Myers Cliff Collapse (`module3d`)

[module3d_scar_convergence_and_myers_transition.py](module3d_scar_convergence_and_myers_transition.py) resolves the two Stage 1 follow-up questions on Fock truncation stability and the `SU(N <= 12)` Myers trapping boundary.

### Fuzzy-Sphere Scar Tower Convergence (`N_cut = 52..80`)

Across `bmn_mu4.5_a4.5_bps` (`J = 0`), diagonalizing up to `N_cut = 80` (`dim = 4449`) locks the ground state at `E_0 = 20.250000` and stabilizes the radial breather scar ladder (`v = 0, 1, 2`) to sub-millihartree accuracy (`17.614` to `17.613` from `N_cut = 72` to `80`).

| `N_cut` | `dim(J=0)` | `E_0` | `E_v0` (`ov`) | `E_v1` (`ov`) | `E_v1 - E_v0` | `E_v2 - E_v1` | Scars `> 3 sigma` | Max `|z|_bulk` | `F_max (t>=2)` |
| ---: | ---: | ---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| 52 | 1285 | 20.250000 | 24.6005 (0.558) | 42.7877 (0.114) | 18.187 | 18.827 | 6 | 6.94 | 0.7676 |
| 64 | 2285 | 20.250000 | 24.5374 (0.559) | 42.1745 (0.201) | 17.637 | 17.617 | 6 | 8.11 | 0.8751 |
| 72 | 3219 | 20.250000 | 24.5367 (0.559) | 42.1512 (0.202) | 17.614 | 17.450 | 7 | 7.84 | 0.8388 |
| 80 | 4449 | 20.250000 | 24.5367 (0.559) | 42.1496 (0.202) | 17.613 | 17.427 | 7 | 7.47 | 0.8174 |

### BPS vs Non-BPS Fuzzy-Deep Phase Scan and KMS SDP Bounds

Scanning `mu in {1.5, 2.5, 3.5, 4.5}` separates two distinct revival regimes. On the BPS branch (`alpha = mu`), classical `p_3 = 0` and fuzzy-sphere vacua are degenerate (`V_cl = 0`), placing the fuzzy-sphere tower *inside* the chaotic `p_3 = 0` sea once tunneling closes around `mu = 2.5..3.5` (`F_max` jumps from `0.1831` at `mu=1.5` to `0.9643` at `mu=3.5` and `0.8751` at `mu=4.5` with `6` bulk scars `> 3 sigma` and `dE_0 < 1e-13`). On the non-BPS fuzzy-deep branch (`alpha = 1.5 * mu`), the fuzzy sphere becomes the true ground state (`E_0 = -1.616` already at `mu=1.5`, yielding ground-well revivals `F_max = 0.9041`, `dE_0 = 1.30e-10`, and `0` bulk-MAD scars), while for `mu >= 3.5` (`R^2_cl >= 73.5`) finite `N_cut = 64` hits the Fock basis boundary (`dE_0 = 8.02..62.7`). Matched `T = 2.0` `Clarabel` degree-8 KMS SDPs enclose all finite-`N` thermal observables (`bps_mu1.5_a1.5` `<H> = 11.651` in `[6.750, 141.488]`, `<M_3> = -2.341` in `[-83.277, 0.000]`; `bps_mu2.5_a2.5` `<H> = 14.503` in `[11.250, 141.256]`, `<M_3> = -5.627` in `[-104.708, 0.000]`; `nonbps_mu1.5_a2.25` `<H> = 1.917` in `[-8.438, 124.160]`, `<M_3> = -30.437` in `[-108.978, 0.000]`; `eq_res <= 9.85e-15`).

### Universal Collapse of the Fine-Grid `SU(N <= 12)` Myers Trapping Cliff

A `63`-trajectory fine sweep (`dmu = 0.10` across every cliff) with unified tangent-basis sizes across `eps` (`K_tan = 32` full spectrum on `N = 4`; `K_tan = 32` matched partial top-32 sum on `N = 6`; and partial top-`K_tan = 10, 6` lower bounds on `N = 8, 12`) confirms `max_rel_dE <= 3.53e-9` and `||G(t)||_F <= 1.99e-12` everywhere. Under matched `K_tan`, both `lambda_max` and `h_KS / N^2` increase monotonically with energy density `eps` (`0.25 -> 0.50 -> 1.00`) in both `N = 4` and `N = 6` and plunge by `3.3x..5.6x` across `mu_c(N, eps)`. Equating the classical fuzzy-sphere saddle barrier density `V_bar / N^2 = mu^4 (N^2 - 1) / (128 g^2 N)` against `eps = E / N^2` predicts `mu_c(N, eps) ~ (g^2 N eps)^{1/4} / (N^2 - 1)^{1/4}`. Fitting our data gives `beta_eps = 0.260` (`N=4`) and `0.212` (`N=6`) vs `0.250`, and `gamma_N = -0.549` (`eps = 0.50`) vs `-0.500`, collapsing all 8 `(N, eps)` curves onto `x_c = mu_c (N^2 - 1)^{1/4} / (g^2 N eps)^{1/4} = 2.592..2.955` (`~0.82` of the saddle bound `128^(1/4) = 3.364`).

| Curve `(N, eps)` | `K_tan` (KS scope) | `mu_c` (midpoint) | Steepest `mu` | `lambda_max` drop | `h_KS / N^2` drop | Scaled `x_c` | `max_rel_dE` |
| :--- | :--- | ---: | ---: | :--- | :--- | ---: | ---: |
| `N=4, eps=0.25` | 32 (full exact) | 0.950 | 0.95 | `0.294 -> 0.075` (`0.254`) | `0.245 -> 0.066` | 2.644 | `2.90e-09` |
| `N=4, eps=0.50` | 32 (full exact) | 1.163 | 1.15 | `0.312 -> 0.079` (`0.253`) | `0.304 -> 0.099` | 2.722 | `1.99e-09` |
| `N=4, eps=1.00` | 32 (full exact) | 1.362 | 1.35 | `0.391 -> 0.081` (`0.207`) | `0.323 -> 0.085` | 2.681 | `2.21e-09` |
| `N=6, eps=0.25` | 32 (partial top-32) | 0.859 | 0.85 | `0.282 -> 0.084` (`0.299`) | `0.169 -> 0.059` | 2.955 | `2.28e-09` |
| `N=6, eps=0.50` | 32 (partial top-32) | 0.947 | 0.95 | `0.352 -> 0.093` (`0.263`) | `0.193 -> 0.064` | 2.739 | `2.00e-09` |
| `N=6, eps=1.00` | 32 (partial top-32) | 1.152 | 1.15 | `0.400 -> 0.087` (`0.218`) | `0.240 -> 0.055` | 2.802 | `2.50e-09` |
| `N=8, eps=0.50` | 10 (partial lower bd) | 0.840 | 0.85 | `0.318 -> 0.077` (`0.243`) | `0.044 -> 0.010` | 2.813 | `3.13e-09` |
| `N=12, eps=0.50` | 6 (partial lower bd) | 0.630 | 0.65 | `0.349 -> 0.062` (`0.178`) | `0.014 -> 0.003` | 2.592 | `3.53e-09` |

![Scar Tower Cutoff Convergence, BPS vs Non-BPS Phase Scan, and Myers Cliff Collapse](figures/fig4_scar_cutoff_convergence_and_myers_cliff.png)

---

## 5. Formal Lean 4.36.0 Verification and Automated Suite

[wave12_pillar3_matrix_chaos_theorems.lean](wave12_pillar3_matrix_chaos_theorems.lean) compiles offline under pure `Init` Lean 4.36.0 (`ELAN_OFFLINE=1`) with zero `sorry`, zero warnings, and clean `#print axioms`.

| Theorem (`Wave12Pillar3.*`) | Mathematical statement proved | Axiom footprint |
| :--- | :--- | :--- |
| `mss_chaos_bound_scaling_monotone` | Monotonicity of scaled MSS bound `2*pi*T` and strict dominance over `lam^4 <= c*T` in the GAHS regime | `[propext, Classical.choice, Quot.sound]` |
| `sff_plateau_lower_bound_nondegenerate` | Cauchy-Schwarz SFF diagonal plateau lower bound `(sum w)^2 <= N * sum(w^2)` | `[propext, Classical.choice, Quot.sound]` |
| `gauss_law_commutator_conservation_step` | Exact invariance of `G = sum_i [X_i, P_i]` under symplectic drift and gauge-covariant kick updates | None |
| `eth_outlier_variance_separation` | Exact variance inflation `m * varNum_plus - (m + 1) * varNum_bulk = (m * x_scar - S)^2` | `[propext, Classical.choice, Quot.sound]` |
| `su3_cayley_hamilton_trace_identity` | Universal `sl(3)` identity `6 A^3 - 3 Tr(A^2) A - 2 Tr(A^3) I_3 = 0` and `2 Tr(A^4) = Tr(A^2)^2` | `[propext, Classical.choice, Quot.sound]` |
| `bmn_scar_cutoff_stability_and_myers_threshold` | Scar spacing error bound under cutoff shifts and monotone saddle-barrier threshold `mu^4 (N^2 - 1)` | `[propext, Classical.choice, Quot.sound]` |

Note: `mss_chaos_bound_scaling_monotone` and `bmn_scar_cutoff_stability_and_myers_threshold` are algebraic `Int`/`Nat` scaling/threshold proxy theorems rather than real-analytic thermal correlator proofs (real-time OTOC and fuzzy-scar ED convergence are verified numerically in `module3a` and `module3d`).

Running `pytest -p no:cacheprovider -v exploratory/wave12_pillar3_matrix_chaos_and_eth/test_wave12_pillar3.py` passes all `7/7` tests, checking strict finite JSON across `module3{a,b,c,d}_results.json`, zero banned tokens across deliverables, live `SU2TwoMatrixED` and `SU2ThreeMatrixED` truncation checks, live Yoshida trajectories (`||G||_F < 1e-11`, `|dE/E| < 1e-8`), scar revivals and `Clarabel` KMS SDP containment, Stage 2 `N_cut <= 80` convergence and `mu_c(N, eps)` collapse, offline Lean 4 compilation, and `pdffonts` Arial-only validation (`ArialMT` and `Arial-BoldMT` only) across all four figure triplets ([make_pillar3_figures.py](make_pillar3_figures.py)). See [decisions.tsv](decisions.tsv) for the full chronological decision log.

---

## 6. Limitations and Open Caveats

1. **Gauge-invariant OTOC probes**: Raw matrix entries `X_1, P_1` are gauge-variant and annihilate or mix out of singlet sectors, so [module3a_gauged_singlet_chaos_sff_otoc.py](module3a_gauged_singlet_chaos_sff_otoc.py) evaluates thermal OTOCs on the gauge-singlet canonical conjugate pair `(Tr(X^2), 2K)`. At Hilbert-space dimensions `1041..2116`, the pre-Ehrenfest interval ends near `t_Th ~ 0.35..0.95`, constraining fitted quantum exponents well below the asymptotic `2 * pi * T` MSS bound.
2. **Script wall-clock budgets**: Keeping full resolution (`N_cut <= 80`, `63` fine-grid trajectories with uniform `K_tan = 32` across `N = 4, 6` and `dt = 0.002..0.004`, plus `3` Clarabel KMS solves) caused [module3b_sun_benettin_lyapunov_mps.py](module3b_sun_benettin_lyapunov_mps.py) (`262.34s`), [module3c_eth_fuzzy_scars_vs_kms_sdp.py](module3c_eth_fuzzy_scars_vs_kms_sdp.py) (`185.10s`), and [module3d_scar_convergence_and_myers_transition.py](module3d_scar_convergence_and_myers_transition.py) (`344.56s`) to exceed their `180s` (`120s` for Stage 2) soft runtime targets, while [module3a_gauged_singlet_chaos_sff_otoc.py](module3a_gauged_singlet_chaos_sff_otoc.py) ran in `113.55s`.
3. **Partial vs full Kolmogorov-Sinai entropy at `N >= 6`**: Full positive Lyapunov sums `h_KS / N^2` are complete through `N = 4` on all fine-grid Myers sweeps (`K_tan = 32` >= 30 positive pairs), through `N = 6` in Stage 1 3-matrix BMN (`0.3224` from `K_tan = 68`), and `N = 2` in 4-matrix BFSS (`0.2421`). Larger/matched sweeps (`N = 6` with matched `K_tan = 32` across `eps`, `N = 8, 12` in 3-matrix with `K_tan = 10, 6`, and `N >= 3` in 4-matrix) report partial lower bounds on total KS entropy density.
4. **Non-BPS Fock edge at large radius and squeezed basis cutoff**: In `SU(2)` 2-matrix at `M_max = 90, omega = 2.0`, the `mu = 1.0, g = 0` check up to level #400 has `8.82e-5` cutoff error (`< 1e-11` in matched-omega live check). On the non-BPS `alpha = 1.5 * mu` 3-matrix branch at `N_cut = 64`, `R^2_cl` expands to `37.5..121.5` for `mu >= 2.5`, producing truncation shifts `dE_0 = 0.193` (`mu=2.5`), `8.02` (`mu=3.5`), and `62.68` (`mu=4.5`) between `N_cut = 52` and `64`, whereas all BPS `alpha = mu` points converge below `7.5e-14`.
5. **Finite-`N` scope of KMS bounds**: Degree-8 `SU(2)` KMS SDPs provide sound outer operator enclosures for finite-`N` trace/KMS states, not tight high-temperature predictions, and neither finite-`N` ED nor classical Lyapunov exponents prove large-`N` holographic duality without higher-degree multi-rank bootstrap closures.
