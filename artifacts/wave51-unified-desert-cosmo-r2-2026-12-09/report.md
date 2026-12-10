# Wave 51 Track 1 (`W51-UNIFIED-DESERT-COSMO-R2`): Unified `C1a-N1` Pure Dirac Closure

**Verdict:** `UNIFIED_DESERT_COSMO_R2_FULL_CLOSURE` (frozen reducer `verdict.py`, `pillars = {R1: true, R2: true, R3: true, R4: true}`, `box_pass_counts = {2: 125/125, 3: 343/343}`).  
**Canonical Model:** `C1a-N1` pure Dirac (`parameter_sha256 = 94a18a53fb797666f019946368f054018c15d13a8da0993264714a90ca9d27a9`).  
**Baseline:** `origin/main` at `f0b67ca4d9c386d2c1652b4971471b94e80cf82e` (Wave 50 `PARTIAL_UNIFIED_DESERT_COSMO`).

---

## 1. Executive Summary

Wave 51 Track 1 resolves all three gaps that held Wave 50 at `PARTIAL_UNIFIED_DESERT_COSMO` on a single canonical `C1a-N1` pure Dirac parameter point (`W = 411`, `g*_UV = 186`, `Str(M^0) = -129`, `PQ_A` with `N_DW = 1`, `E/N = 2/3`, `f_a = 1.9016e11 GeV`, `m_a = 30.06 microeV`, `r_QD = M_Q / M_D = 4.0`, `M_Phi1 = 4.0e10 GeV < T_reh = 1.4836e11 GeV`, `M_Phi2 = 1.6e11 GeV`):

1. **Pillar R1 (Complete Consistent 2-Loop Coupled Tensor RGEs + Thermal `M_Phi1 < T_reh` Window):** Replaced mixed-order shortcuts with a complete 67-state consistent 2-loop Luo-Wang-Xiao (`hep-ph/0211440v3`) coupled tensor engine (`tensor_rge.py`) across all 8 required sectors (`gauge`, `SM_Yukawas`, `PQ_Yukawa`, `rotated_VL_Yukawas`, `Phi_Yukawas`, `H_S_PQ_quartics`, `Phi_quartics`, `odd_relevant`), cross-checked to `1.24e-14` against the dense color-explicit general oracle (`mv_oracle.py`) across all 8 threshold phases. Includes the exact `-12 |y_PQ y_D1|^2 / (16 pi^2)` fermion-determinant portal (`-1.206520e-20`) and exact 1-loop UOLEA MS-bar finite threshold matching at `M_S`. On DGX Spark (`spark-0808`, 791 s, 3 workers, peak tree RSS 372 MiB, `$0` spend), **125/125** `+/-2 sigma` and **343/343** `+/-3 sigma` points pass exact unification (`1.3468e16 <= M_U <= 2.3825e16 GeV`, `max inverse_alpha_residual = 1.28e-13`), Higgs stability (`min lambda_H >= 0.01430`), perturbativity (`max alpha < 1`, `max |lambda|, y^2 < 4 pi`), and both species ceilings. A 27-point degenerate `r_QD = 1.0` control cube drops to `M_U = 8.3758e15 GeV < 1.11e16 GeV`, confirming the physical necessity of `PQ_A` mass splitting `r_QD > 1` inside the thermal `M_Phi1 < T_reh` window.
2. **Pillar R2 (2-Loop Radiative Stability of `Z_2`-Broken Singlet Inflation, Domain-Wall Collapse & PQ Restoration):** Under complete 67-state 2-loop running of `mu_3, mu_HS, m^2, t_S` (`mu_3(mu_*) = 1.0007e-4 GeV`, `mu_HS(mu_*) = 1.0482e-4 GeV`), exact covariant two-field Mukhanov-Sasaki evolution at `N_* = 55` yields `n_s = 0.964895`, `r = 3.567e-3`, `A_s = 2.0945e-9` (`0.18 sigma`), `beta_iso = 3.01e-29`, and `Lambda_uni = 7.100e16 GeV > max(Lambda_sp_Cinf, Lambda_sp_W48, M_U)`. Domain walls annihilate well before domination (`T_ann = 1.052e8 GeV >> T_dom = 6.517e3 GeV`, `PTA ratio = 2.19e-36`, `tau_S = 1.65e-29 s`), and Gibbons-Hawking PQ restoration holds cleanly (`H_*/(2 pi) = 2.354e12 GeV = 12.38 f_a`) alongside post-inflationary misalignment `Omega_a h^2 = 0.11999`.
3. **Pillar R3 (Thermal Dirac Leptogenesis From BOTH Equilibrium AND Empty Initial `Phi_1`):** Because `M_Phi1 = 4.0e10 GeV < T_reh = 1.4836e11 GeV` (`z_reheat = 0.2696`, self-consistent `g*(T_reh) = 176.75`), `Phi_1` thermalizes rapidly via gauge scatterings. Integrating the Dirac leptogenesis Boltzmann network with both `Radau` and `LSODA` (`max_solver_rel_diff = 3.12e-9 << 1e-6`) reproduces exact Planck `eta_B = 6.12e-10` with physical CP phase from both equilibrium (`sin delta = 0.234150`) and empty (`sin delta = 0.234239`, `3.80e-4` relative shift) initial `Phi_1`, predicting `Delta N_eff = 0.02263` inside `[0.012, 0.045]` (`<= 0.17`) and exact `Z_3^lep` Majorana exclusion (`m_{beta beta} = 0`).
4. **Pillar R4 (All 7 First-Principles 1-Loop EFT Channels + Live AMD-01 Gate):** Derived all seven 1-loop heavy-field decoupling shifts (`g_2, f_2, beta, g_3, c_R2F2, c_4psi, c_hpsi`) across all six heavy thresholds (`S, D, Q, PQ_radial, Phi1, Phi2`) in the exact physical conventions of `uv_eft_gate.py` (`BOUNDS_SHA256 = eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`), resolving `g_3`'s gravitational `R^3` (`GeV^-4`, gate `g_3 M^4`) normalization versus the separate 4-photon `s^3` sum rule (`GeV^-6`) and certifying `c_R2F2` and `c_hpsi` with exact Gaussian-rational `Q[i]` graviton (including non-transverse trace) and photon Ward identities `== 0 + 0i`. All 32/32 live rung evaluations (8 rungs x 2 baselines `W49-CINF`, `W47-mech_b_r2` x 2 unit modes) are `ADMISSIBLE` (`min_coupled_margin = 277.97`, unit-invariance diff `0.0`), all 8/8 negative controls return exact expected verdicts, and `c_hh = c_R2 = 0.0`.

---

## 2. Canonical `C1a-N1` Parameter Point & Spectrum

| Parameter / Scale | Value | Role |
|---|---:|---|
| `W`, `g*_UV`, `Str(M^0)` | `411`, `186.0`, `-129` | Exact UV degrees of freedom (0 added colored multiplets) |
| `Lambda_sp(411)` (`W49-CINF` / `W48`) | `4.01219e16` / `3.98903e16 GeV` | Dual species-scale normalizations (tight ceiling `3.98903e16`) |
| `M_S`, `lambda_S`, `mu_3`, `mu_HS` | `1.0e7 GeV`, `5.0e-7`, `1e-4 GeV`, `1e-4 GeV` | `Z_2`-broken singlet inflaton + Higgs-stability threshold |
| `M_D`, `M_Q` (`r_QD = 4.0`), `y_mix` | `6.0861e8 GeV`, `2.4344e9 GeV`, `1.0e-7` | Split `2(Q+D)` unification & BBN-safe rotated VL decay |
| `M_Phi1`, `M_Phi2` | `4.0e10 GeV`, `1.6e11 GeV` | Thermal Dirac leptogenesis doublets (`M_Phi1 < T_reh`) |
| `f_a`, `M_PQ_radial`, `m_a` | `1.9016e11 GeV`, `8.5042e10 GeV`, `30.06 microeV` | Unique `PQ_A` (`N_DW = 1`, `E/N = 2/3`) post-inflationary axion |
| `M_U` (central), `alpha_U` | `1.79975e16 GeV`, `0.028768` | Exact complete 2-loop gauge unification (`resid = 2.27e-11`) |
| `xi_S`, `xi_H`, `Lambda_uni` | `34.3`, `1.0`, `7.1002e16 GeV` | Non-minimal singlet inflation (`Lambda_uni > Lambda_sp > M_U`) |

---

## 3. Pillar-by-Pillar Results

### 3.1 Pillar R1: Complete 2-Loop Coupled Tensor Flow, Spark Boxes & VL Decay

- **Dense Oracle Cross-Check:** Across all 8 active threshold phases (`SM` through `FULL_UV`), `tensor_rge.py` matches dense color-explicit `mv_oracle.py` to `max_err = 1.243e-14` (`err_g1 = err_g2 = 0.0`, `err_y2 <= 4.44e-16`, `err_s2 <= 4.22e-15`).
- **UOLEA 1-Loop Finite Threshold Matching at `M_S`:** `delta_lambda_H_tree = +0.050000`, `delta_lambda_H_1loop = +1.0289e-4`, `delta_mH2_1loop = +6.3125e10 GeV^2`, `delta_mS2_1loop = -2.5330e11 GeV^2`, `delta_tS_1loop = -9.4989e15 GeV^3`.
- **Shared-`D_1` Fermion-Determinant Portal:** Measured directly at `M_PQ_radial`: `beta_{lambda_HPQ} = -1.206520e-20`, matching `-12 y_PQ^2 y_D1^2 / (16 pi^2)` to machine precision.
- **DGX Spark `+/-2 sigma` and `+/-3 sigma` Boxes:**
  - `+/-2 sigma` box (`125/125` pass): `M_U in [1.4850e16, 2.1721e16] GeV`, `min lambda_H >= 0.01732`, `max resid = 1.28e-13`.
  - `+/-3 sigma` box (`343/343` pass): `M_U in [1.3468e16, 2.3825e16] GeV`, `min lambda_H >= 0.01430`, `max resid = 1.28e-13`.
  - Degenerate `r_QD = 1.0` control cube (`27` points): `M_U_min = 8.3758e15 GeV < 1.11e16 GeV` (obstructed).
- **Rotated VL Decay & 5x5 FCNC SVD:** Continuous `+2 sigma m_t` stability bracket gives `y_max = 0.259679` (`margin_lo = +6.32e-7`, `margin_hi = -6.32e-7`), while canonical `y_mix = 1e-7` yields `tau_max = 5.44e-18 s << 0.1 s` and `fcnc_ratio = 4.08e-25 << 1`.

![Complete 2-loop unification boxes and Higgs quartic stability](figures/input_boxes.png)

### 3.2 Pillars R2 & R3: 2-Loop Inflation, Domain Walls, Axion DM & Thermal Dirac Leptogenesis

- **2-Loop Radiative Stability:** Running `mu_3` and `mu_HS` at full 2-loop order from `M_S` to `mu_*` shifts them by `< 5%` (`mu_3(mu_*) = 1.0007e-4 GeV`, `mu_HS(mu_*) = 1.0482e-4 GeV`), leaving the singlet plateau completely flat and radiatively stable.
- **Inflation Observables (`N_* = 55`):** `n_s = 0.964895`, `r = 3.567e-3`, `A_s = 2.0945e-9`, `beta_iso = 3.01e-29`, `H_* = 1.4788e13 GeV`, `H_*/(2 pi) = 2.3536e12 GeV = 12.38 f_a > f_a`.
- **Thermal Dirac Leptogenesis (`z_reheat = M_Phi1 / T_reh = 0.2696 < 1`):**
  - Equilibrium initial `Phi_1` (`frac = 1.0`): `sin delta = 0.234150`, `eta_B = 6.120000e-10`, `Delta N_eff = 0.022633` (Radau vs LSODA diff `<= 3.12e-9`).
  - Empty initial `Phi_1` (`frac = 0.0`): `sin delta = 0.234239`, `eta_B = 6.120000e-10`, `Delta N_eff = 0.022633` (equilibrium vs empty shift `3.80e-4`).
  - Exact `Z_3^lep` forbids Weinberg Majorana operators (`2 q_L mod 3 = 2 != 0`), fixing `m_{beta beta} = 0`.

![Singlet inflation, thermal Dirac leptogenesis, and PQ_A axion relic density](figures/cosmology_leptogenesis.png)

### 3.3 Pillar R4: All 7 First-Principles 1-Loop EFT Channels & Live AMD-01 Gate

| Channel | Unit | Rational 1-Loop Formula | Total 1-Loop Shift | Dominant Field |
|---|---|---|---|---|
| `g_2` | `GeV^-4` | `+2/45` (c-scalar), `+11/45` (Dirac) `N_c Q^4 alpha^2 / m^4` | `+1.0052e-41` | `D` |
| `f_2` | `GeV^-4` | `+1/30` (c-scalar), `-1/15` (Dirac) `N_c Q^4 alpha^2 / m^4` | `-2.7415e-42` | `D` |
| `beta` | `GeV^-2` | `-1/720` (c-scalar), `+1/360` (Dirac) `N_c Q^2 alpha / (pi m^2)` | `+1.7677e-23` | `D` |
| `g_3` | `GeV^-4` | `n_dof_signed / (40320 pi^2 m^2 M_P^2)` (grav `R^3`, SUSY `+2-2=0`) | `+4.2061e-57` | `S` |
| `c_R2F2` | `GeV^-8` | `+1/50400` (c-scalar), `+11/100800` (Dirac) `N_c Q^2 alpha / (pi m^6 M_P^2)` | `+6.4977e-97` | `D` |
| `c_4psi` | `GeV^-4` | `+1/210` (c-scalar), `+2/35` (Dirac) `N_c Q^2 Q_t^2 alpha^2 / m^4` | `+8.9795e-42` | `D` |
| `c_hpsi` | `GeV^-8` | `+1/3200` (heavy S), `+13/38400` (heavy VL) `sum |y|^2 / (pi^2 m^6 M_P^2)` | `+6.2968e-95` | `S` |

All 10 exact `Q[i]` Ward-identity (including non-transverse graviton trace) and squared-amplitude identities pass (`== 0 + 0i`). Live scoring on pinned `uv_eft_gate.py` (`BOUNDS_SHA256 = eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`) yields `32/32 ADMISSIBLE` (`min_coupled_margin = 277.97`, unit-invariance discrepancy `0.0`), `8/8` negative controls exact (`g_3 -> EXCLUDED`, `coupled_wall -> EXCLUDED`, `M_eff -> INVALID`, `missing_coefficient -> INVALID` in both unit systems), and `c_hh = c_R2 = 0.0`.

![All 7 first-principles 1-loop EFT matching shifts and live AMD-01 coupled positivity margins](figures/eft_matching.png)

---

## 4. Formal Verification, Falsifiable Predictions & Honest Scope

- **Pure-`Init` Lean `4.36.0` Certificate (`lean/UnifiedR2.lean`):** 20 theorems, 0 imports, 0 `sorry`, 0 warnings, 0 axioms (`axioms = []`), and **20/20** (`100%`) live semantic mutations killed (`results/lean_audit.json`).
- **Falsifiable Predictions (Schema v2 Card `results/toe_parameter_card.json`, zero `null` Wilson fields):**
  - Axion haloscope target: `m_a = 30.06 microeV`, `g_{a gamma gamma} = 7.655e-15 GeV^-1` (`E/N = 2/3`).
  - Neutrinoless double beta decay: exact `m_{beta beta} = 0` (`Z_3^lep` pure Dirac).
  - CMB B-modes & dark radiation: `r = 3.57e-3`, `n_s = 0.9649`, `beta_iso ~ 0`, `Delta N_eff = 0.0226`.
  - Proton lifetime proxy: `tau_p ~ 3.21e35 yr` central (`>= 1.01e35 yr` across full `+/-3 sigma` box).
- **Honest Scope Caveats:**
  - These perturbative 2-loop RGE and 1-loop EFT matching checks do **not** constitute a proof of full nonperturbative 4D quantum-gravity consistency.
  - Paper I and Paper II use distinct nonlinear regulators and are never equated.
  - AMD-01 dispersive admissibility applies within the certified finite-IR corridor `B <= B_star` (`MPS(3,2)`) and weak-coupling regime `M_eff < 0.5 M_P`.
