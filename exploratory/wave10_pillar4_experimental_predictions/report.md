# Wave 10 Pillar 4: 5-Channel Experimental Predictions & Falsifiability Dossier

**Scope.** This dossier translates the dimensionless theorems and bootstrap bounds from [Paper I](../../paper1/README.md), [Paper II](../../paper2/README.md), [Paper IV](../../paper4_4d_graviton_bootstrap/four_d_graviton_bootstrap.tex), [Moonshot 3](../observer_dressed_typeII1_prop3/report.md), [Bridge A](../toe_bridges/bridgeA_ds_p2_p4/report.md), [Bridge B](../toe_bridges/bridgeB_sm_gravity_bootstrap/report.md), [Bridge D](../toe_bridges/bridgeD_critical_ikkt/report.md), [Wave 7](../wave7_smooth_ceiling_covariance/report.md), [Wave 9 Wall 1](../wave9_wall1_6pt_and_highlevel_bootstrap/report.md), [Wave 10 Pillar 1](../wave10_pillar1_6pt_multispin_uniqueness/report.md), and [Wave 10 Pillar 2](../wave10_pillar2_unified_master_action/report.md) into verified SI and natural-unit predictions across five observational channels. Every observable is ranked into three falsifiability tiers without promoting Planck-suppressed effects as near-term signals:

- **Tier A:** Near-term testable or directly constrained by published cosmological, astrophysical, or laboratory data.
- **Tier B:** Model-dependent or collective-enhancement dependent; reachable only under explicit infrared accumulation, nonzero horizon reflectivity, or UV group-embedding assumptions.
- **Tier C:** Suppressed by UV/Planck ratios or higher-curvature bounds well below foreseeable experimental sensitivity.

**Primary outputs:** [falsifiability_scorecard.json](falsifiability_scorecard.json), [channel1_results.json](channel1_results.json), [channel2_results.json](channel2_results.json), [channel345_results.json](channel345_results.json), [wave10_pillar4_falsifiability_theorems.lean](wave10_pillar4_falsifiability_theorems.lean), [test_wave10_pillar4.py](test_wave10_pillar4.py), and [decisions.tsv](decisions.tsv).

---

## Executive Falsifiability Scorecard

| Rank | Channel & Observable | Tier | Core Prediction (SI / Natural) | Experimental Status / Reach | Limiting Caveat |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | **Ch 2:** CPL dark-energy EoS floor (`w_eff(z) >= -1`) | **Tier A** | `w_0 >= -1`, `w_0 + 0.75 w_a >= -1` (`z in [0, 3]`); LambdaCDM `(-1, 0)` on boundary | **2.32-3.47 sigma** tension with DESI DR2+CMB+DESY5 (`Euclid+Roman` reaches ~9.14 sigma at DR2+DESY5 fiducial) | Pure-DE GSL assumes `Delta S_bulk = 0`; requires `>= 3.11e122 nats` loophole, while total FLRW `S_AH` still grows (`w_tot_min = -0.526`) |
| 2 | **Ch 1:** Quantum-diamond strain PSD `S_h(f)` | **Tier B** | `alpha_eff(k_cl=36) = 1.000000` (`+O(1e-70)` at `L=5 m`); peak `sqrt(S_h_pk) = 5.851e-23 Hz^-1/2` (`sqrt(S_L_pk) = 2.925e-22 m/rtHz` at GQuEST) | Holometer `< 0.7`, LIGO `< 3.0` (IR) / `< 0.1` (no-IR), GQuEST reach `0.1-0.6` (`10-30 MHz`) | Requires VZ/BZ transverse `sqrt(l_Pl L)` IR accumulation; local Planck fluctuations (`l_Pl/L ~ 3.2e-36`) are Tier C |
| 3 | **Ch 4a:** BH ringdown echoes & `U_q(sl_2)_k` area gap | **Tier B** | `omega_singlet / kappa_H = 0.47470` (`0.3176` of exact `omega_220 / kappa_H = 1.49469`); `10 M_sun` echo: `dt = 35.86 ms`, `f_echo = 27.89 Hz` | Sits in LIGO/ET (`10-100 M_sun`) and LISA (`1e6 M_sun`, `0.2476 mHz`) bands | Requires nonzero horizon reflectivity `R != 0` despite absorption and suppression of `N_punc ~ 7.03e78` line broadening |
| 4 | **Ch 5b:** Pati-Salam `M_PS` & `SO(10)` proton decay | **Tier B** | 1-loop LR `M_PS = 5.078e13 GeV`; `Bridge B` `M_new = 7.68e17..1.80e18 GeV` (`tau_p >= 3.48e42 yr`) | `> 5.08e7x` above `K_L -> mu e` (`1e6 GeV`); `SO(10)` ~`2e16 GeV` (`1.6e36 yr`) near Hyper-K (`1e35 yr`) | Pure `SU(4)_C` gauge bosons conserve `B` at dim-6 (`tau_p -> inf`); sensitivity relies on `SO(10)` UV embedding |
| 5 | **Ch 3:** CMB primordial tensors (`R^3` & `R^4` EFT) | **Tier C** | Exact tree null `a_3 = 0` (zero `R^3` chirality); `R^4` shift `(H_inf / M_new_min)^6 <= 5.279e-26` | BK18 (`r < 0.036`) implies `H_inf <= 4.704e13 GeV` (`M_new/H_inf >= 1.63e4`); CMB-S4 (`r ~ 1e-3`) gives `<= 1.13e-30` | Inflationary scale sits more than 4 orders of magnitude below `Bridge B` `M_new` |
| 6 | **Ch 4b:** BH static tidal Love numbers (`R^4` dim-8) | **Tier C** | `k_2^{Love}(R^4) <= 1.043e-228` at `10 M_sun` (`a_3 = 0` kills `R^3`) | LIGO/ET tidal precision `~1e-2..1e-4` | Planck-buried across all astrophysical BH masses (`M >= 10 M_sun`) |
| 7 | **Ch 5a:** Photon-graviton `c_{RF^2}` (IXPE / UPC) | **Tier C** | Magnetar `Delta n_{RF^2} <= 1.088e-75` (`2.43e-72` of QED); LHC Pb+Pb UPC amplitude ratio `1.61e-64` | IXPE `4U 0142+61` measures QED (`Delta n_QED = 4.48e-4`); LHC UPC sees SM QED (`78-120 nb`) | Dim-8 Weyl-Maxwell coupling (`|c_{RF^2}| <= 7.973`) suppressed by `(E / M_new)^4` / curvature over `M_new^4` |

Compiled via [compile_falsifiability_scorecard.py](compile_falsifiability_scorecard.py).

---

## Verified SI & Natural-Unit Anchors

All numerical conversions propagate from CODATA 2022 constants inside [common_pillar4.py](common_pillar4.py):

- Standard Planck units: `l_Pl_std = sqrt(hbar G / c^3) = 1.616255e-35 m`, `M_Pl_std = sqrt(hbar c / G) = 1.220890e+19 GeV`.
- Reduced Planck units (`8 pi G`): `l_Pl_red = sqrt(8 pi) l_Pl_std = 8.102701e-35 m`, `M_Pl_red = M_Pl_std / sqrt(8 pi) = 2.435323e+18 GeV`.
- Bridge A cosmological entropy anchor: `Lambda_obs l_Pl_std^2 = 2.888e-122`, giving `k_dS = 3 pi / (Lambda l_Pl^2 gamma_inf) = 1.190741e+123` and `S_dS = 3 pi / (Lambda l_Pl^2) = 3.263427e+122 nats`.
- Bridge B SM species-scale anchor (`coupled_photon_graviton_sdp.py` convention `k_2 = 8 pi G M_new^2 = (M_new / M_Pl_red)^2`): `M_new in [7.68e17, 1.80e18] GeV`, corresponding to `k_2 in [0.0994, 0.546] <= k_2_max = 0.678418`, and `|c_{RF^2}| <= 7.9732` (`k = 1e4` ceiling) or `<= 3.3257` (`k = 0.01` ceiling).
- Wave 8/9 Wall 1 & [Wave 10 Pillar 1](../wave10_pillar1_6pt_multispin_uniqueness/report.md) bootstrap anchor: exact tree-level `R^3` annihilation `a_3 = 0.0` (`Pure_EH`, `TypeII_VS`, and `Heterotic_KLT` pass all six 5-pt/6-pt/CEMZ gates; `g_0 <= 2.404114`), with Pillar 1 closing the Wave 9 `S_{2,4}` (`0.377079`), `H_2^(2) (gamma=2)` (`1.883052`), and true `H_3^(2) (gamma=3)` (`11.187509` at `4x4`) slices to `[0, 0]` under fixed-`G` multi-spin `n <= 5` unitarity.

---

## Channel 1 (Tier B): Quantum-Diamond Interferometry & Moonshot 3 Clock Variance

Script: [channel1_interferometry_gquest.py](channel1_interferometry_gquest.py) -> [channel1_results.json](channel1_results.json).

### 1.1 Exact Fixed-`k_cl` Clock Contribution vs. Verlinde-Zurek Baseline

Moonshot 3 dresses each holographic causal-diamond factor with a smooth-Gamma Type `II_1` observer clock, `p_k(q) ~ q^k exp(-beta q)` (`q >= 0`), carrying exact analytic moments `<K_cl> = k_cl + 1`, `Var(K_cl) = k_cl + 1`, and relative clock width `sigma_K / <K_cl> = (k_cl + 1)^(-1/2)` (verified on a `dq = 0.002` midpoint quadrature lattice to `max abs_err_var = 3.33e-7` and `max abs_err_entropy = 1.67e-7` at `k_cl = 0`, and `<= 2.84e-14` for `k_cl in {4, 16, 28, 36}`). Combining gravitational modular fluctuations (`<Delta K_grav^2> = alpha_VZ S_BH`) with clock fluctuations defines:

```text
alpha_eff(k_cl) = (alpha_VZ S_BH + Var(K_cl)) / (S_BH + c_log ln(A / l_Pl^2) + Delta S_clock(k_cl))
```

This reveals a sharp two-regime separation:

1. **Microscopic finite cavities (`A_* = 400 l_Pl^2`, `S_BH = 100 nats`):** Adding a `k_cl = 36` clock increases the numerator (`Var(K_cl) = 37`) and lowers `S_uni` via `Delta S_clock = -33.785 nats` to `57.228 nats`, shifting `alpha_eff` from `1.0` (`alpha_VZ`) to `2.3939` (`+139%` total, or `1.3700` additive numerator-only shift).
2. **Macroscopic interferometers (`L = 5 m`, `S_diam = 3.0066e+71 nats`):** For any fixed smooth clock exponent `k_cl = O(1)` (such as Wave 7's `k_cl = 28` or `36`), `Var(K_cl) / S_diam ~ 1.2e-70`, leaving `alpha_eff(36) = 1.000000000000` indistinguishable from `alpha_VZ = 1`. Conversely, scaling `k_cl ~ S_diam` to sustain an `O(1)` boost at `L = 5 m` would violate the `O(1)` Goldilocks clock ceiling identified in Moonshot 3.

### 1.2 SI Strain PSD Mapping (Holometer, LIGO O3/O4, GQuEST)

Adopting the GQuEST/Banks-Zurek reduced-Planck convention `l_Pl_red = sqrt(8 pi) l_Pl_std = 8.102701e-35 m`, the causal-diamond RMS length fluctuation `<delta L^2> = alpha_eff l_Pl_red L / (4 pi)` maps identically through the peak Pixellon PSD `S_h_pk = alpha_eff l_Pl_red / (8 pi^2 c)` and effective bandwidth `Delta f_eff = 2 pi c / L` (satisfying `S_h_pk Delta f_eff = <delta L^2> / L^2` to `<= 3.34e-52` dimensionless strain-squared precision, i.e., `<= 8.4e-51 m^2` at `L = 5 m`):

| Detector | `L` (m) | Band / Rep. `f` | `f_pk = c/(2 pi L)` | `sqrt(S_h_pk)` (`Hz^-1/2`) | `sqrt(S_L_pk)` (`m/rtHz`) | RMS `delta L/L` | Limit `alpha` (IR / no-IR) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Fermilab Holometer | `40` | `1.0-13.0 MHz` (`3 MHz`) | `1.193 MHz` | `5.851e-23` | `2.340e-21` | `4.015e-19` | `< 0.7` / `< 0.6` |
| LIGO O3/O4 | `4000` | `50-500 Hz` (`100 Hz`) | `11.93 kHz` | `5.851e-23` | `2.340e-19` | `4.015e-20` | `< 3.0` / `< 0.1` |
| Caltech/Fermilab GQuEST | `5` | `10-30 MHz` (`17.6 MHz`) | `9.543 MHz` | `5.851e-23` | `2.925e-22` | `1.136e-18` | `0.1-0.6` / `< 0.1` reach |

**Tier B classification rationale:** GQuEST directly probes the `alpha_eff = 1` line at `10-30 MHz`, but only if VZ/BZ longitudinal/transverse shockwave accumulation across `N_IR ~ L / l_Pl ~ 10^35` modes physically produces `delta L ~ sqrt(l_Pl L)`. Unenhanced local fluctuations (`l_Pl_std / L = 3.23e-36` at `L = 5 m`) sit in Tier C.

![Channel 1 clock variance and interferometer reach](figures/fig1_channel1_interferometry_alpha_psd.png)

---

## Channel 2 (Tier A): Non-Phantom Dark Energy vs. DESI DR1/DR2 & Bulk Entropy

Script: [channel2_dark_energy_nonphantom.py](channel2_dark_energy_nonphantom.py) -> [channel2_results.json](channel2_results.json).

Combining [Bridge A](../toe_bridges/bridgeA_ds_p2_p4/report.md)'s exact de Sitter entropy `S_dS = 3 pi / (Lambda G hbar)` with [Wave 7](../wave7_smooth_ceiling_covariance/report.md)'s smooth covariance GSL bound (verified to `GSL_err = 6.7e-4` at `C^inf, k_cl = 28`) implies that for an isolated dark-energy horizon (`Delta S_bulk = 0`), non-decreasing horizon entropy requires `dS_dS/dt >= 0 <=> dLambda/dt <= 0 <=> w_eff(z) >= -1`. Under the affine CPL parameterization `w(a) = w_0 + w_a (1 - a)`:

- **All `a in [0, 1]`:** non-phantom iff `w_0 >= -1` AND `w_0 + w_a >= -1` (proven formally in Lean 4 as `cpl_non_phantom_endpoint_conditions`).
- **Observed window `z in [0, 3]` (`a in [1/4, 1]`):** non-phantom iff `w_0 >= -1` AND `w_0 + 0.75 w_a >= -1` (`cpl_z0_to_3_non_phantom_conditions`).

Standard LambdaCDM `(-1, 0)` sits cleanly on the boundary vertex (`Delta S_bulk = 0`). In contrast, published DESI DR1 and DR2 BAO+CMB+SNe fits favor late-time thawing (`w_0 > -1`) crossed with a phantom branch (`w(z) < -1`) above `z_c = 0.30-0.44`:

| Dataset | `w_0 +- sigma` | `w_a +- sigma` | `w(z=3)` | Crossing `z_c` | Tension (`rho=0` / `rho=-0.88`) | Min `Delta S_bulk` (`nats`) | Total FLRW `w_tot_min` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| DESI DR1 + CMB + Pantheon+ | `-0.827 +- 0.063` | `-0.75 +- 0.27` | `-1.389` | `0.300` | `1.84` / `2.60 sigma` | `3.59e+122` | `-0.568` (`S_AH` grows) |
| DESI DR1 + CMB + DESY5 | `-0.727 +- 0.067` | `-1.05 +- 0.29` | `-1.514` | `0.351` | `2.26` / `3.18 sigma` | `4.88e+122` | `-0.526` (`S_AH` grows) |
| DESI DR1 + CMB + Union3 | `-0.650 +- 0.100` | `-1.27 +- 0.37` | `-1.603` | `0.380` | `2.04` / `3.08 sigma` | `5.82e+122` | `-0.509` (`S_AH` grows) |
| DESI DR2 + CMB + Pantheon+ | `-0.838 +- 0.055` | `-0.62 +- 0.205` | `-1.303` | `0.354` | `1.86` / `2.79 sigma` | `2.39e+122` | `-0.574` (`S_AH` grows) |
| DESI DR2 + CMB + DESY5 | `-0.752 +- 0.057` | `-0.86 +- 0.215` | `-1.397` | `0.405` | `2.32` / `3.47 sigma` | `3.11e+122` | `-0.526` (`S_AH` grows) |
| DESI DR2 + CMB + Union3 | `-0.667 +- 0.088` | `-1.09 +- 0.29` | `-1.485` | `0.440` | `2.06` / `3.31 sigma` | `3.79e+122` | `-0.500` (`S_AH` grows) |

**Quantitative loophole & FLRW caveat:** Note two physically distinct reconciliations if DESI DR2+DESY5 persists at Stage IV (where `Euclid + Roman + CMB` reaches `~9.14 sigma` rejection of `w_0 + 0.75 w_a >= -1` around the DR2+DESY5 fiducial):
1. Compensating an isolated dark-energy horizon drop from `z = 0.405` to `0` requires external bulk entropy production `Delta S_bulk >= 3.11e122 nats`, exceeding observed cosmic SMBH entropy (`~3e104 nats`) by `1.04e18x`.
2. In the **full two-component FLRW apparent horizon** (`S_AH = pi c^2 / (G hbar H^2)`), dark matter (`Omega_m0 = 0.315`) dominates above `z ~ 0.3`, keeping total `w_tot(z) >= -0.526 > -1` across `z in [0, 3]` so total `S_AH` still increases by `2.157e122 nats` even when dark energy alone appears phantom. Falsification of the isolated non-phantom ceiling therefore tests whether the Type `II_1` horizon tracks the dark-energy vacuum alone or the full FLRW apparent horizon.

![Channel 2 non-phantom GSL constraint in CPL plane](figures/fig2_channel2_cpl_desi_and_bulk_budget.png)

---

## Channels 3, 4 & 5: CMB Tensors, BH Ringdown / Love Numbers, & Particle EFTs

Script: [channel345_gw_cmb_sm_bounds.py](channel345_gw_cmb_sm_bounds.py) -> [channel345_results.json](channel345_results.json).

### 3.1 Channel 3 (Tier C): CMB B-Modes, Primordial GW Chirality & `R^4` Suppression

Using the slow-roll identity `H_inf = pi M_Pl_red sqrt(r A_s / 2)` (`A_s = 2.10e-9`) against [Bridge B](../toe_bridges/bridgeB_sm_gravity_bootstrap/report.md)'s SM species scale (`M_new in [7.68e17, 1.80e18] GeV`) and [Wave 9 Wall 1](../wave9_wall1_6pt_and_highlevel_bootstrap/report.md) (`a_3 = 0`):

- **BICEP/Keck BK18 (`r < 0.036`, 95% CL):** `H_inf <= 4.704e13 GeV` (`V^{1/4} <= 1.409e16 GeV`), leaving `M_new_min / H_inf >= 1.633e4`.
- **CMB-S4 / LiteBIRD target (`r = 1e-3`):** `H_inf = 7.840e12 GeV` (`V^{1/4} = 5.751e15 GeV`), leaving `M_new_min / H_inf = 9.796e4`.
- **Exact null parity prediction:** Wall 1 and [Wave 10 Pillar 1](../wave10_pillar1_6pt_multispin_uniqueness/report.md) kill all tested `a_3 != 0` tree-level `R^3` theories via CEMZ causality plus 5-pt/6-pt positivity (`a_3 = 0` identically across all 3 completions `Pure_EH`, `TypeII_VS`, `Heterotic_KLT`, with Pillar 1 closing the Wave 9 open slices to `[0, 0]` under fixed-`G`), predicting **zero tree-level `R^3` primordial tensor chirality (`TB`, `EB` parity violation)**.
- **Surviving `R^4` dim-8 correction:** Scales as `(H_inf / M_new_min)^6 <= 5.279e-26` at BK18 (`1.269e-25` when weighted by `g_0 = 2.404` Virasoro-Shapiro), and `1.131e-30` at CMB-S4. Strictly **Tier C** unobservable.

### 3.2 Channel 4 (Tier B / Tier C): BH Ringdown Echoes, Discrete Area Transitions & Tidal Love

First we audit the `kappa_H` vs. `R_s^-1` factor-of-2 convention cleanly. For Schwarzschild `R_s = 2 G M / c^2`, exact surface gravity is `kappa_H = c^4 / (4 G M) = c / (2 R_s)`, so Leaver's fundamental QNM `M omega_220 = 0.37367168` satisfies `omega_220 / kappa_H = 4 M omega_220 = 1.49469`, while `R_s omega_220 = 2 M omega_220 = omega_220 / (2 kappa_H) = 0.74734`. Using Paper II's `U_q(sl_2)_k` area spectrum `gamma_inf = 0.27406686`:

- Minimal `SU(2)`-singlet pair (`2 * a_{1/2}`): `omega_min / kappa_H = gamma_inf sqrt(3) = 0.47470`, which is `0.31759` of exact `omega_220 / kappa_H` (`0.63518` under the `R_s^-1 = 2 kappa_H` normalization).
- Single `j = 1/2` puncture: `0.23735 kappa_H` (`0.15880` of `omega_220 / kappa_H`).
- Minimal integer `j = 1` puncture: `omega_j1 / kappa_H = gamma_inf sqrt(2) = 0.38759` (`0.25931` of `omega_220 / kappa_H`, or `0.51862` of `2 M omega_220`).

| BH Mass (`M_sun`) | `R_s` (m) | Echo `dt_echo` (`delta = l_Pl_std`) | Echo `f_echo` (Hz) | `f_qnm,220` (Hz) | `f_min,singlet` (Hz) | `N_punc` upper bound | Wall 1 `k_2^{Love}(R^4)` max |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `10` | `2.953e+4` | `35.86 ms` | `27.89 Hz` | `1207.4 Hz` | `383.5 Hz` | `7.03e+78` | `1.043e-228` |
| `30` | `8.860e+4` | `108.9 ms` | `9.185 Hz` | `402.5 Hz` | `127.8 Hz` | `6.33e+79` | `1.430e-231` |
| `100` | `2.953e+5` | `367.6 ms` | `2.720 Hz` | `120.7 Hz` | `38.35 Hz` | `7.03e+80` | `1.043e-234` |
| `10^4` | `2.953e+7` | `38.58 s` | `25.92 mHz` | `1.207 Hz` | `0.3835 Hz` | `7.03e+84` | `1.043e-246` |
| `10^6` | `2.953e+9` | `4039.4 s` | `0.2476 mHz` | `12.07 mHz` | `3.835 mHz` | `7.03e+88` | `1.043e-258` |
| `10^7` | `2.953e+10` | `41301.5 s` | `24.21 uHz` | `1.207 mHz` | `0.3835 mHz` | `7.03e+90` | `1.043e-264` |

Replacing `delta_wall = l_Pl_std` by `Bridge B`'s `1 / M_new_min` (`2.569e-34 m`) shortens `dt_echo` only logarithmically (`34.77 ms` / `28.76 Hz` at `10 M_sun`). While `f_echo` and `f_min` fall squarely inside LIGO/ET and LISA bands (**Tier B**), observability remains unproven unless quantum reflectivity `R != 0` survives classical horizon absorption and `N_punc ~ 7e78` combinatorial thermal broadening does not smear lines into the GR continuum. Static Love-number `R^4` shifts (`<= 1.043e-228` at `10 M_sun`) are strictly **Tier C**.

### 3.3 Channel 5: Photon-Graviton EFT (`Tier C`) & Pati-Salam Unification (`Tier B`)

- **IXPE Magnetar Vacuum Birefringence (`Tier C`):** Using magnetar `4U 0142+61` (`B = 1.3e14 G`, `M = 1.4 M_sun`, `R = 10 km`, surface Weyl curvature `C ~ G M / (c^2 R^3) = R_s / (2 R^3) = 2.067e-9 m^-2`, QED birefringence `Delta n_QED = 4.477e-4`), Bridge B's bound `|c_{RF^2}| <= 7.9732` at `M_new_min = 7.68e17 GeV` yields `Delta n_{RF^2} <= 1.088e-75`, i.e., `2.430e-72` of QED.
- **LHC / FCC Pb+Pb UPC Light-by-Light (`Tier C`):** At `sqrt(s_gg) = 100 GeV` (`LHC`), the dim-8 contact amplitude shift relative to QED (`~ alpha^2`) is `1.610e-64` (`2.59e-128` pure EFT cross-section ratio); at `500 GeV` (`FCC-hh`), `4.026e-63`.
- **Pati-Salam `M_PS` & Proton Decay (`Tier B`):** One-loop left-right `U(4)_PS x U(2)_L x U(2)_R` threshold matching from EW `alpha_1^-1(M_Z) = 59.020, alpha_2^-1 = 29.585, alpha_3^-1 = 8.475` (`sin^2 theta_W(M_Z) = 0.23122`) yields `M_PS = 5.078e13 GeV` (with matching residual `7.11e-15`), `5.08e7x` above the `K_L -> mu e` bound (`1e6 GeV`). (For convention comparison, [Wave 10 Pillar 2](../wave10_pillar2_unified_master_action/report.md) uses `sin^2 theta_W(M_Z) = 0.23129` and `alpha_1^-1 = alpha_2^-1`, giving non-SUSY SM `1.018e13 GeV` and MSSM 2 TeV `7.884e15 GeV`.) Pure `SU(4)_C` gauge bosons inside `U(4)_PS` conserve `B` at dim-6 (`tau_p -> inf`); embedding into `SO(10)` near `~1e16 GeV` (`alpha_2 = alpha_3` at `9.71e16 GeV`) sits near Hyper-K's `1e35 yr` reach (`2e16 GeV -> 1.6e36 yr`), whereas Bridge B's `M_new >= 7.68e17 GeV` predicts `tau_p >= 3.48e42 yr`.

![Channels 3-5 ringdown bands and global Tier A/B/C falsifiability map](figures/fig3_channels345_tier_landscape_and_echoes.png)

---

## Formal Verification & Audit Trail

1. **Lean 4.36.0 (`Init`-only):** `ELAN_OFFLINE=1 /Users/ricfulop/.elan/bin/lean wave10_pillar4_falsifiability_theorems.lean` exits `0` with `0 sorry`, `0` warnings, and clean standard axioms (`[propext, Classical.choice, Quot.sound]` or fewer) across all 9 public theorems:
   - `vz_modular_variance_strain_scaling`
   - `non_phantom_dark_energy_from_gsl`
   - `phantom_requires_positive_bulk_entropy`
   - `cpl_non_phantom_endpoint_conditions`
   - `cpl_z0_to_3_non_phantom_conditions`
   - `sqrt3_and_sqrt2_rational_brackets`
   - `area_gap_qnm_frequency_ratio_bound`
   - `planck_suppression_honesty_bound`
   - `channel3_bk18_r4_tier_c_witness`
2. **Test Suite:** `ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v test_wave10_pillar4.py` passes `7/7` tests (`0` warnings, `0` skipped), checking unit identities, lattice quadrature convergence, CPL bounds, DESI tensions, FLRW `S_AH` positivity, scorecard sorting, `allow_nan=False`, Lean 4 offline compilation, Arial-only PDF typography via `/opt/homebrew/bin/pdffonts`, relative links in `report.md`, and zero disallowed tokens.
3. **Typography & Visual Inspection:** Every PDF under [figures/](figures/) embeds strictly `ArialMT` and `Arial-BoldMT`, and every 300-dpi PNG was directly inspected with zero overlapping labels or clipped bounds.
