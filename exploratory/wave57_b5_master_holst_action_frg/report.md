# Wave 57 Track 2 (`W57-B5-MASTER-HOLST-ACTION-FRG`): Single 4D Palatini-Holst + `C1a-N1` Action, Coupled 1-Loop FRG Flow, Observational Bounds, and Pure-`Init` Lean `4.36.0` Verification

## Executive Verdict

- **Frozen Task-0 Gate Verdict:** **`MASTER_HOLST_PARTIALLY_BRIDGED`**
- **Baseline Commit:** `8c06633efdd9e9850d80b80a9e7e0f14db56069e` (`origin/main`, PR #139)
- **Task-0 Immutable Freeze Commit:** `b504d2be54ed9dad2941eadb923b902649b0a69a` (6 frozen paths: `design_gate.json`, `verdict.py`, `tests/test_gate.py` in lane and byte-identical mirror, unchanged through `HEAD`)
- **Compute Receipt:** Local single-machine CPU only (`$0` paid spend, `0` Spark launches, `0` cloud GPU launches, `0` GigaLean VBM writes)

### Why the Verdict Is `MASTER_HOLST_PARTIALLY_BRIDGED`

Testing whether the perturbative species scale `R3` (`Lambda_sp(411)`) and the discrete `SU(2)_k` horizon corner regulator `R4` (Barbero-Immirzi parameter `gamma`) descend coherently from one single 4D Palatini-Holst + `C1a-N1` pure-Dirac action yields a sharp split between an **exact kinematic/tree-level bridge** (that passes every algebraic, observational, and scale-separation test) and a **scheme-dependent 1-loop FRG UV closure**:

1. **What succeeds cleanly (blocking `MASTER_HOLST_OBSTRUCTED`):**
   - **M1 Exact Corner-to-Bulk Bridge:** One Lorentzian 4D Palatini-Holst action coupled to the exact `C1a-N1` matter spectrum (`W = 411`, `g*_UV = 186`, `Str(M^0) = -129`) yields both the 2D isolated-horizon `SU(2)_k` Chern-Simons level `k(A) = A / (4 pi gamma ell_P^2)` (`R4`) with spin-`1/2` area gap `a_{1/2}(gamma, k) = 8 pi gamma ell_P^2 sqrt([1/2]_q [3/2]_q)` and the exact axial-torsion four-fermion contact term `L_{4psi}` (all 9 SymPy symbolic identities verified to exact algebraic zero).
   - **M2 Non-Minimal Fixed Point Restoration & `R1..R4` Separation:** Canonical `C1a-N1` non-minimal scalar-curvature couplings (`xi_H = 1.0`, `xi_S = 34.3`, `sum xi_i = 38.3`) shift the 1-loop Newton beta coefficient from `B_tot = +5.0` (minimal) to `B_tot = -224.8` (antiscreening), restoring a perturbative UV fixed point in both Litim (`g_* = 0.1776, lambda_* = -0.4658`) and exponential (`g_* = 0.1096, lambda_* = -1.3849`) regulators. Running `(G(k), gamma(k))` remains flat to `< 1.1e-4` up to `Lambda_sp(411) = 3.989e16 GeV`, preserving the strict `R3` (`+1`) vs `R4` (`-2`) scale-slope separation (`r4_slope_running in [-1.999993, -1.999781]`).
   - **M3 Observational Consistency:** Minimal axial torsion lies at `Lambda_AA = 3.771e16 TeV` (`gamma_0(SU(2))`) and `4.314e16 TeV` (`gamma_0(U(1))`), `~10^15 x` above published LHC `40 TeV` limits, with Einstein-Cartan floor `9.969e15 TeV` across all `gamma in [1e-4, 1e4]`. For `GW150914`, `GW190521`, and `GW250114`, the extensive puncture scaling lifts the radius-independent corner mode to `f_c = 5.871e41 Hz` (`> 2e39 x f_220`), leaving a `~10^78` margin for natural UV holonomy stiffness `gamma_{eta,1} = 1`.
2. **What prevents `MASTER_HOLST_R3_R4_BRIDGE_VERIFIED`:**
   - **Minimal `C1a-N1` Threshold Destabilization:** At `xi = 0`, adding the `C1a-N1` vectorlike Dirac fermions eliminates the 1-loop Wetterich UV fixed point at `M_D = 2.30e8 GeV` (`B_mat = +21 > 20`) and drives `B_tot > 0` (screening) at `M_Q = 2.76e9 GeV` in both Litim and exponential cutoffs.
   - **Holst `beta_gamma` Scheme Sign Flip & Absence of a Robust Finite UV `gamma_*`:** Pure Holst FRG flows send `gamma_* -> 0` or `+-inf` with opposite signs of `beta_gamma` across truncations (`+1` in Daum-Reuter `1012.4280`, `-1` in Harst-Reuter `1410.7003`). The Harst-Reuter basis-`B_1` finite root (`gamma_* = 0.004466` at `lambda_* = +0.5733`) vanishes in bases `B_2..B_4` and vanishes identically for all `lambda <= 0`, where `C1a-N1` (`Str(M^0) = -129`) drives `lambda_*`.
   - **IR `gamma_0` Not Fixed by UV Dynamics:** In the Lorentzian Benedetti-Speziale (`1104.4028`) fermionic truncation, the finite root `gamma_* = sqrt(5/23) = 0.4663` has `theta_gamma = -28/11 < 0` (IR-attractive / UV-repulsive), sending canonical `gamma_0 = 0.2375 / 0.2741` to `0` in the UV rather than fixing IR `gamma_0` as a UV prediction.

---

## Pillar M1: Single 4D Palatini-Holst + `C1a-N1` Action & Exact Corner-to-Bulk Bridge

### Action and `C1a-N1` Pure-Dirac Field Content

The single Lorentzian 4D master action combines the Palatini-Holst gravity sector, the `C1a-N1` gauge/scalar/Dirac matter action (with non-minimal scalar couplings `xi_i R phi_i^2` and optional Holst-Dirac torsion coupling `alpha_H`), and the 2D isolated-horizon boundary Chern-Simons symplectic term:

```text
S[e, omega, A, phi, psi] =
  (1 / (16 pi G_N)) int d^4x e e_I^mu e_J^nu P^{IJ}_{KL}(gamma) F_{mu nu}^{KL}(omega)
  - int d^4x e [ (1/2) sum_i xi_i R(e) phi_i^2 + V(phi) + (1/4) F_{mu nu}^a F^{a mu nu} ]
  + int d^4x e sum_{f=1}^{42} (i/2) [ bar{psi}_f gamma^I e_I^mu (1 - i alpha_H gamma_5) D_mu(omega) psi_f - h.c. ]
  + S_CS^{(2D)}[A_H; k(A) = A / (4 pi gamma ell_P^2)]
```

where `P^{IJ}_{KL}(gamma) = (1/2)(delta^I_K delta^J_L - delta^I_L delta^J_K) - (1/(2 gamma)) epsilon^{IJ}_{KL}`.

| Invariant | Exact Value | Formula / Cross-Check (`toe_parameter_card.json`) |
|---|---|---|
| Real scalars `N_S` | `15` | `4 (H) + 1 (S) + 4 (Phi_1) + 4 (Phi_2) + 2 (P)` |
| Weyl fermions `N_W` | `84` | `45 (SM) + 3 (nu_R) + 12 (2 VL D) + 24 (2 VL Q)` |
| Pure-Dirac fermions `N_D` | `42` | `N_W / 2 = 42` (`24` SM48 + `6` VL `D` + `12` VL `Q`) |
| Vector gauge bosons `N_V` | `12` | `SU(3)_C x SU(2)_L x U(1)_Y` |
| Bosonic / Fermionic dof `(B, F)` | `(39, 168)` | `B = N_S + 2 N_V`, `F = 4 N_D` |
| Species weight `W` (`SM48_W`) | `411` (`292`) | `W = N_S + 6 N_D + 12 N_V = 15 + 252 + 144` |
| Relativistic dof `g*_UV` | `186.0` | `B + (7/8) F = 39 + 147` |
| Supertrace `Str(M^0)` | `-129` | `B - F = 39 - 168` |
| Non-minimal scalar coupling `sum xi_i` | `38.3` | `4 * xi_H (1.0) + 1 * xi_S (34.3)` |

### Exact SymPy Symbolic Identities (`pillar_m1_action.py`, all 9/9 exact zero)

1. **6D Lorentzian Bivector Holst Determinant:** `det P(gamma) = (gamma^2 + 1)^3 / gamma^6`, with `star^2 = -I_6` and rank-3 chiral projection at the self-dual Ashtekar poles `gamma = +-i`.
2. **2D Isolated-Horizon `SU(2)_k` Chern-Simons Level (`R4`):** `k(A) = A / (4 pi gamma ell_P^2) = G_N E_max^2 / (gamma hbar)` (Brown-York identity).
3. **`U_q(sl_2)_k` Spin-`1/2` Area Gap:** `a_{1/2}(gamma, k) = 8 pi gamma ell_P^2 sqrt([1/2]_q [3/2]_q) -> 4 sqrt(3) pi gamma ell_P^2` as `k -> inf`, with finite-`k` expansion `[1/2]_q [3/2]_q = 3/4 - (pi^2/16) u^2 - (pi^4/96) u^4 + O(u^6)` (`u = 1/(k+2)`).
4. **Exact Algebraic Torsion Elimination:** Solving the coupled algebraic equations for vector torsion `T_mu` and axial torsion `S_mu` yields:
   - `T_mu = 6 pi G_N gamma (-alpha_H gamma - 1) / (gamma^2 + 1) J_{5 mu}`,
   - `S_mu = 24 pi G_N gamma (gamma - alpha_H) / (gamma^2 + 1) J_{5 mu}`,
   - `L_{4psi} = -(3 pi G_N / 2) * (gamma^2 / (gamma^2 + 1)) * (1 - 2 alpha_H / gamma - alpha_H^2) * J_5^mu J_{5 mu}`,
   - Torsion Hessian determinant `det H = -(gamma^2 + 1) / (2304 pi^2 G_N^2 gamma^2)` (invertible for all real `gamma != 0`).
5. **Minimal Limit (`alpha_H = 0`):** `L_{4psi} = -(3 pi G_N / 2) * (gamma^2 / (gamma^2 + 1)) * J_5^2`, strictly bounded in `[0, 1)` and strictly increasing in `gamma^2` (`d/d(gamma^2) = 1/(gamma^2 + 1)^2 > 0`).
6. **Einstein-Cartan Limit (`gamma -> inf`, `alpha_H = 0`):** `L_{4psi} -> -(3 pi G_N / 2) J_5^2`.
7. **Self-Dual Ashtekar Poles (`gamma = +-i`):** Simple poles with exact residues `Res_{+i} = +i/2`, `Res_{-i} = -i/2`, and vanishing torsion Hessian determinant.
8. **Mercuri / Nieh-Yan Cancellation (`alpha_H = -1/gamma`):** Exact cancellation of all `gamma` dependence, recovering `L_{4psi} = -(3 pi G_N / 2) J_5^2` identically.
9. **Radius-Independent Corner Mode (`Omega_c^2`):** Under extensive puncture scaling `N_punc = A_* / a_bar = 4 pi R_*^2 / a_bar`, `Omega_c^2 = pi gamma_0^2 gamma_J gamma_{eta,1} / a_bar` satisfies `d(Omega_c^2)/dR_* = 0` identically.

| Canonical Barbero-Immirzi Root | `gamma_0` | `a_{1/2} / ell_P^2` | `a_bar_thermal / ell_P^2` | Minimal Prefactor `gamma_0^2/(gamma_0^2+1)` |
|---|---|---|---|---|
| `U(1)` Isolated Horizon | `0.237532958` | `5.17005` | `7.85542` | `0.0534085` |
| `SU(2)` Isolated Horizon | `0.274066858` | `5.96523` | `10.05838` | `0.0698649` |

---

## Pillar M2: Coupled 1-Loop FRG Flow of `(g(k), lambda(k), gamma(k))`

### Ten-Scheme FRG Fixed-Point and Scheme-Sensitivity Matrix

| Scheme | Cutoff | Matter Regime | `B_tot(UV)` | UV FP? | `g_*` | `lambda_*` | `gamma_*` Class | `gamma_*` | `sgn(beta_gamma)` at `gamma_0` |
|---|---|---|---|---|---|---|---|---|---|
| `pure_gravity_litim_control` | Litim | Pure gravity | `-46.00` | Yes | `0.7745` | `+0.0467` | `zero_and_infinity` | `null` | `-1` |
| `pure_gravity_exp_control` | Exponential | Pure gravity | `-46.00` | Yes | `0.4429` | `+0.1446` | `zero_and_infinity` | `null` | `-1` |
| `sm48_litim_type_ii` | Litim | `SM48` | `-42.00` | Yes | `1.8909` | `-2.8021` | `zero_and_infinity` | `null` | `-1` |
| `c1a_n1_litim_minimal` | Litim | `C1a-N1 (xi=0)` | `+5.00` | **No** | `null` | `null` | `destabilized_none` | `null` | `0` |
| `c1a_n1_exp_minimal` | Exponential | `C1a-N1 (xi=0)` | `+5.00` | **No** | `null` | `null` | `destabilized_none` | `null` | `0` |
| `c1a_n1_litim_nonminimal` | Litim | `C1a-N1 (xi_H=1, xi_S=34.3)` | `-224.80` | Yes | `0.1776` | `-0.4658` | `zero_and_infinity` | `null` | `-1` |
| `c1a_n1_exp_nonminimal` | Exponential | `C1a-N1 (xi_H=1, xi_S=34.3)` | `-224.80` | Yes | `0.1096` | `-1.3849` | `zero_and_infinity` | `null` | `-1` |
| `holst_daum_reuter_pure` | Proper-time | Pure Holst (`1012.4280`) | `-11.42` | Yes | `3.3000` | `-4.1800` | `zero_and_infinity` | `null` | **`+1`** |
| `holst_harst_reuter_b1_pure` | Sharp WH | Pure Holst `B_1` (`1410.7003`) | `-3.38` | Yes | `1.5251` | `+0.5733` | `basis_dependent_finite` | `0.004466` | **`-1`** |
| `holst_benedetti_speziale_fermion` | Proper-time | Lor. Fermion (`1104.4028`) | `-33.00` | Yes | `1.1424` | `0.0000` | `finite_ir_attractive_uv_repulsive` | `0.466252` | **`-1`** |

### `C1a-N1` Threshold Staircase (`M_Z -> Lambda_sp(411)`)

| Threshold | Scale (GeV) | `(N_S, N_D, N_V)` | `B_tot` Minimal | Minimal FP? | `B_tot` Non-Minimal | Non-Minimal `(g_*, lambda_*)` |
|---|---|---|---|---|---|---|
| `M_Z` | `9.119e1` | `(0, 24, 12)` | `-46.0` | Yes (`g_*=1.540`) | `-46.0` | `(1.540, -2.397)` |
| `M_S` | `1.000e8` | `(5, 24, 12)` | `-41.0` | Yes (`g_*=2.007`) | `-270.8` | `(0.143, -0.193)` |
| `M_Phi1` | `2.000e8` | `(9, 24, 12)` | `-37.0` | Yes (`g_*=2.677`) | `-266.8` | `(0.145, -0.184)` |
| `M_D` | `2.302e8` | `(9, 30, 12)` | `-25.0` | **No** (`B_mat=21>20`) | `-254.8` | `(0.153, -0.270)` |
| `M_Phi2` | `8.000e8` | `(13, 30, 12)` | `-21.0` | **No** | `-250.8` | `(0.156, -0.262)` |
| `M_Q` | `2.763e9` | `(13, 42, 12)` | **`+3.0`** | **No** (screening) | `-226.8` | `(0.176, -0.469)` |
| `M_PQ_radial` .. `Lambda_sp` | `8.504e10` .. `3.989e16` | `(15, 42, 12)` | **`+5.0`** | **No** (screening) | `-224.8` | `(0.178, -0.466)` |

### Coupled Trajectories `(G(k)/G_N, lambda(k), gamma(k))` (`M_Z -> 10 M_P`) and `R1..R4` Separation

| Trajectory | `G/G_N` at `Lambda_sp` | `gamma/gamma_0` at `Lambda_sp` | Running `R4` Slope at `Lambda_sp` | Endpoint (`k_max`) | UV Behavior |
|---|---|---|---|---|---|
| `minimal_litim_hr` | `1.000001` | `0.999995` | `-1.999993` | `1.445e19 GeV` | Screening blowup (`g=22.19, lambda=-60`) |
| `nonminimal_litim_hr` | `0.999936` | `0.999995` | `-1.999863` | `2.435e19 GeV` (`10 M_P`) | Smooth UV FP approach, `gamma -> 0^+` (`0.2133`) |
| `nonminimal_exp_hr` | `0.999895` | `0.999995` | `-1.999781` | `2.435e19 GeV` (`10 M_P`) | Smooth UV FP approach, `gamma -> 0^+` (`0.2323`) |
| `nonminimal_litim_dr` | `0.999936` | `1.000003` | `-1.999879` | `2.435e19 GeV` (`10 M_P`) | Smooth UV FP approach, `gamma -> +inf` (`0.3225`) |
| `nonminimal_litim_bs` | `0.999936` | `0.999990` | `-1.999853` | `1.759e19 GeV` | Smooth `(g, lambda)`, `gamma -> 0` (`8.3e-7`) |

All four NCQG regulators remain strictly separated without conflation: `R1` (`[M]=0`, slope `0`), `R2` (`[M]=0`, slope `0`), `R3` (`Lambda_sp(411) = 3.989027e16 GeV`, `[M]=1`, slope `+1`), and `R4` (`A_min = 1.177178e6 ell_P^2`, `[M]=0`, slope `-2`).

![Exact axial-torsion bridge and C1a-N1 threshold staircase](figures/01_holst_torsion_and_frg_flow.png)

---

## Pillar M3: LHC Axial-Torsion Limits and Empirical LVK Ringdown Corner-Stiffness Bounds

### LHC Axial-Torsion Contact Limits (`gamma in [1e-4, 1e4]`)

In the standard Eichten-Lane-Peskin (`4 pi / Lambda_AA^2`) convention with `M_P = 2.43536e15 TeV`, the minimal axial-torsion scale is `Lambda_AA(gamma) = sqrt(16 pi / 3) * M_P * sqrt((gamma^2 + 1) / gamma^2)`:

| Regime | `Lambda_AA^ELP` (TeV) | Direct EFT `Lambda_torsion` (TeV) | Ratio to LHC `40 TeV` | Status |
|---|---|---|---|---|
| Minimal, `gamma = 1e-4` | `9.969e19` | `5.624e19` | `2.49e18 x` | Safe |
| Minimal, `gamma_0(U(1)) = 0.2375` | `4.314e16` | `2.434e16` | `1.08e15 x` | Safe |
| Minimal, `gamma_0(SU(2)) = 0.2741` | `3.771e16` | `2.128e16` | `9.43e14 x` | Safe |
| Minimal Einstein-Cartan floor (`gamma -> inf`) | `9.969e15` | `5.624e15` | `2.49e14 x` | Safe |
| Excluded non-minimal (`gamma_0(SU(2))`, fixed `M_P`) | `<= 40.0` | `<= 22.57` | `<= 1.0` | Excluded for `|alpha_H| >= 9.43e14` |
| Excluded strong-gravity (`alpha_H = 0`, `gamma_0(SU(2))`) | `<= 40.0` | `<= 22.57` | `<= 1.0` | Excluded for `M_eff <= 2.58 TeV` (`9.77 TeV` at `gamma -> inf`) |

![Scheme-dependent gamma(k) running and LHC axial-torsion contact limits](figures/02_r3_r4_running_and_lhc_bounds.png)

### Empirical LVK Ringdown Corner-Stiffness Bounds (`GW150914`, `GW190521`, `GW250114`)

From the archived empirical horizon data in `exploratory/ncqg_experimental_data_figures/data/06_horizons_and_page_invariants.json` and the exact radius-independent collective corner frequency `Omega_c^2 = pi gamma_0^2 gamma_J gamma_{eta,1} / a_bar` (`gamma_0 = gamma_0(SU(2))`, `gamma_J = 1`, `a_bar = a_{1/2}` -> `f_c(gamma_{eta,1} = 1) = 5.8715e41 Hz`):

| Event | `M_src (Msun)` | `chi` | `A_H (ell_P^2)` | `f_220^src (Hz)` | `tau_220^src (ms)` | Kerr Dev. Bound | `Omega_c / w_220` (`gamma_{eta,1}=1`) | `gamma_{eta,1}` Min (Band) | `gamma_{eta,1}` Min (`kappa_map=1`) | Non-Ext. Control `f_c (Hz)` |
|---|---|---|---|---|---|---|---|---|---|---|
| `GW150914` | `62.00` | `0.6700` | `1.405e81` | `272.40` | `3.701` | `10%` | `2.155e39` | `2.152e-79` | `2.152e-78` | `38.26` (`0.140 f_220`) |
| `GW190521` | `142.00` | `0.7200` | `7.165e81` | `123.73` | `8.690` | `20%` | `4.745e39` | `4.441e-80` | `2.220e-79` | `16.94` (`0.137 f_220`) |
| `GW250114` | `62.87` | `0.6787` | `1.438e81` | `270.43` | `3.767` | `5%` (`30%` `221`) | `2.171e39` | `2.121e-79` | `4.243e-78` (`6.761e-79` `221`) | `37.82` (`0.140 f_220`) |

**Explicit Scope Separation (No Overstated Waveform Claim):** The Kerr ringdown baseline consistency is evaluated independently of any horizon-to-strain transfer model. Translating the collective corner frequency `Omega_c` into a detector-frame QNM shift requires an unmodeled boundary-to-strain transfer coupling `kappa_map` (`|delta f / f| ~ kappa_map (omega_220 / Omega_c)^2`); accordingly, bounds scale linearly with `kappa_map` (`gamma_{eta,1} >= kappa_map * gamma_{eta,1,min}^{unit}`) and remain `~10^-78` (`~10^78 x` below natural UV stiffness `gamma_{eta,1} = 1`) even across `kappa_map in [10^-4, 10^4]`. By contrast, the non-extensive control (`gamma_eta^{eff} = 1`, dropping the `N_punc` factor) lands directly in the LIGO sensitivity band at `16.9-38.3 Hz`.

![LVK ringdown scale separation and per-puncture holonomy stiffness bounds](figures/03_lvk_ringdown_corner_stiffness.png)

---

## Pillar M4: Pure-`Init` Lean `4.36.0` Proofs, Read-Only GigaLean Pins, and Figures

### Lean `4.36.0` Zero-Axiom Certificate (`lean/Wave57B5MasterHolst.lean`)

- **Compiler & Hygiene:** Lean `4.36.0` (`-j1 -DwarningAsError=true`), `0` imports, `0` `sorry`/`admit`, `0` `decide`/`native_decide`, `0` warnings.
- **Theorem & Axiom Count:** **`28` substantive universally quantified parametric public theorems** (`+ 12` private algebraic helpers = `40` declarations), with **strictly empty `#print axioms` (`0` axioms on all `40/40` declarations; not even `propext`, `Quot.sound`, or `Classical.choice`)**.
- **Live Mutation Testing:** **`28/28` (`100%`) live semantic statement mutations killed** (`lean_check.py --check`, source SHA-256 `35dd6453368802a71b18b25af0f2a62e8746fb9d65a0b5769f7b962d253903bc`).
- **Four Formalized Theorem Families:**
  1. Axial-torsion prefactor `gamma^2 / (gamma^2 + 1) in [0, 1)`, strict monotonicity in `gamma^2`, Einstein-Cartan gap antitone bound, Mercuri/Nieh-Yan exact cancellation, and Lorentzian Holst bivector positivity (`8` theorems).
  2. Extensive puncture cancellation, `R_*`-invariance of `Omega_c^2`, stiffness monotonicity, non-extensive suppression by `N_punc`, Brown-York CS-level identity, and LVK stiffness-floor monotonicity (`6` theorems).
  3. `R3` (`+1`) vs `R4` (`-2`) opposite-sign slope separation, inverse-square horizon area antitone bound, sub-species area-floor inequality, Weyl-Dirac species weight equivalence, and running `(G, gamma)` order preservation (`6` theorems).
  4. Coupled Holst FRG algebraic fixed-point identities: antiscreening necessity, minimal matter destabilization beyond pure gravity, non-minimal scalar restoration, `gamma_* = 0` fixed point, Daum-Reuter dual-chart identity, Benedetti-Speziale Lorentzian sign flips below/above `sqrt(5/23)`, and `gamma -> -gamma` reflection antisymmetry (`8` theorems).

### Read-Only GigaLean Pins (`0` VBM Writes)

Verified via HTTPS GET `https://api.gigalean.org/api/v1/decls` (`results/gigalean_pins.json`):

| # | Repository | Path | Pinned `head_sha` | Decls | `sorry` | Axioms |
|---|---|---|---|---|---|---|
| 1 | `ricfulop/fuzzy-null-cone-gravity` | `exploratory/unified_cavity_ii1/unified_cavity_ii1.lean` | `8ae4e25ce59094b0a9005e48bd44e8be02d71f3c` | `52` | `0` | `0` |
| 2 | `ricfulop/fuzzy-null-cone-gravity` | `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean` | `8ae4e25ce59094b0a9005e48bd44e8be02d71f3c` | `21` | `0` | `0` |
| 3 | `leanprover-community/physlib` | `Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean` | `75b21373e4186e9ba004fcd09d7dc6b23001565c` | `27` | `0` | `0` |
| 4 | `leanprover-community/mathlib4` | `Mathlib/Algebra/Order/Ring/Defs.lean` | `c023b122913af98d2d33f8f20ace221de3b6688b` | `10` | `0` | `0` |

Total: **`4` pins, `110` declarations, `0` sorry, `0` axioms, `0` VBM writes**.

### Publication Vector Figures (`figures.py --check`)

All `3` figures (`01_holst_torsion_and_frg_flow`, `02_r3_r4_running_and_lhc_bounds`, `03_lvk_ringdown_corner_stiffness`) are generated in PDF + 300-dpi PNG (`3060 x 1230 px`) + SVG, verified `100%` Arial-only (`ArialMT`, `Arial-BoldMT`, embedded `yes` via `pdffonts`), zero raster XObjects (`pdfimages -list` empty, no `<image` in SVG), and visually inspected at 300 dpi.

---

## Honest Scope Limits

1. The 1-loop FRG analysis uses single-metric/background Einstein-Hilbert + Holst truncations (`Daum-Reuter`, `Harst-Reuter`, `Benedetti-Speziale`, and `Dona-Eichhorn-Percacci` matter contributions) with piecewise mass thresholds; full fluctuation-field vertex flows, higher-curvature `R^2`/`C^2` operators, and dynamical torsion propagators are outside 1-loop scope.
2. The `C1a-N1` minimal vs non-minimal split demonstrates that UV asymptotic safety in this truncation relies on non-minimal scalar-curvature couplings (`xi_S = 34.3`) rather than minimal matter alone, and does not uniquely predict `gamma_0 = 0.2375` or `0.2741` from UV dynamics.
3. The LVK ringdown stiffness bounds assume Kerr baseline agreement and explicitly parameterize the unmodeled horizon-to-strain transfer coupling `kappa_map`; no calibrated beyond-Kerr gravitational-wave waveform model is claimed.

---

## Offline Deterministic Replay

From either `exploratory/wave57_b5_master_holst_action_frg/` or `artifacts/wave57-b5-master-holst-action-frg-2026-12-10/`:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
python3 -B reproduce.py --check
```
