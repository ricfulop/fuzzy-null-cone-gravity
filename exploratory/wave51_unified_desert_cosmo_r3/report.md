# Wave 51 Track 6 (`W51-UNIFIED-DESERT-COSMO-R3`): Unified `C1a-N1` Pure Dirac Closure (Audit-Hardened)

**Verdict:** `UNIFIED_DESERT_COSMO_R3_FULL_CLOSURE` (frozen Task-0 reducer `verdict.py`, `pillars = {R1: true, R2: true, R3: true, R4: true}`, `box_pass_counts = {2: 125/125, 3: 343/343}`, `degenerate_rQD1_pass_count = 18/27`).  
**Canonical Model:** `C1a-N1` pure Dirac (`parameter_sha256 = 94a18a53fb797666f019946368f054018c15d13a8da0993264714a90ca9d27a9`).  
**Anchored Baseline:** `origin/main` at `dc01401730df8130537312b62368bbb422ce360e` (post-PR #93).  
**Task-0 Freeze Commit:** `71e3d38ad948dd22555c64ec833b4c29a184fe52` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` byte-unchanged through final `HEAD`).

---

## 1. Executive Summary & Resolution of All 5 `W51-XUNIFIED-DESERT-COSMO-R2` Findings

Wave 51 Track 6 resolves every scientific, formal, and tamper-hardening finding identified by the cross-family adversarial audit `W51-XUNIFIED-DESERT-COSMO-R2` on the canonical `C1a-N1` pure Dirac model (`W = 411`, `g*_UV = 186.0`, `Str(M^0) = -129`, `PQ_A` with `N_DW = 1`, `E/N = 2/3`, `f_a = 1.9016e11 GeV`, `m_a = 30.06 microeV`, `r_QD = 4.0`, `M_S = 1.0e7 GeV`, `M_Phi1 = 4.0e10 GeV`, `M_Phi2 = 1.6e11 GeV`):

| Audit Finding (`W51-XUNIFIED-DESERT-COSMO-R2`) | Resolution in Track 6 (`R3`) | Verified Result |
|---|---|---|
| **1. Incomplete 5-field copositivity & `r_QD=1` framing** | Archived all 5 diagonal quartics + all 10 portal/angular lower bounds across the entire `M_Z -> M_P` trajectory on every Spark box point (`copositivity.py`), certified via Sylvester + Gershgorin minors in `verdict.py` + 2,500-point `S^14` Monte Carlo. Reframed `r_QD = 1.0` accurately. | `125/125` (`+/-2 sigma`) & `343/343` (`+/-3 sigma`) pass; `min_gershgorin_ratio = 0.9999999425`, `min_sylvester_minor = 5.293e-12 > 0`; `r_QD=1` control `18/27` pass (central `1.11816e16 GeV`), `9/27` fail (`8.3758e15 GeV`). |
| **2. Thermal blocking of vacuum `S -> HH` (`2 m_H/M_S >> 1`) & overwritten inflation cutoff** | Replaced zero-T vacuum width with coupled finite-T `(rho_S, rho_R)` ODE (`reheating.py`) incorporating exact `m_H(T)` blocking, instant preheating (`q_H = 158.1`), finite-T Breit-Wigner Landau damping, bulk viscosity, `2 <-> 2` scattering, and `M_S in [1e7, 1e9]` GeV stability scan. Fixed `pivot["s_star"]` lookup (`cosmology.py`). | On-shell `S -> HH` strictly `0` (`2 m_H(T_reh)/M_S = 1.292e5`); seed-independent Landau-damping attractor `T_reh = 1.6213e12 GeV` (`open_rate/H = 3.524`, `T_reh/M_Phi1 = 40.53`); `mu_instab(3 sigma) = 3.310e8 GeV` rules out `M_S >= 5e8 GeV`; distinct `Lambda_uni_vac = 7.100e16 GeV` vs `Lambda_uni_bg = 1.270e20 GeV`. |
| **3. Dual CP-phase fitting, missing `Phi_2` in `g*_s`, & 3-gen `Delta N_eff`** | Enforced ONE single canonical CP phase `sin delta` for BOTH equilibrium and empty `Phi_1`, scored against Planck `(6.12 +/- 0.04)e-10`; computed exact ideal massive-gas `g*_s(T_reh)` including `Phi_1` and `Phi_2`; verified `Phi_1` gauge relaxation `/ H`; solved both 1-gen and 3-gen `Delta N_eff`. | Single `sin delta = 0.236520` gives `eta_B(eq) = 6.120008e-10` & `eta_B(empty) = 6.119992e-10` (`0.00021 sigma`); `g*_s(T_reh) = 180.742` (`180.027` at `1.48e11 GeV`); `Gamma_rel/H = 163.8`; `Delta N_eff = 0.02193` (1-gen), `0.04305` (3-gen dist.), `0.06965` (3-gen full FD) `<< 0.17`; `m_{beta beta} = 0`. |
| **4. Charm/top mismatch in `c_hpsi`, factor-of-2 crossing convention, & missing sub-`M_S` rung** | Set direct `Phi_{1,2} -> t_R = 0.0` (charm `q_{L2}-u^c_{R2}` probe recorded separately); derived exact `I_sum = 2 c_avg` crossing-average convention for `c_R2F2` & `c_hpsi` and scored live gate under BOTH `1x` and `2x`; added live `sub_S` rung (`0.5 M_S = 5.0e6 GeV`) integrating out `S` directly in `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py`. | `36/36 ADMISSIBLE` (`9` rungs x `2` baselines x `2` units, `min_coupled_margin = 277.97`, `sub_S` margin `1.084e9`, unit diff `0.0`); `2x` unaveraged also `36/36 ADMISSIBLE`; `8/8` negative controls exact; `10/10` exact `Q[i]` Ward/amplitude checks; zero-`null` Schema v2 card. |
| **5. Tamper weaknesses in `verdict.py`** | Hardened frozen Task-0 `verdict.py` to recompute parameter, coverage, and `Phi_1` SHA-256 digests, bind `spark_manifest["files"]` cryptographically to embedded grids/controls, verify all 10 Ward checks, reject non-copositive 5-field matrices, reject unblocked vacuum `T_reh`, and reject flavor/dual-phase mismatches. | `tests/test_gate.py` (`21/21` pass) proves live rejection of all 7 required tamper classes plus schema/boundary failures. |

---

## 2. Pillar-by-Pillar Quantitative Results

### 2.1 Pillar R1-R3: Complete 67-State 2-Loop Flow & Full 5-Field All-Scale Copositivity

- **Engine & 8-Phase Dense Oracle Audit:** Complete 67-state consistent 2-loop Luo-Wang-Xiao (`hep-ph/0211440v3`) coupled tensor engine (`tensor_rge.py`) across all 8 required sectors (`gauge`, `SM_Yukawas`, `PQ_Yukawa`, `rotated_VL_Yukawas`, `Phi_Yukawas`, `H_S_PQ_quartics`, `Phi_quartics`, `odd_relevant`), matching color-explicit `mv_oracle.py` across all 8 threshold phases (`SM` through `FULL_UV`) to `max_err = 1.243e-14`.
- **Shared-`D_1` Portal & UOLEA Matching:** Fermion-determinant portal at `M_PQ_radial = 8.5042e10 GeV` gives `beta_{lambda_HPQ} = -1.206520e-20`, matching `-12 y_PQ^2 y_D1^2 / (16 pi^2)` to `< 1e-15`. UOLEA 1-loop threshold matching at `M_S = 1.0e7 GeV` yields `delta_lambda_H_tree = +0.050000`, `delta_lambda_H_1loop = +1.0289e-4`, `delta_mH2_1loop = +6.3125e10 GeV^2`, `delta_mS2_1loop = -2.5330e11 GeV^2`, `delta_tS_1loop = -9.4989e15 GeV^3`.
- **DGX Spark Execution (`spark-0808`, `$0` spend):**
  - Experiment ID: `4a14690d-695e-4b6d-9c95-7ad89f30f965`, Run ID: `81f88da0-bf1f-4c83-9740-a93dae5bcd6b`.
  - Slim snapshot commit: `16320f535f29f11ceb598d4ac866538eac6f9c2e` off `compute/spark-slim-base-2026-12-06` (`64,738` bytes gzipped `<< 2.5 MB`).
  - Guardrails: `workers = 3`, `OPENBLAS_NUM_THREADS=2`, `OMP_NUM_THREADS=2`, `MemAvailable = 122,585,596 KiB` (`116.9 GiB`), peak sampled tree RSS `382,500 KiB` (`373.5 MiB` `<< 2500 MB`), wall time `793.1 s`, `$0` metered spend.
  - Harvested lossless SHA-256 verified payloads: `spark_boxes.json` (`611,984` bytes, 49 chunks, SHA-256 `0dadd4a4647939023d270dd4c3706453af4c9238c512a1df399a23669de1df18`) and `spark_controls.json` (`43,376` bytes, 4 chunks, SHA-256 `7e538b43e956c4f0133066933b083dd96db32fdf9530bf9e9151b7851e43cbc8`).
- **Box Sweeps & 5-Field All-Scale Copositivity:**
  - `+/-2 sigma` box (`125/125` pass): `M_U in [1.4850e16, 2.1721e16] GeV`, `min_diagonals_5 = {H: 0.017321, S: 5.0e-7, PQ: 0.10, Phi1: 0.05, Phi2: 0.05}`, `min_gershgorin_ratio = 0.9999999551`, `min_sylvester_minor = 5.919e-12`, `max_resid = 1.28e-13`.
  - `+/-3 sigma` box (`343/343` pass): `M_U in [1.3468e16, 2.3825e16] GeV`, `min_diagonals_5 = {H: 0.014301, S: 5.0e-7, PQ: 0.10, Phi1: 0.05, Phi2: 0.05}`, worst negative portals `H_PQ = -3.126e-9`, `PQ_Phi1 = -2.986e-9`, `PQ_Phi2 = -2.885e-9`, `S_PQ = -2.355e-13` (all gauge-generated portals `>= 0`), `min_gershgorin_ratio = 0.9999999425`, `min_sylvester_minor = 5.293e-12 > 0`, `min_copositivity_margin = 5.000e-7 > 0`.
  - Degenerate `r_QD = 1.0` control cube (`27` points): **18/27** points (including central `M_U = 1.11816e16 GeV`) clear the fixed `1.11e16 GeV` proton floor, while **9/27** points fail down to `8.3758e15 GeV`. Mass splitting `r_QD = 4.0` elevates the full `+/-3 sigma` box cleanly above the proton floor (`343/343`).
- **Rotated VL Decay & 5x5 FCNC SVD:** Continuous `+2 sigma m_t` stability bracket gives `y_max = 0.259679` (`margin_lo = +6.32e-7`, `margin_hi = -6.32e-7`), while canonical `y_mix = 1e-7` yields `tau_max = 5.44e-18 s << 0.1 s` and `fcnc_ratio = 4.08e-25 << 1`.

![Complete 2-loop unification boxes, 5-field copositivity trajectory, and Higgs stability](figures/input_boxes_copositivity.png)

### 2.2 Pillar R2-R3: Self-Consistent Finite-Temperature Reheating, `M_S` Scan & Inflation Cutoffs

- **Resolution of Thermal Blocking (`hep-ph/0307241`; `1208.3399`; `1305.0267`):**
  - At reheating, the thermal Higgs mass is `m_H(T_reh) = 6.462e11 GeV` (`m_H,gauge = 4.445e11 GeV`), giving `2 m_H(T_reh) / M_S = 1.292e5 >> 1`. Consequently, the zero-temperature vacuum `S -> HH` width (`T_reh,vac = 1.475e11 GeV`) is kinematically forbidden and strictly set to `Gamma_{1->2}(T_reh) = 0.0`.
  - Solving the coupled `(rho_S, rho_R)` finite-temperature ODE in the quartic oscillating condensate regime (`w_S = 0.3301`, `omega_S = 0.8472 sqrt(lambda_S) S_0`) with non-adiabatic zero-crossing Higgs preheating (`q_H = lambda_HS / (4 lambda_S) = 158.1`, seeding `T_max = 4.590e13 GeV`), finite-T Breit-Wigner Landau damping (`Im Pi_S^{LD}` via Higgs thermal width `gamma_H(T_reh) = 3.194e10 GeV` with crossing-time suppression), large-field bulk viscosity, and `2 <-> 2` scattering converges to a **seed-independent attractor**:
    - **`T_reh = 1.6213e12 GeV`** (`N_eq = 5.521` e-folds after `M_P / xi_S`, `S_0(T_reh) = 2.389e14 GeV`, `omega_S(T_reh) = 1.436e11 GeV`, `Gamma_LD = 2.392e7 GeV`, `H(T_reh) = 6.796e6 GeV`, `open_rate / H = 3.524`, `seed diff 1e-12 vs 1e-18 = 8.16e-9`).
  - **Honest Regime Comparison:** Perturbative coherent-only (without preheating seed): `T_reh = 2.717e10 GeV`; fully incoherent/fragmented control (broken-phase Landau damping without high-occupation condensate): `T_reh = 6.106e7 GeV`; delayed on-shell `1 -> 2` unblocking alone: `T_unblock = 1.255e7 GeV`. Thus sustaining `T_reh > M_Phi1 = 4.0e10 GeV` relies physically on high-occupation oscillating-condensate Landau damping surviving self-fragmentation (`f_S ~ pi^2/(2 lambda_S) ~ 10^7 >> 1`), which remains an explicit lattice-verification target.
- **`M_S` Viability Scan (`10^7 .. 10^9 GeV`):** Exact 2-loop SM running at the `+/-3 sigma` corner `(3, -3, -3)` crosses `lambda_H = 0` at `mu_instab = 3.3101e8 GeV`. Thus raising `M_S` to `5e8` (`lambda_H = -0.00136`) or `1e9 GeV` (`-0.00352`) breaks `+/-3 sigma` Higgs stability, while even at `M_S = 3e8 GeV` delayed `1 -> 2` unblocking reaches only `3.76e8 GeV << M_Phi1`. Keeping canonical `M_S = 1.0e7 GeV` maximizes stability (`0.01430`), wall-collapse safety (`T_ann / T_dom = 16,145.4`, `T_ann = 1.052e8 GeV`, `T_dom = 6.517e3 GeV`, `PTA ratio = 2.19e-36`), and LHC mixing suppression (`|sin theta_HS| = 7.79e-6`).
- **2-Loop Inflation Cutoffs & Double PQ Restoration:** Fixing `pivot["s_star"] = 1.48615 M_P` restores distinct vacuum and background-field expressions: `Lambda_uni_vac = M_P / xi_S = 7.10017e16 GeV > max(Lambda_sp_Cinf, Lambda_sp_W48, M_U)` and `Lambda_uni_bg = 1.26973e20 GeV` (formal background-field estimate exceeding `M_P`, not an operational QG cutoff above `M_P`). Exact covariant two-field Mukhanov-Sasaki evolution at `N_* = 55` yields `n_s = 0.964895`, `r = 3.567e-3`, `A_s = 2.0945e-9`, `beta_iso = 3.015e-29`, `H_*/(2 pi) = 2.3536e12 GeV = 12.38 f_a`, and `T_reh / f_a = 8.53` (BOTH Gibbons-Hawking and thermal PQ restoration hold), with `Omega_a h^2 = 0.11999` (`m_a = 30.06 microeV`).

### 2.3 Pillar R3-R3: Single Canonical CP Phase, Massive `g*_s(T_reh)` & 1- vs 3-Generation `Delta N_eff`

- **Massive-Gas Entropy & Gauge Thermalization:** At `T_reh = 1.6213e12 GeV` (`z_reheat = M_Phi1 / T_reh = 0.02467`, `T_reh / M_Phi1 = 40.53`), the exact ideal massive-gas bath including `Phi_1` and `Phi_2` gives `g*_rho = 180.744` and `g*_s = 180.742` (evaluating to `180.027` at R2's `1.48e11 GeV` reference). Gauge scatterings rapidly thermalize both doublets: `Gamma_gauge_per_particle / H = 40.94`, `Phi_1` linearized pair relaxation `/ H = 163.8` at `T_reh` (`1844.8` at `T = M_Phi1`), and `Phi_2` relaxation `/ H = 153.6` at `T_reh`.
- **Single-Phase Planck Scoring:** Fixing ONE single canonical CP phase **`sin delta = 0.236520`** across both initial conditions (full inverse-decay + `2 <-> 2` `L <-> nu_R` washout, `Radau` vs `LSODA` agreement `<= 9.01e-9`) yields:
  - Equilibrium `Phi_1`: `eta_B = 6.120008e-10` (Radau) / `6.120008e-10` (LSODA)
  - Empty `Phi_1`: `eta_B = 6.119992e-10` (Radau) / `6.119992e-10` (LSODA)
  - Relative Eq vs Empty spread: `2.72e-6`; maximum deviation from Planck `(6.12 +/- 0.04)e-10`: **`0.00021 sigma`**.
- **1- vs 3-Generation `Delta N_eff` & Exact `Z_3^lep`:**
  - 1 active `nu_R` flavor: **`Delta N_eff = 0.02193`**
  - 3 generations (distributed Boltzmann): **`Delta N_eff = 0.04305`**
  - 3 generations (full Fermi-Dirac upper bound `3 (10.75 / g*_s)^{4/3}`): **`Delta N_eff = 0.06965`** — all well below the `0.17` Planck+BAO `95% CL` limit.
  - Exact `Z_3^lep` forbids Majorana operators (`2 q_L mod 3 = 2 != 0`), fixing `m_{beta beta} = 0`.

![Finite-T reheating, M_S stability scan, single-phase leptogenesis, and inflation](figures/reheating_cosmology_leptogenesis.png)

### 2.4 Pillar R4-R3: Flavor-Exact 7-Channel 1-Loop EFT, Crossing Average & Live Sub-`M_S` Rung

| Channel | Unit | Rational 1-Loop Formula (Crossing-Avg `1x`) | Total `1x` Shift | Unaveraged `2x` Shift | Dominant Field |
|---|---|---|---|---|---|
| `g_2` | `GeV^-4` | `+2/45` (c-scalar), `+11/45` (Dirac) `N_c Q^4 alpha^2 / m^4` | `+1.0052e-41` | `+1.0052e-41` | `D` |
| `f_2` | `GeV^-4` | `+1/30` (c-scalar), `-1/15` (Dirac) `N_c Q^4 alpha^2 / m^4` | `-2.7415e-42` | `-2.7415e-42` | `D` |
| `beta` | `GeV^-2` | `-1/720` (c-scalar), `+1/360` (Dirac) `N_c Q^2 alpha / (pi m^2)` | `+1.7677e-23` | `+1.7677e-23` | `D` |
| `g_3` | `GeV^-4` | `n_dof_signed / (40320 pi^2 m^2 M_P^2)` (grav `R^3`, SUSY `+2-2=0`) | `+4.2061e-57` | `+4.2061e-57` | `S` |
| `c_R2F2` | `GeV^-8` | `+1/50400` (c-scalar), `+11/100800` (Dirac) `N_c Q^2 alpha / (pi m^6 M_P^2)` | `+6.4977e-97` | `+1.2995e-96` | `D` |
| `c_4psi` | `GeV^-4` | `+1/210` (c-scalar), `+2/35` (Dirac) `N_c Q^2 Q_t^2 alpha^2 / m^4` | `+8.9795e-42` | `+8.9795e-42` | `D` |
| `c_hpsi` | `GeV^-8` | `+1/3200` (heavy `S`), `+13/38400` (heavy VL); **`Phi_{1,2} -> t_R = 0`** | `+6.2968e-95` | `+1.2594e-94` | `S` |

- **Flavor Consistency:** Because `tensor_rge.py` assigns `Phi_{1,2}` quark Yukawas to 2nd-generation charm (`q_{L2}-u^c_{R2}`), direct `Phi_1 -> t_R` and `Phi_2 -> t_R` vertices are identically `0.0` on the external top-quark `c_hpsi` probe (the 2nd-generation charm-probe companion shift is archived separately under `companion_diagnostics`).
- **Crossing-Average Factor-of-2 Derivation:** Calibrated to scalar QED `g_2 = 2/45`, the summed `s+u` forward cut moment `I_sum = (1/pi) int ds (Im M_s + Im M_u)/s^5` equals exactly `2 c_avg` (`1/25200` vs `1/50400` and `11/50400` vs `11/100800` for `c_R2F2`; `1/1600` vs `1/3200` and `13/19200` vs `13/38400` for `c_hpsi`). Live AMD-01 scoring passes under **BOTH** `1x` (`min_coupled_margin = 277.97`) and `2x` (`min_coupled_margin = 277.97`, `max_margin_diff = 0.0`).
- **Live Sub-`M_S` Rung & Negative Controls:** Scored directly through `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py` (`BOUNDS_SHA256 = eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`) across all **9 rungs** (`sub_S` at `5.0e6 GeV` through `MU`) x 2 baselines (`W49-CINF`, `W47-mech_b_r2`) x 2 unit conventions (`dimensionless_M`, `physical_GeV`). At `sub_S`, `S` is integrated out (`g_3_hat = +2.629e-30`, `c_hpsi_hat = +5.835e-18`, `coupled_margin = 1.084e9`, `single_channel_margin = 108.13`). All **36/36** evaluations are `ADMISSIBLE` (`unit diff = 0.0`), all **8/8** negative controls return exact expected verdicts, all **10/10** exact `Q[i]` Ward/amplitude identities pass, `c_hh = c_R2 = 0.0`, and `results/toe_parameter_card.json` has **zero `null` fields**.

![Flavor-exact 7-channel 1-loop EFT shifts at sub_S and live AMD-01 margins across 9 rungs](figures/eft_matching_r3.png)

---

## 3. Formal Verification, Falsifiable Predictions & Explicit Scope Discipline

- **Pure-`Init` Lean `4.36.0` Certificate (`lean/UnifiedR3.lean`):** **29 theorems**, `0` external imports, `0` incomplete proofs, `0` warnings, standard Lean axioms only (`Classical.choice`, `Quot.sound`, `propext`), and **29/29 (`100%`)** live semantic mutations killed (`results/lean_audit.json`), covering 5-field Sylvester/Gershgorin copositivity, thermal blocking kinematics, `M_S` `3 sigma` Higgs stability ceiling, single-phase Planck consistency, massive `g*_s`, 1- and 3-gen `Delta N_eff`, `Z_3^lep`, flavor-exact `Phi_{1,2} -> t_R = 0`, crossing-average ratios, `sub_S` rung cardinality, and fail-closed gate soundness.
- **Falsifiable Predictions (`results/toe_parameter_card.json`):**
  - Axion haloscope target: `m_a = 30.06 microeV`, `g_{a gamma gamma} = 7.655e-15 GeV^-1` (`E/N = 2/3`).
  - Neutrinoless double beta decay: exact `m_{beta beta} = 0` (`Z_3^lep` pure Dirac).
  - CMB B-modes & dark radiation: `r = 3.57e-3`, `n_s = 0.9649`, `beta_iso = 3.0e-29`, `Delta N_eff = 0.0219` (1-gen) to `0.0696` (3-gen full FD).
  - Proton lifetime proxy: `tau_p ~ 3.21e35 yr` central (`>= 1.01e35 yr` across full `+/-3 sigma` box).
- **Explicit Scope Discipline & Honest Open Limits:**
  - Finite-IR EFT, perturbative 2-loop RGEs, finite-temperature reheating estimates, and FLRW cosmology checks do **not** constitute a proof of full nonperturbative 4D quantum-gravity consistency.
  - Paper I and Paper II employ distinct nonlinear regulators that remain strictly distinct from each other and from any running RG scale `k`.
  - Oscillating-condensate reheating at `T_reh = 1.621e12 GeV` relies on high-occupation field dissipation surviving self-fragmentation; in the fully incoherent fragmented control, `T_reh` drops to `6.11e7 GeV < M_Phi1`. A 3+1D classical-lattice reheating simulation remains an explicit open verification target.
  - AMD-01 dispersive bounds apply inside the certified finite-IR corridor `B <= B_star` (`MPS(3,2)`) and weak-coupling regime `M_eff < 0.5 M_P`.
