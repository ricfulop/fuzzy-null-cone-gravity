# Wave 11 Pillar 1: $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ Orientifold Tadpoles, Moduli Stabilization, and Worldsheet Yukawa Hierarchies

Wave 11 Pillar 1 replaces the unoriented wrapped configuration in Wave 10 Pillar 2 (`Q = (14, -6, 4, 4)`, `25` vector-like Higgs doublet pairs, unstabilized moduli, missing Yukawas) with an exact Type IIA $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ orientifold vacuum coupled to quantized Type IIB GVW fluxes, KKLT non-perturbative stabilization (UV-lifted `USp(2)` gaugino condensates and exotic-free Euclidean D2 instantons), and Cremades–Ibáñez–Marchesano worldsheet instantons. All numeric computations run on local CPU (`$0` GPU, total test suite well under `4 min`) inside [this package](pillar1_common.py), with formal proofs verified in [Lean 4.36.0](wave11_pillar1_orientifold_theorems.lean).

## Scope & Regulator Boundary

Calculations here belong strictly to the Type IIA/IIB toroidal orientifold and supergravity moduli sector. Following repository discipline, we do **not** equate Paper I lattice regulators, Paper II's cavity / $U_q(\mathfrak{sl}_2)_k$ / Type $\mathrm{II}_1$ corner-stiffness construction, or Paper IV's $S$-matrix bootstrap with Type II toroidal worldsheet and flux regulators; only external mass ceilings (`7.68e17 GeV` to `1.99e18 GeV`) from Bridge B and the 6D overlap index cross-check from Bridge D enter as cross-pillar consistency checks.

---

## 1. Exact $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ Orientifold Tadpoles, K-Theory, and Minimal $N_H = 7$ Floor

Using [Module 1a](module1a_orientifold_tadpoles_higgs.py) and its outputs in [Module 1a JSON](module1a_results.json), we formulate exact $\Omega\mathcal{R}$ homology across all four torus-tilt classes $k = (k_1, k_2, k_3) \in \{0,1\}^3$ ($\beta_i = k_i/2$, effective integers $l_a^i = 2^{k_i} m_a^i + k_i n_a^i$, O6 target $8$ in gauge-rank $M$ units):

| Vacuum / Control | Tilt $k$ | RR Residual $(Q_0, Q_{12}, Q_{23}, Q_{31}) - 8$ | Uranga $K \bmod 2$ | Exact $\arctan$ SUSY Err | Chiral $(I_{ab}+I_{ab'}, I_{ac}+I_{ac'})$ | Higgs Pairs $N_H$ | Verdict |
|---|---|---|---|---|---|---|---|
| Wave 10 Unoriented Baseline | `(0,0,0)` | `(+6, -2, -12, -12)` (unoriented `Q=[14,-6,4,4]`) | Unchecked | `0.00 rad` (`(1,-1,-1)` supercharge; unoriented) | `(+3, -3)` | `25` VL pairs (`50` fields) | **Fail (RR)** |
| Neg Control 2 (`U(1)` + `USp`) | `(0,0,0)` | `[0, 0, 0, 0]` | `[1, 1, 1, 1]` | `0.00 rad` | N/A | N/A | **Fail (K-theory)** |
| Neg Control 3 (`U(4)` non-SUSY) | `(0,0,0)` | `[0, 0, 0, 0]` | `[0, 0, 0, 0]` | `Infeasible` | N/A | N/A | **Fail (SUSY)** |
| **`Winner_ClassA_k001_NH7_Clean`** | `(0,0,1)` | **`[0, 0, 0, 0]`** | **`[0, 0, 0, 0]`** | **`0.00e+00 rad`** | **`(+3, -3)`** | **`7` (`(7,0)` chiral)** | **PASS (Global Min)** |

The winning Pati-Salam stack (`U(4)_C x U(2)_L x U(2)_R` + `USp(2)^3` O6-parallel fillers) uses $k = (0, 0, 1)$, calibrated at exact effective aspect ratios $\chi^{\mathrm{eff}} = (3/\sqrt{2}, \sqrt{2}, 3/\sqrt{2}) \approx (2.12132, 1.41421, 2.12132)$ ($\chi_3^{\mathrm{phys}} = 2 \chi_3^{\mathrm{eff}} = 3\sqrt{2}$):

- `a_C`: `U(4)_C`, $M=4$, $(n, l) = ((1,1), (1,0), (1,-1))$, $\kappa_{\mathrm{DBI}} = |Z|_{\chi^{\mathrm{eff}}} = 5.500000$ ($\kappa_{\mathrm{phys}} = \mathrm{Vol}(\Pi_{a_C})/\sqrt{V_6^{\mathrm{cov}}} = 1.541643$).
- `b_L`: `U(2)_L`, $M=2$, $(n, l) = ((1,0), (2,3), (1,-1))$, $\kappa_{\mathrm{DBI}} = |Z|_{\chi^{\mathrm{eff}}} = 11.000000$ ($\kappa_{\mathrm{phys}} = 3.083287$).
- `c_R`: `U(2)_R`, $M=2$, $(n, l) = ((0,1), (1,1), (-3,-1))$, $\kappa_{\mathrm{DBI}} = |Z|_{\chi^{\mathrm{eff}}} = 13.500000$ ($\kappa_{\mathrm{phys}} = 3.784034$).
- Hidden fillers: `O6_1`, `O6_2`, `O6_3`, each `USp(2)` ($M=1$), contributing $[0,2,0,0], [0,0,2,0], [0,0,0,2]$ to cancel the O6 remainder $[0, 2, 2, 2]$.

Chiral intersections within the visible stacks satisfy $I_{ab}=0, I_{ab'}=+3$, $I_{ac}=-2, I_{ac'}=-1$, $I_{aa'}=I_{bb'}=I_{cc'}=0$, verified independently against Bridge D's 6D Ginsparg–Wilson overlap Dirac operator (`3` on `AB`, `-2` and `-1` split on `AC`). Across the 3 visible SM families, hypercharge, mixed $SU(3)^2 Y / SU(2)^2 Y$, cubic $Y^3$, and Witten $SU(2)$ anomalies vanish across `48` Weyl fermions (`12` $SU(2)_L$ doublets). However, computing exact intersections between the visible stacks and the three $O6$-filler `USp(2)` stacks reveals non-zero **visible-filler exotics**:
- `O6_1` (`USp(2)_1`): $I(a_C, O6_1) = 1$, $I(b_L, O6_1) = 0$, $I(c_R, O6_1) = -3$ $\implies$ $1\times(4, 2_1) + 3\times(\bar{2}_R, 2_1)$ ($10$ fundamentals / $N_f = 5$ doublet flavor pairs of `USp(2)_1`).
- `O6_2` (`USp(2)_2`): $I(a_C, O6_2) = 0$, $I(b_L, O6_2) = 3$, $I(c_R, O6_2) = 0$ $\implies$ $3\times(2_L, 2_2)$ ($6$ fundamentals / $N_f = 3$ pairs — s-confinement window).
- `O6_3` (`USp(2)_3`): $I(a_C, O6_3) = -1$, $I(b_L, O6_3) = -2$, $I(c_R, O6_3) = 0$ $\implies$ $1\times(\bar{4}, 2_3) + 2\times(\bar{2}_L, 2_3)$ ($8$ fundamentals / $N_f = 4$ pairs).

In total this adds `10` extra `SU(2)_L` doublets, `6` extra `SU(2)_R` doublets, and `2` each of `4` and `4bar` (with zero net `SU(4)_C` cubic anomaly contribution $+2-2=0$ and even doublet parity), so neither clean 3-gen PS/SM RG running below $M_s$ nor pure $N_f=0$ `USp(2)^3` gaugino condensation (`a_i = \pi`) applies unless these visible-filler exotics acquire UV masses above $\Lambda_{\mathrm{USp}} / M_{\mathrm{PS}}$ (see §2 for the exotic-free Euclidean D2 instanton `a_i = 2\pi` bypass).

### Exhaustive Bounded Search Verdict on Minimal $N_H$

Across the bounded domain `max_n = 4, max_m = 4, max_abs_charge = 24`:
1. **Class A (`U(4)_C x U(2)_L x U(2)_R + USp`):** `0` exact SUSY+RR+K-theory vacua exist for $k=(0,0,0), (0,1,1), (1,1,1)$; **`1,280` exact vacua** exist on $k=(0,0,1)$.
2. **Hard $N_H = 7$ Floor:** Across all `1,280` vacua, **`96` vacua achieve the global minimum `N_H = 7`** (`64` chiral-only `(7,0)` with `7` chiral bidoublets and `32` vector-like-only `(0,7)` with `7` vector-like pairs = `14` bidoublets), reducing Wave 10's `25` vector-like pairs (`50` bidoublet fields) by `3.6x` in pairs (`7.1x` in bidoublet fields). **Zero vacua exist with $N_H \le 6$.** Replacing $U(2)_R \to USp(2)_R$ yields `28` vacua with minimum `N_H = 8`.
3. **Class B (`1` hidden SUSY $U(N_d)$ canceling negative O6 remainder):** `0` exact vacua exist across all four tilt sectors for $N_d \in \{1,2,3,4\}$.

![Orientifold RR Tadpole Cancellation and Minimal Higgs Classification](figures/fig1_orientifold_tadpole_higgs_landscape.png)

---

## 2. Stabilized GVW+KKLT Moduli, RG Unification, 4-Way Closure, and CC Audit

In [Module 1b](module1b_flux_moduli_fourway_closure.py) and [Module 1b JSON](module1b_results.json), we stabilize all `7` complex (`14` real) moduli $(S, U_1, U_2, U_3, T_1, T_2, T_3)$ with Kähler potential $K = -\ln(S+\bar{S}) - \sum_{i=1}^3 \ln(U_i+\bar{U}_i) - \sum_{i=1}^3 \ln(T_i+\bar{T}_i) = -\ln(S+\bar{S}) - \sum_{i=1}^3 \ln(U_i+\bar{U}_i) - 2\ln\mathcal{V}_E - 3\ln 2$ ($\mathcal{V}_E = \sqrt{\tau_1\tau_2\tau_3}$, so $e^K = [128\, s (\prod_i u_i)(\prod_i \tau_i)]^{-1}$) and superpotential $W = W_{\mathrm{GVW}}(S, U_i) + w_{\mathrm{tw}} + \sum_{i=1}^3 A_i e^{-a_i T_i}$ (equating IIA $\chi_i$ with IIB GVW $U_i$ under mirror/T-duality moduli mapping):

- **Quantized Type IIB $(F_3, H_3)$ Fluxes:** Integer fluxes `F3 = [0, -3, 0, 3, 0, -3, 2, 0]` and `H3 = [0, -2, 3, 0, 0, 1, 0, -1]` yield `N_flux = 18 <= 32` (covering $T^6$ O3 tadpole, leaving `14` covering D3 charges), exact flux minimum `|W_flux| = 3.23e-16`, `max|dW_flux| = 3.55e-15` at `g_s = sqrt(2)/3 = 0.471405` and Pillar 1a's exact $\chi_i^{\mathrm{eff}}$, with positive-definite `8x8` flux Hessian (`min_eig = 0.02883`).
- **KKLT Stabilization ($a_i = \pi$ under UV-Lifted `USp(2)^3` vs $a_i = 2\pi$ Euclidean D2 Instantons):**
  - **Primary UV-Lifted `USp(2)` Benchmark (`a_i = \pi, A_i = 1, w_tw = -0.016`):** Assumes the `N_f = 5, 3, 4` visible-filler exotics are lifted in the UV above $\Lambda_{\mathrm{USp}}$. Solves exact 14-variable F-term AdS minimum (`max|DW| = 1.25e-15`, `tau_ads = 2.21687`, `min_eig = 1.427e-7`) and uplifts via $V_{\mathrm{up}} = C_{\mathrm{up}} / \mathcal{V}_E^{4/3}$ (`C_up = 1.3813e-7`) to a de Sitter minimum (`V_dS = 2.764e-18 M_P^4`, `max|grad_y14| = 8.10e-17`, analytic vs finite-difference check `9.88e-16`) with **all `14` real Hessian eigenvalues strictly positive (`min_eig = 1.294e-7`)**, stabilizing $g_s = 0.471405 < 1$, $\tau_i = 2.25659$, $\mathcal{V}_E = 3.38984$, and string-frame dimensionless volume $v_6 = g_s^{3/2} \mathcal{V}_E = 1.09716$.
  - **Robustness Benchmark (`a_i = \pi, w_tw = -0.025`):** Also stabilizes cleanly with larger `|W0|` (`tau_i = 2.09756`, `v6 = 0.98325`, `min_eig_dS = 3.762e-7 > 0`, `M_gap = 6.532e17 GeV < 7.68e17 GeV`).
  - **Exotic-Free Euclidean D2 (`E2`) Instanton Benchmark (`a_i = 2\pi, A_i = 1, w_tw = -3.0e-5`):** Bypasses the `N_f = 5, 3, 4` obstruction on unlifted `USp(2)^3` condensation directly (`max|DW_ads| = 6.79e-16`, `min_eig_dS = 2.628e-12 > 0`, `grad_err = 1.39e-17`), stabilizing $g_s = 0.471405$, $\tau_i = 2.21306$, $\mathcal{V}_E = 3.29222$, $v_6 = 1.06556$, $\alpha_{\mathrm{GUT}}^{\mathrm{W10}} = 0.040218$, and $M_{\mathrm{gap}} = 6.275 \times 10^{17}\,\mathrm{GeV}$ (`81.7%` of `7.68e17 GeV`; `107.21` CC decades). Note visible-filler exotics would still enter perturbative RG running below $M_s$ unless given high-scale masses.
  - **Negative Control (`A_alpha = 0`, evaluated at `w_tw = -0.025`):** Removes the Kähler barrier and exhibits exact $1/\tau^3$ no-scale runaway (`V_F` decreases monotonically from `1.447e-6` to `1.447e-12` over $\tau \in [1, 100]$ with strictly negative radial slopes).

- **4-Way Closure & Bridge B Ceiling:** Using stabilized $(g_s, v_6)$ and $\kappa_{\mathrm{DBI}}(a_C) = 5.500000$ in Wave 10 Pillar 2's identity $16\pi^2 G_N M_s^2 = g_s \alpha_{\mathrm{GUT}} \kappa_{\mathrm{DBI}}$ (`rel_err = 1.37e-16`), we find:
  $$\alpha_{\mathrm{GUT}}^{\mathrm{W10}} = 0.039060 \quad (\alpha_{\mathrm{GUT}}^{-1} = 25.60), \qquad M_s = 3.092 \times 10^{17}\,\mathrm{GeV}, \qquad M_{\mathrm{gap}} = 2 M_s = 6.184 \times 10^{17}\,\mathrm{GeV}.$$
  $M_{\mathrm{gap}}$ sits strictly below every Bridge B SM species bound (`80.5%` of the tightest UV-only bound `7.68e17 GeV`).

### Honest RG Unification, Scaling Conventions, Non-Universal D6 Couplings, and CC Caveats

1. **Higgs Threshold & Visible-Filler Lifting Requirement (`N_H = 7`):** Assuming visible-filler exotics are lifted near $M_s$, keeping all `7` Higgs pairs light down to `2 TeV` drives a Landau pole below `2e16 GeV` (`alpha_2^-1(2e16) = -2.198`). Decoupling `6` of the `7` pairs at an intermediate $\mu$-scale `M_int = 1.088e16 GeV` (2-loop RK45; `5.506e15 GeV` at 1-loop) restores exact 3-way unification (`max spread = 0.0`) at `M_PS = 1.195e16 GeV` (`~20x` below $M_s$, without PS threshold running above $M_{\mathrm{PS}}$) with `alpha_GUT(2-loop RG) = 0.039171`, matching our Wave 10 closure `0.039060` to `0.28%`. Conversely, if any of the `10` extra `SU(2)_L` doublets / `4` `(4,2)+(4bar,2)` exotics remain below $M_{\mathrm{PS}}$, SM/PS perturbative unification is altered.
2. **Wave 10 `1/v_6` Closure vs Literal Type IIA D6 `1/sqrt(v_6)` Scaling:** Wave 10's closure uses D9/IIB-like $1/v_6$ gauge scaling ($2 v_6 \alpha_{\mathrm{GUT}} \kappa_{\mathrm{DBI}} = g_s$, canceling $v_6$ from $G_N M_s^2$). Under literal covering-torus Type IIA D6 3-cycle dimensional reduction ($\mathrm{Vol}(\Pi_{a_C}) = \sqrt{V_6}\,\kappa_{\mathrm{phys}}$ with $\kappa_{\mathrm{phys}} = 1.541643$), $\alpha_{\mathrm{GUT}}^{\mathrm{D6,3cycle}} = g_s / (2 \sqrt{v_6}\,\kappa_{\mathrm{phys}}) = 0.14596$ ($\alpha_{\mathrm{GUT}}^{-1} = 6.85$), retaining $1/\sqrt{v_6}$ in $16\pi^2 G_N M_s^2 = g_s \alpha_{\mathrm{GUT}}^{\mathrm{D6,3cycle}} \kappa_{\mathrm{phys}} / \sqrt{v_6}$ unless $v_6$ is stabilized at larger volume ($\sim 15$).
3. **Non-Universal Tree D6 Gauge Kinetic Ratios:** Because `a_C`, `b_L`, `c_R` wrap distinct 3-cycles, tree-level DBI volumes split as $\kappa_C : \kappa_L : \kappa_R = 5.500 : 11.000 : 13.500$ (`1 : 2.000 : 2.455`), giving $\alpha_1^{-1} / \alpha_3^{-1} = 1.873$ at tree level; matching canonical PS unification relies on open-string threshold corrections at $M_s$.
4. **Cosmological Constant Fine-Tuning:** Before uplift, $|\Lambda_{\mathrm{AdS}}| \ell_{\mathrm{Pl}}^2 = |V_{\mathrm{AdS}}| / (8\pi M_P^4) = 1.100 \times 10^{-9}$ (Primary) or `3.280e-9` (Secondary), leaving **`112.58` decades** (`113.06` decades for `w_tw = -0.025`) of fine-tuning in $C_{\mathrm{up}}$ / $w_{\mathrm{tw}}$ relative to $\Lambda_{\mathrm{obs}} \ell_{\mathrm{Pl}}^2 = 2.888 \times 10^{-122}$.

![Stabilized KKLT Potential, Positive Hessian Spectrum, and Bridge B Species Margin](figures/fig2_flux_moduli_potential_and_closure.png)

---

## 3. CIM Worldsheet Yukawa Textures: Exact Rank-2 Obstruction & Rank-3 Lift

In [Module 1c](module1c_worldsheet_yukawa_textures.py) and [Module 1c JSON](module1c_results.json), we evaluate Cremades–Ibáñez–Marchesano (2003) Jacobi and Siegel theta Yukawa matrices at the dynamically stabilized string-unit torus areas $A_r = \sqrt{g_s \tau_j \tau_k / \tau_i} = 1.031392$:

- **Gate 0 & Negative Controls:** Modular $S$-transformation (Poisson resummation) holds to `3.84e-15`; large-area `A = 10` suppresses off-diagonal overlap to `1.51e-7`; the parallel `(a, b)` sector (`I_ab = [-1, 3, 0]`) yields `0` chiral 4D Yukawa couplings.
- **Exact Factorizable Rank-1 & Rank-2 Obstruction Theorem:** On `Winner_ClassA_k001_NH7_Clean`, left-handed fermions live in `(a, b')` on $T^2_2$ while right-handed generations split as `2` in `(a, c)` on $T^2_3$ plus `1` in `(a, c')`. Because $|I_{b'c}^3| = 1$ and $|I_{ac}^3| = 2$, every `(b', c)` Higgs contributes identical $T^2_3$ theta weights to columns `j = 0, 1`:
  - Single `(b', c)` Higgs VEV produces exact **Rank 1** (`m2/m3 = 0.0, m1/m3 = 0.0`).
  - Arbitrary `(b', c) + (b', c')` Higgs VEVs and Wilson lines $\delta_r$ produce exact **Rank 2** (`m1/m3 <= 1.49e-16` across `50` Monte Carlo draws), strictly preventing a non-zero first-generation mass in any purely factorizable $T^2_1\times T^2_2\times T^2_3$ limit.
- **Non-Factorizable Siegel $T^2_2 \times T^2_3$ Rank-3 Lift:** Introducing a positive-definite genus-2 off-diagonal worldsheet metric coupling $\kappa_{23} \neq 0$ (`kappa23_u = 0.08`, `kappa23_d = 0.20`) lifts $m_1 > 0$ into a full **Rank 3** hierarchy (`m_u = [1.0, 6.41e-2, 1.37e-3]`, `m_d = [1.0, 7.62e-2, 4.03e-3]`) with unitary CKM (`unitarity_err = 1.11e-15`, `|V_ud| = 0.9933`, `|V_us| = 0.1067`, `|V_cb| = 0.0475`, `|V_ub| = 0.0468`, `|V_tb| = 0.9978`). While the Rank-1/Rank-2 factorizable obstruction is parameter-free, the specific Rank-3 ratios and CKM angles depend on open-string Wilson lines, Higgs VEV alignments, and $\kappa_{23}$.

![CIM Worldsheet Instanton Yukawa Hierarchies and Wave 10 to Wave 11 Ledger](figures/fig3_yukawa_hierarchy_and_parameter_ledger.png)

---

## 4. Formal Lean 4.36.0 Proofs & Reproducibility

All core structural claims are machine-checked in `Init`-only [Lean 4.36.0](wave11_pillar1_orientifold_theorems.lean) with `0` `sorry`, `0` warnings, and empty axiom footprint across all `12` theorems (`winner_rr_tadpoles_cancel`, `winner_k_theory_probes_exact`, `winner_k_theory_even`, `winner_chiral_generations_and_higgs`, `w10_unoriented_tadpoles_nonvanishing`, `sm_3gen_anomaly_cancellation`, `tangent_addition_eq_cleared_susy`, `tangent_susy_law_from_addition`, `all_six_winner_stacks_exact_susy_sqrt2`, `winner_all_ReZ_strictly_positive_sqrt2`, `kklt_fterm_uniqueness`, `wave11_parameter_ledger_reduction`).

Reproducibility artifacts and scripts in this folder:
- Scripts: [pillar1_common.py](pillar1_common.py), [module1a_orientifold_tadpoles_higgs.py](module1a_orientifold_tadpoles_higgs.py), [module1b_flux_moduli_fourway_closure.py](module1b_flux_moduli_fourway_closure.py), [module1c_worldsheet_yukawa_textures.py](module1c_worldsheet_yukawa_textures.py), [make_pillar1_figures.py](make_pillar1_figures.py), [test_wave11_pillar1.py](test_wave11_pillar1.py)
- Outputs & Logs: [module1a_results.json](module1a_results.json), [module1b_results.json](module1b_results.json), [module1c_results.json](module1c_results.json), [decisions.tsv](decisions.tsv)
- Figures: [Fig 1](figures/fig1_orientifold_tadpole_higgs_landscape.png), [Fig 2](figures/fig2_flux_moduli_potential_and_closure.png), [Fig 3](figures/fig3_yukawa_hierarchy_and_parameter_ledger.png)
