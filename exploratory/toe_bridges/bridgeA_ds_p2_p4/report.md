# Bridge A Technical Report: De Sitter Dark Energy and Horowitz-Polchinski P2-P4 Unification

**Date:** 2026-12-01  
**Branch:** `explore/bridgeA-redteam-fixes-2026-12-01` (branched from `d5ce763`; original bridge base `explore/toe-bridgeA-ds-p2-p4`)  
**Code Directory:** `exploratory/toe_bridges/bridgeA_ds_p2_p4/`  
**Artifact Directory:** [toe-bridgeA-ds-p2-p4-2026-12-01](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeA-ds-p2-p4-2026-12-01)

---

## Executive summary

This report couples the observer-dressed crossed-product and corner quantization program (`Paper II`, `Paper III`, and Moonshot 3 in [unified_cavity_ii1](../../unified_cavity_ii1/report.md)) with Schwarzschild-de Sitter (SdS) static-patch thermodynamics under positive Dark Energy ($\Lambda > 0$) and the 4D graviton bootstrap Regge greyzone (`Paper IV` / Moonshot 1 in [moonshot1_minimal_greyzone](../../nonstring_4d_graviton/moonshot1_minimal_greyzone/report.md)), incorporating four post-audit red-team remediations.

1. **Formal Lean 4.36.0 certification:** All 9 declarations in [bridgeA_ds_p2_p4.lean](bridgeA_ds_p2_p4.lean) compile under pure Lean 4 `Init` with `0` `sorry`, `0` warnings, and `#print axioms` restricted to `[propext]` and `[propext, Quot.sound]`.
2. **SdS static patch, cosmological level lock, and `k_clock > 36` GSL turnover:** Under $\Lambda > 0$, the exact SdS patch satisfies $A_b + A_c = A_{\mathrm{dS}} - 4\pi r_b r_c < A_{\mathrm{dS}}$ up to $M_{\mathrm{Nariai}} = 1/(3\sqrt{\Lambda}G)$ ($9\Lambda G^2 M^2 < 1$, saturating at $\frac{2}{3}A_{\mathrm{dS}}$). Locking $k_{\mathrm{dS}} = 3\pi/(\Lambda G\hbar\gamma)$ yields positive Wenzl-Kirillov eigenvalues ($\lambda_{\min}(G_q) \ge 0.6172$ for $k_{\mathrm{dS}} \ge 4$) and Verlinde entropy with $c_{\log} = -1.5054$. Coupling a smooth-Gamma Type $\mathrm{II}_1$ clock to live pure-GR $E_2(4)\otimes U_q(\mathfrak{sl}_2)_4$ verifies $S_{\mathrm{II}_1}(\rho_{\mathrm{dS}}) \le 0$ and $\Delta S_{\mathrm{II}_1} = -S_{\mathrm{rel}} < 0$ (precision $4.9\times 10^{-17}$ to $3.5\times 10^{-10}$). Extending the bounded $E_{\mathrm{Nariai}} = 16\pi$ GSL scan to $k_{\mathrm{cl}} \in [0, 60]$ confirms a minimum error of `9.318e-4` (`41.95x` tightening) at $k_{\mathrm{cl}} = 36$, followed by a **`52.52x` upper-wall rebound** to `0.04894` (`survival_trace = 0.4368`) at $k_{\mathrm{cl}} = 60$.
3. **Survival-normalized boost defects, `j_max = 8` ceiling spectators, and Wave 7B `C^infty` bump taper:** Explicit survival normalization `normalized_state_defect_l2 = state_defect_l2 / sqrt(survival_prob)` exposes a **`1.026e+11x`** projection-masking artifact in the tight-$\Lambda$ scan at $E_{\mathrm{Nariai}} = 12.0$ (`raw = 5.224e-11`, `survival_prob = 9.505e-23`, true `normalized = 5.359`, `normalized_collapse = 1.39x`). Extending the two-body spin-2 space from `j_max = 5` ($\omega_{\max} = 30.0$) to sparse `j_max = 8` (`5,929` states, $\omega_{\max} = 72.0$) proves that infrared mode `(2,3)` collapses by `1.293e10x` (`normalized = 5.769e-10` at $k_{\mathrm{cl}}=36$), whereas near-ceiling spectators `(5,7)` (`32.49`), `(4,8)` (`18.88`), and `(6,7)` (`53.10` at $k_{\mathrm{cl}}=28$, `survival_prob = 0` at $k_{\mathrm{cl}}=36$) retain `O(1)` boost anomalies under a sharp cutoff. Replacing the sharp cutoff on `j_max = 8` with Wave 7B's `C^infty` bump regulator (`Delta = 12, 16`) cuts global `||[W, K]||_F` from `219.27` (`sharp`) to `168.63` (`Delta = 12`) and `154.75` (`Delta = 16`), reducing `(5,7)` defect from `32.46` to `21.31` and `6.54`.
4. **Horowitz-Polchinski `P2 <-> P4` correspondence, coupling convention, and `c_eff` sensitivity:** Keeping `g_s_4D = g_gap = M_gap / M_Pl,std = G_N^{1/2}` distinct from the effective string coupling `g_s_HP = g_gap / sqrt(2 * alpha_slope)` (ratio `sqrt(2 * alpha_slope)` = `2.000` at $\alpha_{\mathrm{VS}}=2$, `5.887` at $R=12$ elastic ceiling), `M_corr^P2` spans `[4.7795, 57.4693] M_Pl,std` on `vs128` (`c_eff = 12`). Varying `c_eff` across `(1.0, 4.0, 6.0, 12.0)` shifts `M_corr^P2 / M_gap` from `37.90` to `12.21` at `vs128_VS_cross`, `9.06` to `3.18` at `vs128_k7_forced`, and `12.12` to `3.92` at `R12_elastic_forced`, keeping $k_{\mathrm{BY,corr}}^{\mathrm{P2}} \ge 25.4$ across all tested benchmarks (`>= 32.6` on forced `vs128` and `>= 68.8` on `R12` elastic). Observed Dark Energy ($\Lambda_{\mathrm{obs}}\ell_P^2 = 2.888\times 10^{-122}$) sits `118.86` decades inside the SdS Nariai ceiling ($c_{\mathrm{eff}}=12$, $\alpha_{\mathrm{VS}}=2$).

> [!IMPORTANT]
> **Regulator Non-Equivalence Guard.** `Paper I`'s archived regulator `S_FSG` and PR #22's `S_redTT_HMC` / `S_redTT_fuzzyN` are mathematically distinct from `Paper II`'s pure-GR Brown-York cavity + $U_q(\mathfrak{sl}_2)_k$ corner + smooth-Gamma Type $\mathrm{II}_1$ construction and from `Paper IV`'s 4D graviton bootstrap LP/SDP relaxations. Nothing in this report equates those regulators.

---

## Epistemic taxonomy

| Tier | Content | Evidence basis | Status |
| :--- | :--- | :--- | :--- |
| **Tier 1: Machine-Checked Algebraic and Combinatorial Theorems** | 9 Lean 4.36.0 declarations in [bridgeA_ds_p2_p4.lean](bridgeA_ds_p2_p4.lean) plus 6 exact SymPy residuals | Pure Lean `Init` kernel + SymPy exact simplification | **Proved** (modulo stated algebraic hypotheses) |
| **Tier 2: Live Numerical and Certified Finite-Grid Computations** | Sub-extremal SdS roots, $U_q(\mathfrak{sl}_2)_{k_{\mathrm{dS}}}$ Wenzl-Kirillov spectra and Verlinde entropies, live $E_2(4)\otimes U_q(\mathfrak{sl}_2)_4$ Type $\mathrm{II}_1$ integrals, bounded $k_{\mathrm{cl}} \in [0, 60]$ Nariai GSL sweeps, survival-normalized `j_max = 5` and sparse `j_max = 8` spin-2 defects, Wave 7B `C^infty` bump comparisons, live Attack 2 and Attack 4 LP/Farkas checks, and `c_eff` HP sweeps | Executable Python lab ([bridgeA_ds_p2_p4_lab.py](bridgeA_ds_p2_p4_lab.py)) + `pytest` | **Numerically Verified / Finite-Grid Certified** |
| **Tier 3: Physical Interpretation and Open Frontier** | Identifying $M_{\mathrm{gap}}$ with the effective 4D Regge mass scale, extrapolating single-saddle HP matching to a full UV-complete graviton S-matrix, and dynamically deriving $\Lambda_{\mathrm{obs}} \sim 10^{-122} M_{\mathrm{Pl}}^2$ | Dimensional compatibility + asymptotic continuum physics | **Model-Dependent Bridge / Open Research Frontier** |

---

## Pillar 1: Schwarzschild-de Sitter static patch, cosmological level lock, and Type II_1 covariance

### 1.1 Exact SdS geometry, Nariai ceiling, and area deficit

For $f(r) = 1 - 2GM/r - (\Lambda/3)r^2$ with $\Lambda > 0, G > 0, M > 0$, and $R_{\mathrm{dS}} = \sqrt{3/\Lambda}$, the positive maximum sits at $r_{\max} = (3GM/\Lambda)^{1/3}$. Theorem 1 (`sds_nariai_mass_ceiling`) proves $f(r_{\max}) > 0 \iff 9\Lambda G^2 M^2 < 1$, equivalently $M < M_{\mathrm{Nariai}} := 1/(3\sqrt{\Lambda}G)$. For $0 < \eta := M / M_{\mathrm{Nariai}} < 1$, [`sds_vieta_cubic_identity`](bridgeA_ds_p2_p4.lean) and Theorem 2 (`ds_area_deficit_for_bulk_mass`) yield $A_b + A_c = A_{\mathrm{dS}} - 4\pi r_b r_c < A_{\mathrm{dS}}$ and $\lim_{\eta\to 1^-} (A_b + A_c) = \frac{2}{3} A_{\mathrm{dS}}$.

SymPy confirms all 6 symbolic residuals equal `"0"`. Numerical Vieta evaluation at $\Lambda = 0.03, G = \hbar = 1$ ($R_{\mathrm{dS}} = 10.0, M_{\mathrm{Nariai}} = 1.924501, A_{\mathrm{dS}} = 1256.6371, S_{\mathrm{dS}} = 314.1593$) confirms the area identity to `<= 1.08e-12` ([Figure 1(a)](figures/fig1_sds_nariai_and_level_lock.png)).

| $\eta = M / M_{\mathrm{Nariai}}$ | $9\Lambda G^2 M^2$ | $r_b / R_{\mathrm{dS}}$ | $r_c / R_{\mathrm{dS}}$ | $(A_b + A_c) / A_{\mathrm{dS}}$ | $\Delta S_{\mathrm{SdS}}$ (nats) | $\kappa_b$ | $\kappa_c$ | Area identity err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.010` | `0.0001` | `0.00385` | `0.99807` | `0.99616` | `-1.2069` | `12.9896` | `0.09961` | `4.24e-13` |
| `0.100` | `0.0100` | `0.03855` | `0.98017` | `0.96222` | `-11.8698` | `1.2913` | `0.09601` | `1.28e-13` |
| `0.250` | `0.0625` | `0.09714` | `0.94788` | `0.90792` | `-28.9275` | `0.5001` | `0.08943` | `1.85e-13` |
| `0.500` | `0.2500` | `0.20051` | `0.88455` | `0.82264` | `-55.7202` | `0.2193` | `0.07616` | `6.25e-13` |
| `0.750` | `0.5625` | `0.32209` | `0.79926` | `0.74257` | `-80.8754` | `0.1069` | `0.05733` | `9.09e-13` |
| `0.900` | `0.8100` | `0.42106` | `0.72061` | `0.69658` | `-95.3230` | `0.0556` | `0.03871` | `3.41e-13` |
| `0.990` | `0.9801` | `0.52955` | `0.62387` | `0.66963` | `-103.7880` | `0.0150` | `0.01344` | `3.41e-13` |
| `0.999` | `0.9980` | `0.56238` | `0.59219` | `0.66696` | `-104.6267` | `0.0046` | `0.00440` | `1.08e-12` |

### 1.2 Cosmological level lock and $U_q(\mathfrak{sl}_2)_{k_{\mathrm{dS}}}$ corners

Theorem 3 (`ds_cosmological_level_lock`) establishes $\Lambda G \hbar \gamma\, k_{\mathrm{dS}} = 3\pi$, $S_{\mathrm{dS}} = \gamma k_{\mathrm{dS}}$, and $k_{\mathrm{dS}} = \pi k_{\mathrm{BY}}^{\mathrm{M3}}$. Across $k_{\mathrm{dS}} \in \{4, \dots, 4096\}$, Wenzl-Kirillov inner products remain strictly positive (`G_q_min_eig >= 0.6172`), multi-puncture horizon states turn on at $k_{\mathrm{dS}} \ge 8$, and asymptotic Verlinde entropy ($k_{\mathrm{dS}} \in [512, 4096]$) yields $c_{\log} = -1.5054$ ([Figure 1(b)](figures/fig1_sds_nariai_and_level_lock.png)). At $\Lambda_{\mathrm{obs}} \ell_P^2 = 2.888 \times 10^{-122}$ ($\gamma_{\infty} = 0.274067$), $S_{\mathrm{dS,obs}} = 3.2634 \times 10^{122}$ nats and $k_{\mathrm{dS,obs}} = 1.1907 \times 10^{123}$ ($k_{\mathrm{BY,obs}} = 3.7902 \times 10^{122}$).

| $k_{\mathrm{dS}}$ | $\gamma_{\mathrm{SU(2)}}(k_{\mathrm{dS}})$ | $\Lambda \ell_P^2$ | $A_{\mathrm{dS}} / \ell_P^2$ | $k_{\mathrm{BY}}^{\mathrm{M3}}$ | $\lambda_{\min}(G_q)$ | $N_{\mathrm{punc,max}}$ | $S_{\mathrm{GC}} - A_{\mathrm{act}}/(4G\hbar)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `4` | `0.233785` | `10.07845` | `3.74` | `1.27` | `0.6172` | `0` | `-4.3958` |
| `8` | `0.267641` | `4.40177` | `8.56` | `2.55` | `0.7442` | `1` | `-5.8604` |
| `32` | `0.273890` | `1.07534` | `35.06` | `10.19` | `0.9135` | `5` | `-6.3924` |
| `128` | `0.274055` | `0.26867` | `140.32` | `40.74` | `0.9763` | `23` | `-8.3683` |
| `512` | `0.274066` | `0.06717` | `561.29` | `162.97` | `0.9939` | `94` | `-10.4796` |
| `1024` | `0.274067` | `0.03358` | `1122.58` | `325.95` | `0.9969` | `188` | `-11.5257` |
| `2048` | `0.274067` | `0.01679` | `2245.16` | `651.90` | `0.9985` | `376` | `-12.5687` |
| `4096` | `0.274067` | `0.00840` | `4490.31` | `1303.80` | `0.9992` | `752` | `-13.6034` |

### 1.3 CLPW max entropy, `k_clock > 36` GSL turnover, and survival-normalized boost defects

On Moonshot 3's live pure-GR $E_2(d=4) \otimes U_q(\mathfrak{sl}_2)_4(d=3)$ cavity spectrum ($\beta_{\mathrm{dS}} = 1.25$), continuous crossed-product quadrature confirms $S_{\mathrm{II}_1}(\rho_{\mathrm{dS}}) \le 0$ and $\Delta S_{\mathrm{II}_1} = -S_{\mathrm{rel}} = -0.06216572\,\mathrm{nats}$ to error $\le 3.52\times 10^{-10}$ across $k_{\mathrm{cl}} \in \{0, 2, 4, 8, 16, 24, 28\}$ ([Figure 2(a)](figures/fig2_clpw_typeII1_and_nariai_collapse.png)).

Extending the bounded $M=8$ grouped crossed-product GSL check past `k_clock = 36` on the cooled pulse ($\Delta S_{\mathrm{gen}} = +0.120652\,\mathrm{nats}$) exposes an upper-wall turnover as $q_{\mathrm{peak}} = k_{\mathrm{cl}} / \beta$ enters the energy cap (`Figure 2(a)` inset):

| `k_clock` | `q_peak = k_cl / 1.25` | `E_Nariai = 16 pi` error | `E_Nariai = 16 pi` survival trace | `E_Nariai = 30.0` error | `E_Nariai = 30.0` survival trace |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `0.0` | `0.0` | `3.9089e-2` | `1.000000` | `3.9089e-2` | `1.000000` |
| `16.0` | `12.8` | `5.4967e-3` | `1.000000` | `4.2873e-3` | `0.998711` |
| `28.0` | `22.4` | `3.3049e-3` | `0.999986` | `2.7361e-2` | `0.809720` |
| `36.0` | `28.8` | `9.3184e-4` | `0.998697` | `2.3387e-2` | `0.341611` |
| `42.0` | `33.6` | `8.4590e-3` | `0.985072` | `—` | `—` |
| `48.0` | `38.4` | `2.8358e-2` | `0.914224` | `2.3011e-2` | `0.014129` |
| `60.0` | `48.0` | `4.8943e-2` | `0.436766` | `6.4096e-2` | `0.000059` |

On the two-body spin-2 `(2,3)` multiplet ($\omega = 9.0$, undressed $B=9$ defect `7.457362`), normalizing raw defects by `sqrt(survival_prob)` exposes severe projection masking when $E_{\mathrm{Nariai}}$ drops below $\omega_0 + q_{\mathrm{peak}}$ ([Figure 5(a)](figures/fig5_redteam_normalization_and_sensitivity.png)):

| `E_Nariai` ($k_{\mathrm{cl}}=32, \beta=1.0$) | `survival_prob` | Raw `state_defect_l2` | Normalized `normalized_state_defect_l2` | Masking ratio | Normalized collapse |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `12.00` | `9.5047e-23` | `5.2245e-11` | `5.3589` | `1.0257e+11x` | `1.39x` |
| `14.00` | `1.9668e-16` | `1.2663e-09` | `9.0291e-2` | `7.1304e+07x` | `82.59x` |
| `18.00` | `8.1783e-10` | `1.2663e-09` | `4.4279e-5` | `3.4968e+04x` | `1.684e+05x` |
| `25.00` | `1.4962e-04` | `1.2663e-09` | `1.0352e-7` | `81.75x` | `7.204e+07x` |
| `35.00` | `1.0884e-01` | `1.2663e-09` | `3.8382e-9` | `3.03x` | `1.943e+09x` |
| `50.27` (`16 pi`) | `9.2031e-01` | `1.2663e-09` | `1.3200e-9` | `1.04x` | `5.650e+09x` |
| `75.00` | `1.0000` | `1.2663e-09` | `1.2663e-9` | `1.00x` | `5.889e+09x` |

In `goldilocks_nariai_sweeps` at $\beta = 1.25$, $E_{\mathrm{Nariai}} = 16\pi$, and $k_{\mathrm{cl}} = 36$, `survival_prob = 0.98648`, giving raw defect `5.7300e-10` (`1.301e10x` collapse) and normalized defect `5.7692e-10` (`1.293e10x` normalized collapse). Above $k_{\mathrm{cl}} = 42$, the `j_max = 5` space truncates at $\omega_{\max} = 30.0$, so raw and normalized defects vanish artificially for $k_{\mathrm{cl}} \ge 48$ while `survival_prob` drops to `0.1129` ($\beta = 1.25$) and `0.00252` ($\beta = 1.00$) at $k_{\mathrm{cl}} = 60$.

### 1.4 Sparse `j_max = 8` ceiling spectators and Wave 7B `C^infty` bump comparison

Constructing sparse two-body spin-2 Gel'fand-Naimark generators at `j_max = 8` (`5,929` states, $\omega_{\max} = 72.0$, interior `[K_x, K_y] + i L_z` error `3.534e-14`, `j_max = 4` sparse vs dense error `8.882e-16`) checks states directly near $E_{\mathrm{Nariai}} = 16\pi = 50.2655$ ([Figure 5(b)](figures/fig5_redteam_normalization_and_sensitivity.png)):

- **Sharp double cutoff (`beta = 1.25`):** At $k_{\mathrm{cl}} = 36$, infrared `(2,3)` ($\omega_0 = 9.0$) collapses to normalized defect `5.769e-10` (`survival_prob = 0.9865`) and mid-spectrum `(4,6)` ($\omega_0 = 31.0$) drops to `1.884e-4` (`survival_prob = 9.343e-3`). Near-ceiling spectators stay `O(1)`: `(5,7)` ($\omega_0 = 43.0$) plateaus at normalized defect `32.49` (`raw = 6.901e-5`, `survival_prob = 4.513e-12`), `(4,8)` ($\omega_0 = 46.0$) stays locked at `18.88` (`survival_prob = 6.292e-19`), and `(6,7)` ($\omega_0 = 49.0$) stays at `53.10` through $k_{\mathrm{cl}} = 28$ before reaching `survival_prob = 0.0` at $k_{\mathrm{cl}} = 36$.
- **Wave 7B `C^infty` bump taper (`Delta = 12, 16`):** Replacing the sharp ceiling projector on `j_max = 8` with the smooth `C^infty` bump lowers global commutator norm `||[W, K]||_F` from `219.27` (`sharp`) to `168.63` (`Delta = 12.0`) and `154.75` (`Delta = 16.0`), reduces `(5,7)` normalized defect from `32.46` to `21.31` (`Delta = 12`) and `6.54` (`Delta = 16`), and reduces `(4,8)` from `18.88` to `2.97` and `0.545`. As documented in Wave 7B, finite-ramp trade-offs remain: at `Delta = 16`, `mid_4_6` ($\omega_0 = 31.0$) enters the ramp edge (`2.207` vs `0.000` at `Delta = 12`), and the broadband near-ceiling wavepacket defect moves from `33.03` (`sharp`) to `29.97` (`Delta = 12`) and `39.87` (`Delta = 16`, `survival_prob = 0.4158`) on `j_max = 8` because spin-2 boost steps span $d\omega \approx 7\text{--}8$.

---

## Pillar 2: Horowitz-Polchinski `P2 <-> P4` correspondence bridge

### 2.1 Coupling conventions, entropy crossing, and `c_eff` sensitivity

In standard 4D Planck units $M_{\mathrm{Pl,std}} = 1$ ($\ell_P = 1$, $\hbar = 1$), Moonshot 1's gap ratio $g_{\mathrm{gap}} := M_{\mathrm{gap}} / M_{\mathrm{Pl,std}}$ defines:

$$G_N = g_{s,4\mathrm{D}}^2 = g_{\mathrm{gap}}^2, \qquad g_{s,\mathrm{HP}} := \sqrt{\frac{G_N}{\alpha'_{\mathrm{eff}}}} = \frac{g_{\mathrm{gap}}}{\sqrt{2\alpha_{\mathrm{slope}}}}, \qquad \frac{g_{s,4\mathrm{D}}}{g_{s,\mathrm{HP}}} = \sqrt{2\alpha_{\mathrm{slope}}},$$

with $\hat{\beta}_H = \frac{2\pi}{g_{\mathrm{gap}}}\sqrt{\frac{c_{\mathrm{eff}}}{3}\alpha_{\mathrm{slope}}}$. At the `vs128` Veneziano-Shapiro (`VS`, $\alpha_{\mathrm{slope}} = 2.0$) crossing, `g_s_4D = 0.19487` equals `2 * g_s_HP` (`g_s_HP = 0.09744`). At the $R=12$ elastic ceiling ($\alpha_{\mathrm{slope}} = 17.330$), `g_s_4D = 0.5916` equals `5.887 * g_s_HP` (`g_s_HP = 0.1005`). Both conventions are emitted in every JSON entry and checked by unit tests.

Live spot-checks against Moonshot 1's HiGHS LP solver confirm unit parity (`Attack 2` $R=8, G_N=0.04$ Farkas-infeasible at $\alpha_{\mathrm{VS}}=2.0$, feasible at $\alpha=9.20$; `Attack 4` `vs64`, $k_2=1.0$ Farkas-infeasible at $\alpha_{\mathrm{VS}}=2.0$, feasible at $\alpha=2.80$). Table 3 summarizes `c_eff = 12` (`D=10` Type II) and `c_eff = 24` benchmarks ([Figure 3](figures/fig3_horowitz_polchinski_p2_p4_crossing.png)).

| Benchmark Scenario | $g_{s,4\mathrm{D}}$ | $g_{s,\mathrm{HP}}$ | $\alpha_{\mathrm{slope}}$ | $M_{\mathrm{corr0}}$ ($M_{\mathrm{Pl,std}}$) | $M_{\mathrm{corr}}^{\mathrm{P2}}$ ($M_{\mathrm{Pl,std}}$) | Shift (%) | $S_{\mathrm{P2}}$ (nats) | $k_{\mathrm{BY}}^{\mathrm{P2}}$ | Verlinde $M_{\mathrm{corr}}$ ($k_{\mathrm{BY}}^{\mathrm{Verl}}$) | $\Lambda_{\max}^{\mathrm{Nariai}}\ell_P^2$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Weak Type II ($\alpha_{\mathrm{VS}}=2$, $c=12$) | `0.0500` | `0.0250` | `2.000` | `28.2843` | `28.3290` | `+0.16` | `10068.98` | `11694.4` | `n/a` | `1.385e-4` |
| `D=10` Type II @ `vs128` cross ($c=12$) | `0.1949` | `0.0974` | `2.000` | `7.2571` | `7.3851` | `+1.76` | `673.49` | `782.2` | `7.3911` (`797`) | `2.037e-3` |
| Bosonic `D=26` @ `vs128` cross ($c=24$) | `0.1949` | `0.0974` | `2.000` | `10.2631` | `10.3621` | `+0.97` | `1336.41` | `1552.1` | `10.3661` (`1568`) | `1.035e-3` |
| Type II @ `vs128` $k_2=4.0$ forced | `0.3989` | `0.1353` | `4.346` | `5.2253` | `5.3868` | `+3.09` | `353.72` | `410.8` | `5.3866` (`423`) | `3.829e-3` |
| Type II @ `vs128` $k_2=7.0$ forced | `0.5278` | `0.1536` | `5.903` | `4.6036` | `4.7795` | `+3.82` | `276.50` | `321.1` | `4.7971` (`336`) | `4.864e-3` |
| $R=12$ Absorptive ceiling ($\alpha_{\mathrm{VS}}=2$) | `0.3565` | `0.1782` | `2.000` | `3.9673` | `4.1615` | `+4.89` | `207.47` | `241.0` | `4.1724` (`254`) | `6.416e-3` |
| $R=12$ forced @ $G_N=0.09$ ($c=12$) | `0.3000` | `0.0535` | `15.720` | `13.2160` | `13.2976` | `+0.62` | `2208.44` | `2564.9` | `13.3076` (`2585`) | `6.284e-4` |
| $R=12$ Elastic ceiling forced ($c=12$) | `0.5916` | `0.1005` | `17.330` | `7.0367` | `7.1675` | `+1.86` | `633.79` | `736.1` | `7.1713` (`751`) | `2.163e-3` |
| $R=12$ Elastic ceiling forced ($c=24$) | `0.5916` | `0.1005` | `17.330` | `9.9514` | `10.0527` | `+1.02` | `1257.11` | `1460.1` | `n/a` | `1.099e-3` |

Sweeping $c_{\mathrm{eff}} \in \{1.0, 4.0, 6.0, 12.0\}$ across the four key benchmarks quantifies model sensitivity ([Figure 5(c)](figures/fig5_redteam_normalization_and_sensitivity.png)):

| Scenario | $g_{s,4\mathrm{D}} / g_{s,\mathrm{HP}}$ | `c_eff = 1.0` ($M_{\mathrm{P2}}/M_{\mathrm{gap}}, k_{\mathrm{BY}}$) | `c_eff = 4.0` | `c_eff = 6.0` | `c_eff = 12.0` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `vs128_VS_cross` | `2.000` | `12.21` (`72.7`) | `22.46` (`267.7`) | `27.17` (`396.6`) | `37.90` (`782.2`) |
| `vs128_k7_forced` | `3.436` | `3.18` (`32.6`) | `5.51` (`112.7`) | `6.59` (`165.1`) | `9.06` (`321.1`) |
| `R12_absorptive_ref` | `2.000` | `4.26` (`25.4`) | `7.18` (`85.6`) | `8.55` (`124.7`) | `11.67` (`241.0`) |
| `R12_elastic_forced` | `5.887` | `3.92` (`68.8`) | `7.19` (`252.2`) | `8.69` (`373.5`) | `12.12` (`736.1`) |

### 2.2 Joint compatibility inequalities and negative controls

Theorem 7 (`p2_p4_compatibility_inequality`) establishes $3\gamma\, g_{s,4\mathrm{D}}^2\, k_{\mathrm{BY,corr}} = c_{\mathrm{eff}}\, \alpha_{\mathrm{slope}}$, $c_{\mathrm{eff}}\alpha_{\min} \le 3\gamma G_{\max} k_{\mathrm{BY,corr}}$, and $27\pi\, k_{\mathrm{BY,corr}} < 4\, k_{\mathrm{dS}}$ ([Figure 4](figures/fig4_p2_p4_compatibility_desert_and_k_map.png)). All four negative controls (`T_neg1` sub-linear $\gamma = 0.50, 0.75$ giving $M_{\max} = 0.0$; `T_neg2` $M_{\mathrm{gap}} = 0.70 > 0.6016$; `T_neg3` $\Lambda = -0.01 \implies k_{\mathrm{dS}} < 0$; `T_neg4` $\Lambda = 0.01 \implies M_{\mathrm{Nariai}} = 3.3333 < 7.3851$) falsify as expected.

---

## Verification matrix

- **Lean 4.36.0 (`bridgeA_ds_p2_p4.lean`):** `/Users/ricfulop/.elan/bin/lean bridgeA_ds_p2_p4.lean` exits `0` with `0` `sorry`, `0` warnings, and 9 theorem `#print axioms` strictly in `{propext, Quot.sound}`.
- **Python Lab:** [bridgeA_ds_p2_p4_lab.py](bridgeA_ds_p2_p4_lab.py) writes [results_bridgeA_ds_p2_p4.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeA-ds-p2-p4-2026-12-01/results_bridgeA_ds_p2_p4.json) with zero NaNs/Infinities and zero banned tokens.
- **Pytest Suite:** [test_bridgeA_ds_p2_p4.py](test_bridgeA_ds_p2_p4.py) runs all 7 tests (`0` skipped, `0` failed), asserting normalized masking, `k_clock > 36` GSL rebound, `j_max = 8` spectators, Wave 7B `C^infty` bump comparison, `c_eff` sensitivity, and coupling convention ratios.
- **Figures & Font Audit:** [plot_and_audit_bridgeA_ds_p2_p4.py](plot_and_audit_bridgeA_ds_p2_p4.py) generates 5 300-dpi PNG/PDF/SVG triplets (`fig1`–`fig5`), verified strictly `ArialMT` and `Arial-BoldMT` via `/opt/homebrew/bin/pdffonts` (no `$...$` mathtext, no `Arial-ItalicMT`) and visually checked at PNG resolution.
