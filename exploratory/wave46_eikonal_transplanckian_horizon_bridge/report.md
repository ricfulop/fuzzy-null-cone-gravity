# Wave 46 Track 3 (`W46-EIKONAL-BRIDGE`): Trans-Planckian SM48 Eikonal Resummation ($\sqrt{s} = 0.01 M_P$ through $10 M_P$) and Horizon Area Bridge to `W45-PRINCIPAL3D`

**Frozen Verdict:** `EIKONAL_UNITARY_BRIDGE_VERIFIED`  
**Sub-Verdict:** `SM48_ACV_EIKONAL_UNITARY_CAUSAL_EXTERIOR_AND_PRINCIPAL3D_BRIDGE_COMPATIBLE`  
**Branch:** `research/wave46-eikonal-transplanckian-horizon-bridge-2026-12-08`  
**Baseline Commit:** `a3877c2a74acfb918fc71d9095581578be6c5df8`  
**Task-0 Freeze Commit:** `6994be7cba82209f0fd13fffc6d6ad5b1b735af5` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` unmodified)  
**Read-Only Pinned Upstream Lanes:** `exploratory/wave45_fermionscat_sm48_chiral_w261r2/` (`6578ac8c`) and `exploratory/wave45_principal3d_unitary_uq_so31/` (`e0a76d1d`)  
**Compute Spend:** `$0` remote cloud / GPU spend (local single-threaded CPU only)

---

## Executive Summary

We perform a trans-Planckian Amati-Ciafaloni-Veneziano (ACV) eikonal resummation of `W45-FERMIONSCAT`'s 5-channel SM48 pole-free Regge continuum (`mech_b_sm48_pole_free`, cleanly resolved against all five `W45-XSCATTER` guards) across $\sqrt{s} \in [0.01 M_P, 10 M_P]$ and $b \ge R_s(s)$, bracket the exact tidal-absorption versus Schwarzschild-horizon crossover across four sub-Planckian UV scales $M_{\rm UV} \in \{3.29 \times 10^{15}, 10^{16}, 10^{17}, 4.01 \times 10^{17}\}\text{ GeV}$, and construct a quantitative bridge from the collision Schwarzschild area $A(s) = 16\pi G_N^2 s$ onto `W45-PRINCIPAL3D`'s horizon level $k(A) = \lfloor A/4 \rfloor$, $p = k + 2$, $q = e^{-\pi/p}$.

Every pre-registered binary criterion in `design_gate.json` passes (`verdict.py:41-193`):

1. **Pillar E1 (ACV Eikonal Unitarity and CEMZ Causality):** Unresummed Born amplitudes violate partial-wave unitarity above $\sqrt{s} \approx 0.35 M_P$ (reaching $\max\lambda(S_{\rm Born}^\dagger S_{\rm Born}) = 10{,}385.84$ at $\sqrt{s} = 10 M_P$). Eikonal resummation $S_{\rm eik}(b, s) = \exp(2i\hat{\delta}(b, s))$ restores strict matrix contraction ($\max\lambda(S_{\rm eik}^\dagger S_{\rm eik}) = 1.00000000000008 \le 1 + 10^{-12}$, $\min\lambda(\operatorname{Im}\hat{\delta}) = -2.07 \times 10^{-14}$) and strict CEMZ Shapiro causality ($\min\lambda(\partial\operatorname{Re}\hat{\delta}/\partial E) = +8.224 \times 10^{-3} M_P^{-1} > 0$) continuously across all 12 helicity channels, the coupled $3\times 3$ opposite-helicity block $\{|h^+h^-\rangle, |\gamma^+\gamma^-\rangle, |\bar{\psi}^+\psi^-\rangle\}$, all $\sqrt{s} \in [0.01, 10] M_P$, all four $M_{\rm UV}$ rungs, and all $b \ge R_s(s)$. A bare Gauss-Bonnet negative control triggers superluminal advance ($\min\lambda = -1.328 M_P^{-1} < 0$), confirming the causality gate is non-vacuous.
2. **Pillar E2 (Tidal Absorption vs Horizon Crossover):** Across the entire $\sqrt{s} \in [0.01, 10] M_P$ window, every sub-Planckian $M_{\rm UV} \le 4.01 \times 10^{17}\text{ GeV}$ keeps $R_s(s) \le 0.796 M_P^{-1} < \ell_{\rm UV} \in [6.07, 740.2] M_P^{-1}$, so the UV Regge continuum shields the Schwarzschild radius. Exact bisection (verified with 55-digit `python-flint` Arb to $\le 1.05 \times 10^{-12}$ relative error) locates both the UV-length crossover $\sqrt{s_{R_s = \ell_{\rm UV}}} = 4\pi M_P^2 / M_{\rm UV}$ (`76.32 M_P` at $M_{\rm UV} = 4.01 \times 10^{17}\text{ GeV}$ up to `9,302.0 M_P` at $\Lambda_{\rm SMG}$) and the black-hole dominance scale $\sqrt{s_{\rm BH}}$ where $R_s(s)$ overtakes $b_{\rm abs}(s)$ (`2,449.1 M_P` at $4.01 \times 10^{17}\text{ GeV}$ up to `650,485 M_P` at $\Lambda_{\rm SMG}$).
3. **Pillar E3 (Quantitative Bridge to `W45-PRINCIPAL3D`):** In Planck area units ($\ell_P^2 = G_N = (8\pi M_P^2)^{-1}$), the collision Schwarzschild area $A_{\rm Pl}(s) = A(s)/G_N = 16\pi G_N s = 2 s / M_P^2$ hits `W45-PRINCIPAL3D`'s exact first rung ($A = 128, k = 32, p = 34$) at $\sqrt{s} = 8 M_P$ and reaches $A = 200, k = 50, p = 52$ at $\sqrt{s} = 10 M_P$. Across all 10 `W45-PRINCIPAL3D` rungs ($A = 2^7 \dots 2^{16}$, $\sqrt{s} = 8 \dots 181.02 M_P$), `W45-PRINCIPAL3D`'s $O(A^{-2})$ commutator defect (slope `-1.9992`) drops strictly below the $O(A^{-1})$ relative 1-loop quantum scale $\ell_P^2/R_s^2 = 4\pi/A$ above $A = 395.5$ and sits orders of magnitude below both quantum and UV-tidal scales above the SM48 minimal black-hole area $A_{\min}(\text{SM48}) = 11{,}649.7$ ($k = 2{,}912$). Reconciling `W45-PRINCIPAL3D`'s raw Planck-cell entropy prefactor $4(N_f + 2)\ln 2 = 200\ln 2 \approx 138.63$ with $S_{\rm BH} = A/4$ sets a species-cell ceiling $M_{\rm cell}^{\max} = \sqrt{8\pi / (200\ln 2)}\,M_P = 0.4258 M_P$, which `W45-FERMIONSCAT`'s SM48 species ceiling (`0.1647 M_P`) satisfies with `6.69x` area headroom (`4.65x` for $N_f = 48$ Weyl fermions alone) while preserving $\alpha(A) \to 1$.

---

## Pillar E1: Exact ACV / Regge-Continuum Eikonal Resummation

### Three-Regime Matched Impact-Parameter Construction

Working in reduced Planck mass units $M_P = (8\pi G_N)^{-1/2} = 1$ ($M_P = 2.43536 \times 10^{18}\text{ GeV}$, $G_N = 1/(8\pi)$, $R_s(s) = 2 G_N \sqrt{s} = \sqrt{s}/(4\pi)$, $\mu = 10^{-6} M_{\rm UV}$), we transform `W45-FERMIONSCAT`'s `mech_b_sm48_pole_free` amplitude (`exploratory/wave45_fermionscat_sm48_chiral_w261r2/p1_chiral_5channel_smatrix.py:941-1101`, loaded read-only) into impact-parameter space across three matched regimes (`e1_acv_eikonal_resummation.py:372-584`):

- **Sub-threshold ($\alpha = s / M_{\rm UV}^2 < 1$):** The UV form factor $V_{\rm smear}$ is strictly real ($\operatorname{Im}\hat{\delta}_0 = 0$). Eikonal exponentiation $S_{\rm eik} = e^{2i\delta_0}$ automatically generates the exact 1-loop elastic unitarity cut $\operatorname{Im} T_{\rm eik} = \sin^2\delta_0 = |T_{\rm eik}|^2$ (`subthreshold_elastic_optical_err = 0.0`, `e1_acv_eikonal_resummation.py:739-749`), avoiding double-counting `W45-FERMIONSCAT`'s IR box inside the eikonal phase while resolving raw tree-level unitarity violation below threshold.
- **Threshold resonance band ($1 \le \alpha < 25$):** At low $\alpha$, only finite spins $J \le 2\lfloor\alpha\rfloor$ carry UV absorption at wide angles. A naive flat-plane small-angle Bessel cutoff on $q_\perp \le \sqrt{s}$ induces sharp-window Gibbs oscillations (measured down to `-3.75e-4` at $\alpha = 1.48$). Projecting `f_uv_reg`, `f_eh`, and `f_4psi` onto exact spherical Wigner small-$d$ partial waves $\hat{T}_J^{\rm UV}(s)$ at $b_J = (2J+1)/\sqrt{s}$ (`_precompute_spherical_pw_uv`, `e1_acv_eikonal_resummation.py:267-354`) with convex piecewise-linear interpolation eliminates all flat-plane Gibbs artifacts and preserves exact PSD absorption.
- **High-energy ACV Regge continuum ($\alpha \ge 25$, up to $\alpha = 5.48 \times 10^7$):** Scale-averaging the Virasoro-Shapiro form factor over $w(u) = 30(u-1)^2(2-u)^2$ on $u \in [1, 2]$ yields the exact Regge-continuum kernel (`v_regge_single_u`, `e1_acv_eikonal_resummation.py:122-155`):
  $$V_{\rm Regge}(x, -\tau) = e^{+i\pi\tau}\frac{\Gamma(1+\tau)}{\Gamma(1-\tau)}\frac{\Gamma(x-\tau)\Gamma(x+1-\tau)}{\Gamma(x)\Gamma(x+1)}, \qquad \operatorname{Im} V_{\rm Regge}(x, -\tau) = \pi\tau\left[\frac{1}{\Gamma(1-\tau)}\right]^2 G_x(\tau) \ge 0.$$
  Subtracting the analytic ACV Gaussian phase (`delta_acv_gaussian_analytic`, `e1_acv_eikonal_resummation.py:238-246`) removes the $1/q_\perp^2$ tail, leaving an exponentially damped remainder integrated by panel-resolved Bessel quadrature. The contact terms $f_{\rm eh}$ (`gg`) and $f_{4\psi}$ (`psipsi`) use the exact strictly-positive Stieltjes Hankel transform $\int_0^\infty q\,dq\,J_0(bq) S_{\rm UV}(-q^2; m^2) = \int_0^1 \sqrt{1-y}\,K_0(m b / \sqrt{y})\,dy > 0$ (`hankel_stieltjes_s_uv`, `e1_acv_eikonal_resummation.py:181-188`).

### Overlap, 50-Digit Arb/mpmath, and 1PM/2PM/3PM Certifications

| Verification Check | Measured Value | Frozen Threshold | Source |
| :--- | :---: | :---: | :--- |
| Overlap $\alpha \in \{25, 40, 60, 80\}$ max Re / Im rel diff (W45 pole-sum vs ACV Regge) | `2.77e-5` / `5.84e-4` | `< 0.02` / `< 0.02` | `e1_acv_eikonal_resummation.py:613-695` |
| 55-digit `mpmath` + `python-flint` Arb max rel err on $V_{\rm Regge}$ ($x \in \{10^2, 10^3, 10^6\}$) | `3.95e-14` | `< 1e-12` | `e1_acv_eikonal_resummation.py:652-681` |
| 1PM GR Shapiro match at $b = 200\ell_{\rm UV}$ ($\sqrt{s} \in \{0.35, 1, 10\} M_P$) | `2.44e-10` | `< 1e-3` | `e1_acv_eikonal_resummation.py:706-722` |
| 2PM massless classical eikonal phase $\delta_1^{\rm cl}$ ($D = 4$) | `0.0` (exact) | `0.0` | `e1_acv_eikonal_resummation.py:394` |
| 3PM ACV/DHRV deflection coeff $\Theta_{\rm 3PM} = \frac{4}{3}(R_s/b_J)^3$ (55-digit Arb) | `2.70e-16` rel err | `< 1e-12` | `e1_acv_eikonal_resummation.py:725-737` |
| Sub-threshold elastic optical saturation $\operatorname{Im} T_{\rm eik} = |T_{\rm eik}|^2$ | `0.0` rel err | `< 1e-12` | `e1_acv_eikonal_resummation.py:739-749` |
| CEMZ negative control (bare GB birefringent split at $b = 0.25 \ell_{\rm UV}$) | `-1.3275 M_P^-1` | `< -1e-6` | `e1_acv_eikonal_resummation.py:775-805` |

### Trans-Planckian Unitarity and Causality Sweep ($M_{\rm UV} = 4.01 \times 10^{17}\text{ GeV}$, $b \ge R_s(s)$)

| $\sqrt{s}/M_P$ | $\alpha = s/M_{\rm UV}^2$ | $R_s$ ($M_P^{-1}$) | $\operatorname{Re}\delta_{hh}(R_s)$ | $\operatorname{Im}\delta_{hh}(R_s)$ | $\max\lambda(S_{\rm Born}^\dagger S_{\rm Born})$ | $\max\lambda(S_{\rm eik}^\dagger S_{\rm eik})$ | $\min\partial_E\operatorname{Re}\hat{\delta}$ ($M_P^{-1}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.01` | `3.69e-3` | `7.958e-4` | `9.067e-5` | `0.0` | `1.0000` | `1.00000000000000` | `+8.224e-3` |
| `0.10` | `0.369` | `7.958e-3` | `8.153e-3` | `0.0` | `1.0003` | `1.00000000000000` | `+8.644e-2` |
| `0.35` | `4.52` | `2.785e-2` | `9.659e-2` | `0.0` | `1.0400` | `1.00000000000000` | `+0.3043` |
| `1.00` | `36.9` | `7.958e-2` | `0.5239` | `7.668e-3` | `2.0683` | `1.00000000000008` | `+0.8699` |
| `3.00` | `332` | `0.2387` | `4.644` | `4.582e-2` | `87.08` | `1.00000000000000` | `+2.449` |
| `5.013` ($m_{\rm Pl}$) | `927` | `0.3989` | `12.89` | `0.1100` | `665.5` | `1.00000000000000` | `+3.888` |
| `8.00` ($A=128$) | `2,361` | `0.6366` | `32.68` | `0.2482` | `4,272` | `1.00000000000001` | `+5.907` |
| `10.0` ($A=200$) | `3,688` | `0.7958` | `50.96` | `0.3677` | `10,386` | `1.00000000000001` | `+7.207` |

Cross-rung verification across all four $M_{\rm UV} \in \{3.29 \times 10^{15}, 10^{16}, 10^{17}, 4.01 \times 10^{17}\}\text{ GeV}$ yields identical restoration ($\max\lambda(S_{\rm eik}^\dagger S_{\rm eik}) \le 1.00000000000008$, $\min\partial_E\operatorname{Re}\hat{\delta} \ge +8.76 \times 10^{-3} M_P^{-1}$, `results/e1_acv_eikonal_resummation.json`).

![Pillar E1 eikonal unitarity restoration, 5-channel complex phase profiles, and CEMZ causality vs negative control](figures/fig1_e1_acv_eikonal_unitarity_causality.png)

---

## Pillar E2: Tidal Dissipation vs Schwarzschild Horizon Crossover

Solving $\operatorname{Im}\delta_{\rm ACV,0}(b_{\rm abs}, s) = 1$ (and $2\operatorname{Im}\delta = 1$, $P_{\rm inel} = 1 - e^{-4\operatorname{Im}\delta} = 1/2$) by deterministic bisection (`e2_tidal_horizon_crossover.py:106-157`) and cross-checking with 55-digit `python-flint` Arb (`arb_verify_im_delta_at_crossover`, `e2_tidal_horizon_crossover.py:160-184`) and the full Virasoro-Shapiro Gamma-ratio transform (`im_delta_full_regge`, `e2_tidal_horizon_crossover.py:61-69`) yields the complete four-rung hierarchy:

| $M_{\rm UV}$ (GeV) | $\ell_{\rm UV}$ ($M_P^{-1}$) | Central Onset $\sqrt{s_{\rm abs}}$ ($\operatorname{Im}\delta=1$) | $\sqrt{s_{R_s = \ell_{\rm UV}}} = \frac{4\pi M_P^2}{M_{\rm UV}}$ | $A_{\rm Pl}(R_s = \ell_{\rm UV})$ | $\sqrt{s_{R_s = b_I}}$ ($M_P$) | $\sqrt{s_{\rm BH}}$ ($R_s = b_{\rm abs}$, $\operatorname{Im}\delta=1$) | $\sqrt{s_{\rm BH}}^{\rm full\text{-}\Gamma}$ ($M_P$) | Arb Rel Err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3.29e15` ($\Lambda_{\rm SMG}$) | `740.23` | `25.20 M_P` | `9,302.0 M_P` | `1.731e8` | `1.317e5` | `650,485 M_P` | `649,328 M_P` | `1.05e-12` |
| `1.00e16` | `243.54` | `23.66 M_P` | `3,060.4 M_P` | `1.873e7` | `4.057e4` | `187,275 M_P` | `186,906 M_P` | `6.62e-13` |
| `1.00e17` | `24.354` | `20.05 M_P` | `306.04 M_P` | `1.873e5` | `3,406.1` | `13,186.5 M_P` | `13,152.9 M_P` | `2.28e-13` |
| `4.01e17` (SM48 $\Lambda_{\rm sp}$) | `6.073` | `17.44 M_P` | `76.32 M_P` | `11,649` | `732.61` | `2,449.1 M_P` | `2,441.7 M_P` | `3.28e-13` |

Key physical findings:
- **Regge shielding across $[0.01, 10] M_P$:** Even at the highest permitted SM48 species scale ($M_{\rm UV} = 4.01 \times 10^{17}\text{ GeV}$), at $\sqrt{s} = 10 M_P$ we have $R_s = 0.796 M_P^{-1} = 0.131\,\ell_{\rm UV} \ll b_I = 41.01 M_P^{-1}$, with central inelasticity $P_{\rm inel}(R_s) = 1 - e^{-4(0.3723)} = 77.4\%$ and half-absorption radius $b_{1/2} = 35.60 M_P^{-1} = 44.7 R_s$.
- **Full-Gamma vs Gaussian agreement:** Including the non-Gaussian Virasoro-Shapiro $\Gamma(1-\tau)^{-2}$ prefactors shifts $\sqrt{s_{\rm BH}}$ by only `0.18%–0.30%` across all four rungs (`2,441.65 M_P` vs `2,449.11 M_P` at $4.01 \times 10^{17}\text{ GeV}$).
- **Explicit classical eikonal breakdown at $b \lesssim R_s(s)$:** At $b = R_s$, the post-Minkowskian expansion parameter $(R_s/b)^2 = 1.0$, $\Theta_{\rm 1PM} = 2.0\text{ rad}$, and $\Theta_{\rm 3PM}/\Theta_{\rm 1PM} = 2/3$. Inside $b < R_s$ (e.g. $b = 0.5 R_s$), $(R_s/b)^2 = 4.0$ and $\Theta_{\rm 3PM}/\Theta_{\rm 1PM} = 8/3$, signalling nonperturbative classical collapse (`e2_tidal_horizon_crossover.py:310-330`).

![Pillar E2 tidal dissipation vs Schwarzschild horizon crossover across four M_UV rungs and classical collapse boundary](figures/fig2_e2_tidal_vs_horizon_crossover.png)

---

## Pillar E3: Quantitative Bridge to `W45-PRINCIPAL3D`

### Collision Area-to-Level Map and Scaling Hierarchy at $b = R_s(s)$

Because $G_N = (8\pi M_P^2)^{-1}$, the collision Schwarzschild area $A_{\rm phys}(s) = 16\pi G_N^2 s$ reduces in Planck area units ($\ell_P^2 = G_N$) to exact $A_{\rm Pl}(s) = 16\pi G_N s = 2 s / M_P^2$, mapping directly onto `W45-PRINCIPAL3D`'s horizon level $k(A) = \lfloor A/4 \rfloor$, $p = k + 2$, $q = e^{-\pi/p}$ (`e3_principal3d_horizon_bridge.py:93-173`). At $\sqrt{s} = 8 M_P$, $A_{\rm Pl} = 128$ ($k = 32, p = 34$), matching `W45-PRINCIPAL3D`'s first rung identically; at $\sqrt{s} = 10 M_P$, $A_{\rm Pl} = 200$ ($k = 50, p = 52$).

Reading `W45-PRINCIPAL3D`'s committed results read-only (`exploratory/wave45_principal3d_unitary_uq_so31/results/summary.json`, `s3_chirality_sewing_area.json`) across all 10 rungs $A = 128 \dots 65{,}536$ ($\sqrt{s} = 8 \dots 181.02 M_P$) gives the exact dimensionless comparison at $b = R_s(s)$:

| $A_{\rm Pl}$ | $\sqrt{s}/M_P$ | $k$ | `P3D` 1p Comm $O(A^{-2})$ | `P3D` 2p Comm $O(A^{-2})$ | `P3D` Hopf $O(A^{-1})$ | 1-Loop Rel $\frac{4\pi}{A}$ $O(A^{-1})$ | SM48 UV Tidal $(\frac{\ell_{\rm UV}}{R_s})^2$ $O(A^{-1})$ | 2-Loop $\frac{16\pi^2}{A^2}$ $O(A^{-2})$ | Ratio `P3D_2p / q1` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `128` | `8.00` | `32` | `8.494e-2` | `2.720e-1` | `8.047e-1` | `9.817e-2` | `91.01` | `9.638e-3` | `2.770` |
| `512` | `16.00` | `128` | `5.794e-3` | `1.840e-2` | `2.104e-1` | `2.454e-2` | `22.75` | `6.024e-4` | `0.750` |
| `4,096` | `45.25` | `1,024` | `9.301e-5` | `2.952e-4` | `2.666e-2` | `3.068e-3` | `2.844` | `9.412e-6` | `0.0962` |
| `16,384` | `90.51` | `4,096` | `5.830e-6` | `1.850e-5` | `6.676e-3` | `7.670e-4` | `0.711` | `5.883e-7` | `0.0241` |
| `65,536` | `181.02` | `16,384` | `3.646e-7` | `1.157e-6` | `1.670e-3` | `1.917e-4` | `0.178` | `3.677e-8` | `0.00604` |

- **Subdominance of `PRINCIPAL3D` commutator deformation:** While the classical 3PM/1PM deflection ratio (`2/3`) and absolute 1-loop quantum phase magnitude $G_N^2 s / R_s^2 = 1/4\text{ rad}$ are $O(A^0)$, relative 1-loop quantum ($\ell_P^2 / R_s^2 = 4\pi/A$) and UV-tidal ($(\ell_{\rm UV}/R_s)^2 = 32\pi^2(M_P/M_{\rm UV})^2 / A$) corrections scale as $O(A^{-1})$ (matching `PRINCIPAL3D`'s Hopf non-cocommutativity $\|\Delta - \Delta^{\rm op}\| \approx 109.6/A$), whereas `W45-PRINCIPAL3D`'s IR commutator defect falls as $O(A^{-2})$ (measured log-log slope `-1.9992`, matching the two-loop quantum $16\pi^2/A^2$ scaling order). The two-particle commutator defect drops below $\ell_P^2/R_s^2$ for all $A > 395.5$ (`A > 124.6` single-particle) and sits $41\times$ to $166\times$ below $\ell_P^2/R_s^2$ (and $3.8 \times 10^4\times$ to $1.5 \times 10^5\times$ below $(\ell_{\rm UV}/R_s)^2$) across every semiclassical SM48 black-hole area $A \ge A_{\min}(\text{SM48}) = 11{,}649.7$ (`k >= 2,912`).

### Species Bound ($N_f = 48$) vs `W45-PRINCIPAL3D` Horizon Area Exponent ($\alpha = 0.995649$)

Reproducing `W45-PRINCIPAL3D`'s area counting model (`S_tot = 2 log Catalan(N_cell/2) + (48 N_cell - 1) log 2 + log D_gg(A)`) read-only confirms $\alpha_{\rm top} = 0.995649306785$ (`e3_principal3d_horizon_bridge.py:194-224`), closely matching the boundary correction $(1 + 1/\sqrt{A})/(1 + 2/\sqrt{A}) = 1 - 1/(\sqrt{A} + 2) = 0.995397$. However, assigning all $N_f = 48$ Weyl modes to every single Planck-area cell yields an asymptotic entropy ratio $S_{\rm tot}/S_{\rm BH} \to 4(N_f + 2)\ln 2 = 200\ln 2 \approx 138.63$ (`139.71` at $A = 65{,}536$). Saturating $S \le A/4$ requires coarse-graining each matter-carrying horizon cell to an area $a_{\rm cell} \ge 200\ln 2\,\ell_P^2 \approx 138.63\,\ell_P^2$, i.e. $M_{\rm cell}^{\max} = \sqrt{8\pi / (200\ln 2)}\,M_P = 0.4258 M_P = 1.037 \times 10^{18}\text{ GeV}$. `W45-FERMIONSCAT`'s exact perturbative unitarity species ceilings (`4.810e17 GeV = 0.1975 M_P` for $N_f = 48$ Weyl fermions and `4.010e17 GeV = 0.1647 M_P` for full SM48) correspond to species-cell areas of `644.2 ell_P^2` (`4.65x` headroom) and `927.1 ell_P^2` (`6.69x` headroom), strictly satisfying the Bekenstein-Hawking species-cell bound while preserving $\lim_{A\to\infty}\alpha(A) = 1$ (`1.0009` and `0.9837` at $A = 2^{24}$).

![Pillar E3 PRINCIPAL3D O(A^-2) commutator scaling vs PM/quantum/tidal scales, horizon area exponent convergence, and SM48 species-cell headroom](figures/fig3_e3_principal3d_horizon_bridge.png)

---

## Pure-`Init` Lean `4.36.0` Certificate and Software Verification

- **Lean certificate (`lean/W46EikonalBridge.lean`, `lean_verify.py`):** Pure-`Init` (zero imports), `38` theorems (`2` zero-axiom, standard Lean axioms `["Classical.choice", "Quot.sound", "propext"]` only), `0` sorry, `0` warnings, **`20/20` (`100%`) live semantic mutations killed** via `lean -j1 --stdin`. Formalizes exact rational-complex eikonal contraction `eikonal_contraction_nonneg` (`lean/W46EikonalBridge.lean:188-207`), strict inelastic absorption and negative-absorption failure (`L210-231`), exact elastic optical saturation vs Born unitarity violation (`L235-246`), $2\times 2$ and $3\times 3$ Lumer-Phillips dissipative generator inequalities (`L251-312`), 1PM/3PM/UV-softened CEMZ Shapiro causality monotonicity and birefringent negative control (`L317-376`), $R_s$ vs $\ell_{\rm UV}$ crossover and $b < R_s$ breakdown equivalences (`L381-438`), and exact $A_{\rm Pl} = 2 s / M_P^2 \mapsto k = \lfloor A/4 \rfloor$ bridge scaling, $O(A^{-2}) < O(A^{-1})$ subdominance, $> 6\times$ SM48 species-cell headroom, and finite-area boundary exponent monotonicity (`L443-574`).
- **Tests, hygiene, and deterministic replay:** `pytest -W error -p no:cacheprovider` passes all `34` tests (`18` Task-0 frozen gate tests, `10` physics tests, `2` Lean tests, `4` hygiene/figure/mirror tests) with `0` warnings and `0` skipped. `reproduce.py --check` confirms byte-identical JSON replay in an isolated temp directory, unchanged Task-0 frozen blobs (`6994be7cba82209f0fd13fffc6d6ad5b1b735af5`), clean decoded PDF streams, `ArialMT`-only PDFs, `300 dpi` PNGs, and byte-identical mirror sync in `artifacts/wave46-eikonal-transplanckian-horizon-bridge-2026-12-08/`.

---

## Honest Open Limits

1. **No claim of black-hole interior microstate dynamics or full 4D quantum-gravitational consistency:** Eikonal resummation certifies exterior 2-to-2 gravitational scattering ($b \ge R_s(s)$, with perturbative post-Minkowskian control at $b \gtrsim 2 R_s(s)$ and UV Regge shielding across $\sqrt{s} \in [0.01, 10] M_P$). Inside $b < R_s(s)$, $(R_s/b)^2 > 1$ breaks the eikonal expansion into classical gravitational collapse; black-hole interior evolution, Hawking radiation unitarity, and $n \ge 5$ multi-particle factorization remain outside scope (`design_gate.json:189-196`).
2. **Compatibility vs dynamical derivation of `W45-PRINCIPAL3D`:** Comparing `W45-PRINCIPAL3D`'s $O(A^{-2})$ commutator defect and species-cell entropy against our eikonal/PM/tidal scales proves parametric and numerical compatibility on the horizon ladder, not a dynamical derivation of the Curtright-Zachos quantum Lorentz deformation from flat-space S-matrix resummation.
3. **Raw Planck-cell entropy overcounting disclosed explicitly:** `W45-PRINCIPAL3D`'s raw counting formula places all 48 Weyl modes inside each single Planck area cell ($S_{\rm tot}/S_{\rm BH} \approx 138.63$); reconciling its normalization with $S_{\rm BH} = A/4$ requires coarse-graining the cell size to at least $200\ln 2\,\ell_P^2$, which the SM48 species scale satisfies with `6.69x` headroom.
4. **Regulator separation and citation hygiene:** Paper I and Paper II nonlinear regulators remain distinct and are never equated with each other or with `k`. No refuted earlier EFT gate is cited. Zero paper folders or earlier lanes were edited.

---

## Offline Single-Threaded Reproduction

```bash
export PATH="$HOME/.elan/bin:$HOME/.local/bin:$PATH"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
uv run --offline --isolated --no-project --python 3.12 \
  --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath \
  --with numpy --with scipy --with cvxpy --with matplotlib \
  --with pillow --with pytest \
  python -B -W error exploratory/wave46_eikonal_transplanckian_horizon_bridge/reproduce.py --check
```
