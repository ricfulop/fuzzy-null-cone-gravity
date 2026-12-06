# Wave 26 Track W26-3A: Low-$h^{1,1}$ ($\chi < 0$) Type IIB Swiss-Cheese / Fibered LVS + 3-Generation Chiral SM Audit

## Executive Verdict

- **Frozen Task-0 Verdict (dynamically emitted by `verdict.py`):** **`SCOPED_OBSTRUCTION_LOW_H11_SM_VS_LVS`**
- **Claims:** `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `gate_5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`
- **Task Grades:**
  - `T1_toric_orientifold_and_ks_census`: `PASS_EXACT_CORPUS` (18 real CY3 + smooth orientifold models spanning all $h^{1,1} \in \{2,3,4,5,6\}$, all $\chi < 0$)
  - `T2_lvs_hessian_control_and_uplift`: `PASS_CONTROLLED_ADS_SAXION_ONLY_OR_AXION_FLAT` (`8/18` resolved curve-stretch AdS saxion minima; `0/18` controlled dS; universal bulk-axion exact zero mode)
  - `T3_chiral_sm_stack_same_cy3`: `OBSTRUCTED_SM_VS_STABILIZATION_CONFLICT` (`1/18` standalone SM quiver, `0/18` joint same-CY3 AdS+SM, `0/18` joint same-CY3 dS+SM)
  - `T4_link4_day0_scoring`: `UNRESOLVED_OR_OPEN_FAIL_CLOSED` (strict fail-closed `18/18` `UNRESOLVED_OR_OPEN`; canonical shift-symmetric $Z=1$ dark radiation `15/15` `EXCLUDED_DAY0`)
  - `T5_independent_crosscheck_and_lean`: `PASS` (SymPy/80-digit cross-check `max_exact_rel_err = 3.33e-13 <= 1e-9`; pure-`Init` Lean 4.36.0: `12` theorems, `0` warnings, `0` `Classical.choice`, `10/10` live mutations rejected)
  - `T6_reproducibility_figures_and_hygiene`: `PASS` (deterministic `reproduce.py --check`, 300-dpi Arial-only PNG+PDF, strict RFC-8259 JSON, 100% `pytest -W error`)

### Core Finding

Moving from Wave 25's high-$h^{1,1}$ ($\chi > 0$) obstructions (`B8b`, `B8d`, `B8e`, `B9`, `B10`) to low-$h^{1,1}$ ($h^{1,1} \in \{2,3,4,5,6\}$), $\chi < 0$ ($\xi_{\rm BBHL} > 0$) Swiss-cheese and K3-fibered Calabi–Yau threefolds **successfully inverts the no-scale sign obstruction**: $K^{I\bar J} K_I K_{\bar J} = 3 + \frac{3\xi_{\rm eff}}{4\mathcal{V} - \xi_{\rm eff}} > 3$ yields exact, positive-definite saxion AdS$_4$ LVS minima on `15/18` models, with `8/18` clearing the string-frame worldsheet-instanton curve-volume floor $t_{\min,{\rm str}} > 1$ on all resolved cycles.

However, **0/18 models simultaneously clear controlled LVS stabilization and an exact 3-generation chiral Standard Model stack on the exact same CY3 and orientifold involution** (`joint_same_cy3_ads_sm_survivors = 0`, `joint_same_cy3_ds_sm_survivors = 0`). Five interlocking structural obstructions close the low-$h^{1,1}$ corridor:

1. **Kreuzer–Skarke Raw-$|\chi|$ Ceiling vs $dP_1\text{--}dP_5$ Curve-Stretch Floor:** Across all 473,800,776 reflexive 4-polytopes with $h^{1,1} \in \{2,3,4,5,6\}$, $\max|\chi| = 540$ (at $(2,272)$). Any single diagonal $dP_n$ ($1 \le n \le 5$, $\kappa = 9-n \ge 4$) requires $|\widehat\chi| > \frac{16\pi^3(9-n)}{3\zeta(3)} N_{\rm small} \ge 550.28$ to keep its minimal $(-1)$-curve above string length ($t_{\min,{\rm str}} > 1$). Consequently, **zero** KS polytopes in $h^{1,1} \le 6$ reach the $dP_1\text{--}dP_5$ curve-stretch floor from raw $\chi$ alone; only $dP_0 = \mathbb{P}^2$ ($|\widehat\chi|_{\min} = 45.86$, whose minimal curve is a line with $(-K)\cdot\ell = 3$) and high-$|\widehat\chi|$ $dP_6/dP_7/dP_8$ geometries can clear $t_{\min,{\rm str}} > 1$.
2. **Same-CY3 Tadpole vs $|\widehat\chi|$ Anti-Correlation Kills Controlled dS Uplift:** Certified across 5 independent multi-involution CY3 families (`P4_[1,1,1,6,9]`, `KS (3,243)`, `(4,214)`, `(4,106)`, `KS (6,248)`), switching to a large-tadpole $O7$ involution injects positive $2\int O7^3$ into $\widehat\chi = \chi + 2\int O7^3$, collapsing $|\widehat\chi|$ below curve stretch (`|chi_hat| <= 36`). Every model clearing curve stretch (`8/18`) has $L_{\rm cov} \le 138 < 167.84$ (failing the GHSV `2202.04087` backreacted $\overline{D3}$ tadpole floor), and all `18/18` fail Junghans (`2609.35985`) T-brane control ($\mathcal{V}_{s,\max}^{\rm E3} \le 0.118 \ll 10^3$, $\lambda_W^{\rm GC} \in [72.6, 6576.4] \gg 0.5$).
3. **Exact Disjointness of Chiral SM Quivers and Curve-Stretch LVS:**
   - The **sole** $h^{1,1} \le 6$ exact 3-generation SM stack with massless $U(1)_Y$, light Higgs, and zero lethal exotics (`CKMQV21_4_52_ModelI`, `2106.11964` Model I on a $(4,52)$ CICY with $2\times dP_5$) fails $dP_5$ curve stretch by `> 19x` in $|\widehat\chi|$ ($|\widehat\chi| = 56$ vs $1100.56$, giving $t_{\min,{\rm str}} = 0.374 \ll 1$), fails bare E3 neutrality ($\mathrm{Ext}^1 = \mathrm{Ext}^2 = 8$), fails T-brane uplift ($\mathcal{V}_s < 0.0086$), and carries a flat hidden-sector open-string mode.
   - Conversely, the highest-$|\widehat\chi|$ $h^{1,1}=4$ curve-stretch survivor (`CKMQV12_AppA_4_214`, $\widehat\chi = -420$, $t_{\min,{\rm str}} = 2.095$) has restriction rank `1` on its $dP_8$ visible locus, leaving **5 extra massless non-anomalous $U(1)$s** (lifting them requires $h^{1,1} \ge 9 > 6$, `1206.5237` Sec. 5) and an uncancelled odd Freed–Witten parity ($1 - 2k \ne 0$) forcing a non-zero bulk FI term (`1206.5237` Eq. 101).
   - Pullback magnetized D7 stacks (`CMV11`, `CCDGMS17_AppA`, `CGLP24`) suffer even intersection chirality ($2k \ne 3$), symmetric chiral exotics ($I^{(S)} = -I^{(A)}$), and fail $dP_7$ curve stretch ($t_{\min,{\rm str}} \le 0.890 < 1$); $h^{1,1} \in \{2,3\}$ is algebraically ruled out by the `CMV11` rank bound $h^{1,1} \ge 4$ and $h^{1,1}_- = 0$ orientifolded-$dP_0$ obstructions.
4. **Universal Bulk-Axion Zero Mode & Day-0 Dark Radiation Exclusion:** Exact 120-digit SUGRA Hessians prove $m_{a_b}^2 = 0$ ($\Delta V = 0$ under $\mathcal{O}(1)$ shift) on all `15/15` converged LVS saddles (plus an extra massless fiber axion on K3-fibered models, even after BHP string loops + $F^4$ lift the fiber saxion to $+0.0788 / L_{\rm AdS}^2 > 0$). By Cicoli–Conlon–Quevedo (`1208.3562` Eqs. 6, 12, 21–23), reheating by breathing-mode decay $\Phi \to a_b a_b$ vs $\Phi \to H_u H_d$ produces $\Delta N_{\rm eff} \in [1.108, 1.715]$ (Swiss-cheese, $n_a = 0$) or $[1.732, 2.680]$ (K3-fibered, $n_a = 1$) at the canonical shift-symmetric benchmark $Z = 1$ — **6.5×–15.8× above** the frozen Wave 25 Link 4 bound `0.17` (requiring $Z > 2.90$ for SM $n_a=0$, $Z > 3.62$ for SM $n_a=1$).
5. **Exponential Volume / CMP Collapse on High-$|\widehat\chi|$ E3 Models:** Clearing $dP_0$ curve stretch with $|\widehat\chi| \ge 400$ and a pure E3-instanton ($a_s = 2\pi$) gives $u_s \ge 2.19 \implies \mathcal{V}_E \sim \exp(2\pi u_s / g_s) \in [10^{58}, 10^{69}]$ at $g_s = 0.1$ ($M_s \lesssim 10^{-11}\text{ GeV}$), and even at the upper weak-coupling edge $g_s = 0.30$ remains at $\mathcal{V}_E \ge 10^{18.6}$ with $m_\Phi \ll 30\text{ TeV}$ (violating the Cosmological Moduli Problem unless rank-$N_c$ gaugino condensation reduces $a_s = 2\pi / N_c$, as in `CKMQV12_4_112`).

---

## 1. Kreuzer–Skarke Low-$h^{1,1}$ Census & Curve-Stretch Floors (Task 1)

From the certified Kreuzer–Skarke catalogue (`alltoric.spec.gz`, SHA-256 `5101f5a8f98b664c70424b2aaf9846c15121207bea4d57e389adf98984fd0038`, 473,800,776 reflexive 4-polytopes, 30,108 Hodge pairs):

| $h^{1,1}$ | Distinct Hodge Pairs | $\min\chi$ | Extremal $(h^{1,1}, h^{2,1})$ | Pairs with $|\chi| \ge 550$ |
|---:|---:|---:|:---:|---:|
| 2 | 18 | $-540$ | $(2, 272)$ | 0 |
| 3 | 42 | $-480$ | $(3, 243)$ | 0 |
| 4 | 87 | $-468$ | $(4, 238)$ | 0 |
| 5 | 113 | $-492$ | $(5, 251)$ | 0 |
| 6 | 128 | $-484$ | $(6, 248)$ | 0 |

Comparing against the exact single-cycle curve-stretch floors ($t_{\min,{\rm str}} > 1$ at $N_{\rm small} = 1$):

| Diagonal Blow-Up | $\kappa = 9 - n$ | Minimal Curve | $u_{s,\min}$ | $|\widehat\chi|_{\min}(N_{\rm small}=1)$ | Reachable by raw $\chi$ in $h^{1,1} \le 6$? |
|:---:|---:|:---:|---:|---:|:---:|
| $dP_0 = \mathbb{P}^2$ | 9 | Line $\ell$ ($(-K)\cdot\ell = 3$) | $1/2$ | $45.8566$ | Yes |
| $dP_1$ | 8 | $(-1)$-curve $E$ | $4$ | $1100.5589$ | **No** ($> 540$) |
| $dP_2$ | 7 | $(-1)$-curve $E$ | $7/2$ | $962.9891$ | **No** ($> 540$) |
| $dP_3$ | 6 | $(-1)$-curve $E$ | $3$ | $825.4192$ | **No** ($> 540$) |
| $dP_4$ | 5 | $(-1)$-curve $E$ | $5/2$ | $687.8493$ | **No** ($> 540$) |
| $dP_5$ | 4 | $(-1)$-curve $E$ | $2$ | $550.2795$ | **No** ($> 540$) |
| $dP_6$ | 3 | $(-1)$-curve $E$ | $3/2$ | $412.7096$ | Yes (rare tail) |
| $dP_7$ | 2 | $(-1)$-curve $E$ | $1$ | $275.1397$ | Yes |
| $dP_8$ | 1 | $(-1)$-curve $E$ | $1/2$ | $137.5699$ | Yes |

### Same-CY3 Tadpole vs $|\widehat\chi|$ Anti-Correlation (5 Multi-Involution Families)

| CY3 Family | $h^{1,1}$ | Small-O7 Involution ($L_{\rm cov}$, $O7^3$, $\widehat\chi$) | Large-O7 Involution ($L_{\rm cov}$, $O7^3$, $\widehat\chi$) | Anti-Correlated? |
|:---|---:|:---|:---|:---:|
| $\mathbb{P}^4_{[1,1,1,6,9]}[18]$ | 2 | `O7_small`: $(20,\; 0,\; -540)$ | `O7_big`: $(276,\; 252,\; -36)$ | **Yes** |
| `KS (3, 243)` polytope 2 | 3 | `O7_small`: $(16,\; -1,\; -482)$ | `O7_mid`: $(124,\; 64,\; -352)$ | **Yes** |
| `(4, 214)` (`1206.5237` / `1706.06128`) | 4 | `CKMQV12_AppA`: $(20,\; 0,\; -420)$ | `CGMPQV17`: $(220,\; 198,\; -24)$ | **Yes** |
| `(4, 106)` (`1709.01518` / `1110.3333`) | 4 | `CCDGMS17_AppA`: $(28,\; 6,\; -192)$ | `CMV11`: $(112,\; 88,\; -28)$ | **Yes** |
| `KS (6, 248)` polytope 0 (13 FRSTs) | 6 | `O7_small`: $(16,\; -1,\; -486)$ | `O7_big`: $(256,\; 233,\; -18)$ | **Yes** |

![Figure 1: KS low-h11 ceiling vs dPn curve-stretch floors and same-CY3 tadpole anti-correlation](figures/fig1_low_h11_ks_landscape_and_stretch.png)

---

## 2. Complete 18-Model Toric, LVS Hessian, Uplift, & Same-CY3 SM Audit (Tasks 1–3)

| # | Model ID | $(h^{1,1}, h^{2,1})$ | $\chi$ | $\widehat\chi$ | $L_{\rm cov}$ | $t_{\min,{\rm str}}$ ($g_s=0.1$) | AdS Saxion Pass | dS Full Pass | Exact 3-Gen SM | Joint Same-CY3 |
|---:|:---|:---:|---:|---:|---:|---:|:---:|:---:|:---:|:---:|
| 0 | `P4_11169_O7_big` | $(2,272)$ | $-540$ | $-36$ | 276 | $0.961$ | FAIL | FAIL | FAIL | **FAIL** |
| 1 | `P4_11169_O7_mid` | $(2,272)$ | $-540$ | $-396$ | 138 | $2.055$ | **PASS** | FAIL | FAIL | **FAIL** |
| 2 | `P4_11169_O7_small` | $(2,272)$ | $-540$ | $-540$ | 20 | $2.278$ | **PASS** | FAIL | FAIL | **FAIL** |
| 3 | `P4_11226_K3` | $(2,128)$ | $-252$ | $-252$ | 24 | NO LVS | NO LVS | NO LVS | FAIL | **FAIL** |
| 4 | `KS_3_243_p2_O7_mid` | $(3,243)$ | $-480$ | $-352$ | 124 | $1.260$ | **PASS** | FAIL | FAIL | **FAIL** |
| 5 | `KS_3_243_p2_O7_small` | $(3,243)$ | $-480$ | $-482$ | 16 | $1.396$ | **PASS** | FAIL | FAIL | **FAIL** |
| 6 | `BMP07_P4_13335` | $(3,75)$ | $-144$ | $-138$ | 24 | $1.447$ | **PASS** | FAIL | FAIL | **FAIL** |
| 7 | `CKMQV12_4_112` | $(4,112)$ | $-216$ | $-144$ | 60 | $1.487$ | **PASS** | FAIL | FAIL | **FAIL** |
| 8 | `CKMQV12_AppA_4_214` | $(4,214)$ | $-420$ | $-420$ | 20 | $2.095$ | **PASS** | FAIL | FAIL | **FAIL** |
| 9 | `CGMPQV17_4_214` | $(4,214)$ | $-420$ | $-24$ | 220 | $0.458$ (asymp) | FAIL | FAIL | FAIL | **FAIL** |
| 10 | `CMV11_4_106_O7_x8` | $(4,106)$ | $-204$ | $-28$ | 112 | $0.466$ (asymp) | FAIL | FAIL | FAIL | **FAIL** |
| 11 | `CCDGMS17_AppA_4_106_O7_x7` | $(4,106)$ | $-204$ | $-192$ | 28 | $0.890$ | FAIL | FAIL | FAIL | **FAIL** |
| 12 | `CGLP24_4_110_antiD3` | $(4,110)$ | $-212$ | $-192$ | 32 | $0.890$ | FAIL | FAIL | FAIL | **FAIL** |
| 13 | `CKKMQV13_4_70_dP6` | $(4,70)$ | $-132$ | $-126$ | 44 | $0.686$ | FAIL | FAIL | FAIL | **FAIL** |
| 14 | `CKMQV21_4_52_ModelI` | $(4,52)$ | $-96$ | $-56$ | 44 | $0.374$ | FAIL | FAIL | **PASS** | **FAIL** |
| 15 | `KS_5_251_p2_O7_big` | $(5,251)$ | $-492$ | $-36$ | 256 | $0.962$ | FAIL | FAIL | FAIL | **FAIL** |
| 16 | `KS_6_248_p0_O7_small` | $(6,248)$ | $-484$ | $-486$ | 16 | $2.199$ | **PASS** | FAIL | FAIL | **FAIL** |
| 17 | `KS_6_248_p0_O7_big` | $(6,248)$ | $-484$ | $-18$ | 256 | $0.766$ | FAIL | FAIL | FAIL | **FAIL** |

- **Exact 6×6 K3-Fibered Hessian (`CGLP24_4_110_antiD3`):** Bare LVS exhibits `1` fiber-saxion zero mode (`-6.9e-17`) and `2` exact axion zero modes (`0.0, 0.0`). Turning on BHP string loops + $F^4$ lifts the fiber saxion to $+0.0788 / L_{\rm AdS}^2 > 0$ while retaining `2` exact axion zero modes (bulk + fiber).

![Figure 2: Same-CY3 joint audit matrix and Day-0 Link 4 dark radiation exclusion](figures/fig2_hessian_sm_obstruction_and_link4.png)

---

## 3. Day-0 Link 4 Scoring Against Frozen Wave 25 E-Matrix / E-Schema v3.3.18 (Task 4)

All physical scales are derived strictly from Tasks 1–2 (`fabricated_proxy_spectrum_used = false`), with exact live SHA-256-verified parity against Wave 25 `E-Matrix` `classifier.py` at commit `9c66164d3fbeca5d51146942510cc0497871722f` (git blob SHA-256 `9d4381cbd0d4a5c673e6f18b423dcc0d09a8edb9dad7d5b177210881ca80bc4d`; upstream `matrix_handoff.json` pinned SHA-256 `27b666c5becefdc4032e5a7cd862a516f758ea5c6bc6f6c057a65d7bc83bc7cb`):

### Dark Radiation Theorem (`1208.3562` Eqs. 6, 12, 21–23 vs Wave 25 $\Delta N_{\rm eff} < 0.17$)

| Architecture | Reheating $g_*(T_{\rm rh})$ | $\Delta N_{\rm eff}(Z=1, n_H=2)$ | Ratio to `0.17` | Status at $Z=1$ | $Z_{\min}$ for $< 0.17$ |
|:---|:---:|---:|---:|:---:|---:|
| Swiss-cheese ($n_a = 0$) | $247/4$ ($T_{\rm rh} \le 1\text{ GeV}$) | `1.715001` | `10.09x` | **EXCLUDED** | `3.176` |
| Swiss-cheese ($n_a = 0$) | $345/4$ ($T_{\rm rh} \ge 5\text{ GeV}$) | `1.534229` | `9.02x` | **EXCLUDED** | `3.004` |
| Swiss-cheese ($n_a = 0$) | $427/4$ (SM, $T_{\rm rh} \ge 200\text{ GeV}$) | `1.428960` | `8.41x` | **EXCLUDED** | `2.899` |
| Swiss-cheese ($n_a = 0$) | $915/4$ (full MSSM) | `1.108382` | `6.52x` | **EXCLUDED** | `2.553` |
| K3-fibered ($n_a = 1$) | $427/4$ (SM, unlifted fiber axion) | `2.232750` | `13.13x` | **EXCLUDED** | `3.624` |
| K3-fibered ($n_a = 1$) | $915/4$ (full MSSM, unlifted fiber axion) | `1.731847` | `10.19x` | **EXCLUDED** | `3.192` |

### Weak-Coupling $g_s \in [0.05, 0.30]$ Exponential-Volume & CMP Audit ($W_0 = 1$)

| Model | $u_{s,\text{asymp}}$ | $a_s / \pi$ | $g_s=0.10$: $\log_{10}\mathcal{V}_E$ | $g_s=0.10$: $\log_{10}(M_s/\text{GeV})$ | $g_s=0.30$: $\log_{10}\mathcal{V}_E$ | $g_s=0.30$: $\log_{10}(M_s/\text{GeV})$ | CMP-Safe ($m_\Phi \ge 30\text{ TeV}$) at $g_s=0.30$? |
|:---|---:|---:|---:|---:|---:|---:|:---:|
| `P4_11169_O7_small` | 2.588 | 2 | `69.60` | `-17.21` | `22.28` | `6.57` | **No** |
| `KS_6_248_p0_O7_small` | 2.412 | 2 | `64.79` | `-14.81` | `20.67` | `7.37` | **No** |
| `CKMQV12_AppA_4_214` | 2.189 | 2 | `58.67` | `-11.75` | `18.61` | `8.40` | **No** |
| `BMP07_P4_13335` | 1.042 | 2 | `27.22` | `3.98` | `8.02` | `13.69` | Yes |
| `CGLP24_4_110_antiD3` | 0.787 | 2 | `20.52` | `7.33` | `5.97` | `14.72` | Yes |
| `KS_3_243_p2_O7_mid` | 0.772 | 2 | `19.79` | `7.69` | `5.50` | `14.96` | Yes |
| `CKMQV12_4_112` ($SO(8)$ GC) | 1.072 | $1/3$ | `4.44` | `15.37` | `0.95` | `17.23` | Yes (also at $g_s=0.10$) |
| `CKMQV21_4_52_ModelI` | 0.275 | 2 | `6.16` | `14.51` | `0.93` | `17.24` | Yes (fails curve stretch) |

- **Closed-string BHSR:** `0/15` converged models hit either the SMBH (`[2.6e-21, 9.6e-17]` eV with $f_a \ge 10^{15}$ GeV) or Stellar (`[1e-14, 1e-10]` eV) BHSR bands ($m_{a_b} = 0$, while $m_{a_s} \sim m_{\tau_s}$ lies well outside both windows in the CMP-safe regime). Full `axiverse_fa_and_superradiance` remains `UNRESOLVED` fail-closed without derived open-string/QCD axion sectors.
- **Short-Range Gravity (Lee et al. 2020 `[1, inf) x (38.6, 100]` um):** At $W_0 = 1, g_s = 0.1$, the breathing-mode Compton wavelength $\lambda_\Phi = \hbar c / m_\Phi$ hits $(38.6, 100]\;\mu\text{m}$ for $\mathcal{V}_E \in [2.57 \times 10^{19},\; 4.84 \times 10^{19}]$. `0/15` converged points land strictly inside the box at $W_0 = 1$, and all `18/18` stay fail-closed `TEMPLATE_CHECK_REQUIRED` because $\alpha_\Phi$ is uncomputed from global matter Kähler metrics.

---

## 4. Verification, Formal Certificate, & Reproducibility (Tasks 5–6)

- **Task 5A (Independent Zero-Import SymPy + 80-Digit `mpmath` Cross-Check):**
  - Symbolically proved $K K^{-1} = I$ (Sherman–Morrison), $K^{I\bar J} K_I K_{\bar J} - 3 = \frac{3\xi}{4\mathcal{V}-\xi}$, $K_{11} = \frac{1}{4\tau_1^2}$ on K3 fibrations, and exact bare K3-fiber flat direction.
  - Direct complex-field $V_F$ and central finite-difference Hessian on `CKMQV12_4_112` and 3-modulus `CKMQV21_4_52_ModelI` match Task 2 with `max_exact_rel_err = 3.33e-13` (`<= 1e-9` frozen gate; SUGRA $V_{\rm AdS}$ and Hessian eigenvalues match to `<= 1.06e-14`).
  - First-principles algebraic derivation of `P4_[1,1,1,6,9]` orientifold invariants and universal Euler/Lefschetz/tadpole checks pass `18/18` exactly.
- **Task 5B (Pure-`Init` Lean 4.36.0 Certificate — `lean/Wave26Track3A.lean`):**
  - `12` machine-checked theorems covering KS ceiling vs $dP_1\text{--}dP_5$ stretch, $dP_0$ bracket, `CKMQV21` $dP_5$ fail (`>19x`), `CGLP24` $dP_7$ fail, 5-family tadpole anti-correlation + GHSV `< 168` wall, negative-$\chi$ no-scale inversion, constructive bulk-axion zero mode, `CMV11` $h^{1,1} \ge 4$, `CKMQV12_AppA` extra-$U(1)$ & odd Freed–Witten parity, even chirality $2k \ne 3$, dark radiation $Z=1,2$ exclusion vs `0.17`, and 18-model disjointness (`8 ∩ 1 = 0`).
  - `0` imports beyond `Init`, `0` warnings, `0` `sorry`, `0` `Classical.choice`, `0` `native_decide`, **`10/10` live kernel mutations rejected** (`>= 6` required).
- **Task 6 (Reproducibility & Hygiene):**
  - Frozen Task-0 immutability verified byte-for-byte (`design_gate.json` `dffb02b1...`, `verdict.py` `cbfd3eb9...`, `test_gate.py` `2d1dba66...`).
  - Deterministic `reproduce.py --check` reproduces all 7 JSON artifacts byte-identically in both the repository folder and the scratch mirror.
  - Strict single-threaded local CPU execution (`$0` remote spend, `0` tracked cloud runs), strict RFC-8259 JSON, zero banned tokens, zero hardcoded user-home paths, and 100% `pytest -W error` pass.
