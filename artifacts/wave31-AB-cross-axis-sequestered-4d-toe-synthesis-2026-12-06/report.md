# Wave 31 Track W31-AB: Cross-Axis A+B Synthesis — CC-Sequestered Z3/MILP String Inversion (Waves 14–30) & Unimodular Asymptotic Safety + 3-Loop 5-Coupling Standard Model Audit

- **Frozen Verdict:** **`SCOPED_OBSTRUCTION_CROSS_AXIS_AB`**
- **Track & Branch:** `W31-AB` | `research/wave31-AB-cross-axis-sequestered-4d-toe-synthesis-2026-12-06`
- **Clean Baseline:** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` (quarantined non-ancestors `c3c4dca`, `a0a5f68`, `417c8be` verified exit `1`)
- **Task-0 Frozen Gate Commit:** `4e9cf3b49934234e939acb40a891110754547cd1` (`0`-byte diff & exact SHA-256 parity verified)
- **Governance & Containment:** `fabricated_proxy_spectrum_used = false`, `refuted_w26_1_cited_as_valid = false` (`ab0ae252` excluded; `2d7ad976` tagged `W26-1R_UNAUDITED_CANDIDATE`), `link1_full_pass_granted = false`, `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `gate_5_credit = "OPEN"`, `` `$0` `` remote cloud spend, `0` tracked cloud runs, single-threaded local CPU only.

---

## Executive Summary

Track `W31-AB` executes the cross-axis `A+B` stress test asking whether uniting **Axis A** (Vacuum Sequestering / Unimodular Gravity removing the observed cosmological constant $\Lambda_{\rm obs}$ or eliminating the cosmological-constant coupling $\lambda_*$) with **Axis B** (Inverse-Designed String Corners from Waves 14–30 and 4D UV-Complete Asymptotically Safe QFT) rescues any obstructed theory into a viable 4D ToE candidate. Across all four pillars, **zero constructed zero-gap survivors emerge (`0 / 28` rows `SURVIVOR`, `22 / 28` `SCOPED_OBSTRUCTION`, `6 / 28` `HOLD_EXACT_OPEN_GAP`)**:

1. **Pillar 1 — CC-Sequestered Z3/MILP String Inversion (`Mode 0` vs `Mode 1` Ablation):** Extending Route II's constraint bank with all quantitative Waves 29–30 bounds (`W29-G`, `W29-NS`, `W30-Q`, `W30-D`, `W30-N3`) and running complete MARCO ALL-MUS / ALL-MCS enumeration cross-checked by independent SciPy HiGHS MILP (`100%` Z3–MILP agreement across all `19` cells $\times$ `2` modes) shows that relaxing **every** cosmological-constant, de Sitter uplift, and rolling-DE constraint (**Mode 1**) rescues **`0 / 11` audited string cells (`A1`–`A11` remain `11 / 11` UNSAT)**! Every audited cell retains `1` to `5` irreducible **non-CC** minimal UNSAT cores (BMP07 $h^{1,1}_- \ge 5$, ED3 $\tau_s \ge 1$, flat bulk axions $n_{\rm flat} \ge 1$, F$_{11}$ mod-5 Diophantine glue, `C1b` $208 > 182$, updated `W30-N3` smooth $G_2$ $b_3 \ge 3$ Hydra wall, `W29-G` non-CC CY4 Master Inequality deficits down to $-1097.33$ quot at $Q_{\rm th}=Q_{\rm SM}=0$, and `W29-NS` dilaton runaway / BF tachyons / unstabilized moduli / $\Delta N_{\rm eff} = 1.660$). Likewise, `W30-D` minimal flat $5\,\mu\text{m}$ (`N4a`: Dirac $m_{\nu,\max}=19.73 < 49.5\text{ meV}$ & Langhoff spin-2 cascade $R \le 0.2\,\mu\text{m}$) and `W30-Q` rolling quintessence (`N5a`/`N5b`: fifth forces & Hydra $\Delta N_{\rm eff}=0.2382 > 0.17$) stay UNSAT even in Mode 1. Five Mode-1 novel islands (`N1`, `N2`, `N3`, `N4b`, `N6`) are constraint-SAT (with lower required tadpoles than Mode 0), yet **all `5 / 5` carry unclosed microscopic geometry, spectrum, and Kaloper–Padilla sequestering UV-embedding gaps (`HOLD_EXACT_OPEN_GAP`)**.
2. **Pillar 2 — Unimodular Asymptotic Safety + Exact 3-Loop 5-Coupling Standard Model Audit:** Implementing the full Buttazzo et al. (`1307.3536v4`) 3-loop 5-coupling SM RGE ($g_1, g_2, g_3, y_t, \lambda_H$ + 2-loop $y_b, y_\tau$) + 2-loop weak-scale matching reproduces Buttazzo Eq. (61) to max error `5.5e-5`, `W29-L`'s $m_H(\lambda(M_{\rm Pl})=0) = 128.54\text{ GeV}$ at $M_t=172.57\text{ GeV}$ to `0.0043 GeV`, and yields $m_H(\lambda(M_{\rm Pl})=0) = 127.55 \pm 1.47\text{ GeV}$ ($+1.64\sigma$ vs $125.13 \pm 0.11\text{ GeV}$) at PDG 2026 cross-section inputs ($M_t=172.1\pm 0.6$, $\alpha_s=0.1180\pm 0.0009$), cross-checked by an independent zero-import 4000-step RK4 integrator to `max_rel_err = 1.68e-13`. Coupling to the exact $d=4$ unimodular FRG matter-gravity beta functions (`1907.11173v1` Eqs. 30–35, 43–44, App. C Eqs. C25–C33) reveals a **structural Axis A+B no-go across all local unimodular regimes (`U1`–`U4`)**: removing $\lambda_*$ cures the $U(1)_Y$ Landau pole for $G > 0.0935$ and preserves $f_\lambda > 0$, **but destroys standard Diff-invariant ASQG's negative-$\lambda_*$ rescue of the top Yukawa (`1707.01107`)**!
   - **Pure Unimodular EH (`U1`, $a=b=0$):** $f_y = -\frac{21G}{20\pi} < 0 \implies$ rapid trans-Planckian $y_t$ Landau pole at $k_{\rm LP} = 10^{20.29}\text{–}10^{22.06}\text{ GeV}$ ($G_* \in [0.876, 2.23]$).
   - **ALL Local Ghost-Free Unimodular $f(R)$ (`U2`, $b=0$):** Exact polynomial identity $8(75p^2 + 7pq + 2q^2) = 551p^2 + (7p+4q)^2 \implies f_y(a, 0) \le -\frac{551G}{640\pi} < 0$ strictly for **all** $a \in \mathbb{R}\setminus\{1/6\}$ (exact discriminant $-551 < 0$; Eichhorn `1501.05848` $a_*=+0.3423$ hits $y_t$ Landau pole at $10^{20.82}\text{ GeV}$).
   - **ALL Local Quadratic Unimodular Gravity (`U3`, $(a,b)$):** Zero points out of `100,701` in the tachyon-free quadrant ($b \ge 0, 6a+2b \le 0$) satisfy $f_y > 0$; **100%** of the Higgs-predictive $(f_g>0, f_y>0, \eta_\phi>0)$ sliver (`1907.11173` Fig. 10) lies inside $b < -2/3$ (**sub-Planckian massive spin-2 tachyon** $m_2^2 = k^2/b < 0$); even dropping $\eta_\phi > 0$ with $b \ge 0$ forces $b > 17.0277$ AND $6a+2b > 9/7$ (**simultaneous sub-Planckian Stelle spin-2 ghost $m_2 < 0.242k$ AND spin-0 scalaron tachyon $m_0^2 < 0$**).
   - **Symmetry-Breaking Masses (`U4`, `2007.05589` Table III Type I & II):** Both give negative $\tilde m_{\rm TT}^2$ (positive effective $\lambda_{\rm eff}$), worsening $f_y$ to $-1.080$ (Type I, $y_t$ pole $10^{19.94}\text{ GeV}$) and $-0.678$ (Type II, $10^{20.41}\text{ GeV}$) while breaking mSTIs.
   - **Nonlocal Lorentzian Unimodular FRG (`U5`):** Explicitly tagged `HOLD_EXACT_OPEN_GAP`.
3. **Pillar 3 — Audited Wave 25 Link-1 Curvature & Form-Factor Audit:** All `4 / 4` pinned Wave 25 Link-1 handoffs (`A5`, `A1c`, `A2d`, `A3g`) pass live SHA-256 verification on `1dcaa9a6` (`link1_full_pass_granted = false`). Every local higher-curvature escape fails unitarity ($b > 0$ Stelle spin-2 ghost, residue $-1$, tree $g_2 = -2/(m_2^2 M_P^2)$ violating even the numerical `A1c` floor $-3243/125$ for $M/m_2 > 3.60$) or microcausality ($b < 0$ spin-2 tachyon). Every audited nonlocal form factor fails Källén–Lehmann positivity (`W29-L` superconvergence at $\eta < 0 \implies \int \rho = -1 < 0$), physical-sheet analyticity (`2007.00733` `tanh` poles at $z = \pm 0.860333589i / c_X$), or UHP polynomial Regge boundedness (`1107.2403` Modesto $|e^{-(-s)^4}| = e^{+r^4} = 1.51 \times 10^{35}$ at $r=3, \arg s = \pi/4$). Sub-Planckian $C^3$ fails CEMZ Shapiro causality ($b_{\rm crit} M = 1.0684$ at $L/b = 10$) without an infinite spin tower, and Knorr–Platania (`2405.08860v2`) AS `FP1`/`FP2` violate flat-space positivity ($P_1 = -0.08758 < 0$) and electric WGC ($P_2 = -0.07284 < 0$) across the entire landscape without matched weak-coupling 4-channel Lorentzian amplitudes.
4. **Formal Verification:** An **18-theorem Pure-`Init` Lean 4.36.0 certificate** (`lean/Wave31ABCrossAxis.lean`; `0` external imports, `0` `sorry`, `0` `Classical.choice`, `0` `native_decide`, `0` warnings, `10 / 10` live kernel mutations rejected) formally proves the Pillar 1 non-CC UNSAT cores, the Pillar 2 universal rational unimodular AS theorems (`thm10`–`thm13`), and the Pillar 3 bounds.

---

## Primary-Source PDF Grounding & Bibliographic Erratum

All unimodular Asymptotic Safety, SM 3-loop RG, vacuum sequestering, and Link-1 positivity equations were grounded directly from source PDFs:
- Eichhorn `1301.0879v2` ($G_* = 0.876$), `1501.05848v2` ($R+R^2$: $G_* = 1.792, a_* = +0.3423$); de Brito–Eichhorn–Pereira `1907.11173v1` (Eqs. 16a–b, 30–35, 43–44, App. C Eqs. C25–C33); de Brito–Pereira `2007.05589v1` (Table III Full Closure Type I/II); de Brito–Pereira–Vieira `2012.08904v2`; Pastor-Gutiérrez–Pawlowski–Reichert `2207.09817v3`; Riabokon–Schiffer–Wagner `2508.03563v1` ($\beta_h = 5 - \sqrt{10}$); Buttazzo et al. `1307.3536v4` (Sec. 3 Eqs. 55–60, Eq. 61, App. B Eqs. 96–103); Kaloper–Padilla `1309.6562v2` (vacuum sequestering); Knorr–Platania `2405.08860v2` (Eqs. 3.13–3.17, 4.1); Basile–Knorr–Platania–Schiffer `2502.12290v3`; de Brito–Eichhorn–Pereira–Yamada `2505.01422v1`; Eichhorn `2606.21522v1`.
- **Direct PDF Verification Erratum (`2010.07183`):** Inspecting `2010.07183v1` directly from PDF confirms it is Donzé et al. (2020), *"Assessing the brittle crust thickness from strike-slip fault segments on Earth, Mars and Icy Moons"* (Tectonophysics), **not** a de Brito unimodular gravity paper. The verified 2020 de Brito unimodular gravity papers used in this audit are `2007.05589v1` (JHEP 09, 196) and `2012.08904v2`.

---

## Pillar 1: Exact Route-II + Waves 29–30 Z3/MILP CC-Sequestering Ablation

Every constraint in [`constraint_bank_w31ab.json`](constraint_bank_w31ab.json) is explicitly tagged `cc_or_ds_uplift: true/false`. In **Mode 1**, all 12 CC/dS/DE-potential constraints are removed while all 21 non-CC consistency, moduli stability, tadpole, and phenomenological constraints remain active. Complete results live in [`results/pillar1_z3_milp_ablation.json`](results/pillar1_z3_milp_ablation.json).

| Cell ID | Class | Mode 0 Z3 / MILP | Mode 0 MUS (pMCS) | Relaxed CC Clauses | Mode 1 Z3 / MILP | Mode 1 Non-CC MUS (pMCS) | Irreducible Non-CC Obstruction / Open Gaps |
| :--- | :--- | :--- | :---: | :---: | :--- | :---: | :--- |
| `A1_metastable_small_h11_KKLT` | Audited | UNSAT / UNSAT | 2 (2) | 3 | **UNSAT / UNSAT** | **1 (1)** | BMP07 $h^{1,1}_- \ge 5$ vs $h^{1,1}-2 \le 4$ |
| `A2_metastable_KS_PFV_KKLT_large_h11` | Audited | UNSAT / UNSAT | 5 (5) | 2 | **UNSAT / UNSAT** | **3 (3)** | $Q_{\rm rem}=0 < 6$, $h^{1,1}_-=0 < 5$, ED3 $\tau_s \le 0.234 < 1$ |
| `A3_metastable_LVS_low_h11` | Audited | UNSAT / UNSAT | 3 (3) | 1 | **UNSAT / UNSAT** | **2 (2)** | $h^{1,1}_- \le 3 < 5$, flat LVS bulk axion $n_{\rm flat} \ge 1$ |
| `A4_metastable_LVS_med_h11_Goldilocks` | Audited | UNSAT / UNSAT | 4 (4) | 1 | **UNSAT / UNSAT** | **3 (3)** | $h^{1,1}_- \le 3$, $n_{\rm flat} \ge 1$, Hydra $\Delta N_{\rm eff} \ge 0.2066 > 0.17$ |
| `A5_anticanonical_F11_NHC_Ftheory` | Audited | UNSAT / UNSAT | 4 (4) | 2 | **UNSAT / UNSAT** | **3 (3)** | Kodaira $(4,6,12)$, mod-5 glue $3160 N + 395 k \ne 107432$, $n_{\rm flat} \ge 1$ |
| `A6_nontoric_C1b_Z2_Ftheory` | Audited | UNSAT / UNSAT | 3 (3) | 0 | **UNSAT / UNSAT** | **3 (3)** | $G_4^2/2 \ge 208 > 182$, color-triplet exotics, $n_{\rm flat} \ge 1$ |
| `A7_TCS_ETCS_Joyce_G2` | Audited | UNSAT / UNSAT | 6 (6) | 1 | **UNSAT / UNSAT** | **5 (5)** | Codim-6, $n_{\rm flat} \ge 1$, `W30-N3` smooth $b_3 \ge 3$ Hydra, $\tau_p$, Wino DM |
| `A8_heterotic_CICY_and_asym_orbifold` | Audited | UNSAT / UNSAT | 1 (1) | 0 | **UNSAT / UNSAT** | **1 (1)** | Unstabilized bulk moduli/axions ($n_{\rm flat} \ge 1$) |
| `A9_massive_IIA_DGKT_Iwasawa` | Audited | UNSAT / UNSAT | 1 (1) | 0 | **UNSAT / UNSAT** | **1 (1)** | Fractional-D6 O6 saturation $K_{\rm flux}=0 \implies n_{\rm flat} \ge 1$ |
| `A10_W29G_global_whitney_cy4` | Audited | UNSAT / UNSAT | 2 (2) | 1 | **UNSAT / UNSAT** | **1 (1)** | Non-CC CY4 Master TC ($\alpha_{\rm TC}=1/3, Q_{\rm th}=0$): $-1097.33$, $-320.67$, $-25197.33$, $-59.67$ quot |
| `A11_W29NS_nonsusy_10d_strings` | Audited | UNSAT / UNSAT | 5 (3) | 1 | **UNSAT / UNSAT** | **4 (2)** | Orientifold runaway, FR BF/decay, F1–F3 $n_{\rm flat} \ge 1$, $\Delta N_{\rm eff} = 1.660$ |
| `N4a_W30D_minimal_flat_5um` | W30-D | UNSAT / UNSAT | 2 (2) | 0 | **UNSAT / UNSAT** | **2 (2)** | Dirac $m_{\nu,\max}=19.73 < 49.5\text{ meV}$ & Langhoff $R \le 0.2\,\mu\text{m}$ |
| `N5a_asymptotic_rolling_quintessence_Strong_dS` | W30-Q | UNSAT / UNSAT | 2 (2) | 2 | **UNSAT / UNSAT** | **1 (1)** | MICROSCOPE/PTB fifth-force guillotine ($|\beta_m| \ge 3.54\times 10^{-5} > 1.025\times 10^{-6}$) |
| `N5b_W30Q_string_quintessence_TCC` | W30-Q | UNSAT / UNSAT | 2 (2) | 3 | **UNSAT / UNSAT** | **1 (1)** | Rolling K3-fibre Hydra $\Delta N_{\rm eff}=0.2382 > 0.17$ (and fifth force at $\mathcal{V} \le 10^6$) |
| `N1_non_anticanonical_high_tadpole_Ftheory_CY4` | Novel | SAT / SAT | 0 | 4 | **SAT / SAT** | **0 (HOLD)** | `3` open gaps: `LT22_E6_dP4` missing Yukawas/moduli stab., sequestering UV, strong-coupling Link 1 |
| `N2_nontoric_noncomponentwise_IIB_KKLT` | Novel | SAT / SAT | 0 | 4 | **SAT / SAT** | **0 (HOLD)** | `2` open gaps: unconstructed non-comp. CY3 ($h^{1,1}_- \ge 5, I_Q \ne 0, \tau_s \ge 1$), sequestering UV |
| `N3_non_TCS_low_b3_codim7_G2` | Novel | SAT / SAT | 0 | 1 | **SAT / SAT** | **0 (HOLD)** | `2` open gaps: `0` known compact singular codim-7 $b_3=2$ $G_2$, non-proportional F-term + sequestering UV |
| `N4b_W30D_nonminimal_dark_dim` | W30-D | SAT / SAT | 0 | 0 | **SAT / SAT** | **0 (HOLD)** | `3` open gaps: 5D string completion + $B_3/P_6$, Eöt-Wash nuisance fit, Link-1 tower rebuild |
| `N6_nonLagrangian_4D_continuum_UV` | Novel | SAT / SAT | 0 | 1 | **SAT / SAT** | **0 (HOLD)** | `2` open gaps: local unimodular AS closed in Pillars 2–3; nonlocal Lorentzian unimodular FRG open |

![Pillar 1 CC-Sequestered Z3/MILP String Inversion Ablation](figures/fig1_pillar1_sequestered_ablation_mus_mcs.png)

*Figure 1.* Controlled Mode 0 vs Mode 1 ablation across (a) all 11 audited string cells (`A1`–`A11`, `0/11` rescued by CC sequestering) and (b) Waves 29–30 & novel corners (`N1`–`N6`, separating non-CC UNSAT cells `N4a`/`N5a`/`N5b` from `HOLD_EXACT_OPEN_GAP` islands). [Vector PDF](figures/fig1_pillar1_sequestered_ablation_mus_mcs.pdf).

---

## Pillar 2: Unimodular Asymptotic Safety + 3-Loop 5-Coupling Standard Model Audit

Full numerical tables live in [`results/pillar2_unimodular_as_3loop_sm.json`](results/pillar2_unimodular_as_3loop_sm.json).

### 3-Loop 5-Coupling SM Calibration ($M_t \to M_{\rm Pl} = 1.22 \times 10^{19}\text{ GeV}$)

| Benchmark | $(M_t, M_H, M_W, \alpha_s(M_Z))$ | $g_1(M_{\rm Pl})$ | $g_2(M_{\rm Pl})$ | $g_3(M_{\rm Pl})$ | $y_t(M_{\rm Pl})$ | $\lambda_H(M_{\rm Pl})$ | $\lambda=0$ Crossing | $m_H(\lambda(M_{\rm Pl})=0)$ |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Buttazzo `1307.3536` | `(173.34, 125.15, 80.384, 0.1184)` | `0.61537` | `0.50546` | `0.48732` | `0.38246` | `-0.01436` | `1.10e10 GeV` | `130.08 GeV` |
| `W29-L` Requested | `(172.57, 125.20, 80.3625, 0.1180)` | `0.61607` | `0.50535` | `0.48719` | `0.37975` | `-0.01027` | `4.52e10 GeV` | **`128.54 GeV`** |
| PDG 2026 Cross-Sec. | `(172.1(6), 125.13(11), 80.3625, 0.1180(9))` | `0.61602` | `0.50537` | `0.48723` | `0.37723` | `-0.00745` | `2.49e11 GeV` | **`127.55 +/- 1.47 GeV`** |

- **Benchmark parity:** Max error vs Buttazzo Eq. (61) is `5.5e-5`; error vs `W29-L`'s `128.54 GeV` is `0.0043 GeV`; independent 4000-step RK4 agrees with DOP853 to `1.68e-13`.
- **Pure SM $U(1)_Y$ Landau pole:** 1-loop analytic pole $10^{41.12}\text{ GeV}$; 3-loop perturbativity loss ($\alpha_Y = 1$) at $10^{40.49}\text{ GeV}$. Required antiscreening threshold at $M_{\rm Pl}$: $f_{g,\rm crit}^{\rm 1\text{-}loop} = 0.009855$, $f_{g,\rm crit}^{\rm 3\text{-}loop} = 0.009916 \implies G_{\rm crit}^{\rm EH} = 0.09346$.
- **Head-to-head with `W29-L` Diff-invariant Lorentzian FRG:** Riabokon–Schiffer–Wagner (`2508.03563v1`) exhibits an Abelian gauge-parameter sign flip at $\beta_h = 5 - \sqrt{10} = 1.837722$ ($\lambda_*=0$). Standard Diff-invariant ASQG (`1707.01107`) rescues $f_y > 0$ only via large negative cosmological constant $\Lambda_* < -3.3$ — the exact coupling unimodular gravity eliminates!

### Unimodular AS Regimes (`1907.11173v1` App. C & `2007.05589v1` Table III)

With $u \equiv 1 - 6a - 2b$ and $T(b) \equiv \frac{25(2+3b)}{(1+b)^2}$, Appendix C Eqs. (C25)–(C33) at $d=4, \tilde m^2 = 0$ match the closed forms to `3.55e-15`:

| Regime / Fixed Point | Parameters $(G, a, b, \tilde m_{\rm TT}^2, \tilde m_\sigma^2)$ | $f_g$ | $f_y$ | $f_\lambda = 2\eta_\phi$ | $y_t$ LP (Step / Smooth, $\log_{10}\text{GeV}$) | Diagnosis |
| :--- | :--- | ---: | ---: | ---: | :---: | :--- |
| `U1` EH (Eichhorn `1301.0879`) | `(0.876, 0, 0, 0, 0)` | `+0.0929` | **`-0.2928`** | `+0.9759` | **`21.92` / `22.06`** | Cures $U(1)_Y$, hits $y_t$ Landau pole |
| `U1` EH (de Brito `2007.05589`) | `(2.23, 0, 0, 0, 0)` | `+0.2366` | **`-0.7453`** | `+2.4844` | **`20.29` / `20.55`** | Cures $U(1)_Y$, hits $y_t$ Landau pole |
| `U2` $f(R)$ (Eichhorn `1501.05848`) | `(1.792, 0.3423, 0, 0, 0)` | `+0.3669` | **`-0.5002`** | `+0.7792` | **`20.82` / `21.05`** | Exact Thm U2: $f_y \le -\frac{551G}{640\pi} < 0\ \forall a$ |
| `U2` $f(R)$ Global Max ($a=11/42$) | `(1.792, 0.2619, 0, 0, 0)` | `+0.3557` | **`-0.4911`** | `+0.1533` | **`20.86` / `21.08`** | Strict global ceiling over all real $a$ |
| `U3a` Tachyon-Free Quad. Sample | `(1.5, -0.5, 0.5, 0, 0)` | `+0.1309` | **`-0.3634`** | `+1.0982` | **`21.42` / `21.62`** | `0 / 100,701` tachyon-free pts have $f_y > 0$ |
| `U3b` Fig. 10 Triple Overlap | `(1.5, 0.365, -0.72, 0, 0)` | `+0.8718` | `+0.0987` | `+0.1189` | `None` / `None` | **100% spin-2 tachyon ($b < -2/3$)** |
| `U4` Sym-Break Type I (`2007.05589`) | `(2.23, 0, 0, -0.19, +0.74)` | `+0.2434` | **`-1.0797`** | `+3.1127` | **`19.94` / `20.19`** | Worse $y_t$ pole + breaks mSTI |
| `U4` Sym-Break Type II (`2007.05589`) | `(1.52, 0, 0, -0.15, +0.38)` | `+0.1611` | **`-0.6781`** | `+2.0248` | **`20.41` / `20.61`** | Worse $y_t$ pole + breaks mSTI |
| `U5` Nonlocal Lorentzian Unimod. | $\mathcal{F}(\Box)$, spectral flow | Open | Open | Open | Open | **`HOLD_EXACT_OPEN_GAP`** (uncomputed) |

![Pillar 2 and 3 Unimodular AS Phase Plane and 3-Loop SM Flow](figures/fig2_pillar2_3_unimodular_as_sm_link1.png)

*Figure 2.* (a) Unimodular AS local quadratic $(a, b)$ plane illustrating Theorems U1–U3 (100% of the Fig. 10 green triple-overlap lies below the exact spin-2 tachyon boundary $b = -2/3$; `0/100,701` tachyon-free points satisfy $f_y > 0$). (b) Full 3-loop 5-coupling SM + unimodular AS top-Yukawa trajectories hitting rapid trans-Planckian Landau poles vs Diff-invariant negative-$\Lambda_*$ ASQG. (c) 3-loop SM Higgs quartic trajectory and pole-mass prediction $m_H(\lambda(M_{\rm Pl})=0)$. [Vector PDF](figures/fig2_pillar2_3_unimodular_as_sm_link1.pdf).

---

## Pillar 3: Audited Wave 25 Link-1 Higher-Curvature & Form-Factor Audit

Live SHA-256 verification on `1dcaa9a6` confirms all 4 Wave 25 Link-1 anchors: `A5` (`d81a35c9...`, $c_1 = 2801/100$, `LINK1-CONDITIONAL`, `link1_full_pass_granted = false`), `A1c` (`1dbeaafe...`, `pure_g2 = 3243/125`, `lin_beta = 18909/1000`, `full_rn_wgc = 19191/250`), `A2d` (`dcc37b5b...`, $b_{\max}=6444$ at $10^{-6}$), and `A3g` (`eeb8c9ba...`, $b_{\max}=16811$ at $10^{-6}$). Full details live in [`results/pillar3_link1_curvature_audit.json`](results/pillar3_link1_curvature_audit.json).

- **3a (`local_quadratic_stelle_tachyon` — `SCOPED_OBSTRUCTION`):** Lorentzian TT propagator $D_{\rm TT}(s) = -\frac{1}{s} + \frac{1}{s - k^2/b}$ has a negative-residue **Stelle spin-2 ghost** for $b > 0$ (tree $g_2 = -2/(m_2^2 M_P^2)$ violates unitarity at $s = m_2^2$ and breaches even the numerical `A1c` floor $-3243/125$ for $M/m_2 > 3.602$; Pillar 2 Thm U3c forces $b > 17.0277 \implies m_2 < 0.2423 k$ AND spin-0 tachyon $m_0^2 < 0$) and a **spin-2 tachyon** for $b < 0$ (100% of Fig. 10 has $b < -2/3$).
- **3b (`nonlocal_form_factors` — `SCOPED_OBSTRUCTION`):** `W29-L` superconvergence at $\eta < 0$ forces $\int \rho/(2\pi)\,ds = -Z_0 = -1 < 0$ (negative spectral weight); Draper–Knorr `tanh` (`2007.00733`) has physical-sheet complex poles at $z = \pm i y_n / c_X$ ($y_1 = 0.860333589019380$, $y_2 = 3.425618459481728$, $y_3 = 6.437298179171947$); Modesto entire $e^{-(-s)^4}$ (`1107.2403`) explodes as $e^{+r^4}$ along $\arg s = \pi/4$ ($1.51 \times 10^{35}$ at $r=3$), violating the $o(|s|^2)$ UHP Regge bound of `A2d`/`A3g`.
- **3c (`cemz_shapiro_causality` — `SCOPED_OBSTRUCTION`):** Sub-Planckian $C^3$ $|\gamma| = M^{-4}$ triggers superluminal Shapiro advance $\ln(L/b) - 3|\gamma|/b^4 < 0$ for $b M < 1.0684$ (at $L/b = 10$); finite spin $J > 2$ violates `A2d`/`A3g` $o(|s|^2)$ Regge boundedness, while strong-coupling Planck-scale $\gamma \approx 0$ exits weak-coupling Wave 25 dispersion premises.
- **3d (`knorr_platania_as_landscape` — `SCOPED_OBSTRUCTION`):** `2405.08860v2` `FP1` yields $(w_+, w_-, w_C) = (0.00792, 0.0955, 0.000550) \implies P_1 = P_3 = -0.08758 < 0$, $P_2 = P_{\rm WGC}/(8\pi G_N) = -0.07284 < 0$ (and `FP2` violates more strongly along its entire extended strabe), sitting at $M \sim M_P$ outside weak-coupling `A5`/`A1c` without matched Lorentzian 4-channel amplitudes.

---

## Pillar 4: Unified 28-Row Cross-Axis A+B Decision Matrix

Full structured output lives in [`results/pillar4_decision_matrix.json`](results/pillar4_decision_matrix.json) and [`wave31_ab_handoff.json`](wave31_ab_handoff.json).

- **Summary Totals:** `28` rows evaluated — **`0` `SURVIVOR`**, **`22` `SCOPED_OBSTRUCTION`** (`11` audited string cells `A1`–`A11` + `3` W30-D/Q non-CC UNSAT cells `N4a`/`N5a`/`N5b` + `4` local unimodular AS regimes `U1`–`U4` + `4` Link-1 curvature/form-factor subaudits `3a`–`3d`), and **`6` `HOLD_EXACT_OPEN_GAP`** (`N1`, `N2`, `N3`, `N4b`, `N6`, and `U5` nonlocal Lorentzian unimodular FRG).
- **Verdict Reducer Output:** `SCOPED_OBSTRUCTION_CROSS_AXIS_AB` (`fabricated_proxy_spectrum_used = false`, `link3_full_pass_claimed = false`, `link4_day0_pass_claimed = false`, `gate_5_credit = "OPEN"`).

---

## Verification, Formal Certificate, and Replay

- **Task-0 Frozen Gate Integrity:** `0`-byte diff and exact SHA-256 match against `4e9cf3b49934234e939acb40a891110754547cd1` on all 4 frozen files (`design_gate.json`, `verdict.py`, `test_gate.py`, `conftest.py`).
- **Pure-`Init` Lean 4.36.0 Certificate ([`lean/Wave31ABCrossAxis.lean`](lean/Wave31ABCrossAxis.lean), [`results/v1b_lean_status.json`](results/v1b_lean_status.json)):** `18` theorems (`0` external imports, `0` `sorry`/`admit`, `0` `Classical.choice`, `0` `native_decide`, `0` warnings) + **`10 / 10` live adversarial kernel mutations rejected** (`exit_code != 0`).
- **Independent Zero-Import Cross-Check ([`results/v1a_independent_crosscheck.json`](results/v1a_independent_crosscheck.json)):** AST-verified zero local imports; independent 4000-step RK4 agrees with DOP853 3-loop SM flow to `max_rel_err = 1.68e-13`; 50-digit `mpmath` & exact `Fraction` verify all Pillar 1–3 constants.
- **Deterministic Replay & Tests:** `python3 -W error reproduce.py --check` and `python3 -m pytest -p no:cacheprovider -W error` pass with zero skips, zero warnings, Arial-only PDF fonts verified via `pdffonts`, strict RFC-8259 JSON (`allow_nan=False`), zero banned tokens, and 100% SHA-256 parity across track, repo `artifacts/`, and scratch mirror.
