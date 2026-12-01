# Bridge C: Definitive Verdict on the Last Non-String 4D Graviton Frontier

**Branch:** `explore/bridgeC-redteam-fixes-2026-12-01` (branched from `e5ba909`; original bridge base `explore/toe-bridgeC-last-nonstring-verdict`)  
**Code Directory:** `exploratory/toe_bridges/bridgeC_last_nonstring_verdict/`  
**Artifact Directory:** `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeC-last-nonstring-verdict-2026-12-01/`

---

## Executive Verdict: 4D String Uniqueness Tightened — Parity-Tuned Bosonic $R^3$ and Literal Moonshot 2 Subtractions Excluded on 4-Pt Physics; Surviving Helicity-Split Positive-$c$ Windows Separated From Holomorphic MHV/KLT 5-Point Completions

By closing both remaining Moonshot 2 loopholes across **four interlocked prongs**—(1A) hardened multi-level $n = 2\text{--}5$ symmetric Cauchy dispersion on Modal 16-vCPU workers, (1B) exact 110-digit $3\times 3$ 6-point Type II Gram positivity + Clarabel SDP, (2A) exact $4\times 4 / 2\times 2$ CEMZ polarization shockwave causality, and (2B+2C) Attack 1/2/4 black-hole entropy compatibility + 40-digit 5-point $[12]=0$ factorization—we establish an airtight, quantitative verdict on every remaining non-string 4D graviton candidate (distinguishing unconditional 4-pt exclusions from MHV/KLT-like 5-point factorization exclusions):

1. **Window (iii) — Parity-Tuned Bosonic $R^3$ ($a_3 = 0.65$) IS DECISIVELY EXCLUDED** on **three independent physical grounds**:
   - **CEMZ Shockwave Acausality (Prong 2A):** Even after replacing Moonshot 2's literal $-1/(stu)$ pole subtraction with a Regge-safe dispersion kernel (`Win3_Bosonic_ReggeSafe_a3_0.65`), the $4\times 4$ shockwave delay matrix exhibits a macroscopic acausal eigenvalue $\lambda_{\min}(\operatorname{Re}\Delta t/s) = \mathbf{-1.2744 \times 10^{-2}}$ at $(s=4.5/M^2,\, b=10.0/M)$ on $\operatorname{Im}(s)=1.0$ (`pass = False` across all $b \ge 0.5/M$) and $\mathbf{-6.0022 \times 10^{-3}}$ on finite-width `FW-B` ($c_\Gamma = 0.15$).
   - **Attack 1 EFT Island Failure (Prong 2B):** At $(g_0 = 5.40643,\, a_3 = 0.65,\, f_0 = 0.75058)$, `Win3_Bosonic_ReggeSafe_a3_0.65` violates **both** `pg_gap4` ($f_0 = 0.7506 > 0.6260$) and `no_j0` ($g_0 = 5.4064 > 5.1256$, dual margin $-0.21766$, plus $f_0 > 0.3219$), and lowers the pinned $\rho_{\max} = 2.0$ BH UV cutoff from $0.9100\,M_{\text{Pl,std}}$ (`Ctrl_VS_typeII`) to $0.8893\,M_{\text{Pl,std}}$.
   - **5-Point $[12]=0$ Catastrophe (Prong 2C):** Forces large uncanceled anti-holomorphic $1/[12]$ factorization poles in **both** 5-point sectors: $|\mathrm{Res}_{[12]=0} M_5(1^-2^-3^+4^+5^+)| = \mathbf{9.8162}$ and $|\mathrm{Res}_{[12]=0} M_5(1^-2^+3^+4^+5^+)| = \mathbf{1.3287}$ (versus exact `0.0` for EH, Type II VS, and Heterotic VS).
   - In addition, Moonshot 2's **literal $-1/(stu)$ Regge-subtracted finite-width ansatz fails $4\times 4$ CEMZ shockwave causality in all three windows** ($\lambda_{\min} \in [-0.1723, -0.0798]$ on $\operatorname{Im}(s)=1.0$ and $[-0.1050, -0.0928]$ on `FW-B`).

2. **Regime-II Multi-Level ($n=2\text{--}5$) Survival Is Real, Not a Tail Artifact (Prong 1A):**
   - After passing the mandatory `VS_minus_EH` Positive Control Gate in `FullDegen_AllowN1` strictly below $10^{-3}$ on held-out levels $n = 4, 5$ (`overall_max_rel = 6.28e-4` at $n_{\text{exact}}=4$ and `3.93e-4` at $n_{\text{exact}}=5$ for $r_c = 10^{-12}$, with `ho_res["4"] = 1.38e-4`, `ho_res["5"] = 9.94e-5` already at $r_c=10^{-10}$, while decisively rejecting `SpinCap` $J \le 2n-4$ at `0.209..0.885` and `dual_LB = 2.36e-3..4.40e-3`), **all four Regime-II candidates ($S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}$) and optimal combinations (`Combo_Opt`) genuinely converge inside `SpinCap_NoN1` through $n = 5$** (`ho_max = 2.20e-4` to $5.82e-4$, $|\theta|_{\max} \le 73.8$, `dual_LB = 3.60e-9` to $2.29\times 10^{-8}$). Meanwhile `NEG_Spin2_n2_viol` is cleanly separated and rejected by `SpinCap_NoN1` (`ho_max = 0.168`, `dual_LB = 1.68e-4`), and double-pole / single-pole controls (`NEG_DoublePole_n2`, `NEG_DoublePole_n4`) fail across all regimes (`dual_LB = 13.8` and `0.201..0.300`).

3. **6-Point $3\times 3$ Type II Positivity Closes $c < 0$ and Pinpoints Exact Surviving Windows (Prong 1B + 2A/2B/2C):**
   - Exact 110-digit $3\times 3$ Gram blocks for $|h^+ h^+\rangle,\, |h^+ \sigma_1\rangle,\, |h^+ \sigma_2^{(0)}\rangle$ (derived via `NMHV` $0^-1^-2^-3^+4^+5^+$ 6-point KLT residues) exhibit an exact **double Regge rank collapse**: Rank-1 at $J=2n-2$ ($|\det_{\text{rel}}| \le 4.99\times 10^{-111}$) and exact **Rank-2 at $J=2n-4$** ($|\det_{\text{rel}}| \le 8.31\times 10^{-111}$ at $(3,2),(4,4),(5,6)$).
   - Clarabel $3\times 3$ SDP proves that freezing 5-pt and 6-pt Type II amplitudes (`Regime I-A`) **strictly closes the entire negative half $c < 0$** across all 4 families (`[0.0, +c_max]`), preserving Rank-2 at $J=2n-4$ forces $c = 0$ for every individual family, and setting $\delta G_5 = 0$ (`Regime II-A`) requires $5.8\%\text{--}36.7\%$ 6-pt spectral inflation ($\kappa_{\min}$).
   - Only **two intrinsically 4D, positive-$c$, helicity-split windows** survive all multi-level Cauchy, $3\times 3$ 6-pt SDP, $4\times 4$ CEMZ shockwave, and Attack 1/BH-entropy checks:
     - **Window (i) — Parity-Split All-Plus Deformation (`VS + c_h H_3^{(2)}`):** Regge-safe positive-$c_h$ ($0 < c_h \le 10$ on `FW-B`, failing `FW-B` at $c_h = 20$ with $-2.059\times 10^{-2}$; inside $c_h \le 11.19$ Type II $D4_s$ window; inside all 3 Attack 1 corners; BH ceiling $0.9100\,M_{\text{Pl,std}}$ at $\rho_{\max}=2.0$ and $0.3520\,M_{\text{Pl,std}}$ at Moonshot 1 $\rho_{\max}=1.0$). **MHV/KLT 5-Pt Exclusion (Prong 2C, Catch C1):** forces an uncanceled $1/[12]$ pole in $M_5(1^-2^+3^+4^+5^+)$ (`0.03527` at $c_h = 4$), excluding any holomorphic MHV/KLT-like `[12]=0` pole-free 5-point completion while remaining open as a non-MHV 5-point deformation unless higher-point UV physics forbids `[12]=0` poles.
     - **Window (ii) — Pure $h=0$ Massive Single-Minus Deformation (`Heterotic + c_g (stu)^2 S_{2,4}`):** Positive $0 < c_g \le 2.5455$ (`I-A` & `D4_s`), $h=0$ (CEMZ-safe $+9.435\times 10^{-3}$ on $\operatorname{Im}(s)=1.0$ and $+7.658\times 10^{-4}$ on `FW-B`; inside all 3 Attack 1 corners; BH ceiling $0.9023\,M_{\text{Pl,std}}$ at $\rho_{\max}=2.0$ and $0.3520\,M_{\text{Pl,std}}$ at $\rho_{\max}=1.0$). **MHV/KLT 5-Pt Exclusion & Heterotic Spin-Cap Matching (Prong 2C, Catches C1 & C2):** forces an uncanceled $1/[12]$ pole in $M_5(1^-2^-3^+4^+5^+)$ (`0.44833` at $c_g = 0.5$) — excluding holomorphic MHV/KLT `[12]=0` pole-free completions rather than proving an unconditional 4D non-MHV UV no-go — while `(stu)^2 S_{2,4}` has exact scalar polynomial degree $\deg_z = 2n$, **matching Heterotic's own $0^+$ scalar spin cap $J_{\max}^{\text{Het}}(0^+) = 2n$** and exceeding only Type II VS's $2n-2$ cap by $+2$.

---

## Baseline Replication & Verification Gate

- **Moonshot 2 Baseline Controls (`common_bridgeC.verify_moonshot2_baseline_controls(dps=80)`):** Replicated $g_0^{\text{VS,II}} = 2\zeta(3) = 2.4041138$, $g_0^{\text{Het}} = 3.4041138$, $g_0^{\text{Bos}} = 5.4041138$, exact `W_{12|345} * tr_5` Einstein-Hilbert identity (`rel_err < 1e-35`), 2x2 Type II Gram Rank-1 saturation (`max_leading_det_rel < 1e-95`), Heterotic $n=1\dots 6$ positivity (`>= -1e-14`), and Moonshot 2's **Bosonic $n=1, J=4$ Rank-1 `2.32e-80` control** (`< 1e-75`).
- **Automated Test Suite (`pytest -v`):** All tests in [test_bridgeC.py](test_bridgeC.py) pass (`100%`) covering Moonshot 2 controls, Prongs 1A/1B/2A/2B/2C invariants (including Heterotic `deg_z = 2n` spin-cap parity and Catch C1/C2 scope checks), zero NaNs/Infs across all 5 JSON artifacts, banned-token absence, and `/opt/homebrew/bin/pdffonts` Arial-only verification on all 4 PDFs.

---

## 1. Prong 1A: Hardened Multi-Level ($n=2,3,4,5$) Regime-II Cauchy Bootstrap

To remove Moonshot 2's $n \le 2$ truncation loophole, [prong1a_multilevel_cauchy.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-C-Last-Non-String-Verdict-Researcher-self-35d3f2f1/exploratory/toe_bridges/bridgeC_last_nonstring_verdict/prong1a_multilevel_cauchy.py) constructs an exact symmetric $D_{n,m} = D_{m,n}$ double-pole basis across all exact levels $n, m \le n_{\text{exact}} \in \{3, 4, 5\}$ in all three orbits (`D_mm_pp`, `D_mp_pp`, `D_mp_mp`), paired with $O_{pp}/O_{mp}$ orbit-split $m > n_{\text{exact}}$ dispersive subchannel tails, symmetric complex 2-hop crossing subtraction around 4 safe anchors ($\eta = 0.85$), and exact 9-channel non-$(12)$ holomorphic boundary constraints. After passing the local $n_{\text{exact}}=4$ positive gate (`8.26e-4 < 1e-3`), [modal_bridgeC_workers.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-C-Last-Non-String-Verdict-Researcher-self-35d3f2f1/exploratory/toe_bridges/bridgeC_last_nonstring_verdict/modal_bridgeC_workers.py) executed all 12 `(n_exact, regime)` systems on 16-vCPU/64GB Modal CPU workers (`1521.31s` wall clock; `prong1a_multilevel_cauchy_results.json`).

### 1.1 Mandatory Positive Control Gate (`VS_minus_EH`) & Negative Controls

| System ($n_{\text{exact}}$, Regime) | Cols / Rows (Ratio) | Rank ($r_c=10^{-10}$ / $10^{-12}$) | `HO_bnd` ($r_c=10^{-10}$ / $10^{-12}$) | `HO_crs` ($r_c=10^{-12}$) | `HO_res4` ($r_c=10^{-10}$ / $10^{-12}$) | `HO_res5` ($r_c=10^{-10}$ / $10^{-12}$) | Dual $L_\infty$ LB |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $n=4$, `FullDegen_AllowN1` | `8856 / 13552 (1.53)` | `3591 / 4637` | `1.05e-4 / 1.62e-4` | `5.41e-4` | `8.26e-4 / 6.28e-4` | `—` | `3.18e-7` |
| $n=5$, `FullDegen_AllowN1` | `15630 / 18982 (1.21)` | `4292 / 5694` | `1.23e-3 / 3.18e-4` | `2.67e-4` | `1.38e-4 / 2.21e-5` | `9.94e-5 / 1.74e-5` | `1.27e-7` |
| $n=4$, `SpinCap_AllowN1` | `5127 / 13552 (2.64)` | `2923 / 3676` | `2.55e-2 / 2.06e-2` | `2.13e-1` | `8.28e-2 / 8.85e-1` | `—` | **`4.40e-3` (REJECT)** |
| $n=5$, `SpinCap_AllowN1` | `8820 / 18982 (2.15)` | `3603 / 4676` | `8.76e-2 / 1.62e-2` | `1.38e-1` | `1.49e-2 / 4.55e-2` | `3.93e-2 / 2.40e-2` | **`2.36e-3` (REJECT)** |
| $n=5$, `FullDegen_NoN1` | `13956 / 18982 (1.36)` | `3706 / 5019` | `2.51e+0 / 4.24e+0` | `8.90e-1` | `1.05e-1 / 5.63e-1` | `1.77e-1 / 3.76e-1` | **`2.60e-1` (REJECT)** |

*(Note: at `n=5 FullDegen_AllowN1`, $r_c = 10^{-10}$ already gave `ho_res4 = 1.38e-4`, `ho_res5 = 9.94e-5`, and `ho_crs = 4.37e-4` with `ho_bnd = 1.23e-3` at rank 4292 because $n_{\text{exact}}=5$ used $dt_e=dt_o=1$; including valid polynomial modes down to $r_c = 10^{-12}$ with tame $|\theta|_{\max} = 138.2$ passes **every** metric at `3.93e-4`.)*

Negative controls fail sharply in `n=5`: `NEG_DoublePole_n2` gives `dual_LB = 13.7–13.8` across all regimes; `NEG_DoublePole_n4` gives `dual_LB = 0.201–0.300`; `NEG_SinglePole_n2` gives `ho_bnd = 1.07e-2` (`FullDegen_AllowN1`), `dual_LB = 2.16e-6–9.82e-5`; and `NEG_Spin2_n2_viol` fits `FullDegen_NoN1` (`ho_max = 1.16e-4`, `dual_LB = 1.61e-8`) while being decisively **rejected by `SpinCap_NoN1`** (`ho_max = 0.168`, `dual_LB = 1.68e-4`).

### 1.2 Regime-II Candidates & Arbitrary Combinations at $n_{\text{exact}}=5$ (`SpinCap_NoN1`, $J \le 2n-4$)

(`cols / rows = 7498 / 18982`, overdetermination ratio `2.53`; rank `3133` at $r_c=10^{-10}$ and `4112` at $r_c=10^{-12}$.)

| Target | $|\theta|_{\max}$ ($r_c=10^{-10}$ / $10^{-12}$) | `in_max` ($r_c=10^{-10}$ / $10^{-12}$) | `HO_bnd` ($r_c=10^{-12}$) | `HO_crs` ($r_c=10^{-12}$) | `HO_res4` / `HO_res5` ($r_c=10^{-12}$) | Dual $L_\infty$ LB |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $S_{2,4}$ | `0.70 / 13.19` | `3.22e-5 / 7.39e-6` | `3.95e-5` | `5.97e-7` | `1.17e-4 / 2.20e-4` | `3.60e-9` |
| $H_1^{(2)}$ | `0.50 / 8.52` | `3.43e-5 / 1.10e-5` | `1.96e-5` | `2.50e-6` | `2.07e-4 / 3.27e-4` | `4.67e-9` |
| $H_2^{(2)}$ | `0.33 / 32.17` | `5.42e-5 / 1.58e-5` | `1.79e-4` | `5.81e-6` | `1.37e-4 / 2.79e-4` | `8.61e-9` |
| $H_3^{(2)}$ | `0.73 / 73.84` | `3.44e-5 / 3.59e-5` | `3.18e-4` | `2.86e-5` | `4.84e-4 / 5.82e-4` | `2.29e-8` |
| `Combo_Opt_S24_H123` | `0.17 / 0.64` | `5.04e-5 / 6.49e-6` (`sv_min = 2.02e-8`) | `9.19e-6` | `7.47e-7` | `6.21e-5 / 7.48e-5` | `2.42e-10` |

![Prong 1A Multi-Level Cauchy Bootstrap](figures/fig1_multilevel_cauchy_n2_to_n5.png)
*Figure 1: Prong 1A multi-level ($n \le 5$) symmetric Cauchy bootstrap confirming `< 1e-3` Positive Control Gate (`VS - EH` in `FullDegen_AllowN1`), sharp rejection of `SpinCap` (`J <= 2n-4`) and `NEG_Spin2_n2_viol`, and genuine $n \le 5$ `SpinCap_NoN1` convergence for $S_{2,4}$, $H_1^{(2)}$, $H_2^{(2)}$, $H_3^{(2)}$, and `Combo_Opt`.*

---

## 2. Prong 1B: 110-Digit $3\times 3$ 6-Point Type II Gram Positivity & Clarabel SDP Closure

In [prong1b_3x3_gram_6pt.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-C-Last-Non-String-Verdict-Researcher-self-35d3f2f1/exploratory/toe_bridges/bridgeC_last_nonstring_verdict/prong1b_3x3_gram_6pt.py), we derived the exact 6-point Type II KLT triple-pole matrices across $|h^+h^+\rangle,\, |h^+\sigma_1\rangle,\, |h^+\sigma_2^{(0)}\rangle$ from the `NMHV` $0^-1^-2^-3^+4^+5^+$ amplitude (`6-pt` Berends-Giele YM cross-checked to `2.1e-39`) and solved exact Clarabel $3\times 3$ SDPs (`prong1b_3x3_gram_6pt_results.json`):

- **110-Digit Exact $3\times 3$ Regge Collapse ($n=2\text{--}5$):** Leading Regge $J = 2n-2$ is exact **Rank-1** ($|\det_{\text{rel}}| \le 4.99\times 10^{-111}$); next-to-leading Regge $J = 2n-4$ is exact **Rank-2** ($|\det_{\text{rel}}| \le 8.31\times 10^{-111}$ at $(3,2),(4,4),(5,6)$); and all lower spins $J \le 2n-6$ are strictly positive **Rank-3** ($\lambda_{\min} \ge 1.2140$).
- **Clarabel $3\times 3$ SDP Closure:**
  - `Regime I-A` (frozen 5-pt & 6-pt Type II couplings): Because $J = 2n-4$ carries an exact Type II zero mode $u_0$ with $|u_0[0]| \in [0.303, 0.631]$ and $\delta G_{11} > 0$, **the entire negative half $c < 0$ is strictly closed** across all 4 families: `S_{2,4} in [0.0, 2.5455]`, `H_1^{(2)} in [0.0, 3.6296]`, `H_2^{(2)} in [0.0, 6.3226]`, `H_3^{(2)} in [0.0, 11.4800]` ($n \le 5$; `11.1875` through $n \le 10$). Preserving Rank-2 collapses every individual family to $c = 0$, leaving only a 1D alternating-sign 4-family ray (`t in [-65.016, 37.966]`, `sv = [0.3081, 0.01534, 0.000336]`).
  - `Regime I-B` (free 5-pt $\delta G_{12}, \delta G_{13}$): Reopens negative $c$ back to exact $D4_s$ intervals (`[-3.2622, 2.5455]` for $S_{2,4}$, `[-10.0, c_max]` for $H_k^{(2)}$), and unconstrained 4-family combinations can reach $L_1 = 139.85$.
  - `Regime II-A` ($\delta G_5 = 0$, free 6-pt inflation): Any $c < 0$ forces mandatory 6-pt spectral inflation $\kappa_{\min} = 1.0580 / 1.1118$ (`S_{2,4}`), $1.1736 / 1.3665$ (`H_1`), $1.1401 / 1.2872$ (`H_2`), $1.1084 / 1.2166$ (`H_3`) at $(0.5, 0.9)\,c_{\min}$.

![Prong 1B 3x3 6-Point Gram and Clarabel SDP](figures/fig2_3x3_gram_6pt_sdp_closure.png)
*Figure 2: Prong 1B exact 110-digit $3\times 3$ 6-point Type II Gram Rank-1 ($J=2n-2$) and Rank-2 ($J=2n-4$) collapse (left) and Clarabel SDP closure of all negative-$c$ deformations in Regime I-A plus mandatory 6-pt $\kappa_{\min}$ inflation in Regime II-A (right).*

---

## 3. Prong 2A: CEMZ Polarization Shockwave Causality Audit

Using [prong2a_cemz_shockwave.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-C-Last-Non-String-Verdict-Researcher-self-35d3f2f1/exploratory/toe_bridges/bridgeC_last_nonstring_verdict/prong2a_cemz_shockwave.py) (`192` vs `256` Hankel aliasing error `1.324e-11`, `b in [0.2/M, 20/M]`, `s in [1.5, 100]M^2`, both $\operatorname{Im}(s)=1.0$ exact sums and finite-width `FW-B` $c_\Gamma = 0.15$; `prong2a_cemz_shockwave_results.json`):

| Audited Model | $\min \lambda_{\min}^{4\times 4}$ ($\operatorname{Im}=1.0$) | Worst $(s, b)$ ($\operatorname{Im}=1.0$) | $\min \lambda_{\min}^{4\times 4}$ (`FW-B`) | CEMZ Verdict |
| :--- | :--- | :--- | :--- | :--- |
| `Ctrl_VS_typeII` | `+1.1363e-02` (`+1.6529e-02` for $b\ge 0.5$) | `(42.5, 0.2)` | `+4.3565e-03` | **PASS** |
| `Ctrl_VS_heterotic` | `+9.4348e-03` (`+1.6521e-02` for $b\ge 0.5$) | `(42.5, 0.2)` | `+7.6583e-04` | **PASS** |
| `NegCtrl_Pure_GR_plus_R3_a3_0.65` | **`-1.1483e+01`** | `(100.0, 0.8)` | **`-2.2469e-01`** | **FAIL** |
| `Win1_ReggeSafe_VS_5H3_4H3` / `10H3` | `+1.0794e-02` / `+1.0731e-02` | `(42.5, 0.2)` | `+3.5704e-03` (`10H3`) | **PASS ($c_h \le 10$; FAILS `20H3` `FW-B` `-2.059e-02`)** |
| `Win1_Literal_VS_5H3_0.6_4H3` | **`-9.5100e-02`** | `(42.5, 0.2)` | **`-1.0503e-01`** | **FAIL** (literal $-1/stu$ shifts acausal) |
| `Win2_Het_0.5gS24_h0` / `3.25gS24_h0` | `+9.4348e-03` | `(42.5, 0.2)` | `+7.6583e-04` | **PASS** (pure $h=0$) |
| `Win2_Het_Literal_0.2gS24_h0.5` | **`-7.9774e-02`** | `(42.5, 0.2)` | **`-9.2777e-02`** | **FAIL** |
| `Win3_Bosonic_ReggeSafe_a3_0.65` | **`-1.2744e-02`** | **`(4.5, 10.0)`** | **`-6.0022e-03`** | **FAIL** (even when Regge-safe!) |
| `Win3_Bosonic_Literal_a3_0.65` | **`-8.2244e-02`** | `(42.5, 0.2)` | **`-9.7750e-02`** | **FAIL** |

![Prong 2A CEMZ 4x4 Polarization Shockwave Causality](figures/fig3_cemz_shockwave_causality.png)
*Figure 3: Exact $4\times 4$ CEMZ shockwave causality audit showing everywhere-positive eigenvalues for Type II VS (left), the macroscopic acausal cell $\lambda_{\min} = -0.0127$ at $(s=4.5, b=10.0)$ in Regge-safe Window 3 Bosonic $R^3$ ($a_3=0.65$, center), and the full $\operatorname{Im}(s)=1.0$ and `FW-B` eigenvalue comparison (right).*

---

## 4. Prongs 2B & 2C: Attack 1/2/4 Black-Hole Entropy Compatibility & 5-Point $[12]=0$ Audit

### 4.1 EFT Islands, BH Absorption, and Moonshot 1 Greyzone Ceilings ([prong2b_bh_greyzone_compat.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-C-Last-Non-String-Verdict-Researcher-self-35d3f2f1/exploratory/toe_bridges/bridgeC_last_nonstring_verdict/prong2b_bh_greyzone_compat.py))

- **Zero-Truncation Attack 1 ($R=10/12$):** `std` ($a_3 \le 2.7462, |f_0| \lesssim 5.07, g_0 \le 34.5472$), `pg_gap4` ($a_3 \le 1.6866, f_0 \in [-0.6376, 0.6260], g_0 \le 9.1736$), `no_j0` ($a_3 \le 1.1265, f_0 \in [-0.3176, 0.3219], g_0(a_3=0.65) \in [0.5928, 5.1256]$).
- `Ctrl_VS_typeII`, `Ctrl_VS_heterotic`, `Win1_PureAllPlus_VS_10H3`, `Win1_ReggeSafe_VS_5H3_4H3`, and `Win2_Het_0.5gS24_h0` lie strictly inside **all three** Attack 1 corners, whereas `NegCtrl_GR_R3_a3_0.65` fails all three, `Win3_Bosonic_ReggeSafe_a3_0.65` fails **both** `pg_gap4` and `no_j0` (`g0max_margin = -0.21766`), and all literal $-1/(stu)$ windows fail `pg_gap4` & `no_j0`.
- **Attack 2 Pinned BH Ceilings (`r_min=0.84, beta=0.84, c_BH=0.5`):** At $\rho_{\max} = 2.0$, $M_{\max}/M_{\text{Pl,std}} = 0.91001$ (`Ctrl_VS_typeII`, `Win1_VS_5H3`), $0.90232$ (`Win2_Het_gS24`), and $0.88935$ (`Win3_Bosonic_a3_0.65`). In Moonshot 1's absorptive greyzone ($\rho_{\max} = 1.0$), all four cap uniformly at $M_{\max}/M_{\text{Pl,std}} = \mathbf{0.35198}$ ($1.76454\,M_{\text{Pl,red}}$). Attack 4 non-projective BH bounds (`k_2=0.5..5.0`) span `g0_max = 365.2 -> 117.7` (`LP48`) and `228.7 -> 87.4` (`SOCP32`).

### 4.2 40-Digit 5-Point $[12]=0$ Anti-Holomorphic Pole & Scalar Regge Audit ([prong2c_5pt_antiholo_crossing.py](prong2c_5pt_antiholo_crossing.py))

- **Exact 5-Point String Controls (`antiholo_12_controls` & `holo_34_controls`):** Along $[12]=\epsilon \to 0$ ($\langle 12 \rangle \sim O(1)$), EH and Type II VS have **zero $1/[12]$ pole** ($10\times$ scaling ratio `1.000008` and `0.999959`), whereas along $\langle 34 \rangle = \epsilon \to 0$ they scale exactly as $1/\epsilon$ (`9.99956` and `10.01090`), and along $\langle 12 \rangle = \epsilon \to 0$ they vanish as $\epsilon^7$ (`1.0000e-07` per $10\times$).
- **Forced $[12]=0$ Factorization Poles Across Non-10D Windows (Catch C1 Scope Distinction):** While `Ctrl_Pure_EH`, `Ctrl_VS_typeII`, and `Ctrl_VS_heterotic` give `0.0` in both $1^-2^-3^+4^+5^+$ and $1^-2^+3^+4^+5^+$, **every surviving non-10D window forces uncanceled $1/[12]$ poles**:
  - `Win1_ReggeSafe_VS_5H3_c4`: `0.0` in `mmppp`, **`0.03527`** in `mpppp` (`Win1_Literal`: `1.2432`).
  - `Win2_Het_0.5gS24_h0`: **`0.44833`** in `mmppp`, `0.0` in `mpppp` (`Win2_Literal`: `0.17933` / `1.52455`).
  - `Win3_Bosonic_ReggeSafe_a3_0.65`: **`9.81625`** in `mmppp` and **`1.32873`** in `mpppp` (`Win3_Literal`: `8.6032` / `2.2536`).
  - **Catch C1 (MHV/KLT 5-pt Exclusion vs Unconditional 4D Non-MHV UV No-Go):** Forcing a nonzero `[12]=0` collinear factorization pole cleanly excludes all non-10D windows from any holomorphic MHV / Type II / Heterotic KLT 5-point completion (where $M_5^{\text{MHV}}$ vanishes smoothly as $[12] \to 0$ without a $1/[12]$ pole). However, this `[12]=0` test is **not** an unconditional 4D non-MHV UV no-go theorem, because general non-MHV 4D completions (including bosonic string theory and 1-loop pure gravity) carry physical $1/[12]$ factorization poles through $M_3(1^-2^-P^-) \times M_4(P^+3^+4^+5^+)$ or $M_3^{\text{EH}}(1^-2^{\pm}P^{\mp}) \times M_4(P^{\pm}3^+4^+5^+)$.
- **Scalar Regge Spin Cap Matching Heterotic vs Type II VS (Catch C2 Correction):** Evaluating Heterotic's exact scalar residue $f_{\text{Het}}$ alongside $f_{\text{VS}}$ and $(stu)^2 S_{2,4}$ at $s_{34} = n \in \{2, 3, 4\}$ (`massive_subpole_spin_check`) confirms `scalar_deg_z_S24_stu2 = scalar_deg_z_Het = 2n` (`4, 6, 8`, `gs24_exceeds_het_scalar_deg = False`, matching Heterotic's own $0^+$ spin cap `het_allowed_Jmax_0p = 2n`), while exceeding Type II VS's scalar degree `scalar_deg_z_VS = 2n - 2` (`2, 4, 6`, `vs_allowed_Jmax_0p = 2n - 2`, `gs24_exceeds_vs_scalar_deg = True`) by $+2$. This explains why `Heterotic + c_g (stu)^2 S_{2,4}` stays PSD through high $n$ without introducing a spinning-pole excess over Heterotic's own $J_{\max}(0^+) = 2n$ bound.
- **Spurious Collinear Singularities:** A $\sigma_2^2$ prefactor (as tested against $H_3^{(2)}$ in `spurious_P3_pole_test`) leaves a non-vanishing finite residue `4.3035e-6` as $s_{45} \to 0$ (no $1/\langle P3\rangle$ divergence because $s_{P3}=s_{45}$ cancels the spinor phase), whereas $(stu)^2$ cancels it as $O(\delta^2)$ (`2.028e-9 -> 2.293e-11 -> 2.322e-13`).

![Prong 2B and 2C Black Hole Islands and 5-Pt [12]=0 Audit](figures/fig4_bh_greyzone_and_5pt_crossing.png)
*Figure 4: Attack 1 EFT corners `(a_3, f_0)` excluding Window 3 Bosonic $R^3$ (`pg_gap4` & `no_j0`) with pinned BH / Moonshot 1 UV cutoff ceilings inset (left), alongside exact 5-point $[12]=0$ anti-holomorphic factorization residues proving zero $1/[12]$ poles in 10D string controls versus forced non-zero $[12]=0$ poles in Windows 1, 2, and 3 (right).*
