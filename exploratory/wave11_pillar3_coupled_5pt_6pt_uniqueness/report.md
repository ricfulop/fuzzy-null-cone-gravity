# Wave 11 Pillar 3: Closing Wall 1's Final Two Loopholes via $n=6$ Multi-Spin & Coupled 5-Point Crossing-Soft 6-Point Bootstrap

## Executive Summary

Wave 11 Pillar 3 closes or dramatically tightens the final two loopholes left open by Wave 10 Pillar 1 on Wall 1 of the fixed-$G$ 4D tree-level graviton S-matrix bootstrap (`Regime I-A` simultaneous 4D non-string combinations and `Regime I-B` finite 5-point mixing), using **$0 GPU** on local CPU:

1. **Prong 1 — Simultaneous 4D Non-String Polytope Shrinks $2750.86\times$ under $n=6$, $m\le 5$, Odd-$\lambda$ & Higher-Spin (`J<=6`) Constraints (`Regime I-A`):**
   - Expanding the 110–115 digit 6-point Type II Virasoro–Shapiro (VS) Gram basis beyond Wave 10's $(n\le 5, J\in\{0,2\}, \text{even }\lambda)$ sector reveals new rank-null locks at $(n=6, J=2,4,6,8,10)$ and transverse null-locked halfspaces.
   - Under spectral positivity $J\ge 0$, the 4D feasible polytope volume in $(S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)})$ collapses from **$217.5261$ (`Tier 0`, 68 vertices) to $0.07907556$ (`Tier 2b`, 31 vertices) — a $2750.86\times$ reduction** (LP vs equilibrated Clarabel SDP max relative discrepancy **$1.39 \times 10^{-10}$**). The 4D coordinate bounding box collapses **$356.62\times$** ($279{,}830.27 \to 784.68$) and the $L_2$ radius drops **$4.08\times$** ($54.1587 \to 13.2813$), restricting:
     $$S_{2,4} \in [-1.766504, +0.336168], \quad H_1^{(2)} \in [-0.471970, +7.103963], \quad H_2^{(2)} \in [-9.902639, 0], \quad H_3^{(2)} \in [0, +4.974298].$$
   - Under pure massive spin-$2$ exchange ($J\ge 2$), where Wave 10 left $H_1, H_2$ hitting the artificial $[-100,+100]$ LP box, adding $n=6, m\le 5$ closes $S_{2,4} \in [-18.6815, +13.1398]$ and $H_1^{(2)} \in [-18.4479, +72.3186]$, shrinking the $J\ge 2$ 4D polytope volume **$9.27\times$** ($408{,}449.79 \to 44{,}061.94$).
   - **Active 3-Cluster Kinematics:** Below threshold at $n=4$ ($\lambda_{\mathrm{K\ddot{a}ll\acute{e}n}}(4,1,1)=0$), $\langle hh | P_J | \sigma_1^{(0)}\sigma_1^{(0)}\rangle = 0$ ($< 10^{-90}$); above threshold at $n=5$ ($\lambda_{\mathrm{K\ddot{a}ll\acute{e}n}}=5$) and $n=6$ ($\lambda_{\mathrm{K\ddot{a}ll\acute{e}n}}=12$), non-zero real partial waves open cleanly (e.g., $G_{hh,\sigma_1\sigma_1}^{(J=0)} = 2.2597\times 10^{-5}$ at $n=5$ and $6.5135\times 10^{-6}$ at $n=6$, decay-angle invariant to $8.68\times 10^{-67}$).

2. **Prong 2 — Coupling 5-Point Crossing Symmetry + Weinberg Soft Factorization Collapses 1D/2D `Regime I-B` by $> 2.35 \times 10^8\times$ and Stabilizes 4D:**
   - Wave 10's uncoupled ball $\|\delta v_{(n,J)}\|_2 \le \epsilon_5 \|v_{(n,J)}\|_2$ allowed $S_{2,4}$ to reopen to $0.229644$ at $\epsilon_5 = 10^{-2}$ (reproduced by our independent Clarabel negative control to $9.55\times 10^{-9}$ relative precision).
   - Replacing arbitrary $\delta v$ with physical $S_5$-crossing-symmetric 5-point perturbations coupled across all **18 Gram blocks ($n=3\dots 6, J\le 6$) + 222 background blocks ($n=2, 7\dots 16$)** — spanning soft-vanishing VS modulations (`Tier B`, rank 11/12) plus double-pole & spin-2 double-pole families (`Tier C`, rank 34/35) — keeps **1D $S_{2,4}$ collapsed to $\le 9.75 \times 10^{-10}$** (**$2.35 \times 10^8\times$ tighter** than Wave 10 at $\epsilon_5=1\%$) and **1D $H_3^{(2)}$ to $\le 1.17 \times 10^{-9}$**.
   - **Why Single-Block Coupling Fails:** Restricting `Tier C` to a single block $(n=4,J=2)$ reopens $S_{2,4}$ to $0.207270$ at $\epsilon_5=1\%$ via local $(n=4)$ double-pole modes, proving that simultaneous coupling across $n=3\dots 6$ is essential to defeat double-pole cancellations.
   - **Simultaneous 4D `Regime I-B` Robustness:** Under `Tier B` (soft-vanishing VS modulations, $\epsilon_5 \le 1\%$), the 4D box volume stays fixed at **$784.68$** (zero expansion); under full `Tier C` at $\epsilon_5=1\%$, the 4D box grows modestly by $+30.4\%$ overall ($784.68 \to 1023.29$, only $+6.86\%$ per coordinate), staying **$273\times$ smaller** than Wave 10's `Tier 0` box ($279{,}830.27$). Meanwhile, polynomial-DP Weinberg soft lifts (`use_A_poly=True`) collapse all 4 axes to $L_2 \le 1.21\times 10^{-8}$ at $\epsilon_5 = 10^{-2}$ and keep $S_{2,4}$ collapsed to $\le 7.62\times 10^{-10}$ even at $\epsilon_5 = 100.0$ because they cannot match the string null kernels across $n=3\dots 6$.
   - **7-Gate 18-Candidate Scorecard & 120-Digit EFT Wilson Bounds:** Upgrading Wave 10's 6-gate ledger with **Gate 5d (`Coupled 4D + 5-pt-Crossing-Soft 6-pt SDP`)** yields **3 surviving string completions** (`Pure_EH`, `TypeII_VS`, `Heterotic_KLT`) and **15 excluded candidates**. Relative deviations from `Type II VS` on $g_0$ ($D^4 R^4$) drop from $3.26\%$ (Wave 10 `Tier 0` 32-dir outer) to **$0.292\%$** (Prong 1 `Tier 2b` $J\ge 0$ exact) and **$0.312\%$** (Prong 2 `Coupled Tier C` at $\epsilon_5=1\%$).

3. **Formal Verification & Reproducibility (`$0` GPU):**
   - **8 `#print axioms`-checked main Lean 4.36.0 theorems (27 total `theorem` declarations)** in [wave11_pillar3_uniqueness_theorems.lean](wave11_pillar3_uniqueness_theorems.lean) compile offline (`Init`-only) with zero `sorry`, zero warnings, and axioms strictly within `{propext, Classical.choice, Quot.sound}`, certifying integer-grid Farkas 4D dual LP box bounds ($>355\times$ shrinkage on rounded literals), Schur-complement soft-crossing rigidity, zero-DP local EFT rigidity, and the 18-candidate 7-gate ledger.
   - **3 Arial-only vector/raster figure triplets** ([figures/](figures/)) pass embedded `pdffonts` (`ArialMT` / `Arial-BoldMT` only), `pdftotext` (`0 ???`), and visual inspection. All deliverables pass the offline `pytest` suite ([test_wave11_pillar3.py](test_wave11_pillar3.py)).

> **Regulator Scope & Honest Uncertainty (`AGENTS.md`):** Wave 11 Pillar 3 investigates Paper IV's tree-level 4D gravitational S-matrix bootstrap (`Type II VS`, `Heterotic KLT`, `Pure EH`). These stringy massive-tower regulators are distinct from the nonlinear regulators of Paper I and Paper II and are never equated with them. Moreover, fixed-point coupling and finite-truncation $n\le 6, m\le 5$ Gram SDPs exclude the probed deformation families rather than claiming an all-loops non-perturbative proof of uniqueness.

---

## Gate 0 Validation & Numerical Precision Audit

All multi-precision evaluations reuse Wave 10's cached 115-digit $n\le 5$ Type II VS grids and cache new $n=6$ ($m\le 5$), $n=4,5$ odd-$\lambda$, and $n=5,6$ 3-cluster grids in [cache_vs_6pt_w11_n6_115dps.json](cache_vs_6pt_w11_n6_115dps.json) via [w11_6pt_engine.py](w11_6pt_engine.py).

| Check | Measured Value | Threshold | Artifact |
| :--- | :---: | :---: | :--- |
| BCFW vs BG 6-pt Type II VS max rel diff (115 dps) | $1.80 \times 10^{-114}$ | $< 10^{-100}$ | [prong1_results.json](prong1_results.json) |
| Quad order convergence `(n6_m33, m44, m55)` | $\le 9.33 \times 10^{-106}$ | $< 10^{-95}$ | [prong1_results.json](prong1_results.json) |
| Chebyshev OOS 5-pt / 6-pt interp error | $1.01 \times 10^{-111}$ / $9.63 \times 10^{-106}$ | $< 10^{-90}$ | [prong1_results.json](prong1_results.json) |
| Signed Wigner swap asymmetry $(cn_1 \mid cn_2)$ | $9.98 \times 10^{-107}$ | $< 10^{-95}$ | [prong1_results.json](prong1_results.json) |
| Prong 1 Gram symmetry & min PSD eigenvalue | $1.23 \times 10^{-108}$ / $-1.15 \times 10^{-104}$ | $< 10^{-95}$ / $\ge -10^{-90}$ | [prong1_results.json](prong1_results.json) |
| HiGHS LP vs Clarabel SDP max rel discrepancy | $1.39 \times 10^{-10}$ | $< 10^{-8}$ | [prong1_results.json](prong1_results.json) |
| Weinberg $S^{(0)}$ (`Pure_EH`) & $S^{(0)}+S^{(1)}$ (`TypeII_VS`) | $2.68 \times 10^{-96}$ / $2.26 \times 10^{-96}$ | $< 10^{-90}$ | [prong2_results.json](prong2_results.json) |
| Weinberg $S^{(0)}$ on `S24, H1..H3` lifts (`eps=1e-91`) | $1.42 \times 10^{-91}$ | $< 10^{-88}$ | [prong2_results.json](prong2_results.json) |
| Exact $S_5$ (120 perms) & $S_2\times S_3$ (12 perms) symmetry | $2.99 \times 10^{-125}$ / $1.48 \times 10^{-126}$ | $< 10^{-100}$ | [prong2_results.json](prong2_results.json) |
| `Tier B` soft-vanishing (`eps=1e-55`) & local EFT DP residue | $6.26 \times 10^{-116}$ / $3.56 \times 10^{-107}$ | $< 10^{-100}$ | [prong2_results.json](prong2_results.json) |
| 40-family 5-pt DP OOS Chebyshev error ($n=3\dots 6$) | $8.06 \times 10^{-104}$ | $< 10^{-95}$ | [prong2_results.json](prong2_results.json) |
| Prong 2 Clarabel SDP vs linearized KKT SOCP ($\epsilon_5\le 10^{-4}$) | $2.76 \times 10^{-6}$ | $< 10^{-4}$ | [prong2_results.json](prong2_results.json) |

During Gate 0 validation we diagnosed and fixed four root-cause issues documented in [decisions.tsv](decisions.tsv):
1. Odd-$(h_1-h_2)$ Wigner matrix elements carry $(-1)^{h_1-h_2}$ under vertex swap; adding this phase restored exact Gram symmetry ($1.23\times 10^{-108}$).
2. Raising `QUAD_SPEC[3]` from `(6, 8)` to `(6, 10)` removed $|\lambda|=4$ aliasing at $m=3$.
3. Stale cached `.pyc` bytecode in `sprint2_nonklt_5pt` for `core_5pt_mp.tr5_mp` line 428 loaded `[tlams[3], lams[0]]` instead of source line 428's `[tlams[3], tlams[0]]` (caught cleanly by the 120-perm Gate 0 test), and `M_5^{EH}` introduces $1/s_{03}$ collinear poles on $(n,m)$ double poles; replacing both with exact `tr5_exact` ($tr_5^2 = e_4/5$ to $10^{-52}$) and $P_{12|345}$-modulated lifts achieved $8.06\times 10^{-104}$ OOS accuracy.
4. Two-panel Gauss-Legendre + power-series evaluation of $_3F_2(1)$ at 180 dps lifted Weinberg $S^{(0)}+S^{(1)}$ factorization on `Type II VS` from $10^{-12}$ to $2.26\times 10^{-96}$.

---

## Prong 1: Simultaneous 4D Non-String Polytope Shrinkage (`n=6`, Odd-$\lambda$, Higher-Spin)

Executed via [prong1_n6_oddlam_4d_polytope.py](prong1_n6_oddlam_4d_polytope.py) (`63.03s` CPU wall time after caching):

| Tier | Description | $J\ge 0$ 4D Vol (Verts) | $J\ge 0$ Box Vol | $J\ge 0$ Max $L_2$ | $J\ge 2$ 4D Vol (Verts) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `Tier 0` | Wave 10 $n\le 5$ ($J\in\{0,2\}$, even $\lambda$) | $217.5261$ ($68$) | $279{,}830.27$ | $54.1587$ | $408{,}449.79$ ($186$) |
| `Tier 1` | $+$ higher $J\in\{3,4,6\}$ & odd $\lambda$ ($n\le 5$) | $217.5261$ ($68$) | $279{,}830.27$ | $54.1587$ | $408{,}449.79$ ($186$) |
| `Tier 2a` | $+$ $n=6, m\le 4$ Gram blocks | $128.5929$ ($61$) | $147{,}416.77$ | $47.2226$ | $57{,}379.88$ ($49$) |
| `Tier 2b` | $+$ $n=6, m\le 5$ Gram blocks | **$0.07907556$ ($31$)** | **$784.68$** | **$13.2813$** | **$44{,}061.94$ ($36$)** |
| **Collapse** | **`Tier 0` $\to$ `Tier 2b` Factor** | **$2750.86\times$** | **$356.62\times$** | **$4.08\times$** | **$9.27\times$** |

Key structural mechanism: Adding odd-$\lambda$ and $J\in\{3,4,6\}$ at $n\le 5$ (`Tier 1`) does not cut the $J\ge 0$ feasible region because odd-helicity channels vanish at parity-even $|hh\rangle$ external projections, whereas `(n=6, m=5)` activates a brand-new null-locked halfspace at `(n=6, J=2)` (`d = [-0.00705, -0.03571, -0.18110, -0.13129]`, plus `(6, 4)` and `(6, 6)`) that slices transversely across the `n<=5` cone. Under $J\ge 2$, the box volume shrinks **$14.14\times$** ($2.294\times 10^8 \to 1.622\times 10^7$), eliminating the artificial $[-100,+100]$ boundary on $S_{2,4}$, $H_1^{(2)}$, and $H_3^{(2)}$ ($H_2^{(2)}$ retains $-100.0$ lower endpoint at $J\ge 2$ only).

![Prong 1 4D Polytope Collapse](figures/fig1_4d_polytope_collapse_n6_oddlam.png)

---

## Prong 2: Coupled 5-Point Crossing + Weinberg Soft 6-Point SDP (`Regime I-B`)

Executed via [prong2_coupled_5pt_crossing_soft_sdp.py](prong2_coupled_5pt_crossing_soft_sdp.py) (`110.02s` total CPU wall time across all Gate 0 checks, parallel 110-dps 5-pt basis builds, 18 coupled blocks, 222 background blocks, 1D/2D/4D SDPs, and parallel 135-dps Wilson extractions):

### 1. Negative Control vs Coupled 1D Collapse
Releasing the linear coupling on `(n=4, J=2 min7x7)` exactly reproduces Wave 10's uncoupled `Regime I-B` $S_{2,4}$ bounds (`rel_diff <= 9.55e-9`), while coupling across all $n=3\dots 6$ collapses 1D $S_{2,4}$ and $H_3^{(2)}$ by more than **8 orders of magnitude**:

| $\epsilon_5$ Budget | Wave 10 Uncoupled $S_{2,4}$ UB | Single `(4,2)` Block `Tier C` $S_{2,4}$ | Coupled $n=3\dots 6$ `Tier B` (11 modes) $S_{2,4}$ | Coupled $n=3\dots 6$ `Tier C` (34 modes) $S_{2,4}$ | Tightening (`Wave 10 / Tier C`) | Coupled `Tier C` $H_3^{(2)}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0$ | $0$ | $0$ | $\le 1.38 \times 10^{-11}$ | $\le 1.56 \times 10^{-12}$ | — | $\le 3.59 \times 10^{-12}$ |
| $10^{-4}$ | $0.0031914$ | $0.0021489$ | $1.50 \times 10^{-8}$ | $7.89 \times 10^{-11}$ | **$4.04 \times 10^7\times$** | $9.27 \times 10^{-10}$ |
| $10^{-3}$ | $0.0265625$ | $0.0213932$ | $1.45 \times 10^{-8}$ | $5.27 \times 10^{-11}$ | **$5.04 \times 10^8\times$** | $4.05 \times 10^{-10}$ |
| $10^{-2}$ | $0.2296438$ | $0.2072700$ | $3.83 \times 10^{-8}$ | $9.75 \times 10^{-10}$ | **$2.35 \times 10^8\times$** | $1.17 \times 10^{-9}$ |

In 2D `(S_{2,4}, H_3^{(2)})`, max $L_2$ radius stays $\le 2.76 \times 10^{-7}$ (`Tier B`) and $\le 9.19 \times 10^{-7}$ (`Tier C`) across all $\epsilon_5 \le 10^{-2}$.

### 2. Simultaneous 4D Coupled `Regime I-B` & 120-Digit EFT Wilson Precision

| Coupled 4D Tier ($\epsilon_5$) | $S_{2,4}$ Range | $H_3^{(2)}$ Range | Box Vol | 32-Dir Outer 4D Vol | Max $g_0$ Shift vs `TypeII_VS` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Tier A` (`b=0, eps_5=0`) | $[-1.76650, +0.33617]$ | $[0, +4.97430]$ | $784.68$ | $24.5903$ | $0.292\%$ (`Prong 1 Tier 2b`) |
| `Tier B` (VS-mod, $\epsilon_5=10^{-2}$) | $[-1.76650, +0.33617]$ | $[0, +4.97430]$ | $784.68$ | $24.5903$ | $0.292\%$ |
| `Tier C` (Full 34 modes, $10^{-4}$) | $[-1.76778, +0.33641]$ | $[0, +4.97791]$ | $786.95$ | $24.6617$ | $0.292\%$ |
| `Tier C` (Full 34 modes, $10^{-3}$) | $[-1.77925, +0.33859]$ | $[0, +5.01018]$ | $807.56$ | $25.3075$ | $0.294\%$ |
| `Tier C` (Full 34 modes, $10^{-2}$) | $[-1.88774, +0.35924]$ | $[0, +5.31568]$ | $1023.29$ | $32.0682$ | $0.312\%$ |
| `Tier C + A_poly` ($\epsilon_5=10^{-2}$) | $|S_{2,4}| \le 7.92 \times 10^{-9}$ | $|H_3^{(2)}| \le 1.35 \times 10^{-12}$ | $0.00$ | collapsed ($L_2 \le 1.21\times 10^{-8}$) | $0.0\%$ |

Note on Wilson conventions: Wave 10's `prong2_nonlinear_eft_uniqueness.py` line 519 evaluated `eval_Skm_mp(s, t, 2, 4)` ($S_{2,6}$, $g_0 = 1/1{,}728{,}000$) when mapping $S_{2,4}$ Wilson shifts; Wave 11 evaluates the exact `eval_Skm_mp(s, t, 2, 2)` ($S_{2,4}$, $g_0 = 1/216$) consistent with all 6-pt Gram residues `res_Skm_fast(n, t, 2, 2)`, and recomputes all three `H_gam` Wilson bases cleanly at 135 dps (`N_cut=360, K_fit=32`, $r=0.012, n_{\mathrm{circle}}=80$, resolving a $3.7\times 10^{-20}$ Hurwitz offset in Wave 10's higher-derivative strings). Across `Type II VS`, $g_0 = 2.4041138$, $g_2 = 1.0369278$, $g_3 = 2.8898816$, $g_4 = 0.5041746$ ($a_3 = 0$).

![Prong 2 Coupled 5-pt-6-pt Tightening](figures/fig2_coupled_5pt_crossing_soft_tightening.png)

---

## Unified 7-Gate Scorecard & Offline Lean 4 Formalization

Adding **Gate 5d (`gate5d_coupled_4d_5pt_6pt_sdp`)** to Wave 10's 6-gate ledger keeps **3 explicit string completions** (`Pure_EH`, `TypeII_VS`, `Heterotic_KLT`) while closing both Wave 10 unconstructed slice loopholes (`Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377` and `Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883`) across `Regime I-A` and coupled `Regime I-B` ($\epsilon_5 \le 1\%$). All 8 `#print axioms`-checked main theorems (27 total `theorem` declarations) in [wave11_pillar3_uniqueness_theorems.lean](wave11_pillar3_uniqueness_theorems.lean) compile under `ELAN_OFFLINE=1 lean` (`v4.36.0`) with zero `sorry`, zero warnings, and standard axioms only.

![7-Gate Uniqueness Scorecard and EFT Wilson Bounds](figures/fig3_7gate_scorecard_and_eft_island.png)

---

## Reproducibility Ledger & Principles Applied

- **Verification commands:** `PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider test_wave11_pillar3.py` (`< 10s`), `ELAN_OFFLINE=1 elan run leanprover--lean4---v4.36.0 lean wave11_pillar3_uniqueness_theorems.lean`, `PYTHONDONTWRITEBYTECODE=1 python3 prong1_n6_oddlam_4d_polytope.py` (`63.03s`), `PYTHONDONTWRITEBYTECODE=1 python3 prong2_coupled_5pt_crossing_soft_sdp.py` (`110.02s`).
- **Artifacts:** [w11_6pt_engine.py](w11_6pt_engine.py), [cache_vs_6pt_w11_n6_115dps.json](cache_vs_6pt_w11_n6_115dps.json), [prong1_n6_oddlam_4d_polytope.py](prong1_n6_oddlam_4d_polytope.py), [prong1_results.json](prong1_results.json), [prong2_coupled_5pt_crossing_soft_sdp.py](prong2_coupled_5pt_crossing_soft_sdp.py), [prong2_results.json](prong2_results.json), [make_pillar3_figures.py](make_pillar3_figures.py), [wave11_pillar3_uniqueness_theorems.lean](wave11_pillar3_uniqueness_theorems.lean), [test_wave11_pillar3.py](test_wave11_pillar3.py), [decisions.tsv](decisions.tsv).
- **Principles Applied:**
  - `principle-fix-root-causes`: Fixed every Gate 0 discrepancy at its source (`(-1)^{h_1-h_2}` swap sign, `QUAD_SPEC[3]` $N_\phi=10$ de-aliasing, `tr5_exact`, $P_{12|345}$-safe lifts, and two-panel $_3F_2(1)$ quadrature) rather than relaxing tolerances.
  - `principle-attack-the-premise`: Tested and falsified the premature `dps=40` `(6,0)` null-lock proxy by moving directly to certified 110–115 digit arithmetic before building production SDPs.
  - `principle-prove-it-works`: Verified Clarabel SDPs against HiGHS LPs ($1.39\times 10^{-10}$), first-order KKT SOCPs ($2.76\times 10^{-6}$), Wave 10's uncoupled `min7x7` negative control ($9.55\times 10^{-9}$), visual figure renders, `pdffonts`/`pdftotext`, and offline `Lean 4.36.0` proofs.
  - `principle-build-the-lever`: Encoded all multi-precision grids, exact 5-pt crossing basis generation, Farkas certificate extraction, figure triplets, and offline regression tests into deterministic scripts in [decisions.tsv](decisions.tsv).
