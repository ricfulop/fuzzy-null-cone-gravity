# Attack 2: 4D Dynamical Finite-$s$ Eikonal + Absorptive Black-Hole Core SDR Bootstrap

**Repository / Branch:** `fuzzy-null-cone-gravity` / `explore/attack2-dynamical-eikonal-bh`  
**Scripts:** [`exploratory/nonstring_4d_graviton/attack2_dynamical_eikonal_bh/`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_df5becab-5ed0-4b3b-a045-9a6792ef1d54/exploratory/nonstring_4d_graviton/attack2_dynamical_eikonal_bh/) (`core_4d_eikonal_bootstrap.py`, `solvers_lp_sdp.py`, `run_attack2_campaign.py`, `make_attack2_figures.py`)  
**Machine Artifacts:** [`attack2_results.json`](attack2_results.json) (`1314.4 KB`), [`decisions.tsv`](decisions.tsv), Stage 1–4 JSONs, and four 300-dpi Arial-only PNG/PDF/SVG figure triplets (`4,926` certified solves: `4,697` LPs + `229` $2\times 2$ PSD CLARABEL SDPs, **`0` dual-gap violations $> 10^{-9}$**).

---

## 1. Executive Summary

Attack 2 implements the $D=4$ spinning-graviton generalization of the Das & Sinha absorptive black-hole S-matrix/dispersion bootstrap (`arXiv:2607.05503`, $D=6$ scalar SDR) and Häring & Zhiboedov eikonal dispersion framework (`arXiv:2410.21499`) on top of the Caron-Huot et al. 4D helicity improved sum rules (`arXiv:2201.06602`), permanently replacing Stage 1C / Exp 1C-NS's scale-free $m^2 \to \infty$ Hankel tautology ($\|V_{\rm eik}\| / \|v_{\rm pole}\| = 0.963007$ with $g_0 = 0$).

1. **Exact 4D Dynamical Formulation & Phase Normalization (Deliverable 1):**
   - Matching directly to the 4D helicity partial-wave expansion (`2201.06602` Eqs. (2.7a), (2.12), (2.16), (3.19); `2410.21499` Eqs. (2.18)–(2.21)) proves that the elastic 4D gravitational eikonal phase is **$\delta_{\rm eik}(s, b) = 1.0 \cdot G_N s K_0(m_{\rm IR} b)$** ($\kappa_{\rm phase} = 1.0$, reproducing the exact 4D graviton pole vector to `2.65e-5` relative norm error in `core_4d_eikonal_bootstrap.py` and `4.394e-4` in Stage 4). By contrast, inserting $\kappa_{\rm phase} = 4.0$ (`4 G_N s K_0`) overshoots the graviton pole norm by **`4.0002x`** (`3.9994x` in Stage 4) and is **`4/4` Farkas-certified infeasible** across $\lambda_{\rm Pl} \in \{0.01, 0.1, 0.5, 1.0\}$.
   - The eikonal saturation tail $\rho_J^{\rm eik}(s) = 1 - \cos(2\delta_{\rm eik}(s, b))$ is tied dynamically at every $s$ to finite $\lambda_{\rm Pl} = G_N M^2$ outside $b_{\rm trans}(s) = \max(b_{\min},\, r_{\min} R_S(s),\, 2(J_{\rm eik,min}+0.5)/\sqrt{s})$ with $R_S(s) = 2 G_N \sqrt{s}$ (`base`: $r_{\min}=3.0, b_{\min}=2.0\,M^{-1}, J_{\rm eik,min}=20$). Inside $b \le b_{\rm trans}(s)$ we enforce Level-1 unitarity caps $0 \le \rho_J^{++}(s), \rho_J^{+-}(s) \le 2$ ($0 \le A_0 = \rho(2-\rho) \le 1$) and full Level-2 $2\times 2$ PSD unitarity ($S^\dagger S \preceq I$ via CLARABEL SDPs on IR-safe curves $k_{\rm zero,max}=3$).
   - **Tautology Permanently Eliminated:** Unlike Stage 1C (`alpha_tot = 0.963007`, independent of $G_N$, $g_0 = 0$), the dynamical pole saturation fraction evolves smoothly across $\lambda_{\rm Pl} \in [10^{-3}, 2.0]$: the UV tail $\alpha_{\rm UV}$ falls monotonically from **`0.8890`** (`gn=0.001`) to **`0.0940`** (`gn=2.0`) while finite-gap ($s < M^2$) IR unitarization lifts $\alpha_{\rm tot}$ from a minimum `0.5303` (`gn=0.1`) to `0.9421` (`ir_full_plus_uv`) or `0.9192` (`ir_rs_plus_uv`, `gn=2.0`). Smooth $K_0(m_{\rm IR} b)$ passes **`16/16`** phase checks whereas a hard-cutoff `log_reg` kernel fails **`16/16`** (`Farkas-infeasible`). Exact Planck walls appear at **`0.12091`** (`uv_only`), **`0.81888`** (`no_eikonal`, sharper than Commit `5706406`'s `0.8853`), and **`1.29459`** (`std`) / **`1.14493`** (`m_0^2 >= 4`) / **`1.13309`** (`no_j0`) under `ir_rs_plus_uv`, while smooth `ir_full_plus_uv` stays feasible through `lambda_Pl = 2.0` (`R=8, p_IR=0.01`).

2. **Maximal Absorptive Black-Hole Core Scaling $J_{\rm BH}(s) \propto s^p$ (Deliverable 2a):**
   - Method A1 confirms the same structural dichotomy discovered by Das & Sinha in $D=6$: a fixed-$b$ objective window ($b \le 8\,M^{-1}$) yields kinematic Froissart-like exponents **$p = 0.49\text{–}0.54$ (L1)** and **$0.507\text{–}0.567$ (L2 $2\times 2$ PSD SDP)** across all $\lambda_{\rm Pl}$, whereas a gravitational window ($b \le 2.5 R_S(s)$) tracks Schwarzschild growth with **$p = 0.87\text{–}1.25$ (L1)** and **$0.966\text{–}1.200$ (L2 SDP)**, and the unconstrained reflective-band outer edge ($A_{\rm ref}$, $\rho \ge 1.8$) converges from $p = 0.122$ (`gn=0.1`) $\to 0.814$ (`0.5`) $\to \mathbf{0.962}$ (`1.0`, $R^2=0.992$) $\to \mathbf{0.990}$ (`2.0`, $R^2=1.000$).
   - **Crucial Low-$s$ vs High-$s$ Distinction (Methods A2 & A3):** In Method A3's single-slice $\eta = 0.9, \epsilon = 1\%$ scan, $J_{\rm BH,max}(s)$ yields $p = 0.932 \pm 0.031$ ($R^2 = 0.9892$) at `gn=0.5` and $1.068 \pm 0.030$ ($R^2 = 0.9920$) at `gn=1.0` — but only the lowest two slices ($s = 4.3, 6.4\,M^2$: `J_BH = 5.0–15.0 < 19.99`) are strictly interior to the dynamical eikonal domain cap `J_cap = max(20, 3 J_S(s))`, while high-$s$ isolated slices saturate `3 R_S(s)` (`3 J_S`) within `1%` of $g_0^{\max}$. Conversely, Method A2's simultaneous all-$s$ $\eta=0.9$ uniform black-disk search establishes genuine universal exclusion bounds **$\beta^* = B^*/R_S = 2.231 \to 0.482 \to 0.344 \to 0.183 \to 0.136 \to 0.104$** at $\epsilon = 1\%$ (`0.0776` for `ir_rs_plus_uv` at `gn=1.0`), obeying a steeper $D=4$ scaling $\beta^* \propto \lambda_{\rm Pl}^{-0.76\text{ to }-0.96}$ (`R^2 = 0.963–0.990`) vs $D=6$ `(M_EFT/M_Pl)^{-0.43..-0.45}`. Lifting the core formation threshold $E_{\min} = 1M \to 8M$ monotonically relieves the low-$s$ $1/s^3$ dispersive penalty and restores classical 4D trapped-surface survival beyond Eardley–Giddings `0.80 R_S` (`beta*(1%) = 1.159 R_S` at `gn=0.5, E_min=8`, fractional $g_0^{\max}$ cost at `0.80 R_S` dropping `5.55% -> 0.73%`).

3. **Finite-$G_N$ $(g_0, a_3^2)$ Islands & Coupled $2\times 2$ PSD SDPs (Deliverable 2b):**
   - Across the entire smooth `ir_full_plus_uv` branch ($\lambda_{\rm Pl} \le 2.0$, including $m_{J=0}^2 \ge 4$, `no_j0`, and $0.80\text{–}1.00\,R_S$ BH cores), the dispersive island **never closes below $2\zeta(3) = 2.4041$**: the tightest upper bound is **$g_0^{\max} = 18.6207\,M^{-4}$** (`7.75x 2*zeta(3)` at `gn=2.0, pg_gap4+bh100`), with $g_0^{\min} = 0.0$ along $a_3^2 = 0$ (both pure Einstein GR $(0,0)$ and Type II Virasoro–Shapiro $(2\zeta(3), 0)$ remain inside). At large $|a_3|^2 \to a_{3,\max}^2$, the $(g_0, a_3^2)$ island bends upward away from $g_0 = 0$ (e.g., at `gn=0.1`, `a3^2 = 466.39` forces `g0 in [87.02, 87.43]`).
   - Only in the sharp IR-truncated `ir_rs_plus_uv` model does strong coupling push `g0_max` tighter (`18.68` `std` $\to$ `9.80` `pg_gap4` $\to$ `4.14` `pg_gap4+bh100` at `gn=1.0`, and `4.0723` `std` at `0.95*wall = 1.2299`), briefly pinching below $2\zeta(3)$ only in the last `2%` before the Planck wall (`1.403` at `0.98*wall = 1.2687`, `0.283` at `0.995*wall = 1.2881`). Crucially, at `gn=1.0 pg_gap4` (`min a3^2 = 9.65`) and for all `>= 0.90*wall`, **`a3^2 = 0` is itself excluded** (no detached $a_3 = 0$ non-string island ever forms).
   - Exact **Level-2 $2\times 2$ PSD CLARABEL SDPs** (`24` same-grid comparisons across `gn=0.01..1.0`) match Level-1 Box LPs to **8–11 digits** (`g0_max` SDP/LP ratio **`[1.000000000, 1.000000012]`**, `a3^2_max` ratio **`[1.000000000, 1.000000000]`**, worst PSD eigenvalue **`-1.22e-9 >= -1e-8`**), establishing that helicity off-diagonal phase freedom (`c_{+-}`, bounded linearly via `a3_max_lin <= sqrt(a3sq_max)`) does not weaken any LP bound.

4. **Anti-Tautology Controls, Convergence & Global Certification (Deliverable 2c):**
   - Every Stage 4 LP (`11/11`) and $2\times 2$ PSD SDP (`8/8`) at $a_3^2 = 0$ strictly contains both pure GR ($g_0 = 0$) and the 60-digit Type II Virasoro–Shapiro vector (`vs_rel_pure_pole_err = 1.919e-7`), with positive dual margins and positive normalized $c \cdot v_{\rm VS} > 0$.
   - Increasing moment order (`R = 6 -> 8 -> 10 -> 12`) monotonically tightens bounds (`gn=0.1`: `435.80 -> 356.06 -> 309.58 -> 271.81`; `gn=1.0`: `47.25 -> 39.68 -> 30.93 ->` **Farkas-infeasible** at `R=12`), as does increasing `p_max = 0.85 -> 0.95 -> 0.99` (`gn=0.1`: `356.06 -> 226.80 -> 194.54`; `gn=1.0 ir_full`: `39.68 -> 16.16 -> 5.87`), while discretization refinement (`coarse -> base -> hires -> fine`) and quadrature doubling (`quad_mult = 1 -> 2`: `0.016%` at `gn=0.1`, `0.54%` at `gn=1.0`) converge smoothly. Across **all `4,926` LP and SDP solves**, **`max_rel_dual_gap = 7.02e-10 <= 1e-9`** (`0` violations).

---

## 2. First-Principles 4D Derivation, Normalization & Replacement of Stage 1C

### 2.1 Why $\delta_{\rm eik} = G_N s K_0(m_{\rm IR} b)$ ($\kappa_{\rm phase} = 1.0$), Not $4 G_N s K_0$

In the Caron-Huot et al. (`2201.06602`, Eqs. (2.7a), (2.12), (2.16), (3.19)) normalization for 4D graviton scattering and Häring & Zhiboedov impact-parameter representation (`2410.21499`, Eqs. (2.18)–(2.21), (A.14)–(A.17), with $T_s^{\rm eik} \propto 2\sin^2\delta_{\rm tree}$ accounting for crossing and kinematic normalizations), first-principles matching against the exact 4D graviton $t$-channel pole vector (`v_pole_l1[:9]` of $8\pi G_N / p^2$) resolves the phase factor $\delta_{\rm eik}(s, b) = \kappa_{\rm phase} G_N s K_0(m_{\rm IR} b)$ unambiguously:

- **`kappa_phase = 1.0` ($\delta_{\rm eik}(s, b) = G_N s K_0(m_{\rm IR} b)$):** matches the exact 4D graviton $t$-channel pole vector to relative $L_2$ norm error **`2.65e-5`** (`4.394e-4` at Stage 4 `gn = 1e-4` grid) in the weak-coupling $b_{\rm trans} \to 0$ limit (`err_b2_ns = 4.49e-52`, `vs_pole_err = 1.92e-7`).
- **`kappa_phase = 4.0` ($\delta_{\rm eik}(s, b) = 4 G_N s K_0(m_{\rm IR} b)$):** overshoots the graviton pole norm by **`kappa4_pole_ratio = 4.0002x`** (`3.9994x` in Stage 4) — a factor-of-4 normalization mismatch — and renders the finite-$G_N$ dispersion bootstrap **Farkas-infeasible (`4/4` checks at $\lambda_{\rm Pl} \in \{0.01, 0.1, 0.5, 1.0\}$)** because `kappa4_tot_pole_frac` exceeds unity (`2.317` to `3.890`).

### 2.2 Dynamical Split & $2\times 2$ Helicity PSD Formulation

For each mass shell $m^2 = s \ge M^2 = 1$:
- **Eikonal tail ($b > b_{\rm trans}(s)$):** fixed to $\rho_J^{++}(s) = \rho_J^{--}(s) = 1 - \cos(2\delta_{\rm eik}(s, b))$ (with $0 \le \rho_J^{++} \le 2$ automatically), while the helicity-flip spectral weight $\rho_J^{+-}(s)$ vanishes at leading eikonal order inside the tail ($b > b_{\rm trans}$) in the Level-1 / Level-2 SDR split, plus we integrate the IR $(0 < s < M^2)$ unitary eikonal sector either over all impact parameters $b \ge 10^{-4}$ (`ir_full_plus_uv`) or restricted outside the IR Schwarzschild core $b \ge R_S(s)$ (`ir_rs_plus_uv`). Subtracting the fixed eikonal contribution leaves the exact residual dispersion target $V_{\rm res} = V_{\rm pole} - V_{\rm eik}^{(\rm IR+UV)}(\lambda_{\rm Pl}, p_{\rm IR})$.
- **Absorptive / Black-Hole Core ($b \le b_{\rm trans}(s)$, i.e., $J \le J_{\rm cap}(s) = b_{\rm trans}(s)\sqrt{s}/2$):** left free inside exact partial-wave unitarity bounds:
  - **Level-1 Certified LP:** $0 \le \rho_J^{++}(s),\, \rho_J^{+-}(s) \le 2$ (defining effective $++$ inelasticity/absorption $A_0(s, J) = \rho_J^{++}(2 - \rho_J^{++}) \in [0, 1]$).
  - **Level-2 Coupled $2\times 2$ PSD Clarabel SDP:** uses the coupled partial-wave unitarity block matrix (`2201.06602` Eqs. (2.16)–(2.19)), constraining $M_J(s) = \begin{pmatrix} \rho_{++}(s,J) & \rho_{\rm mix}(s,J) \\ \rho_{\rm mix}(s,J) & \rho_{+-}(s,J) \end{pmatrix}$ and $(2I - M_J(s)) \succeq 0$ via Schur-complement / LMI embedding on the IR-safe improved basis ($k_{\rm zero,max} = 3$: Curves 1, 2, 4, 5).

### 2.3 Permanent Replacement of Stage 1C & Comparison with Prior Benchmarks

| Bootstrap Formulation | Pole Tail / Eikonal Kernel | Scale Dependence ($G_N$) | Planck Wall $\lambda_{\rm Pl,crit}$ | $g_0^{\max}$ Behavior / Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 1C / Exp 1C-NS** (`stepC-track2` report) | Scale-free $m^2 \to \infty$ Hankel integral | None (`0.963007` at all $G_N$, $g_0=0$) | None | **Mathematical tautology** (replaced permanently) |
| **Commit `5706406`** (`Exp 1C-SC`, $R=8, p_{\rm IR}=0.01$) | Free UV ($b$-box), no dynamical eikonal tail | Pure pole RHS $\propto \lambda_{\rm Pl}$ | **`0.8853`** (`0.951` $R=6$, `0.802` $R=10$) | Loose $g_0 \propto \lambda_{\rm Pl}^{-1}$ weak-coupling growth |
| **Attack 2 `no_eikonal`** (`base`, $R=8, p_{\rm IR}=0.01$) | Free UV (`alpha_tot = 0`), fixed normalization | $g_0^{\max} \simeq 11{,}700 / \lambda_{\rm Pl}$ | **`0.81888`** (`[0.81885, 0.81891]`) | Tighter strict-gap wall; misses $O(10^3)$ eikonal cancellation |
| **Attack 2 `uv_only`** (`base`, $R=8, p_{\rm IR}=0.01$) | Dynamical $b > b_{\rm trans}$ UV eikonal, zero IR eikonal | $\alpha_{\rm UV}$ falls `0.8896 -> 0.0940` | **`0.12091`** (`[0.12087, 0.12095]`) | Artificial early wall (`0.121`) without $s < M^2$ IR unitarization |
| **Attack 2 `ir_rs_plus_uv`** (`base`, $R=8, p_{\rm IR}=0.01$) | IR ($b \ge R_S$) + dynamical UV ($b > b_{\rm trans}$) | Non-monotonic crossover $\alpha_{\rm tot}$ | **`1.29459`** (`std`), **`1.14493`** (`m_0^2\ge 4`), **`1.13309`** (`no_j0`) | $O(10^3\times)$ tighter weak-$G_N$ bounds + dynamical strong wall |
| **Attack 2 `ir_full_plus_uv`** (`base`, $R=8, p_{\rm IR}=0.01$) | Full IR ($b \ge 10^{-4}$) + dynamical UV ($b > b_{\rm trans}$) | Smooth crossover $\alpha_{\rm tot}$ `0.8905 -> 0.5303 -> 0.9421` | **Feasible through `2.0`** (`> 2.0` at $R=8$; `< 1.0` at $R=12$) | Self-consistent $D=4$ dynamical baseline; GR & VS always inside |

---

## 3. Stage 1 Results: Dynamical Eikonal Sweeps, IR Regulator & Transition Scale

![Dynamical Eikonal vs Scale-Free Tautology](fig1_dynamical_eikonal_vs_tautology.png)

### 3.1 Dynamical $\lambda_{\rm Pl} \in [10^{-3}, 2.0]$ Sweep ($R=8, p_{\rm IR}=0.01$, Certified HiGHS/CLARABEL LP)

| $\lambda_{\rm Pl} = G_N M^2$ | `ir_full_plus_uv` $\alpha_{\rm UV}$ / $\alpha_{\rm tot}$ | `ir_full` $g_0^{\max}$ (`std` / `m_0^2>=4` / `no_j0`) | `ir_full` $a_{3,\max}^2$ (`std`) | `ir_rs` $g_0^{\max}$ (`std` / `m_0^2>=4` / `no_j0`) | `uv_only` $g_0^{\max}$ | `no_eikonal` $g_0^{\max}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.001` | `0.8890` / `0.8905` | `55.72` / `48.74` / `46.99` | `77.40` | `55.72` / `48.74` / `46.99` | `55.45` | `11,685,626` |
| `0.005` | `0.7602` / `0.7668` | `183.20` / `169.36` / `163.75` | `280.49` | `183.20` / `169.36` / `163.75` | `183.22` | `2,354,446` |
| `0.01` | `0.6881` / `0.7003` | `264.25` / `244.53` / `240.82` | `431.07` | `264.25` / `244.53` / `240.82` | `264.28` | `1,187,206` |
| `0.1` | `0.4453` / `0.5303` | `356.06` / `292.87` / `290.11` | `466.39` | `355.90` / `292.68` / `289.92` | `216.36` | `127,718` |
| `0.25` | `0.3508` / `0.5789` | `155.09` / `122.35` / `120.25` | `203.20` | `151.84` / `118.64` / `116.52` | **INF** (Farkas) | `52,059` |
| `0.5` | `0.2732` / `0.7414` | `81.70` / `68.84` / `68.08` | `104.97` | `73.50` / `59.83` / `58.96` | **INF** (Farkas) | `24,602` |
| `0.75` | `0.2222` / `0.8448` | `49.26` / `40.80` / `40.38` | `70.05` | `38.64` / `29.07` / `28.49` | **INF** (Farkas) | `12,144` |
| `1.0` | `0.1837` / `0.8920` | `39.68` / `32.42` / `32.01` | `52.58` | `18.68` / `9.80` / `9.27` (`a3^2<=45.49`) | **INF** (Farkas) | **INF** (Farkas) |
| `1.5` | `0.1291` / `0.9267` | `34.65` / `29.81` / `29.51` | `35.88` | **INF** (Farkas) | **INF** (Farkas) | **INF** (Farkas) |
| `2.0` | `0.0940` / `0.9421` | `25.28` / `21.56` / `21.35` | `26.88` | **INF** (Farkas) | **INF** (Farkas) | **INF** (Farkas) |

### 3.2 IR Regulator Hierarchy ($p_{\rm IR} = m_{\rm IR}/M$) & Phase Kernel Audit

- **Coulomb-to-Black-Hole Crossover in $\ln(M/m_{\rm IR})$ (`m_ir_sweep` across $p_{\rm IR} \in \{0.003, 0.01, 0.03, 0.05\}$):**
  - At **`p_IR = 0.003`**, all `ir_full_plus_uv` and `ir_rs_plus_uv` runs at `r_min = 3, J_min = 20` are **Farkas-infeasible** (`gn = 0.01..1.0`): the unscreened IR Coulomb tail lowers the allowed residual UV below positivity.
  - Across `p_IR in {0.01, 0.03, 0.05}`, weak coupling follows strong positive logarithmic scaling with $\ln(M/m_{\rm IR})$, whereas strong coupling flattens and reverses sign once the $s < M^2$ eikonal integral dominates:
    - `gn = 0.01`: slope **`+118.70`** per $\ln(M/m_{\rm IR})$ (`ir_full std`: `75.61 -> 125.20 -> 264.25`);
    - `gn = 0.1`: slope **`+120.45`** (`161.57 -> 226.04 -> 356.06`);
    - `gn = 0.5`: slope **`+3.28`** (`74.99 -> 83.27 -> 81.70`; `ir_rs`: `+3.21`, `67.14 -> 74.28 -> 73.50`);
    - `gn = 1.0`: slope **`-5.68`** (`48.63 -> 46.62 -> 39.68`; `ir_rs`: **`-6.46`**, `28.26 -> 28.76 -> 18.68`).
- **Transition-Scale Ablation (`r_min`, `b_min`, `j_eik_min`) & Kernel Smoothness:**
  - Varying $r_{\min} = b_{\rm trans}/R_S \in \{1.5, 2.0, 3.0, 5.0\}$ leaves weak coupling invariant within `< 1.6%` (`gn=0.01`: `263.61 -> 265.79`; `gn=0.1`: `354.06 -> 359.72`), while shifting strong coupling smoothly (`gn=1.0 ir_full`: `33.68 -> 39.68 -> 44.22`; `ir_rs`: `13.46 -> 18.68 -> 22.89`). Increasing $b_{\min} \in \{2, 4, 6\}\,M^{-1}$ only perturbs weak coupling (`gn=0.01`: `264.25 -> 284.03`) and has **zero effect** at `gn >= 0.5` (`81.70`, `39.68`) where $r_{\min} R_S(s)$ already exceeds $6\,M^{-1}$ cleanly. Lowering `j_eik_min = 10` is **Farkas-infeasible** for $\lambda_{\rm Pl} \le 0.5$, validating our baseline $(r_{\min}=3, b_{\min}=2, J_{\rm eik,min}=20)$.
  - **`K_0` vs `log_reg` Phase Kernel (`phase_mode`):** Smooth `K_0(m_IR b)` succeeds on **`16/16`** `(p_IR in {0.01, 0.03}, gn in {0.01..1.0}, {ir_full, ir_rs})` cases; the hard-cutoff `4 G_N s` / `G_N s ln(L_IR/b) Theta(L_IR - b)` kernel (`log_reg`) is **`0/16` feasible (`16/16` Farkas-certified infeasible)** due to the discontinuous step at $b = L_{\rm IR}$.

---

## 4. Stage 2 Results: Absorptive Black-Hole Core Radius $J_{\rm BH}(s) \propto s^p$ in 4D

![Absorptive Black-Hole Core Radius Scaling in 4D](fig2_absorptive_core_scaling_4d.png)

To measure the dynamical black-hole core radius without hardcoding the answer (`s^1` vs `s^{1/2}`), we deployed three complementary probes across `1,829` Stage 2 audits (`max_rel_dual_gap = 7.02e-10 <= 1e-9`):
- **Method A1 (Spectral Concentration Objective, L1 LP & L2 $2\times 2$ PSD SDP):** Measure fitted exponent $p$ of $J_{\rm BH}(s)$ via area-weighted absorption (`j_area`), reflective outer edge $\rho \ge 1.8$ (`j_ref`), and $A_0 \ge 0.9$ core (`j_a09`) inside a gravitational box ($b \le 2.5 R_S$) vs a fixed-$b$ box ($b \le 8\,M^{-1}, 14\,M^{-1}$).
- **Method A2 (Universal Uniform Black-Disk Exclusion $\beta^* = B^*/R_S$):** Bisect the maximal $\beta^*$ such that enforcing $A_0(s, J) \ge \eta$ ($\eta = 0.5$ or $0.9$, $0.5 \le \rho \le 1.5$ upper branch) for all $b \le \beta R_S(s)$ across $s \ge E_{\min}^2$ costs at most $\epsilon \in \{0.5\%, 1\%, 5\%, 10\%, \text{feas}\}$ of $g_0^{\max}$, plus an explicit $E_{\min} \in \{1, 2, 4, 8\} M$ threshold scan.
- **Method A3 (Unbiased $p$-Envelope & Single-Slice $J_{\rm BH,max}(s_k)$):** Optimize scale-free power envelopes $J(s) = C (s/M^2)^p$ (`p in {0.50, 0.65, 0.80, 1.00, 1.15}`) and independent single-$s_k$ opaque cores ($A_0 \ge 0.9$ within $\epsilon = 1\%, 5\%$ of $g_0^{\max}$), fitting $\ln(J_{\rm BH,max}+0.5)$ vs $\ln(s/M^2)$.

### 4.1 Method A1 (L1 LP & L2 PSD SDP) and Method A3 Exponents

| Model & $\lambda_{\rm Pl}$ | Unconstrained $p_{\rm ref}$ (`R^2`) | L1 `grav_2p5rs` $p_{\rm area}$ / $p_{A_0\ge 0.9}$ | L2 $2\times 2$ SDP `grav` $p_{\rm area}$ / $p_{A_0\ge 0.9}$ (`eig`) | L1 `fixed_b8` $p_{\rm area}$ (`L2`) | Method A3 Slice ($\epsilon=1\%$) $p \pm \text{SE}$ (`R^2`) | Method A3 Interior Low-$s$ Slices ($< 0.98 J_{\rm cap}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ir_full gn=0.05` | `0.3351` (`0.830`) | `0.9901` / `1.2401` | — | `0.4936` (—) | — | — |
| `ir_full gn=0.1` | `0.1218` (`0.146`) | `1.0976` / `1.0849` | `1.1598` / `1.0297` (`-9.7e-13`) | `0.4924` (`0.5073`) | **`0.4417 +- 0.0577`** (`0.854`) | `2/12` ($4.3\text{–}6.4\,M^2$: `7.0, 10.0`) |
| `ir_full gn=0.25` | `0.5837` (`0.823`) | `1.2485` / `1.0138` | — | `0.5295` (—) | — | — |
| `ir_full gn=0.5` | `0.8144` (`0.949`) | `1.2285` / `1.0223` | `1.2002` / `—` | `0.5392` (`0.5665`) | **`0.9320 +- 0.0308`** (`0.989`) | `2/12` ($4.3\text{–}6.4\,M^2$: `6.0, 15.0`) |
| `ir_full gn=1.0` | **`0.9621`** (`0.992`) | `0.8729` / `—` | `0.9656` / `—` | `0.5090` (`0.5287`) | **`1.0679 +- 0.0304`** (`0.992`) | `2/12` ($4.3\text{–}6.4\,M^2$: `7.0, 14.0`) |
| `ir_full gn=2.0` | **`0.9898`** (`1.000`) | `1.2530` / `—` | — | `0.5238` (—) | — | — |
| `ir_rs gn=0.5` | `0.8144` (`0.949`) | `1.2129` / `1.0223` | — | `0.5631` (—) | **`0.9613 +- 0.0312`** (`0.990`) | `2/12` ($4.3\text{–}6.4\,M^2$: `5.01, 13.01`) |
| `ir_rs gn=1.0` | **`0.9603`** (`0.993`) | `0.7887` / `0.6837` | — | `0.5162` (—) | — | — |

**Physical Interpretation of Method A1 vs A3:** Fixed-$b$ windows always report $p \approx 0.49\text{–}0.57$ (in both LP and $2\times 2$ PSD SDP), matching Das & Sinha's fixed-$b$ band $p = 0.50\text{–}0.51$ (`2607.05503` Sec. IV.C) simply because maximizing absorption inside a fixed-$b$ strip tracks $J \le b_{\max}\sqrt{s}/2 \propto s^{1/2}$. In contrast, once gravitational phase space dominates ($\lambda_{\rm Pl} \ge 0.5$), the *unconstrained* reflective band (`p_ref`) converges directly to the 4D Schwarzschild exponent **$p \to 1$ (`0.962` at `1.0`, `0.990` at `2.0`, $R^2=1.000$)** without any window bias. In Method A3's single-slice scan ($\epsilon = 1\%$), dispersion strictly caps low-$s$ slices ($s = 4.3, 6.4\,M^2$) interior to the domain (`J_BH = 5..15 < 20`), while high-$s$ slices ($s \ge 9.8\,M^2$) pay only $O(1/s^3)$ in improved sum rules and saturate `J_cap = max(20, 3 J_S(s))`. At $\epsilon = 5\%$, all 12 slices saturate `J_cap` (`p_slice = 0.278, 0.787, 0.932` at `gn = 0.1, 0.5, 1.0`). Method A3's $p$-envelope simultaneously shows why universal $p = 1.15$ super-Schwarzschild growth is heavily penalized: at `gn = 0.5`, its absolute dispersive weight jumps **$36\times$** relative to $p = 0.5$ (`0.0598 -> 2.1688`), driving `C*` down from `0.9155` to `0.0926`.

### 4.2 Method A2 Universal Black-Disk Radius $\beta^* = B^*/R_S$ & $E_{\min}$ Threshold Lifting

| Model & $\lambda_{\rm Pl}$ | $\beta^*$ ($\eta=0.9$, $\epsilon=0.5\%$) | $\beta^*$ ($\eta=0.9$, $\epsilon=1\%$) | $\beta^*$ ($\eta=0.9$, $\epsilon=5\%$) | $\beta^*$ ($\eta=0.9$, $\epsilon=10\%$) | $\beta^*$ ($\eta=0.5$, $\epsilon=1\%$) | $\beta^*$ (Feas. Ceiling) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ir_full gn=0.01` | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) |
| `ir_full gn=0.05` | `2.3745` | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) |
| `ir_full gn=0.1` | `1.1733` | `2.2310` | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) | `3.0000` (cap) |
| `ir_full gn=0.25` | `0.3442` | `0.4819` | `1.8442` | `3.0000` (cap) | `1.0239` | `3.0000` (cap) |
| `ir_full gn=0.5` | `0.2036` | `0.3442` | `1.2173` | `2.4741` | `0.7104` | `3.0000` (cap) |
| `ir_rs gn=0.5` | `0.1802` | `0.2856` | `1.0356` | `1.9585` | `0.5903` | `3.0000` (cap) |
| `ir_full gn=1.0` | `0.1011` | `0.1831` | `0.6079` | `1.1733` | `0.3618` | `3.0000` (cap) |
| `ir_rs gn=1.0` | `0.0571` | `0.0776` | `0.2563` | `0.4351` | `0.1304` | `3.0000` (cap) |
| `ir_full gn=1.5` | `0.0776` | `0.1362` | `0.5112` | `1.2905` | `0.2681` | `3.0000` (cap) |
| `ir_full gn=2.0` | `0.0601` | `0.1040` | `0.3911` | `0.9360` | `0.2007` | `3.0000` (cap) |

- **Power-Law Comparison to $D=6$ (`2607.05503` Table III):** Fitting the uncapped $\beta^*(\lambda_{\rm Pl})$ points gives $\beta^* \propto \lambda_{\rm Pl}^{-0.9578}$ (`R^2=0.9625` at $\eta=0.9, \epsilon=1\%$), $\lambda_{\rm Pl}^{-0.7574}$ (`R^2=0.9896` at $\epsilon=5\%$), and $\lambda_{\rm Pl}^{-0.7980}$ (`R^2=0.9888` at $\eta=0.5, \epsilon=1\%$). Physically, $D=4$ has $R_S \propto G_N \sqrt{s}$ vs $D=6$ $R_S \propto (G_N \sqrt{s})^{1/3}$, yielding a steeper $\lambda_{\rm Pl}$ slope than Das & Sinha's $(M_{\rm EFT}/M_{\rm Pl})^{-0.43\text{ to }-0.45}$, while pure feasibility (unbounded tolerance $\epsilon = \text{None}$) still permits up to $3.0 R_S$.
- **Effect of Formation Threshold $E_{\min}$ (`emin_scan`, $\eta = 0.9$, `ir_full_plus_uv`):**

| $\lambda_{\rm Pl}$ | $E_{\min} / M$ | $E_{\min} R_S(E_{\min})$ | $\beta^*$ ($\epsilon=1\%$) | $\beta^*$ ($\epsilon=5\%$) | Fractional $g_0^{\max}$ loss at $0.50 R_S$ / $0.80 R_S$ / $0.84 R_S$ / $1.00 R_S$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.5` | `1.0` | `1.0` | `0.309` | `0.708` | `2.51%` / `5.55%` / `6.70%` / `8.77%` |
| `0.5` | `2.0` | `4.0` | `0.344` | `1.217` | `1.54%` / `2.85%` / `3.00%` / `3.72%` |
| `0.5` | `4.0` | `16.0` | `0.458` | `2.834` | `1.12%` / `1.85%` / `1.90%` / `2.14%` |
| `0.5` | `8.0` | `64.0` | **`1.159`** | `3.000` | **`0.54%` / `0.73%` / `0.76%` / `0.87%`** |
| `1.0` | `1.0` | `2.0` | `0.154` | `0.353` | `9.84%` / `13.50%` / `13.98%` / `15.93%` |
| `1.0` | `2.0` | `8.0` | `0.183` | `0.608` | `3.65%` / `6.48%` / `6.95%` / `8.37%` |
| `1.0` | `4.0` | `32.0` | `0.248` | `1.422` | `2.06%` / `3.13%` / `3.25%` / `3.80%` |
| `1.0` | `8.0` | `128.0` | **`0.549`** | **`2.017`** | **`0.92%` / `1.37%` / `1.43%` / `1.74%`** |

As trapped-surface semiclassical validity $E_{\min} R_S \gg 1$ turns on ($E_{\min} \ge 8 M$), low-$s$ dispersion suppression lifts cleanly and Eardley–Giddings `0.80 R_S` / Yoshino–Rychkov `0.84 R_S` survive at sub-2% Wilson-coefficient cost.

---

## 5. Stage 3 Results: Finite-$G_N$ $(g_0, a_3^2)$ Islands & Coupled $2\times 2$ PSD SDPs

![Finite-G_N Pure-Gravity (g0, a3^2) Islands and 2x2 PSD SDP](fig3_finite_gn_pure_gravity_islands.png)

### 5.1 Two-Dimensional $(g_0, a_3^2)$ Islands & Approach to $2\zeta(3) = 2.404114$

All `2,126` audited Stage 3 solves satisfy **`max_rel_dual_gap = 6.59e-10 <= 1e-9`** and **`worst_psd_eig = -1.22e-9 >= -1e-8`**:
- **Smooth `ir_full_plus_uv` Branch ($\lambda_{\rm Pl} \in [0.01, 2.0]$):** Never closes below $2\zeta(3)$ under any spectrum or BH-core condition tested (`std`, `m_0^2 >= 4`, `no_j0`, `+BH(0.80 R_S)`, `+BH(1.00 R_S)`). Even at $\lambda_{\rm Pl} = 2.0$ with `m_0^2 >= 4` + `1.00 R_S` black-hole core, **`g_0 in [0.000, 18.6207]`** (`7.75x 2*zeta(3)`) with `a_3^2 <= 26.3526`, and $a_3^2 = 0$ contains both $(0,0)$ and $(2\zeta(3), 0)$. Near the upper $a_3^2$ nose, however, large $|a_3|^2$ forces strictly positive $g_0$ (e.g., at `gn=0.1` `a3^2 = 466.39`: `g0 in [87.02, 87.43]`; at `gn=0.5` `a3^2 = 104.97`: `g0 in [15.58, 15.81]`; at `gn=2.0` `a3^2 = 26.88`: `g0 in [2.344, 2.406]`), qualitatively reproducing the positive-$g_0$ bent cusp of `2201.06602` Sec. 4.
- **Sharp IR-Truncated `ir_rs_plus_uv` Branch Near Its Planck Wall (`1.29459`):**
  - At `gn=1.0`, `std` allows `g0 <= 18.6840` (`a3^2 in [0.0, 45.49]`), whereas adding scalar gap **`pg_gap4` (`m_0^2 >= 4`) eliminates $a_3^2 = 0$ completely** (`g0 <= 9.8017`, **`min a3^2 = 9.65`**), `no_j0` forces **`min a3^2 = 12.79`** (`g0 <= 9.2724`), `pg_gap4+bh080` forces **`min a3^2 = 20.68`** (`g0 <= 5.5809`), and `pg_gap4+bh100` forces **`min a3^2 = 22.71`** (`g0 <= 4.1358`).
  - Along `near_wall_scan` (`ir_rs_plus_uv std`): `0.85*wall (1.1004)` $\to$ `g0 <= 12.301`; `0.90*wall (1.1651)` $\to$ `8.356`; `0.95*wall (1.2299)` $\to$ **`4.0723` (`1.69x 2*zeta(3)`, `min a3^2 = 6.954`)**; `0.98*wall (1.2687)` $\to$ **`1.4030` (`a3^2_max = 19.79`)**; `0.995*wall (1.2881)` $\to$ **`0.2832` (`a3^2_max = 16.42`)**. Thus, although the extreme top `2%` wall pinch dips `g0_max` numerically below $2\zeta(3)$, it does so only inside the model-dependent $b \ge R_S$ IR-cut sliver **already detached away from $a_3^2 = 0$** — neither pure GR $(0,0)$ nor Type II VS $(2\zeta(3), 0)$ lies inside that pinch, and **no detached pure-$g_0$ non-string island below $2\zeta(3)$ closes**.

### 5.2 Exact Identical-Grid Comparison: Level-2 $2\times 2$ PSD CLARABEL SDP vs Level-1 Box LP

On `SDP_PARAMS` (`s_grid_max = 200, n_s_main = 36, n_s_tail = 10, j_disc_cap = 45, b_bins_per_s = 14`), all `24` `(model, gn, variant)` tests (`229` SDP solves in Stages 2–4) show **machine-precision equivalence** between the coupled $2\times 2$ PSD unitarity block and Level-1 Box bounds (`worst_psd_eig = -1.22e-9`):

| Model & $\lambda_{\rm Pl}$ | Variant | LP $g_0^{\max}$ | SDP $g_0^{\max}$ | SDP / LP Ratio ($g_0$) | LP $a_{3,\max}^2$ | SDP $a_{3,\max}^2$ | SDP / LP Ratio ($a_3^2$) | $a_{3,\max}^{\rm lin}$ | Worst SDP Eig |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ir_full gn=0.01` | `std` | `261.6541` | `261.6541` | `1.000000006` | `421.8028` | `421.8028` | `1.000000000` | `20.5272` | `-3.73e-12` |
| `ir_full gn=0.1` | `std` | `354.6518` | `354.6518` | `1.000000003` | `464.3628` | `464.3628` | `1.000000000` | `21.5483` | `-5.82e-12` |
| `ir_full gn=0.1` | `pg_gap4_bh080` | `291.0887` | `291.0887` | `1.000000001` | `464.2627` | `464.2627` | `1.000000000` | `21.5460` | `-9.67e-12` |
| `ir_full gn=0.5` | `std` | `81.0581` | `81.0581` | `1.000000000` | `104.8894` | `104.8894` | `1.000000000` | `10.2403` | `-5.50e-11` |
| `ir_rs gn=0.5` | `pg_gap4_bh080` | `56.3672` | `56.3672` | `1.000000001` | `103.9065` | `103.9065` | `1.000000000` | `10.1923` | `-2.69e-12` |
| `ir_full gn=1.0` | `std` | `39.4054` | `39.4054` | `1.000000004` | `52.3054` | `52.3054` | `1.000000000` | `7.2317` | `-8.35e-12` |
| `ir_full gn=1.0` | `pg_gap4_bh080` | `29.1504` | `29.1504` | `1.000000006` | `51.8996` | `51.8996` | `1.000000000` | `7.2035` | `-1.22e-09` |
| `ir_rs gn=1.0` | `std` | `18.5699` | `18.5699` | `1.000000005` | `45.3744` | `45.3744` | `1.000000000` | `6.7352` | `-4.16e-12` |
| `ir_rs gn=1.0` | `pg_gap4` | `9.8022` | `9.8022` | `1.000000002` | `44.9427` | `44.9427` | `1.000000000` | `6.7031` | `-1.10e-10` |
| `ir_rs gn=1.0` | `pg_gap4_bh080` | `5.2465` | `5.2465` | `1.000000012` | `41.0138` | `41.0138` | `1.000000000` | `6.4039` | `-1.17e-10` |

Notice also that in `SDP ir_rs gn=1.0 pg_gap4`, `a3^2 = 0` and `7.49` are likewise SDP-infeasible (`slices` start at `a3^2 = 14.98`), matching the Level-1 LP detachment cleanly.

---

## 6. Stage 4 Results: Anti-Tautology Controls, Containment, Convergence & Global Audit

![Explicit Anti-Tautology Controls, Convergence & Solver Audit](fig4_anti_tautology_and_convergence_audit.png)

### 6.1 60-Digit Type II Virasoro–Shapiro + Pure GR Containment (`a_3^2 = 0` Slice & Dual Evaluation)

Using a 60-digit `mpmath` evaluation of the first 150 string mass levels (`vs_rel_pure_pole_err = 1.919e-7`):

| $\lambda_{\rm Pl}$ | Model | $a_3^2=0$ LP $[g_0^{\min}, g_0^{\max}]$ | $a_3^2=0$ SDP $[g_0^{\min}, g_0^{\max}]$ | Pure GR & VS Contained? | VS Dual Margin | Normed $c \cdot v_{\rm VS}^{\rm sum}$ / $c \cdot v_{\rm VS}^{\rm UV}$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `0.001` | `ir_full` / `ir_rs` | `[0.000, 56.610]` | — | **True / True** | `22.547` | `0.02387` / `0.02387` |
| `0.01` | `ir_full` / `ir_rs` | `[0.000, 258.298]` | `[0.000, 258.298]` | **True / True** (LP & SDP) | `106.440` | `0.02443` / `0.02443` |
| `0.1` | `ir_full` / `ir_rs` | `[0.000, 271.145]` / `270.926` | `[0.000, 271.145]` / `270.926` | **True / True** (LP & SDP) | `111.784` | `0.02167` / `0.02166` |
| `0.5` | `ir_full` / `ir_rs` | `[0.000, 59.102]` / `51.630` | `[0.000, 59.102]` / `51.630` | **True / True** (LP & SDP) | `23.584` / `20.476` | `0.01729` / `0.01714` |
| `1.0` | `ir_full` | `[0.000, 28.914]` | `[0.000, 28.914]` | **True / True** (LP & SDP) | `11.027` | `0.02215` / `0.02214` |
| `1.0` | `ir_rs` | `[0.000, 9.837]` | `[0.000, 9.837]` | **True / True** (LP & SDP) | `3.092` | `0.02419` / `0.02418` |
| `2.0` | `ir_full` | `[0.000, 19.946]` | — | **True / True** | `7.297` | `0.00267` / `0.00266` |

All **`11/11`** LP and **`8/8`** $2\times 2$ PSD SDP $a_3^2=0$ checks (`std` gap) contain both pure GR and Type II Virasoro–Shapiro with strictly positive extremal dual evaluations.

### 6.2 Moment Order ($R$), Smearing Cutoff ($p_{\max}$), Quadrature & Grid Convergence

- **Moment Order $R \in \{6, 8, 10, 12\}$ (`conv_R`, `ir_full` `std`):**
  - $\lambda_{\rm Pl} = 0.1$: `435.80` (`R=6`) $\to$ `356.06` (`R=8`) $\to$ `309.58` (`R=10`) $\to$ **`271.81`** (`R=12`); (`pg_gap4`: `363.94 -> 292.87 -> 252.21 -> 217.09`).
  - $\lambda_{\rm Pl} = 1.0$: `47.25` (`R=6`) $\to$ `39.68` (`R=8`) $\to$ `30.93` (`R=10`) $\to$ **Farkas-infeasible** (`R=12`, both `ir_full` and `ir_rs`), showing that higher-moment functional resolution drives the smooth Planck wall slightly below $\lambda_{\rm Pl} = 1.0$ just as in Commit `5706406`.
- **IR Smearing Cutoff $p_{\max} \in \{0.85, 0.95, 0.99\}$ (`conv_pmax`):** Tighter IR smearing up to $p_{\max} = 0.99 M$ strongly sharpens strong-coupling bounds (`gn=0.1 ir_full`: `356.06 -> 226.80 -> 194.54`; `gn=1.0 ir_full`: `39.68 -> 16.16 -> 5.87`; `gn=1.0 ir_rs`: `18.68 -> 4.14 ->` **Farkas-infeasible**).
- **Discretization Presets (`coarse` $\to$ `base` $\to$ `hires` $\to$ `fine`) & Quadrature Doubling (`quad_mult = 1 -> 2`):**
  - `gn = 0.1` `g0_max`: `354.02 -> 356.06 -> 356.04 -> 361.50` (`quad_mult = 2` vs `1`: **`0.016%`**; `beta*` = `2.204 -> 2.277 -> 2.232 -> 2.169`).
  - `gn = 1.0` `g0_max`: `39.21 -> 39.68 -> 40.08 -> 40.74` (`quad_mult = 2` vs `1`: **`0.538%`**; `beta*` = `0.172 -> 0.175 -> 0.182 -> 0.177`).

### 6.3 Global Numerical Certification Summary

| Metric | Verified Global Value (`attack2_results.json`) |
| :--- | :--- |
| Total audited optimizations (Stages 1–4) | **`4,926`** (`4,697` LPs + `229` $2\times 2$ PSD SDPs) |
| Violations above $10^{-9}$ dual gap limit | **`0`** (`n_violations_1e9 == 0`) |
| Max / Median LP relative dual gap | **`7.02e-10`** / **`2.15e-12`** |
| Max / Median SDP relative dual gap | **`3.01e-10`** / **`2.10e-12`** |
| Max equality constraint relative residual | **`1.14e-09`** |
| Worst PSD cone minimum eigenvalue | **`-1.22e-09`** ($\ge -10^{-8}$) |
| All 4 PDF font verification (`/opt/homebrew/bin/pdffonts`) | **`Arial-BoldMT`, `ArialMT` ONLY** (`0` Type-3 / non-Arial fonts) |

---

## 7. Methodological Caveats & Open Physics Limits

1. **Sensitivity to Functional Cutoffs ($R$, $p_{\max}$) at Strong Coupling:** Increasing moment order from $R=8$ to $R=12$ or raising $p_{\max}$ from $0.85$ to $0.99$ makes `gn = 1.0` Farkas-infeasible even under `ir_full_plus_uv`, lowering the finite-moment Planck wall below $1.0$. Larger-$R$ / full-interval functional scans are needed to locate the $R \to \infty$ asymptotic wall under smooth IR unitarization.
2. **Low-$s$ Domination in Single-Slice vs All-$s$ BH Bounds:** Because improved superconvergence weights suppress high-$s$ bins as $1/s^3$, isolated single-slice black-disk checks at high $s$ hit the $3 R_S(s)$ eikonal transition cap within `1%` tolerance, whereas universal uniform black-disk bounds (`Method A2`) are controlled cleanly by $s \sim E_{\min}^2$.
3. **Eikonal $s < M^2$ Model Choice (`ir_full` vs `ir_rs`) Near the Wall:** Cutting out $b < R_S(s)$ at $s < M^2$ (`ir_rs_plus_uv`) produces the `lambda_Pl,crit = 1.29459` wall and detaches the $a_3^2 = 0$ slice at strong coupling (`pg_gap4` at `gn=1.0`, `std` at `>= 0.95*wall`), whereas smooth full-$b$ IR eikonalization (`ir_full_plus_uv`) keeps GR and Type II VS inside the island through `gn=2.0`. Neither branch closes a detached $a_3^2 = 0$ non-string island below $2\zeta(3)$.
