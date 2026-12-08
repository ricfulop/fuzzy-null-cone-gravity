# Wave 44 Track 3 (`W44-SCATTER`): Gap-Ghost 4-Point Decoupling & Crossing-Symmetric Spin-2 + Photon Scattering Above `625/36` Scored Live on `W26-1R2`

## Executive Summary & Frozen Verdict

- **Frozen Verdict (`verdict.py`)**: **`PARTIAL_S1_OR_S2_ONLY`**
- **Sub-Verdict**: **`S2_POLE_FREE_CONTINUUM_W261R2_ADMISSIBLE_WITH_S1_IR_OBSTRUCTION`**
- **Branch**: `research/wave44-scatter-gap-ghost-and-spin2-w261r2-2026-12-08`
- **Base Commit**: `9a62ab4147278e8bb5a6a19fb6c58462354e852f` (zero quarantined ancestors)
- **Task-0 Freeze Commit**: `1d7dc02b96ed3d53a7f54e6ab1e402f7a68c266a` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` verified byte-identical)
- **Pinned `W26-1R2` Gate**: `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py` (`AMD-01` formally `ACCEPTED` / `PATCH_VERIFIED`, `BOUNDS_SHA256 = eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`)
- **Compute Spend**: `$0` remote cloud / `$0` GPU (100% single-threaded local CPU + Lean `4.36.0 -j1`)

Wave 44 Track 3 resolves both open scattering questions from Wave 43 with exact arithmetic, outward-rounded 192-bit Arb certification, live `W26-1R2` scoring, and a Pure-`Init` Lean `4.36.0` proof (`43` theorems, `0` sorry, `0` warnings, `26/26` semantic mutations killed):

1. **Pillar S1 (`S1_IR_AMPLIFICATION_OBSTRUCTION = True`, `S1_DECOUPLES = False`)**: Although the total negative residue of `W43-FUSION-B`'s rational-Pick $q$-lattice gap ghosts decays as $M_0(A) = O(A^{-1})$ under `task_map` (or stays constant under fixed UV cutoffs $\Lambda_q = M_P$ and $\Lambda_q = \Lambda_{\rm SMG} = 3.29 \times 10^{15}\text{ GeV}$), the lowest gap pole packs down to $z_1 < t_1 = 4\mu^2 \sim 16\pi^2 \Lambda_q^2 / A^2$. Consequently, the inverse-pole factors $1/z_j^m$ **violently amplify** every dispersive moment $m \ge 1$:
   - $M_1(A) = \Theta(\ln A)$ across all three scale maps (`6.9665e-2` at $A = 128$ to `2.5624e-1` at $A = 65536$).
   - $M_m(A) = \Theta(A^{3(m-1)})$ under `task_map` (slopes `+2.999`, `+5.998`, `+8.998` for $m = 2, 3, 4$) and $\Theta(A^{2(m-1)} / \Lambda_q^{2(m-1)})$ under both fixed cutoffs (slopes `+1.999`, `+3.998`, `+5.998`).
   - In `W26-1R`'s exact moment-preserving IR smearing functional `MPS(3,2)`, the $J = 2$ ghost contribution is strictly $\epsilon$-independent and blows up negatively as $-A^3$ (`task_map`, reaching `-1.0187e8` at $A = 65536$) and $-A^4$ (`fixed_MP` `-1.6691e12`, `fixed_Lambda_SMG` `-3.0462e6`). Injecting the $A = 65536$ `fixed_Lambda_SMG` ghost shift into live `W26-1R2` yields `REJECT_SINGLE_CHANNEL` with `min_single_channel_margin = -3.0458e6`, failing 8/10 bounds.
   - Excising IR ghosts below $z_{\min} = 10^{-4}\Lambda_q^2$ still does not rescue decoupling: the remaining discrete ghost measure converges weakly (within `6.1e-7` at $m=0$ to `4.68e-2` at $m=4$) to a non-vanishing $O(1)$ wrong-sign continuum Stieltjes cut $d\nu_\infty(t)$.

2. **Pillar S2 (`S2_COMPLETION_PASS = True`, `S2_POLE_FREE_CONTINUUM_PASS = True`, `S2_FINITE_SPIN_CUTOFF_NOGO = True`)**:
   - **Tightened Multi-Spin Optical Dual & Universal Finite-Spin Cutoff No-Go**: Extending `W43-FUSION-A`'s two-spin bound (`-625/18`, $\max(b_0, b_4) \ge 625/36 \approx 17.3611$) to all even spins $J \in \{0, 2, \dots, 20\}$, we prove symbolically $d_J = a_0 - a_J = 4 H_J$ and derive exact rational floors:
     $$\sum_{k=0}^{10} b_{2k} \ge \frac{854293214546389643}{4657157311756950} \approx 183.436624 \quad (5.28\times\text{ tighter than } 625/18),$$
     $$\max_{J \le 20} b_J \ge 4 H_{20}^2 = \frac{3117562300468225}{60213751101504} \approx 51.774923 \quad (2.98\times\text{ tighter than } 625/36),$$
     independently confirmed by `cvxpy` CLARABEL to relative error $\le 2.96 \times 10^{-10}$. Furthermore, we prove in Lean (`no_finite_spin_cutoff_for_any_Jmax`) that **no finite spin truncation $J_{\max} < \infty$** can satisfy elastic unitarity together with the graviton $t$-channel pole (spin-2-only witness trace `-242/225`).
   - **Pole-Free Continuum vs. Hybrid Constructions Scored Live on `W26-1R2`**: Higher-spin *continuum* absorptive support ($J \to \infty$) is strictly required, but **sharp massive poles on the physical sheet are not**. Among three crossing-symmetric coupled $(hh, h\gamma, \gamma\gamma)$ constructions with genuine $O(s^2)$ IR elastic box absorption ($b_0 = 21603.3$, $\sum_{J \le 20} b_J = 116757.6 \gg 183.44$):
     - **Mechanism (a)** (un-Reggeized additive Mandelstam double-spectral continuum) fails Regge softening (`regge_exp = 2.288 >= 2.0`) and violates high-$s$, high-$J$ unitarity (`min_eig = -8.2938e-11` at $s = 25.5 M_{\rm UV}^2$, $C^-$, $J = 20$).
     - **Mechanism (b)** (pole-free scale-smeared Type-II Virasoro-Shapiro continuum + crossing-symmetric Euler-Heisenberg $F^4$ continuum + Reggeized IR elastic box) **passes all 9/9 checks** (`pole_free_continuum = True`, crossing residual `2.393e-16`, Einstein pole error `3.273e-12`, coupled partial-wave unitarity `min_eig = +3.5749e-30 > 0` across all $J = 0..20$ and $s/M_{\rm UV}^2 \in [10^{-8}, 100.5]$, `regge_exp = 1.35412 < 2.0`) and scores **`status == "ADMISSIBLE"`** live on `W26-1R2` (`min_single_channel_margin = +108.1333`, `min_coupled_margin = +279.9721`) at both $M_{\rm UV} = 3.29 \times 10^{15}\text{ GeV}$ and $10^{16}\text{ GeV}$.
     - **Mechanism (c)** (causal second-sheet finite-width resonances $\Gamma/M = 0.1$ + 30% continuum with non-zero $\hat{\beta}=1.0, \hat{f}_2=0.4, \hat{g}_3=0.5, \hat{c}_{R^2 F^2}=0.25$) **passes all 8/8 gated criteria** (`pole_free_continuum = False`, `min_eig = +3.5749e-30 > 0`, `regge_exp = 1.38421 < 2.0`, live `W26-1R2` **`ADMISSIBLE`** with `min_single_channel_margin = +107.1333`, `min_coupled_margin = +279.9721`).

---

## Pillar S1: Gap-Ghost 4-Point Dispersive Moments & IR Amplification Obstruction

### Exact Laurent Generating Identity & Lower Bounds

For `W43-FUSION-B`'s rational-Pick $q$-lattice propagator $G_q(s) = -1/(-s + s^2 \Pi_q(s))$ with $\Pi_q(s) = \sum_{n=1}^{n_{\max}} w_n / (t_n - s)$, $t_n = 4\mu^2 [n]_q^2$, $w_n = c_k (t_n - t_{n-1}) = c_k (4\mu^2) [2n-1]_q$, $c_k = \frac{73}{480\pi^2}$, and $n_{\max} = \lfloor (p-1)/2 \rfloor$ ($p = k + 2$, $k = \lfloor A/4 \rfloor$), every gap zero $z_j \in (t_{j-1}, t_j)$ carries a strictly negative residue $r_j = -1 / (z_j^2 F'(z_j)) < 0$. Separating the massless graviton pole $1/s$ gives:

$$G_q(s) - \frac{1}{s} = \sum_{j=1}^{n_{\max}} \frac{r_j}{s - z_j} = \sum_{m=1}^{\infty} M_m(A)\, s^{m-1} = \frac{\Pi_q(s)}{1 - s \Pi_q(s)}, \qquad M_m(A) = \sum_{j=1}^{n_{\max}} \frac{|r_j|}{z_j^m}.$$

Expanding $\Pi_q(s) = \sum_{r \ge 1} P_r s^{r-1}$ with exact positive lattice inverse moments $P_r = \sum_{n=1}^{n_{\max}} w_n / t_n^r = \frac{c_k}{(4\mu^2)^{r-1}} \sum_{n=1}^{n_{\max}} \frac{[2n-1]_q}{[n]_q^{2r}}$ yields the closed-form algebraic identities (certified in Lean `laurent_generating_identity` and `laurent_strict_dominance`):

$$M_0 = \frac{W'}{1 + W'}, \quad M_1 = P_1, \quad M_2 = P_2 + P_1^2, \quad M_3 = P_3 + 2 P_1 P_2 + P_1^3, \quad M_4 = P_4 + 2 P_1 P_3 + P_2^2 + 3 P_1^2 P_2 + P_1^4,$$

where $W' = c_k \Lambda_q^2$. Dropping positive lattice terms $n \ge 2$ gives the rigorous analytic lower bound $M_m(A) > P_m(A) > c_k / (4\mu^2)^{m-1}$ for all $m \ge 2$. Since $4\mu^2 = \Lambda_q^2 / [n_{\max}]_q^2 \sim 16\pi^2 \Lambda_q^2 / A^2$, the exact asymptotic scalings follow immediately:
- **Fixed UV cutoff** ($\Lambda_q = M_P$ or $\Lambda_q = \Lambda_{\rm SMG}$): $M_m(A) = \Theta\!\left(A^{2(m-1)} / \Lambda_q^{2(m-1)}\right)$ for $m \ge 2$ (Lean: `s1_fixed_cutoff_m2..m4`).
- **`W43-FUSION-B` task map** ($\Lambda_q^2 = M_P^2 / k = 4 M_P^2 / A$): $M_0(A) = \Theta(A^{-1})$ while $M_m(A) = \Theta(A^{3(m-1)})$ for $m \ge 2$ (Lean: `s1_task_map_m2..m4`).
- **Diagnostic horizon map** ($4\mu^2 = 16\pi / A$): $M_m(A) = \Theta(A^{m-1})$ for $m \ge 2$.

### Certified Numerical Results Across Area Rungs (`A = 128 .. 65536`)

Across $A \le 1024$, 192-bit outward-rounded Arb individually brackets every gap zero $z_j$ and certifies direct root-sum agreement with the Laurent identity to `6.536e-53` max relative error. Across all 10 rungs up to $A = 65536$ ($n_{\max} = 8192$ poles), the shifted-variable direct solver agrees with the 192-bit Laurent enclosure to `1.641e-15` max relative error (`4.706e-16` on $M_0$ sum rule, `2.364e-15` against pinned `W43-FUSION-B/results/s4_b2_spectral.json`).

| Scale Map | Rung $A$ ($n_{\max}$) | $4\mu^2$ [$M_P^2$] | $M_0(A)$ | $M_1(A)$ | $M_2(A)$ | $M_3(A)$ | $M_4(A)$ | $\Delta_{\rm MPS}^{(J=2,hh)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `task_map` | 128 (16) | `2.683e-04` | `4.813e-04` | `6.966e-02` | `7.583e+01` | `2.264e+05` | `8.080e+08` | `-9.096e-01` |
| `task_map` | 4096 (512) | `9.156e-09` | `1.505e-05` | `1.710e-01` | `2.225e+06` | `1.942e+14` | `2.033e+22` | `-2.505e+04` |
| `task_map` | 65536 (8192) | `2.244e-12` | `9.405e-07` | `2.562e-01` | `9.078e+09` | `3.234e+21` | `1.382e+33` | `-1.019e+08` |
| **Top-4 Slope** | **`task_map`** | — | **`-1.000`** | **`+0.138` ($\ln A$)** | **`+2.999`** | **`+5.998`** | **`+8.998`** | **`+2.998`** |
| `fixed_MP` | 128 (16) | `8.587e-03` | `1.518e-02` | `6.966e-02` | `2.374e+00` | `2.214e+02` | `2.469e+04` | `-2.915e+01` |
| `fixed_MP` | 4096 (512) | `9.376e-06` | `1.518e-02` | `1.710e-01` | `2.172e+03` | `1.852e+08` | `1.893e+13` | `-2.565e+07` |
| `fixed_MP` | 65536 (8192) | `3.676e-08` | `1.518e-02` | `2.562e-01` | `5.541e+05` | `1.205e+13` | `3.142e+20` | `-1.669e+12` |
| **Top-4 Slope** | **`fixed_MP`** | — | **`0.000`** | **`+0.138` ($\ln A$)** | **`+1.999`** | **`+3.998`** | **`+5.998`** | **`+3.998`** |
| `fixed_Lambda_SMG` | 128 (16) | `1.567e-08` | `2.812e-08` | `6.966e-02` | `1.298e+06` | `6.637e+13` | `4.056e+21` | `-5.312e-05` |
| `fixed_Lambda_SMG` | 4096 (512) | `1.711e-11` | `2.812e-08` | `1.710e-01` | `1.190e+09` | `5.561e+19` | `3.115e+30` | `-4.682e+01` |
| `fixed_Lambda_SMG` | 65536 (8192) | `6.708e-14` | `2.812e-08` | `2.562e-01` | `3.036e+11` | `3.618e+24` | `5.169e+37` | `-3.046e+06` |
| **Top-4 Slope** | **`fixed_Lambda_SMG`** | — | **`0.000`** | **`+0.138` ($\ln A$)** | **`+1.999`** | **`+3.998`** | **`+5.998`** | **`+3.998`** |

### `MPS(3,2)` Exact $\epsilon$-Independence & $O(1)$ Wrong-Sign Continuum Weak Limit

For `W26-1R`'s universal smearing polynomial $\phi_{\rm univ}(p) = (1 - p)^6 (23 p + 30 p^2 + 395 p^3)$, exact integration (verified against pinned `W26-1R/mps.py` and in Lean `phiUniv_moments_exact`) gives $\mu_0 = 1$, $\mu_2 = 221/1980$, $\mu_4 = 16/693$, $\mu_6 = 15/2288$, with zero `MPS(3,2)` moment defects for $m = 0, 1, 2$. Because $P_2(1 - 2 M^2 p^2 / z_j)$ has degree 2 in $p^2$, the smeared $J = 2$ ghost shift at $M = \Lambda_q$ is **strictly independent of the IR smearing scale $\epsilon$**:

$$\Delta_{\rm MPS}^{(J=2,hh)} = -\mu_0 \Lambda_q^2 M_1 + 6\mu_2 \Lambda_q^4 M_2 - 6\mu_4 \Lambda_q^6 M_3,$$

which is guaranteed strictly negative as soon as $\Lambda_q^2 M_3 / M_2 \ge 1547/320 \approx 4.834$ (Lean: `mps32_j2_ghost_shift_negative`). Even if all IR gap ghosts below $z_{\min} = 10^{-4}\Lambda_q^2$ are manually excised, the surviving discrete ghost moments at $A = 65536$ match the non-vanishing $O(1)$ continuum wrong-sign Stieltjes cut $d\nu_\infty(t) = \frac{c_k\,dt}{(1 - c_k t\ln((\Lambda_q^2 - t)/t))^2 + (\pi c_k t)^2}$ within relative error `6.09e-7` ($m=0$), `3.42e-3` ($m=1$), `1.93e-2` ($m=2$), `3.34e-2` ($m=3$), and `4.68e-2` ($m=4$).

![Pillar S1 Gap-Ghost IR Amplification](figures/fig1_s1_gap_ghost_amplification.png)

---

## Pillar S2: Multi-Spin Optical Duals, Coupled Unitarity, & Live `W26-1R2` Scoring

### Exact Multi-Spin Optical Dual & Universal Finite-Spin Cutoff No-Go

For equal-helicity $h^+ h^+ \to h^+ h^+$ scattering normalized to unit Einstein residue, the partial-wave projection of the $t$-channel graviton pole yields exact real differences $d_J = a_0 - a_J = 4 \int_0^1 \frac{1 - P_J(z)}{1 - z^2}\, dz = 4 H_J$ (verified symbolically in `sympy` for all even $J \in \{0, 2, \dots, 20\}$ and certified in Lean `dJ_low_exact`, `dJ_high_exact`, `dJ_strict_mono_step2`). Elastic unitarity at order $s^2$ requires $b_J \ge a_J^2 = (a_0 - d_J)^2$ for every even $J$. Completing the square eliminates the IR-divergent constant $a_0$ identically (Lean: `multispin_variance_floor`):

$$\sum_{k=0}^{N} b_{2k} \ge \sum_{k=0}^{N} (d_{2k} - \bar{d})^2 = \sum_{k=0}^N d_{2k}^2 - \frac{1}{N+1}\left(\sum_{k=0}^N d_{2k}\right)^2, \qquad \max_{0 \le k \le N} b_{2k} \ge \frac{d_{2N}^2}{4} = 4 H_{2N}^2.$$

- Reproducing `W43-FUSION-A` ($J \in \{0, 4\}$, $d_4 = 25/3$): sum floor $625/18$ (dual trace `-625/18`), minimax floor $625/36 \approx 17.361111$.
- Tightened 11-spin dual ($J \in \{0, 2, \dots, 20\}$, $d_{20} = 55835135/3879876$): exact sum floor `854293214546389643 / 4657157311756950` ($\approx 183.436624$, `cvxpy` CLARABEL rel err `2.96e-10`) and exact minimax floor `3117562300468225 / 60213751101504` ($\approx 51.774923$, `cvxpy` CLARABEL rel err `1.75e-10`).
- **Universal Finite-Spin Cutoff No-Go**: Because $d_{J_{\max}+2} < d_{J_{\max}+4}$ for every $J_{\max} \in \mathbb{N}$ (Lean: `no_finite_spin_cutoff_for_any_Jmax`), setting $b_J = 0$ for $J > J_{\max}$ is strictly infeasible for *every* finite spin cutoff. For spin-2-only ($J_{\max} = 2$), the $(J_1, J_2) = (4, 6)$ witness gives exact dual trace `-242/225 < 0`.

### Coupled $(hh, h\gamma, \gamma\gamma)$ Mechanisms Scored Live on `W26-1R2`

Every mechanism shares an exact $s \leftrightarrow t \leftrightarrow u$ crossing-symmetric architecture in $(hh, h\gamma, \gamma\gamma)$ incorporating the graviton pole, genuine $O(s^2)$ IR elastic box absorption regulated at $m_{\rm IR}/M_{\rm UV} = 10^{-6}$ ($b_0 = 21603.328$, $\sum_{J \le 20} b_J = 116757.553$), and UV spectral completions tested at $M_{\rm UV} = \Lambda_{\rm SMG} = 3.29 \times 10^{15}\text{ GeV}$ (plus $10^{16}\text{ GeV}$ sensitivity):

| Mechanism | Pole-Free? | Crossing Res. | Einstein Err. | $b_{\max}(0,4)$ vs `625/36` | $\sum_{J\le 20} b_J$ vs `183.44` | Coupled Unitarity $\min\lambda$ ($J=0..20$) | Regge Exp. ($<2.0$) | Live `W26-1R2` Status | Min Single / Coupled Margin | Gate Result |
|---|:---:|---:|---:|---:|---:|---:|---:|:---:|---:|:---:|
| **(a) Mandelstam DS** (un-Reggeized) | Yes | `3.980e-16` | `3.272e-12` | `21603.3` (PASS) | `116757.6` (PASS) | **`-8.294e-11`** (`s=25.5`, $C^-, J=20$, **FAIL**) | **`2.2884`** (**FAIL**) | `ADMISSIBLE` | `+108.133` / `+279.972` | **FAIL** |
| **(b) Pole-Free Regge Continuum** | **Yes** | `2.393e-16` | `3.273e-12` | `21603.3` (PASS) | `116757.6` (PASS) | **`+3.575e-30`** (all $s, J$, **PASS**) | **`1.3541`** (**PASS**) | **`ADMISSIBLE`** | **`+108.133` / `+279.972`** | **PASS (9/9)** |
| **(c) Hybrid Finite-Width ($\Gamma/M=0.1$)** | No | `1.196e-16` | `3.277e-12` | `21603.3` (PASS) | `116757.6` (PASS) | **`+3.575e-30`** (all $s, J$, **PASS**) | **`1.3842`** (**PASS**) | **`ADMISSIBLE`** | **`+107.133` / `+279.972`** | **PASS (8/8)** |
| **Mech (b) @ $10^{16}\text{ GeV}$** | **Yes** | `2.393e-16` | `3.273e-12` | `21603.3` (PASS) | `116757.6` (PASS) | **`+3.051e-28`** (**PASS**) | **`1.3541`** (**PASS**) | **`ADMISSIBLE`** | **`+108.133` / `+279.972`** | **PASS (9/9)** |

- **Extracted Wilson Ratios (Live `W26-1R2` Inputs)**:
  - **Mech (b)** (scale-smeared Type-II Virasoro-Shapiro + Euler-Heisenberg $F^4$ continuum): $\hat{g}_2 = 2.0$, $\hat{c}_{hh} = 0.820084$ ($\hat{g}_0^{(R^4)} = 0.8201$, $\hat{g}_2^{(D^4 R^4)} = 0.1944$, $\hat{g}_3^{(D^6 R^4)} = 0.4154$), $\hat{\beta} = \hat{f}_2 = \hat{g}_3 = \hat{c}_{R^2 F^2} = 0$. All 6 single-channel (`A5`, `A1c`, `W26_1R_hgamma_beta2_univ`) and 4 coupled-SDP (`W26_1R_witness_pure_g2`, `rn_wgc_2x2/4x4/5x5`) margins are strictly positive (`+108.13` to `+1433.92`).
  - **Mech (c)** (second-sheet finite-width resonances + 30% continuum): $\hat{g}_2 = 2.0$, $\hat{f}_2 = 0.4$, $\hat{g}_3 = 0.5$, $\hat{\beta} = 1.0$, $\hat{c}_{R^2 F^2} = 0.25$, $\hat{c}_{hh} = 1.210047$. All 10 live `W26-1R2` margins are strictly positive (`+107.13` to `+1429.52`).
- **Live `W26-1R2` Boundary & Negative-Control Scans**:
  - Sweeping $\hat{\beta}$ on Mech (c) crosses the live `W26_1R_hgamma_beta2_univ` wall between $\hat{\beta} = 10.0$ (`ADMISSIBLE`, margin `+8.133`) and $\hat{\beta} = 10.4$ (`REJECT_SINGLE_CHANNEL`, margin `-0.0267`).
  - Sweeping $\hat{g}_2$ isolates the exact coupled-SDP-only exclusion strip $\hat{g}_2 \in [-310, -280]$ (`status == "REJECT_COUPLED_SDP"`, `excluded_only_by_coupled_sdp == True`), transitioning to `REJECT_SINGLE_CHANNEL` at $\hat{g}_2 = -320$.
  - **Cross-Pillar Negative Control**: Feeding S1's $A = 65536$ `fixed_Lambda_SMG` `MPS(3,2)` ghost shift (`-3.0462e6`) into live `W26-1R2` yields `REJECT_SINGLE_CHANNEL` (`min_single_channel_margin = -3.0458e6`, `min_coupled_margin = -3.4108e6`), violating 8/10 bounds.
  - Quadrature doubling (`96` vs `192` Gauss-Legendre panels) agrees to max relative difference `3.239e-6`.

![Pillar S2 Multi-Spin Optical Duals, Coupled Unitarity, and Live W26-1R2 Scoring](figures/fig2_s2_scattering_and_w261r2.png)

---

## Pure-`Init` Lean `4.36.0` Formal Certificate

`lean/W44Scatter.lean` compiles cleanly under `lean -j1` (`Lean 4.36.0`, zero external imports, zero warnings, zero `sorry`, zero `axiom` declarations, zero `native_decide`):
- **Theorems Proven**: **43** covering both pillars:
  - Pillar S1: `laurent_generating_identity`, `laurent_coefficients_unique`, `laurent_strict_dominance`, `lattice_sum_ge_first`, `gap_pole_residue_negative`, `ghost_sum_rule_pos`, `sm48_weyl_anomaly`, `s1_fixed_cutoff_m2..m4`, `s1_task_map_m2..m4`, `phiUniv_expansion_exact`, `phiUniv_moments_exact`, `mps32_j2_ghost_shift_negative`.
  - Pillar S2: `dJ_step2`, `dJ_strict_mono_step2`, `dJ_low_exact`, `dJ_high_exact`, `universal_two_spin_sum_floor`, `universal_two_spin_minimax_floor`, `w43_fusion_a_two_spin_bound`, `w43_fusion_a_dual_trace`, `multispin_quadratic_bound`, `multispin_variance_floor`, `multispin_11_exact_floors`, `finite_spin_cutoff_nogo`, `no_finite_spin_cutoff_for_any_Jmax`, `spin2_only_cutoff_dual_witness`, `mandelstam_threshold_dominance`, `unitarity_convention_equiv`, `coupled_2x2_psd`, `euler_heisenberg_g2_exact`.
- **Axiom Audit**: `#print axioms` on all 43 theorems uses only `["Classical.choice", "Quot.sound", "propext"]`.
- **Semantic Mutation Suite**: **26 / 26 (`100%`)** targeted semantic falsifications rejected with non-zero exit code by `lean -j1 --stdin`.

---

## Honest Open Limits & Scope Boundaries

1. **No Claim of Full 4D Quantum-Gravitational Consistency**: Passing `W26-1R2` and perturbative coupled partial-wave unitarity across $J = 0..20$ and $s \le 100.5 M_{\rm UV}^2$ certifies sub-Planckian EFT/UV scattering consistency of explicit 4-point amplitudes only; it does **not** constitute a proof of non-perturbative 4D quantum-gravitational consistency, multi-point ($n \ge 5$) factorization, or UV finiteness to all loop orders.
2. **Trans-Planckian Eikonalization Remains Open**: At $s \gtrsim M_P^2$ ($s/M_{\rm UV}^2 \gtrsim 5.5 \times 10^5$ for $M_{\rm UV} = 3.29 \times 10^{15}\text{ GeV}$), weak-coupling tree+1-loop amplitudes violate partial-wave unitarity without non-perturbative eikonal / black-hole resummation. This domain lies outside `W26-1R2` (`M < M_P/2`) and is not claimed here.
3. **Infinite-Spin Continuum Support Is Required**: Even though Mechanism (b) eliminates sharp massive poles on the physical sheet, the universal Lean theorem `no_finite_spin_cutoff_for_any_Jmax` proves that genuine higher-spin absorptive support extending to $J \to \infty$ (continuum double-spectral / Reggeized exchange) cannot be replaced by any finite-spin truncation $J_{\max} < \infty$.
4. **S1 Gap-Ghost Obstruction Is Structural**: `W43-FUSION-B`'s rational-Pick $q$-lattice cannot achieve 4-point dispersive decoupling by scaling $A \to \infty$ or by cutting off IR ghosts, because the underlying continuum limit retains an $O(1)$ wrong-sign Stieltjes cut $d\nu_\infty(t)$ whenever the self-energy shifts the graviton pole into a positive-Pick-weight continuum with $W' > 0$.
5. **Regulator Non-Equivalence & Refuted-Gate Exclusion**: Paper I and Paper II nonlinear regulators are distinct and are never equated in this work. Refuted `W26-1` is never cited as valid; all live EFT gating uses the pinned, `AMD-01`-verified `W26-1R2` gate (`BOUNDS_SHA256 = eef277c3...`).

---

## Offline Single-Threaded Reproduction

From the repository root (strictly offline, `$0` remote spend, single-threaded CPU):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
uv run --offline --isolated --no-project --python 3.12 \
  --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath \
  --with numpy --with scipy --with cvxpy --with matplotlib \
  --with pillow --with pytest \
  python -B -W error exploratory/wave44_scatter_gap_ghost_and_spin2_w261r2/reproduce.py --check
```
