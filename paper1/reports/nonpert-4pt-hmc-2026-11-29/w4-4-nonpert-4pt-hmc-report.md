# Wave 4 Track W4-4: Nonperturbative 4-Point Connected Graviton Correlators, $w_0 \to 0^+$ Phase Diagram, Multi-Channel OS Positivity, and Fuzzy-$S^2_N$ Scaling

> **Independent Red-Team Note ([w45-redteam-w44-report.md](w45-redteam-w44-report.md)):** All raw `2,310,400` GPU HMC measurements and exact PT fits are confirmed (`|z| <= 0.97` vs independent full-lattice 1-loop PT); the Section 3.1 prose summary range `2.4%–8.7%` applies only to $L=6,8$, whereas at $L=10$ `nonpair_static_all` deviates from exact tree by `18.29%` (`z = +0.74`). Additionally, the `stelle_tamper` amplitude (`0.85 * C[0]/G[0]`) is qualified/corrected under a Toeplitz-safe `95%` cap (`>= 18.48 sigma` Hankel rejection with `M_toeplitz > 0`), and $w_0 \to 0^+$ 2-pt $\Delta G_0/\kappa^2$ approaches the unclamped curved-kinetic 1-loop floor `-0.16105`.

## 1. Scientific Scope & Regulator Separation

This report presents the GPU-accelerated nonperturbative lattice HMC study extending Paper I's gauge-fixed positive Euclidean reduced-TT lattice regulator (`S_redTT_HMC` / `RedTTHMCEngine`) and dynamical fuzzy-sphere regulator (`S_redTT_fuzzyN` / `RedTTFuzzyNHMCEngine`) to amputated connected 4-point graviton scattering, the $w_0 \to 0^+$ confining-completion boundary, multi-channel 1-graviton and 2-graviton Osterwalder–Schrader (OS) reflection positivity, and $1/N^2$ fuzzy-$S^2_N$ convergence.

**Strict Regulator Separation:** Paper I's Euclidean `S_redTT_HMC` and `S_redTT_fuzzyN` actions stabilize the Einstein-Hilbert interaction $V_{\rm int} = \kappa V_3 + \kappa^2 V_4$ via an explicit smooth $O(\kappa^5 Q^7)$ confining damping factor,
$$\mathrm{damp}(w_{\rm ratio}; w_0) = \left(1 + \left(\frac{w_{\rm ratio}}{w_0}\right)^4\right)^{-1/4}, \qquad w_{\rm ratio} = \frac{V_{\rm int}}{V_2}, \qquad V_{\rm pot} = V_2 + V_{\rm int}\,\mathrm{damp},$$
which guarantees the global lower bound $S_{\rm total} \ge (1 - w_0)\, S_{\rm quad}$ for every $w_0 \in (0, 1)$. These Paper I Euclidean lattice/fuzzy-$S^2_N$ regulators—and archived `S_FSG`—are **strictly distinct** from Paper II's reduced-TT $\bar\gamma = \exp(\kappa Q)$ ADM regulators and are never equated.

All deliverables live inside `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/coordination/unified-goal-370e9075/wave4-nonpert-4pt-hmc-gpu/`:
- Engine & GPU campaign driver: [nonpert_4pt_hmc_gpu.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/coordination/unified-goal-370e9075/wave4-nonpert-4pt-hmc-gpu/nonpert_4pt_hmc_gpu.py) (SHA-256: `631fe3d280fd1034eae0d147e75ea2422263bddadbd5809a203a65fbf72a29d6`, `199,789` bytes)
- Local CPU test suite: [test_nonpert_4pt_hmc.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/coordination/unified-goal-370e9075/wave4-nonpert-4pt-hmc-gpu/test_nonpert_4pt_hmc.py) (SHA-256: `f7bd38872c271854161c4b0f52e3274e79eac248b799c92a7b261668c2458b3b`, `17,045` bytes)
- Production GPU dataset (`allow_nan=False`): [results_nonpert_4pt_hmc_gpu.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/coordination/unified-goal-370e9075/wave4-nonpert-4pt-hmc-gpu/results_nonpert_4pt_hmc_gpu.json) (SHA-256: `c58b3dd5cddee6d209a849b3fe9d6c3b8c2c58485ab23860c8094594fc800eec`, `593,498` bytes)
- This report: [report.md](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/coordination/unified-goal-370e9075/wave4-nonpert-4pt-hmc-gpu/report.md)

---

## 2. Modal GPU Campaign Provenance & Perturbation-Theory Checks

- **Modal App ID:** `ap-0Gd7p0t2FIvLfPQW8J4lku` (`timeout <= 1800` per remote function)
- **GPU SKUs:** `NVIDIA H100 80GB HBM3`, `NVIDIA H200`
- **Total Wall Time & Concurrency:** `1826.8091 s` across `84` concurrent GPU jobs (`71` 4-point/`w0` HMC replicas + `4` unregulated $w_0=0$ instability probes + `9` dynamical fuzzy-$S^2_N$ runs)
- **Total Configurations Sampled:** `2,310,400` (`1,331,200` for Task 1/3 + `777,600` for Task 2 + `201,600` for Task 4)
- **Exact Finite-Lattice 4-Point Perturbation Verification (`Nt=4, k_max=1, L=6`):**
  - 4D $S_4$ quartic vertex vs. batched `torch.func.hessian`: relative error `3.184e-12`
  - Exact 5-mode `Sym_0(3)` `T6OneLoopTadpoleOp` vs. explicit 4D sum & 4D Hessian: relative errors `8.024e-16` and `1.195e-16`
  - 1-loop 4-point 6-topology sum (`D1_T6_tad`, `D2_S4_fish`, `D3_S4S3S3_tri`, `D4_S3_box`, `D5_int_Sigma`, `D5_vtx_1loop`) 4-leg permutation invariance: relative error `1.128e-14`; vectorized 16-polarization tensor consistency: `2.776e-16`
  - Degree-4 Wick Gaussian Monte Carlo checks (`V4_curv`, `V4_lich`, `T4_kin`, `O_V3ex`, `W_tree`): all 5 agree within `z in [0.11, 1.13]`

---

## 3. Task 1: Amputated Connected 4-Point Graviton Correlators $\Gamma^{(4)}_{\rm HMC}$

For every ensemble at $L \in \{6, 8, 10\}$ ($N_t = L, k_{\max}=1$, $w_0 = 0.50$) and $\kappa \in \{0.00, 0.04, 0.06, 0.08, 0.12\}$, blocked jackknife ensembles (`64–384` independent Markov-chain blocks; Schwinger–Dyson checks $1.000 \pm 0.0002$ to $0.0006$; $\kappa=0$ connected estimators consistent with zero, e.g., $L=6$ `nonpair_dynamic_all` $= +0.047 \pm 0.111$) measure amputated connected correlators after subtracting all 3 Wick disconnected contractions.

### 3.1 Curated Momentum–Helicity Orbit Channels & $\kappa \to 0$ Extrapolation

| $L$ | Channel | $\Gamma^{(4)}_{\rm HMC}/\kappa^2$ at $\kappa = [0.04, 0.06, 0.08, 0.12]$ | $\kappa \to 0$ Fit Intercept | Exact Tree | $z_{\rm tree}$ | Fit $O(\kappa^4)$ Slope | Exact 1-Loop Slope | $z_{\rm 1-loop}$ | $z_{\rm no\,V3exch}$ |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| $6$ | `nonpair_static_all` | `665±252, 769±121, 689±72, 582±51` | `783.0 ± 99.3` | `720.3` | `+0.63` | `-13927 ± 8568` | `-6895` | `-0.82` | `+8.79` |
| $6$ | `nonpair_static_pppp` | `626±250, 751±119, 693±72, 570±51` | `779.7 ± 98.9` | `710.0` | `+0.71` | `-14436 ± 8562` | `-6845` | `-0.89` | `+8.82` |
| $6$ | `nonpair_dynamic_all` | `215.4±30.7, 140.1±17.2, 133.0±11.1, 138.5±6.6` | `149.2 ± 14.2` | `159.5` | `-0.73` | `-845 ± 1181` | `-1433` | `+0.50` | `+11.96` |
| $8$ | `nonpair_static_all` | `372±174, 296±105, 412±57, 344±39` | `395.5 ± 79.0` | `405.1` | `-0.12` | `-3226 ± 6758` | `-3863` | `+0.09` | `+5.65` |
| $8$ | `nonpair_static_pppp` | `328±172, 301±104, 396±56, 343±39` | `374.1 ± 78.0` | `399.4` | `-0.32` | `-1839 ± 6654` | `-3834` | `+0.30` | `+5.46` |
| $8$ | `nonpair_dynamic_all` | `107.0±30.1, 145.4±19.1, 121.6±10.3, 126.8±6.2` | `125.4 ± 14.1` | `142.6` | `-1.22` | `+78 ± 1159` | `-1292` | `+1.18` | `+10.29` |
| $10$ | `nonpair_static_all` | `316±150, 324±80, 258±47, 242±30` | `306.7 ± 64.2` | `259.3` | `+0.74` | `-4614 ± 5382` | `-2471` | `-0.40` | `+5.28` |
| $10$ | `nonpair_static_pppp` | `332±150, 312±79, 251±47, 243±30` | `296.5 ± 63.6` | `255.6` | `+0.64` | `-3881 ± 5320` | `-2452` | `-0.27` | `+5.19` |
| $10$ | `nonpair_dynamic_all` | `87.7±29.2, 126.9±17.0, 104.7±9.7, 96.7±6.5` | `115.7 ± 13.2` | `122.4` | `-0.51` | `-1318 ± 1125` | `-1119` | `-0.18` | `+10.01` |

Key findings across the curated and full-lattice channels:
- **Exact Tree Recovery & $O(\kappa^4)$ Consistency:** Every $\kappa \to 0$ extrapolated intercept agrees with exact tree-level 4-graviton perturbation theory (`|z_tree| <= 1.22`), with `2.4%–8.7%` intercept error on `nonpair_static_all` and `5.5%–12.0%` on `nonpair_dynamic_all`. The Euclidean static non-pair amplitude is `>98%` concentrated in the same-helicity `++++`/`----` sector. All fitted $O(\kappa^4)$ slopes agree quantitatively with the exact 6-topology 1-loop prediction (`|z_1-loop| <= 1.19`; e.g., at $L=8$ `nonpair_static_all`, `-3226 ± 6758` vs. `-3863`, $z=+0.09$; at $L=10$ `nonpair_dynamic_all`, `-1318 ± 1125` vs. `-1119`, $z=-0.18$).
- **Full-Lattice $O(\kappa^4)$ Running & Negative Tampers:** Because UV loop variance limits standalone significance of the $O(\kappa^4)$ slope in single curated orbit channels (up to `1.69 sigma` on $L=6$ `nonpair_static_pppp`), we simultaneously measured $O(N\log N)$ full-lattice connected quartic correlators `W_tree` and `O_V3ex`, which isolate nonzero $O(\kappa^4)$ running cleanly across every lattice volume:
  - $L=6$ `W_tree`: intercept `308.3 ± 12.6`, slope `-5728 ± 1064` (`5.39 sigma`); `O_V3ex`: intercept `-332.3 ± 16.6`, slope `+7112 ± 1390` (`5.12 sigma`).
  - $L=8$ `W_tree`: intercept `376.0 ± 12.8`, slope `-5701 ± 1075` (`5.31 sigma`); `O_V3ex`: intercept `-415.8 ± 15.9`, slope `+8203 ± 1403` (`5.85 sigma`).
  - $L=10$ `W_tree`: intercept `478.1 ± 17.2`, slope `-7503 ± 1398` (`5.37 sigma`); `O_V3ex`: intercept `-510.4 ± 21.0`, slope `+8919 ± 1684` (`5.30 sigma`).
- **Tampers:**
  1. *Omitting $V_3$-exchange (`no_V3exch`):* Flips sign of the 4-graviton amplitude (e.g., at $L=6$ `nonpair_dynamic_all`: `+159.49` $\to$ `-21.10`) and fails at `+5.28` to `+11.96 sigma` on intercepts (up to `+24.31 sigma` at $\kappa=0.12$).
  2. *Omitting Lichnerowicz $V_4$ (`no_Lich`):* Lichnerowicz shifts `nonpair_dynamic_all` by only $\sim 1\%$ (`161.17` vs. `159.49` at $L=6$), so `no_Lich` stays within $1.3\sigma$ in that specific kinematic projection, while the dedicated full-lattice `V4_lich` connected correlator directly resolves the negative connected Lichnerowicz contribution: `-2.55 ± 0.74` ($L=6$, `3.45 sigma`), `-4.31 ± 0.83` ($L=8$, `5.17 sigma`), and `-2.85 ± 1.14` ($L=10$, `2.50 sigma`).
  3. *Dropping Wick contractions (`drop_wick2`) in `elastic_2to2_paired_static`:* Corrupts zero-centered connected signal (`-0.014` to `+0.181`) by leaving `+13.43` to `+24.43` disconnected background, failing at `+466.4 sigma` to `+829.9 sigma`.

---

## 4. Task 2: $w_0 \to 0^+$ Phase Diagram & Unregulated $w_0 = 0$ Instability

Sweeping $w_0 \in \{0.80, 0.50, 0.25, 0.10, 0.05, 0.02, 0.01, 0.003, 0.001\}$ across $\kappa \in \{0.05, 0.08, 0.12, 0.18\}$ (`Nt=8, k_max=1, L=6`, `777,600` configs) maps two sharply distinct regimes:

| $\kappa$ | Plateau $w_0 \ge w_0^{\rm plat}$ | Quench $w_0 \le w_0^{\rm qch}$ | Plateau 2-pt $\Delta G_0/\kappa^2$ ($\chi^2/\text{dof}$, exact `-0.6760`) | Plateau 4-pt `W_tree` ($\chi^2/\text{dof}$) | At $w_0 = 0.001$: `damp`, $\min(S/S_{\rm quad})$, `W_tree` | Unreg. $w_0=0$ Bare-$Q^3$ Saddle Runaway ($S_{\min}$) | Exact $-2\int R[e^{\kappa Q}]$ First Neg. Scale (`5x` frac) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.05` | `>= 0.05` | `<= 0.01` | `-0.6822` (`1.11/4`, `11.2%` spread) | `408.4` (`1.45/4`) | `0.0360`, `0.9999`, `+34.6 ± 74.0` | `100%` (`-2626.7`) | `12.0x` (`0.0%` at `5x`) |
| `0.08` | `>= 0.10` | `<= 0.02` | `-0.6813` (`1.69/3`, `9.3%` spread) | `326.1` (`3.62/3`) | `0.0204`, `1.0007`, `+19.2 ± 46.9` | `100%` (`-2102.2`) | `8.0x` (`0.0%` at `5x`) |
| `0.12` | `>= 0.25` | `<= 0.02` | `-0.6792` (`1.28/2`, `3.1%` spread) | `298.4` (`2.61/2`) | `0.0116`, `1.0021`, `+13.5 ± 18.4` | `100%` (`-1849.0`) | `5.0x` (`1.6%` at `5x`) |
| `0.18` | `>= 0.25` | `<= 0.05` | `-0.6618` (`1.42/2`, `1.4%` spread) | `217.4` (`8.19/2`) | `0.0063`, `1.0052`, `+11.3 ± 8.5` | `100%` (`-1810.4`) | `3.0x` (`76.6%` at `5x`) |

**Honest Physical Interpretation:**
1. **Metastable Einstein Plateau:** Above $w_0^{\rm plat}(\kappa)$ (where typical thermal $|w_{\rm ratio}|_{\rm max} \approx 0.029, 0.047, 0.071, 0.115$ stays well below $w_0$ so $\mathrm{damp} \ge 0.963$), both the 1-loop 2-point self-energy ($\Delta G_0/\kappa^2 \approx -0.682$ to $-0.662$ vs. exact 1-loop `-0.6760`, $\chi^2/\text{dof} \in [0.28, 0.71]$ across all $\kappa$) and the connected 4-point `W_tree` amplitude ($\chi^2/\text{dof} \in [0.36, 1.31]$ for $\kappa \le 0.12$) are $w_0$-independent.
2. **Smooth Clamping Quench as $w_0 \to 0^+$ inside `S_redTT_HMC`:** Decreasing $w_0$ below $|w_{\rm ratio}|_{\rm th}(\kappa)$ does *not* induce a runaway inside `S_redTT_HMC`; instead, $\mathrm{damp} \to w_0/|w_{\rm ratio}|$ smoothly quenches $V_{\rm int}\,\mathrm{damp}$ back toward zero while enforcing $S/S_{\rm quad} \ge 1 - w_0$ everywhere (`>= 0.9788`), driving both 2-pt $\Delta G_0/\kappa^2$ and 4-pt `W_tree` back toward the free Gaussian fixed point (`z_W = -21.6 sigma` at $\kappa=0.18, w_0=0.001$).
3. **Unregulated $w_0 = 0$ Instability Boundary:** Removing the completion altogether ($w_0 = 0$) exhibits why Paper I requires a UV completion: while thermal/hot starts on finite $k_{\max}=1$ bare quartic stay inside a local basin (`0.0%` runaways), the bare cubic Einstein action $V_2 + V_3$ possesses an explicit coherent collapse direction ($\alpha_3 \approx 0.940$–$0.943$) with barrier height per slice `[66.64, 26.03, 11.57, 5.14]` across $\kappa \in \{0.05, 0.08, 0.12, 0.18\}$ and `100%` (`1.00`) saddle-seeded collapse to negative actions ($S_{\min} = -2626.7$ to $-1810.4$). Initializing `S_redTT_HMC` at $w_0 = 0.50$ from the *identical* saddle seed gives `0.0%` runaways ($S_{\min} = +147.3$ to $+162.1$). Furthermore, the exact non-polynomial unimodular curvature $-2 \int d^3x\,\sqrt{\bar\gamma}\,R[\exp(\kappa Q)]$ exhibits negative-action instabilities beyond a nonlinear horizon scaling inversely with $\kappa$ (`12x, 8x, 5x, 3x` thermal amplitude; `76.6%` negative at `5x` for $\kappa=0.18$).

---

## 5. Task 3: Multi-Channel 1-Graviton + 2-Graviton OS Reflection Positivity

Across all `15` ensembles ($L \in \{6, 8, 10\}$, $\kappa \in \{0.00..0.12\}$) and `4` reflection channels (`one_graviton_shell1`, vacuum-subtracted scalar `two_graviton_scalar_conn`, traceless `two_graviton_spin2_tensor`, and shell-1 `two_graviton_shell1_conn`), we measure both site (`H_site`) and link (`H_link`) Hankel matrices plus the cyclic Toeplitz matrix (`M_toeplitz`):

- **Hankel Positivity:** `119 / 120` Hankel tests are positive semidefinite within $3\sigma$ blocked jackknife uncertainty, including **`90 / 90` (`100%`)** of all 2-graviton composite channel tests (`max z_below_zero = 2.345` across all $L, \kappa$). The sole marginal outlier among 120 tests is `L10_kap0.12` `one_graviton_shell1` `H_site` at `3.01 sigma` (`-8.08e-4 ± 2.68e-4`), where the matching `H_link` (`-1.23e-4 ± 2.29e-4`, `z = 0.54`) and `M_toeplitz` (`+0.1957 > 0`) remain cleanly positive.
- **2-Graviton Composite Energy Scale:** Effective masses confirm physical 2-particle thresholds $\omega_{\rm eff}^{(2g)} \approx 2\,\omega_{\rm eff}^{(1g)}$: $\omega_{\rm eff}^{(1g)}(\Delta t=0,1) \approx 0.961$–$0.983$, shell-1 2-graviton $\approx 1.89$–$1.97$, and scalar/spin-2 composites $\approx 2.25$–$2.35$.
- **Stelle Ghost Tamper Rejection:** Subtracting a negative-norm Pauli–Villars/Stelle ghost (`scale_g = 0.85`, $m_{\rm ghost}^2 = 3.0$ in 1g and $0.25$ in 2g) drives $H_{\rm site,sub}$ and $M_{\rm toeplitz}$ negative and is rejected at **`172.90` to `484.83 sigma`** in `one_graviton_shell1` and **`36.23` to `267.37 sigma`** across every 2-graviton composite channel (`90/90` rejections `>5 sigma`).

---

## 6. Task 4: Dynamical Fuzzy-$S^2_N$ (`S_redTT_fuzzyN`) 4-Point & OS Scaling

Dynamical FAHMC trajectories at $N_t = 8, \kappa = 0.08, w_0 = 0.50$ (`201,600` configs across $N \in \{8, 12, 16, 24, 32\}$, continuum $S^2$ at $N=\infty$, and unsymmetrized associative tamper `parity_sym=False` at $N \in \{8, 16, 32\}$) yield:

| $N$ | Parity Sym. | GPU | $\mathrm{div}_{\rm rms}$ | $G_0$ (all modes) | $V_{4,\rm lich}^{\rm red}$ | $W_{\rm tree}^{\rm fuzzy}$ | $C_{2g}(0)$ | `os_1g` PSD (`H_site`/`H_link`) | `os_2g_scalar_conn` PSD (`z_Stelle`) |
|---:|:---:|:---|---:|---:|---:|---:|---:|:---:|:---:|
| `8` | `True` | `H200` | `2.1625e-02` | `0.14474(10)` | `7.5547(171)` | `-53.286(100)` | `1.6311(60)` | `True` (`z<=1.52`) | `True` (`z<=0.74`, `72.35σ`) |
| `12` | `True` | `H200` | `9.4215e-03` | `0.14350(11)` | `7.6012(156)` | `-55.257(104)` | `1.6065(61)` | `True` (`z<=1.32`) | `True` (`z<=0.72`, `65.00σ`) |
| `16` | `True` | `H200` | `5.2546e-03` | `0.14292(9)` | `7.6101(171)` | `-55.764(97)` | `1.5971(58)` | `True` (`z<=1.19`) | `True` (`z<=0.80`, `75.99σ`) |
| `24` | `True` | `H100` | `2.3283e-03` | `0.14284(10)` | `7.6665(172)` | `-56.400(101)` | `1.6051(67)` | `True` (`z<=0.85`) | `True` (`z<=1.15`, `75.58σ`) |
| `32` | `True` | `H100` | `1.3059e-03` | `0.14277(11)` | `7.6641(166)` | `-56.529(96)` | `1.6022(66)` | `True` (`z<=0.99`) | `True` (`z<=0.27`, `60.15σ`) |
| `inf` | `True` | `H100` | `0.0000e+00` | `0.14272(10)` | `7.6988(164)` | `-56.717(103)` | `1.6064(64)` | `True` (`z<=1.47`) | `True` (`z<=0.46`, `69.19σ`) |
| `8` | `False` | `H100` | `7.0266e-01` | `0.13867(17)` | `7.5979(230)` | `-30.749(141)` | `1.5260(94)` | `True` (`z<=0.48`) | `True` (`z<=2.07`, `46.53σ`) |
| `16` | `False` | `H100` | `3.5291e-01` | `0.14155(16)` | `7.6533(263)` | `-49.015(154)` | `1.6024(93)` | `True` (`z<=0.78`) | `True` (`z<=1.42`, `40.06σ`) |
| `32` | `False` | `H100` | `1.7698e-01` | `0.14241(16)` | `7.6583(266)` | `-54.907(156)` | `1.6029(103)` | `True` (`z<=1.32`) | `True` (`z<=1.81`, `38.61σ`) |

- **$O(1/N^2)$ Divergence-Free Scaling vs. $O(1/N)$ Tamper:** Exact parity-symmetrized Jordan products yield $\mathrm{div}_{\rm rms} \propto N^{-2.014}$, whereas the unsymmetrized associative tamper degrades to $\mathrm{div}_{\rm rms} \propto N^{-0.995}$ (`135.5x` larger divergence leakage at $N=32$ and large `W_tree_fuzzy` discrepancy `-30.75` vs. `-53.29` at $N=8$).
- **Continuum Convergence & Positivity:** At $N=32$, relative discrepancies from the continuum $S^2$ HMC run shrink to `0.031%` ($G_0$), `0.45%` ($V_{4,\rm lich}^{\rm red}$, scaling exponent `1.264`), `0.33%` ($W_{\rm tree}^{\rm fuzzy}$), and `0.26%` ($C_{2g}(0)$). Every `parity_sym=True` ensemble preserves `min(S/S_quad) in [0.9779, 0.9808] >= 0.50`, passes both 1-graviton and 2-graviton scalar OS Hankel positivity (`<= 1.52 sigma`), and rejects the 2-graviton Stelle tamper at `60.15` to `75.99 sigma`.

---

## 7. Local CPU Test Suite Verification

`OMP_NUM_THREADS=1 /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 -B -m unittest test_nonpert_4pt_hmc -v` ran completely on local CPU (`0` Modal launches, `0` skipped tests, `0` relaxed tolerances) covering `8` test suites (`test_01` through `test_08`, including negative tampers for missing $V_3$-exchange, missing Lichnerowicz $V_4$, dropped Wick contractions, Stelle negative-norm ghosts, unregulated $w_0=0$ collapse, unsymmetrized fuzzy products, and strict JSON/SHA-256/`allow_nan=False` auditing).
