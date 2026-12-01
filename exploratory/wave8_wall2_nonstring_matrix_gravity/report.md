# Wave 8 — Track W2: Non-String 4D & 10D Lorentzian Matrix Gravity Beyond Phase-Quenched HMC

## Executive Verdict

Bridge D established that earlier $D=4$ Lorentzian matrix ensembles relied on phase-quenched Euclidean HMC (`1`–`3%` average phase) and showed no gapless spin-2 mode. Here we attacked **Wall 2** directly without string theory using two sign-problem-free / sign-audited methods across $D \in \{4, 6, 10\}$ up to planar $N=\infty$ and finite $N=12$, anchored by `7` machine-checked Lean 4.36.0 theorems:

1. **Prong 1 (Planar $N=\infty$ Brauer–Schur Clarabel SDP Bootstrap, zero sign problem):** Exact planar positivity bounds enclose BIPZ 1-matrix benchmarks to `9.90e-9` at loop cutoff $L=24$, detect the Austing–Wheater massless $D=2$ instability (`bounded = False` at $m^2=0$), and prove **strictly bounded planar moments for pure massless bosonic $SO(D)$ Yang–Mills matrix models in $D=4, 6, 10$** (`L=8`: $t_2 \in [0.40825, 0.98041]$ for $D=4$, $[0.31623, 0.45268]$ for $D=6$, $[0.23570, 0.27976]$ for $D=10$). Crucially, linear-response susceptibilities remain **strictly gapped** in the spin-2 sector relative to spin-0 ($\chi_2^{\text{LR}}(L=6)/\chi_0^{\text{LR}}(L=8) = 0.480, 0.396, 0.350$ for $D=4,6,10$ at $m^2=1.0$).
2. **Prong 2 (Gauge-Cooled Nishimura–Tsuchiya Lorentzian Complex Langevin, `59/61` sweep ensembles `CLM_TRUSTED`):** By using Nishimura–Tsuchiya (NT) contour deformation ($+i e^{-i\varepsilon}$ spatial, $-i e^{+i\varepsilon}$ temporal) with `SL(N, C)` gauge cooling and monitoring the Nagata–Nishimura–Shimasaki (NNS) drift-tail exponent $p_{\text{drift}}$ plus Hermiticity norm $\mathcal{N}_{\text{Herm}}$, CLM clears `12/12` Wick $D=4$, `2/2` complex-flux Myers, and `12/12` NT $N=2,3,4$ calibrations against exact sign-reweighted HMC (and flags `N3_eps0.20` naive-contour `p = 2.83` and `D6/D10 N6_eps0.10` `p = 2.82, 2.07` as `CLM_UNTRUSTED_DRIFT_TAIL`).
3. **Outcome on Wall 2:** Even after removing the phase-quenched crutch, pure bosonic non-string Lorentzian matrix gravity in $D=4$ flows toward an isotropic 3D space ($\lambda_1/\lambda_3: 4.95 \to 1.52$ at $\varepsilon=1.0$, $3.91 \to 1.43$ at $\varepsilon=0.20$ as $N=4\to 12$), shows roughly $2\times$ tighter off-diagonal band decay than $D=10$ (`0.311` vs `0.540` at $N=12, \varepsilon=0.60$), and does **not** break $SO(9)\to SO(3)$ in $D=10$ ($\lambda_3/\lambda_4 \to 1.123$). Most decisively, across **all** trusted ensembles ($D=4,6,10$, Myers flux $\alpha=0.15$, and anisotropic mass pairs), **the spin-2 quadrupole sector stays $O(1)$-gapped** ($m_2/m_0^{\text{susc}} \in [0.673, 1.386]$ at $N=8,12$; $m_2/m_0^{\text{dir}} \in [0.658, 1.155]$). **Wall 2 still stands under pure bosonic matrix actions.**

---

## 1. Action Conventions & Formal Lean 4 Backbone

All conventions match [prong1_largeN_sdp_bootstrap.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/prong1_largeN_sdp_bootstrap.py) and [prong2_lorentzian_complex_langevin.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/prong2_lorentzian_complex_langevin.py):

- **Planar $SO(D)$ Yang–Mills:** $S = N\,\mathrm{Tr}\!\left(-\tfrac{1}{4}\sum_{\mu,\nu}[X_\mu, X_\nu]^2 + \tfrac{1}{2}\sum_\mu m_\mu^2 X_\mu^2\right)$, with $D=4$ Myers term $+N i\alpha\epsilon_{ijk}\mathrm{Tr}(X_i[X_j,X_k])$.
- **NT Lorentzian Action (Prong 2):** $X_0, X_i$ Hermitian at $\tau=0$ evolved in $\mathfrak{sl}(N,\mathbb{C})$ under $S_{\text{eff}} = -\tfrac{N}{4} \mathrm{Tr}\!\left(e^{-i\varepsilon}\sum_{i<j}[X_i,X_j]^2 - e^{+i\varepsilon}\sum_i [X_0,X_i]^2\right) + N\sum_\mu \kappa_\mu \mathrm{Tr}(X_\mu^2)$ plus $\tau$-time gauge cooling.

Seven theorems compiled cleanly (`exit 0`, zero warnings, zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` or subsets) in [wall2_matrix_gravity_theorems.lean](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/wall2_matrix_gravity_theorems.lean):

| Theorem | Mathematical Claim Proved | Axioms |
|---|---|---|
| `hankel_quadratic_form_nonneg` | Expectation Hankel quadratic form $\sum_{i,j} c_i c_j \langle M^{i+j}\rangle \ge 0$ | Standard 3 |
| `hankel_moment_cauchy_schwarz` | Determinant inequality $\langle X^2\rangle^2 \le \langle X^4\rangle$ for any $1$-matrix state | Standard 3 |
| `su2_matrix_comm_trace_eq_cross` | Exact $\mathfrak{su}(2)$ trace identity $\mathrm{Tr}([A,B]^2) = -8\|a\times b\|^2$ | Standard 3 |
| `ym_euclidean_nonneg_vs_lorentzian_indefinite` | Euclidean YM commutator sum is $\ge 0$ whereas Lorentzian vanishes identically on aligned/isotropic triplets | `propext, Quot.sound` |
| `so3_frobenius_quadrupole_decomposition` | Decomposition of trace-squared inertia into isotropic trace + traceless quadrupole $Q_{ij}$ | Standard 3 |
| `so3_quadrupole_zero_iff_isotropic` | Traceless quadrupole vanishes iff inertia eigenvalues $\lambda_1=\lambda_2=\lambda_3$ | `propext, Quot.sound` |
| `complex_phase_reweighting_bias` | Exact denominator suppression $|e^{-S_{\text{eff}}}|$ under phase reweighting vs holomorphic expectation | Standard 3 |

---

## 2. Prong 1: Sign-Problem-Free Planar $N=\infty$ Brauer–Schur SDP Results

All results in [prong1_largeN_sdp_results.json](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/prong1_largeN_sdp_results.json) (clarabel `0.11.1`, `244.85s` CPU).

| Benchmark / System | Loop Level | Exact / HMC Reference | Planar SDP Bracket $[t_{2,\min}, t_{2,\max}]$ / Status | Takeaway |
|---|---:|---|---|---|
| BIPZ Single Well ($m^2=+1$) | $L=24$ | Exact `0.516151233` | Width `9.90e-9`, midpoint err `3.34e-9` | Exact inside at all $L=4..24$ |
| BIPZ Double Well ($m^2=-1$) | $L=24$ | Exact `1.219854937` | Width `4.45e-4`, midpoint err `5.79e-5` | Monotonic shrinkage |
| 2-Matrix YM ($D=2, m^2=0$) | $L=6,8$ | Austing–Wheater | `bounded = False` (no upper bound) | Unbounded vacuum detected |
| 2-Matrix YM ($D=2, m^2=0.5$) | $L=8$ | $U(24)$ HMC `1.0526 +- 0.0010` | `[0.81221, 1.16003]`; virial `2.0041` vs `2.0` | Matches Schwinger–Dyson |
| Core $SO(4)$ ($m^2=0 / m^2=1$) | $L=8$ | $U(12)$ HMC `0.3815 +- 0.0007` ($m^2=1$) | `[0.40825, 0.98041]` / `[0.33570, 0.40168]` | Massless bounded; $\chi_2/\chi_0 = 0.480$ |
| Core $SO(6)$ ($m^2=0 / m^2=1$) | $L=8$ | $U(12)$ HMC `0.2980 +- 0.0007` ($m^2=1$) | `[0.31623, 0.45268]` / `[0.27102, 0.31039]` | $\chi_2/\chi_0 = 0.396$ |
| Core $SO(10)$ ($m^2=0 / m^2=1$) | $L=8$ | $U(12)$ HMC `0.2268 +- 0.0003` ($m^2=1$) | `[0.23570, 0.27976]` / `[0.20983, 0.22961]` | $\chi_2/\chi_0 = 0.350$ |
| Split $SO(3)\times SO(1)$ ($D4\_d3$) | $L=8$ (SM) | Anisotropic $(0.2, 2.0)$ at $L=6$ | Iso $t_{2,E} \in [0.3341, 0.4022]$; aniso $t_{2,E}/t_{2,I} \in [1.092, 50.25]$ | All `L8` SM statuses `Solved` |
| $D=4$ Myers Flux ($\alpha=0.3 / 0.6$) | $L=6$ | Parity-breaking $M_3$ | $\alpha=0.3$: `[-2.220, +1.071]`; $\alpha=0.6$: `[-4.428, +0.846]` | Runaway at $\alpha=1.0$ |
| Negative Controls (3/3) | $L=4,6$ | Neg. $t_2$, CS $t_2^2>t_4$, bad cyclicity | All `3` return `PrimalInfeasible` | Zero false-feasible leaks |

---

## 3. Prong 2: Gauge-Cooled NT Lorentzian CLM Calibration & Physics Sweep

All results in [prong2_clm_lorentzian_results.json](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/prong2_clm_lorentzian_results.json) (`341.57s` CPU, `PyTorch 2.9.1`).

### Calibration & NNS Audit Highlights
- **Wick $D=4$ (`12/12` `CLM_TRUSTED`):** $p_{\text{drift}} \in [5.40, 11.32]$, $\mathcal{N}_{\text{Herm}} \le 0.044$; agrees with reweighted HMC across all $\theta \in \{0.0, 0.3, 0.6, 0.9\}$.
- **Complex Myers (`2/2` `CLM_TRUSTED`):** $N=3$ ($M_3: -0.207 \pm 0.102$ vs $-0.220 \pm 0.005$, $p=7.87$); $N=4$ ($M_3: -0.323 \pm 0.039$ vs $-0.239 \pm 0.004$, $2.18\sigma$, $p=8.47$).
- **NT Lorentzian $N=2,3,4$ (`12/12` `CLM_TRUSTED`):** e.g. $N=4, \varepsilon=1.00$ gives $t_0^{\text{re}} = 0.3856 \pm 0.0554$ vs exact reweighting `0.3812 +- 0.0158` ($0.08\sigma$, $p=9.21$, $\mathcal{N}_{\text{Herm}}=0.045$); naive `-i exp(-i eps) S_Lor` control fails at $N=3, \varepsilon=0.20$ with $p=2.83$ (`CLM_UNTRUSTED_DRIFT_TAIL`).
- **Step-size check ($\Delta\tau = 5\times 10^{-4}$ vs $2.5\times 10^{-4}$):** $D=4, N=6, \varepsilon=0.60$ gives $t_0^{\text{re}} = 0.4116$ vs `0.4116` and $\lambda_1/\lambda_3 = 2.555$ vs `2.443`.

### Trusted $N=12$ & Non-String Variant Summary

| Ensemble | Status (`p_drift`, `NH_max`) | Isotropy $\lambda_1/\lambda_{\text{last}}$ ($\lambda_3/\lambda_4$ for $D=10$) | Band decay (`last/diag`) | `w_band / N` | $m_2 / m_0$ (susc $\pm$ SE) | $m_2 / m_0$ (direct) |
|---|---|---:|---:|---:|---:|---:|
| `D4 N12_euclidean_ctrl` | `TRUSTED` (`10.22`, `0.000`) | `1.606` | `0.255` | `0.335` | `0.803 +- 0.107` | `0.912` |
| `D4 N12_eps1.00` | `TRUSTED` (`19.21`, `0.033`) | `1.518` | `0.315` | `0.335` | `0.752 +- 0.128` | `0.991` |
| `D4 N12_eps0.60` | `TRUSTED` (`22.64`, `0.108`) | `1.499` | `0.311` | `0.334` | `0.734 +- 0.110` | `0.918` |
| `D4 N12_eps0.40` | `TRUSTED` (`16.59`, `0.172`) | `1.474` | `0.313` | `0.338` | `0.758 +- 0.096` | `0.780` |
| `D4 N12_eps0.20` | `TRUSTED` (`10.86`, `0.296`) | `1.434` | `0.360` | `0.352` | `0.909 +- 0.083` | `0.658` |
| `D4 Myers (a=0.15, eps=0.6, N8)` | `TRUSTED` (`10.69`, `0.159`) | `1.749` | `0.259` | `—` | `0.686 +- 0.067` | `—` |
| `D4 Aniso (0.2,0.8, eps=0.6, N8)` | `TRUSTED` (`11.52`, `0.174`) | `1.731` | `0.201` | `—` | `0.673 +- 0.083` | `—` |
| `D6 N12_eps0.60` | `TRUSTED` (`12.29`, `0.136`) | `1.808` (`1.133`) | `0.399` | `0.362` | `1.030 +- 0.122` | `0.821` |
| `D10 N12_eps0.60` | `TRUSTED` (`19.40`, `0.102`) | `2.445` (`1.123`) | `0.540` | `0.379` | `1.037 +- 0.226` | `1.051` |
| `D10 N12_eps0.40` | `TRUSTED` (`7.06`, `0.241`) | `2.415` (`1.116`) | `0.799` | `0.394` | `1.386 +- 0.324` | `1.155` |
| `D6 N6_eps0.10` / `D10 N6_eps0.10` | `UNTRUSTED` (`2.82`, `2.07`) | Excluded from physics claims | `1.424` / `1.930` | `0.401` / `0.420` | Untrusted tail | Untrusted tail |

---

## 4. Figures & Verification

- [fig1_largeN_sdp_bootstrap.png](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/figures/fig1_largeN_sdp_bootstrap.png) ([PDF](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/figures/fig1_largeN_sdp_bootstrap.pdf)): BIPZ $L=4..24$ convergence, $SO(D)$ $L=8$ massless/massive brackets + HMC + $\chi_2/\chi_0$, and $D=4$ Myers parity skew.
- [fig2_lorentzian_clm_causality_and_spin2.png](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/figures/fig2_lorentzian_clm_causality_and_spin2.png) ([PDF](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/figures/fig2_lorentzian_clm_causality_and_spin2.pdf)): NNS $p_{\text{drift}}$ trust audit, $D=4$ isotropy vs absent $D=10$ $SO(9)\to SO(3)$ breaking, causal band decay, and spin-2 $m_2/m_0$ gap across trusted ensembles.
- `pdffonts` verified strictly `Arial-BoldMT` + `ArialMT` on both PDFs; Lean 4.36.0 exited `0` (`0` warnings/`sorry`); `pytest` [test_wall2_matrix_gravity.py](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall2_nonstring_matrix_gravity/test_wall2_matrix_gravity.py) passed **`8/8`** in `1.52s`.

---

## 5. Limitations & Open Paths

1. **Bosonic truncation & $N \le 12$:** Dynamical fermions / supersymmetry (IKKT / BFSS zero modes that yield massless supergraviton continuous spectra) are absent here; every tested non-string bosonic deformation develops an $O(1)$ mass gap in the spin-2 quadrupole channel and $w_{\text{band}}/N \sim 0.33$–$0.39$ ($O(1)$ rather than $O(1/N)$).
2. **Finite-$L$ relaxation & small-$\varepsilon$ tail:** Planar SDP bounds at $L=6,8$ leave nonzero bracket widths (especially at $m^2=0$), and NT CLM hits `p_drift < 3` below $\varepsilon = 0.20$ at $N=6$ in $D=6,10$, requiring larger $N$ or dynamical stabilization to reach $\varepsilon \to 0$ directly.
3. **Next concrete non-string test:** Add unquenched fermion determinants / worldline hopping terms (not stringy $N=4$ SYM) to test whether fermionic flat directions lower $\chi_2/\chi_0$ or produce true $1/N$ causal band localization while preserving NNS $p_{\text{drift}} > 3$.
