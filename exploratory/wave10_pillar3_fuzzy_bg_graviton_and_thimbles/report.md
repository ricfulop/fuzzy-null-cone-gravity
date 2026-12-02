# Wave 10 Pillar 3: Emergent Spin-2 Spectrum on Fuzzy Backgrounds, Exact $N=2$ Lefschetz Thimbles, and Planar SUSY/Myers SDP Bounds

**Scope and budget.** All computations in this report ran locally on CPU (Python 3.13.7, PyTorch, Clarabel 0.11.1, offline Lean 4.36.0) at `$0` GPU cost in `115.9s` total production script time (`10.89s` + `33.66s` + `71.37s`, well inside the `<= 3 min` CPU ceiling).

## Executive Summary

Waves 8 and 9 encountered **Wall 2** around the massive $X = 0$ vacuum of IKKT matrix models: all spin-2 fluctuations stayed gapped at $O(m^2)$, 4D fermionic Complex Langevin (CLM) suffered singular-drift bias even on runs flagged `CLM_TRUSTED`, and pure bosonic planar SDPs lacked supersymmetric cancellation constraints. Pillar 3 isolates and resolves each piece quantitatively while recording its mathematical limits:

1. **Gapless physical spin-2 scaling around fuzzy saddles ([module3a_fuzzy_hessian_supertraces.py](module3a_fuzzy_hessian_supertraces.py)):** Around Myers-stabilized fuzzy spheres $S^2_N$ ($N \in \{3,4,5,6,8,10\}$) and 4D fuzzy products $S^2_{n_1} \times S^2_{n_2}$ ($(n_1, n_2) \in \{(2,2), (3,3), (4,4), (5,5)\}$, $N \in \{4,9,16,25\}$), the un-gauge-fixed Hessian $K_{\mathrm{tot}}$ carries exact $N^2 - 1$ gauge zero modes ($\|K_{\mathrm{tot}} G\|_F \le 6.14 \times 10^{-13}$ on $S^2_{10}$ and $\le 1.52 \times 10^{-14}$ on $S^2_5 \times S^2_5$), verified against central finite differences ($\le 6.47 \times 10^{-7}$). In fixed physical radius units ($R = 1$), the lowest physical $\ell = 1, j = 2$ spin-2 mode scales identically as $8/(N^2 - 1)$ on $S^2_N$ ($0.0$ error for $N \ge 4$, $2.2 \times 10^{-16}$ at $N=3$) and $4/(N - 1)$ on $S^2_n \times S^2_n$, vanishing smoothly as $N \to \infty$ rather than locking at the $O(1)$ gap around $X = 0$.
2. **Critical $D=10$ one-loop supertrace protection ([module3a_results.json](module3a_results.json)):** Using the exact $D = 4, 6, 10$ Clifford algebras from [critical_ikkt_susy_branes.py](../toe_bridges/bridgeD_critical_ikkt/critical_ikkt_susy_branes.py), $\mathrm{STr}(M^0) = 0$ and $\mathrm{STr}(M^2) = 0$ hold identically across $D \in \{4,6,10\}$, whereas $\mathrm{STr}(M^4) / \|F\|_F^2 = \frac{1}{2}(10 - D)$ ($+3.0$ in $D=4$, $+2.0$ in $D=6$) cancels together with $\mathrm{STr}(M^6)$ **only** in critical $D = 10$ Type IIB IKKT ($|\mathrm{STr}(M^4)| \le 5.10 \times 10^{-11}$, $|\mathrm{STr}(M^6)| \le 9.32 \times 10^{-10}$), suppressing $|V_{\mathrm{eff},1\text{-loop}}(m_0^2 = 25)|$ by $62.0\times$–$102.6\times$ on $S^2_N$ ($N=3,4,5$) and $289.6\times$–$975.2\times$ on $S^2_n \times S^2_n$ ($n=2,3$).
3. **Exact $N=2$ quadrature and Lefschetz-thimble pole diagnosis ([module3b_lefschetz_thimble_flow.py](module3b_lefschetz_thimble_flow.py)):** Integrating out $X_0 \in \mathbb{R}^3$ analytically in closed form reduces the 12D $SU(2)$ IKKT integral to a 3D Weyl-simplex quadrature matching $g=0$ free Gaussian values ($1.5$) to $8.88 \times 10^{-16}$ and showing contour-angle Cauchy stability to $\le 4.77 \times 10^{-9}$ across 20 $(\epsilon, m_f)$ points. All 12 Wave 9 $D=4, N=2$ HMC calibrations ([wave9_wall2_clm_sweep.py](../wave9_wall2_fermionic_worldline_clm/wave9_wall2_clm_sweep.py)) agree within $|z| \le 2.45$, while Wave 9 `CLM_TRUSTED` runs `cal_D4_N2_nt_eps0.60_mf0.50` and `eps0.40_mf0.50` fail with `t0.im` discrepancies $+7.77\sigma$ and $+7.09\sigma$. Vectorized 3D holomorphic flow with exact autograd Jacobian proves that `bos_flow` boosts $|\langle e^{i\theta}\rangle|$ by $5.8\times$ vs 3D ($5.7\times$ vs 12D MC) at $\epsilon = 0.1$ ($0.0756 \to 0.4381$, $0.0773 \to 0.4381$) with error $\le 0.0051$, while `full_flow` crosses complex $\det M_F = 0$ poles and fails (`err = 0.612 - 1.789`).
4. **Planar SUSY-virial SDPs, Myers condensation, and $U(8)$ HMC ([module3c_matrix_sdp_and_hmc_transition.py](module3c_matrix_sdp_and_hmc_transition.py)):** Imposing the planar SUSY dilation virial $4\langle S_{\mathrm{ym}}\rangle + D m^2 \langle t_2\rangle = 2D - 2$ in Clarabel SDPs ([prong1_largeN_sdp_bootstrap.py](../wave8_wall2_nonstring_matrix_gravity/prong1_largeN_sdp_bootstrap.py)) pins $S_{\mathrm{ym}} = (D-1)/2$ at $m^2 = 0$ and saturates $s_{0,\min}^2 = D/2 \in \{2.0, 3.0, 5.0\}$ across $L=6,8$, matching Bridge D $N=8$ SUSY HMC virials ($5.915, 9.845, 17.709$ vs $(2D-2)(1 - 1/N^2) = 5.906, 9.844, 17.719$). For Myers condensation, $SO(3)\times\mathbb{Z}_2$ $L=6$ SDP breaks into `NumericalError` / runaway at $\alpha \ge 0.95$ ($m^2=1$, planar threshold $\alpha_c = 1.0$) and $\alpha_{\mathrm{p1}} \ge 1.35$ ($m^2=2$, threshold $\sqrt{2}$); mixed-init $U(8)$ HMC resolves first-order condensation brackets $\alpha_c^{\mathrm{hmc}} \in [0.70, 0.75]$ ($m^2=2.0$) and $[0.90, 1.00]$ ($m^2=4.0$), with both $SO(2)\times\mathbb{Z}_2\times\mathbb{Z}_2$ SDPs ($m^2=2.0$: $L=4$ across $[0,1.2]$; safe $L=6$ at $\alpha \le 0.4$) and HMC capturing the drop in $\chi_2 / \chi_0$ across condensation.
5. **Machine-checked Lean 4.36.0 proofs ([wave10_pillar3_fuzzy_graviton_thimble_theorems.lean](wave10_pillar3_fuzzy_graviton_thimble_theorems.lean)):** All 4 public theorems compile offline in pure `Init` with `0` warnings and `0` `sorry`, depending only on `{propext, Classical.choice, Quot.sound}`.

---

## 1. Module 3a: Fuzzy-Background Spin-2 Spectrum and $D=10$ Supertrace Protection

Around any fuzzy matrix configuration $\bar X_\mu$, define real antisymmetric adjoint generators $(P_\mu)_{ab} = \mathrm{Tr}(T^a \, i[\bar X_\mu, T^b])$ over $\mathfrak{su}(N)$ ($d_{\mathrm{su}} = N^2 - 1$, $\mathrm{Tr}(T^a T^b) = \delta_{ab}$). Expanding the bosonic Yang-Mills + Myers action $V_{\mathrm{tot}} = -\frac{1}{4}\sum_{\mu\neq\nu}\mathrm{Tr}([X_\mu, X_\nu]^2) + \frac{i}{3}\sum_{(a,b,c)}\alpha_{abc}\mathrm{Tr}(X_a[X_b, X_c])$ gives the un-gauge-fixed Hessian $K_{\mathrm{tot}} = K_{\mathrm{raw}} + K_{\mathrm{my}}$, whose Faddeev-Popov gauge-fixed covariant partner is $\mathcal{K}_{\mathrm{cov}} = \delta_{\mu\nu} K_{\mathrm{gh}} + 2(P_\nu P_\mu - P_\mu P_\nu)$, with $K_{\mathrm{gh}} = \sum_\rho P_\rho^T P_\rho$.

| Background | $N$ | $d_{\mathrm{su}}$ | Exact gauge zeros | $\|K_{\mathrm{tot}} G\|_F$ | Lowest phys spin-2 ($R=1$) | Analytic scaling | $|R=1\text{ err}|$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $S^2_3$ ($D=4$) | 3 | 8 | 8 | $3.56 \times 10^{-15}$ | $1.000000$ | $8/(N^2-1)$ | $2.2 \times 10^{-16}$ |
| $S^2_4$ ($D=4$) | 4 | 15 | 15 | $1.64 \times 10^{-14}$ | $0.533333$ | $8/(N^2-1)$ | $0.0$ |
| $S^2_5$ ($D=4$) | 5 | 24 | 24 | $4.83 \times 10^{-14}$ | $0.333333$ | $8/(N^2-1)$ | $0.0$ |
| $S^2_6$ ($D=4$) | 6 | 35 | 35 | $9.10 \times 10^{-14}$ | $0.228571$ | $8/(N^2-1)$ | $0.0$ |
| $S^2_8$ ($D=4$) | 8 | 63 | 63 | $2.95 \times 10^{-13}$ | $0.126984$ | $8/(N^2-1)$ | $0.0$ |
| $S^2_{10}$ ($D=4$) | 10 | 99 | 99 | $6.14 \times 10^{-13}$ | $0.080808$ | $8/(N^2-1)$ | $0.0$ |
| $S^2_2 \times S^2_2$ ($D=6$) | 4 | 15 | 15 | $2.56 \times 10^{-15}$ | $1.333333$ | $4/(N-1)$ | $0.0$ |
| $S^2_3 \times S^2_3$ ($D=6$) | 9 | 80 | 80 | $3.82 \times 10^{-15}$ | $0.500000$ | $4/(N-1)$ | $0.0$ |
| $S^2_4 \times S^2_4$ ($D=6$) | 16 | 255 | 255 | $1.04 \times 10^{-14}$ | $0.266667$ | $4/(N-1)$ | $0.0$ |
| $S^2_5 \times S^2_5$ ($D=6$) | 25 | 624 | 624 | $1.51 \times 10^{-14}$ | $0.166667$ | $4/(N-1)$ | $0.0$ |

Central finite differences match analytic $K_{\mathrm{tot}}$ with $1.00 \times 10^{-9}$ gradient residual and $6.47 \times 10^{-7}$ Hessian error on $S^2_4$ ($7.83 \times 10^{-10}$ and $1.46 \times 10^{-8}$ on $S^2_2 \times S^2_2$). On $S^2_{n_1} \times S^2_{n_2}$, $SU(2)_1 \times SU(2)_2$ orbital block eigenvalues agree with dense diagonalization to $\le 1.29 \times 10^{-14}$, and the $(1,1)$ cross-sphere scalar tower enters at $2\lambda_{\mathrm{spin-2}}^{(R=1)} = 8/(N-1)$.

![Fuzzy spin-2 spectrum scaling and 1-loop supertrace protection](figures/fig1_fuzzy_spin2_and_supertrace.png)

In the one-loop effective potential $V_{\mathrm{eff}}(m_0^2) = \frac{1}{2}[\mathrm{Tr}\log(\mathcal{K}_{\mathrm{cov}} + m_0^2) - 2\mathrm{Tr}\log(K_{\mathrm{gh}} + m_0^2) - w_F \mathrm{Tr}\log(H_F^2 + m_0^2)]$ with Bridge D Clifford weight $w_F = (D - 2)/(2 \cdot \mathrm{dim}_{\mathrm{Weyl}})$, $\mathrm{STr}(M^0) = 0$ and $\mathrm{STr}(M^2) \le 1.82 \times 10^{-12}$ vanish identically for $D \in \{4,6,10\}$, while $\mathrm{STr}(M^4) / \|F\|_F^2 = \frac{1}{2}(10 - D)$ vanishes strictly at $D = 10$ ($3.0 \to 2.0 \to 0.0$), matching the algebraic proof in [wave10_pillar3_fuzzy_graviton_thimble_theorems.lean](wave10_pillar3_fuzzy_graviton_thimble_theorems.lean):

- `S2_N4`: $V_{\mathrm{eff}}(25) = -0.15093$ ($D=4$), $-0.10131$ ($D=6$), vs $-2.0768 \times 10^{-3}$ ($D=10$, $72.7\times$ suppression vs $D=4$).
- `S2xS2_2x2`: $V_{\mathrm{eff}}(25) = -0.058182$ ($D=6$) vs $-5.9663 \times 10^{-5}$ ($D=10$, $975.2\times$ suppression).
- `S2xS2_3x3`: $V_{\mathrm{eff}}(25) = -0.55581$ ($D=6$) vs $-1.9193 \times 10^{-3}$ ($D=10$, $289.6\times$ suppression).

---

## 2. Module 3b: Exact $N=2$ Reduction, CLM Singular Poles, and 3D Holomorphic Flows

For $D=4, N=2$ IKKT on the NT contour ($c_0 = i e^{i\epsilon}$, $\phi_s = i e^{-i\epsilon}$, $\phi_t = -i e^{i\epsilon}$, $\kappa_0 = \kappa_s = 0.5$), diagonalizing the $3\times 3$ spatial matrix $(X_1, X_2, X_3)$ into Weyl-simplex coordinates $s_1 \ge s_2 \ge |s_3|$ yields a fermion determinant $\det M_F(y, s)$ that is strictly even and quartic in $X_0 \in \mathbb{R}^3$. Gaussian integration over $y$ is therefore exact in closed form via products of individual square roots $\sqrt{w_1}\sqrt{w_2}\sqrt{w_3}$ (preventing negative-real branch cuts).

- **Exact quadrature precision:** The $g=0$ control returns $t_0 = 1.5$ and $t_s = 1.4999999999999991$ (error $8.88 \times 10^{-16}$). Across all 20 pairs $\epsilon \in \{0.1,0.2,0.4,0.6,1.0\} \times m_f \in \{0.05,0.2,0.5,1.0\}$, Cauchy contour shifts $\theta_{\mathrm{rot}} = 0.16 \leftrightarrow 0.20$ differ by at most $4.77 \times 10^{-9}$.
- **Wave 9 HMC vs CLM audit:** Exact quadrature reproduces all 12 Wave 9 `euc`/`nt` HMC benchmarks within $|z| \le 2.45$. At `cal_D4_N2_nt_eps0.60_mf0.50` (flagged `CLM_TRUSTED` in Wave 9), exact observables are $t_0 = 0.42848 - 0.28222 i$ and $t_s = 0.83214 - 0.13074 i$, confirming HMC (`|z| = 0.96`) while exposing severe CLM bias (`z_t0.im = +7.77`, `z_ts.re = -4.89`). The same `CLM_TRUSTED` breakdown occurs at `eps0.40_mf0.50` (`z_t0.im = +7.09`, `z_ts.re = -6.09`).
- **Pole mechanism & 3D thimble flow ($m_f = 0.50$):** On the $y=0$ isotropic slice $s_1 = s_2 = s_3 = s$, the $6\times 6$ Dirac operator has exact zero eigenvalues at $s = +i m_f / (2\sqrt{2})$ (2-fold, $\min|\lambda| \le 1.70 \times 10^{-16}$) and $s = -i m_f / \sqrt{2}$ (4-fold, $\min|\lambda| \le 1.36 \times 10^{-16}$), plus 10 complex zeros of the $y$-integrated factor $\bar D(s,s,s)$ at $m_f = 0.50$ (8 at $\epsilon = 0.40, m_f = 0.05$). In 3D holomorphic flow ($T = 0.11$, exact autograd Jacobian $\det(\partial z / \partial t)$), pure bosonic flow (`bos_flow`) leaves all Weyl walls invariant, hits zero branch cuts, preserves observables within $\le 0.0051$, and increases $|\langle e^{i\theta}\rangle|$ at small $\epsilon$:

| $\epsilon$ ($m_f=0.5$) | Raw 12D MC phase | Raw 3D phase | `bos_flow` phase | `bos_flow` error | `full_flow` phase | `full_flow` error |
|---:|---:|---:|---:|---:|---:|---:|
| 1.0 | 0.2794 | 0.6564 | 0.7445 | 0.0050 | 0.3590 | 0.8001 |
| 0.6 | 0.2057 | 0.3613 | 0.6462 | 0.0045 | 0.2022 | 1.2693 |
| 0.4 | 0.1884 | 0.2011 | 0.5756 | 0.0043 | 0.2142 | 1.7888 |
| 0.2 | 0.1507 | 0.0973 | 0.4871 | 0.0044 | 0.4223 | 0.7797 |
| 0.1 | 0.0773 | 0.0756 | 0.4381 | 0.0042 | 0.4332 | 0.6120 |

![N=2 Stokes lines, det(M)=0 poles, and 3D bos_flow vs full_flow comparison](figures/fig2_n2_thimble_stokes_and_phase.png)

---

## 3. Module 3c: Planar SUSY-Virial SDPs, Myers Condensation, and Finite-$N$ $U(8)$ HMC

1. **Planar $O(D)$ SUSY-virial bounds ($D \in \{4,6,10\}$, $L \in \{6,8\}$):** Enforcing $4\langle S_{\mathrm{ym}}\rangle + D m^2 \langle t_2\rangle = 2D - 2$ pins $S_{\mathrm{ym}} = (D-1)/2 \in \{1.5, 2.5, 4.5\}$ at $m^2 = 0$, enforces the exact Clifford lower bound $s_{0,\min}^2 = D/2 \in \{2.0, 3.0, 5.0\}$ identically at $L=6$ and $L=8$, tightens $t_{2,\max} = (2D-2)/(D m^2)$ at $m^2 > 0$, and lifts $t_{2,\min} > 0$ at $L=8$ ($1.66\times 10^{-4}$, $1.23\times 10^{-4}$, $7.38\times 10^{-5}$ at $m^2=1.0$). Bridge D $N=8$ SUSY HMC runs obey $4 S_{\mathrm{ym}}/N^2 + D m^2 t_2 = (2D-2)(1 - 1/N^2)$ within Monte Carlo noise ($5.915$ vs $5.906$ in $D=4$; $9.845$ vs $9.844$ in $D=6$; $17.709$ vs $17.719$ in $D=10$).
2. **Myers condensation (`SO(3) x Z2` SDP vs $U(8)$ HMC) and spin-2 susceptibility $\chi_2 / \chi_0$:** At $m^2 = 1.0$, the $L=6$ $SO(3)\times\mathbb{Z}_2$ SDP tracks $t_{2,s}^{\max}$ from $0.7788$ ($\alpha=0$) to $3.7903$ ($\alpha=0.85$) before turning unbounded/`NumericalError` from $\alpha = 0.95$ upward (near the planar runaway $\alpha_c = 1.0$). At $m^2 = 2.0$, $M_{3,\min}$ widens from $-0.661$ to $-11.059$ ($\alpha_{\mathrm{p1}}=1.2$) before hitting `NumericalError` at $\alpha_{\mathrm{p1}} \ge 1.35$. Mixed-initialization $U(8)$ HMC ($10$ chains, half fuzzy-sphere / half disordered, $320$ sweeps) captures the first-order condensation transition at $\alpha_c^{\mathrm{hmc}} \in [0.70, 0.75]$ for $m^2 = 2.0$ ($M_3^{\mathrm{fuz}}$ jumps $-0.247 \to -12.510$ on $\alpha_{\mathrm{hmc}} \in [0.65, 0.70]$ before the disordered half tunnels $-0.479 \to -2.042$ on $[0.70, 0.75]$) and $\alpha_c^{\mathrm{hmc}} \in [0.90, 1.00]$ for $m^2 = 4.0$ ($M_3^{\mathrm{fuz}}$ steps $-0.159 \to -19.757 \to -41.437$ across $\alpha_{\mathrm{hmc}} = 0.90, 0.95, 1.00$ while the disordered half drops $-0.471 \to -1.366$). Both $SO(2)\times\mathbb{Z}_2\times\mathbb{Z}_2$ linear-response SDPs at $m^2=2.0$ ($L=4$: $0.3333 \to 0.0120$; safe $L=6$ at $\alpha \le 0.4$: $0.3983 \to 0.3497$) and $U(8)$ HMC ($0.3034 \to 0.0630$ at $m^2=2.0$; $0.3977 \to 0.0272$ at $m^2=4.0$) show $\chi_2/\chi_0$ suppression approaching condensation as scalar radius fluctuations soften.

![Myers SDP vs U(8) HMC condensation and spin-2/spin-0 susceptibility ratio](figures/fig3_planar_sdp_and_hmc_transition.png)

---

## 4. Scope Limits and Remaining Obstructions

1. **Euclidean signature & extra non-graviton modes:** $S^2_{n_1} \times S^2_{n_2}$ realizes Riemannian $SO(3) \times SO(3) \subset SO(4)$ isometry rather than Lorentzian $SO(1,3)$, requires $6$ non-commuting ambient matrices ($D \ge 6$ or critical $D=10$, not pure $D=4$ IKKT), and carries radial breathing scalars, $D-6$ transverse Kaluza-Klein towers, gauge-scalar mixing, and higher-spin modes ($\ell \le n-1$) in addition to the lowest spin-2 tensor multiplet.
2. **Finite-$N$ Lefschetz thimble limits:** The closed-form $X_0$-integrated 3D formulation holds only for $N=2$ ($SU(2)$); at general $N$, exact Jacobian determinants cost $O(N^6)$ per step. Even at $N=2$, including $-\log \det M_F$ in the flow Hamiltonian breaks single-thimble integration (`err = 0.61 - 1.79`), while `bos_flow` avoids determinant singularities at the price of keeping a mild residual phase ($0.438$ at $\epsilon = 0.1$).
3. **High-$\alpha$ $L=6$ Clarabel stiffness:** The $L=6$ $SO(2)\times\mathbb{Z}_2\times\mathbb{Z}_2$ SDP ($n_{\mathrm{vars}} = 66$) is intentionally restricted to convergent $\alpha \in \{0.0, 0.2, 0.4\}$; for $\alpha \ge 0.6$ approaching the planar condensation threshold, high-order Myers Hankel blocks become ill-conditioned for interior-point convergence, whereas $L=4$ ($[0, 1.2]$) and $U(8)$ HMC resolve the transition non-perturbatively.
4. **SUSY Ward non-closure beyond dilations:** The planar dilation virial pins $S_{\mathrm{ym}}$ and $s_0^2$, leaving $m \ge 3$ bosonic Schwinger-Dyson equations absent in SUSY IKKT because mixed bosonic-fermionic traces $\mathrm{Tr}(W \psi \bar\psi)$ do not close purely on bosonic moments.

---

## 5. Verification Summary

- **Production modules:** [module3a_fuzzy_hessian_supertraces.py](module3a_fuzzy_hessian_supertraces.py), [module3b_lefschetz_thimble_flow.py](module3b_lefschetz_thimble_flow.py), [module3c_matrix_sdp_and_hmc_transition.py](module3c_matrix_sdp_and_hmc_transition.py) (exact measured runtimes recorded in [decisions.tsv](decisions.tsv) and JSON `elapsed_seconds`).
- **Lean 4.36.0 (`ELAN_OFFLINE=1`):** [wave10_pillar3_fuzzy_graviton_thimble_theorems.lean](wave10_pillar3_fuzzy_graviton_thimble_theorems.lean) passed with exit `0`, `0 sorry`, `0` warnings; `#print axioms` checks only `{propext, Classical.choice, Quot.sound}`.
- **Figures (`pdffonts` + `pdftotext` + PNG audit):** [make_pillar3_figures.py](make_pillar3_figures.py) generated 3 triplets inside [figures/](figures/); `/opt/homebrew/bin/pdffonts` verified strictly `ArialMT` and `Arial-BoldMT`, and visual inspection confirmed zero label overlaps.
- **Offline `pytest`:** [test_wave10_pillar3.py](test_wave10_pillar3.py) verified all live out-of-sample matrix/FD/supertrace, quadrature/flow, SUSY/Myers/HMC, Lean, font, and path-isolation checks. Full decision trail logged in [decisions.tsv](decisions.tsv).
