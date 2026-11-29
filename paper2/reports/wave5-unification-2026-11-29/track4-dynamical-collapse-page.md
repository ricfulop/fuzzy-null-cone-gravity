# Wave 5 Track 4 curated report on dynamical collapse, ringdown, and dual unitary Page curves

This curated report documents the Wave 5 Track 4 verification package in `track4-curated/`, which resolves every finding raised by the independent adversarial red-team audit (`0 CRITICAL`, `2 REAL_ISSUE`, `4 MINOR`) on `track4-dynamical-collapse-page-curve/`. All computations in the default production dataset execute locally on CPU (`151.52 s`) with zero Modal imports or launches, and all 9 tests in `test_dynamical_collapse_page_curated.py` pass locally on CPU (`40.48 s`, zero skips, zero Modal imports verified by full-AST walk).

## Executive summary and red-team remediation ledger

All 18 top-level verification gates in `results_dynamical_collapse_page_curated.json` pass (`"overall_pass": true`), all 7 non-circular adversarial tamper probes fail loudly, and all 6 red-team findings are resolved and persisted in the `redteam_fixes` ledger.

| Finding | Severity | Status | Measured proof in curated dataset |
| :--- | :--- | :--- | :--- |
| `F-4C-1` | `REAL_ISSUE` | `FIXED` | Composite Gauss-Legendre IR panel `[1e-5, 0.015]` via DOP853 (`rs_max = max(250, 35/w)`, `max_wronsk_err_ir = 1.75e-10 < 1e-8`) plus `[0.015, 3.5]` through $\ell_{\max} = 7$ via midpoint-exact RK4 (`h <= 0.08`, `max_wronsk_err_active = 1.80e-5 < 1e-3`) and exact Schwarzschild $O(M/r)$ asymptotic matching ($k = 8$ IR, $k = 10$ active). Recovers $\alpha_{s=0} = 7.4387\times 10^{-5}$, $\gamma_{s=0} = 1.8545$, $\gamma_{4A} = 1.8297$, $\gamma_{\gamma+g} = 1.48464$ (`0.0040%` vs Page 2013 `1.4847`), $S_{\mathrm{gen,final}} = 103.732$ nats, and theory $t_{\mathrm{Page}}/t_{\mathrm{evap}} = 0.4801$. |
| `F-4C-2` | `REAL_ISSUE` | `FIXED` | Separated unconstrained puncture space $\ln D_{\mathrm{punct}}(t) = N_{\mathrm{cells}}\ln d_q = S_{\mathrm{BH}}(t)$ from exact $SU(2)_4$-singlet Verlinde intertwiner subspace $\ln D_{\mathrm{Verlinde}}(t) = \ln I_{\mathrm{CS}}(N_{\mathrm{even}}(t), 4) = S_{\mathrm{BH}}(t) - \ln 6 + O(1)$ with exact topological singlet offset $\gamma_{\mathrm{topo}}(4) = \ln 6 = 1.7918$ nats. Both planar PSSY Page curves are computed and persisted: `max(S_rad_pssy_unconstrained - ln_D_punct) = 0.0 <= 1e-12` and `max(S_rad_pssy_singlet - ln_D_verlinde) = 2.22e-16 <= 1e-12`, both purifying to `0.0` nats. |
| `F-4A-1` | `MINOR` | `FIXED` | Added explicit `R0` argument to `bracket_choptuik_threshold`. Scaled sweep $R_0 = 3.0 w_1$ at $N_r = 256$ confirms physical scale invariance across $w_1 \in \{0.8, 1.0, 1.4\}$ (`A_mid = 0.15475925` for all three, `abs diff = 0.0 <= 1e-5` within `3.45e-6` relative bracket). Fixed $R_0 = 3.0$ discretization shift (`0.1035%` from `0.15487354` at $w_1 = 0.8$ to `0.15471333` at $w_1 = 1.4$) and ingoing $R_0 = 3.0$ are documented separately. |
| `F-4A-2` | `MINOR` | `FIXED` | Measured and documented Phase I to Phase II splice accounting at $v = 22.5$: `M_peak = M_AH(22.5) = 0.743412` excludes `25.69%` of $M_\infty$ (`0.257003` mass units of classical backscattered exterior scalar radiation, treated as unentangled exterior field) and carries `+0.285%` in $r_{\mathrm{AH}}$ (`+0.571%` in area) late-time scalar tail infall settling between $v = 22.5$ and $v = 32.0$. |
| `F-4A-3` | `MINOR` | `FIXED` | Measured and documented the central-origin regularity gauge $U_2(u, 0) = 0$ (`max |g_inf| = 0.07547`, `max |U_2(u, oo)| = 0.07984` on coupled $N_r = 256$) and why subtracting $g_\infty(u) = H_g(u, 1)$ inside $c_2(u) = \int_0^\infty (H_g - g_\infty)\,dr$ restores the canonical Bondi-frame asymptotic shear. |
| `F-4D-1` | `MINOR` | `FIXED` | Deleted the dead `stress_sign` parameter from `_eval_ingoing_bondi_rhs` and `run_ingoing_double_pulse_accretion`. Refactored `AT5` into a reusable static phantom constraint-slice helper verifying both moderate (`A_ph = 0.06`, $e^{-2\beta_\infty} = 1.3275\times$, `M_Bondi = -0.0178`, margin `-0.5058`) and strong (`A_ph = 0.18`, $\beta_\infty = -1.2747$, $e^{-2\beta_\infty} = 12.7998\times$, `M_Bondi = -15.3466`, margin `-15.8345`) sub-Penrose slices with `min f(r > r_AH) = +0.06357 > 0`. Added live CPU assertions for both `AT2` and `AT5` in `test_08`. |

## Regulator non-equivalence guard and epistemic scope

This curated laboratory keeps strict mathematical separation across all regulators in the repository.

| Tag | Source and location | Mathematical model and valid regime |
| :--- | :--- | :--- |
| `R0` | Paper I archived `S_FSG` (`e541955495d0`) | Positive Euclidean fuzzy-sphere matrix benchmark, falsified as a direct Einstein limit. |
| `R1` | Paper I PR #22 `S_redTT_HMC` and `S_redTT_fuzzyN` | Positive Euclidean lattice and angular-cap reduced-TT bridge retaining $O(\kappa^5 Q^7)$ confinement. |
| `R2` | Paper II Wave 4 (`paper2/verification/wave4_20261129/`) | Pure-GR Brown-York cavity plus $SO(3)$-equivariant Berezin-Toeplitz $\otimes\, U_q(\mathfrak{sl}_2)_k$ ($G_q > 0$) corner and perturbative covariant PV one-loop EFT below $M_{\mathrm{PV}}$. |
| `R3` | Exploratory 24h campaign (`qg-24h-campaign-2026-11-29/`) | 4D smeared EFT-hedron, Lean 4 QEC, RT, and Petz proofs, planar PSSY replica-wormhole resolvents, and gauged KMS/SYK models. |
| `W5T4` | This curated track (`track4-curated/`) | Classical 3+1 nonlinear Bondi-Sachs PDEs and Schwarzschild RW/Zerilli perturbations coupled semiclassically to `R2` $U_q(\mathfrak{sl}_2)_k$ corner counting (both unconstrained puncture and exact singlet Verlinde spaces) and `R3` PSSY planar resolvents. |

No claim in `W5T4` equates `R0`, `R1`, `R2`, or `R3`. Part 4C tests semiclassical thermodynamic and unitarity consistency between classical dynamical GR horizons (`4A`, `4B`), `R2` corner Hilbert dimensions, and `R3` planar Schwinger-Dyson resolvents. It does not derive microscopic unitary bulk-to-corner evaporation from smooth nonperturbative 4D quantum gravity.

## Part 4A results on nonlinear Bondi-Sachs collapse, gauge convention, and Choptuik scale invariance

### Outgoing Bondi-Sachs equations and central-origin regularity gauge (`F-4A-3`)

The outgoing Bondi-Sachs metric in $(u, r, \theta, \phi)$ coordinates with $G = c = 1$ is

$$ds^2 = -\left(\frac{V}{r} e^{2\beta} - r^2 e^{2\gamma} U^2\right) du^2 - 2 e^{2\beta} du\,dr - 2 r^2 e^{2\gamma} U\, du\,d\theta + r^2 \left(e^{2\gamma} d\theta^2 + e^{-2\gamma}\sin^2\theta\, d\phi^2\right).$$

Expanding the axisymmetric quadrupole shear $\gamma(u,r,\theta) = \gamma_2(u,r)\sin^2\theta$ and shift $U(u,r,\theta) = U_2(u,r)\sin\theta\cos\theta$ on a fully nonlinear spherically symmetric Einstein-massless-scalar background $(\Phi(u,r), \beta_0(u,r), V_0(u,r))$ yields

$$\partial_r \beta_0 = 2\pi r (\partial_r \Phi)^2 + \frac{4}{15} r (\partial_r \gamma_2)^2, \qquad Q_2(u,r) \equiv r^4 e^{-2\beta_0}\partial_r U_2 = -8 \int_0^r r'^2 \partial_{r'}\gamma_2\, dr',$$

$$\partial_r V_0 = e^{2\beta_0}\left(1 - \frac{Q_2^2}{30 r^4}\right), \qquad \partial_r\left(e^{2\beta_0} m\right) = e^{2\beta_0}\left[2\pi r^2(\partial_r \Phi)^2 + \frac{4}{15} r^2(\partial_r \gamma_2)^2 + \frac{Q_2^2}{60 r^4}\right],$$

$$2\partial_u \psi = \bar g \partial_r \psi - \partial_r\psi(u,0) - \int_0^r \Phi\, \partial_{r'}\bar g\, dr', \qquad 2\partial_u H_g = \bar g \partial_r H_g + (H_g - \gamma_2)\partial_r \bar g + \frac{1}{2} r \partial_r U_2 + U_2,$$

where $\psi = r\Phi$, $H_g = \partial_r(r\gamma_2)$, $\bar g = V_0/r = e^{2\beta_0}(1 - 2m/r)$, and $M_B(u) = m(u,\infty)$. The outgoing solver uses compactified radial coordinate $x = r/(R_0 + r) \in [0, 1]$ with $R_0 = 5.0$, while the horizon-penetrating ingoing collapse solver uses $R_0 = 3.0$ (scaled as $R_0 = 3.0 w_1$ in the Choptuik scale-invariance sweep).

To preserve smooth regularity at the central worldline $r = 0$ ($\gamma_2 = O(r^2)$), the outgoing solver integrates $U_2$ outward from the origin with boundary condition $U_2(u, 0) = 0$. This choice places the evolution in the central-worldline regularity gauge rather than the asymptotic Bondi frame $U_2(u, \infty) = 0$. On the coupled nonlinear scalar plus $\ell=2$ quadrupole run, this central-origin gauge induces a nonzero asymptotic shift $\max_u |U_2(u, \infty)| = 0.07984$ (`0.07988` at $N_r = 512$) and conformal 2-sphere distortion $\max_u |g_\infty(u)| = 0.07547$ (`0.07548` at $N_r = 512$), where $g_\infty(u) = H_g(u, x=1) = \lim_{r\to\infty} \gamma_2(u, r)$. Under the linearized $O(\epsilon)$ gauge transformation $\gamma_2 \to \gamma_2 + g_\infty(u)$ and $U_2 \to U_2 + 2\dot g_\infty(u)$, the radial derivative $\partial_r\gamma_2$, auxiliary moment $Q_2$, hypersurface fields $\partial_r\beta_0$ and $\partial_r V_0$, and Bondi mass $M_B(u)$ are strictly invariant. Subtracting $H_g(u, 1) = g_\infty(u)$ inside

$$c_2(u) = \int_0^\infty \left(H_g(u, r) - H_g(u, \infty)\right) dr = \int_0^1 \left(H_g(u, x) - H_g(u, 1)\right) \frac{R_0}{(1 - x)^2}\,dx$$

removes the central-origin conformal distortion and restores the canonical Bondi-frame asymptotic shear $c_2(u)$, so the Bondi mass-loss law holds in canonical Bondi retarded time $du_B = e^{2\beta_0(u,\infty)} du$:

$$\frac{dM_B}{du_B} = -\frac{8}{15}\left(\partial_{u_B} c_2\right)^2 - 4\pi \left(\partial_{u_B}\psi_\infty\right)^2.$$

| Run mode ($R_0 = 5.0$) | $N_r$ | Max rel residual | $L_2$ rel residual | Integrated $\Delta M_B$ rel err | $\ell=2$ GW fraction | $\max |g_\infty|$ | $\max |U_2(u,\infty)|$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pure scalar (`A_phi=0.030, A_gw=0`) | 128 | `8.736e-6` | `4.671e-6` | `4.101e-6` | `0.0000` | `0.00000` | `0.00000` |
| Pure scalar (`A_phi=0.030, A_gw=0`) | 256 | `2.661e-7` | `3.605e-7` | `4.012e-8` | `0.0000` | `0.00000` | `0.00000` |
| Pure scalar (`A_phi=0.030, A_gw=0`) | 512 | `3.320e-8` | `3.602e-8` | `5.742e-8` | `0.0000` | `0.00000` | `0.00000` |
| Pure $\ell=2$ GW (`A_phi=0, A_gw=0.050`) | 128 | `4.248e-5` | `4.459e-5` | `3.440e-5` | `1.0000` | `0.09629` | `0.08750` |
| Pure $\ell=2$ GW (`A_phi=0, A_gw=0.050`) | 256 | `1.434e-6` | `1.548e-6` | `1.369e-6` | `1.0000` | `0.09648` | `0.08806` |
| Pure $\ell=2$ GW (`A_phi=0, A_gw=0.050`) | 512 | `4.895e-8` | `5.497e-8` | `5.901e-8` | `1.0000` | `0.09649` | `0.08810` |
| Coupled scalar + $\ell=2$ GW (`0.025, 0.040`) | 128 | `1.248e-5` | `8.109e-6` | `3.103e-6` | `0.1463` | `0.07533` | `0.07929` |
| Coupled scalar + $\ell=2$ GW (`0.025, 0.040`) | 256 | `3.326e-7` | `4.611e-7` | `2.192e-7` | `0.1464` | `0.07547` | `0.07984` |
| Coupled scalar + $\ell=2$ GW (`0.025, 0.040`) | 512 | `4.461e-8` | `4.401e-8` | `2.893e-9` | `0.1464` | `0.07548` | `0.07988` |

### Choptuik critical collapse and scaled versus fixed-$R_0$ sweep (`F-4A-1`)

The horizon-penetrating ingoing Bondi-Eddington-Finkelstein solver evolves $ds^2 = -(V/r)e^{2\beta} dv^2 + 2e^{2\beta} dv\,dr + r^2 d\Omega^2$ on $x = r/(R_0 + r)$ with default compactification scale $R_0 = 3.0$ and incoming flux $\dot\psi_{\mathrm{in}}(v) = A\exp(-((v - 4.5 w_1)/w_1)^2)$. On smooth subcritical dispersion ($A = 0.05, N_r = 256, R_0 = 3.0$), regular-origin integration conserves global mass to $|M_\infty - m(v,\infty)| \le 2.43\times 10^{-9}$. Baseline automated bisection (`target_rel_width = 0.005`) brackets $A_{\mathrm{crit}}$ to `[0.156016, 0.156563]` at $N_r = 128$ and `[0.154375, 0.154922]` (`0.354%` relative width) at both $N_r = 256$ and $N_r = 512$.

To test physical scale invariance without grid-resolution confounding, `bracket_choptuik_threshold` now takes `R0` explicitly and runs a 5-case tight bisection sweep (`N_r = 256`, honest wide initial bracket `[0.08, 0.22]`, 18 iterations, relative width `3.45e-6`, smooth $f \le 0$ termination on every supercritical run).

| Sweep case ($N_r = 256$) | Width $w_1$ | Scale $R_0$ | Tight bracket $[A_{\mathrm{lo}}, A_{\mathrm{hi}}]$ | Midpoint $A_{\mathrm{mid}}$ | Relative width | Supercritical exit |
| :--- | ---: | ---: | :--- | ---: | ---: | :--- |
| Scaled grid (narrow) | `0.8` | `2.4` | `[0.15475899, 0.15475952]` | `0.15475925` | `3.451e-6` | Smooth `stage2_f<=0` |
| Baseline | `1.0` | `3.0` | `[0.15475899, 0.15475952]` | `0.15475925` | `3.451e-6` | Smooth `stage4_f<=0` |
| Scaled grid (wide) | `1.4` | `4.2` | `[0.15475899, 0.15475952]` | `0.15475925` | `3.451e-6` | Smooth `stage2_f<=0` |
| Fixed grid (narrow) | `0.8` | `3.0` | `[0.15487328, 0.15487381]` | `0.15487354` | `3.448e-6` | Smooth `stage4_f<=0` |
| Fixed grid (wide) | `1.4` | `3.0` | `[0.15471306, 0.15471359]` | `0.15471333` | `3.452e-6` | Smooth `stage2_f<=0` |

Scaling $R_0 = 3.0 w_1$ keeps the dimensionless near-origin resolution $\Delta r / w_1$ invariant and gives exact agreement across $w_1 \in \{0.8, 1.0, 1.4\}$ (`abs diff = 0.0 <= 1e-5` inside the `5.34e-7` absolute bracket width), confirming physical scale invariance of massless Einstein-scalar critical collapse. Holding $R_0 = 3.0$ fixed changes $\Delta r / w_1$ by `1.75x` between $w_1 = 0.8$ and $w_1 = 1.4$, creating a `0.0001602` (`0.1035%`) finite-grid discretization shift that had previously fallen inside a single coarse `0.177%` dyadic bin.

### Dynamical apparent horizon, Hawking area law, and Penrose inequality

Supercritical double-pulse infall ($A_1 = 0.20, v_1 = 4.5, w_1 = 1.0$ followed by $A_2 = 0.14, v_2 = 12.5, w_2 = 1.2$ on $R_0 = 3.0$, $v \in [0, 22.5]$) with dynamic excision inside the trapped region ($1 - 2m/r < -0.45$, keeping at least 6 trapped cells behind $r_{\mathrm{AH}}$) tracks horizon formation and accretion cleanly.

| $N_r$ | $v_{\mathrm{form}}$ | $r_{\mathrm{AH}}$ post-Pulse 1 | $r_{\mathrm{AH}}(22.5)$ | $A_{\mathrm{AH}}$ growth ratio | $\min \Delta A_{\mathrm{AH}}$ | $\min(M_\infty - \sqrt{A_{\mathrm{AH}}/(16\pi)})$ | $\min(M_{\mathrm{ext}} - \sqrt{A_{\mathrm{AH}}/(16\pi)})$ | Backscattered $M$ fraction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | `4.453` | `0.971452` | `1.486824` | `2.3425x` | `0.000e+0` | `+0.143671` | `+0.093009` | `25.69%` |
| 256 | `4.434` | `0.971453` | `1.486823` | `2.3425x` | `0.000e+0` | `+0.143670` | `+0.091658` | `25.69%` |
| 512 | `4.423` | `0.971453` | `1.486823` | `2.3425x` | `0.000e+0` | `+0.143670` | `+0.092334` | `25.69%` |

## Part 4B results on Regge-Wheeler and Zerilli ringdown, isospectrality, and Price tail

On a Schwarzschild background ($M = 1$) over the causally isolated tortoise domain $r_* \in [-435 M, +485 M]$ (boundary-reflection arrival time $t_{\mathrm{refl}} = 902 M > 2.4\,t_{\max}$), Chandrasekhar's supersymmetric Darboux identity $V_{\mathrm{RW/Z}} = W^2 \mp dW/dr_* - 4/M^2$ holds to `1.73e-15`. Unbiased rank-2 Hankel SVD matrix-pencil plus Levenberg-Marquardt damped-sinusoid extraction on $t/M \in [80, 150]$ uses zero Leaver seeds (verified by AST inspection).

| Sector ($h = 0.125 M$) | Extracted $M\omega$ | NLLS rel fit res | Re err vs Leaver | $|\mathrm{Im}|$ err vs Leaver | Isospectrality $|\omega_{\mathrm{RW}}-\omega_Z|/|\omega_Z|$ |
| :--- | :--- | ---: | ---: | ---: | ---: |
| Regge-Wheeler (axial) | `0.373885 - 0.088963i` | `1.91e-3` | `0.0571%` | `0.0009%` | `2.185e-4` |
| Zerilli (polar) | `0.373906 - 0.089044i` | `2.04e-3` | `0.0627%` | `0.0923%` | `2.185e-4` |

Late-time tails cleanly separate dynamic quadrupole initial data ($\Psi(0) = 0, \partial_t\Psi(0) \neq 0$, expected $p = 2\ell + 3 = 7$) from the time-symmetric control ($\Psi(0) \neq 0, \partial_t\Psi(0) = 0$, expected $p = 2\ell + 4 = 8$).

| Run and initial data | Window $t/M$ | Sign changes | Log-log $p$ | Late-window local $p$ | $R^2$ | Expected $p$ | Rel err |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dynamic RW ($h = 0.125 M$) | `[290, 370]` | `0` | `7.0575` | `7.0314` | `0.99960` | `7` | `0.82%` |
| Dynamic Zerilli ($h = 0.125 M$) | `[290, 370]` | `0` | `7.0474` | `7.0324` | `0.99964` | `7` | `0.68%` |
| Time-symmetric control RW | `[330, 420]` | `0` | `8.0929` | `8.0419` | `0.99956` | `8` | `1.16%` |

## Part 4C results on converged greybody emission, splice accounting, and dual PSSY Page curves

### Converged Schwarzschild greybody derivation with IR Gauss-Legendre panels and exact $O(M/r)$ matching (`F-4C-1`)

The uncurated Track 4 solver truncated the frequency integral at $\omega_{\min} = 0.015$ and matched at $r_* = 150 M$ with flat-space ($M = 0$) Hankel polynomials, omitting `1.929%` of massless scalar entropy flux in $[0, 0.015]$ (where $\Gamma_{0,0}(\omega) \sim 16 M^2 \omega^2$) and biasing $\alpha_{s=1}, \alpha_{s=2}$ upward by `+0.23%` and `+0.29%`.

The curated solver integrates the stationary Regge-Wheeler ODE across six composite Gauss-Legendre panels with exact Schwarzschild $O(M/r)$ asymptotic matching:

$$a_0 = 1, \qquad a_k = \frac{[(k-1)k - \ell(\ell+1)] a_{k-1} + [-2(k-2)k - 2(1 - s^2)] a_{k-2}}{2 i (\pm \omega) k}.$$

1. **IR panel $[10^{-5}, 0.015]$ ($s = 0, \ell = 0$, 16-node Gauss-Legendre).** Adaptive `DOP853` (`rtol=1e-12, atol=1e-14`) integrates from $r_*^{\min} = -42 M$ to adaptive $r_*^{\max} = \max(250 M, 35/\omega)$ with order-8 $O(M/r)$ matching. Wronskian conservation holds to `1.746e-10` (`< 1e-8`), the Starobinsky-Unruh ratio $\Gamma_{0,0}(0.005)/(16 M^2 \omega^2)$ equals `1.0338`, and the IR panel restores $\Delta\dot E_{\mathrm{IR}} = 1.0668\times 10^{-7}$ and $\Delta\dot S_{\mathrm{IR}} = 6.6872\times 10^{-5}$ (`1.929%` of total scalar entropy flux).
2. **Active panels $[0.015, 3.5]$ through $\ell_{\max} = 7$.** Five composite Gauss-Legendre panels (`[0.015, 0.06]`, `[0.06, 0.25]`, `[0.25, 0.90]`, `[0.90, 2.50]`, `[2.50, 3.50]`) use vectorized RK4 with exact midpoint potential evaluation $V(r_*(r_{i+1/2}))$, maximum step $h = 0.0800 \le 0.08$, and order-10 $O(M/r)$ matching. Active-mode Wronskian error peaks at `1.801e-5` (`< 1e-3`).

| Field content ($\ell \le 7$) | Curated $\alpha_{\mathrm{rad}} = M^2 dE/dt$ | Curated $\gamma_{\mathrm{grey}} = T_H \dot S / \dot E$ | Max active Wronskian err | Page (1976, 1983, 2013) reference |
| :--- | ---: | ---: | ---: | :--- |
| Massless scalar ($s = 0$) | `7.4387e-5` | `1.85453` | `1.801e-5` | `7.44e-5`, `1.855` |
| Photon ($s = 1$) | `3.3639e-5` | `1.50021` | `1.800e-5` | `3.364e-5`, `1.5002` |
| Graviton ($s = 2$) | `3.8367e-6` | `1.34817` | `1.798e-5` | `3.837e-6`, `1.3482` |
| Coupled 4A content ($s = 0 + s = 2$) | `7.8224e-5` | `1.82969` | `1.801e-5` | Drives Phase II ODE |
| Photon + graviton benchmark | `3.7475e-5` | `1.48464` | `1.800e-5` | `1.4847` (`0.0040%` error) |

### Phase I to Phase II splice disclosure (`F-4A-2`)

Phase II Hawking evaporation initializes at $v = 22.5$ from the apparent-horizon mass $M_{\mathrm{peak}} = M_{\mathrm{AH}}(22.5) = 0.743412$ ($r_{\mathrm{AH}} = 1.486823$, $A_{\mathrm{AH}} = 27.7798$, $S_{\mathrm{BH,peak}} = 56.6934$ nats at $\ell_P = 0.35$). Two explicit splice caveats are measured and persisted in `phase1_to_phase2_splice_disclosure`:

1. **Backscattered classical exterior mass (`25.69%`).** At $v = 22.5$, total incoming mass is $M_\infty = 1.000415$, so `0.257003` mass units (`25.69%`) of the classical scalar pulses have backscattered outside $r_{\mathrm{AH}}$. Setting $S_{\mathrm{rad,th}}(22.5) = 0$ treats that outgoing classical pulse energy as unentangled exterior radiation rather than Hawking quanta.
2. **Late-time tail infall past $v = 22.5$ (`+0.285%` radius, `+0.571%` area).** Extending the canonical $N_r = 256$ collapse evolution from $v = 22.5$ to $v = 32.0$ grows $r_{\mathrm{AH}}$ from `1.486823` to `1.491064` (`+0.285%`) and $A_{\mathrm{AH}}$ from `27.7798` to `27.9384` (`+0.571%`) as residual scalar backscatter settles into the horizon.

### Wave 4 $U_q(\mathfrak{sl}_2)_4$ corner space and dual PSSY Page curves (`F-4C-2`)

For $U_q(\mathfrak{sl}_2)_{k=4}$ ($q = e^{i\pi/6}$, $d_q = \sqrt{3}$, $\ln d_q = 0.549306144334$), the Wenzl-Kirillov metric $G_q$ on $V_{1/2}^L \otimes V_{1/2}^R$ is strictly positive (`gq_min_eig = 0.61722`), the $q$-singlet projector $P_0^{\mathrm{alg}}$ is $G_q$-self-adjoint (`1.91e-16`) and idempotent (`2.36e-16`), and the Verlinde fusion slope between $N = 320$ and $N = 640$ matches $\ln d_q$ to `2.02e-16`.

To resolve `F-4C-2` cleanly, the curated pipeline separates two distinct corner Hilbert-space dimensions at every instant $t$:

1. **Unconstrained puncture corner space.** $\ln D_{\mathrm{punct}}(t) = N_{\mathrm{cells}}(t)\ln d_q = S_{\mathrm{BH}}(t) = A_{\mathrm{AH}}(t)/(4\ell_P^2)$, where $N_{\mathrm{cells}}(t)$ is the continuous puncture count.
2. **Exact $SU(2)_4$-singlet Verlinde intertwiner subspace.** $\ln D_{\mathrm{Verlinde}}(t) = \ln I_{\mathrm{CS}}(N_{\mathrm{even}}(t), 4)$, where $N_{\mathrm{even}}(t)$ rounds $N_{\mathrm{cells}}(t)$ to the nearest even integer. At large even $N$, the Verlinde formula carries the exact topological entanglement offset

$$\ln D_{\mathrm{Verlinde}}(N, k) = N\ln d_q - \gamma_{\mathrm{topo}}(k) + O(e^{-cN}), \qquad \gamma_{\mathrm{topo}}(k) = -\ln\left(\frac{4}{k+2}\sin^2\frac{\pi}{k+2}\right).$$

For $k = 4$, $\gamma_{\mathrm{topo}}(4) = \ln 6 = 1.791759469228055$ nats (verified numerically at $N = 640$ to `5.62e-14`), plus even-integer puncture rounding up to $\pm\ln\sqrt{3} = \pm 0.5493$ nats, giving $\max_t(\ln D_{\mathrm{punct}} - \ln D_{\mathrm{Verlinde}}) = 2.3371$ nats. Comparing an unconstrained PSSY Page curve directly against the smaller singlet subspace therefore creates a `+2.3280` nat post-Page gap (`+2.2704` nats on the uncurated 120-point sample).

The curated pipeline evaluates the unified, cancellation-free planar PSSY Schwinger-Dyson resolvent (verified to `4.88e-11` across all 98 microcanonical rows of `phase7b_qec_petz_syk_results.json` and within `0.0041` nats of direct 30-trial Haar-random pure-state SVD) on **both** Hilbert spaces independently. Adaptive RK4 evaporation integrates $dM/dt = -\ell_P^2\alpha_{4A}/M^2$ to lifetime `14292.0015` (relative error `3.28e-8` vs analytic `14292.0020`).

| Observable | Unconstrained puncture space ($\ln D_{\mathrm{punct}} = S_{\mathrm{BH}}$) | Exact $SU(2)_4$-singlet subspace ($\ln D_{\mathrm{Verlinde}}$) | Criterion |
| :--- | ---: | ---: | :--- |
| Peak corner log-dimension at $v = 22.5$ | `56.6934` nats | `55.3361` nats | Offset $\gamma_{\mathrm{topo}}(4) = \ln 6 = 1.7918$ |
| PSSY trace error / Schwinger-Dyson residual | `2.22e-16` / `4.48e-13` | `2.22e-16` / `7.18e-14` | `< 1e-13` / `< 1e-9` |
| Max unitarity excess $\max_t(S_{\mathrm{rad}}^{\mathrm{PSSY}} - \ln D)$ | `0.000000` nats | `2.22e-16` nats | `<= 1e-12` (zero positive excess) |
| Page turnover fraction $t_{\mathrm{Page}}/t_{\mathrm{evap}}$ | `0.4833` (theory `0.4801`) | `0.4767` (theory `0.4665`) | Singlet turns earlier by $-\ln 6$ shift |
| Peak unitary radiation entropy $S_{\mathrm{rad}}^{\mathrm{PSSY}}(t_{\mathrm{Page}})$ | `36.1808` nats | `35.3378` nats | Bounded below $\ln D(t_{\mathrm{Page}})$ |
| Resolvent crossing deficit at $S_{\mathrm{rad,th}} = \ln D$ | `0.50000007` nats | `0.50000007` nats | Smooth $\approx 0.5$ nats (non-piecewise) |
| Final unitary purification $S_{\mathrm{rad}}^{\mathrm{PSSY}}(t_{\mathrm{end}})$ | `0.000000` nats | `0.000000` nats | `< 1e-6` |
| Naive Hawking max breach $\max_t(S_{\mathrm{rad}}^{\mathrm{Hawking}} - \ln D)$ | `+103.7315` nats | `+103.7315` nats | Negative control breaches both spaces |

The Generalized Second Law $S_{\mathrm{gen}}(t) = S_{\mathrm{BH}}(t) + S_{\mathrm{rad,th}}(t)$ increases monotonically across both phases from `0.000` to `56.693` (end of collapse) to `103.732` nats (complete evaporation), with `min_step_dS_gen_collapse = 0.0` and `min_step_dS_gen_evaporation = +5.08e-8` nats.

## Part 4D adversarial tamper scorecard and `AT5` cleanup (`F-4D-1`)

The dead `stress_sign` parameter has been deleted from `_eval_ingoing_bondi_rhs` and `run_ingoing_double_pulse_accretion`. Tamper `AT5` is implemented as a standalone reusable helper `run_at5_phantom_penrose_tamper` that takes the formed Pulse-1 horizon $r_{\mathrm{AH}} = 0.97586$ ($M_{\mathrm{AH}} = 0.48793$) and solves the exact NEC-violating ($T_{vv} < 0$) static null-slice constraint equations outward from $r_{\mathrm{AH}}$ at two phantom amplitudes, verifying on every slice that $\min_{r > r_{\mathrm{AH}}}(1 - 2m/r) = +0.06357 > 0$ so $r_{\mathrm{AH}}$ remains the outermost MOTS. At `A_ph = 0.06`, $\beta_\infty = -0.1416$ ($e^{-2\beta_\infty} = 1.3275\times$) gives `M_Bondi = -0.0178` (Penrose margin `-0.5058`). At `A_ph = 0.18`, $\beta_\infty = -1.2747$ amplifies the negative exterior mass by $e^{-2\beta_\infty} = 12.7998\times$ to `M_Bondi = -15.3466` (Penrose margin `-15.8345`), replacing the stale `-0.35` comment.

Every tamper (`AT1` through `AT7`) fails loudly in both the production dataset and live CPU tests inside `test_dynamical_collapse_page_curated.py` (`AT1` in `test_02`, `AT4` in `test_07`, and `AT2`, `AT3`, `AT5`, `AT6`, `AT7` in `test_08`).

| ID | Tamper mechanism | Clean metric | Tampered metric | Live pytest | Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `AT1` | Wrong-sign Bondi flux and omitted $\ell=2$ GW news | `3.33e-7` rel residual | `2.000` (wrong sign), `0.183` (no GW) | `test_02` | FAILED LOUDLY |
| `AT2` | Corrupted Zerilli $6\lambda^2 M r^2$ coefficient (`1.35x`) | `2.19e-4` isospectrality | `3.68e-2` isospectrality (`3.97%` Leaver) | `test_08` | FAILED LOUDLY |
| `AT3` | Reflecting tight box $r_* \in [-25M, +35M]$ (Dirichlet) | `1.91e-3` NLLS fit res | `0.636` fit res, `58.2%` Leaver err | `test_08` | FAILED LOUDLY |
| `AT4` | Naive semiclassical Hawking thermal radiation | `0.0` / `2.22e-16` excess | `+103.73` nats breach on both spaces | `test_07` | FAILED LOUDLY |
| `AT5` | Static phantom exterior constraint slices (`A_ph = 0.06, 0.18`, outermost MOTS verified) | `+0.1437` Penrose margin | `-0.5058` (`0.06`) and `-15.8345` (`0.18`) | `test_08` | FAILED LOUDLY |
| `AT6` | Coarse grid ($N_r = 24$) and `5x` CFL step ($N_r = 128$) | `3.33e-7` stable | `1.65e-2` coarse res; blowup at step `8` | `test_08` | FAILED LOUDLY |
| `AT7` | Sub-equilibrium radiation ratio ($\gamma = 0.75 < 1$) | `+5.08e-8` min $\Delta S_{\mathrm{gen}}$ | `-0.113` step, `-14.17` total $\Delta S_{\mathrm{gen}}$ | `test_08` | FAILED LOUDLY |

## Limitations and remaining open problems

1. **Nonlinear non-axisymmetric 3+1 vacuum mergers.** Part 4A evolves exact nonlinear spherically symmetric scalar gravity coupled to linearized $\ell=2$ axisymmetric Bondi shear with exact $O(\gamma_2^2)$ $S^2$-averaged backreaction. Fully nonlinear 3+1 vacuum characteristic collapse with $\ell \ge 2, m \neq 0$ mode coupling remains open.
2. **Interior singularity resolution.** The ingoing Bondi solver excises inside the trapped region ($1 - 2m/r < -0.45$) rather than resolving the classical $r = 0$ curvature singularity quantum-mechanically.
3. **Microscopic unitary bulk-to-corner evaporation dynamics.** Part 4C couples classical apparent-horizon area evolution and Regge-Wheeler greybody factors to `R2` $U_q(\mathfrak{sl}_2)_4$ corner counting and `R3` planar PSSY resolvents without deriving a microscopic Lorentzian Hamiltonian on smooth 4D bulk fields plus corner punctures.
4. **Quantum stress-tensor backreaction inside the characteristic PDE.** Phase I (collapse and accretion) and Phase II (quasi-static Hawking evaporation) join at $v = 22.5$ rather than co-evolving $\langle T_{\mu\nu}\rangle_{\mathrm{ren}}$ inside the collapse PDE.

## Provenance and reproduction commands

All curated deliverables live exclusively inside `paper2/verification/wave5_20261129/`. Both the git working tree (`origin/main` verified at `99f2ea6372c94074679ebbad6c190b5ede36b7d3`, `git status --short` clean) and the audited directories (`track4-dynamical-collapse-page-curve/` and `redteam-track4/`) remain unmodified.

| Artifact | SHA-256 digest |
| :--- | :--- |
| `dynamical_collapse_page_curated_lab.py` | `ffe00bbdff8461c34a00f11f1ec3c9a871367e0e405d0faf6f84998c7abc0392` |
| `test_dynamical_collapse_page_curated.py` | `bf779a2f89777931a6be7163dde99fae52f9385258e207135e0179a41bf00fd2` |
| `results_dynamical_collapse_page_curated.json` | `0770bb0f20135c021b0673cfdfb31b86546afe5121edb8dce12434eca8e0c4b8` |
| Read-only ref `paper2/verification/bondi_sachs_4pt_scattering.py` | `fcf4b5bd515ee1822c8b6ec3697e8c4ff99b84f03263dace1633d00bf05fe582` |
| Read-only ref `paper2/verification/wave4_20261129/bulk_corner_curated_lab.py` | `7fec25f550015e1f3a3008c9ffc0caceea786f665029ca5104171b05d5d39ad6` |
| Read-only ref `paper2/verification/wave5_20261129/ref_snapshots/phase7b_qec_petz_syk_results.json` | `0a177f5f0566f22d7679917622cc1f99e77b7be8256f671845055ff50e9ecca3` |

Run the full local CPU production verification (`~152 s`, zero Modal imports or launches) and pytest suite (`~40 s`, 9/9 passing, zero skips):

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B dynamical_collapse_page_curated_lab.py
PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v test_dynamical_collapse_page_curated.py
```

Run the fast local CPU smoke check (`~44 s`):

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B dynamical_collapse_page_curated_lab.py --smoke --out /tmp/track4_curated_smoke.json
```

Optional Modal high-resolution extension remains strictly gated behind `--modal`:

```bash
MODAL_PROFILE=ricfulop python3 dynamical_collapse_page_curated_lab.py --modal
```
