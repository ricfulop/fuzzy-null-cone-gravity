# Bridge D. Critical D = 4, 6, 10 IKKT Emergence and Chiral Branes

**Branch:** `explore/toe-bridgeD-critical-ikkt-d4-d6-d10` (from `origin/main` `1bae6e2`)  
**Code directory:** `exploratory/toe_bridges/bridgeD_critical_ikkt/`  
**Artifact directory:** `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01/`

---

## Executive Verdict

Three independent mechanisms separate critical $D=10$ Type IIB IKKT from $D=4$ and $D=6$.

1. **Moving-probe one-loop gravity isolates pure Einstein $v^4/r^7$ exchange only at $D=10$.** With 16 real Majorana-Weyl supercharges, $\mathrm{STr}(M^2) = 0$, $\mathrm{STr}(M^4) = 0$ (verified to $-2.274\times 10^{-13}$), and $\mathrm{STr}(M^6) = 0$ (verified to $3.638\times 10^{-12}$), which kills both the $v^0/r^3$ static attraction and the $v^2/r^3$ metric renormalization that dominate at $D=4$ and $D=6$. At $D=10$, Schwinger quadrature matches a 400,000-mode harmonic-oscillator spectral determinant to relative error `0.000e+00`, exposing the pure quartic coefficient $-\frac{15}{16} v^4 / r^7$ ($-0.937500$) for a brane pair.
2. **A 6D internal Ginsparg-Wilson Dirac operator yields an exact 3-generation Standard Model chiral index from brane flux quanta.** Raw finite-matrix commutator Dirac operators $D_{\mathrm{raw}}$ suffer Rank-Nullity / Nielsen-Ninomiya pairing ($\mathrm{Ind}(D_{\mathrm{raw}}) = 0$ on $N=8$, $512$-dim Hilbert space). Using intersecting fuzzy spheres $(S^2)^3$ and magnetized fuzzy tori $(T^2)^3$ with Pati-Salam stacks $A=(4,1,1)$, $B=(7,2,2)$, $C=(1,2,2)$ produces exact anticommuting $\gamma_6 D_6 + D_6 \gamma_6 = 0$ (`<= 1.38e-16`), chiral indices $(+3, -3, 0)$ for left-handed quarks/leptons, right-handed fermions, and Higgs bidoublets, and exact vanishing of all four Standard Model anomalies across 48 Weyl fermions and 12 $SU(2)_L$ doublets.
3. **Without the complex $D=10$ Pfaffian phase, bosonic, KNT, and phase-quenched IKKT remain $SO(D)$-restoring or gapped unless explicit $SO(3)\times SO(6)$ fluxes or Lorentz phases are retained.** Across 91 Modal `NVIDIA H100 80GB HBM3` GPU ensembles ($D \in \{4,6,10\}$, $N \in \{4..16\}$ bosonic/KNT, $N \in \{4,8,12\}$ Myers flux, $N \in \{4,6,8\}$ SUSY, and $(0+1)$D correlators), isotropic bosonic $\langle \lambda_1 \rangle / \langle \lambda_D \rangle$ drops with $N$, Myers $3$-flux drives $SO(10) \to SO(3)\times SO(6)$ ($\lambda_3/\lambda_4 = 87.37$ at $N=12$), phase-quenched $m_2/m_0$ softens mildly from $0.685$ ($D=4$) to $0.575$ ($D=10$) yet stays strictly gapped, and the measured Parlett-Reid complex Pfaffian average phase $|\langle e^{i\Gamma_{10}}\rangle|$ collapses from $0.3966 \pm 0.0438$ ($N=4$) to $0.1004 \pm 0.0744$ ($N=6$) and $0.0373 \pm 0.1301$ ($N=8$), proving that the full $D=10$ sign problem cannot be ignored at $N \ge 6$.

---

## 1. $D = 4, 6, 10$ Clifford Supertraces, Static $SU(3)$ Probes, and Moving-Probe Effective Action

Source: `exploratory/toe_bridges/bridgeD_critical_ikkt/critical_ikkt_susy_branes.py` (`results_part1_susy_and_branes.json`).

### 1.1 Explicit Spinor Representations and Supertrace Annihilation

We built explicit Euclidean Clifford algebras $\Gamma^\mu$ and Weyl/Majorana-Weyl matrices $\Sigma^\mu$ across $D = 4$ ($4$ real supercharges, $2\times 2$ Weyl), $D = 6$ ($8$ real supercharges, $4\times 4$ symplectic Weyl), and $D = 10$ ($16$ real Majorana-Weyl supercharges, symmetric $16\times 16$ $\Sigma^\mu$ built from 9 real symmetric $SO(9)$ $\gamma^i$ matrices). Clifford anticommutation errors, spatial Hermiticity errors, and $D=10$ symmetric Weyl errors $(\Sigma^\mu)^T = \Sigma^\mu$ all measured `0.00e+00`.

For a moving-probe spectrum $M^2 = E \cdot I + v \cdot S_{\mathrm{spin}}$ (evaluated at $E=13.7, v=0.35$) and a general multi-flux background with $m = D/2$ skew-eigenvalues $(f_1,\dots,f_m)$, spin traces scale monotonically until $D=10$:

| $D$ | Real SUSY $Q$ | $\mathrm{STr}(M^0)$ | $\mathrm{STr}(M^2)$ | $\mathrm{STr}(M^4)$ | $\mathrm{STr}(M^6)$ | $\mathrm{STr}(M^8)$ | General Flux $\mathrm{STr}(\Sigma^2)$ err |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4 | `0.00e+00` | `0.00e+00` | `0.7350` | `30.2085` | `828.1631` | `0.00e+00` |
| 6 | 8 | `0.00e+00` | `0.00e+00` | `0.4900` | `20.1390` | `552.2288` | `8.88e-16` |
| 10 | 16 | `0.00e+00` | `0.00e+00` | `-2.274e-13` | `3.638e-12` | `0.3602` | `0.00e+00` |

Analytically, normalized by the spin-multiplet trace convention matching 1-loop determinants, $\mathrm{STr}(M^4) \propto (10 - D)v^2$ and $\mathrm{STr}(M^6) \propto E(10-D)v^2$, while for general fluxes $\mathrm{STr}(\Sigma^2) = \frac{10-D}{2}\sum_a f_a^2$. Both vanish identically only at $D=10$.

### 1.2 Static $SU(3)$ $2\times 2 + 1\times 1$ Core-Probe Potential

On an $SU(3)$ block background splitting an $SU(2)$ core (`c_core = 1.4`) from a $1\times 1$ probe by separation $r$ along the final spatial axis ($n_{\mathrm{sp}} = D - 1$), we cross-checked the exact inter-block covariant bosonic Hessian $K_{B,\mathrm{cov}}$, ghost $K_{\mathrm{gh}}$, and Dirac Hamiltonians $H_{F,u}, H_{F,\chi}$ against full $3\times 3$ central finite differences (`<= 2.00e-08` bosonic Hessian, `0.00e+00` Yukawa trace error, `<= 4.44e-15` $u/\chi$ isospectrality).

- **Commuting BPS core:** Across all $r \in \{4,6,10,16,24\}$, $\max |E_{\mathrm{SUSY}}|$ is `1.42e-14` ($D=4$) and `5.68e-14` ($D=6, 10$).
- **Non-commuting $SU(2)$ core ($Y_4^{\mathrm{core}} = 11.5248$):** Because $\mathrm{STr}(\Sigma^2) \propto (10-D)$, static attraction scales as $r^3 E_{\mathrm{SUSY}}(r)$ approaching nonzero constants at $D=4$ and $D=6$, while collapsing faster than $1/r^3$ at $D=10$:

| $D$ | $r=4.0$ ($r^3 E_{\mathrm{SUSY}}$) | $r=6.0$ ($r^3 E_{\mathrm{SUSY}}$) | $r=10.0$ ($r^3 E_{\mathrm{SUSY}}$) | $r=16.0$ ($r^3 E_{\mathrm{SUSY}}$) | $r=24.0$ ($r^3 E_{\mathrm{SUSY}}$) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | `-4.059198` | `-4.193895` | `-4.273615` | `-4.302686` | `-4.313259` |
| 6 | `-2.421030` | `-2.651638` | `-2.792958` | `-2.845905` | `-2.865378` |
| 10 | `-0.021729` | `-0.005419` | `-0.000800` | `-0.000128` | `-0.000026` |

### 1.3 Moving-Probe Effective Action $V_{\mathrm{eff}}^{(D)}(r, v)$ Across $D = 4, 6, 10$

Naive evaluation of $4(\cosh x - 1)^2 + (10 - D)(\cosh x - 1)$ as $\cosh^2 x - \dots$ suffers catastrophic float64 cancellation when integrating $s \to 0$ at $D=10$. Factorizing $\cosh x - 1 = 2\sinh^2(x/2) \ge 0$ eliminates cancellation down to machine precision (`small_u_supertrace_series` + $O(E_{\mathrm{cut}}^{-5})$ Euler-Maclaurin tail `euler_maclaurin_tail`). Cross-checking Schwinger proper-time integration at $b=4.0, v_E=0.2$ against a 400,000-mode harmonic-oscillator spectral determinant (itself verified against an 800-site Euclidean lattice to `0.0108` on the lowest 25 levels) gives:

| $D$ | $a_1$ ($v^2$ coeff) | $\delta g_{rr}$ (pair) | Pair $v^4/r^7$ coeff | $SU(3)$ $2+1$ coeff | $\Gamma_E^{\mathrm{Schwinger}}$ | $\Gamma_E^{\mathrm{Spectral(400k)}}$ | Relative Error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | `1.5` | `-1.500000` | `-0.703125` (`-45/64`) | `-1.406250` | `-0.018751464935330822` | `-0.018751464935330826` | `1.850e-16` |
| 6 | `1.0` | `-1.000000` | `-0.781250` (`-25/32`) | `-1.562500` | `-0.012501627665244373` | `-0.012501627665244375` | `1.388e-16` |
| 10 | `0.0` | `0.000000` | `-0.937500` (`-15/16`) | `-1.875000` | `-0.000001953125071476` | `-0.000001953125071476` | `0.000e+00` |

At $b=10, v_E=0.05$, the 2-term asymptotic expansion agrees with the exact Schwinger integral to relative difference `1.258e-14` ($D=4$), `1.236e-14` ($D=6$), and `9.306e-14` ($D=10$). Thus only $D=10$ suppresses $v^2/r^3$ metric distortion cleanly to expose $-\frac{15}{16}v^4/r^7$ (Figure 1).

---

## 2. 6D Internal Chiral Branes and Standard Model 3-Generation Index

Source: `critical_ikkt_susy_branes.py` (`construct_6d_chiral_branes_and_sm_embedding`).

1. **Failure of raw finite-matrix commutators:** On an $8\times 8$ block embedding of $U(4)_{PS}\times U(2)_L\times U(2)_R$ broken by $H_{\mathrm{break}} = X_9 = \mathrm{diag}(0,0,0,1.5,0,0,2.5,-2.5)$ (`sm_unbroken_comm_err = 0.00e+00` with $Y, T_{SU(3)}, T_{SU(2)}$), the 512-dimensional adjoint Dirac operator $D_{\mathrm{raw}} = \sum_{I=4}^9 \Gamma^I [X_I, \cdot]$ is Hermitian (`0.00e+00`) yet satisfies Rank-Nullity exactly: $n_{L,\mathrm{raw}} = 20$, $n_{R,\mathrm{raw}} = 20$, $\mathrm{Ind}(D_{\mathrm{raw}}) = 0$.
2. **Exact 6D Ginsparg-Wilson fuzzy spheres $(S^2)^3$:** Using the Aoki-Iso-Nagao construction $D_k = g_{L,k} + g_{R,k}$, $C_k = \frac{1}{2}(g_{L,k} - g_{R,k})$ lifted to 6D via $D_6 = D_1\otimes I\otimes I + C_1\otimes D_2\otimes I + C_1\otimes C_2\otimes D_3$ and $\Gamma_6 = C_1\otimes C_2\otimes C_3$ on stacks $A=(4,1,1)$, $B=(7,2,2)$, $C=(1,2,2)$ (and factorized all-nonabelian $(2,2,2)$ vs $(5,3,3)$ giving $n_{\mathrm{zero}}=3$, $\mathrm{Ind}=+3$), we obtain exact anticommutation and flux-determined generation counts:

| Sector | Brane Stacks | Flux $N_B - N_A$ | Hilbert Dim | $\{D_6, \Gamma_6\}$ max err | $(n_L, n_R)$ | Index $n_L - n_R$ | $\mathrm{Tr}(\Gamma_6)$ | Nonzero Gap |
| --- | --- | --- | ---: | ---: | --- | ---: | ---: | ---: |
| `AB_QL_LL` | `(4,1,1)` vs `(7,2,2)` | `(+3, +1, +1)` | 896 | `1.31e-16` | `(3, 0)` | `+3` | `3.0` | `0.7559` |
| `AC_uR_dR_eR_nuR` | `(4,1,1)` vs `(1,2,2)` | `(-3, +1, +1)` | 128 | `2.60e-17` | `(0, 3)` | `-3` | `-3.0` | `2.0000` |
| `BC_Higgs_no_chiral` | `(7,2,2)` vs `(1,2,2)` | `(-6, 0, 0)` | 896 | `1.38e-16` | `(0, 0)` | `0` | `0.0` | `1.3229` |

3. **Exact 6D magnetized fuzzy tori $(T^2)^3$:** Using Neuberger overlap operators $D_{\mathrm{ov}} = \sigma_3 + \mathrm{sgn}(H_W)$ on $(4\times 4)$ and $(5\times 4)$ covariant shift tori (`plaquette_err <= 1.95e-15`, `gw_anticomm_err <= 1.83e-13`, dense 4D $T^2_{(4,5)}\times T^2_{(6,7)}$ cross-check `<= 5.33e-14`), flux quanta $(3,1,1)$, $(-3,1,1)$, and $(-6,0,0)$ yield exact 6D indices `+3` (`n_zero=3`), `-3` (`n_zero=3`), and `0` (`n_zero=24`, vector-like paired).
4. **Standard Model anomaly cancellation:** Across 3 generations (`48` left-handed Weyl fermions including $\nu_R^c$), gravitational $\mathrm{Tr}(Y) = 0.0$, $\mathrm{Tr}_{SU(3)}(Y) = 0.0$, $\mathrm{Tr}_{SU(2)}(Y) = 0.0$, $\mathrm{Tr}(Y^3) = 4.996\times 10^{-16}$, and $N_{\mathrm{doublets}} = 12$ (even, Witten $SU(2)$ anomaly free) (Figure 2).

---

## 3. Modal H100 GPU Validation and Dimensional Sweep ($D = 4, 6, 10$)

Source: `exploratory/toe_bridges/bridgeD_critical_ikkt/modal_critical_ikkt_sweep.py`.

### 3.1 Mandatory Pre-Production Validation Gate

Before production runs, `--local-smoke` verified Parlett-Reid Pfaffian precision (`ph_err <= 5.89e-15`, `lad_err <= 2.40e-16` vs `torch.linalg.slogdet`) and PyTorch `float64`/`complex128` autograd against central finite differences (`<= 1.16e-08`). Modal H100 validation (`results_part2_modal_validation.json`, `178.1s` total wall time, all on `NVIDIA H100 80GB HBM3`) then passed every control:

- **9 free Gaussian ($g_{\mathrm{YM}}=0$) controls:** 6 in 0D across $D \in \{4,6,10\}, N \in \{4,12\}$ (`rel_err` from `0.004%` to `0.624%`) plus 3 in $(0+1)$D at $T=0.5, N=2$ (`E_meas = 6.3658 vs 6.4017` at $D=4$ (`0.561%`), `9.8584 vs 9.9082` at $D=6$ (`0.502%`), `17.4476 vs 17.4847` at $D=10$ (`0.212%`)).
- **12 0D Schwinger-Dyson Ward ratios:** across $D \in \{4,6,10\}$ (both $g=0$ and interacting bosonic $N=8$ + PQ-SUSY $N=4$), all SD ratios landed in `[0.9974, 1.0013]` (`|z| <= 1.09`).

### 3.2 Production Ensemble Summary (82 0D + 9 1D = 91 H100 Ensembles, `586.0s` Batch)

Zero NaNs and zero Infs appeared across all three JSON datasets. Initially, 2 PQ-SUSY chains (`susy_pq_D6_N6_mu0.5` and `susy_pq_D10_N8_mu1.0`) froze near `det(M) = 0` walls (`SD = 0.9426, tau = 165.6` and `SD = 0.9005, tau = 143.5`); adding per-chain `early_acc == 0` warmup re-seeding with adjusted `init_eps = 0.022 / 0.015` restored `SD = 0.9998 (tau_SD = 1.3)` and `SD = 1.0016 (tau_SD = 0.7)`.

#### A. Isotropic Bosonic IKKT ($g=1, \mu=0$, 12 runs, SD `0.9991–1.0012`)

| $D$ | $N=4$ $\lambda_1/\lambda_D$ | $N=8$ $\lambda_1/\lambda_D$ | $N=12$ $\lambda_1/\lambda_D$ | $N=16$ $\lambda_1/\lambda_D$ | $N=16$ $\lambda_3/\lambda_4^{\mathrm{sp}}$ | $N=16$ $m_2/m_0$ ($SO(D-1)$) | $N=16$ $m_2/m_0$ ($SO(3)$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | `13.759` | `3.063` | `2.063` | `1.714` | — | `0.7205 +- 0.0037` | `0.7205` |
| 6 | `16.934` | `3.514` | `2.274` | `1.846` | `1.13` | `0.7098 +- 0.0032` | `0.8381` |
| 10 | `55.729` | `4.989` | `2.833` | `2.162` | `1.08` | `0.7031 +- 0.0039` | `0.9104` |

Pure Euclidean bosonic IKKT monotonically restores full $SO(D)$ rotational symmetry as $N$ grows, with $SO(D-1)$ $m_2/m_0 \approx 0.70\text{–}0.72$ across all $D$.

#### B. KNT Causal Constrained IKKT ($\kappa=2.0, \gamma=200, \mu_{\mathrm{sp}}=0.5$, 15 runs)

Note: because `S_knt` adds a quartic temporal constraint $\frac{1}{2} N^2 \gamma (\frac{1}{N}\mathrm{Tr} X_0^2 - \kappa)^2$ whose virial is excluded from the unconstrained Bosonic SD identity, the naive `sd_ward` ratio reads `0.9729–1.2384` as expected. Enforcing the $X_0$ constraint produces exponential/band-diagonal locality in the $X_0$-eigenbasis (measured at `c0=1.0` vs `c0=0.25` at $N=16$) alongside vanishing average Lorentzian phase $|\langle e^{i S_L}\rangle|$:

| $D$ | $N=4$ `band_all` | $N=8$ `band_all` | $N=12$ `band_all` | $N=16, c_0=1.0$ | $N=16, c_0=0.25$ | $N=16, c_0=1.0$ $\lambda_3/\lambda_4^{\mathrm{sp}}$ | $N=16, c_0=1.0$ $m_2/m_0^{\mathrm{sp}}$ | $N=16$ $|\langle e^{iS_L}\rangle|$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | `0.0659` | `0.0514` | `0.0443` | `0.0371` | `0.1986` | — | `0.9869 +- 0.0211` | `0.0110` |
| 6 | `0.1048` | `0.0754` | `0.0554` | `0.0457` | `0.2929` | `1.13` | `0.7941 +- 0.0056` | `0.0065` |
| 10 | `0.1581` | `0.1102` | `0.0842` | `0.0682` | `0.3920` | `1.09` | `0.7668 +- 0.0049` | `0.0117` |

Under phase-quenched KNT sampling, $SO(D-1)$ spatial symmetry remains unbroken ($\lambda_3/\lambda_4^{\mathrm{sp}} \approx 1.09\text{–}1.13$) while $N=16$ Lorentzian phase fluctuations average below `0.012` (Figure 3C).

#### C. Spatial $(3+1)$ Myers Flux Sweep ($\tilde{\alpha} = \alpha\sqrt{N} \in \{0, 1.4, 2.2, 3.6\}, \mu_0=0.5$, 36 runs)

Turning on Chern-Simons Myers flux in $(X_1, X_2, X_3)$ with matched couplings ($\mu_3 = \mu_{\mathrm{int}} = 0$) splits $\lambda_3/\lambda_4$ cleanly into an $SO(3)$ large fuzzy sphere and an $SO(D-4)$ compact internal sector:

| $D$ | $N=4, \tilde{\alpha}=3.6$ ($\lambda_3/\lambda_4$) | $N=8, \tilde{\alpha}=3.6$ ($\lambda_3/\lambda_4$) | $N=12, \tilde{\alpha}=3.6$ ($\lambda_3/\lambda_4$) | Notes (Multi-Vacuum Tunneling) |
| ---: | ---: | ---: | ---: | --- |
| 4 | `688.25` | `1502.78` | `945.27` | `N=12 at=3.6`: `SD=0.9781` (`z=-2.99`, `tau=195.3`) |
| 6 | `409.96` | `661.67` | `307.28` | `N=8/12 at=2.2, 3.6`: `tau=168.8–199.1`, SD `0.9988–1.0039` |
| 10 | `255.44` | `63.14` | `87.37` | `N=12 at=3.6`: `SD=0.9961` (`tau=199.5`) |

Caveat: at $N=8, 12$ and $\tilde{\alpha} \ge 2.2$, single-sphere vs multi-sphere/trivial vacuum coexistence creates extreme autocorrelation (`tau_int ~ 169–199`) and pushes `myers_D4_N12_at3.6` to `SD = 0.9781` (`z = -2.99`), inflating the pooled variance ratio `m20_sp` (up to `4.57`–`25.97`) through between-vacuum variance.

#### D. Exact ($D=4$) and Phase-Quenched ($D=6, 10$) SUSY IKKT and the Sign Problem (19 runs, SD `0.9960–1.0021`)

Notice two sharp structural constraints in $D=6$ and $D=10$ PQ-SUSY:
1. **$D=10$ PQ flat-direction runaway at $\mu \to 0$:** Without IR mass regulation, phase-quenched $D=10$ escapes along commuting directions. We therefore measure IR-regulated $\mu \in \{0.25, 0.5, 1.0\}$ (vs $D=4$ exact $\mu=0$ and $\mu=0.5$):
2. **Severe $D=10$ complex Pfaffian sign problem for $N \ge 6$:** While $D=4$ satisfies $\det M_{4D} \ge 0$ (`|<e^{i\Gamma_4}>| = 1.0000`) and $D=10$ $N=2$ has a real positive Pfaffian (`Pf = +1`), for $N \ge 4$ the $D=10$ Parlett-Reid Pfaffian phase fluctuates strongly and collapses with matrix size:

| Tag | $D$ | $N$ | $\mu$ | SD Ratio | $\lambda_1/\lambda_D$ | $\lambda_3/\lambda_4^{\mathrm{sp}}$ | $m_2/m_0^{\mathrm{sp}}$ | $|\langle \det\text{ sign}\rangle|$ | $|\langle e^{i\Gamma_{10}}\rangle|$ ($n$) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `susy_exact_D4_N4_mu0.5` | 4 | 4 | 0.5 | `0.9972` | `11.020` | — | `0.7659 +- 0.0051` | `1.0000` | — |
| `susy_exact_D4_N6_mu0.5` | 4 | 6 | 0.5 | `0.9998` | `5.532` | — | `0.7102 +- 0.0044` | `1.0000` | — |
| `susy_exact_D4_N8_mu0.5` | 4 | 8 | 0.5 | `1.0015` | `3.842` | — | `0.6853 +- 0.0079` | `1.0000` | — |
| `susy_pq_D6_N4_mu0.5` | 6 | 4 | 0.5 | `1.0021` | `24.043` | `1.88` | `0.6829 +- 0.0044` | `0.8819` | — |
| `susy_pq_D6_N6_mu0.5` | 6 | 6 | 0.5 | `0.9998` | `9.822` | `1.59` | `0.6421 +- 0.0064` | `0.5325` | — |
| `susy_pq_D6_N8_mu0.5` | 6 | 8 | 0.5 | `1.0002` | `6.144` | `1.45` | `0.6136 +- 0.0061` | `0.1861` | — |
| `susy_pq_D10_N4_mu0.25` | 10 | 4 | 0.25 | `1.0012` | `113.122` | `1.60` | `0.6820 +- 0.0082` | `0.8538` | `0.5282 +- 0.0405` (440) |
| `susy_pq_D10_N4_mu0.5` | 10 | 4 | 0.5 | `0.9981` | `92.074` | `1.55` | `0.6601 +- 0.0059` | `0.8034` | `0.3966 +- 0.0438` (440) |
| `susy_pq_D10_N4_mu1.0` | 10 | 4 | 1.0 | `1.0020` | `58.085` | `1.45` | `0.6230 +- 0.0054` | `0.6758` | `0.4568 +- 0.0425` (440) |
| `susy_pq_D10_N6_mu0.5` | 10 | 6 | 0.5 | `1.0003` | `16.064` | `1.34` | `0.6022 +- 0.0084` | `0.1330` | `0.1004 +- 0.0744` (180) |
| `susy_pq_D10_N6_mu1.0` | 10 | 6 | 1.0 | `1.0009` | `11.359` | `1.28` | `0.5769 +- 0.0052` | `0.0676` | `0.0723 +- 0.0745` (180) |
| `susy_pq_D10_N8_mu0.5` | 10 | 8 | 0.5 | `0.9995` | `8.462` | `1.26` | `0.5747 +- 0.0143` | `0.0121` | `0.0373 +- 0.1301` (60) |
| `susy_pq_D10_N8_mu1.0` | 10 | 8 | 1.0 | `1.0016` | `6.155` | `1.21` | `0.5751 +- 0.0090` | `0.0125` | `0.0604 +- 0.1219` (68) |

Three conclusions emerge cleanly:
- Under phase-quenched dynamics ($\mu=0.5, N=8$), $m_2/m_0$ softens mildly from `0.6853 +- 0.0079` ($D=4$) to `0.6136 +- 0.0061` ($D=6$) and `0.5747 +- 0.0143` ($D=10$), yet **remains strictly gapped ($m_2/m_0 \ge 0.57$) and does not drive spontaneous $SO(10) \to SO(3)\times SO(6)$ symmetry breaking** ($\lambda_1/\lambda_D = 8.462$, $\lambda_3/\lambda_4^{\mathrm{sp}} = 1.26$).
- The complex Pfaffian average phase $|\langle e^{i\Gamma_{10}}\rangle|$ at $\mu=0.5$ falls monotonically `0.3966` ($N=4$) $\to$ `0.1004` ($N=6$) $\to$ `0.0373` ($N=8$, indistinguishable from $0$ within $\pm 0.13$ SE). Direct phase reweighting at $N=6, 8$ therefore lacks sufficient signal-to-noise to distinguish massless spin-2 emergence or $SO(3)\times SO(6)$ symmetry breaking without Lefschetz-thimble or complex-Langevin methods.

#### E. $(0+1)$D Thermal Correlator Spectral Mass Gaps ($N_t = 32, T = 0.5, g = 1, \mu = 1$, 9 runs)

Using pedestal-free $\Delta C(\tau) = C(\tau) - C(\tau + 1)$ Euclidean-time correlators in both $SO(D-1)$ and $SO(3)$ representations:

| $D$ | $N$ | $\alpha$ | $m_0^{\mathrm{sp}}$ | $m_1^{\mathrm{sp}}$ | $m_2^{\mathrm{sp}}$ | $m_2/m_0^{\mathrm{sp}}$ | $m_2/m_0^{SO(3)}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 4 | 0.0 | `4.606 +- 0.028` | `4.290 +- 0.022` | `4.403 +- 0.020` | `0.956` | `0.956` |
| 6 | 4 | 0.0 | `6.345 +- 0.025` | `5.212 +- 0.014` | `5.216 +- 0.007` | `0.822` | `0.907` |
| 10 | 4 | 0.0 | `7.974 +- 0.023` | `6.479 +- 0.010` | `6.430 +- 0.005` | `0.806` | `0.893` |
| 4 | 8 | 0.0 | `5.856 +- 0.037` | `4.998 +- 0.025` | `5.246 +- 0.014` | `0.896` | `0.896` |
| 6 | 8 | 0.0 | `7.700 +- 0.039` | `6.393 +- 0.016` | `6.415 +- 0.009` | `0.833` | `0.871` |
| 10 | 8 | 0.0 | `9.863 +- 0.047` | `7.918 +- 0.017` | `8.055 +- 0.007` | `0.817` | `0.886` |
| 4 | 4 | 1.8 | `3.669 +- 0.046` | `4.063 +- 0.018` | `4.088 +- 0.013` | `1.114` | `1.114` |
| 6 | 4 | 1.8 | `5.653 +- 0.028` | `5.089 +- 0.015` | `5.050 +- 0.007` | `0.893` | `1.070` |
| 10 | 4 | 1.8 | `7.511 +- 0.031` | `6.412 +- 0.009` | `6.381 +- 0.004` | `0.850` | `0.997` |

In bosonic $(0+1)$D matrix quantum mechanics, $m_2^{\mathrm{sp}} / m_0^{\mathrm{sp}}$ decreases modestly with dimension at $N=8$ (`0.896` $\to$ `0.833` $\to$ `0.817`), and $J=2$ lies below $J=0$ (`8.055` vs `9.863` at $D=10, N=8$), while absolute spectral gaps increase sharply with $D$ (`m_2 = 5.246 -> 6.415 -> 8.055`) and remain strictly gapped (Figure 4).

---

## 4. Formal Lean 4.36.0 Verification (`critical_ikkt_theorems.lean`)

Verified in pure Lean 4.36.0 `Init` (exit code `0`, `0 sorry`, `0 warnings`, no custom axioms) on both the repository copy and artifact copy:

| Theorem | Formal Statement Proved | Axiom Dependencies |
| --- | --- | --- |
| `moving_probe_supertrace_laws` | Exact integer supertrace moments $\mathrm{STr}(M^0..M^8)$ & cancellation-free Schwinger identity | `[propext, Classical.choice, Quot.sound]` |
| `d10_unique_supertrace_annihilation` | For $v \neq 0$, $\mathrm{STr}(M^4)=0 \wedge \mathrm{STr}(M^6)=0 \iff D=10$, leaving $\mathrm{STr}(M^8)=24 v^4$ | `[propext, Classical.choice, Quot.sound]` |
| `d10_general_flux_supertrace_annihilation` | Explicit 16-state 10D MW spinor sum annihilates $\mathrm{STr}_{10}(\Sigma^2)$ for all $(f_1..f_5) \in \mathbb{Z}^5$ + quartic formula | `[propext, Classical.choice, Quot.sound]` |
| `d10_selfdual_vs_moving_probe_quartic` | Self-dual 4D instanton cancels quartic $F^4$ whereas single moving probe leaves $48 v^4$ | `[propext, Classical.choice, Quot.sound]` |
| `gw_involution_anticomm` | For any involutions $g_L^2=g_R^2=1$ in a ring, $(g_L+g_R)(g_L-g_R) + (g_L-g_R)(g_L+g_R)=0$ | none (`0` axioms) |
| `pati_salam_3gen_index_and_sm_anomalies` | $(N_B-N_A)$ product yields $(+3,-3,0)$ + 4 SM anomalies vanish for arbitrary `ng` (`12` doublets at 3 gen) | `[propext, Classical.choice, Quot.sound]` |
| `mat4_comm_trace_zero` | Exact trace-of-commutator $\mathrm{Tr}([A,B])=0$ for all $A, B \in M_4(\mathbb{Z}[i])$ | `[propext, Classical.choice, Quot.sound]` |
| `su4_10mat_full_rank_and_hierarchy` | Concrete 10 traceless Hermitian matrices in $\mathfrak{su}(4)$ with $G=\mathrm{diag}(4,2,\dots,2)$ and scaled $SO(3)\times SO(6)$ hierarchy | `[propext, Classical.choice, Quot.sound]` |
| `so9_quadrupole_sos_and_so3_so6_bound` | Exact 9D spatial quadrupole SOS identity & $9\mathrm{Tr}_9(h_9^2) \ge 18(\lambda_3 - \lambda_4)^2$ | `[propext, Classical.choice, Quot.sound]` |
| `sd_ward_scaling_d4_d6_d10` | Bosonic $D(N^2-1)$ and SUSY $(2D-2)(N^2-1)$ Ward scaling weights at $D=4,6,10$ | `[propext, Classical.choice, Quot.sound]` |

---

## 5. Verification, Code Hygiene, and Deliverables

All checks passed after the final code edit:
- `python3 exploratory/toe_bridges/bridgeD_critical_ikkt/critical_ikkt_susy_branes.py`: exit `0`
- `python3 exploratory/toe_bridges/bridgeD_critical_ikkt/modal_critical_ikkt_sweep.py --local-smoke`: exit `0` (all autograd FD, Parlett-Reid Pfaffian, 0D $g=0$, 0D SD Ward, and 1D $g=0$ controls passed)
- `pytest -v exploratory/toe_bridges/bridgeD_critical_ikkt/test_bridgeD_critical_ikkt.py`: `5 passed in 16.61s`
- `/Users/ricfulop/.elan/bin/lean critical_ikkt_theorems.lean` (both repo & artifact copies): exit `0`, `0 sorry`, `0 warnings`
- `python3 exploratory/toe_bridges/bridgeD_critical_ikkt/generate_figures.py` + `/opt/homebrew/bin/pdffonts`: all 4 PDFs embed strictly `ArialMT` and `Arial-BoldMT` (CID TrueType, `yes yes yes`); all 4 300-dpi PNGs inspected via `read_file` with zero overlaps or clipping
- Text scan for banned tokens & AST unused-import check: `0` hits, `0` unused imports

### Key Deliverables
- `exploratory/toe_bridges/bridgeD_critical_ikkt/critical_ikkt_susy_branes.py`
- `exploratory/toe_bridges/bridgeD_critical_ikkt/modal_critical_ikkt_sweep.py`
- `exploratory/toe_bridges/bridgeD_critical_ikkt/critical_ikkt_theorems.lean` (and artifact copy)
- `exploratory/toe_bridges/bridgeD_critical_ikkt/generate_figures.py`
- `exploratory/toe_bridges/bridgeD_critical_ikkt/test_bridgeD_critical_ikkt.py`
- `exploratory/toe_bridges/bridgeD_critical_ikkt/figures/fig{1..4}_*.{png,pdf,svg}` (synced to artifact `figures/`)
- `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01/results_part{1_susy_and_branes,2_modal_validation,2_modal_production}.json`
- `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01/decisions.tsv`
- `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeD-critical-ikkt-2026-12-01/report.md` (and repo copy)
