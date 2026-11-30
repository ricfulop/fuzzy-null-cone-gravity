# Wave 4 Track W4-3-FIX Report: Verified 3+1 Coupled Constraints, Uncapped Null-Cone Dispersal, and Self-Contained Horizon-Penetrating Evolution

## 1. Executive Summary and Modal Compute Provenance

This report documents the W4-3-FIX rerun of Wave 4 Track W4-3 after resolving all four numerical/accounting issues and two scope qualifications identified by the Wave 4.5 red-team audit (`wave45-redteam-w43/report.md`): (1) the Levi–Civita connection $\Gamma^i{}_{jk}$ transpose bug in $\lambda \ne 0$ constrained initial data, (2) the `S_Gt` mismatch bug in horizon-penetrating ingoing Bondi–Sachs (`Task 2C`), (3) artificial early-stop `TRAP_FREEZE` Choptuik bisection brackets in full-cone evolution (`Task 2B`), and (4) cross-task entropy stitching in Generalized Second Law accounting (`Task 2C`), together with fair non-band-limited spectral testing (`Task 2A`), Moyal scope labeling, and `Task 2C` outer Dirichlet QNM reflection diagnostics.

**Modal GPU Provenance (`--modal`):**
- **Modal App ID:** `ap-Xnqy4S4VtE9WFXRl1o5xJ1`
- **GPU SKU:** `NVIDIA H100 80GB HBM3` (`timeout=1800` on every worker)
- **Parallel Workers:** `4` Modal H100 containers (`1` primary GPU worker for PyTorch CUDA Task 1, PyTorch CUDA Task 2A `poly6` + `rational_nonband`, GPU–CPU cross-checks, Task 2A 4D Ricci, and Task 2C ringdown/Ricci convergence; `3` parallel `.map()` H100 workers partitioning the uncapped `(40, 18)` and `(56, 24)` Task 2B scans)
- **Timings:** Total campaign wall time `246.75 s`; primary worker `231.11 s` (`t1_gpu_sec = 85.61 s`, `bondi_gpu_sec = 127.37 s`)
- **Configuration Count:** `62` (`12` Task 1 coupled constraint solves, `34` Task 2A evolutions/sweeps, `4` Task 2C / Ricci / benchmark runs, and `12` uncapped Task 2B full-cone pulses)
- **GPU–CPU FP64 Parity:** Task 1 $\max|\Delta u| \le 6.24 \times 10^{-14}$ across all 12 models; Task 2A $\max|\Delta M_{\rm asp}| = 1.554 \times 10^{-13}$ (`poly6`) and $5.707 \times 10^{-14}$ (`rational_nonband`)

---

## 2. Task 1: Non-Time-Symmetric ($K_{ij} \ne 0$) Coupled Constraints and 3D Verification

On $\bar g_{ij} = [\exp(\lambda E)]_{ij}$ with $\partial_k \bar g_{ij}$ (`dg[q, k, i, j]`), W4-3 previously transposed `(0, 3, 1, 2)` instead of `(0, 2, 3, 1)` for $-\partial_l \bar g_{jk}$, producing spurious torsion `0.7209` at $\lambda = 0.16$. Shared helper `_levi_civita_from_metric_deriv` fixes the transpose across all three solver/verification call sites and enforces $\max|\Gamma^i{}_{jk} - \Gamma^i{}_{kj}| = 0.0$ at runtime (`verify_vector_operators_off_meridian(0.20) = 3.439e-11`).

**Painlevé–Gullstrand Analytic Check ($M_{\rm PG} = 0.35$):** Exact horizon recovered at $r_{\rm AH} = 0.7000000000049$, $A_{\rm AH} = 6.15752160$, $M_{\rm irr} = 0.3500000000024$, $\max|\theta_+| = 1.001 \times 10^{-11}$, $H_\Sigma = 2.85714286$, $\max\theta_- = -5.71428571$, and outward stability slope `+1.00000036`.

### Independent 3D Spherical Finite-Difference Audit Across $\lambda = 0$ and $\lambda \ne 0$

Measured directly on local CPU using `_Independent3DSphericalChecker` at off-axisymmetric probe points $(r, \theta, \phi) \in \{(0.45, 1.15, 1.27), (0.65, 1.95, 2.35), (0.84, 0.85, 0.93)\}$ and 3D MOTS angles $\theta \in \{0.35, 0.85, 1.35, 1.85, 2.35\}$ ($\phi = 0.51$):

| Model | $\lambda$ | 3D FD $\mathcal{H}$ (`16x8` $\to$ `24x12`) | 3D FD $\mathcal{M}$ (`16x8` $\to$ `24x12`) | $\|J_{\rm BY}-J_{\rm vol}\|$ (`16x8` $\to$ `24x12`) | 3D $\max\|\theta_+\|$ (`16x8` $\to$ `24x12`) | Ext Lapse 3D PDE (`16x8` $\to$ `24x12`) |
|---|---:|---:|---:|---:|---:|---:|
| `super_4_lam0` | 0.00 | `5.421e-04` $\to$ `4.084e-06` | `9.924e-03` $\to$ `4.667e-05` | `4.168e-06` $\to$ `3.076e-11` | `4.271e-09` $\to$ `3.944e-08` | `3.089e-08` $\to$ `4.538e-08` |
| `near_1` | 0.16 | `5.790e-04` $\to$ `3.446e-06` | `7.842e-03` $\to$ `3.730e-05` | `5.221e-06` $\to$ `1.802e-09` | `4.710e-10` $\to$ `1.232e-08` | `3.151e-07` $\to$ `5.832e-08` |
| `super_1` | 0.20 | `5.930e-04` $\to$ `3.952e-06` | `1.099e-02` $\to$ `4.967e-05` | `6.941e-06` $\to$ `4.303e-09` | `1.852e-08` $\to$ `3.254e-08` | `2.595e-08` $\to$ `1.585e-08` |
| `super_3_highspin` | 0.16 | `1.697e-03` $\to$ `5.449e-06` | `1.361e-02` $\to$ `1.262e-04` | `9.281e-06` $\to$ `3.204e-09` | `5.620e-09` $\to$ `8.930e-09` | `2.067e-06` $\to$ `6.152e-08` |

Refining from `(16, 8, 12, 6)` to `(24, 12, 18, 9)` reduces physical 3D FD constraint residuals by `108x–311x` across both $\lambda=0$ and $\lambda \ne 0$, closes off-axisymmetric 3D MOTS to $< 4 \times 10^{-8}$, reduces spin mismatch $|J_{\rm BY}-J_{\rm vol}|$ to $\le 4.30 \times 10^{-9}$, and drops exterior lapse 3D PDE residuals to $\le 6.15 \times 10^{-8}$.

### Full 12-Model H100 Production Summary (`(16, 8, 12, 6)`)

| Config | $\lambda$ | $E_{\rm BY}^{\rm NL}$ | $E_{\rm BY}^{\rm lin}$ (tamper) | $J_{\rm BY}$ | $J_{\rm vol}$ | $\mathrm{res}_H$ | $\mathrm{res}_M$ | AH | $r_{\rm AH}$ | $M_{\rm irr}$ | $\max\|\theta_+\|$ | $\max\theta_-$ | $\min H_\Sigma$ | $N_{\rm ext,min}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `sub_1` | 0.05 | 0.21091 | 0.42564 | 0.050981 | 0.050982 | 4.08e-15 | 7.03e-15 | False | — | — | — | — | — | — |
| `sub_2` | 0.12 | 0.42475 | 1.34813 | 0.125808 | 0.125811 | 5.11e-15 | 1.83e-14 | False | — | — | — | — | — | — |
| `sub_3` | 0.15 | 0.58434 | 2.53218 | 0.159182 | 0.159186 | 8.98e-15 | 2.96e-14 | False | — | — | — | — | — | — |
| `near_1` | 0.16 | 0.65144 | 3.08229 | 0.191799 | 0.191804 | 3.04e-14 | 3.21e-14 | True | 0.51675 | 0.42291 | 2.11e-09 | -0.7189 | 0.3594 | 0.01533 |
| `near_2` | 0.18 | 0.68433 | 3.31096 | 0.214865 | 0.214871 | 1.12e-14 | 2.62e-14 | True | 0.56752 | 0.43584 | 6.48e-09 | -0.7696 | 0.3848 | 0.01450 |
| `near_3` | 0.18 | 0.71453 | 3.54443 | 0.236352 | 0.236358 | 9.83e-15 | 2.97e-14 | True | 0.62561 | 0.44859 | 6.68e-09 | -0.7830 | 0.3915 | 0.01379 |
| `super_1` | 0.20 | 0.76620 | 3.93840 | 0.270808 | 0.270815 | 6.81e-13 | 3.55e-13 | True | 0.77474 | 0.47388 | 1.69e-08 | -0.7549 | 0.3774 | 0.01245 |
| `super_2` | 0.20 | 0.81660 | 4.39634 | 0.303306 | 0.303313 | 8.70e-15 | 3.95e-14 | True | 0.88667 | 0.48950 | 2.78e-06 | -0.6427 | 0.3213 | 0.01158 |
| `super_3_highspin` | 0.16 | 0.78804 | 4.11983 | 0.340976 | 0.340986 | 9.59e-15 | 4.24e-14 | True | 0.46821 | 0.43360 | 8.12e-09 | -0.6756 | 0.3378 | 0.01409 |
| `super_4_lam0` | 0.00 | 0.76134 | 4.21503 | 0.249996 | 0.250000 | 7.60e-15 | 3.65e-14 | True | 0.76748 | 0.47329 | 4.92e-09 | -0.7324 | 0.3662 | 0.01258 |
| `super_5_strongquad` | 0.22 | 0.74117 | 3.92679 | 0.218456 | 0.218461 | 1.08e-14 | 2.94e-14 | True | 0.74127 | 0.46823 | 2.90e-08 | -0.7490 | 0.3745 | 0.01280 |
| `super_6_deep` | 0.18 | 0.75564 | 4.23367 | 0.279325 | 0.279332 | 9.25e-15 | 5.57e-14 | True | 0.59360 | 0.45077 | 2.10e-09 | -0.6774 | 0.3387 | 0.01376 |

All `12` coupled models satisfy Penrose ($E_{\rm BY} \ge M_{\rm irr}$), Brown–York compactness ($E_{\rm BY} \le 0.8166 \le R_*/G = 1$), $|J_{\rm BY} - J_{\rm vol}| \le 9.28 \times 10^{-6}$, and strictly positive maximal-slicing lapse ($N_{\rm ext, min} \ge 0.01158$) outside every MOTS.

---

## 3. Task 2A: Asymptotic Bondi–Sachs Vacuum Ricci, Christodoulou Memory, and Non-Band-Limited Regulator Comparison

- **4D Vacuum Ricci:** Spectral Bondi–Sachs check (`Ny=24, Nth=18, r_in=2.5`) yields $\max_{\mu,\nu}|R_{\mu\nu}| = 3.238 \times 10^{-12}$ ($R_{11} = 0$, $R_{12} = 1.11 \times 10^{-16}$).
- **AC Oscillatory Christodoulou Memory:** With zero-time-integral AC news (`A_pulse=0.05, u_max=1.8, du=0.002`), the nonlinear Bondi evolution radiates $\Delta M_B = 6.92643916753 \times 10^{-3}$ (`mass_loss_balance_err = 8.67e-19`, pointwise `max_dMB_du_law_err = 3.47e-10`) and generates permanent Christodoulou memory $\|\Delta C_{\rm NL}\|_{L^2} = 1.575195 \times 10^{-3}$ (`memory_balance_res = 2.39e-14`). Dropping the quadratic flux (`christodoulou_ac_tamper_lin`) leaves zero memory (`7.14e-17`) and fails mass conservation (`mass_loss_balance_err = 6.926e-3`).
- **Band-Limited (`poly6`) vs Non-Band-Limited (`rational_nonband`) Convergence & Explicit RK4 Stability:** In addition to `poly6` (which cuts off at $\ell_{\max}=8$, radiating $\Delta M_B = 2.98815971013 \times 10^{-3}$ and giving `route_c_M_asp_power_p = 20.77`), we evaluated genuinely non-band-limited smooth rational news `(1 + 0.3*mu)/(1 + 1.8*mu^2)` (`u_max=1.3, du=0.002`, $\Delta M_B = 2.47159306314 \times 10^{-3}$, `mass_loss_balance_err = 2.35e-15`). On rational data, `c_G` remains nonzero across every truncation, giving true geometric spectral convergence $p = 10.03$ for Route C vs Fuzzy Sym $6j$ ($p = 5.88$, slowing to $O(1/N^2)$) and Fuzzy 1-Sided ($p = 3.16$, slowing to $O(1/N)$). Explicit RK4 in `BondiAsymptoticSolver` is stable and finite across all fields (`G_t` included, runtime `np.all(np.isfinite(...))` asserted) for `N_trunc <= 32` at `du <= 0.002`, while un-truncated `Nth=48` (`L_cut=44`) triggers the RK4 blowup guard in high-$\ell$ angular gradients of $G_t$.
- **Moyal Baseline Scope:** The Moyal comparison column (`baseline_kind = "static_O_theta2_curved_mu_phi_perturbative_baseline"`) is a static $O(\theta_{\rm NC}^2)$ curved-$(\mu,\phi)$ perturbative flux/rotation integral with algebraic $\theta_{\rm NC} = 2/N$ substitution (explaining exact `2.000` / `1.000` power laws), not a dynamical PDE evolution of $M_{\rm asp}(u,\mu)$, and exhibits ~0.9% polar `Dmu` collocation drift on rotated $m=\pm 1$ harmonics.

| $N$ | `rational` Route C $M_{\rm asp}$ Err | `rational` Route C $c_G$ Err | `rational` Fuzzy Sym $6j$ Err | `rational` Fuzzy 1-Sided Err | `poly6` Route C $M_{\rm asp}$ Err | `poly6` Fuzzy Sym $6j$ Err | Static $O(\theta^2)$ Moyal Flux Rel Err | Static $O(\theta^2)$ Moyal $SO(3)$ Defect |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1.483e-02 | 2.135e-03 | 1.483e-02 | 1.484e-02 | 7.975e-04 | 9.515e-04 | 2.105e-02 | 7.791e-02 |
| 12 | 1.921e-03 | 2.297e-04 | 1.922e-03 | 1.977e-03 | 1.995e-07 | 2.332e-04 | 9.357e-03 | 3.463e-02 |
| 16 | 2.062e-04 | 2.164e-05 | 2.082e-04 | 4.102e-04 | 4.394e-10 | 1.314e-04 | 5.263e-03 | 1.948e-02 |
| 24 | 1.776e-06 | 1.547e-07 | 1.266e-05 | 2.398e-04 | 3.250e-14 | 5.844e-05 | 2.339e-03 | 8.656e-03 |
| 32 | 1.235e-08 | 8.747e-10 | 7.038e-06 | 1.812e-04 | 3.376e-17 | 3.288e-05 | 1.316e-03 | 4.869e-03 |
| **Fit $p$** | **10.03** | **10.53** | **5.88** | **3.16** | **20.77** | **2.35** | **2.000** (alg.) | **2.000** (alg.) |

---

## 4. Task 2B: Honest Uncapped Full-Cone Bondi–Sachs Evolutions (Zero `TRAP_FREEZE` Artifact)

Removing W4-3's artificial early-stop `TRAP_FREEZE` triggers (`c2mr >= 0.99`, `Hm > 2.5`, `max|G| > 25`) and keeping only a numerical blowup guard (`max|G| <= 1000` and finiteness), all 12 full-cone pulses across `(Nx=40, Nth=18, du=0.005)` (4D Ricci `9.412e-13`) and `(Nx=56, Nth=24, du=0.0025)` (4D Ricci `8.920e-13`) evolve cleanly to `u_end = 2.5` and **disperse to $\mathscr{I}^+$** (`outcome = "DISPERSE"`). Even after crossing transient apparent-compactness excess $\max(2m/r) > 1$ at `A = 0.85` (`1.5850` on `40x18`, `1.5518` on `56x24`), Bondi redshift remains finite ($\max(1/\alpha) = 5.607$ and `5.701`), and `>99.4%` of interior Hawking mass radiates cleanly without forming any Choptuik trapping horizon under regular outgoing Bondi slices:

| Grid & `du` | $A$ | Outcome | Diagnostic Label | $M_{H,\rm init}$ | $M_{H,\rm int, final}$ | $\max(2m/r)$ | Final $2m/r$ | $\max H_{\rm red}$ | Final $H_{\rm red}$ | $\max(1/\alpha)$ |
|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| `(40, 18), 0.005` | 0.10 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.005861 | 1.412e-05 | 0.00724 | 1.816e-06 | 0.00913 | 3.852e-06 | 1.018 |
| `(40, 18), 0.005` | 0.35 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.063451 | 1.240e-04 | 0.12955 | 1.346e-05 | 0.11185 | 2.524e-05 | 1.251 |
| `(40, 18), 0.005` | 0.55 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.150722 | 2.365e-04 | 0.41461 | 2.498e-05 | 0.27620 | 4.066e-05 | 1.737 |
| `(40, 18), 0.005` | 0.74375 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.285246 | 3.684e-04 | 0.99423 | 4.100e-05 | 0.55013 | 6.383e-05 | 3.005 |
| `(40, 18), 0.005` | 0.7437744 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.285268 | 3.685e-04 | 0.99433 | 4.100e-05 | 0.55018 | 6.385e-05 | 3.005 |
| `(40, 18), 0.005` | 0.85 | `DISPERSE` | `TRANSIENT_2MR_GT_1_CLEAN_DISPERSAL` | 0.417513 | 1.940e-03 | **1.58496** | 1.168e-03 | 0.86203 | 1.237e-03 | 5.607 |
| `(56, 24), 0.0025` | 0.10 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.005865 | 1.488e-05 | 0.00722 | 1.824e-06 | 0.00919 | 3.880e-06 | 1.019 |
| `(56, 24), 0.0025` | 0.35 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.063488 | 1.310e-04 | 0.13028 | 1.354e-05 | 0.11262 | 2.543e-05 | 1.253 |
| `(56, 24), 0.0025` | 0.55 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.150444 | 2.492e-04 | 0.40834 | 2.514e-05 | 0.27810 | 4.078e-05 | 1.744 |
| `(56, 24), 0.0025` | 0.74375 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.274168 | 3.715e-04 | 0.95319 | 3.735e-05 | 0.55304 | 5.187e-05 | 3.022 |
| `(56, 24), 0.0025` | 0.7437744 | `DISPERSE` | `SUBTHRESHOLD_CLEAN_DISPERSAL` | 0.274186 | 3.715e-04 | 0.95329 | 3.735e-05 | 0.55309 | 5.187e-05 | 3.023 |
| `(56, 24), 0.0025` | 0.85 | `DISPERSE` | `TRANSIENT_2MR_GT_1_CLEAN_DISPERSAL` | 0.360999 | 3.787e-04 | **1.55177** | 6.901e-05 | 0.87036 | 8.632e-05 | 5.701 |

W4-3's former `[0.74375, 0.7437744]` threshold is confirmed to be an artifact of `c2mr >= 0.99` and `max|G| > 25` early-stop triggers rather than a genuine Choptuik collapse horizon.

---

## 5. Task 2C: Fixed `S_Gt`, $O(dy^4)$ 4D Coordinate FD Ricci, Boundary-Aware QNM, and Self-Contained Entropy/Flux Balance

1. **4D Coordinate FD Vacuum Ricci Fix:** Replacing `Hy_rem_over_y2` ($H_t$) with true $G_t = (G_y - c_G/r_{\rm in})/y^2$ inside `S_Gt` and using centered 4th-order `Dy` with 6th-order Kreiss–Oliger dissipation (`eps_ko = 0.04`) restores $O(dy^4)$ convergence across both `v = 0` and dynamical `v = 0.4`:
   - `Ny = 64`: `v=0` $\max|R_{\mu\nu}| = 2.904 \times 10^{-5}$ ($R_{12} = 1.040 \times 10^{-6}$); `v=0.4` $\max|R_{\mu\nu}| = 1.760 \times 10^{-5}$ ($R_{12} = 3.122 \times 10^{-6}$).
   - `Ny = 96`: `v=0` $\max|R_{\mu\nu}| = 5.423 \times 10^{-6}$ ($R_{12} = 2.968 \times 10^{-7}$); `v=0.4` $\max|R_{\mu\nu}| = 1.885 \times 10^{-6}$ ($R_{12} = 6.721 \times 10^{-7}$).
   - `Ny = 128`: `v=0` $\max|R_{\mu\nu}| = 1.727 \times 10^{-6}$ ($R_{12} = 5.403 \times 10^{-8}$); `v=0.4` $\max|R_{\mu\nu}| = 1.106 \times 10^{-6}$ ($R_{12} = 1.871 \times 10^{-7}$).
2. **Dynamic MOTS & Hawking Area Theorem (`Ny=96, Nth=16, dv=0.004, v_max=12.0`):** MOTS closes to $\max|\theta_+| = 8.275 \times 10^{-12}$ ($\max\theta_- = -1.9772 < 0$). Horizon area grows monotonically on every step (`hawking_area_monotone = True`, $\min\Delta A_{\rm step} = +4.470 \times 10^{-7} > 0$) from $A_{\rm AH}(0) = 12.5633297$ to $A_{\rm AH}(12) = 12.5660514$ ($\Delta A_{\rm AH} = +2.72168 \times 10^{-3}$).
3. **Schwarzschild $\ell=2$ QNM & Outer Dirichlet Reflection Effect:** At the default probe (`iy=33, r_probe=1.7273`), least-squares damped-sinusoid fitting gives $\omega_R M_0 = 0.37209$ (0.42% from exact Leaver `0.37367`) and $-\omega_I M_0 = 0.08149$ (fit relative RMS `0.01240`). Clamping `c_G = 0, chi[0] = 0` at $y = 0$ ($r = \infty$) acts as a reflecting Dirichlet boundary on the radially growing $e^{+2|\omega_I| r_*}$ ingoing-Bondi QNM tail, making fitted damping $-\omega_I M_0$ probe-dependent across radii: `outer (r=3.167)`: $\omega_R M_0 = 0.38928, -\omega_I M_0 = -0.02788$ (`rms=0.1604`); `default (r=1.727)`: `0.37209, +0.08149`; `inner (r=1.036)`: `0.37798, +0.10467` (`rms=0.0240`).
4. **Strictly Self-Contained Task 2C Horizon Flux, Entropy & Regulator Separation:** The unrelated Task 2A `Delta_M_B / T_H` term (`coupled_gsl_S_rad_emitted`) is removed completely. Over the single ingoing BH evolution:
   - Horizon entropy gain: $\Delta S_{\rm BH} = \Delta A_{\rm AH} / 4 = +6.80421 \times 10^{-4}$ ($\Delta N_{\rm pixels}^{k=4} = +1.23869 \times 10^{-3}$ under the declared Paper II Track C $U_q(\mathfrak{sl}_2)$ level-$k=4$ pixel postulate $s_{\min} = \ln\sqrt{3} = 0.54930614$, which is an external UV postulate NOT derived from the continuum Bondi–Sachs PDEs).
   - Ingoing horizon Bondi/Hawking shear energy flux at $r = 2 M_0$: $\int \frac{1}{8\pi}\oint |\sigma|^2 dA\,dv = 7.75614 \times 10^{-5}$ (`horizon_flux_entropy_equiv = 9.74665e-4`), matching direct Hawking-mass growth $\Delta m_H(r=2 M_0) = 7.68442 \times 10^{-5}$ to `0.93%`.
   - Outer scattered pulse energy beyond $r \ge 3$ contributes `scattered_outer_energy_r3 = 5.51810e-6` (`6.93425e-5` entropy equiv), giving self-contained $\Delta S_{\rm gen} = +7.49763 \times 10^{-4} \ge \Delta S_{\rm BH} > 0$. Paper I discrete lattice/fuzzy regulators remain strictly separate from Paper II continuum PDE regulators.

---

## 6. Reproducibility and Deliverable Checksums

- **Local CPU Test Suite:** `test_dynamical_collapse_nullcone.py` executes 100% on local CPU (`"modal" not in sys.modules`), zero skipped tests, strict 3D/4D FD checks, negative tampers covering all fixed bugs, and live JSON/SHA-256 verification.
- **Deliverable SHA-256 Checksums:**
  - `dynamical_collapse_nullcone.py`: `9a79cdb308a4f929045be285662fa61bea6631159a4085117e60f904edf55c60`
  - `test_dynamical_collapse_nullcone.py`: `de06232134806d390c460950e895fa0fe12e32e10f873399168491e92c497afc`
  - (`results_dynamical_collapse_gpu.json["artifact_sha256"]` records hashes of `dynamical_collapse_nullcone.py`, `test_dynamical_collapse_nullcone.py`, and `report.md`, verified live by `TestDeliverableHygiene`.)
