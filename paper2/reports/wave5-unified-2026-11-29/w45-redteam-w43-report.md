# Wave 4.5 Independent Red-Team Audit of Track W4-3

**Target:** `wave4-dynamical-collapse-gpu` (`dynamical_collapse_nullcone.py`, `test_dynamical_collapse_nullcone.py`, `results_dynamical_collapse_gpu.json`, `report.md`)  
**Audit Scripts & Outputs:** `redteam_w43.py`, `test_redteam_w43.py`, `results_redteam_w43.json`  
**Execution Provenance:** `local_cpu_only_zero_modal` (`modal_calls = 0`, `OMP_NUM_THREADS=1`, Python 3.13.3, wall time `186.86 s`). Target W4-3 files were read-only and unmodified.

---

## 1. Executive Scorecard

| Audit Pillar | Audited Item | Verdict | Primary Quantitative Finding |
|---|---|---|---|
| **Audit 1** | 4D Codazzi sign & Painlevé–Gullstrand benchmark | **CONFIRMED** | $G_{01} = +0.273544568$ vs $-(\bar D_j K^j{}_1 - \bar D_1 K) = +0.273544564$ (`4.10e-9`); PG $r_{\rm AH}=0.70$, $\theta_+=-4.44\times 10^{-16}$, $\theta_-=-5.71428571$, slope `1.000000000033`. |
| **Audit 1** | $\lambda = 0$ coupled constraints & off-axisymmetric 3D MOTS (`super_4_lam0`) | **CONFIRMED** | Independent 3D spherical FD residuals refine `5.42e-4 -> 4.08e-6` ($\mathcal{H}$) and `9.92e-3 -> 4.67e-5` ($\mathcal{M}$); 3D $\max|\theta_+|=4.27\times 10^{-9}$, $\theta_- < -0.735$, $H_\Sigma \ge 0.368$. |
| **Audit 1** | $\lambda \ne 0$ 3D strong-form constraints & $J_{\rm BY}$ vs $J_{\rm vol}$ (`near_1`, `super_1`, `super_3_highspin`) | **REAL_ISSUE** | W4-3 lines 293, 358, 552 use a wrong transpose in $\Gamma^i_{jk}$, creating torsion `0.7209` ($\lambda=0.16$), stalling 3D FD residuals at `0.092–0.217` ($\mathcal{H}$) and `0.255–0.381` ($\mathcal{M}$), and inducing `~0.0020–0.0037` $J_{\rm BY}-J_{\rm vol}$ gaps. |
| **Audit 1** | Exterior maximal-slicing lapse positivity (`N > 0`) | **CONFIRMED** | Dense exterior grid ($s \in [0.005, 1]$, including $\theta = 0, \pi, 10^{-4}$) stays strictly $> 0$ (`N_min >= 0.00561`); independent 3D FD lapse PDE residual `4.52e-8` at $\lambda=0$ (`0.014–0.044` for $\lambda \ne 0$ due to $\Gamma$ bug). |
| **Audit 2** | Task 2A 4D vacuum Ricci, `du` convergence & Christodoulou memory | **CONFIRMED** | Independent 4D coordinate FD Ricci gives $\max|R_{\mu\nu}| \le 1.15\times 10^{-8}$ (`R_11 <= 1.10e-10`, `R_12 <= 4.75e-12`); `du` halving (`0.002 -> 0.001`) cuts pointwise mass-loss error `16x` (`3.47e-10 -> 2.17e-11`), $\Delta M_B$ & memory converged to $> 10$ digits. |
| **Audit 2** | Route C vs Fuzzy-$S^2_N$ vs Moyal $\star_\theta$ fairness & band-limiting | **SCOPE_QUALIFICATION** | W4-3 `poly6` cuts off at $\ell_{\max}=8$, inflating Route C to $p=20.77$; non-band-limited rational data reduces Route C to $p=10.03$ (`c_G` nonzero `2.14e-3 -> 8.75e-10`) vs Fuzzy Sym $6j$ ($p=5.88$, $O(1/N^2)$ tail) and Fuzzy 1-sided ($p=3.16$). Moyal is a static $O(\theta^2)$ curved-$(\mu,\phi)$ integral with ~0.9% `Dmu` pole-collocation drift. |
| **Audit 3** | Task 2B full-cone 4D vacuum Ricci | **CONFIRMED** | Independent 4D coordinate FD Ricci check at `(Nx=36, Nth=16, A=0.10)` yields $\max|R_{\mu\nu}| = 4.41\times 10^{-9}$. |
| **Audit 3** | Task 2B bracket `[0.74375, 0.7437744]` & `TRAP_FREEZE` outcome | **REAL_ISSUE** | Transition is an early-stop artifact (`c2mr >= 0.99` checked every 10 steps or `max|G| > 25`). Uncapped `(40, 18)` at `A=0.7437744` and `0.76` disperses smoothly (`max_H=0.584`); `(56, 24)` W4-3 shifts bracket to `[0.7186, 0.7188]` at `max_2mr=0.855` via `max|G|>25`, while uncapped `(56, 24)` disperses up to `A=0.85` (`max_2mr=1.552`, `max_H=0.870`). |
| **Audit 4** | Task 2C 4D vacuum Ricci (`S_Gt` bug in `BondiIngoingBHSolver`) | **REAL_ISSUE** | W4-3 omitted a 4D Ricci test on Task 2C. Lines 1714–1716 pass `Hy_rem_over_y2` ($H_t$) instead of $G_t$ into `S_Gt`, causing a non-converging $R_{12} \approx 5.9\times 10^{-5}\text{–}7.6\times 10^{-5}$ error floor across `Ny=64..128`; fixing `S_Gt` + centered `Dy` restores $O(dy^4)$ convergence (`2.60e-5 -> 1.66e-6`, `R_12 = 5.40e-8`). |
| **Audit 4** | Task 2C dynamic MOTS & monotone Hawking area growth | **CONFIRMED** | $\Delta A_{\rm AH}$ converges under `(64,12,0.005) -> (96,16,0.004) -> (128,18,0.002)`: `0.002910 -> 0.002847 -> 0.002804` with `hawking_area_monotone = True` (`min_Delta_A_step > 0`) on every run. |
| **Audit 4** | Task 2C Schwarzschild $\ell=2$ QNM damping (`-0.08136` vs `-0.08896`) | **SCOPE_QUALIFICATION** | The ~8.5% damping offset is a coordinate boundary effect, not under-resolution (`Ny=96 -> 128` shifts `0.08136 -> 0.08090`). Clamping `c_G=0, chi[0]=0` at $y=0$ ($r=\infty$) reflects the $e^{+2|\omega_I|r_*}$ QNM tail, making fitted $-\omega_I M_0$ vary from `-0.0197` ($r=3.17$) to `+0.1045` ($r=1.04$). |
| **Audit 4** | Coupled GSL accounting & regulator separation | **REAL_ISSUE** | `coupled_gsl_S_rad_emitted = 0.08704020` is stitched directly (to `0.0` machine diff, line 2757) from Task 2A's unrelated `ac_christodoulou_nl["Delta_M_B"] / T_H`, not computed from Task 2C's ingoing BH evolution. Track C $k=4$ pixel $s_{\min} = \ln\sqrt{3}$ (`0.54930614`) is confirmed as a declared postulate, kept separate from continuum PDE regulators. |
| **Audit 4** | Modal H100 JSON spot-checks, SHA-256 & naming hygiene | **CONFIRMED** | CPU spot-checks match H100 Modal JSON to `6.9e-14..2.55e-10` (Task 1), `5.7e-15..3.2e-14` (Task 2A), `7.1e-15..4.3e-12` (Task 2C); all W4-3 hashes valid; zero forbidden tokens. |

---

## 2. Audit 1 — Coupled $K_{ij} \ne 0$ Constraint Solver, MOTS, Penrose/Kerr & Exterior Lapse

### 2.1 Codazzi Sign & Painlevé–Gullstrand Analytic Benchmark (**CONFIRMED**)
Evaluating a 4D spacetime metric $ds^2 = -(N^2 - K_r^2) dt^2 + 2 N_r dr dt + \gamma_{ij} dx^i dx^j$ reconstructed from `super_4_lam0` via independent 4D finite differences confirms W4-3's momentum-constraint and MOTS signs:
$$G_{01}^{(4\mathrm{D})} = +0.2735445678, \qquad -(\bar D_j K^j{}_1 - \bar D_1 K) = +0.2735445637 \quad (\text{mismatch } 4.10 \times 10^{-9}).$$
Recomputing Painlevé–Gullstrand data ($M_{\rm PG} = 0.35$) independently confirms exact trapped-surface geometry: $r_{\rm AH} = 0.70$, $A_{\rm AH} = 6.15752160$, $M_{\rm irr} = 0.35$, $H_\Sigma = 2.85714286$, $\theta_+ = -4.44 \times 10^{-16}$, $\theta_- = -5.71428571$, and area-weighted stability slope $+1.000000000033$.

### 2.2 Independent 3D Spherical FD Constraints, Torsion Bug & Refinement (**CONFIRMED** for $\lambda=0$; **REAL_ISSUE** for $\lambda \ne 0$)
We built `Independent3DSphericalAuditor` using raw complex-step + 4th-order 3D spherical finite differences in $(r, \theta, \phi)$ completely outside W4-3's collocation matrices, evaluating at off-axisymmetric points $(r,\theta,\phi) \in \{(0.28, 0.82, 0.41), (0.45, 1.35, 1.12), (0.68, 2.18, 2.05)\}$.

For $\lambda = 0$ (`super_4_lam0`), 3D FD residuals converge rapidly from `(16, 8)` to `(24, 12)`, off-axisymmetric 3D MOTS closes to $4.27 \times 10^{-9}$, and $J_{\rm BY}$ matches the 3D volume Komar/Killing integral $J_{\rm vol}$ to $4.17 \times 10^{-6}$ (and $3.1 \times 10^{-11}$ at `(24, 12)`).

For all $\lambda \ne 0$ runs (`near_1`, `super_1`, `super_3_highspin`), independent 3D FD exposes a **code defect in W4-3 lines 293, 358, and 552** of `dynamical_collapse_nullcone.py`. On `dg[q, k, i, j] = \partial_k \bar g_{ij}`, index symmetry in $\Gamma^i{}_{jk} = \frac{1}{2} \bar g^{il}(\partial_j \bar g_{kl} + \partial_k \bar g_{jl} - \partial_l \bar g_{jk})$ requires `np.transpose(dg, (0, 2, 3, 1))` for $-\partial_l \bar g_{jk}$. W4-3 instead uses `(0, 3, 1, 2)` (`-\partial_k \bar g_{lj}`), introducing spurious torsion $\max|\Gamma^i{}_{jk} - \Gamma^i{}_{kj}| = 0.7209$ at $\lambda = 0.16$ and corrupting $\bar D_j(\bar{\mathbb{L}}W)^{ij}$ and $E_{\rm BY}$ (note W4-3's own line 358 cross-check contained the identical transpose bug `(2, 0, 1)`). Replacing the transpose with `(0, 2, 3, 1)` collapses 3D FD residuals, 3D MOTS mismatch (`0.00289 -> 1e-8`), and $J_{\rm BY} - J_{\rm vol}$ by `~400x`:

| Model | $\lambda$ | W4-3 3D FD $\mathcal{H}$ `(16,8) -> (24,12)` | W4-3 3D FD $\mathcal{M}$ `(16,8) -> (24,12)` | Fixed-$\Gamma$ 3D FD $\mathcal{H}$ `(16,8)` | Fixed-$\Gamma$ 3D FD $\mathcal{M}$ `(16,8)` | $E_{\rm BY}^{\rm bug} \to E_{\rm BY}^{\rm fix}$ | $|J_{\rm BY} - J_{\rm vol}|$ Bug $\to$ Fixed | 3D $\max|\theta_+|$ (W4-3) | Dense Ext Lapse $N_{\min}$ | Ext Lapse 3D FD PDE Res |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `super_4_lam0` | 0.00 | `5.42e-4 -> 4.08e-6` | `9.92e-3 -> 4.67e-5` | `5.42e-4` | `9.92e-3` | `0.76134 -> 0.76134` | `4.17e-6 -> 4.17e-6` | `4.27e-9` | `0.005761` | `4.52e-8` |
| `near_1` | 0.16 | `0.0922 -> 0.0916` | `0.2554 -> 0.2554` | `5.79e-4` | `7.84e-3` | `0.65262 -> 0.65144` | `1.97e-3 -> 5.22e-6` | `2.89e-3` | `0.007016` | `1.42e-2` |
| `super_1` | 0.20 | `0.1737 -> 0.1731` | `0.3737 -> 0.3737` | `5.93e-4` | `1.10e-2` | `0.76793 -> 0.76620` | `3.74e-3 -> 6.94e-6` | `7.25e-4` | `0.005612` | `2.18e-2` |
| `super_3_highspin` | 0.16 | `0.2166 -> 0.2161` | `0.3805 -> 0.3806` | `1.70e-3` | `1.36e-2` | `0.79018 -> 0.78804` | `3.50e-3 -> 9.28e-6` | `2.89e-3` | `0.006459` | `4.44e-2` |

(Note: the `(16,8)` fixed-$\Gamma$ momentum residual `~8e-3–1.4e-2` occurs at the innermost test probe $r = 0.28$ inside the steep $r_{\rm core}=0.22$ quadrupole profile; at $\lambda = 0$, refining `(16,8) -> (24,12)` drops that point from `9.92e-3` to `4.67e-5`.) Exterior maximal-slicing lapse remains strictly positive across dense $s \in [0.005, 1]$ grids including $\theta = 0, \pi, 10^{-4}$ (**CONFIRMED**).

---

## 3. Audit 2 — Task 2A 4D Vacuum Bondi–Sachs, Convergence, Route C & Moyal

### 3.1 Independent 4D Coordinate FD Ricci & Resolution Convergence (**CONFIRMED**)
Reconstructing the 4D Bondi–Sachs metric $g_{\mu\nu}(u, r, \theta, \phi)$ via barycentric interpolation across off-grid test points `(y=0.534, th=2.00)` and `(y=0.270, th=0.98)` and evaluating 4th-order coordinate finite differences directly gives:
$$\max_{\mu,\nu}|R_{\mu\nu}| = 1.154 \times 10^{-8}, \qquad |R_{11}| \le 1.10 \times 10^{-10}, \qquad |R_{12}| \le 4.75 \times 10^{-12}.$$
(The `~1e-8` floor in $R_{00}$ matches 5-point $\partial_u^2 g_{22}$ float64 roundoff at $h_u = 10^{-3}$, $r \approx 9.3$, independently validating W4-3's `6.02e-12` spectral residual.)

Refining `du = 0.002 -> 0.001` reduces `max_dMB_du_law_err` by `15.6x`–`16.0x` ($O(du^4)$ RK4 convergence):
- `continuum_ref`: `max_dMB_du_law_err` `3.975e-11 -> 2.549e-12`, $\Delta M_B = 0.00298815971013$ (stable across `Ny=22..30`, `Nth=36..48`), `dc_NL_Christodoulou_rms = 0.00060147077606`.
- `ac_christodoulou_nl`: `max_dMB_du_law_err` `3.466e-10 -> 2.168e-11`, $\Delta M_B = 0.00692643916753$, `dc_NL_Christodoulou_rms = 0.00157519501063`.
*(Operational stability note: `BondiAsymptoticSolver.evolve` does not assert finiteness of `G_t_final`; at un-truncated `Nth=48, N_trunc=44` explicit RK4 at `du=0.002` blows up in high-$\ell$ angular gradients of `G_t`, whereas truncating `N_trunc=32` keeps all fields finite.)*

### 3.2 Critique of Route C vs Fuzzy-$S^2_N$ vs Moyal $\star_\theta$ (**SCOPE_QUALIFICATION**)
1. **Band-Limited Initial Data Inflation:** W4-3's `poly6` news profile terminates at $\ell_{\max} = 8$, which forces Route C's linear $c_G$ error to machine zero (`~1e-15`) for all $N \ge 12$ and inflates the empirical decay fit to $p = 20.77$. Testing genuinely **non-band-limited smooth rational data** $f(u,\mu) = 0.14\sin^4(\pi u/1.2)\,(1 + 0.3\mu)/(1 + 1.8\mu^2)$ produces nonzero errors in both `c_G` and `M_asp` across all $N$, yielding a clean geometric rate **$p = 10.03$** for Route C (still substantially faster than Fuzzy Sym $6j$ and Fuzzy 1-sided, whose errors plateau into asymptotic $O(1/N^2)$ and $O(1/N)$ regimes):

| $N$ | Route C $M_{\rm asp}$ Err | Route C $c_G$ Err | Fuzzy Sym $6j$ $M_{\rm asp}$ Err | Fuzzy 1-Sided $M_{\rm asp}$ Err |
|---:|---:|---:|---:|---:|
| 8 | `1.483e-2` | `2.135e-3` | `1.483e-2` | `1.484e-2` |
| 12 | `1.921e-3` | `2.297e-4` | `1.922e-3` | `1.977e-3` |
| 16 | `2.062e-4` | `2.164e-5` | `2.082e-4` | `4.102e-4` |
| 24 | `1.776e-6` | `1.547e-7` | `1.266e-5` | `2.398e-4` |
| 32 | `1.235e-8` | `8.747e-10` | `7.038e-6` | `1.812e-4` |
| **Fit $p$** | **10.03** | — | **5.88** | **3.16** |

2. **Moyal $\star_\theta$ Comparison Qualification:** W4-3's Moyal column is **not** a dynamical PDE evolution of $M_{\rm asp}(u,\mu)$; it is a static $O(\theta_{\rm NC}^2)$ perturbative expansion evaluated on global curved $(\mu, \phi)$ coordinates with $\theta_{\rm NC} = 2/N$ substituted algebraically (making the exact `1.000` and `2.000` scaling slopes tautological by construction). Furthermore, evaluating `Dmu` on rotated $m=\pm 1$ harmonics containing $\sqrt{1-\mu^2}$ coordinate singularities at $\mu = \pm 1$ induces a ~0.9% collocation drift from `Nth=28` (`-0.083010`) to `Nth=96` (`-0.083766`).

---

## 4. Audit 3 — Task 2B Full-Cone Threshold & `TRAP_FREEZE` Artifact

- **4D Vacuum Ricci (**CONFIRMED**):** Independent 4D coordinate FD check on `BondiFullConeSolver(Nx=36, Nth=16, A=0.10)` yields $\max|R_{\mu\nu}| = 4.413 \times 10^{-9}$.
- **Bracket & `TRAP_FREEZE` Artifact (**REAL_ISSUE**):** In `BondiFullConeSolver.run_pulse` (lines 1617–1625), `TRAP_FREEZE` triggers whenever `max(c2mr) >= 0.99` (checked only every `10` steps), `Hm > 2.5`, or `max|G| > 25.0`. This creates a false threshold:
  - Under W4-3's cutoffs, the bisection bracket shifts under resolution refinement: `(40, 18, 0.005)` gives `[0.74371, 0.74383]` (`max_2mr = 0.9903`), `(40, 18, 0.0025)` shifts to `[0.74242, 0.74254]` (`u_freeze = 0.325`), `(56, 18, 0.0025)` gives `[0.74207, 0.74219]`, and `(56, 24, 0.0025)` drops abruptly to `[0.71863, 0.71875]` with `max_2mr = 0.8547 < 1` because finer polar GL nodes trigger `max|G| > 25.0` at $A = 0.71875$!
  - Lifting those early-stop caps (`_run_fullcone_uncapped`, `max|G| <= 1000`): on `(40, 18)`, both `A = 0.74375` (`max_2mr = 0.9942`, `M_H_final = 4.23e-4`), W4-3's `A_super = 0.7437744140625` (`max_2mr = 0.9943`), and `A = 0.76` (`max_2mr = 1.0664`, `M_H_final = 5.21e-4`, `max_H = 0.5843`) cleanly disperse to `u = 2.5` without singular redshift blowup! On `(56, 24)`, even `A = 0.85` disperses (`max_2mr = 1.5518`, `max_H = 0.8704`). Thus `[0.74375, 0.7437744]` is a numerical diagnostic-threshold crossing (`c2mr = 0.99` sampled every 10 steps), not a true critical gravitational collapse horizon.

---

## 5. Audit 4 — Task 2C Ingoing BH ($\epsilon=-1$), Area, QNM, GSL & H100 JSON

### 5.1 Hidden 4D Vacuum Ricci Bug (`S_Gt`) in `BondiIngoingBHSolver` (**REAL_ISSUE**)
W4-3 never ran a 4D vacuum Ricci check on `BondiIngoingBHSolver`. Independent 4D coordinate FD evaluation at $v=0$ and $v=0.4$ reveals a genuine code bug in lines 1714–1716 of `dynamical_collapse_nullcone.py`:
```python
S_Gt = -one_m_mu2[None, :] * H2_mu + 2.0 * mu[None, :] * Hy_rem_over_y2
```
Here `H2_mu` and `Hy_rem_over_y2` represent $H_t = (H_y - c_G/r_{\rm in})/y^2$ (satisfying $H_t|_{y=0} = \frac{3}{2}\chi/y$), rather than $G_t = (G_y - c_G/r_{\rm in})/y^2$. This creates a non-converging constraint error floor $R_{12} \approx 5.9 \times 10^{-5}\text{–}7.6 \times 10^{-5}$ across `Ny = 64..128`. Fixing `S_Gt` to use $G_t$ together with centered `Dy` restores clean 4th-order radial convergence:

| Grid `Ny` | W4-3 Unfixed (`v0`) $\max|R_{\mu\nu}|$ / $R_{12}$ | W4-3 Unfixed (`v0p4`) $\max|R_{\mu\nu}|$ / $R_{12}$ | Fixed `S_Gt` + Centered `Dy` (`v0`) $\max|R_{\mu\nu}|$ / $R_{12}$ | Fixed (`v0p4`) $\max|R_{\mu\nu}|$ / $R_{12}$ |
|---:|---|---|---|---:|
| 64 | `4.020e-4` / `6.576e-5` | `2.717e-4` / `7.324e-5` | `2.596e-5` / `1.040e-6` | `7.878e-6` / `3.128e-6` |
| 96 | `2.117e-4` / `7.249e-5` | `1.135e-4` / `7.564e-5` | `4.858e-6` / `2.968e-7` | `6.724e-7` / `6.724e-7` |
| 128 | `1.687e-4` / `5.928e-5` | `8.011e-5` / `6.731e-5` | `1.658e-6` / `5.403e-8` | `7.812e-7` / `1.871e-7` |

*(Wait: despite the $R_{12}$ defect at nonzero $c_G$, macroscopic area growth in Task 2C remains numerically robust because `Delta_A_AH` is dominated by quadrupole $\chi^2$ flux across the horizon and converges monotonically across `(64, 12, 0.005) -> (96, 16, 0.004) -> (128, 18, 0.002)`: `0.002910 -> 0.002847 -> 0.002804`.)*

### 5.2 Hawking Area Theorem (**CONFIRMED**) & QNM Damping Offset (**SCOPE_QUALIFICATION**)
- **Hawking Area:** $\Delta A_{\rm AH} > 0$ holds strictly on every time step (`min_Delta_A_step = 9.20e-6, 4.67e-6, 1.34e-6` across the 3 grids).
- **QNM Damping Discrepancy (`0.08136` vs `0.08896`):** Refining `(96, 16, 0.004) -> (128, 18, 0.002)` leaves $\omega_R M_0 = 0.37247 \to 0.37242$ and $-\omega_I M_0 = 0.08136 \to 0.08090$. Instead, scanning the extraction radius `r_probe` on `(96, 16, 0.004)` reveals massive boundary dependence caused by W4-3 clamping `c_G = 0, chi[0] = 0` at $y = 0$ ($r = \infty$), which reflects the radially diverging $e^{+2|\omega_I| r_*}$ Schwarzschild QNM profile along $v = \text{const}$:
  - $r_{\rm probe} = 3.167$ (`iy=18`): $-\omega_I M_0 = -0.0197$ (`v_start=3.0`) and $-0.00043$ (`v_start=5.0`).
  - $r_{\rm probe} = 1.727$ (`iy=33`): $-\omega_I M_0 = +0.08136$ (`v_start=3.0`, W4-3 default) and $+0.08245$ (`v_start=5.0`).
  - $r_{\rm probe} = 1.036$ (`iy=55`): $-\omega_I M_0 = +0.10445$ (`v_start=3.0`) and $+0.09296$ (`v_start=5.0`).
  - $r_{\rm probe} = 0.760$ (`iy=75`): $-\omega_I M_0 = +0.11144$ (`v_start=3.0`) and $+0.09232$ (`v_start=5.0`).
  Thus the ~8.5% damping offset at `r_probe=1.73` is an artifact of measuring near an artificial reflecting Dirichlet boundary at $y=0$ rather than at $\mathscr{I}^+$.

### 5.3 Coupled GSL Provenance (**REAL_ISSUE**) & Modal H100 JSON Parity (**CONFIRMED**)
- **Coupled GSL:** Line 2757 of `dynamical_collapse_nullcone.py` computes `coupled_gsl_S_rad_emitted` directly as `ac_nl["Delta_M_B"] / (1.0 / (8.0 * math.pi * 0.5))` (`= 0.08704020161701488`, matching Task 2A `ac_christodoulou_nl` to `0.0`). This radiated entropy is **stitched** from a separate outgoing $\epsilon=+1$ pulse on Minkowski background (`r_in=3.0`), not physically emitted by Task 2C's ingoing Schwarzschild BH (`A_chi=0.25`, $\Delta S_{\rm BH} = 7.1166 \times 10^{-4}$). The Track C $k=4$ pixel gap $s_{\min} = \ln\sqrt{3} = 0.5493061443340548$ is accurately flagged in W4-3 as an external declared postulate rather than derived from the continuum PDEs.
- **Modal H100 JSON CPU Spot-Checks:** Direct CPU re-execution matches Modal H100 JSON to `6.89e-14` / `1.57e-13` on `super_1` / `super_3_highspin` $E_{\rm BY}$, `5.66e-15` on Task 2A $\Delta M_B$, `3.22e-14` on Route C $N=16$, `3.55e-14` on $A_{\rm AH}(0)$, `7.11e-15` on $\Delta A_{\rm AH}$, and `4.27e-12` on $\omega_R M_0$. All W4-3 deliverable SHA-256 hashes match and contain zero forbidden tokens.

---

## 6. Reproducibility & Verification Suite

- `test_redteam_w43.py` contains 9 local-CPU tests across 4 `unittest.TestCase` classes (`0` Modal calls, `0` skipped tests, negative tamper checks on Codazzi sign, PG $K_{hh}$ sign, conformal $\psi=1$ zeroing, W4-3 $\Gamma^i{}_{jk}$ torsion, Task 2A dropped $|N|^2$ flux, Task 2B `linearized_only`, and Task 2C unfixed `S_Gt` floor, plus live SHA-256 and forbidden-token verification).
- `results_redteam_w43.json["artifact_sha256"]` records live SHA-256 hashes of `redteam_w43.py`, `test_redteam_w43.py`, and this `report.md`.
