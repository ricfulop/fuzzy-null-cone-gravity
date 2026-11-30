# Wave 4 Track W4-2 Report: First-Principles Corner Action Derivation

## Executive Summary

We derive and numerically test the bulk dynamics, corner presymplectic structure, pure-metric Type $\mathrm{II}_1$ dichotomy, $U_q(\mathfrak{sl}_2)_k$ quantum-group sewing algebra, Bekenstein-Hawking entropy scalings (real $\gamma_0$ versus analytic continuation $\gamma \to \pm i$), and continuum-scaling Generalized Second Law starting from a single 4D covariant Palatini-Holst + $\Lambda$ (+ MacDowell-Mansouri topological completion) action. All four computation sections pass (`overall_pass = true`), supported by a 13-test local CPU suite (`test_corner_action_derivation.py`) and an unreduced $M=12$ (`4096 x 4096`) Modal NVIDIA A100-SXM4-40GB cross-check (`ap-YUbEVXQiDyx83jDvQVFZAJ`).

This report separates strictly derived identities of the 4D first-order Lagrangian from additional boundary, horizon, or clock hypotheses required to close corner quantization and black-hole state counting. It also preserves strict regulator independence between Paper I (lattice and fuzzy regulators) and Paper II (reduced-TT ADM and corner regulators).

---

## 1. Unified 4D Palatini-Holst + $\Lambda$ + MacDowell-Mansouri Bulk Action

Starting from the 4D covariant first-order action on $M$,

$$S_{\mathrm{PH}}[e,\omega] = \frac{1}{16\pi G}\int_M \left( \Sigma^{IJ}\wedge F_{IJ}(\omega) - \frac{1}{\gamma}(e^I\wedge e^J)\wedge F_{IJ}(\omega) - \frac{\Lambda}{6}\epsilon_{IJKL}e^I\wedge e^J\wedge e^K\wedge e^L \right),$$

with $\Sigma^{IJ} = \frac{1}{2}\epsilon^{IJ}{}_{KL}e^K\wedge e^L$, plus the MacDowell-Mansouri quadratic completion $\mathcal{L}_{\mathrm{MM}} = -\frac{3}{64\pi G\Lambda}\epsilon_{IJKL}\mathcal{F}^{IJ}\wedge \mathcal{F}^{KL}$ where $\mathcal{F}^{IJ} = F^{IJ} - \frac{\Lambda}{3}e^I\wedge e^J$, we prove symbolically in SymPy (`star_sq_plus_I_err = 0`, `self_dual_projector_rank = 3`, `det(P_\gamma) = (\gamma^2+1)^3/\gamma^6`) and numerically that torsion-free elimination of $\omega$ leaves zero bulk Holst distortion ($< 10^{-15}$) across nonlinear curved configurations, perturbative tree-level scattering, and matter equivalence-principle checks.

| Verification Channel | Measured Residual / Error | Pass Criterion |
| --- | --- | --- |
| SymPy Holst torsion-free algebraic Bianchi residual | `0` (exact symbolic) | `== 0` |
| SymPy MacDowell-Mansouri topological expansion | `0` (exact symbolic) | `== 0` |
| Random 4D curved tetrad 2-jets ($N=8$, Holst) | `1.943e-16` (max $5.551\times 10^{-16}$ across all invariants) | `< 1e-14` |
| Bondi-Sachs null tetrad 2-jet (Palatini-EH / Holst / MM) | `9.714e-17` / `1.388e-17` / `1.110e-16` | `< 1e-13` |
| 4th-order static spatial $R_4^{(3)}$ vs ADM match | `5.782e-16` (`adm_r4_holst_max = 0.0`) | `< 1e-14` |
| 5-helicity graviton 4-pt (`--++`, `-+-+`, `-++-`, `++++`, `-+++`) vs KLT / ADM | max rel err `1.903e-13` / `1.817e-13` | `< 1e-12` |
| Scalar + Maxwell Bondi-Sachs Weinberg soft EP mismatch | `2.746e-12` (`global_sign = +1`, Holst distortion `1.388e-17`) | `< 1e-10` |

### Negative Tampers (Section 1)

* **T1a (Non-zero Torsion):** Injecting axial torsion into the nonlinear tetrad 2-jet and mixed axial+vector torsion into 4-pt scattering (note pure axial torsion obeys $T_{\mathrm{ax}}^I \wedge T_{\mathrm{ax}\,I} = 0$ identically by the Nieh-Yan identity) violates bulk equivalence with `jet_holst_nonzero = 0.4036`, `jet_palatini_eh_distortion = 5.5905`, and `klt_4pt_holst_rel_shift = 3.6733`.
* **T1b (Broken Bianchi Identity + Species-Dependent Coupling):** Corrupting the algebraic Bianchi symmetry yields `jet_holst_nonzero = 0.2496`, `jet_palatini_eh_distortion = 0.2186`, `klt_4pt_holst_rel_shift = 0.4500`, and breaking universal scalar coupling shifts the 5-pt soft theorem by `0.0389`.

---

## 2. Corner Symplectic Pullback & Pure-Metric Dichotomy Theorem

Pulling back the 4D presymplectic potential $\Theta_{\mathrm{PH}}$ onto a spatial Cauchy slice $\Sigma$ in time gauge ($e^0_a = 0$) reproduces the exact 3D Barbero-Immirzi form $\Theta_{\mathrm{BI}} = \frac{1}{8\pi G\gamma}\int_\Sigma E_i \wedge \delta A^i$ (`palatini_4d_vs_3d_err = 2.220e-16`, `holst_4d_vs_3d_err = 6.661e-16`, `total_theta_vs_bi_err = 8.882e-16`), and the 3D Holst term $\int_\Sigma E_i \wedge \delta\Gamma^i = -\frac{1}{2}\int_{\partial\Sigma} e_i \wedge \delta e^i$ reduces strictly to a corner 2-form (`holst_3d_stokes_corner_err = 3.553e-15`). This produces two incompatible quantization branches depending on $\gamma$.

### Branch A ($\gamma = \infty$): Pure Metric Corner Algebra and No-Go Theorem

When $\gamma = \infty$, the Holst topological sector is absent and the metric + Hayward corner charges close strictly on the semidirect product $\mathrm{Diff}(S) \ltimes (\mathbb{R}^S \times SL(2,\mathbb{R})^S)$ (`diff_r_sl2_jacobi_err = 8.774e-17` relative, `5.315e-14` absolute). Because $\mathbb{R}^S \times SL(2,\mathbb{R})^S$ is non-compact, we establish two rigorous obstructions.

1. **Zero Nontrivial Finite-Dimensional Unitary Representations:** Checking dimensions $d \in \{2, 3, 4, 5, 6\}$ confirms exact $\mathfrak{sl}(2,\mathbb{R})$ Lie closure (`<= 1.391e-15`), while every non-trivial finite representation fails unitarity (`boost_nonunitarity_err` rises from `1.344` at $d=2$ to `54.560` at $d=6$) and forces indefinite invariant Hermitian metric `min_eig = -1.0`.
2. **Continuous Area Spectrum & Truncation Instability:** Naive finite-dimensional Fock truncation ($N_{\mathrm{trunc}} \in \{4, 8, 16, 32\}$) breaks both the $\mathfrak{sl}(2,\mathbb{R})$ commutator (`defect = 1.272` to `3.466`) and the canonical $[x,p]=i$ relation (`defect = 2.000` to `5.657`).

Consequently, pure metric gravity admits zero discrete area eigenvalues and zero finite-dimensional unitary corner representations (`type_II1_mathematically_forced = true`), forcing a Type $\mathrm{II}_1$ crossed-product with an observer clock $\hat{q} \ge 0$ to renormalize UV-divergent bulk entropy.

### Branch B (Finite $\gamma \neq 0$): Isolated Horizon Pullback to $U_q(\mathfrak{sl}_2)_k$

Under time gauge and the Ashtekar-Baez-Krasnov / Freidel-Geiller-Pranzetti isolated-horizon boundary condition $F^i|_S = -\frac{2\pi}{k}\Sigma^i|_S$, integrating the bulk Palatini-Holst symplectic current over $\Delta = S^2 \times [0,1]$ matches the difference of Chern-Simons corner symplectic forms $\Omega_{\mathrm{CS}}(S_1) - \Omega_{\mathrm{CS}}(S_0)$ without inserting Chern-Simons by hand (`direct_bulk_to_cs_stokes_err = 1.110e-16`, with $\Omega_{\mathrm{CS}}(t=0) = 0.030748$ and $\Omega_{\mathrm{CS}}(t=1) = 0.052095$).

| Level $k$ | Verlinde = Bratteli Dim ($N=6$) | $6j$ Pentagon Max Err ($N_{\mathrm{pent}}$) | $G_q$ Min Eig | $P_0$ $G_q$-SA Err | Naive Metric $\mathrm{Re}(P_0)$ Min Eig |
| --- | --- | --- | --- | --- | --- |
| `2` | `4 == 4` | `6.661e-16` (`41`) | `0.4824` | `2.220e-16` | `-0.2071` |
| `3` | `5 == 5` | `6.661e-16` (`425`) | `0.5611` | `3.654e-16` | `-0.1180` |
| `4` | `5 == 5` | `8.882e-16` (`2486`) | `0.6172` | `1.915e-16` | `-0.0774` |

Dropping the Wenzl-Kirillov quantum metric ($G_q \to I$) triggers negative eigenvalues across every tested level (`-0.2071` at $k=2$, `-0.0774` at $k=4$), confirming necessity of the positive-definite $U_q(\mathfrak{sl}_2)_k$ inner product $G_q > 0$.

---

## 3. Exact $S_{\mathrm{BH}} = A_*/(4G\hbar)$: Real $\gamma_0$ vs. Analytic Continuation $\gamma \to \pm i$

### Real Barbero-Immirzi Root & $O(1/(k+2)^2)$ $q$-Deformation

Using the Poisson-resummed Sommerfeld-Watson representation (verified at integer $k$ against exact Verlinde dimensions to `<= 3.295e-13`), we compute both asymptotic real Barbero-Immirzi values and their leading $O(1/(k+2)^2)$ quantum-group shifts across $k \in \{8, 16, 32, 64, 128, 256, 512, 1024\}$.

* **Meissner / Domagala-Lewandowski (`DL`):** $\gamma_{\mathrm{DL}}(\infty) = 0.2375329579659206$, shifting at $k=1024$ to $0.2375340830595217$ with scaled coefficient $(k+2)^2\Delta\gamma_{\mathrm{DL}} = 1.184359$ matching the analytic derivative $c_{2,\mathrm{DL}} = 1.184319$.
* **Ghosh-Mitra $SU(2)$ (`SU2`):** $\gamma_{\mathrm{SU(2)}}(\infty) = 0.2740668582328300$, shifting at $k=1024$ to $0.2740666635018668$ with $(k+2)^2\Delta\gamma_{\mathrm{SU(2)}} = -0.20498861$ matching the analytic derivative $c_{2,\mathrm{SU(2)}} = -0.20498863$.

At $k=16$ with $\gamma = \gamma_{\mathrm{SU(2)}}(16) = 0.273350$, exact Verlinde microcanonical counting gives critical inverse temperature $\beta_c = 0.25$ and converges cleanly to $S_{\mathrm{micro}}/S_{\mathrm{BH}} = 0.99810$ at $A = 25609.84$ ($N = 2554$ punctures).

### Frodden-Geiller-Noui-Perez / Han Analytic Continuation ($\gamma \to \pm i$)

Under complex spin $j = -\frac{1}{2} + i s$ and imaginary level $k = -i A_*/(4\pi \ell_P^2)$ with no tuning of $\gamma_0$, our contour evaluation distinguishes two starkly different regimes.

| Area $A_* / \ell_P^2$ | $S_{\mathrm{BH}}$ | Sub-Extensive $N=4$ ($S/S_{\mathrm{BH}}$) | Sub-Extensive $N=8$ ($S/S_{\mathrm{BH}}$) | Extensive $s=1$ ($N_{\mathrm{ext}}$, $S/S_{\mathrm{BH}}$) | Extensive $s=0.5$ Casimir Ratio |
| --- | --- | --- | --- | --- | --- |
| `100` | `25` | `0.60841` | `-0.07388` | `4`, `0.64709` | `0.70710678` ($1/\sqrt{2}$) |
| `2000` | `500` | `0.99166` | `1.01545` | `71`, `1.31662` | `0.70710678` |
| `10000` | `2500` | `0.99905` | `1.00658` | `356`, `1.57470` | `0.70710678` |
| `1000000` | `250000` | `1.00002` | `1.00017` | `35588`, `2.23905` | `0.70710678` |

**Honest Residual Gaps in $\gamma \to \pm i$:** While the $\frac{1}{4}$ coefficient emerges without tuning $\gamma_0$ in the semiclassical large-$s$, sub-extensive puncture regime ($N=4$ gives $S/S_{\mathrm{BH}} = 1.000024$ at $A_* = 10^6$), it remains conditional on (A1) a continuous-$s$ measure assumption, (A2) the real-$\theta$ regulated cutoff $\theta_{\max} = \pi - \pi/|k|$ where Carlson uniqueness fails along the imaginary $k$ axis (Achour-Mouchet-Noui oscillatory amplitude rises to `1893.44` at $A_* = 10^5$), and (A4) an unresolved extensive-puncture regime where $(\sin\theta)^{2-N}$ poles cause logarithmic $S/S_{\mathrm{BH}} \to 2.239$ overshoot at $s=1$ while pole-subtracted $s=0.5$ leaves a $\sqrt{s^2+1/4}$ Casimir shortfall ($1/\sqrt{2} = 0.707107$).

---

## 4. Multi-Mode Type $\mathrm{II}_1$ Crossed Product & Generalized Second Law ($\gamma = \infty$)

For $M \in \{4, 8, 12, 16\}$ bosonic/graviton edge modes ($d_{\mathrm{loc}} = 4$, Hilbert dimension up to $4^{16} \approx 4.295 \times 10^9$) coupled to an observer clock $q \ge 0$ with $N_q \in \{64, 128, 256\}$ bins ($\Delta q = 0.25$), Fock truncation converges smoothly (`trunc_rel_err = 1.638e-5` at $d_{\mathrm{loc}} = 24$), and the grouped-bath algorithm matches exact dense diagonalization to `0.0` at $M=4$ (`dim = 16`) and `2.132e-14` at $M=8$ (`dim = 256`). Projection trace normalization $\mathrm{Tr}_{\mathrm{II}_1}(\Pi) = 1$ holds to `<= 6.661e-16` up to $M=16$, and $M=8$ traciality $\mathrm{Tr}([\omega_{\mathrm{KMS}}, X]) = 0$ holds to `1.492e-16`.

### UV Divergence of $S_{\mathrm{bare}}(M)$ vs. UV-Finite $\Delta S_{\mathrm{II}_1}(M)$ at $N_q = 256$

| Mode Count $M$ | $S_{\mathrm{bare,KMS}}(M)$ | Type $\mathrm{II}_1$ $\Delta S_{\mathrm{II}_1}(M)$ | $|\Delta S_{\mathrm{II}_1} - (-S_{\mathrm{rel}})|$ |
| --- | --- | --- | --- |
| `4` | `4.093965` | `-0.088422` | `0.0001046` |
| `8` | `8.055008` | `-0.088527` | `0.0001046` |
| `12` | `11.867353` | `-0.088541` | `0.0001046` |
| `16` | `15.524696` | `-0.088544` | `0.0001046` |

Bare Type I/III entropy grows linearly by `3.792x` from $M=4$ to $M=16$, whereas the dressed CLPW entropy difference stabilizes with total spread `1.217e-4` across $M \in [4,16]$ and `3.582e-6` between $M=12$ and $M=16$.

### Modal A100 Cross-Check (Unreduced $M=12$, $4096 \times 4096$ Non-Diagonal State)

On Modal GPU (`modal_app_id = ap-YUbEVXQiDyx83jDvQVFZAJ`, `gpu_sku = NVIDIA A100-SXM4-40GB`, `wall_time_s = 151.92 s`, `config_count = 3`), full unreduced $2^{12} = 4096$-dimensional non-diagonal block eigensolves (`blocks_diagonalized = 109, 173, 301`) match $-S_{\mathrm{rel}} = -0.03683134$ with clean $O(1/N_q^2)$ convergence.

* $N_q = 64$: $\Delta S_{\mathrm{II}_1,\mathrm{GPU}} = -0.03635016$, diff `4.812e-4`, `tr_pulse = 1.0 - 2.2e-16`
* $N_q = 128$: $\Delta S_{\mathrm{II}_1,\mathrm{GPU}} = -0.03670475$, diff `1.266e-4`, `tr_pulse = 1.0 + 2.2e-16`
* $N_q = 256$: $\Delta S_{\mathrm{II}_1,\mathrm{GPU}} = -0.03679710$, diff `3.424e-5`, `tr_pulse = 1.0 + 1.3e-15`

### Generalized Second Law ($M=16$, $N_q=256$) & Negative Tampers

| Perturbative Pulse | $\Delta\langle A/(4G\hbar)\rangle$ | $\Delta S_{\mathrm{bulk}}$ | $\Delta S_{\mathrm{gen}}$ | $|\Delta S_{\mathrm{gen}} - \Delta S_{\mathrm{II}_1}|$ |
| --- | --- | --- | --- | --- |
| `coherent_graviton_pulse` | `+0.12062` | `+5.55e-16` | `+0.12062` | `1.355e-4` |
| `squeezed_graviton_pulse` | `+0.09866` | `+2.22e-16` | `+0.09866` | `3.768e-4` |
| `cooled_negative_energy_pulse_dA_lt_0` | `-1.41323` | `+2.29652` | `+0.88330` | `6.096e-4` |
| `hot_thermal_mixed_pulse` | `+0.95209` | `-0.70701` | `+0.24508` | `2.186e-4` |

Directly verifying the horizon-bulk trade-off, the `cooled_negative_energy_pulse_dA_lt_0` reduces horizon area ($\Delta A/(4G\hbar) = -1.4132 < 0$) yet preserves $\Delta S_{\mathrm{gen}} = +0.8833 > 0$, while `hot_thermal_mixed_pulse` lowers bulk entropy ($\Delta S_{\mathrm{bulk}} = -0.7070 < 0$) yet preserves $\Delta S_{\mathrm{gen}} = +0.2451 > 0$. Removing the modular area constraint (`T4a`) immediately violates the second law (`hot_pulse_Delta_S_bulk_only = -0.7070`), and corrupting modular parameter $\beta \to 2.5$ (`T4b`) breaks both traciality (`0.0862`) and GSL (`-1.2365`).

---

## 5. Epistemic Audit: Derived vs. Conditional Hypotheses

| Result | Epistemic Status | Declared Condition / Hypothesis |
| --- | --- | --- |
| 4D Palatini-Holst + $\Lambda$ + MM bulk equivalence to EH + Matter EP | Strictly Derived from $S_{\mathrm{PH}}$ | Torsion-free $\omega$ elimination + diffeomorphism invariance |
| Branch A ($\gamma=\infty$) $\mathrm{Diff}(S) \ltimes (\mathbb{R}^S \times SL(2,\mathbb{R})^S)$ no-go forcing Type $\mathrm{II}_1$ | Strictly Derived from $S_{\mathrm{PH}}$ | Direct canonical pullback without corner compactification |
| Branch B CS pullback $\Omega_S = \frac{k}{4\pi}\int_S \mathrm{Tr}(\delta A \wedge \delta A)$ & $U_q(\mathfrak{sl}_2)_k / G_q > 0$ | Derived Conditional on Horizon BC | Time gauge + ABK/FGP condition $F^i|_S = -(2\pi/k)\Sigma^i|_S$ + pixel/puncture discretization |
| Real $\gamma_0 \approx 0.23753$ / $0.27407$ + $O(1/k^2)$ $S_{\mathrm{BH}}$ | Conditional on Real $\gamma_0$ Tuning | Discrete area spectrum requires fixing $\gamma = \gamma_0(k)$ |
| FGNP / Han $\gamma \to \pm i$ factor $\frac{1}{4}$ without tuning $\gamma_0$ | Conditional on Analytic Continuation | Complex $j=-\frac{1}{2}+is$ measure, real-$\theta$ cutoff vs AMN ambiguity, and $N \sim O(1)$ sub-extensive limit |
| Type $\mathrm{II}_1$ UV-finiteness & GSL ($\gamma=\infty$) | Derived with Observer Clock Model | Declared observer clock $H_{\mathrm{obs}} = \hat q \ge 0$ + modular area relation $\Delta\langle A/(4G\hbar)\rangle = \beta\Delta\langle H_S\rangle$ |

---

## 6. Reproducibility & Artifact Hashes

* Python CLI: `OMP_NUM_THREADS=1 /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 -B`
* CPU Unit Tests: `test_corner_action_derivation.py` (13 tests, 0 Modal imports/calls)
* Modal GPU Run: App `ap-YUbEVXQiDyx83jDvQVFZAJ`, `NVIDIA A100-SXM4-40GB`, wall time `151.92 s`, `config_count = 3`

| Artifact | SHA-256 |
| --- | --- |
| `corner_action_derivation.py` | `25ed5cc0da721c6a581062d9648838132aa3fab2d275ee5647cc1f9f76796579` |
| `test_corner_action_derivation.py` | `ab33da0c52768101bb9e5e0c230e7047f5b35f0cdff07aa6af87710598ac1cc1` |
| `results_corner_action_derivation.json` | `27a6a95cbf65c20369108a5b3c4654ed55b2e0ad2951fbaf94a1a1a617cad7e` |

### Wave 5 Curation Update (Resolving Red-Team Item 3.2 FGNP Quadrature)

In `paper2/verification/wave5_20261129/corner_action/corner_action_derivation.py`, the uniform 4,500-point `np.trapezoid` grid in Section 3.3 is replaced by piecewise 120-point log-clustered Gauss–Legendre integration across 54 geometric panels (`_resolved_fgnp_log_integral`), resolving the narrow $O(4\pi^2/A_*)$ upper boundary layer flagged in `w45-redteam-w42-report.md` (`REAL_ISSUE` 3.2), and explicitly recording `N8_below_casimir_floor` (`True` at $A_*=100 < 32\pi$, `False` for $A_*\ge 500$). Regenerated locally on CPU (`54.74 s`, `overall_pass=True`, `13/13` tests passing in `46.369 s` with zero Modal launches) while preserving the archived Modal A100 $M=12$ (`4096x4096`) sweep (`ap-YUbEVXQiDyx83jDvQVFZAJ`):

* Resolved FGNP $N=4$: $S/S_{\mathrm{BH}} = 0.99999575$ ($A_*=10^5$) and $1.00000880$ ($A_*=10^6$, eliminating the former $+3.754$ nat bias); $N=8$: $1.00111563$ ($A_*=10^5$) and $1.00015766$ ($A_*=10^6$); extensive $N_{\mathrm{ext}}\propto A_*$: $S/S_{\mathrm{BH}} = 2.23899856$ ($A_*=10^6$, eliminating the $+12.663$ nat bias).
* Curated SHA-256 checksums (`verification/wave5_20261129/corner_action/`): `corner_action_derivation.py` (`7061857bb1b1ccd07dc0450cb517e8c3f7739e3ce270b56b5a86bd1b96aacf95`), `test_corner_action_derivation.py` (`f5f907273b21b3598db6368df88bb010c459676e5d6d32ae7001015a82734efa`), `results_corner_action_derivation.json` (`3642135a0e70927655c488e08766a09551c62a72cc0eed1fc755ebb77ad4e556`).
