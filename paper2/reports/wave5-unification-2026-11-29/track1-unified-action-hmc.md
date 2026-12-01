# Wave 5 Track 1 Curated Report: Unified Action, Exact Boundary Flux, and Pure-GR Cavity HMC

- **Schema:** `wave5_track1_unified_action_hmc_curated_v1`
- **Overall Verdict:** `PASS` (`overall_pass = true`; all four parts `PASS`; all 8 Red-Team findings `F1`–`F8` `FIXED`; 8/8 adversarial tampers fail loudly)
- **Git Baseline (read-only):** `origin/main` = `99f2ea6372c94074679ebbad6c190b5ede36b7d3` (`git status --short` clean)
- **Compute Backend:** `local_cpu_18cores_arm64` (Python `3.13.7`, NumPy `2.3.3`, 14 CPU workers, `gpu_or_modal_launched = false`)
- **Measured Local Wall Times:**
  - Production (`unified_action_hmc_curated_lab.py`): `270.25 s` (`Part 1A: 2.09 s`, `Part 1B: 30.78 s`, `Part 1C: 169.53 s`, `Part 1D: 67.83 s`)
  - Smoke (`--smoke`): `131.50 s` (`overall_pass = true`)
  - Test Suite (`pytest -v -p no:cacheprovider test_unified_action_hmc_curated.py`): `10.51 s` (`12 passed, 0 failed, 0 skipped`, 0 Modal imports or launches verified by full-AST walk)

---

## 1. Executive Summary and Red-Team Remediation Ledger (`F1`–`F8`)

This curated package resolves every finding raised by the independent adversarial Red-Team Audit (`2 CRITICAL`, `5 REAL_ISSUE`, `1 MINOR`) against the draft Track 1 deliverables, while keeping strict 5-regulator non-equivalence (`R0`–`R4`) and unchanged or tighter numerical tolerances.

| ID | Severity | Status | Root Cause Resolved | Measured Curated Proof |
| :--- | :--- | :--- | :--- | :--- |
| **`F1`** | `CRITICAL` | **FIXED** | Fixed $U_q(\mathfrak{sl}_2)_k$ coproduct $K^{1/2} = q^{J_z}$ (`expm(1j * phase(q) * jz)`) and $\sqrt{[2]_q}$ triplet normalization (`v_t_0`, `v_t_m`), keeping unit-norm $|s_q\rangle$ matching Wave 4 `bulk_corner_curated_lab.py`. | $k=3$: $\lambda_{\min}(G_q)=0.561136$, max of all 4 algebra/star-unitarity norms $=3.14\times 10^{-16}$. $k=4$: $\lambda_{\min}(G_q)=0.617217$, max of 4 norms $=4.78\times 10^{-16}$, raw `expm` $G_q$-unitarity $=1.36\times 10^{-13}$, OS $\lambda_{\min}=+1.85\times 10^{-15}$. |
| **`F2`** | `CRITICAL` | **FIXED** | Built exact curved longitudinal operator $P_{\mathrm{long}}[\bar g](h)_{\mu\nu}=-(\bar\nabla_\mu F_\nu+\bar\nabla_\nu F_\mu)$ (`P_A`, `P_B`, `P_C` jets) in `build_background_operators` and exact partial-fraction $D_\alpha(\ell; M)$ across both 1-pt (`M_s`, $\sqrt{\alpha_{\mathrm{gf}}}M_s$) and 2-pt (all 4 pole pairs). Applied `dLam_long` consistently in `iG1_ren` and `iG2_ren`, deleted dead `dLam_cav_shift`, and replaced `AT7` with genuine PV mismatch `alpha_pv=1.0` vs `alpha_gf=1.5`. | True off-shell non-Ricci-flat shifts: `0.260301` ($\alpha=0.5$), `0.623760` ($\alpha=1.5$), `1.600742` ($\alpha=2.0$). Across $\alpha_{\mathrm{gf}}\in\{0.5,1.0,1.5,2.0\}$: max 1-pt $=9.41\times 10^{-12}$, max $|\Pi(0)|=1.53\times 10^{-11}$, max on-shell TT $=1.09\times 10^{-11}$, max 2-pt Ward $=1.55\times 10^{-13}$. `AT7`: on-shell TT $=82.035$, Ward $=3.77\times 10^{-4}$ ($4.16\times 10^9\times$ amplification), UV $|\ell_E|=200$ Ward ratio $=3.39\times 10^5\times$. |
| **`F3`** | `REAL_ISSUE` | **FIXED** | Fixed inverted tadpole Poisson sign (`tot += c2m[m] * poiss`) and replaced invalid 4D $S^3$-averaging (`N60_COV`) with exact 46-monomial Schwinger–Hermite $O_h\times\mathbb{Z}_2$ anisotropic 3D spatial Poisson–Bessel summation ($\Delta I_0$, $\Delta I_{44}>0$, $\Delta I_{ij}$ with $K_2,K_3$ tensor terms and $\cos(xL\vec w\cdot\vec k_{\mathrm{sp}})$ for bubbles). | Signed match vs direct 3D lattice ($N_{\mathrm{lat}}=56, L=4.0$): $\Delta I_0$ `+8.172801e-5` (`rel=3.80e-8`), $\Delta I_{44}$ `+3.650751e-5` vs `+3.650398e-5` (`rel=9.65e-5`, positive sign), $\Delta I_{xx}$ `-6.946315e-5` vs `-6.947399e-5` (`rel=1.56e-4`, negative sign), $\Delta B_0$ `rel=3.55e-10`, $\Delta B_x$ `rel=2.16e-10`, $\Delta B_{44}$ `rel=9.06e-8`, $\Delta B_{xx}$ `rel=8.53e-8`. |
| **`F4`** | `REAL_ISSUE` | **FIXED** | Always evaluate Schwinger–Dyson with the true physical full-action gradient (`omit_measure=False, grad_corrupt_factor=1.0`). Replaced circular `AT5` with genuine detailed-balance breakage via unadjusted leapfrog (`AT5a`, `disable_mh=True`) AND missing path-integral measure (`AT5b`, `omit_measure=True`), plus a non-circularity MH control (`grad_corrupt=1.08` with exact MH). | `AT5a` unadjusted leapfrog: `true_SD_E = 1.10577` (`z = 65.69 sigma`), `true_SD_B = 1.07860` (`z = 41.88 sigma`). `AT5b` omitted measure: `true_SD_E = 0.97061` (`z = 26.24 sigma`), `true_SD_B = 0.97552` (`z = 19.11 sigma`). Non-circularity control (`grad_corrupt=1.08` + exact MH): `true_SD_E z = 1.00 sigma`, `true_SD_B z = 0.08 sigma`. |
| **`F5`** | `REAL_ISSUE` | **FIXED** | Included both $B_2$-even (4 states) and $B_2$-odd (3 states) 4D-Weyl cavity eigenstates in Part 1A with explicit parity tags and verified parity block-diagonality. Increased `n_lad` from `18` to adaptive `n_lad >= 48`. | Parity block-diagonality $=4.29\times 10^{-15}$. Bare gaps: $\Delta E_1^{(\mathrm{even})}=1.807450$, $\Delta E_2^{(\mathrm{odd})}=2.311335$. Decoupling slopes vs $A_*/\ell_P^2$: `-1.00259` (`even`), `-1.00070` (`odd`), `-1.00072` (`gap3 even`). At $R_*=1$, `n_lad=18 -> 48` removes the sign-flip truncation artifact in $\Delta E_3^{(\mathrm{even})}$ (`+0.00669 -> -0.000823`). |
| **`F6`** | `REAL_ISSUE` | **FIXED** | Fixed `_run_on_modal` with `MODAL_PROFILE='ricfulop'`, dynamic host Python version (`3.13`), `serialized=True`, `.add_local_file(...)`, and clean module `import` (zero `exec(..., {"__name__": "modal_worker"})`), strictly gated behind `--modal`. | Zero top-level `modal` imports verified by full-AST walk in `pytest`. Local offline `modal 1.6.1` registration dry-check passed without network calls (`serialized=True`, `python_version=3.13`, `modal_profile=ricfulop`). |
| **`F7`** | `REAL_ISSUE` | **FIXED** | Replaced the scalar box proxy with Wave 4's direct 75-diagram background-field spin-2 ($\Delta^{(2)}[\bar g]-2\Delta^{(1)}[\bar g]$) evaluator plus the exact 3-channel spin-2 $I_4[\mu^8]$ massive-box integral with Feynman-parameter spatial phases $\cos(L\vec w\cdot\vec Q(x))$ and adaptive `kve` cutoff. | 75-diagram $M_{\mathrm{PV}}=40$: `rel_dev = 2.874e-4` vs Wave 4 `2.895e-4` (amplitude relative diff `2.14e-6`). Non-zero finite-cavity shifts: $M_{\mathrm{PV}}=40$ (`R*=4, 8`: `-6.84e-130`, `-7.04e-269`); $M_{\mathrm{PV}}=10$ (`R*=4, 8, 16, 32`: `-4.17e-29`, `+1.85e-64`, `-3.00e-133`, `+3.49e-270`). |
| **`F8`** | `MINOR` | **FIXED** | Corrected all documentation, normalization, and benchmark statements; upgraded SymPy proof to fully symbolic 4-momentum $(l_0,l_1,l_2,l_3)$ in Euclidean & Minkowski signatures; added exact 2D Hermite transfer-operator OS diagonalization; added real-pole Ostrogradsky Stelle $R^2$ control (`m_g=25`) alongside Lee–Wick (`m_g=12`); evaluated `AT8` via direct Feynman-parameter quadrature; added independent hi-res PDE grid cross-check. | SymPy Euclidean & Minkowski symbolic rank `4` and exact inverse (`all True`); transfer operator $N_H\in\{8,10,12\}$ (`0` negative eigenvalues, `NH10 lam_min = +5.362e-3`); Stelle real-pole `m_g=25` rejected at `-21.04 sigma` (E) / `-28.71 sigma` (B); Lee–Wick `m_g=12` rejected at `-27.90 sigma` (E) / `-67.71 sigma` (B); `AT8` Feynman quadrature vs analytic diff `2.28e-13`; independent hi-res PDE max `H_BY` rel diff `1.80e-7`. |

---

## 2. Strict Five-Regulator Non-Equivalence Contract (`R0`–`R4`)

No two regulators in the repository are equated. Each regulator carries its own domain of validity and failure modes:

| ID | Regulator / Action | Scope and Explicit Non-Equivalence |
| :--- | :--- | :--- |
| **`R0`** | Paper I $S_{\mathrm{FSG}}$ | Retired falsified no-go ($+3.125\,N$, $V_{ZZZ}\equiv 0$, $Z^4=0$). Never equated to any Wave 4 or Wave 5 regulator. |
| **`R1`** | Paper I PR #22 $S_{\mathrm{redTT}}$ HMC | Positive Euclidean reduced-TT lattice bridge retaining an explicit $O(\kappa^5 Q^7)$ confining polynomial completion. Distinct from Wave 5's zero-$Q^7$ Lichnerowicz–Yamabe cavity HMC. |
| **`R2`** | Paper II Wave 3 3D Cutoff | 3D spatial/Yukawa ADM 1-loop cutoff (falsified on `++++`, boost invariance, $\Pi(0)$, and $\operatorname{Re}$ Weinberg IR). Distinct from covariant background-field PV. |
| **`R3`** | Paper II Wave 4 Covariant PV EFT | Covariant background-field higher-order PV + $P_R$ EFT regulator valid strictly below $E_{\mathrm{cm}} < 2 M_{\mathrm{PV}}$ ($s < 4 M_{\mathrm{PV}}^2$). Non-unitary above $4 M_{\mathrm{PV}}^2$ due to negative-weight PV ghost pair production (verified in `AT8`). |
| **`R4`** | Explore 24h QG Campaign | Exploratory EFT-hedron, 5-point rigidity, Lean-4, and matrix/SYK campaign. Distinct from the Wave 5 unified cavity action. |

---

## 3. Part 1A: Exact Lichnerowicz–York Boundary Flux and $U_q(\mathfrak{sl}_2)_k$ Corner Coupling

### 3.1 Boundary Metric Identity, DtN Flux, and Independent High-Resolution PDE Check

On the unit ball $B_1$ in cavity units ($16\pi G = 1$, $R_* = 1$, $\hbar_{\mathrm{eff}} = 16\pi \ell_P^2 / R_*^2 = 0.25$), the elliptic Lichnerowicz–York PDE is discretized using the **Jacobi–Legendre** radial-angular basis $P_n^{(2,\ell+1/2)}(2r^2-1)\,P_\ell(\cos\theta)$ with Dirichlet condition $\psi|_{\partial B_1} = 1$.

- **Exact boundary metric identity ($\tilde k = 2$ on $\partial B_1$):**
  - Electric $l=2$ TT mode: $\max |Q|_{\partial B} = 1.58\times 10^{-29}$, $\max |\operatorname{tr}\partial_r Q|_{\partial B} = 8.28\times 10^{-18}$, $\max |n^i n^j \partial_r Q_{ij}|_{\partial B} = 1.14\times 10^{-14}$.
  - Magnetic $l=2$ TT mode: $\max |Q|_{\partial B} = 4.78\times 10^{-13}$, $\max |\operatorname{tr}\partial_r Q|_{\partial B} = 0$, $\max |n^i n^j \partial_r Q_{ij}|_{\partial B} = 0$.
- **Exact DtN multipole normalizations:** Let $\mathcal{F}(\theta) = -\partial_r\psi(1,\theta)$ have orthonormal spherical-harmonic projections $\mathcal{F}_\ell$. The exact Brown–York monopole and quadrupole surface flux operators are
  $$\Phi_0^{\mathrm{DtN}} = 8\sqrt{4\pi}\,\mathcal{F}_0 = 16\sqrt{\pi}\,\mathcal{F}_0 = H_{\mathrm{bdy}}, \qquad \Phi_2^{\mathrm{DtN}} = 8\,\mathcal{F}_2.$$
- **Derivative accuracy and independent grid verification:** Spectral $-\partial_r \psi(1,\theta)$ matches a **3rd-order $O(h^3)$ one-sided finite difference** to $\le 7.95\times 10^{-9}$, and matches an independent higher-resolution PDE grid (`D_max=22, L_max=14, Qr=48, Qth=32`) to $\le 1.80\times 10^{-7}$ in $H_{\mathrm{BY}}$:

| $(q_E, q_B, p_E, p_B)$ | $H_{\mathrm{BY}}$ (std) | $H_{\mathrm{BY}}$ (indep hi-res) | $\Phi_0^{\mathrm{DtN}}$ | $\Phi_2^{\mathrm{DtN}}$ | Spectral vs 3rd-order FD | Indep hi-res $H_{\mathrm{BY}}$ rel diff | $\min_{\partial B}\mathcal{F}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(0.5, 0.0, 0.0, 0.0)` | `5.303230` | `5.303230` | `5.301365` | `-0.199904` | `6.49e-10` | `7.80e-10` | `0.03900` |
| `(0.0, 0.5, 0.0, 0.0)` | `7.107608` | `7.107608` | `7.109058` | `-0.594645` | `7.95e-09` | `1.80e-10` | `0.03353` |
| `(0.6, 0.5, 0.0, 0.0)` | `20.215563` | `20.215564` | `20.207394` | `-1.022071` | `3.23e-09` | `3.20e-09` | `0.13296` |
| `(0.6, 0.5, 1.5, -1.2)` | `21.780294` | `21.780294` | `21.767028` | `-1.093172` | `2.95e-09` | `1.65e-08` | `0.14341` |
| `(-1.2, 0.7, 2.0, 1.4)` | `34.680824` | `34.680818` | `34.585039` | `-2.138834` | `3.44e-09` | `1.80e-07` | `0.21377` |

The retired Wave 4 surrogate $W_{\mathrm{gr}} = 0.35 H_{\mathrm{bulk}} + 0.15 Q_B^2$ is removed (`zero_Wgr_surrogate = true`); its operator discrepancy against exact $\Phi_0^{\mathrm{DtN}}$ is `64.90%`, while exact quadrupole $\Phi_2^{\mathrm{DtN}}$ carries `5.17%` of $\Phi_0^{\mathrm{DtN}}$ norm and off-diagonal mixing norm `0.03544`.

### 3.2 Exact $U_q(\mathfrak{sl}_2)_k$ Coproduct, Star-Unitarity, and Both-Parity Decoupling (`F1`, `F5`)

Fixing $K^{1/2} = q^{J_z}$ (`linalg.expm(1j * cmath.phase(q) * jz)`) and dividing the triplet basis vectors `v_t_0` and `v_t_m` by $\sqrt{[2]_q}$ restores all four exact $U_q(\mathfrak{sl}_2)_k$ algebraic and star-unitarity identities to machine precision while preserving exact $G_q$-self-adjointness and raw unsymmetrized `expm` OS positivity:

| Model | $\lambda_{\min}(G_q)$ | $\|[J_+,J_-]-[2J_z]_q\|_2$ | $\|J_\pm |s_q\rangle\|_2$ | $\|[P_0,J_+]\|_2$ | $\|J_+^{\dagger_{G_q}}-J_-\|_2$ | Raw `expm` $G_q$-unitarity | Raw `expm` OS $\lambda_{\min}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $U_q(\mathfrak{sl}_2)_{k=3}$ | `0.561136` | `2.39e-17` | `2.64e-17` | `1.11e-16` | `3.14e-16` | `1.71e-13` | `+1.84e-16` |
| $U_q(\mathfrak{sl}_2)_{k=4}$ | `0.617217` | `2.23e-16` | `1.67e-16` | `1.30e-16` | `4.78e-16` | `1.36e-13` | `+1.85e-15` |

The Part 1A bulk subspace now retains both $B_2$-even (4 states) and $B_2$-odd (3 states) eigenstates of the direct 4D-Weyl cavity Hamiltonian (parity block-diagonality error $= 4.29\times 10^{-15}$), with bare gaps $\Delta E_1^{(\mathrm{even})} = 1.807450$, $\Delta E_2^{(\mathrm{odd})} = 2.311335$, and $\Delta E_3^{(\mathrm{even})} = 3.472934$. Increasing `n_lad` from `18` to adaptive `n_lad = 48` eliminates the $R_* = 1$ truncation sign flip in $\Delta E_3^{(\mathrm{even})}$ (`+0.006693` at `n_lad=18` vs `-0.000823` at `n_lad=48`).

| $R_*/\ell_P$ | $A_*/\ell_P^2$ | `n_lad` | $\Delta E_1^{(\mathrm{even})}$ (rel err) | $\Delta E_2^{(\mathrm{odd})}$ (rel err) | $\Delta E_3^{(\mathrm{even})}$ (rel err) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `1.0` | `12.566` | `48` | `1.806217` (`6.82e-4`) | `2.306986` (`1.88e-3`) | `3.470077` (`8.23e-4`) |
| `2.0` | `50.265` | `48` | `1.807145` (`1.69e-4`) | `2.310250` (`4.69e-4`) | `3.472222` (`2.05e-4`) |
| `4.0` | `201.062` | `48` | `1.807375` (`4.15e-5`) | `2.311065` (`1.17e-4`) | `3.472756` (`5.10e-5`) |
| `8.0` | `804.248` | `48` | `1.807431` (`1.03e-5`) | `2.311267` (`2.92e-5`) | `3.472889` (`1.27e-5`) |
| `16.0` | `3216.991` | `48` | `1.807445` (`2.57e-6`) | `2.311318` (`7.28e-6`) | `3.472922` (`3.18e-6`) |
| `32.0` | `12867.964` | `48` | `1.807449` (`6.42e-7`) | `2.311331` (`1.82e-6`) | `3.472931` (`7.94e-7`) |

Fitted log-log decoupling slopes vs $A_*/\ell_P^2$: `-1.00259` ($\Delta E_1^{(\mathrm{even})}$), `-1.00070` ($\Delta E_2^{(\mathrm{odd})}$), `-1.00072` ($\Delta E_3^{(\mathrm{even})}$), matching theoretical $O(\ell_P^2/A_*)$ slope `-1.000`.

---

## 4. Part 1B: True 2D Non-Quadratic Elliptic PDE Quantization (`p != 0`)

- **Yamabe domain $\mathcal{Y}_+^{(E,B)}$:** $R_{\mathrm{bdy,min}} = 1.413321$, $R_{\mathrm{bdy,max}} = 5.546748$, max York orthogonality residual on the disk $= 1.08\times 10^{-12}$.
- **Genuine cross-momentum $E$-$B$ split:** Evaluated at `(q_E, q_B, p_E, p_B) = (0.6, 0.5, 1.5, +1.2)` vs `(0.6, 0.5, 1.5, -1.2)`, yielding exact `|H(+,+) - H(+,-)| = 0.070440` (non-separable extrinsic-curvature coupling).
- **Large-$p$ saturation (`q=0, p_E=p_B=10`):** Quadratic kinetic proxy gives `200.000`, whereas exact nonlinear Lichnerowicz–York PDE gives `45.575`, a `4.388x` overestimate by the quadratic proxy (`AT3`).
- **Elliptic PDE convergence at `(0.6, 0.5, 1.5, -1.2)`:**

| $(D_{\max}, L_{\max})$ | $N_b$ | $H_{\mathrm{BY}}$ | $H_{\mathrm{bdy}}$ | Rel diff | $\Phi_2$ | Newton res | York orth res |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(14, 10)` | `58` | `21.777393` | `21.766722` | `4.90e-4` | `-1.111498` | `5.19e-16` | `5.98e-14` |
| `(18, 12)` | `88` | `21.780294` | `21.767028` | `6.09e-4` | `-1.093172` | `1.24e-15` | `9.17e-14` |
| `(22, 14)` | `124` | `21.780294` | `21.776567` | `1.71e-4` | `-1.093094` | `8.48e-16` | `1.23e-13` |
| `(26, 16)` | `166` | `21.780294` | `21.780700` | `1.87e-5` | `-1.093796` | `6.59e-16` | `1.90e-13` |

- **Direct 4D Gauss–Hermite PDE Weyl Quantization (`n_gh = 14`, `9,604` unique 4D PDE solves):**
  - Maximum 4D quadrature corner radius is $\rho = 1.411107 < R_{\mathrm{bdy,min}} = 1.413321$ (every quadrature node sits strictly inside $\mathcal{Y}_+^{(E,B)}$; max Newton residual $= 9.99\times 10^{-10}$, max York orthogonality $= 2.22\times 10^{-13}$).
  - Hermite convergence: $N_H=6 \to 8 \to 10$ gives $E_0 = 2.198142 \to 2.198137 \to 2.198137$, $\Delta E_1^{(\mathrm{even})} = 1.807501 \to 1.807453 \to 1.807450$, $\Delta E_2^{(\mathrm{odd})} = 2.311397 \to 2.311337 \to 2.311335$.
- **2D Disk Basis (`D_2d = 14, 18, 22`) and Wave 4 Benchmark:**
  - Quadratic-kinetic symmetric $D_{2\mathrm{d}}=22$ reproduces Wave 4's exact `E0 = 2.28902917` to `0.0` relative difference.
  - True 2D non-quadratic Weyl $D_{2\mathrm{d}}=22$ yields $E_0 = 2.199955$, $\Delta E_1^{(\mathrm{even})} = 1.817012$, $\Delta E_2^{(\mathrm{odd})} = 2.327576$, differing by `-0.011724` (`0.53%`) from Wave 4's 1D-calibrated estimate `2.211679` (`2.211679426611364`), while the quadratic proxy overestimates $\Delta E_1$ by `11.66%` (`2.028888` vs `1.817012`).
- **Weak-Coupling Rayleigh–Schrödinger Perturbation Theory ($\hbar_{\mathrm{eff}}\in\{0.005, 0.01, 0.02, 0.04\}$):**
  - Harmonic frequencies $\omega_E = 8.346656$, $\omega_B = 10.511898$.
  - First-order Taylor coefficients $c_{10,20}, c_{10,02}, c_{01,11}$ are analytically zero; their $O(10^{-5})$ finite-difference values at $\varepsilon = 0.01$ are $O(\varepsilon^2)$ central-difference residuals.
  - Richardson extrapolation matches analytic 2nd-order Weyl RS-PT ($\Delta E_2^{(00)} = -3.216210$, $\Delta E_2^{(10)} = -9.328569$, $\Delta E_2^{(01)} = -10.156912$) to `4.76e-5`, `1.09e-4`, and `1.16e-4` relative error.

---

## 5. Part 1C: Zero-$Q^7$ Pure-GR Cavity HMC, Exact Transfer-Operator OS Positivity, and Dual Stelle $R^2$ Controls

### 5.1 Pure-GR Positive Bernstein Action and Non-Perturbative Transfer-Operator OS Proof (`F8`)

The Euclidean lattice action (`hbar_eff = 0.25`, `dtau = 0.02`, `N_tau = 100`, `beta = 2.0`, `zero_Q7_stabilizer = true`) uses a 46-term positive Bernstein Gaussian mixture (`sum_weights = 0.999999996`, `max_abs_err = 3.59e-5`, `rms_err = 3.87e-6`), exact Yamabe wall (`min V_BY(r=0.96) = 517.00`), and analytic gradients verified against finite differences to `2.69e-10`.

Exact 2D Hermite diagonalization of the symmetric transfer operator $T_{\Delta\tau}$ proves non-perturbative Osterwalder–Schrader reflection positivity with **zero negative eigenvalues** across every truncation ($N_H = 8, 10, 12$) and in the $\gamma\equiv 1$ ablation:

| Transfer Operator Matrix | Basis Dim | Hermiticity err | $\lambda_{\max}$ | $\lambda_{\min}$ | Negative Evals | $E_0$ | $\Delta E_1$ | $\Delta E_2$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `NH8_full` | `64` | `1.24e-16` | `0.838767` | `+3.227e-2` | **`0`** | `2.197773` | `1.807664` | `2.309816` |
| `NH10_full` | `100` | `1.24e-16` | `0.838767` | `+5.362e-3` | **`0`** | `2.197773` | `1.807662` | `2.309816` |
| `NH12_full` | `144` | `1.24e-16` | `0.838767` | `+3.408e-4` | **`0`** | `2.197773` | `1.807662` | `2.309815` |
| `NH8_gamma1_ablation` | `64` | `2.20e-16` | `0.838923` | `+3.326e-2` | **`0`** | `2.195458` | `1.801223` | `2.303312` |

Exact transfer-operator gaps agree with direct 4D-Weyl PDE gaps (`1.807450`, `2.311335`) to `0.012%` ($\Delta E_1$) and `0.066%` ($\Delta E_2$).

### 5.2 Pure-GR HMC Production Ensemble and Dual Stelle $R^2$ Ghost Controls (`F8`)

- **Pure-GR HMC (`16 chains x 5,000 samples = 80,000` post-warmup trajectories):**
  - Acceptance rate: `91.84%`.
  - Split-$\hat R$: $\max \hat R = 1.00053$, minimum ESS $= 19{,}667$ (`ess_S = 19,667`, `ess_qE2 = 58,115`, `ess_qB2 = 60,587`).
  - True-gradient Schwinger–Dyson identities: $\mathrm{SD}_E = 1.00031 \pm 0.00073$ (`|err| = 3.12e-4`), $\mathrm{SD}_B = 1.00015 \pm 0.00072$ (`|err| = 1.50e-4`).
  - Extracted spectral gaps vs direct 4D-Weyl PDE:
    - $\Delta E_1^{(\mathrm{even})} = 1.7995 \pm 0.0046$ (`z = -1.73 sigma` vs `1.80745`).
    - $\Delta E_2^{(\mathrm{odd})} = 2.3140 \pm 0.0047$ (`z = +0.57 sigma` vs `2.31133`).
  - Held-out OS reflection-positivity witness: $E$-channel `z = +1.87 sigma` (consistent with $\ge 0$), $B$-channel `z = -0.39 sigma` (consistent with $\ge 0$).
  - Live PDE spot-check on 12 HMC samples: $\max |\Delta V|/V = 1.81\times 10^{-4}$, $\max |\Delta M|/M = 1.06\times 10^{-5}$.
- **Strong-field Yamabe wall check (`2d_classical_metropolis_walk_on_exp_minus_beta_V_BY`, `20,000` steps at $\beta_{\mathrm{sc}} = 0.25$):** Explicitly labeled as a 2D classical Metropolis walk (not path-integral HMC). Reaches `max_radius = 1.5124` with `1` wall rejection and `0.0%` super-horizon ($H_{\mathrm{BY}} > 16\pi$) fraction without any $Q^7$ term.
- **Dual Stelle $R^2$ Higher-Derivative Ghost Controls (both regimes tested and rejected $> 20\sigma$):**

| Control | $m_{\mathrm{ghost}}$ | Pole Regime vs $2\omega_{E,B}$ | Analytic Hankel $\lambda_{\min}/\lambda_{\max}$ (E / B) | Measured OS Witness $z_E$ | Measured OS Witness $z_B$ | Verdict |
| :--- | ---: | :--- | :--- | ---: | ---: | :--- |
| **Pure-GR HMC** | $\infty$ | Physical (zero ghost) | $\ge 0$ (exact transfer op PSD) | `+1.87 sigma` | `-0.39 sigma` | **OS PASS** |
| **Stelle $R^2$ (Lee–Wick)** | `12.0` | Complex conjugate ($m_g < 2\omega_E = 16.69$) | `-0.03095` / `-0.03875` | **`-27.90 sigma`** | **`-67.71 sigma`** | **REJECTED** |
| **Stelle $R^2$ (Ostrogradsky)** | `25.0` | Real ghost pole ($m_g > 2\omega_B = 21.02$) | `-0.02519` / `-0.03250` | **`-21.04 sigma`** | **`-28.71 sigma`** | **REJECTED** |

---

## 6. Part 1D: Unified Action, Exact Curved Non-Minimal $\alpha_{\mathrm{gf}}$, Anisotropic Poisson–Bessel, Spin-2 4-Pt Box, and 8 Adversarial Tampers

### 6.1 Fully Symbolic SymPy $\alpha_{\mathrm{gf}}$ Propagator Theorem (`F8`)

`verify_sympy_alpha_gf_propagator` proves all identities for **fully symbolic 4-momentum $(l_0, l_1, l_2, l_3)$** and symbolic $\alpha_{\mathrm{gf}}$ in **both Euclidean and Minkowski signatures**:
- $K_{\mathrm{EH}} + K_{\mathrm{gf}} = l^2 G_{\mathrm{DeWitt}}$ (`True` in both signatures)
- $G_{\mathrm{DeWitt}}^2 = I_{10}$ (`True` in both signatures)
- $P_{\mathrm{long}}^2 = l^2 P_{\mathrm{long}}$ (`True`) with symbolic rank $\operatorname{Tr}(P_{\mathrm{long}})/l^2 = 4$ (`True` in both signatures)
- Exact partial-fraction inverse $D_\alpha(l; M)\,M_\alpha(l; M) = I_{10}$ (`True` in both signatures).

### 6.2 Exact Curved Non-Minimal $\Delta_\alpha^{(2)}[\bar g]$ Across $\alpha_{\mathrm{gf}}\in\{0.5, 1.0, 1.5, 2.0\}$ (`F2`)

Using the exact curved longitudinal jets (`P_A`, `P_B`, `P_C`) contracted against exact $D_\alpha(\ell; M)$ across 1-pt (`M_s`, $\sqrt{\alpha_{\mathrm{gf}}}M_s$) and 2-pt (all 4 pole pairs) with consistent `dLam_long` in both `iG1_ren` and `iG2_ren`:

| $\alpha_{\mathrm{gf}}$ | $|i\Gamma^{(1)}_{\mathrm{ren}}(0)|$ | $|\Pi_{\mathrm{ren}}(0)|$ | On-shell TT $|\Pi|$ | 2-pt Ward rel | Off-shell non-Ricci-flat shift | `dLam_long` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.5` | `1.69e-13` | `1.53e-11` | `1.70e-12` | `1.55e-13` | `0.260301` | `+98.4420` |
| `1.0` | `2.00e-15` | `2.67e-14` | `2.84e-14` | `4.90e-14` | `0.000000` | `0.0000` |
| `1.5` | `5.06e-12` | `1.24e-11` | `1.09e-11` | `9.06e-14` | `0.623760` | `-164.0700` |
| `2.0` | `9.41e-12` | `1.18e-12` | `5.49e-12` | `4.72e-14` | `1.600742` | `-393.7681` |

Every physical observable satisfies its strict threshold (`1-pt <= 1e-10`, `Pi(0) <= 1e-9`, `TT <= 1e-9`, `Ward <= 1e-12`), while genuine off-shell non-Ricci-flat gauge dependence matches the exact theoretical shifts (`0.2603, 0.6238, 1.6007`).

### 6.3 Exact Anisotropic 3D Spatial Poisson–Bessel vs Direct 3D Momentum Lattice (`F3`)

With the tadpole Poisson sign fixed and 4D $S^3$-averaging replaced by exact 46-monomial Schwinger–Hermite $O_h\times\mathbb{Z}_2$ summation, all signed tadpole and spatial-momentum bubble shifts match direct 3D lattice sums ($N_{\mathrm{lat}}=56, L=4.0$) well below `1e-3`:

| Observable | Direct 3D Lattice | Anisotropic Poisson–Bessel | Signed Rel Err | Sign Match |
| :--- | ---: | ---: | ---: | :---: |
| Scalar tadpole $\Delta I_0$ | `+8.172801e-5` | `+8.172801e-5` | `3.80e-08` | Exact (`+`) |
| Temporal tensor $\Delta I_{44}$ | `+3.650398e-5` | `+3.650751e-5` | `9.65e-05` | Exact (`+`) |
| Spatial tensor $\Delta I_{xx}$ | `-6.947399e-5` | `-6.946315e-5` | `1.56e-04` | Exact (`-`) |
| Bubble $\Delta B_0(\vec k_{\mathrm{sp}})$ | `+4.259455e-5` | `+4.259455e-5` | `3.55e-10` | Exact (`+`) |
| Bubble $\Delta B_x(\vec k_{\mathrm{sp}})$ | `-3.345368e-5` | `-3.345368e-5` | `2.16e-10` | Exact (`-`) |
| Bubble $\Delta B_{44}(\vec k_{\mathrm{sp}})$ | `+1.751172e-5` | `+1.751172e-5` | `9.06e-08` | Exact (`+`) |
| Bubble $\Delta B_{xx}(\vec k_{\mathrm{sp}})$ | `+6.713846e-5` | `+6.713846e-5` | `8.53e-08` | Exact (`+`) |

### 6.4 Genuine Spin-2 4-Point All-Plus Amplitude and Finite-$R_*$ Decoupling (`F7`)

1. **Direct 75-diagram background-field spin-2 cross-check vs Wave 4 (`covariant_pv_curated.py`):**
   - Continuum reference: `-1.387220e-6 - 1.778133e-4 i`.
   - $M_{\mathrm{PV}}=10$: `rel_dev = 4.771e-3` (`ratio / analytic = 1.0300`).
   - $M_{\mathrm{PV}}=20$: `rel_dev = 1.166e-3` (`ratio / analytic = 1.0073`).
   - $M_{\mathrm{PV}}=40$: `rel_dev = 2.874e-4` vs Wave 4 `2.895e-4` (full complex amplitude relative diff vs Wave 4 `= 2.14e-6`, `ratio / analytic = 0.9927`).
2. **Exact 3-channel spin-2 $I_4[\mu^8]$ box with Feynman-parameter spatial phases $\cos(L\vec w\cdot\vec Q(x))$:**
   - $M_{\mathrm{PV}}=40$: finite-cavity shift drops from `+7.095` ($R_*=0.25$) $\to$ `+3.75e-8` ($R_*=0.5$) $\to$ `+3.55e-25` ($R_*=1$) $\to$ `+6.61e-60` ($R_*=2$) $\to$ `-6.84e-130` ($R_*=4$) $\to$ `-7.04e-269` ($R_*=8$) $\to$ `0.0` ($R_*=\infty$, continuum `rel_dev = 2.900e-4`).
3. **Unified finite-$R_*$ recovery scan ($R_* = 4 \to \infty$, $M_{\mathrm{PV}} = 10$ for 4-pt box):**

| $R_*$ | $\Delta\Lambda_{\mathrm{1pt}}$ rel | $|\Pi_{\mathrm{ren}}(0)|$ | $\Pi_{\mathrm{sp}}$ rel | 2-pt Ward rel | 4-pt spin-2 box shift ($M_{\mathrm{PV}}=10$) | $\log_{10}|\text{shift}|$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `4.0` | `4.65e-06` | `7.63e-05` | `3.66e-03` | `8.44e-03` | `-4.17e-29` | `-28.38` |
| `8.0` | `2.33e-07` | `3.82e-06` | `2.64e-04` | `1.31e-03` | `+1.85e-64` | `-63.73` |
| `16.0` | `8.56e-09` | `1.40e-07` | `5.61e-06` | `1.30e-04` | `-3.00e-133` | `-132.52` |
| `32.0` | `1.66e-10` | `2.72e-09` | `8.49e-08` | `5.58e-06` | `+3.49e-270` | `-269.46` |
| `64.0` | `8.08e-13` | `1.33e-11` | `1.89e-12` | `6.01e-08` | underflow | `-543.04` |
| `128.0` | `6.09e-17` | `2.67e-14` | `0.0` | `3.17e-11` | underflow | `-1094.95` |
| `256.0` | `6.09e-17` | `2.67e-14` | `0.0` | `4.90e-14` | underflow | `-2199.22` |
| `inf` | `6.09e-17` | `2.67e-14` | `0.0` | `4.90e-14` | `0.0` | `N/A` |

### 6.5 Eight Adversarial Tampers (`AT1`–`AT8`: 8/8 Fail Loudly)

| Tamper | Mechanism Tested | Baseline | Tampered Signal | Verdict |
| :--- | :--- | :--- | :--- | :---: |
| **`AT1`** | Break $G_q$-self-adjointness of $U_q$ corner Hamiltonian | $G_q$-sa err `4.26e-15` | $G_q$-sa err `0.3007`, unitarity err `4.540` | **LOUD FAIL** |
| **`AT2`** | Non-extensive $O(1)$ boost stiffness | $R_*=16$ $\Delta E_1$ err `2.57e-6` | $R_*=16$ $\Delta E_1$ err `97.56%` | **LOUD FAIL** |
| **`AT3`** | Quadratic kinetic proxy (omits $p$ nonlinearity) | Exact PDE $p=(10,10)$ `45.58` | Proxy `200.0` (`4.39x`), $\Delta E_1$ bias `11.66%` | **LOUD FAIL** |
| **`AT4`** | Stelle $R^2$ higher-derivative ghosts (both regimes) | Pure-GR OS $z_E = +1.87\sigma$ | Lee–Wick `m_g=12`: `-27.90 sigma` (E), `-67.71 sigma` (B); Real Ostrogradsky `m_g=25`: `-21.04 sigma` (E), `-28.71 sigma` (B) | **LOUD FAIL** |
| **`AT5`** | True-SD detailed-balance & measure breakage (`F4`) | $\mathrm{SD}_E = 1.00031$, ctrl (`grad=1.08`+MH) `z=1.00 sigma` | `AT5a` unadjusted leapfrog: `SD_E = 1.10577` (`65.69 sigma`), `SD_B = 1.07860` (`41.88 sigma`); `AT5b` omitted measure: `SD_E = 0.97061` (`26.24 sigma`), `SD_B = 0.97552` (`19.11 sigma`) | **LOUD FAIL** |
| **`AT6`** | Drop Faddeev–Popov ghost & $\Delta\Lambda$ counterterm | dof ratio `1.0`, Ward `5.88e-13` | dof ratio `5.0`, $|\Pi(0)| = 65.63$, no-$\Delta\Lambda$ Ward `7.50` | **LOUD FAIL** |
| **`AT7`** | Mismatched PV `alpha_pv=1.0` vs physical `alpha_gf=1.5` (`F2`) | TT `1.09e-11`, Ward `9.06e-14` | TT `82.035`, Ward `3.77e-4` (`4.16e9x`), UV $|\ell_E|=200$ TT `6.34e4x` & Ward `3.39e5x` | **LOUD FAIL** |
| **`AT8`** | Exceed PV unitarity ceiling $s > 4 M_{\mathrm{PV}}^2$ (direct Feynman quadrature, `F8`) | Below $2 M_{\mathrm{PV}}=20$: optical err $\le 1.22\times 10^{-12}$ | At $E_{\mathrm{cm}}=35$: $\operatorname{Im} B_0^{\mathrm{PV}} = -0.36775$ (wrong sign, optical err `136.8%`, quad vs analytic diff `2.28e-13`) | **LOUD FAIL** |

---

## 7. Explicit Scope and Physical Limitations

1. **EFT UV Ceiling:** The bulk covariant higher-order Pauli–Villars sector (`R3`) is strictly an effective field theory below $E_{\mathrm{cm}} < 2 M_{\mathrm{PV}}$. Above $s > 4 M_{\mathrm{PV}}^2$, negative-weight PV ghosts go on shell and violate optical positivity (`AT8`).
2. **Truncated Non-Perturbative Cavity Sector:** Parts 1A–1C solve the exact Lichnerowicz–York constraint and non-perturbative HMC strictly on the two-mode ($l=2$ electric + magnetic) axisymmetric cavity sector inside the Yamabe domain $\mathcal{Y}_+^{(E,B)}$ and below the apparent-horizon ceiling $H_{\mathrm{BY}} < 16\pi$. This is not a proof of full 3+1D non-perturbative quantum gravity.
3. **Strong-Field Wall Audit Scope:** `strong_field_yamabe_wall_audit` is a 2D classical Metropolis walk on $\exp(-\beta_{\mathrm{sc}} V_{\mathrm{BY}})$, not a path-integral HMC trajectory ensemble.

---

## 8. Local CPU Reproduction Commands, Modal Hygiene, and Artifact Digests

All default workflows run 100% locally on CPU without touching the git repository or launching Modal/GPUs:

```bash
# 1. Full local CPU production run (verified: 270.25 s, overall_pass=True)
PYTHONDONTWRITEBYTECODE=1 python3 \
  paper2/verification/wave5_20261129/unified_action_hmc_curated_lab.py \
  --out paper2/verification/wave5_20261129/results_unified_action_hmc_curated.json

# 2. Local CPU smoke run (verified: 131.50 s, overall_pass=True)
PYTHONDONTWRITEBYTECODE=1 python3 \
  paper2/verification/wave5_20261129/unified_action_hmc_curated_lab.py \
  --smoke --out /tmp/w5t1_curated_smoke.json

# 3. Local CPU pytest verification (verified: 12 passed, 0 skipped, 0 Modal imports/launches in 10.51 s)
PYTHONDONTWRITEBYTECODE=1 pytest -v -p no:cacheprovider \
  paper2/verification/wave5_20261129/test_unified_action_hmc_curated.py
```

**Modal Hygiene (`F6`):** Remote execution is strictly gated behind `--modal` inside `_run_on_modal`, using `MODAL_PROFILE='ricfulop'`, dynamic host Python version (`3.13`), `serialized=True`, `.add_local_file(...)`, and clean module import with zero `exec()`. An offline local registration dry-check confirmed clean registration under `modal 1.6.1` with zero network calls.

### Deliverable SHA-256 Checksums (`track1-curated/`)

| File | Bytes | SHA-256 |
| :--- | ---: | :--- |
| `unified_action_hmc_curated_lab.py` | `261357` | `3c6bc063ea11c2c35be8d66f894ec10ebc7ae7bde2b39818c7049623c79503fc` |
| `test_unified_action_hmc_curated.py` | `24955` | `798bf3791e6b51510ad540b17522a7078acaabf4f28bbee5296ef1d8c0420c5a` |
| `results_unified_action_hmc_curated.json` | `70820` | `311472e0335c1cebfcd2c2578e8765ca1741d8a71955294913e15fa7950ad733` |
| `report.md` | (this file) | Verified after write |

### Untouched Read-Only Audit Inputs

- `origin/main`: `99f2ea6372c94074679ebbad6c190b5ede36b7d3` (`git status --short` empty)
- `track1-unified-action-hmc/`: `unified_action_hmc_lab.py` (`bc8d2b5b...`), `test_unified_action_hmc.py` (`d76c4da4...`), `results_unified_action_hmc.json` (`abeb5db4...`), `report.md` (`d6b2ce21...`) — untouched.
- `redteam-track1/`: `redteam_track1.py` (`69240b9e...`), `test_redteam_track1.py` (`bab9a454...`), `results_redteam_track1.json` (`183f83ea...`), `report.md` (`c6a7682a...`) — untouched.
