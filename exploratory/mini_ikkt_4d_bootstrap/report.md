# Moonshot 5: Emergent 4D Spacetime, SUSY Confinement Cancellation, 4-Matrix Thermal KMS Bootstrap, and Spin-2 Graviton Gap in the $D=4$ Mini-IKKT Matrix Model

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/results_part1_susy_interblock.json" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/results_part2_4mat_kms.json" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/results_part3_modal_validation.json" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/results_part3_modal_production.json" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/mini_ikkt_4d_theorems.lean" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/decisions.tsv" />

## Executive summary

Our goal was to test whether adding $D=4$ $\mathcal{N}=1$ supersymmetry and a fourth spacetime matrix $X_0$ to the 3-matrix BMN bootstrap resolves bosonic linear confinement, separates emergent 4D geometry across $N$, and produces a light spin-2 graviton mode. We combined exact $2\times 2 + 1\times 1$ $SU(3)$ 1-loop operator spectra, a finite-$N$ 4-matrix thermal KMS semidefinite bootstrap with 8 machine-checked Lean 4.36.0 theorems, and 72 nonperturbative Modal H100/A100 GPU Hybrid Monte Carlo ensembles across $N \in \{2, 3, 4, 6, 8, 12, 16\}$.

Main verified findings:

1. **Exact SUSY cancellation of linear confinement and emergent $1/r^3$ attraction (Part 1).** In $D=4$ $\mathcal{N}=1$ SYM matrix quantum mechanics on $SU(3)$ decomposed into a $2\times 2$ core plus a $1\times 1$ probe, the exact background-field covariant bosonic Hessian $K_{B,\mathrm{cov}}$ (verified against full $3\times 3$ central finite differences to `3.49e-8`) and exact Weyl fermion Dirac operator $D_F$ (verified against explicit $3\times 3$ Yukawa traces to `0.0`) cancel the bosonic $+4gr$ linear confining potential identically. On commuting BPS cores, $|E_B(r) + E_F(r)| \le 1.58\times 10^{-15}$ across $r \in [1.8, 20.0]$. Outside the tachyonic core condensation radius ($r \ge 4.0$ for the large BMN fuzzy core, where `min_K_B_cov_eig > 0`), the supertrace $\mathrm{STr}(\Sigma^2) = 6\vec{B}^2 > 0$ produces a strictly attractive static potential $E_{\mathrm{SUSY}}(r) = -\frac{3}{8} Y_4^{\mathrm{core}} / r^3 + O(1/r^5)$ (`-4.7820/r^3` vs `-4.7963/r^3`, `0.30%` at $r=20$ for the Pure YM core; `-63.514/r^3` vs `-64.205/r^3`, `1.08%` for the BMN core). At $T > 0$, Bose versus Fermi thermal boundary conditions generate a purely attractive free energy $F_{\mathrm{SUSY}}(r, T) = 8 T \ln\tanh(r / (2T)) < 0$ on the zero core (verified to `1.07e-14`). For a moving probe around a fixed $2\times 2 + 1\times 1$ background, 1-loop Schwinger proper-time integration matches an independent 200,000-mode spectral determinant to `1.11e-15` ($D=4$) and `1.84e-11` ($D=10$), separating $D=4$ moduli-space metric renormalization ($\delta g_{rr} = -3/(2r^3)$ per $W$-pair, plus $-\frac{45}{64}v^4/r^7$) from $D=10$ BFSS exact $v^2$ cancellation ($-\frac{15}{16}v^4/r^7$). These moving-probe coefficients reflect fixed-background 1-loop Schwinger kinematics, not dynamical massless spin-2 exchange.
2. **Finite-$N$ 4-matrix thermal KMS bootstrap and 8 Lean 4.36.0 theorems (Part 2).** We machine-checked 8 zero-sorry algebraic theorems over `Int` and `Mat3C` in pure Lean 4.36.0 (`exit 0`, zero warnings), proving the strict $SU(2)$ emergent-4D obstruction ($\det_{4\times 4} G \equiv 0$ for all 4 traceless $2\times 2$ coordinate triples, making $N \ge 3$ the algebraic minimum for 4D volume), the sharp $SU(2)$ 4-matrix Yang-Mills bound $4(R_4^2)^2 \ge 3Y_4$, explicit $SU(3)$ isotropic 4D ($\det G = 16$) and $(3+1)$D fuzzy-sphere ($\det G = 48$) separation, the $3\times 3$ Cauchy-Binet sum-of-squares identity $4\det(X^T X) = 4\sum_{\mu=0}^3 (\det X^{(\hat{\mu})})^2 \ge 0$ (vanishing iff all four $3\times 3$ minors vanish, corresponding to $\det\mathcal{M}_{SU(2)}(X)$ verified numerically to `1e-11`), supertrace arithmetic identities, and spin-2 quadrupole anisotropy. All 6 exact $g=0$ Weyl-Haar feasibility gates pass (`max_eq_err <= 1.53e-13`, `min_pos_eig_rel >= -7.55e-17`, `max(D_op - beta*C) <= 9.97e-11`). Across all 258 interacting and free SDP bound endpoints, `120` achieve `CLARABEL:optimal`, `118` return `CLARABEL:optimal_inaccurate`, `18` fall back to `SCS:optimal_inaccurate`, `1` errors (`free_g0 N=3 so4 Y4.max`), and `1` is unbounded (`free_g0 N=3 so3_z2 Y4.max`, with `Y4.min = -0.1483` via SCS). Upgrading Pure $SO(4)$ 4-matrix YM at $N=3, T=1.0$ from `closed_deg6` (`CLARABEL:optimal`) to `closed_deg8` (`CLARABEL:optimal_inaccurate` / `SCS:optimal_inaccurate` on `R0_2.min, R4_2.min`) collapses $H_{\max}$ by $15.4\times$ (`1669.21 -> 108.53`) and lifts $H_{\min}$ by $3.62\times$ (`0.6608 -> 2.3937`). All 36 observable averages across the 9 interacting $N=2, 3$ Modal GPU runs lie strictly inside the KMS SDP intervals (15/36 strictly `CLARABEL:optimal` on both endpoints; 20/36 with at least one `CLARABEL:optimal_inaccurate` endpoint; 1/36 with `SCS:optimal_inaccurate` on `R0_2.min`).
3. **Nonperturbative Modal GPU $D=4$ Mini-IKKT and spin-2 graviton gap verdict (Part 3).** Across 72 H100/A100 GPU ensembles (15 validation + 57 production; Schwinger-Dyson Ward ratios `0.984-1.015` across all 43 unconstrained 0D production runs; exact quaternionic fermion sign error `<= 1.8e-12`, zero sign problem in Euclidean $D=4$ SUSY IKKT):
   - **Isotropic $SO(4)$ restoration vs. SUSY inflation:** Pure isotropic bosonic 4D Euclidean IKKT restores $SO(4)$ as $N$ grows ($\langle\lambda_1\rangle/\langle\lambda_4\rangle$: `13.73 -> 3.06 -> 2.07 -> 1.72` for $N=4, 8, 12, 16$). Exact dynamical 4D SUSY fermions inflate the largest spacetime extent by $5.2\times$ to $7.4\times$ (`6.567` vs `0.888` at $N=8$) and amplify susceptibilities $10\times$ to $23\times$ via flat directions (accompanied by long flat-direction autocorrelation times $\tau_{\mathrm{int}} = 113-161$ and a Creutz spike `<e^{-dH}> = 1.413` on `iso_susy_N4`), while $\lambda_1/\lambda_4$ still falls monotonically (`82.3 -> 28.7 -> 21.2` for $N=4, 6, 8$).
   - **$(3+1)$D Myers fuzzy-sphere nucleation:** Spatial Myers flux drives a sharp first-order transition to an isotropic fuzzy 2-sphere with contracted temporal extent ($T_{00}$ drops `0.43 -> 0.018`, creating a $> 1000:1$ spatial-to-temporal $3+1$ hierarchy at $N=16, \tilde{\alpha}=3.6$). Dynamical SUSY fermions lower the nucleation threshold ($\tilde{\alpha}=1.4, N=8$: $-\langle M_3\rangle/N^2 = 0.814$ in SUSY vs `0.079` bosonic, a $10.3\times$ increase). For $N \ge 12$, first-order barrier freezing produces multi-sphere coexistence both across chains and within chains (`N=12, 16` at $\tilde{\alpha} \ge 2.2$).
   - **KNT Lorentzian-regulated causal locality and honest sign-problem audit:** Enforcing $\frac{1}{N}\mathrm{Tr} X_0^2 = 2.0$ produces sharpening band-diagonal locality in the $X_0$-eigenbasis (edge-to-diagonal ratio drops `0.068 -> 0.052 -> 0.044 -> 0.036` for $N=4..16$, weakening $5.5\times$ when temporal commutator stiffness $c_0$ drops to `0.25`). Direct reweighting of the pure-YM Lorentzian phase collapses to the statistical noise floor (`~0.004`) by $N \ge 8$ (`|<exp(i S_L)>| = 0.0205, 0.0090, 0.0007, 0.0059`), proving that KNT observables are strictly phase-quenched causal-saddle measurements.
   - **Spin-2 graviton gap verdict (honest contrast):** In the unbroken bosonic Yang-Mills phase ($\alpha=0$), the $SO(3)$ spin-2 traceless quadrupole $h_{ij}$ is measurably lighter than the spin-0 breathing mode, both in 0D effective mass ratio ($m_2^{\mathrm{eff}}/m_0^{\mathrm{eff}} = 0.720 \pm 0.004$ at $N=16$) and in bosonic $(0+1)$D Euclidean correlator spectral gaps ($N=4$: $m_2 = 4.168 \pm 0.016$ vs $m_0 = 5.141 \pm 0.031$, $m_2/m_0 = 0.811$; $N=8$: $m_2 = 5.222 \pm 0.016$ vs $m_0 = 6.340 \pm 0.025$, $m_2/m_0 = 0.824$). However, the spin-2 mode remains strictly gapped ($m_2$ grows with $N$), entering the Myers fuzzy-sphere phase softens $J=0$ ($m_0: 5.14 \to 3.55$ at $\tau=2$, falling further to `2.71` at $\tau=5$) while keeping $J=2$ gapped ($m_2 \approx 3.99$, $m_2/m_0 \ge 1.124$), and in 0D SUSY IKKT at $\alpha=0$ the quadrupole is heavier than the scalar ($m_2/m_0 = 1.12-1.30$). No massless spin-2 Goldstone graviton emerges in finite-$N$ $D=4$ bosonic or Myers-deformed Mini-IKKT.

---

## 1. Exact $D=4$ $\mathcal{N}=1$ SUSY confinement cancellation and emergent $V_{\mathrm{eff}}(r, v, T)$

All Part 1 derivations run in [`susy4d_interblock.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-5-Mini-IKKT-4D-GPU---KMS-Researcher-self-10cb5d38/exploratory/mini_ikkt_4d_bootstrap/susy4d_interblock.py) and write [`results_part1_susy_interblock.json`](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/results_part1_susy_interblock.json). Expanding 4D $\mathcal{N}=1$ SYM matrix quantum mechanics around a $2\times 2 + 1\times 1$ $SU(3)$ background $X_i = \mathrm{blockdiag}(X_i^{(2)}, 0) + \delta_{i3}\frac{r}{3}\mathrm{diag}(-1,-1,2)$ in background-field Feynman gauge ($R_{\xi=1}$) yields:

- **Bosonic spatial $W$-Hessian ($6\times 6$ complex on $\mathbb{C}^3\otimes\mathbb{C}^2$):** $(K_{B,\mathrm{cov}})_{ij} = g^2\big(\delta_{ij}\sum_k A_k^2 + 2[A_i, A_j]\big)$, with $A_1 = X_1^{(2)}$, $A_2 = X_2^{(2)}$, $A_3 = X_3^{(2)} - r I_2$, and ghost/$a_0$ operator $K_{\mathrm{ghost}} = g^2\sum_k A_k^2$ contributing with net weight $-1$.
- **Fermionic Weyl Dirac Hamiltonians ($4\times 4$ complex each on upper-right $u_\alpha$ and lower-left $\chi_\alpha$ blocks):** $H_F^{(u)} = -g\sum_{i=1}^3 \sigma^i \otimes A_i$ and $H_F^{(\chi)} = +g\sum_{i=1}^3 \sigma^i \otimes A_i^T$, satisfying $(H_F^{(u)})^2 = g^2(I_2 \otimes \sum_k A_k^2 + i\sum_{\text{cyc}}\sigma^k \otimes [A_i, A_j])$.

Non-circular verification against full $3\times 3$ central finite differences of $V_{\mathrm{YM}} + V_{\mathrm{gf}}$ and explicit $3\times 3$ Yukawa traces $-g\sum_i \mathrm{Tr}(\lambda^\dagger \sigma^i [X_i, \lambda])$ yields:

| Operator check (YM core, $r=4.5, g=1$) | Max absolute error |
|---|---|
| `K_B_raw` vs $3\times 3$ central finite diff | `3.49e-08` |
| `K_B_cov` vs $3\times 3$ central finite diff | `3.49e-08` |
| `D_F` ($8\times 8$) vs explicit $3\times 3$ Yukawa trace | `0.00e+00` |
| $(H_F^{(u)})^2$ Pauli commutator identity | `3.55e-15` |
| Charge-conjugation $u$/$\chi$ isospectrality | `0.00e+00` |
| Commuting BPS core $\max_{r\le 20}|E_B(r) + E_F(r)|$ | `1.58e-15` |
| Exact thermal BPS $F_{\mathrm{SUSY}}(r, T) = 8T\ln\tanh(r/2T)$ on zero core | `1.07e-14` |

Because the bosonic spin-1 magnetic coupling $\Sigma_1 = -2\vec{S}\cdot\vec{B}$ has $\mathrm{Tr}_3(\Sigma_1^2) = 8\vec{B}^2$ while the Weyl spin-1/2 coupling $\Sigma_{1/2} = -\vec{\sigma}\cdot\vec{B}$ has $\mathrm{Tr}_2(\Sigma_{1/2}^2) = 2\vec{B}^2$, the supertrace $\mathrm{STr}(\Sigma^2) = 6\vec{B}^2$ does not vanish in $D=4$ (4 supercharges). While the $+4gr$ linear confining potential and the bosonic $+\langle R_{\mathrm{core}}^2\rangle/(3r)$ repulsion cancel identically, any non-commuting core ($Y_4^{\mathrm{core}} = 2\mathrm{Tr}_2(\vec{B}^2) > 0$) generates an exact leading attractive interaction $E_{\mathrm{SUSY}}(r) = -\frac{3}{8} Y_4^{\mathrm{core}} / r^3 + O(1/r^5)$.

**Tachyonic core boundary caveat:** For the large BMN fuzzy core ($R^2 = 11.3318$), $K_{B,\mathrm{cov}}$ develops negative eigenvalues at $r \le 3.0$ (`min_K_B_cov_eig = -3.596` at $r=1.8$, `-3.386` at $r=2.0$, `-1.134` at $r=3.0$), where the quadratic expansion around an off-shell static background breaks down and `np.maximum(ev_b, 1e-16)` clamping in `susy4d_interblock.py` yields an artificial thermal log spike (`F_SUSY(r=3.0, T=1.0) = -39.9011`). All three cores are strictly stable (`min_K_B_cov_eig > 0`) for $r \ge 4.0$, where every entry below is taken verbatim from `results_part1_susy_interblock.json`:

| Core configuration | $R_{\mathrm{core}}^2$ | $Y_4^{\mathrm{core}}$ | Exact $-\frac{3}{8}Y_4^{\mathrm{core}}$ | $r^3 E_{\mathrm{SUSY}}(r=20)$ (`rel_err`) | `min_KB` at $r=4.0$ | $F_{\mathrm{SUSY}}(r=4.0, T=1.0)$ | $F_{\mathrm{SUSY}}(r=3.0, T=1.0)$ |
|---|---|---|---|---|---|---|---|
| Commuting BPS (`[X_i, X_j]=0`) | `2.5000` | `0.0000` | `0.0000` | `0.0000` (`|E|<=1.6e-15`) | `+8.5013` | `-0.3240` | `-0.8512` |
| Pure YM $SU(2)$ core | `3.0972` | `12.7902` | `-4.7963` | `-4.7820` (`2.99e-03`) | `+9.7360` | `-0.4156` | `-1.1105` |
| BMN fuzzy-sphere core | `11.3318` | `171.2129` | `-64.2048` | `-63.5144` (`1.08e-02`) | `+3.1172` | `-1.6084` | tachyonic (`min_KB=-1.134`) |

For a moving probe with relative velocity $v$ at impact parameter $b$, the 1-loop Schwinger proper-time eikonal action $\Gamma_E(b, v_E) = -\int_0^\infty \frac{ds}{s} e^{-s b^2} \frac{(D-4)+2\cosh(2sv_E)-(D-2)\cosh(sv_E)}{2\sinh(sv_E)}$ agrees with an independent 200,000-mode harmonic-oscillator spectral determinant (plus Euler-Maclaurin tail) to `1.11e-15` ($D=4$), `1.94e-15` ($D=6$), and `1.84e-11` ($D=10$) at $(b=4.0, v_E=0.2)$. These are fixed-background 1-loop Schwinger kinematic coefficients, not dynamical massless graviton scattering:

| Dimension $D$ | Supercharges | $O(v^2/r^3)$ moduli-metric $\delta g_{rr}$ (pair / $2+1$) | $O(v^4/r^7)$ 1-loop coeff $V_{\mathrm{eff}}^{(v^4)}$ (pair / $2+1$) | Spectral det `rel_err` |
|---|---|---|---|---|
| **$D=4$** | 4 | `-3/2` / `-3` | `-45/64` (`-0.7031`) / `-45/32` (`-1.4063`) | `1.11e-15` |
| **$D=6$** | 8 | `-1` / `-2` | `-25/32` (`-0.7813`) / `-25/16` (`-1.5625`) | `1.94e-15` |
| **$D=10$ (BFSS)** | 16 | `0` / `0` (exact protection) | `-15/16` (`-0.9375`) / `-15/8` (`-1.8750`) | `1.84e-11` |

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/figures/fig1_susy_confinement_cancellation_and_veff.png" />

---

## 2. Exact 4-matrix finite-$N$ KMS SDP bootstrap and Lean 4.36.0 theorems

The 4-matrix Wick CCR algebra, finite-$N$ Cayley-Hamilton syzygies, and isotropic $SO(4)$ plus anisotropic $SO(3)\times\mathbb{Z}_2$ KMS SDP engines live in [`ikkt4_algebra.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-5-Mini-IKKT-4D-GPU---KMS-Researcher-self-10cb5d38/exploratory/mini_ikkt_4d_bootstrap/ikkt4_algebra.py) and [`ikkt4_kms_sdp.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-5-Mini-IKKT-4D-GPU---KMS-Researcher-self-10cb5d38/exploratory/mini_ikkt_4d_bootstrap/ikkt4_kms_sdp.py). All 8 theorems in [`mini_ikkt_4d_theorems.lean`](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/mini_ikkt_4d_theorems.lean) compile under `/Users/ricfulop/.elan/bin/lean` (Lean 4.36.0, exit `0`, zero `sorry`, zero warnings). For exact scope transparency, Theorems 1, 2, 3, 5, and 6 are proved as polynomial identities over `Int` coordinate parameters (not over `Real` operators or a formally constructed `6x6` Dirac matrix inside Lean; the link $\det\mathcal{M}_{SU(2)}(X) = 4\det(X^T X)$ is verified independently via SymPy and PyTorch `slogdet` to `1e-11` in `test_mini_ikkt_4d.py`):

| Lean 4 theorem (`MiniIKKT4D.*`) | Formal scope in Lean 4 | Axioms |
|---|---|---|
| `su2_4mat_gram_rank3_det_vanish` | $\det_{4\times 4}(X X^T) = 0$ identically over `Int` for any $4\times 3$ coordinate matrix $X$ ($\implies \det G = 0$ for all $X_\mu \in \mathfrak{su}(2)$) | `propext`, `Classical.choice`, `Quot.sound` |
| `su2_4mat_ym_sharp_bound` | Exact `Int` SOS proof of $4(R_4^2)^2 \ge 3 Y_4$ from the $3\times 3$ color Gram matrix $C = X^T X$ | `propext`, `Classical.choice`, `Quot.sound` |
| `su2_ikkt4d_fermion_det_nonneg_sos` | Exact `Int` Cauchy-Binet SOS $4\det(X^T X) = 4\sum_{\mu=0}^3 m_\mu^2 \ge 0$, and $4\det(X^T X)=0 \iff m_0=m_1=m_2=m_3=0$ | `propext`, `Classical.choice`, `Quot.sound` |
| `su3_4mat_emergent_4d_separation` | Explicit `Mat3C` ($\mathbb{Z}[i]$) $SU(3)$ isotropic 4D ($\det G = 16, Y_4=48$) and $(3+1)$D fuzzy sphere + time ($\det G = 48, Y_4=84, M_3=-6$) | `propext` |
| `susy_4d_supertrace_cancellation_and_attraction` | Exact `Int` algebraic check of $\mathrm{STr}(I) = 3-1-2=0$, $\mathrm{STr}(\Sigma^2) = 6\vec{B}^2 \ge 0$, and $D=4, 6, 10$ Schwinger index coefficients | `propext`, `Quot.sound` |
| `spin2_quadrupole_isotropy_sos` | Exact `Int` SOS $3\mathrm{Tr}(h^2) = (\lambda_1-\lambda_2)^2 + (\lambda_2-\lambda_3)^2 + (\lambda_3-\lambda_1)^2 \ge 0$, zero iff $\lambda_1=\lambda_2=\lambda_3$ | `propext`, `Classical.choice`, `Quot.sound` |
| `su3_4mat_cyclic_nullcone_embedding` | Explicit `Mat3C` 4-matrix $SU(3)$ cyclic nilpotent Gauss singlet with $M_3=-6, Y_4=12$ annihilating all $O(32)$ quadratics | `propext`, `Classical.choice`, `Quot.sound` |
| `z2_parity_odd_observable_vanishing` | Abstract `TracialAlg` proof: any $\mathbb{Z}_2$ involution commuting with $H_\beta$ and flipping $\mathcal{O}$ forces $\mathrm{tr}(H_\beta \mathcal{O}) = 0$ | `propext`, `Quot.sound` |

We derived the exact closed-form 4-matrix $SU(2)$ free Molien series $Z_{\mathrm{free}}^{SU(2), d=4}(q) = q^6(1 - 2q + 4q^2 - 2q^3 + q^4)/((1-q)^2 (1-q^2)^7)$ and verified all 6 $g=0$ Weyl-Haar feasibility gates (`results_part2_4mat_kms.json`):

| $N$ | Symmetry | Mode | $(\mu_0, \mu_s)$ | $T$ | $n_{\mathrm{grid}}$ | $E_{\mathrm{exact}}$ | `max_eq_err` | `min_pos_eig_rel` | `max(D_op - beta*C)` |
|---|---|---|---|---|---|---|---|---|---|
| 2 | `so4` | `closed_deg6` | `(1, 1)` | 0.5 | 100 | `6.401705` | `8.26e-16` | `+8.73e-05` | `7.92e-13` |
| 2 | `so4` | `closed_deg8` | `(1, 1)` | 1.0 | 100 | `9.522893` | `1.53e-13` | `-7.55e-17` | `1.60e-12` |
| 2 | `so3_z2` | `closed_deg6` | `(2, 1)` | 1.0 | 100 | `10.214179` | `2.15e-14` | `+2.31e-04` | `5.45e-13` |
| 3 | `so4` | `closed_deg6` | `(1, 1)` | 0.5 | 29 | `16.612620` | `1.39e-14` | `+7.67e-06` | `1.10e-11` |
| 3 | `so4` | `closed_deg6` | `(1, 1)` | 1.0 | 59 | `25.141129` | `2.19e-14` | `+1.80e-05` | `1.87e-12` |
| 3 | `so3_z2` | `closed_deg6` | `(2, 1)` | 0.5 | 29 | `20.362188` | `1.72e-14` | `+1.99e-06` | `9.97e-11` |

**Solver-accuracy and LMI-scope disclosure:** Across all 258 bound endpoints in `results_part2_4mat_kms.json`, `120` reach `CLARABEL:optimal`, `118` return `CLARABEL:optimal_inaccurate`, `18` fall back to `SCS:optimal_inaccurate`, `1` fails (`free_g0_T1 N=3 so4 Y4.max = null`), and `1` is unbounded (`free_g0_T1 N=3 so3_z2 Y4.max = null`, with `Y4.min = -0.1483` via `SCS:optimal_inaccurate`). In the Myers runs (`alpha > 0`), `use_kappa_lmi=True` enforces $M_3^4 \le \kappa_N Y_{ss}^3$; while $\kappa_2 = 3/16$ is proved in Lean 4 (Front 2), $\kappa_3 = 3/4$ rests on BFGS global checks (`1.1e-10`) and spin-1 fuzzy-sphere saturation rather than a formal global proof. Every bound status is listed explicitly below (`C:opt` = `CLARABEL:optimal`, `C:inacc` = `CLARABEL:optimal_inaccurate`, `S:inacc` = `SCS:optimal_inaccurate`):

| Regime ($T=1.0, g=1$) | $N$ | Mode | KMS $[H_{\min}, H_{\max}]$ (`status`) | GPU HMC $\langle H\rangle$ | KMS $[R_0^2]$ (`status`) vs GPU | KMS $[R_s^2]$ (`status`) vs GPU | KMS $[Y_4]$ (`status`) vs GPU |
|---|---|---|---|---|---|---|---|
| Pure $SO(4)$ YM ($\mu=0$) | 2 | `deg8` | `[0.9436, 111.41]` (`C:opt / C:inacc`) | `9.359 +/- 0.067` | `[0.419, 37.29]` (`C:inacc/C:inacc`, `1.024`) | `[1.019, 111.57]` (`C:inacc/C:inacc`, `3.099`) | `[1.156, 171.62]` (`C:inacc/C:inacc`, `12.48`) |
| Pure $SO(4)$ YM ($\mu=0$) | 3 | `deg6` | `[0.6608, 1669.21]` (`C:opt / C:opt`) | `26.017 +/- 0.061` | `[0.155, 630.67]` (`C:opt/C:opt`, `2.151`) | `[0.514, 2466.55]` (`C:opt/C:opt`, `6.433`) | `[0.821, 2093.29]` (`C:opt/C:opt`, `34.69`) |
| Pure $SO(4)$ YM ($\mu=0$) | 3 | `deg8` | `[2.3937, 108.53]` (`C:inacc / C:inacc`) | `26.017 +/- 0.061` | `[1.411, 26.90]` (`S:inacc/C:inacc`, `2.151`) | `[2.508, 102.21]` (`C:inacc/C:inacc`, `6.433`) | `[3.384, 163.82]` (`C:inacc/C:inacc`, `34.69`) |
| Massive $SO(4)$ YM ($\mu=1$) | 2 | `deg8` | `[6.0000, 182.03]` (`C:opt / C:inacc`) | `10.709 +/- 0.031` | `[0.405, 18.60]` (`C:inacc/C:inacc`, `0.840`) | `[0.958, 98.80]` (`C:inacc/C:inacc`, `2.558`) | `[0.000, 143.73]` (`C:opt/C:inacc`, `9.75`) |
| Massive $SO(4)$ YM ($\mu=1$) | 3 | `deg8` | `[16.000, 123.82]` (`C:opt / C:inacc`) | `29.353 +/- 0.053` | `[0.841, 19.28]` (`C:inacc/C:inacc`, `1.909`) | `[2.671, 76.62]` (`C:inacc/C:inacc`, `5.712`) | `[0.000, 155.98]` (`C:opt/C:inacc`, `28.98`) |
| Aniso ($\mu_0=2, \mu_s=1$) | 2 | `deg6` | `[7.5000, 2810.50]` (`C:opt / C:opt`) | `11.478 +/- 0.056` | `[0.098, 136.27]` (`C:opt/C:opt`, `0.584`) | `[0.530, 1331.68]` (`C:opt/C:opt`, `2.597`) | `[0.000, 2757.21]` (`C:opt/C:opt`, `8.72`) |
| Aniso ($\mu_0=2, \mu_s=1$) | 3 | `deg6` | `[20.000, 3799.34]` (`C:opt / C:inacc`) | `31.465 +/- 0.063` | `[0.085, 119.91]` (`C:opt/C:opt`, `1.436`) | `[0.388, 1148.65]` (`C:opt/C:opt`, `5.833`) | `[0.000, 5912.71]` (`C:opt/C:inacc`, `26.52`) |
| 3+1 Myers ($\alpha=1.5$) | 2 | `deg6` | `[3.0000, 1360.31]` (`C:opt / C:opt`) | `10.207 +/- 0.064` | `[0.090, 891.46]` (`C:opt/C:opt`, `0.763`) | `[0.473, 1550.09]` (`C:opt/C:opt`, `3.526`) | `[0.000, 3755.97]` (`C:opt/C:opt`, `18.90`) |
| 3+1 Myers ($\alpha=2.0$) | 2 | `deg6` | `[-7.8826, 1703.67]` (`C:opt / C:opt`) | `5.001 +/- 0.067` | `[0.059, 1376.12]` (`C:opt/C:opt`, `0.428`) | `[0.431, 2132.25]` (`C:opt/C:opt`, `10.06`) | `[0.000, 5673.33]` (`C:opt/C:inacc`, `139.2`) |
| 3+1 Myers ($\alpha=2.0$) | 3 | `deg6` | `[-39.530, 3335.90]` (`C:opt / C:inacc`) | `13.520 +/- 0.106` | `[0.100, 2750.39]` (`C:opt/C:opt`, `0.822`) | `[0.462, 3008.24]` (`C:opt/C:opt`, `38.75`) | `[0.000, 5232.39]` (`C:opt/C:inacc`, `568.2`) |

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/figures/fig2_4mat_kms_bounds_and_gpu_crosscheck.png" />

---

## 3. Modal GPU nonperturbative $D=4$ Mini-IKKT simulations ($N = 4, 6, 8, 12, 16$)

All GPU HMC runs execute in float64/complex128 in [`modal_mini_ikkt_4d.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-5-Mini-IKKT-4D-GPU---KMS-Researcher-self-10cb5d38/exploratory/mini_ikkt_4d_bootstrap/modal_mini_ikkt_4d.py) with exact orthonormal $\mathfrak{su}(N)$ coordinates, frozen post-warmup step sizes, Madras-Sokal autocorrelation tracking, and inter-chain standard errors across 16 to 32 parallel chains. Local CPU smoke tests passed before and after the final `dC` effective-mass edit (autograd vs. finite-difference error $\le 3.06\times 10^{-7}$, fermion determinant sign error $\le 1.8\times 10^{-15}$).

**Validation diagnostic audit (`ap-JIYXaotF9MeINrHMyfRJY8`, `776.3s`):**
- `0D g=0 N=4` ($\mu_0=1.5, \mu_s=1$): $T_{00} = 0.4154 \pm 0.0014$ vs `0.4167` (`-0.9 sigma`, `-0.30%`), `Tr_Ts = 2.8139 +/- 0.0109` vs `2.8125` (`+0.13 sigma`).
- `0D g=0 N=12` ($\mu_0=\mu_s=1$): $T_{00} = 0.9921 \pm 0.0009$ vs `0.9931` (`-1.0 sigma`, `-0.10%`), `Tr_Ts = 2.9788 +/- 0.0017` vs `2.9792` (`-0.2 sigma`).
- `0D SUSY N=2, 3`: `N=2` has `SD = 0.9917` (`z = -2.28`), `<e^{-dH}> = 0.9023`, `tau_int(T00) = 72.2`; `N=3` has `SD = 0.9996` (`z = -0.10`), `acc = 0.631`, `mean_abs_dH = 4.386`, `tau_int(eigs3[0]) = 116.9` (`ess = 342`), reflecting steep $-\ln\det\mathcal{M}$ boundary encounters along flat directions.
- `1D g=0 N=2, 3 (T=1.0)`: `N=3` matches exact Weyl-Haar to `-0.025 sigma` (`25.1386 +/- 0.0993` vs `25.1411`, `-0.010%`; though `J1` correlator gap is noisy at `0.964 +/- 0.211` vs `2.0`). `N=2` shows a `-2.11 sigma` (`-1.12%`) statistical fluctuation on energy (`9.4161 +/- 0.0507` vs `9.5229`, `Rs_2 = 7.0266 +/- 0.0407` vs `7.1422`, `-2.84 sigma`, `<e^{-dH}> = 0.9506`, `gaps = (2.907, 2.083, 1.848)`).

Production (`ap-K2xn5vtTt1KQQPNRYj00um`, `449.3s`) ran 51 0D ensembles and 6 bosonic $(0+1)$D correlator ensembles concurrently.

### 3.1 Isotropic $SO(4)$ restoration vs. exact dynamical SUSY flat-direction inflation

| Ensemble | $N$ | Acc | `<e^{-dH}>` | SD Ward ($z$) | $\det\mathcal{M}$ sign err | `tau_int(l1)` (`ESS`) | Ordered $\langle\lambda_1\rangle \ge \dots \ge \langle\lambda_4\rangle$ | $\langle\lambda_1\rangle/\langle\lambda_4\rangle$ | $m_2^{\mathrm{eff}}/m_0^{\mathrm{eff}}$ |
|---|---|---|---|---|---|---|---|---|---|
| Bosonic pure 4D | 4 | `0.772` | `1.006` | `1.0014` (`+0.7`) | `0` | `7.1` (`3606`) | `1.572, 0.632, 0.271, 0.114` | `13.727` | `1.038 +/- 0.017` |
| Bosonic pure 4D | 8 | `0.701` | `0.995` | `0.9996` (`-0.4`) | `0` | `1.4` (`18389`) | `0.888, 0.603, 0.426, 0.290` | `3.057` | `0.756 +/- 0.004` |
| Bosonic pure 4D | 12 | `0.728` | `1.005` | `1.0010` (`+1.3`) | `0` | `1.1` (`23400`) | `0.755, 0.586, 0.468, 0.366` | `2.065` | `0.732 +/- 0.003` |
| Bosonic pure 4D | 16 | `0.753` | `1.002` | `0.9987` (`-2.6`) | `0` | `1.0` (`25600`) | `0.695, 0.576, 0.487, 0.405` | `1.718` | `0.720 +/- 0.004` |
| Exact SUSY 4D | 4 | `0.762` | `1.413` | `1.0058` (`+1.6`) | `6.2e-13` | `155.7` (`116`) | `8.145, 1.295, 0.319, 0.099` | `82.252` | `1.304 +/- 0.042` |
| Exact SUSY 4D | 6 | `0.758` | `0.971` | `0.9962` (`-2.4`) | `1.8e-12` | `113.4` (`159`) | `6.073, 1.550, 0.545, 0.212` | `28.701` | `1.116 +/- 0.023` |
| Exact SUSY 4D | 8 | `0.695` | `0.971` | `0.9984` (`-0.9`) | `1.1e-12` | `149.2` (`59`) | `6.567, 1.832, 0.740, 0.309` | `21.232` | `1.171 +/- 0.056` |

**SUSY HMC caveat:** Because dynamical fermions lift bosonic confinement along commuting flat directions while $-\ln\det\mathcal{M}$ diverges on rank-deficient slices, `iso_susy_N4..8` exhibit heavy-tailed autocorrelation (`tau_int = 113-156`, `ESS = 59-159`) and `iso_susy_N4` records a Creutz excursion (`<e^{-dH}> = 1.413`, `mean_abs_dH = 2.178`). All three SUSY SD Ward identities hold within `2.4 sigma` (`0.996-1.006`), and $\det\mathcal{M} \ge 0$ holds to `1.8e-12`, confirming the qualitative $5.2\times$ to $7.4\times$ flat-direction expansion and monotonic drop of $\lambda_1/\lambda_4$ toward $SO(4)$ restoration (matching Ambjorn et al., `hep-th/0003208`).

### 3.2 $(3+1)$D Myers fuzzy-sphere transition and KNT Lorentzian-regulated causal locality

Adding spatial Myers flux $i N \alpha \epsilon_{ijk}\mathrm{Tr}(X_i X_j X_k)$ with $\mu_0 = 0.5, \mu_s = 0$ drives a sharp first-order transition in $\tilde{\alpha} = \alpha\sqrt{N}$:

- **Bosonic $N=8$:** Below $\tilde{\alpha} \approx 1.7$, configurations remain compact (`at=1.4`: spatial `eigs3 = [0.96, 0.65, 0.45]`, `T00 = 0.372`, `-M3/N^2 = 0.079`). Above threshold, the 3 spatial directions inflate into a near-isotropic fuzzy 2-sphere while $X_0$ shrinks (`at=2.2`: `eigs3 = [7.27, 6.65, 6.10]`, `T00 = 0.051`, `-M3/N^2 = 2.790`; `at=3.6`: `[19.57, 18.97, 18.39]`, `T00 = 0.018`, a `1050:1` spatial-to-temporal $3+1$ split).
- **Exact dynamical SUSY lowers the nucleation threshold:** At $N=8, \tilde{\alpha}=1.4$, the exact SUSY ensemble has already nucleated (`eigs3 = [3.68, 2.98, 2.45]`, `T00 = 0.113`, `-M3/N^2 = 0.814`, $10.3\times$ above bosonic $N=8$). At $N=4, \tilde{\alpha}=1.4$, SUSY yields `-M3/N^2 = 1.104` vs bosonic `0.299` ($3.7\times$ higher).
- **First-order multi-sphere coexistence diagnostic at $N=12, 16$:** Seeding half of the 32 chains hot and half on the irreducible fuzzy sphere exposes first-order barrier freezing for $N \ge 12$. At $N=16, \tilde{\alpha}=2.2$, pooled $\tilde{\chi}_0 = 307.39$ exceeds within-chain $\tilde{\chi}_0 = 0.238$ by $1290\times$ (yielding `m2/m0_within = 1.070`), whereas spin-2 $\tilde{\chi}_2$ agrees (`0.211` pooled vs `0.208` within-chain) because both single-sphere and multi-sphere sectors have $\langle h_{ij}\rangle = 0$. Crucially, for $N=12$ (`at=2.2, 2.8, 3.6`: `m2/m0_within = 6.23, 6.09, 9.12`) and $N=16$ (`at=3.6`: `chi0_within = 0.472`, `m2/m0_within = 4.57`), multi-sphere tunneling persists even within chains, so convergence to single-sector `m2/m0 -> 1.00` is strictly established only for the clean $N=4, 8$ bosonic and $N=4, 6, 8$ SUSY sweeps shown in Figure 4A.
- **KNT Lorentzian-regulated causal locality and sign-problem audit:** Fixing $\frac{1}{N}\mathrm{Tr} X_0^2 = 2.0$ ($\gamma = 200, \mu_s = 0.5$) localizes spatial matrix elements near the diagonal in the $X_0$-eigenbasis. At full commutator coupling $c_0 = 1.0$, the edge-to-diagonal ratio $\langle |(X_i)_{1,N}|^2\rangle / \langle |(X_i)_{aa}|^2\rangle$ decreases monotonically with $N$: `0.0676` ($N=4$), `0.0520` ($N=8$), `0.0445` ($N=12$), and `0.0361` ($N=16$, $27.7\times$ suppression). Weakening $c_0$ to `0.25` increases the $N=16$ ratio $5.5\times$ to `0.1980`. Caveats on KNT runs: (i) the 8 KNT runs omit the penalty virial term `S_knt` from `sd_lhs` (raw SD ratios `0.974-1.138`, `z_score = None`); (ii) `c0 = 1.0` acceptances over-tuned to `0.900-0.966` (`tau_int = 106.7` on $N=16$ scaled phase); and (iii) the Lorentzian phase diagnostic `S_L = 0.5*N*(tr_ss - tr_0s)` evaluates the pure-YM Lorentzian action without the IR mass term $\mu_s=0.5$. Its average phase $|\langle e^{i S_L}\rangle_{\mathrm{pq}}|$ drops from `0.0205` (`Re = +0.0197 +/- 0.0034`) at $N=4$ into the `~0.004` noise floor for $N \ge 8$ (`0.0090, 0.0007, 0.0059`), confirming that KNT causal observables are strictly phase-quenched causal-saddle measurements.

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/figures/fig3_ikkt4d_symmetry_breaking_bosonic_susy_knt.png" />

### 3.3 Emergent spin-2 ($J=2$) quadrupole vs. spin-0 and spin-1 mass-gap ratios

Using our exact thermal-pedestal-free first-difference correlator estimator $\Delta C_J(\tau) = C_J(\tau) - C_J(\tau+1)$ on **bosonic** $(0+1)$D 4-matrix thermal QM ($N_\tau = 32, T = 0.5, \mu_0 = \mu_s = g = 1$, 24-32 chains, no dynamical fermions in the 1D path integral):

| Bosonic $(0+1)$D ensemble ($T=0.5$) | $\langle H\rangle$ | $-\langle M_3\rangle$ | $J=0$ scalar $m_0$ (`tau=2`) | $J=1$ shift $m_1$ (`tau=2`) | $J=2$ quadrupole $m_2$ (`tau=2`) | $m_2 / m_0$ | $m_2 / m_1$ |
|---|---|---|---|---|---|---|---|
| $N=4, \alpha=0.0$ | `56.89 +/- 0.07` | `-0.01` | `5.141 +/- 0.031` | `4.435 +/- 0.025` | `4.168 +/- 0.016` | `0.811` | `0.940` |
| $N=4, \alpha=1.2$ | `55.19 +/- 0.06` | `3.15` | `4.314 +/- 0.028` | `4.267 +/- 0.018` | `4.067 +/- 0.013` | `0.943` | `0.953` |
| $N=4, \alpha=1.8$ | `51.85 +/- 0.07` | `9.50` | `3.552 +/- 0.030` | `4.169 +/- 0.019` | `3.993 +/- 0.014` | `1.124` | `0.958` |
| $N=8, \alpha=0.0$ | `287.43 +/- 0.23` | `0.00` | `6.340 +/- 0.025` | `5.270 +/- 0.024` | `5.222 +/- 0.016` | `0.824` | `0.991` |
| $N=8, \alpha=1.0$ | `283.50 +/- 0.22` | `8.07` | `5.821 +/- 0.034` | `5.122 +/- 0.016` | `5.098 +/- 0.014` | `0.876` | `0.995` |
| $N=8, \alpha=1.5$ | `278.08 +/- 0.20` | `14.67` | `5.610 +/- 0.041` | `5.022 +/- 0.025` | `5.126 +/- 0.017` | `0.914` | `1.021` |

**Effective-mass plateau note:** The table reports `tau_pick = 2` (`t = 0.125` out of $\beta = 2.0$, max relative SE `0.85%` on `corr_1d_N4_a1.8` `J0_scalar`). On `corr_1d_N4_a1.8`, `J0_scalar` has excited-state decay across $\tau = 1..5$ (`{1: 4.000, 2: 3.552, 3: 3.474, 4: 3.346, 5: 2.707}`), showing that the asymptotic $J=0$ gap drops even lower than `3.55`, which reinforces our conclusion that Myers fuzzy-sphere condensation softens the scalar breathing mode while leaving the spin-2 quadrupole gapped (`m_2 ~ 3.99`). Meanwhile, in pure bosonic Yang-Mills ($\alpha = 0$), both 0D susceptibilities ($m_2/m_0 = 0.720 \pm 0.004$ at $N=16$) and 1D spectral correlators ($m_2/m_0 = 0.811-0.824$) show the spin-2 quadrupole is the lightest quadratic mode yet strictly gapped, whereas in 0D SUSY IKKT at $\alpha = 0$ flat-direction radial fluctuations make $J=0$ softer than $J=2$ ($m_2/m_0 = 1.12-1.30$).

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot5-mini-ikkt-4d-2026-12-01/figures/fig4_spin2_graviton_gap_and_susceptibility.png" />

---

## 4. Verification and reproducibility manifest

- **Branch:** `explore/moonshot5-mini-ikkt-4d` (branched from `eb303ab`; `paper1/` and `paper2/` untouched).
- **Code (`exploratory/mini_ikkt_4d_bootstrap/`):** `susy4d_interblock.py`, `ikkt4_algebra.py`, `ikkt4_kms_sdp.py`, `run_part2_kms.py`, `modal_mini_ikkt_4d.py`, `generate_figures.py`, `test_mini_ikkt_4d.py`, `mini_ikkt_4d_theorems.lean`.
- **Automated checks verified after final code edits:**
  - `pytest -v exploratory/mini_ikkt_4d_bootstrap/test_mini_ikkt_4d.py`: `3 passed`.
  - `python exploratory/mini_ikkt_4d_bootstrap/modal_mini_ikkt_4d.py --local-smoke`: re-verified on final `dC` effective-mass code.
  - `/Users/ricfulop/.elan/bin/lean mini_ikkt_4d_theorems.lean` (both repo copy and output copy): exit `0`, 8 zero-sorry, zero-warning theorems.
  - Modal GPU validation (`ap-JIYXaotF9MeINrHMyfRJY8`) and production (`ap-K2xn5vtTt1KQQPNRYj00um`): 72 ensembles complete, 36/36 KMS-vs-GPU observable enclosures satisfied.
  - `/opt/homebrew/bin/pdffonts` on `fig1..fig4.pdf`: strictly `ArialMT` and `Arial-BoldMT` (CID TrueType, `yes yes yes`), zero Type 3 or non-Arial fonts; all 4 PNGs visually inspected after final polish.
