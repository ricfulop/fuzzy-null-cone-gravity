# Discovery Front 2: Finite-$N$ Gauged 3-Matrix Yang–Mills / BMN Fuzzy-Sphere Thermal KMS Bootstrap & Exact $SU(2)$ Diagonalization

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/results_3mat_bmn_kms.json" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/results_su2_3mat_ed.json" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/bmn3_su2_su3_theorems.lean" />
<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/decisions.tsv" />

## Executive Summary

We extended the finite-$N$ gauged thermal KMS semidefinite bootstrap from 1- and 2-matrix quantum mechanics to the holographic 3-matrix Yang–Mills / BMN fuzzy-sphere Hamiltonian on traceless Hermitian $N \times N$ matrices ($N = 2, 3$):
$$H = \frac{1}{2}\sum_{i=1}^3 \mathrm{Tr}(P_i^2) + \frac{\mu^2}{2}\sum_{i=1}^3 \mathrm{Tr}(X_i^2) - \frac{g^2}{4}\sum_{i,j=1}^3 \mathrm{Tr}([X_i, X_j]^2) + i \alpha \sum_{i,j,k=1}^3 \epsilon_{ijk}\mathrm{Tr}(X_i X_j X_k),$$
with $M_3 \equiv i\epsilon_{ijk}\mathrm{Tr}(X_i X_j X_k) = 3i\,\mathrm{Tr}(X_1[X_2, X_3])$, $R^2 \equiv \sum_i \mathrm{Tr}(X_i^2)$, and $Y_4 \equiv -\sum_{i,j}\mathrm{Tr}([X_i, X_j]^2)$. At $\alpha = g\mu$, the classical BPS minimum is the exact $N \times N$ fuzzy sphere $X_k = (\mu/g) J_k^{(N)}$ ($V = 0$, $R^2 = (\mu/g)^2 C_J$, $M_3 = -(\mu/g)^3 C_J$, $Y_4 = 2(\mu/g)^4 C_J$, $C_J = N(N^2-1)/4$).

Key verified findings:
1. **Exact Finite-$N$ 3-Matrix Algebraic & Lean 4 Theorems:** We proved and machine-checked in Lean 4.36.0 (`6` theorems, zero `sorry`, exit `0`) plus differential-operator `pytest` (`3/3` passed in `4.37s`) that:
   - For $N=2$, $M_3^2 = 18\det G_{XX}$ holds identically and $M_3^4 \le \kappa_2 Y_4^3$ with $\kappa_2 = \tfrac{3}{16}$ (`su2_myers_det_syzygy`, `su2_myers_ym_sharp_bounds`).
   - For $N=3$, $M_3^4 \le \kappa_3 Y_4^3$ rises by $4\times$ to $\kappa_3 = \tfrac{3}{4}$ (`su3_fuzzy_sphere_separates_from_su2` on spin-1 $S^2_{N=3}$: $R^2=6, Y_4=12, M_3=-6$), whereas at $N=\infty$, $\kappa_\infty = \infty$ leaves $|\alpha| > g\mu$ classically unbounded below.
   - Single-letter $N=3$ Cayley–Hamilton traces miss the exact 8-term degree-6 $M_3^2$ syzygy by residual `35.55`; adding quadratic composite traceless blocks ($M_u M_v - \tfrac{1}{3}\mathrm{Tr}(M_u M_v)I_3$ and $[M_u, M_v]$) inside $P_3(A, B, C)$ raises degree-6 rank (`208 -> 210`) and closes the identity to `3.54e-13` (`su3_3mat_m3_syzygy_exact_instances`).
   - Cyclic nilpotents $A_1 = i E_{12}, A_2 = E_{23}, A_3 = E_{31}$ give a 3-matrix $SU(3)$ Gauss singlet annihilating all $O(24)$ quadratics while carrying nonzero occupation `N_tot = 3`, $M_3 = -6$, and $Y_4 = 12$ (`su3_3mat_cyclic_nullcone_counterexample`).
2. **Non-Circular $SU(2)$ 3-Matrix Exact Diagonalization (`99,124` states, $J \le 18$, $N_{\text{cut}}=32$, plus $J=0$ $N_{\text{cut}}=52$):** Across free ($g=0$), Pure Yang–Mills ($\mu=0, g=1$: $E_0 = 5.18674185$, virial residual `9.15e-14`), and BMN ($\mu=1, g=1, \alpha \in [0, 2.0]$), ED reproduces the exact Molien series $Z_{\text{free}}^{SU(2)} = q^{9/2}(1+q^3)/(1-q^2)^6$ to `0.00e+00` (`T=0.25`) and `1.31e-15` (`T=0.50`), reveals the full-$J$ thermal excitation branch (almost doubling $E(T)$ over $J=0$ alone), captures Pure YM equipartition ($C_V \to 4.113$ vs classical `4.5`), and maps the fuzzy-sphere nucleation crossover ($\alpha_c \approx 1.6$) and thermal melting with latent-heat peak $C_V(T=2.0, \alpha=2.0) = 4.8645 > 4.5$.
3. **Certified 3-Matrix KMS + Gauss-Law + Finite-$N$ CH SDP Bootstrap:** After fixing three structural pitfalls uncovered during testing—(i) removing $A_3$-canonicalized `CH4 * uv1` multiplication that falsely killed `M3`, (ii) keeping degree-3 $P$-containing operators out of degree-6 KMS blocks to avoid unconstrained deg-7/8 variables, and (iii) replacing dense SVD with exact orthogonal time-reversal pre-reduction `P_TR` plus sparse deduplication—all 6 exact $g=0$ feasibility gates pass (`max_eq_err <= 9.78e-13`, `min_pos_eig >= -1.80e-14`, `max(D_op - beta*C) <= 1.00e-11`), $O(3D)$ coset blowup collapses by up to $97.3\times$ (`1284.71 -> 13.1984` for $N=2$ `CLARABEL:optimal`), Pure YM `N=3` tightens $12.8\times$ (`1292.13 -> 100.94` with $H_{\min}$ lifted `0.4646 -> 1.6486`), and BMN `closed_deg8 + kappa_lmi` certifies `CLARABEL:optimal` enclosures on `11/12` $N=2,3$ solves at $\alpha = 1.5, 2.0$ while separating $N=2$ ($H_{\min} = -9.383$) from $N=3$ ($H_{\min} = -43.530$) at $\alpha = 2.0$.
4. **Emergent $SU(3)$ $2\times 2 + 1\times 1$ Inter-Block Interaction:** On the exact verified $W$-boson transverse Hessian (`max diff vs 3x3 finite-diff = 2.41e-8`), separating a $1\times 1$ probe from the $SU(2)$ core produces unbroken bosonic linear confinement ($4gr$) plus a positive $1/r$ quantum zero-point shift ($\Delta V_{\text{ZPE}} \to \langle R_{\text{core}}^2 \rangle / (3r) = 1.032 / r$), short-range paramagnetic Zeeman softening for the fuzzy-sphere core ($r=3.0$ dip to $+0.278$), and a short-range thermal entropic attraction at $T=1.0$ ($\Delta F_W = -1.50$ at $r=2.0$).

---

## 1. Exact Finite-$N$ 3-Matrix Obstructions & Lean 4 Verification

All algebraic derivations live in [`bmn3_algebra.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/6f63e6ee-e5ba-4479-a9db-cb6c923bab33/subagent-3-Matrix-BMN-Thermal-KMS-Researcher-sprint-worker-ffc3f7fd/exploratory/bmn_3mat_kms_bootstrap/bmn3_algebra.py) and are formally proved in [`bmn3_su2_su3_theorems.lean`](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/bmn3_su2_su3_theorems.lean), compiled with `/Users/ricfulop/.elan/bin/lean` (Lean 4.36.0, exit code `0`, zero `sorry`, zero warnings):

| Lean 4 Theorem | Mathematical Content | Axioms |
|---|---|---|
| `BMN3Theorems.su2_myers_det_syzygy` | Exact identity $36(\det M)^2 = 6(R^2)^3 - 18 R^2\,\mathrm{Tr}(G^2) + 12\,\mathrm{Tr}(G^3)$ ($\implies M_3^2 = 18\det G_{XX}$) for $N=2$ | `propext`, `Classical.choice`, `Quot.sound` |
| `BMN3Theorems.su2_myers_ym_sharp_bounds` | Sum-of-squares proofs of $4(R^2)^2 \ge 3 Y_4$, $R^2 Y_4 \ge 2 M_3^2$, and $3 Y_4^3 \ge 16 M_3^4$ ($\kappa_2 = 3/16$) | `propext`, `Classical.choice`, `Quot.sound` |
| `BMN3Theorems.su3_fuzzy_sphere_separates_from_su2` | Spin-1 $S^2_{N=3}$ matrices $L_1, L_2, L_3$ satisfy $[L_i, L_j] = i\epsilon_{ijk} L_k$, $R^2=6, Y_4=12, M_3=-6$, violating $16 M_3^4 \le 3 Y_4^3$ by $4:1$ ($20736 > 5184$) | `propext`, `Classical.choice`, `Quot.sound` |
| `BMN3Theorems.su3_3mat_cyclic_nullcone_counterexample` | Cyclic $A_1=iE_{12}, A_2=E_{23}, A_3=E_{31}$ satisfies exact Gauss $G=0$, $N_{\text{tot}}=3$, all six $\mathrm{Tr}(A_i A_j)=0$, yet $M_3=-6, Y_4=12$ | `propext`, `Classical.choice`, `Quot.sound` |
| `BMN3Theorems.su3_3mat_m3_syzygy_exact_instances` | Parametric integer verification of the exact 8-term $N=3$ degree-6 $M_3^2$ syzygy across non-commuting triples, $L_k$, and $X_{ck}$ | `propext` |
| `BMN3Theorems.bmn_parity_odd_myers_vanishing` | Any parity involution $P$ commuting with $H(\alpha=0)$ and reversing $M_3$ enforces $\langle M_3 \rangle_\beta = 0$ identically | `propext`, `Quot.sound` |

Running `pytest -v` on [`test_bmn3_algebra.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/6f63e6ee-e5ba-4479-a9db-cb6c923bab33/subagent-3-Matrix-BMN-Thermal-KMS-Researcher-sprint-worker-ffc3f7fd/exploratory/bmn_3mat_kms_bootstrap/test_bmn3_algebra.py) after all final code edits passes `3/3` in `4.37s`:
- Explicit $3(N^2-1)$-dimensional differential-operator oracle verifies normal-ordered Gauss singlet annihilation ($\mathrm{Tr}(W\hat{G})|\psi\rangle = 0$ and $\hat{G}^2|\psi\rangle = 0$ to $< 10^{-12}$), angular momentum conservation ($J_k|\psi_{\text{sing}}\rangle = 0$), $[H, \hat{G}_a]=0$, and exact $N=2, 3$ Cayley–Hamilton identities ($< 10^{-12}$).
- Random 25-trial checks confirm $M_3^2 = 18\det G$ for $N=2$ and the $4\times$ separation between $N=2$ ($\kappa_2 = 3/16$) and $N=3$ ($\kappa_3 = 3/4$, also checked globally via 25-start BFGS to `1.1e-10`).
- Weyl–Haar partition and moment integrals verify exact Gauss–Radau quadrature (exact to $10^{-13}$ for polynomials up to degree $14$) and $g=0$ expectation values (note $n_{\text{grid}} \bmod 3 \neq 0$ avoids $Z_3$ Weyl-lattice aliasing at $N=3$).

---

## 2. Exact Weyl–Haar Feasibility Gates & $g=0$ Coset Closure

All exact $g=0, \mu=1, \alpha=0$ Weyl–Haar moment vectors pass every equality, positivity, and Gauss–Radau KMS matrix-logarithm gate cleanly (`max_eq_err < 1e-12`, `min_pos_eig >= -1.8e-14`, `max(D_op - beta*C) <= 1.00e-11`):

| $N$ | Mode | $T$ | $n_{\text{grid}}$ | $E_{\text{exact}}$ | $E_{\text{vec}}$ | `max_eq_err` | `min_pos_eig` | `max(D_op - beta*C)` |
|---|---|---|---|---|---|---|---|---|
| 2 | `closed_deg6` | 0.5 | 80 | 4.731306 | 4.731306 | `9.90e-16` | `+2.83e-03` | `3.12e-13` |
| 2 | `closed_deg8` | 0.5 | 80 | 4.731306 | 4.731306 | `1.44e-15` | `+1.05e-14` | `2.14e-13` |
| 2 | `closed_deg6` | 1.0 | 100 | 6.520489 | 6.520489 | `2.22e-14` | `+9.96e-02` | `3.46e-14` |
| 2 | `closed_deg8` | 1.0 | 100 | 6.520489 | 6.520489 | `2.22e-14` | `-1.80e-14` | `1.33e-12` |
| 3 | `closed_deg6` | 0.5 | 25 | 12.320326 | 12.320326 | `1.51e-14` | `+1.70e-03` | `1.00e-11` |
| 3 | `closed_deg6` | 1.0 | 49 | 16.520892 | 16.520892 | `9.78e-13` | `+4.62e-02` | `8.91e-14` |

At $T=1.0$ ($g=0, \mu=1$), comparing five structural SDP variants exposes every finite-$N$ gauge and coset obstruction (`results_3mat_bmn_kms.json`):

| Variant | $SU(2)$ ($E_{\text{exact}} = 6.5205$) $[E_{\min}, E_{\max}]$ | $SU(2)$ Status | $SU(3)$ ($E_{\text{exact}} = 16.5209$) $[E_{\min}, E_{\max}]$ | $SU(3)$ Status |
|---|---|---|---|---|
| `ungauged` | **[9.7378, 9.7378]** *(Excludes!)* | `CLARABEL:opt / opt` | **[25.9675, 25.9675]** *(Excludes!)* | `CLARABEL:opt_inacc / opt_inacc` |
| `o_howe` ($C_2^{O(3D)}=0$) | [2.5569, 13.1996] | `CLARABEL:opt / opt_inacc` | [0.0000, **15.7563**] *(Undercuts!)* | `CLARABEL:opt / opt_inacc` |
| `o_deg2` ($O(3D)$ coset) | [0.0000, 1284.71] *(4073.98 unscaled)* | `CLARABEL:opt / SCS:opt_inacc` | [0.0000, 528.79] *(1840.78 unscaled)* | `CLARABEL:opt / SCS:opt_inacc` |
| `closed_deg6` | **[4.5000, 13.1995]** | `CLARABEL:opt / opt_inacc` | **[12.0000, 105.4281]** | `CLARABEL:opt / opt_inacc` |
| `closed_deg8` | **[4.5000, 13.1984]** | `CLARABEL:opt / opt` | **[12.0000, 62.6959]** | `CLARABEL:opt_inacc / opt_inacc` |

Notice why `closed_deg8` collapses `o_deg2` by **$97.3\times$** for $N=2$ (`1284.71 -> 13.1984`, both `CLARABEL:optimal`), while `o_howe` ($C_2^{O(9)} = 0$) strictly violates true $SU(3)$ thermodynamics (`15.7563 < 16.5209`) because physical $SU(3)$ singlets excite $O(9)$ coset Casimirs thermally.

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/figures/fig1_coset_closure_and_pure_ym.png" />

---

## 3. Non-Circular $SU(2)$ ED & Pure 3-Matrix Yang–Mills ($\mu=0, g=1$)

Our SVD/Vandermonde $SU(2)$ ED solver ([`su2_3mat_ed.py`](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/6f63e6ee-e5ba-4479-a9db-cb6c923bab33/subagent-3-Matrix-BMN-Thermal-KMS-Researcher-sprint-worker-ffc3f7fd/exploratory/bmn_3mat_kms_bootstrap/su2_3mat_ed.py), `N_cut=32, J<=18`, `99,124` states, angular orthogonality error `2.99e-14`, plus dedicated $J=0$ `N_cut=52` ground-state benchmark) establishes exact ground truth:
- **Free $g=0, \mu=1$ control:** Matches $Z = q^{9/2}(1+q^3)/(1-q^2)^6$ to `rel_err = 0.00e+00` (`T=0.25`), `1.31e-15` (`T=0.50`), `1.91e-07` (`T=1.00`), and `1.59e-03` (`T=2.00`).
- **Pure 3-matrix Yang–Mills ($\mu=0, g=1, \alpha=0$):** $E_0(N_{\text{cut}}=52) = 5.18674185$, $E_1(N_{\text{cut}}=52) = 8.04630716$, zero-point virial error `9.15e-14`. Across temperature (`N_cut=32` vs `28` convergence `conv28_32 = 2.70e-10` at $T=0.25$ to `9.35e-03` at $T=2.00$):

| $T$ | $SU(2)$ ED $\langle H \rangle$ | $\langle R^2 \rangle_{\text{ED}}$ | $\langle Y_4 \rangle_{\text{ED}}$ | $C_V^{\text{ED}}$ | $SU(2)$ KMS `closed_deg8` $[H_{\min}, H_{\max}]$ (`status`) | $SU(2)$ KMS $[R^2_{\min}, R^2_{\max}]$ |
|---|---|---|---|---|---|---|
| **0.50** | 5.2984 | 3.1753 | 7.0646 | 1.1008 | **[0.4719, 112.0781]** (`CLAR:opt / opt_inacc`) | [1.1470, 162.5206] |
| **1.00** | 6.5704 | 4.1620 | 8.7590 | 3.6018 | **[0.6377, 99.6999]** *(K_XP deg8)* (`CLAR:opt / opt_inacc`) | [1.1178, 146.5605] |
| **2.00** | 10.5730 | 7.4977 | 13.9552 | 3.9281 | **[0.6384, 169.7452]** (`CLAR:opt_inacc / opt_inacc`) | [0.9199, 304.3062] |

At $T=1.0$ for **Pure YM $SU(3)$ ($N=3$)**, upgrading from `closed_deg6` (`n_vars=1988, n_act=34`) to `closed_deg8` (`n_vars=3102, n_act=79`, `eq_res=5.1e-14`) collapses $H_{\max}$ by **$12.8\times$** (`1292.13 -> 100.94`, `CLARABEL:optimal_inaccurate / optimal_inaccurate`), lifts $H_{\min}$ by **$3.55\times$** (`0.4646 -> 1.6486`), and encloses $[R^2_{\min}, R^2_{\max}] = [2.1901, 197.8611]$ and $[Y_{4,\min}, Y_{4,\max}] = [2.0592, 147.6502]$.

---

## 4. BMN Fuzzy-Sphere Nucleation, Melting & Finite-$N$ Separation ($\alpha > 0$)

At $\mu=1, g=1$, increasing Myers flux $\alpha \in \{0.0, 0.5, 1.0, 1.25, 1.5, 1.75, 2.0\}$ drives spontaneous fuzzy-sphere nucleation in exact $SU(2)$ ED around $\alpha_c \approx 1.6$:
- At $T=0.25$: $\langle M_3 \rangle = 0 \ (\alpha=0) \to -0.8744 \ (\alpha=1.0) \to -3.9768 \ (\alpha=1.5) \to -13.4593 \ (\alpha=1.75) \to -26.8009 \ (\alpha=2.0)$, while $\langle R^2 \rangle$ expands from `2.6100` ($\alpha=0$) to `11.3318` ($\alpha=2.0$) and ground energy drops from `+6.6020` to `-1.6569`.
- Heating at $\alpha=2.0$ from $T=0.25$ to $T=2.0$ melts the fuzzy-sphere condensate ($-\langle M_3 \rangle: 26.8009 \to 23.5153$, $\chi_{\text{fuzzy}}: 0.7026 \to 0.6554$) with specific heat $C_V = 4.8645$ exceeding the harmonic-YM classical asymptote `4.5`.

In the KMS SDP bootstrap (`closed_deg8` + exact `kappa_lmi` $M_3^4 \le \kappa_N Y_4^3$, `eq_res <= 4.1e-14`), fixing the two degree-closure and canonicalization bugs enabled **`CLARABEL:optimal / CLARABEL:optimal`** solutions across all `N=2` and `N=3` points at $\alpha=1.5$ (`12/12` optimal) and `11/12` solves at $\alpha=2.0$ (`N=3, T=2.0 H_max` is `CLARABEL:optimal_inaccurate`):

| $\alpha$ | $N$ | $T$ | KMS `closed_deg8` $[H_{\min}, H_{\max}]$ | KMS $[M_{3,\min}, M_{3,\max}]$ | KMS $[R^2_{\min}, R^2_{\max}]$ | $SU(2)$ ED $(E, M_3, R^2)$ | Solver Status (`H`, `M3`, `R2`) |
|---|---|---|---|---|---|---|---|
| **1.5** | **2** | 0.25 | [1.5000, 199.4602] | [-63.5810, `-1.8e-8`] | [0.8765, 97.5198] | (5.3380, -3.9768, 4.3658) | All `CLARABEL:opt / opt` |
| **1.5** | **2** | 1.00 | [1.5000, 121.5944] | [-68.8922, `-1.1e-8`] | [0.9053, 93.6566] | (6.3697, -4.2362, 4.6550) | All `CLARABEL:opt / opt` |
| **1.5** | **2** | 2.00 | [1.5000, 170.1927] | [-79.7842, `-5.8e-9`] | [0.9502, 124.9968] | (10.0624, -4.4619, 5.7124) | All `CLARABEL:opt / opt` |
| **1.5** | **3** | 0.25 | [`5.0e-7`, 155.7707] | [-129.7473, `-6.2e-9`] | [1.8865, 216.1097] | — | All `CLARABEL:opt / opt` |
| **1.5** | **3** | 1.00 | [`5.1e-7`, 155.9309] | [-137.1389, `-2.8e-8`] | [1.8701, 117.4049] | — | All `CLARABEL:opt / opt` |
| **1.5** | **3** | 2.00 | [`2.0e-8`, 191.5443] | [-114.5006, `-2.1e-9`] | [1.6091, 232.2786] | — | All `CLARABEL:opt / opt` |
| **2.0** | **2** | 0.25 | [**-9.3826**, 257.4033] | [-90.4437, `-1.4e-8`] | [0.8732, 113.1169] | (-1.6569, -26.8009, 11.3318) | All `CLARABEL:opt / opt` |
| **2.0** | **2** | 1.00 | [**-9.3826**, 138.3550] | [-90.4431, `-5.6e-9`] | [0.8816, 107.2670] | (-1.1444, -26.4075, 11.2691) | All `CLARABEL:opt / opt` |
| **2.0** | **2** | 2.00 | [**-9.3826**, 169.3435] | [-99.5518, `-1.8e-8`] | [0.9848, 120.1692] | (2.5840, -23.5153, 10.8787) | All `CLARABEL:opt / opt` |
| **2.0** | **3** | 0.25 | [**-43.5303**, 189.1133] | [-217.5440, `-7.1e-10`] | [1.6671, 204.7327] | — | All `CLARABEL:opt / opt` |
| **2.0** | **3** | 1.00 | [**-43.5304**, 179.6381] | [-178.3752, `-8.1e-9`] | [1.7327, 160.4904] | — | All `CLARABEL:opt / opt` |
| **2.0** | **3** | 2.00 | [**-43.5304**, 279.8847] | [-218.6414, `-2.9e-9`] | [1.5374, 171.2391] | — | `H_max: opt_inacc`; rest `opt` |

Honest diagnostic note: While $H_{\min}$ cleanly separates finite-$N$ $SU(2)$ (`-9.383`) from $SU(3)$ (`-43.530`) and $N=\infty$ (`-infinity`), $M_{3,\max}$ stops at `~0` under `enforce_gibbs_sign=True` (`M_3 <= 0` from partition-function concavity) because parity-even metastable configurations (`M_3 = 0`) leave block-diagonal `(even, odd)` KMS matrices uncoupled unless `M_XXP` (`[M_3, M_XXP]` parity-even off-diagonal commutator) is placed inside the same KMS block as `[R2, P2, S0]`.

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/figures/fig2_bmn_fuzzy_nucleation_melting.png" />

---

## 5. Emergent $SU(3)$ $2\times 2 + 1\times 1$ Inter-Block Interaction $V_{\text{eff}}(r, T)$

Expanding $X_i = B_i(r) + X_i^{(2)} + W_i$ around $B_3 = \tfrac{r}{3}\mathrm{diag}(-1,-1,2)$ in unitary gauge ($w_3 = 0$), the $8$ real transverse $W$-boson modes have exact quadratic Hessian
$$K_c = \begin{pmatrix} A_3^2 + A_2^2 & A_1 A_2 - 2 A_2 A_1 \\ A_2 A_1 - 2 A_1 A_2 & A_3^2 + A_1^2 \end{pmatrix}, \qquad A_1 = X_1^{(2)}, \; A_2 = X_2^{(2)}, \; A_3 = X_3^{(2)} - r I_2,$$
verified directly against central finite differences of $-\tfrac{g^2}{4}\sum_{i,j}\mathrm{Tr}([X_i, X_j]^2)$ to max error `2.41e-8`. Averaging isotropically over 36 Fibonacci sphere directions around the $SU(2)$ Pure YM core ($R^2 = 3.0972$) and BMN fuzzy core ($R^2 = 11.3318$):
1. **Unbroken Bosonic Confinement:** Without fermionic supersymmetry cancellation, $E_W(r) \sim 4 g r$ grows linearly at large separation (`r = 10`: `E_W = 40.1024` for Pure YM core, `40.3656` for BMN core).
2. **Repulsive $1/r$ Asymptote vs Paramagnetic Dip:** Subtracting $4 g r$, the zero-point shift $\Delta V_{\text{ZPE}}(r) = E_W(r) - 4gr$ obeys the asymptotic power law $+\langle R_{\text{core}}^2 \rangle / (3 r)$ (`r * dV_ZPE = +1.0241` at `r=10` vs exact asymptote `1.0324`), while the spin-1 paramagnetic coupling $[A_1, A_2]$ inside $K_c$ lowers the BMN fuzzy-sphere potential sharply at intermediate distance ($r=3.0$ dip to `+0.2783`).
3. **Thermal Entropic Attraction:** At $T=1.0$, thermal $W$-boson entropy produces a genuine short-range free-energy attraction $\Delta F_W(r, T=1.0) = F_W(r, T=1.0) - 4gr < 0$ (`-1.4995` at $r=2.0$, `-0.5660` at $r=2.5$, `-0.2091` at $r=3.0$) crossing over to $+0.0616$ at $r=4.0$. Inside $r \lesssim r_{\text{core}}$, $K_c$ hits soft/tachyonic condensation modes regulated by $W^4$ quartics.

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front2-3mat-bmn-kms-2026-11-30/figures/fig3_su3_interblock_veff.png" />

---

## 6. Verification & Reproducibility Manifest

- **Branch:** `explore/sprint2-front2-3mat-bmn-kms` (branched from `origin/main` `4ebb283`; `paper1/` and `paper2/` untouched).
- **Code modules (`exploratory/bmn_3mat_kms_bootstrap/`):** `bmn3_algebra.py`, `bmn3_kms_sdp.py`, `su2_3mat_ed.py`, `assemble_results.py`, `generate_figures.py`, `test_bmn3_algebra.py`, `bmn3_su2_su3_theorems.lean`.
- **Automated checks run after final code edits:**
  - `pytest -v exploratory/bmn_3mat_kms_bootstrap/test_bmn3_algebra.py`: `3 passed in 4.37s`.
  - `/Users/ricfulop/.elan/bin/lean exploratory/bmn_3mat_kms_bootstrap/bmn3_su2_su3_theorems.lean`: exit `0`, 6 zero-sorry theorems.
  - `/opt/homebrew/bin/pdffonts` on all 3 PDFs (`fig1..fig3`): strictly `ArialMT` and `Arial-BoldMT` (CID TrueType, `yes yes yes`), zero Type 3 or non-Arial fonts; all 3 PNGs inspected visually.
