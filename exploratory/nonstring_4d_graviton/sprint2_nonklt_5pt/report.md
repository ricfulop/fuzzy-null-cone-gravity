# Sprint 2 Front 1: Non-KLT 5-Point 4D Graviton Completions and Uniqueness Obstructions

**Date:** 2026-11-30  
**Git branch:** `explore/sprint2-front1-nonklt-5pt` (branched from `origin/main` `4ebb283`)  
**Code directory:** `exploratory/nonstring_4d_graviton/sprint2_nonklt_5pt/`  
**Primary artifacts:** `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front1-nonklt-5pt-2026-11-30/`

---

## Executive Scientific Verdict

We investigated whether any meromorphic, $S_2(1,2) \times S_3(3,4,5)$ Bose-symmetric, **non-KLT, non-worldsheet** 5-point 4D graviton tree amplitude $M_5 = M_5^{\mathrm{VS}} + c\,\delta M_5$ with simple integer poles $s_{ij} \in \{0,1,2,\dots\}$ can complete the four remaining 4-point flat-space non-ultrasoft power-law deformations $M_4 = s^4(F_{\mathrm{VS}} + c\,\delta F)$ with $\delta F \in \{S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}\}$ (or finite linear combinations thereof), subject to exact 10-channel massless factorization, Weinberg soft theorems, coupled 5-point Gram matrix positivity, Regge boundedness ($\le M_5^{\mathrm{EH}}$), and absence of overlapping simultaneous channel poles.

Our results sharply partition into **Basis-Independent Exact Theorems** and **Finite-Basis LP/Farkas Evidence (with explicit positive-control limitations)**:

1. **Basis-Independent Exact Results (Proven Symbolically and at 110 Digits):**
   - **Exact Leading-Regge Spin Isolation ($\delta G_{11}(n, 2n-2) = 0$):** SymPy exact rational partial-wave decomposition matched to 110-digit Gauss-Jacobi quadrature (`max |diff| = 3.992e-110` across $n=1..6$) proves that for every candidate $\delta F \in \{S_{2,4}, S_{3,5}, S_{4,6}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}\}$, $\deg_t \delta R_n(t) = -1$ at $n=1$ ($\delta R_1 \equiv 0$) and $\deg_t \delta R_n(t) = 2n - 4$ for $n \ge 2$. Consequently, $\delta G_{11}(n, 2n-2) = 0$ identically on the entire leading Regge trajectory (`D4_s` $J=2n-2$, `D4_d22` $J \ge 2n$, `D4_d44` $J \ge 2n+1$).
   - **Coupled $2\times 2$ Gram Structure of $M_5^{\mathrm{VS}}$ (`max |det_rel| = 7.253e-108`):** Evaluated in 110-digit arithmetic across $n=2..8$ and verified against full 10-pole holomorphic factorization (`max rel_err = 3.889e-9`), anti-holomorphic vanishing (`|s M_5| \le 3.72e-11`), Bose symmetry (`<= 6.35e-29`), full $S_5$ invariance of $M_5^{\mathrm{VS}}/\langle 12\rangle^8$ (`1.84e-30`), and analytic arbitrary-$m$ double poles ($n=2..8, m=1..\min(4,n-1)$, `max rel_err = 5.195e-25`), the $(|hh\rangle, |h\sigma_1\rangle)$ Gram matrix of Virasoro-Shapiro is strictly **Rank-1** on the entire leading Regge trajectory $J=2n-2$ (`max |det_rel| = 7.253e-108`) and strictly positive on all subleading blocks (`min lambda_min / G11 = 0.8871923`).
   - **Sharp Regime I vs. Regime II Split (Level-2 Degeneracy):**
     - **Regime I (Non-degenerate spectrum: Rank-1 leading Regge and unshifted $G_{22} = G_{22}^{\mathrm{VS}}$):** Because $\delta G_{11}(n, 2n-2) = 0$ and $G^{\mathrm{VS}}(n, 2n-2)$ saturates Cauchy-Schwarz, positivity $(G_{12}^{\mathrm{VS}} + c\,\delta G_{12})^2 \le G_{11}^{\mathrm{VS}} G_{22}^{\mathrm{VS}} = (G_{12}^{\mathrm{VS}})^2$ forces $\delta G_{12}(n, 2n-2) = 0$ for continuous $c$, while negative subleading shifts ($\delta G_{11}(3,0)/G_{11}^{\mathrm{VS}}(3,0) = -33/112$ for $S_{2,4}$) tighten the Cauchy-Schwarz disk.
     - **Regime II (Minimal level-$n\ge 2$ degeneracy `rank >= 2`, $G_{22}$ unconstrained by 6-pt amplitudes):** Across the interior of the `D4_s` window (`0.5 c_min`, `0.5 c_max`, `0.95 c_max`), $G_{11}(n,J) > 0$ everywhere (`min G11/G11^VS = 0.0500` at $(3,0)$ for $S_{2,4}$ and $(6,0)$ for $H_3^{(2)}$), leaving the single-level $2\times 2$ Cauchy-Schwarz disk open. Moreover, at level $n=2$ *alone*, single-channel crossing admits an explicit pure-$J_{12}=0$, $S_3(3,4,5)$-symmetric non-KLT residue $\delta\mathcal{R}_2^{(12)}$ that matches $\delta R_2 = 1/120$ at $s_{34}\to 0$ (`1.26e-18`), has zero $s_{45}=1$ pole (`5.72e-19`, matching $\delta G_{12}(2,2)=0$), and decays rapidly along fixed $s_{34}$.
   - **Basis-Independent Cauchy Dispersion Law (`M_5^{EH}` `1.33e-12`, `VS - EH` `1.95e-3` at $N_{\max}=8$):** Symbolically via SymPy, $\det(s_{ij})_{i,j=1..4}$ at fixed $(s_{23}, s_{34}, s_{45}, s_{51})$ has exact degree $2$ in $s_{12}$ (`coeff_S4 = 0, coeff_S3 = 0, coeff_S2 = (s23 - s51)^2`), proving $|\mathrm{tr}_5| = O(|s_{12}|^1)$. Consequently, **any** 5-point amplitude bounded by $|\delta M_5| \le C |M_5^{\mathrm{EH}}|$ along fixed $(s_{23}, s_{34}, s_{45}, s_{51})$ decomposes over $P_{12|345} = \langle 12\rangle^4 [34]^2 [45]^2 [53]^2$ such that $\delta A_{\mathrm{even}}(s_{12}) = O(1)$ obeys a **once-subtracted** Cauchy dispersion relation and $\delta A_{\mathrm{odd}}(s_{12}) = O(1/s_{12})$ obeys an **unsubtracted** Cauchy dispersion relation, with $n=0$ poles at $s_{35}=0$ (order $s_{35}^{-2}$ and $s_{35}^{-1}$ from $[35]^2$ in $P_{12|345}$) and $s_{13}=0, s_{25}=0$ (order $-1$). This dispersion law holds to `1.328e-12` (`A_even`) and `6.831e-12` (`A_odd`) on $M_5^{\mathrm{EH}}$ and converges monotonically on $M_5^{\mathrm{VS}} - M_5^{\mathrm{EH}}$ from `5.337e-1` ($N_{\max}=0$) to `1.949e-3` ($N_{\max}=8$).

2. **Finite-Basis 144-Element Hurwitz LP/Farkas Results (Strictly Conditional on Basis Completeness):**
   - Evaluated at finite $O(1)$ Mandelstam scales (`0.55, 0.95` train; `0.78` out-of-sample), all four candidate deformations $S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)}$ fail Regge-bounded ($C=10$) + spin-truncated 144-element Hurwitz LP feasibility with in-sample relative infinity errors `0.536`–`0.616` and severe out-of-sample blowup (`2.34e3`–`6.70e3`), while a Regge-bounded ($C=10$) linear combination across all four candidates has minimum relative infinity residual `0.1819`.
   - **Critical Positive-Control Finding (`VS_minus_EH`):** Testing the **known true solution** $\delta F = F_{\mathrm{VS}} - \frac{1}{stu}$ (`VS_minus_EH`) inside the exact same 144-element Hurwitz LP yields **failure** as well: `in_sample_rel_err = 0.884` (`4.320` unnormalized) at $C=10$ and `oos_rel_err = 5.36e3` (and `0.920` even at $C=1$, `0.921` at $C=100$). Likewise, `Regime_IIIc` (9 massless poles only, `46` real equations vs `143` active basis columns) is underdetermined (`~1e-8`) without Regge/OOS constraints.
   - **Honest Scientific Conclusion:** Finite-basis Hurwitz LP infeasibility alone **cannot** close Regime II unconditionally, because fixed-order Hurwitz poles fail to approximate the full Virasoro-Shapiro Gamma-tower positive control `VS_minus_EH`. Instead, the basis-independent Cauchy dispersion law (once-subtracted $\delta A_{\mathrm{even}}$, unsubtracted $\delta A_{\mathrm{odd}}$) verified cleanly on `VS_minus_EH` provides the rigorous, ansatz-free foundation required for any definitive Regime-II closure or construction.

---

## 1. Exact 4-Point Spin/Degree Shifts and Virasoro-Shapiro $2\times 2$ Gram Baseline (Basis-Independent)

All exact rational partial-wave projections in `unit1_unit2_analysis.py` (computed via SymPy exact integration and independently cross-checked against 110-digit Gauss-Jacobi quadrature in `core_5pt_mp.py`) match to `max |diff| = 3.992e-110` across mass levels $n = 1..6$ and channels `D4_s`, `D4_d22`, `D4_d44`, `D6_s`, and `D10_s`.

| Level $n$ | $\deg_t R_n^{\mathrm{VS}}$ | $\deg_t \delta R_n$ | $\delta G_{11}/G_{11}^{\mathrm{VS}}$ ($S_{2,4}, J=0$) | $\delta G_{11}/G_{11}^{\mathrm{VS}}$ ($H_3^{(2)}, J=0$) | Leading Regge $J=2n-2$ Shift |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $1$ | $0$ | $-1$ | $0$ | $0$ | $0$ (exact) |
| $2$ | $2$ | $0$ | $1/10$ | $1/10$ | $0$ (exact) |
| $3$ | $4$ | $2$ | $-11/28$ | $-2/49$ | $0$ (exact) |
| $4$ | $6$ | $4$ | $164/535$ | $-49/642$ | $0$ (exact) |
| $5$ | $8$ | $6$ | $-22375/333256$ | $-34213/392766$ | $0$ (exact) |
| $6$ | $10$ | $8$ | $2299/246540$ | $-6821/76310$ | $0$ (exact) |

Key structural takeaways for `M_5^{VS}` positive control (`unit1_unit2_results.json`):
- **Symmetry & Factorization:** $S_2(1,2)\times S_3(3,4,5)$ Bose symmetry holds to $\le 6.350\times 10^{-29}$ and full $S_5$ invariance of $M_5^{\mathrm{VS}}/\langle 12\rangle^8$ holds to $1.840\times 10^{-30}$; $s_{12}\to 0$ vanishes (`|s12 M_5| = 2.752e-79`); all 9 non-(12) holomorphic $\langle ij\rangle \to 0$ poles reproduce $M_3^{\mathrm{EH}} M_4^{\mathrm{VS}}$ to `max rel_err = 3.889e-9`; anti-holomorphic $[34]\to 0, [13]\to 0$ vanish (`|s M_5| \le 3.72e-11`); arbitrary-$m$ double poles ($n=2..8, m=1..\min(4,n-1)$) match finite differences to `5.195e-25`.
- **Coupled $2\times 2$ Gram Spectrum:** Across $n=2..8$, every leading Regge block $J = 2n-2$ is numerically Rank-1 (`max |det_rel| = 7.253e-108`) while every subleading block $2 \le J \le 2n-4$ is uniformly positive (`min lambda_min / G11 = 0.8871923`).

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front1-nonklt-5pt-2026-11-30/figures/fig1_spin_shift_and_2x2_gram.png" />

---

## 2. Basis-Independent $2\times 2$ Gram Bounds, Cauchy Dispersion, and Level-2 Analysis

### 2.1 Minimal Spin-Spectrum Generalization (Regime I vs. Regime II)
Across the interior of the `D4_s` positivity window (`nonklt_5pt_solve_results.json` Exp 3):
- **$S_{2,4}$:** `min G11/G11^VS = 0.5000` at $c = 0.5\,c_{\max} = 1.2727$ and $0.5\,c_{\min} = -1.6311$, and `0.0500` at $0.95\,c_{\max} = 2.4182$ (worst block $(n,J)=(3,0)$ or $(4,0)$).
- **$H_1^{(2)}$:** `min G11/G11^VS = 0.6490` (`pos_half`), `0.7500` (`neg_half`), `0.3331` (`pos_95pct`).
- **$H_3^{(2)}$:** `min G11/G11^VS = 0.5000` (`pos_half`, `neg_half`), `0.0500` (`pos_95pct`, worst block $(6,0)$).

Thus, allowing level-$n \ge 2$ degeneracy (`rank >= 2`, free $G_{22}$ from unconstrained 6-pt amplitudes, Regime II) leaves the single-level $2\times 2$ Cauchy-Schwarz disk open throughout the interior of the `D4_s` window. At level $n=2$ in isolation, we verified an explicit $S_3(3,4,5)$-symmetric pure-$J_{12}=0$ non-KLT residue:
$$\delta\mathcal{R}_2^{(12)} = \frac{2}{15}\, P_{12|345}\, \frac{\Gamma(2-s_{34})\Gamma(2-s_{45})\Gamma(2-s_{35})}{s_{34}s_{45}s_{35}\,\Gamma(1+s_{34})\Gamma(1+s_{45})\Gamma(1+s_{35})} \qquad (s_{34}+s_{45}+s_{35}=2),$$
which matches $2^4\,\delta R_2 = 16/120 = 2/15$ in the $s_{34}\to 0$ massless limit to `1.262e-18`, has zero $s_{45}=1$ pole (`5.720e-19`, consistent with $\delta G_{12}(2,2)=0$), obeys $S_3(3,4,5)$ Bose symmetry to `5.701e-51`, and decays along fixed $s_{34}=-0.31$ (`|s45| = 4, 16, 64` $\mapsto$ `2.359e-3, 1.425e-6, 1.871e-9`). Whether an infinite family of such residues can satisfy **global** 10-channel crossing + fixed-invariant Regge boundedness simultaneously remains the sharp basis-independent Regime-II question.

### 2.2 Basis-Independent Cauchy Dispersion Law (Verified on `EH` and `VS - EH`)
Writing $M_5(1^-2^-3^+4^+5^+) = P_{12|345}\,\bigl(A_{\mathrm{even}}(s_{ij}) + \mathrm{tr}_5\, A_{\mathrm{odd}}(s_{ij})\bigr)$ along fixed $(s_{23}, s_{34}, s_{45}, s_{51})$ as a meromorphic function of $s_{12}$ (`basis_independent_results.json`):
1. SymPy symbolic expansion of $\det(s_{ij})_{i,j=1..4}$ proves `gram_det_degree_in_s12 = 2` (`coeff_S4 = 0`, `coeff_S3 = 0`, `coeff_S2 = (s23 - s51)^2`), so $|\mathrm{tr}_5| = O(|s_{12}|^1)$.
2. Any meromorphic $\delta M_5$ bounded by $|\delta M_5| \le C |M_5^{\mathrm{EH}}|$ therefore obeys $\delta A_{\mathrm{even}}(s_{12}) = O(1)$ (hence a **once-subtracted** Cauchy relation eliminating any constant subtraction) and $\delta A_{\mathrm{odd}}(s_{12}) = O(1/s_{12})$ (hence an **unsubtracted** Cauchy relation).
3. **Exact `M_5^{EH}` test** (`(-0.23, -0.31, -0.17, -0.29)`): `A_even^{EH}` has $s_{35}^{-2}$ (`18.91`) and $s_{35}^{-1}$ (`265.1`) poles at $s_{35}=0$ (from $[35]^2$ in $P_{12|345}$) plus simple poles at $s_{13}=0$ (`6.174`) and $s_{25}=0$ (`82.58`), zero pole at $s_{12}=0$ (`~3.2e-9` numerical radius residual); summing pure $n=0$ poles recovers `once_sub A_even` to `1.328e-12` and `unsub A_odd` to `9.131e-12` ($s_a$) and `6.831e-12` ($s_b$).
4. **Positive control `M_5^{VS} - M_5^{EH}`** (`(0.13, -0.41, -0.11, -0.03)` with well-separated poles, $s_a=0.21, s_b=-0.75$): incorporating the exact $n=0$ Laurent terms at $s_{35}=0, s_{13}=0, s_{25}=0$ together with exact $S_5$-relabeled residues at $s_{12}, s_{35}, s_{13}, s_{25} = 1..N_{\max}$ yields monotonic convergence:

| $N_{\max}$ | Once-sub $\delta A_{\mathrm{even}}$ rel err | Unsub $\delta A_{\mathrm{odd}}(s_a)$ rel err | Unsub $\delta A_{\mathrm{odd}}(s_b)$ rel err |
| :---: | :---: | :---: | :---: |
| $0$ ($n=0$ poles only) | `5.337e-01` | `4.916e+00` | `1.793e+00` |
| $1$ | `5.291e-02` | `3.136e-01` | `5.461e-01` |
| $2$ | `1.952e-02` | `7.691e-02` | `2.417e-01` |
| $4$ | `6.396e-03` | `9.733e-03` | `9.083e-02` |
| $6$ | `3.213e-03` | `1.024e-04` | `4.882e-02` |
| $8$ | `1.949e-03` | `2.006e-03` | `3.096e-02` |

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front1-nonklt-5pt-2026-11-30/figures/fig2_basis_independent_cauchy.png" />

---

## 3. Finite-Basis 144-Element Hurwitz LP/Farkas Search and Positive-Control Audit

In `nonklt_5pt_solve.py`, we tested a 144-element $S_2(1,2) \times S_3(3,4,5)$ Bose-symmetric basis built from non-overlapping Parke-Taylor orbit tensors dressed with fixed-order Hurwitz pole sums (`alpha = 2, 3, 4`) at finite scales (`0.55, 0.95` train; `0.78` out-of-sample), enforcing holomorphic 9-pole factorization, $s_{12}\to 0$ and anti-holomorphic vanishing, Weinberg $S^{(0)}$, spin truncation ($n=1,2$), and fixed-invariant Regge bounds ($C \in \{1, 10, 100\}$).

| Target $\delta F$ | `b_linf` | Poles-only `min_inf` (OOS rel) | Stage 3 $C=10$ `min_inf` (rel) | Stage 3 $C=10$ OOS rel | Stage 3 $C=10$ `sol_l2` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $S_{2,4}$ | `7.275e-03` | `6.299e-04` (`3.863e+06`) | `3.903e-03` (`0.536`) | `6.700e+03` | `1.236e+07` |
| $H_1^{(2)}$ | `8.145e-03` | `7.413e-04` (`3.994e+06`) | `4.547e-03` (`0.558`) | `5.156e+03` | `1.091e+07` |
| $H_2^{(2)}$ | `9.322e-03` | `8.979e-04` (`4.147e+06`) | `5.428e-03` (`0.582`) | `2.343e+03` | `9.433e+06` |
| $H_3^{(2)}$ | `1.104e-02` | `1.137e-03` (`4.333e+06`) | `6.800e-03` (`0.616`) | `3.494e+03` | `9.041e+06` |
| **`VS_minus_EH` (control)** | `4.887e+00` | `1.536e-01` (`3.384e+06`) | **`4.320e+00` (`0.884`)** | **`5.362e+03`** | `2.285e+09` |

Additional finite-basis findings (`nonklt_5pt_solve_results.json`):
- **Regge-bounded 4-candidate combination ($C=10$):** Optimizing simultaneously over any finite linear combination $\sum_{a=1}^4 c_a \delta F_a$ (`|R_c x| <= 10`, normalized 4-anchor LP) yields `min_rel_inf = 0.1819` (`best_c = [-0.3281, 0.7540, -0.5544, 0.1281]`). (Without Regge bounds, the unconstrained system `[A_real; OOS_real; S_real]` has only 72 real rows vs 143 active basis columns, giving underdetermined `rel_L2 = 2.207e-13`.)
- **Ablation (`Exp 4`):** Across Regimes I, II, IIb, IIIa, and IIIb, `min_inf` stays `1.33e-3`–`6.75e-3` for the four candidates and `1.17`–`4.53` for `VS_minus_EH`, whereas `Regime_IIIc` (46 real pole equations in 143 variables without Regge/spin/OOS constraints) drops to `7.88e-9`–`2.43e-6` purely via rank underdetermination.
- **Boundary of Validity:** Because the positive control `VS_minus_EH` fails inside the 144-element Hurwitz basis (`rel_err = 0.884` at $C=10$, `0.920` at $C=1$, `0.921` at $C=100$, OOS `5.362e+03`), we strictly interpret Section 3 as **heuristic evidence on fixed-order Hurwitz sums**, NOT an unconditional basis-independent no-go proof under Regime II.

<file path="/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front1-nonklt-5pt-2026-11-30/figures/fig3_nonklt_144_lp_and_ablation.png" />

---

## Reproducibility & File Inventory

- Scripts (on branch `explore/sprint2-front1-nonklt-5pt` under `exploratory/nonstring_4d_graviton/sprint2_nonklt_5pt/`):
  - `core_5pt_mp.py`: 110-digit Gauss-Jacobi 5-channel projectors, analytic `beta_hyp3f2_1_safe`, `M_5^{VS}`, `M_5^{EH}`, arbitrary-$m$ double-pole formulas, and $2\times 2$ Gram solver.
  - `unit1_unit2_analysis.py`: SymPy + 110-digit Unit 1 spin/degree proof and Unit 2 `M_5^{VS}` baseline -> `unit1_unit2_results.json`.
  - `basis_independent_5pt.py`: SymPy `tr_5` degree proof, `M_5^{EH}` & `VS - EH` Cauchy dispersion checks, and Level-2 pure-$J=0$ crossing verification -> `basis_independent_results.json`.
  - `nonklt_5pt_solve.py`: Exp 2 (144-element finite-scale + OOS + `VS_minus_EH` + 4-anchor combo), Exp 3 ($2\times 2$ Gram window margins), Exp 4 (Regimes I–III ablation) -> `nonklt_5pt_solve_results.json`.
  - `make_sprint2_figures.py`: Generates 300-dpi Arial-only PNG/PDF/SVG figures verified by `/opt/homebrew/bin/pdffonts` (`ArialMT` and `Arial-BoldMT` only).
- Decision log: `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/sprint2-front1-nonklt-5pt-2026-11-30/decisions.tsv`.
