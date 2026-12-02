# Wave 10 Pillar 1: Multi-Spin 6-Point Bootstrap Closes Remaining Open Slices

## Executive Summary

Extending the 110 to 115 digit Type II Virasoro-Shapiro (VS) 6-point + 5-point Gram matrix hierarchy beyond the scalar chain (`|hh>`, `|h sigma_1^(0)>`, `|h sigma_2^(0)>`, `|h sigma_3^(0)>`) to spinning (`|h sigma_m^(S,0)>`, up to `S <= 6`) and azimuthal (`|lambda| = 2, 4`) intermediate states closes both open non-string 4D graviton slices left by Wave 9 Wall 1 under fixed-`G` 6-point unitarity (Regime I-A):

1. **Multi-Spin Closure of `VS + c_1 S_{2,4}` and `VS + c_2 H_3^{(2)}`:**
   - Adding a single azimuthal spin-2 mode `|h sigma_2^(2,-2)>` at `(n=4, J=2)` yields a rank-6 null lock (`g11_eff = 0`, `|v_0| = 0.4943` on the `7x7` minimal block and `0.5378` on the `8x8` `lam=0+s2m2` tier). That lock collapses **`S_{2,4}` from `[0, 0.377079]` to `[0, 0]`**, **`H_1^{(2)}` from `[0, 0.691120]` to `[0, 0]`**, and **`H_2^{(2)}` from `[0, 1.883052]` to `[0, 0]`**.
   - Including the full `n <= 5` even-`lambda` multi-spin basis (`20x20` full / `15x15` minimal at `(n=5, J=2)`, rank 12, `g11_eff = 0`, `|v_0| = 0.0808` / `0.005948`) collapses **true `H_3^{(2)}` (`gamma = 3`) from `[0, 11.187509]` to `[0, 0]`**. Both 2D `(c_1, c_2)` cones (`(S_{2,4}, H_3^{(2)})` and `(S_{2,4}, H_2^{(2)})`) collapse identically to **`(0, 0)`** across all 8 tested directions (`J >= 0` and `J >= 2`).
2. **Wave 9 Gamma-Index Reconciliation:**
   Code audit established that Wave 9 Wall 1 (`prong1` / `prong2`) passed `gamma = 0, 1, 2` to `res_H_gam_fast` for `(H1, H2, H3)`, so its `[0, 1.883052]` slice actually measured `H_2^{(2)}` (`gamma = 2`). True `H_3^{(2)}` (`gamma = 3`) has `d(4,2) = +0.023381 > 0` and `d(5,2) = -0.058269 < 0`, which gives `[0, 11.187509]` on `4x4` and `[0, 5.106788]` on `5x5 scalar` before collapsing to `[0, 0]` at `(n=5, J=2)` multi-spin. Both conventions are reported and closed.
3. **Nonlinear Rank Rigidity & Regime I-B / II Sensitivity (Prong 2):**
   Every closed multi-spin block exhibits `rank(G) = rank(G_sub)` (`6 = 6` at `n=4, J=2`; `12 = 12` at `n=5, J=2`). Any rank-preserving nonlinear factorization `G' = (V_0 + dV)^T (V_0 + dV)` (`rank <= r`) within `||dV||_2 < sqrt(lambda_min^+(G_sub))` maintains `g11_eff = 0` identically (`< 3.8e-12` verified up to `50%` of `sigma_min^+`). Hidden massive sectors `H_hid = h h^T` in `ker(G_sub)` leave `c = 0` invariant (`< 1e-9` analytic, `< 1.2e-8` Clarabel). Reopening `c > 0` requires an active-range rank-`(r+1)` state, a 5-point norm shift `||dv||_2 = eps_5 ||v||_2` (Regime I-B: `c` grows linearly `O(eps_5)`, reaching Wave 9's `0.377` around `eps_5 ~ 1.63%` to `1.67%`), or a full-rank `delta G` / uniform 6-pt inflation `kappa` (`kappa_eq = 1.0384` for `S_{2,4}`, `1.0868` for `H_3^{(2)}`).
4. **Exact 120-Digit EFT Wilson Lock-In & 18-Candidate Scorecard:**
   Cauchy DFT at 120 digits (`r = 0.005`, `N = 64`, crossing error `<= 1.04e-114`, zeta agreement `2.14e-108`) tracks `(g_0, g_2, g_3, g_4, a_3)` locking onto Type II VS (`2 zeta(3), zeta(5), 2 zeta(3)^2, zeta(7)/2, 0`). All 15 non-string deformations and slices across the tested 18-candidate scorecard are now **`KILLED`** under fixed-`G` Gate 5c multi-spin 6-pt SDP (`n <= 5`), leaving **0 non-string survivors** on that scorecard alongside the 3 explicit completions (`Pure_EH`, `TypeII_VS`, `Heterotic_KLT`).
5. **Offline Lean 4.36.0 Formal Certificate:**
   [wave10_pillar1_uniqueness_theorems.lean](wave10_pillar1_uniqueness_theorems.lean) compiles with zero `sorry`, zero warnings, and clean axioms. It proves generalized `k`-channel PSD/Rayleigh monotonicity, rank-surjectivity zero-Schur rigidity, hidden orthogonal sector invariance, quadratic `O(eps^2)` rank-preserving bounds, and composed interval-enclosure bounds (`box_enclosure_quad_upper` + `certified_interval_*_bound` + `decide`) certifying `S_{2,4} in [-1e-12, +1e-12]`, `H_2^{(2)} <= 1e-11`, `H_3^{(2)} <= 1e-7`, and 2D `(S_{2,4}, H_3^{(2)}) = (0, 0)`.

---

## 1. Multi-Spin Channel Architecture & Gate 0 Controls

From [prong1_multispin_6pt_gram.py](prong1_multispin_6pt_gram.py) (backed by 115-digit cached grids in [cache_vs_6pt_multispin_115dps.json](cache_vs_6pt_multispin_115dps.json) and outputs in [prong1_multispin_results.json](prong1_multispin_results.json)), cluster decay modes `(m, S, lambda)` couple at CM helicity `h_cm = 2 + lambda` with Wigner-`d^J_{h1, h2}(z)` partial-wave projection over `((1-z)/2)^{|h1-h2|/2} ((1+z)/2)^{|h1+h2|/2}` factors. Five nested channel tiers were evaluated across `n = 3, 4, 5` and paired with `n = 1, 2` and `n = 6..16` background blocks (`2x2` / `3x3`):

| Gate 0 Positive Control Metric | Measured Worst Error | Acceptance Threshold | Status |
| :--- | :--- | :--- | :--- |
| 4D/2D Quadrature convergence (`n=3..5, m<=4`) | `4.73e-109` | `< 1e-100` | PASS |
| Chebyshev OOS interpolation error (`5-pt` / `6-pt` at `z=0.37`) | `7.55e-113` / `5.75e-108` | `< 1e-95` | PASS |
| Raw `(cn1\|cn2)` vs `(cn2\|cn1)` swap asymmetry | `4.16e-108` | `< 1e-98` | PASS |
| Direct Gram matrix symmetry `\|G - G^T\| / \|\|G\|\|_max` | `6.58e-109` | `< 1e-95` | PASS |
| Type II VS Gram PSD `min_eig` across all 5 tiers | `-3.06801e-106` | `>= -1e-90` | PASS |
| HiGHS LP vs equilibrated Clarabel SDP max rel diff (1D/2D/4D) | `1.61e-9` | `< 1e-8` | PASS |

Standalone checks also confirmed symmetric PSD for odd-`|lambda| = 1` modes at `(n=3, J=4)` (`sym_err = 1.48e-61`, `eigs = [-6.07e-61, 1.728571]`) and exact threshold vanishing (`< 1e-100`) for 3-cluster `|sigma_1^(0) sigma_1^(0)> -> |hh>` couplings at `n = 4` (`lambda_Kallen = 0`).

---

## 2. Progressive Tier Collapse & Minimal Null Witnesses

As shown in [fig1_multispin_6pt_collapse.png](figures/fig1_multispin_6pt_collapse.png), expanding intermediate channels progressively drives both `g11_eff` and every 1D/2D family bound to zero (`J >= 0` and `J >= 2` give identical 1D and 2D intervals):

| Tier | `(n=4, J=2)` dim / rank / `g11_eff` | `(n=5, J=2)` dim / rank / `g11_eff` | `S_{2,4}` `[0, c_max]` | `H_2^{(2)}` (`g=2`) `[0, c_max]` | `H_3^{(2)}` (`g=3`) `[0, c_max]` |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `wave9_4x4_scalar` | `4 / 4 / 0.244431` | `4 / 4 / 7.425253` | `[0, 0.377079]` | `[0, 1.883052]` | `[0, 11.187509]` |
| `scalar_5x5` | `4 / 4 / 0.244431` | `5 / 5 / 0.297565` | `[0, 0.377079]` | `[0, 1.656170]` | `[0, 5.106788]` |
| `lam0_multispin` | `7 / 6 / 0.048257` | `11 / 9 / 0.184054` | `[0, 0.004026]` | `[0, 0.055981]` | `[0, 3.158724]` |
| `lam0_plus_s2m2` | `8 / 6 / 0.0` (`\|v_0\|=0.5378`) | `12 / 10 / 0.097707` | **`[0, 0]`** | **`[0, 0]`** | `[0, 1.676848]` |
| `full_even_lam_multispin` | `11 / 6 / 0.0` (`\|v_0\|=0.4675`) | `20 / 12 / 0.0` (`\|v_0\|=0.0808`) | **`[0, 0]`** | **`[0, 0]`** | **`[0, 0]`** |

Minimal irreducibly null-locked sub-blocks extracted from the full matrix also preserve `rank(G) = rank(G_sub)` at 110 digits:
- **`n4_J2_minimal` (`7x7`, rank 6):** adds `h_sigma2_2_0`, `h_sigma3_2_0`, and `h_sigma2_2_m2` to the `4x4` scalar basis (`|v_0| = 0.494251`, `||G v||_inf <= 1.14e-109`).
- **`n5_J2_minimal` (`15x15`, rank 12):** adds `h_sigma4_0_0`, `lam=0` spin states (`S <= 6`), and `m <= 4, |lambda|=2` (`|v_0| = 0.005948`, `||G v||_inf <= 3.67e-107`).

For the 2D plane `(c_1 S_{2,4}, c_2 H_3^{(2)})`, three null-locked blocks alone have normal rays strictly enclosing the origin: `(n=3, J=2)` at `(+0.16875, +0.096429)`, `(n=4, J=2)` at `(-0.648224, +0.023381)`, and `(n=5, J=2)` at `(+0.375991, -0.058269)`. That enclosure forces `(c_1, c_2) = (0, 0)`. (Open boundary caveat: allowing all 4 families simultaneously in an unconstrained 4D linear combination `(S_{2,4}, H_1, H_2, H_3)` still leaves a bounded 4D polytope under `J >= 0`, e.g., `S_{2,4} in [-8.765304, +0.835390]`, and hits the `[-100, +100]` box on `H_1, H_2` under `J >= 2`, because multi-family null-kernel cancellations evade `n <= 5` single-channel constraints.)

![Progressive Schur margin and deformation bound collapse](figures/fig1_multispin_6pt_collapse.png)

---

## 3. Nonlinear Robustness, Rank Rigidity, and EFT Wilson Bounds

From [prong2_nonlinear_eft_uniqueness.py](prong2_nonlinear_eft_uniqueness.py) ([prong2_nonlinear_eft_results.json](prong2_nonlinear_eft_results.json)) and [fig2_nonlinear_regimes_and_eft_wilsons.png](figures/fig2_nonlinear_regimes_and_eft_wilsons.png):

| Perturbation / EFT Regime | `S_{2,4}` (`n=4, J=2` `min7x7` / `full11x11`) | `H_3^{(2)}` (`n=5, J=2` `min15x15` / `full20x20`) |
| :--- | :--- | :--- |
| Regime I-A: Fixed `G_VS` (also `S24 >= 0` at `n=3, J=2` `5x5`) | `0.0` | `0.0` |
| Regime I-B: Unconstrained `frozen_6pt_free_5pt` (1x1 block bound) | `10.1866` (`n3_J2` lower: `-28.5714`) | `140.1344` |
| Regime I-B: Norm-bounded 5-pt `eps_5 = 1e-4` / `1e-3` / `1e-2` (KKT vs Clarabel `rel < 1e-6`) | `0.00319` / `0.02656` / `0.22964` (`min7x7`) | `1.00036` / `1.44013` / `4.47756` (`min`); `0.17890` / `1.03497` / `4.55145` (`full`) |
| Regime II-A: Uniform `kappa * G_sub` inflation (`kappa_eq` to reopen to Wave 9 / 4x4 cap) | `kappa_eq = 1.03844` (`3.84%`) | `kappa_eq = 1.08676` (`8.68%`) |
| Regime II-B: Spectral `\|\|dG\|\|_2 <= eps \|\|G\|\|_2` (`eps = 1e-4` / `1e-3` / `1e-2`) | `0.00699` / `0.05359` / `0.48148` (`min7x7`) | `1.12106` / `1.84087` / `7.88310` (`min`); `0.52503` / `1.65203` / `8.09031` (`full`) |
| Regime II-C: Rank-preserving `G' = (V_0 + dV)^T (V_0 + dV)` (`\|\|dV\|\|_2 <= 0.5 sigma_min^+`) | **`0.0`** (`< 6.3e-15`) | **`0.0`** (`< 3.8e-12`) |
| Regime II-C: Rank-`(r+1)` hidden sector `h in ker(G_sub)` (`eps_g = 0.05`, `has_sub_null=True`) | **`0.0`** (`11x11`: `0` analytic, `2.03e-10` Clarabel) | **`0.0`** (`< 6.7e-11` analytic, `< 1.2e-8` Clarabel) |

Max relative discrepancy between exact 50-digit analytical/KKT curves and equilibrated Clarabel SOCP+SDP solves across all Regime I-B (`eps_5 >= 1e-4`), II-A, and II-B (`eps >= 1e-4`) targets is `2.23e-7`. Double-precision Clarabel solves skip `eps in {1e-8, 1e-6}` (`skipped_sub1e-4_float64_scale`), where the 50-digit analytical/KKT curves govern asymptotic linearity. On `min7x7`, `rank = rank_sub = 6` gives an empty `ker(G_sub)` (`has_sub_null_mode = false`), so orthogonal hidden-sector verification rests on `full11x11`, `min15x15`, `full20x20`, and `n3_J2_5x5`.

### Exact 120-Digit Low-Energy EFT Wilson Coefficients

Crossing-symmetric amplitudes (`Pure_EH`, `TypeII_VS`, `S_{2,4}`, `H_1^{(2)}`, `H_2^{(2)}`, `H_3^{(2)}`) expand as `f(s, t) - 1/(stu) = g_0 + g_2(s^2+t^2+u^2) + g_3 stu + g_4(s^2+t^2+u^2)^2 + ...` via 120-digit Cauchy DFT (`r = 0.005`, `N = 64`):

| Amplitude / Boundary | `c_dil` | `a_3` | `g_0` | `g_2` | `g_3` | `g_4` | Crossing / Zeta Err |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `Pure_EH` | `0` | `0` | `0` | `0` | `0` | `0` | Exact |
| `TypeII_VS` | `0` | `0` | `2.404113806319` | `1.036927755143` | `2.889881596867` | `0.504174638691` | `1.63e-108` / `2.14e-108` |
| `S_{2,4}` basis | `0` | `0` | `5.787037e-7` (`1/1728000`) | `1.341467e-7` | `1.264188e-7` | `2.136047e-8` | `8.83e-121` |
| `H_3^{(2)}` basis | `0` | `0` | `8.074963e-3` | `1.047069e-3` | `1.362396e-3` | `1.308069e-4` | `1.04e-114` |
| `VS + c_max H_3` (`full_even_lam`) | `0` | `0` | `2.404113806319` | `1.036927755143` | `2.889881596867` | `0.504174638691` | `0.0` shift from VS |

For `Heterotic_KLT` (`--++` stripped `F_VS * (1 - tu/(1+s))`, which is `(t <-> u)`-symmetric only rather than `(s,t,u)`-crossing-symmetric), exact 120-digit Laurent coefficients yield `c_dil = -1`, `a_3 = 0`, `g_0 = 2 zeta(3) + 1 = 3.404113806319` (error `1.78e-116`), `c_s = -1`, and `(t <-> u)` quadratic basis `[c_{s^2}, c_{tu}] = [-5.882083, 17.911877]` (corresponding to directional rescalings `g_2^(11) = 2.004966` vs `g_2^(12) = 2.138691`).

![Regime sensitivity and EFT Wilson convergence](figures/fig2_nonlinear_regimes_and_eft_wilsons.png)

---

## 4. Updated 18-Candidate 6-Gate Scorecard & Lean 4 Formalization

Updating Wave 9's scorecard ([fig3_18_candidate_6gate_scorecard.png](figures/fig3_18_candidate_6gate_scorecard.png)) yields:
- **Explicit 6-Gate Completions (`3`):** `Pure_EH`, `TypeII_VS`, `Heterotic_KLT`.
- **Killed Deformations & Slices (`15`):** All 13 Wave 8/9 candidates remain `KILLED`. Both previously open positive slices (`Unconstructed_Slice_VS_plus_c_S24_in_0_to_0p377` and `Unconstructed_Slice_VS_plus_c_H3_in_0_to_1p883`) are now **`KILLED`** under fixed-`G` Gate 5c multi-spin 6-pt SDP (`gate5_6pt_3pt_ds_sdp = false`, `unconstructed_positive_slices = []`, `nonstring_survivors_all_6_gates = []`).

Formal proofs in pure `Init` Lean 4.36.0 ([wave10_pillar1_uniqueness_theorems.lean](wave10_pillar1_uniqueness_theorems.lean)) verify:
- Generalized `k`-channel Gram PSD (`gramForm_nonneg`) and nested-channel Rayleigh inheritance (`nested_channel_rayleigh_inheritance`),
- Rank-surjectivity zero-Schur rigidity (`rank_surjectivity_zero_schur`), hidden orthogonal sector invariance (`hidden_orthogonal_sector_invariant`), and quadratic `O(eps^2)` bounds (`rank_preserving_perturbation_quadratic`),
- Two-sided null-lock uniqueness (`two_sided_null_lock_uniqueness`) and 2D 3-ray enclosure collapse (`concrete_2d_three_ray_cone_collapse_S24_H3` certifying `c_1 = 0 /\ c_2 = 0`),
- Proven entrywise interval box bound (`box_enclosure_quad_upper`) composed directly through `certified_interval_lower_bound` / `certified_interval_upper_bound` with `decide` kernel certificates enclosing `10^14 G_VS` within `+/- 1` entrywise:
  `witness_n3_J2_S24_enclosure_cert` (`S_{2,4} >= -1e-12`), `witness_n4_J2_min_S24_enclosure_cert` (`S_{2,4} <= +1e-12`), `witness_n4_J2_min_H2_enclosure_cert` (`H_2^{(2)} <= +1e-11`), and `witness_n5_J2_min_H3_enclosure_cert` (`H_3^{(2)} <= +1e-7`).

![Updated 18-candidate 6-gate scorecard](figures/fig3_18_candidate_6gate_scorecard.png)

---

## Verification & Reproducibility

All deliverables and audit logs live inside this directory (and are SHA-256 mirrored to scratch):
- [prong1_multispin_6pt_gram.py](prong1_multispin_6pt_gram.py) / [prong1_multispin_results.json](prong1_multispin_results.json)
- [prong2_nonlinear_eft_uniqueness.py](prong2_nonlinear_eft_uniqueness.py) / [prong2_nonlinear_eft_results.json](prong2_nonlinear_eft_results.json)
- [wave10_pillar1_uniqueness_theorems.lean](wave10_pillar1_uniqueness_theorems.lean)
- [make_pillar1_figures.py](make_pillar1_figures.py)
- [test_wave10_pillar1.py](test_wave10_pillar1.py)
- [decisions.tsv](decisions.tsv)

Run verification from the repository root:
```bash
ELAN_OFFLINE=1 lean +leanprover/lean4:v4.36.0 exploratory/wave10_pillar1_6pt_multispin_uniqueness/wave10_pillar1_uniqueness_theorems.lean
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v exploratory/wave10_pillar1_6pt_multispin_uniqueness/test_wave10_pillar1.py
```
