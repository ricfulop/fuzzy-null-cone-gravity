# Wave 9 Wall 1: 6-Point Factorization, Consecutive Double-Soft Limits, `n_exact = 4, 5` Cauchy Bootstrap, and `n <= 40` Helicity-Split Audit

## Executive Verdict

- **Non-String 6-Gate Survivors:** **Zero** tested non-string models pass Gates 1–6 cleanly (`nonstring_survivors_all_6_gates = []`). Only the three constructed reference theories (**`Pure_EH`**, **`TypeII_VS`**, **`Heterotic_KLT`**) satisfy all six gates.
- **6-Pt `4x4` Channel Collapse Closes `VS + 0.5 S_{2,4}` and `VS + 5.0 H_3^{(2)}`:** Adding the fourth intermediate sector `|h sigma_3^{(0)}>` at `n = 4, 5` (110 digits) drops the `(n=4, J=2)` lowest relative eigenvalue `lmin / G_11` from `0.27475` (`3x3`) to **`0.01281` (`4x4`)**, shrinking the effective Schur margin `g11_eff` from `6.58822` (`2x2`) to **`0.24443` (`4x4`)**. Combined with the `3x3` `J = 2n - 4` Rank-2 null lock (`c >= 0`), this slashes allowed 1-parameter windows:
  - **`S_{2,4}`:** `[-3.2622, +2.5455]` (`2x2 J>=0`) -> **`[0, +0.377079]`** (`15.4x` width shrink; `27.0x` upper-bound drop from `2x2 J>=2`'s `+10.1635`).
  - **`H_3^{(2)}`:** `[-10.0, +6.3226]` (`2x2 J>=0`) -> **`[0, +1.883052]`** (`8.67x` width shrink; `24.1x` upper-bound drop from `2x2 J>=2`'s `+45.4279`).
  - **`H_2^{(2)}`:** `[-10.0, +3.6296]` (`2x2 J>=0`) -> **`[0, +0.691120]`** (`19.7x` width shrink).
- **Consecutive Double-Soft Commutator `[S_5, S_6]`:** Verified at 80 digits on `M_6^EH`: leading Weinberg operators commute identically (`0.0`); sequential Cachazo-Strominger `S^{(0)} + S^{(1)}` holds to `< 2.5e-24` for `(5^+, 6^+)` (`4.56e-26`, `7.54e-26`) and `(5^-, 6^+)` Order A (`2.47e-24`), and `1.22e-15` in `(5^-, 6^+)` Order B; and the `O(eps^1)` commutator residual `|Delta_comm|` decays as `O(eps)` (`8.25e-8` at `1e-6` -> `8.44e-10` at `1e-8`) for same-helicity `(5^+, 6^+)` MHV while remaining constant `O(1)` (**`1.16083`** at both `1e-6` and `1e-8`) for mixed-helicity `(5^-, 6^+)` NMHV.
- **Wave 7A Asymptotic `n <= 40` Helicity-Split Survivors Eliminated at Gate 3 + Gate 5a:** Both `Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65` (`min_2x2_det_rel = +0.279318` at `n = 31, J = 64`) and `Heterotic_plus_0.2_gS24_a3_0` (`max |c_g| = 3.257828` driven at `n = 4, J = 4`) survive 4-pt `n <= 40`, then fail 5-pt soft/BCFW consistency and generate spurious 6-pt 3-particle massless poles (`6.031e9` unit-form-factor `|M_4(++++)|` `(012|P)` proxy and `0.2 * 1.175e7` MHV `(023|P+)` pole).
- **Honest Unconstructed Boundary Slices:** The shrunk 1-parameter windows `VS + c_1 S_{2,4}` (`0 < c_1 <= 0.377079`) and `VS + c_2 H_3^{(2)}` (`0 < c_2 <= 1.883052`) remain open under 4-pt `n <= 40`, 6-pt `4x4` (`n=4,5`) + `3x3` (`n=3..16`) SDP, and finite-level linear Cauchy `n_exact <= 5` (`SpinCap_NoN1` `dualLB ~ 1.03e-5`..`1.36e-5`), but have **no constructed unitary 5-pt/6-pt nonlinear completion** (while in Wave 8 `Win2: Het + c_g (stu)^2 S_{2,4}` failed 5-pt `M_5(-++++)` BCFW/soft `xi_dep = 0.96569` at Gate 3).

---

## Prong 1: Exact 6-Point Kinematics, Factorization, Double-Soft `[S_5, S_6]`, and `3x3`/`4x4` SDP

### 1A. Exact 65-Digit 6-Pt Amplitude Validation & 3-Particle Massless Factorization
Computed in [core_6pt_mp.py](core_6pt_mp.py) and [prong1_6pt_factorization_double_soft_sdp.py](prong1_6pt_factorization_double_soft_sdp.py), stored in [prong1_6pt_results.json](prong1_6pt_results.json):

| Check | Measured Error / Value | Status |
|---|---:|---|
| 6-pt momentum conservation / masslessness | `2.12e-65` / `3.40e-64` | Pass |
| Hodges drop-set invariance (`(012)` vs `(345)`, `(135)`) | `1.37e-64` | Pass |
| Hodges MHV vs 6-pt KLT (`6` perms of `BG` YM) | `1.25e-64` | Pass |
| Berends-Giele vs Parke-Taylor (`n=5`, `n=6`, NMHV gauge) | `1.10e-65`, `5.58e-62`, `2.69e-63` | Pass |
| `S_2(1,2) x S_4(3,4,5,6)` 48-permutation symmetry | `4.87e-64` | Pass |
| 30 collinear checks (`14` holo `1/eps`, `16` suppressed) | max split rel err `3.81e-21` | Pass |
| Massless 3-pt `s_{ijk} -> 1e-22`: MHV `(012)`, `(023)`, NMHV `(012)` | `1.21e-21`, `7.08e-21`, `6.18e-20` (`O(eps)`) | Exact Zero Pole |
| Massless 3-pt NMHV `(0^- 1^- 3^+ | P^+)` factorization | `3.40e-19` rel err (`|s * M_6| = 154.25`) | Exact Match |
| Spurious MHV `(023)` residue for unit `g_{S24}` (`M_4(-+++)!=0`) | `1.175e7` | Gate 5a Exclusion |
| Spurious all-plus `(012)` unit-`M_4(++++)` proxy for `Bosonic_h0.5` | `6.031e9` | Gate 5a Exclusion |

### 1B. Consecutive Double-Soft Graviton Limits & `[S_5, S_6]` Commutator (`dps = 80`)
Using exact recoil-corrected consecutive soft kinematics `(e_outer = 1e-4, e_inner = 1e-14)` and rescaled amplitude `f(e4, e5) = e4^3 e5^3 M_6^EH`:

- **Same-helicity `(5^+, 6^+)` MHV:**
  - Sequential Cachazo-Strominger `S^{(0)} M_5(rec) + S^{(1)} M_5`: **`4.56e-26`** (Order A: `5` softest) and **`7.54e-26`** (Order B: `4` softest).
  - Leading Weinberg `[S_5^{(0)}, S_6^{(0)}]`: **`0.0`**. Sequential leading difference at `1e-12`: `2.02e-12`.
  - Antisymmetric double-soft commutator probe `Delta_comm(eps) = [f(eps,0) + f(0,eps) - f(0,0) - f(eps,eps)] / (eps * f(0,0))`: **`8.250e-8`** (`eps=1e-6`) -> **`8.438e-10`** (`eps=1e-8`), ratio curvature **`9.10e-10`** (`[S_5^+, S_6^+] = 0` to `O(eps)`).
- **Mixed-helicity `(5^-, 6^+)` NMHV:**
  - Sequential Cachazo-Strominger `S^{(0)} + S^{(1)}`: **`2.47e-24`** (Order A: `5^+` softest) and **`1.22e-15`** (Order B: `4^-` softest).
  - Leading Weinberg commutator: **`0.0`** (leading sequential diff `1.90e-12`).
  - Subleading commutator `Delta_comm(eps)`: **`1.160830`** (`eps=1e-6`) and **`1.160831`** (`eps=1e-8`), complex `-0.663601 - 0.952450 j`, ratio curvature **`0.5446`** (`[S_5^-, S_6^+] != 0` due to opposite-helicity soft propagator cross-terms).

### 1C. Massive `3x3` & `4x4` Gram SDP Collapse, 3-Cluster Cascades, and Bridge C Verification
Using precomputed 110-digit worldsheet residues (`cache_vs_6pt_110dps.json`, 135-dps Chebyshev OOS `< 1e-100`), both exact Schur LP (`scipy.optimize.linprog(method='highs')`) and diagonally preconditioned Clarabel SDP return **`Optimal` / `Solved`** with agreement to `< 1e-8` across every tier (`n = 1..8`):

| Gram Tier | `S_{2,4}` Schur / LP `[c_min, c_max]` | `H_3^{(2)}` Schur `[c_min, c_max]` | Clarabel 2D `(++)` `[c_1, c_2]` | Status |
|---|---:|---:|---:|---|
| `2x2` (`J>=2`) | `[-21.70809, +10.16349]` | `[-39.10744, +45.42788]` | `[+0.7516, +47.0008]` | `Solved` |
| `2x2` (`J>=0`) | `[-3.26220, +2.54545]` | `[-10.00000, +6.32258]` | `[-0.9031, +8.5658]` | `Solved` |
| `3x3` (`J>=2`) | `[0.0, +9.35509]` | `[0.0, +44.17530]` | `[+0.3587, +44.9260]` | `Solved` |
| `3x3` (`J>=0`) | `[0.0, +2.54545]` | `[0.0, +6.32258]` | `[-0.9031, +8.5658]` | `Solved` |
| **`4x4` (`J>=0` & `J>=2`)** | **`[0.0, +0.377079]`** | **`[0.0, +1.883052]`** | `[-1.1550, +7.6511]` (`J>=0`) | `Solved` |

Key structural findings in Prong 1C:
- **Exact `4x4` Witness `(n=4, J=2)`:** `g11_eff = 0.24443146`, `d_{S24} = -0.64822373`, `d_{H3} = -0.12980600` (`lmin / G_11 = 0.012811`). Spot checks confirm `S_{2,4} = +1.0` fails (`min_eig = -0.14959`), `S_{2,4} = -0.1` fails `3x3` `(n=3, J=2)` (`min_eig = -0.006736`), while `S_{2,4} = +0.01` passes `4x4`.
- **6-Pt Triple-Cluster & Heterotic Checks:** Exact 3-cluster Type II VS cascades give `1.0 + O(1e-56j)` at `(1,1,1)` and `2.161281e-5 + O(1e-58j)` at `(1,1,5)`. On 6-pt Heterotic KLT (`n=3`), `R_{22}^{Het}(3, 0.5) = 2.41e-54` (`0` exact), `G_{22}^{Het}(J=2,4,6) = {1.48616, 1.94780, 0.08584}`, and `Win2` 4-pt 1x1 `S_{2,4}` lies in `[-2.79065, +2.17532]`.
- **Bridge C (`prong1b_3x3_gram_6pt.py`) Polynomial Audit (`z = 0.37`):**

| `n` | `R_{22}` Bridge C vs Exact (`rel_diff`) | `R_{23}` Bridge C vs Exact (`rel_diff`) | `R_{33}` Bridge C vs Exact (`rel_diff`) |
|---:|---|---|---|
| `3` | `0.126878` vs `0.126878` (`1.64e-65`) | `0.698551` vs `0.698551` (`4.19e-60`) | `1.613181` vs `1.613181` (`8.50e-63`) |
| `4` | `0.099245` vs `0.062441` (**`0.5894`**) | `1.258504` vs `1.258504` (`9.28e-64`) | `1.318238` vs `1.318238` (`3.30e-62`) |
| `5` | `-0.002869` vs `+5.466e-5` (**`53.49`**) | `0.122949` vs `0.190093` (**`0.3532`**) | `0.941235` vs `0.941235` (`6.93e-63`) |

Despite the hardcoded `n=4 c_{22}` and `n=5 c_{22}, c_{23}` discrepancies in Bridge C (`R_{22}` even turned negative at `n=5`), Bridge C's Regime I-A `c < 0` closure stands under the corrected exact polynomials (`bridgeC_c_lt_0_closure_verified_under_exact_polys = True`; all `6` `J = 2n - 4` blocks across `n = 3..8` in Prong 1 and all `14` across `n = 3..16` in Prong 2 are exact Rank-2 null-locked with `|lmin / G_11| < 1e-106`).

![Prong 1 6-Pt Bounds & Double-Soft Commutator](figures/fig1_wave9_6pt_channel_bounds_and_double_soft.png)

---

## Prong 2: `n_exact = 2..5` Global Cauchy (`n_max = 36`), `n <= 16` `3x3`, and `n <= 40` Helicity-Split Scan

### 2A. Higher-Level (`n_exact = 2, 3, 4, 5`) Global Cauchy Bootstrap
Implemented in [prong2_highlevel_cauchy_and_n40_scan.py](prong2_highlevel_cauchy_and_n40_scan.py) with outputs in [prong2_highlevel_results.json](prong2_highlevel_results.json). Primal `theta` uses column-equilibrated `gelsy` (`cond = 1e-11`); dual certificates `y` use full-range column-equilibrated QR with Kahan-Parlett re-orthogonalization, achieving machine-precision dual orthogonality (`orth <= 8.6e-16` across every family and level of the 8 main runs) and avoiding rank-truncation leakage:

| Regime & Level | Shape (`rows x cols`, `ratio`) | `VS - EH` `in_max` / `dualLB` | `S_{2,4}` `in_max` / `dualLB` | `H_3^{(2)}` `in_max` / `dualLB` | `NEG_Spin2` `in_max` / `dualLB` | `max(orth)` |
|---|---|---:|---:|---:|---:|---:|
| `FullDegen_nex2` | `3109 x 1350` (`2.30x`) | `1.32e-6` / `1.04e-8` | `2.10e-7` / `7.03e-11` | `1.71e-7` / `5.36e-11` | `1.05e-6` / `8.71e-9` | `2.72e-16` |
| `FullDegen_nex3` | `4939 x 2367` (`2.09x`) | `3.85e-6` / `4.04e-7` | `5.86e-8` / `1.01e-10` | `5.30e-8` / `1.03e-10` | `3.87e-7` / `2.78e-8` | `2.13e-16` |
| `FullDegen_nex4` | `7159 x 3711` (`1.93x`) | `9.46e-6` / `1.94e-6` | `5.29e-8` / `2.40e-9` | `5.26e-8` / `1.00e-9` | `5.91e-7` / `2.03e-7` | `4.71e-16` |
| `FullDegen_nex5` | `9769 x 5368` (`1.82x`) | `1.12e-5` / `1.72e-6` | `2.39e-7` / `1.58e-9` | `7.39e-8` / `6.60e-10` | `1.01e-6` / `1.76e-7` | `8.03e-16` |
| `SpinCap_nex2` | `3109 x 428` (`7.26x`) | `1.000` / `0.7527` | `4.35e-5` / `5.23e-6` | `4.04e-5` / `4.89e-6` | `2.16e-2` / `7.92e-3` | `2.41e-16` |
| `SpinCap_nex3` | `4939 x 821` (`6.02x`) | `1.000` / `0.7442` | `6.07e-5` / `8.99e-6` | `7.19e-5` / `1.11e-5` | `4.39e-3` / `1.45e-3` | `2.17e-16` |
| `SpinCap_nex4` | `7159 x 1408` (`5.08x`) | `1.000` / `0.7409` | `6.13e-5` / `1.02e-5` | `7.29e-5` / `1.35e-5` | `4.38e-3` / `1.45e-3` | `3.30e-16` |
| `SpinCap_nex5` | `9769 x 2196` (`4.45x`) | `1.000` / `0.7247` | `6.27e-5` / `1.03e-5` | `7.44e-5` / `1.36e-5` | `4.38e-3` / `1.28e-3` | `8.59e-16` |

- **Nested Row Monotonicity (`L2 <= L3 <= L4 <= L5`) on Fixed `n_exact = 5` Bases:** Primal `||r||_2` is strictly monotone `L2 <= L3 <= L4 <= L5` for ALL 5 families in both regimes (`SpinCap_NoN1` `||r||_2`: `VS-EH` `8.510 -> 46.906 -> 76.818 -> 91.515`; `NEG_Spin2` `3.27e-3 -> 9.25e-2 -> 0.1576 -> 0.1989`; `NEG_DP` `3.33e-13 -> 9.18e-10 -> 4.90e-8 -> 4.34e-5`; `S_{2,4}` `1.33e-12 -> 6.11e-5 -> 8.57e-5 -> 8.84e-5`; `H_3^{(2)}` `1.33e-12 -> 3.49e-5 -> 4.83e-5 -> 4.94e-5`). Note that on `FullDegen_AllowN1_nex5`, `L2` (`3109 x 5368`) and `L3` (`4939 x 5368`) are underdetermined (`||r||_2 ~ 1e-29..1e-27`), whereas `SpinCap_NoN1` stays overdetermined (`1.42x..4.45x`) with `orth <= 8.59e-16` across all four nested levels.
- **Finite-Difference Stability (`eps_dp = 1e-6` vs `5e-7`, `SpinCap_NoN1__nex4`):** Dual LB relative diffs `< 0.77%` (`2.85e-4` for `VS-EH`, `3.08e-4` for `S_{2,4}`, `3.22e-4` for `H_3^{(2)}`, `1.28e-3` for `NEG_DP`, `7.64e-3` for `NEG_Spin2`).

### 2B & 2C. Coupled `n = 1..16` (`3x3`/`4x4`) & `n = 1..40` (`80`-digit, `J <= 84`) Helicity-Split Scan
- **Asymptotic `3x3` `n <= 16` (`J <= 30`, 110 digits):** All `119` `3x3` blocks remain PSD; `J = 2n - 4` stays Rank-2 null-locked (`|lmin / G_11| <= 2.21e-107` through `n=16`); interior `J = 2n - 6` decays smoothly `~1.15/n`: `0.29182 (n=5)` -> `0.16954 (n=8)` -> `0.10333 (n=12)` -> `0.06957 (n=16)`. No `n = 9..16` `3x3` block tightens `[0, +0.377079]` (`S_{2,4}`, `H_1^{(2)}`) or `[0, +1.883052]` (`H_3^{(2)}`).
- **80-Digit Helicity-Split Extension (`n = 1..40`, `J <= 84`):**
  - `Heterotic + c_g g_{S24}` bound stabilizes cleanly at **`max |c_g| = 3.2578284316612165`** (driven at `n=4, J=4`).
  - `Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65` preserves `min_2x2_det_rel = +0.2793176972` (worst block `n = 31, J = 64`). `Bosonic_parity_even_a3_1.0` saturates `det_rel = -1.02e-16` at `n = 29, J = 60`. Both `Bosonic_h0.5` and `Heterotic + c_g g_{S24}` are eliminated at Gates 3 and 5a.

![Prong 2 Cauchy Monotonicity & Asymptotic Scans](figures/fig2_wave9_highlevel_cauchy_and_n40_asymptotics.png)

### 2D. Unified 6-Gate Non-String 4D Gravitation Scorecard
Summarized dynamically across all 18 candidates in [prong2_highlevel_results.json](prong2_highlevel_results.json) (`unified_6gate_scorecard`):
- **Explicit 6-Gate Completions (PASS):** `Pure_EH`, `TypeII_VS`, `Heterotic_KLT`.
- **Killed Deformations (FAIL):** `VS_minus_EH_dF`, `Win1_Ghost_ch_0p05`, `Bent_Regge_Sublinear`, `Bent_Regge_Superlinear`, `Shifted_Integer_CHR_a_0p35`, `Finite_Width_FW_B`, `VS_plus_negative_S24_or_H3_c_lt_0`, `VS_plus_MultiFamily_S24_0p5_H3_0p5`, `VS_plus_5p0_H3_AllPlus`, `Het_plus_1p5_S24_MultiFamily`, `Win2_Het_plus_cg_stu2_S24`, `Bosonic_h0p5_S24_0p5_gS24_a3_0p65`, `Heterotic_plus_0p2_gS24_a3_0`.
- **Unconstructed Positive Slices (OPEN linearly / at 4pt+6pt SDP, no constructed 5-pt/6-pt completion):** `VS + c_1 S_{2,4}` (`0 < c_1 <= 0.377079`), `VS + c_2 H_3^{(2)}` (`0 < c_2 <= 1.883052`).

![Unified 6-Gate Scorecard](figures/fig3_wave9_unified_6gate_scorecard.png)

---

## Formal Verification (Pure `Init` Lean 4.36.0)

Compiled cleanly with zero `Mathlib`, zero `sorry`, zero warnings under offline Lean v4.36.0 in [wall1_wave9_6pt_highlevel_theorems.lean](wall1_wave9_6pt_highlevel_theorems.lean):
1. `rank1_coupling_vanishing_3x3` / `rank1_coupling_vanishing_4x4`: vanishing orthogonal diagonal entries force all off-diagonal Gram couplings to zero.
2. `null_eigenvector_E00_rigidity_3x3` / `null_eigenvector_E00_rigidity_4x4` / `positive_drive_forces_nonneg_coeff`: `J = 2n - 4` null vector with `v_1 != 0` locks `delta >= 0`.
3. `triple_pole_rank1_product_nonneg` / `triple_pole_factorization_rank1_minor`: 3-cluster product nonnegativity and rank-1 minor vanishing.
4. `double_soft_weinberg_commutator_zero` / `double_soft_subleading_commutator_identity`: exact scalar/holomorphic double-soft commutator cancellation and mixed cross-derivative gap (abstract `Int` operator identity).
5. `nested_ls_step_monotone` / `nested_ls_chain_L2_L3_L4_L5` / `nested_farkas_dual_step_monotone`: primal L2 and dual Farkas monotonicity `L2 <= L3 <= L4 <= L5`.
6. `sylvester_3x3_schur_identity` / `schur_3x3_tighter_than_2x2` / `rayleigh_interlacing_3x3_le_2x2`: cleared-denominator `3x3` Schur contraction (`g22 > 0, det_{23} > 0`) and Rayleigh eigenvalue interlacing.
7. `six_gate_exclusion_soundness`: 6-gate conjunction exclusion theorem.
8. `concrete_4x4_n4_J2_kills_S24_0p5_and_H3_5p0`: exact integer-scaled rational witness proving `(n=4, J=2)` `4x4` closes `c_{S24} = 0.5` and `c_{H3} = 5.0`, while `2x2` passed `c_{S24} = 0.5`, plus strict upper bounds `< 377079/10^6` and `< 1883053/10^6`.

---

## Reproduction & Verification

```bash
PYTHONDONTWRITEBYTECODE=1 python3 exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/prong1_6pt_factorization_double_soft_sdp.py
PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 python3 exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/prong2_highlevel_cauchy_and_n40_scan.py
PYTHONDONTWRITEBYTECODE=1 python3 exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/make_wave9_figures.py
ELAN_OFFLINE=1 lean exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/wall1_wave9_6pt_highlevel_theorems.lean
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/test_wave9_wall1.py
```

Decision ledger: [decisions.tsv](decisions.tsv).
