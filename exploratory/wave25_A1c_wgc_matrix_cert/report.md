# Wave 25 Lane A1c: Five-Sum-Rule Coupled 2x2 Matrix Black Hole WGC & Reissner-Nordstrom WGC All-Spin Continuum Certification

- **Track ID:** `wave25_A1c_wgc_matrix_cert`
- **Branch:** `research/wave25-A1c-wgc-matrix-cert-2026-12-05`
- **Verdict:** **`A1C_UNCONDITIONAL_WGC_MATRIX_CERTIFIED`** (Stages `E1`–`E5` all `CERTIFIED`, `0` gate failures)
- **Primary Reference:** Henriksson, McPeak, Russo, Vichi (HMRV), *Bounding Violations of the Weak Gravity Conjecture*, arXiv:`2203.08164v2` (MTW mostly-plus signature `(-,+,+,+)`, harmonized with Wave 25 Lane `A5`).
- **Frozen Gate Provenance:** Task-0 gate frozen at commit `be4383af` (`design_gate.json` sha256 `6e2d80c3f283...`, `verdict.py` sha256 `9391a86d82ff...`, **0-byte diff** preserved throughout).

> **Honest Open Limits & Scope Disclosures (Verbatim Gate Contract)**
> - `link1_pass_claimed = false`
> - `link1_full_pass_granted = false`
> - Tree-level / weakly coupled EFT dispersion relations (HMRV 2203.08164v2 assumptions: Regge < s^2, weak coupling, IR cutoff m_IR)
> - Couples all 5 photon-gravity dispersion relations (I_g, I_f, I_h, I_0, I_{beta^2}) with non-diagonal 2x2 matrix PSD V^+ >= 0; external hh and h-psi scattering sectors remain tracked in A2d and A3f/A3g, so link1_full_pass_granted remains false.

> **Numerical Rounding Convention:** Every machine-checked number in `results/*.json` is stored as an exact rational string or lossless power-of-two outward dyadic (`man * 2^exp`) paired with an IEEE-754 `float_outward`. In every table and sentence below, every lower bound (`>=`, `_lb`) is strictly rounded **down** and every upper bound (`<=`, `_ub`) is strictly rounded **up**.

---

## 1. Executive Summary

This lane delivers the first all-spin continuum (`l >= 0`, `m >= M`) ball-arithmetic + pure-`Init` Lean 4.36.0 certification of the **full coupled five-sum-rule Einstein-Maxwell EFT positivity system** (`I_g, I_f, I_h, I_0, I_{beta^2}`) of HMRV `2203.08164v2`, including **true non-diagonal 2x2 matrix PSD certification** of the even-spin `V^+(l, m)` matrix (`K_{11}^+ > 0`, `K_{22}^+ > 0`, `det V^+ = K_{11}^+ K_{22}^+ - (K_{12}^+)^2 > 0`).

Key verified deliverables across Stages `E1`–`E5`:

1. **Stage E1 (Exact Five-Sum-Rule SymPy Derivation & Literature Sign Resolution):**
   - Independently re-derived all 5 dispersion sum rules (`I_g, I_f, I_h, I_0, I_{beta^2}`) from the low-energy helicity amplitude matrix `L(s, t, u)` (Eqs. (2.14)–(2.15)) and Appendix A Wigner `d`-function partial waves (Eqs. (A.10)–(A.23)), achieving **exact zero symbolic residual** across even spins `l in {0, 2, 4, 6, 8}` and odd spins `l in {3, 5, 7}`.
   - **Erratum 1 (Printed Sign Inconsistency in HMRV Eqs. (3.7)/(3.9)):** Confirmed that the printed `I_{beta^2}` entries `V^+_{22} = I_{beta^2,2} + I_{beta^2,3}` (even `l >= 2`) and `V^o = I_{beta^2,2} - I_{beta^2,3}` (odd `l >= 3`) leave an uncancelled non-integrable double pole `+1 / (2 (1 - y)^2)` at `y = 1` on every spin `l >= 2` via the exact Chu-Vandermonde identity `d^l_{2,-2}(-1) = (-1)^l`. Swapping the sign of `I_{beta^2,3}` (`V^+_{22} = I_{beta^2,2} - I_{beta^2,3}`, `V^o = I_{beta^2,2} + I_{beta^2,3}`) cancels both double and single poles at `y = 1` identically into pure polynomials in `y` (`0` for `l = 2`, `(3/2) y^2` for `l = 3`, `7 y^3 - (21/2) y^2` for `l = 4`, etc.), proved symbolically in Stage `E1` and for **all spins `l >= 2`** in Lean 4 (`thm08_ibeta2_chu_vandermonde_all_spins`).
   - **Footnote 16 Framing:** Recorded HMRV Section 3.3 Footnote 16 (`M^2 |beta| > 267.1 log(M/m_IR)`) as a **typo-level direction reversal** (`>` should be `<=`), while framing our `lin_beta_matrix` result (`c1 = 18.909`, `>= 14.12x` tighter than `267.1`) as a **new, sharper coupled 2x2 matrix PSD bound** (NOT an erratum of `267.1`).
   - Verified `Z_2 x Z_2` electromagnetic duality / parity symmetries (`phi_f -> -phi_f` swaps `V^+_{11} <-> V^-` and `V^0 <-> V^-_0`; `phi_h -> -phi_h` leaves `det V^+` invariant) and tree-level UV completions (massive scalar, axion, and spin-2 2x2 matrix).

2. **Stage E2 (All-Spin Continuum Arb Certification of 6 Exact-Rational Benchmarks + Live Off-Diagonal Control):**
   - Certified all **6 exact-rational benchmarks** across `l in [0, infinity)`, `x = M^2/m^2 in (0, 1]` (`l_cut = 200`, `x_0 = 1/10`) using exact `fmpq_poly` pole-cancelled kernels, 3rd-order `u = alpha^2` real-axis factored Volterra/Bessel `Jet1D` remainders, closed-form midpoint+Lipschitz `T2` pole evaluators, **exact degree-4 Bernstein convex-hull quartic determinant certification** in `T3 Band 1`, and exact `V^-(l, x)/x` duality-boundary factorization in `R_low`.
   - Improved pure `g_2` sharpness to exact `c1 = 3243/125 = 25.944` (beating Wave 25 Ex1's `28.01` by `2.066` exact).
   - Certified **3 `f_3`-free rays** (`mu1_f = 0` exact) spanning the full `(g_2, f_2)` WGC cone (`wgc_electric_f3_free` `29.407`, `wgc_ray_half_f3_free` `27.316`, `wgc_ray_three_quarter_f3_free` `28.187`).
   - Certified **2 genuine 2x2 matrix PSD benchmarks** (`h_3`-free exact):
     - `lin_beta_matrix`: `c1 = 18909/1000 = 18.909` (`>= 14.12x` sharper than Footnote 16's `267.1`).
     - `full_rn_wgc_matrix`: `c1 = 19191/250 = 76.764` in `g_2 +- f_2 +- 4 beta/M_P^2`, equivalently **`c1/4 = 19191/1000 = 19.191`** in HMRV Eq. (1.10)–(1.11) `4 alpha_{1,2} +- beta/M_P^2`.
   - Passed a **live off-diagonal `matrix_det_mutation_control`**: rescaling `phi_h -> (5/4) * phi_h` on `lin_beta_matrix` leaves both diagonals unchanged and strictly positive (`K1_lb >= 1.5227 > 0`, `K2_lb >= 0.5172 > 0`), yet the certifier rigorously rejects the negative determinant on `l = 4`, `x in [7/8, 1]` with `det_ub <= -0.1529 < 0`.

3. **Stage E3 (Standard Model RN-WGC Evaluation Across 3 Explicit Hadronic Rosters & 3 Shared A5 IR Scales):**
   - Verified all 4 SHA-256-pinned SM inputs against 60-digit Arb recomputation (`max_sm_recomp_rel_err <= 3.90e-16 <= 1e-13`).
   - Evaluated **all 3 explicitly named SM hadronic rosters** (`hadronic_piK`, `sm_light_spectrum_v1_msbar_uds` read verbatim from pinned JSON, and explicitly non-pinned `quark_uds_constituent_proxy`) at both `M = m_e` and `M = 2 m_e`: the Standard Model sits deep inside every certified bound by **`>= 33` orders of magnitude** (`k_* <= 6.42e-35` at `M = m_e`), while the reverse-sign SM test is excluded on all 6 benchmarks.
   - Certified finite-IR impact-parameter ceilings `b_tilde_max` directly consuming Stage `E2`'s lossless `large_b_scalar_floor_lb` and `t3_band2_eps_max_ub` across all 3 Wave 25 `A5` shared `m_IR/M` scales (`H0/m_e`, `1e-10`, `1e-6`), exceeding the `A5` `@lumen` R2 binding caps by **`>= 7.87x`** on every scale even under the conservative minimum across all 6 benchmarks.

4. **Stage E4 (Pure-`Init` Lean 4.36.0 Formal Audit):**
   - `lean/AuditA1cWgcMatrix.lean` (`sha256: d484982e032d1a7e06aa4e80331a862660d677f49ceb0b7424f79443b81952f3`) compiles cleanly with Lean `4.36.0`, exact imports `["Init"]`, **26 theorems** (**10 axiom-free**, remaining 16 using only standard `{propext, Classical.choice, Quot.sound}`), **0 warnings**, **0 `sorry`/`admit`**, **0 `native_decide`**, and **12/12 live mutations rejected**.

5. **Stage E5 (Publication Figures, Fail-Closed Pure-Stdlib Replay & 100% Leaf-Tamper Tests):**
   - Generated 2 300-DPI PNG+PDF figures verified **100% Arial-only** by live `pdffonts`.
   - Hardened pure-stdlib `reproduce.py --check` replays every exact moment, Bug #2/#3, `f_3`-free, `h_3`-free, `beta^2`-discard, large-`b` floor, `E2 -> E3` IR inequality binding, Lean SHA/static check, live `pdffonts`, and verbatim `honest_scope_disclosures`, backed by `test_a1c_cert.py` with **100.0% every-scalar-leaf handoff tamper coverage** and 9 live adversarial replay tamper controls.

---

## 2. Stage E1: Five-Sum-Rule Algebra & Erratum 1 Resolution

All five sum rules (`I_g, I_f, I_h, I_0, I_{beta^2}`) were derived directly from HMRV `2203.08164v2` Eqs. (2.14)–(2.15) and Appendix A partial waves (`d^l_{0,0}, d^l_{2,2}, d^l_{2,0}, d^l_{2,-2}`) in `audit_hmrv_5sum_algebra.py` (`results/e1_five_sum_rule_algebra.json`). Every non-`I_{beta^2}` kernel (`I_{g,1}, I_{g,2}, I_f, I_{0,1}, I_{0,2}, I_h`) has exact zero symbolic residual against Eqs. (3.3)–(3.10) and cancels all apparent `1/(1 - y)` and `1/(1 - y)^2` poles at `y = 1`.

### Table 1: Erratum 1 (`I_{beta^2,3}` Printed Sign Inconsistency) Witness Table

| Spin `l` | Sector | Printed Formula (Eqs. 3.7/3.9) | Printed Double-Pole Residue at `y = 1` | Corrected Formula (First Principles) | Pure Polynomial in `y`? | Exact Value at `y = 1` | Direct Derivation Residual |
|---:|---|---|---:|---|---|---:|---:|
| 2 | `V^+_{22}` (even) | `I_{b2,2} + I_{b2,3}` | `+1/2` | `I_{b2,2} - I_{b2,3}` | Yes (`0` identically) | `0` | `0` |
| 3 | `V^o` (odd) | `I_{b2,2} - I_{b2,3}` | `+1/2` | `I_{b2,2} + I_{b2,3}` | Yes (`(3/2) y^2`) | `3/2` | `0` |
| 4 | `V^+_{22}` (even) | `I_{b2,2} + I_{b2,3}` | `+1/2` | `I_{b2,2} - I_{b2,3}` | Yes (`7 y^3 - (21/2) y^2`) | `-7/2` | `0` |
| 5 | `V^o` (odd) | `I_{b2,2} - I_{b2,3}` | `+1/2` | `I_{b2,2} + I_{b2,3}` | Yes | `-21` | `0` |
| 6 | `V^+_{22}` (even) | `I_{b2,2} + I_{b2,3}` | `+1/2` | `I_{b2,2} - I_{b2,3}` | Yes | `-117/2` | `0` |
| 7 | `V^o` (odd) | `I_{b2,2} - I_{b2,3}` | `+1/2` | `I_{b2,2} + I_{b2,3}` | Yes | `-125` | `0` |
| 8 | `V^+_{22}` (even) | `I_{b2,2} + I_{b2,3}` | `+1/2` | `I_{b2,2} - I_{b2,3}` | Yes | `-231` | `0` |

**Universal mechanism:** Since `d^l_{2,-2}(1 - 2y) = y^2 P^{(4,0)}_{l-2}(1 - 2y)` evaluates at `y = 1` (`z = -1`) to `(-1)^{l-2} = (-1)^l`, the `1/(1 - y)^2` numerator of `I_{beta^2,2}(y) = y^2 (8 - 7y)/(4(1-y)^2) - L y^2/(4(1-y))` at `y = 1` is `+1/4`, whereas the numerator of `I_{beta^2,3}(y) = (2 - y)/(4(1-y)^2) d^l_{2,-2}` at `y = 1` is `+(-1)^l / 4`. Therefore `I_{beta^2,2} - (-1)^l I_{beta^2,3}` cancels the double pole identically (`1/4 - 1/4 = 0`, and likewise the single pole), while the printed sign `I_{beta^2,2} + (-1)^l I_{beta^2,3}` doubles it to `+1/2 / (1 - y)^2` for every spin `l >= 2`.

---

## 3. Stage E2: All-Spin Continuum Certification of 6 Benchmarks

Every benchmark functional lives in the exact polynomial basis `(1 - p)^3 p^k` (`k in 1..8` for `phi_g, phi_f, phi_0`; `k in 2..8` for `phi_h`; `k in 3..8` for `phi_b`) and satisfies exact rational conservation laws:
- **Bug #3 (`g_3`-free):** `mu1_g + psi2_0 = 0` exact.
- **Bug #2 (`psi_4`-free):** `psi4_0 + (1/4) psi4_b = 0` exact.
- **Exact `beta^2` discard soundness:** `4 mu1_g + 5 mu1_f - mu1_b <= 0` exact (discarding a non-positive multiple of `beta^2 >= 0` strictly weakens the bound).
- **`f_3`-free / `h_3`-free:** `mu1_f = 0` and/or `mu1_h = 0` exact whenever required by the benchmark specification.

The spin-mass domain `l >= 0`, `x = M^2/m^2 in (0, 1]` is partitioned with `l_cut = 200` and `x_0 = 1/10`:
- **`l = 0`:** Exact closed-form rational bounds `V^0(0, x) >= l0_v0_min_lb`, `V^-(0, x) >= l0_vm0_min_lb`.
- **`R_low` (`2 <= l <= 200`, `x in (0, 1]`):** Exact pole-cancelled `fmpq_poly` kernels integrated with 1-thread Arb ball arithmetic, adaptive `dps = max(48, int(0.75*l) + 28)`, precomputed small-`x` Maclaurin `arb_poly` bounds, and exact `V^-(l, x)/x` factorization on exact duality-boundary rays (`wgc_electric_f3_free`, `full_rn_wgc_matrix`).
- **`T2` (`l >= 201`, `x in [1/10, 1]`):** Certified uniform Volterra envelope constants `B_t2_ub = {(0,0): <= 0.7986, (2,0): <= 0.9245, (2,2): <= 1.0456, (2,-2): <= 1.0456}` with closed-form midpoint + Lipschitz bounds across `x in [1/10, 1]`.
- **`T3 Band 1` (`l >= 201`, `x in (0, 1/10]`, `b in (0, b_tail]`):** Exact order-3 `u = alpha^2` real-axis factored `Jet1D` expansion with certified Volterra/Bessel constants `A_0 <= 0.7979`, `A_2 <= 0.9078`, `A_4 <= 1.0172`, `M_0 = 1`, `M_2 <= 1.5037`, `M_4 <= 2.4201`, and **exact degree-4 Bernstein convex-hull determinant certification** (`thm25_bernstein_quartic_convex_hull`) on `t = 1/(2 nu) in [0, t_max]` for matrix benchmarks.
- **`T3 Band 2` (`b >= b_tail`):** Exact `1/b^3` asymptotic floor `A_floor = min(3(c_{g,1}+c_{f,1})-(c_{g,2}+c_{f,2}), 3(c_{g,1}-c_{f,1})-(c_{g,2}-c_{f,2}), 3 c_{g,1}-c_{g,2}) > 0` (and `det_A = A_{11}^+ A_{22} - ((3/2) c_{h,2})^2 > 0` for matrix benchmarks) with rigorous relative remainder `eps_max < 0.85` (and Young's inequality matrix PSD closure proved in Lean 4 `thm15_young_band2_matrix_psd_closure`).
- **`T4`:** 6 independent high-precision direct `mpmath` spot checks per benchmark (`36/36 PASS`, spins up to `l = 350`).

### Table 2: Certified Stage E2 Benchmark Summary (`l_cut = 200`, `x_0 = 1/10`, Total Wall Time `616.66s`)

| Benchmark | Target Combination | Exact `c_1` (Gate Max) | Exact `c_{0,raw}` (`_lb`) | Matrix PSD? | `R_low` Boxes (`min_sc >=`) | `T2` Boxes (`min_sc >=`) | `T3` `b_tail` / Boxes (`min_sc >=`, `eps_max <=`) | Large-`b` Floor `A_floor` (`det_A >=`) |
|---|---|---:|---:|:---:|---:|---:|---:|---:|
| `pure_g2_sharp` | `g_2` | `3243/125 = 25.944` (`<= 26`) | `-40386049/1008000` (`>= -40.0656`) | No | `19237` (`4.52e-7`) | `205` (`1.18e-2`) | `130` / `3142` (`3.07e-8`, `0.6239`) | `16.8443` (n/a) |
| `wgc_electric_f3_free` | `g_2 +- f_2` (`f_3`-free) | `29407/1000 = 29.407` (`<= 32`) | `-1261232821/27720000` (`>= -45.4991`) | No | `19141` (`9.75e-8`) | `183` (`7.72e-3`) | `130` / `4376` (`7.65e-9`, `0.8195`) | `>= 10.0008` (n/a) |
| `wgc_ray_half_f3_free` | `g_2 +- (1/2) f_2` (`f_3`-free) | `6829/250 = 27.316` (`<= 29`) | `-731017687/17325000` (`>= -42.1944`) | No | `18813` (`6.07e-7`) | `129` (`3.45e-2`) | `130` / `2428` (`3.73e-8`, `0.6008`) | `>= 9.9999` (n/a) |
| `wgc_ray_three_quarter_f3_free` | `g_2 +- (3/4) f_2` (`f_3`-free) | `28187/1000 = 28.187` (`<= 30.5`) | `-481372319/11088000` (`>= -43.4139`) | No | `18729` (`2.66e-7`) | `183` (`6.02e-3`) | `130` / `3610` (`4.31e-9`, `0.8116`) | `>= 9.9996` (n/a) |
| `lin_beta_matrix` | `M^2|beta| - (874301/9900000) g_2 M^2 M_P^2` (`h_3`-free) | `18909/1000 = 18.909` (`<= 26`) | `-469348081/12600000` (`>= -37.2499`) | **Yes** | `19731` (`5.28e-6`; `det >= 4.03e-8`) | `97` (`1.19`; `det >= 6.59e-2`) | `165` / `2902` (`7.55e-7`; `det >= 4.60e-16`, `0.5252`) | `18.001` (`det >= 321.3945`) |
| `full_rn_wgc_matrix` | `g_2 +- f_2 +- 4 beta/M_P^2` (`f_3, h_3`-free) | `19191/250 = 76.764` (`<= 105`; **`c1/4 = 19.191`**) | `-541007/3850` (`>= -140.5213`; **`/4 >= -35.1304`**) | **Yes** | `21573` (`2.08e-6`; `det >= 1.53e-8`) | `77` (`2.52`; `det >= 7.16`) | `130` / `2582` (`1.11e-6`; `det >= 2.40e-13`, `0.2445`) | `>= 65.0004` (`det >= 4052.7384`) |

**Live Off-Diagonal Matrix Determinant Mutation Control:** Scaling `phi_h -> (5/4) * phi_h` on `lin_beta_matrix` leaves `K^+_{11}` and `K^+_{22}` bit-for-bit unchanged and strictly positive (`witness_k1_lb >= 1.5227 > 0`, `witness_k2_lb >= 0.5172 > 0`), yet the Arb certifier catches and rejects the negative 2x2 determinant on `l = 4`, `x in [7/8, 1]` with `witness_det_ub <= -0.1529 < 0`.

---

## 4. Stage E3: Standard Model RN-WGC Evaluation & Finite-IR Ceilings

### 4.1 Pinned Input Provenance & All 3 Explicit SM Hadronic Rosters

All four vendored SM inputs in `inputs/` match their frozen SHA-256 digests (`beta_g2_handoff.json`, `g2_g3_results.json`, `sm_light_spectrum_v1.json`, `w_sector_v1.json`), and independent 60-digit Arb recomputation of every Dirac species (`e, mu, tau, u, d, s, c, b, t`) plus the pinned `W+-` boson matches `g2_g3_results.json` to **`max_sm_recomp_rel_err <= 3.90e-16`** (gate threshold `1e-13`).

To eliminate hadronic-modeling ambiguity, we evaluate and report **all three explicitly named SM hadronic rosters** (with `+-2%` hadronic box uncertainty corners and `+-` signs on `f_2` and `beta` checked exhaustively via interval arithmetic):

| Roster ID | Explicit Provenance | `g_2` [`GeV^-4`] | `f_2` [`GeV^-4`] | `beta` (HMRV `(-,+,+,+)`) [`GeV^-2`] |
|---|---|---:|---:|---:|
| `hadronic_piK` | Leptons (`e, mu, tau`) + heavy quarks (`c, b, t`) + `W+-` (`80.377 GeV`) + charged meson ChPT scalar loops `pi+-` (`0.13957039 GeV`) & `K+-` (`0.493677 GeV`) | `[1.90910932e8, 1.90910933e8]` | `[-5.2066619e7, -5.2066618e7]` | `[24.710417, 24.710418]` |
| `sm_light_spectrum_v1_msbar_uds` | Exact declared Dirac spectrum read verbatim from pinned `inputs/sm_light_spectrum_v1.json` (MS-bar `u=2.16e-3, d=4.67e-3, s=0.0934 GeV`) + `W+-` (`80.377 GeV`) | `[1.91266312e8, 1.91266313e8]` | `[-5.2163540e7, -5.2163539e7]` | `[26.653390, 26.653391]` |
| `quark_uds_constituent_proxy` | Explicit non-pinned constituent-quark sensitivity proxy (`m_u = m_d = 0.33 GeV, m_s = 0.50 GeV`) + leptons + heavy quarks + `W+-` (NOT attributed to `sm_light_spectrum_v1.json`) | `[1.90910932e8, 1.90910933e8]` | `[-5.2066619e7, -5.2066618e7]` | `[24.710703, 24.710704]` |

### 4.2 SM Margins Across Both Scales (`M = m_e` and `M = 2 m_e`) & Dual Normalizations

Every corner across all 3 SM hadronic rosters satisfies all 6 certified bounds with `>= 33` orders of magnitude of headroom, while the sign-flipped SM test (`-g_2, -f_2, -beta`) is rigorously excluded on all 6 benchmarks:

| Benchmark | `M = m_e` Min SM LHS (`>=`) | `M = m_e` Allowed Negativity (`<=`) | `M = m_e` `k_*` (`<=`) | `M = 2 m_e` Min SM LHS (`>=`) | `M = 2 m_e` Allowed Negativity (`<=`) | `M = 2 m_e` `k_*` (`<=`) | Reverse-Sign SM Excluded? |
|---|---:|---:|---:|---:|---:|---:|:---:|
| `pure_g2_sharp` | `2.8974e+38` | `2262.91` | `7.81e-36` | `1.1589e+39` | `2280.89` | `1.97e-36` | Yes |
| `wgc_electric_f3_free` | `2.0911e+38` | `2564.87` | `1.23e-35` | `8.3645e+38` | `2585.26` | `3.10e-36` | Yes |
| `wgc_ray_half_f3_free` | `2.4943e+38` | `2382.57` | `9.56e-36` | `9.9772e+38` | `2401.50` | `2.41e-36` | Yes |
| `wgc_ray_three_quarter_f3_free` | `2.2927e+38` | `2458.66` | `1.08e-35` | `9.1709e+38` | `2478.20` | `2.71e-36` | Yes |
| `lin_beta_matrix` (coupled) | `2.5588e+37` | `1641.25` | `6.42e-35` | `1.0235e+38` | `1654.36` | `1.62e-35` | Yes |
| `lin_beta_matrix` (`g_2 = 0` slice) | `max SM M^2|beta| <= 6.96e-6` | `RHS <= 1641.25` (`slack >= 1641.24`) | n/a (`>= 14.12x` vs `267.1`) | `max SM M^2|beta| <= 2.79e-5` | `RHS <= 1654.36` (`slack >= 1654.35`) | n/a (`>= 14.12x` vs `267.1`) | Yes |
| `full_rn_wgc_matrix` (`g_2 +- f_2 +- 4 beta/M_P^2`) | `2.0911e+38` | `6673.59` | `3.20e-35` | `8.3645e+38` | `6726.80` | `8.05e-36` | Yes |
| `full_rn_wgc_matrix` (`4 alpha_{1,2} +- beta/M_P^2`, HMRV Eqs. 1.10–1.11) | `5.2278e+37` | `1668.40` | `3.20e-35` | `2.0911e+38` | `1681.70` | `8.05e-36` | Yes |

### 4.3 Certified Finite-IR Impact-Parameter Ceilings Across All 3 Wave 25 A5 Shared Scales

Using Stage `E2`'s exact exported `large_b_scalar_floor_lb` and `t3_band2_eps_max_ub` (plus exact channel-resolved `(eps11p, eps22, eps_h)` when enforcing the 2x2 matrix determinant condition on `lin_beta_matrix`), every benchmark passes finite-`m_IR` scalar diagonal survival across `R_low` (`2 <= l <= 200`), `T3 Band 1`, and `T3 Band 2`, AND full 2x2 matrix determinant survival at the `T3 Band 2` endpoint `b_tilde_max = b_max * M` (with `T2` scalar `loss/floor < 3.870e-9` and 2x2 matrix `perturbation/eig_lb < 0.1248` independently verified across all 18 scalar and 6 matrix rows, `#10245`/`#10274`):

| Shared `A5` Scale `m_IR / M` | Conservative Min `b_tilde_max` (`>=`, Limiting: `wgc_electric_f3_free`) | `b_phys_max = b_tilde_max / m_e` [`GeV^-1`] (`>=`) | `nu_all_x` Ceiling (`>=`) | `A5` `@lumen` R2 Binding Cap | Ratio `A1c_min / A5_cap` (`>=`) | `pure_g2_sharp` / `lin_beta_matrix` / `full_rn_wgc_matrix` `b_tilde_max` (`>=`) |
|---|---:|---:|---:|---:|---:|---|
| `H0_over_me` (`2.8119...e-39`) | `1.9995e+25` | `3.9130e+28` | `3.1072e+25` | `2.539355...e+24` | **`7.87x`** | `3.8739e+25` / `3.7187e+25` / `2.6264e+25` |
| `1e-10` | `1.8490e+06` | `3.6184e+09` | `2.8733e+06` | `234817` | **`7.87x`** | `3.5823e+06` / `3.4387e+06` / `2.4287e+06` |
| `1e-6` | `3983.58` | `7.7956e+06` | `6190.49` | `504` | **`7.90x`** | `7717.92` / `7408.58` / `5232.56` |

**Exact Finite-IR Scope Boundary Disclosures (Distinguishing Zero-Cut vs Literal-Cut Regimes):**
- **Zero-cut (`m_IR = 0`, `p in [0, 1]`):** Stage `E2` certifies ALL spins `l >= 0`, `x in (0, 1]`, including all 4 scalar channels AND full 2x2 matrix PSD (`det V^+ > 0`) on `lin_beta_matrix` and `full_rn_wgc_matrix` across `l = 0`, `R_low`, `T2`, `T3 Band 1`, and `T3 Band 2`.
- **Literal unshifted cut (`p in [eps, 1]`) at `l = 0` (`#10260`, `#10281`, `#10314`):** On the 4 interior benchmarks (`pure_g2_sharp`, `wgc_ray_half_f3_free`, `wgc_ray_three_quarter_f3_free`, `lin_beta_matrix`), both `l = 0` functionals remain strictly positive (`>= 0.0883`) directly under the literal cut. On the 2 exact duality-boundary benchmarks (`wgc_electric_f3_free`, `full_rn_wgc_matrix`, where `mu0_g = mu0_f = 1` and `mu1_f = 0` so `V^-_0(x) == 0` identically at `eps = 0`), the **unshifted** literal cut makes `V^-_{0,eps}(x)` negative by `-2.5226e-12` and `-1.0749e-11` at `eps = 1e-6` (and `-1.9947e-77`, `-8.4996e-77` at `H0/m_e`); adding the spin-independent functional offset `J_eps = int_0^eps (phi_g - phi_f) dp` restores `V^-_{0,eps}(x) + J_eps >= 0` and covers even `2 <= l <= 200` within `< 4.350e-10` of the `V^-/x` floor (`#10281`), and exact rational `j=2..4` moment reweighting restores all `216/216` cut-interval moment equalities with max coeff shift `< 5.374e-8` (`#10314`), while full pointwise PSD / physical boundary-shift normalization on reweighted cut functionals remains outside the frozen zero-cut polynomials.
- **Finite-IR 2x2 matrix PSD scope (`#10282`, `#10299`, `#10313`):** Stage `E3`'s `rlow_survives_finite_eps` and `t3_band1_survives_finite_eps` flags check the **scalar diagonal** loss against `r_low_min_scalar_lb` (`l >= 2`) and `t3_min_scalar_lb`; finite-IR 2x2 matrix PSD is directly certified in `T3 Band 2` at `b_tilde_max` (all 6 matrix endpoints, replayed in `reproduce.py`), independently verified across all 6 rows in `T2` (`< 0.1248`, `#10245`/`#10274`), and independently certified in `R_low` at `H0/m_e` and `1e-10` (`< 0.002023` on `lin_beta_matrix`, `< 0.139906` on `full_rn_wgc_matrix`, `#10313`), whereas per-box finite-IR 2x2 matrix perturbation across `R_low` at `1e-6` and `T3 Band 1` (e.g., via shifted quartic Bernstein boxes, `#10299`) is NOT inferred from the scalar/determinant summary minima alone and remains outside the frozen E3 summary checks.

---

## 5. Stage E4: Pure-`Init` Lean 4.36.0 Formal Audit

`lean/AuditA1cWgcMatrix.lean` (`sha256: d484982e032d1a7e06aa4e80331a862660d677f49ceb0b7424f79443b81952f3`) was compiled and audited by `lean_verify.py` (`results/lean_status.json`, `38.79s`, zero host/temp paths):

- **Toolchain & Hygiene:** Lean `4.36.0`, exact imports `["Init"]`, `0` warnings, `0` `sorry`/`admit`, `0` `native_decide`, `0` custom `axiom` declarations, allowed axioms only (`Classical.choice`, `Quot.sound`, `propext`).
- **Theorem Inventory (`26` theorems total, `10` axiom-free):**
  - `thm01`–`thm08`: Erratum 1 printed double-pole residue `+1/2` (`l = 2, 3, 4` axiom-free), exact fixed polynomials (`l = 2, 3, 4, 5`), and **all-spin Chu-Vandermonde parity theorem** (`l >= 2`).
  - `thm09`–`thm12`: `Z_2 x Z_2` EM duality & parity invariance + exact factor-4 RN-WGC mapping `4 (4 alpha_{1,2} +- beta/M_P^2) = g_2 +- f_2 +- 4 beta/M_P^2`.
  - `thm13`–`thm15`: Exact 2x2 Sylvester PSD equivalence, diagonal-positive / determinant-negative witness theorem, and Band-2 Young's inequality matrix PSD closure.
  - `thm16`–`thm22` (**7 axiom-free theorems**): Cleared-denominator exact rational verification of **all 6 Stage E2 benchmarks** (`mu0_g, mu0_f, mu0_h`, Bug #3, Bug #2, `f_3`-free, `h_3`-free, `beta^2`-discard, gate thresholds, and exact large-`b` scalar & 2x2 matrix floors).
  - `thm23`–`thm26`: `beta^2`-discard soundness, Footnote 16 coupled -> `g_2 = 0` specialization, **degree-4 Bernstein quartic convex-hull lower bound** (used in `T3 Band 1`), and IR truncation floor monotonicity.
- **Live Mutation Suite:** **`12 / 12`** adversarial Lean mutations (`mut01`–`mut12`, targeting Erratum 1 residues/polynomials, Chu-Vandermonde sign, RN factor-4, Sylvester determinant, Band-2 closure, Bug #3, `f_3`-free, Footnote 16 factor-14, `h_3`-free, and Bernstein quartic coefficients) compiled to non-zero exit codes and were **100% rejected**.

---

## 6. Stage E5: Figures, Packaging & Independent Reproduction

Both publication figures pass live `pdffonts` verification with **100% Arial-only embedded fonts** (`results/figure_font_audit.json`):
- `figures/fig1_wgc_g2_f2_plane_and_ibeta2_erratum.{png,pdf}` — (A) Certified all-spin `f_3`-free WGC exclusion polygon in `(g_2, f_2)` vs Wave 25 Ex1 and SM; (B) Erratum 1 printed `1/(2(1-y)^2)` double pole vs sign-corrected finite polynomials.
- `figures/fig2_matrix_psd_rn_wgc_and_lin_beta.{png,pdf}` — (A) Certified 2x2 matrix PSD & live off-diagonal mutation control on `lin_beta_matrix` (`l = 4`, `det_ub <= -0.152 < 0` with diagonals unchanged); (B) Certified IR ceilings across all 3 `A5` shared scales (`>= 7.8x` above `A5` binding caps).

### Offline Reproduction Commands & Verifier Scope

```bash
# Fast pure-stdlib verification (works under both python3 -B and isolated python3 -I -B):
PYTHONDONTWRITEBYTECODE=1 python3 -I -B exploratory/wave25_A1c_wgc_matrix_cert/reproduce.py --check

# Full pytest gate + coherent-dyadic + bool->int coercion + 100% every-scalar-leaf handoff tamper suite:
PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v \
  exploratory/wave25_A1c_wgc_matrix_cert/test_gate.py \
  exploratory/wave25_A1c_wgc_matrix_cert/test_a1c_cert.py

# Full end-to-end recomputation of Stages E1 -> E2 -> E3 -> E4 -> E5 -> handoff -> check (1-thread):
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 nice -n 19 python3 -B \
  exploratory/wave25_A1c_wgc_matrix_cert/reproduce.py --run-all
```

**Verifier Scope & Custody Notes (Cross-Family Audit Clarifications):**
- **Host/temp path & binary hygiene scope (`#10061`, `#10073`, `#10105(e)`, `#10114`, `#10259 N1/N2`, `#10293`, `#10303`):** `reproduce.py:_scan_hygiene()` scans **all 28/28 lane files (text AND binary PNGs/PDFs)** for the banned token (`0/28` hits) and **all 27/27 non-frozen lane files (text AND binary PNGs/PDFs)** for all 5 host/OS-temp path prefixes (including bare temp directories; `0/27` hits); only byte-immutable Task-0 `design_gate.json:7` (`be4383af`) retains its original `scratch_mirror_dir` metadata path.
- **External SHA-256 pins, fail-closed git provenance & independent E2 Arb custody (`#10066`, `#10079`, `#10090`, `#10105(a)-(b)`, `#10204`, `#10234`, `#10304`, `#10311`):** `reproduce.py` pins the frozen SHA-256 digests of `results/e1_five_sum_rule_algebra.json` (`c4ee9e70…`), `results/e2_wgc_matrix_allspin.json` (`9745acef…`), `results/e3_sm_rn_wgc_and_ir.json` (`c3d65064…`), and `lean/AuditA1cWgcMatrix.lean` (`d484982e…`) plus the producer-certified Band-2 channel error floors externally outside `wave25_handoff.json`. Git quarantine checks fail closed unless `merge-base --is-ancestor` exits strictly `1` (rejecting `rc = 0` and missing-object `rc = 128`), and worktree runs enforce fresh-parity comparison on `git_provenance`. The all-spin `R_low`/`T2`/`T3` positivity, 2x2 matrix determinants, and live off-diagonal mutation control in Stage `E2` (`9745acef…`) were independently recertified cross-family from scratch in `632.96s` Arb (`#10311`, exact field-for-field semantic match on all 6 benchmarks and live matrix mutation control, differing only in non-deterministic `elapsed_seconds`), recorded in `wave25_handoff.json` as `independently_recertified_arb_633s_exact_semantic_match_swift_xenon_10311`.
- **Standalone E3 Bernstein `M_*`, finite-IR scalar & matrix replay, & read-only Lean replay (`#10070`, `#10082`, `#10096`, `#10103`, `#10105(c)-(d)`, `#10216/#10248`, `#10232`):** `reproduce.py --check` independently verifies all 90/90 E3 `M_*_ub` witnesses against exact pure-`Fraction` degree-`n` Bernstein sup bounds from pinned E2 coefficients, verifies all 3 channel-resolved Band-2 bounds (`band2_eps11p_ub <= 0.02372`, `band2_eps22_ub <= 0.52512`, `band2_eps_h_ub <= 0.11387` on `lin_beta_matrix`) against externally pinned floors, and replays the exact pure-`Fraction` constant + `b^4` + `b^6` losses and exact 2x2 finite-IR determinant inequalities across all 18 scalar and 6 matrix Band-2 endpoints. `lean_verify.py` runs read-only by default (verifying semantic parity against committed `results/lean_status.json` without overwriting `elapsed_seconds`; pass `--write` to regenerate).

