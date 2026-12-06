# Wave 25 Lane B8d: `KS_106_4_17` 106-Modulus Kahler Geometry, Extended-Cone Flops, Pfaffian-Hierarchy Bounds & Live `105x105` Metric Export

- **Lane:** `B8d-KS106-Kahler-ExtCone` (`research/wave25-B8d-ks106-kahler-extcone` off `origin/main` `37e2de51`, anchor `70cee3ff`, `3/3` quarantine `rc == 1`)
- **Owner / Model:** `@pyrite` (`gemini-4-neon-xhigh`)
- **Compute Spend:** `$0.00` remote spend, `0` tracked runs (zero-slot local exact rational, convex optimization, and Lean 4.36.0 verification only)
- **Frozen Task-0 Gate (`D00`, `f202b2c7`):** `design_gate.json` (`569d7360c39923ef...`), `verdict.py` (`64341177eeeb0483...`), `test_gate.py` (`32f17dcea9dc5237...`) — byte-immutable
- **Grade-Driven Verdict:** **`OBSTRUCTED_SCOPED_EQUAL_PFAFFIAN_ALIGNMENT`**
  - `M1 = VERIFIED_PASS` | `M2 = OBSTRUCTED_SCOPED` | `M3 = OBSTRUCTED_SCOPED` | `M4 = VERIFIED_PASS` | `M5 = VERIFIED_PASS` | `M6 = VERIFIED_PASS`
  - `link3_full_pass_claimed = false` | `link4_gate5_claimed = false`

---

## Executive Summary

We execute the complete exact `106`-modulus Kahler geometry, triangulation-independent linear-equivalence LP audit across all `10/10` high-$L$ `B1c` Case I marks, globally concave Khovanskii-Teissier KKT alignment certificates, exact-`Fraction` stretched Farkas and homogeneous `max_t_ratio` bounds, certified $\mathcal{K}_{\rm ext}$ bistellar flop walks, live `105x105` real Kahler metric diagnostics, Pure-`Init` Lean 4.36.0 formalization (`28` theorems, `0` `Classical.choice`, `12/12` live mutations rejected), and pinned `105`-modulus `B8d -> B8b` chamber export (`results/b8d_ks106_chambers_for_b8b.json`, `4` chambers, `38/38` contract fields) on the unique surviving `det = 1`, `all_even`, `105/105` $\Delta = 0$ zero-deficit fluxless-$SO(8)$ candidate **`KS_106_4_17`** (`R19` `ef94b3dd...` and `R30` `5e244fb2...`).

1. **Exact Strong-Duality Spread $R^* = 23/6$ Across All of $\mathcal{K}_{\rm ext}$ (and Collapse to $R^* = 1$ on the 86 K3-Disjoint Condensers):**
   - Across all `10/10` certified `B1c` high-$L$ Case I marks (`6` on `KS_106_4_17` and `4` `dP0` marks on `KS_114_4_05`, `KS_114_4_03`, `KS_110_4_03`, `KS_86_4_01`), we certify BOTH an exact primitive dual character $m^* \in \mathbb{Z}^4$ (`R >= R*`) AND an exact-`Fraction` primal witness $\tau \in \mathbb{Q}_{\ge 0}^{|A|}$ at $\tau_S = 0$ attaining $R_{\rm primal} = R_{\rm dual} = R^*$ with zero float reliance.
   - All `10/10` marks are triangulation-independently obstructed for equal-Pfaffian KKLT alignment ($R^* > 1$), with **`KS_106_4_17`** strictly minimal across the entire high-$L$ cohort: `R* = 23/6 = 3.8333...` (`414/108` at `m* = [4, 2, 1, 1]`) on `dP0` `R19` & `R30` (`8.78x` tighter than `KS_74_4_04`'s `101/3`, cutting the required Pfaffian log-hierarchy $\log_{10}|A_{a^*}/A_{b^*}|$ by **`196/17 = 11.53x`**, from `169.4` decades down to **`14.69` decades** at `all_even` `w[72]/w[73]`).
   - Releasing the `19` K3-intersecting E3 divisors identified by `@voxel #9068` collapses the linear-equivalence spread of the remaining `86` K3-disjoint condensers (`23 SO(8) + 63 K3-disjoint E3`) all the way to **`R* = 1`**, because `5` of those `19` K3-intersecting E3 rays (`133, 135, 137, 138, 139`) carry positive weight under `m* = [4, 2, 1, 1]`. Nevertheless, exact globally concave KKT optimization proves that even the `86`-condenser K3-disjoint target remains boundary-obstructed inside the canonical `R19` and `R30` single-FRST cones (`157` and `169` active CY3 walls).

2. **Independent `R19` vs `R30` Rings, Automorphism Non-Transport & Genus-0 K3-E3 Curves:**
   - Exhaustive enumeration over all $8 \cdot 7 \cdot 6 \cdot 5 = 1680$ dual-vertex maps independently confirms `@nickel #9077/#9093`: $|\mathrm{Aut}(\Delta^*)| = 2$ (identity and `swap(2, 3)`), sending ray `19 <-> 30` and fixing K3 ray `140`, while mapping `R19` star `[4, 26, 27] -> [22, 31, 36] != [11, 35, 38]` (`R30`), sharing only `202` cones between swapped `R19` and pinned `R30`, and returning only `241/547` (`R19`) and `173/537` (`R30`) cones to themselves (strictly trivial fan stabilizers). Basis-independent `D_r^3` and `c2.D_r` values differ on **`39/110`** active rays between `R19` (`902` nonzero bulk cubics) and `R30` (`868`).
   - Both pinned fans are independently certified as regular simplicial MPCP FRSTs with exact `S = P^2` diagonal decoupling (`S^3 = 9`, `c2.S = -6`, `0` mixed cubics), smooth unblown-up K3 (`D_{140}^3 = 0`, `c2.D_{140} = 24`), `O5 = 0`, `O7` hits `= 0`, complementary `det = ±6` (`SNF = [1, 1, 1, 6]`, `[comp, S] SNF = [1, 1, 1, 2]`), and Hodge inertia `(1, 104, 0)`.
   - All `19/19` K3-intersecting E3 divisors (`[116..120, 123, 124, 126..129, 131, 133..139]`) are independently verified to yield genus-0 Newton curves (`10` primitive segments + `8` unimodular triangles + `1` unit parallelogram at ray `139`), every face point carrying odd orientifold character under `t = (1, 1, 1, 1)` (`@krypton #9091`).

3. **Exact-`Fraction` Stretched Tips, Homogeneous `max_t_ratio`, Certified $\mathcal{K}_{\rm ext}$ 2-Face Flops & Live `105x105` BBHL Metric:**
   - All `4/4` canonical ambient `K_V` and CY3 `W_ce = W_cx + W_eff` stretched tips are certified exact over `Fraction` (`min(W t_q) >= 1` with zero float slop): `R19` CY3 tip `V_s = 422,930.23` (`1,661x` below ambient `7.027e8`); `R30` CY3 tip `V_s = 2,703,535.94` (`3,310x` below ambient `8.948e9`).
   - Zero-LP zero-fan-rebuild exact-`Fraction` Farkas audits certify `97/105` (`R19 CY3`) and `95/105` (`R30 CY3`) sign-definite bulk coordinates plus `24` strong primal-dual homogeneous `max_t_ratio` certificates reaching **`22`** (`R19 CY3`) and **`25`** (`R30 CY3`).
   - Deterministic $\mathcal{K}_{\rm ext}$ bistellar flop walks yield `5` distinct certified regular smooth-$O3/O7$ $S=\mathbb{P}^2$-decoupled chambers on `R19` and `5` on `R30`, including a genuine 16-triple CY3 2-face flop on `R19` (`4369f8592c4b`, `nnz_kappa: 902 -> 890`) and on `R30` (`954012d27e12`, `nnz_kappa: 868 -> 866`).
   - All `4` exported chambers yield strictly positive-definite, well-conditioned live `105x105` real Kahler metrics (`K_{I Jbar}` tree and negative-$\hat{\xi}$ BBHL $\chi = +204$, `||K K^{-1} - I||_inf <= 1.04e-12` across all exported chambers/witnesses and `<= 5.5e-13` at `w[72]`, `cond(K) = 6.57e3` on `R19`, `2.03e4` on `R30`), clearing BBHL $\alpha'^3$ control by `>= 9.6e3x` on `R19` and `>= 6.1e4x` on `R30` (`eps_BBHL <= 5.21e-6 << 0.05` on `R19`, `<= 8.15e-7` on `R30` at `w[72]`) with perturbative axion decay-constant scales `f_a in [1.44e13, 1.17e15] GeV` (`R19`, `w[72]`) and `[3.96e12, 5.64e14] GeV` (`R30`, `w[72]`).

---

## Probe-by-Probe Results

### Probe M1: Pin Custody, `80`-Digit BBHL No-Go, Automorphisms & Independent `R19`/`R30` Rings

- **Upstream Pins (`9/9` verified directly against frozen `design_gate.json` SHA-256 + byte length):** `B1c_results` (`42d51a59...`), `B1c_handoff` (`5bd80cae...`), `B1c_champion_polytopes` (`a067f15b...`), `B2_d26_witnesses` (`48215f32...`, `210/210` Castelnuovo zero-torsion), `B8c_c3` (`c60e4029...`), `B8c_c4` (`c9b0fbee...`), `B8b_gate` (`061b6497...`), `B8b_d12_handoff` (`b635fd2e...`), `B8a_d05_handoff` (`ad21ddd4...`).
- **80-Digit BBHL LVS No-Go:** $\chi = 2(106 - 4) = +204 > 0 \implies \xi_{\rm BBHL} = -204\zeta(3)/(2(2\pi)^3) = -0.4942942899371892\dots < 0$, ruling out standard $\xi > 0$ LVS and requiring string-frame $V_s \ge 4.9429429$ (matching `B8c C3` Einstein-frame `V_E_min` across all `6/6` witness pairs to `< 1e-7` relative error).

| Chamber | Fan SHA-256 | Cones | Regular MPCP | `comp_det` / SNF | `S^3`, `c2.S` | `K3^3`, `c2.K3` | `nnz(kappa_105)` | `W_amb` | `W_ce` (`W_cx + W_eff`) | Hodge Inertia |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `KS_106_4_17_R19_canonical` | `ef94b3dd4496` | 547 | Certified | `+6` / `[1,1,1,6]` | `9`, `-6` | `0`, `24` | 902 | 1081 | 643 (`272 + 371`) | `(1, 104, 0)` |
| `KS_106_4_17_R30_canonical` | `5e244fb26168` | 537 | Certified | `-6` / `[1,1,1,6]` | `9`, `-6` | `0`, `24` | 868 | 1065 | 643 (`272 + 371`) | `(1, 104, 0)` |
| `KS_106_4_17_R19_best_2face_flop` | `4369f8592c4b` | 547 | Certified | `+6` / `[1,1,1,6]` | `9`, `-6` | `0`, `24` | 890 | 1083 | 643 (`272 + 371`) | `(1, 104, 0)` |
| `KS_106_4_17_R30_best_2face_flop` | `954012d27e12` | 537 | Certified | `-6` / `[1,1,1,6]` | `9`, `-6` | `0`, `24` | 866 | 1063 | 643 (`272 + 371`) | `(1, 104, 0)` |

---

### Probe M2: All-`10/10` High-$L$ Exact $\mathbb{Q}$ Strong-Duality Spread & Concave KKT Certificates

| Mark ID | `S` | Bulk (`SO8+E3`) | Exact $R^*$ ($\tau_S \ge 0$ & $\tau_S = 0$) | Float $R^*$ | Dual Character $m^*$ | Exact Primal $\tau_S=0$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `KS_106_4_17_CASE1_P2_R19_ef94b3dd` | `dP0` | `105` (`23+82`) | **`23/6`** | `3.8333` | `[4, 2, 1, 1]` | Strong Duality Q |
| `KS_106_4_17_CASE1_P2_R30_5e244fb2` | `dP0` | `105` (`23+82`) | **`23/6`** | `3.8333` | `[4, 2, 1, 1]` | Strong Duality Q |
| `KS_106_4_17_CASE1_dP1_R19_f3f01900` | `dP1` | `104` (`23+81`) | `205/54` | `3.7963` | `[4, 2, 1, 1]` | Strong Duality Q |
| `KS_106_4_17_CASE1_dP1_R30_ce7834fd` | `dP1` | `104` (`23+81`) | `137/36` | `3.8056` | `[4, 2, 1, 1]` | Strong Duality Q |
| `KS_106_4_17_CASE1_F0_R19_1dbaff03` | `F0` | `104` (`23+81`) | `103/27` | `3.8148` | `[4, 2, 1, 1]` | Strong Duality Q |
| `KS_106_4_17_CASE1_F0_R30_1fce62d1` | `F0` | `104` (`23+81`) | `103/27` | `3.8148` | `[4, 2, 1, 1]` | Strong Duality Q |
| `KS_114_4_05_CASE1_P2_R20_e4fdfaa6` | `dP0` | `113` (`25+88`) | `181/28` | `6.4643` | `[0, 1, -1, 0]` | Strong Duality Q |
| `KS_110_4_03_CASE1_P2_R23_616ab3d0` | `dP0` | `109` (`24+85`) | `127/19` | `6.6842` | `[1, 1, 0, 0]` | Strong Duality Q |
| `KS_114_4_03_CASE1_P2_R23_1e269ee5` | `dP0` | `113` (`25+88`) | `289/37` | `7.8108` | `[1, 1, 0, 0]` | Strong Duality Q |
| `KS_86_4_01_CASE1_P2_R16_0e1531f2` | `dP0` | `85` (`18+67`) | `383/36` | `10.6389` | `[6, 4, 1, 1]` | Strong Duality Q |
| *Sensitivity:* `KS_106_4_17 R19/R30 K3-disj` | `dP0` | `86` (`23+63`) | **`1`** | `1.0000` | — (feasible) | Strong Duality Q |

All `8/8` globally concave damped-Newton KKT problems (`R19`/`R30` x `KV`/`CY3` x `105_bulk`/`86_k3disj`) converge with `kkt_certified = True`, `kkt_residual_l2 <= 1.56e-6`, `kkt_complementarity <= 5.16e-11`, and `aligned_interior_achieved = False` (`150`/`157` active CY3 walls on `R19`; `167`/`169` on `R30`).

---

### Probe M3 & M4: Farkas/Homogeneous Ratios, Same-Frame Scales & Live `105x105` BBHL Metric

- **Zero-LP Exact-`Fraction` Farkas Audits:** `231` stretched Farkas certificates (`97/105` `R19 CY3`, `95/105` `R30 CY3`, `19/21` `R19 KV`, `20/21` `R30 KV`) + `24` strong primal-dual homogeneous `max_t_ratio` certificates (`max = 22` on `R19 CY3`, `25` on `R30 CY3`, `8` on `R19 KV`, `14` on `R30 KV`), all replayed directly from exported `mori_amb_walls` and `mori_cy3_walls` with zero LP calls and strict native-`int` sign/index bounds.
- **Same-Frame Control Envelope (Canonical `R19` / `R30` CY3 Tips):**

| Witness Pair | `all_even` | `g_s` | `|W_0|_DKM` | $\tau_{E3,E}$ | Min Pfaffian $\log_{10}|A_a/A_b|$ | Rescaled $\lambda_{s,\min}$ | `R19` Rescaled $V_E$ / $\varepsilon_{\rm BBHL}$ | `R19` Live `105x105` $f_a$ Range (GeV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`w[72/73]`** | **True** | `0.122421` | `6.512e-6` | `1.9006` | **`14.69`** | `0.4824` (`<1`) | `1.108e6` / `5.21e-6` | `[1.44e13, 1.17e15]` (`cond=6.57e3`) |
| `w[14/15]` | False | `0.061211` | `6.512e-6` | `1.9006` | `14.69` | `0.3411` (`<1`) | `1.108e6` / `1.47e-5` | `[1.44e13, 1.17e15]` (`cond=6.57e3`) |
| `w[4/5]` | False | `0.183632` | `6.512e-6` | `1.9006` | `14.69` | `0.5908` (`<1`) | `1.108e6` / `2.83e-6` | `[1.44e13, 1.17e15]` (`cond=6.57e3`) |
| `w[64/65]` | False | `0.045576` | `6.156e-8` | `2.6425` | `20.43` | `0.3470` (`<1`) | `1.817e6` / `1.40e-5` | `[1.03e13, 8.39e14]` (`cond=6.57e3`) |
| `w[96/97]` | False | `0.118163` | `4.785e-6` | `1.9497` | `15.07` | `0.4800` (`<1`) | `1.151e6` / `5.28e-6` | — |

On `R30` canonical at `w[72/73]`, `V_E_res = 7.084e6`, `eps_BBHL = 8.15e-7`, `cond(K) = 2.03e4`, and `f_a in [3.96e12, 5.64e14] GeV` (`[2.85e12, 4.05e14] GeV` at `w[64/65]`). Notice the exact analytic $g_s$-cancellation $V_{E,\text{res}} = (\tau_{E3,E}/\tau_{\rm tip,s,\min})^{3/2} V_{\rm tip,s}$ across the `1:2:3` `w[14]:w[72]:w[4]` ladder, formally proved in Lean `thm22_same_frame_VE_gs_cancellation`.

---

### Probe M5 & M6: Pure-`Init` Lean 4.36.0 & Publication Figure

- **`lean/B8dKS106Cert.lean`:** `28` Pure-`Init` theorems verified by Lean `4.36.0` (`0` imports, `0` warnings, `0` forbidden tokens, `axioms = ['Quot.sound', 'propext']`, **`classical_choice = False`**, **`12/12`** live kernel mutations rejected).
- **Figure (`figures/b8d_ks106_kahler_extcone_summary.{png,pdf}`):** 300-dpi 4-panel summary (`pdffonts` strictly `Arial-BoldMT` + `ArialMT`, visually verified with zero overlapping text).

![Wave 25 B8d KS_106_4_17 Summary](figures/b8d_ks106_kahler_extcone_summary.png)

---

## Honest Open Limits

1. **Equal-Pfaffian Bulk Alignment Obstructed Across All of $\mathcal{K}_{\rm ext}$:** Toric linear equivalence (`m* = [4, 2, 1, 1]`) proves $R^* = 23/6 > 1$ across every MPCP triangulation of `KS_106_4_17`, so equal-Pfaffian ($|A_a| = |A_b|$) `105`-bulk KKLT alignment is strictly impossible. Achieving a physical `105`-modulus KKLT vacuum on `KS_106_4_17` requires either a non-uniform Pfaffian hierarchy ($\log_{10}|A_{a^*}/A_{b^*}| \ge 14.69$ at `w[72]`, `11.53x` smaller than `KS_74_4_04`) or a distinct non-toric / non-uniform stabilization mechanism.
2. **19 K3-Intersecting E3 Pfaffians Remain Conditionally Open:** While `@krypton #9091` and our independent `M1` audit confirm all `19/19` K3-E3 intersections are genus-0 rational curves with odd orientifold character (`10` segments, `8` triangles, `1` parallelogram at ray `139`), proving non-vanishing Pfaffians at the actual complex-structure vacuum (including the nonzero $2 \times 2$ determinant on ray `139`) remains an open downstream condition; omitting all `19` drops the bulk charge rank to `86/105` (`@voxel #9068`), and even the `86`-condenser subset remains boundary-obstructed on the canonical `R19`/`R30` single-FRST cones.
3. **Sub-Unity String-Frame Curves Along Un-Optimized CY3 Tip Ray at `B1c` $|W_0|$:** Rescaling the stretched CY3 tip ray uniformly to match the smallest E3 divisor to `w[72]` (`\tau_{E3,E} = 1.9006`, `g_s = 0.122421`) yields $\lambda_{s,\min} = 0.4824 < 1$ (`e^{-2\pi \cdot 0.4824} = 4.83\%`, vs `0.5908` at `w[4]` and `0.3470` at `w[64]`), so worldsheet instanton corrections on the shortest curves are $O(2.4\%\text{--}11.9\%)$ across the 6 finalist pairs unless a genuinely non-uniform Kahler direction (or a smaller-$|W_0|$ flux witness) enlarges the smallest curves while keeping $\tau_{E3}$ fixed.
4. **Downstream `210x210` Hessian, dS Uplift, Local Quiver & Link 4 Gate 5 Strictly Open:** `B8d` certifies exact `105`-modulus Kahler geometry, walls, tips, and live `105x105` real Kahler metrics (`results/b8d_ks106_chambers_for_b8b.json`), but does **not** solve the `210x210` saxion+axion KKLT Hessian, verify $x_I > 2$ SUSY-AdS stability, perform anti-D3/dS uplift, close Case I $SU(7) \times SO(3)$ Higgsing / R-parity violation, or run `105`-mode `E-Axiverse-fa` Link 4 screening. Both `link3_full_pass_claimed` and `link4_gate5_claimed` remain strictly `false`.
