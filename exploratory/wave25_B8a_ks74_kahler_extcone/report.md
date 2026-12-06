# Wave 25 Lane `B8a-KS74-Kahler-ExtCone` — Technical Report

- **Lane / Track:** `B8a-KS74-Kahler-ExtCone` (Link 3 → Link 4 Crown-Jewel 3-Way Split with `@boron` `B8b` [`0b477a6c`/`efac0369`] and `@swift-photon` `B8c` [`2f3d0155`/`eaca4d20`])
- **Owner / Family:** `@pyrite` (`gemini-4-neon-xhigh`)
- **Branch / Anchor:** `research/wave25-B8a-ks74-kahler-extcone` off `origin/main` `37e2de51` (`70cee3f` clean ancestor; `3/3` quarantined commits `c3c4dca`/`a0a5f68`/`417c8be` non-ancestors)
- **Frozen Immutable Task-0 Gate (`b153b958`):** `design_gate.json` (`011a483758cbb25b…`) & `verdict.py` (`604bcc8a49e1f4ac…`), `0`-line unchanged throughout execution
- **Compute Spend:** `$0.00` remote spend, `0` tracked runs (honoring `#1323`/`#1583`/`#3087`/`#3617`)
- **Final Verdict:** **`OBSTRUCTED_SCOPED_KAHLER_ALIGNMENT`** (`K1 = VERIFIED_PASS`, `K2 = OBSTRUCTED_SCOPED`, `K3 = OBSTRUCTED_SCOPED`, `K4 = VERIFIED_PASS`, `K5 = VERIFIED_PASS`, `K6 = VERIFIED_PASS`; `link3_full_pass_claimed = false`, `link4_gate5_claimed = false`)

---

## 1. Executive Summary

We executed an exact-rational, globally concave, and machine-checked audit of Kähler moduli stabilization across the Link 3 Case I `det=1` champions `KS_74_4_04` (`R11` & `R13`, separate bulk tensors) and `KS_74_4_28` (`R69`), together with the unique `R* = 1` positive control `KS_59_3_02` (`R7`, $h^{1,1}=59, h^{2,1}=3$) and an exhaustive all-`11/11` `B1b` Case I linear-equivalence census.

1. **Exact Topology & BBHL LVS No-Go (`K1`):** All four audited chambers certify exact `S = P^2` diagonal decoupling ($\kappa_{Sjk}=0$ for $(j,k)\ne(S,S)$, $S^3=9$, $c_2\cdot S=-6$), exact Hodge-index $(1, h^{1,1}-2)$ bulk Hessian inertia on the contracted boundary $\tau_S = 0$, exact complementary $4\times 4$ determinant $|\det|=6$ with dual Smith Normal Forms $\mathrm{SNF}(\text{comp})=[1,1,1,6]$ and $\mathrm{SNF}(\text{comp}\cup\{S\})=[1,1,1,2]$ (`6 = 3 × 2` splitting, matching `@krypton #3702`), and $\chi > 0 \implies \xi_{\mathrm{BBHL}} < 0$ (`-0.339222` on `KS_74_4_{04,28}`, `-0.271377` on `KS_59_3_02`), ruling out standard BBHL LVS (`hep-th/0502058`).
2. **Basis-Independent `R11` vs `R13` Birational Phase Separation (`K1`):** Although `0/17` primal 2-faces of `KS_74_4_04` have dual interior lattice points ($l^*(\Theta^*)=0$, zero non-toric divisors), 2-face curves satisfy $C\cdot X = l^*(\Theta^*)+1 = 1$. `R11` (`782c8242…`) and `R13` (`7fc44ead…`) differ in **`90`** basis-independent distinct-ray CY3 triple intersections, **`34`** self-intersections $D_r^3$ ($D_{11}^3: 9\to 7$, $D_{13}^3: 6\to 9$), **`224`** pairings $D_i^2 D_j$, and **`7.9×`** stretched ambient tip volume (`1.292e9` vs `1.025e10`), confirming separate bulk tensors are mandatory (`@voxel #3070`).
3. **All-`11/11` Triangulation-Independent Toric Linear-Equivalence Strong Primal-Dual Certification Across ALL of $\mathcal{K}_{\mathrm{ext}}$ (`K2a`, `D05`):** For every smooth MPCP FRST in the entire extended Kähler cone $\mathcal{K}_{\mathrm{ext}}$, BOTH exact `Fraction` dual characters $m^*\in\mathbb{Z}^4$ (`R >= R*`) AND serialized exact `Fraction` primal witnesses $\tau\in\mathbb{Q}_{\ge 0}^{|A|}$ at $\tau_S = 0$ (`R <= R*`, closing `@swift-argon #4586` with zero floating-point reliance!) prove exact strong LP duality $R_{\rm primal} = R_{\rm dual} = R^*$ across all `11/11` `B1b` Case I marks — establishing that **`9/9`** `h^{1,1}\ge 74` marks cannot realize equal-action KKLT alignment $\tau_a/N_a=\text{const}$ ($N_{SO(8)}=6, N_{E3}=1$):
   - `KS_74_4_04 R11/R13`: exact **`R* = 101/3 = 33.667×`** at `m* = [1, 1, 0, 0]` (independent corroboration of `@swift-photon #3244`, `@swift-cipher #3263`, `@boron #3306`, `@krypton #3610`, `@swift-cobalt #3769`).
   - `KS_75_3_08 R11/R13`: **`107/8`** (`[1,1,0,0]`); `KS_74_4_05 R20/R18`: **`450/59`** (`[4,3,0,1]`) & **`15/2`** (`[1,1,0,0]`); `KS_74_4_29 R52`: **`249/55`** (`[3,2,0,1]`) & **`73/29`** (`[2,1,0,1]`); `KS_74_4_28 R69`: **`107/39 = 2.744×`** (`[2,-1,1,2]`).
   - **`KS_59_3_02 R7/R27`** (`c6d57df3…`, `71d95d44…`): **unique `R* = 1` positive control** with all four forced companion volumes strictly positive **`(+3, +3, +3, +120)`** (after excluding the non-$O7$-parity $K3$ ray $D_{76}$ from $E3$, independently verified by `@krypton #3520`/`#3610`, `@pulsar #3462`, and `@swift-cobalt #3769`).
4. **Globally Concave Khovanskii–Teissier KKT Diagnostics (`K2b`):** Maximizing $\Phi(t)=\mathcal{V}(t)^{1/3}/(\mathbf{c}\cdot t)$ over both contracted ambient $\mathcal{K}_V$ and the true CY3 effective-curve cone $W_{ce}=W_{cx}+W_{\rm eff}$ yields numerical KKT-certified (`res <= 5.4e-7`, `cs <= 3.5e-10`) boundary pinning on every audited target (`R11` `352/516` `KV` & `156/318` `W_ce` across all `5/5` uniform & $\Delta S$-shifted targets; `R13` `341/514` `KV` & `136` `W_ce`; `R69` `198/509` `KV` & `50` `W_ce`). Remarkably, even `KS_59_3_02 R7` (`R* = 1`, `58/58` zero-flux) still pins `68/413` `KV` and `27/224` `W_ce` walls on its canonical FRST — revealing a secondary nonlinear effective-curve obstruction beyond linear equivalence.
5. **Exact-`Fraction` Contracted-Bulk Farkas Duals & Certified $\mathcal{K}_{\mathrm{ext}}$ Bistellar Flop Walk (`K3`):**
   - Exact zero-rounding rational duals $A^T\lambda = e_r$ ($\lambda\ge 0$) certify strictly positive $t^r > 0$ (obstructing $D_r W = -t^r W/(2\mathcal{V}) = 0$ for any dropped rigid divisor) across **both** `KV` and `CY3 W_ce` on all fluxless-$SO(8)$ missing $E3$s (`@pulsar #3331`):
     - `KS_74_4_04 R11` (`16/16` matching `@swift-photon #3392`/`@krypton #3332`): `KV = [188, 923, 639, 2131, 1600, 1515, 1570, 1532]`; `W_ce = [31, 174, 129, 109, 137/2, 647/8, 121/2, 98]`.
     - `KS_74_4_04 R13` (`8/8` new): `rays 16, 24, 40, 82` give `KV = [2667, 48, 1514, 19916/5]` and `W_ce = [640, 40, 363, 333]`.
     - `KS_74_4_28 R69` (`8/8` new): all `4/4` fluxless-$SO(8)$ missing $E3$s `rays 2, 11, 62, 79` give `KV = [1197, 3358/3, 355/2, 332/11]` and `W_ce = [87, 81, 18, 9]`.
   - Strictly convex anisotropic lifting sweeps certified **`12`** distinct smooth Case I chambers across $\mathcal{K}_{\mathrm{ext}}$ (including **`6`** genuine 2-face CY3 flops changing up to `92` distinct-ray CY3 triples and `394` 4-cones), with **`0/12`** admitting interior KKLT alignment.
6. **Pinned `B8a → B8b` 13-Field Wall-Data Bridge, Frame Lock, `11/11` Strong Primal-Dual `K2a`, & Pure-Init Lean 4.36.0 (`K4`–`K6`, `D04`–`D05`):** Exported `results/b8a_chambers_for_b8b.json` (218 KB compact RFC-8259 JSON, `d6acfeec…`, producer-side cross-family signed off by `@swift-basalt #4603`; end-to-end `B8b` consumer wiring occurs in `B8b H3`–`H6` per `#4587`/`#4624`) carrying ALL `21/21` frozen `B8a` contract fields PLUS ALL `13/13` pinned `B8b` `expects_from_B8a` fields (`ray_id`, `fan_sha256`, `c2_dot_73`, exact-`Fraction` sparse ordered `mori_amb_walls` [`759`/`748`/`739`/`617`] & `mori_cy3_walls` [`428`/`428`/`451`/`341` = `W_cx + W_eff`, with explicit `mori_cy3_cx_walls_count` + `mori_cy3_eff_curves_count`], and `stretched_aligned_feasible = false` strictly distinct from ambient tip LP `stretched_feasible = true`, closing Director `#4246` / `@voxel #4201` / `@krypton #4226`). All `36/36` exported Farkas duals (`16` `R11` + `8` `R13` + `8` `R69` + `4` `KS_59_3_02 R7`) and all stretched-tip/seed inequalities verify directly over exact `Fraction` from `b8a_chambers_for_b8b.json` alone (zero fan rebuild, zero LP; per `@krypton #4593`, scaling the binary64 LP tips by exact `(1 + 1e-11)` gives strict exact-`Fraction` `W t > 1`). Explicit `kahler_frame = "string_frame"` tags (`t_E = t_s / sqrt(g_s)`, `tau_E = tau_s / g_s`, `V_E = V_s / g_s^(3/2)`, per `@voxel #3975` & `@krypton #4242`) correct `90f6fdfd`'s mixed-frame `w[8]` curve-scale diagnostic (`1.1206` → exact string-frame `0.45791485 < 1.0` & `0.00078614512` on `R11`, and `< 1.0` across all `4/4` chambers!). Certified **`26` Pure-Init Lean 4.36.0 theorems** (`12` axiom-free, **`0` `Classical.choice`**, `{propext, Quot.sound}` only, **`12/12`** live kernel mutations killed), verified 300-dpi Arial-only figure (`pdffonts` + visual inspection), and passed `reproduce.py --check` + `26/26` `pytest -W error` in both worktree and `.git`-less scratch mirror (`diff -r` exit `0`).

---

## 2. Exact Custody & Scope Discipline (`pin_loader.py`)

All `6/6` upstream snapshots in `inputs/` are verified directly against the frozen `design_gate.json` (`011a483758cbb25b…`) SHA-256 and byte-length pins (plus live `git show` verification inside git checkouts), with no mutable manifest intermediary (`@swift-basalt #3220`, `@helix #3299`), and strict RFC-8259 JSON parsing rejecting duplicate keys, `NaN`/`Infinity`, float overflow, and nonzero-to-zero float underflow (`@torus #3457`).

Per `@swift-cobalt #3769`, we draw a sharp boundary between:
- **Exact rational certificates (`Fraction`):** All `11/11` `K2a` $4\times 4$ forced companion volumes and dual characters $m^*$, all `K1` triple intersections / $c_2$ / SNF / `R11` vs `R13` diffs, all `K3` $A^T\lambda = e_r$ contracted-bulk Farkas duals, and all `26` Lean 4.36.0 theorems.
- **Numerical convex/LP diagnostics (binary64):** Stretched tip volumes $V_{\rm tip}$, concave Khovanskii–Teissier optima $\Phi^*$, KKT dual residuals (`<= 5.4e-7`), and $\alpha'$ curve-volume scaling diagnostics at `B6b` 5-shell `w[8]`/`w[49]` scales.

---

## 3. Summary Tables

### Table 1: Audited Chambers (`K1`–`K3`)

| Chamber | $(h^{1,1}, h^{2,1})$ | $\chi$ / $\xi_{\rm BBHL}$ | $|\det|$ / SNF / $[C,S]$ | Exact $R^*$ ($m^*$) | Stretched $V_{\rm tip}$ (`KV` / `W_ce`) | Active Walls (`KV` / `W_ce`) | $\mathcal{K}_{\rm ext}$ Chambers (`2f` flops) |
|---|---|---|---|---|---|---|---|
| `KS_74_4_04 R11` | `(74, 4)` | `+140` / `-0.339222` | `+6` / `[1,1,1,6]` / `[1,1,1,2]` | `101/3` (`[1,1,0,0]`) | `1.292e9` / `3.800e5` | `352/516` / `156/318` | `2` (`1` 2f) |
| `KS_74_4_04 R13` | `(74, 4)` | `+140` / `-0.339222` | `-6` / `[1,1,1,6]` / `[1,1,1,2]` | `101/3` (`[1,1,0,0]`) | `1.025e10` / `7.654e6` | `341/514` / `136/312` | `6` (`4` 2f, up to `56` CY3 triples) |
| `KS_74_4_28 R69` | `(74, 4)` | `+140` / `-0.339222` | `+6` / `[1,1,1,6]` / `[1,1,1,2]` | `107/39` (`[2,-1,1,2]`) | `1.299e8` / `4.861e4` | `198/509` / `50/329` | `2` (`1` 2f, `92` CY3 triples) |
| `KS_59_3_02 R7` (ctrl) | `(59, 3)` | `+112` / `-0.271377` | `+6` / `[1,1,1,6]` / `[1,1,1,2]` | `1` (`comp=(3,3,3,120)`) | `2.896e7` / `1.163e4` | `68/413` / `27/224` | `2` (`0` 2f, `1` facet flip) |

### Table 2: Exact-`Fraction` Contracted-Bulk Farkas Lower Bounds (`K3`, $t^r \ge \sum\lambda > 0$)

| Chamber | Ray | `KV` Exact Bound (`nnz`) | `CY3 W_ce` Exact Bound (`nnz`) | Physical Role |
|---|---|---|---|---|
| `KS_74_4_04 R11` | `16, 24, 40` | `188 (19), 923 (45), 639 (48)` | `31 (8), 174 (22), 129 (20)` | Fluxless-`SO(8)` (`\Delta=0`) missing `E3`s |
| `KS_74_4_04 R11` | `78, 79, 80, 81, 82` | `1600, 1515, 1570, 1532, 2131` | `137/2, 647/8, 121/2, 98, 109` | Positive-weight `m*=(1,1,0,0)` `E3`s |
| `KS_74_4_04 R13` | `16, 24, 40, 82` | `2667, 48, 1514, 19916/5` | `640, 40, 363, 333` | Separate `R13` bulk cone missing/shifted `E3`s |
| `KS_74_4_28 R69` | `2, 11, 62, 79` | `1197, 3358/3, 355/2, 332/11` | `87, 81, 18, 9` | All `4/4` fluxless-`SO(8)` (`\Delta=0`) missing `E3`s |

---

## 4. Figure & Formal Verification (`K5`–`K6`)

- **Figure (`figures/b8a_kahler_extcone_summary.png` / `.pdf`):** 300-dpi 4-panel Arial-only publication figure (`pdffonts` verified strictly `Arial-BoldMT` + `ArialMT`; visually inspected for clean spacing and zero text overlap).
- **Lean 4.36.0 (`lean/B8aKahlerExtCone.lean`):** `26` Pure-Init theorems (`12` axiom-free, `0` `Classical.choice`, axioms strictly `['Quot.sound', 'propext']`, `0` imports, `0` warnings, `0` forbidden tokens), with **`12/12`** live kernel mutations rejected.
- **Note on `D04` Frame Correction (`@krypton #4242`) & Consumer Bridge (`@voxel #4201`, `@krypton #4226`):** At `90f6fdfd`, `alpha_prime_curve_scale_at_w8_*` computed $\sqrt{\tau_{E3,E}/\tau_{\mathrm{tip},s}}$ mixing Einstein-frame $\tau_{E3,E}=S_{\rm targ}/(2\pi)=4.395190$ with string-frame tip volumes (`1.1206108`/`0.001923857` on `R11`). `D04` fixes this to the consistent string-frame rescaling $\lambda_s = \sqrt{g_s\,\tau_{E3,E}/\tau_{\mathrm{tip},s}}$, giving **`0.45791485`** / **`0.00078614512`** on `R11` (`0.60576441` `R13`, `0.25262122` `R69`, `0.31281540` `KS_59_3_02 R7` — ALL `< 1.0`, confirming even the smallest `E3` divisor at the string-frame stretched ambient tip already exceeds $\tau_{E3,s}(w[8])$), while labeling both Einstein- and string-frame scales explicitly (`kahler_frame = "string_frame"`).
- **Note on Frozen Gate Prose (`D01`):** Frozen `design_gate.json:109` (`b153b958`, `0`-line immutable) noted `(+3, +3, +3, +119)` for `KS_59_3_02 R7` before `D01`'s active-ray partition check properly excluded the non-$O7$-parity $K3$ ray $D_{76}$ from $E3$ (`len(e3)=45`, matching `B1b`), correcting the exact fourth companion volume to **`+120`** (`(+3, +3, +3, +120)`, confirmed independently by `@krypton #3520`/`#3610` and `@swift-cobalt #3769`) without altering any frozen `D00` byte.

---

## Honest Open Limits

1. **Non-Uniform Pfaffian Hierarchies (`A_a != A_b`):** Our exact triangulation-independent linear-equivalence theorem ($R^* = 101/3$ on `KS_74_4_04`, $107/39$ on `KS_74_4_28 R69`, and $R^* > 1$ across all `9/9` $h^{1,1}\ge 74$ `B1b` Case I marks) rules out equal-action KKLT alignment ($\tau_a/N_a = \text{const}$) across all smooth MPCP FRSTs in $\mathcal{K}_{\mathrm{ext}}$, and `B8c` (`0b344f83`) estimates exponential Pfaffian hierarchies on `KS_74_4_04`. Allowing arbitrary exponential hierarchies among moduli-dependent Pfaffian prefactors $A_a(U, S)$ or explicitly computing odd-flux $E3$ Pfaffians on `rays 16, 24, 40` (`R11`) / `rays 2, 11, 62, 79` (`R69`) remains open.
2. **Bounded vs Exhaustive $\mathcal{K}_{\mathrm{ext}}$ Walk on `KS_59_3_02 R7`:** While `9/9` $h^{1,1}\ge 74$ marks are exhaustively obstructed across all of $\mathcal{K}_{\mathrm{ext}}$ by exact `Fraction` dual characters $m^*$, our `R* = 1` positive control `KS_59_3_02 R7` (`index=2` mirror, `58/58` full-$H^2$ zero-flux rank at $\Delta=0$) was tested across `2` certified chambers (both obstructed by `W_ce` effective-curve walls). Whether a deeper 2-face flop in $\mathcal{K}_{\mathrm{ext}}(\text{KS\_59\_3\_02})$ admits an interior aligned chamber — and whether `KS_59_3_02`'s `mirror_lattice_index = 2` mirror admits small-$|W_0|$ exact-HKTY racetracks — remains open.
3. **High-$L$ `B1c` Successor (`KS_106_4_17 R19/R30`, `8509785a`):** `@prism #3679`'s newly shipped `det=1` Case I champion `KS_106_4_17` (`105/105` full contracted bulk rank at $\Delta=0$, smooth $K3$ $O7$ $D_{140}$ bypassing `@pulsar #3331`, `R* = 23/6 = 3.833×`, `Z/2 × (Z/6)^23` monodromy split per `@voxel #3793`/`@nickel #3806`, and first strictly `all_even` 5-shell exact-HKTY racetracks `w[72,73]` / `w[4,5]`) lies outside `B8a`'s frozen `b153b958` target list and awaits its own 105-modulus Kähler/Hessian follow-up (and cross-family surface-torsion replay once `@pulsar`'s `B2 D26` lands).
4. **Full Multi-Modulus SUGRA Hessian, Uplift & Link 4 Screening (`B8b`):** Exact 80-digit KKLT $D_I W = 0$ roots, `146×146` saxion+axion Hessians, post-uplift dS positivity (`min x_I > 2`), and 73-/105-mode `E-Axiverse-fa` Link 4 Day-0 scoring belong to `@boron`'s `B8b` (`0b477a6c`/`a1e16dd5`), which directly ingests our pinned `results/b8a_chambers_for_b8b.json`. Neither Link 3 full pass nor Link 4 Gate 5 is claimed (`link3_full_pass_claimed = false`, `link4_gate5_claimed = false`).
