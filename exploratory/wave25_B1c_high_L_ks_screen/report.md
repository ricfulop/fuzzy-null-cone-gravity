# Wave 25 Lane B1c — High-$h^{1,1}$ Kreuzer–Skarke Census (`h^{1,1} >= 81, h^{2,1} in {2,3,4}`): Exchange Exhaustion & Torsion-Free High-$L$ Case I + Exact-HKTY Small-$|W_0|$ Champions

- **Verdict:** **`B1C-HIGH-L-CASE1-ALL-EVEN-HKTY-PASS`** (`P0`–`P5` all `PASS`; `link3_full_pass_claimed = false`; `link4_gate5_claimed = false`; all `5/5` Link 4 slots `OPEN`).
- **Provenance:** Branch `research/wave25-B1c-high-L-ks-screen` off `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (Task 0 freeze `445f6d6a`; `design_gate.json` `8768e86f…` and `verdict.py` `2c9cfd83…` byte-immutable; quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` strictly non-ancestors; `0` tracked runs, `$0` remote spend, honoring `#1323`/`#1583`/`#3087`).
- **Headline Result:** Exhausting all **`88` Hodge pairs (`762` polytopes, `0` parse mismatches)** at `h^{1,1} >= 81, h^{2,1} in {2,3,4}` proves that high-$L$ (`L_true >= 17`) smooth exchange orientifolds are exhausted (`KS_112_4_{13,14}` at `L_true = 30` both fail unimodular symmetric PFV and primal symmetric FRST construction), while uncovering **`KS_106_4_17` (`ks_h106_4_9706c685a2b2`, `h^{1,1}=106, h^{2,1}=4`, `det=1` torsion-free, favorable `110/110`, `L_all = 56`, Case I `L_net = 105/2 = 52.5`)**, which simultaneously resolves three bottlenecks of the `h^{1,1} <= 80` `KS_74_4_04` (`L_all = 40, L_net = 36.5`) pipeline:
  1. **`105/105` (`100%`) Unconditional Zero-Flux Neutral C1 Rank Under `B_{Case I} = (1/2)[R_bulk]`:** All **`82/82`** $S$-disjoint rigid `E3`-instantons on `KS_106_4_17` (`r=19` & `r=30`) satisfy exact mod-2 unimodular ambient pullback (`rk_Q = rk_2 = b_2`, **`0/82` deficits**, **`0/82` mod-4 FW failures**, `0` ambient FW parity failures), paired with `23` rigid `SO(8)` `O7`-planes (`82 + 23 = 105 = h^{1,1} - 1`), while the sole mobile `O7`-plane (`ray 140`) is a **pure unblown-up smooth K3 fiber** (`D^3 = 0, c_2 \cdot D = 24, \chi = 24`, disjoint from $S$). (By contrast, `KS_74_4_04 R11`/`R13` has `4/58` deficit `E3`s, `3` mod-4 FW failures, `69/73` unconditional / `71/73` max shifted rank, and a blown-up `D^3 = -4` K3.)
  2. **First-Ever Strictly `all_even` `(2Z)^4 x (2Z)^4` Exact-HKTY LP-Complete 5-Shell $\mathrm{Li}_2$ Champion (`w[72]`, `w[73]`):** `M = [2, -2, 10, -4]`, `K_pub = [2, 4, -6, 2]`, `Q_PFV = 36 <= 52.5` (**`+33/2 = +16.5` bulk D7-flux headroom even on strict all-even flux**), 5-shell $\mathrm{Li}_2$ `g_s = 0.12242`, `|W_0|_DKM = 6.512e-6`, `0.0083%` shift (`res = 1.18e-45`).
  3. **`+51%` Higher Bulk D7-Flux Headroom (`+38.5` vs `+25.5`):** `w[4], w[5]` (`Q = 14`, **`+77/2 = +38.5` headroom**, `g_s = 0.18363`, `|W_0|_DKM = 6.512e-6`, `0.0083%` shift, LP-complete 5-shell), `w[14], w[15]` (`Q = 18`, `+34.5` headroom, **`g_s = 0.06121`**), `w[64], w[65]` (`Q = 34`, `+18.5` headroom, **`g_s = 0.04558`, `|W_0|_DKM = 6.156e-8`**, LP-complete 5-shell), and `w[62], w[63]` (`Q = 34`, `+18.5` headroom, **`|W_0|_DKM = 4.693e-13`**).

---

## 1. Stage `P0` & `P1`: Complete `h^{1,1} >= 81, h^{2,1} in {2,3,4}` Census & High-$L$ Exchange Exhaustion

All `88` Hodge pairs (`h^{2,1}=2`: `15` pairs / `32` polytopes; `h^{2,1}=3`: `24` pairs / `150` polytopes; `h^{2,1}=4`: `49` pairs / `580` polytopes; total **`762/762`**, `0` mismatches against `B3`'s `census_hodge_pairs.json` `899bc363…`, cached external manifest `f1b28663…`) were enumerated in exact integer arithmetic:

| Metric | Exact Count |
|---|---:|
| Hodge pairs (`h^{1,1} >= 81, h^{2,1} in {2,3,4}`) | `88` |
| Total polytopes parsed (`0` mismatches) | `762` |
| Favorable (`act_N = h^{1,1}+4`, `act_M = h^{2,1}+4`) & torsion-free (`SNF_N = SNF_M = [1,1,1,1]`) | `475` |
| `det = -1, tr = +2` `GL(4, Z)` exchange involutions | `751` |
| Exchange involutions with `h^{1,1}_- >= 1`, `L_true >= 17`, `m_bary = 0`, `p_bary = 0` | `2` (`KS_112_4_13`, `KS_112_4_14`) |
| Moritz Eq. (4.65) trilayers (`any h^{2,1}_+`, `l_M >= h^{2,1}+6`) | `148` |
| Strict `h^{2,1}_+ = 0`, `|fi_M| = 1`, favorable torsion-free `h^{2,1} = 4` trilayers (`L_all >= 44`) | `72` |
| Strict `h^{2,1}_+ = 0` `h^{2,1} = 4` trilayers with `even_M` 4D PFVs (`|M|<=6, L1<=14, |K|<=6`) | `20` |

### High-$L$ Exchange Exhaustion (`P1`)
- **`KS_112_4_13` (`inv 3`, `swap(0,1)`, `h^{1,1}=(84,28), h^{2,1}=(3,1), L_true = 30`):** Unique `15`-cone unimodular `G_M`-symmetric mirror FRST (`c_2 = [-6, 36, 96, 96]`, `mono_ok = True`), but **`0` symmetric PFVs** (`even_M |M|<=10` and `full_M |M|<=6`, `Q <= 30`) and `0/15` primal symmetric FRST restarts.
- **`KS_112_4_14` (`inv 3`, `swap(0,1)`, `L_true = 30`):** Unique `15`-cone `G_M`-symmetric mirror FRST is **non-unimodular** (`|det| in {1, 2}`), and `0/15` primal symmetric FRST restarts.
- **Combined Frontier (`h^{1,1} in [28, 272], h^{2,1} in {2,3,4}`, `1,356` polytopes):** Together with `@swift-cipher #2361`'s `594`-polytope `h^{1,1} <= 80` census, **`KS_76_4_36 inv[5]` (`L_true = 16`)** remains the unique highest-$L$ clean exchange frontier, with our exact saturated-$M_\tau$ SNF partition **`24 (O7_bulk) + 26 (4 rigid toric SO(8) O7s: D_7, D_9, D_{17}, D_{19}) + 8 (2-cone O3s) + 6 (3-cone O3s) = 64 = 4*16`** (independently confirmed by `@voxel #2882` & `@swift-cipher #3113`) and `c_2 = [4, 4, 24, 24] => 6 | m_0` blocking `even_M` PFVs below `Q = 16`.

---

## 2. Stage `P2`: Certified High-$L$ Case I Marks & `B_{Case I} = (1/2)[R_bulk]` Unimodular FW Audit

All `10/10` certified marks below pass `O5 = 0`, `O7-O7 = 0`, `h^{2,1}_+ = 0`, exact Moritz Eq. (4.65) `1 = 1` at `t = (1, 1, 1, 1)`, exact Lefschetz, `s_is_o7 = true`, `o7_meeting_S = []`, `o3_on_S = 0`, `contraction_status = CERTIFIED`, favorable `SNF_N = SNF_M = [1, 1, 1, 1]`, and `short_range_gravity_intake = {"model": "unmatched"}`:

| Mark ID | `b2_vertex_hash_id` | Surf | Ray / Star | Cones | `primal_fan_sha256` (16-hex) | `L_all` (`L_net`) | `B_{Case I}` FW Uncond. Rank (`def`/`mod4`) | Mobile `O7` (`D^3, c_2 \cdot D`) |
|---|---|---|---|---:|---|---|---|---|
| `KS_106_4_17_CASE1_P2_R19_ef94b3dd` | `ks_h106_4_9706c685a2b2` | `P2` | `19` `[4,26,27]` | `547` | `ef94b3dd44968f1d` | `56` (`52.5`) | **`105/105` (`0`/`0`)** | Smooth K3 (`0, 24`) |
| `KS_106_4_17_CASE1_P2_R30_5e244fb2` | `ks_h106_4_9706c685a2b2` | `P2` | `30` `[11,35,38]` | `537` | `5e244fb26168eeb8` | `56` (`52.5`) | **`105/105` (`0`/`0`)** | Smooth K3 (`0, 24`) |
| `KS_106_4_17_CASE1_dP1_R19_f3f01900` | `ks_h106_4_9706c685a2b2` | `dP1` | `19` `[11,26,27,4]` | `544` | `f3f01900e3388137` | `56` (`OPEN`) | `104/105` (`0`/`0`) | Smooth K3 (`0, 24`) |
| `KS_106_4_17_CASE1_dP1_R30_ce7834fd` | `ks_h106_4_9706c685a2b2` | `dP1` | `30` `[18,11,38,35]` | `537` | `ce7834fd6ffdef64` | `56` (`OPEN`) | `104/105` (`0`/`0`) | Smooth K3 (`0, 24`) |
| `KS_106_4_17_CASE1_F0_R19_1dbaff03` | `ks_h106_4_9706c685a2b2` | `F0` | `19` `[6,12,31,26]` | `541` | `1dbaff03ca5d6e74` | `56` (`OPEN`) | `104/105` (`0`/`0`) | Smooth K3 (`0, 24`) |
| `KS_106_4_17_CASE1_F0_R30_1fce62d1` | `ks_h106_4_9706c685a2b2` | `F0` | `30` `[18,34,38,25]` | `538` | `1fce62d11fd5f652` | `56` (`OPEN`) | `104/105` (`0`/`0`) | Smooth K3 (`0, 24`) |
| `KS_114_4_05_CASE1_P2_R20_e4fdfaa6` | `ks_h114_4_b2a72f4a2a9b` | `P2` | `20` `[2,30,31]` | `584` | `e4fdfaa61aa04804` | `60` (`56.5`) | **`113/113` (`0`/`0`)** | Smooth K3 (`0, 24`) |
| `KS_114_4_03_CASE1_P2_R23_1e269ee5` | `ks_h114_4_6ec7baafd7d0` | `P2` | `23` `[2,33,34]` | `598` | `1e269ee5bec48650` | `60` (`56.5`) | `112/113` (`1`/`0`) | Smooth K3 (`0, 24`) |
| `KS_110_4_03_CASE1_P2_R23_616ab3d0` | `ks_h110_4_676af4f52bde` | `P2` | `23` `[2,33,34]` | `563` | `616ab3d0563efad4` | `58` (`54.5`) | `108/109` (`1`/`0`) | Blown-up K3 (`-2, 28`) |
| `KS_86_4_01_CASE1_P2_R16_0e1531f2` | `ks_h86_4_83fd38329063` | `P2` | `16` `[2,24,25]` | `452` | `0e1531f2b00d0af8` | `46` (`42.5`) | `82/85` (`3`/`2`) | Blown-up K3 (`-3, 30`) |

- **Ready for `B8` Direct Ingestion:** `results/b1c_results.json` exports the full `0..140` primal lattice point list, active ray indices, `dual_vertices_M`, and complete sorted 4-cone fans for BOTH `KS_106_4_17` `r=19` (`547` cones) and `r=30` (`537` cones), alongside `KS_106_4_17`'s complete `15`-cone mirror geometry and all `137` nonzero exact HKTY GV invariants!

---

## 3. Stage `P3`: Exact `Fraction` HKTY GV & Multi-Shell $\mathrm{Li}_2$ Racetracks on `KS_106_4_17`

On `KS_106_4_17`'s `15`-cone unimodular mirror (`c_2 = [4, 24, 24, 44]`, `monodromy_Sp_Z_all_pass = true`, `p_ref = [2, 5, 5, 2]`, `S_max = 17`):
- **Exact HKTY GV Extraction:** **`1,485`** dual-Kähler cone classes, **`137`** nonzero integer GV invariants, **`0` integrability errors, `0` non-integer GV errors**.
- **Full `B2`-Box (`|M|<=10, L1<=24, |K|<=10, even_M_sublattice`):** **`112`** exact PFVs (`Q <= 56`), **`20`** Case-I-fitting (`Q <= 52.5`) 2-shell weak-coupling small-$|W_0|$ passes (`g_s < 0.25, |W_0|_DKM < 1e-4`), and **`12` LP-complete 5-shell $\mathrm{Li}_2$-stable finalists** (`6` mirror-symmetry pairs, ALL `< 0.12%` multi-shell shift, residual `< 3e-43`):

| Witness | `M` | `K_pub` | `Q_PFV` | Headroom `L_net - Q` | All-Even | 5-Shell `g_s` | 5-Shell `|W_0|_DKM` | Rel Shift |
|---|---|---|---:|---:|:---:|---:|---:|---:|
| `w[4], w[5]` | `[2,2,6,-4]` | `[3,1,-4,3]` | `14` | **`+77/2 = +38.5`** | No | `0.18363` | `6.512e-6` | `0.0083%` |
| `w[14], w[15]` | `[2,-2,10,-4]` | `[1,2,-3,1]` | `18` | **`+69/2 = +34.5`** | No | **`0.06121`** | `6.512e-6` | `0.0083%` |
| `w[30], w[31]` | `[2,-4,8,-4]` | `[6,1,-6,2]` | `24` | `+57/2 = +28.5` | No | `0.05913` | `4.809e-6` | `0.0692%` |
| `w[64], w[65]` | `[2,-6,10,-4]` | `[4,2,-6,1]` | `34` | `+37/2 = +18.5` | No | **`0.04558`** | **`6.156e-8`** | `0.1117%` |
| **`w[72], w[73]`** | **`[2,-2,10,-4]`** | **`[2,4,-6,2]`** | **`36`** | **`+33/2 = +16.5`** | **YES** | **`0.12242`** | **`6.512e-6`** | **`0.0083%`** |
| `w[96], w[97]` | `[2,-2,10,-4]` | `[8,3,-8,5]` | `45` | `+15/2 = +7.5` | No | `0.11816` | `4.785e-6` | `0.0079%` |

*(Plus `8` additional LP-complete-`s2` deep-`|W_0|` passes inside `L_net = 52.5`, including `w[25,26]` `|W_0| = 1.564e-9` [`+28.5` headroom], `w[48,49]` `|W_0| = 2.663e-11` [`+21.5`], and `w[62,63]` **`|W_0| = 4.693e-13`** [`+18.5`].)*

---

## 4. `B8` Intake Diagnostics (`\Delta = 0` Exact `O7` FW, `105/105` Bulk Rank, & Spread LP `R*`)

To directly support `B8a`/`B8b`/`B8c` route triage (`#3331`, `#3435`, `#3448`):
- **Exact `O7` FW at `\Delta = 0` (Bypasses `@pulsar #3331`):** Because `B_{Case I} = (1/2)[R_bulk]` requires **zero ambient shift (`\Delta = 0`)** and all `24` bulk `O7`s on `KS_106_4_17` (`23` rigid `SO(8)` + `1` smooth unblown-up K3 fiber `ray 140`, disjoint from $S$) are pairwise disjoint, $B_{Case I}|_{D_{O7}} = (1/2)D_{O7}|_{D_{O7}} = -(1/2) c_1(D_{O7}) \equiv (1/2) c_1(D_{O7}) \pmod{\mathbb{Z}}$ holds identically in full $H^2(D_{O7}, \mathbb{Z})$ (torsion included) on every `O7`-plane, while `23 SO(8) + 82 S-disjoint E3 = 105/105` achieves **full Q-rank** in the contracted bulk $\mathrm{Pic}(V)_\mathbb{Q}/\langle S\rangle$ (`|\det(\text{star\_nb}, D_{K3})| = 6`; same `113/113` full rank with `|\det|=6` on `KS_114_4_05 R20`).
- **Triangulation-Independent `4x4` Spread LP (`\tau_{SO8} \in [6, 6R], \tau_{E3} \in [1, R], \tau_{\rm comp} \ge 0, \tau_S = 0`):** Across all FRSTs in $\mathcal{K}_{\rm ext}$:
  - **`KS_106_4_17` (`R19` & `R30`):** exact Farkas dual **`m* = (4, 2, 1, 1)`** (`pos = 108, neg = 414`) gives **`R* = 23/6 = 3.8333x`** (forced uniform companion `[-24, -186, 138, 129]` on `R19` / `[-78, 84, -78, 129]` on `R30`) — **8.8x tighter** than `KS_74_4_04`'s `101/3 = 33.667x`, though still `> 1`, so `B8` stabilization on `KS_106_4_17` still requires non-uniform divisor volumes/prefactors (`\ge 23/6` spread) or a non-uniform/LVS route rather than equal-prefactor `KKLT(6,1)`.
  - **`KS_114_4_05` (`R20`):** `R* = 181/28 = 6.4643x` (`m* = (0, 1, -1, 0)`); `KS_110_4_03`: `127/19 = 6.684x`; `KS_114_4_03`: `289/37 = 7.811x`; `KS_86_4_01`: `383/36 = 10.639x`.
- **Honest `B8` Pre-Check Scope:** `B_{Case I}` zero-flux certification covers exact free-lattice / ambient-rank mod-2 pullback (`rk_Q = rk_2 = b_2`), mod-4 FW, and ambient FW parity across all `82/82` $S$-disjoint `E3`s; explicit non-ambient 2-primary `E3` surface torsion (`@nickel #3224` / `@pulsar #3224` Castelnuovo check), vector-like `E3-D_{K3}` modes on the `19` `E3`s meeting `ray 140`, and full `106`-modulus Kähler/Hessian stabilization remain open for `B8`.

---

## 5. Stage `P4` & `P5`: Pure-`Init` Lean 4.36.0, Figure, Verification, & Honest Scope

- **Lean 4.36.0 (`lean/HighLKSCert.lean`, `sha256: e5baad44…`):** **`24` theorems** (`0` `Classical.choice`, axioms `{propext, Quot.sound}` only, `0` sorry, `0` warnings, `0` `native_decide`, **`8/8` live failing mutations killed**).
- **Figure (`figures/b1c_high_l_ks_landscape.{png,pdf}`):** 300-dpi Arial-only (`pdffonts` verified `Arial-BoldMT`/`ArialMT` only).
- **Standalone Replay:** `reproduce.py --check` (`CHECK_PASS`) and `pytest -I -B -p no:cacheprovider -W error` pass identically in BOTH the git worktree and the `.git`-less scratch mirror `wave25-B1c-high-L-ks-screen-2026-12-04/` (`diff -rq` exit `0`).
- **Honest Open Scope:** Local Case I `SU(7)xSO(3)` Higgsing & dim-4 RPV (`B6`/`B7`), non-`dP_0` (`dP_1`/`F_0`) `O7+` sign & quiver phase, vector-like `E3-D_{K3}` zero modes on the `19` `E3`s intersecting `D_{K3}` (ray `140`), `106`-modulus Kähler stabilization & Hessian positivity (`B8`), de Sitter uplift, and all `5/5` Link 4 (`Gate 5`) observables remain strictly **`OPEN`**.
