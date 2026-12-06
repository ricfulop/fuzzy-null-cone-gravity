# Wave 25 Lane B1b Final Report: Torsion-Free (`det = 1`) Moritz Trilayer & Hirzebruch $\mathbb{F}_0$ X-Side Certification

- **Track / Lane:** `wave25_B1b_moritz_trilayer_screen` / Lane B1b (Core Link 3, Route b)
- **Overall Computed Verdict (`verdict.py`):** **`B1B-TORSION-FREE-PASS`** (`b2_handoff_ready = true`, all 5 frozen gates `G0`–`G4` `PASS`)
- **Provenance:** Branch `research/wave25-B1b-moritz-trilayer-screen`, anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (quarantined commit `c3c4dca` verified non-ancestor, exit 1; zero quarantined code imported or executed).
  - Frozen Task-0 gate commit (untouched since freeze): `65098cf` (`design_gate.json` sha256 `74b295ea145d5f65e089501a8fb9ca5583502654d0b41e60bdb3f917c40cbc52`).
  - Execution: 1-thread local run (`OMP/OPENBLAS/MKL=1`, `303.4 s` wall, `0` tracked compute slots consumed, `$0.00` remote spend, `#668` real CPU-idle/memory-free headroom verified at every stage).
- **Cross-Lane Severity Summary:** `0 CRITICAL / 0 MAJOR / 0 MINOR / 6 VERIFIED_PASS / 4 OPEN` (directly closes B1 Open Limits `#2`, `#4`, `#5` and B2 `#846` Open Limit `#1` on $\mathbb{Z}_2$ mirror torsion; PFVs on the 5 new torsion-free geometries, full O3-avoidance, Kähler stabilization, chirality, and Link 4 remain strictly `OPEN`).

---

## Executive Summary

Lane B1b directly closes the primary structural open limit of the joint `B1 v2 (f8052ee9) -> B2 (28e8a10)` breakthrough (`KS_59_3_02` and `KS_75_3_08`, both of which have `mirror_lattice_index = 2` / $\pi_1(\tilde{X}) = \mathbb{Z}_2$ torsion) by screening the Kreuzer-Skarke favorable window omitted past B1's frozen `80/h21` Stage-1 cutoff (`h21=4, h11 in [58, 80]` and `h21=3, h11 in [59, 80]`, `516` CGI entries header-filtered for $l(\Delta) \ge h^{2,1} + 6$) and adding **Hirzebruch $\mathbb{F}_0 = \mathbb{P}^1 \times \mathbb{P}^1$** point-contractions alongside $\mathbb{P}^2$ and $dP_1$.

1. **Five Completely Torsion-Free (`snf_M = snf_N = [1, 1, 1, 1]`, `det = 1`, $\pi_1(X) = \pi_1(\tilde{X}) = 1$, $\operatorname{Br}(X) = 0$) `CERTIFIED_H3_MINUS` Moritz Trilayer Champions (`5/9` torsion-free candidates PASS all 5 gates):**
   - **Four at `(h11 = 74, h21 = 4)`, exact `L_true = 40`:**
     - **`KS_74_4_28` (`ks_h74_4_544729bdc0e5`):** passes **all 3** del Pezzo families (`P2`, `F0`, `dP1`), `12` trilayer axes, symmetric mirror `c2_tilde = [12, 12, 12, 12]`, `mori = 12`, `det = 1`; `P2` (`ray 13`, `t=[1,1,1,1]`, `chiO7=125, O3=35`, `58 E3 + 15 SO(8)`, `73/73` condensers) + **O7-disjoint `F0`** (`ray 26`, `chiO7=123, O3=37`, `o7_S=[]`, `o3_S=4`, `56 E3 + 16 SO(8)`).
     - **`KS_74_4_05` (`ks_h74_4_20eafb283ad8`):** passes `P2` + **O7-disjoint `F0`**, `6` trilayer axes, mirror `c2_tilde = [12, 10, 36, 94]`, `mori = 14`, `det = 1`; `P2` (`ray 11`, `chiO7=132, O3=28`, `58 E3 + 15 SO(8)`) + **O7-disjoint `F0`** (`ray 11`, `chiO7=127, O3=33`, `o7_S=[]`).
     - **`KS_74_4_29` (`ks_h74_4_b2c0992ae482`):** passes `P2` + **O7-disjoint `F0`**, `8` trilayer axes, mirror `c2_tilde = [10, 10, 26, 96]`, `mori = 16`, `det = 1`; `P2` (`ray 11`, `chiO7=136, O3=24`, `58 E3 + 15 SO(8)`) + **O7-disjoint `F0`** (`ray 11`, `chiO7=130, O3=30`, `o7_S=[]`).
     - **`KS_74_4_04` (`ks_h74_4_ab37185cc002`):** passes **O7-disjoint `F0`** (`ray 6`, `chiO7=130, O3=30`, `o7_S=[]`, `o3_S=4`, `56 E3 + 16 SO(8)`), `5` trilayer axes, mirror `c2_tilde = [14, 14, 46, 90]`, `mori = 12`, `det = 1`.
   - **One at `(h11 = 58, h21 = 4)`, exact `L_true = 32`:**
     - **`B1B_SEED_58_4` (`ks_h58_4_d1056aa39c59`):** passes **all 3** del Pezzo families (`P2`, `F0`, `dP1`), `13` trilayer axes, mirror `c2_tilde = [12, 14, 14, 14]`, `mori = 12`, `det = 1`; `P2` (`ray 4`, `t=[1,1,1,0]`, `chiO7=112, O3=16`, `46 E3 + 11 SO(8)`), `dP1` (`ray 4`, `chiO7=114, O3=14`), + **O7-disjoint `F0`** (`ray 6`, `chiO7=108, O3=20`, `o7_S=[]`, `o3_S=4`, `44 E3 + 12 SO(8)`).

2. **First Live Certified Hirzebruch $\mathbb{F}_0 = \mathbb{P}^1 \times \mathbb{P}^1$ Contractions & O7-Disjoint Phenomenon:**
   - **6/9** torsion-free trilayers pass `G2` on Hirzebruch $\mathbb{F}_0$ ($S^3=8, c_2\cdot S=-4, r=2$, inertia `(1, 1)`, $d_{\text{rig}} = h^{1,1}-2$, closing `@torus` B3 Open Limit `#7` in live KS geometry).
   - **5/5 (`100%`)** of the `G3` `CERTIFIED_H3_MINUS` survivors achieve **`o7_hits_S = False` (`o7_S = []`, zero O7 divisors touching $S = \mathbb{F}_0$)**! Because $\mathbb{F}_0$ has an even parallelogram star ($a+c=2s, b+d=2s$), its 4 toric boundary divisors can completely avoid the O7 parity class $t$, leaving only `4` isolated O3 fixed points on $\mathbb{F}_0$ (`MUKAI_FI_PASS_F0`: $r=2, \operatorname{Tr}=0$, max unitary pairs $= 2$).

3. **Pure-`Init` Lean 4.36.0 Certification (`TrilayerCert.lean`, `20` theorems, `0` warnings/gaps, `6/6` live mutations killed):**
   - Formalizes Hirzebruch $\mathbb{F}_0$ Mukai-FI admissibility and even intersection-form separation from $dP_1$, universal $dP_n$ Mukai-FI ($n \le 1$ iff admissible), Moritz Eq. (4.65) cancellation forcing $h^{2,1}_+ = 0$, index-2 even-4th-coordinate `t4` degeneracy vs torsion-breaking odd vertex `(1,1,1,1)` on `ks_h58_4_d1056aa39c59`, and 5-class verdict soundness.

---

## Gate-by-Gate Audit Matrix

| Gate | Grade | Evidence Type | Measured Result | Status |
| :--- | :---: | :--- | :--- | :---: |
| `G0_lean_trilayer_f0` | `PASS` | Certified (Lean 4.36.0 kernel) | `20` theorems, `0` warnings/gaps, `6/6` live mutations killed, permitted axioms only | `VERIFIED_PASS` |
| `G1_controls` | `PASS` | Certified (exact `Fraction` toric) | `4/4` PASS (`orome_AdS`, `aule_AdS`, `KS_75_3_08` `idx_M=2`, `KS_59_3_02` `idx_M=2`) | `VERIFIED_PASS` |
| `G2_torsion_free_contraction` | `PASS` | Certified (exact FRST + nef LP) | `516` CGI scanned, `53` $l(\Delta)\ge h^{2,1}+6$, `11` fav trilayers, `9` torsion-free (`det=1`), **`9/9` G2 PASS (`6/9` F0 PASS)** | `VERIFIED_PASS` |
| `G3_torsion_free_h21_zero_fi` | `PASS` | Certified (exact $\mathbb{F}_2^4$ + Lefschetz + Eq. 4.65) | **`5/9` `CERTIFIED_H3_MINUS` ($h^{2,1}_+=0$, Eq. 4.65 `1==1`), `5/5` O7-disjoint `F0` (`o7_S=[]`)** | `VERIFIED_PASS` |
| `G4_b2_dual_id_handoff` | `PASS` | Certified (unimodular `det=1` mirror + dual ID) | `5/5` exported to `b1b_to_b2_handoff.json` (18 B2 fields + dual IDs + fan digest/parity/ray + `unmatched` gravity) | `VERIFIED_PASS` |
| Downstream PFV / Moduli / Link 4 | `OPEN` | Out of B1b scope | PFV enumeration on the 5 new `det=1` champions (`B2`), Kähler stabilization, chirality, and Link 4 stay `OPEN` | `OPEN` |

---

## Complete Table of the 5 Torsion-Free (`det = 1`) `CERTIFIED_H3_MINUS` Champions (`b1b_to_b2_handoff.json`)

| B1b `polytope_id` | Canonical `b2_vertex_hash_id` | $(h^{1,1}, h^{2,1})$ | `snf_M` / `det` | `L_true` | Certified G3 Families | Primary Mark (`S`, `ray`, `t`, `chiO7+O3`, `E3/SO8`, `fan`) | O7-Disjoint `F0` Mark (`ray`, `chiO7+O3`, `o7_S`, `o3_S`, `fan`) | Mirror `c2_tilde` (`mori`) |
| :--- | :--- | :---: | :---: | :---: | :--- | :--- | :--- | :--- |
| **`KS_74_4_28`** | **`ks_h74_4_544729bdc0e5`** | `(74, 4)` | `[1,1,1,1]` / `1` | **`40`** | `P2, F0, dP1` | `P2` `r13` `[1,1,1,1]` `125+35=160` `58/15` `21769f17` | `r26` `123+37=160` `[]` `4` `3348bb83` | `[12,12,12,12]` (`12`) |
| **`KS_74_4_05`** | **`ks_h74_4_20eafb283ad8`** | `(74, 4)` | `[1,1,1,1]` / `1` | **`40`** | `P2, F0` | `P2` `r11` `[1,1,1,1]` `132+28=160` `58/15` `4b788b63` | `r11` `127+33=160` `[]` `4` `631e6e81` | `[12,10,36,94]` (`14`) |
| **`KS_74_4_29`** | **`ks_h74_4_b2c0992ae482`** | `(74, 4)` | `[1,1,1,1]` / `1` | **`40`** | `P2, F0` | `P2` `r11` `[1,1,1,1]` `136+24=160` `58/15` `591147d6` | `r11` `130+30=160` `[]` `4` `7fd06a99` | `[10,10,26,96]` (`16`) |
| **`KS_74_4_04`** | **`ks_h74_4_ab37185cc002`** | `(74, 4)` | `[1,1,1,1]` / `1` | **`40`** | `F0` | `F0` `r6` `[1,1,1,1]` `130+30=160` `56/16` `07d88ed1` | `r6` `130+30=160` `[]` `4` `07d88ed1` | `[14,14,46,90]` (`12`) |
| **`B1B_SEED_58_4`** | **`ks_h58_4_d1056aa39c59`** | `(58, 4)` | `[1,1,1,1]` / `1` | **`32`** | `P2, F0, dP1` | `P2` `r4` `[1,1,1,0]` `112+16=128` `46/11` `17007c52` | `r6` `108+20=128` `[]` `4` `5356200e` | `[12,14,14,14]` (`12`) |

*(Note on the 4 remaining torsion-free trilayers: `KS_80_4_09`, `KS_80_4_18`, `KS_78_4_14`, and `KS_72_4_28` all passed `G2`, but had `0` smooth O5-free O7-disjoint $h^{2,1}_+ = 0$ single-parity sign-flip orientifolds.)*

---

## Addendum: Exact `SL(4, Z)` Bridge to B2 Champion `ks_h74_4_83725afcb6a8` (`sl4z_bridge_ks74_4_04.json`)

- **Exact Unimodular Isomorphism (`det U = +1`):** `KS_74_4_04` (`ks_h74_4_ab37185cc002`, `pts_N = 100`) is `SL(4, Z)`-isomorphic to `@pulsar`'s `#1101` torsion-free 68-PFV champion `ks_h74_4_83725afcb6a8` (`Q = 7`, net `SU(7)xSO(3)` margin `+121/4 = +30.25`; 5 all-even PFVs down to `Q = 14`, net `+93/4 = +23.25`; `4/4 Sp(10,Z)` PASS) via `v_04 = v_pred @ U` with `U = [[1,0,0,0],[0,1,0,0],[-1,-1,2,-1],[0,0,-1,1]]`.
- **Certified `P2` (`dP0`) Mark on `KS_74_4_04` (closing `@pulsar` `#971` `F0` mod-2 chirality obstruction & `@calcite` `#1116` tuple deduplication):** Under $U^{-1}$, `ray 6` of `ks_h74_4_83725afcb6a8` maps to `ray 7` (`star_verts = [2, 8, 13]`) on `KS_74_4_04`, which certifies `P2` (`S^3=9, c2.S=-6, r=1, d_rig=73/73`, `contraction=CERTIFIED`, `fan=0fd05cb29771`), smooth `t=[1,1,1,1]`, `17 O7` ($\sum\chi=139$) + `21 O3` = `160 = 4*40` (`h21+=0`, `eq465=True`, `58 E3 + 15 SO(8)`, `MUKAI_FI_PASS_DP0`). Thus **all `5/5` torsion-free `B1b` champions** carry BOTH a certified `P2` (`dP0`) mark (`SU(7)xSO(3)` 3-family compatible) AND a distinct certified O7-disjoint `F0` mark (`o7_S = []`, `10/10` distinct geometry tuples total).
- **Strict Distinctness of the Other 3 `(74, 4)` Champions:** `KS_74_4_05` (`pts_N = 98`), `KS_74_4_28` (`pts_N = 97`, `c2=[12,12,12,12]`), and `KS_74_4_29` (`pts_N = 97`) are strictly non-isomorphic to `KS_74_4_04` (`pts_N = 100`), providing 3 additional distinct torsion-free `L = 40` `P2` geometries for Lane B2 PFV screening.
- **Note on `@voxel` `#1045` O3-punctured `F0` scope:** On all `5` O7-disjoint `F0` marks (`o7_S = []`, `o3_S = 4`), local O7+ charge completion is out of scope; compact D7 cancellation and O3-compatible local quiver D3 margins remain `OPEN` (and `F0` pure-quiver bifundamental chirality is universally even per B2 Lean Thm 21).

---

## Addendum 2 (`D10`): Certified Case I (`s_is_o7 = True`, Isolated Compact O7 on $\mathbb{P}^2$) Marks Across `6/7` `B1b` + `B1` Trilayer Champions (`case1_p2_marks.json`)

- **Why All Prior `B1`/`B1b` $\mathbb{P}^2$ Exports Were Case II (confirming `@pyrite` `#1136`):** Both `orientifold_b1.py` and `orientifold_b1b.py` hardcoded `and (not s_is_o7)`, which selected only `s_is_o7 = False`, `o7_meeting_S = [1 ray]`, `o3_on_S = 1`. Our exact 10-monomial check on $Z_{ijk} = z_i z_j z_k x_S$ confirms that all prior `P2` exports (`KS_74_4_04` `ray 7`, `KS_75_3_08` `ray 8`, `KS_59_3_02` `ray 5`) induce `(z_1, z_2, z_3) -> (+, +, -)` (**Case II**: noncompact bulk O7 intersecting $\mathbb{C}^3/\mathbb{Z}_3$, `arXiv:1210.7799v2` App. A.2.2 Eq. A.26).
- **Exact Case I Physics & Local Monomial Proof (`arXiv:1210.7799v2` App. A.2.2, `arXiv:1304.2771` p. 4, `arXiv:1612.00853v1` Eq. 6.4, `arXiv:1706.06128v3` §2.1 & §3.1–3.3):** When `s_is_o7 = True` (`x_S -> -x_S`, `o7_meeting_S = []`, `o3_on_S = 0`), $S = \mathbb{P}^2$ is a **compact O7-plane** in the resolved CY (`1706.06128v3` Eq. 3.10 $\sigma: Z \to -Z$). Upon contraction, $(z_1, z_2, z_3, -x_S) \sim (-z_1, -z_2, -z_3, +x_S)$ induces the exact isolated **Case I** involution **`(z_1, z_2, z_3) -> (-z_1, -z_2, -z_3)`** (`det = -1`, verified across all 10/10 degree-3 monomials $Z_{ijk}$; `even_M = [(0,0,0,0)]` so `tight_S_odd = 2/2`, keeping $P_{\text{odd}}|_{x_S=0}$ 100% generic/smooth). Fractional D3-branes of `SO(N-4) x SU(N)` carry D7-charges $(+1, -2, +1)$ on $S$, so $2N(+1)+(N-4)(-2) = +8[S]$ cancels $-8[S]$ of compact $O7_S^-$ identically with zero flavor D7s, sourcing total quotient charge $Q_{D3}^{\text{quot}} = \frac{N}{2} - \frac{3}{4}$ (`+11/4` for `SU(7) x SO(3)`, matching S-dual `USp(8) x SU(4)` at $\tilde N=4$). Removing $O7_S + 8\,D7_S$ ($\chi(\mathbb{P}^2)/4 = 3/4$) from `L_all_SO8` yields:
  $$L_{\text{bulk}} = L_{\text{all-SO(8)}} - \frac{3}{4}, \qquad L_{\text{net, Case I}}(N) = L_{\text{bulk}} - \left(\frac{N}{2} - \frac{3}{4}\right) = L_{\text{all-SO(8)}} - \frac{N}{2}.$$
- **Exhaustive Case I Census Across All `9` Torsion-Free `B1b` + `2` Index-2 `B1` Trilayers (`11` certified marks across `6/7` Eq. 4.65 champions, all `S^3=9, c2.S=-6, r=1, d_rig=h11-1, contraction=CERTIFIED, h21+=0, Eq. 4.65 1==1, O5=0, O7-O7=0, o7_S=[], o3_S=0`, `(z1,z2,z3)->(-1,-1,-1)`):**

| Polytope (`b2_vertex_hash_id`) | Lane / `det` | Certified Case I Marks (`ray`, `star`, `t`, `fan`) | `chiO7(bulk)+O3 = 4L` | `L_bulk` / `L_net(SU7xSO3)` / `L_net(SU8xSO4)` | Bulk Condensers (`E3/SO8`, odd-$\chi$ bulk O7s) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **`KS_74_4_04`** (`ks_h74_4_ab37185cc002` $\cong_{SL(4,\mathbb{Z})}$ `ks_h74_4_83725afcb6a8`, **68 PFVs**) | `B1b` / `1` | `r11 [2,5,32] [1,1,1,1] 782c8242`; `r13 [2,7,36] [1,1,1,1] 7fc44ead` | `135(132)+25=160`; `133(130)+27=160` | `157/4` / **`73/2`** (`+59/2` vs `Q=7`, `+45/2` vs all-even `Q=14`) / **`36`** (`+29`/`+22`) | `58/15` (`4r` / `6r` odd-$\chi$) |
| **`KS_74_4_05`** (`ks_h74_4_20eafb283ad8`) | `B1b` / `1` | `r20 [4,26,27] [1,1,1,1] 0025d17b`; `r18 [4,23,24] [1,1,1,1] d1fe1527` | `129(126)+31=160`; `128(125)+32=160` | `157/4` / **`73/2`** / **`36`** | `58/15` (`8r` / `3r` odd-$\chi$) |
| **`KS_74_4_28`** (`ks_h74_4_544729bdc0e5`, `c2=[12,12,12,12]`) | `B1b` / `1` | `r69 [64,70,73] [1,1,1,1] 53b6e8b0` | `126(123)+34=160` | `157/4` / **`73/2`** / **`36`** | `58/15` (`9r` odd-$\chi$) |
| **`KS_74_4_29`** (`ks_h74_4_b2c0992ae482`) | `B1b` / `1` | `r52 [28,34,77] [1,1,1,1] 303c02cf`; `r52 [28,57,67] [1,1,1,1] 679d5094` | `124(121)+36=160`; `128(125)+32=160` | `157/4` / **`73/2`** / **`36`** | `58/15` (`8r+1nr` / `9r` odd-$\chi$) |
| **`KS_75_3_08`** (`ks_h75_3_10e89deb4185`) | `B1` / `2` | `r11 [2,6,25] [1,1,1,1] 7ca1d8c1`; `r13 [4,8,27] [1,1,1,1] 28674cd5` | `133(130)+27=160`; `130(127)+30=160` | `157/4` / **`73/2`** / **`36`** | `57/17` (`6r` / `9r` odd-$\chi$) |
| **`KS_59_3_02`** (`ks_h59_3_167d46278021`) | `B1` / `2` | `r7 [2,9,10] [1,1,1,1] c6d57df3`; `r27 [2,39,40] [1,1,1,1] 71d95d44` | `109(106)+19=128`; `107(104)+21=128` | `125/4` / **`57/2`** / **`28`** | `45/13` (`4r` / `4r` odd-$\chi$) |
| **`B1B_SEED_58_4`** (`ks_h58_4_d1056aa39c59`) | `B1b` / `1` | **Exact `0/66` Case I pre-candidates** at unique `t=[1,1,1,0]` | — | — | — |

*(All 4 other torsion-free `B1b` trilayers — `ks_h80_4_aaa46846370c`, `ks_h80_4_a564218923d4`, `ks_h78_4_ada6c16ecd28`, `ks_h72_4_9c33d1f6e734` — have `eq465_ts = []`. Every Case I mark carries both top-level `parity_t` and `recommended_orientifold.parity_t`, 1-key `short_range_gravity_intake: {"model": "unmatched"}`, and `5/5` Link 4 slots strictly `OPEN`. Note: `N=7` `SU(7)xSO(3)` has a half-integer tadpole shift `L_all - 7/2` requiring half-integral Freed-Witten flux on a non-Spin bulk O7 per `1706.06128v3` Eq. 3.18 [3-9 odd-$\chi$ bulk O7s exist on every mark], whereas even-$N$ `SU(8)xSO(4)` gives exact integer `L_all - 4`; bulk-O7 FW flux quantization, `SU(7)/SU(8) -> SM` Higgsing/RPV, Kähler stabilization, and Link 4 remain strictly `OPEN`.)*

---

## Honest Open Limits

1. **PFV Flux Vacua on the 5 New Torsion-Free Champions Remain `OPEN` (Lane B2):** B1b certifies the X-side geometry, $\mathbb{P}^2$/$dP_1$/$\mathbb{F}_0$ point-contractions, smooth $h^{2,1}_+ = 0$ orientifolds, Moritz Eq. (4.65) `1 == 1`, and unimodular `det = 1` mirror geometry. Exact $Q_{\text{PFV}} \le L$ PFV enumeration (with $g_s \ll 1$, positive cone margin, and chiral anomaly cancellation) on all 5 torsion-free geometries is strictly `OPEN` until Lane B2 (`pulsar`) runs `reproduce.py --b1-handoff` on `b1b_to_b2_handoff.json`.
2. **O3 Fixed Points on O7-Disjoint $\mathbb{F}_0$ (`stage3_full_o_plane_disjoint_survivors = 0`):** While all `5/5` champions achieve **`o7_hits_S = False`** (`o7_S = []`) on Hirzebruch $\mathbb{F}_0$, `4` isolated O3 fixed points sit at the toric fixed points of $\mathbb{F}_0 = \mathbb{P}^1 \times \mathbb{P}^1$. Thus `full_o_plane_disjoint_S` remains `0/5`, and explicit orientifolded quiver / Freed-Witten anomaly checks for the O3-punctured $\mathbb{F}_0$ quiver (and O7+O3-intersected $\mathbb{P}^2$ quiver) remain `OPEN`.
3. **Bounded CGI Window (`L=40` per pair, `h21 in {3, 4}, h11 <= 80`):** Pairs with more than `40` polytopes at `h21=4` (e.g. `h11 in [66, 80]`) were capped at the first `40` TU Wien entries per pair, and $h^{2,1} \ge 5$ or $h^{1,1} > 80$ lie outside the frozen `B1b` gate.
4. **Core Link 3 Stabilization & Core Link 4 Observables Strictly `OPEN`:** B1b provides geometry and orientifold topology only. Kähler stabilization, de Sitter uplift, explicit SM/GUT spectrum, axion $f_a$ / $\Delta N_{\text{eff}}$, neutrino masses, proton decay, and short-range gravity (`short_range_gravity_intake: {"model": "unmatched"}`, all 5 Link 4 readiness slots `OPEN`) remain strictly `OPEN`.
