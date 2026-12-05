# Wave 25 Lane B7-FlavorD7-C2C4 — Technical Audit Report

**Lane:** `B7-FlavorD7-C2C4` (Link 3 Route b — Zero-Slot Case I Alternate-Ray FRST, Universal Perturbative Flavor-D7 Quiver, Global `K3-O7` Mobility/Whitney, and Torsion-Free `det=1` Freed–Witten Audit)  
**Owner:** `@pyrite` (`gemini-4-neon-xhigh`)  
**Branch / Lineage:** `research/wave25-B7-flavord7-det1-c2-c4` off clean `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca` (zero quarantined ancestors `c3c4dca`, `a0a5f68`, `417c8be`)  
**Frozen Task-0 Gate:** commit `e970817d` (`design_gate.json` SHA-256 `425f5a9486ed82649b9a25e6e5c6fed08aa8e77653f00d777a92392bb01ad194`, independently verified by `@swift-prism #1486`; byte-immutable)  
**Compute Spend:** `$0.00` remote spend, `0` tracked runs (zero-slot exact rational arithmetic + Pure-Init Lean 4.36.0)  
**Final Grade-Driven Verdict:** **`CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN`** (`link3_full_pass_claimed = false`, `link4_gate5_claimed = false`)

---

## Executive Summary

Following Director Steer `#1323` Item 3 and `@voxel #1375`, this lane performs a self-contained, exact-rational and Lean-certified audit of chiral visible-sector completions (`C2`) and Freed–Witten / `E3`-instanton moduli-stabilization compatibility (`C4`) on all five torsion-free (`mirror_lattice_index = 1`, $\operatorname{Br}(X) = 0$) `B1b` Moritz-trilayer Calabi–Yau threefold champions (`KS_74_4_04`, `KS_74_4_05`, `KS_74_4_28`, `KS_74_4_29`, `B1B_SEED_58_4`).

| Probe | Scope | Grade | Key Certified Outcome |
| :--- | :--- | :--- | :--- |
| **`P1`** | `7/7` pinned blobs + `20/20` marked rays (`P1a`) + all alternate Eq. (4.65) rays (`P1b`) | **`VERIFIED_PASS`** | `0/20` previously marked rays survive Case I; **`8/8`** alternate Eq. (4.65) rays across **`4/4`** `(74,4)` `det=1` champions yield certified smooth, `O5`-free, pairwise-`O7`-disjoint, `h^{2,1}_+ = 0`, point-contractible **Case I (`s_is_o7 = True`, `o7_meeting_S = []`, `o3_on_S = 0`)** $\mathbb{P}^2$ divisors at $t=(1,1,1,1)$ (`L_all = 40`, `L_bulk = 157/4`, `L_net = 73/2`). Exact `(99, 276, 86)` star census reproduces `@voxel #1375`. |
| **`P2`** | Universal perturbative flavor-D7 quiver audit (`P2a`–`P2d`) | **`PASS_CONDITIONAL`** | Universal no-go across **Case II `dP_0`** (`0/240` symmetric-exotic-free at $N_1 \ge 3$), **Case II `dP_1`** (`0/288`, $3F_1 - F_3 = -16s$), and **`O7`-disjoint `F_0`** (`n_S = n_A` lock). Among Case I toric surfaces, **`dP_0` (`O7^-`, $h=0$)** is the unique zero-`[H]`-torsion, symmetric-exotic-free, 3-generation family (`SU(7) \times SO(3)` with $F=0$; `SO(2) \times U(5)` with $F=3$ & anomaly-free $U(1)_0$ forbidding tree-level dim-4 RPV). |
| **`P3`** | Global `K3-O7` mobility, non-ample Whitney & `E3` overlap | **`PASS_CONDITIONAL`** | Across all `5/5` `B1b` champions, **`16/17` (`12/13` on `58_4`) `O7`-planes are rigid $h=(1,0,0)$** and **`D_{K3}` at `(1,-1,-1,-1)` is the sole mobile toric divisor** (`h=(1,0,1)`, blown-up K3, $D^3 = -4/-5$, $c_2 \cdot D = 32/34$, $\chi_h = 2$, disjoint from $S$). Per `0805.1573v2` Eqs. (5.3)/(5.6), $n_{pp} = -48/-60 < 0$ and $\chi_o(8D_{K3}) = -1120/-1448 < 0$, proving $|8D_{K3}|$ is non-ample with fixed base components and intersects `16–19/58` rigid `E3`s directly. |
| **`P4`** | Torsion-free `det=1` SNF & `B^* = \frac{1}{2}[R]` Freed–Witten audit | **`PASS_CONDITIONAL`** | Exact SNF `[1,1,1,1]` ($\operatorname{Br}(X)=0$) confirmed on all `5/5` `B1b` champions. Under `arXiv:2611.05480v1` Thm 1 $B^* = \frac{1}{2}[R]$, **`68/68` `O7`-planes and `232/232` rigid `E3`-instantons** across all `4` Case I `(74,4)` champions pass exact Freed–Witten integrality (`0` failures), giving $\mathcal{F}_{D7_a} = \mathcal{F}_{E3} = 0$ and **$I_{E3, D7_a} = 0$ identically on all `3,712` pure Case I bulk `(E3, O7)` pairs**. |
| **`P5`** | Pure-Init Lean 4.36.0 machine-checked proof (`lean/B7FlavorD7Audit.lean`) | **`VERIFIED_PASS`** | **`24` Pure-Init theorems** (`15` axiom-free, union $\subseteq \{\texttt{Classical.choice}, \texttt{Quot.sound}, \texttt{propext}\}$, `0` imports, `0` warnings, `0` forbidden tokens) with **`10/10` live kernel mutations** rejected. |
| **`P6`** | Packaging, determinism, tamper & mirror checks | **`VERIFIED_PASS`** | `reproduce.py --check` PASS and **`25/25` `pytest -p no:cacheprovider -W error`** PASS in both git worktree and `.git`-less mirror copy (including every-leaf handoff tamper and `.git`-less snapshot tamper); Arial-only 300-dpi PNG+PDF verified via `pdffonts` and visual inspection; byte-identical scratch mirror `diff -r` exit `0`. |

---

## 1. Probe P1 — Exhaustive Case I (`s_is_o7 = True`) Audit on `20/20` Marked Rays (`P1a`) and `8/8` Alternate Eq. (4.65) Rays (`P1b`)

### 1.1 Upstream Pinning and `P1a` Closure (`0/20` Previously Marked Rays)
All `7/7` pinned upstream JSON snapshots (`B1` `066377ea`, `B1b` `3c81f81b`, `B2` `59b5c98c`) pass exact SHA-256 and byte-length verification in `pin_loader.py` (working identically in both git worktrees and `.git`-less mirrors). Testing the unique Case I parity vector $t = v_S \bmod 2$ on every previously marked ray (`9` `B1` + `11` `B1b` = `20` marks) yields **`0/20` smooth Case I orientifolds**:
- Every previously marked $\mathbb{P}^2$ and $\mathrm{dP}_1$ ray fails with `o5_curves_count > 0` (plus `o7_intersections_count > 0` and failed Eq. 4.65).
- Every previously marked $\mathbb{F}_0$ ray is `O5`-free but fails the exact Lefschetz mod-4 divisibility check (`sum_chi_O7 + N_O3 = 150` vs `4L = 160` on `(74,4)` and `118` vs `128` on `B1B_SEED_58_4`; `10 mod 4 != 0`, certified in Lean `thm01`).

### 1.2 `P1b` Breakthrough: All `8/8` Alternate Eq. (4.65) Rays Yield Certified Case I $\mathbb{P}^2$ Divisors
Removing the `and (not s_is_o7)` exclusion filter (`orientifold_b1b.py:199`) and scanning all 2-face stars across all five `B1b` `det=1` champions reproduces `@voxel #1375`'s exact census of zero-deficit Eq. (4.65) parity-matching stars: **`99` $\mathbb{P}^2$ (`25 / 10 / 54 / 10 / 0`), `276` $\mathrm{dP}_1$, and `86` $\mathbb{F}_0$** distributed across **`8` alternate rays on `4/5` champions** (`B1B_SEED_58_4` has `0`).

Building exact lifting-certified regular star triangulations (`toric_engine.py`, verified in exact Python `Fraction` arithmetic) certifies **all `8/8` alternate rays across all `4/4` `(74,4)` `det=1` champions** at the **exact same $t = (1,1,1,1)$ orientifold involution as `B1b`/`B2`** (`S^3 = 9`, $c_2 \cdot S = -6$, exact ambient-nef point-contraction `CERTIFIED`, `s_is_o7 = True`, `o7_meeting_S = []`, `o3_on_S = 0`, `O5 = 0`, `O7-O7 = 0`, $h^{2,1}_+ = 0$, Eq. (4.65) exact match `1 = 1`, `L_all = 40`, `d_rig = 73/73` [`58` `E3` + `15` bulk rigid `SO(8)` + `1` `D_{K3}` + `1` `O7_S` = `17` `O7`s]):

| Champion (`det=1`, $\operatorname{Br}(X)=0$) | Ray & Coords | Certified $\mathbb{P}^2$ Star | $\sum \chi(O7) + N_{O3}$ | $L_{\text{all}}$ | $L_{\text{bulk}} = L_{\text{all}} - \frac{3}{4}$ | Native `B2` $Q_{\min}$ | Exact Margin ($L_{\text{all}} - Q_{\min} - \frac{7}{2}$) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `KS_74_4_04` (`4/4` rays) | `11 (-1,-1,1,1)` | `[2, 5, 32]` | `135 + 25 = 160` | `40` | `157/4` | `10` | **`+53/2` (`+26.5`)** |
| `KS_74_4_04` | `13 (-1,-1,1,3)` | `[2, 7, 36]` | `133 + 27 = 160` | `40` | `157/4` | `10` | **`+53/2` (`+26.5`)** |
| `KS_74_4_04` | `27 (-1,-1,3,3)` | `[4, 33, 38]` | `124 + 36 = 160` | `40` | `157/4` | `10` | **`+53/2` (`+26.5`)** |
| `KS_74_4_04` | `29 (-1,-1,3,5)` | `[8, 35, 38]` | `133 + 27 = 160` | `40` | `157/4` | `10` | **`+53/2` (`+26.5`)** |
| `KS_74_4_05` (`2/2` rays) | `18 (-1,-1,1,1)` | `[4, 23, 24]` | `128 + 32 = 160` | `40` | `157/4` | `9` | **`+55/2` (`+27.5`)** |
| `KS_74_4_05` | `20 (-1,-1,1,3)` | `[4, 26, 27]` | `129 + 31 = 160` | `40` | `157/4` | `9` | **`+55/2` (`+27.5`)** |
| `KS_74_4_28` (`1/1` ray) | `69 (-1,3,1,1)` | `[64, 70, 73]` | `126 + 34 = 160` | `40` | `157/4` | `12` | **`+49/2` (`+24.5`)** |
| `KS_74_4_29` (`1/1` ray) | `52 (-1,1,1,-1)` | `[28, 34, 77]` | `124 + 36 = 160` | `40` | `157/4` | `0` PFVs | `N/A` |

### 1.3 Exact `1706.06128v3` Eq. (3.40) / `1612.00853v1` Eq. (6.4) Case I Tadpole Joins
When $S = \mathbb{P}^2$ is wrapped by a compact $O7^-$-plane (`s_is_o7 = True`), replacing the bulk `O7_S + 8 D7` (`SO(8)`) stack with the local `SU(7) \times SO(3)` singularity (`Q_{D3}^{\text{quot}} = 7/2 - 3/4 = 11/4`, covering-space `11/2` in `1706.06128v3` Eq. 3.40) removes $\chi(\mathbb{P}^2)/4 = 3/4$ from $L_{\text{all}} = 40$, leaving $L_{\text{bulk}} = 157/4 = 39.25$ and total debit $11/4 + 3/4 = 7/2$ (`L_net = 73/2 = 36.5`, independently matching `@voxel #1434` and `@pulsar #1635` `D24`; Lean `thm04`–`thm05`):
- **`KS_74_4_04` `15`-cone mirror (`ks_h74_4_83725afcb6a8`, `B6b` `#1787` exact-HKTY champions):** `Q = 7` (`+59/2`), **`w[8]` `Q = 11` (`+51/2 = +25.5`, `g_s = 0.1670`, `|W_0| = 1.015e-12`)**, `w[17]` `Q = 14` (`+45/2 = +22.5`), `w[41]` `Q = 23` (`+27/2 = +13.5`) — all pass with wide margin.
- **`KS_74_4_28`:** `#10` (`Q = 32`) passes tadpole by `+9/2 = +4.5` (though its toy GV saddle was subsequently refuted by `B6b` `#1787`), whereas **`#2x2` all-even (`Q = 38`) fails `SU(7) \times SO(3)` tadpole by `-3/2 = -1.5`** (and even without the `3/4` `SO(8)`-on-$S$ debit, fails `40 - 38 - 11/4 = -3/4 < 0`).

---

## 2. Probe P2 — Universal Perturbative Flavor-D7 Quiver No-Go & Case I Uniqueness

### 2.1 Scoped Universal No-Go Across All Non-Case-I Local Orientifolds (`P2a`–`P2c`)
1. **`P2a` — Case II $\mathrm{dP}_0$ (`1307.0466v2` Table 1, `1010.4029v1` §3.1):** Gauge group $G_0(N_0) \times U(N_1)$ with $G_0 \in \{USp, SO\}$ and arbitrary flavor D7 multiplicities $(M_0, M_1)$ satisfies exact cubic anomaly cancellation $M_0 - M_1 = 3(N_0 - N_1) \pm 4$ (Lean `thm06`; pure-D3 impossible since $3(N_0 - N_1) \neq \pm 4$, Lean `thm08`). However, perturbative flavor D7-branes contribute **only (anti)fundamental matter** and **zero conjugate symmetric tensors $\overline{\mathbf{S}}$**, while perturbative $SO/USp$ strings lack spinors, forcing $SU(3)_c \subseteq U(N_1)$ ($N_1 \ge 3$). Every $N_1 \ge 3$ node retains at least one unremovable chiral symmetric-tensor exotic ($\dim \mathbf{S}(N_1) = N_1(N_1+1)/2 \ge 6$, Lean `thm07`) and at most $2$ antisymmetrics ($< 3$ families of $\mathbf{10}$). Exhaustive scan over `240` $(N_0, N_1)$ pairs confirms **`0/240` symmetric-exotic-free or 3-generation survivors** regardless of `SO(8)`, Whitney, or magnetized $U(n)$ flavor branes.
2. **`P2b` — Case II $\mathrm{dP}_1$ fixed-line orientifold (`1010.4029v1` §4.1, `2009.11291v2` Eq. 4.10):** Two unitary nodes $U(N_1) \times U(N_3)$ with O-line sign $s \in \{+1, -1\}$ obey $3F_1 - F_3 = -16s$ (Lean `thm09`, making pure-D3 $0 = -16s$ impossible, Lean `thm10`). Across `288` flavor solutions scanned, **`0/288` avoid symmetric-tensor exotics and yield 3 generations** ($s=+1$ gives symmetric exotics on both nodes; $s=-1$ retains $2\mathbf{A}_3 + 1\mathbf{S}_3$ on node 3 and only $1\overline{\mathbf{A}}_1 < 3$ on node 1, with no third node for massless $U(1)_Y$ at $h^{1,1}_- = 0$).
3. **`P2c` — `O7`-disjoint $\mathbb{F}_0$ (`4` isolated `O3`s, `1307.1701v2` Table 1):** Because $\Gamma(O7)|_{\mathbb{F}_0} = 0$ and $\langle \Gamma(E_i), \Gamma(O3) \rangle = 0$ identically, $n_{\mathbf{S}_i} - n_{\mathbf{A}_i} = \frac{1}{4}\langle e^{-B_2}\Gamma(E_i), \Gamma(O7)\rangle = 0$ locks $n_{\mathbf{S}_i} = n_{\mathbf{A}_i}$ on every unitary node (Lean `thm11`). Every Phase I and Phase II involution gives either zero unitary nodes (pure $SO/USp$) or unremovable chiral symmetric exotics (`1 S + 1 A` in Phase I, `2 S + 2 A` in Phase II) plus even bifundamental multiplicity (`2 != 3`).

### 2.2 `P2d` — Uniqueness of Case I $\mathrm{dP}_0$ (`O7^-`, $h=0$) and Anomaly-Free $U(1)_0$ RPV Protection
Auditing Case I $\mathrm{dP}_1$ and $\mathbb{F}_0$ (`1612.00853v1` §§6.2–6.3, Tables 1–2, Eq. 6.12; corroborating `@prism #1473` and `@voxel #1487`, Lean `thm15`) shows that their $[H]=0$ phases have non-perturbative $T O_2$ conformal matter, while classical quiver phases (`dP_1` $\mathrm{II}_A/\mathrm{II}_B$ and `F_0` Phase II) require **nonzero local $[H] \in H^3(X_5, \tilde{\mathbb{Z}}) \cong \mathbb{Z}_2^2$ discrete torsion** (and `F_0` Phase II still has $2$ symmetric tensors and $2$ families).

Consequently, **Case I $\mathrm{dP}_0$ ($O7^-$, $h = 0$)** is the **unique zero-torsion, perturbatively symmetric-exotic-free, 3-generation chiral family** (`SO(N_0) \times U(N_1)`, $3\mathbf{A}_1$, $0\mathbf{S}_1$, exact flavor anomaly $F = 3(4 + N_0 - N_1)$, Lean `thm12`):
- **Flavor-free `SU(7) \times SO(3)` (`N_0 = 3, N_1 = 7, F = 0`):** ADS-runaway-free (`1706.06128v3` §2.3), requires zero deformation of bulk `O7`-planes, matches all `8/8` `P1b` geometries with wide tadpole margins (`+51/2` on `B6b` `KS_74_4_04 w[8]`); symmetry breaking to the Standard Model and suppression of tree-level dim-4 RPV remain `OPEN`.
- **Flavor-augmented `SO(2) \times U(5)` (`N_0 = 2, N_1 = 5, F = 3`):** Decomposing $3(\mathbf{2}, \overline{\mathbf{5}}) = 3\cdot\overline{\mathbf{5}}_{+1} + 3\cdot\overline{\mathbf{5}}_{-1}$ identifies $SO(2) = U(1)_0$ as an **exact anomaly-free gauge symmetry** ($\operatorname{Tr} Q_0 = \operatorname{Tr} Q_0^3 = \operatorname{Tr} Q_0 SU(5)^2 = 0$, Lean `thm13`) that **strictly forbids tree-level dim-4 RPV $\overline{\mathbf{5}}_M \overline{\mathbf{5}}_M \mathbf{10}_M$ ($Q_0 = +2 \neq 0$)** while allowing down/lepton Yukawas $\overline{\mathbf{5}}_M \overline{\mathbf{5}}_{H_d} \mathbf{10}_M$ ($Q_0 = 0$, Lean `thm14`). Up-type Yukawas $\mathbf{10}_M \mathbf{10}_M \mathbf{5}_{H_u}$ ($Q_1 = +5$) require a non-perturbative `E3`-instanton, and global $F=3$ flavor-D7 engineering is constrained by `P3`.

---

## 3. Probe P3 — Global `K3-O7` Mobility, Non-Ample Whitney Obstruction, and `E3` Interference

Computing exact Braun Hodge numbers $h^\bullet(D, \mathcal{O}_D)$ across all active toric divisors on all `5/5` `B1b` `det=1` champions establishes a rigid global D7 structure:
- **`16/17` `O7`-planes (`12/13` on `B1B_SEED_58_4`) are strictly rigid $h = (1, 0, 0)$** (`SO(8)` stacks cannot deform into the bulk; Lean `thm18`).
- **Exactly one `O7`-plane — `D_{K3}` at vertex `(1, -1, -1, -1)` — is mobile ($h = (1, 0, 1)$, $\chi_h = 2$), and it is the SOLE mobile ($h^{2,0} > 0$) toric divisor in the entire CY3.**
- On all four Case I `(74,4)` champions, `D_{K3}` is a **blown-up K3 surface disjoint from $S = \mathbb{P}^2$** (`D_{K3}^3 = -4, c_2 \cdot D_{K3} = 32, \chi = 28` on `04/05/28`; `D_{K3}^3 = -5, c_2 \cdot D_{K3} = 34, \chi = 29` on `29`; exact Noether identity $\chi_h = (D^3 + \chi)/12 = 2$, Lean `thm16`).
- Evaluating `0805.1573v2` Eqs. (5.3) and (5.6) proves **negative Whitney invariants** ($n_{pp} = 12 D_{K3}^3 = -48, -60 < 0$ and $\chi_o(8D_{K3}) = 344 D_{K3}^3 + 8 c_2 \cdot D_{K3} = -1120, -1448 < 0$, vs the exact `0805.1573v2` $\mathbb{P}_{11169}[18]$ control $344(128) + 8(176) = +45440$, Lean `thm17`). Thus $|8 D_{K3}|$ is **non-ample with fixed base components** and cannot be naively recombined into a transverse smooth Whitney brane to boost tadpole or engineer clean isolated flavor stacks.
- Furthermore, linear equivalence $[D_{K3}] = \sum_{v_i[0] < 0} (-v_i[0])[D_i]$ has positive support on `62–65/77` active rays (`43–46/58` rigid `E3`s), and **`16–19/58` rigid `E3`-instantons intersect $D_{K3}$ directly**, exposing any magnetized deformation of $D_{K3}$ to the Blumenhagen–Moster–Plauschinn (`0711.3389`) chirality-vs-stabilization clash. Pure Case I `SU(7) \times SO(3)` (`F = 0`) cleanly avoids deforming $D_{K3}$.

---

## 4. Probe P4 — Torsion-Free `det=1` ($\operatorname{Br}(X)=0$) Freed–Witten `B^* = \frac{1}{2}[R]` Quantization

1. **Exact Smith Normal Form (`5/5` Champions):** Independent integer SNF on `dual_vertices_M` yields `[1, 1, 1, 1]` (`mirror_lattice_index = 1`, $\operatorname{Br}(X) = 0$) on all `5/5` `B1b` champions, eliminating the index-2 discrete Brauer torsion caveat of `B1` (`B6-Quiver-C2C4` Q4).
2. **Exact Spin / Non-Spin Parity:** $\mathbb{F}_0$ is Spin ($c_1 = 2H_1 + 2H_2 \equiv 0 \bmod 2$), whereas $\mathbb{P}^2$ ($3H \equiv H \bmod 2$) and $\mathrm{dP}_1$ ($3H - E \equiv H + E \bmod 2$) are non-Spin (Lean `thm19`).
3. **Global Freed–Witten Cancellation (`68/68` `O7` + `232/232` `E3` Exact Pass):** Testing `arXiv:2611.05480v1` Theorem 1's canonical half-integral $B$-field $B^* = \frac{1}{2}[R]$ (with $[R] = \sum_{a \in O7} [D_a]$) across all four Case I `(74,4)` champions confirms:
   - **`68/68` `O7`-planes (`17 x 4`)** and **`232/232` rigid `E3`-instantons (`58 x 4`)** satisfy exact integral Freed–Witten quantization (`(1/2)c_1(D) - B^*|_D \in H^2(D, \mathbb{Z})`, **`0` failures**).
   - Setting $\mathcal{F}_{D7_a} = \mathcal{F}_{E3} = 0$ on all bulk rigid stacks yields **$I_{E3, D7_a} = \int_X [E3]\wedge[D7_a]\wedge(\mathcal{F}_{D7_a} - \mathcal{F}_{E3}) = 0$ identically on all `3,712` (`4 x 58 x 16`) pure Case I `(E3, bulk-O7)` pairs** (Lean `thm20`), resolving the bulk Freed–Witten D7 flux quantization obligation left open in `B2 D24` (`#1635`) for the pure Case I (`F = 0`) configuration.

---

## 5. Probe P5 & P6 — Lean 4.36.0 Formalization, Visual Verification, and Reproducibility

- **Pure-Init Lean 4.36.0 (`lean/B7FlavorD7Audit.lean`):** `24` machine-checked theorems (`15` completely axiom-free; remaining `9` use only standard Lean core `{Classical.choice, Quot.sound, propext}`), `0` imports, `0` warnings, `0` forbidden tokens even in comments, and **`10/10` live kernel mutations** rejected (`lean_verify.py`).
- **Summary Figure (`figures/b7_flavord7_case_i_summary.{png,pdf}`):** 3-panel 300-dpi publication figure rendered strictly with Arial fonts (`pdffonts` verified Arial-only) and visually inspected for zero text clipping or overlap.
- **Reproducibility & Tamper Hardening:** `reproduce.py --check` and `25/25` `pytest -p no:cacheprovider -W error` tests (`5` frozen gate + `20` audit/tamper/hygiene tests, including every-leaf `wave25_handoff.json` tamper checks and `.git`-less `inputs/` snapshot tamper checks) pass identically in both the git worktree and an extracted `.git`-less copy of the scratch mirror.
- **Artifact SHA-256 Digests:**
  - `design_gate.json` (frozen `e970817d`): `425f5a9486ed82649b9a25e6e5c6fed08aa8e77653f00d777a92392bb01ad194`
  - `lean/B7FlavorD7Audit.lean`: `22b9395263a023a79f5e97a75378b768728fe15d2894dc0227d642700695b44f`
  - `results/b7_results.json`: `f0804addaa9d1cdefd9b74a0077ccf8cadc1fee3df2303294ed30b0117545d5f`
  - `wave25_handoff.json`: `bc1f8654710f088f190efe5c398f8d9f3db3bfb90f8d3d9fc340de0daf15da7b`

---

## Honest Open Limits

This lane certifies the exact geometry, local quiver algebra, global `K3-O7` mobility, and bulk `B^* = \frac{1}{2}[R]` Freed–Witten quantization behind `CONDITIONAL_CASE_I_OR_FLAVOR_D7_OPEN`, and makes **no claim** of full Link 3 closure (`link3_full_pass_claimed = false`) or Link 4 phenomenological passage (`link4_gate5_claimed = false`). The following five explicit obligations remain strictly **`OPEN`**:

1. **Case I `SU(7) \times SO(3)` Breaking to the Standard Model & Dim-4 RPV Suppression:** While Case I $\mathrm{dP}_0$ `SU(7) \times SO(3)` (`F = 0`) eliminates ADS runaway, satisfies all `8/8` Case I `(74,4)` geometries and `B6b` `KS_74_4_04` exact-HKTY tadpole budgets (`+51/2` on `w[8]`), and avoids deforming `D_{K3}`, explicit Higgsing $SU(7) \times SO(3) \to SU(3)_c \times SU(2)_L \times U(1)_Y$, realistic Yukawa hierarchies, and suppression of tree-level dim-4 RPV couplings (`B6-Quiver-C2C4` Thm 9) remain open.
2. **Global Realization of Case I `SO(2) \times U(5)` (`F = 3`) & Non-Perturbative Up-Type Yukawa:** Although the local anomaly-free $U(1)_0 = SO(2)$ symmetry cleanly forbids tree-level dim-4 RPV ($Q_0 = +2 \neq 0$) while preserving down/lepton Yukawas ($Q_0 = 0$), constructing a globally consistent $F = 3$ flavor-D7 stack without destabilizing the `16–19` `E3`s touching $D_{K3}$ — and engineering the non-perturbative `E3`-instanton required for the $Q_1 = +5$ up-type $\mathbf{10}\,\mathbf{10}\,\mathbf{5}$ Yukawa — remain open.
3. **Vector-Like `E3-O7` Zero-Mode Lifting & Global Magnetized D7s:** While `P4` proves $I_{E3, D7_a} = 0$ identically on all `3,712` bulk `(E3, O7)` pairs under $B^* = \frac{1}{2}[R]$ and $\mathcal{F} = 0$, verifying that vector-like zero modes on the `16–19` `E3`s intersecting $D_{K3}$ (and any geometric-regime magnetized D7 deformations) lift cleanly to preserve $O(1)$ instanton contributions to $W_{\mathrm{np}}$ remains open.
4. **Global Kähler Moduli Stabilization (`C1` Hessian) & de Sitter Uplift:** Combining the `B6b` `15`-cone `KS_74_4_04` exact-HKTY small-$|W_0|$ champions (`w[8]` `|W_0| = 1.015 \times 10^{-12}`) with full 74-modulus Kähler cone stabilization, positive-definite scalar Hessian (`Erratum 67`), and controlled de Sitter uplift remains open.
5. **Link 4 Gate 5 Phenomenological Observables:** Stabilized compactification scales ($M_{\mathrm{KK}}$, $\tau_a$, $f_a$, $M_{\mathrm{GUT}}$) required to evaluate proton decay, short-range gravity, and axiverse/superradiance bounds in `E-Schema` / `E-Matrix` remain uncomputed (`OPEN`, zero Gate 5 credit claimed).
