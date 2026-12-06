# Wave 25 Lane B10 — `KS_114_4_05` R20 (`L=60`, Smooth-K3 `113/113`) Link 3 Extension Audit

- **Lane:** `B10-KS114-R20-SmoothK3-L60` (`exploratory/wave25_B10_ks114_r20_smoothk3_l60/`)
- **Branch:** `research/wave25-B10-ks114-r20-smoothk3-l60` (branched cleanly off `origin/main` `37e2de51`)
- **Decision ID:** `D05` (frozen Task-0 gate `D00` at `6757ea07`, all `K1`–`K4b` result JSONs, `inputs/r20_primal_and_mirror_cones.json`, `lean/B10Cert.lean`, `task_k4a_zero_import_crosscheck.py`, and deterministic PDF/PNG figures preserved **0-byte immutable**; `D05` vendors all 8 pinned upstream JSONs hermetically under `inputs/upstream/` closing the `@spline #10505` / `@cipher #10599/#10605/#10640` / `@helix #10617` provenance/portability finding, advances `b8d_handoff` to `e38d0071` `eccc170d…`, pins `task_k5_figure_and_handoff.py` & `decisions.tsv` per `@torus #10478`, and prints exact unrounded $\tau_E$ beside floored bounds per `@spline #10475` / `@torus #10535`)
- **Routing Authority:** Director `#9298` Option (b) — disjoint Link 3 extension on the highest-budget (`L_{\rm all}=60`) smooth-K3 `113/113` unconditional zero-flux geometry in the Wave 25 Kreuzer–Skarke archive.
- **Target Mark:** `KS_114_4_05_CASE1_P2_R20_e4fdfaa6` ($h^{1,1}=114$, $h^{2,1}=4$, $\chi=220$, $L_{\rm all}=60$, $L_{\rm net}(\mathrm{SU}(7)\times\mathrm{SO}(3))=113/2=56.5$, $L_{\rm net}(\mathrm{SU}(8)\times\mathrm{SO}(4))=56$, `primal_fan_sha256 = e4fdfaa61aa048042bf8f6f336146a35bdd9bcf65c1d8f43dee5332a22174e3c`, 584 primal cones, 16-cone torsion-free mirror FRST).
- **Fail-Closed Verdict:** **`B10-ALL-EVEN-WEAK-PFV-FOUND-KAHLER-PFAFFIAN-WALL`**
  - `link3_full_pass_claimed = false`
  - `link4_day0_pass_claimed = false`
  - `fabricated_proxy_spectrum_used = false`

---

## Executive Summary

Lane B10 closes the M-lattice `all_even_both` obstruction previously encountered at smaller tadpole budgets ($L=36$ on `KS_74_4_28`, $L=56$ on `KS_106_4_17` where `B8c C2` found zero `all_even_both=True` weak-coupling PFV solutions) while proving with exact integer Farkas certificates that the stretched CY3 Kähler cone still blocks $O(1)$-Pfaffian KKLT stabilization on `KS_114_4_05 R20`:

1. **Task `K1` (First Wave 25 `all_even_both=True` Weak-Coupling LP-Complete Covariant-$D_\tau W=0$ PFVs):** On the canonical 16-cone torsion-free mirror of `KS_114_4_05` (`index = 1`, all 64 cubic entries even, `c2 = [0, 24, 12, 48]`, `Sp(10, Z)` monodromy checks passing), standalone exact-`Fraction` HKTY Frobenius computes **71** nonzero GV invariants at $S_{\max}=12$ and **89** at $S_{\max}=13$ with **0** integrability errors and **0** non-integers. Exhaustive `even_M` + `(M, 2K)` search under $Q_{\rm PFV} \le 113/2$ finds **285** PFV saddles, **15** LP-complete weak-coupling ($g_s \le 0.25$) passes, and **2** **`all_even_both=True`** weak-coupling LP-complete champions—**both** passing 80-digit covariant $D_\tau W = 0$ and showing `0.0` relative $g_s$ drift between $S_{\max}=12$ and $S_{\max}=13$:
   - **`all_even_both` Champion #1 (`w[158]`, $Q=36 \le 56.5$, `+20.5` Case I $\mathrm{SU}(7)\times\mathrm{SO}(3)$ margin):** $M=[8,0,6,-2]$, $K=[-6,2,-2,6]$, $p=[2/5, 9/10, 3/5, 3/10]$, $\mathrm{Re}(\tau)=5.0$, 5-shell $g_s = 0.14177106$, $|W_0|_{\rm DKM} = 9.55730\times 10^{-6}$; 80-digit covariant $D_\tau W=0$ gives $g_s = 0.14385075$, $|W_0|_{\rm DKM} = 9.42614\times 10^{-6}$ ($|D_\tau W| = 1.97\times 10^{-84}$; 21-shell $S_{\max}=13$: $g_s = 0.14385079$, $|W_0|_{\rm DKM} = 9.42615\times 10^{-6}$).
   - **`all_even_both` Champion #2 (`w[200]`, $Q=44 \le 56.5$, `+12.5` Case I margin):** $M=[2,10,0,-2]$, $K=[-4,-4,2,20]$, $p=[1,4,5/3,5/6]$, $\mathrm{Re}(\tau)=3.0$, 5-shell $g_s = 0.24648669$, $|W_0|_{\rm DKM} = 1.68798\times 10^{-9}$; 44-shell ($S_{\max}=13$) covariant $D_\tau W=0$ gives $g_s = 0.24773347 \le 0.25$, $|W_0|_{\rm DKM} = 1.67975\times 10^{-9}$ ($|D_\tau W| = 9.01\times 10^{-87}$).
   - **Smallest-$|W_0|$ `even_M` Champion (`w[208]`, $Q=44 \le 56.5$):** $M=[8,0,6,-2]$, $K=[-9,3,-1,5]$, $g_s = 0.07552206$ ($0.07566903$ covariant $D_\tau W=0$), $|W_0|_{\rm DKM} = 5.72549\times 10^{-15}$ ($s_2$-LP complete; 5-shell max $p_{\rm ref}=14 > 13$).
2. **Task `K2` (Smooth K3 $D_{152}$ Unconditional Square-Free Automatic Primitivity & `113/113` Zero-Flux Rank):** Independent 584-cone simplicial Chow rebuild verifies **113/113** unconditional zero-flux bulk rank (88 rigid `E3` + 25 rigid `SO(8)`, `0` Freed–Witten parity failures, $N_{O3}=62$, and exact Lefschetz $h^{1,1}_-(E_r)=0$ on all 88 rigid `E3`s). On the smooth unblown K3 $D_{152}$ ($v_{152}=(1,-1,-1,-1)$, all 117 other active rays have $v_0 \le 0$), the Whitney Cox ring is strictly $\mathrm{Sym}^k(U, W)$ ($h^0 = k+1$ for $k\in\{1,2,3,4,6,8\}$) and all 26 bulk $O7$s are frozen (`FACTORIZED_INTO_BRANE_PAIRS`, $\Delta Q_{\rm D3}^{\rm geom} = 0$). The 19 K3–E3 smooth rational $(-2)$-curves span a rank-16 ambient lattice $\Lambda_{\rm amb}(D_{152})$ of signature $(1,15)$ with **$\det(G_{16}) = -15$**, cyclic SNF $[1^{15}, 15]$, discriminant group $A \cong \mathbb{Z}_{15}$, generator norm $q(g) \equiv 16/15 \pmod{2\mathbb{Z}}$, and **0/15** nonzero isotropic elements. Because $15 = 3\times 5$ is **square-free**, $\Lambda_{\rm amb}(D_{152}) \hookrightarrow H^2(S_{\rm K3},\mathbb{Z})$ is **unconditionally strictly primitive** (Nikulin margin $\mathrm{rk}(T) - \ell(A) = 6 - 1 = +5$, $T$ signature $(2,4)$).
3. **Task `K3` (Exact $R^* = 181/28$, K3-Disjoint $R^* = 1$, Exact 17-Unit-Wall `E_134` Farkas Wall, & Live 226×226 BBHL SUGRA):** Exact-`Fraction` primal–dual LP proves $R^* = 181/28 \approx 6.4643$ on all 113 bulk divisors (independently confirming `B8d M2a`) and $R^* = 1$ on the 94 K3-disjoint divisors. Over the 512 exact CY3 Mori walls $W_{\rm CY3} t_s \ge c\,\mathbf{1}$, a **17-unit-weight** (`[1]*17`) integer Farkas dual on Hirzebruch $\mathbb{F}_2$ divisor $E_{134}$ (base $D_{129}$, fiber $D_7$) proves $\tau_{134}^{(s)}(t_s) \ge 18 c^2$ everywhere in the stretched CY3 cone, forcing $\log_{10}\exp(2\pi \tau_{134}^{(E)}) \ge 346.45$ (outward-floored from $346.4568$) at `all_even #1` 5-shell ($\ge 341.44$ covariant $D_\tau W=0$, $\ge 650.37$ smallest-$|W_0|$) at $c=1$. Live 226×226 BBHL ($\chi=220$) AdS$_4$ critical points at both the CY3 tip ($V_E = 3.93\times 10^7$) and SLP minimax ($V_E = 7.40\times 10^7$) have strictly SPD Kähler metric, $\epsilon_{\alpha'} \le 1.28\times 10^{-7} \ll 0.05$, **0/226 tachyons** ($M^2/H_{\rm AdS}^2 \ge 1.24\times 10^4$), and 50-digit `mpmath` central finite-difference agreement to $\le 4.20\times 10^{-20}$—but require astronomically tuned Pfaffian hierarchies ($\log_{10}|A_{\max}| = 56{,}547$ at SLP minimax, $168{,}494$ at CY3 tip), classifying K3 as `EXTREME_PFAFFIAN_HIERARCHY_OR_UNCONTROLLED_REGIME`.
4. **Tasks `K4a` + `K4b` + `K5` (Zero-Import Cross-Check, Pure-`Init` Lean 4.36.0 Certificate, & Full Verification):**
   - `K4a`: AST-verified zero-local/peer-import standalone script re-derives `all_even #1/#2`, $\det(G_{16})=-15$ & $\mathbb{Z}_{15}$ isotropy, $R^*=181/28$, $E_{134}$ Farkas bound $18 c^2$, and non-Sherman–Morrison 50-digit FD Hessian (`2.17e-23` saxion, `3.31e-24` axion, `7.13e-50` no-scale identity) under `python3 -I -B`.
   - `K4b`: Pure-`Init` `lean/B10Cert.lean` compiles cleanly under Lean 4.36.0 (`rc=0`, zero warnings, **30 theorems**, **0 `Classical.choice`**, **12/12 live compiler mutants killed**).
   - `K5`: 300-dpi Arial-only 4-panel figure (`figures/b10_ks114_r20_audit.{pdf,png}`, byte-deterministic across two independent runs with `CreationDate=None`), fail-closed `wave25_handoff.json`, 100% every-leaf tamper suite (15 SHA leaves + 29 verdict leaves), hermetic offline `inputs/upstream/` vendoring of all 8 pinned upstream JSONs (zero external scratch dependency), portable exact whole-token `resolve_lean_bin()` `4.36.0` enforcement (`ELAN_OFFLINE=1`, rejecting missing, `4.99.0`, `4.36.0-rc1`, `4.36.0.1`, & unparseable), raw-byte 33/33 hygiene + zero hardcoded host paths, and 33/33 isolated `pytest` passes.

---

## 1. Task `K1`: Mirror HKTY/GV Audit & Weak-Coupling PFV Champions (`L=60`)

| Champion | Parity | $Q_{\rm PFV}$ | Margin ($\mathrm{SU}(7)\times\mathrm{SO}(3)$) | $M$ | $K$ | $s_1, s_2$ | $\mathrm{Re}(\tau)$ | LP ($s_2$ / 5-shell) | 5-shell $g_s$ | 5-shell $|W_0|_{\rm DKM}$ | Covariant $D_\tau W=0$ $g_s$ | Covariant $D_\tau W=0$ $|W_0|_{\rm DKM}$ | $S_{13}$ vs $S_{12}$ $\Delta g_s / g_s$ |
| :--- | :--- | :---: | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`all_even #1` (`w[158]`)** | **`all_even_both`** | **36** | **`+20.5`** | `[8, 0, 6, -2]` | `[-6, 2, -2, 6]` | `1/5, 3/10` | `5.0` | **PASS / PASS** | **0.14177106** | **$9.5573\times 10^{-6}$** | **0.14385075** | **$9.4261\times 10^{-6}$** | **`0.0`** |
| **`all_even #2` (`w[200]`)** | **`all_even_both`** | **44** | **`+12.5`** | `[2, 10, 0, -2]` | `[-4, -4, 2, 20]` | `2/3, 5/6` | `3.0` | **PASS / PASS** | **0.24648669** | **$1.6880\times 10^{-9}$** | **0.24773347** | **$1.6798\times 10^{-9}$** | **`0.0`** |
| `even_M` `w[26]` | `even_M` | 18 | `+38.5` | `[8, 0, 6, -2]` | `[-3, 1, -1, 3]` | `1/10, 3/20` | `10.0` | PASS / PASS | 0.07088553 | $9.5573\times 10^{-6}$ | 0.07192537 | $9.4261\times 10^{-6}$ | `0.0` |
| `even_M` `w[109]` | `even_M` | 31 | `+25.5` | `[8, 0, 6, -2]` | `[-6, 2, -1, 4]` | `9/40, 11/40` | `10.0` | PASS / PASS | 0.07432281 | $2.0221\times 10^{-10}$ | 0.07463199 | $2.0140\times 10^{-10}$ | `0.0` |
| Smallest $|W_0|$ (`w[208]`) | `even_M` | 44 | `+12.5` | `[8, 0, 6, -2]` | `[-9, 3, -1, 5]` | `7/20, 2/5` | `10.0` | PASS / (`max=14`) | 0.07552206 | $5.7255\times 10^{-15}$ | 0.07566903 | $5.7146\times 10^{-15}$ | `0.0` |

**Exact $(M, 2K)$ Scaling Mechanism:** Under $(M, K) \mapsto (M, 2K)$, the PFV equations $N(M)\,p = K$ and $K\cdot p = 0$ scale cleanly as $p \mapsto 2p$, $s_i \mapsto 2 s_i$, $Q_{\rm PFV} \mapsto 2 Q_{\rm PFV}$, $\tau \mapsto \tau / 2$, $g_s \mapsto 2 g_s$, while $|W_0|_{\rm DKM}$ is strictly invariant. On `KS_114_4_05`, `w[26]` ($Q=18$, $g_s=0.0709$) has such small tadpole and coupling that doubling $K$ lands `w[158]` squarely inside both $Q=36 \le 56.5$ and $g_s=0.1418 \le 0.25$ with `all_even_both = True` (and similarly `w[200]` from a $Q=22$ base).

---

## 2. Task `K2`: Smooth K3 $D_{152}$ & Cross-Geometry Lattice Progression

| Geometry & K3 Divisor | Surface Type | Zero-Flux Bulk Rank | $N_{O3}$ | K3–E3 Curves | $\mathrm{rk}(\Lambda_{\rm amb})$ | $\det(G)$ | SNF Tail | Discriminant $A$ | Nonzero Isotropic in $A$ | Strict Primitivity in $H^2(\mathrm{K3},\mathbb{Z})$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `KS_74_4_28` R69 $D_{96}$ | $\mathrm{Bl}_4(\mathrm{K3})$ | `69/73` | 54 | 15 (+4 $(-1)$-curves) | 12 (blowdown) | $-80$ | `[2, 40]` | $\mathbb{Z}_2\times\mathbb{Z}_{40}$ | $>0$ | Not square-free (index-2 test needed) |
| `KS_106_4_17` R19/30 $D_{140}$ | Smooth K3 | `105/105` | 62 | 19 $(-2)$-curves | 16 | $-24$ | `[2, 12]` | $\mathbb{Z}_2\times\mathbb{Z}_{12}$ | $q$-form checked | Index-2 check needed ($4\mid 24$) |
| **`KS_114_4_05` R20 $D_{152}$** | **Smooth K3** | **`113/113`** | **62** | **19 $(-2)$-curves** | **16** | **$-15$** | **`[15]`** | **$\mathbb{Z}_{15}$** | **`0 / 15`** | **UNCONDITIONAL ($15=3\times 5$ square-free, Nikulin margin `+5`)** |

All 19 K3–E3 intersections on $D_{152}$ (`[126, 127, 128, 129, 130, 134, 135, 136, 137, 138, 139, 140, 141, 142, 145, 148, 149, 150, 151]`) are smooth rational $(-2)$-curves; off-diagonal intersection entries are exclusively in $\{0, 1\}$ (24 pairs equal 1). The 16-ray basis (`126..148`) spans $\Lambda_{\rm amb}(D_{152})$ with 3 exact integral relations for rays `{149, 150, 151}`. Because $\Lambda_{\rm amb}$ is nondegenerate of rank 16, vanishing ambient chirality on all 19 K3–E3 intersections forces any ambient K3 gauge flux $\mathcal{F}_{\rm amb} \in \Lambda_{\rm amb}$ to vanish identically, whereas the rank-6 orthogonal complement $T = \Lambda_{\rm amb}^\perp \subset H^2(S_{\rm K3}, \mathbb{Z})$ of signature $(2,4)$ remains unobstructed for primitive non-ambient Noether–Lefschetz fluxes.

---

## 3. Task `K3`: Exact $R^*$, Stretched-Cone `E_134` Farkas Wall, & Live 226×226 BBHL SUGRA

- **Exact-`Fraction` Linear Equivalence Spreads:**
  - Full 113 bulk divisors: **$R^* = 181/28 \approx 6.4643$** (strong primal–dual certified; exact match to `B8d M2a`).
  - K3-disjoint 94 bulk divisors (69 rigid `E3` + 25 rigid `SO(8)`): **$R^* = 1$** (exact feasible witness with complementary divisor volumes $[0, 0, 0, 219]$).
- **Exact Positive-Integer Farkas Walls on Stretched CY3 Cone ($W_{\rm CY3} t_s \ge c\,\mathbf{1}$, 512 walls):**
  - Hirzebruch $\mathbb{F}_2$ divisor $E_{134}$ ($D_{134}^3 = 8$, base $D_{129}$, fiber $D_7$): quadratic identity $\tau_{134}^{(s)} = y(x + y)$ verified on all 6,441 monomial pairs. Exact Farkas duals give $x \ge 17 c$ (17 unit-weight CY3 Mori walls `[8, 14, 22, 23, 28, 31, 37, 38, 41, 47, 55, 114, 117, 288, 301, 364, 481]`) and $y \ge c$ (wall `494`), proving **$\tau_{134}^{(s)}(t_s) \ge 18 c^2$** globally on the stretched CY3 cone.
  - At $c=1$, the exact unrounded Einstein-frame volumes $\tau_{134}^{(E)} = 18/g_s$ and strictly outward-floored bounds are:
    - `all_even #1` 5-shell ($g_s = 0.14177106$): exact $\tau_{134}^{(E)} = 126.965263$ ($\ge \mathbf{126.96}$) $\implies$ exact $\log_{10} e^{2\pi \tau_{134}^{(E)}} = 346.456804$ ($\ge \mathbf{346.45}$ decades);
    - `all_even #1` covariant $D_\tau W = 0$ ($g_s = 0.14385075$): exact $\tau_{134}^{(E)} = 125.129693$ ($\ge \mathbf{125.12}$) $\implies$ exact $\log_{10} e^{2\pi \tau_{134}^{(E)}} = 341.447988$ ($\ge \mathbf{341.44}$ decades);
    - Smallest-$|W_0|$ (`w[208]`, $g_s = 0.07552206$): exact $\tau_{134}^{(E)} = 238.340949$ ($\ge \mathbf{238.34}$) $\implies$ exact $\log_{10} e^{2\pi \tau_{134}^{(E)}} = 650.373509$ ($\ge \mathbf{650.37}$ decades).
  - Independently, Hirzebruch $\mathbb{F}_2$ divisor $E_{110}$ (base $D_{114}$, fiber $D_{98}$) satisfies $\tau_{110}^{(s)}(t_s) \ge 3 c^2$ via 2 unit-weight base walls + 1 fiber wall.
- **Live 226×226 BBHL ($\chi=220$) AdS$_4$ SUGRA Critical Points (`all_even #1`, $g_s = 0.141771$, $|W_0| = 9.5573\times 10^{-6}$):**

| Point | $V_s$ | $V_E$ | $\epsilon_{\alpha'} = |\hat\xi|/(2 V_E)$ | $\max(\tau_s/N)$ | $\tau_{134}^{(E)}$ | $\log_{10}|A_{\max}|$ | $K_{i\bar\jmath}$ SPD | Tachyons / 226 | $\min M^2/H_{\rm AdS}^2$ | 50-digit FD Max Rel. Err |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CY3 Tip** | $2.096\times 10^6$ | $3.926\times 10^7$ | $1.272\times 10^{-7}$ | 8,754.6 | 229.24 | 168,494 (ray 149) | **YES** | **0 / 226** | $1.246\times 10^4$ | **`3.00e-21`** |
| **SLP Minimax** | $3.951\times 10^6$ | $7.402\times 10^7$ | $6.746\times 10^{-8}$ | 2,938.4 | 331.52 | 56,547 (ray 107) | **YES** | **0 / 226** | $1.325\times 10^4$ | **`4.19e-20`** |
| SLP (Smallest $|W_0|$) | $3.951\times 10^6$ | $1.904\times 10^8$ | $6.746\times 10^{-8}$ | 2,938.4 | 622.33 | 106,151 (ray 107) | **YES** | **0 / 226** | $4.727\times 10^4$ | (float64 check) |

---

## 4. Figure & Artifact Custody

![Wave 25 Lane B10 Audit Figure](figures/b10_ks114_r20_audit.png)

- **Frozen `D00` Gate (`6757ea07`, 0-byte immutable):**
  - `design_gate.json` (`78fa2efac3bed2cd…`), `verdict.py` (`69f6d15d0ee0ac5c…`), `test_gate.py` (`1da4a38a36a5c201…`)
  - `amendment_01.json`: strictly additive overrides for `b6b_amd01_handoff` (`394b4108…`, 3,240 B) and `b8d_handoff` (`e38d0071` `eccc170d…`, 6,434 B; `m2a_lin_equiv_all10.json` 0-byte unchanged); all **8/8** pinned upstream JSONs vendored hermetically under `inputs/upstream/` (verified offline with zero external scratch dependency).
- **Verification & Reproduction Commands (1-thread, zero remote spend):**
  ```bash
  nice -n 19 env PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B exploratory/wave25_B10_ks114_r20_smoothk3_l60/reproduce.py --check
  nice -n 19 env PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -I -B -m pytest -p no:cacheprovider -W error -q exploratory/wave25_B10_ks114_r20_smoothk3_l60/test_gate.py exploratory/wave25_B10_ks114_r20_smoothk3_l60/test_b10_full.py
  ```

---

## 5. Honest Scope & Open Caveats

1. **No Link 3 Full Pass or Link 4 Claim:** Although `KS_114_4_05 R20` resolves the `B8c C2` M-lattice `all_even_both` obstruction at $L=60$ with two LP-complete covariant-$D_\tau W=0$ weak-coupling champions, the exact 17-unit-weight Farkas wall on $E_{134}$ ($\tau_{134}^{(s)} \ge 18 c^2$) blocks $O(1)$-Pfaffian KKLT across the entire stretched CY3 Kähler cone of R20.
2. **Triangulation & Perturbative Control Scope:** K1 uses the canonical 16-cone torsion-free mirror FRST; omitted GV tails above $S_{\max}=13$ (verified `0.0` relative shift $S_{13}$ vs $S_{12}$ on 5-shell), higher-order worldsheet instanton / string-loop corrections to $K$, and flopped Kähler chambers outside R20 remain open.
3. **Unexplored Escape Routes:** Non-stretched Kähler chambers (`0 < c < 1` requiring explicit worldsheet instanton control), flop transitions out of R20, and alternative KKLT/LVS hierarchies decoupling $E_{134}$ remain open follow-up questions beyond B10's frozen gate.
