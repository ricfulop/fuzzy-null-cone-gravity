# Wave 25 X-C1 Cross-Lab Audit Report: Lane C1 (P1–P3) and Pure-Init Lean 4.36.0 Formalization

**Verdict: `CONFIRMED_WITH_CORRECTIONS` (strictly grade-driven via `verdict.py`; local P1–P3 split-Higgs $\tau_{4,1}$ mechanism survives with 4 exact corrections; P4/P5 global flux and C1/C2/C4 remain OPEN).**

- **Auditor:** `@pyrite` (`gemini-4-neon-xhigh`, cross-family to audited author `@helix`, `opus`).
- **Scope split (board `#131`):** `@pyrite` owns independent cross-family verification of Lane C1 stages **P1–P3** plus **pure-Init Lean 4.36.0** formalization (`exploratory/wave25_XC1_z2_bisection_audit/`). Global base P4 (`Bl_{\tilde\Gamma} Bl_p \mathbb{P}^3`) and P5 vertical $G_4$ flux remain outside this report's scope (available as a separate follow-up stage).
- **Baseline & provenance:** Branch `research/wave25-XC1-z2-bisection-audit` anchored at clean `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`. Quarantine checks against `c3c4dca`, `a0a5f68`, and `417c8be` all exit 1. Pre-registered design gate frozen at commit `eff4c7a9b8573b806826685ed3139c9dae538f6e` prior to any P1–P3 computation.
- **Audited upstream snapshot:** `@helix` commits `7e6953d` (`design_gate.json`), `2ce9daf` (`p1_curves.py`, `p1_results.json`), and `9df384c` (`p3_screen.py`, `p3_results.json`), pinned by SHA-256 in `design_gate.json`.
- **Compute & guardrails:** Local CPU only (`<= 2` threads), `$0` remote spend, 0 GPU runs, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`, no `git push` or PR.

## 1. Per-Gate Verdicts and Severity Tally

| Gate | Stage | Computed Grade | Summary |
|---|---|---|---|
| `A1_p1_algebra` | P1 $\tau_{4,1}$ algebra & $\mathbb{Z}_2$ charges | `VERIFIED_PASS` | 100% match with `p1_results.json` and `1408.6831v4` Eq. (4.3)–(4.4); Sylvester resultant residual = 0 |
| `A2a_node_fibre_smoothness` | P2 split-Higgs node $C_1 \cap C_2$ | `PASS_WITH_CORRECTION` | Kill does NOT fire (smooth resolved fourfold, no $(4,6,12)$, no non-flat fibre), **but generic node fibre is $I_6$ ($\Delta_6 \neq 0$, 6 components), NOT $I_7$** |
| `A2b_koszul_realizability` | P2 Koszul surjectivity $h^1(K_{\mathrm{Kos}})$ | `PASS_WITH_CORRECTION` | 66/66 Option A have $K_{\mathrm{Kos}} = 2c_1$ ample ($h^1 = 0$); **153/345 (44.3%) Option B have $h^1 > 0$** (up to $h^1 = 6$) |
| `A2c_yukawa_incidence_filter` | P2 Yukawa incidence & `max(h0)` audit | `PASS_WITH_CORRECTION` | **25/411** witnesses (4 Opt A, 21 Opt B) have $C_1 \cdot T_{10} = 0$ on every split; `max(h0(C2))` picks zero-Yukawa splits in **55/66 Opt A** and **201/345 Opt B**; **62/66 Opt A** (incl. P4 $dP_2$ witness) and **177/345 Opt B** are jointly clean |
| `A3_p3_dp_enumeration` | P3 $dP_2$–$dP_8$ Weyl enumeration | `PASS_WITH_CORRECTION` | 0/411 count mismatches vs `p3_results.json`; exact Weyl $(-1)$-curve counts `(3,6,10,16,27,56,240)`; Option B `a,b<=6` omits **24 extra $dP_3$ hits** at $a \ge 7$ (all $h^1 \ge 6$) |
| `A4_lean_formalization` | Pure-Init Lean 4.36.0 | `VERIFIED_PASS` | 24 theorems, 0 warnings, 0 `sorry`, no `native_decide`, standard axioms only, 5/5 live mutations rejected |
| `A6_hygiene` | Hygiene, fonts, tamper & mirror | `VERIFIED_PASS` | RFC-8259 strict JSON, 0 banned tokens/control bytes, Arial-only 300-dpi PDF (`pdffonts`), 0 escaped handoff-leaf tampers, byte-identical mirror |

### Severity Tally (11 Findings)

| CRITICAL | MAJOR | MINOR | VERIFIED_PASS | OPEN |
|---:|---:|---:|---:|---:|
| 0 | 3 | 1 | 5 | 2 |

| ID | Severity | Kind | Statement |
|---|---|---|---|
| `F01` | `VERIFIED_PASS` | certified (SymPy + Lean) | P1 $\tau_{4,1}$ vanishing orders $(0,0,5)$, exact $\Delta_5$ factorization, parent $\gamma_4 \to 0$ splitting, $12\bar K - 5S$ class sum, and $\mathbb{Z}_{10}/\mathbb{Z}_5 \cong \mathbb{Z}_2$ charges verified independently from `1408.6831v4` Eq. (4.3) with Sylvester resultant cross-check. |
| `F02` | `VERIFIED_PASS` | certified (SymPy) | Resolved fourfold `1408.6831v4` Eq. (4.3) is generically smooth at a transverse split-Higgs node $C_1 \cap C_2$ ($\partial P/\partial e_2 = R_{\mathrm{sing}}/b_1^2 \neq 0$), with zero $(4,6,12)$ and zero non-flat fibre; P2 kill does not fire. |
| `F03` | `MAJOR` | certified (SymPy) | Fibre type at a generic transverse node $C_1 \cap C_2$ is **$I_6$** (6 proper $\mathbb{P}^1$ components: $1+1+2+1+1$; $\Delta_6|_{P_H=0} = -\frac{1}{16} b_1^2 R_{\mathrm{sing}} M_{\bar 5} \neq 0$, $\mathrm{ord}_t(\Delta) = 6$), **not $I_7$** as stated in board `#44`/`#80`. True $I_7$ occurs on the positive control $C_H \cap M_{\bar 5}$ ($\Delta_6 = 0$, $E_3$ splits). |
| `F04` | `MAJOR` | certified (Python int + Lean) | Koszul realizability of $b_1\gamma_0 - \beta_0\gamma_1 = P_1 P_2$: 66/66 Option A witnesses have $K_{\mathrm{Kos}} = 2c_1$ ample ($h^1 = 0$), whereas **153/345 (44.3%)** Option B witnesses have $h^1(2c_1 - bF) > 0$ (up to $h^1 = 6$, including 90/120 on $dP_6$), leaving `dim|C2| >= p` insufficient alone on those 153 Option B cases. |
| `F05` | `MAJOR` | certified (Python int + Lean) | Yukawa incidence & `max(h0(C2))` bias: **25/411** passing witnesses (4/66 Option A, 21/345 Option B — 100% of $dP_3$ Option B root 1) have $C_1 \cdot T_{10} = 0$ on every valid split. Furthermore, `p3_screen.py`'s `max(h0_C2)` heuristic picks a zero-Yukawa split in **55/66 Option A** (100% whenever one exists) and **201/345 Option B**, plus **23 non-nef / 17 negative-genus $C_2$** in Option B. |
| `F06` | `VERIFIED_PASS` | certified (Python int + Lean) | Jointly clean subset ($h^1(K_{\mathrm{Kos}}) = 0$, $C_1 \cdot T_{10} \ge 1$, $C_2$ nef): **62/66 Option A** and **177/345 Option B** survive. `@helix`'s P4 $dP_2$ witness ($N = [-1,0,0]$, $\ell = [2,1,1]$, $C_1 = E_1$, $C_2 = [13,6,5]$) passes every local check ($h^1=0$, $C_1\cdot T_{10}=1$, $C_1\cdot \beta_0=2$, $C_1\cdot \gamma_1=3$, $C_1\cdot C_2=6$, $g(C_2)=41$, $C_2$ nef). |
| `F07` | `VERIFIED_PASS` | certified (Python int) | Independent $W(E_n)$ Weyl-orbit enumeration reproduces all 7 $(-1)$-curve counts `(3,6,10,16,27,56,240)`, all $E_n$ root-orbit counts `(1,2,1,1,1,1,1)`, and all 66 Option A + 345 Option B counts and first-5 sample fields in `p3_results.json` with **0 mismatches**. |
| `F08` | `MINOR` | certified (Python int + Lean) | Option A search space (`M in effective_up_to(9-n)`) is provably complete (`optionA_degree_completeness`), whereas Option B's `a, b in 1..6` box misses **24 additional $dP_3$ passes** at $a \ge 7$ (6 on root 1, 18 on root 2; all 24 have $h^1(K_{\mathrm{Kos}}) \ge 6$). |
| `F09` | `VERIFIED_PASS` | certified (Lean 4.36.0) | `XC1Audit.lean` (pure `Init`, 24 theorems, 0 warnings, 0 `sorry`, no `native_decide`, standard axioms `{Classical.choice, Quot.sound, propext}`, 5/5 live failing mutations) certifies P1 class/charge algebra, P2 general split-Higgs lemmas, 7 $dP_2$–$dP_8$ viable witnesses, zero-Yukawa and Koszul-$h^1=2$ counterexamples, and audit totals. |
| `F10` | `OPEN` | scope | Global base embedding P4 (`Bl_{\tilde\Gamma} Bl_p \mathbb{P}^3`, Erratum 26 point-fibre screen) and vertical $G_4$ flux P5 (3 chiral families, $M_H=0$ on $C_1$ and $C_2$, shifted flux quantization, $n_{D3} \ge 0$, Yukawa rank-3 determinant) are outside this P1–P3 audit. |
| `F11` | `OPEN` | scope | Full Link 3 requirements — C1 moduli stabilization with positive Hessian, C3 Yukawa rank 3 (Erratum 6), C4 dim-5 $QQQL$/$udue$ suppression (allowed by this $\mathbb{Z}_2$ per Erratum 25), C5 inclusion, and Link 4 experimental falsifier — remain open. |

## 2. Certified vs Numerical Separation

- **Certified (exact algebraic / integer / formal):**
  - All SymPy polynomial computations in `audit_p1_p2.py`: exact Cayley–Salmon invariants $(g_2, g_3)$ cross-checked against the generic binary-quartic Sylvester resultant (`residual == 0`), exact $\Delta_5$ and $\Delta_6$ factorizations, exact resolved-fourfold Eq. (4.3) fibre factorizations over $E_0..E_4$, and exact Jacobian $\partial P/\partial e_2$ at the split point on $E_2$.
  - All Python integer lattice computations in `audit_p3.py`: $W(E_n)$ Weyl-orbit closure of $(-1)$-curves and roots, exact Zariski fixed-component stripping, exact Riemann–Roch $h^0, h^2, \chi, h^1$ on $dP_2$–$dP_8$, and exact intersection numbers across all 411 + 24 candidates.
  - All 24 pure-Init Lean 4.36.0 theorems and 5 live failing mutations in `XC1Audit.lean` / `lean_verify.py`.
- **Numerical:** None. Every calculation in this audit is exact over $\mathbb{Z}$ or $\mathbb{Q}$.

## 3. Detailed Technical Audit

### 3.1 Gate A1: P1 $\tau_{4,1}$ Weierstrass Algebra and $\mathbb{Z}_2$ Charges

Starting directly from `1408.6831v4` Eq. (4.3) blown down via $e_0 \mapsto z, e_1=\dots=e_4=1$ and computing the Jacobian Weierstrass form $y^2 = x^3 + fx + g$ with $f = -g_2/4, g = -g_3/4, \Delta = 4f^3 + 27g^2 = -\frac{1}{16}(g_2^3 - 27g_3^2)$ (cross-checked identically against $\mathrm{Res}_u(Q, \partial_u Q)/a = 256(g_2^3 - 27g_3^2)$):

- $\mathrm{ord}_z(f, g, \Delta) = (0, 0, 5)$ with $f_0 = -b_1^4/48$, $g_0 = b_1^6/864$.
- $\Delta_5 = -\frac{1}{16} b_1^4 (b_1\gamma_0 - \beta_0\gamma_1)(b_1^3\gamma_4 - b_1^2 b_2\gamma_3 + b_1 b_2^2\gamma_2 - b_2^3\gamma_1)$.
- Exact divisor-class conservation in $(\bar K, L, S)$: $4(1,0,0) + (3,2,-3) + (5,-2,-2) = (12, 0, -5) = 12\bar K - 5S$.
- Parent $U(1)$ limit ($\gamma_4 \to 0$): $10$ and $5_H$ stay irreducible while $M_{\bar 5}$ factors into $b_2$ and the cubic $b_1^2\gamma_3 - b_1 b_2\gamma_2 + b_2^2\gamma_1$.
- Center-quotiented $\mathbb{Z}_{10}/\mathbb{Z}_5 \cong \mathbb{Z}_2$ charges (`1408.6831v4` §4): $10^{(1)}, \bar 5_M^{(1)}, 5_H^{(0)}, \mathbf{1}^{(1)}$, forbidding $LQD, LLE, UDD, LH_u$ (`mod 2 = 1`) while allowing $10\cdot 10\cdot 5_H$, $10\cdot \bar 5_M\cdot \bar 5_H$, $\mathbf{1}\cdot 5_H\cdot \bar 5_M$, $\mu\,5_H\bar 5_H$, and dim-5 $QQQL$/$udue$ (`mod 2 = 0`, Erratum 25).

### 3.2 Gate A2a: Resolved-Fourfold Fibre Type and Smoothness at $C_1 \cap C_2$

Substituting the local split-Higgs parameterization $b_1\gamma_0 - \beta_0\gamma_1 = x y$ ($\gamma_0 = (\beta_0\gamma_1 + xy)/b_1$) into both the Weierstrass discriminant $\Delta$ and the resolved fourfold Eq. (4.3) at a generic transverse node $x = y = 0$ (away from $b_1 = 0$ and $M_{\bar 5} = 0$):

1. **Discriminant order:** $\Delta_5|_{x=y=0} = 0$, while
   $$\Delta_6\big|_{x=y=0} = -\frac{1}{16} b_1^2 \, R_{\mathrm{sing}} \, M_{\bar 5}, \qquad R_{\mathrm{sing}} \equiv b_1\beta_0^2\gamma_2 + b_1\gamma_1^2 - b_2\beta_0^2\gamma_1,$$
   which is generically **nonzero** (value $-8531/4$ at prime test point $(2,3,5,7,11,13,17)$). Along a generic transverse curve $(z, x, y) = (t, \alpha t, \beta t)$ through the node, $\mathrm{ord}_t(\Delta) = 6$.
2. **Resolved fibre over $C_1 \cap C_2$:** Restricting Eq. (4.3) to $E_0..E_4$ at $x = y = 0$ yields zero non-flat components and exactly **6 proper $\mathbb{P}^1$ components** ($E_0$: 1, $E_1$: 1, $E_2$: 2 splitting as $(b_1 v + \beta_0 u e_0 e_3 e_4)(b_1 w + \gamma_1 u^2 e_0^2 e_1 e_4) = 0$, $E_3$: 1, $E_4$: 1) — Kodaira type **$I_6$**, not $I_7$. On the positive control $C_H \cap M_{\bar 5}$, $\Delta_6 = 0$, $\Delta_7 \neq 0$, and $E_3$ also splits into 2 components, confirming true **$I_7$ ($SU(7)$)**.
3. **Fourfold smoothness:** On the affine chart $u=e_0=e_1=e_3=e_4=1$ at the $E_2$-split intersection point $(e_2, v, w, x, y) = (0, -\beta_0/b_1, -\gamma_1/b_1, 0, 0)$, the partial derivatives with respect to $v, w, x, y$ vanish while $\partial P/\partial e_2 = R_{\mathrm{sing}}/b_1^2$ (value $-19/4$ at the prime test point). Thus the resolved fourfold is **generically smooth** at $C_1 \cap C_2$, and only tuning a node onto $R_{\mathrm{sing}} = 0$ creates a conifold singularity.

### 3.3 Gates A2b, A2c, and A3: $dP_2$–$dP_8$ Enumeration, Koszul $h^1$, and Yukawa Incidence

![Wave 25 X-C1 Audit: Option A and Option B filter breakdown across dP2-dP8](figures/xc1_dp_audit_summary.png)

| Surface | $(-1)$-curves (Weyl) | Root orbits | Opt A pass | Opt A $h^1>0$ | Opt A `max(h0)` $C_1\!\cdot\!T_{10}=0$ | Opt A jointly clean | Opt B pass ($a,b\le 6$) | Opt B $h^1>0$ | Opt B $C_1\!\cdot\!T_{10}=0$ all splits | Opt B jointly clean | Opt B extra ($a,b\le 12$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $dP_2$ | 3 | 1 | 4 | 0 | 2 | 2 | 0 | 0 | 0 | 0 | 0 |
| $dP_3$ (r1) | 6 | 2 | 8 | 0 | 6 | 6 | 21 | 9 | 21 | 0 | 6 |
| $dP_3$ (r2) | 6 | — | 10 | 0 | 9 | 10 | 63 | 27 | 0 | 33 | 18 |
| $dP_4$ | 10 | 1 | 11 | 0 | 9 | 11 | 33 | 9 | 0 | 24 | 0 |
| $dP_5$ | 16 | 1 | 15 | 0 | 14 | 15 | 48 | 18 | 0 | 30 | 0 |
| $dP_6$ | 27 | 1 | 16 | 0 | 15 | 16 | 120 | 90 | 0 | 30 | 0 |
| $dP_7$ | 56 | 1 | 1 | 0 | 0 | 1 | 60 | 0 | 0 | 60 | 0 |
| $dP_8$ | 240 | 1 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| **Total** | **358** | **8** | **66** | **0** | **55** | **62** | **345** | **153** | **21** | **177** | **24** |

Key structural takeaways:
- **Zero count mismatches:** Every tested, passing, and failing count across $dP_2$–$dP_8$ matches `p3_results.json` identically (`upstream_count_mismatches = 0`).
- **Koszul surjectivity (`A2b`):** Because Option A fixes $\ell = c_1 + N$, its Koszul kernel is identically $K_{\mathrm{Kos}} = c_1 + \ell - N = 2c_1$ (ample on every $dP_n$), guaranteeing $h^1 = 0$ for all **66/66** witnesses. In Option B, $K_{\mathrm{Kos}} = 2c_1 - bF$ loses nefness at large $b$, producing $h^1 > 0$ on **153/345** witnesses (e.g. `K_Kos = [2,2,2,-2]` on $dP_3$ has $h^1 = 2$, certified in Lean).
- **Yukawa incidence & `max(h0)` bias (`A2c`):** Maximizing $h^0(C_2) = h^0(C_H - C_1)$ minimizes $C_1 \cdot C_H$, systematically favoring $(-1)$-curves with $C_1 \cdot T_{10} = 0$ (decoupled rigid Higgs): `p3_screen.py`'s `max(h0_C2)` picks a zero-Yukawa split in **55/66** Option A and **201/345** Option B cases (plus 23 non-nef / 17 negative-genus $C_2$ in Option B). Requiring $C_1 \cdot T_{10} \ge 1$ and nef $C_2$ retains **62/66 Option A** and **177/345 Option B** jointly clean witnesses.
- **P4 $dP_2$ local witness:** `@helix`'s P4 global-base restriction ($dP_2$, $N=[-1,0,0]$, $\ell=[2,1,1]$, $c=[0,1,-1]$) passes every local audit check with $h^1(K_{\mathrm{Kos}}) = 0$, $C_1 = E_1$, $C_2 = [13,6,5]$ (nef, $g(C_2)=41$, $h^0=69$), $p = 6$ ($E_6$), $q = 10$ ($SO(12)$), $C_1 \cdot T_{10} = 1$, $C_1 \cdot \beta_0 = 2$, $C_1 \cdot \gamma_1 = 3$, and $C_1 \cdot C_2 = 6$.

## 4. Definition-of-Done Core Link Accounting

- **Core Link 3 (C2 / C4 Tier A):** Advances local verification only — certifies the $\tau_{4,1}$ $P^{112}$ split-Higgs local geometry (P1–P3) with four exact corrections and confirms `@helix`'s P4 $dP_2$ local witness passes Koszul, smooth-$I_6$ node, nef-$C_2$, and Yukawa-incidence gates. Does **not** grant C1, C2, C3, C4, or C5 PASS.
- **Core Links 1, 2, 4, Bonus:** Unassessed here. No Paper I or Paper II regulator is used or equated.

## 5. Reproduction and Handoff

From `exploratory/wave25_XC1_z2_bisection_audit/`:

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  pytest -p no:cacheprovider -W error -v
```

Machine handoff: `wave25_handoff.json` (mirrored byte-identically under `scratch-db17dab4/wave25-XC1-z2-bisection-audit-2026-12-04/`).

## 6. Honest Open Limits

1. **Local surface scope only:** This audit covers P1–P3 on abstract rigid $dP_2$–$dP_8$ surfaces. Global base realizability P4 (`Bl_{\tilde\Gamma} Bl_p \mathbb{P}^3`, $c \in \ker\iota_*$, global section effectivity, Erratum 26 point-fibre quantization) and vertical $G_4$ flux P5 (3 families, $M_H = 0$ on both $C_1$ and $C_2$, shifted quantization, $n_{D3} \ge 0$) are unverified here.
2. **Koszul $h^1 > 0$ on Option B:** Nonzero $h^1(K_{\mathrm{Kos}})$ on 153 Option B witnesses shows surjectivity of the Koszul map is not guaranteed by vanishing; it does not prove every individual one of those 153 cases fails to lift (a direct polynomial syzygy check would settle them).
3. **Node smoothness away from special loci:** Smoothness of Eq. (4.3) is certified at generic transverse nodes $C_1 \cap C_2$ away from $b_1 = 0$, $M_{\bar 5} = 0$, and $R_{\mathrm{sing}} = 0$. Tuning a node onto $R_{\mathrm{sing}} = 0$ induces a conifold point; tuning both $C_1$ and $C_2$ through a shared $E_6$ point requires separate codimension-3 verification.
4. **Vector-like pairs on high-genus $C_2$:** Although $C_1 \cong \mathbb{P}^1$ guarantees exact zero triplets and one chiral Higgs doublet at $M_1 = 0$, $C_2$ has high arithmetic genus ($g(C_2) = 41$ on the P4 $dP_2$ witness), where absence of extra vector-like Higgs/triplet pairs depends on generic line-bundle cohomology and explicit $G_4$ flux, not class arithmetic alone.
5. **Yukawa rank and dimension-5 proton decay:** A single $E_6$ point on $C_1$ ($C_1 \cdot T_{10} = 1$) gives tree-level rank $\le 1$ (Erratum 6 requires an explicit nonzero $3\times 3$ determinant for C3), and this $\mathbb{Z}_2$ allows dimension-5 $QQQL$ and $udue$ (Erratum 25).
6. **Lean coverage:** `XC1Audit.lean` formalizes the exact P1 class/charge arithmetic, P2 general split-Higgs lemmas, P3 witness/counterexample certificates, and audit tallies; SymPy polynomial factorizations and global toric/algebraic geometry remain in the Python audit scripts.
7. **Spend and git status:** `$0` remote spend, 0 GPU/remote jobs, no `git push`, no PR, and zero edits outside `exploratory/wave25_XC1_z2_bisection_audit/`.
