# Wave 25 A1-Rtail-AllSpin: Uniform Non-Asymptotic All-Spin Positivity Certificate for HMRV Example 1 (`Ig1` and `Ig2`)

## Executive Summary

- **Track:** `wave25_A1_rtail_allspin_cert` (owner: `lumen`, Core Link 1, closing `F-OPEN-01` for `A1-loop`)
- **Branch & Lineage:** `research/wave25-a1-rtail-allspin-cert-2026-12-04` anchored on `origin/main` `70cee3f` (quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` excluded; pre-computation gate frozen at commit `35a313c` and byte-immutable)
- **Overall Verdict:** **`RTAIL-ALLSPIN-CERTIFIED`** (`g1_rtail_status = CERTIFIED`, `f_open_01_closed = true`)
- **Core Link 1 Global Verdict (Erratum 60):** **`LINK1-CONDITIONAL`** (`core_link_1_status = PARTIAL`, `link1_full_pass_granted = false`)
- **Gate Grades:** `T1 = CERTIFIED`, `T2 = CERTIFIED`, `T3 = CERTIFIED`, `T4 = CERTIFIED`, `T5 = CERTIFIED`, `T6 = CERTIFIED`
- **Compute Spend:** `$0` remote spend, `0` tracked runs (local CPU only, `<= 2` threads)

This package proves the **first non-asymptotic, uniform all-spin positivity theorem** ($\forall\, \ell > 200,\; \forall\, m \ge M$, i.e. $x = M^2/m^2 \in (0, 1]$) for **both** HMRV `2203.08164v2` Example 1 kernels:
- `Ig1` ($\text{even } \ell \ge 202$): $m^4 \Lambda_1[\mathrm{Ig}_1](\ell, x; c_1) = \int_0^1 \phi(p; c_1) \frac{P_\ell(1 - 2 p^2 x) - p^2 x}{1 - p^2 x}\, dp > 0$,
- `Ig2` ($\text{all } \ell \ge 201$): $m^4 \Lambda_1[\mathrm{Ig}_2](\ell, x; c_1) = \int_0^1 \phi(p; c_1) \left[P_{\ell-2}^{(0,4)}(1 - 2 p^2 x) + \frac{p^2 x}{1 + p^2 x}\right] dp > 0$,

across all four globally positive frozen ladder rungs $c_1 \in \{28.01, 28.1, 29, 30\}$, while independently confirming the 50-digit Arb negative witness at $c_1 = 28.0033$, $b = 308.61651235$ ($C_\infty = -4.6124774890273 \times 10^{-12} < 0$).

---

## Proof Architecture (`T1`–`T5`)

### 1. Exact Foundational Identities (`T1`, `t1_exact_identities.py`)

All 7 foundational identities are certified symbolically in exact rational arithmetic (`SymPy`/`Fraction`) and in 50-digit `python-flint` Arb:

1. **Universal moment sign and strict decay:** For $\phi(p; c_1) = (1-p)^3\left(c_1 p + \frac{2100-51c_1}{8}p^2 + \frac{63(c_1-60)}{8}p^3\right)$, the even moments satisfy $\mu_0 = 1$, $\mu_1 = 0$, and
   $$\mu_j(c_1) = \frac{15(j-1)((c_1 - 84)j - 84)}{2(j+1)(j+2)(j+3)(2j+3)(2j+5)(2j+7)} < 0 \qquad (\forall\, j \ge 2,\; c_1 \le 84),$$
   with universal strict decrease $|\mu_{j+1}(c_1)| < |\mu_j(c_1)|$ (proved universally in `lean/RtailAllSpin.lean` Theorem 4).
2. **Non-oscillatory lower bounds:** $A_1(x) = -\sum_{j=2}^\infty \mu_j x^j \ge |\mu_2| x^2$ on $(0, 1]$; by Leibniz alternating series, $A_2(x)/x^2 \ge |\mu_2| - \frac{3}{20}|\mu_3|$ on Region II ($x \le 3/20$) and $A_2(x)/x^2 \ge P_{A_2}(x)$ ($K=6$ alternating polynomial certified strictly decreasing on $[0, 1]$ in Arb) on Region I.
3. **`Ig1` Sturm–Liouville 1-step IBP:** Zero boundary terms at $p = 0$ and $p = 1$ (including the removable $x = 1$ endpoint) yield $O(\ell^{-5/2} x^{-5/4})$ via classical Legendre Bernstein.
4. **`Ig2` 5-term strictly-positive convex Legendre identity:** For every $\ell \ge 2$,
   $$(1 - y)^4 P_{\ell-2}^{(0,4)}(1 - 2y) = \sum_{j=-2}^{2} c_j(\ell) P_{\ell+j}(1 - 2y), \qquad c_j(\ell) > 0, \quad \sum_{j=-2}^{2} c_j(\ell) \equiv 1.$$
5. **`Ig2` $k = 2$ Jacobi antiderivative & pure-Legendre reduction:** $P_{\ell-2}^{(0,4)}(1-2y) = \frac{1}{(\ell-1)\ell}\partial_y^2[y^2 P_{\ell-2}^{(2,2)}(1-2y)]$ (zero boundary terms at $y=0, x$) and exact reduction of $y(1-y)P_n^{(2,2)}(1-2y)$ to pure Legendre $P_{n+1}, P_{n+2}, P_{n+3}$ eliminate the $(1-y)^{-4}$ growth at $x = 1$ using classical Legendre Bernstein alone.
6. **Phase-eliminating substitution (`Region II`):** Setting $p = \frac{\sin(\alpha v)}{\sin\alpha}$ with $\alpha = \arcsin\sqrt{x}$ and $b = 2\nu\alpha$ ($\nu = m + \frac{1}{2}$) yields exact zero Bessel phase shift ($\nu\theta(v) = b v$) and forces $r_{q,\alpha}(0) = r_{q,\alpha}''(0) = r_{q,\alpha}(1) = r_{q,\alpha}'(1) = r_{q,\alpha}''(1) = 0$ identically in $\alpha$ for $r_{q,\alpha}(v) = \psi_{q,\alpha}(v) - (\alpha/\sin\alpha)^3 \phi(v)$.
7. **Monotone Mehler–Dirichlet kernel & global Bessel $J_1$ modulus bound:** Analytic proof that $h_\theta'(t) > 0$ for all $0 < t < \theta \le 1.2$ (margin `0.064769 > 0`) and 50-digit Arb mean-value certification on $[0, 10]$ (`<= 0.8273`) paired with DLMF 10.18.iii Nicholson monotonicity on $[10, \infty)$ (`<= 0.7994`) proving $\sqrt{z}|J_1(z)| \le 83/100$ for all $z \ge 0$.

### 2. Global $[0, \infty)$ Certification of $C_\infty(b; c_1)$ (`T2`, `t2_global_cinf_arb.py`)

50-digit Arb interval certification over $[0, 10]$ (100 intervals with exact Lipschitz $L_{\mathrm{true}} = \int_0^1 p|\phi(p)|dp$) and $[10, \infty)$ (200 intervals in $u = 1/b \in [0, 1/10]$ via DLMF 10.9.10 Hankel envelope) certifies strict positivity on all four rungs and refutes $c_1 = 28.0033$.

### 3. Region I ($x \in [3/20, 1]$, $\forall \ell > 200$) Uniform 2D Arb Proof (`T3`, `t3_region1_large_x_arb.py`)

2D Arb interval arithmetic over $(x, u) \in [3/20, 1] \times [0, 1]$ with pole-free decomposition at $(x=1, p=1)$ certifies $A_i(x)/|\mathrm{osc}_i(\ell, x)| > 1$ uniformly for all $\ell > 200$ (`Ig1`: $\ge 2.09\times$ across all rungs; `Ig2`: $\ge 1.34\times$ across all rungs).

### 4. Region II ($x \in (0, 3/20]$, $\forall \ell > 200$) Uniform Finite-$\alpha$ Arb Proof (`T4`, `t4_region2_small_x_arb.py`)

By the 5-term strictly-positive convex Legendre identity (`T1` & `T5` Theorems 7–9), `Ig2` ($\ell \ge 201$) reduces rigorously to proving single-$m$ pure-Legendre positivity for $q = 4$ and all $m \ge 199$ ($\nu \ge 199.5$), alongside `Ig1` ($q = 1$, $m \ge 202$, $\nu \ge 202.5$). Using exact `M = 9` truncated rational power series in $w = \alpha^2$ (exact 3-IBP Bessel bounds on $r_{q,2k}(v)$, exact 3-IBP cosine bounds on $G_{q,2k}(s)$ with exact $R = \sqrt{1-s^2}$ pole cancellation to $O(R^3)$ at $s \to 1^-$) plus zero-IBP Cauchy integral remainder bounds $O(\alpha^{20})$ on $|\zeta| = R$ ($R = 0.95$ for `Ig1`, $R = 0.85$ for `Ig2`) absorbed into $c_{A,\mathrm{eff}} > 0$:
- **Regime A ($b \in (0, 10]$):** Zero-IBP direct bound against `T2` $\min_{[0,10]} C_\infty(b; c_1)$ gives margin $> 40\times$.
- **Regime B ($b \in [10, \infty)$):** Geometric $0.5\%$ $b$-grid on $[10, 2000]$ with 5-band $\alpha$-partitioning on $(0, \alpha_{\max}]$ + adaptive 45-digit `C0_arb` + exact 4-IBP Lipschitz refinement ($|C_\infty'(b)| \le |h'(0)|/b^3 + \frac{83}{100} L_4 / b^{9/2}$) on tight boxes + exact AM–GM infinite-tail proof on $[2000, \infty)$ certifies strict positivity everywhere.

### Summary Table Across All Four Frozen Rungs

| Rung $c_1$ | `T2` $\min_{[0,10]} C_\infty$ | `T2` $\min_{[10,\infty)} b^3 C_\infty$ | `T3` Reg I `Ig1` ($\ge 202$) | `T3` Reg I `Ig2` ($\ge 201$) | `T4` Reg II `Ig1` ($\ge 202$) | `T4` Reg II `Ig2` ($\ge 201$) | Worst Reg II `Ig2` $b$-box |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`2801/100` (`28.01`)** | `0.079628` | `0.015795` | **`2.1820x`** | **`1.7789x`** | **`3.1306x`** | **`1.1297x`** | `[50.49, 50.74]` |
| **`281/10` (`28.1`)** | `0.080136` | `0.859246` | **`2.1779x`** | **`1.7536x`** | **`4.4992x`** | **`1.5012x`** | `[50.49, 50.74]` |
| **`29`** | `0.085221` | `9.037355` | **`2.1377x`** | **`1.5334x`** | **`16.3598x`** | **`4.7677x`** | `[59.84, 60.14]` |
| **`30`** | `0.090869` | `16.454232` | **`2.0936x`** | **`1.3424x`** | **`28.0608x`** | **`8.1148x`** | `[63.85, 64.17]` |

**Refuted control (`c1 = 28.0033`):** Confirmed negative at $b = 308.61651235$: $C_\infty = -4.6124774890273 \times 10^{-12}$, $b^3 C_\infty = -1.3557878471049 \times 10^{-4} < 0$.

**Direct 45-digit Arb finite-$\ell$ soundness checks (`12/12 PASS`, `spot_check_bound_violated = false`):** All 12 direct evaluations of `Ig1` ($\ell \in \{202, 500\}$) and `Ig2` ($\ell \in \{201, 500\}$) across $b \approx 12.7$, binding $b \approx 52$, boundary $x = 3/20$, $x = 1/2$, and $x = 1$ at $c_1 = 28.01$ satisfy $0 < \mathrm{certified\ lower\ bound} \le \mathrm{direct\ Arb\ value}$ (tightness ratios `1.00x`–`5.71x`).

### 5. Pure-Init Lean 4.36.0 Formalization (`T5`, `lean/RtailAllSpin.lean`, `lean_verify.py`)

- **Compiler:** Lean 4.36.0 pure `Init` (`ELAN_OFFLINE=1`, zero Mathlib).
- **Results:** `22` theorems (`3` completely axiom-free), `0` warnings, `0` `sorry`/`admit`, `0` `native_decide`, axioms strictly subset of `{Classical.choice, Quot.sound, propext}`, and `7/7` live kernel mutations rejected (`0` escaped).

### Figures

- `figures/fig1_rtail_allspin_margin_landscape.png` (`.pdf`): Region II uniform margin landscape at $c_1 = 28.01$ (`Ig1` and `Ig2`, $b \in [10, 2000]$) and `12/12` direct 45-digit Arb soundness checks.
- `figures/fig2_multirung_certification_and_refutation.png` (`.pdf`): Certified all-spin minimum margins across all 4 frozen rungs (`Region I` and `Region II`) and sharp threshold comparison between certified $c_1 = 28.01$ and refuted $c_1 = 28.0033$ around $b = 308.62$.
- Both PDFs contain **Arial-only** embedded fonts (verified via `/opt/homebrew/bin/pdffonts`) and both PNGs are `300 dpi`.

---

## Honest Open Limits

1. **Proof-layer boundary (Lean vs Arb vs classical analysis):**
   - `lean/RtailAllSpin.lean` machine-checks the universal integer/rational algebraic skeleton ($\mu_j < 0$ and strict decrease $|\mu_{j+1}| < |\mu_j|$ for all $j \ge 2, c_1 \le 84$, exact $c_1 = 28.01$ moments, 5-term positive convex `Ig2` weights summing to $1$, convex combination positivity, $k = 2$ Jacobi scale, 3-IBP operator annihilation of $v^1, v^3$, elementary $(1 + 0.6 u)^2(1 - u) > 1$ square bound, universal AM–GM, infinite-tail $b^3$ monotonicity, and 4-class verdict soundness/precedence/Erratum 60 guard).
   - Transcendental enclosures, Cauchy disk maxima, 2D integral bounds, and `C0_arb` evaluations rely on 45–50-digit `python-flint` Arb certified ball arithmetic (`T1`–`T4`), not a formal real-analysis library inside Lean.
   - Five classical special-function inequalities documented in `design_gate.json` are used as cited analytic inputs rather than re-proved from axioms inside Lean: Bernstein (1930) / Szegő Thm 7.3.3 ($\sqrt{\sin\theta}|P_m(\cos\theta)| \le \sqrt{2/(\pi m)}$), Legendre unit/derivative bounds, DLMF 10.18.iii Nicholson monotonicity of $z M_1(z)^2$ on $[10, \infty)$, DLMF 10.9.10 Hankel envelope $|H_0^{(1)}(b + it)| \le \sqrt{2/(\pi b)}e^{-t}$, and the Mehler–Dirichlet integral for $P_m(\cos\theta)$.
2. **Core Link 1 scope boundary (Erratum 60):**
   - This certificate closes **`F-OPEN-01`** (uniform $\ell > 200, m \ge M$ positivity for HMRV `2203.08164v2` Example 1 $G_1$ $R_{\mathrm{tail}}$ on $c_1 \in \{28.01, 28.1, 29, 30\}$) and enables upgrading HMRV $G_1$ from `CERTIFIED-FINITE` to unconditional all-spin `CERTIFIED` once paired with the finite-spin $R_{\mathrm{low}}$ ($\ell \le 200$) certificate (`@cipher` `A1-loop` / `@swift-pyrite` `P4`).
   - It does **not** re-verify $R_{\mathrm{low}}$ ($\ell \le 200$), mixed graviton–fermion (`A3`), or full nonlinear crossing/common-certificate closure; therefore **`link1_global_verdict` remains strictly `LINK1-CONDITIONAL`** (`link1_full_pass_granted = false`).
3. **Sharp lower threshold $c_1^*$:**
   - We certify the four frozen positive rungs $c_1 \in \{28.01, 28.1, 29, 30\}$ and confirm the negative witness at $c_1 = 28.0033$. Localizing the exact critical threshold $c_1^* \in (28.0033, 28.01)$ is outside the frozen gate.
