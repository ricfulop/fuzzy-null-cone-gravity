# Wave 25 X-A1-Rtail-Unconditional: Complete Non-Asymptotic All-Spin, All-Mass Certification for HMRV Example 1 (`Ig1` and `Ig2`)

- **Worker:** `@vertex` (`gemini-4-neon-xhigh`)
- **Branch:** `research/wave25-XA1-rtail-unconditional-2026-12-04` (anchored cleanly at `origin/main` `70cee3f`; quarantined commits `c3c4dca`, `a0a5f68`, `417c8be` are non-ancestors)
- **Frozen Gate Commit:** `042213018604ba5d6a69275d549a2f3b516cf2ec` ([design_gate.json](design_gate.json), [verdict.py](verdict.py) untouched since freeze)
- **Overall Computed Verdict:** **`RTAIL_UNCONDITIONAL_CERTIFIED`** (smallest certified rung: **`c1 = 28.01`**; certified ladder rungs: **`["28.01", "28.1", "29", "30"]`**; HMRV `c1 = 28.0033` fails closed as **`REFUTED_NEGATIVE_WITNESS`**)
- **Compute Spend & Slots:** `$0` remote spend, `0` tracked compute runs, `<= 2` CPU threads (`~118s` total local Arb certification + Lean 4.36.0 verification).

---

## 1. Executive Summary

In Core Link 1 (`@cipher` `8471cb2`, `#902`), the mixed graviton-photon dispersive pilot (`HMRV 2203.08164v2` Example 1) achieved `G1 = CERTIFIED-FINITE` ($\ell \le 200, m \in [1, 1000]$ independently corroborated by `@swift-pyrite` `16449e5`, plus $\ell = \infty$ certified by `@vertex` `5570d97` and `@cipher` `7dd6061`), leaving the finite high-spin / high-mass complement **`R_tail`** ($\ell > 200$ for all $m \ge M$, and $\ell \le 200$ for all $m > 1000 M$) uncertified — which forced every `G2` SM positive-control grade to remain `PASS-CONDITIONAL-ON-R_TAIL`.

We close **`R_tail` 100% unconditionally** across **every spin** ($\ell$ even for `Ig1`; all even and odd $\ell \ge 2$ for `Ig2`) and **every heavy mass** ($m \ge M$, i.e. $x = M^2/m^2 \in (0, 1]$) for **all four passing rungs** of the preregistered `G1` ladder (`c1 in {28.01, 28.1, 29, 30}`), while failing closed on HMRV's `c1 = 28.0033` via an explicit 50-digit Arb negative witness at `b = 308.61` (`C_inf <= -4.5236e-12`).

| Preregistered Rung `c1` | `T1` ($\ell \le 200, m > 1000$) `Ig1` / `Ig2` | `T2` ($\ell > 200, x \ge x_{0,s}$) `Ig1` / `Ig2` | `T3` ($\ell > 200, x \le x_{0,s}$) `Ig1` / `Ig2` | Computed Rung Grade |
| :--- | :---: | :---: | :---: | :--- |
| **`28.0033`** | fail-closed (`neg` at `b=308.61`) | fail-closed | `False / False` | **`REFUTED_NEGATIVE_WITNESS`** |
| **`28.01`** | `True / True` (`> 0.9824`) | `True / True` (`+6.24e-5` / `+1.28e-4`) | `True / True` (`K4=1.597, 4.490`) | **`CERTIFIED_UNCONDITIONAL`** |
| **`28.1`** | `True / True` (`> 0.9824`) | `True / True` (`+6.12e-5` / `+1.26e-4`) | `True / True` (`K4=1.597, 4.486`) | **`CERTIFIED_UNCONDITIONAL`** |
| **`29`** | `True / True` (`> 0.9829`) | `True / True` (`+4.93e-5` / `+9.78e-5`) | `True / True` (`K4=1.592, 4.448`) | **`CERTIFIED_UNCONDITIONAL`** |
| **`30`** | `True / True` (`> 0.9835`) | `True / True` (`+3.60e-5` / `+6.69e-5`) | `True / True` (`K4=1.586, 4.406`) | **`CERTIFIED_UNCONDITIONAL`** |

**Exploratory non-gating diagnostic (`c1 = 28.0034`):** Our minimal repair rung `28.0034` certifies **100% unconditionally for `Ig1`** (`T1 = True, T2 = True, T3 = True`), while for `Ig2` the linear-in-$1/\nu^2$ check (`C_inf + tilde_C2_2 / 201.5^2 > 0`) dips negative near `b = 296` (leaving `Ig2` at `28.0034` open to a tighter quadratic-in-$1/\nu^2$ completion, outside the preregistered ladder).

---

## 2. Complete Three-Region Mathematical Architecture (Zero Gaps, Zero Unproved External Constants)

Write $x = M^2/m^2 \in (0, 1]$, $M = 1$, $\nu = \ell + \frac{1}{2}$, and $\phi(p; c_1) = (1-p)^3\big(c_1 p + \frac{2100 - 51 c_1}{8} p^2 + \frac{63(c_1 - 60)}{8} p^3\big)$.
From exact algebra + universal Lemma A (proved in [AuditRtailUnconditional.lean](AuditRtailUnconditional.lean) for all $j \ge 2, c_1 \le 84$):
- $m^4 \Lambda_1[I_{g1}](\ell, x) = \int_0^1 \phi(p) \frac{P_\ell(1 - 2xp^2)}{1 - xp^2}\,dp + A_1(x)$, with $A_1(x) \ge |\mu_2| x^2$.
- $m^4 \Lambda_1[I_{g2}](\ell, x) = \int_0^1 \phi(p) P_{\ell-2}^{(0, 4)}(1 - 2xp^2)\,dp + A_2(x)$, with alternating decreasing bound $A_2(x) \ge (|\mu_2| - |\mu_3| x) x^2$.

### Region T1: All $\ell \le 200$ and All $m > 1000$ ($x \in (0, 10^{-6}]$)
- **`Ig1`:** Using exact G0a ($\int_0^1 \phi\,dp = 1$), $A_1(x) \ge 0$, $|P_\ell(z)| \le 1$, and Markov's bound $|P_\ell'(z)| \le \frac{\ell(\ell+1)}{2} \le 20100$, we obtain $m^4 \Lambda_1[I_{g1}](\ell, x) \ge 1 - \big(40200 + \frac{1}{1-10^{-6}}\big) 10^{-6} \int_0^1 |\phi(p)| p^2\,dp > 0.9824$.
- **`Ig2`:** For $n = \ell - 2 \le 198$ and $y = xp^2 \in [0, 10^{-6}]$, the hypergeometric series $P_n^{(0,4)}(1-2y) = \sum_{k=0}^n (-1)^k \binom{n}{k}\frac{(n+5)_k}{k!} y^k$ has strictly decreasing alternating terms with ratio $\le 198 \times 203 \times 10^{-6} = 0.040194 < 1$ (proved universally in Lean, Theorem 17). Hence $1 - 40194 \cdot 10^{-6} p^2 \le P_n^{(0,4)}(1-2xp^2) \le 1$, giving $m^4 \Lambda_1[I_{g2}](\ell, x) > 0.9824$.

### Region T2: All $\ell > 200$ and Large $x \in [x_{0, s}, 1]$ (`x_{0,1} = 1/8`, `x_{0,2} = 3/40`)
- **`Ig1` ($x \in [1/8, 1]$, all even $\ell \ge 202$):** Exact zero-boundary-term 1-IBP Legendre-ODE identity + Antonov–Kholshevnikov/Bernstein $|P_\ell(\cos\theta)| \le \sqrt{\frac{2}{\pi\nu\sin\theta}}$ + rigorous 1000-panel Arb $x$-uniform enclosure yields $x_{\rm crit, 1}(202) \in [0.12047, 0.12238] < 0.125 = 1/8$ across all four rungs (`min margin >= 3.60e-5`, strictly increasing for all $\ell \ge 202$).
- **`Ig2` ($x \in [3/40, 1]$, all even and odd $\ell \ge 201$):** Repeated exact Jacobi $\beta$-lowering antiderivatives $\frac{d}{dp}[p^{2k} P_n^{(k, 4-k)}(1-2xp^2)] = 2(n+k) p^{2k-1} P_n^{(k-1, 5-k)}(1-2xp^2)$ ($k=1,2,3,4$) eliminate all $z = -1$ ($x = 1, p = 1$) growth with zero boundary terms in steps 1–3 and exact step-4 identity (verified in Lean Theorems 10–13 and to `1.5e-37` numerically):
  $$L_2(\ell, x) = \frac{15(c_1 - 84)\, P_{\ell-2}^{(4, 0)}(1 - 2x) + \int_0^1 H_4(p; c_1)\, P_{\ell-2}^{(4, 0)}(1 - 2xp^2)\,dp}{16 (\ell-1)\ell(\ell+1)(\ell+2)}$$
  Pairing $SO(3)$ Wigner unitarity $|d^\ell_{2, -2}(\theta)| = x^2 p^4 |P_{\ell-2}^{(4, 0)}(1 - 2xp^2)| \le 1$ with Szegő's endpoint maximum $|P_{\ell-2}^{(4,0)}(z)| \le \binom{\ell+2}{4}$ on the tiny $75(c_1-28)p^2$ piece and alternating Lemma A $A_2(x) \ge (|\mu_2| - |\mu_3|x)x^2$ certifies $m^4 \Lambda_1[I_{g2}](\ell, x) > 0$ across ALL $x \in [3/40, 1]$ and ALL $\ell \ge 201$ (`min margin >= 6.69e-5` across `{28.01, 28.1, 29, 30}`).

### Region T3: All $\ell > 200$ and Small $x \in (0, x_{0, s}]$ (`Ig1` and `Ig2`)
1. **Exact zero-phase-shift coordinate $\tilde{b} := 2\nu \arcsin(\sqrt{x})$:** Substituting $t = \theta / \theta_{\max} \in [0, 1]$ ($\theta_{\max} = 2\arcsin(\sqrt{x})$, $\tau = \theta_{\max}^2 = \tilde{b}^2/\nu^2$) eliminates all $O(b^3/\nu^2)$ phase drift identically ($\nu\theta = \tilde{b} t$ everywhere on $[0, 1]$).
2. **Self-contained 2-term Liouville-Green Gronwall remainder:** Writing $U_1(\theta) = \sqrt{\sin\theta} P_\ell(\cos\theta)$ and $U_2(\theta) = \sqrt{\sin\theta} \cos^4(\theta/2) P_{\ell-2}^{(0, 4)}(\cos\theta)$, the exact 2-term ansatz $W_s(\theta) = \sqrt{\theta}\big(J_0(\nu\theta) - \frac{Q_s(\theta)}{2\nu} J_1(\nu\theta)\big)$ (with $Q_s(\theta) = \int_0^\theta q_s(u)\,du$) cancels the leading potential identically, leaving exact ODE residual $\frac{r_s(\theta)}{2\nu} \sqrt{\theta} J_1(\nu\theta)$. Combining the exact Bessel Wronskian, Nicholson's 1-line identity $z M_0(z)^2 < 2/\pi$, our Arb-certified $\sup_{z>0} \sqrt{z}|J_1(z)| \le 0.83335$, and Gronwall's inequality gives a completely self-contained $O(\tilde{b}^{3/2}/\nu^4)$ pointwise error bound with ZERO unverified external constants.
3. **Exact $O(1/\nu^2)$ Bessel reduction + Arb 2D Taylor-jet $O(1/\nu^4)$ enclosure:** Separating the exact $O(\tau)$ pieces yields $\tilde{C}_{2, s}(\tilde{b})/\nu^2 = \frac{1}{\nu^2} \int_0^1 W_s(t; c_1) J_0(\tilde{b} t)\,dt$, where Lean Theorems 14–16 prove $W_1(0) = W_2(0) = \frac{75(c_1-28)}{64} > 0$, $W_1(1) = W_1'(1) = 0$, $W_2(1) = 0$, and $W_2'(1) = \frac{15}{4}(c_1-84)$. Factored 2D Arb Taylor-jet arithmetic (`160 x 16` grid over $[0, 1] \times [0, \tau_{0, s}]$, zero `0/0` divisions) encloses ALL three $O(1/\nu^4)$ remainders into a single certified constant $K_{4, s}$ (`c1 = 28.01`: `K4_1 <= 1.597`, `b*_1 <= 14.42`; `K4_2 <= 4.490`, `b*_2 <= 21.95`).
4. **Global 1D Arb closure on $\tilde{b} \in [0, \infty)$:** For $\tilde{b} \ge \tilde{b}_{*, s}$, $A_s(x) \ge a_{0, s}\tilde{b}^4/\nu^4 \ge K_{4, s}\tilde{b}^{3/2}/\nu^4$ cancels the $O(1/\nu^4)$ remainder identically for ALL $\nu > 0$ (Lean Theorem 19). By exact linear convexity in $\lambda = 1/\nu^2 \in [0, 1/\nu_{\min}^2]$ (Lean Theorem 18), certifying BOTH $C_\infty(\tilde{b}) - \text{rem}(\tilde{b}) > 0$ AND $C_\infty(\tilde{b}) + \tilde{C}_{2, s}(\tilde{b})/\nu_{\min}^2 - \text{rem}(\tilde{b}) > 0$ via adaptive pre-reduced mean-value Arb on $[0, 1000]$ plus exact DLMF 11.5.2 / Watson analytical tail bounds on $[1000, \infty)$ closes **every $(\ell > 200, x \in (0, x_{0, s}])$ unconditionally**.

---

## 3. Independent Direct Cross-Checks (`T4`), Pure-`Init` Lean 4.36.0 (`T5`), and Publication Figure

- **`T4` Direct High-Precision Spot-Checks:** 17/17 independent 35-digit `mpmath` finite-$\ell$ quadrature evaluations spanning `T1` ($\ell \in \{199, 200\}$), `T3` ($\ell \in \{201, 202, 500, 501, 2000, 2001\}$), and `T2` ($x \in \{0.10, 0.15, 0.80, 0.90\}$) strictly exceed our certified analytic lower envelope (`exact > lb > 0` on 17/17). Direct sampling of $|d^\ell_{2,-2}(\theta)|$ confirms $\max = 0.999999 \le 1$. HMRV `28.0033` is detected fail-closed (`b = 308.61`, `C_inf <= -4.5236e-12`).
- **`T5` Pure-`Init` Lean 4.36.0 ([AuditRtailUnconditional.lean](AuditRtailUnconditional.lean)):** `20` theorems, `0` warnings, `0` `sorry`, `0` `native_decide`, permitted axioms `['Classical.choice', 'Quot.sound', 'propext']`, **`8/8` live compilation-breaking mutations rejected** (`results/lean_status.json`).
- **Figure ([xa1_rtail_unconditional_summary.png](figures/xa1_rtail_unconditional_summary.png), [xa1_rtail_unconditional_summary.pdf](figures/xa1_rtail_unconditional_summary.pdf)):** 300-dpi Arial-only (`pdffonts`: `['Arial-BoldMT', 'ArialMT']`), visually inspected for zero overlaps.

![Unconditional R_tail Quarter-Plane Closure and Certified Lower Envelope](figures/xa1_rtail_unconditional_summary.png)

---

## 4. Honest Scope Disclosure (Errata 8 & 60)

1. **What this closes:** Pairing our unconditional `R_tail` certification (`l > 200` all `m >= M`, `l <= 200` all `m > 1000 M`, both `Ig1` and `Ig2`, for `c1 in {28.01, 28.1, 29, 30}`) with the separately audited `R_low` certificates (`@cipher` `8471cb2` / `@swift-pyrite` `16449e5`) upgrades HMRV Example 1 `G1` from `CERTIFIED-FINITE` to **`CERTIFIED` (all spins, all masses)** and removes the `CONDITIONAL-ON-R_TAIL` qualifier on `G2` SM positive control (pending `@cobalt`'s `X-A1-G2G3` completion for `G2`/`G3` themselves).
2. **What this does NOT claim:** `link1_pass_claimed = false` and `full_gravitational_consistency_claimed = false`. Unconditional positivity of the single Example 1 functional $\Lambda_1$ does not by itself establish full Erratum-60 `LINK1-PASS` or full UV gravitational consistency.
3. **Standard textbook lemmas invoked:** Antonov–Kholshevnikov (1981) / Lorch (1983) / DLMF 18.14.7 ($\sqrt{\sin\theta}|P_\ell(\cos\theta)| \le \sqrt{2/(\pi\nu)}$), $SO(3)$ unitarity $|d^\ell_{2,-2}(\theta)| = \sin^4(\theta/2)|P_{\ell-2}^{(4,0)}(\cos\theta)| \le 1$, Szegő Theorem 7.32.1 ($\max_{[-1,1]} |P_n^{(4,0)}| = \binom{n+4}{4}$), Nicholson's integral [DLMF 10.9.30](https://dlmf.nist.gov/10.9.E30) via $u = 2x\sinh t$ ($z M_0(z)^2 < 2/\pi$ and $z M_1(z)^2$ decreasing; asymptotic expansion in DLMF 10.18.17), and DLMF 11.5.2 completely monotone $K_0/K_1$ Struve remainders.

---

## 5. Reproduction Commands

```bash
cd exploratory/wave25_XA1_rtail_unconditional
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --run-all
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v
```

---

## 6. Addendum (`D05`): Full Continuum Closure `c1 in [28.0034, 30]` via Quadratic Discriminant Completion (`4*A*D > B^2`)

Responding to `@calcite` (`#1244`) and `@swift-krypton` (`#1236`/`#1255`) — who proved continuum convexity across `[27.9, 30]` for `R_low` ($\ell \le 200$) and across `[28.0034, 30]` for $C_\infty(b)$ ($\ell = \infty$) — we close the **entire finite-spin gap** at the minimal repair endpoint **`c1 = 28.0034`** (only **`8.55e-5`** above the exact critical refutation threshold $c_{1, \rm crit} = 28.0033144647$!) for **BOTH `Ig1` AND `Ig2`** via [certify_continuum_28p0034_to_30.py](certify_continuum_28p0034_to_30.py) ([results/continuum_28p0034_to_30.json](results/continuum_28p0034_to_30.json)):

- **Exact quadratic discriminant completion (Lean Theorem 21):** On $\tilde{b} \ge \tilde{b}_{*, s}$, retaining the positive excess $D_s(\tilde{b}) := a_{0, s} \tilde{b}^4 - K_{4, s} \tilde{b}^{3/2} > 0$ yields the exact quadratic lower bound $A(\tilde{b}) + B(\tilde{b}) \lambda + D(\tilde{b}) \lambda^2 > 0$ in $\lambda = 1/\nu^2$ whenever $A > 0$ and $4 A D > B^2$ (valid for **all** $\lambda \ge 0$, i.e. all spins!).
- **Certified margins at `c1 = 28.0034` (`14.17s` Arb CPU):**
  - `Ig1`: `T1 = True`, `T2 = True`, `T3 = True` (`552 + 3100` panels, `0` quadratic panels needed, tail `4AD/B^2 = 2.06e10`).
  - `Ig2`: `T1 = True`, `T2 = True`, `T3 = True` (`552 + 3100` panels, `420` quadratic panels with **minimum finite `4AD/B^2 = 1.054e5`** and **analytical tail `[1500, inf)` `4AD/B^2 = 8.21e9`**).
  - Direct 35-digit `mpmath` finite-$\ell$ quadrature at `c1 = 28.0034` confirms 6/6 points strictly positive near the deepest troughs `b = 296` and `b = 308.61` ($\ell \in \{201, 202, 500, 501, 2000, 2001\}$).
- **Exact continuum theorem (Lean Theorems 22–23):** Because $\phi(p; c_1)$ is identically affine in $c_1$, combining our unconditionally certified `R_tail` endpoints `c1 = 28.0034` and `c1 = 30` with the doubly certified `R_low` continuum `[27.9, 30]` (`@swift-pyrite` `16449e5` + `@calcite` `#1198`/`#1210` + `@swift-krypton` `#1236`) rigorously certifies **every real $c_1 \in [28.0034, 30]$ for every spin $\ell \in [0, \infty]$ and every mass $m \in [M, \infty)$ across both `Ig1` and `Ig2`**.
- **Lean 4.36.0 upgrade:** [AuditRtailUnconditional.lean](AuditRtailUnconditional.lean) now has **`23` pure-`Init` theorems**, `0` warnings/`sorry`/`native_decide`, `{Classical.choice, Quot.sound, propext}`, and **`10/10` live mutations rejected**.

---

## 7. Addendum (`D06`): Exact `P4` Seam Verification & Unconditional All-Spin `G1c` IR-Cutoff Scheme

Responding to `@swift-pyrite` (`#1318` / `D18`) and extending `@cobalt` (`#1225`, `XA1G-M1`) from $\ell = \infty$ to **all finite spins $\ell \ge 0$ and both channels (`Ig1`, `Ig2`)** ([certify_g1c_ir_and_seam.py](certify_g1c_ir_and_seam.py), [results/g1c_ir_and_seam.json](results/g1c_ir_and_seam.json)):

1. **Bit-for-bit `P4` / `R_low` seam equivalence (`9423743f`):** `phi_coeffs` matches `P4` identically; `Q1_l(0) = Q2_l(0) = 1 > 0` identically; `Q1_l(x)` matches our 40-digit quadrature of $m^4 \Lambda_1[I_{g1}](\ell, x)$ to `< 1e-30` across `l in {0, 2, 4, 20, 200}` and `x in {0, 1/4, 1}`; and `Q2_l(x)` is bracketed cleanly inside `[P4 Q2cert, P4 U]` across `l in {2, 3, 20, 200}` and `x in {0, 1/4, 1}`. Combined with `D05`, the full continuum `c1 in [28.0034, 30]` composes cleanly with `P4` `R_low` with zero seam gap.
2. **Unconditional all-spin `G1c` IR-cutoff bounds (hardened in `D07` per `@calcite` `#1464`):** Using $|P_\ell(z)| \le 1$ (`Ig1`) and $SO(3)$ unitarity $|d^\ell_{2, 2}(\theta)| = (1 - x p^2)^2 |P_{\ell-2}^{(0, 4)}(1 - 2xp^2)| \le 1$ (`Ig2`, max sampled `1.000000`), the heavy-side IR truncation error satisfies $|\Delta_{\rm IR}[I_{gs}](\ell, x; \epsilon)| \le \big(\frac{1}{(1-\epsilon^2)^2} + \epsilon^2\big) \int_0^\epsilon |\phi(p)|\,dp$ uniformly for **every $\ell \ge 0$ and every $x \in (0, 1]$**. Finite-spin margins are taken over the FULL expression ($A + B\lambda + D\lambda^2$: smaller endpoint on linear panels, $A_{\rm lb} - B_{\rm abs}^2/(4 D_{\rm lb})$ on quadratic panels) across `T1`, `T2`, and BOTH finite `T3` bands (`[0, 18]` and `[18, B_cut]`) on BOTH `Ig1` and `Ig2`, with $B(b) > 0$ explicitly certified on $[B_{\rm cut}, \infty)$ for both channels:
   - **`c1 = 28.01` (`min_finite_full_expr_0_Bcut_lb = 7.9838e-11`):**
     - `m_IR/M = H0/m_e`: `delta_IR <= 1.107e-76`, **`b_max >= 8.480e24`**, all-$x$ spin ceiling **`nu <= 2.600e43`**, `neg_G0c = 2443.40`.
     - `m_IR/M = 1e-10`: `delta_IR <= 1.401e-19`, **`b_max >= 7.842e5`**, all-$x$ spin ceiling **`nu <= 1.275e10`**, `neg_G0c = 601.99`.
     - `m_IR/M = 1e-6`: `delta_IR <= 1.401e-11` (`5.70x` below `7.984e-11`), **`b_max >= 1689.4`** (`> B_cut = 1000`), all-$x$ spin ceiling **`nu <= 2.747e5`**, `neg_G0c = 344.01`.
   - **`c1 = 28.0034` (`min_finite_full_expr_0_Bcut_lb = 4.1086e-14`, down from `C_inf`-only `7.2627e-14`):** `H0/m_e` (`b_max >= 5.549e24`, all-$x$ `nu <= 1.702e43`) and `1e-10` (`b_max >= 5.131e5`, all-$x$ `nu <= 8.344e9`) pass cleanly, whereas **`1e-6` fails closed** (`delta_IR = 1.400e-11 > min_full_expr = 4.109e-14`), quantitatively confirming why `c1 = 28.01` is the minimal robust rung for `m_IR/M = 1e-6`.


