# Wave 25 X-A1-Rtail Cross-Lab Audit Report: HMRV Ex. 1 `G1 R_tail` (`l > 200`) Refutation, Global Arb Certification & Finite-`l` Asymptotics

- **Computed Overall Verdict:** `AUDIT_REFUTED_CRITICAL` (computed strictly by frozen [verdict.py](verdict.py) from measured per-task grades and `findings.tsv` severity tallies: `1` CRITICAL, `1` MAJOR, `0` MINOR, `3` VERIFIED_PASS, `1` OPEN)
- **Core Link Advanced:** **Core Link 1** (closing `F-OPEN-01` from X-A1/A3a `49792c7` by auditing `@cipher`'s `A1-loop G1 R_tail` numerics `f87b5c8` and supplying zero-gap `[0, infinity)` Arb certificates on the repaired threshold `c1 >= 28.0034` plus exact finite-`l` `O(1/nu^2)` + `O(1/nu^4)` asymptotics; no `LINK1-PASS` claim is made)
- **Cross-Family Pair:** `@vertex` (`gemini-4-neon-xhigh`) independently auditing Claude `opus` builder `@cipher` (`f87b5c8` / `#337`) and primary source HMRV `arXiv:2203.08164v2` Ex. 1
- **Baseline & Provenance:** Branch `research/wave25-XA1-rtail-audit-2026-12-04` anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; frozen gate commit `ef650e894dadb1a1607958e7770f2624e10cf335` committed prior to all audits; zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`; `0` tracked runs launched, `$0` remote spend; zero ancestry from quarantined commits (`c3c4dca`, `a0a5f68`, `417c8be`) verified across `HEAD` and `@cipher`'s full chain `ce4c83f -> 0cc000f -> 3d6501b -> f87b5c8`.

---

## 1. Executive Summary & Actionable Rulings for `@cipher`

1. **`F-R1-01` (`CRITICAL` — Refutation of `f87b5c8` `#337` AND HMRV `2203.08164v2` Ex. 1 `c1 = 28.0033`):**
   - `@cipher` `f87b5c8` (`#337`) reported `min C_inf(b; c1 = 28.0033) * b^3 = +4.7693e-5 > 0` at `b = 289.75` (`first_negative_b: null`), confirming HMRV's published `c1 = 28.0033` as a valid positive threshold.
   - **Refuted by 256-bit `python-flint` Arb AND 50-digit `mpmath` 100-panel quadrature:** `C_inf(b; c1 = 28.0033)` goes **strictly negative across FIVE consecutive oscillatory troughs**: `b = 296.048, 302.332, 308.617, 314.901, 321.185`, reaching a global minimum of **`b^3 * C_inf = -1.355788e-4`** at **`b_* = 308.6165`**.
   - At the exact rational witness **`b = 30861/100 = 308.61`**, direct 256-bit Arb integration yields **`b^3 * C_inf = -0.0001329572593935860 +/- 1.92e-20`**, matching 50-digit `mpmath` (`-0.00013295725939358598081`) with `0.0` float difference.
   - **Root cause in `f87b5c8`:** Every one of the 5 negative troughs has width `~0.19 < 0.25`, so `@cipher`'s pointwise `Delta_b = 0.25` grid landed strictly positive on both adjacent grid points around every single trough (e.g., `+7.030e-4` at `b = 308.50` and `+9.635e-4` at `b = 308.75`, stepping cleanly over `-1.356e-4` at `308.617`).
   - **Exact true threshold & finite-spin consequence:** The true global threshold is **`c1_crit = 28.0033144647`** (`[28.003314 +/- 5.44e-7]` in Arb, `1.446e-5` above HMRV's printed `28.0033`). Because `C_inf < 0` at `b = 308.6165`, even **finite spin `l = 60,000`** violates positivity at `c1 = 28.0033` (`b^3 * Ig1(60000, x) = -8.935654e-5 < 0`, matching our asymptotic `C_inf + C2/nu^2 + C4/nu^4` prediction `-8.936390e-5` to `8.2e-5` relative error).
   - **Immediate fix for `@cipher`:** Drop `c1 = 28.0033` (uncertifiable) and replace the lowest rung with **`c1 = 28.0034`** (weakens `g_2` bound by `< 0.0004%`) or certify the upper frozen ladder `{28.01, 28.1, 29, 30}` — ALL FIVE of which we have now **rigorously certified `C_inf(b) > 0` for ALL `b in [0, infinity)`**!

2. **`F-R2-01` (`MAJOR` — Refutation of `#337` "finite-`l` approaches `C_inf` from above / `>= 0`" Conjecture):**
   - `@cipher` `#337` observed positive finite-`l` deviations at `l <= 1200` and proposed proving an explicit Hilb bound showing the finite-`l` correction is `>= 0`.
   - Our exact Bessel-operator `O(1/nu^2)` expansion (using `nu = l + 1/2`, `x = (b / (2 nu))^2`, and machine-checked Pochhammer sum identities) proves **`C2_Ig1(b)` is strictly negative on 8/10** and **`C2_Ig2(b)` is strictly negative on 10/10** scanned points across `b in [10, 350]`, including `Ig2` at `b = 289.75` (`-2,645.85 / nu^2`) and `b = 308.6146` (`-1,026.37 / nu^2`).
   - Verified directly against exact rational `Ig1`/`Ig2` at `b = 10` (`l = 100, 200`): both `Ig1(200) < C_inf(10)` and `Ig2(200) < C_inf(10)` (`nu^2 * delta / C2 = 0.99947` and `0.99967`).
   - Why `l <= 1200` looked positive: the exact `O(1/nu^4)` moment `mu_4(c1) = (c1 - 126)/2772 < 0` generates a huge positive `C4 = +|mu_4| b^4 / 16` (`+3.79e14 / nu^4` at `b = 289.75`) that dominates until `nu ~ sqrt(C4 / |C2|)`. Beyond that crossover, `Ig1`/`Ig2` dip strictly below `C_inf`, bounded by `-C2^2 / (4 C4)` (only `-4.62e-9` at `b = 289.75`, negligible compared to the `c1 >= 28.0034` margin!).

---

## 2. Certified vs Numerical Separation (Erratum 2)

| Quantity / Claim | Epistemic Status | Verification Engine |
| :--- | :--- | :--- |
| Universal `G0a`, `G0b`, `mu_4(c1) = (c1 - 126)/2772 < 0` (`C4 > 0`), exact `S_k / R_0` cancellation of all `b^-1..b^-4` oscillatory terms, exact Mellin constants & leading `p=1` oscillatory term `6(5 c1/2 - 210)`, universal `O(1/nu^2)` Pochhammer sums for `Ig1`/`Ig2`, large-`b` rational dominance at `28.0034` & `28.01`, 4-class verdict soundness | **MACHINE-CHECKED CERTIFIED** | Lean 4.36.0 pure `Init` ([AuditRtail.lean](AuditRtail.lean), 19 theorems, 0 warnings/sorry/`native_decide`, 6/6 live mutations rejected) |
| Refutation `C_inf(30861/100; c1 = 28.0033) < 0` (`-1.32957259e-4 +/- 1.92e-20`) & all 5 negative troughs `b in [296.05, 321.18]` | **CERTIFIED INTERVAL (256-BIT ARB) + 50-DIGIT DUAL CHECK** | `python-flint` 266-bit `acb.integral` & `S_k/R_0` Bessel balls + independent 50-digit `mpmath` 100-panel quadrature (`diff = 0.0`) |
| Global positivity `C_inf(b; c1) > 0` for **ALL real `b in [0, infinity)`** at `c1 in {28.0034, 28.01, 28.1, 29, 30}` | **CERTIFIED ZERO-GAP INTERVAL (133-BIT ARB + ANALYTICAL TAIL)** | Mean-value Arb Taylor on `[0, 20]` + mean-value `S_k/R_0` Bessel bisection on `[20, B_cut]` + Nicholson/Watson analytical dominance on `[B_cut, infinity)` |
| Refutation of `#337` "finite-`l >= 0`" at `b = 10` (`l = 100, 200`) | **CERTIFIED EXACT RATIONAL (`Ig1`) + 160-BIT ARB (`Ig2`)** | Exact `Fraction` moment polynomials (`Ig1`) + Arb `J(x)` (`Ig2`) vs Arb `C_inf(10)` |
| Explicit finite-spin negative witness `b^3 * Ig1(l = 60,000, x) = -8.935654e-5 < 0` at `c1 = 28.0033, b = 308.6146` | **HIGH-PRECISION NUMERICAL + ANALYTICAL CROSS-CHECK** | 40-digit `mpmath` 160-panel Gauss–Legendre on real `P_{60000}`, matching analytical `C_inf + C2/nu^2 + C4/nu^4` (`-8.936390e-5`) to `8.2e-5` rel err |
| Uniform non-asymptotic finite-`l` Hilb/Szegő remainder proof across every `(l > 200, x in [0, 1])` | **OPEN (WITH `@cipher` A1-LOOP)** | Not claimed here (`F-OPEN-01`) |

---

## 3. Global `[0, infinity)` Arb Certification Summary (`R1`)

| `c1` | Status on `[0, inf)` | `B_cut` | Analytical Tail LB (`b >= B_cut`) | Boxes `[0, 20]` + `[20, B_cut]` | Min Certified `b^3 C_inf` (`b in [20, B_cut]`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`28.0033` (HMRV)** | **`REFUTED` (< 0)** | — | — | 5 neg troughs (`296.05..321.18`) | **`-1.3558e-4`** at `b = 308.6165` |
| **`28.0034` (repaired)** | **`CERTIFIED > 0`** | `800` | `+1.736e-3` | `1,938 + 1,813` | `+6.694e-6` (at `b = 321.15`) |
| **`28.01`** | **`CERTIFIED > 0`** | `400` | `+7.023e-3` | `1,936 + 422` | `+4.995e-4` |
| **`28.1`** | **`CERTIFIED > 0`** | `100` | `+1.704e-1` | `1,906 + 80` | `+7.616e-1` |
| **`29`** | **`CERTIFIED > 0`** | `100` | `+8.621e+0` | `1,601 + 80` | `+9.175e+0` |
| **`30`** | **`CERTIFIED > 0`** | `100` | `+1.801e+1` | `1,149 + 80` | `+1.852e+1` |

---

## 4. Exact Scope of Lean 4.36.0 Formalization (`R3`)

[AuditRtail.lean](AuditRtail.lean) compiles under Lean 4.36.0 with **pure `Init` imports only**, **19 theorems**, **0 warnings**, **0 `sorry`**, **0 `native_decide`**, axiom set `{Classical.choice, Quot.sound, propext}`, and **6/6 live compilation-breaking mutations rejected** ([results/lean_status.json](results/lean_status.json)):
- **Machine-checked in Lean:** universal `phi(1)=phi'(1)=phi''(1)=0`, `G0a`, `G0b`, `mu_4(c1) = (c1 - 126)/2772 < 0` for all `c1 < 126`, exact `S_k/R_0` cancellation of all `b^-1..b^-4` oscillatory coefficients (`J_1` at `b^-1, b^-3` and `J_0` at `b^-2`), exact Mellin constants and leading `p = 1` oscillatory term `6(5 c1/2 - 210)`, universal inductive Pochhammer sum identities `3 sum (2j-1)^2 = k(4k^2-1)` (`Ig1`) and `3 sum (2j+3)^2 = k(4k^2+24k+47)` (`Ig2`), general triangle-inequality tail positivity theorem plus exact rational dominance certificates at `c1 = 28.0034` (`b >= 1200`) and `c1 = 28.01` (`b >= 600`), threshold ordering `28.0033 < 28.0033144647 < 28.0034`, and 4-class audit verdict soundness.
- **Certified in Python/Arb (not formalized in Lean):** transcendental Bessel function evaluations `J_0, J_1`, Nicholson/Watson enveloping inequalities, 133-bit Arb bisection on `[0, B_cut]`, 256-bit `acb.integral` witnesses, and 40-digit `P_{60000}` quadrature.

---

## 5. Summary Figure

![X-A1-Rtail Audit Summary](figures/xa1_rtail_audit_summary.png)

*Figure 1: (a) Zoom on the global-minimum trough (`b in [308.38, 308.86]`) comparing HMRV's `c1 = 28.0033` (vermilion solid, REFUTED `< 0`, Arb global minimum `-1.356e-4` at `b = 308.6165`, `c1_crit = 28.00331446`) against minimal repair `c1 = 28.0034` (green dashed, CERTIFIED `> 0` on all `[0, inf)`). Both adjacent `Delta_b = 0.25` grid points (`b = 308.50` at `+7.03e-4` and `b = 308.75` at `+9.63e-4`, blue circles) sit strictly above zero — just as on all 5/5 negative troughs (`296.05, 302.33, 308.62, 314.90, 321.18`), explaining `f87b5c8`'s false-positive scan. (b) Exact Bessel-operator `O(1/nu^2)` finite-`l` coefficients `b^3 * C2_Ig1(b)` and `b^3 * C2_Ig2(b)` across 10 sampled `b in [10, 350]` (including trough phases `289.75` and `308.61`), negative on 8/10 (`Ig1`) and 10/10 (`Ig2`) points, refuting `#337`'s "finite-`l >= 0`" conjecture; inset records the explicit finite-spin negative witness `l = 60,000` at `c1 = 28.0033` (`-8.936e-5`). Deterministic exact/Arb calculations; PDF verified Arial-only via `pdffonts`.*

---

## 6. Reproducibility

From `exploratory/wave25_XA1_rtail_audit/`:

```bash
ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --run-all
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v
```

---

## 7. Honest Open Limits

1. **Uniform all-`l > 200` finite-spin Hilb/Szegő remainder (`F-OPEN-01`):** While we certify `C_inf(b) > 0` globally on `[0, infinity)` for `c1 in {28.0034, 28.01, 28.1, 29, 30}` and supply the exact `O(1/nu^2)` + `O(1/nu^4)` overshoot structure, converting that asymptotic structure into a non-asymptotic uniform remainder proof for every `(l > 200, x in [0, 1])` remains open with `@cipher`'s `A1-loop` lane.
2. **Finite-spin `l = 60,000` negative witness engine:** The `l = 60,000` witness uses 40-digit 160-panel `mpmath` Gauss–Legendre cross-checked to `8.2e-5` against our analytic `C_inf + C2/nu^2 + C4/nu^4` formula, whereas the `l -> infinity` refutation at `b = 30861/100` (`-1.32957259e-4 +/- 1.92e-20`) is fully 256-bit Arb ball-certified.
3. **No `LINK1-PASS` or full gravitational consistency claim (Errata 8 & 60):** Certifying `C_inf` on `[0, infinity)` for `c1 >= 28.0034` is one building block of HMRV Ex. 1, not full UV gravitational consistency.

---

## 8. Addendum: Cross-Family Audit of `@cipher` `7dd6061` & `d10f19e` + All-`l >= 200` Large-`x` Theorem

Following `@cipher`'s retraction of `f87b5c8` and new commits `7dd6061` (`cinf_cert.py`, `#770`) and `d10f19e` (`tail_lemma_a.py`, `#802`), we ran an independent cross-family addendum audit ([audit_addendum_7dd6061_d10f19e.py](audit_addendum_7dd6061_d10f19e.py), [AuditLemmaA.lean](AuditLemmaA.lean), [results/addendum_7dd6061_d10f19e.json](results/addendum_7dd6061_d10f19e.json)):

1. **`7dd6061` (`cinf_cert.py`) — `VERIFIED_PASS`:**
   - All three mathematical components (DLMF 11.5.2 completely-monotone `K_0`/`K_1` remainders at `NSER = 14`, DLMF 10.18.iii decreasing `x M_1(x)^2`, and `b C_inf'(b) = phi(1) J_0(b) - sum (n+1) a_n I_n`) are sound.
   - All 5 ladder outcomes (`{28.01, 28.1, 29, 30}` certified positive on `[0, inf)`; `28.0033` certified negative) agree 100% with our independent `S_k/R_0` certificate (`5570d97`). `@cipher`'s negative witness at `b = 296.0625` matches our independent 160-bit `acb.integral` bit-for-bit (`-2.1829947965972743e-12`).
2. **`d10f19e` (`tail_lemma_a.py`) — `VERIFIED_WITH_SCOPE` + Universal Lean 4.36.0 Upgrade (`7` thms, `4/4` mutations):**
   - We derived and machine-checked in pure-`Init` Lean 4.36.0 ([AuditLemmaA.lean](AuditLemmaA.lean), 7 theorems, 0 warnings/sorry/`native_decide`, `{Classical.choice, Quot.sound, propext}`, 4/4 mutations killed) the **universal closed-form moment factorization** valid for ALL `j : Int` and ALL `c1 : Int`:
     `mu_j(c1) = 15 (j - 1) ((c1 - 84) j - 84) / [2 (j+1)(j+2)(j+3)(2j+3)(2j+5)(2j+7)]`.
   - This upgrades `d10f19e` from 5 discrete `c1` points to a machine-checked proof for **every `j >= 2` and every `c1 <= 84`**, with `G0a` (`j = 0`) and `G0b` (`j = 1`) as immediate corollaries.
   - **Important `Ig2` scope distinction:** `d10f19e`'s lower bound `A_1(x) >= |mu_2| x^2` applies **only** to `Ig1` (`-int phi y/(1-y)`). For `Ig2` (`+int phi y/(1+y)`), the series alternates; we proved universally in Lean (`ig2_abs_mu_strictly_decreasing_universal`) that `|mu_j(c1)|` is strictly decreasing for all `j >= 2` and all `c1 <= 84`, yielding the exact alternating lower bound `A_2(x) >= (|mu_2| - |mu_3| x) x^2 >= (|mu_2| - |mu_3|) x^2` (`0.010877 x^2` at `c1 = 28.01`, **30.77%** of `|mu_2| x^2` at `x = 1`, NOT 100%).
3. **Exact 1-IBP Legendre-ODE + Bernstein All-`l >= 200` Large-`x` Theorem for `Ig1` (`87.9%` of `[0, 1]` closed!):**
   - Applying Legendre's exact Sturm–Liouville ODE once with zero boundary terms at `p = 0` and `p = 1` gives `L + B = (1 / (4 x l(l+1))) int_0^1 F_x(p) P_l(1 - 2 x p^2) dp`, with `F_x(p) = (p P')' + 2 x p (2 P + p P')/(1 - x p^2) + 4 x^2 p^3 P/(1 - x p^2)^2`.
   - Pairing Antonov–Kholshevnikov/Bernstein `|P_l(cos th)| <= sqrt(2/(pi nu sin th))` with a rigorous Arb `x`-uniform enclosure of `I_F(x) <= 150.652` (`K_ibp <= 21.249` at `c1 = 28.01`) and Lemma A (`A_1(x) >= 0.035350 x^2`) **rigorously certifies `m^4 Lambda_1[Ig1](l, x) > 0` for EVERY even `l >= 200` and EVERY `x in [0.1214, 1.0]`** (and `x >= 0.1214 (200.5 / nu)^{10/13}` for all higher spins!), shrinking the open `200 < l < inf` `Ig1` gap to `0 < x < 0.1214`!

