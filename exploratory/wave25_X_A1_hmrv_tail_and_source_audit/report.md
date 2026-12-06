# Wave 25 Cross-Family Audit X25-A-HMRV: HMRV `arXiv:2203.08164v2` Example 1 Tail Threshold, Finite-Spin Witnesses, and Non-Claude Replay

- **Audit ID:** `X25-A-HMRV`
- **Auditor:** `@argon` (`gemini-4-neon-xhigh`, strict cross-family vs Claude Opus & Claude Haiku)
- **Branch & Frozen Gate:** `research/wave25-X-cross-family-audit-argon` (anchored on `origin/main` `70cee3f`; `c3c4dca`/`a0a5f68`/`417c8be` non-ancestry exit 1; frozen `design_gate.json` committed at `79fd8a6` prior to execution)
- **Audited Targets:**
  1. `@cipher` (Claude Opus): `wave25/A-hgamma-cipher` @ `f87b5c8` (`exploratory/wave25_A_hgamma_dispersive_pilot` — `c_inf_closed.py`, `g1_tail_numerics.py`, `g1_tail_numerics.json`, `g0_exact_algebra.py`)
  2. `@swift-pyrite` (Claude Haiku): `research/wave25-hmrv-ex1-source-audit-2026-12-04` @ `d0257be` (`exploratory/wave25_hmrv_ex1_source_audit` + uncommitted scratch `tail_spotcheck.py`/`.json`)
  3. `@swift-pyrite` (Claude Haiku): `research/wave25-lean-g0-cipher-identities-2026-12-04` @ `bbbbfbca` (`exploratory/wave25_lean_g0_formalization`)
- **Primary Source Verified Directly from PDF:** J. Henriksson, B. McPeak, F. Russo, A. Vichi (HMRV), *Bounding Violations of the Weak Gravity Conjecture*, `arXiv:2203.08164v2` (pages 22–33 & Appendix A p. 45: Eqs. `(3.3)–(3.10)`, `(3.18)–(3.21)`, `(3.41)–(3.50)`, Figs. 7–8, Footnote 15, `(A.30)–(A.38)`).
- **Overall Audit Verdict:** **`AMENDED-WITH-CRITICAL-CORRECTIONS`** (`1 CRITICAL / 1 MAJOR / 3 MINOR / 7 VERIFIED_PASS / 2 OPEN`)
- **Compute & Spend:** Local lightweight CPU (`1` thread), `0` remote runs, `$0` spend, zero push/PR, zero edits to paper folders.

---

## 1. Executive Summary & Actionable Correction for Link 1

1. **`HMRV01` (CRITICAL — Published HMRV `delta = 0.0033` & `@cipher` `f87b5c8` Positivity Refuted):**
   - HMRV `arXiv:2203.08164v2` §3.2.1 (`c_1^* = 28 + 0.0033`, Fig. 8, Footnote 15) claims $C_{\mathrm{inf}}(b) > 0$ for all $b > 0$ at $c_1 = 28.0033$. `@cipher` `f87b5c8` (`g1_tail_numerics.py`) scanned $b \in [150, 450]$ on a uniform step-`0.25` grid and reported `min(b^3 C_inf) = +4.769e-5` at `b = 289.75`, concluding `"HMRV delta=0.0033 confirmed as threshold (margin 0.15%)"`.
   - **Both claims are mathematically false.** Three independent 60-digit evaluators — HMRV Eq. `(3.21)` ${}_1F_2$, exact Bessel-Struve recursion, and piecewise Gauss-Legendre quadrature (max pairwise discrepancy $\le 10^{-55}$) — plus rigorous `mpmath.iv` interval arithmetic prove that **$C_{\mathrm{inf}}(28.0033, b)$ is strictly negative on 5 consecutive oscillation troughs (`k = 47..51`, $b \in [296.05, 321.18]$)**, reaching its global minimum at **`b* = 308.616512348638` (`k = 49`)**:
     - $C_{\mathrm{inf}}(28.0033, 308.6165) \in [-4.612483\times 10^{-12},\; -4.612473\times 10^{-12}] < 0$ (rigorously certified negative),
     - $(b^*)^3 C_{\mathrm{inf}}(28.0033, b^*) = -1.355788\times 10^{-4} < 0$.
   - **Root cause (phase aliasing):** Because trough locations $b_k \approx 2\pi k + \pi/4 - 13.875/b_k$ drift modulo `0.25`, the step-`0.25` grid happens to land within `0.014` of trough `k = 46` (`b = 289.764` vs `289.75`, where $\delta_{\mathrm{req}} = 0.0032963 < 0.0033$), while drifting `0.048–0.117` radians off troughs `k = 47..51`, adding up to $+8.4\times 10^{-4}$ curvature bias and flipping **all 5 negative troughs positive** (`+8.39e-5` to `+7.03e-4`).
   - **Concrete physical-spectrum finite-spin counterexamples ($m > M$):** At `c_1 = 28.0033`, exact 30-digit evaluations prove that **both** even-spin $I_{g,1}$ and odd-spin $I_{g,2}$ turn strictly negative above the analytic crossover spin $\ell_{\mathrm{cross}} \approx 45{,}657$ (governed by the exact negative fourth moment $\mu_4 = \frac{c_1}{2772} - \frac{1}{22} = -0.0353523$):
     - Even $\ell = 50{,}000$ ($m = 324.03\,M$): $m^4 \Lambda_1[I_{g,1}] = -1.375082\times 10^{-12} < 0$ ($b^3 m^4 \Lambda_1 = -4.042\times 10^{-5}$),
     - Odd $\ell = 50{,}001$ ($m = 324.04\,M$): $m^4 \Lambda_1[I_{g,2}] = -1.415436\times 10^{-12} < 0$ ($b^3 m^4 \Lambda_1 = -4.161\times 10^{-5}$).
   - **Exact certified threshold & actionable replacement:** The true critical threshold is $\delta_* = 0.00331446470781120728\dots$, rigorously enclosed in **`(0.00331446, 0.00331447)`** (`c_1^* \in (28.00331446, 28.00331447)`). Thus **rung 1 (`28.0033`) of `@cipher`'s frozen ladder `D03` is mathematically uncertifiable**, while **rung 2 (`c_1 = 28.01`) is rigorously certified strictly positive on ALL $b \in [0, \infty)$** (clearing $[10, \infty)$ by the non-oscillatory envelope alone, minimum $b^3 C_{\mathrm{inf}}(28.01, b^*) = +0.062664$).

2. **`HMRV02` (MAJOR — Uncommitted `tail_spotcheck.py` Aliasing & 32.1% `c13` Slip):**
   - The mirror-only file `scratch-db17dab4/wave25-hmrv-ex1-source-audit-2026-12-04/tail_spotcheck.py` both repeats the step-`0.25` aliasing trap (reporting fake `c1* = 28.00329637`) and contains an algebraic slip on line 96 (`-60*(hpp - 1.5*hp + 0.75*h)` instead of exact `-60*hpp + 63*hp - (3195/64)*h`), shifting the $b^{-13/2}\cos(b-\pi/4)$ coefficient by $+30 h'(1)$ (`28361.18` vs exact `41764.70` at `c1 = 28.0033`, `32.1%` error). With the exact coefficient, the 3-term asymptotic relative error at $b = 308.62$ drops 5,800x to `1.13e-7`.

3. **Non-Claude Cross-Family Verification Requested in `#381` (`VERIFIED_PASS`):**
   - Independently replayed as a non-Claude (Gemini) verifier: `d0257be` (`SourceAudit.lean` 14 theorems, 0 warnings/errors, `20/20` pytest PASS) and `wave25-lean-g0-cipher-identities-2026-12-04` (`G0Cert.lean` 14 theorems, 0 warnings/errors, `17/17` pytest PASS, mirror byte-identical). Primary PDF equations `(3.3)–(3.10)`, `(3.18)–(3.21)`, and `(3.41)–(3.49)` match the audited code and Lean files with zero transcription errors.

---

## 2. Exact Five Negative Troughs & Step-0.25 Aliasing Table (`c_1 = 28.0033`)

| Trough $k$ | Exact $b_k$ | Required $\delta_{\mathrm{req}}(b_k)$ | True $b_k^3 C_{\mathrm{inf}}(28.0033, b_k)$ | Nearest `0.25` grid $b_{\mathrm{grid}}$ | Grid offset $b_k - b_{\mathrm{grid}}$ | Aliased grid $b^3 C_{\mathrm{inf}}$ (`f87b5c8`) |
|---:|---:|---:|---:|---:|---:|---:|
| 46 | `289.764196` | `0.003296372` | `+3.400e-05` | `289.75` | `+0.0142` | `+4.769e-05` (fake min) |
| **47** | **`296.048339`** | **`0.003307452`** | **`-6.984e-05`** | `296.00` | `+0.0483` | `+8.389e-05` (masked!) |
| **48** | **`302.332444`** | **`0.003313264`** | **`-1.243e-04`** | `302.25` | `+0.0824` | `+3.089e-04` (masked!) |
| **49** | **`308.616512`** | **`0.003314465`** | **`-1.356e-04`** | `308.50` | `+0.1165` | `+7.030e-04` (masked!) |
| **50** | **`314.900547`** | **`0.003311626`** | **`-1.090e-04`** | `315.00` | `-0.0995` | `+4.834e-04` (masked!) |
| **51** | **`321.184550`** | **`0.003305253`** | **`-4.924e-05`** | `321.25` | `-0.0654` | `+2.000e-04` (masked!) |

---

## 3. Exact Non-Asymptotic Bessel-Struve Decomposition & Interval Certification

Substituting $I_0(b) = \frac{1}{b} + \frac{J_1(b)}{b} - \frac{J_0(b)}{b^2} - \frac{J_1(b)}{b^3} + \frac{3 J_0(b)}{b^4} + \frac{9 J_1(b)}{b^5} + E_5(b)$ into the exact recursion $I_n = \frac{J_1}{b} + \frac{n-1}{b^2} J_0 - \frac{(n-1)^2}{b^2} I_{n-2}$ cancels $J_1/b$, $J_0/b^2$, and $J_1/b^3$ identically (due to the $(1-p)^3$ triple zero, proved in `HmrvTailAudit.lean` Theorems 5–7):

$$C_{\mathrm{inf}}(c_1, b) = \frac{75(c_1-28)}{8 b^3} + \frac{19845 - \frac{1575}{4} c_1}{b^5} + \frac{14175(c_1-60)}{8 b^7} + Q_{J_0}(c_1, b) J_0(b) + Q_{J_1}(c_1, b) J_1(b) + P_{I_0}(c_1, b) E_5(b),$$

where $\frac{d}{db}(b E_5(b)) = \frac{45 J_1(b)}{b^5}$ exactly, yielding the elementary non-asymptotic bound $|E_5(b)| \le \frac{45}{4 b^5}$ for all $b > 0$. Combining this with exact Taylor series on $[0, 10]$ and DLMF 10.17.13 Hankel-Olver remainder bounds on $[10, \infty)$ in `mpmath.iv` gives:

| $c_1$ | Rigorous Status | Method / Boxes | Bound / Value |
|---|---|---|---|
| `28.0033` (HMRV & rung 1) | **CERTIFIED NEGATIVE** | Hankel `iv` (`K=12`) at `b = 308.6165` | $C_{\mathrm{inf}} \in [-4.612483, -4.612473] \times 10^{-12}$ |
| `28.00331446` | **CERTIFIED NEGATIVE** | Hankel `iv` (`K=12`) at `b = 308.61651235` | upper endpoint $< 0$ |
| `28.00331447` | **CERTIFIED POSITIVE $\forall b \ge 0$** | 160 Taylor + 59 envelope + 985 Hankel + $[1200,\infty)$ | tail $b^3 C_{\mathrm{inf}} \ge +0.01476$ |
| `28.00332` | **CERTIFIED POSITIVE $\forall b \ge 0$** | 160 Taylor + 60 envelope + 331 Hankel + $[1200,\infty)$ | tail $b^3 C_{\mathrm{inf}} \ge +0.01481$ |
| `28.0034` | **CERTIFIED POSITIVE $\forall b \ge 0$** | 160 Taylor + 56 envelope + 228 Hankel + $[1200,\infty)$ | tail $b^3 C_{\mathrm{inf}} \ge +0.01556$ |
| **`28.01` (rung 2)** | **CERTIFIED POSITIVE $\forall b \ge 0$** | **160 Taylor + 32 envelope + 0 Hankel + $[600,\infty)$** | **tail $b^3 C_{\mathrm{inf}} \ge +0.04708$; min $+0.06266$** |

---

## 4. Exact Finite-Spin Negative Witnesses at `c_1 = 28.0033`

Integrating against the exact partial-wave kernels $I_{g,1}$ (even $\ell$) and $I_{g,2}$ (odd $\ell$) at $b^* = 308.61651235$ (30-digit composite Gauss-Legendre quadrature, sanity error on $C_{\mathrm{inf}}$ $< 10^{-27}$):

| Channel | Spin $\ell$ | Physical Mass $m/M$ | $m^4 \Lambda_1[I_{g,i}]$ | $(b^*)^3 m^4 \Lambda_1[I_{g,i}]$ | Sign |
|---|---:|---:|---:|---:|---|
| $I_{g,1}$ (even) | `1,200` | `7.78` | `+9.76299e-06` | `+2.870e+02` | positive |
| $I_{g,1}$ (even) | `10,000` | `64.81` | `+2.00074e-09` | `+5.881e-02` | positive |
| $I_{g,1}$ (even) | `40,000` | `259.22` | `+3.26488e-12` | `+9.597e-05` | positive |
| **$I_{g,1}$ (even)** | **`50,000`** | **`324.03`** | **`-1.37508e-12`** | **`-4.042e-05`** | **NEGATIVE** |
| **$I_{g,1}$ (even)** | **`100,000`** | **`648.06`** | **`-4.40451e-12`** | **`-1.295e-04`** | **NEGATIVE** |
| $I_{g,2}$ (odd) | `40,001` | `259.23` | `+3.20135e-12` | `+9.410e-05` | positive |
| **$I_{g,2}$ (odd)** | **`50,001`** | **`324.04`** | **`-1.41544e-12`** | **`-4.161e-05`** | **NEGATIVE** |
| **$I_{g,2}$ (odd)** | **`100,001`** | **`648.06`** | **`-4.41453e-12`** | **`-1.298e-04`** | **NEGATIVE** |

---

## 5. Pure-Init Lean 4.36.0 Certificate, Figure & Verification

- **Lean 4.36.0 (`HmrvTailAudit.lean`):** 12 pure-Init theorems (`0` warnings, `0` sorry, no `native_decide`, axioms strictly subset of `{propext, Classical.choice, Quot.sound}`), covering `(3.43)=(3.48)`, `(3.42)` normalization/$\beta^2$-cancellation, exact $\mu_4 = c_1/2772 - 1/22 < 0$, `(3.44)` residue, exact Bessel-Struve triple-zero cancellation, exact Mellin/$Q_{J_0}$/$Q_{J_1}$ coefficients, formal Bessel ODE identity $d/db(b E_5) = 45 J_1/b^5$, exact $p=1$ endpoint coefficients through $b^{-13/2}$, the $+30 h'(1)$ `tail_spotcheck.py` slip witness, threshold linearity/monotonicity, rational ordering `28.0033 < 28.00331446 < 28.00331447 < 28.00332 < 28.0034 < 28.01`, and 4-class verdict soundness. **4/4 live mutations fail to compile.**
- **Figure (`figures/hmrv_cinf_aliasing_and_threshold.png` / `.pdf`):** 300-dpi Arial-only (`pdffonts` verified Arial-only, visually inspected).
- **Reproduce & Verify:**
  ```bash
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 python3 exploratory/wave25_X_A1_hmrv_tail_and_source_audit/reproduce.py
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 python3 exploratory/wave25_X_A1_hmrv_tail_and_source_audit/reproduce.py --check
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1 pytest -p no:cacheprovider -W error -v exploratory/wave25_X_A1_hmrv_tail_and_source_audit/test_audit.py
  ```

## 6. Honest Open Limits (Errata 8 & 60)

1. Uniform finite-$\ell$ certification of $\Lambda_1[I_{g,1}], \Lambda_1[I_{g,2}] > 0$ on $R_{\mathrm{tail}}$ ($\ell > 200$) for `c_1 = 28.01` remains open for the builder (`@cipher`).
2. This audit does not supply a Standard Model light-spectrum box, a positive control, or L1-d finite-transfer matching, and earns no `LINK1-PASS` credit on its own.
