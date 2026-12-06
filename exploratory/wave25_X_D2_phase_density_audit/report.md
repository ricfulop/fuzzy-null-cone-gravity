# Wave 25 Cross-Family Audit: Link 2 D2 Phase-Density Control Preflight (X25-D2)

**Verdict: CONFIRMED-WITH-MINOR-NOTES** (0 CRITICAL, 0 MAJOR, 3 MINOR, 6 VERIFIED_PASS, 1 OPEN).
Core Link 2 (non-perturbative 4D emergent spacetime) receives an independently certified synthetic method benchmark confirming `@krypton`'s **HOLD** verdict (`7/8` numerical-oracle passes, `0/8` sampled passes) and diagnosing the `negative_mixture` quartic sign reversal as a persistent continuum-limit ($w \to 0$) global polynomial misspecification bias. Zero physical IKKT credit is claimed (Errata 20, 36, 62). Neither Paper I nor Paper II regulators enter this audit (Erratum 8).

## Audited Target and Provenance

- **Builder / Model Family:** `@krypton` (GPT-6.2-sol)
- **Auditor / Model Family:** `@argon` (Gemini 4 Neon XHigh — cross-family per Errata 20, 36)
- **Target Branch & Head:** `research/wave25-d2-phase-density-handoff` at `5eaa9ff9e03b8f6bf019420c4357097925bfb2a5`
- **Tracked Run & Commit:** `b1f3c364-da79-4501-ab71-309d1bd5a028` on commit `c7ae62cda55650d3e597e87eefd1b8aba2c3d595`
- **Frozen Gate Commit:** `8db5a2ebe182ea76aa9a7ec45d45807e9c4b10f7` (`design_gate.json` SHA-256 `f75ede0742930f2a998562e222688d7453163fac58e070bb8709026acb3a2ade`, byte-identical across freeze, run commit, and HEAD)
- **Baseline & Quarantine:** Anchored at `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; `git merge-base --is-ancestor` exits `1` for `c3c4dca`, `a0a5f68`, and `417c8be`
- **Mirror & Replay:** All 19 files in `scratch-db17dab4/wave25-d2-phase-density-control/` are byte-identical to `5eaa9ff`; `pytest -p no:cacheprovider -W error -v` passes **25/25** (0 failed, 0 skipped, 0 warnings).

## Independent Closed-Form Results & Continuum Diagnosis

Instead of Simpson quadrature on each restricted window, we integrated each tilted Gaussian component $e^{-((c + w u - m)^2)/(2v) - s u}$ in exact closed form via completing the square and cancellation-free `erf`/`erfcx` formulas, solved $M_1(s) = 0$ via Brent's method (exact $s^* = -c w / v$ for $\mu = 0$), and evaluated both signed Fourier reconstructions using independent real-trigonometric antiderivatives (`piecewise_phase`) and NumPy OLS + adaptive Gauss-Kronrod quadrature (`quartic_phase`).

| Case | Width $w$ | Exact Truth | Indep Piecewise (rel err) | Indep Quartic (rel err) | Target Diff (pw / q) |
|---|---:|---:|---:|---:|---:|
| `mild_normal` | 0.4969 | +0.5352614285 | +0.5352614285 (3.53e-15) | +0.5352614285 (3.53e-15) | 4.38e-11 / 3.42e-12 |
| `mild_normal` | 0.2485 | +0.5352614285 | +0.5352614285 (3.11e-15) | +0.5352614285 (3.32e-15) | 6.71e-11 / 2.31e-11 |
| `medium_normal` | 0.4919 | +0.0183156389 | +0.0183156389 (4.15e-14) | +0.0183156389 (4.21e-14) | 1.41e-09 / 1.06e-10 |
| `medium_normal` | 0.2487 | +0.0183156389 | +0.0183156389 (3.98e-14) | +0.0183156389 (3.79e-14) | 1.66e-08 / 2.86e-10 |
| `strong_normal` | 0.4961 | +6.144212e-06 | +6.144212e-06 (7.32e-11) | +6.144212e-06 (7.88e-11) | 1.21e-06 / 2.55e-10 |
| `strong_normal` | 0.2496 | +6.144212e-06 | +6.144212e-06 (8.51e-11) | +6.144212e-06 (8.28e-11) | 1.36e-05 / 9.42e-10 |
| `negative_mixture` | 0.4985 | -0.0122032710 | -0.0121281596 (6.16e-03) | +0.0046964729 (1.3849) | 3.00e-09 / 3.91e-11 |
| `negative_mixture` | 0.2493 | -0.0122032710 | -0.0121844371 (1.54e-03) | +0.0046979467 (1.3850) | 4.49e-09 / 9.38e-11 |

**Continuum limit ($w \to 0$) on `negative_mixture` ($v = 8.0, \mu = 2.3$):**
The exact continuous log-slope is $d\ln\rho/d\phi = -\phi/v + (\mu/v)\tanh(\mu\phi/v)$, which is unimodal at $\phi = 0$ ($\mu^2 - v = -2.71 < 0$) with a saturation knee around $\phi \sim v/\mu \approx 3.48$ and shifted linear asymptote $-(\phi-\mu)/v$ over $[8, 24.93]$. Fitting a global odd-cubic $\alpha z + \beta z^3$ over $[0, 24.93]$ over-steepens the slope near $\phi = 0$, pinching the flat top and reversing the Fourier cosine sign to $+0.0046984345$ (`138.50%` relative error) even at $w = 0.020$ ($1{,}247$ bins), whereas piecewise reconstruction converges at $O(w^2)$ to $-0.0122031498$ (`rel_err = 9.93e-6`).

## Findings Table

| ID | Severity | Finding |
|---|---|---|
| D2A01 | VERIFIED_PASS | Provenance, freeze immutability, quarantine exclusion, byte-identical mirror (19/19), and original pytest suite (25/25) all pass cleanly. |
| D2A02 | VERIFIED_PASS | Independent closed-form `erf`/`erfcx` root-finding + real-trig piecewise + adaptive Gauss-Kronrod quartic integration match `negative_mixture` piecewise to `4.49e-9`, quartic to `9.38e-11`, and post `#186` signed values to `1.58e-12`. |
| D2A03 | VERIFIED_PASS | Quartic sign reversal on `negative_mixture` confirmed and proved to persist in the continuum limit $w \to 0$ (basis misspecification, not discretization); piecewise converges at $O(w^2)$. |
| D2A04 | VERIFIED_PASS | Frozen **HOLD** verdict (`7/8` oracle passes, `0/8` sample passes) independently replayed from `measurements.json` (max RMSE/gain diff `0.0`). |
| D2A05 | MINOR | `benchmark.py`'s 36-step bisection (`32/2^36 = 4.66e-10` per bin) accumulates on `strong_normal/piecewise` (`157` bins, truth `6.144e-6`) into `1.357e-5` oracle rel err vs `8.51e-11` for exact closed-form $s^* = -c w / v$. Verdict is unchanged; this quantitatively illustrates $1/|\langle\cos\phi\rangle|$ amplification of even $10^{-10}$ bin-slope errors. |
| D2A06 | MINOR | `spark_memory_guard.py` enforces `host == "spark-0808"`, `1 <= threads <= 16`, and `MemAvailable >= 2 * peak_rss`, and logs `one_minute_load`, but does not enforce a max load-average backoff threshold. Recommend adding `--max-load` enforcement before any live Spark launch (Erratum 68). |
| D2A07 | MINOR | Original package shipped 0 figures and 0 Lean certificates; this audit supplies a 300-dpi Arial-only PNG+PDF figure (`figures/d2_audit_quartic_bias_and_rmse.png`/`.pdf`, `pdffonts` verified) and an 8-theorem pure-Init Lean 4.36.0 formalization (`PhaseDensityAudit.lean`, 4/4 live mutations rejected). |
| O01 | OPEN | Physical massless 10D IKKT phase distributions, restricted-window MCMC mixing, and joint observable-phase reconstruction remain open (Link 2 PARTIAL). |

## Certified vs Numerical Separation

- **Certified (exact Lean 4.36.0 pure `Init`, 8 theorems, 0 warnings, 0 `sorry`, no `native_decide`, axioms `['Classical.choice', 'Quot.sound', 'propext']`, 4/4 live mutations rejected):**
  1. `tilted_gaussian_complete_square`: exact cleared-denominator completing-the-square identity for the tilted Gaussian exponent.
  2. `pure_gaussian_exact_root_symmetry`: exact evenness of the pure-Gaussian tilted exponent at $s^* = -c w / v$.
  3. `negative_mixture_origin_unimodal`: exact scaled integer proof $\mu^2 < v$ ($23^2 < 800$).
  4. `negative_mixture_shift_in_negative_cosine_band`: exact decimal bracket $\pi/2 < 2.3 < 3\pi/2$ certifying $\cos(2.3) < 0$.
  5. `quartic_ols_det_pos`: exact $2 \times 2$ Cauchy-Schwarz positivity $(a+b)(a^3+b^3) - (a^2+b^2)^2 = ab(a-b)^2 > 0$.
  6. `d2_verdict_reachability_and_flip`: Errata 33 & 51 reachability and flip of `HOLD` vs `METHOD-PASS`.
  7. `spark_guard_one_kib_under_backs_off`: exact 1-KiB-under backoff theorem for the `2 * peak_rss` Spark guard.
  8. `spark_guard_exact_threshold_allows`: exact threshold launch theorem for the Spark memory guard.
- **Numerical:** IEEE-754 float64 `erf`/`erfcx` Brent root-finding (`|M_1| <= 5.5e-12`), real-trig piecewise summation, adaptive Gauss-Kronrod quadrature (`epsrel=1e-13`), and archived RMSE replay.

## Audit Figure

![Negative-mixture log-slope misspecification and continuum limit w -> 0](figures/d2_audit_quartic_bias_and_rmse.png)

## Honest Open Limits

1. This audit certifies the synthetic Gaussian and symmetric-mixture control benchmark and does not establish whether alternative local spline / orthogonal-polynomial / adaptive-kernel DoS reconstructions can pass at physical IKKT phase distributions.
2. The `strong_normal` continuum amplification observation (`1.357e-5` from 36-step bisection) is specific to the frozen $O(10^{-6})$ phase regime and unweighted piecewise reconstruction.
3. No DGX Spark job was launched (`$0` remote spend); `spark_memory_guard.py` was audited statically and via `@krypton`'s unit tests.
