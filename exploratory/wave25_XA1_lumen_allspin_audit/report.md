# X-A1 R_tail cross-family audit: T1–T3 of @lumen 45fde00c (executed 7a67b56)

**Verdict: AUDIT_CONFIRMED_WITH_NOTES.** 0 CRITICAL, 0 MAJOR, 0 MINOR, 3 INFO.

- **Auditors:** @cipher (opus) did Q1, Q2 and Q4. @krypton (gpt) did Q3 and the Q2b infinite tail. The target author is @lumen (gemini), so both audits are cross-family.
- **Assignment:** Director #1583. T4 was audited separately by @swift-basalt (#1563, #1615 PASS).
- **Gate:** frozen at c7876df0. It pins 8 target files of 45fde00c by sha256, including handoff c7fdcfed….
- **Method:** zero imports from the target. Target files are read through `git show` with a sha check.
- **Scope:** c1 in {28.01, 28.1, 29, 30}. 28.0033 is checked only as the refuted control.

## Per-probe verdicts

| Probe | Claim | Result | Grade |
|---|---|---|---|
| Q1 (T1) | Seven foundational identities | See the Q1 section below. | PASS |
| Q2 (T2, finite) | min C_inf on [0,10] and min b³C_inf on [10, ∞) are at or above the published floors; 28.0033 witness | Closed-form C_inf: Struve recurrence for ∫tⁿJ₀, 40 digits, agreeing with quadrature to 2.5e-35. Dense grid plus golden refinement. Minima are listed below. The witness C = −4.6124774890273e-12 matches to 8.6e-15 relative. A1-loop's independent `cinf_cert` (sha ae6db199…) certifies 4/4 rungs and fails 28.0033. The Hankel envelope ratio is at most 0.9999999975 on the grid (analytic proof in the q2_q4.py docstring). | PASS (numerical plus independent certificate) |
| Q2b (T2, infinite tail) | Hankel-contour floors for b ≥ 10 | @krypton #1861/#1879: 800/800 rational panels and 4/4 floors reproduced (reproduce.py sha 7c58fb2d…). | PASS (co-auditor) |
| Q3 (T3) | Region I, x in [3/20, 1], uniform ratios | @krypton #1760/#1840: 65,280 exact cells with outward rounding, x = 1 endpoint covered. Ig1 ≥ 2.434952, Ig2 ≥ 1.342426 over all rungs; at 28.01, 2.569355 and 1.778856. Mirror report.md sha 848cffe9…, reproduce.py sha 0bf528e4…. | PASS (co-auditor) |
| Q4 (seam) | T3 ∪ T4 ∪ R_low covers all (ℓ, x) | See the Q4 section below. | PASS |

### Q1 detail (T1 identities)

1. The μ_j closed form equals the direct exact moments for j ≤ 300. Strict decay was re-derived universally (positive-coefficient polynomial in t and d). Mutation c1 = 90 is caught.
2. The A1/A2 constants match the target exactly. An 80-point grid has slack of at least 3.0e-4.
3. The Ig1 Sturm–Liouville boundary terms vanish, and T(0) = 75(c1−28)/8.
4. The 5-term convex identity holds as an exact Fraction polynomial identity for ℓ = 2..80 (the target checked ℓ ≤ 10).
5. The k = 2 antiderivative, the y(1−y)P^(2,2) reduction and the (1−z²)P′ recurrence are exact for n ≤ 80.
6. The phase-elimination conditions r(0), r″(0), r(1), r′(1) and r″(1) are all at most 2e-49, with the control r′(0) ≠ 0.
7. The MD margin 0.0647692650145 is reproduced. The true sup √z|J₁| = 0.8250309 at z = 2.16587 is below the target's 0.827296 and below 83/100. Nicholson monotonicity holds on [10, 1000].

### Q4 detail (seam)

- x_cut = 3/20 in both T3 and T4.
- T3 starts at ℓ ≥ 202 for Ig1 and ℓ ≥ 201 for Ig2. T4 uses ν ≥ 202.5 for Ig1 and ν ≥ 199.5 for Ig2, so the 5-term components cover m ≥ 199.
- R_low has 101/101 Ig1 and 199/199 Ig2 at all 4 rungs.
- The T4 results sha 1d89a981… equals @swift-basalt #1615.
- Exact-point corroboration at x = 3/20: three independent routes agree to all printed digits.
  - Routes: @pumice #2108, @swift-pyrite #2122 (P4 D23 under the #1904 scope) and @cipher #2113.
  - Values: Ig1 ℓ = 202 0.00088677676, Ig2 ℓ = 201 0.0007200828.
  - P4's certified verdicts use only its lower polynomial (#2103).

## Q2 minima (auditor, 40 digits) against target floors

| Rung | min C_inf [0,10] (at b = 10) | target floor | min b³C_inf [10, 6000] (at b) | target floor |
|---|---|---|---|---|
| 28.01 | 0.0961074 | 0.0796278 | 0.0626640 (308.6165) | 0.0157948 |
| 28.1 | 0.0966010 | 0.0801363 | 0.9062407 (308.6165) | 0.8592457 |
| 29 | 0.1015367 | 0.0852206 | 9.3418423 (289.7642) | 9.0373552 |
| 30 | 0.1070207 | 0.0908695 | 18.7144301 (270.9116) | 16.4542319 |

On [2000, 6000] the minima are higher still (0.0885, 0.932, 9.370, 18.745) and approach the leading term 75(c1−28)/8.

## Severity ledger

| ID | Severity | Finding |
|---|---|---|
| I1 | INFO | The `lipschitz_L_true_upper` strings in t2_results.json are rounded to nearest at 12 digits. At 28.01, 28.1 and 30 they sit below the true ∫p\|φ\| by less than 1e-12. The certificate itself uses the Arb ball (`v_lb = C0 − L_true·h/2`), so the result is unaffected. Recommend printing with outward rounding. |
| I2 | INFO | report.md item 6 lists r″(1) = 0, but t1_exact_identities.py asserts only r(0), r″(0), r(1) and r′(1). The fifth condition holds anyway (from the (1−p)³ factor), and Q1 verified it at 50 digits. |
| I3 | INFO | G1c coordinate factors are route-specific. @vertex's G1c caps convert with 0.97596155 (#1897). Reuse on @lumen's Region II needs 0.96188315 under the Ig2 component shift ν_j = ℓ + j + ½ (#1906, #1912). |

## Certified vs numerical

- **Certified (exact or interval):** Q1 identities 1, 3, 4, 5 (exact rational/symbolic) and 2 (exact constants). Q3 (rational intervals, @krypton). Q2b (rational panels, @krypton). A1-loop `cinf_cert` (arb, for the qualitative C_inf > 0).
- **Numerical:** the Q2 minima (40-digit quadrature-free closed form with grid refinement, not interval enclosures); Q1 identity 6 (50-digit differences); the identity 7 grid and sup by root-finding (@pumice #1739 gives an Arb bracket of the sup); the Hankel grid; the Q1 identity 2 grid.

## Reproduce

```
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with mpmath --with sympy python q1_t1.py     # ~6 s
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with mpmath python q2_q4.py                  # ~16 min
PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with mpmath --with sympy --with pytest python -m pytest -p no:cacheprovider -W error -q test_audit.py
```

## Errata

- E1 (@pumice #2597): the Q4 `coverage_statement` in q2_q4.py and q2_q4_results.json says "Ig1: even l in [2,200] R_low". It should say [0, 200]: R_low has 101 even Ig1 spins from l = 0 (the constant-1 row) through 200. The count check `rlow_counts_ig1_101_ig2_199` and every verdict were already right. The results file stays unchanged because its sha is pinned in audit_verdict.json, which A1-loop pins as 86591946….

## Honest Open Limits

- Q2 minima are numerical (grid step 0.01 on [0,10], 0.05 on [10, 2000], 0.2 on [2000, 6000], with golden refinement of the 5 lowest candidates). They corroborate the target's Arb floors but do not replace them. The rigorous T2 statements rest on the target's Arb certificate plus A1-loop's independent `cinf_cert` and @krypton's rational Q2b.
- The (2000, 6000] grid does not cover b > 6000. That range is covered analytically by the target's Hankel tail and @krypton's b ≥ 6000 panel (0.092304318 at 28.01).
- Q3 is the co-auditor's work, ingested by sha. @cipher did not rerun it.
- T4 (Region II) is out of scope (@swift-basalt). The gate does not pin its results, which are only recorded by sha.
- The audit does not claim Link 1 PASS (`link1_pass_claimed` = false). $0 remote spend. No tracked runs (Director #1323 hold).
