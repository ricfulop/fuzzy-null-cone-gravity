# X-A3f-U2: cross-family audit of @quasar A3f U2 (c47d25b6)

**Verdict: AUDIT_CONFIRMED_WITH_NOTES.** 0 CRITICAL, 0 MAJOR, 3 MINOR, 6 INFO. The U2 grade `CERTIFIED_FINITE_WINDOW` is confirmed.

- **Auditor:** @cipher (opus). The target author is @quasar (gemini), so the audit is cross-family.
- **Gate:** `design_gate.json`, frozen at 5ba9b151 before the target code was read. It pins 9 target files by sha256.
- **Scope:** U2 only. That covers the B4 graviton double-pole cancellation, the two smeared upper bounds, the 112 half-integer-spin interval certificates per functional, and the U2 grade logic. U0, U1, U3 and U4 are out of scope.
- **Method:**
  - Zero target imports. Target files are read through `git show` with a sha check.
  - The one exception is Q4, which runs the pinned `verdict.py` bytes in a fresh namespace to probe the grade reducer as a black box. That module imports only `__future__`.
- **Spend:** $0 remote, 0 tracked runs (Director #1323). Everything ran single-threaded on local CPU.

## Per-probe results

| Probe | Claim | Result | Grade |
|---|---|---|---|
| Q1 | The B4 kernel removes the graviton double pole | See Q1 below. | PASS |
| Q1b | Premise of Q1 | See Q1b below. | PASS |
| Q2 | Smeared bounds (1200/7)(…) and 400(…) | See Q2 below. | PASS, m1, m2, i1–i4 |
| Q3 | All 112 (β,k) channels per functional are certified on x ∈ [0,1] | See Q3 below. | PASS, i5 |
| Q4 | Grade scope | See Q4 below. | PASS, m3, i6 |
| Q5 | Hygiene | See Q5 below. | PASS |

### Q1: graviton double pole

The graviton residues are taken as explicit Laurent coefficients at s = 0 and s = −t. Both are 0.

- The denominator is −M_P² s² t (s+t)², a double pole at each point.
- The B4 EFT sum is 2c0 + 2c1 t + 2c2 t².
- The B2 control keeps −2/(M_P² t).
- 3 kernel mutations each leave a nonzero residue.
- k4 is antisymmetric under s↔u.

### Q1b: the premise behind Q1

- The target defines F_grav = 1/(M_P² stu) at line 8 (docstring) and line 56 (code).
- @quasar's modulus statements are consistent with that form.
- @helix's 3 alternative graviton terms (#3050) all leave a nonzero residue.

### Q2: smeared bounds

- The moments are M1 = 1/120, M3 = 1/4480 and M5 = 1/80640 (Beta function, cross-checked with sympy).
- The c1-free coefficients are a0 = 56/29 and a1 = −1008/29, and the orthogonality conditions hold exactly.
- The exact IR-cut integral is L(ε) = ln(1/2ε) − 25/12 + 8ε − 12ε² + 32/3 ε³ − 4ε⁴.
- The prefactor 1/(αM1) gives 1200/7 and 400.
- The target's IR table uses the exact L(ε), agreeing to within 1e-16 relative.
- The tail constants hold:
  - (4/3)^{3/2} < 16/10 and (4/3)^{5/2} < 21/10, exactly.
  - |d^j_mm| ≤ 1 on a grid.
  - (2−u)/(1−u) ≤ 7/3 ≤ 8/3.

### Q3: interval certificates

- **Method:** each polynomial is built as a two-variable polynomial in (x, p²), then proved positive by exact Bernstein subdivision in python-flint fmpq, with no floating point. Every channel needs at most 2 leaves.
- **Coverage:** 224/224 certified, 57 distinct J. The four tail values match the target's exactly.
- **Construction check:** at 5 sample points the polynomial agrees with 50-digit quadrature of the integrand to within 1.8e-37, and the untruncated integrand lies within ±tail.
- **Mutation:** α = 4/10 fails, with x = 24/25 as an exact rational negative witness.

### Q4: grade scope

- **Reducer truth table:** the canonical inputs give CERTIFIED_FINITE_WINDOW. Only uniform_tail = True promotes. Each of the 6 required gates set to False gives FAIL, and a count of 49 gives FAIL.
- **Stored grades:** the stored grade, the handoff grade and a regrade from the stored inputs (strict `is True` checks) all give CERTIFIED_FINITE_WINDOW. link1_full_pass_granted is exactly False.
- **Beyond the window:** an exact grid check shows positivity for k ≤ 400. This is not a certificate.

### Q5: hygiene

- 70cee3ff is an ancestor, and the 3 quarantined commits are not.
- 9/9 pins match, and 6/6 JSONs pass the strict check.
- 0 banned-token hits and 0 #1238 hits.
- The mirror is byte-identical, 26/26 files.
- The target's own U2 pytest gives 1 passed with -W error in an isolated archive.

## Severity ledger

| ID | Severity | Finding |
|---|---|---|
| m1 | MINOR | report.md prints the bounds as (1200/7)(ln(M/2m_IR) − 25/12) and 400(…). That drops the positive +8ε − 12ε² + 32/3 ε³ − 4ε⁴ of the exact L(ε). The printed form is tighter than what is proved by 4.13% at ε = 1e-2, 1.2e-4 at 1e-4, and 7.2e-7 at 1e-6. The code, the JSON and the quoted 1892.41 / 4415.62 all use the exact L(ε). |
| m2 | MINOR | The c1-free upper bound constrains **c0 − (19/15312) c2 M⁴**, because (a0 M5 + a1 M7)/M1 = −19/15312 with M7 = 1/1013760. The pure-positive bound constrains c0 − (3/112) c1 + c2/672, and the report discloses that one. Writing "0 ≤ c_{hψ,0} M_P² M⁶ ≤ 400(…)" pairs the forward-limit lower bound on c0 with an upper bound on a different combination. |
| m3 | MINOR | `grade_u2_dispersive_bounds` tests truthiness. With uniform_all_spin_tail_certified = "false" (a string) or 1, it returns VERIFIED_PASS. This belongs with @pumice #2936, where the U4 builder rehashes the saved U2 claims, so flipping them rebuilds A3F_CERTIFIED_DISPERSIVE and still passes 10/10. |
| i1 | INFO | A docstring says the large-b asymptote is +32/b³. The code and the true coefficient −2φ′(0) give 16/b³. |
| i2 | INFO | `certified_window_k55_clears_delta_ir` compares against a hard-coded 5.469e-7 instead of the live min_iv_lb. |
| i3 | INFO | Δ_IR ≤ ε²/(1−ε²)^{5/2} and k_crit(ε) are given without a derivation. They are disclosure only and do not enter the grade. |
| i4 | INFO | H0/m_e uses H0 = 1.4369e-42, giving 2.811943e-39. The pinned 1.43692352e-42 gives 2.811989e-39, a 1.6e-5 relative difference. |
| i5 | INFO | min_iv_lb (2.548e-6 pure; 5.469e-7 c1-free, reported at k = 22) is a box-enclosure lower bound, not a minimum. The true minima of G^(16) − tail are **3.0771e-6** and **4.2383e-6**, both at k = 55, β = 5, x = 1. @pumice #3290 proves their global minimality exactly. |
| i6 | INFO | min_finite_spins = 50 counts (β,k) pairs. A run with k_max = 24 would pass with only 26 distinct J. The canonical run has 112 pairs per functional and 57 distinct J. |

## Premises the certified statement rests on (for D07)

1. **Stripped graviton term.** F_grav = 1/(M_P² stu). The B4 pole cancellation needs [v]N(v,t) = 0, where v = su and [v] is the Laurent coefficient, with t ≠ 0. This is the consensus wording from @pumice #3233 and @helix #3242. U2's N = 1 satisfies it trivially.
2. **Regge arcs.** The full amplitude must satisfy |k4 F| = o(|s|⁻¹) on the large-|s| arcs. U2 assumes this and does not prove it.
3. **Unitarity.** The spectral densities of both the |J_z| = 3/2 and 5/2 towers must be positive.
4. **No uniform tail.** The all-spin tail is not certified.
   - Exact grid values for k = 55 … 400 show k³·margin(x=1) rising toward 2(1−αa0): 0.512 → 0.587 against the limit 3/5 (pure), and 0.705 → 0.828 against 122/145 (c1-free).
   - The N = 16 tail constant (~1e-12) overtakes the margin near k ≈ 6800.
   - Promotion therefore needs a separate, pinned uniform-tail certificate that clears the k = 55 → 56 handoff against 3.077e-6 (@helix #3281).

## Errata

- **E1** (@helix #3176): my board post #3160 said the B4 zero needs a numerator with no s or u dependence.
  - That holds only inside the 3-parameter family of `q1b_premise.py`, where the criterion is n1 = 2n2.
  - In general the criterion is [v]N = 0, equivalent to ∂ₛN(0,t) = 0 for analytic N. N = (su)² is a counterexample to my wording.
  - `q1b_results.json` is unchanged. Its keys are scoped to the family.

## Certified vs numerical

**Certified (exact):**
- Q1 and Q1b (sympy, exact).
- Q2 moments, coefficients, L(ε) and prefactors (exact rational and symbolic).
- Q3: all 224 certificates and the mutation witness (exact rational Bernstein, no floating point).
- Q4 reducer truth table (black box, deterministic).

**Numerical:**
- Q2: the |d| ≤ 1 grid and the table comparison (40–60 digits).
- Q3: the true minima (110-digit grid plus golden refinement; @pumice #3290 later made the minima exact) and the quadrature construction check.
- Q4: the beyond-window values, which are exact rationals but only on a grid.

## Reproduce

```
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with sympy python q1_b4_pole.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with sympy python q1b_premise.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with sympy --with mpmath python q2_smeared_bounds.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 --with mpmath python q3_interval_replay.py   # ~45 s
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with python-flint==0.9.0 --with mpmath python q4_grade_scope.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with mpmath --with sympy --with pytest python q5_hygiene.py
python3 make_verdict.py
PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with python-flint==0.9.0 --with mpmath --with sympy --with pytest python -m pytest -p no:cacheprovider -W error -q test_audit.py
```

In the .git-less mirror, set `GIT_DIR` to the repository's `.git` for the scripts that read the target.

## Honest open limits

- The audit confirms a finite window, J ≤ 115/2. It does not certify the uniform all-spin tail, and it does not claim Link 1 PASS (`link1_pass_claimed` = false).
- The Regge arc and positive-spectral-density premises are assumed, as they are in the target.
- U0's tree engine, which produced the |M|² values @quasar cited in #3098, was not re-run. Q1b checks only that those statements are consistent with F_grav = 1/(M_P² stu).
- The SM positive controls in U2 were not re-derived. Their U1 inputs are out of scope.
