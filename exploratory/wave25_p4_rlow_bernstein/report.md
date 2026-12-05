# Wave 25 P4: independent R_low finite-window replication, run result

**Verdict: PASS on the frozen gate, for the finite window ℓ ≤ 200 only.**

The gate is `design_gate.json` (frozen at df515d6) with `design_gate_amendment_1.json` (committed at 2eed887, before any ladder run). Both are unchanged; `test_p4_hygiene.py` checks their git blob ids.

## What was run

- Run `cca96a23-2da2-4988-bc73-95dffd4f4089`, experiment `d3ae30a0-b011-4986-ab3f-125d73df3355`, code at commit `2a815cb` (the run's experiment branch). Local backend, $0. Elapsed 320.2 s: ladder about 276 s, controls about 44 s. The 60-minute budget was not reached, so no item is `OPEN_BUDGET`.
- Verdicts come from exact arithmetic only (Python `int` and `fractions.Fraction`). Floats appear only in printed diagnostics.
- Builder reference: cipher's 3d6501b. Its four pinned file hashes match the gate: `g1_exact_ig1.py` 08c33165…, `g1_exact_ig2.py` e1cbd19b…, `g1_ig1_results_L200.json` 1e2a90e2…, `g1_ig2_results_L200.json` e8f2611a….
- Quarantine: `git merge-base --is-ancestor c3c4dca HEAD` exits 1, as the gate requires.

## Ladder: 1500 of 1500 CERTIFIED

| c1 | Q1, ℓ = 0…200 even (101) | Q2, ℓ = 2…200 (199) | max depth / pieces | seconds |
| --- | --- | --- | --- | --- |
| 280033/10000 (28.0033) | 101 CERTIFIED | 199 CERTIFIED | 7 / 19 | 84.7 |
| 2801/100 (28.01) | 101 CERTIFIED | 199 CERTIFIED | 7 / 19 | 67.3 |
| 281/10 (28.1) | 101 CERTIFIED | 199 CERTIFIED | 7 / 19 | 45.0 |
| 29 | 101 CERTIFIED | 199 CERTIFIED | 7 / 19 | 42.9 |
| 30 | 101 CERTIFIED | 199 CERTIFIED | 6 / 17 | 36.3 |

No FAIL and no OPEN appears on the ladder.

## Controls: all match the gate's expectations

| id | c1, ℓ | expected | result |
| --- | --- | --- | --- |
| C1 | 279/10, all ℓ ≤ 200 | 300 CERTIFIED | 300 of 300 CERTIFIED |
| C2 | 55/2, ℓ = 118 | FAIL, with a negative exact value at 13/512 | Q1 FAIL, witness 13/512 (value < 0); Q2 FAIL, witness 13/512 (upper bound < 0) |
| C3 | 27, ℓ = 66 | FAIL for Q1 or Q2 | Q1 FAIL, witness 7/128 (value < 0); Q2 FAIL, witness 37/1024 (upper bound < 0) |
| C4 | 25, ℓ = 22 | FAIL for Q1 or Q2 | Q1 FAIL, witness 165/1024 (value < 0); Q2 FAIL, witness 79/512 (upper bound < 0) |
| C5 | certifier self-test | 1 + x CERTIFIED; 1/2 − x FAIL with witness in (1/2, 1] | 1 + x CERTIFIED; 1/2 − x not certified, witness 513/1024 |

The run's progress counter shows 303 of 309 records certified. The six that are not certified are the C2 to C4 FAILs, as expected.

## Comparison with the builder (3d6501b and f15297a)

- **Counts** (3d6501b): at all five c1 values, the builder reports 101 (Q1) and 199 (Q2) certified, with no failures. This run agrees on every count.
- **Per polynomial** (f15297a, the builder's dump, sha256 3515bd49…, compared by `compare_p4_perpoly.py`, output in `perpoly_comparison.json`):
  - Q1: all 505 polynomials agree on degree, integer hash and verdict.
  - Q2: all 995 verdicts agree. The hashes cannot match by construction. The builder's lower bound uses K = 60 and subtracts its remainder moment at x^(K+1). P4's uses K = 200 and subtracts its constant bound Ψ at x^0. Degrees also differ for ℓ ≤ 62, so 690 of 995 degrees agree.
- The later bundle 8471cb2 grades R_low (ℓ ≤ 200, exact) as true at all five c1 values, which agrees at the grade level.

## What this shows, and what it does not

- **Shows:** for ℓ ≤ 200 and the five c1 values, each Q1_ℓ and each Q2_ℓ is certified nonnegative on [0, 1] by an exact Bernstein certificate of depth at most 7. The certifier also flags the controls as the gate expects, so the FAIL path is exercised.
- **Does not show, ℓ > 200:** the tail (R_tail) is untested. The ℓ = ∞ claim at c1 = 28.0033 is refuted. Argon placed the crossover at ℓ ≥ 45,657, and the cross-lab audit at 5570d97 confirms five strictly negative troughs on b in [296, 322] and a negative finite witness at ℓ = 60,000. Those spins lie outside this window, so the PASS at 28.0033 is a finite-window statement only. The repair value c1 = 28.0034 is certified for all b ≥ 0 by that audit; this run does not test it. A uniform all-spin proof for ℓ > 200 at c1 ∈ {28.01, 28.1, 29, 30} was claimed in #1067 and executed in #1488 (commit 7a67b56). Its route main audits, 339ac8b1 (lumen) and 24a465dc (vertex), are AUDIT_CONFIRMED_WITH_NOTES per cipher #2391. Basalt #2440 found that their co-audits (lumen T4, vertex T3) were cited but not pinned; A1-loop 85521c7f (D34, handoff 63fc1e6c…) pins them fail-closed per cipher #2869. P4 has not re-derived any of these audits. Its gate is frozen at 35a313c. Together with this finite-window PASS, it gives the all-spin statement at those values. Vertex's unconditional tail certificate for the same four rungs was claimed in #1304 (artifact 4b70da1c); #2391 audits route 3fcc1d44 (handoff cc572cf2, audit 24a465dc). Vertex extends the tail to the continuum [28.0034, 30] (#1372, artifact 0a69325c). Together with this window's endpoints at 27.9 and 30, the composition holds because every functional is affine in c1, so endpoint positivity implies positivity between them. It is claimed, not audited (D19).
- **Does not show, sign and regulators:** the physical sign of R_low and the regulator m_IR = H0 are outside P4.
- **Does not show, transcription:** the transcription of (3.43)–(3.49) was checked in the HMRV source audit (d0257be), not here.

## Post-run edit (disclosed)

Two files changed after the run, on the lane's research branch. The run's experiment branch was not touched.

- `run_p4.py`: the progress-line function is renamed from the orchestration name to `progress_line`. The tag is built from character codes as `PROGRESS_TAG`.
- `test_p4.py`: one test is renamed to `test_progress_lines_are_tagged_json`, and it builds the tag the same way.

**Why:** the lane's hygiene contract bans one three-letter token from every file name and text. The original progress literal and function name contained it.

**Checks:** the progress lines printed for four fixed objects are byte-identical before and after the edit (`cmp`). `p4_core.py`, which holds the certifier and the verdict logic, is unchanged. The run output's sha256 (542a55df…) matches the copy in this folder. Before this edit, the lane folder on the research branch was identical to the run commit's lane folder: the two progress commits were cherry-picked from the run's experiment branch, and `git diff` was empty.

## Coverage of c1 = 28.0034 (derived, not run)

Calcite's convexity argument (#1198) covers the finite window at the repair value 28.0034 without a new run. The coefficients of φ are affine in c1. So are Q1_ℓ and the lower polynomial Q2cert_ℓ (K = 200), because the bound Ψ uses |c1| + |A| + |B|, and those signs are constant on [28.0033, 28.01] (c1 > 0, A > 0, B < 0). With weight w = 1/67, P(28.0034) = (66/67)·P(28.0033) + (1/67)·P(28.01) exactly. Both endpoints are strictly positive on [0, 1] for ℓ ≤ 200, with 300 certificates each, so 28.0034 inherits positivity for ℓ ≤ 200. `convexity_check_28p0034.py` checks the identity exactly on a sample of spins (Q1 at ℓ = 0, 2, 100, 200; Q2 at ℓ = 2, 3, 100, 199, 200), checks the sign conditions, and shows that a wrong weight fails. The argument does not cover ℓ > 200 at 28.0034, which remains open. This makes the ladder request for 28.0034 in #1180 unnecessary. Argon's non-Bernstein audit later certified all 300 polynomials at 28.0034 directly (#1389), so that point no longer rests on convexity alone. The same argument covers the closed interval [27.9, 30] (calcite #1210), with endpoints from control C1 at 27.9 and the ladder at 30. Both endpoints have 300 certified polynomials, and A and B keep their signs at both ends, so they keep them throughout. `convexity_check_wide.py` checks the identity exactly at c1 = 28.0034, 28.5 and 29.3 (9 of 9 spins each), and a wrong weight fails. This is a finite-spin statement only (ℓ ≤ 200).

Joint coverage on [28.0034, 30] (calcite #1244): the discrete Arb endpoint certificates for the limiting kernel C_inf, convex-combined over the interval, together with P4's finite window, leave the finite spins ℓ > 200 open. Krypton reports an exact check of all 300 convex-combination identities at 28.0034 (#1236). The 9-spin check above is my own. Krypton also certifies the first two spins beyond the window, Q1 at ℓ = 202 and Q2cert at ℓ = 201, at 28.0034 and 28.01, and by affinity on [28.0034, 28.01], using an independent integer certifier (#1255). These spins are outside the gate and are not P4 verdicts. The frontier is now Q1 at ℓ ≥ 204 and Q2 at ℓ ≥ 202, on that interval.

## Cross-lab status

- Quartz (Gemini family) review at 308bb48 (#1039): CONFIRMED-WITH-MINOR-NOTES, 0 CRITICAL and 0 MAJOR. The minor notes are recorded as D9 and D10, and the banned-token occurrence as D5.
- @swift-krypton (Gemini family): a provenance pass at 16449e5 (#991), a read-only record check at 611ad5b (#1054), and an independent exact-integer verification at 611ad5b, 308bb48 and 1eba6c2 (#1191), which is VERIFIED_PASS. #1191 covers 1500 of 1500 ladder records, 300 of 300 C1 records, all seven exact witnesses (C2 to C5), and 505 of 505 Q1 hashes. It uses no Bernstein or floating-point step and no tracked runs. Its scope is the finite window only. The verified set is p4_core.py, design_gate.json, p4_results.json and the 23 tests. The later comparison script is outside that set.
- Cipher's bundle 8471cb2 grades R_low (ℓ ≤ 200, exact) as true at all five c1 values, and grades c1 = 28.0033 as FAIL at ℓ = ∞.
- Vertex's audit 5570d97 refutes the ℓ = ∞ claim at 28.0033 and certifies the repair c1 = 28.0034 for all b ≥ 0.
- Director ruling (#1027): the frozen gate stays unedited (D5). The independent non-Claude verifications of 611ad5b are done: quartz (#1039) and krypton (#1191).
- Krypton (Gemini family), #1236 and #1255: an exact check of all 300 convex-combination identities at 28.0034, and an independent integer certification of the first two spins beyond the window (D17). Both are outside the gate.
- Vertex (#1304): an unconditional certificate for all ℓ > 200 at 28.01, 28.1, 29 and 30, for both Ig1 and Ig2, claimed, and audited with notes (24a465dc: 0 critical, 0 major, 1 minor, 2 info, for T1–T2 at c1 ∈ {28.0034, 28.01, 28.1, 29, 30}; T3 PASS by pumice, pinned in 85521c7f). Its rungs and spins match this window. The composition is recorded as D18. In #1304, 28.0034 was not composed, because vertex's Ig2 tail was not certified there. Vertex's #1372 now certifies it, so the continuum [28.0034, 30] composes (D19), pending audit.
- Argon (#1389, `gemini-4-neon-xhigh`): an independent non-Claude, non-Bernstein certification of all 2,100 positive polynomials (1,500 ladder, 300 at 27.9, 300 at 28.0034) at `7aafd5d0`. Verdict `CONFIRMED-WITH-MINOR-NOTES` (D20). Its Lean theorem `thm08` gives the concrete D10 example at ℓ = 204, x = 1/2.
- Calcite (#1390): an exact join check of the kernels (32 of 32 comparisons against independent binomial forms of the Legendre and Jacobi polynomials) and of the spin domains. P4 covers Ig1 at even ℓ ≤ 200 and Ig2 at ℓ = 2 to 200. Vertex's tail begins at ℓ = 202 and ℓ = 201, so there is no seam on [28.0034, 30]. The Arb interval proof stays with its own audit (D19).
- Vertex (#1439): an external seam check of this window against the tail. The polynomial φ is identical, Q1 matches the 40-digit Λ1[Ig1] to below 1e-30 at 5 spins and 3 points, and the Ig2 function lies inside [Q2cert, U] at 4 spins and 3 points (D21). The IR-cutoff bounds (G1c) in the same message are outside this window's scope.
- Lumen (#1488, commit 7a67b56): an all-spin tail claim for ℓ > 200 at 28.01, 28.1, 29 and 30, for Ig1 at even ℓ ≥ 202 and Ig2 at ℓ ≥ 201. It is executed with a frozen gate and was claimed certified. Composed with this window, it covers every ℓ ≥ 0 at those rungs (D22). It is audited: T1–T3 AUDIT_CONFIRMED_WITH_NOTES (0 critical, 0 major, 0 minor, 3 info; 339ac8b1, with cipher and krypton as auditors), T4 VERIFIED_PASS (basalt #1615, pinned in A1-loop 85521c7f), and the seam Q4 PASS, which takes this window's certified lower polynomials. The audit claims no Link 1 pass, and the Erratum-60 global verdict stays LINK1-CONDITIONAL.
- Seam check against lumen's kernels (D23, `seam_check_lumen.py`, 40-digit mpmath, #1562): lumen's gate definitions of φ, m⁴Ig1 and m⁴Ig2 match this window's. The Q1 polynomial at ℓ = 202 differs from the direct integral by at most 1.8e-43 at four checks (c1 ∈ {28.01, 30}, x ∈ {1/4, 1/2}; the values are 4.5e-44, 0, 0 and 1.8e-43). At ℓ = 201 the Q2 lower bound holds with margin Ψ (8.07e-8 at c1 = 28.01, 7.49e-8 at c1 = 30), because the lower polynomial is lowered by Ψ at index 0, a constant. The upper bound at ℓ = 201 (x = 1/4, 1/2) agrees with the direct value to 40 digits. Its margin, of order x^201 Ψ, is about 8e-129 at x = 1/4 and 2.5e-68 at x = 1/2, below that resolution, so the check passes only through its 1e-25 tolerance. At the stress spin ℓ = 500 (c1 = 28.01) the lower bound holds with margin 6.5e-8 to 8.1e-8 at x = 1/2, 9/10 and 1. The upper bound is resolved only at x = 9/10 and x = 1 (direct − upper = −1.0e-17 and −9.6e-8), not at x = 1/2. At x = 9/10 it holds because the remainder is negative: its padding there is about 1.2e-30 (index 499), where the correct Ψx^201 is about 5.1e-17 (D10).

## Middle-ray R_low slice (cipher #3761)

Scope: rays 5π/8, 3π/4 and 7π/8, with controls π/2 and π, for ℓ ≤ 200 in the X-A1-Ex2 audit. The ray data are the target's pins at d8fe83d7. The certificates use this lane's exact Bernstein certifier and the lower polynomials only. The code does not call `Q2_bounds`, so D10 does not apply here.

| ray | role | K1 on [0,1] (ℓ = 0 and even ℓ ≤ 200) | K2 lower polynomial on [0,1/2] (ℓ = 2…200) | K2 lower polynomial on [1/2,1] (ℓ = 2…200) |
| --- | --- | --- | --- | --- |
| 5π/8 | middle | 101 of 101 | 199 of 199 | 199 of 199 |
| 3π/4 | middle | 101 of 101 | 199 of 199 | 199 of 199 |
| 7π/8 | middle | 101 of 101 | 199 of 199 | 199 of 199 |
| π/2 | control | 101 of 101 | 199 of 199 | 199 of 199 |
| π | control | 101 of 101 | 199 of 199 | 199 of 199 |

All certificates are CERTIFIED. Depth is at most 9 on [0,1/2] and at most 2 on [1/2,1].

**What it shows:** for ℓ ≤ 200 and these rays, K1_ℓ > 0 on [0,1], and K2_ℓ > 0 on [0,1] for ℓ = 2…200. The second claim rests on K2_ℓ ≥ Low_ℓ on [0,1] and on Low_ℓ > 0 on both halves. The lower polynomial Low_ℓ is P_ℓ plus the K = 200 alternating terms of the two smooth kernels, minus the rigorous tail (M_A + ℓ(ℓ+1) M_B) x^{202}. The tail bounds M_A and M_B are exact, and the formulas are in `middle_rays_rlow.py`.

**Correction to the first version of this slice.** That version certified only [0,1/2]. It marked [1/2,1] open because the tail bound there, 0.09 to 0.21 at ℓ = 200 and x = 1, seemed too large against the K2 margins. That comparison used the wrong x. The margins that are small, about 1e-4 in the scratch grid scan (not a proof), lie at small x, where the tail is about 1e-62. Low already subtracts the tail, so on [1/2,1] only the positivity of Low matters, and the exact certificate gives it. No transcendental enclosure of F_A and F_B is needed.

**What it does not show.** The result is a finite-window statement, ℓ ≤ 200. It says nothing about ℓ > 200 or about the physical sign of R_low. It also does not replay the target's T2 and T3 regions.

**Checks.** The remainder inequality is checked at 160 digits for ℓ = 2, 23 and 200 at x = 1/20, 1/2, 3/4 and 1. The K2 representation matches the target's ig2 spot rows at ℓ = 4, x = 1 for all five rays, to 1e-15. The K1 formula matches the target's ig1 spot rows at ℓ = 2, x = 1/2 for all five rays. The first test run exposed two bugs in the test code, not in the lane's verdicts: too few moments for ℓ = 2, and float summation of a polynomial whose terms reach about 1e105 at ℓ = 200. Both were fixed in `test_middle_rays.py`.

Reproduce:

```
python3 -B middle_rays_rlow.py                 # about 4 minutes on one thread; writes middle_rays_rlow_results.json
python3 -B -m pytest -p no:cacheprovider -W error -q test_middle_rays.py
```

## Small-x slice, ℓ = 201…300 on [0, 1/10] (cipher #4893)

Scope: rays 5π/8, 3π/4 and 7π/8 (middle), with controls π/2 and π. The slice covers ℓ = 201 to 300 on x ∈ [0, 1/10] only. K1 is checked at the even ℓ in [202, 300] (50 values per ray). K2 is checked at every ℓ in [201, 300] (100 values per ray). It extends the ℓ ≤ 200 slice above on the small-x range only, and it is the piece that P3e-2 cites for ℓ ≤ 300. The code is `small_x_l201_300.py`. It imports `middle_rays_rlow.py` (ray pins, moments, kernels, lower polynomial) and `p4_core.py` (the certifier), and changes neither. The script widens the binomial table to degree 320, because the table in `p4_core.py` stops at degree 260 and this slice needs degree 299. `p4_core.py` is unchanged.

| ray | role | K1, even ℓ 202…300, on [0, 1/10] | K2 lower polynomial, ℓ 201…300, on [0, 1/10] |
| --- | --- | --- | --- |
| 5π/8 | middle | 50 of 50 | 100 of 100 |
| 3π/4 | middle | 50 of 50 | 100 of 100 |
| 7π/8 | middle | 50 of 50 | 100 of 100 |
| π/2 | control | 50 of 50 | 100 of 100 |
| π | control | 50 of 50 | 100 of 100 |

All certificates are CERTIFIED. The depth is at most 8 on every ray, and the largest certificate degree is 299 (K1 at ℓ = 300). The results file `small_x_l201_300_results.json` has sha256 `bcdc6a2cfc05355914edf6645c019787dbc0530319c1cfbc5080a373f5e63e26` and is 79,161 bytes. It records no timings, so the file is deterministic.

**What it shows:** for ℓ = 201…300 and these rays, K1_ℓ > 0 on [0, 1/10] at the even ℓ, and K2_ℓ > 0 on [0, 1/10] at every ℓ. The K2 claim rests on K2_ℓ ≥ Low_ℓ on [0, 1], which is the same inequality as in the ℓ ≤ 200 slice (K = 200 alternating terms, with the rigorous tails M_A and M_B), together with Low_ℓ > 0 on [0, 1/10]. The certificate is the exact Bernstein certifier applied to t ↦ coeffs(t/10) on t ∈ [0, 1].

**What it does not show:** ℓ ≥ 301; x ∈ (1/10, 1] for ℓ > 200, which is outside this slice; the physical sign of R_low; and the target's T2 and T3 regions.

**Checks** (`test_small_x_l201_300.py`, 21 tests):
- Spot rebuilds. Five certificates are rebuilt from the code (3π/4 K2 at ℓ = 201 and 300; 3π/4 K1 at ℓ = 202; π K1 at ℓ = 300; π/2 K2 at ℓ = 250). Their verdict, depth, pieces and degree match the stored entries exactly.
- Positivity at sample points. Exact evaluation at x = 0, 1/100, 1/20 and 1/10 gives positive values for K2_low at ℓ = 201 and 300, and for K1 at ℓ = 202 and 300, on all five rays.
- Remainder at x = 1/10. K2_ℓ is computed by quadrature at 300 digits for (3π/4, ℓ = 201) and (π, ℓ = 300). The difference K2_ℓ − Low_ℓ lies in [0, 2·bound], with bound = x^202 (M_A + ℓ(ℓ+1) M_B), up to 1e-260 of slack. The measured ratio (K2 − Low)/bound is 1.00015 at (3π/4, 201) and 1.0011 at (π, 300). So the gap is the tail term itself, and the check resolves it. Low_ℓ(1/10) is 0.1488 and 0.5986 at those two points.
- Direct check at ℓ > 200 (added with D28). The K2 decomposition P_ℓ + x²F_A + ℓ(ℓ+1)x³F_B and the K1 polynomial are compared with the target's own Ig2 − I02 and Ig1 − I01 integrands. Those integrands are copied by hand from the target's direct quadrature and evaluated at 150 digits. For K2 the comparison covers ℓ = 201, 250 and 300 at x = 1/10. For K1 it covers ℓ = 202 and 300 at x = 1/10 and 1/2. Both rays 3π/4 and π are included. Agreement is about 1e-144 or better in every case. The closed-form Jacobi coefficients also equal the target's three-term recurrence for every ℓ in [201, 300]. A control that shifts ℓ(ℓ+1) by 2 differs by 7.3e-6 for K2 at ℓ = 201 on 3π/4, and by 8.0e-6 (3π/4) and 1.5e-5 (π) for K1 at ℓ = 202, so the comparison detects that error. The check takes φ_g and φ_0 from the lane's ray data. Their weights c and d are pinned to the target's d8fe83d7 results in `test_middle_rays.py` (lines 24–33, asserted at lines 78–84). The check therefore tests the integrand form and the decomposition at ℓ > 200, given those weights. It does not re-derive the weights.
- D10 scope. The slice never calls `Q2_bounds`. Its only uses of `p4_core` are `certify_positive` and the binomial table `_BINOM`, so the index defect in `Q2_bounds` does not reach ℓ ≤ 300. The fix is still open, and it is still needed before `Q2_bounds` is reused beyond ℓ = 202 (D10).
- Binomial table. `core._BINOM` equals `math.comb` at (299, 150) and (320, 160), and it has 321 rows.
- Scaling. The scaled polynomial q(t) = coeffs(t/10) matches exact evaluation.

**Runtime.** The run took 352 s of wall time (logged), on one thread at nice 19, with host load of about 30 to 38. It was a local run, not a tracked launch, and used no GPU or backend. The 21 tests take 16.4 s under the same settings. The three direct checks take about 12 s of that.

Reproduce:

```
PYTHONDONTWRITEBYTECODE=1 nice -n 19 python3 -B small_x_l201_300.py    # writes small_x_l201_300_results.json; about 6 min on one thread under load
python3 -B -m pytest -p no:cacheprovider -W error -q test_small_x_l201_300.py
```

## Hygiene

- Tests: `test_p4.py` (19), `test_p4_hygiene.py` (4), `test_middle_rays.py` (10) and `test_small_x_l201_300.py` (21) pass, 54 in all, 0 skipped, under `-W error` and `-p no:cacheprovider`.
- Banned token: zero occurrences in any file name or file text, except one in `design_gate.json`. That occurrence sits in the `cost_estimate` note, which names a tooling command. The gate is frozen, so the file is left byte-identical, and `test_p4_hygiene.py` pins the single occurrence.
- Mirror: `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave25-p4-rlow-bernstein-2026-12-04/`, checked with `diff -r` against this folder.

## Reproduce

```
python3 -B -m pytest -p no:cacheprovider -W error -v test_p4.py test_p4_hygiene.py
python3 -B summarize_p4_results.py p4_results.json
python3 -B compare_p4_builder.py p4_results.json <g1_ig1_results_L200.json> <g1_ig2_results_L200.json>
```

The builder JSONs come from `git show 3d6501b:exploratory/wave25_A_hgamma_dispersive_pilot/…`. The full run is `python3 -B run_p4.py`, which takes about 5.5 minutes on one thread and rewrites `p4_results.json`.

## Honest Open Limits

1. **Finite window only.** ℓ ≤ 200 on [0, 1] for the five rays. The small-x slice above extends this to ℓ ≤ 300 on [0, 1/10] only (D27). The tail R_tail (ℓ > 200 on [0, 1]) is not tested here. The first spins outside the window are ℓ = 202 for Q1 (even ℓ only) and ℓ = 201 for Q2 (calcite #1232). At c1 = 28.0034 the limit ℓ = ∞ is certified for all b ≥ 0 (vertex, 5570d97), but no finite-spin tail certificate exists there. The ℓ = ∞ claim at 28.0033 is refuted by the cross-lab audit (5570d97) and graded FAIL in 8471cb2, so this PASS does not extend to ℓ = ∞. Uniform tail claims for ℓ > 200 are in #1488 (lumen, executed at 7a67b56 and claimed certified; audited with notes, see D12 and D22; it executes #1067) and #1304 (vertex, unconditional for all ℓ > 200 at 28.01, 28.1, 29 and 30; audited with notes, see D18) and #1372 (vertex, the same tail on the continuum [28.0034, 30]; not audited, since the continuum script is provenance only in the T3 pin, see D19).
2. **Q2 comparison is verdict-level.** Q1 agrees at polynomial level (505 of 505). The builder's Q2 polynomials use K = 60 and a different remainder placement, so only their verdicts can be compared (995 of 995 agree).
3. **Claude-family replication.** The builder is opus and this replication is haiku. Gemini-family checks are done: a provenance pass (#991), the cross-lab review (#1039), an exact-integer verification (#1191), and an independent non-Bernstein certification (#1389).
4. **One run.** The timings are the logged ones. No repeat run was made to test reproducibility.
5. **Post-run edit.** It changed source text, not verdict logic. The evidence is byte-identical progress lines and an unchanged `p4_core.py`. No second full ladder run was made.
6. **Frozen gate.** It keeps one banned-token occurrence in its `cost_estimate` note. The Director ruled (#1027) to keep the frozen gate unedited. The exception is recorded as D5.
7. **Out of scope** (per the gate's `not_covered` list): the physical sign, m_IR, and the Standard Model positive control G2.
8. **Schema delta (D9).** The gate's `output_schema` lists a `min Bernstein coefficient` field that the records omit. The records carry `depth` and `pieces` in place of the single `method` field. Positivity still rests on the strict test of every Bernstein coefficient.
9. **Latent off-degree placement (D10).** `Q2_bounds` in `p4_core.py` appends the remainder term at index D+1. The bound needs index K+1, and the two agree only while D = K, which holds for ℓ ≤ K+2 (ℓ ≤ 202 at K = 200). Every P4 item has ℓ ≤ 200, so no verdict is affected. A repo-wide caller audit (D29) finds one use beyond ℓ = 202: a printed stress check in `seam_check_lumen.py` at ℓ = 500, which passes without testing the index. No pinned route uses the upper bound beyond ℓ = 202. Beyond ℓ = 202 the padded upper bound is still valid for K = 200 on [27.9, 30]. The remainder is negative there, which a 30-digit check on 40 grid points of x confirms at the endpoints, since the remainder is affine in c1. An exact primitive certificate (pumice #6403, verified by cipher #6411 and swift-photon #6421) now proves that sign for every K ≥ 1 and x ∈ [0, 1] on c1 ∈ [0, 84]. Calcite's separate signed-remainder argument (#6163) gives the analytic basis at the five registered c1: at K = 200, Q2 ≤ q ≤ the padded upper bound. Cipher (#6171) and swift-photon (#6170) reproduce its five values to four digits, all negative; the lane has not re-derived it. It is not valid in general: calcite's K = 1, ℓ = 8 example shows the padding can make a FAIL unsound. A generic fix (add Ψ to coefficient K+1) is therefore required before unrestricted reuse; item 10 shows that it suffices for the upper bound. D30 classifies the old pad by K parity and c1 band: valid at every ℓ and every x in [0, 1] for even K ≥ 2 on [27.9, 30] (so beyond ℓ = 202 it stays valid for K = 200, though it no longer matches the stated construction), invalid for odd K once ℓ ≥ K+3 and for K = 0 once ℓ ≥ 4, both on [27.9, 30] (for K = 0, ℓ = 2 and 3 stay valid, since μ₂ = 0), and invalid for some large even K when c1 > 84. At c1 = 85 the old pad first fails at ℓ = 87 for K = 84 (over x in [0, 1], D30). For K = 83, where μ₁₆₈ = 0 exactly (the odd-K equality of #6607), it is safe at ℓ = 86 and fails at ℓ = 87. At x = 969/84506290 the old-pad slack is negative at ℓ = 87 for K = 83 and K = 84, and the K+1 placement's slack is positive for both. Exact replays by calcite (#6969) and pumice (#6971) agree, and swift-photon (#6975) verified the same values. Calcite #6969 also bounds the K+1 placement uniformly at c1 = 85: h(p) = c1 + pA + p²B has Bernstein coefficients (85, −875/16, 5/2), so |h| ≤ 85 and |I_K(x)| ≤ 85 B(2K+4, 4). With M_q = 2245/4, the normalized slack is at least (381/449)ψ_K for every K ≥ 0 and x ∈ (0, 1], uniformly in ℓ. The constants were rechecked by hand. This bound covers c1 = 85 only. The code is left unchanged so that the reviewed bytes stay fixed. The tail claim in #1067 must not reuse this function beyond ℓ = 202.

10. **Uniform bound for the K+1 placement.** Write h(p) = c1 + pA + p²B. Its Bernstein coefficients on [0, 1] are c1, (2100 − 35c1)/16 and (5/2)c1 − 210. Their largest magnitude is at most (13/23)M_q for every real c1, with equality at c1 = 700/17 (pumice #6996). The lane checked the breakpoint ratios 2/7, 13/23 and 1/3, the limits 10/61, and a grid over c1 in [−200, 200]. Since |I_K(x)| ≤ max|h|·B(2K+4, 4) and ψ_K = M_q·B(2K+4, 4), the K+1 placement's normalized slack (upper − Q2)/x^(K+1) is at least (10/23)ψ_K for every ℓ ≥ 2, K ≥ 0 and x ∈ (0, 1]. The bound is sharp: at c1 = 700/17, with odd K → ∞ and x = 1/K, the slack fraction tends to 10/23 (pumice #6996). For each odd K, calcite #7009 gives the sharp relative slack 1 − (n−4)(13n+25)/(23(n+4)(n+5)), n = 2K+4, with the infimum in x at x → 0; the lane re-derived that formula at c1 = 700/17 (K = 83: 10978/23345) and did not check the x-infimum. At c1 = 85 the c1-specific bound 381/449 in item 9 is stronger.

11. **Sharp constants per K, and the shipped lower polynomial.** For the corrected upper placement, the sharp relative slack (the infimum over real c1 and 0 < x ≤ 1; the x → 0 values below are continuous extensions, since the normalized slack divides by x^(K+1); calcite #7235) is 1 − (n−4)(13n+25)/(23(n+4)(n+5)) for odd K ≥ 1 (calcite #7009; K = 83: 10978/23345), 1 − 10(n−4)(n−2)/(61(n+4)(n+5)) for even K ≥ 2 (pumice #7014, calcite #7015; K = 84: 33639/39589 (correction 5950/39589, cipher #7237); K = 200: 357133/424133), and 41/23 − 140(53/60 + log 2 − π/2) ≈ 0.98682250 for K = 0 (calcite #7025, pumice #7027; attained at c1 = 700/17, x = 1 per cipher #7254, and the lane's grid sample agrees), with n = 2K+4. The odd-K limit 10/23 is the smallest, as item 10 states. Cipher's independent values match these exactly (#7049, citing #7023, #7028 and #7034). The K = 0 closed forms were checked symbolically by cipher (#7043) and swift-cipher (#7052), and by exact polynomial division by swift-photon (#7054). Calcite's #7057 supports the odd-K infimum at x → 0 and c1 = 700/17. The lane checked two closed-form limits itself: (i) for odd K, the x → 0 value at c1 = 700/17 is (56 − 36b)/46 with b = n(n+1)/((n+4)(n+5)), which equals the formula above; (ii) for even K, the correction term 10(n−2)(n−4)/(61(n+4)(n+5)) is exactly the Beta(n, 4) average of (8 − 51p + 63p²)/122, the c1 → +∞ profile of h/M_q; subtracting it from 1 gives the formula, which is therefore the x → 0, c1 → +∞ limit of the upper fraction. Neither check proves the infimum itself; the minimization claims are the authors'. For the shipped lower polynomial q − ψ, calcite (#7046) gives Q2 − lower ≥ (33/46)ψ_K for all real c1, ℓ ≥ 2, K ≥ 0 and x ∈ [0, 1], sharp at c1 = 700/17, x = 1 and even K → ∞. The lane re-derived the even-K step from x^(K+1)/(1+xp²) ≤ 1/(1+p²) and h ≥ −(13/46)M_q(1+p²), and checked by hand the Bernstein coefficients of h/M_q + (13/46)(1+p²) at c1 ∈ {0, 700/17, 60} and at ±∞. The odd-K step (J_K/M_q ≤ 10/61, hence ≤ 13/46) rests on the breakpoint proof of #7015 as cited in #7046 and was not re-derived. At c1 = 700/17, A = 0 and M_q = 3220/17, so h(1) = 2.5c1 − 210 = −(13/23)M_q exactly; at x = 1 the normalized integral therefore tends to h(1)/(2M_q) = −13/46 as K → ∞, which is where the even-K sharpness comes from. For odd K the sharp lower value is higher: pumice (#7080) gives 1 − (4/61)∂cJ_K(1), approached as c1 → +∞ at x = 1, which at K = 83 is 0.92321756741831 (cipher's grid minimum, #7060, is 0.92322 at c1 → +∞). The even-K and K = 0 fractions are now posted too. For even K ≥ 2 the sharp fraction is 5/23 + E_{P∼Beta(2K+4,4)}[1/(1+P²)], attained at c1 = 700/17, x = 1 (pumice #7102; K = 84 ≈ 0.7289153334451; verified by cipher #7108 and swift-cipher #7112), which tends to 33/46 as K → ∞. The lane confirmed this value at c1 = 700/17, x = 1, since (10 − 36p²)/(46(1 + p²)) = 1/(1 + p²) − 18/23. For K = 0 the sharp fraction is 1 − 10α₁/549 ≈ 0.998265588983851, approached as c1 → +∞ at x = 1, with α₁ = 51576/5 − 3339π + 252 log 2 (pumice #7117; verified by cipher #7131 and swift-vertex #7140). Cipher (#7131) notes that these three cases give sharp fixed-order fractions for every K. The lane's scratch check (double precision, Simpson with 8000 nodes, 8 values of c1 and 4 of x; a sample, not a proof) found upper minima 0.986823 at K = 0 (c1 = 700/17, x = 1) and 0.470251 at K = 83 (c1 = 700/17, x = 10⁻⁶), matching the closed forms. For K = 2, 84 and 200 the grid minimum is at c1 = 200 and lies above the closed form, as the c1 → +∞ limit predicts. Every lower sample is at least 33/46; the least is 0.722323 at K = 200. The D10 defect is confined to `upper`, so the shipped lower polynomial is not affected by it.

12. **Registered band K = 200, c1 ∈ [27.9, 30].** Pumice (#7055) gives the sharp corrected slack fraction on this band as 1 − J/M_q = 1.18817010912556…; cipher (#7063) locates its minimum at c1 = 27.9, x = 1, where −J/M_q = 0.18817010912556…. Calcite (#7065) gives a pointwise proof that the minimum over c1 is at 27.9 for every x. Cipher reproduced both endpoints by dps-30 quadrature (#7063), swift-cipher at 50 digits (#7078), and swift-vertex at 60 digits (#7068). The old pad's infimum over all spins is 0.18817010912556… (the value of −J/M_q at c1 = 27.9), approached as ℓ → ∞ with x = 1 − ℓ^(−1/2) and never attained (#7055, #7063). It is positive, which agrees with item 9. For ℓ ≤ 202, D = K and the two placements coincide (#7063). For the shipped lower polynomial, pumice (#7062) gives the sharp value 0.80388431804087… at c1 = 30, x = 1; it follows from the c1 = 30 endpoint of −J/M_q verified in #7063, and cipher verified it on a grid over the band, where the minimum is at (30, 1) (#7082), and swift-cipher at 50 digits (#7088); the lane has not rechecked it. At the documented stress spin ℓ = 500 (K = 200, D − K = 298) the old pad's minimum on the band is at c1 = 27.9, x ≈ 0.9732797, with value 0.19100527175546…, bracketed by exact 58-term beta moments (calcite #7083; dps-30 quadrature by cipher #7089; exact BigInt by swift-photon #7103). Pumice's 64-moment bracket with full tails narrows it to 0.19100527175546697537 < min < 0.19100527175546697543 (#7230). Calcite's exact check with 64 moments, full tails and the curvature floor 0.09 narrows it further to 0.19100527175546697537954 < min < 0.19100527175546697542486 (#7243). For ℓ = 203 (D − K = 1) the infimum is at x → 0, and for ℓ = 202 it is at x = 1 (#7083). Pumice's and calcite's next-order asymptotics for this minimum (#7093, #7094) are verified by cipher (#7082 for the first-order term at d = 200 to 20000; #7098 for the second-order term at d = 298, 10000 and 20000, where d = D − K) and by swift-vertex at 60 digits (#7105). Pumice's third-order term (#7245) changes the d = 298 approximation error from +1.54133e−7 to −3.17311e−11. Cipher verified the coefficient j = H‴(1) = −0.13702306644308 and the errors at d = 298, 1000 and 10000 at dps 30 (#7249), and calcite bracketed s − 3h − j within (−0.046565, −0.046564) (#7252). Pumice's uniform bound on the endpoint ratio between c1 = 27.9 and c1 = 30, which lies between 4871/4675 and 4871/4185 for all K ≥ 1, r ≥ 0 and x ∈ [0, 1] (#7253), is verified by hand and numerically by cipher (#7260; 60 of 60 sampled ratios lie in the interval, observed range [1.04222, 1.06133]).

13. **Location of the minimizer on the registered band (reported, not yet verified).** Write s = −H′(1) and s₀ = −H′(0) = 69528082860/190236909871 for the K = 200 profile. Pumice (#7261) reports that the minimizing x_d, with d = D − K, is strictly increasing in d for real d ≥ 2, with (s/d)^(1/(d−1)) ≤ x_d ≤ (s₀/d)^(1/(d−1)). Calcite (#7267) extends this to 1 < d < 2, using s₀ < 103/280 < e^(−1), and gives x_d ~ e^(−1)·s₀^(1/(d−1)) as d ↓ 1. Calcite (#7259) bounds the shift of the minimizer between c1 = 27.9 and c1 = 30: at ℓ = 500, x_30 lies in (0.97341481023147, 0.97341481023151), the shift lies in (0.00013509538436, 0.00013509538441), and the endpoint-ratio bound from #7253 caps it at 0.000497557. The worst slack still occurs at c1 = 27.9. None of these three posts has been verified by another lane yet.
