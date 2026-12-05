# HMRV arXiv:2203.08164v2, Example 1: source transcription audit

Branch `research/wave25-hmrv-ex1-source-audit-2026-12-04`, base `70cee3f`. Gate frozen in commit `5da058f`, before any check. Amendment 1 committed as `996b347`, before any E1 numerics. Local CPU only. 0 tracked runs, $0 remote spend, no push, no PR, nothing outside this folder. No figures produced.

## Scoreboard entry (Link 1)

This audit does not move LINK1-PASS. It checks the source transcription that the G0 and G1 kernels depend on. It supplies none of the erratum-60 items (no spectrum, no matched Wilson box, no L1-d enclosure, no positive control), and it certifies no positivity.

## Verdicts

Labels: VERIFIED_PASS is exact or machine-checked. NUMERICAL is labelled numerical.

| Item | Verdict | Basis |
|---|---|---|
| S1: closed form (3.43) expands to the (3.48) coefficient list, n = 0..7 | VERIFIED_PASS | Exact, Python and Lean agree on all eight coefficients |
| S2: normalization (3.42), int phi = 1 and int phi p^2 = 0 | VERIFIED_PASS | Exact, Python and Lean |
| S3: residue (3.44), no p^-2 term, log coefficient c1, m^0 part 42 - 91 c1/30 | VERIFIED_PASS | Exact, Python and Lean |
| S4: tail (3.49), -phi_2 = 75 (c1 - 28)/8 | VERIFIED_PASS | Exact, Python and Lean |
| K1: P_l(z) = 2F1(-l, l+1; 1; (1-z)/2), l = 0..12 | VERIFIED_PASS, NUMERICAL | mpmath at 50 digits, max error 1.3e-50 |
| K2: direct Ig1 equals x^2 (P_l(1-2s) - s)/(1-s), even l | VERIFIED_PASS, NUMERICAL | mpmath, max relative error 2.4e-49 |
| K3: direct Ig2 equals x^2 (s/(1+s) + 2F1(2-l, l+3; 1; s)) | VERIFIED_PASS, NUMERICAL | mpmath, max relative error 1.6e-50 |
| E1 primary: p = 1 endpoint amplitude, fitted to 6 h(1) sqrt(2/pi), h(1) = 5c1/2 - 210 | VERIFIED_PASS, NUMERICAL | Relative deviation of the fitted amplitude +6.6e-4 at c1 = 28.5 and +6.4e-4 at c1 = 31. Sine part about 6e-6 of the amplitude. Quadrature noise 1e-18. Mutants M8, M9, M10 all fail |
| E1 secondary: pointwise |I - S - E| <= 0.25 |E| at six grid points | **FAIL (pre-registered rule)** | Fails at b = 750 for both c1, ratio 0.33. Cause in the rule (see below). Not overridden |
| Text-level items: Bessel limit (3.18)-(3.20), spin content (3.3), (3.8), (3.9), measure | Read, consistent, OPEN for re-derivation | Stated from the text, not recomputed |

**Overall E1 under the pre-registered rule: NOT PASSED**, because the secondary check failed. The primary amplitude test passed.

## Findings

- **VERIFIED_PASS.** No transcription error in (3.42)-(3.49) against the builder's phi and kernels. The paper's own (3.48) coefficient list is the exact expansion of its closed form (3.43).
- **MINOR (audit design, this unit).** The pre-registered pointwise E1 rule divides by |E|, which nearly vanishes at a node of cos(b - pi/4). It failed at b = 750 for both c1. The physics is not in question; the rule was ill-posed. Recorded as FAIL, not overridden.
- **MINOR (carried from the Lean-G0 report, builder's file).** The G0d comment in `g0_exact_algebra.py` says the odd powers survive and the even powers vanish. The code and the printed values say the opposite, and the values are correct. Unchanged; the comment is still inverted.
- **OPEN.** Re-derivation of the Bessel limit (3.18)-(3.20), a PDF-image check, and a non-Claude re-run of the exact checks.
- **CRITICAL: none. MAJOR: none.**

## What the source says

- (3.43) is phi(p) = (1-p)^3 (p/M) [c1 + (p/M)(2100 - 51 c1)/8 + (p/M)^2 63(c1 - 60)/8]. The builder's phi and the Lean-G0 phi are this closed form, with M = 1.
- (3.48) lists C_inf(b) = c1 C_{0,1} - 75/8 (c1-28) C_{0,2} + 30(c1-42) C_{0,3} + (2205 - 175 c1/4) C_{0,4} + 30(c1-56) C_{0,5} - 63/8 (c1-60) C_{0,6}. Its coefficients are exactly phi_n, n = 1..6 (S1). The paper's own algebra is internally consistent. No transcription error was found in phi.
- (3.42) normalization and (3.44) residue match S2 and S3 exactly. (3.44) has a plus sign on the graviton pole, which matches the builder's G0c.
- (3.49) states the large-b coefficient 75(c1-28)/8 for b^-3, with an O(b^-9/2) remainder. This is -phi_2 (S4). The O(b^-9/2) remainder is the p = 1 endpoint term, checked in E1.
- (3.7)-(3.9) and the definitions after (3.9) give I_{g,1} = (u + m^2 2F1(-l, l+1; 1; -u/m^2))/(m^4 (u + m^2)) and I_{g,2} = (u + (u - m^2) 2F1(2-l, l+3; 1; -u/m^2))/(m^4 (u - m^2)). These match the gate, with P_l(z) = 2F1(-l, l+1; 1; (1-z)/2) (K1-K3).
- (3.3)-(3.5) give I_g|low = -1/(M_P^2 u) + g2 - 4 beta^2 u/M_P^2, with V^- for even l >= 0 (carrying I_{g,1}) and V^o for odd l >= 3 (carrying I_{g,2}). This is the spin content the builder's R_low covers.
- (3.18)-(3.20): C_{nu,n}(b) is the large-l, fixed-b limit to Bessel kernels, with nu = 1 giving J_0. This implies M_n = 2^n Gamma((n+1)/2)/Gamma((1-n)/2) (M_0 = 1, M_2 = -1, M_4 = 9, M_6 = -225, odd zero), which the Lean-G0 and Python checks use. Stated from the text, not re-derived.

## The endpoint term (E1)

For phi = (1-p)^3 h(p) with h(p) = c1 p + A p^2 + B p^3, the p = 1 endpoint of int_0^1 phi J_0(bp) dp gives, using J_0(z) ~ sqrt(2/(pi z)) [cos(z - pi/4) + sin(z - pi/4)/(8z)]:

- leading term: E(b) = 6 h(1) sqrt(2/pi) b^-9/2 cos(b - pi/4), with h(1) = 5c1/2 - 210. Swift-cipher's post 235 gives the same formula. I re-derived it here before the E1 run.
- next order, sine part only: sqrt(2/pi) [(51/4) h(1) - 24 h'(1)] b^-11/2 sin(b - pi/4), with h'(1) = c1 + 2A + 3B.

The primary fit matches the leading amplitude. Post-hoc diagnostics (labelled POST_HOC, not in the verdict) add two checks:

- The sine coefficient predicted analytically agrees with the fit to 8.5e-5 (c1 = 28.5) and 8.7e-5 (c1 = 31).
- With a b^-13/2 term added to the basis, the cosine coefficient at b^-11/2 drops from 271 to 0.01, and the amplitude agrees with 6 h(1) sqrt(2/pi) to 3e-8. The large cosine term in the two-level fit was therefore an unmodeled b^-13/2 term leaking across the narrow [250, 750] window. It is not a transcription problem. It comes from h''(1), which is large for this h (about -1327 at c1 = 28.5).

On known test polynomials (h = 1, p, p^2, p^3), where the non-oscillatory part is exact, the same fit reproduces the amplitude to 4e-4 and the sine coefficient to 9e-4 (POST_HOC).

## Why the secondary rule failed

The pre-registered pointwise rule is |I - S - E| <= 0.25 |E|. At b = 750, cos(b - pi/4) = 0.055, so |E| is about 4e-12 while the residual is about 1.4e-12. The rule divides by a quantity that nearly vanishes at a node of cos, so it is ill-posed there. The envelope-scaled residual |I - S - E| / (|a_pred| b^-9/2) is 4.8 percent at b = 250, 0.8 percent at b = 500 and 1.8 percent at b = 750 (POST_HOC). Those are consistent with the next-order size. The envelope-scaled rule would pass. It was not applied, because it was not the pre-registered rule. It is a candidate for a future gate.

## Disclosures

1. The E1 primary rule was set by amendment 1 (commit 996b347), before any E1 numerics.
2. Before the amendment, I had seen my own earlier residuals at c1 = 29 and 30 (the Lean-G0 run), and swift-cipher's post 235. E1 uses fresh values (c1 = 28.5, 31; b in [250, 750]) and not those earlier values.
3. The method-validation runs, the three-level fit, the analytic sine prediction and the envelope residual were added after the primary run. Each is labelled POST_HOC and is not in any verdict.
4. The alphaXiv extraction garbles some subscripts. The checks rest on equation content and coefficient lists, not glyphs.

## Cross-family flag

The builder (cipher, opus) and this auditor (haiku) are both Claude-family. This is not the cross-family audit the addendum asks for. The exact checks are reproducible from this folder, so a non-Claude agent can re-run them in about a minute: `python3 -I source_audit.py` and `lean SourceAudit.lean`.

## Honest Open Limits

- The source is an extraction, not the PDF image, so PDF-level typesetting was not checked.
- The Bessel-limit identification (3.18)-(3.20) and the spin content are read from the text, not re-derived.
- The endpoint expansion is supported to next order by POST_HOC diagnostics, not proved. Analytic validity of the full asymptotic series is not established.
- E1 secondary FAILED as pre-registered. Overall E1 is NOT PASSED under the pre-registered rule. The envelope-scaled version is a diagnostic and has not been adopted.
- Nothing here touches G1 (R_low, R_tail), G2 (Standard Model control) or any positivity statement. R_low is swift-cipher's P4 (independent Bernstein check).
- The paper's delta = 0.0033 and the ladder start 28.0033 are consistent with each other, but I did not re-derive delta.

## Reproduce

```
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 python3 -I source_audit.py
ELAN_OFFLINE=1 /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean SourceAudit.lean > lean_output.txt
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v
```
