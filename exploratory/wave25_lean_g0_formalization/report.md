# Lean-G0: pure-Init Lean 4.36.0 certificates for the G0 identities

Lane: cross-lab formalizer paired with @cipher (opus), Link 1 A1-loop. Base `70cee3f`. Design gate frozen in commit `32e1adb` before any computation. Builder reference: branch `wave25/A-hgamma-cipher`, commit `0cc000f`. Local CPU only, 0 tracked runs, $0 remote spend, no push, no PR, no edits outside this folder. No figures were produced.

## Scoreboard entry (Link 1)

This lane moves Link 1 only by machine-checking the exact algebra of the G0 functional that the A1-loop builder uses. It supplies none of the LINK1-PASS items of erratum 60: no declared spectrum, no matched Wilson box, no L1-d enclosure and no positive control. It certifies no positivity.

## Verdicts per required item

| Item | Verdict | Basis |
|---|---|---|
| G0a: int_0^1 phi dp = 1 identically in c1 | VERIFIED_PASS | Lean `G0a_int_phi`; Python exact re-derivation; the two agree |
| G0b: int_0^1 phi p^2 dp = 0 identically in c1 | VERIFIED_PASS | Lean `G0b_int_phi_p2`; Python exact |
| G0c: no p^-2 term (no 1/m divergence) | VERIFIED_PASS | Lean `G0c_no_inverse_square`; Python exact |
| G0c: coefficient of log(1/m) is c1 | VERIFIED_PASS | Lean `G0c_log`; Python exact |
| G0c: m^0 part of int_m^1 phi/p^2 is 42 - 91 c1/30 | VERIFIED_PASS at coefficient level | Lean `G0c_const`; Python exact |
| G0c: O(m^k) remainders | OPEN | Polynomials in m, vanishing as m -> 0; not formalised |
| G0d algebra: b^-1, b^-3, b^-5, b^-7 coefficients | VERIFIED_PASS, given the M_n inputs | Lean `G0d_b1`, `G0d_b3`, `G0d_b5`, `G0d_b7` and `mellin_M*` |
| G0d analytic validity of the Mellin series | OPEN | Outside pure Init; numeric observation only (below) |
| Builder gate equations (3.42), (3.44), (3.49) against the paper | OPEN | Not re-checked against the PDF in this lane |

Headline values, exact. Each entry is a + b c1, shown as (a, b):
- G0a = (1, 0). G0b = (0, 0).
- G0c log coefficient = (0, 1). G0c constant = (42, -91/30).
- Mellin coefficients: b^-3 = (-525/2, 75/8). b^-5 = (19845, -1575/4). b^-7 = (-850500/8, 14175/8).
- Mellin constants: M_0 = 1, M_2 = -1, M_4 = 9, M_6 = -225, and M_n = 0 for odd n >= 1.

## Certified versus numerical

- **Certified (exact, machine-checked).** G0a, G0b, G0c (no p^-2 term, log coefficient, m^0 constant) and the G0d algebraic reduction given M_n. Each is checked two independent ways: a Python re-derivation using `fractions.Fraction` only, and Lean 4.36.0 kernel `decide` in pure Init. The two agree coefficient by coefficient (`test_lean_values_match_python_exactly`).
- **Mellin constants.** The closed form agrees with the mpmath Gamma-ratio `2^n Gamma((n+1)/2) / Gamma((1-n)/2)` to 1e-39 for n = 0 to 6 (`g0_identities.json`).
- **Numerical, not certified (G0d asymptotics).** `g0d_numeric_check.json` labels this observation NUMERICAL and sets no gate. I(b) = int_0^1 phi J0(bp) dp, times b^3, approaches 75(c1-28)/8: 9.375 at c1 = 29 and 18.75 at c1 = 30. At b = 1600 the residual against the Mellin series is about 1e-3 of the leading term. The residuals oscillate and shrink with b, as expected from an endpoint at p = 1.

## Lean scope and tooling

- File `G0Cert.lean`: 14 theorems. Compile exit code 0, stderr empty, no warnings. `#print axioms` gives only `propext`, `Classical.choice`, `Quot.sound`. No `sorry`, no `native_decide`, no declared axioms.
- Representation: Int, Nat and List only. Each number is an affine pair (a, b) of rationals. Each rational is (num, den) with no normalisation, and equality is decided by cross-multiplication.
- Live mutations, recorded in `mutation_results_lean.json`. Three changed Lean files each fail to compile: M1 changes the constant 42 to 43, M2 changes 75/8 to 76/8, M3 changes -3780/8 to -3781/8.
- One Python mutant (M4, a2 c1-coefficient -51/8 to -52/8) is detected: the G0b and G0c checks fail.

## What this does NOT establish

1. That phi(p) matches HMRV Example 1 (arXiv:2203.08164v2). The identities are checked for the phi written in the gate. Checking the source equations against the PDF (sha256 5e36...) is outside this lane and stays OPEN.
2. Validity for real-valued c1 as a Lean theorem. Pure Init has no reals, so "for all c1" means an identity of affine coefficients. c1 enters every checked quantity linearly, so this is the content of the claim. Real-valued integration is not formalised.
3. The analytic asymptotics of G0d: that the p = 0 Mellin series is the non-oscillatory large-b expansion of int_0^1 phi J0(bp) dp, with the p = 1 endpoint contributing only oscillatory terms suppressed by the (1-p)^3 zero. This is supported by the numerical observation but is not proved.
4. The O(m^k) remainder in G0c.
5. Anything about G1 positivity, R_tail, the G2 Standard Model control, or LINK1-PASS.

## Findings

- **MINOR (builder comment, no value changed).** The G0d block of `g0_exact_algebra.py` says the odd powers p^1 and p^3 survive and the even powers vanish. The code does the opposite: the Mellin constant vanishes for odd n because Gamma((1-n)/2) has poles, and survives for even n. Here n = 2, 4, 6 carry the nonzero terms. The printed coefficients are correct, and only the comment is inverted.
- **MINOR (own gate wording).** Gate item M4 reads "uses 51 instead of 52". The mutation actually run changes the a2 c1-coefficient from -51/8 to -52/8. The test implements the executed change. Recorded as decision D7.
- **No MAJOR or CRITICAL findings.** All four builder identities (G0a, G0b, G0c, G0d coefficients) are reproduced exactly. The G0c constant was also checked by hand: sum over n >= 2 of phi_n/(n-1) = 42 - 91 c1/30.

## Reproduce

From this folder:

```
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -I g0_independent.py
ELAN_OFFLINE=1 /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean G0Cert.lean > lean_output.txt
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -W error -v
```

The numerical observation is regenerated by `python3 -I g0d_numeric_check.py`. Its output is a NUMERICAL observation, not a gate.

## Honest Open Limits

- G0d analytic validity is not established by this lane. The numerical agreement is consistent with the Mellin series, but it is not a proof.
- Lean checks exact coefficient identities only. Real-valued integration is not formalised, and the O(m^k) remainder in G0c is not covered.
- The expected values come from the builder's gate. The independent derivation reproduces them from the stated phi(p). It does not verify that phi(p) matches the source paper.
- Nothing here bears on positivity, LINK1-PASS or any physical sign.
