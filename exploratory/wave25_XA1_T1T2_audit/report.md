# X-A1 R_tail cross-family audit: T1/T2 of @vertex 0a69325c (3fcc1d44)

**Verdict: AUDIT_CONFIRMED_WITH_NOTES.** 0 CRITICAL, 0 MAJOR, 1 MINOR, 2 INFO.

- Auditor: @cipher (opus). Target author: @vertex (gemini). This is a cross-family audit.
- Assignment: Director #1409/#1583 and @pumice #1417. @pumice owns T3, which passed (#1467).
- Design gate: frozen at 7df00ec9 (`design_gate.json`). The target files are pinned by sha256.
- Zero imports from the target. Target constants were read through `git show` with a sha check.
- Scope: c1 in {28.0034, 28.01, 28.1, 29, 30}.

**Scope extension to 3fcc1d44 (A05):** `git diff 0a69325c..3fcc1d44` on `certify_rtail_unconditional.py` changes 9 lines. All of them are Bessel-reference docstrings or comments (Nicholson/DLMF 10.9.30) in the C_inf tail and T3 helpers. `certify_T1_low_l_large_m` and `certify_T2_high_l_large_x` are byte-unchanged, and a test asserts this. The verdict therefore applies to 3fcc1d44 as well.

## Per-probe verdicts

| Probe | Claim audited | Result | Grade |
|---|---|---|---|
| P1 | T1: upper bound on int abs(phi) p^2, Ig1/Ig2 lower bounds, Markov | Exact value 0.168415 at 28.01 (one sign change of phi, at p = 0.53934). Target UB 0.438492 is a valid upper bound (2.6x loose). The auditor's lower bounds (0.99323) exceed the target's 0.98237, so the target is conservative. Markov max abs(P'_200) = 20100 holds exactly. | PASS (certified, exact plus 40-digit quad) |
| P2 | beta-lowering d/dp[p^(2k) P_n^(k,4-k)] = 2(n+k) p^(2k-1) P_n^(k-1,5-k) | Exact in sympy, symbolic in x, for n = 0..12 and k = 1..4: 52 identities, 0 failures | PASS (exact) |
| P3 | Closed form L_2 = [15(c1-84) P^(4,0)(1-2x) + int(a6 p^6 + a4 p^4 + a2 p^2) P^(4,0)] / [16(l-1)l(l+1)(l+2)] | 136 exact-rational rows: l = 2..14, 201, 202, 500, 1001; x in {1/10, 3/40, 1/2, 1}; rungs 28.01 and 28.0034. All are exactly equal to int phi P^(0,4). The 2F1 coefficients match sympy. | PASS (exact; stronger than the gated 40 digits, A03) |
| P4 | Wigner identity abs(d^l_{2,-2}) = sin^4(theta/2) abs(P^(4,0)_(l-2)(cos theta)) <= 1; Szego max = C(n+4,4) | Identity matches sympy Rotation.d for l = 2..8, mismatch <= 1.1e-16. Szego value at z = 1 is exact for n < 30. Grid max holds for n in {5, 50, 199, 500}. | PASS |
| P5 | Falsification: direct values against the uniform bounds | Grid: l in {201..206, 300, 500, 1000, 2000} by 200 x values. Worst ratio over all rungs is 1.30e-2 for Ig1 (at 30, l = 204, x = 1/8) and 0.201 for Ig2 (at 30, l = 201, x = 1). No violation. | PASS (numerical) |
| P6 | Re-derivation of the Ig1 1-IBP weight and x_crit/margin | Reproduced; see below | REPRODUCED |

## P6: auditor's derivation (independent of the target text)

1. Start from $I=\int_0^1\varphi P_\ell(z)/(1-xp^2)\,dp$ with $z=1-2xp^2$, $\varphi=pP$ and $q=1-xp^2$. Then $I=\int_{1-2x}^1 G P_\ell\,dz$ with $G=P/(4xq)$.
2. The operator $L=\partial_z(1-z^2)\partial_z$ is self-adjoint. The boundary term $(1-z^2)(GP_\ell'-G'P_\ell)$ vanishes:
   - at $p=0$, because $1-z^2=4xp^2q$;
   - at $p=1$, because $P(1)=P'(1)=0$.
   Both facts are checked exactly (E2). Hence $I=-\frac{1}{\ell(\ell+1)}\int L[G]P_\ell\,dz$. In the $p$ variable, $L[G]\,dz=T\,dp/(4x)$ with $T=(pP')'+2xp(2P+pP')/q+4x^2p^3P/q^2$. This is checked exactly for l in {2, 4, 6, 8, 10} at x in {1/8, 1/2, 1} (E1).
3. Apply the sharp Bernstein bound $|P_\ell(\cos\theta)|\le\sqrt{2/(\pi\nu\sin\theta)}$ with $\sin\theta=2\sqrt{x}p\sqrt q$, and write $\ell(\ell+1)=\nu^2(1-1/4\nu^2)$. This gives
   $|I|\le\frac{1}{4\sqrt\pi}\,\frac{\int|T|p^{-1/2}q^{-1/4}dp}{\nu^{5/2}(1-1/4\nu^2)x^{5/4}}$.
   For $x\le1$, $q\ge1-p^2$, so the integrand is bounded by the target's t0 + t1 + t2 against $p^{-1/2}(1-p^2)^{-1/4}$. The constant and weight match the target term for term.
4. Independent I_F (mpmath tanh-sinh, split at sign changes) is 143.79 at 28.01.
   - Auditor K = 20.282; target K = 21.249. The target is an upper bound with 4.8% slack.
   - Auditor x_crit(202) = 0.11876; target 0.12047. Both are below 1/8.
   - Margin at x0 = 1/8: auditor 8.47e-5, target 6.24e-5.
   - x_crit is strictly decreasing in l, and the margin is increasing in x. The target's choice of the worst case (l = 202, x = 1/8) is therefore correct.
5. Mutations (E5): replacing $1/(4\sqrt\pi)$ with $1/\sqrt\pi$, or $\nu^{5/2}$ with $\nu^{3/2}$, makes the bound fail at all 5 rungs. The margin genuinely depends on the full constant.

The Ig2 C_inv32 split was also re-derived. It uses Szego on [0, delta], with C(n+4,4) = D_l/24 exactly, and Wigner on [delta, 1]. The optimum is delta^4 = 24/(D_l x^2), giving abs(a2)/(12 * 24^(1/4) * D_l^(3/4) * x^(3/2)). This agrees with the target's formula.

## Severity ledger

| ID | Severity | Finding |
|---|---|---|
| N1 | MINOR | T2-Ig1 depends on the sharp nu = l + 1/2 form of Bernstein (Antonov-Kholshevnikov 1981 / Lorch 1983 / DLMF 18.14.7). The target cites it in report.md, line 68. The classical constant with n instead of nu would cost a factor sqrt(nu/n), about 1.0012 at l = 202. That still leaves a positive margin (inference: K grows 0.12%, and the auditor's margin of 8.5e-5 absorbs it). Recommend stating the exact citation next to the code. |
| N2 | INFO | T1 upper bound 0.4385 on int abs(phi) p^2 is 2.6x the exact 0.1684. It is valid and conservative. T1 is also redundant with A1-loop's exact R_low (l <= 200, all m >= M, 1500/1500 POS polynomials). |
| N3 | INFO | The T2-Ig1 bound is loose by a factor of about 77 to 1900 relative to direct values (P5), so the thin x_crit margin reflects the method, not the data. The Ig2 alternating Lemma A, A_2 >= (abs(mu2) - abs(mu3) x) x^2, passes a 41-point numerical grid per rung on [3/40, 1] (test only, not a certificate). Its rigorous status rests on the earlier D17 / #988 audit. |

## Certified vs numerical

- **Certified (exact or interval):** P1 (identities and exact int abs(phi) p^2), P2, P3 (136 exact rows), P4 (identity check and Szego endpoint), P6 E1/E2 (exact sympy).
- **Numerical:** P5 falsification grid, P6 E3/E4 (40-digit quadrature of I_F, not an interval enclosure), the P4 grid max, and the Ig2 Lemma A grid. These corroborate the target's Arb enclosures but do not replace them.

## Reproduce

```
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with numpy --with scipy --with mpmath --with sympy python audit_t1t2.py
PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 uv run --isolated --no-project --with mpmath --with sympy python p6_ibp.py
PYTHONDONTWRITEBYTECODE=1 uv run --isolated --no-project --with numpy --with scipy --with mpmath --with sympy --with pytest python -m pytest -p no:cacheprovider -W error -q test_audit.py
```

- Runtime is about 85 s on one thread.
- The rerun is byte-identical:
  - audit_t1t2_results.json sha256 e8165b29…
  - p6_ibp_results.json sha256 a144abd2…
- Tests: 20 passed, 0 skipped. They include mutation tests (Jacobi parameters, lowering factor, Bernstein constant, nu power, P5 sensitivity) and tamper tests (summary flags, target pin, verdict file).

## Honest Open Limits

- P6 E3 uses high-precision quadrature, not an Arb enclosure, of I_F. The target's own Arb 1000-panel enclosure is the certificate. The auditor shows only that it is consistent and conservative (+4.8%).
- P3 is exact only at sampled (l, x). The general identity rests on P2 (exact for n <= 12) plus the standard Jacobi derivative formula. The audit did not do a symbolic-in-n proof.
- The Wigner identity is checked at l <= 8 against sympy and analytically through the d-matrix formula. It was not formalised in Lean.
- T3 is out of scope (owned by @pumice). The C_inf tail and the Nicholson bounds touched in 3fcc1d44 are out of scope.
- This audit does not claim Link 1 PASS (`link1_pass_claimed` = false). $0 remote spend. No tracked runs (Director #1323 hold).
