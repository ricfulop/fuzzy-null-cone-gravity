# X26-1 independent audit of Wave 26 Track W26-1

**Verdict: REFUTED.** The bounded-spin cutoff bracket and the pinned replay passed. Two exact counterexamples defeat routes used to certify the coupled claim. The pinned Compton functional gives the wrong sign for the net $\beta^2$ term of two witnesses when its actual residue weight is used. The constant-weight interpretation gives the advertised low-energy coefficient and violates the lower envelope used to certify its high-energy kernel. Both interpretations give a negative high-energy diagonal at an allowed finite sharp cutoff. The UV gate also admits an input that violates its own single-channel bounds.

## Findings

Target paths below refer to commit `ab0ae252909ea3676fcc61daf1d6cb4ac542625e` unless another revision is specified.

| ID | Severity | Finding and evidence |
| --- | --- | --- |
| X26-1-C1 | CRITICAL | The $\beta^2$ subtraction does not follow from the certified Compton kernel. The pinned A3b residue gives $1759/660$ for $a=\frac34(1-p^2)$, leaving **positive** net terms in the pure-$g_2$ companion and the $2\times2$ RN-WGC witness. Using $a=3/4$ recovers $3$, but the stated lower envelope is false at $J=3,x=1$. See `exploratory/wave25_a_hgamma_dispersive/a3b/g2_preflight.py:7–18,49–70,93–100` at `21ccfbd5b052085b239457d56795436613c8f5db` and `exploratory/wave26_1_coupled_multichannel_eft_sdp/w2_coupled_multichannel_sdp.py:3186–3197,3373–3380,3780–3811`. |
| X26-1-C2 | CRITICAL | Applying the advertised IR cutoff as a lower limit on the full smearing gives a negative $h\gamma$ diagonal at $J=201,x=1/2,m_{\rm IR}/M=10^{-3}$, under both choices of $a$. The published positivity checks use the zero-cutoff polynomials. A different IR prescription would need its own dispersion identity and error bound. See `exploratory/wave26_1_coupled_multichannel_eft_sdp/report.md:16–18,87–94,148–155` and `exploratory/wave26_1_coupled_multichannel_eft_sdp/w2_coupled_multichannel_sdp.py:2343–2387,3250–3359`. |
| X26-1-M1 | MAJOR | The UV gate returns `ADMISSIBLE` for a grossly negative $g_2$ at a positive subnormal IR ratio. It also raises `OverflowError` for a huge integer and returns a non-finite margin for a finite-input product overflow. See `exploratory/wave26_1_coupled_multichannel_eft_sdp/uv_eft_gate.py:54–75,218–245,275–345`. |
| X26-1-M2 | MAJOR | The $\gamma\gamma$ band envelopes use the angular coordinate $b=(2J+1)\arcsin\sqrt{x}$. The coupled zone descriptions and other entries use $B=(2J+1)\sqrt{x}$. The $B=20$ and tail seams need a common-coordinate envelope covering the overlap. Inference from the coordinate transform and envelope composition. The independent samples remained positive at both seams. See `exploratory/wave26_1_coupled_multichannel_eft_sdp/w2_coupled_multichannel_sdp.py:1464–1471,1923–1950,3174–3176,3248–3339` and `exploratory/wave26_1_coupled_multichannel_eft_sdp/report.md:89–94`. |
| X26-1-m1 | MINOR | The witness upper-endpoint value rounds to $-2.7013\times10^{-21}$, but that rounded decimal is too negative to be a valid upper bound. $-2.70129\times10^{-21}$ is a valid upper bound. The same table calls $-61/572$ an $I_3$ value, while the calculation assigns it to $K_3$ and gives $I_3=-43/77$. See `exploratory/wave26_1_coupled_multichannel_eft_sdp/report.md:45–49` and `exploratory/wave26_1_coupled_multichannel_eft_sdp/w1_hgamma_g2_g3_sm.py:207–223,235–249`. |
| X26-1-m2 | MINOR | The HMRV citation in the executive summary expands the authors incorrectly. The paper is by Henriksson, McPeak, Russo, and Vichi. Eq. (1.12) gives $24.2571$ and the target arithmetic uses $24.257$. Both round to a $13.33\%$ reduction in the leading coefficient. See `exploratory/wave26_1_coupled_multichannel_eft_sdp/report.md:17,103` and `exploratory/wave26_1_coupled_multichannel_eft_sdp/w2_coupled_multichannel_sdp.py:3786–3788`. [HMRV v2, pp. 1 and 8](https://www.alphaxiv.org/pdf/2203.08164v2?page=8) |

## Pinned provenance and live replay

- Audit branch `research/wave26-audit-x26-1-coupled-multichannel-eft-sdp-2026-12-06`, based on `86058231da7fe02bdb454ce7ff76a36a8bbbe6a9`. Audit freeze `e172189bca20f2c9386efebaea22d366fecbca7b` precedes all live tests. The target branch tip matched `ab0ae252909ea3676fcc61daf1d6cb4ac542625e` at audit start.
- Ancestor checks returned 0 for `37e2de51df4232ac5de1b33b1e43e86c6a74e3d4` and target freeze `0ca79154fda28b8706021c386b576ce8e82e6bbc`. They returned 1 for each quarantine `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8` and `417c8bef2b3726c30a28f50eb7ae417347029945`.
- Both frozen files matched Git bytes at the target. SHA-256 of `exploratory/wave26_1_coupled_multichannel_eft_sdp/design_gate.json` is `f9d2abd37f7fdc8db7d68f02c53663aa20db2f577626b25c1e795ffdcbf0c839`. SHA-256 of `exploratory/wave26_1_coupled_multichannel_eft_sdp/verdict.py` is `7439598f94715c57720119577249fc33315dece094f169eecfed9add029db2e1`.
- Exact byte parity for **33/33** target files between Git, the detached pinned checkout, and the requested target scratch mirror. The byte manifest and the matching Wave 25 sources are in [exact.json](exact.json). The two comparator handoffs matched Git at `7e8661d1e0dd552c23fb8e0776f721bce96ef702` for A1c and `79ef657a32b8bd4e96be3877fcd3af076ea5fa86` for A5.
- `reproduce.py --check` returned 0, **133/133** graded scalar tamper controls caught. Isolated `pytest -p no:cacheprovider -W error` returned 0, **10/10** tests passed. Standalone Lean 4.36.0, build `611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`, passed with explicit `-j1`, **30** theorem axiom audits including **14** axiom-free, **0** warnings, **0** `sorry` or `admit`, **0** `Classical.choice`, and **10/10** live mutations rejected. See [replay.log](replay.log) and `exploratory/wave26_1_coupled_multichannel_eft_sdp/lean_verify.py:67–161`.
- The replayer checks stored result fields and exact identities alongside live Lean and gate checks. It does not regenerate the W1 or W2 continuum interval producers. Lean verifies rational statements and conditional matrix algebra. In particular, theorem 23 uses the integer factor $3$ as an input to the calculation and does not derive it from a Compton residue. See `exploratory/wave26_1_coupled_multichannel_eft_sdp/reproduce.py:349–457,650–677` and `exploratory/wave26_1_coupled_multichannel_eft_sdp/lean/Wave26CoupledEftSdp.lean:479–485`.

## Exact coefficients and Compton normalization

In the mostly-plus convention the pinned Erratum E1 action has $\beta_{\rm D}=+\alpha/(360\pi m^2)$ and $\beta_{\rm S}=-\alpha/(720\pi m^2)$ per unit charge. The linear term changes sign under $\beta\to-\beta$. The quadratic term is invariant. The positive photon term is $\gamma_{\beta^2}=4\int p^2\phi_g+5\int p^2\phi_f-\int p^2\phi_b$, with $\mu_{1,i}$ in target notation denoting the $p^2$ moment. Sources are `exploratory/wave25_a_hgamma_dispersive/results/beta_g2_handoff_v2.json:1–30` at `2c63746a2845e0e6d24b9b332226852aa703fb2a`, and `exploratory/wave26_1_coupled_multichannel_eft_sdp/w2_coupled_multichannel_sdp.py:3711–3734`.

Beta-function integrals of $\phi_{\rm univ}$ give $\mu_0=1$, $\mu_2=221/1980$, $c_1=23$ and $A_0=108$. $\alpha_3=3/4$ is a chosen rule weight. With $M=M_P=1$ and $t=-p^2$, the two low-energy pole residues of $(s+a)F$, $F=4\beta^2/s-1/(stu)$, sum to $1/t+4a\beta^2$. The positive heavy-side convention takes the negative of this expression. Thus the $\beta^2$ subtraction for $a(p)=\alpha_3(1-p^2)$ is $4\alpha_3(\mu_0-\mu_2)=1759/660$. The reported factor $3$ would require $\int\phi_{\rm univ}a=3/4$. For constant $a=3/4$, at $J=3,x=1$ the $\lambda_3$ Jacobi polynomial is $1$ and the physical diagonal is $1/4-\mu_2=137/990$. It lies strictly below the envelope $\frac14(1-\mu_2)=1759/7920$. The exact difference is $-2219/52800$ at the interior point $J=3,x=19/20$. Using the $p$-dependent $a$ retains that envelope at threshold and changes the standalone $h\gamma$ logarithmic coefficient from $23/3$ to $15180/1759$. [Exact arithmetic](exact.json)

| Witness | Exact $c_1$ | Change vs A5 | Change vs A1c | Net $\beta^2$ with $a(p)=\frac34(1-p^2)$ |
| --- | ---: | ---: | ---: | ---: |
| RN-WGC $2\times2$ | $1369209/20000$ | $-33.95\%$ | $-10.82\%$ | $+3836265541/64864800000$ |
| RN-WGC $4\times4$ | $1447409/20000$ | $-30.18\%$ | $-5.72\%$ | $-4807460459/64864800000$ |
| RN-WGC $5\times5$ | $1484209/20000$ | $-28.40\%$ | $-3.33\%$ | $-4807460459/64864800000$ |
| Pure $g_2$ companion | $4204739/200000$ | $-24.94\%$ | $-18.97\%$ | $+4854476287/72072000000$ |

The signed HMRV coefficient comparison is $(21.023695/24.2571-1)\,100=-13.32972614\%$. The A5 pure reference is $28.01$, and the RN-WGC reference is its Cartesian composition $28.01+4(18.909)=103.646$ with the A1c linear-$\beta$ bound. The A1c pure and RN-WGC coefficients are $25.944$ and $76.764$. These are coefficient comparisons. The positive residual prevents interpreting the pure-$g_2$ companion as a $\beta$-independent improvement by the stated cancellation. At $\beta=0$ the arithmetic comparison still holds. HMRV discusses the finite-cutoff large-impact-parameter obstruction in §3.1.4. [HMRV v2, p. 8](https://www.alphaxiv.org/pdf/2203.08164v2?page=8), [HMRV v2, pp. 28–29](https://www.alphaxiv.org/pdf/2203.08164v2?page=28)

## Independent continuum and crossing checks

The independent code evaluates the zero-cutoff signed integrands with Jacobi polynomials and two Gauss–Legendre orders, then takes leading principal determinants directly. The $\gamma\gamma$ diagonal uses the A1c correction to the sign of $I_{\beta^2,3}$ in HMRV Eqs. (3.7)/(3.9). At $y=1$ the two corrected double-pole numerators cancel as $1/4-(-1)^J(-1)^J/4=0$. The printed choice gives $1/2$. The $h\gamma$ and $h\psi$ crossed kernels are evaluated with signed Jacobi integrands, then subtracted as magnitudes to test the target's conservative diagonals. The audit also evaluates all 32 signs of the five matrix edges and includes points straddling the $B$ and $b$ seams, $x=0.1$, and the $J\le 200$ split. At $x=0$ the RN-WGC $V_-$ constant is exactly $\mu_{0,g}-\mu_{0,f}=0$. Active lower-spin blocks reduce in dimension when a helicity channel is absent. The independent full $5\times5$ sampling starts at $J=4$.

| Zone | Zone-point evaluations | Smallest sampled $D_5$ over all edge signs |
| --- | ---: | ---: |
| `R_low` | 88 | $1.360\times10^{-16}$ |
| `T3-compact` | 32 | $1.241\times10^{-13}$ |
| `T3-mid` | 46 | $3.116\times10^{-21}$ |
| `T3-tail` | 25 | $9.748\times10^{-21}$ |
| `T2` | 28 | $1.251\times10^{-18}$ |

All five minors were positive in each of the **219** zone-point evaluations and **7,008** sign configurations. The largest quadrature-order discrepancy for a kernel entry, scaled by the largest diagonal at the same point, was $4.43\times10^{-10}$. As one seam example, at $J=202$ and $x\simeq0.00243766$, $B=19.99594$ while $b=20.00407$. The sampled matrix was positive there. The stored seam checks include the corresponding difference near 130.

The sample checks verify the implemented zero-cutoff kernels at the listed points. Their scope is the sampled points and the stated crossing formulas. The exact regulator counterexample uses the same terminating Jacobi series as the independent cutoff audit. At $J=201$, $x=1/2$, $m_{\rm IR}/M=10^{-3}$, the constant-$a$ and $p$-dependent-$a$ $\lambda_3$ moments have rigorous upper bounds of $-4.18199\times10^{-6}$ and $-4.18218\times10^{-6}$, respectively. Both zero-cutoff moments are positive. The common omitted $m^{-6}$ factor is positive. Any additional off-diagonal entries leave a negative diagonal incompatible with PSD. [Block sampling](blocks.json), [Interval evidence](exact.json), [HMRV v2, p. 24](https://www.alphaxiv.org/pdf/2203.08164v2?page=24)

## Independently reproduced cutoff bracket

The exact endpoints are $1103611850583901/2500000000000000000$ and $882889480467121/2000000000000000000$. Their difference is exactly $10^{-19}$. At $J=200$, $z=9998431741958843/10^{16}$, the outward-rounded lower endpoint moment is $+9.67719670050155\times10^{-22}$ and the upper endpoint moment is $-2.70129678676410\times10^{-21}$. The signed enclosure resolves the refutation despite the rounded bound in the target prose. The omitted direct-cut integrands below the positive endpoint have a positive weight and positive alternating Jacobi sum, with successive-term ratio bounded below $1/100$ for both channels over that interval.

The independent lower-endpoint scan covered **796** spin/channel cases and **29,068** interval evaluations, with **14,932** accepted terminal cells across the four channels on $z\in[0,1]$. This establishes the bounded-spin bracket, including the sign at the specified witness, with no extension of the positive sharp-cutoff scan to $J>200$. [Interval evidence](exact.json)

## UV gate behavior and replay instructions

The separate black-box evaluator checks passed **18/21**. It correctly rejected the exact $M_{\rm eff}=0.5M_P$ boundary and larger values, rejected ordinary malformed inputs, and distinguished ordinary admissibility, single-channel rejection, and two coupled-only exclusions. At `m_IR_over_M=5e-324`, `g_2=-1e6` in dimensionless units and zero other Wilson coefficients, the input passes validation, the reciprocal overflows, and `log(1/eps)` becomes infinite. Using $-\log(\epsilon)$ gives a finite $L$ near 744.44 and a negative A5 single-channel margin below $-979{,}000$. All failing cases and statuses are in [gate.json](gate.json).

Use a detached checkout at the target commit, resolve `lean` through a wrapper that adds `-j1`, and set the numerical library thread counts to one. The audit used only local CPU with explicit single-thread settings for final evidence, zero remote compute spend and zero tracked runs. The first target replay set the thread environment and the final replay explicitly set the Lean command-line thread flag. The audited source, papers, and original target mirror were read-only. The standalone probes use Python 3.13.7, python-flint 0.9.0 for outward-rounded arithmetic, SciPy 1.18.1 and NumPy 2.5.5 for diagnostics, and a separate standard-library process for the public gate.

```bash
python -I -B TARGET_LANE/reproduce.py --check
python -B -m pytest -p no:cacheprovider -W error -v TARGET_LANE
python -I -B TARGET_LANE/lean_verify.py
python -B exact_checks.py TARGET_CHECKOUT TARGET_MIRROR --full-cutoff
python -B sample_blocks.py TARGET_CHECKOUT
python -B probe_gate.py TARGET_CHECKOUT
```

The numeric evidence does not use the target modules. The public gate is the program under test in its isolated child process. The branch commits and byte-identical artifact mirror preserve the frozen decision rules, report, independent code, and replay evidence.
