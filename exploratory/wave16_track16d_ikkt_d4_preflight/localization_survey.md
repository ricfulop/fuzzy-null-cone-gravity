# Polarized-IKKT localization survey (Task 6)

Page numbers are the printed journal-style numbers. For arXiv:2411.18678v2 and arXiv:2410.18173v4 the PDF page is the printed page plus one. For arXiv:2409.18706v1 and arXiv:2504.06481v3 the PDF and printed pages agree. All papers were read as text through the alphaXiv tool; no file was downloaded.

The polarized model is the 16-supercharge D = 10 deformation. Its Pfaffian is sign-changing (Martina arXiv:2507.17813, p. 3), and it is a different model from the D = 4 type-I model used in P1–P4.

## Exact targets, N = 2–4

| N | Quantity | Exact statement | Source |
|---|---|---|---|
| any | Partition function | Z = Σ_R C_R e^{9Ω⁴ Σ n_s(N_s³−N_s)/2¹⁵} ∫ Π dm Z_1-loop exp(−3Ω⁴/2⁷ Σ N_s m²), summed over SU(2) representations R. C_R is Eq. (3.62); Z_1-loop is Eqs. (1.7) and (3.60) | KMPVZ-II Eqs. (1.6)–(1.8), pp. 3–4; (3.60)–(3.62), pp. 17–18 |
| any | Protected correlators | ⟨f(φ)⟩ with φ = X₃ − iX₁₀, Eq. (3.63). The U(N)/SU(N) relation is Eq. (3.67), and Z = Z_U(1) Z_SU(N) with Z_U(1) = 2¹⁴π⁵/(3√3 Ω²), Eq. (3.66) | KMPVZ-II p. 18 |
| any | Irreducible saddle (exact in Ω) | Z_SU(N),irrep = (2π)^{(10N+11)(N−1)/2} / (N√N Π k!) · Π_{J=1}^{N−1} ((3J+2)/(3J+1))³ · e^{9Ω⁴(N³−N)/2¹⁵} | KMPVZ-II Eq. (4.36), p. 25 |
| any | Large-Ω correlators | ⟨Tr φ^{2n}⟩ → (3Ω/8)^{2n} Σ_{m=−(N−1)/2}^{(N−1)/2} m^{2n}. For N = 2 this is 2(3Ω/16)^{2n}; for N = 3, 2(3Ω/8)^{2n}; for N = 4, 2(3Ω/8)^{2n}((1/2)^{2n} + (3/2)^{2n}) | KMPVZ-II Eqs. (4.37), p. 25; (4.6), p. 20 |
| any | Ω → 0 | Z diverges like 1/Ω^{2(N−1)} (Eqs. (1.9), (4.1)). For U(N), ⟨Tr φ^{2n}⟩ → N(−2⁷/(3Ω²))ⁿ Γ(n+½)/√π (Eq. (4.29)). For SU(N) with n = 1 this becomes ⟨Tr φ²⟩ → −(N−1)·2⁶/(3Ω²), our step via Eq. (3.67) (for n ≥ 2 the traceless reduction mixes k < n, so use (3.67) directly) | KMPVZ-II pp. 4, 19, 24 |
| 2 | Z_SU(2)(Ω) | (2¹⁶π^{29/2}/3) ∫ dx (4+x²)³x²/((1+x²)³(9+x²)) e^{−3Ω⁴x²/2¹⁴} + 2⁸ 5³ π^{31/2} e^{27Ω⁴/2¹⁴}, equal to the erfc closed form (4.3) | KMPVZ-II Eqs. (4.2)–(4.3), p. 19 |
| 2 | ⟨Tr φ^{2k}⟩_SU(2) | Eq. (4.5) | KMPVZ-II p. 20 |
| 2 | Free-energy minimum | log Z_SU(2)(Ω) is minimal at Ω ≈ 4.2046(5) | KMPVZ-II Fig. 2 caption, p. 20 |
| 2 | Ω → 0 with contour prescription | Z^IKKT_trivial = 2⁸·35 π^{31/2}, Z^IKKT_irrep = 2⁸·5³ π^{31/2}, sum 2¹³·5 π^{31/2} = Z_IKKT(2) | KMPVZ-II Eqs. (4.44)–(4.46), pp. 26–27; (2.4), p. 6 |
| 3 | Ω → 0 with contour prescription | The three saddles (1,1,1), (1,2), (3) sum to Z_IKKT(3) = (2π)⁴¹/(2√3)·(10/9) = 10995116277760 √3 π⁴¹/27 (proved in the paper) | KMPVZ-II Sec. 4.4.2, Eqs. (4.47)–(4.49), p. 27; (2.4), p. 6 |
| 4 | Ω → 0 with contour prescription | Conjectured: Σ_R Z^IKKT_R = Z_IKKT(4) = 4132070672510939561984 √2 π^{153/2} | KMPVZ-II Eq. (4.42), p. 26; (2.4), p. 6 |
| 2 | Hartnoll–Liu fuzzy-sphere saddle | Eq. (108), with large-Ω limit (109) and Ω → 0 limit (110). (111): Z^fuzzy_{Ω→0} = Z_IKKT/32 in their measure | arXiv:2409.18706 pp. 27–28 |
| ≤ 40 | Numerical sums over partitions | Moduli integrals by Monte Carlo, with errors "less than a few per cent". Values are plotted only, so they are not 1% targets | arXiv:2504.06481 Eqs. (8)–(16), pp. 5–6 |

## Our N = 2 reproduction

Script: `pikkt_n2_localization.py`. Results: `results/pikkt_n2.json`. Precision is mpmath at 40 digits.

| Target | Paper | Ours | Relative deviation |
|---|---|---|---|
| T1: (4.2) quadrature = (4.3) closed form, Ω ∈ {0.3, 1, 2, 4.2, 8} | identity | equal | ≤ 1.9e-41 |
| T2: argmin_Ω log Z_SU(2) | 4.2046(5) | 4.204650425 | 1.2e-5 |
| T3: Ω → 0 residues, exact | 2⁸·35 π^{31/2} and 2¹³·5 π^{31/2} | 8960 π^{31/2} and 40960 π^{31/2} (sympy, exact) | 0 |
| T4: ⟨Tr φ²⟩ at Ω = 8 against 2(3Ω/16)² | 4.5 | 4.49752 | 5.5e-4 (finite-Ω correction) |
| T5: ⟨Tr φ²⟩ at Ω = 0.05 against −2⁶/(3Ω²) | −8533.33 | −8532.37 | 1.1e-4 (finite-Ω correction) |

All five targets are reproduced to well within 1%.

Two further observations are ours and are not in the papers:

- The zero of ⟨Tr φ²⟩_SU(2)(Ω) coincides with argmin log Z to all 16 printed digits (4.204650425067124). This suggests a Ward identity that ties ∂_Ω log Z to ⟨Tr φ²⟩. That is an inference; we did not derive it.
- The y-axis of KMPVZ-II Fig. 2 spans 35–45. With the normalization of Eq. (4.2), however, log Z_SU(2) at the minimum is 29.36 (U(2) gives 40.09, but with its minimum at Ω = 4.95). The quoted argmin matches SU(2), so only the plot's additive constant is unexplained. This is a MINOR caveat about the figure, not about the target.

## Caveat: per-saddle values depend on the scheme

At Ω → 0 and N = 2, Hartnoll–Liu's fuzzy-sphere saddle carries 1/32 of Z_IKKT (2409.18706, Eq. (111), p. 28). KMPVZ-II's irreducible saddle carries 125/160 = 25/32 (Eqs. (4.44)–(4.46)). The two localizing deformations split the integral between saddles differently. Only totals, meaning Z(Ω) up to the measure convention (KMPVZ-II p. 25 notes the 2⁹ factor at N = 2 between TrT^AT^B = δ and 2δ), and protected correlators are invariant targets.
