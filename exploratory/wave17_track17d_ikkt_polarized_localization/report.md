# Polarized IKKT localization at N = 3 and 4

**PASS.** Both real-moduli quadratures agree on the SU(N) partition function and the protected quadratic trace at all six (N, Ω) points. The separate N=4 finite-pole residue test also **passes**, with the exact ratio 21/16 in the paper's normalization. Gate 4 gains a finite CPU benchmark for the polarized model and remains open.

| Task | Verdict | Finding |
|---|---|---|
| 1. Localized measure and anchors | PASS | **VERIFIED_PASS**, exact irreducible coefficients plus five numerical or exact SU(2) controls. Maximum relative anchor residual 1.80e-9 against the full-precision controls and limiting laws. The printed minimum is treated at its quoted precision. |
| 2. SU(3), every sector | PASS | **VERIFIED_PASS**, numerical. All 9 sector–mass rows. Maximum relative gaps 3.25e-8 in Z and 1.48e-8 in the protected trace. **VERIFIED_PASS**, exact rational residue arithmetic recovers all three published sector contributions and total 10/9 in units of the partition-function base. |
| 3. SU(4), every sector | PASS | **VERIFIED_PASS**, numerical. All 15 sector–mass rows. Maximum relative gaps 1.93e-8 in Z and 2.05e-8 in the protected trace. |
| 3. SU(4), residue conjecture test | PASS | **VERIFIED_PASS**, exact rational arithmetic for the stated iterated contour. The sum is 21/16 in base units and is unchanged on the second tested order and anchor. |
| 4. CPU budget | PASS | **VERIFIED_PASS**, primary run used 6.63 CPU seconds in Tasks 2–3 out of 7200. |
| Gate 4 bridge note | COMPLETE | **OPEN**, the checked prerequisite covers finite N, a protected insertion, and a specific residue prescription. |
| Lean | PASS | **VERIFIED_PASS**, 10 theorems using Init, zero axioms, warnings and sorry. Three live mutations rejected by the compiler. |

Severity tally across the findings in the table and the source notes below is **CRITICAL 0 / MAJOR 0 / MINOR 2 / VERIFIED_PASS 7 / OPEN 1**.

## Localized integrand and normalization

Use the measure with orthonormal generators, $mathrm{Tr}(T^A T^B)=delta^{AB}$. A vacuum is an SU(2) representation $igoplus_a V_a^{oplus n_a}$ with $sum_a a n_a=N$. Write the sizes with multiplicity as $(w_1,ldots,w_k)$. The saddle has $X_i=3Omega L_i/8$ in the three polarized directions. The real Hermitian matrices of moduli commute with the $L_i$ and diagonalize in each multiplicity space, giving eigenvalues $m_i$ in the paper's rescaled units.

For ordered off-diagonal block pairs, $[M,cdot]$ gives differences and the adjoint decomposes by the angular momentum addition rule into spins $J=|w_i-w_j|/2,ldots,(w_i+w_j)/2-1$. Pairing opposite ordered blocks cancels the square roots in Eq. (3.60). With $x=8(m_i-m_j)$ the pair factor is
$$
F_{ab}(x)=prod_{J=|a-b|/2}^{(a+b)/2-1}
rac{[x^2+(3J+2)^2]^3[x^2+(3J)^2]}
{[x^2+(3J+1)^2]^3[x^2+(3J+3)^2]}.
$$
The $J=0$ zero at equal moduli for equal block sizes includes the Vandermonde factor. The within-block nonzero modes give $h(a)=a^{-1}prod_{J=1}^{a-1}[(3J+2)/(3J+1)]^3$ in the normalization (3.62). The factor $prod_a n_a!$ divides the labeled moduli integral. The saddle action gives the classical factor $exp[9Omega^4 S/2^{15}]$, with $S=sum_i(w_i^3-w_i)$, and the moduli Gaussian is $exp[-(3Omega^4/2^7)sum_i w_i m_i^2]$. The U(N) prefactor multiplying the integral and classical factor is
$$
rac{(2pi)^{5N^2+N/2}}{prod_{j=1}^{N-1}j!}
left(rac{32}{3pi}ight)^krac{prod_i h(w_i)}{prod_a n_a!}.
$$
These steps apply the saddle, determinant and measure in [Komatsu et al., Eqs. (3.60)–(3.67), Appendix C.5–C.6](https://arxiv.org/pdf/2411.18678v2#page=18).

To remove the centre take $t=sum_i w_i m_i/sqrt N$ and $x_i=8(m_i-m_1)$ with $x_1=0$. The absolute Jacobian is $8^{-(k-1)}/sqrt N$. Completing the square gives $sum_i w_i m_i^2=t^2+Q/64$, where
$$
Q=rac1Nsum_{i<j}w_iw_j(x_i-x_j)^2.
$$
Integrate $t$ to obtain $sqrt{2^7pi/(3Omega^4)}$ and divide by $Z_{U(1)}=2^{14}pi^5/(3sqrt3,Omega^2)$. With
$$
B_N=rac{(2pi)^{(10N+11)(N-1)/2}}{sqrt Nprod_{j=1}^{N-1}j!},qquad
A_R=rac{e^{9Omega^4 S/2^{15}}}{prod_a n_a!}
left(rac{4}{3pi}ight)^{k-1}prod_i h(w_i),
$$
the sector contributes
$$
Z_R/B_N=A_Rint_{mathbb R^{k-1}}d^{k-1}x,
e^{-3Omega^4 Q/2^{13}}prod_{i<j}F_{w_iw_j}(x_i-x_j).
$$
At $k=1$ the integral is one. This gives Eq. (4.36) and normalized prefactors $h(2)=125/128$, $h(3)=1000/1029$ and $h(4)=1331/1372$. The protected insertion from (3.63) uses $phi=3Omega L_3/8-iOmega M$. The $L_3$ trace vanishes in each irrep and its squared trace sums to $S/12$. The resulting SU(N) insertion is $(3Omega/8)^2 S/12-Omega^2 Q/64$. In U(N), the centre contributes an additive $-64/(3Omega^2)$ to the normalized trace; $Z_U=Z_{U(1)}Z_{SU}$. Differentiating the real Gaussian and classical weights also gives $partial_Omegalog Z_{SU}=(3Omega/32)langlemathrm{Tr},phi^2angle_{SU}$ for this measure. [Komatsu et al., Eqs. (3.63), (3.66)–(3.67), (4.36)](https://arxiv.org/pdf/2411.18678v2#page=19)

## Real quadratures and errors

Sort the real moduli within each chamber and use adjacent gaps $g_jge0$. The linear map from anchored differences to gaps has absolute determinant one. A given size ordering occurs $prod_a n_a!$ times among the labeled chambers. Reflecting the size order and reversing the gaps gives the same integral, so one evaluation serves the two reversed chambers. Each method integrates the nonnegative measure and its product with $Q$, then forms the signed numerator.

- **Tensor rule.** Composite Gauss–Legendre with 8, 12 and 16 nodes per interval. Edges double from 1/4 up to $14/sqrt{alpha q_j}$, where $alpha=3Omega^4/2^{13}$ and $q_j=(sum_{ile j}w_i)(sum_{i>j}w_i)/N$ in the given chamber. The maximum of the two adjacent refinement differences estimates discretization error. Since $Qgesum_j q_j g_j^2$ in each chamber, the omitted tail for the partition integral is bounded by a product Gaussian integral times the union bound and an upper bound for the pair factors. The latter follows by bounding each positive ratio by its larger endpoint value at zero or infinity. For the $Q$-weighted integral use $Q e^{-alpha Q}le [2/(ealpha)]e^{-alpha Q/2}$ and the same tail argument.
- **Adaptive rule.** Map every gap to the full positive line by $g_j=s_j u_j/(1-u_j)$ with $s_j=min(8,1/sqrt{alpha q_j})$. Use adaptive Genz–Malik cubature for dimension 2 and 3, and embedded Gauss–Kronrod for dimension 1, with relative tolerance 1e-5. Sum reported componentwise errors across the chambers. This rule uses its own nodes, adaptive subdivisions and infinite-domain map. It shares the determinant evaluator and the real chambers with the tensor rule.
- Add a 64-machine-epsilon relative floating-point allowance to the component estimates. Propagate $e_Z$ and the signed numerator estimate $e_M$ by summing absolute contributions over sectors, then use $(e_M+|langlemathrm{Tr},phi^2angle|e_Z)/(Z-e_Z)$ for the quotient. This propagation is conditional on the component errors. The tensor Gaussian-tail inequality is analytical. Refinement and embedded errors are numerical estimates.

[Per-sector results and absolute error budgets](sectors.tsv) include the signed numerator and both directly integrated components. [Raw diagnostics](real_benchmarks.json) give node-refinement results, embedded errors, status and adaptive subdivisions by order chamber. The table gives the two SU(N) totals. $Delta$ denotes the symmetric relative gap $|a-b|/max(|a|,|b|)$. Zero indicates identical rounded estimates.

| N | Ω | Z, tensor | Z, adaptive | Trace, tensor | Trace, adaptive | ΔZ | Δtrace |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 6.802866601e33 | 6.802866822e33 | −8.461284859 | −8.461284762 | 3.25e-8 | 1.15e-8 |
| 3 | 4.2 | 2.130743464e33 | 2.130743450e33 | 2.360400065 | 2.360400100 | 6.29e-9 | 1.48e-8 |
| 3 | 8 | 7.930847824e43 | 7.930847824e43 | 17.999999985 | 17.999999985 | 0 | 0 |
| 4 | 2 | 9.048698075e61 | 9.048698250e61 | −12.036447285 | −12.036447531 | 1.93e-8 | 2.05e-8 |
| 4 | 4.2 | 9.290818730e61 | 9.290818747e61 | 10.786705975 | 10.786705972 | 1.88e-9 | 3.09e-10 |
| 4 | 8 | 9.599534201e88 | 9.599534201e88 | 45.000000000 | 45.000000000 | 0 | 0 |

![Stacked shares by ordered partition of SU(3) and SU(4) at the three tested masses](sector_shares.png)

Sector fractions use one deterministic tensor evaluation per point. The plotted scale does not resolve the estimated integration errors. At Ω = 8 the irreducible sector dominates both totals and the other fractions are below the display resolution. [Vector figure](sector_shares.pdf)

## Anchors and source details

The generic measure at $N=2$ reduces to Eq. (4.2) with the expected Gaussian width and the explicit rational pair factor. Read-only comparison used the 16D code and result snapshot pinned in the [source manifest](sources.tsv).

| Control | Reference | Result |
|---|---|---|
| T1 | Eqs. (4.2)–(4.3) | Generic tensor versus the erfc expression across five masses has maximum relative residual 9.77e-16. Independent 45-digit quadrature also agrees with the erfc expression. |
| T2 | Fig. 2 | Root 4.204650425067124 from both the derivative of the erfc expression and the zero of the quadrature insertion. Relative gap to the 16D root 5.45e-17. |
| T3 | Eqs. (4.44)–(4.46) | Exact regulated sector ratios 35/128 and 125/128 in base units, total 5/4. |
| T4 | Eq. (4.6) | The finite Ω = 8 value replays 16D to 2.45e-17 relative. The large-mass law agrees to 4.99e-12 at Ω = 11. |
| T5 | Eqs. (4.29), (3.67) | The finite Ω = 0.05 value replays 16D to 1.59e-16 relative. The small-mass law agrees to 1.80e-9 at Ω = 0.0002. |

**MINOR.** The published minimum is given approximately as 4.2046(5). Its central value differs from the high-precision root by 1.20e-5 relative. At the old T4/T5 endpoints the actual finite-mass corrections to the laws are 5.51e-4 and 1.12e-4. The 1e-8 numerical criterion applies to the independently evaluated root and the two deeper asymptotic probes. [Komatsu et al., Fig. 2 and Eqs. (4.6), (4.29)](https://arxiv.org/pdf/2411.18678v2#page=21)

## Exact test of the regulated contour prescription

After the centre Gaussian is divided out, set Ω to zero in the classical and Gaussian factors. Use $x_i=8(m_i-m_1)$ and close one relative variable at a time, summing only finite upper-half-plane residues as in §4.4. For fixed generic real remaining differences, let $x=i t$. A pole at $t_i=t_j+c$ is in the upper half-plane exactly when $c>0$. The residue of the original $x$ variable contributes $-2pi$ times the rational $t$-residue. This cancels the $pi^{-1}$ at each stage of $A_R$. The algorithm factors the rational function into linear differences, expands around each pole through degree one less than its order, and combines rational terms. Colliding upper poles are handled as the sum enclosed by a common finite contour before iterating. Apparent real poles in the separate terms from that collision carry no additional residue. The algorithm does not use residues of the unregulated semicircle or integrate it as a limit. [Komatsu et al., §4.4 and Eqs. (4.42)–(4.56)](https://arxiv.org/pdf/2411.18678v2#page=27)

**MINOR.** For $(1,2)$, the $J=1/2$ factor in (3.60) gives $(x^2+49/4)^3(x^2+9/4)/[(x^2+25/4)^3(x^2+81/4)]$. The printed Eq. (4.53) displays $49/3$ and a redundant normalization label, and its following line lists $9i/4$. The denominator gives $9i/2$. Using the general determinant and the derived Gaussian normalization reproduces the published sector value (4.54) and total (4.56). [Komatsu et al., p. 28](https://arxiv.org/pdf/2411.18678v2#page=29)

| N | Partition | Exact regulated Z / B_N |
|---:|---|---:|
| 3 | 1+1+1 | 20003/154350 |
| 3 | 1+2 | 499/51450 |
| 3 | 3 | 1000/1029 |
| 3 | **Total** | **10/9** |
| 4 | 1+1+1+1 | 21559315153/280985600000 |
| 4 | 1+1+2 | 638072111/140492800000 |
| 4 | 1+3 | 403/351232 |
| 4 | 2+2 | 23375021/89915392 |
| 4 | 4 | 1331/1372 |
| 4 | **Total** | **21/16** |

The N=3 total is $2^{41}5pi^{41}/(9sqrt3)$, which matches Eq. (4.56). At N=4 the arithmetic target from Eq. (2.4) is $1+1/4+1/16=21/16$ in base units. Both tested choices of anchor and elimination order in the anchored coordinates give the same fraction in every sector. [Residue ledger](residue_results.json)

## Budget and verification

The handoff replay used 0.135 s for SU(3) real sectors, 0.019 s for the SU(3) residue calculation, 4.294 s for SU(4) real sectors, and 2.172 s for its residue calculation. With checkpoint and loop overhead that is 6.633 CPU seconds for Tasks 2 and 3. The earlier real-only pilot used 4.082 s and an interim full replay used 5.977 s. An initial exact-residue smoke test took a few wall seconds and had no separate CPU meter. Task 1 controls took 2.382 s in the handoff replay, plus an under-millisecond SU(2) exact calculation. All used one local process and the fixed thread caps. Remote spend was zero.

The Lean file enumerates the exact partitions, verifies symmetry factorials and irreducible coefficients, and verifies fold sums of supplied residue fractions against the divisor targets. The emitted axioms list is empty. Live edits to the sector count, a symmetry factor and an N=4 sector numerator each fail compilation. The real quadratures, the complex contour calculus and physical interpretation lie outside Lean's scope. [Lean source](Bookkeeping.lean) · [Compiler and mutation evidence](lean_results.json)

## Honest Open Limits

The real benchmark is limited to Ω = 2, 4.2 and 8 and to the protected quadratic trace and partition function through N=4. Its error estimates cover the measured quadrature comparisons and the analytical tensor truncation bound. A rigorous floating-point error enclosure is open. The exact finite-pole result samples two anchor/order choices and concerns a particular zero-mass prescription. The ordinary real-integral limit diverges. General contour and coordinate independence, the conjecture at larger N, unprotected quantities, the causal-diamond bridge, and full-phase unpolarized IKKT remain open. [Gate 4 bridge note](bridge_note.md)
