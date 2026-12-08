# W28-B1 · Exceptional non-Higgsable sectors and direct F11 Standard Models

**SCOPED_OBSTRUCTION_STRONG_FTHEORY.** A toric line blow-up of the $E_8$ bundle over $\mathbb P^2$ supplies three independent rigid divisors for three base Kähler axions. Its exceptional gauge sector supplies one of those three charges. The physical contributions from the other divisors are undetermined. The $E_8$ section is fixed in the anticanonical system, which makes the published anticanonical $F_{11}$ ansatz non-minimal along that section. Other tops, flux breaking and controlled non-antibrane uplift remain **HOLD_EXACT_OPEN_GAP**. Link 1 and Link 4 remain **OPEN** for those routes. <file path="artifacts/wave28-B1-strong-ftheory-nhc-e8-direct-sm-2026-12-06/results.json" />

![Rigid divisor ranks and conditional dual Coxeter threshold](audit.png)

**Figure 1.** Panel a compares exact geometric ranks. P39 and the repaired $E_8$ bundle reach full rank in the toric rigid classes. Panel b compares generic dual Coxeter numbers and the discriminant-degree ceiling for a split $D$-type tuning on the audited rigid section. The dashed line is the conditional integer throat screen. The figure has no statistical uncertainty.

## 1. Geometry and the bulk axion

W27-3B established that exceptional-only phase charges on its one- and two-point bases leave an ungauged bulk axion flat, including at nonzero $W_0$. The present test generalizes the rank check. For an ungauged axion $\theta$ with shift-invariant kinetic and uplift data, every vector annihilated by the realized nonperturbative charge matrix is a null direction of the potential. Divisor rank bounds what those terms can achieve. The actual matrix needs gauge invariance, neutral and charged zero-mode tests, a nonzero prefactor and a compatible flux background. <file path="artifacts/wave27-3B-direct-sm-ftheory-hor-vert-g4-2026-12-06/report.md" /> <file path="artifacts/wave27-3B-direct-sm-ftheory-hor-vert-g4-2026-12-06/results.json" />

| Base | $\bar K^3$ | Rigid divisor rank / Picard rank | Generic NHC charge rank |
|---|---:|---:|---:|
| P39 | 18 | 8/8 | 0 |
| $\mathbb P^1$ times the degree-3 toric weak del Pezzo | 18 | 7/8 | 0 |
| $\mathbb P^1$ times the degree-4 toric weak del Pezzo | 24 | 6/7 | 0 |
| $B_n=\mathbb P(\mathcal O\oplus\mathcal O(n))$ over $\mathbb P^2$, $n>0$ | $54+2n^2$ | 1/2 | 1 for $4\le n\le18$ before codimension-two tests |
| $B_{17}$ blown up on its forced $E_8$ line | 658 | 3/3 | 1 |

P39’s rank uses the published fan in Appendix B.4. Its previously audited neutral index-one M5 subset $D_2,D_6,D_{11}$ has rank 3, so that subset alone leaves at least five flat axions when ungauged. For the repaired $B_{17}$, $S-E,E,H-E$ form a unimodular basis, with the $E_8$ sector on $S-E$. Here $S,H$ are pullbacks of the negative section and a line class, and $E$ is the exceptional divisor. Both $E$ and $H-E$ have vertical M5 arithmetic index one by the elliptic Leray test. $E$ meets the $E_8$ section along the original line. Charged modes and the flux restriction on $E$ are open. A full-rank potential on this geometry has yet to be derived. [P39 fan, p. 57](https://www.alphaxiv.org/pdf/2102.10115?page=57), [bundle fans, p. 13](https://www.alphaxiv.org/pdf/1506.03204?page=13) <file path="exploratory/wave16_audit_x16a_ftheory_p39_spectrum/report.md" /> <file path="artifacts/wave28-B1-strong-ftheory-nhc-e8-direct-sm-2026-12-06/results.json" />

**Fixed-divisor obstruction.** On a smooth toric weak-Fano base, $\bar K$ is nef and globally generated, so a generic Weierstrass model has no base-forced discriminant divisor. More generally, if any anticanonical section is nonzero at the generic point of a divisor, its fourth and sixth powers give nonvanishing trial $f,g$ there. A generic NHC divisor must therefore be fixed in $|\bar K|$. For $S_7=S_9=\bar K$, every $F_{11}$ coefficient is anticanonical. Its $f,g,\Delta$ have coefficient degrees $4,6,12$. The common fixed factor forces orders at least $(4,6,12)$ in codimension one. Dividing the cubic by the common factor gives a family over a different coefficient line bundle, and loses the original Calabi–Yau ansatz over the same base. The argument covers the full published anticanonical ansatz and leaves different coefficient classes or a tuned hidden sector on a weak-Fano base open. [F11 coefficient classes, p. 2](https://www.alphaxiv.org/pdf/1903.00009?page=2), [Weierstrass specialization, p. 68](https://www.alphaxiv.org/pdf/1408.4808?page=68), [toric monomials, p. 9](https://www.alphaxiv.org/pdf/1710.11235?page=9)

## 2. Kodaira ranks and uplift

| $n$ | Generic fiber on $S$ | $h^\vee$ | Non-minimal locus on $S$ |
|---:|---|---:|---|
| 0–3 | smooth | — | none |
| 4 | III, $SU(2)$ | 2 | none |
| 5 | non-split $I_0^*$, $G_2$ | 4 | none |
| 6 | split $I_0^*$, $SO(8)$ | 6 | none |
| 7–8 | non-split $IV^*$, $F_4$ | 9 | none |
| 9 | split $IV^*$, $E_6$ | 12 | none |
| 10–11 | $III^*$, $E_7$ | 18 | 16 and 7 isolated points respectively |
| 12 | $III^*$, $E_7$ | 18 | none |
| 13–17 | $II^*$, $E_8$ | 30 | forced curve of degree $18-n$ |
| 18 | $II^*$, $E_8$ | 30 | none |
| $\ge19$ | non-minimal | — | entire section |

Codimension-two means a curve here, so the isolated points at $n=10,11$ are listed separately. The $n=17$ line blow-up removes the forced curve and preserves $E_8$. The split tests use the generic leading cubic or quadratic monodromy covers. Multiple exceptional stacks do not combine their dual Coxeter numbers into a single gaugino-condensation exponent. [Kodaira–Tate table, p. 27](https://www.alphaxiv.org/pdf/1806.01854?page=27), [Taylor–Wang, pp. 12–13](https://www.alphaxiv.org/pdf/1511.03209?page=12), [tree ensemble, pp. 4–6](https://www.alphaxiv.org/pdf/1706.02299?page=4), [dual Coxeter table, p. 20](https://www.alphaxiv.org/pdf/hep-th/0006011?page=20) <file path="artifacts/wave28-B1-strong-ftheory-nhc-e8-direct-sm-2026-12-06/results.json" />

A moving generic $\mathbb P^1$ fiber sees discriminant degree 24. On the only rigid prime of the unblown bundles, split $I_N$ gives $h^\vee=N\le24$ and split $I_m^*$ gives $h^\vee=2m+6\le42$. The same ceiling holds for horizontal primes after the line blow-up. Any nonexceptional vertical prime there has discriminant order at most 2, and the exceptional divisor has order 0 in any model minimal on the strict $E_8$ section. In these domains $SU(70)$ needs order 70 and $SO(72)$ needs order 38, so the rank screen fails before any D3-budget test. These bounds are upper bounds on minimal tuned models. They leave tunings on unrelated bases and on movable vertical divisors of unblown bundles outside the result. [Kodaira–Tate table, p. 27](https://www.alphaxiv.org/pdf/1806.01854?page=27) <file path="artifacts/wave28-B1-strong-ftheory-nhc-e8-direct-sm-2026-12-06/results.json" />

In the single-condensate KS throat screen, matching the leading uplift and AdS exponents gives $\operatorname{Re}T\simeq2N_c K/(3g_s M)$. Taking $\operatorname{Re}T>KM$ as the audit convention yields $N_c>\tfrac32g_sM^2$. The input floor $46.1$ gives $69.15$, so a single $E_8$ with 30 fails this screen. BDGL Eq. (3.3) puts a one-antibrane local minimum at $\sqrt{g_s}M$ above a threshold near 6.8. Squaring the rounded 6.8 gives a screen of 69.36 and the same integer cutoff of 70. CMW’s control argument is parametric and GHJ’s gluing estimate depends on order-one factors and volume ratios. A global weak-coupling $g_s$ in this formula is itself a matching assumption for a compactification with varying axiodilaton. [BDGL, p. 13](https://www.alphaxiv.org/pdf/1809.06861?page=13), [CMW Eq. (5.10), p. 20](https://www.alphaxiv.org/pdf/1902.01412?page=20), [GHJ Eqs. (2.3)–(2.7), pp. 4–5](https://www.alphaxiv.org/pdf/2009.03914?page=4), [GHJ multi-modulus analysis, p. 18](https://www.alphaxiv.org/pdf/2009.03914?page=18)

A throat-free uplift omits the specific BDGL anti-D3 conifold destabilization mechanism. A pure D-term cannot uplift the unchanged supersymmetric AdS point with $W\ne0$ and gauge-invariant $W$, since $D_a\propto iX_a^iD_iW/W=0$ there. The T-brane mechanism instead uses a leading D-flat charged VEV and an induced positive matter F-term in a supersymmetry-breaking weakly coupled IIB LVS construction. Its positive term scales as $\mathcal V^{-8/3}$ there. This term can compete with stabilizing contributions and does not establish a metastable stationary point at finite volume by itself. For the exceptional compact models, the charged fields and flux, corrected Kähler potential, stabilization against decompactification and a controlled mass Hessian remain open at order-one coupling. [Cicoli–Quevedo–Valandro, pp. 6–9](https://www.alphaxiv.org/pdf/1512.04558?page=6), [T-brane reduction, p. 17](https://www.alphaxiv.org/pdf/1512.04558?page=17)

## 3. Flux, matter and EFT

The vertical $F_{11}$ three-family flux has $a=-15/\bar K^3$ and $\omega=-5\bar K/a$. The exact shifted condition is $G_4+c_2/2\in H^4(Y,\mathbb Z)$. The published pairings are necessary tests, and the middle lattice or an explicit integral-cycle witness is required for the full test. For the smooth anticanonical ansatz $\chi/24=12+5\bar K^3/8$ and its flux charge is $45/(2\bar K^3)$. The source’s allowed volume list is $\{2,6,10,18,30,90\}$. [Flux and volume list, pp. 2–3](https://www.alphaxiv.org/pdf/1903.00009?page=2), [Appendix A, pp. 5–6](https://www.alphaxiv.org/pdf/1903.00009?page=5), [Euler Eq. (3.7), p. 12](https://www.alphaxiv.org/pdf/1503.02068?page=12), [Witten quantization, p. 2](https://www.alphaxiv.org/pdf/hep-th/9609122?page=2)

| Requested $\bar K^3$ | $\chi/24$ | Vertical $G_4^2/2$ | Formal $N_{\rm D3}$ | Result for this flux |
|---:|---:|---:|---:|---|
| 6 | $63/4$ | $15/4$ | $12$ | Integer, full shifted lattice open |
| 12 | $39/2$ | $15/8$ | $141/8$ | Excluded |
| 18 | $93/4$ | $5/4$ | $22$ | Integer, full shifted lattice open |
| 24 | $27$ | $15/16$ | $417/16$ | Excluded |

The budget must use the full same-fourfold flux square and any separate localized sources. A throat carried by the same flux counts once, including cross terms where flux components are nonorthogonal. The arithmetic above gives no post-uplift D3 count on an exceptional direct-SM fourfold. Exceptional flux breaking supplies a different route with explicit chiral-index constructions. It still needs the same-background spectrum and uplift evidence for this gate. [Exceptional flux breaking, pp. 29–37](https://www.alphaxiv.org/pdf/2207.14319?page=29)

The three chiral indices do not count Higgs pairs. Those require the cohomology of the physical flux-induced sheaf, including spin and root data. The generic $F_{11}$ gauge symmetry allows baryon- or lepton-number-violating couplings. A verified matter parity would forbid the usual dimension-four operators but allows four-matter dimension-five operators such as $QQQL$. Direct gauge-invariant operator checks and physical suppressions remain open. [Higgs and vector-like matter, p. 4](https://www.alphaxiv.org/pdf/1903.00009?page=4), [root bundles, p. 57](https://www.alphaxiv.org/pdf/2102.10115?page=57), [proton decay and parity, p. 20](https://www.alphaxiv.org/pdf/1807.01320?page=20)

Planck plus BAO gives $N_{\rm eff}=2.99\pm0.17$ at 68% confidence. The requested $\Delta N_{\rm eff}<0.17$ is a separate audit target. There are no candidate-specific reheating widths, light axion masses, visible reheat temperature or modulus lifetimes. The dark-radiation and cosmological moduli problem checks remain open. Black-hole superradiance also needs the axion mass and self-interactions and a black-hole spin, mass and growth-time comparison. [Planck, p. 1](https://www.alphaxiv.org/pdf/1807.06209?page=1), [dark radiation from moduli, pp. 3–5](https://www.alphaxiv.org/pdf/1208.3562?page=3), [moduli reheating, p. 10](https://www.alphaxiv.org/pdf/1108.5178?page=10), [superradiance, p. 12](https://www.alphaxiv.org/pdf/1411.2263?page=12)

All seven W26-1 input hashes matched. The coupled SDP was withheld because none of the candidates supplies same-model Wilson coefficients, $M_s,M_{\rm KK}$ and evidence for the weak-coupling and dispersive matching assumptions. The rank, flux and phenomenology tests used no proxy spectrum. <file path="artifacts/wave28-B1-strong-ftheory-nhc-e8-direct-sm-2026-12-06/results.json" />

[Reproduction and derivations](methods.md)
