# W26-3C3 · Direct Standard Model flux and rigid M5 divisors

**SCOPED_OBSTRUCTION.** Across four explicit toric blowup bases, the published anticanonical F11 three-family flux fails D3 integrality. Of the 40 matter-parity base and degree choices, two have nef lifts with both visible divisors pulled back from the blowdown. They describe the paired presentations of the same surviving one-point geometry in this screen. Its three-family vertical flux has a fractional D3 residual and violates the shifted flux quantization test on the rational vertical lattice. The exceptional divisor has index one and vanishing rational flux restriction in this calculation. Link 4 is withheld and `fabricated_proxy_spectrum_used = false`. The veto covers the specified fluxes and nef lifts. A different flux, different top or non-nef tuning would require a separate analysis.

![Anticanonical cube and matter-parity lift counts](summary.png)

The dashed line marks the largest admissible F11 cube within the range shown. There are two nef matter-parity presentations and zero quantized ones within the tested vertical flux ansatz. The values are exact arithmetic, with no sampling uncertainty.

## Base geometry and neutral M5 indices

I started from the standard unimodular fan of projective three-space and applied star subdivisions at distinct torus fixed points, then at the wall for the strict joining line in the last base. Products of three distinct boundary divisors integrate to one on a maximal cone and zero off it. Stanley–Reisner pairs, linear equivalences and this normalization determine every cubic product. I reduced all wall relations exactly to extremal Mori generators. The two distinct points and three distinct points give weak Fanos. The one point and the final point-point-line subdivision give Fanos. This supplements the projective-space calculation at `2455c1b2`, which gave vertical arithmetic genus $-2d^2$ for a degree-$d$ divisor.

Write $J=tH-\sum_i e_i E_i-fF$, with $H$ the pullback hyperplane and $F$ the last line exceptional. Strict inequalities in the table define the Kähler cones. The Mori rays are their linear duals in the displayed coordinates. Entries for $c_2$ are pairings in the ordered divisor basis, which specify the class by Poincaré duality.

| Base | $h^{1,1}$ | Kähler cone | $\bar K_B$ | $c_2$ pairings | $\bar K_B^3$ |
|---|---:|---|---|---|---:|
| $\mathbb P^3$ control | 1 | $t>0$ | $4H$ | $(6)$ | 64 |
| One point | 2 | $e_1>0$, $t>e_1$ | $4H-2E_1$ | $(6,0)$ | 56 |
| Two points | 3 | $e_i>0$, $t>e_1+e_2$ | $4H-2(E_1+E_2)$ | $(6,0,0)$ | 48 |
| Three points | 4 | $e_i>0$, $t>e_i+e_j$ for each pair | $4H-2\sum_i E_i$ | $(6,0,0,0)$ | 40 |
| Two points then joining line | 4 | $e_i>f>0$, $t>e_1+e_2-f$ | $4H-2(E_1+E_2)-F$ | $(7,1,1,0)$ | 46 |

For the point-only bases, $H^3=E_i^3=1$ and all mixed triples vanish, so $6\mathcal V=t^3-\sum_i e_i^3$. On the last base the new nonzero products are $HF^2=E_iF^2=-1$ and $F^3=2$. This gives $6\mathcal V=t^3-e_1^3-e_2^3-3(t-e_1-e_2)f^2-2f^3$. The last base has a mixed volume form. In particular $\tau_F=f(t-e_1-e_2+f)$ and $\tau_{E_i}=(e_i^2-f^2)/2$. Sending $t$ large at bounded $\tau_F,\tau_{E_i}$ forces $f$ to shrink. A diagonal multi-hole LVS estimate would miss that curve-volume constraint.

For a smooth connected genus-one vertical $\widehat D$ with $\pi_*\mathcal O=\mathcal O_D$ and $R^1\pi_*\mathcal O=K_B|_D$, Leray and surface Riemann–Roch give $\chi(\mathcal O_{\widehat D})=-\bar K_B D^2/2$. Each exceptional divisor in the table has $\bar K_B D^2=-2$. The point exceptional is $\mathbb P^2$ with normal $\mathcal O(-1)$. The two strict point exceptionals on the last base are $\operatorname{Bl}_{p}\mathbb P^2$ with the pulled-back normal $\mathcal O(-1)$. The line exceptional is $\mathbb P^1\times\mathbb P^1$ with normal $\mathcal O(-1,-1)$. These normal bundles are acyclic and the surfaces have $h^\bullet(\mathcal O_D)=(1,0,0)$. With the stated smooth Leray hypotheses their vertical lifts have $h^{0,\bullet}=(1,0,0,0)$. On the three-point base the strict plane through the three points gives an additional rigid index-one class $H-E_1-E_2-E_3$. Its normal on the blown-up plane is $h-\sum_i e_i$ and is acyclic. It meets the pullback visible divisors. [Witten](https://www.alphaxiv.org/abs/hep-th/9604030), [Blumenhagen–Collinucci–Jurke](https://www.alphaxiv.org/abs/1002.1894)

## Direct Standard Model flux

### Anticanonical F11

The published elliptic family specializes $S_7=S_9=W_2=W_3=\bar K_B$. It has the continuous Standard Model group with the $\mathbb Z_6$ quotient. The anticanonical coefficient system is globally generated on the listed bases. With $k=\int_B\bar K_B^3$, the three-family ansatz has $a=-15/k$, $\omega=3\bar K_B/k$, $\chi(Y_4)=288+15k$ and $\int G_4^2=45/k$. The hypercharge relation $5\omega+a\bar K_B=0$ holds against each base divisor. The necessary D3 tadpole condition is
$$
N_{\mathrm{D3}}=12+\frac{5}{8}k-\frac{45}{2k}\in\mathbb Z_{>0}.
$$
Integral $N_{\mathrm{D3}}$ requires $8k\mid (5k^2-180)$, hence $k\mid180$. In the range of the four blowups this fails on all four. The finite list of positive cubes allowed by the integrality formula is $2,6,10,18,30,90$. Those values describe the arithmetic requirement. [Cvetič–Halverson–Lin–Liu–Tian, Appendix A](https://www.alphaxiv.org/abs/1903.00009)

| Base | F11 indices | $N_{\rm D3}$ | Exceptional $\bar K_B^2 D$ | Same-base rigid M5 disjoint from both visible divisors |
|---|---|---:|---|---|
| One point | 3 families | $5219/112$ | $(4)$ | No |
| Two points | 3 families | $1329/32$ | $(4,4)$ | No |
| Three points | 3 families | $583/16$ | $(4,4,4)$ | No |
| Two points then joining line | 3 families | $926/23$ | $(3,3,2)$ | No |

The inherited tests in Appendix A are consistent with the base arithmetic. In the four blowups, $\bar K_Bc_2(B)=24$, $k$ is even and all divisor pairings with $c_2(B)+\bar K_B^2$ are even. With the smooth CY fourfold HRR identity and $\chi(\mathcal O_Y)=2$, the shifted Wu differences $x^2-xc_2$ are $-11939/56,-3249/16,-1543/8,-4612/23$, respectively. Each is nonintegral. The exact localized vector-like spectrum for F11 was left undetermined.

The positive restricted self-intersections certify that each exceptional meets both anticanonical gauge divisors. The flux equations give zero inherited pairings against the base, section, and gauge divisor probes appearing in the transversality and masslessness constraints. A full flux restriction to the instanton and the localized charged zero-mode cohomology were left undetermined for F11. Both can depend on additional classes on the instanton. The integral tadpole failure already excludes the specified vertical flux.

### Paired $\mathbb Z_2$ matter-parity tops

I kept the five published pushdown degrees in each presentation and pulled back $W_2,W_3$ from $\mathbb P^3$. I required all nine tuned coefficient bundles $[d_i]$ to be nef and took generic sections. Smooth complete toric nef bundles are globally generated. For $Y_{31}$ the sum of the first and last coefficient classes is $2\bar K_B-W_2-W_3$. For $Y_{32}$ it is $2\bar K_B-W_2-2W_3$. The strict joining-line walls on the two and three point bases have degree zero against $\bar K_B$ and degree one against $H$. On the point-point-line base the relevant extremal ray has $\bar K_B$ degree one and $H$ degree one. All listed pairs have $n_2+n_3\ge3$. The negative sum on the respective walls excludes every nef lift of those rows. On the one-point base the two extremal rays bound the exceptional coefficients of $S_7,S_9$ between zero and four. The exact integer enumeration leaves one lift per presentation. The two are exchanged by $x\leftrightarrow t$, $E_0\leftrightarrow E_1$, $S_9\mapsto2\bar K_B-W_2-S_9$. [Cvetič–Lin–Liu–Oehlmann, §§3–4 and Appendices A, C](https://www.alphaxiv.org/abs/1807.01320)

| Presentation | $W_2,W_3$ | $S_7,S_9$ | Signed chiral indices in Appendix A order |
|---|---|---|---|
| $Y_{31}$ | $2H,H$ | $5H-2E,\ 2H-E$ | $(-3,0,3,0,3,0,-3,3,0)$ |
| $Y_{32}$ | $2H,H$ | $5H-2E,\ 4H-3E$ | $(0,3,3,0,-3,0,3,3,0)$ |

I reconstructed the fourfold pairings in the divisor-product ring. The base functional splits into the $H^3$ and $E^3$ contributions. The first uses the two top Stanley–Reisner ideals and cone normalization from the projective-space control. For the second, the gauge sections are nonzero near $E$, so the ambient product of projective-line bundles has $xt=ys=0$. I used the top-adjusted matter surfaces and projected them with the transversality constraints before solving all chiral equations and hypercharge constraints. The physical divisor-product class in the tested matter/anomaly flux ansatz is unique modulo the pairing radical. The paired controls on $\mathbb P^3$ recover all ten previous Euler and D3 values. The generic component test finds no stratum where the whole two-dimensional ambient fiber component belongs to the hypersurface. This checks one nonflatness mechanism. A complete Jacobian singularity and enhancement classification was left open.

Each row gives three left-handed copies of $Q,u^c,d^c,L,e^c$ with odd matter parity. The five perturbative continuous gauge and mixed gravitational sums vanish. The weak-doublet count is even at 12. The mixed $SU(3)^2\mathbb Z_2$ and $SU(2)^2\mathbb Z_2$ sums are both 12 in fundamental index units $2T=1$. With the $6Y$ normalization the two mixed Abelian charge sums are 360 and 0. A background-bundle analysis for global discrete anomalies was outside these charge-trace tests. The zero chiral indices leave vector-like multiplicity open. Under the smooth connected matter-curve and spin-line-bundle assumptions, the conditional pair bounds are 0–85 for Higgs doublets and 0–5 and 0–14 for the indexed triplet-exotic curves. The singlet-exotic scheme, exact cohomology and masses remain undetermined. [Cvetič–Lin–Liu–Oehlmann, §§2–4 and Appendix B](https://www.alphaxiv.org/abs/1807.01320)

| Exact check, both presentations | Result |
|---|---:|
| $\chi(Y_4)$ and $\chi(\mathcal O_{Y_4})$ | $846$, $2$ |
| $G_4^2$ | $1979/790$ |
| $N_{\rm D3}$ | $13429/395$ |
| Shifted pairing with all inherited divisor products and listed matter surfaces | Integral |
| $x^2-xc_2$, where $x=G_4+c_2(Y_4)/2$ | $-74258/395$ |
| Rank and discriminant of divisor-product lattice $L$ | $14$, $8190720$ |
| Order of $x$ in $L^*/L$ | $9480$ |
| Is $9480^2$ a divisor of $8190720$? | No |

If $x$ were integral, Wu's relation would make $x^2-xc_2$ an even integer. Also $[L_{\rm sat}:L]^2$ would divide $|\det L|$, and the order $9480$ would divide $[L_{\rm sat}:L]$. The prime 79 appears only once in $|\det L|$ and appears in $9480$, giving an independent rational-vertical lattice obstruction to embedding this $x$ as an integral class. The assumed physical charge formula yields the same veto through nonintegral $N_{\rm D3}$. A nonvertical component could change the full shifted-lattice embedding and the tadpole. These tests exclude the reconstructed class itself. [Cvetič–Lin–Liu–Oehlmann, §3.5](https://www.alphaxiv.org/abs/1807.01320)

For both lifts the exceptional plane maps to a point avoided by the generic visible divisors. Its instanton index is one. The local ambient threefold base divisor preimage is a fourfold given by the product of the two projective-line bundles over $E$. The local hypersurface is ample in this ambient, with class $h+2X+2y$ in the nef generators, where $h$ is the hyperplane of $E$ and $X$ is the nef choice of the first fiber hyperplane. Thus weak Lefschetz gives inherited rational $H^2$ on a smooth local hypersurface. All pairings of $G_4|_{\widehat E}$ with those generators vanish, proving rational cohomological vanishing on that smooth restriction. This result applies to the unquantized reconstructed class. The integral or refined flux, possible modes from the other seven-branes, and the Pfaffian for a physical replacement flux remain open. [Blumenhagen–Collinucci–Jurke](https://www.alphaxiv.org/abs/1002.1894), [Grimm–Savelli](https://www.alphaxiv.org/abs/1109.3191), [Kerstan–Weigand](https://www.alphaxiv.org/abs/1205.4720)

## Stabilization and the real Hessian

A rational divisor-product flux stays of type $(2,2)$ across the complex-structure family preserving the top and its divisor classes. Its period superpotential $\int G_4\wedge\Omega_4$ is identically zero there. The same visible flux provides neither $W_0$ nor a period Hessian to stabilize those complex-structure moduli. Instanton prefactors can depend on complex structure, but no such prefactor was computed. A replacement or additional flux would need a shifted integral marking, the tadpole and primitivity constraints, a Hodge locus and the period derivatives. The fractional residuals above furnish no physical budget for that operation on the tested fluxes.

The weak-coupling BBHL EFT uses $K_K=-2\log(\mathcal V+\widehat\xi/2)$, with $\widehat\xi$ proportional to $-\chi(X_3)g_s^{-3/2}$ for the smooth orientifold double cover. The correction for a smooth F-theory lift in the Sen-limit calculation of Minasian–Pugh–Savelli uses a particular source-sensitive combination $\chi(X_3)+2\int_{X_3}D_{O7}^3$ in the volume. The fourfold Euler numbers above enter the D3 tadpole. They do not fix the BBHL coefficient. As a topological control, a smooth generic double cover branched over $2\bar K_B$ has $\chi(X_3)=2(\int c_3(B)-\bar K_Bc_2(B)-2k)$. Adding $2\int D_{O7}^3=4k$ gives $2(\int c_3(B)-24)$. A controlled Sen limit of either actual top and its full corrected Kähler potential would require additional geometric data. [BBHL](https://www.alphaxiv.org/abs/hep-th/0204254), [Minasian–Pugh–Savelli](https://www.alphaxiv.org/abs/1506.06756), [Grimm–Savelli–Weißenbacher](https://www.alphaxiv.org/abs/1303.3317)

| Base | Generic-cover $\chi(X_3)$ | Sen-limit combination | Neutral exceptional-only LVS/KKLT test | Full real mass-squared Hessian |
|---|---:|---:|---|---|
| One point | $-260$ | $-36$ | LVS balance absent at $W_0=0$. Bulk KKLT equation fails for $W\ne0$. | No admissible stationary point computed |
| Two points | $-224$ | $-32$ | Same flux EFT constraints. No nef matter-parity lift in stencil. | No admissible stationary point computed |
| Three points | $-188$ | $-28$ | Same flux EFT constraints. No nef matter-parity lift in stencil. | No admissible stationary point computed |
| Two points then joining line | $-212$ | $-28$ | Same flux EFT constraints. Fixed small volumes force a curve to shrink in the mixed cone. | No admissible stationary point computed |

In the one-point diagonal case $\mathcal V=(\sqrt{2}/3)(\tau_H^{3/2}-\tau_E^{3/2})$. The conventional large-volume potential has terms proportional to $|A|^2\sqrt{\tau_E}e^{-2a\tau_E}/\mathcal V$, $-|A W_0|\tau_E e^{-a\tau_E}/\mathcal V^2$, and $\widehat\xi |W_0|^2/\mathcal V^3$ at the minimizing axion phase. Here the last two vanish because $W_0=0$. This excludes the conventional LVS balance of these terms. For exceptional-only KKLT with an arbitrary constant $W_0$, $\partial_{\tau_H}\mathcal V=t/2>0$ throughout the Kähler cone, including the mixed case. Then $D_{T_H}W=(\partial_{T_H}K)W$ cannot vanish in supersymmetric AdS within this Kähler potential and superpotential. An additional bulk-modulus-dependent term would change the equation. [Balasubramanian–Berglund–Conlon–Quevedo](https://www.alphaxiv.org/abs/hep-th/0502058)

For a formal single-exponential EFT with $W_0=0$ and shift-symmetric Kähler potential, the phase drops out of $V_F$ exactly. The un-gauged Kähler axions have zero rows and columns in the real Hessian at any hypothetical stationary point in this truncation. With up to one exponential per exceptional divisor and no axion gauging, the potential depends on at most $m-1$ phase differences for $m$ exponentials. This gives at least two null axions on each blowup when restricted to the corresponding exceptional stencil. Adding constant $W_0$ can lift the relative-phase degeneracy, and the bulk shift still survives this superpotential. These symmetry statements concern a truncated EFT. There is no same-base stationary vacuum, physical real mass matrix, AdS cosmological constant or dS uplift certified by this audit.

## Reproduction and scope of the certificate

The JSON records 44 graded blowup rows and the ten projective-space parity controls. The first commit froze the required evidence, verdict transitions and test cases. The pure-Init certificate covers the F11 necessary divisibility implication, the four F11 arithmetic vetoes, the wall inequalities, the one-point bounded nef enumeration, the exceptional arithmetic, and the lifted tadpole, Wu and lattice discriminant arithmetic. It takes the physical formulas and the Python-reconstructed intersection and flux data as premises.

Use Python 3.13, SymPy 1.14, Matplotlib 3.10.6 with Arial, and Lean 4.36.0. Set `LEAN_BIN` if Lean is outside the path and default toolchain location.

```sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 nice -n 19 python3 -m pytest -p no:cacheprovider -W error
nice -n 19 python3 reproduce.py --check
```

All calculation and verification used local CPU, with zero tracked cloud runs and zero remote spend.
