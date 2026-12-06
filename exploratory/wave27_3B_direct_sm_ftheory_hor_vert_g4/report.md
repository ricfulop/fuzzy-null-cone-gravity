# W27-3B · Flux gluing and Kähler stabilization on two low-rank bases

**SCOPED_OBSTRUCTION.** On the pinned one-point $Y_{31}/Y_{32}$ models, an orthogonal correction in the half-integral middle lattice cannot repair the shifted class. A fractional projection of an integral total class can carry the necessary mod-$5$ and mod-$79$ residues. Its physical existence remains open. Independently of the flux arithmetic, the exceptional-only superpotential leaves an ungauged bulk axion exactly flat for any $W_0$. Both obstructions apply to the named ansätze. Link 1 and Link 4 were withheld, and `fabricated_proxy_spectrum_used = false`. <file path="exploratory/wave27_3B_direct_sm_ftheory_hor_vert_g4/results.json" />

![Prime components and exact Hessian nullity bound](summary.png)

**Figure 1.** (a) Primary orders of the shifted vertical projection, identical in the two presentations. Blue marks the primes that cannot be absorbed by any vertical saturation. (b) Lower bound on the number of exactly flat directions of the full real Kähler Hessian in the exceptional-only truncation. Both panels show exact arithmetic or symmetry consequences. PDF and 300-dpi PNG use embedded Arial.

## Input and scope

The W26-3C3 report at `81127f7c` records two descriptions of one surviving one-point geometry, with $W_2=2H$ and $W_3=H$. The three-family chiral indices and perturbative anomaly sums are preserved by any correction orthogonal to the relevant matter and transversality probes. The point exceptional is disjoint from both visible divisors and has neutral arithmetic genus one under the smooth Leray hypotheses. The predecessor computed rational restriction and inherited anomaly traces. Refined M5 flux, the Pfaffian, global discrete anomalies, full flatness and the vector-like spectrum remain open. The W26-3E report at `637ca732` demonstrates a quantized nonvertical algebraic $(2,2)$ witness for unbroken $SU(5)$ in a different geometry. It supplies an example of an integral-cycle construction, with no same-geometry direct-SM period or flux witness for this test. <file path="artifacts/wave26-3C3-direct-sm-ftheory-rigid-swisscheese-2026-12-06/report.md" /> <file path="artifacts/wave26-3E-c1b-nontoric-hodge-flux-2026-12-06/report.md" />

The two tops, matter surfaces and shifted flux tests were checked against the source PDF for arXiv:1807.01320. The anticanonical $F_{11}$ three-family formula used as a control was checked against arXiv:1903.00009. Their published base and model assumptions define the scope of those checks. [Matter parity, p. 14](https://www.alphaxiv.org/pdf/1807.01320?page=14), [matter surfaces, p. 20](https://www.alphaxiv.org/pdf/1807.01320?page=20), [anticanonical family, p. 6](https://www.alphaxiv.org/pdf/1903.00009?page=6)

## Shifted integral gluing

Use the torsion-free middle lattice $Lambda=H^4(Y,\mathbb Z)/\mathrm{tors}$ of a smooth compact oriented fourfold. Poincaré duality makes it unimodular. Write $L$ for the nondegenerate divisor-product lattice reconstructed from the pinned input, $S=\Lambda\cap L_{\mathbb Q}$ for its saturation, $T=S^\perp\cap\Lambda$, $c=c_2(Y)$, and $x=G_v+c/2$. The input reconstruction places $c$ in $L$. Shifted quantization uses $G+c/2\in\Lambda$, equivalent to the opposite shift sign since $c$ is integral. The characteristic identity for a smooth CY fourfold is $u^2-uc\in2\mathbb Z$ for $u\in\Lambda$. [Witten, p. 2](https://www.alphaxiv.org/pdf/hep-th/9609122?page=2), [Weigand, §§9.1–9.3](https://www.alphaxiv.org/pdf/1806.01854?page=88)

The orthogonal splitting $\Lambda_{\mathbb R}=L_{\mathbb R}\oplus L_{\mathbb R}^{\perp}$ gives a projection into $S^*\oplus T^*$ at the integral level. For a primitive $S$, an integer homomorphism on $S$ extends to $\Lambda$. Unimodularity turns this extension into pairing with an integral class, proving surjectivity of $\Lambda\to S^*$. The analogous map onto $T^*$ is surjective as well. Their kernels give the complementary lattice, so the image of $\Lambda/(S\oplus T)$ in $A_S\oplus A_T$ is the graph of an anti-isometry of discriminant bilinear forms. The characteristic defect $q_c(v)=v^2-vc\bmod 2$ on $A_S$ cancels against the complementary square for a glued class. The orthogonal Hodge-space decomposition into vertical, primary horizontal and remainder pieces by itself gives no integral splitting of $T$. The calculation uses the graph over the whole complement, with no assumption that the separate Hodge pieces carry lattices of full rank. [Braun–Watari, p. 4](https://www.alphaxiv.org/pdf/1408.6167?page=4), [Nikulin, integral symmetric bilinear forms](https://doi.org/10.1070/IM1980v014n01ABEH001060)

| One-point inputs, both presentations | Exact result |
|---|---:|
| $\chi(Y)$ and $G_v^2$ | $846$, $1979/790$ |
| $N_{\rm D3}$ before correction | $13429/395=34-1/395$ |
| Shifted vertical Wu defect | $-74258/395$ |
| Divisor-product lattice rank and absolute determinant | $14$, $8190720=2^8\,3^4\,5\,79$ |
| Nonunit Smith factors | $2,2,18,113760$ |
| Orders of $[x]$ and $[2x]$ in $A_L$ | $9480$, $4740$ |

| Prime $p$ | $p$-primary $A_L$ | Order of $[x]_p$ | $q_c([x]_p)\bmod 2$ | Wu-isotropic elements including zero | Isotropic elements pairing nonintegrally with $x$ |
|---:|---|---:|---:|---:|---:|
| 2 | $(\mathbb Z/2)^3\oplus\mathbb Z/32$ | 8 | 0 | 16 | 8 |
| 3 | $(\mathbb Z/9)^2$ | 3 | 0 | 21 | 12 |
| 5 | $\mathbb Z/5$ | 5 | $8/5$ | 1 | 0 |
| 79 | $\mathbb Z/79$ | 79 | $32/79$ | 1 | 0 |

**Integral or half-integral correction.** For $h=G_{\rm hor}+G_{\rm rem}\in\tfrac12\Lambda$ and $h\perp L$, quantization of $x+h$ would imply $2x=2(x+h)-2h\in S$. The index $[S:L]$ would then be divisible by $79$. The determinant relation $\det L=[S:L]^2\det S$ precludes this because $v_{79}(\det L)=1$. The prime $5$ gives the same veto. Independently, $h^2/2\in\frac18\mathbb Z$ for any such addition, so its charge cannot remove the denominator $395$ from $N_{\rm D3}$. These statements cover separate integral or half-integral horizontal and remainder additions whose sum is half-integral.

**Fractional projected glue.** Saturation leaves the $5$- and $79$-primary parts intact. Their bilinear self-pairings are $3/5$ and $32/79$. The complementary projection must have square residues $2/5$ and $47/79$ modulo one, and characteristic defect residues $2/5$ and $126/79$ modulo two. They sum to $-2/395$ modulo two, the opposite of the shifted vertical defect. Thus the unimodular graph provides the required opposite classes at these two primes. At $2$ and $3$, the code enumerates all $256$ and $81$ primary classes, filters individual Wu-isotropic elements and tests their pairing with $x$. If $I=S/L$, then $x\in S^*$ exactly when $[x]\in I^\perp$. The incompatible elements in the table are possible algebraic saturation tests. Their actual geometric membership in $I$ is unknown. The full marked lift is conditional on this membership test and the geometric complement.

For a self-dual orthogonal addition $h$, the available charge must satisfy
$$
\frac12 h^2=\frac{13429}{395}-N_{\rm D3},
\qquad N_{\rm D3}\in\{0,\ldots,33\}.
$$
This is a list of 34 necessary charge values between $394/395$ and $13429/395$, before any uplift allocation. No class with one of those norms, the required integral marking and appropriate Hodge type was identified. In particular, $W_0=\int_Y G_4\wedge\Omega_4\ne0$ requires a nonzero $(0,4)$ component. An algebraic $(2,2)$ glue cycle contributes zero to this period. Neither the discriminant residues nor the necessary charge values determine period derivatives or complex-structure masses. [Weigand, pp. 89–91](https://www.alphaxiv.org/pdf/1806.01854?page=89)

An orthogonal addition has zero rational restriction to the smooth exceptional M5 under the predecessor's ampleness hypothesis. Indeed, its restriction pairs trivially with the inherited $H^2$ because the pushforwards of those classes are divisor products in $L$. Weak Lefschetz then supplies all rational $H^2$, and Poincaré duality supplies the vanishing. This is a cohomological test. The integral shifted or refined background, charged zero-mode cohomology and nonzero M5 prefactor require separate evidence. [Kerstan–Weigand, §4](https://www.alphaxiv.org/pdf/1205.4720)

## Stabilization, uplift and dark radiation

For the two-point base, the strict joining line has $\bar K_B$-degree zero and $H$-degree one. In the pullback stencil one has $([d_1]+[d_{10}])\cdot\ell=-n_2-n_3$ for $Y_{31}$ and $-n_2-2n_3$ for $Y_{32}$. The ten pinned rows have degrees from $-7$ to $-3$. This excludes the required nef coefficient lifts even though two rigid index-one exceptional divisors are available. Other tops or non-nef tunings require separate constructions.

| Check | One-point base, $h^{1,1}=2$ | Two-point base, $h^{1,1}=3$ |
|---|---|---|
| Direct-SM parity geometry in the pinned stencil | Two paired presentations, $\chi(Y)=846$ | No nef lift across 10 rows |
| Anticanonical $F_{11}$ control, $\chi(Y)$ and vertical $N_{\rm D3}$ | $1128$, $5219/112$ | $1008$, $1329/32$ |
| Generic smooth double-cover $\chi(X_3)$ | $-260$ | $-224$ |
| Generic Sen-limit Euler combination | $-36$ | $-32$ |
| Stretched cone requirement | $\min(e_1,t-e_1)>1$ | $\min(e_1,e_2,t-e_1-e_2)>1$ |
| Exceptional-only real Kähler Hessian | $4\times4$, at least one exact null direction | $6\times6$, at least one exact null direction |
| Bulk supersymmetric KKLT AdS equation | Fails for $W\ne0$ | Fails for $W\ne0$ |
| Controlled dS, physical uplift charge, Higgs pair count, physical $\Delta N_{\rm eff}$ | Open | Open |

The BBHL volume shift has sign $\widehat\xi\propto-\chi(X_3)g_s^{-3/2}$ at weak coupling. In the smooth Sen-limit calculation of Minasian, Pugh and Savelli, the coefficient of $\chi(X_3)+2\int D_{O7}^3$ in the volume shift is $-\zeta(3)/(32\pi^3g_s^{3/2})$ in their conventions. For a generic double cover branched over $2\bar K_B$, the combination reduces to $2(\int_B c_3-24)$. Grimm, Savelli and Weißenbacher analyze a distinct curve-dependent correction. The positive $\chi(Y)$ enters curvature D3 charge. The actual corrected Kähler potential for these tuned tops would require their controlled Sen limits and source terms. Both generic controls have a positive volume shift with the quoted sign. [BBHL, p. 11](https://www.alphaxiv.org/pdf/hep-th/0204254?page=11), [Minasian–Pugh–Savelli, eq. (3.11), p. 16](https://www.alphaxiv.org/pdf/1506.06756?page=16), [Grimm–Savelli–Weißenbacher, pp. 4–5](https://www.alphaxiv.org/pdf/1303.3317?page=4)

In either diagonal cone $6\mathcal V=t^3-\sum_i e_i^3$, and $\tau_H=t^2/2$ gives $\partial_{\tau_H}\mathcal V=t/2>0$. For $K_K=-2\log(\mathcal V+\widehat\xi/2)$ and $W=W_0+\sum_i A_i e^{-2\pi T_{E_i}}$ with bulk-independent prefactors, $D_{T_H}W=-tW/[2(\mathcal V+\widehat\xi/2)]$. This blocks the supersymmetric KKLT AdS step. In an LVS expansion the competing saxion terms are proportional to $|A_i|^2\sqrt{\tau_i}e^{-4\pi\tau_i}/\mathcal V$, $-|A_iW_0|\tau_i e^{-2\pi\tau_i}/\mathcal V^2$ at the minimizing phase, and $\widehat\xi|W_0|^2/\mathcal V^3$. Turning on $W_0$ can restore this saxion balance. No controlled same-flux stationary saxion point was identified. [Balasubramanian et al., §3](https://www.alphaxiv.org/pdf/hep-th/0502058), [Kachru et al.](https://www.alphaxiv.org/pdf/hep-th/0301240)

The full real potential in this truncation is independent of $\theta_H=\operatorname{Im}T_H$, including when the complex-structure fields are retained and when a bulk-shift-symmetric uplift is added. Each exponential carries only an exceptional charge. Every phase difference therefore annihilates the bulk direction. At any stationary point the covariant Hessian equals the ordinary Hessian in these coordinates. Its null vector survives canonical normalization by any positive kinetic metric, including a metric that mixes the moduli. Counting zero *additional* light axions still leaves the light bulk partner. Bulk-axion lifting or gauging lies outside this test. A same-flux uplift would additionally need a controlled source or throat, its D3 charge in the same budget, and a stable full mass matrix. The inherited Higgs doublet chiral index of zero gives no pair multiplicity. The predecessor's range 0–85 assumes smooth matter curves and a spin line bundle. Physical pairs require the flux-induced bundle and its cohomology. [Matter parity, Appendix B](https://www.alphaxiv.org/pdf/1807.01320?page=22)

For a late modulus dominating reheating, decoupled relativistic products obey $\Delta N_{\rm eff}=(43/7)(10.75/g_{*s}(T_{\rm rh}))^{1/3}\Gamma_{\rm hidden}/\Gamma_{\rm visible}$ under the standard thermal-bath entropy assumptions. For illustration at $g_{*s}=106.75$, the requested bound needs a width ratio below $0.05948375$. A single bulk axion with the minimal sequestered widths and one Higgs pair at Giudice–Masiero coupling $Z=1$ gives a ratio $1/2$ and $\Delta N_{\rm eff}\simeq1.42896$ at that illustrative $g_{*s}$. These inputs are an EFT control. The candidate lacks derived widths, reheating temperature and an established mass hierarchy. Its $\Delta N_{\rm eff}$ remains unscored. [Cicoli–Conlon–Quevedo, pp. 3–5](https://www.alphaxiv.org/pdf/1208.3562?page=5)

## Reproduction

The design, verdict and gate test files were sealed in `41231c700fad46d9d25d892aedc2a93fea17deb6` before the main calculations. Replay instructions from this folder use Python 3.13, SymPy 1.14, Matplotlib 3.10.6 and Lean 4.36.0. The quick replay uses the included reduced fixture. In a checkout containing the pinned commit, the extraction command reruns the original intersection engine and checks the fixture. The Lean certificate verifies the arithmetic implications and finite phase-charge structure. The geometric lattice reconstruction and EFT symmetry assumptions enter through the argument above.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 python3 reproduce.py --check
nice -n 19 python3 figure.py --check
nice -n 19 python3 verify_lean.py
nice -n 19 pytest -p no:cacheprovider -W error -q
# In a checkout with the pinned predecessor commit:
nice -n 19 python3 extract_predecessor.py --check
```

Local CPU only. Zero tracked cloud runs and zero remote spend.
