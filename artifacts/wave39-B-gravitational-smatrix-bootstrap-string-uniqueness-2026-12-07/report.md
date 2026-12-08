# Gravitational S-matrix bootstrap and string uniqueness

**W39-B verdict** `SCOPED_OBSTRUCTION_STRING_UNIQUENESS_OR_4D_GAP`.

The four-dimensional same-helicity amplitude of the Cheung–Hillman–Remmen (CHR) deformation fails strict twice-subtracted Regge falloff at fixed negative transfer for every finite positive deformation away from Virasoro–Shapiro with nonzero Newton coupling. Every finite integer Virasoro–Shapiro product, including the one-level infinite-spin tower, also fails this falloff. The calculation supplies exact exclusion witnesses for these families. A general non-string gravitational S-matrix and the four-dimensional chiral matter infrared problem remain open. Ordinary polynomial boundedness allows an amplitude of order $s^2$. The exclusions here use the stricter hypothesis $\mathcal M/s^2\to0$.

The audited floor is `LINK1-CONDITIONAL` with `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, and `fabricated_proxy_spectrum_used = false`. All computations used one local CPU thread, with `$0` remote spend and zero tracked cloud runs. Paper I and Paper II use distinct nonlinear regulators.

## Exact pole calculations

Use $z=1+2t/s$, the positive residue convention $(m_n^2-s)\mathcal A$, and $P_J^{(D)}(z)=C_J^{(D-3)/2}(z)/C_J^{(D-3)/2}(1)$. All polynomial coefficients in [results.json](results.json) are exact rationals in that normalization. Overall positive factors from Newton's coupling and constant-on-pole helicity prefactors are divided out. For Virasoro–Shapiro with $m_n^2=n$, the residue is $R_n(t)=[\prod_{j=1}^{n-1}(t+j)/n!]^2$. In the 4D identical-helicity elastic channel the Wigner wave is $d^J_{00}=P_J^{(4)}$. In 10D the scalar function is the maximally supersymmetric reduced amplitude. This gives 264 polynomial rows across dimensions and 12 levels. [CHR, Eq. 3](https://www.alphaxiv.org/pdf/2408.03362?page=2), [Xu, partial waves](https://www.alphaxiv.org/pdf/2606.19283?page=4), [Eckner et al., helicity conventions](https://www.alphaxiv.org/pdf/2512.17828?page=7).

| Channel | Level | Spins or degrees | D = 4 | D = 10 |
| --- | ---: | --- | --- | --- |
| Virasoro–Shapiro reduced | 2 | 0, 2 | 1/12, 1/6 | 1/36, 2/9 |
| Heterotic pure graviton, fixed plane | 1 | 0, 2 | 11/12, 1/12 | 8/9, 1/9 (orbital) |
| Heterotic gravity-multiplet auxiliary | 1 | 0, 2 | 23/12, 1/12 | 17/9, 1/9 |
| CHR at $\lambda=2$ | 2 | 0, 2 | 3/49, 6/49 | 1/49, 8/49 |
| Heterotic gauge–graviton elastic helicity | 2 | 1, 2, 3 | 1/10, 1/12, 1/15 | Fixed-plane orbit only |
| One-level infinite-spin tower | 1 | 0, 2 | 0.924196, 0.072756 | 0.900210, 0.092560 |

The heterotic gravity-multiplet auxiliary amplitude multiplies $R_n$ by $(-p+3q-p^2)/(1+p+q)$ with $p=st+su+tu$ and $q=stu$ in dimensionless invariants. Both apparent angular poles cancel in the polynomial residue. This supersymmetric auxiliary channel uses the particular graviton and antisymmetric-tensor polarization combination of Eqs. (2.6)–(2.18). The complete heterotic four-graviton helicity matrix and the full $D=10$ spin-tensor matrices remain open here. The computed pure-graviton 4D equal-helicity elastic amplitude uses the bosonic/supersymmetric double-copy factors. In Eq. (2.19) take all-outgoing $--++$, with $t$ associated with $s_{13}$ and $u$ with $s_{23}$. The only nonzero $f_{ij}f_{kl}/s_{ij}^2$ term is the $(12)(34)$ pairing. Its constant part cancels the product of the four $g_i$ terms. In a center-of-mass polarization basis this pairing and the $g_i$ product both evaluate to 1, while $A_{\rm YM}=2s/(-u)$. Thus $B/A_{\rm YM}=1-tu/(1+s)$ in dimensionless invariants. Multiplying by $R_n$ and projecting yields the pure-graviton row. Its $D=10$ column is the orbital decomposition of this fixed-plane component. The gravity-multiplet auxiliary table above uses a separate $D=10$ projection from the supersymmetric source. [Boisvert, Knop and Rastelli, auxiliary channel](https://www.alphaxiv.org/pdf/2606.09980?page=8), [heterotic factor](https://www.alphaxiv.org/pdf/2606.09980?page=11), [bosonic kinematic factor](https://www.alphaxiv.org/pdf/1803.05452?page=10), [heterotic double copy](https://www.alphaxiv.org/pdf/1803.05452?page=11).

For the mixed 4D amplitude take all-outgoing $g_1^+,g_2^-,h_3^+,h_4^-$. Use $s=s_{13}$ for the elastic gauge–graviton channel and $t=s_{12}$ for its transfer. With mutual reference vectors for opposite-helicity gravitons the $E_{34}$ and graviton–graviton momentum contractions in the mixed relation vanish. The remaining term is $-(\epsilon_3\cdot k_1)(\epsilon_4\cdot k_1) A_{\rm het}(1,3,2,4)$. Removing the helicity phase, the color-ordered Yang–Mills numerator has magnitude $s/|u|$ and the polarization product has magnitude $s|u|/(2|t|)$. The residue after stripping $n^4/2$ is $(1+z)R_n/2$ in the convention fixed by the elastic Einstein pole. Its Wigner waves are $d^J_{11}(z)=(1+z)P_{J-1}^{(0,2)}(z)/2$. The first 12 levels give 144 nonnegative Wigner coefficients in this 4D channel. The same fixed-plane angular function gives 156 orbital Gegenbauer coefficients in the $D=10$ diagnostic. Those coefficients do not establish positivity for the $D=10$ spinning polarization matrices. [Schlotterer, Eqs. 45–46](https://www.alphaxiv.org/pdf/1608.00130?page=14), [mixed double-copy constituent](https://www.alphaxiv.org/pdf/1803.05452?page=18).

The one-level infinite-spin tower has residue $8/(9-z^2)$ for the coupling selected by the supersymmetric nonlinear relations. Expanding the geometric series in $z^2/9$ gives strictly positive even waves because multiplication by $z$ has nonnegative coefficients on the normalized Gegenbauer basis. The expansion truncated after $z^{48}$ leaves an error at most $9^{-25}$ in each reported coefficient. Odd waves vanish. Poles at $z=\pm3$ show directly why this residue cannot have finite spin support. The $q<1$ Coon control uses the genuine ordered scalar residue, with $m^2_{\infty}=1/(1-q)$. For $q=1/2,3/4,7/8$ the 4D sweep found no negative coefficients, while 10D has nine negatives, beginning at $(q,n,J)=(7/8,4,0)$ and $(3/4,7,0)$. These scalar results do not test a graviton amplitude. The finite mass accumulation and accompanying cut place this Coon branch outside the strictly meromorphic setup. The reviewed generalized Virasoro product construction gives the string spectrum under its own product and truncation assumptions. [Infinite-spin solution](https://www.alphaxiv.org/pdf/2610.02124?page=26), [Coon residues and accumulation](https://www.alphaxiv.org/pdf/2201.12331?page=2), [infinite products](https://www.alphaxiv.org/pdf/2207.08855?page=13), [generalized Virasoro result](https://www.alphaxiv.org/pdf/2210.14920?page=25).

## What the strict Regge and six-point tests exclude

**CHR hypergeometric family.** At the two exact level-truncation transfers $t_k=-(2k+\lambda-1)/(2\lambda)$, $k=1,2$, the sum has only the massless pole and the first $k$ massive levels. In the convention of the paper, multiplying the reduced amplitude by $s^4$ gives the 4D same-helicity amplitude. Dividing it by $s^2$ at large $s$ gives the coefficient $-\rho^2/t_k-\sum_{n=1}^k(2\mu_n+t_k)R_n(t_k)$. The respective cancellation roots are
$$
r_1=\frac{(\lambda+1)(3\lambda-1)}{4\lambda^2},
\qquad
r_2-r_1=\frac{(\lambda-1)(3\lambda-1)}{\lambda^2(3\lambda+1)}.
$$
At $\lambda=2$, $r_1=15/16$ and $r_2=125/112$. For positive finite $\lambda$ the only common-root cases are $\lambda=1$, with $\rho^2=1$ giving Virasoro–Shapiro, and $\lambda=1/3$, requiring zero Newton coupling. The arithmetic proof and the independent replay are available with the track code. All five sampled deformations had nonnegative coefficients at the 12 levels tested in both dimensions. Thus those finite positivity checks alone would miss this obstruction. [CHR, dual representation and truncation](https://www.alphaxiv.org/pdf/2408.03362?page=2), [CHR, Regge behavior](https://www.alphaxiv.org/pdf/2408.03362?page=4).

**Finite products and the infinite-spin alternative.** For $N$ factors, multiply the Einstein reduced amplitude by $\prod_{n=1}^N\prod_{v\in\{s,t,u\}}(n+v)/(n-v)$. At fixed $t=-1/2$ each paired $s,u$ factor tends to one. The remaining transfer product telescopes, giving $\lim_{|s|\to\infty}\mathcal M/(\kappa^2 s^2)=2/(2N+1)>0$. Exact residuals of $2/3$, $2/17$, and $2/257$ persist at $N=1,8,128$. The finite products satisfy the tested six-point-derived Wilson relations $g_3=g_0^2/2$, $g_5=g_2g_0$, and $g_7=g_4g_0+g_2^2/2$ in unit mass and gravitational coupling. This replays necessary Wilson-coefficient conditions, while construction and factorization of a full six-point amplitude remain open for these alternatives. [Peculiar parity and nonlinear relations](https://www.alphaxiv.org/pdf/2607.14230?page=22), [finite products](https://www.alphaxiv.org/pdf/2607.14230?page=27), [infrared master equations and extra finite-spin hypothesis](https://www.alphaxiv.org/pdf/2610.02124?page=27).

![Finite-product Regge coefficient](finite_product_regge.png)

*Finite products retain a nonzero Regge coefficient for every finite $N$. Points are exact evaluations and the line is the telescoping formula. The calculation has no statistical uncertainty.*

The four-dimensional finite-Regge-trajectory theorem uses weak-coupling meromorphy, crossing, unitarity, strict gravitational Regge falloff, and polynomial boundedness. It requires infinitely many trajectories in that setting and leaves the identity of the spectrum open. In the separate 10D maximally supersymmetric analysis, the narrow Virasoro–Shapiro island uses an explicit nonlinear ansatz and a pole-subtracted string slice. Its all-orders selection adds spectral assumptions. The 10D half-maximal heterotic analysis has separate gravity- and gauge-multiplet bounds. The 4D heterotic corner applies to an $\mathcal N=4$, $SO(N)$ setting with peculiar parity. Its four-gluon necessary condition $\kappa^2a_{0,0}=0$ and its spin-dependent gap should be applied within that setting. The bound $N\le48$ refers to gauge-group rank parameter $N$ in $SO(N)$ and has no relation to the count of 48 Weyl fields below. [Eckner et al., theorem](https://www.alphaxiv.org/pdf/2512.17828?page=11), [Xu, narrow island](https://www.alphaxiv.org/pdf/2606.19283?page=16), [Boisvert et al., setup](https://www.alphaxiv.org/pdf/2606.09980?page=3), [Chiang et al., heterotic corner](https://www.alphaxiv.org/pdf/2610.12318?page=1).

## Higher-spin onset and black-hole absorption

The small parameter for tree-level higher-spin onset is $8\pi G_D M_{\rm HS}^{D-2}=(M_{\rm HS}/M_P)^{D-2}$ with reduced $M_P=(8\pi G_D)^{-1/(D-2)}$. The classical geometric comparison $R_s=1/M_{\rm HS}$ occurs at $E/M_{\rm HS}=(D-2)\Omega_{D-2}(M_P/M_{\rm HS})^{D-2}/2$. In 4D this gives $E/M_{\rm HS}=1.257\times10^3$ at $M_{\rm HS}/M_P=0.1$ and $1.257\times10^5$ at $0.01$. This is a scale comparison. A universal quantum crossover surface would require control of couplings, elastic return, and inelastic channels in the transition region. [Graviton-pole generation regimes](https://www.alphaxiv.org/pdf/2410.21499?page=5).

| D = 10 benchmark at $s=996.58$ | Impact parameter in paper Planck lengths |
| --- | ---: |
| Unit eikonal phase | 8.89229 |
| Null-geodesic capture | 6.62017 |
| Schwarzschild–Tangherlini radius | 4.70956 |
| Reference string spreading at $g_s=0.549$ | 3.11816 |

The D=10 benchmarks reproduce the source convention $16\pi G_D=(2\pi)^{D-3}$. The underlying absorption result is numerical in $D=9,10,11$ with maximal supersymmetry. Peak outer absorption tracks capture within about 15% per dimension, followed by elastic return. The outer half-absorption value of $2\delta$ varies from $0.82$ to $2.24$ at the reference energy. The eikonal is elastic. The AdS model instead integrates its positive discontinuity $1-\cos(\alpha s)$ with an $s^{-2}$ weight. The exact integral equals $\pi\alpha/2$ for $\alpha>0$. With the AdS4 transverse Green function and $0.2\le\beta\le5$ as in W36-C, this reconstructs the normalized pole coefficient and gives median support values $G_N s_{50}=0.62845$ to $1.4038\times10^4$, depending on impact parameter. This model explains why a Planckian generation mechanism does not uniquely force a tree-level string spectrum. It supplies neither microscopic black-hole dynamics nor a 4D chiral completion with $\Lambda>0$. [Das and Sinha, Eqs. 2–3](https://www.alphaxiv.org/pdf/2612.06779?page=2), [numerical inputs and scale checks](https://www.alphaxiv.org/pdf/2612.06779?page=10), [Häring and Zhiboedov, dispersive mechanism](https://www.alphaxiv.org/pdf/2410.21499?page=26).

![Eikonal and capture scales in ten dimensions](d10_impact_scales.png)

*The reference energy (vertical line) separates four calculable length benchmarks. Curves show deterministic formulas. The source's numerical absorption features are not plotted as a sharp phase boundary.*

## Four-dimensional chiral matter and the audited floor

The 48 left-handed Weyl count assumes three generations with a sterile neutrino per generation. The multiplicities $(6,3,3,2,1,1)$ and hypercharges $(1/6,-2/3,1/3,-1/2,1,0)$ give $\sum Y=\sum Y^3=0$ and $\sum Y^2=10$. This is a matter-content and anomaly-moment check. The nonsupersymmetric matter roster supplies no analog of the supersymmetry Ward identities, the selected six-scalar parity, or the reduced single-function helicity structure. The Einstein $1/t$ pole is universal. With a nonvanishing smearing weight at forward scattering the two transverse dimensions give $\int_{m_{\rm IR}}^M dq/q=\log(M/m_{\rm IR})$. The logarithm is already present wherever that 4D pole-and-smearing limit is taken. Supersymmetry breaking removes shortcuts for controlling the infrared limit and the coupled channels. The nonlinear real-moment formulation for four-dimensional scalar systems also does not certify the chiral spinning gravity channel. [Boisvert et al., pole and smearing](https://www.alphaxiv.org/pdf/2606.09980?page=13), [Berman et al., scalar selection](https://www.alphaxiv.org/pdf/2607.14230?page=22), [Real EFThedron, scope](https://www.alphaxiv.org/pdf/2610.12615?page=1).

| $m_{\rm IR}/M$ | $\log(M/m_{\rm IR})$ | A5 minimum raw $Mb$ | A2d $F_{g_4,\mathrm{imp}}$ RHS at $g_3=0$ |
| --- | ---: | ---: | ---: |
| $10^{-6}$ | 13.81551 | 484.7891076 | 179.88365 |
| $10^{-10}$ | 23.02585 | 225866.51563355 | 310.14418 |
| $H_0/m_e$ | 88.76693 | $2.44256\times10^{24}$ | 1239.91082 |

The five baseline blobs match their frozen SHA-256 digests. Live exact replay recomputes the A5 five-channel minimum and conversion, the A1c dyadic cap, the A2d excision sum and the two log slopes $12492480/330151$ and $99/7$, and the A3g excision $\epsilon^2/(1-\epsilon^2)^5$ and raw-cap transfer. The negative controls reproduce determinants $-95/256$ and $-49/32$ and the Bessel upper bound $-39407/99225$. The historical C4 file records 30/30 mutations rejected. This track replays selected exact arithmetic and cross-lane joins from the pinned results. It does not rerun the historical continuum interval solvers or the original C4 mutation code.

The separate W36-C report at commit `1d505c2408f7b6b044200ee8e8552b4eccc0901b` found finite Dirichlet-slab sensitivity and negative spinning crossed kernels. This audit reproduces the related $\log(0.124 M/H_0)=86.67945$ scale at $M=m_e$ and keeps the B4 nonlinear $R^4(g_0)$ continuum question `L1-OPEN-03` open. A5 remains a five-channel common slice. The A2d and A3g certificates preserve their own tested channels, and none supplies the missing full four-dimensional $R^4$ functional.

## Verification and reproducibility

Baseline `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. Four-file gate freeze `a253a9c4075f14edf6c9a164a7388382ed03db3b`. The independent checker uses direct source evaluation and hypergeometric angular reconstruction at exact rational points, yielding 3,854 equalities with zero local imports. Lean 4.36.0 checked 19 theorems and rejected 12 live proof mutations. Implicit Init suffices. The dependency audit finds only the built-in `propext` and `Quot.sound`, with zero choice or unchecked proof dependencies. The certificate checks arithmetic identities and does not encode a quantum-gravity theorem. Pytest collected 16 tests and passed all 16 with warnings promoted to errors and zero skips.

The [literature receipt](literature.json) records versions and PDF pages verified through alphaXiv before computation. The [results](results.json) preserve exact rationals and figure data. The [font audit](fonts.json) records embedded Arial. PNGs are 300 dpi and each has a vector companion. The [SHA-256 manifest](SHA256SUMS) covers the report, PDFs, PNGs, and data.

From the repository root, check determinism and the frozen design with

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  nice -n 19 python3 -B -W error \
  exploratory/wave39_B_gravitational_smatrix_bootstrap_string_uniqueness/reproduce.py --check
```

Pass the mirror directory with `--mirror` to check every artifact digest and the manifest itself. The script uses Python, Matplotlib, Lean 4.36.0, Git and Poppler.
