# Wave 11 Pillar 2: Lorentzian 3+1D Fuzzy Gravity, Emergent Myers/Chern-Simons Test, and 1-Loop Newton's Constant

## Executive Verdict and Scope Boundary

This module attacks two core unification gaps left open after Wave 10: replacing Riemannian Euclidean $S^2 \times S^2$ with Lorentzian 3+1D fuzzy geometry ($S^4_N$ and its Wick-rotated cosmological hyperboloid $H^4_n / \mathcal{M}^{3,1}$) and testing whether $D=10$ IKKT dynamically induces either the cubic Myers/Chern-Simons corner term ($\alpha_{\mathrm{CS}}$ of Postulate P2) or an attractive 4D Newton's constant ($G_N^{\mathrm{ind}} > 0$).

| Investigation Thread | Exact Result | Status | Artifact |
| :--- | :--- | :--- | :--- |
| Fuzzy $S^4_N$ ($n=1\text{--}4$, $N=4\text{--}35$) spin-2 gap ($R=1$) | Quadrupole $(2,0)=14$: $8/[n(n+4)]$; tangent $(2,2)=35'$: $32/[n(n+4)]$; exact $N^2-1$ gauge zeros ($\|K_{\mathrm{mass}} G\|_F \le 4.75 \times 10^{-13}$) | Verified to $8.88 \times 10^{-16}$ | [module2a_s4_lorentzian_fluctuations_ghosts.py](module2a_s4_lorentzian_fluctuations_ghosts.py) |
| Unique $D=10$ 1-loop supertrace protection on $S^4_N$ | $\mathrm{STr}(M^4)/\|F\|_F^2 = +2.000$ in $D=6$ vs $0$ ($\le 1.04 \times 10^{-14}$) in $D=10$; $159\times$--$1541\times$ $\|V_{\mathrm{eff}}\|$ suppression at $m_0^2=25$ | Verified numerically + polynomial Lean identity | [module2a_results.json](module2a_results.json) |
| Lorentzian $\eta = (-,+,+,+,+)$ Krein & BRST audit | Unconstrained $\delta X^0$ ghosts ($N^2-1$) eliminated on physical TT spin-2 ($2$ helicities, $G_{\mathrm{kin}}=+1.0$); $H^4_n$ radial scalar has analytic norm $-R^2$ | Ghost-free TT sector verified | [module2a_results.json](module2a_results.json) |
| Emergent Myers/CS $\alpha_{\mathrm{CS}}^{\mathrm{ind}}$ from pure $D=10$ IKKT + 6D flux | **Exact conjugation no-go:** $\mathrm{Pf}(X_0,-X_a,X_I)=\mathrm{Pf}(-X_0,X_a,X_I)=\mathrm{Pf}^*$; static $X_0=0$, $<10$D, commuting 6D, $N=2,3$ give $\alpha_{\mathrm{CS}}^{\mathrm{ind}}=0$; nonzero phase needs $X_0 \neq 0$ across 6D non-commuting flux | Exact identity + audit | [module2b_emergent_corner_cs_and_gn.py](module2b_emergent_corner_cs_and_gn.py) |
| 1-loop emergent 4D Newton's constant $G_N^{\mathrm{ind}}$ | Gauge+ghosts repulsive ($a_1=-2/3$), 10D MW fermions ($+2/3$) + minimal scalars ($+1$) net attractive ($+1$ at $\xi=0$); UV-finite $\xi=1/6$ stays strictly positive $>0$ on fuzzy $S^2\times S^2$ & Landau $T^6$ | $G_N^{\mathrm{ind}} > 0$ verified | [module2b_results.json](module2b_results.json) |
| Bulk $S^4_n$ vs 2D horizon $S^2_{n+1}$ DOF scaling | Area-law $O(n^2)$ ($0.475\,N_{\mathrm{punc}}$ at $R_{\mathrm{dS}}/\ell_P$) holds only on embedded $S^2$ / fixed-$X_5$ slice ($\sim n^2/4$); covariant $S^4_n$ scales as $n^3/6$ ($\mathrm{End}\sim n^6/36$) | Clean scaling separation | [module2c_lorentzian_horizon_dof_scaling.py](module2c_lorentzian_horizon_dof_scaling.py) |

> **Regulator Non-Equivalence Guard (`AGENTS.md`):** Nothing here conflates Paper I's lattice spin-foam regulators, Paper II's finite-volume cavity / $U_q(\mathfrak{sl}_2)_k$ / Type $\mathrm{II}_1$ boundary corner framework, Paper IV's S-matrix bootstrap, and Wave 10/11's $D=10$ IKKT matrix model checks. Each finite-$N$ spectrum and 1-loop trace is strictly scoped to its named matrix background and regulator ($m_0^2$, $\xi \in \{0, 1/6\}$, or Schwinger cutoff $\Lambda^2$).

---

## 1. Exact $S^4_N$ Fluctuation Spectrum and Unique $D=10$ Protection

We construct exact finite-dimensional fuzzy 4-spheres $S^4_N$ on the totally symmetric spinor irrep $\mathcal{H}_n = \mathrm{Sym}^n(\mathbf{4})$ of $\mathrm{SO}(5)$ (`n = 1, 2, 3, 4`, matrix dimension $N = \frac{1}{6}(n+1)(n+2)(n+3) \in \{4, 10, 20, 35\}$) via symmetric tensor projection of the 5D Euclidean Clifford matrices $\Gamma_a$, $X_a = \frac{1}{2}\sum_{r=1}^n \Gamma_a^{(r)}$.

![Figure 1: S4_N Spin-2 Gap Scaling and Unique D=10 1-Loop Supertrace Protection](figures/fig1_s4_spin2_and_d10_supertrace.png)

Gate 0 checks pass across all four orbital levels ($n=1\text{--}4$, plus live held-out $n=5, N=56$ in the test suite): exact Hermiticity (`0.0`), radial Casimir $4 X_a X_a = n(n+4)\mathbf{1}$ (max err $\le 7.11 \times 10^{-15}$), $\mathrm{SO}(5)$ Lie algebra $[X_a, X_b] = i M_{ab}$ ($\le 5.55 \times 10^{-16}$), $[X_a, [X_a, X_b]] = 4 X_b$ ($\le 1.78 \times 10^{-15}$), exact $N^2-1$ gauge zero modes ($\|K_{\mathrm{mass}} G\|_F \le 4.75 \times 10^{-13}$ for $n=4$ via direct matrix residual and dense $n=1\text{--}3$ SVD rank), and central finite-difference Hessian agreement ($\le 1.19 \times 10^{-7}$ for $n=1$, $\le 3.11 \times 10^{-7}$ for $n=2$).

| $n$ | $N = \dim\mathcal{H}_n$ | $d_{\mathfrak{su}(N)}$ | $4 X_a X_a$ | Exact Gauge Zeros | Flat `hs` Zero Modes ($K_{\mathrm{cov}}$) | Quadrupole Spin-2 Gap ($R=1$) | Analytic $8/[n(n+4)]$ | Tangent $(2,2)$ ($R=1$) | Radial $(0,0)$ ($R=1$) |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 1 | 4 | 15 | 5 | 15 | 35 | 1.600000 | 1.600000 | — | 9.600000 |
| 2 | 10 | 99 | 12 | 99 | 140 | 0.666667 | 0.666667 | 2.666667 | 4.000000 |
| 3 | 20 | 399 | 21 | 399 | 371 | 0.380952 | 0.380952 | 1.523810 | 2.285714 |
| 4 | 35 | 1224 | 32 | 1224 ($G$-resid) | — | 0.250000 | 0.250000 | — | 1.500000 |

In the Yang-Mills covariant kinetic Hessian $K_{\mathrm{cov}}$, the lowest $\mathrm{SO}(5)$ quadrupole spin-2 multiplet $(2,0)=\mathbf{14}$ scales at fixed physical radius $R=1$ as $\lambda_{\min}^{(2,0)}(R=1) = \frac{8}{n(n+4)} \sim \frac{8}{n^2} \sim \frac{8}{(6N)^{2/3}}$ (log-log slope $-1.334$ over $n=1\text{--}4$, matching exact $8/[n(n+4)]$ to $\le 8.88 \times 10^{-16}$), while the tangent $(2,2)=\mathbf{35'}$ multiplet scales as $\frac{32}{n(n+4)}$. By contrast, the higher-spin tower $\bigoplus_{p=1}^n (p+1,p)$ (`35, 140, 371` modes) is flat ($0$) under $K_{\mathrm{cov}}$ and tachyonic ($-4$ in unit normalization, or $-16/[n(n+4)]$ at $R=1$) under the unstabilized bare Yang-Mills Hessian $K_{\mathrm{mass}} = K_{\mathrm{raw}} - 4\mathbf{1}$ (which restricts to $K_{\mathrm{cov}} - 4\mathbf{1}$ on the gauge-orthogonal subspace $V_{\mathrm{phys}} = \ker(G^T)$), requiring a mass regulator $m_0^2 > \frac{16}{n(n+4)}$ ($3.200, 1.333, 0.762$ at $n=1,2,3$) or a 4-form / quartic stabilization potential.

Embedding $S^4_N$ ($n=1,2,3$) inside Bridge D's exact $D=6$ and $D=10$ Clifford/Majorana-Weyl algebras confirms that unique $D=10$ 1-loop supertrace protection survives on genuinely 4D fuzzy geometry:

| Background | $\|F\|_F^2$ | $D=6\ \mathrm{STr}(M^4)/\|F\|_F^2$ | $D=10\ \mathrm{STr}(M^4)/\|F\|_F^2$ | $D=10\ \mathrm{STr}(M^6)$ | $\|V_{\mathrm{eff}}^{(1\text{-loop})}(m_0^2=25)\|$ ($D=6$ vs $D=10$) | Suppression |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: |
| $S^4_1$ ($N=4$) | 160 | $+2.000000$ | $4.26 \times 10^{-15}$ | $3.64 \times 10^{-12}$ | $9.970 \times 10^{-2}$ vs $6.470 \times 10^{-5}$ | $1541.0\times$ |
| $S^4_2$ ($N=10$) | 2400 | $+2.000000$ | $-9.09 \times 10^{-15}$ | $-4.07 \times 10^{-10}$ | $1.215$ vs $5.039 \times 10^{-3}$ | $241.1\times$ |
| $S^4_3$ ($N=20$) | 16800 | $+2.000000$ | $-1.04 \times 10^{-14}$ | $-9.31 \times 10^{-9}$ | $6.771$ vs $4.255 \times 10^{-2}$ | $159.1\times$ |

---

## 2. Lorentzian Signature and Exact BRST / Krein No-Ghost Audit

Applying Wick rotation to Lorentzian signature $\eta_{\mu\nu} = \mathrm{diag}(-1, +1, +1, +1, +1)$ produces the quadratic kinetic Krein metric $G_{\mathrm{kin}} = -\mathbf{1}_{\mathrm{time}} \oplus \mathbf{1}_{\mathrm{space}}$.

1. **Unconstrained Negative Control:** Before imposing the linearized matrix gauge constraint $C_{\mathrm{Lor}}(\delta X) \equiv [X_0, \delta X_0] - \sum_{i=1}^4 [X_i, \delta X_i] = 0$, every timelike generator creates a negative-norm ghost ($n_{\mathrm{neg}} = d_{\mathfrak{su}(N)} \in \{15, 99, 399\}$).
2. **Exact Finite-$N$ Sylvester Inertia Law:** Restricting to $V_L = \ker(C_{\mathrm{Lor}})$ of dimension $4 d_{\mathfrak{su}(N)}$ *retains* the $n_0 = \dim\ker(K_{\mathrm{gh}}^{\mathrm{Lor}}) \in \{4, 13, 13\}$ compact null gauge modes (which are removed only upon taking the BRST radical quotient $V_L / \mathrm{rad}(V_L)$ or restricting to the pure spatial transverse-traceless (TT) subspace of dimension $3 d_{\mathfrak{su}(N)} \in \{45, 297, 1197\}$, where $G_{\mathrm{kin}} \in [1.0, 1.0]$ to $5 \times 10^{-15}$). Because Wick rotation of compact $S^4_N$ gives off-shell spacelike modes in $K_{\mathrm{gh}}^{\mathrm{Lor}} = -L_0^2 + \sum_{i=1}^4 L_i^2 > 0$, the remaining negative eigenvalues of $G_{\mathrm{kin}}|_{V_L}$ obey the exact Schur-complement Sylvester identity $n_{\mathrm{neg}}(V_L) = n_{\mathrm{pos}}(K_{\mathrm{gh}}^{\mathrm{Lor}}) \in \{11, 77, 345\}$ with zero discrepancy (`sylvester_identity_err = 0`), including mixed/negative modes within the $n=2$ $\mathrm{SO}(4)$ $(2,0)$ 9-plet (`-1.0 x 9, 0.0 x 9, +0.2 x 9, +1.0 x 45`).
3. **Semiclassical $\mathrm{SO}(4,1)$ / $k=0$ FLRW $\mathcal{M}^{3,1}$ BRST Quotient:** In the non-compact Lorentzian representation where on-shell gauge momenta satisfy $k_\mu k^\mu \le 0$ ($k_0 > 0$), unconstrained 4D symmetric spin-2 carries $3$ ghosts (`+7, -3`); enforcing Lorenz gauge $k^\mu h_{\mu\nu} = 0$ and quotienting residual on-shell diffeomorphisms leaves strictly **$2$ physical helicities with $G_{\mathrm{kin}} = +1.0$ and $0$ ghosts** (plus $3$ null residual pure-gauge modes). Null spin-1 leaves $2$ positive helicities ($+1.0$, $0$ ghosts), massive timelike spin-1 leaves $3$ positive polarizations ($\ge 1/3$, $0$ ghosts), and an off-shell spacelike negative control ($k^2=+1$) exhibits $1$ ghost ($-1.0$). For $k=0$ FLRW $\mathcal{M}^{3,1}$ emergent geometry, averaging internal $S^2$ harmonics yields the coordinate metric signature ratio $[+1, -1/3, -1/3, -1/3]$ (coordinate light-speed squared $c^2 = -G^{11}/G^{00} = 1/3$ in the $t$-normalized fiber frame).
4. **Honest Non-TT Catalogue:** On non-compact $H^4_n$ ($\eta_{\mu\nu} X^\mu X^\nu = -R^2$), the radial conformal breathing mode $\delta X^\mu = \phi X^\mu$ carries Krein norm $-R^2 < 0$ by analytic metric contraction (auxiliary non-propagating factor stabilized by the radial constraint, whereas $\mathrm{dS}^4$ has $+R^2$; not numerically diagonalized on infinite-dimensional $H^4_n$ matrices). Tangential $S^2$-fiber polarizations carry $2$ on-shell DOFs for $s=1$ and $2(2s+1)$ positive-norm physical DOFs for $s \ge 2$; off-shell spacelike internal excitations require the Lorentzian $i\varepsilon$ contour rather than Euclidean Wick continuation.

![Figure 2: Lorentzian Krein No-Ghost Audit and Pure D=10 Pfaffian Parity No-Go](figures/fig2_lorentzian_ghost_audit_and_induced_cs.png)

---

## 3. Can Pure $D=10$ IKKT + Chiral 6D Flux Induce $\alpha_{\mathrm{CS}}$? Exact No-Go and Induced Regimes

Using Bridge D's exact $16 \times 16$ 10D Majorana-Weyl chiral basis (`D_F = \Sigma^\mu [X_\mu, \cdot]` with zero classical Myers term), we first pass two positive/reality controls: (a) a 3D parity-violating fermion on $S^2_3$ ($m_f = 4.0$) reproduces the analytic Chern-Simons cubic coefficient $c_3 = 0.375$ via finite differences as $0.37499672$ ($8.75 \times 10^{-6}$ rel. error, $\alpha_{\mathrm{CS}} = 0.06250$); (b) $N=2$ and $N=3$ 10D MW Pfaffians are strictly real ($\mathrm{Im}\,\mathrm{Pf}/|\mathrm{Pf}| \le 5.51 \times 10^{-15}$).

Writing $D_F(X_0, X_a, X_I) = R_0(X_0) + i\,(A_{\mathrm{ext}}(X_a) + A_{\mathrm{int}}(X_I))$ in Bridge D's chiral basis ($\Sigma_0$ imaginary symmetric, $\Sigma_{1\dots 9}$ real symmetric) yields the exact **Pfaffian Parity Conjugation Identity** (verified numerically at $N=4$ to $1.09 \times 10^{-14}$ and algebraically in Lean 4 at the block-congruence + alternating `pfaffian2`/`pfaffian4` level):
$$(U_3 \otimes \mathbf{1})\, (-D_F(-X_0, X_a, X_I))\, (U_3 \otimes \mathbf{1})^T = D_F(X_0, -X_a, X_I), \qquad D_F(X_0, X_a, X_I)^* = -D_F(-X_0, X_a, X_I),$$
giving $\mathrm{Pf}(X_0, -X_a, X_I) = \mathrm{Pf}(-X_0, X_a, X_I) = \mathrm{Pf}(X_0, X_a, X_I)^*$, where $U_3 = \mathrm{Re}(\Sigma_1 \Sigma_2 \Sigma_3) \in \mathrm{SO}(16)$ ($\det U_3 = +1$) commutes with $\Sigma_{0,1,2,3}$ and anticommutes with $\Sigma_{4\dots 9}$. Consequences:
- **Euclidean $|\mathrm{Pf}(D_F)|$ is strictly even in $(X_1, X_2, X_3)$** (zero real Euclidean Myers potential on every background, relative discrepancy $\le 3.14 \times 10^{-14}$).
- **Exact No-Go for $\mathrm{SO}(1,3)$-Symmetric / Static / Factorized / $<10$D / Commuting 6D Backgrounds:** Any static ($X_0 = 0$), $<10$D ($X_9 = 0$), commuting internal 6D, or decoupled $X_0$-external background satisfies $\mathrm{Pf} \in \mathbb{R}$, yielding $\alpha_{\mathrm{CS}}^{\mathrm{ind}} = 0$ to $\le 4.59 \times 10^{-13}$ (note `N6_X0_internal_VEV_chiral_6D` has $\mathrm{Pf}(\lambda=0)=0$ and `N6_commuting_6D_X0_int` has $\mathrm{Pf}(\lambda)=0$ everywhere).
- **Induced Phase Only When $X_0 \neq 0$ Breaks $X_0 \to -X_0$ Across All 6 Non-Commuting Internal Directions ($N \ge 4$):** Measured via refined symmetric $h=0.002$ (Euclidean, $|d_1| \le 5.32 \times 10^{-5}$) and $h=0.005$ (Lorentzian) finite differences. In Euclidean signature this appears solely as an imaginary Pfaffian phase $i\,\Gamma_{\mathrm{odd}}$ (not a real potential stabilizing $r$), and in Lorentzian signature it induces a real parity-odd cubic term only by breaking $\mathrm{SO}(1,3)$ Lorentz symmetry via a background temporal/internal VEV.

| Background Configuration | $I_3 = -\frac{i}{2}\epsilon_{abc}\mathrm{Tr}(X_a[X_b,X_c])$ | $\max |\mathrm{Im}\log\mathrm{Pf}|$ | $\alpha_{\mathrm{CS}}^{\mathrm{ind}}$ (Euc. Phase) | $\alpha_{\mathrm{CS}}^{\mathrm{ind}}$ (Lor. Real) | Even $\|\mathrm{Pf}\|$ Rel. Err | Verdict |
| :--- | :-: | :-: | :-: | :-: | :-: | :--- |
| `N6_static_X0_0_chiral_6D` | 4.5 | $0.0$ | $0.0$ | $0.0$ | $1.16 \times 10^{-14}$ | **No-Go ($\mathrm{Pf}\in\mathbb{R}$)** |
| `N6_missing_X9_0_X0_int` | 4.5 | $0.0$ | $0.0$ | $0.0$ | $0.0$ | **No-Go ($<10$D real)** |
| `N6_commuting_6D_X0_int` | 4.5 | $0.0$ | $0.0$ | $0.0$ | $0.0$ | **No-Go (Abelian 6D)** |
| `N6_factorized_X0_ext_only` | 4.5 | $4.59 \times 10^{-13}$ | $0.0$ | $0.0$ | $2.52 \times 10^{-15}$ | **No-Go (decoupled $X_0$)** |
| `N6_X0_internal_VEV_chiral_6D` | 4.5 | $0.1278$ | $-10.3736$ | $-8.7937$ | $8.63 \times 10^{-15}$ | Nonzero (breaks $X_0$ parity) |
| `N6_X0_coupled_H_chiral_6D` | 4.5 | $0.2183$ | $+34.0352$ | $+23.7826$ | $2.82 \times 10^{-14}$ | Nonzero (breaks $X_0$ parity) |
| `N4_S2_4_X0_nonzero_6D_flux` | 15.0 | $1.6197$ | $-183.2327$ | $-2.6976$ | $3.14 \times 10^{-14}$ | Nonzero (breaks $X_0$ parity) |

Therefore, Postulate P2's classical corner stiffness $\alpha_{\mathrm{CS}} \neq 0$ (or equivalently the $q$-deformed corner boundary term) does **not** emerge as a real Euclidean potential from pure massless $D=10$ IKKT around parity-symmetric or $\mathrm{SO}(1,3)$-invariant vacua.

---

## 4. 1-Loop Emergent 4D Newton's Constant $G_N^{\mathrm{ind}} > 0$

Evaluating the 4D Sakharov/Steinacker heat-kernel $a_1(x)$ Seeley-DeWitt expansion over compactified $D=10$ IKKT fluctuations on fuzzy 6D $S^2_{n_1} \times S^2_{n_2}$ branes and an illustrative magnetized $(T^2)^3$ Landau spectrum determines both the sign and UV behavior of $\frac{1}{16\pi G_N^{\mathrm{ind}}}$:

- **Individual 4D $a_1$ weights (for $\frac{1}{16\pi G_N^{\mathrm{ind}}} R$):** gauge vector + 2 FP ghosts $= -2/3$ (**repulsive**), massive Proca $= -1/2$, one 4D Weyl spinor $= +1/6$ (four Weyl from 10D MW $= +2/3$, **attractive**), minimal scalar ($\xi=0$) $= +1/6$ ($6$ internal + $2$ transverse $\Rightarrow$ net $D=10$ IKKT multiplet $= +1.0$ **attractive**, cutoff-dependent), conformal scalar ($\xi=1/6$) $= 0$ (exact cancellation of $\Lambda^2$ and $\log\Lambda^2$ divergences: $c_{\Lambda^2} = 0$, $|c_{\log}| \le 2.84 \times 10^{-14}$).
- **Strict Positivity at $\xi=1/6$ by Convexity of $x\log x$:** After quadratic and logarithmic UV divergences cancel identically at $\xi=1/6$, the finite weighted threshold trace
  $$\frac{1}{16\pi G_N^{\mathrm{ind}}} = \frac{1}{32\pi^2}\left(-\frac{2}{3}\mathrm{Tr}_{\mathrm{vec}}\!\left(M^2\log M^2\right) + \frac{1}{12}\mathrm{Tr}_{H_F}\!\left(M^2\log M^2\right)\right)$$
  (where $\frac{1}{12} = \frac{2}{3} / 8$ normalizes the 8 eigenvalues of $H_{F6}$ per $\mathfrak{su}(N)$ generator) stays **strictly positive** (attractive gravity) whenever non-commuting fluxes split spinor and vector KK levels (matching $\Lambda^2=1000$ Schwinger quadrature within $\le 0.22\%$, while vanishing for commuting diagonal matrices). Note the `(T^2)^3` row is an illustrative fixed-cutoff ($n_c=4$, unit intersection weight, $m_{\mathrm{IR}}^2 = 10^{-3}$ regulating the chiral zero mode) toy slice whose threshold scales as $\mathcal{O}(n_c^2)$.

| Compactification | $d_{\mathfrak{su}(N)}$ | $\mathrm{Tr}(K_{\mathrm{gh}})$ | $\frac{1}{16\pi G_N^{\mathrm{ind}} M_{\mathrm{KK}}^2}$ ($\xi=\tfrac{1}{6}$, Jensen) | Schwinger Quad ($\Lambda^2=1000$) | $\xi=0$ ($\Lambda^2=100$) | $M_{\mathrm{Pl,red}}^2 / M_{\mathrm{KK}}^2$ ($\xi=\tfrac{1}{6}$) | Sign |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :--- |
| $S^2_2 \times S^2_2$ ($N=4$) | 15 | 32 | $+1.0177 \times 10^{-2}$ | $+1.0154 \times 10^{-2}$ | $+4.353$ | $+0.02035$ | Attractive |
| $S^2_2 \times S^2_3$ ($N=6$) | 35 | 72 | $+1.5944 \times 10^{-2}$ | $+1.5909 \times 10^{-2}$ | $+10.164$ | $+0.03189$ | Attractive |
| $S^2_3 \times S^2_3$ ($N=9$) | 80 | 162 | $+2.0824 \times 10^{-2}$ | $+2.0781 \times 10^{-2}$ | $+23.212$ | $+0.04165$ | Attractive |
| Toy $(T^2)^3$ Landau slice | $n_c=4$ | — | $+2.6442 \times 10^{-2}$ | — | — | $+0.05288$ | Attractive (cutoff-dep.) |
| Commuting diag $N=4$ control | 15 | 79.364 | $-1.80 \times 10^{-16}$ | $0.0$ | $+3.980$ | $0$ | Zero control |

Compared against Wave 10 Pillar 2's 4-way closure ($v_6 = 3$, $g_s = 0.471072$, $M_s = 1.869 \times 10^{17}\ \mathrm{GeV}$, $M_{\mathrm{Pl,std}}^2 / M_s^2 = 32\pi^2 v_6/g_s^2 = 4269.69$, hence reduced Planck ratio $M_{\mathrm{Pl,red}}^2 / M_s^2 = 4\pi v_6 / g_s^2 = 169.89$), matching $M_{\mathrm{Pl,red}}^2$ with $\xi=0$ at $M_{\mathrm{KK}} = M_s$ requires $d_{\mathfrak{su}(N)} \approx 2.683 \times 10^4$ ($N_{\mathrm{int}} \approx 164$), whereas at UV-finite conformal $\xi=1/6$ on $S^2_3 \times S^2_3$ ($M_{\mathrm{Pl,red}}^2 / M_{\mathrm{KK}}^2 = 0.04165$) matching requires $M_{\mathrm{KK}} / M_s \approx 63.9$.

![Figure 3: Emergent 4D Newton Constant and S4_n Bulk vs 2D Horizon DOF Scaling](figures/fig3_emergent_gn_and_horizon_dof_scaling.png)

---

## 5. Bulk $S^4_n$ vs 2D Horizon Area-Law DOF Scaling

Live diagonalization of $2 X_5$ on $S^4_n$ ($n=1\text{--}4$, plus held-out $n=5$) recovers exact integer slice eigenvalues $2k - n$ with multiplicities $(k+1)(n-k+1)$ (`[2,2]`, `[3,4,3]`, `[4,6,6,4]`, `[5,8,9,8,5]`), whose sum proves $\dim\mathcal{H}_n = \frac{1}{6}(n+1)(n+2)(n+3) \sim n^3/6$ and endomorphism rank $\dim\mathrm{End}(\mathcal{H}_n) \sim n^6/36$. Asymptotic power-law fits over $n=200\text{--}3200$ yield exponents $2.990$ ($\dim\mathcal{H}_n$), $5.981$ ($\dim\mathrm{End}$), $1.994$ (equatorial $X_5$ slice $\sim n^2/4$), and $1.997$ (embedded 2D fuzzy horizon $S^2_{n+1}$, $\mathrm{End} = (n+1)^2$).

- **Regime A (Planck-step orbital cutoff $n = R_{\mathrm{dS}}/\ell_P = 1.0192 \times 10^{61}$):** An embedded 2D spatial horizon $S^2_{n+1}$ gives $\mathrm{End}(S^2) = 1.0388 \times 10^{122} = 0.4747\,N_{\mathrm{punc}}$ (equatorial $X_5$ slice $= 2.597 \times 10^{121}$), matching Paper II's area-law puncture scaling $N_{\mathrm{punc}} = A_{\mathrm{dS}}/\bar{a} = 2.1883 \times 10^{122}$. In contrast, full covariant 4D bulk $S^4_n$ carries $\dim\mathcal{H}_n = 1.765 \times 10^{182}$ and $\log_{10}\dim\mathrm{End}(\mathcal{H}_n) = 364.49$ ($+241.42$ decades above $k_{\mathrm{dS}} = 1.1907 \times 10^{123}$).
- **Regime B (Holographic Matrix Matching $\dim\mathcal{H}_n = N_{\mathrm{dS}} = \sqrt{k_{\mathrm{dS}}} = 3.4507 \times 10^{61}$):** Saturated at $n_{\mathrm{bulk}} = 5.9159 \times 10^{20}$, yielding $\dim\mathrm{End}(\mathcal{H}_n) = k_{\mathrm{dS}}$ identically with radial/orbital step spacing $R_{\mathrm{dS}}/(n_{\mathrm{bulk}}\,\ell_P) = 1.7228 \times 10^{40}$ and fuzzy noncommutativity scale $L_{\mathrm{nc}}/\ell_P = R_{\mathrm{dS}}/(\sqrt{n_{\mathrm{bulk}}}\,\ell_P) = 4.1904 \times 10^{50}$.

---

## 6. Lean 4.36.0 Formalization and Verification Summary

Seven machine-checked `Init`-only theorems in [wave11_pillar2_lorentzian_ikkt_theorems.lean](wave11_pillar2_lorentzian_ikkt_theorems.lean) compile with zero `sorry`, zero warnings, and axiom dependencies strictly inside `{propext, Classical.choice, Quot.sound}`:
1. `Wave11Pillar2.s4_hilbert_dim_slice_sum`: exact induction proof of `6 * sliceSum n = (n+1)(n+2)(n+3)`.
2. `Wave11Pillar2.s4_spin2_casimir_gap_scaling`: strict monotonicity and asymptotic vanishing of the rational formula $8 R^2 / [n(n+4)]$ (numerical Hessian eigenvalue match is verified in [module2a_s4_lorentzian_fluctuations_ghosts.py](module2a_s4_lorentzian_fluctuations_ghosts.py)).
3. `Wave11Pillar2.s4_d10_one_loop_supertrace_protection`: algebraic cancellation of the parametrized 1-loop multiplet quartic moment $2\,\mathrm{STr}(M^4)=(10-D)F_2 = 0 \iff D=10$ (matrix trace identities on $S^4_N$ verified numerically in `module2a`).
4. `Wave11Pillar2.lorentzian_brst_no_ghost_positivity`: arbitrary-dimension Cauchy-Schwarz positivity of Krein norm under the Lorenz vector constraint $k_0 v_0 = \mathbf{k}\cdot\mathbf{v}$ ($|\mathbf{k}| \le k_0$), timelike ghost negative control, and spatial positivity (spin-2 tensor BRST and Sylvester inertia verified numerically in `module2a`).
5. `Wave11Pillar2.pfaffian_parity_symmetry_no_go`: concrete `pfaffian2` congruence ($\det_2(U)\,\mathrm{pf}_2(A)$) and `pfaffian4(-A)=\mathrm{pf}_4(A)`, phase factors $(-1)^{8d}=(-1)^{4d}=1$, `CMat` block-conjugation identities $-D_F(-X_0) = D_F^*$ and $U(-D_F(-X_0, X_a, X_I))U^T = D_F(X_0, -X_a, X_I)$ with skew-symmetry preservation, and vanishing of odd cubic polynomial coefficients under parity evenness.
6. `Wave11Pillar2.induced_gn_a1_weights_and_flux_convexity`: exact integer-cleared 4D $a_1$ weights and discrete quadratic proxy convexity $(a-\delta)^2 + (a+\delta)^2 > 2a^2$ (transcendental $x\log x$ evaluation verified in [module2b_emergent_corner_cs_and_gn.py](module2b_emergent_corner_cs_and_gn.py)).
7. `Wave11Pillar2.s4_bulk_vs_horizon_dof_inequalities`: exact bulk vs equatorial slice vs endomorphism scaling inequalities for all $n \ge 2$.

Full test & verification matrix: [test_wave11_pillar2.py](test_wave11_pillar2.py), [decisions.tsv](decisions.tsv), [make_pillar2_figures.py](make_pillar2_figures.py), [pillar2_common.py](pillar2_common.py), and Arial-only figure triplets in [figures/](figures/).
