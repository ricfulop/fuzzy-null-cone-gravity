# Wave 17 Track 17C: complete-spin one-loop island, tail bound, boundary, real-part linkage and genus-one scheme conversion

Verdict: **HOLD**. Complete-spin outside endpoints are certified on all 24 rays, with 24 exact brackets, an exact 14-direction 3D bracket set and exact T6 membership. It remains HOLD because the linkage is numerical-only, the scheme-conversion constants are bounded rather than computed, and the Attack 1 interior certificates are open. No full-EFT no-go is found.

Branch `research/wave17-track17c-one-loop-tail-boundary-2026-12-03`, from clean `main` 35f67a9. Local CPU only, no remote compute.
Brief: `wave17-briefs-2026-12-03/dispatched/task_17c.md` (sha256 68159148…bacd, verified).

## Verdict table

| task | verdict | certified | numerical / open |
|---|---|---|---|
| 1 tail bound, complete-spin boundary | VERIFIED_PASS | 24/24 outside endpoints for all J ($x^4$ and $x^3$ caps); 24/24 exact brackets; ray 0 in $[385.34,\,473.20]$ | ray-0 explicit-spin trend |
| 2 3D boundary | VERIFIED_PASS (fallback set) / OPEN $(g_0,a_3,f_0)$ | 14/14 directions bracketed in $(g_0,g_2,g_3)$ | no $a_3$, $f_0$ rows in 16C |
| 3 real-part linkage | HOLD | none | $\lvert{\rm Re}\,a_J\rvert\le0.305<1/2$ on 5 witnesses; linked island unchanged ($10^{-8}$) |
| 4 genus-1 scheme conversion, T6 | VERIFIED_PASS (membership) / OPEN (conversion constants) | T6 box of half-width 1/4 inside both islands | conversion bounded by $1.3\times10^{-4}$ |
| 5 mass-grid convergence | VERIFIED_PASS | outside to $X=62710$ (shift ≤ 3.8e-04); factor 8 on 4 rays | beyond-$X$ shift 2.4e-07; inside trend |
| 6 Attack 1 interior certificates | OPEN | exact exposing certificate: margin ≤ $7.3\times10^{-6}$ | interior points numerical only |
| 7 handoffs | VERIFIED_PASS | island_v2.json, matching_v2.json from certificates | – |

Severity tally: CRITICAL 0, MAJOR 3, MINOR 3, VERIFIED_PASS 5, OPEN 4.

## Scope and binding errata

* **Object (erratum 2).** The object is the capped relaxation of Track 16C's one-loop moment system, not full unitarity. The case is the boundary case: $R=8$, $q_0=4\times10^{-4}$, $E=p_{\min}=0.01$, a 4× mass grid of 73 nodes on $x\in[1,4000]$, caps $2(2J+1)\Delta x/(\pi\lambda x^4)$ with $\lambda=0.02173661619638152$, and 16C's source and cut-matched contacts. 16C code and data are vendored byte-identically, with sha256 manifests (`vendor16c/`, `vendor_x16c/`).
* **Erratum B17.** 16C's "complete spins" were $J\le600$. Its witnesses are finite-model only, and its outside endpoints are cutoff artefacts. This track decides boundedness with **every** spin $J\ge0$ at every mass node.
* **Erratum 1.** $a_3=0$ is only the SUSY slice. 16C's system has no $a_3$ or $f_0$ coordinate (Task 2).
* **Erratum B8.** The Paper II projector is never equated with Paper I's regulator. Attack 1's tree rays (Task 6) are never equated with 16C's regulator or with Paper I's.
* **Scope of Task 4 (erratum 6).** The scope is the T6 control point with the $(M_{\rm gap}/M_s)^p$ rescaling. It is **not** $P_{39}$.

## Task 1: tail bound and complete-spin boundary

**Model $H(\beta,j_0)$, here $H(300,1000)$.** Every mass node carries every spin.

* **Explicit rows, $J\le J_A(x)$.** For $J\le J_A(x)=\max(1000,\lceil300\sqrt x\rceil)$, between 1000 at $x\le 11$ and 18974 at $x=4000$, the rows are explicit float rows. They come from a Gauss–Legendre rule whose panels are uniform in the scattering angle $\theta=2\arcsin(p/\sqrt x)$, each panel spanning at most one oscillation period of the largest retained spin (`csmodel.fine_rule`).
* **Continuum rows, $J>J_A(x)$.** These are the continuum integrals. They are controlled only through a rigorous spin-tail bound.
* **No Bessel blocks.** The Bessel surrogate blocks are removed.

The model has 91,514 explicit scalar states and 91,426 explicit 2×2 blocks.

**Separator class $V(2,2,4)$ (reference-row avoiding).** The class imposes $y_{cf3}=y_{cf5}=0$, $\Phi_{b3}=-p^4\Phi_{b2}$ and a $b2$ Chebyshev degree at most 4. Each smearing family vanishes at $p_{\min}$, to order 2 for $b2$ and $f2$ and order 4 for the mixed family. The class has dimension 15 (`vbasis.py`, exact rationals). Every unsmeared reference term $P_J(z_0)$ cancels identically, and with it every bare contact. Wilson coefficients enter only through the $O(\lambda)$ IR dressing of the cut-matched contacts, so outside radii scale like $1/\lambda$.

**Spin-tail bound (valid for all $J>J_A$ at once).**

* **Parseval.** For $y\in V$, each continuum pairing is a Wigner-$d$ coefficient $a_J^f=\int h_f\,d^J_f\,dz$, with $f\in\{00,44,04\}$. Each $d^J_f$ is an eigenfunction of $L_f$ with eigenvalue $-J(J+1)$, and the vanishing orders remove the boundary terms. Parseval then gives $\sum_J\tfrac{2J+1}{2}(J(J+1))^2(a_J^f)^2=\int(L_fh_f)^2dz=N_f(x)$.
* **Cauchy–Schwarz and telescoping.** With $\sum_{J>A}(2J+1)/(J^2(J+1)^2)=1/(A+1)^2$, these give $\sum_{J>J_A}(2J+1)|a_J^f|\le\sqrt{2N_f}/(J_A+1)$.
* **Blocks.** For the 2×2 blocks, ${\rm tr}\,Y_+\le|a_{\rm eq}|+|a_{\rm opp}|+|a_{\rm mix}|$.
* **Rigorous evaluation.** The integrals $N_f(x)$ are bounded in Arb, using python-flint 0.9.0 at 128 bits with ball integration of $L_fh_f$ built from Taylor series (`tailcert.py`). The tail caps use $\pi>\pi_{\rm low}=3141592653589793/10^{15}$.

**Exact certificate.** For each ray $g(t)=c+t\,d$ the Farkas inequality is
$$y\cdot b(c)+t\,y\cdot Cd\;\ge\;\sigma_{\rm explicit}(y)+{\rm Tail}(y).$$

* **The separator.** $y$ is a dyadic rounding of the Clarabel optimum in $V$, and membership in $V$ is checked exactly.
* **Explicit support.** $\sigma_{\rm explicit}$ is an integer-dyadic upper bound over all explicit states: scalars $c\,(y\cdot n)_+$, and blocks $c\,{\rm tr}(Y_+)$ with an upward integer square root.
* **Endpoint.** $t_{\rm out}$ is the smallest point of the $2^{-20}$ grid that satisfies the inequality, re-checked exactly.
* **Robust variant.** For each state it adds a tolerance of $10^{-7}\sum_i|y_i||{\rm row}_i|$ before the positive part. It therefore also covers every row set within that relative distance of the exported rows, which includes every rule in the quadrature test.

| ray | d = (0, d2, d3, 0) | 16C outside, J <= 600 | 17C outside, all J (x^4 caps) | robust - certified | 17C inside (exact) | outside, x^3 caps |
|---:|:---:|---:|---:|---:|---:|---:|
| 0 | (4, 0) | 486.14 | 475.970 | 6.2e-02 | 328.9688 | 898.32 |
| 1 | (4, 1) | 483.42 | 466.620 | 6.1e-02 | 324.6094 | 880.76 |
| 2 | (7, 4) | 274.27 | 260.068 | 3.4e-02 | 182.3906 | 490.96 |
| 3 | (1, 1) | 1901.76 | 1762.517 | 2.3e-01 | 1248.6094 | 3327.85 |
| 4 | (4, 7) | 467.72 | 417.351 | 5.6e-02 | 300.3906 | 788.22 |
| 5 | (1, 4) | 1783.95 | 1440.455 | 2.0e-01 | 1076.6562 | 2722.77 |
| 6 | (0, 4) | 21417.76 | 5865.711 | 8.6e-01 | 4912.8906 | 11159.94 |
| 7 | (-1, 4) | 2095.01 | 2218.926 | 3.0e-01 | 1599.4844 | 4713.02 |
| 8 | (-4, 7) | 496.10 | 442.073 | 6.7e-02 | 340.8594 | 936.60 |
| 9 | (-1, 1) | 1950.06 | 1655.049 | 2.5e-01 | 1297.1406 | 3506.01 |
| 10 | (-7, 4) | 275.85 | 228.076 | 3.5e-02 | 180.2344 | 483.11 |
| 11 | (-4, 1) | 479.22 | 388.813 | 5.9e-02 | 309.0469 | 823.54 |
| 12 | (-4, 0) | 476.52 | 381.144 | 5.8e-02 | 304.2656 | 807.27 |
| 13 | (-4, -1) | 473.85 | 373.769 | 5.7e-02 | 299.6094 | 791.62 |
| 14 | (-7, -4) | 268.83 | 208.396 | 3.2e-02 | 167.8594 | 441.35 |
| 15 | (-1, -1) | 1864.05 | 1412.996 | 2.2e-01 | 1145.2344 | 2992.29 |
| 16 | (-4, -7) | 458.43 | 334.847 | 5.2e-02 | 274.0938 | 709.03 |
| 17 | (-1, -4) | 1748.27 | 1158.207 | 1.8e-01 | 971.1875 | 2451.64 |
| 18 | (0, -4) | 20953.77 | 4782.578 | 7.9e-01 | 4044.2500 | 10091.96 |
| 19 | (1, -4) | 2136.56 | 2794.468 | 3.5e-01 | 1640.3125 | 5257.54 |
| 20 | (4, -7) | 506.05 | 553.413 | 7.1e-02 | 360.8750 | 1043.54 |
| 21 | (1, -1) | 1989.29 | 2069.533 | 2.7e-01 | 1386.3906 | 3904.10 |
| 22 | (7, -4) | 281.41 | 285.026 | 3.7e-02 | 193.6250 | 537.81 |
| 23 | (4, -1) | 488.89 | 485.697 | 6.3e-02 | 333.2031 | 916.58 |

**Verdict: VERIFIED_PASS.** In the complete-spin capped relaxation, all 24 rays have certified finite outside endpoints, so no ray is unbounded. 24 rays have certified brackets [exact inside, exact outside]. Ray 0 has a certified complete-spin bracket of $[385.34,\,473.20]$.

* **Outside certificates.** All 24 rays are certified outside on $H(300,1000)$ with every spin, under 16C's $x^4$ caps.
  * The tail takes 0.96–0.98% of the certified support.
  * Every certificate also holds under the robust variant ($10^{-7}$); its endpoint moves by at most 0.862.
  * The same 24 rays are certified under $x^3$ caps (see Findings, cap normalization). Those endpoints are 1.88–2.12× larger.
* **16C's $J\le600$ endpoints (erratum B17).** None of them is a complete-spin statement.
  * On 19 rays the new complete-spin endpoint is below 16C's: our separator class is tighter.
  * On rays 7 and 19–22 it is above 16C's (for example, ray 19: 2794 against 16C's 2137). There, 16C's value is not reproduced by any complete-spin certificate in class $V$.
* **Inside witnesses.** Exact witnesses use 16C's pivot repair and exact checker on the explicit rows. Each is valid for every spin completion.
  * One sits at the centre.
  * One sits on each ray at $J\le1000$, after a support-reducing re-solve and a zero-objective re-centering.
  * On ray 0 there are also witnesses on the full $J\le J_A(x)$ rows, with $j_0=1000$ and $j_0=3000$.
* **Ray 0 explicit-spin trend (numerical maximal $t$; each restriction lies inside the complete-spin set).**

  | explicit spins | max $t$ |
  |---|---:|
  | $J\le600$ | 297.7 |
  | $J\le1000$ | 332.2 |
  | $J\le J_A(x)$, $j_0=1000$ | 332.3 |
  | $J\le J_A(x)$, $j_0=3000$ | 389.3 |

  * The rise from 332 to 389 comes from spins 1000–3000 at the light nodes. The endpoint is not converged in the explicit spin range, which is why only the outside side can be complete-spin certified without a cutoff.
  * The certified bracket is $[385.34,\,473.20]$: the exact witness at $j_0=3000$, and the outside certificate on $H(300,3000)$.

## Task 2: 3D boundary

**Verdict: VERIFIED_PASS for the 3D bracket set in $(g_0,g_2,g_3)$ at fixed $g_4$. OPEN for $(g_0,a_3,f_0)$.**

* **Why not $(g_0,a_3,f_0)$ (erratum 1).** 16C's one-loop moment system has no all-plus or one-minus rows, so it carries no $a_3$ or $f_0$ coordinate. $a_3=0$ is only the SUSY slice. A $(g_0,a_3,f_0)$ boundary on the one-loop system needs those rows built in 16C's finite-transfer scheme, which is outside this track's data.
* **What was built instead.** The fallback 3D set uses 16C's centre $(g_0,g_2,g_3,g_4)=(637/1024,\,-4743/1024,\,8231/1024,\,1061/512)$. Along the 14 directions $\pm e_{g_0}$, $\pm e_{g_2}$, $\pm e_{g_3}$ and $(\pm1,\pm1,\pm1,0)$, it carries:
  * **outside:** a complete-spin certificate (same separator class, Arb tail and exact Farkas check as Task 1);
  * **inside:** an exact primal witness on the explicit rows $J\le1000$ (16C's exact repair and checker; valid for every spin completion).
* **Result.** All 14 directions have a certified bracket, inside < outside: 14 of 14. The convex hull of the 14 inside points, which includes the centre, is certified inside. The intersection of the 14 outside half-lines bounds the set along those directions.
* **Width.** The brackets are wide wherever $g_0$ moves. The separator class $V$ sees the Wilson coefficients only through the $O(\lambda)$ IR dressing of the contacts, so outside radii scale like $1/\lambda$, while the inside radii on the $g_0$ axis are 117–160. Along $\pm e_{g_2}$ and $\pm e_{g_3}$ the brackets are within a factor 1.18–1.45.

| direction (g0, g2, g3, g4) | outside (all J) | inside (exact, J <= 1000) | numerical max t (J <= 1000) |
|:---:|---:|---:|---:|
| (-1, 0, 0, 0) | 1472.8404 | 116.7969 | 117.9845 |
| (0, -1, 0, 0) | 1524.5756 | 1217.1094 | 1229.4062 |
| (0, 0, -1, 0) | 19130.3059 | 16177.0469 | 16340.4527 |
| (-1, -1, -1, 0) | 721.1727 | 123.4062 | 124.6590 |
| (-1, -1, 1, 0) | 779.4804 | 123.2344 | 124.4912 |
| (-1, 1, -1, 0) | 12634.9589 | 110.6094 | 111.7418 |
| (-1, 1, 1, 0) | 35046.6838 | 110.3594 | 111.4762 |
| (1, 0, 0, 0) | 1831.8676 | 159.8594 | 161.4804 |
| (0, 1, 0, 0) | 1903.8782 | 1315.4531 | 1328.7549 |
| (0, 0, 1, 0) | 23462.8435 | 19651.6094 | 19850.1241 |
| (1, -1, -1, 0) | 25968.3416 | 148.3281 | 149.8405 |
| (1, -1, 1, 0) | 14474.6265 | 148.9219 | 150.4300 |
| (1, 1, -1, 0) | 972.0276 | 171.3594 | 173.0904 |
| (1, 1, 1, 0) | 898.3654 | 171.7500 | 173.4910 |

## Task 3: real-part linkage

**Verdict: HOLD (numerical only).** The linkage is consistent, and the island is unchanged at the tested precision (`linkage.py`, `linked.py`, `results/linkage.json`, `results/linked.json`).

**Representation (same IR scheme).** 16C's $f_2$ row is an unsubtracted contour sum rule, so the model assumes $f\to0$ at large $s$ for fixed $t$. The amplitude then has the Roy-like fixed-$t$ representation
$$f=f_{\rm light}+\sum_{\rm eq}\frac{w\,P_J(1+2t/x)}{x(x-s)}+\sum_{\rm opp}\frac{w\,P^{(0,8)}_{J-4}(1+2t/x)}{x(x-u)}.$$

* **Normalization.** The row normalization is that of 16C's `ircore` (cf3 entries $P/x^2$).
* **What is an output.** The Wilson coefficients are outputs of the sum rules, not extra terms.
* **The projection.** $a_J(s)$ is projected with every off-diagonal Legendre and Jacobi overlap, at $s\in\{1/4,1/2,3/4\}$ and $J\in\{0,2,4\}$. The Born term is 16C's finite-transfer eigenvalue $-\lambda sH_J(1+(-1)^J)$.
* **The condition.** Below the gap no heavy state contributes to ${\rm Im}\,a_J$, and $|{\rm Re}\,a_J|\le1/2$ is a necessary condition of the unitarity disk. Light-loop real parts are $O(\lambda^2)$ and omitted.

**Witnesses.** Every exact witness tested satisfies $|{\rm Re}\,a_J|\le1/2$ at every sample point:

| witness | max $\lvert{\rm Re}\,a_J\rvert$ (dispersive) |
|---|---:|
| centre | 0.045 |
| ray-0 end | 0.283 |
| ray-1 end | 0.290 |
| ray-2 end | 0.291 |
| ray-3 end | 0.305 |

**Island change.** The nine linear rows $|{\rm Born}+L\,w|\le1/2$ were added to the explicit $J\le600$ restriction on rays 0, 6, 12 and 18. The maximal $t$ is unchanged to relative $10^{-8}$:

| ray | unlinked max $t$ | linked max $t$ |
|---|---:|---:|
| 0 | 297.716053 | 297.716053 |
| 6 | 4827.94659 | 4827.94659 |
| 12 | 293.103541 | 293.103541 |
| 18 | 4069.19526 | 4069.19523 |

The linkage constraint is inactive at the endpoints.

**Truncated EFT versus dispersive real part (MINOR).**

* At the ray ends, the truncated EFT expression (Born + contacts up to $g_4$) departs from the dispersive real part. At the ray-0 end, $g_2=1311$ gives ${\rm Re}\,a_0^{\rm EFT}(3/4)=4.24$, against $0.283$ dispersive.
* Imposing the disk on the truncated EFT would therefore cut the island. That would test the truncation, not unitarity, and is not done here.
* At the centre the two agree to $0.04$.

**Above the gap.** The disk cannot be imposed with a convergent projection in this model. A u-channel state with $x<s$ enters through $P^{(0,8)}(z'<-1)$, whose size reaches $10^{617}$ at $s=2$ and $10^{1198}$ at $s=8$ for the centre witness, and $10^{764}$ and $10^{1472}$ for each ray-end witness.

## Task 4: genus-one scheme conversion and T6 membership

**Control point.** Type II on $T^6$ with all radii $\sqrt{\alpha'}$, $B=0$, $g_s=0.1$ (16C's control). $M_s=2/\sqrt{\alpha'}$ and $M_{\rm KK}=M_s/2$, so $M_{\rm gap}=M_{\rm KK}$. A coefficient of mass power $p$ ($g_0$: 6, $g_2$: 10, $g_3$: 12, $g_4$: 14) is rescaled by $(M_{\rm gap}/M_s)^p=2^{-p}$ (erratum 6). The scope is a control, not $P_{39}$.

**Genus one with $g_4$ added** (`t6genus1.py`, `results/t6genus1.json`).

* **Normalization.** $A_1=2\pi g_s^2\,\mathcal E_{pq}$, in 16C's convention, with modular finite parts of $\int_{\mathcal F}d\mu\,\Gamma_{6,6}\,j^{(p,q)}$.
* **The integrand $j^{(2,0)}$ (new).** It is $C_{2,1,1}-E_4/2+E_2^2/2$ (D'Hoker–Green–Vanhove, arXiv:1502.06698, eq. 7.17).
  * $C_{2,1,1}$ is evaluated from its constant term plus its first Fourier mode (DGV eqs. 5.6–5.7). Omitted modes are $O(e^{-4\pi\tau_2})\le2\times10^{-5}$ relative on $\mathcal F$.
  * The Laurent polynomial of $\tau_2 j^{(2,0)}_0$ was re-derived term by term from the constant terms of $C_{2,1,1}$, $E_4$ and $E_2^2$. It has coefficients $A_4\pi^4\tau_2^5$, $(2\pi\zeta(3)/45)\tau_2^2$, $5\zeta(5)/(12\pi)$, $+\zeta(3)^2/(4\pi^2)\,\tau_2^{-1}$ and $\zeta(7)/(4\pi^3)\,\tau_2^{-2}$, where $A_4=2/14175-1/9450+1/4050$.

| | $\mathcal E_{00}$ | $\mathcal E_{10}$ | $\mathcal E_{01}$ | $\mathcal E_{20}$ (new) |
|---|---:|---:|---:|---:|
| finite part (cutoff 12, order 56, lattice 5) | 0.94134952785 | 0.12764204983 | 1.82569166782 | 0.79370787266 |
| refined (14, 68, 6) change | 2.8e-13 | 7.1e-13 | 1.2e-11 | 4.3e-11 |

| at $M_{\rm gap}$ | $g_0$ | $g_2$ | $g_3$ | $g_4$ |
|---|---:|---:|---:|---:|
| tree $2\zeta(3),\ \zeta(5),\ 2\zeta(3)^2,\ \zeta(7)/2$ times $2^{-p}$ | 3.75643e-2 | 1.01262e-3 | 7.05537e-4 | 3.07724e-5 |
| genus one (keyhole scheme) | 1.47086e-4 | 1.24650e-6 | 1.33718e-5 | 4.84441e-7 |
| total | 3.77114e-2 | 1.01387e-3 | 7.18909e-4 | 3.12568e-5 |
| log-L coefficient $c_{\log}$ | 0 | 0 | 6.044e-6 | 1.404e-7 |

**Scheme map** (`matching_v2.json` → `scheme_map`).

* **The two schemes.** The keyhole finite part drops the power-law Laurent terms and the $\log L$ term at $L=1$. In 16C's finite-transfer scheme at $\mu=E=M_{\rm gap}/100$, the BKZ graviton loops and the matter loops sit in the moment source, with the $\mathcal N=8$ counts 70/56/28/8 and the rational one-minus term $0$.
* **What can shift.** Power terms are scale-free, so only the log terms move under the change of cusp scale. That gives $g^{\rm FT}_k=g^{\rm key}_k+c_{\log,k}\,\rho$, with $\rho=\log(M_s^2/E^2)+O(1)$.
* **The bound.** We take $|\rho|\le21$, i.e. $10.6$ plus at most 10 for $\gamma_E$, $\log4\pi$, $\log\pi$ and $2\log2$. The shifts are then $\le1.3\times10^{-4}$ for $g_3$, $\le3\times10^{-6}$ for $g_4$, and $0$ for $g_0$ and $g_2$.
* **Status: bounded, not computed.** The exact $O(1)$ constants of the DGV split matched to the BKZ and matter loops at $\mu=E$ are not evaluated.

**KK tower.**

* **Tree level.** KK exchange vanishes, since two unwarped $T^6$ graviton zero modes do not couple to a single KK graviton.
* **Field-theory loop sums.** These go like $\sum_{n\in\mathbb Z^6}|n|^{-q}$, with $q=4$ for $g_0$, $8$ for $g_2$, $10$ for $g_3$ and $12$ for $g_4$, weighted by 6D Weyl degeneracy. The $g_0$ sum diverges quadratically; the others converge absolutely.
* **The string integral.** The $\Gamma_{6,6}$ modular integral regulates the tower together with the string states. The lattice theta sum converges like $e^{-\pi\tau_2n^2}$ on $\mathcal F$; widening the lattice from half-width 5 to 6 changes the finite parts by less than $5\times10^{-11}$.
* **$a_3$ and $f_0$.** Both are $0$ level by level, since each KK level is a full $\mathcal N=8$ supermultiplet. This is the SUSY slice (erratum 1).

**T6 membership (VERIFIED_PASS, exact; `t6member.py`, `results/t6_membership.json`).**

* **The point.** $c$ is the $2^{-14}$ dyadic rounding of the T6 total at $M_{\rm gap}$: $c=(309/8192,\ 17/16384,\ 3/4096,\ 1/16384)$ in $(g_0,g_2,g_3,g_4)$.
* **The test.** Membership is decided for the whole box $c+[-h,h]^4$, through exact witnesses at the five vertices of a simplex that contains it ($v_0=c-h\mathbf 1$, $v_i=v_0+8h\,e_i$). This suffices because the island is convex in $g$. Half-widths are tried from the largest down.
* **Both models pass at the first try, $h=1/4$.** All 5 vertices have exact witnesses in each model:
  * the Task 1 island (16C's $\lambda$ and SM light content);
  * the T6-matched island, with $\lambda_{T6}=g_s^2/8=1/800$, the $\mathcal N=8$ light content (70/56/28/8), caps rescaled by $\lambda_{16C}/\lambda_{T6}$, and the source and contacts rebuilt.
* **What the witnesses carry.** Each uses explicit rows $J\le J_A(x)$ and every mass node, so it remains a witness for every spin completion.
* **The box absorbs every uncertainty.** All are far below $h$:
  * the dyadic rounding, $\le2^{-15}$;
  * the scheme-conversion bound, $\le1.3\times10^{-4}$;
  * the truncation of $C_{2,1,1}$ and the lattice/cutoff changes, $\le10^{-6}$.
* **Re-checks.** The tests re-verify all ten witnesses exactly from the exported support rows (`certs/t6rows_*.json`) with 16C's checker, plus a mutation.
* **Scope.** This decides that the T6 control point is inside 16C's capped complete-spin object. It is not a statement about $P_{39}$ or about full unitarity.
* **A caution on interpretation.** The box reaches negative $g_0$, $g_2$, $g_3$ and $g_4$, down to $-0.25$. In this one-loop system the light loops sit in the moment source, so the island is not confined to the tree-level positive cone. Membership therefore discriminates weakly at this scale.

## Task 5: mass-grid convergence

**Verdict: VERIFIED_PASS for the outside endpoints, with the mass range certified to $x=62710$. Numerical for the inside side.**

* **Grid extension above $x=4000$ (`massext.py`).** The 16C geometric mass grid is continued to $K=9$ nodes, with ratio $1.358$, up to $X=62710$. Node 72 receives its full bin.
  * For rays 0, 6, 12 and 18, the same exact separator $y$ is re-evaluated exactly on the extended model, including Arb tails at the new nodes.
  * The certified endpoint moves by at most 3.8e-04 (relative 8.3e-08). All four remain CERTIFIED_OUTSIDE on $H_X$.
  * The per-node contributions decay geometrically with ratio $0.369$. The numerical extrapolation beyond $X$ shifts $t$ by at most 2.4e-07.
* **Grid refinement (factor 8; 177,866 scalars and 177,691 blocks).** Rays 0, 6, 12 and 18 are re-certified outside on the factor-8 grid (exact, complete spins): ray 0: 473.42 (factor 4: 475.97, -0.54%), ray 6: 5830.61 (factor 4: 5865.71, -0.60%), ray 12: 378.79 (factor 4: 381.14, -0.62%), ray 18: 4750.23 (factor 4: 4782.58, -0.68%). Each refined endpoint lies below the factor-4 one by under 1%: halving the bins tightens the caps. The robust variant ($10^{-7}$) also holds on all four. The quadrature floor was measured on the factor-4 rows only.
* **Inside side.**
  * **Extended grid.** Every factor-4 witness stays exact on $H_X$: the new nodes carry zero weight, and node 72's cap only grows (its bin widens from 567 to 1228).
  * **Refined grid.** Refinement halves the bins, and with them the caps, so there witnesses must be rebuilt. Convergence there is numerical: for ray 0 at $J\le600$, the maximal $t$ is $297.716$ on factor 4 and 297.214 on factor 8.

## Task 6: exact interior certificates on main's Attack 1 system

**Verdict: OPEN.** There is no exact interior certificate. The obstruction is now certified and explained. This is main's tree-level Attack 1 system (MODE_COUPLED, $R=8$: 5543 scalar states, 2591 blocks, 57 equations, equilibrated by main's own routine with ghost signs never re-applied). It is not 16C's regulator and not Paper I's.

* **Row-dropping is rejected (MAJOR, corrects this track's first plan and X16C's suggestion).**
  * The column-normalized $E$ has no near-null left vectors: $\sigma_{\min}/\sigma_{\max}=0.104/56$.
  * The rows therefore carry no numerical identities, and dropping any of rows 45–56 would change the problem.
  * The near-null directions X16C saw live in $E\,{\rm diag}({\rm room}^2)E^T$, not in $E$ (`results/attack1_facial.json` → `analyze`).
* **Facial reduction on the dual side (VERIFIED_PASS, exact).** The facial-reduction auxiliary problem was solved:
  $$\min\ \hat b\cdot y\quad\text{s.t.}\quad E^Ty\in K^*,\ \ \textstyle\sum_i s_i+\sum_j{\rm tr}P_j=1$$
  at $(g_0,a_3,f_0)=(16,1,0)$, where $s_i$ is the scalar pairing and $P_j$ the 2×2 block pairing.
  * **Construction.** Two float solves (strictness $10^{-12}$ and $10^{-10}$) are combined with $c=1/32$, plus one targeted dyadic row fix (state 5490). The result is a dyadic $y$ (`certs/attack1_exposing_16_1.json`).
  * **Exact check.** All 5543 scalar pairings are $\ge0$, and all 2591 block pairings satisfy $A,B\ge0$ and $4AB\ge C^2$. Every pairing was re-evaluated in Fractions.
  * **Support.** $y$ lives on rows 45–56. These are the rows that carry the $g_0$, $a_3^2$ and $f_0$ right-hand sides; $v_{\rm pole}$ vanishes there.
  * **Near-null right-hand side.** The combination nearly cancels both right-hand sides: $y\cdot v_{g_0}=-1.68\times10^{-8}$ and $y\cdot v_{a_3^2}=-4.86\times10^{-8}$.
  * **Exposed states.** $y$ pairs strictly positively (above $10^{-6}T$) with 2688 of 5543 scalars, 1304 blocks (positive definite) and 30 blocks (rank one).
* **Certified consequence.** Every exact solution $x\in K$ of $Ex=b$ satisfies $b\cdot y=\sum_is_i\rho_i+\sum_j\langle P_j,X_j\rangle$. Hence:
  * **Uniform margin.** $\tau\le b\cdot y/T$ for the uniform margin ($\rho_i\ge\tau$, $X_j-\tau I\succeq0$).
    * The bound is $7.00\times10^{-6}$ at (16, 1), $7.18\times10^{-6}$ at (8, 1/2) and $6.85\times10^{-6}$ at (30, 0).
    * It is at most $7.33\times10^{-6}$ on the whole box $g_0\in[1,36]$, $|a_3|\le13/5$, which contains X16C's numerical island. The box maximum is an exact maximum of the quadratic $b(g_0,a_3)\cdot y$.
  * **Exposed weights.** The most strongly exposed scalar state has weight $\le0.0172$.
  * **Comparison.** In floats, the margin restricted to the unexposed states is $5.5\times10^{-3}$ and the uniform margin is $-5.4\times10^{-4}$ (X16C). The island lies within $\sim10^{-5}$ of a proper face of the cone.
  * **Interpretation.** It is a near-implicit equality: a positive combination of the coupling sum rules whose right-hand side cancels to $10^{-8}$.
* **Why the interior certificate still fails (numerical, float diagnostics).**
  * After $y$ is projected out, the room-weighted Gram matrix on the face still has four eigenvalues $1.7\times10^{-11}$, $1.8\times10^{-11}$, $4.5\times10^{-10}$ and $1.2\times10^{-8}$, against a largest eigenvalue of $2.9\times10^5$. Their directions are again supported on rows 45–56.
  * An exact pivot repair that may also pivot on exposed states fails, with corrections $24\times$ the available room.
  * The face has numerical singularity degree above one. The weights it needs on the exposed states ($\lesssim10^{-5}$) are below the float64 solve residual on this system ($10^{-5}$–$10^{-8}$).
* **What would close it.** Rebuild rows 45–56 in high precision and decide whether the cancellation $y\cdot v=0$ is exact in the continuum.
  * **If it is exact,** the true island sits in the face. Interior certificates must then be stated relative to the face, after an exact facial reduction.
  * **If it is not,** a high-precision conic solve on the rebuilt rows can produce the exact interior point.
  * **The six rays from (16, 1).** They keep X16C's exact outside certificates. Their inside ends remain numerical only.

## Task 7: handoffs

**Verdict: VERIFIED_PASS.** `handoff.py` writes both files from the certificate and result files only; no number is hand-copied. Every referenced file carries its sha256, and the tests fail if any headline field changes.

* **`island_v2.json`** contains:
  * the object and model description (erratum 2, $H(300,1000)$, separator class, caps, robust variant);
  * the centre witness;
  * per ray: the outside certificate ($x^4$ and $x^3$ caps), the inside witness, the bracket flag and the best bracket (including $j_0=3000$ where present);
  * the headline;
  * the 3D bracket set;
  * the ray-0 explicit-spin trend;
  * the Task 3 linkage summary and linked island;
  * the Task 5 mass extension and the factor-8 refinement (4 rays, with file hashes).
* **`matching_v2.json`** contains:
  * the T6 control scope (not $P_{39}$), coordinates, units and gap rescaling (erratum 6);
  * tree and genus-one values with $g_4$;
  * the scheme map (bounded, not computed);
  * the KK tower;
  * the totals at the gap;
  * the T6 membership verdict for both islands, with file hashes.

## Lean

`lean/T17C.lean`, Lean 4.36.0, pure Init. Exit code 0, 79 theorems, 0 warnings, 0 sorry, no native_decide, axioms {Classical.choice, Quot.sound, propext}. 6/6 live mutations rejected (tail_le weakened to strict bound 1/(A+2)^2; tail claim lowered by 1/2^40 (relative); t_cert lowered by 1; node-0 support row entry +1; separator entry +1; witness weight 0 (chunk ws0) +1). Each mutation is compiled on a reduced file: CORE plus the theorems that evaluate the mutated value, with their definitions. Every unmutated control compiles with 0 warnings. A first full-file mutation run exposed two defects, both fixed before this build. The moment rows read a separate copy of the witness weights. The node-0 row mutation hit a row outside the support, so it was dead. Lean multiplies every entry by the weights itself. It covers:

* **T1.** Telescoping spin-tail weight, for all $A,n$: $\sum_{J=A+1}^{A+n}(2J+1)/(J^2(J+1)^2)\le1/(A+1)^2$, by induction over Rat.
* **T2.** Tail aggregation for the ray-0 certificate.
  * Lean computes $\kappa_{\rm up}(x)=2\Delta x/(\pi_{\rm low}\lambda x^4)$ from the exported dyadic $x$, $\Delta x$, $\lambda$ and $\pi_{\rm low}<\pi$.
  * It multiplies by the Arb upper bounds and $1/(J_A+1)$, sums the 73 nodes, and checks the result is $\le$ the tail used.
* **T3.** The node-0 explicit support of the ray-0 certificate.
  * It covers every scalar pairing and block discriminant, with integer rows.
  * The node-0 total is defined as the sum of the proved chunk values, and it is $\le\sigma$.
* **T4.** The ray-0 Farkas inequality, plus a strict corollary for every $t>t_{\rm cert}$.
  * $y\cdot b({\rm centre})$ and $y\cdot Cd$ are recomputed from the exported separator, source, contact matrix, centre and direction.
  * $\sigma$ (all 73 nodes) is exported; T3 rechecks node 0.
* **T5.** Every row of the centre witness on one weight vector: boxes, caps, $2\times2$ PSD conditions and all 38 moment equations.

The node-0 value in Lean is $\le$ the certificate's node-0 value. They differ only in the scale of the upward integer square root (relative gap 9.7e-62).

Lean does not formalize Parseval, the Arb integration, the quadrature, the float export or any physics.

## Findings

1. **MAJOR: Cap normalization (inherited, Task 1).** With the rows' own partial-wave normalization (cf3 entry $P/x^2$), $|S_J|\le1$ gives caps $2(2J+1)\Delta x/(\pi\lambda x^3)$. 16C's $x^4$ cap is tighter by $x$, so it is not a relaxation of unitarity. All 24 rays are certified under both caps; the $x^3$ endpoints are 1.88–2.12× larger.
2. **MAJOR: Attack 1 sits within $10^{-5}$ of a proper face (Task 6).** An exact exposing certificate on rows 45–56 bounds every uniform interior margin by $7.3\times10^{-6}$ on the whole numerical island. This is why interior certificates fail. X16C's and this track's first row-dropping plan is unjustified: $E$ has no near-null rows.
3. **MAJOR: Ray-0 endpoint not converged in explicit spins (Task 1/5).** The numerical maximal $t$ rises from 332 ($j_0=1000$) to 389 ($j_0=3000$). Only the complete-spin outside side is cutoff-free; the certified bracket is $[385.34,\,473.20]$.
4. **MINOR: 16C's $J\le600$ endpoints (erratum B17).** On rays 7 and 19–22 the complete-spin outside endpoint lies above 16C's value, so 16C's endpoint there is not a complete-spin statement.
5. **MINOR: Truncated EFT versus dispersive real part (Task 3).** At the ray-0 end the truncated EFT gives ${\rm Re}\,a_0(3/4)=4.24$, against $0.283$ dispersive. A disk imposed on the truncated EFT would test the truncation, not unitarity.
6. **MINOR: Wide 3D brackets along $g_0$ (Task 2).** The outside radii along directions that move $g_0$ are 5–318× the inside radii, because class $V$ sees Wilson coefficients only through the $O(\lambda)$ contact dressing.
7. **VERIFIED_PASS: Complete-spin outside certificates (Task 1).** 24/24 rays; 24/24 rays bracketed with exact inside witnesses.
8. **VERIFIED_PASS: 3D bracket set (Task 2).** 14/14 directions bracketed exactly.
9. **VERIFIED_PASS: T6 membership (Task 4).** A box of half-width 1/4 around the T6 point is inside both islands, by exact witnesses at the 5 simplex vertices.
10. **VERIFIED_PASS: Mass range and quadrature (Task 5, Task 1).** Certified extension to $X=62710$. The three-rule quadrature floor of $1.1\times10^{-8}$ is below the robust tolerance $10^{-7}$.
11. **VERIFIED_PASS: Cache-based re-verification (all tasks).** `recheck.py` recomputed every outside $\sigma$ (plain and robust) and re-ran 16C's exact checker on every inside witness from the state cache: 107/107 certificate files pass, pinned by file and state-set sha256.
12. **OPEN: $(g_0,a_3,f_0)$ boundary (Task 2).** 16C's one-loop system has no all-plus or one-minus rows.
13. **OPEN: Linkage is numerical (Task 3).** It is consistent below the gap. Above the gap no convergent projection exists.
14. **OPEN: Scheme conversion (Task 4).** The $O(1)$ constants of the keyhole → finite-transfer map are bounded, not computed. The membership box covers the bound by a factor $>10^3$.
15. **OPEN: Attack 1 interior certificates (Task 6).** They need a high-precision rebuild of rows 45–56.

## Reproduction

`pipeline.py` lists the stages in order. State caches live outside the repository, about 120–230 MB per model.

* **From the committed files** (`pytest -p no:cacheprovider -W error -v test_track17c.py`), the tests re-check exactly:
  * every outside certificate's Farkas arithmetic, class-$V$ membership, Arb tail and robust inequality, given its stored $\sigma$;
  * the centre and T6 witnesses, from their exported rows;
  * the Attack 1 exposing certificate;
  * the Lean status and the handoff consistency.
* **From the state cache** (`recheck.py --cache DIR`), every outside $\sigma$, plain and robust, is recomputed exactly on its own model. Every inside witness is re-run through 16C's exact checker on the full rows.
  * `results/recheck.json` pins each file's sha256 and each state set's sha256.
  * The tests require the record to cover every certificate file as it now stands.

## Honest Open Limits

1. **Not full unitarity (erratum 2).**
   * Every certificate refers to the capped relaxation of 16C's moment system on its mass grid $x\in[1,4000]$.
   * Partial-wave real parts enter only through the scoped Task 3 checks.
   * No statement here is a proof of full gravitational consistency.
2. **Cap normalization.**
   * The certificates use 16C's historical $x^4$ cap. Under the rows' own partial-wave normalization that cap is $x$ times tighter than $|S_J|\le1$.
   * The $x^3$ certificates bound the unitarity-normalized capped relaxation, but they inherit the same partial-wave normalization. That normalization has not been checked independently of X15B.
3. **Float rows are model data.**
   * Explicit rows ($J\le J_A$) are float64 values from a quadrature rule. Exact arithmetic starts from those dyadics.
   * Outside certificates also hold for per-state relative perturbations up to $10^{-7}$ (robust variant). The three-rule quadrature test measures the actual change at most $1.1\times10^{-8}$ (at $x=4000$, $J_A=18974$), a float64 floor.
   * Inside witnesses are exact for the exported rows only. Their robustness to row perturbations is not certified.
4. **Mass range and grid.**
   * States above $x=4000$ are outside 16C's model. The certified extension reaches $X=62710$; beyond it there is only a numerical extrapolation.
   * The factor-8 refinement re-certifies 4 of 24 rays (0, 6, 12 and 18), each within 1% of its factor-4 endpoint. The other 20 rays are certified on the factor-4 grid only, and inside witnesses are not rebuilt on the refined grid.
5. **Gaps between inside and outside.** The separator class $V$ has 15 of 38 dimensions; this is what makes the tail summable. On ray 0 the complete-spin endpoint lies in $[385.34,\,473.20]$. Narrower brackets need a larger tail-summable class or more explicit spins.
6. **Task 2.** The $(g_0,a_3,f_0)$ boundary on the one-loop system is not available, because 16C's system has no all-plus or one-minus rows. The 3D set is in $(g_0,g_2,g_3)$ at fixed $g_4$.
7. **Task 3.** The linkage is numerical. It is convergent only below the gap. Light-loop real parts, $O(\lambda^2)$, are omitted. The disk at energies above the gap cannot be imposed with a convergent u-channel projection in this model.
8. **Task 4.**
   * The conversion from the keyhole scheme to the finite-transfer scheme is bounded by an argument (only log-L terms shift, with $|\rho|\le21$), not computed.
   * $C_{2,1,1}$ is truncated after its first Fourier mode.
   * Membership is decided for 16C's capped object at the T6 control point, not for $P_{39}$.
9. **Task 6.**
   * Attack 1 is tree level, and no exact interior certificate exists yet.
   * The exposing certificate is exact, but it bounds the margin only. It does not decide whether the cancellation of rows 45–56 is exact in the continuum.
   * A high-precision rebuild of those rows, followed by an exact facial reduction or a high-precision conic solve, is still needed.
   * The six rays from (16, 1) keep X16C's outside certificates; their inside ends are numerical.
10. **Lean.**
    * Lean checks integer and dyadic arithmetic on exported data: node-0 support, tail aggregation, the ray-0 Farkas inequality (with $y\cdot b$ and $y\cdot Cd$ recomputed), and the full centre witness.
    * The explicit support over nodes 1–72 and on the other certificates is recomputed in Python from the state cache (`recheck.py`), not in Lean. pytest checks only the record of that recomputation, because the states are not committed.
    * Lean does not formalize Parseval, Arb integration, the quadrature, the float export or the physics.
    * Mutations run on reduced files with compiling controls, not on the full file.
