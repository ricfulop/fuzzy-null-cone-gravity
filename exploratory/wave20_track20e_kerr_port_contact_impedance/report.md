# Wave 20E · Kerr boundary action and contact impedance

**UNDERDETERMINED · Recommend HOLD for the derived-echo line.** At the frozen timelike cylinder the vacuum Dirichlet convexity condition holds, even though the normalized Brown–York tensor is nearly singular. The condition selects an admissible geometric ensemble, while Paper II leaves the ensemble, the canonically normalized source, and the retarded response unspecified. Reduced passive contact laws cross the damping threshold with the same finite bath. There is no physical value of $\Lambda$, $Z_0$, $c_g$, or the cost clock to insert in an observational prediction.

## Task verdicts

| Task | Verdict | Evidence |
|---|---|---|
| 0. Pre-registration | VERIFIED_PASS V1 | First commit `12bc495ddcbf54223183d2e0580ad19370ed8afb` on `35f67a9`. 84 damping rows, with 8,064 inherited audit comparisons and agreement within $10^{-14}$ absolute. |
| 1. Boundary action and embedding | MAJOR M1, OPEN O1 | Derived variational momenta and conditional Schur complement. The Kerr-to-fuzzy source map and retarded domain are missing. All four clock slots remain. |
| 2. Boundary conditions | VERIFIED_PASS V2, OPEN O2 | Lorentzian Brown–York tensor at the finite Kerr cylinder. Eigenvalue ratio $2.77\times10^{-81}$ to $1.06\times10^{-80}$ on the check grid. Full vacuum Dirichlet locally well-posed for compatible smooth near-Kerr data. |
| 3. Cubic | VERIFIED_PASS V3, OPEN O3 | Benchmark $0.16047711694015063$, 2,497 states. The cost-3 probe has no on-shell transition to the benchmark pairs. The physical constrained Kerr cubic and $c_g$ remain open. |
| 4. Gain | VERIFIED_PASS V4, MINOR m1 | 8,064 baseline failures reproduced. Across 9,072 grouped scan rows, the $d=0.003,\Lambda=1$ slices clear all estimated peaks at $\lvert R\rvert\simeq0.994018$. The historical reflectivity proxy is $0.970495$. |
| 5. Decision | MAJOR M2, OPEN O4 | No derived contact law or matched sensitivity floor. Gate 4 gains a fixed-offset test. Gate 5 gains a quantified missing boundary input and no falsifier credit. |

Severity tally: CRITICAL 0, MAJOR 2 (M1–M2), MINOR 1 (m1), VERIFIED_PASS 4 (V1–V4), OPEN 4 (O1–O4). Certified claims below use exact identities, a stated energy estimate, or a cited vacuum theorem. Cross-solver comparisons, the gain peaks, and the geometry condition ratios are numerical.

## Task 0 · Frozen thresholds (V1)

The 19E event draws, primary and secondary modes, signed gain band, $s=-2$ port, contact map, four clocks, and three $c_g$ values are stored verbatim in [prereg_20e.json](prereg_20e.json). The GW250114 draws are the published remnant median and marginal spin–mass stress corners. An overall sign convention in the exterior barrier and the finite wall propagation phase drop out of the real-frequency modulus test.

For barrier amplitude gain $G>1$, write $Z=x+iy$. The exact gain inequality $G|R_w|\leq1$ is the disk
$$
(x-C)^2+y^2\le C^2-1,\qquad C=\frac{G^2+1}{G^2-1}.
$$
Its real-axis interval is $[D,1/D]$, $D=(G-1)/(G+1)$. Thus $x\ge D$ is necessary and is sufficient on the low-loss real branch until $x=1$. At fixed positive $x$, increasing $|y|$ raises the modulus. An empirical maximum of $G$ supplies a comparison threshold, with no protection from an unsampled larger extremum or a cavity pole.

The independent decimal inversion of X19E's MST gain numbers reproduces the archived row thresholds (absolute tolerance $10^{-14}$). The 19E Wronskian ODE witness gains give the same threshold within $2\times10^{-10}$ absolute. Damping is independent of mass or clock at fixed spin and mode. Frozen median thresholds from the empirical band peaks follow.

| Event | $(2,2)$ | $(2,1)$ | $(3,3)$ |
|---|---:|---:|---:|
| GW250114_082203 | $4.9546\times10^{-4}$ | $1.1344\times10^{-6}$ | $8.3053\times10^{-6}$ |
| GW150914 | $5.8693\times10^{-4}$ | $1.2692\times10^{-6}$ | $1.0442\times10^{-5}$ |
| GW190519_153544 | $2.65237\times10^{-3}$ | $3.1638\times10^{-6}$ | $8.0943\times10^{-5}$ |

The weakest witness is $9.99105\times10^{-7}$ for the low-spin primary-event $(2,1)$, and $9.98855\times10^{-7}$ after the downward gain guard. The first commit also contains four pure-Init arithmetic theorems. They check gain inversion on rounded integers, the mirror tolerance separation, and the position of the 0.003 test above the frozen peak and reflectivity proxy. They formalize arithmetic conditional on the supplied numbers.

**MINOR m1.** 17F's injection ledger (`7623682`) and X17F V6/m2 (`ef74368`) give two independently replayed $\alpha_{50}$ values, 1.156677 and 1.186161, for GW150914 at $\epsilon=10^{-40}$, $\gamma=0.1,10$. Both reference Ohmic walls have $\lvert R\rvert=9/11$ in 16E's convention. Scaling only the first echo with identical prompt source, transfer and template shape gives proxy levels 0.946372 and 0.970495. The 17F injections scale the full train, which depends on the complex reflectivity through successive powers and a delay. Even a wall above the larger proxy needs matched calibration. GW190519's primary response was censored above $\alpha=10$ and GW250114 has no matched threshold. A common physical $\lvert R\rvert$ detectability floor cannot be extracted from these sources. The preregistration compares to the larger historical proxy numerically and requires a matched floor for a physical weak-absorber pass. Exact zero reflection is the separate matched-horizon control.

## Task 1 · The constrained boundary Hessian (M1, O1)

### Surface and mode labels

Use $M=1$ in Kerr geometry. Let $p=r_+$, $d=r_+-r_-$, $e=\ell_P/M$, and $r_w=p+d e^2/(4p^2)$ at the order frozen by 19E. This is a constant Boyer–Lindquist radius with equatorial proper offset $\ell_P$. The latitude-dependent leading proper offset is $\ell_P\sqrt{p^2+a^2\cos^2\theta}/p$. The background area has $A_H=4\pi(r_+^2+a^2)$ in $M=1$ units, and $A_w/A_H=1+O(e^2)$. **DERIVED** at fixed $a$ from the metric. **POSTULATED** for the comparison: use $R_A^2=A_H/(4\pi)$ for the round-corner occupation formula $s=A_H/(4\ell_P^2)$. Matching areas leaves the oblate cut metric undetermined by a round model. The occupation cutoff used here is Paper II's diagnostic construction.

Let $\varphi=\phi-\Omega_H t$. The Fourier modes have phase $e^{-ikt+im\varphi}$, $k=\omega-m\Omega_H$, and $K=H-\Omega_HJ$. The $m$ label is fixed by the axial Killing field. A spin-frame on a deformed cut identifies its spin-$-2$ sections with those on a round sphere. In the chosen identification the spheroidal harmonic can be expanded as $\sum_{j\ge\max(2,|m|)}b_{j\ell m}(a\omega)\,{}_{-2}Y_{jm}$ and projected into $\mathcal{B}_{-2}^{(N)}$ with $j\le N-1$. The axial $m$ superselection and the harmonic expansion follow once the chart and dyad are given. **POSTULATED** are the cut transport, the dyad phase, the radial mode projection, and the use of a particular magnetic and parity completion at finite rank. Kerr rotation generally mixes spherical $j$'s, and the single-$j=\ell$ diagonal diagnostic is a truncation.

The Teukolsky variable is a Weyl curvature component, with a tetrad weight. Paper II's $q$ is a canonically normalized metric shear. The missing linear map $J_{\ell m}$ must include tetrad conversion, metric reconstruction with gauge and completion data, and restriction into the reduced symplectic space. In the near-horizon flux basis the unnormalized $s=-2$ radial solutions have ingoing behavior $\Delta^2 e^{-ik r_*}$ and outgoing behavior $e^{+ik r_*}$. Use the separate Teukolsky flux coefficients to normalize these magnitudes. Their ratio and the gauge conversion are required when taking the impedance of local metric data. An ingoing wave of unit absolute $t$-energy flux has corotating flux magnitude $|k|/\omega$, from the mode angular momentum to energy ratio $m/\omega$. The signed gain can therefore be used in the same basis without identifying curvature amplitude with metric velocity. [Sasaki–Tagoshi, §§2 and 4](https://www.alphaxiv.org/abs/gr-qc/0306120)

A local affine Bondi–Sachs chart uses a freely chosen optical function $u$ and affinely parametrized hypersurface-orthogonal generators $\partial_v$. The chart has cut/normalization choices, including $u\mapsto f(u)$ and compensating reparametrization of $v$. The Kerr principal null congruence twists and does not by itself provide this chart. No equation in the fixed bulk action identifies the affine mode label $k_{\rm aff}>0$ in the cost with the signed frequency $k$. A corner modular parameter also needs a state and a matching to Killing evolution. At $T_H=\kappa_H/(2\pi)$, if $\nu=\lambda k$ is postulated, the cost Gibbs parameter is $1/(\lambda T_H)$. The values of $\lambda$ remain $r_+$, $R_A$, $1/\kappa_H$, and $(R_A/\ell_P)/\kappa_H$, in mass units. The Planck slot additionally uses a local cost time $R_A$ at the equator. Lapse redshift alone gives no such cost time. [Paper II, area, bundle, cost and affine action](../../paper2/paper2_einstein_gravity.tex)

Paper II's later reduced Dirichlet cavity uses a round spatial ball with unit boundary lapse and zero shift. Its explicit spatial Dirichlet-to-Neumann flux is a Lichnerowicz–York constraint observable of that cavity. The two-region gluing calculation instead imposes matching across the shared sphere, and the finite Type-II clock is an adjoined observer construction. These are specified models with their own data. They supply neither a global identification of the doubled cavity with the Kerr collar nor a retarded impedance with the corotating flux normalization. [Paper II, cavity compactness, corner sewing and single 4D cavity action](../../paper2/paper2_einstein_gravity.tex)

### Variational calculation

With outward normal to the varied domain, write $h$ for the induced Lorentz metric, $A_{ab}=\tfrac12\mathcal L_n h_{ab}$, $H=h^{ab}A_{ab}$, $\Pi^{ab}=Hh^{ab}-A^{ab}$. **DERIVED conditional on Dirichlet data.** Restore the total divergence in Paper II's affine rewriting of Einstein–Hilbert. For fixed $h$, add $2\int_C\sqrt{|h|}H$ in the $1/(16\pi G_R)$ normalization, and the compatible signed corner terms. These remove the uncontrolled normal derivatives of $\delta h$. The on-shell variation on $C$ is $ (16\pi G_R)^{-1}\int_C\sqrt{|h|}\Pi^{ab}\delta h_{ab}$, with fixed initial/final endpoint data and compatible joints. Near $h_0$, along a linear source path $h=h_0+\epsilon b$, the quadratic coefficient is
$$
S_D^{(2)}[b]=\frac1{32\pi G_R}\int_C b_{ab}\ \delta_b(\sqrt{|h|}\Pi^{ab}) + S_{\rm joints}^{(2)}.
$$
Here $\delta_b$ includes bulk solution, induced lapse and shift, and any compatibility data for the named boundary ensemble. The expression specifies a Hessian through a Dirichlet-to-Neumann operator, with its boundary domain still needed. In the Dirichlet problem the homogeneous allowed variations have $b=0$. Varying $b$ to define a source functional is different from using it as a freely varied dynamical wall coordinate. [Brown, Lau and York, §§II–III](https://www.alphaxiv.org/abs/gr-qc/0010024)

For conformal–mean curvature data the trace variation is $4H\,\delta\sqrt{|h|}/3$. Subtracting $(4/3)\int_C\sqrt{|h|}H$ in the same normalization converts it to $-(4/3)\sqrt{|h|}\delta H$. The remaining variation pairs tracefree momentum with conformal metric. The coefficient of $\int\sqrt{|h|}H$ is then $2/3$ in the $1/(16\pi G_R)$ normalization. For mixed data one adds a functional of boundary data whose variation gives the prescribed momentum law. A real local intrinsic quadratic term preserving the Dirichlet problem can still change its source Hessian. Without chosen endpoint conditions the affine bulk divergence or the flat transverse Gauss–Bonnet reduction cannot be used to drop such terms on a finite timelike wall.

**DERIVED conditional on an invertible specified domain.** For source $U$ and retained shear $q$, collect $Y=(q,U)$ and write the bulk-plus-boundary quadratic form on $Y$ and constraints $c$ as $\tfrac12(Y,c)^\dagger\bigl(\begin{smallmatrix}K_{YY}&K_{Yc}\\K_{cY}&K_{cc}\end{smallmatrix}\bigr)(Y,c)$. The constraint-reduced form is
$$
\tfrac12 Y^\dagger
  \bigl(K_{YY}-K_{Yc}(K_{cc}\vert_{\mathcal D})^{-1}K_{cY}\bigr)Y .
$$
It includes the surface terms in the kernels and, for inhomogeneous constraint data, the corresponding lifting to homogeneous data. Further eliminating interior radiative degrees with a retarded prescription gives a source kernel. The flat-patch result of Proposition 1, $M_{\rm red}=-P^2 I_2$ for $k_v\ne0$, fixes the interior free residue. It does not supply $\mathcal D$, the $k_v=0$ sector, or the Hessian of the finite Kerr boundary. Eliminating spatial constraints in a real conservative quadratic action is also distinct from taking the imaginary part of a retarded kernel after eliminating propagating degrees of freedom. [Paper II, Proposition 1](../../paper2/paper2_einstein_gravity.tex)

In one diagonal channel, put $U$ in an exterior characteristic variable with energy pairing force times velocity and characteristic admittance $Z_{\rm char}$. Write the cost source as $u=J U$ in cost time $t/\lambda$. The force per Kerr time divides the pulled-back action derivative by $\lambda$. Division by the velocity $-ikU$ gives
$$
Z=Z_0+\Lambda\,\frac{i[\chi(\nu)-\chi(0)]}{\nu},\qquad
\Lambda=\frac{J^\dagger J}{Z_{\rm char}},
\qquad
Z_0=\frac{\mathcal K^R_{\rm contact}(k)}{-ikZ_{\rm char}} .
$$
The convention for the load force sets the sign of $\mathcal K^R_{\rm contact}$ so a damping kernel is $-ikZ_{\rm char}\gamma$, $\gamma\ge0$. In a multichannel map the positive measure is pulled back as $J^\dagger(\cdot)J$. An incident $U$ has mean corotating power $Z_{\rm char}|k U|^2/2$, equated to the flux above in the relevant wave-amplitude convention. This defines the admittance if $U$ has been chosen. The explicit $\lambda^{-1}$ from source time cancels against the velocity in the quotient, with any clock factors inside $J$ retained. Changing $J$ by a real constant rescales $\Lambda$ quadratically with no change to the source-free calibration or bulk residue. A real stiffness contact gives purely imaginary $Z_0$ on the real nonzero band. An Ohmic contact comes from extra retarded data. Numerically all three physical quantities $\Lambda$, $Z_0$, and $\lambda$ are unset for every row. [Port scan](port_table.csv.gz)

## Task 2 · Finite-offset well-posedness (V2, O2)

### Kerr signature calculation

Use the boundary metric
$$
h=-\alpha^2dt^2+\Sigma\,d\theta^2+q_{\phi\phi}(d\phi-w\,dt)^2,\quad
q_{\phi\phi}=\mathcal A\sin^2\theta/\Sigma,\quad
\alpha^2=\Delta\Sigma/\mathcal A,\quad
w=2ar/\mathcal A ,
$$
where $\Sigma=r^2+a^2\cos^2\theta$ and $\mathcal A=(r^2+a^2)^2-a^2\Delta\sin^2\theta$. Take $n^r=\sqrt{\Delta/\Sigma}$ toward increasing $r$. In the orthonormal frame of the boundary slices $t=\mathrm{const}$, set
$$
b=n^r\,\partial_r\log\alpha,\quad
s_\theta=n^r\,\partial_r\log\Sigma/2,\quad
s_\phi=n^r\,\partial_r\log q_{\phi\phi}/2,\quad
v=-\sqrt{q_{\phi\phi}}\,n^r\partial_r w/(2\alpha).
$$
Then $A_{00}=-b$, $A_{0\phi}=v$, and $A_{\theta\theta}=s_\theta,A_{\phi\phi}=s_\phi$. In this frame
$$
\Pi=\begin{pmatrix}
-s_\theta-s_\phi&0&-v\\
0&b+s_\phi&0\\
-v&0&b+s_\theta
\end{pmatrix}.
$$
Orientation reversal multiplies this matrix by $-1$. **Certified signature at fixed offset.** $s_\theta+s_\phi=n^r\mathcal A_r/(2\mathcal A)>0$, since $\mathcal A_r=4r(r^2+a^2)-2a^2(r-1)\sin^2\theta>0$ for the frozen $r\ge p>1.61$. The angular block is positive. The singular $(r-1)/\Delta$ in $b/n^r$ dominates the bounded logarithmic radial derivatives at all latitudes, with poles interpreted in regular frames. For these spins and offsets $\Delta<10^{-79}$, while $\Sigma_r/\Sigma$ and $\mathcal A_r/\mathcal A$ are bounded by 10. The Schur complement in the time direction is negative, including the contribution $-v^2/(b+s_\theta)$. The $t$ cuts are spacelike for both metrics, and the slice-normal tangent time direction has negative $\Pi$ norm. A time flow along that direction can be chosen on the boundary. The theorem's time-function criterion does not require using the Boyer–Lindquist azimuth held fixed.

The condition ratio used here is the absolute small eigenvalue divided by the larger spatial eigenvalue in the indicated orthonormal frame. It is frame-dependent, with that frame fixed throughout. To leading order it is $(s_\theta+s_\phi)/b+v^2/b^2+O(e^4)$, with $b\sim p/(e\sqrt{\Sigma_+})$, $v=O(1)$ in mass units, and $s_\theta+s_\phi=O(e)$. This derives the $e^2$ scaling and incorporates frame dragging. The 118-digit matrix calculation at 101 values of $\cos^2\theta$ for each draw agrees with the independent leading expression to $10^{-13}$ relative. It brackets the sampled ratio at $2.76724\times10^{-81}$ to $1.05512\times10^{-80}$. At GW250114 median the sampled range is $7.40069\times10^{-81}$ to $1.00775\times10^{-80}$. These are fixed-offset conditioning estimates without a bound uniform in the horizon limit. [Geometry table](geometry.json)

### Admissible data and what they fix

| Data | Fixed-offset conclusion | Status of contact |
|---|---|---|
| Dirichlet induced metric | **Certified local well-posedness** for the geometric vacuum problem with compatible smooth near-Kerr data. The wall is timelike, a spacelike initial slice meets it at a compact corner, and the Lorentzian unreferenced $\Pi$ admits the common cuts and time direction. Theorem 1.1, §2.4 and the exterior localization in Remark 8.3 apply to this neighborhood. | Ensemble **POSTULATED** for the wall. Homogeneous perturbations have zero symplectic flux through the fixed induced metric boundary. A single diagonal conservative channel has $\lvert R\rvert=1$ where scattering is defined. This fixes neither the scalar phase nor a finite scalar $Z_0$ in X16E's basis. $\lvert R\rvert=1$ includes a Cayley pole at phase $\pi$. |
| Conformal class, mean curvature and angle | **OPEN** for Kerr. The conformal theorem gives injectivity and dense range of the linearization on the stated regular class, with an extra corner angle. This falls short of existence for general smooth data in Kerr. The flat spherical interior counterexample prevents a general inference. Its geometry differs from the Kerr exterior. | Ensemble **POSTULATED**. No dissipative coefficient follows from the trace Legendre transform. |
| Real mixed (Robin) | **Certified for a reduced wave model** with nonnegative boundary energy. Add a real stiffness and use the energy estimate below with the boundary potential included. A general metric Robin prescription still needs a gauge, corner and constraint-preserving complement and the corresponding estimate. | **POSTULATED** stiffness. Its contribution to $\operatorname{Re}Z_0$ vanishes on the real nonzero band. |
| Dissipative / Sommerfeld | **Certified for the reduced wave model** for the entire contact scan. Full harmonic Einstein Sommerfeld well-posedness has a hierarchy of boundary data for radiation, gauge and constraints. A scalar impedance and the vacuum Kerr background alone do not specify those data. Vacuum continuation across the tube gives a different well-posed local problem via the vacuum Cauchy problem with supplied compatible interior initial data. | **POSTULATED** dissipative law. Exact retarded Kerr continuation with future-horizon regularity and zero independent interior source conditions sets the inner reflection to zero in the exact horizon basis. A finite-radius local Sommerfeld equation need not give that exact condition. |

The Dirichlet theorem is local and smooth. Its perturbative domain may shrink as the wall is moved inward. It does not guarantee a uniform frequency-domain estimate over arbitrarily long $t$, and gives geometric evolution for prescribed metric data, with no postulate holding the proper distance to a perturbed dynamical horizon fixed. On the fixed Kerr background the stationary cylinder used here is in its hypothesis class. [An–Anderson Dirichlet v2, §§1–3, 7–8](https://www.alphaxiv.org/abs/2505.07128)

For conformal and dissipative data the scope follows the linear injectivity and density theorem, the explicit cavity counterexample, and the constraint-compatible Sommerfeld framework. Well-posedness of those systems does not provide a map to the normalized Teukolsky wall amplitudes. [An–Anderson conformal v2, §§1, 4 and 6](https://www.alphaxiv.org/abs/2503.12599) [Liu, Reall and Santos v2, §§3–5 and 7](https://www.alphaxiv.org/abs/2505.20410) [Winicour, §§II–III](https://www.alphaxiv.org/abs/0909.1989)

Friedrich and Nagy's vacuum formulation exhibits a family of admissible dissipative geometric data in a specified frame gauge. On the finite Kerr cylinder, take the boundary time flow, mean curvature and gauge data induced by the background. Its vacuum initial data and induced boundary data satisfy the corner consistency conditions by construction. With the boundary convention in their Eq. (7.14), choose the spin-$-4$ coefficient zero and the spin-zero coefficient $\beta_{\rm FN}$ with $|\beta_{\rm FN}|\le1$. Set the inhomogeneous datum to the corresponding combination of the background Weyl traces. The maximal-dissipativity criterion (7.15) then holds for any such $\beta_{\rm FN}$. Their local theorem with prescribed smooth compatible data, including inner boundaries, gives vacuum evolution in that gauge. The original theorem restricts geometric uniqueness independent of gauge to its constant mean curvature and vanishing source case. These data demonstrate freedom in admissible geometric radiation conditions even before the fuzzy source is introduced. The $\beta_{\rm FN}$ family is a curvature-trace law in a boundary tetrad. Identifying its coefficient with X16E's exact Kerr unit-flux reflectivity requires solving the finite-frequency matching. [Friedrich–Nagy, §§3, 7–8](https://users.math.msu.edu/users/gnagy/papers/hFgN99.pdf)

**Reduced constructive nonselection.** Consider the canonical near-wall wave equation on $x=r_*-r_{*w}\ge0$, with the positive energy for the two radiative components in the local corotating frame. At the left boundary $\partial_xU=\gamma\partial_t U+\mu U$, $\gamma,\mu\ge0$. Integration by parts gives $\frac{d}{dt}(E+\mu |U(0)|^2/2)=-\gamma|\partial_t U(0)|^2$ with zero other boundary flux. This gives uniqueness and stability, and characteristics give existence for compatible wave data with $\mu=0$ by prescribing the incoming characteristic in terms of the outgoing one with coefficient of modulus at most one. For $\mu>0$, the same characteristic equation coupled to the boundary trace is a linear first-order boundary evolution with a nonnegative energy. Smooth bounded lower-order bulk terms on compact collars are covered by a finite-time Grönwall estimate. The local Killing field is timelike on a sufficiently small collar. This estimate is for reduced radiative data and is independent of the small $\Pi$ eigenvalue.

In units of the characteristic admittance, $\gamma$ yields $R=(1-\gamma)/(1+\gamma)$ for $\mu=0$ in the near-wall characteristic basis. In the scan the same formula is a law declared directly in the X16E flux basis, with a local-to-channel phase and amplitude map implicit. One realization is a separate semi-infinite canonical wave bath with action $\gamma Z_{\rm char}\int dt\,dy\,[(\partial_t X)^2-(\partial_y X)^2]/2$ and $X(t,0)=U(t)$. Imposing only an outgoing wave toward increasing $y$ gives the damping traction $\gamma Z_{\rm char}\partial_t U$ on the load. It is a positive-energy extension and a causal, passive reduced input-output law. Its coefficient is freely specifiable and is zero if this particular appended load is omitted. The realization adds boundary dynamics and a retarded state. It identifies precisely a datum missing from the action rather than claiming a derivation of a new boundary sector from the occupation prescription.

A closed finite Hermitian boundary sector has pure-point Lehmann absorption in the unwindowed real-frequency response. Its analytic off-line response cannot yield a constant strictly positive Ohmic term on an open interval. Such a term would require an extra retarded continuation or load, or a continuum limit with a suitable spectral density. This finite-sector observation fixes neither the retarded ensemble at the interface nor the absorption of the physical limit.

The electromagnetic $4\pi$, or $377\,\Omega$ in SI, is an ingoing-horizon Maxwell resistance. Gravitational membrane shear viscosity is $1/(16\pi G_R)$ under regular classical horizon continuation. The classical purely ingoing spin-2 state has $R=0$ and hence $Z=1$ in the adopted Cayley convention. This is a useful conditional matched control. The finite wall has a different domain of allowed continuation. Finite-radius derivative and potential corrections already matter in the Schwarzschild membrane matching. [Damour, Black-hole eddy currents](https://doi.org/10.1103/PhysRevD.18.3598) [Price–Thorne, stretched horizon](https://doi.org/10.1103/PhysRevD.33.915) [Parikh–Wilczek, §§III–IV](https://www.alphaxiv.org/abs/gr-qc/9712077) [Maggio et al., §II and Eqs. 11–13](https://www.alphaxiv.org/abs/2006.14628)

## Task 3 · Cubic and the meaning of the benchmark (V3, O3)

Once a boundary domain is chosen and the linear constraint solution is $c=C_1 q$, a change $O(\kappa q^2)$ in the constraint solution contributes first at quartic order, since the quadratic part is stationary under the compatible constraint variations. For $E=(I,C_1)^T$, the cubic on canonically normalized, reconstructed solutions has bulk part $\kappa V^{(3)}[Ef_p,Ef_1,Ef_2]/6$ in the action expansion, symmetrized over all insertions. The coefficient of the trilinear monomial with three distinct labeled fields has the six permutations. The operator matrix element additionally includes canonical mode conversion and Bose factors for indistinguishable modes, and the cubic boundary/joint terms evaluated on the same solution. Formally,
$$
c_g=\frac{R_A}{\kappa}\,
       \frac{\langle 12 |H_3^{\mathrm{red,cost}}|p\rangle}
       {\langle12|\widehat{\mathcal V}_3^{(N)}|p\rangle}
$$
only for nonzero comparable matrix elements in an identified Hilbert space and cost clock. $H_3^{\mathrm{red,cost}}$ is the cubic Hamiltonian with the true constraint domain, expressed in cost units. The numerator requires a symplectic norm, a radial integral of the reduced vertex, magnetic Clebsch–Gordan coefficients and the trace/boundary terms. Time and axial translation require $k_p=k_1+k_2$ and $2=m_1+m_2$ for a stationary $(2,2)$ splitting. The finite 19E model has one reduced angular copy and gives an independent thermal oscillator to a constrained scalar. Its cost-3 shear has no on-shell transition to any benchmark pair, whose minimum cost is 6.5. Neither kinematical obstruction supplies a zero or a normalization for the physical curved Kerr amplitude. The diagnostic $c_g=0.5,1,2$ values all remain POSTULATED. [Paper II, cubic trace and Propositions 1–2](../../paper2/paper2_einstein_gravity.tex)

**Numerical benchmark.** The independently evaluated SymPy Wigner symbols in [reproduce.py](reproduce.py) give the signed parity-average and then the normalized angular squares. Radial costs are computed as fractions. At $(N,B,B_{\rm ext},g)=(32,6,26,0.08)$ summing the excluded pairs gives $g^2\sum |v_i|^2/(E_i-3)=0.16047711694015063$, from 2,496 pair states plus the probe, with $j\le6,k_{\rm aff}\le19$. Natural rank and energy caps give 3,277 total states and 0.17872644791821882. The result validates the off-shell resolvent normalization at the diagnostic value of $g$. The fit-free geometric scale is $\kappa/R_A=4\sqrt{2}\pi/\sqrt{s}$. The benchmark supplies no cubic Kerr mode matrix element.

## Task 4 · Contact scan and passivity (V4)

The pinned `84b24ac` atomic measures and response rows supply the finite diagnostic bath. The code independently reevaluates the paired triangular density at the witness on all 8,064 rows and matches the archived values to $3.42\times10^{-14}$ relative for non-negligible entries. All 6,048 geometric rows fail at $\Lambda=1,d=0$ with minimum guarded gain margin $1.997713\times10^{-6}$. The separate $g=0.08$ stress diagnostic fails on all 2,016 rows. The exact finite-$g$ bound, conditional on the finite force norm, covers coalescing lines. At $\Lambda=1$ its maximum is $4.72928\times10^{-73}$. No bound from this finite model is used for the physical $B=sQ_*$ sequence.

For a positive measure $\mu$ the impedance is $i\int d\mu(\xi)/(z-\xi)$. Its real part is the positive Poisson integral throughout $\operatorname{Im}z>0$. The paired measure respects the real-field convention and the constant scanned contact preserves positive reality. If $A$ denotes $\Lambda$ times the all-line absorption bound, then $0\le\operatorname{Re} Z_b\le A$ and $|\operatorname{Im} Z_b|\le 2A/\pi$. The latter uses the triangular Hilbert transform's maximum $2\log(1+\sqrt 2)/h<2/h$ and the same spectral mass bound used for absorption. All-line real-axis reflectivity bounds follow from the Cayley difference identity
$$
 |R(d+Z_b)-R(d)|=\frac{2|Z_b|}{(1+d)|1+d+Z_b|}
 \le \frac{2 A\sqrt{1+(2/\pi)^2}}{(1+d)^2}.
$$
A lower bound also follows by minimizing the real-axis Cayley modulus over $x\in[d,d+A]$, since adding reactance can only increase the modulus. This yields stronger failure limits than subtracting the disk radius from $R(d)$. Impedance and complex-modulus witness calculations were checked against one another for each extrapolated scan comparison.

| Contact $d=\operatorname{Re}Z_0$ | $\Lambda$ | Observed diagnostic over the applicable 252 event/draw–mode–slot–$c_g$ groups |
|---:|---:|---|
| 0 | 1 | 252 fail a guarded witness. Reflection differs from unity by at most $9.46\times10^{-73}$. |
| 0 | $10^{66}$ | 252 fail a guarded witness. All-line $\lvert R\rvert\ge0.999999054$. |
| 0.003 | 1 | 252 clear the estimated peaks. $\lvert R\rvert\simeq0.994018$ and the largest estimated loop upper comparison is 0.999305. Above the historical proxy. |
| 0.003 | $10^{66}$ | 252 clear the estimated peaks. All-line $\lvert R\rvert$ in $[0.9940170,0.9940191]$. |
| 1 | 0 | 252 zero-reflection controls. |
| 1 | $10^{66}$ | 252 clear the estimated peaks. All-line $\lvert R\rvert\le2.804\times10^{-7}$, below the proxy and above the frozen numerical exact-match tolerance in some row bounds. |

The [port table](port_table.csv.gz) gives 9,072 rows for the complete predetermined product, aggregating each group over 24 combinations of regulator and compact-window width. It retains both $D_{\rm need}$ values, all-line $\operatorname{Re}Z$ and $|R_w|$ bounds, sampled witness quantities, proxy classification, positive reality, and gain statuses. Across the 217,728 underlying comparisons, 64,479 fail a guarded witness, 147,456 clear the empirical peak and 5,793 are unresolved. The empirical passes concern the independent barrier estimate combined with an analytic wall envelope. They provide neither a uniform interval enclosure of the barrier nor an observational amplitude prediction.

## Task 5 · Decision (M2, O4)

**UNDERDETERMINED. HOLD.** The adopted class contains a continuum of positive-real reduced contact laws. Zero damping fails the frozen gain witness; 0.003 crosses the largest estimated real-damping threshold while staying highly reflecting; a classical transparent continuation fixes the zero-reflection control conditional on its regularity and state data. The latter two are choices of boundary physics. The geometric Dirichlet theorem does not select those choices or the source map. No evidence fixes a physical $\Lambda<10^{60}$, so the physical MIRROR criterion is unfulfilled even though the finite mirror diagnostic is decisive. No derived weak- or total-absorber candidate results from the frozen rules.

A scoped retirement would record that Paper II as specified does not determine a testable echo response on this Kerr surface. It would leave open reflective or absorbing extensions with new boundary data and would carry no inference about observed signals or a general obstruction to quantum gravity. The missing postulate is a **constraint-compatible timelike boundary action and retarded state, with a canonical source and flux identification**. It must fix the finite radiation load, bath coupling, and clock, and make clear whether to continue into a classical interior. A calibrated prompt source is a separate observational input.

Wave 21, conditional on that postulate and specified $Q_*$, should construct the constrained lower-bounded corotating generator and prove a uniform lower form bound with its counterterms. The bare fixed-$g$ lift lacks the bound. The resulting spectral response must be controlled along $B=sQ_*$ with rank and extension cutoff removal, at fixed compact width before the $h\to0$ limit. A bounded CPU pilot can test coercivity, mass tightness, and both subtracted response parts on a small hierarchy, then attempt an interval Kerr barrier check. Estimate 16–32 CPU core-hours for implementation and finite pilot after the physical model is specified. Analytic bounds needed for the physical limit have no reliable compute estimate. The 19F preflight still governs any later data-facing work.

## Provenance and reproduction

- Immutable source inputs from `2baf373`, `84b24ac`, `427b03c`, `7623682` and `ef74368`; historical convention and limitations from X16E `439c56b`, X17E `7ad0669$ and X18E `d6ece4d`. The ingoing basis is defined by the spin-$-2$ Frobenius pair with the flux weights in 19E's `kerr_exterior.py`, checked independently in X19E's `kerr_mst.py` and `kerr_gains.py`. No solver source from those branches is needed to run this folder.
- Literature via alphaXiv full text: 2505.07128 v2 (§§1–3, 7–8), 2503.12599 v2 (§§1, 4, 6), 2505.20410 v2 (§§3–5, 7), 0909.1989 v2 (§§II–III), gr-qc/0010024 v3 (§§II–III), gr-qc/9712077 v2 (§§III–IV), 2006.14628 (§II, Eqs. 11–13), and gr-qc/0306120 v1 (§§2, 4). The original Brown–York ID gr-qc/9209012 resolved in the arXiv index but its alphaXiv full text was unavailable. Brown, Lau and York supplies the variational derivation used here. Damour and Price–Thorne were verified at their journal DOIs.
- Run `python3 -B reproduce.py` with the thread settings in the brief and local Git objects present. The scan runs in one process and checks the load. The only Python dependencies beyond the standard library are NumPy, SymPy, and mpmath. Run `pytest -p no:cacheprovider -W error -v` from this folder with the same environment. The suite regenerates the outputs, verifies the pre-registration, and exercises four live Lean mutations. No new figures were required for this tabular comparison.
- No on-source search or strain access, no remote spend, and local commits only. The byte-identical mirror contains [wave21_handoff.json](wave21_handoff.json), [port_table.csv.gz](port_table.csv.gz), and the verification files.

## Honest Open Limits

- No physical matched value for $Z_0$, $\Lambda$, $c_g$, or $\lambda$, and no physical Kerr cubic calculation. The equations here specify how those values would enter and show why the published flat-patch and finite-cost normalizations leave them free.
- The fixed-offset Dirichlet result concerns compatible vacuum data in the geometric theorem. The constructive impedance family has a reduced local energy estimate. A full nonlinear Einstein completion for every impedance in that family, with a changing wall and a uniform horizon limit, remains open.
- For a homogeneous conservative geometric wall the energy statement is about the complete radiative boundary data. A scalar diagonal reflection phase additionally needs channel matching. The leading near-wall scalar characteristic identification is not a uniform estimate near the two endpoints of the signed band.
- The D_need estimates and conditional wall envelopes do not certify the complex spectrum. Calibration applies to the stated finite diagnostic, with its magnetic compression and constrained-scalar surrogate, and leaves $Q_*$ and regulator convergence open.
- The historical proxy comes from two GW150914 template replays under a first-echo scaling assumption. No matched GW250114 detectability floor, waveform prediction, or frozen strain band follows.
