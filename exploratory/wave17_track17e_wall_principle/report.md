# Kerr wall response, finite bath, and threshold mode count

**HOLD for a derived nonzero echo.** Exact dilatation covariance leaves one free dissipation coefficient per channel. The classical ingoing-port condition fixes all three coefficients to unity and gives zero echo. A closed finite bath passes the 1% error criterion for a specified exponentially windowed impedance. Uniform pointwise approximation on the real axis fails, and the required gravitational dynamics remain unidentified.

| Task | Verdict | Evidence |
|---|---|---|
| 1. Wall principle | **HOLD. CERTIFIED NON-UNIQUENESS** in the normalization-blind class | Dilatation, Gibbs balance, the cost projector and homogeneous selection rules leave an overall force normalization and the wall offset free. The added classical port match gives zero loop gain. |
| 2. Finite bath | **HOLD** for the physical embedding | Certified real-axis obstruction. Conditional finite-state construction with analytic windowed error below 0.26%, zero passivity violation, and recurrence at 34.87 and 73.75 s. |
| 3. Threshold instability | **HOLD** for a global Kerr verdict | 128 numerical windings. The exact local Kerr count is zero versus one for sufficiently small gaps. An exact counterexample refutes the universal claim in a bounded analytic cavity class. |
| 4. Echo bank | **PASS** for a conditional injection handoff | 64 conditional, 16 separate thermal, 8 null, 24 excluded. No added rows. |
| 5. Regulator scope | **PASS** | Kinematic cost-mask embedding is distinct from the physical force and generator, and from Paper I's nonlinear dynamics. |

| Severity | Finding |
|---|---|
| VERIFIED_PASS | Scaling argument and scale-covariance reduction. |
| VERIFIED_PASS | Exact classical matched-port control and conditional Planck-distance formula. |
| MAJOR | Every dissipative target tested fails the strict closed finite-state real-axis criterion. |
| VERIFIED_PASS | A finite spectral line model obeys detailed balance, with rigorous windowed error and recurrence bounds. |
| OPEN | The finite projected gravitational force and its physical corotating generator are undetermined. |
| VERIFIED_PASS | Small-gap phase theorem, exact local Kerr signs, and rational cavity counterexample. |
| MINOR | The added area-line example violates the gain screen for the GW190519 2,2 channel. |
| OPEN | Kerr windings lack interval exclusions, global contour completion and a physical canonical wall map. |
| VERIFIED_PASS | All 112 classifications preserve the binding bank restrictions. |
| VERIFIED_PASS | Lean finite arithmetic and four live mutations. |

Severity tally is **0 CRITICAL, 1 MAJOR, 1 MINOR, 6 VERIFIED_PASS, 2 OPEN**.

## 1. What fixes the response

Use $M=1$ for angular frequencies, the time convention $e^{-i\omega t}$ and $k_{\ell m}=\omega-m\Omega_H$. The formulas below apply with independent channel parameters and the following substitutions.

| Spin −2 channel | Impedance evaluated at |
|---|---|
| 2,2 | $k_{22}=\omega-2\Omega_H$ |
| 2,1 | $k_{21}=\omega-\Omega_H$ |
| 3,3 | $k_{33}=\omega-3\Omega_H$ |

The local reflection is $R=(1-Z)/(1+Z)$. The loop is $L=B_{\ell m}(k)R(k)e^{i\tau k}$, with $B$ the convention-fixed Kerr reflection and $\tau=-2r_*^w$. Its sampled gain screen is taken over $0<\omega<m\Omega_H$. Magnitudes alone leave the complex transfer under a separate field and surface identification. For an even nonnegative dissipative density $g$, the Cauchy representation with a fixed subtraction gives a holomorphic positive-real $Z$, its KK relation and passive $R$. In a Gibbs bath the line weights satisfy $G_<=e^{-\beta k} G_>$ and $G_>-G_<=2k\operatorname{Re}Z$, distributionally for discrete lines. These properties are **certified** for the stipulated response models, including their stated continuation and subtraction.

### A. Dilatation covariance and the classical membrane

Impose $Z_{\ell m}(a z)=Z_{\ell m}(z)$ for all $a>0$ in the UHP in a real diagonal port, with the paired reality relation in the conjugate azimuthal channel. Differentiating gives $zZ'=0$. In the specified real-resolvent convention $Z_{\ell m}=\gamma_{\ell m}\ge0$ and $R_{\ell m}=(1-\gamma_{\ell m})/(1+\gamma_{\ell m})$ in all three channels. This **partially fixes** the response by eliminating reactive and frequency dependence, and **leaves free** both the individual $\gamma_{\ell m}$ and $\epsilon$. The covariance is added. Passivity, UHP analyticity, subtracted KK and continuum Gibbs/FDT feasibility are certified. The exact gain condition, given barrier supremum $b>1$, is $(b-1)/(b+1)<\gamma<(b+1)/(b-1)$.

An independently motivated added condition is to match the *classical purely ingoing* horizon port. For a flux-normalized local wave it gives $\partial_{r_*}X=-ikX$, hence $Z=1$, $R_{22}=R_{21}=R_{33}=0$ and $L=0$. This **fixes** all $\gamma$ and all reactive terms in that port and **leaves free** the stretched matching surface. A literal classical horizon is the limiting null boundary, with $\epsilon=0$ and no echo train. The stretched implementation transports the matched condition as an effective near-horizon control. The Schwarzschild shear normalization of Maggio et al. gives $\eta_{\rm BH}=1/(16\pi G)$ and realizes this port condition in the horizon limit. Extending that shear formula to finite Kerr radii requires a canonical field map. The Kerr null follows directly from imposing the ingoing wave condition in the local port. Wall checks and zero loop gain are certified in that model with the continuum equilibrium completion described above. [Maggio et al., Eqs. 10–16](https://www.alphaxiv.org/abs/2006.14628). [Oshita, Wang and Afshordi, Appendix B](https://www.alphaxiv.org/abs/1905.00464).

A separate geometric assumption could specify one Planck length of equatorial proper distance on a Boyer–Lindquist constant-time slice. Then $\rho=2r_+\sqrt{r_+\epsilon/(r_+-r_-)}+O(M\epsilon^{3/2})$ using dimensional $r_\pm$, so $\epsilon\simeq(r_+-r_-)\ell_P^2/(4r_+^3)$. This **fixes** $\epsilon$ at leading order for the postulated distance and slice, and leaves $\gamma$ free. The projector supplies neither the slice nor the proper-distance prescription. The example is a location sensitivity and carries no new waveform.

### B. Using the budget to normalize FDT

The precise hypothesis under review is a fixed finite projector $P$, a Gibbs generator preserving $P$, and projected channel forces $F=PFP$ obeying homogeneous covariance or selection rules. Under $F\mapsto uF$, the support, total occupation cap, normalized Gibbs state, detailed balance and homogeneous rules stay fixed. The spectral density and the force-induced impedance with the same subtraction scale as $u^2$. This proves **certified non-uniqueness** for any principle invariant under this rescaling that purports to determine the nonzero normalization. The proof also applies to entropy of *normalized* weights. Extra dynamical constraints or a separately normalized sum rule can break the invariance.

For example, if one adds a measured or independently derived $C_{\ell m}=\int_0^\infty g_{\ell m}(\nu)d\nu$ and assumes a Drude width $W_{\ell m}$, then in each channel $Z_{\ell m}=\gamma_{\ell m} W_{\ell m}/(W_{\ell m}-ik_{\ell m})$, $\gamma_{\ell m}=2C_{\ell m}/(\pi W_{\ell m})$. The Cayley transform gives the corresponding frequency-dependent $R_{\ell m}$. The bath constraints are certified for this family and the gain criterion is parameter-dependent. Fixing $C$ alone **partially fixes** the Drude shape and scale combination conditional on the Drude ansatz. Paper II supplies no $C$, $W$ or reactive subtraction tied to the Kerr port. FDT at fixed temperature and occupation budget alone **leaves free** all normalized responses and $\epsilon$. The matched membrane in A is the special alternative where the port condition does supply normalization.

### C. Maximum entropy

Specify a flat reference measure on a finite band $[0,W]$, normalized dissipative shape $p=g/C$, a fixed total weight $C$, and zero extra reactive term. Relative entropy gives the unique flat $p=1/W$ by the Gibbs inequality. By symmetric continuation, $g=\gamma\mathbf{1}_{|k|<W}$, $\gamma=C/W$, and

$$
Z(k+i0)=\gamma\mathbf{1}_{|k|<W}+\frac{i\gamma}{\pi}\log\left|\frac{k+W}{k-W}\right|,
\qquad R_{\ell m}=\frac{1-Z(k_{\ell m}+i0)}{1+Z(k_{\ell m}+i0)} .
$$

Here $W$, the reference measure, the total force weight and the reactive convention are added. The entropy assumption **partially fixes** the shape conditional on the reference and band, **leaves free** $\gamma$ and $\epsilon$ given the Paper II budget, and would fix $\gamma$ if $C$ and $W$ were supplied. A different reference measure changes the maximizing shape. The even Cauchy representation certifies passivity, UHP analyticity, KK and equilibrium FDT. The benchmark $(\gamma,W)=(1,4)$ passes the numerical gain screen in all six channel/event combinations. It is a parameter probe without a unique bank row.

### D. Area-line comparison

The first-law ansatz $\Delta A=\alpha\ell_P^2$ gives centers $k_n=n\alpha\kappa/(8\pi)$, with line physics and surface location supplied independently. Cardoso, Foit and Kleban model a near-horizon filter, and Luo and Zhang use step-shaped absorption and a simplified phase for massive scalar perturbations. A model with exact zeros of $R$ on open linewidth intervals and nonzero $R$ elsewhere lacks a bounded causal completion by Hardy uniqueness. For a concrete causal spin-2 comparison here, use $\Delta=\kappa$ ($\alpha=8\pi$), $d=\Delta/60$ and nine lines. For each of 2,2, 2,1 and 3,3 take

$$
R_{\ell m}(z)=\prod_{n=-4}^4\frac{-i(z-n\Delta)}{d-i(z-n\Delta)},\qquad z=k_{\ell m}+i0 .
$$

Each factor is Schur in the UHP with a lower-half-plane pole and isolated real absorption zero. The symmetric line set enforces reality. Its inverse Cayley impedance is positive-real, satisfies KK, and admits a Gibbs bath completion if the noises are assigned by FDT. The original line rule alone leaves those choices open. The line rule **partially fixes** the centers and **leaves free** a constant $\gamma$ (which has no intrinsic role here), the remaining response and $\epsilon$. The illustrative completion fails the uniform numerical screen for the GW190519 2,2 channel. This is external phenomenology throughout. [Cardoso, Foit and Kleban, Sec. 2](https://www.alphaxiv.org/abs/1902.10164). [Luo and Zhang, Eqs. 5 and 20–22](https://www.alphaxiv.org/abs/2404.10742).

| Event | Channel | Approximate Ohmic $\gamma_{\min}$, upper $1/\gamma_{\min}$ | Entropy example peak $|L|$ | Area example peak $|L|$ |
|---|---:|---:|---:|---:|
| GW150914 | 2,2 | $5.87\times10^{-4}$ | 0.031944 | 0.999394 |
| GW150914 | 2,1 | $1.27\times10^{-6}$ | 0.015938 | 0.998693 |
| GW150914 | 3,3 | $1.04\times10^{-5}$ | 0.048088 | 0.998719 |
| GW190519 | 2,2 | $2.65\times10^{-3}$ | 0.039139 | 1.003154 |
| GW190519 | 2,1 | $3.16\times10^{-6}$ | 0.019507 | 0.998695 |
| GW190519 | 3,3 | $8.09\times10^{-5}$ | 0.059026 | 0.998815 |

The screen is numerical except for zero matched-port gain and the algebraic Ohmic interval criterion. The 2,2 data are from the pinned grid and the other channels use 80 solve points with interpolation. The largest horizon flux residual across the new channels is $5.64\times10^{-10}$. Sixteen independent refinement comparisons change greybody values by at most $6.48\times10^{-12}$. The model from the binding errata with exact whole-axis Boltzmann amplitude remains excluded for every phase.

## 2. Finite bath and error metric

**Certified real-axis obstruction.** At finite closed dimension, the equilibrium retarded force has a finite Lehmann sum. Its dissipative measure consists of atoms at energy differences, and its Cayley transform is lossless at regular real frequencies. With the static subtraction, its ordinary $\operatorname{Re}Z$ vanishes away from the Bohr lines. For an Ohmic target the relative complex-impedance error is at least 1 there. For Drude it is at least $W/\sqrt{W^2+k^2}$ and the supremum is at least 1 since each event band includes $k=0$. These bounds apply to the stated uniformly pointwise metric and are independent of total dimension and recurrence. An exactly Markov-damped pseudomode can realize the Drude expression but the associated sink is extra physics. A closed unitary finite oscillator truncation retains spectral lines.

**Certified windowed construction.** Use $\Delta=1/8192$, $\eta=1/4096$, $\nu_j=(j+1/2)\Delta$ up to cutoff $A=512$, with $j=0,\ldots,4194303$. Define

$$
Z_D(z)=\frac{i\Delta}{\pi}\sum_j g(\nu_j)
  \left[(z-\nu_j)^{-1}+(z+\nu_j)^{-1}\right].
$$

Compare $Z_D(k+i\eta)$ with the continuum $Z(k+i0)$, with error divided by $|Z(k+i0)|$. The shift is exponential time weighting $e^{-\eta t}$ of the retarded kernel. In the infinite midpoint lattice the Ohmic quotient is $-i\tan(\pi z/\Delta)$. For Drude it is $W^2/(W^2+z^2)$ times $[-i\tan(\pi z/\Delta)+iz\tanh(\pi W/\Delta)/W]$. These follow from the partial fractions of the tangent and hyperbolic tangent. With $r=e^{-2\pi\eta/\Delta}$ the tangent alias is bounded by $2r/(1-r)$. For Drude the remaining term adds at most $2|z|e^{-2\pi W/\Delta}/W$ inside the bracket, with overall relative prefactor bounded by $W/(W-\eta)$. The paired omitted midpoint terms have absolute magnitude bounded by

$$
\frac{2\gamma |z|}{\pi A\,[1-(|z|/A)^2]}
$$

using the integral upper bound for midpoint quadrature of the convex tail $1/\nu^2$. For Drude multiply by $W^2/A^2$, and use the appropriate target magnitude in the denominator. The target shift contributes at most $\eta/(W+\eta)$ for Drude and zero for Ohmic. These estimates imply the conservative bound 0.26% even using $|z|<2.01$, $\pi>3.14$ and $e>2.7$. The sharper evaluated bounds are below. They apply to every positive $\gamma$ for each width by homogeneity.

| Event | 16E angular window $M\omega$ | Detector band | Ohmic bound | Drude $W=0.1$ bound | Drude $W=1$ bound | Longest accepted third echo | Full recurrence |
|---|---|---|---:|---:|---:|---:|---:|
| GW150914 | 0.03–2.39962 | 14.09–1127.34 Hz | 0.24930% | 0.24425% | 0.02511% | 0.910 s | 34.874 s |
| GW190519 | 0.03–2.39962 | 6.67–533.12 Hz | 0.23818% | 0.24425% | 0.02511% | 2.132 s | 73.745 s |

The positive-real shifted and unshifted transfers give an exact **zero** maximum excess of $|R|$ above unity over the entire real axis, including outside the window. Raw pointwise absorption is absent off the Bohr lines. The signed response recurs at $4\pi/\Delta=102943.708M$, with an earlier sign reversal at half that time. The exponential observation window weights the latest echoes materially. The error bound is for the retarded response in this window and does not bound unwindowed strain.

One can realize the positive measures in a finite star Hamiltonian at the specified temperature. Use vacuum and one level per distinct $\nu_j$ with energy $\nu_j$, Gibbs probabilities $p_0,p_j$, and choose $|F_{0j}|^2=\nu_j g(\nu_j)\Delta/[\pi(p_0-p_j)]$. A static subtraction then yields the displayed impedance and the signed line identities. In particular, the positive-frequency noise weights are proportional to $p_0|F_{0j}|^2$ and $p_j|F_{0j}|^2$ and swap on the negative line. Raw KMS/FDT is exact as a spectral identity. Exponential smoothing is an observation of the retarded response and does not turn its broadened line shapes into exact equilibrium Wightman spectra.

For a kinematic embedding, pick the vacuum and radial one-particle labels $1,\dots,4194304$ with the channel's $(j,m)$ in the Paper II occupation basis. Given that radial label range, angular rank at least 4 and a dimensionless budget $B\ge4194305$ suffice for all three channels since the cost is $k_{\rm radial}+t_j^2/k_{\rm radial}$ with $t_j^2\le5$. The common vacuum can be shared with independent channel forces and conjugate modes supplied for a real metric. This uses a freely assigned sector-preserving finite generator with the specified Bohr lines, temperature-dependent model couplings chosen at one temperature, and a sufficient kinematic budget. A specified physical diamond could have a different finite sector and generator. No projected gravitational force with these matrix elements was derived.

## 3. Small gap and argument-principle count

At fixed $\epsilon$, let $k=\omega-m\Omega_H$, gap $h>0$, and

$$
Z_h(k)=1+\frac{i}{\pi}\log\frac{k-h}{k+h},
\qquad F_h(k)=1-B(k)e^{i\tau k}\frac{1-Z_h(k)}{1+Z_h(k)} .
$$

The logarithm is the UHP continuation of the gap response. Within the gap $\operatorname{Re}Z=0$. The interval $-h<k<0$ inside the superradiant band consequently fails the uniform gain screen for every $h>0$. Its gain alone does not constrain the winding.

**Certified small-gap theorem, stated class.** Suppose $B$ is bounded and holomorphic in the UHP and extends through corotation with $B(0)=e^{i\phi}$, $0<|\phi|<\pi$, $a=\operatorname{Re}(B'/B)(0)<0$. Keep any finite $\tau\ge0$. For sufficiently small positive $h$ there is exactly one UHP zero if $\phi>0$, and zero if $\phi<0$. To see this, set $u=k/h$. Outside a fixed large disk in $u$, the reflection is $O(1/|u|)$ uniformly by the integral representation of $Z_h-1$ and the bound on $B$. On the remaining compact upper half-disk, a limiting zero of $F_h$ must satisfy $R_1(u)=e^{-i\phi}$. Strict passivity in the open half-plane and on the real line outside the gap excludes those points. The two branch endpoints have limit $-1$. Inside the real gap the phase is strictly increasing from $-\pi$ to $\pi$ with the unique candidate

$$
u_0=\tanh[-(\pi/2)\tan(\phi/2)] .
$$

The analytic continuation from above through that interior segment gives a simple root and the implicit function theorem isolates its unique continuation. Writing $A=d\arg R_1/du$ at $u_0$ gives $A>0$ and $\operatorname{Im} k=h^2 a u_0/A+O(h^3)$. This establishes the counts and also gives a compact-contour version if analyticity and boundedness hold only in a bounded neighborhood of corotation. An exact example is $B_\pm(k)=\pm(k-1+i)/(k+1+i)$ with $B_\pm(0)=\pm i$, $a=-1$. The two barriers have identical real-axis gain. $B_-$ refutes the universal threshold-instability claim for this class. The theorem leaves the Kerr-specific global pole/branch control open. Earlier calculations already identified the role of reflection phase in compact-object modes. [Maggio, Pani and Ferrari, Eq. 14 and Sec. IV](https://www.alphaxiv.org/abs/1703.03696).

**Certified local Kerr count for sufficiently small gaps in the adopted port.** Write $b=r_+-r_-$ and $\lambda$ for the radial separation constant at corotation. The second outgoing horizon Frobenius coefficient has denominator $8ir_+bk$ and numerator tending to $-D$, where for $m=2$

$$
D=\lambda(\lambda+2)-12a_{\rm spin}^2+i(8a_{\rm spin}\lambda+12\omega_H),
\qquad \omega_H=2\Omega_H .
$$

For example, the first and second coefficients of the radial potential polynomial at corotation are $b(-\lambda-4i\omega_H r_+)$ and $4\omega_H^2r_+^2-\lambda-6i\omega_H b$. Substitution into the second recurrence gives $D$. The outgoing Frobenius pole is proportional to the ingoing solution. The signed flux prefactor cancels the pole and gives $\arg B(0)=\arg(-iD)$ with a positive normalization. Locally the angular eigenvalue is simple, and the real corotation ingoing-horizon/outgoing-infinity Wronskian is nonzero by flux conservation. Such a homogeneous mode has zero horizon energy flux and strictly positive outgoing infinity flux unless its outgoing amplitude vanishes. The signed absorption then has strictly positive slope at corotation, from its explicit factor $k$ times a finite positive transmission coefficient. Thus $B$ is regular locally and $\operatorname{Re}B'/B<0$ at $k=0$.

The angular signs need no numerical eigenvalue enclosure. Put $c=a_{\rm spin}\omega_H=1-\sqrt{1-a_{\rm spin}^2}$, and use the spin-weighted spherical diagonal plus $V=-4c\cos\theta-c^2\cos^2\theta$. The $Y_{22}$ moments are $2/3$ and $11/21$, so the Rayleigh upper bound on $\lambda$ is $4-20c/3+10c^2/21$. The complementary spherical threshold is 10 and $\|V\|\le v=4c+c^2$. For spin 0.69 and $0.276<c<0.277$, subtracting 0.30 from the Rayleigh value gives a lower bound by the block Schur inequality $0.30(6-v)>v^2$. This yields $1.85<\lambda<4$. For spin 0.79 and $0.386<c<0.388$, the norm lower bound $4-8c$ and the Rayleigh upper bound yield $0.89<\lambda<1.51$. The resulting real part of $D$ is positive for GW150914 and negative for GW190519, with $\operatorname{Im}D>0$ in both. The phase theorem therefore certifies zero and one, respectively, in a fixed sufficiently small corotation neighborhood as $h\to0^+$, for each finite $\tau$ here. This proof does not enclose a positive numerical cutoff for the asymptotic regime, and does not bound poles outside that neighborhood.

**Numerical Kerr winding.** Use the inherited sign-spliced port and its local continuation for the two median spins. The loop contour is the boundary of $[-1.8h,1.8h]+i[0,\min(h/2,0.012)]$, with the lower boundary understood as an UHP limit. Winding of $1-L$ is evaluated by signed crossings of $L\in(1,\infty)$ on the lower edge. The continuations sampled on the top and sides have $|L|\le0.545$ across the grid. To resolve the logarithmic endpoints, use $k/h=\tanh t$ inside and $k/h=\coth t$ outside, including large $|t|$ at which the real coordinate rounds to the cut endpoint. In the interior the gain sign uses the exact unit-wall modulus and the independently tabulated signed greybody factor. For the outside branch the wall log gain is $-\log(1+\pi^2/t^2)/2$. The right outside branch has no superradiant gain. Cubic and shape-preserving phase and signed-flux interpolation agree on all 128 integers when doubling the crossing mesh. For $h<10^{-7}$ the upper contour uses a local linear corotation extrapolation, since the continued radial basis is ill-conditioned at coalescence. The smallest retained threshold is $10^{-14}$, the last grid value above the chosen 128-ULP threshold spacing at corotation. The method can infer crossing signs below the direct complex-root resolution without certifying these poles. The count is a numerical winding, giving zeros minus poles under the argument principle. Interpreting it as a count of growing modes in the box assumes no poles of the continued exterior coefficient inside it.

| Event | $\epsilon$ | Winding $h=0.2$ | $h=0.05$ | $h=0.002$ | $h=10^{-6}$ | $h=10^{-14}$ |
|---|---:|---:|---:|---:|---:|---:|
| GW150914 | $10^{-10}$ | 4 | 1 | 0 | 0 | 0 |
| GW150914 | $10^{-20}$ | 7 | 2 | 0 | 0 | 0 |
| GW150914 | $10^{-40}$ | 14 | 4 | 0 | 0 | 0 |
| GW150914 | $10^{-80}$ | 28 | 7 | 0 | 0 | 0 |
| GW190519 | $10^{-10}$ | 5 | 2 | 1 | 1 | 1 |
| GW190519 | $10^{-20}$ | 9 | 3 | 1 | 1 | 1 |
| GW190519 | $10^{-40}$ | 16 | 5 | 1 | 1 | 1 |
| GW190519 | $10^{-80}$ | 32 | 9 | 1 | 1 | 1 |

At $h=0.05,\epsilon=10^{-80}$ two directly refined poles have $M\omega=0.35910694+1.26133\times10^{-6}i$ and $0.44581838+5.12571\times10^{-6}i$. The analytic phase formula evaluates to $-0.198521$ and $+0.161161$ rad and agrees with the phase interpolant within $4\times10^{-11}$ rad. The numerical small-gap coefficients are $\operatorname{Im}k/h^2\to-0.009923$ and $+0.034797$ in this convention. There are **zero interval-enclosed Kerr windings at individual grid thresholds**. [Numerical data](winding_results.json).

![Numerical winding in the effective 2,2 cavity, epsilon equal to 1e-80](winding.png)

## 4. Track 17F handoff

The JSON keeps each immutable parent ID, event, family, channel normalization as known, $\epsilon$, and inherited gain margin $1-\max|L|$ evaluated on the parent sampling. Exact dilatation selects the 32 conditional Ohmic rows and the eight null controls on shape alone, plus eight shape-compatible gain-flagged exclusions. It excludes all Drude, thermal and gap shapes as exact realizations. The wider 64 A/B set remains available for conditional injections outside exact dilation. The classical horizon match selects only the eight already existing controls. FDT with the cost mask selects no row. The added entropy-box and area-filter choices have no exact catalog matches and do not select a new derived echo. The thermal 16 stay separate, and all 24 gain-flagged rows stay excluded.

The handoff inherits the binding data-analysis procedure. All anchors get identical gate geometry and whitening or line notching precedes gating. Delays are measured from the fitted detector IMR peak. The previous GW150914 result is withdrawn, and GW190519 remains inconclusive. The 32 s trials floors are 0.05 and 0.11 respectively. The handoff is for conditional injection work and does not upgrade these observational statements.

## 5. Regulator discipline and Lean scope

Paper II's budget projector selects a finite occupation-cost sector for its regulator or bootstrap truncation, with cost given by the spectrum of $\widehat Q_N$. It gives an admissible state mask and a useful domain on which to ask whether $K$ preserves a sector and which finite operators act there. It supplies no map from cost or finite dimension to Kerr-frequency differences, force matrix elements, bath normalization, wall location or the physical matching surface. The toy embedding uses only the mask. The causal-diamond projector and this effective boundary impedance are distinct from Paper I's nonlinear regulator.

Pure Init Lean 4.36.0 checks lattice bookkeeping, the rational first-bin Drude weights, nonnegative terms for the rational positive-window kernel, cross-multiplied Cayley passivity, signed line identities using a symbolic Boltzmann factor, rational normalization witnesses, the integer bookkeeping from supplied root signs, and the rational inequalities for the Kerr corotation signs. The angular enclosure derivation, analytic existence argument, transcendental Boltzmann weights, window error and Kerr windings are outside Lean. Four independent edits to the live Lean source are rejected.

## Reproduction and gate impact

Use the caps in the frozen brief and run `python3 reproduce.py`, `python3 make_figure.py` and `python3 lean_check.py` from this folder, then run `pytest -p no:cacheprovider -W error -v`. The pinned inputs and source attribution are in [provenance.md](provenance.md). The figure was inspected at 300 dpi and the PDF uses embedded ArialMT.

Gate 4 advances through the real-axis obstruction, the conditional finite-resolution construction, and a phase criterion for small-gap roots. Its projected gravitational dynamics and unique reflective boundary remain open. Gate 5 receives a reclassified injection bank and a classical null test. A derived nonzero waveform and a calibrated preregistered falsifier remain open. All numerical work used local CPU, with zero remote spend.

## Honest Open Limits

- The budget and boost sector leave the Kerr generator, force and wall position uncalibrated. The finite construction gives an admissible toy sector and an exponentially windowed impedance.
- The Kerr counts use two point-estimate spins, the inherited effective reflection phase and a finite upper contour. Rigorous enclosure of that contour, exclusion of exterior poles, a complete UHP count and a finite-radius canonical master-field port remain open. The rational counterexample and the conditional theorem quantify the role of phase without settling the exact Kerr problem.
- Higher-channel results are numerical gain checks only. Joint remnant posteriors, channel mixing, full echo waveform calibration and detector-level efficacy remain open.
