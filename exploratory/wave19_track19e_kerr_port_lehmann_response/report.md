# Wave 19E · A rotating-frame Lehmann response at a Kerr port

**OPEN · Recommendation HOLD.** The constraint-reduced bulk cubic fixes a source-force formula and its scaling. The published action leaves the boundary embedding of the Kerr field, the finite corotating Hamiltonian and the finite impedance normalization open. Under the frozen unit-overlap cubic diagnostic, the finite Gibbs measures are passive and every geometry-scaled wall fails the uniform gain screen. The unrenormalized fixed-coupling pair–triple lift also lacks a lower-bounded generator in the infinite-cutoff limit. These are two separate obstructions for the diagnostic. The fixed-coupling bare lift meets RETIRE-SUPPORTED on its own cutoff trajectory.

## Verdicts

| Task | Verdict | Evidence |
|---|---|---|
| 0. Pre-look freeze | VERIFIED_PASS | Separate commit `2baf373254d51c4958e98fa063d7e77756984d1b`. The preferred XPHM-SpinTaylor posterior supplies 13,969 samples. |
| 1. Canonical force and cubic | VERIFIED_PASS for the bulk formula and benchmark. OPEN for the boundary match. | Unit bulk residue and cubic insertion below. The two angular implementations give 2,497 states and `0.1604771169401506` at the published budget. |
| 2. Retained response | VERIFIED_PASS for the finite diagnostic. OPEN for physical Gibbs matching and a continuum. | Full displacement derivative of the conditional lift. An independent operator-space Kubo solve agrees with the Lehmann expression to $4.45\times10^{-16}$ for $\chi/g^2$. |
| 3. Regulator dependence | MAJOR for the fixed-coupling generator. OPEN for the physical limit. | Bright excluded edge falls from 6.3768104 to 2.1409257. Static stiffness subtraction controls the fixed-rank bare vacuum-pair ultraviolet tail. The interacting generator remains unstable in the fixed-coupling, radial-cutoff-removal limit. |
| 4. Passivity and gain | VERIFIED_PASS for conditional passivity. MAJOR for the diagnostic gain failure. OPEN for the physical port. | Positive-real paired spectral formula and refined real-frequency gain witnesses. |
| 5. Branch decision | OPEN · HOLD | The physical normalization and limit needed by either decision clause remain open. The GW250114 absolute strain band is therefore ineligible for a freeze. |

| Severity | Count | Finding IDs |
|---|---:|---|
| CRITICAL | 0 | |
| MAJOR | 2 | M1, M2 |
| MINOR | 1 | m1 |
| VERIFIED_PASS | 5 | V1–V5 |
| OPEN | 4 | O1–O4 |

## T0. Target and frozen conventions

**VERIFIED_PASS V1.** The [freeze](prereg_19e.json) commits the GW250114_082203 response test to the preferred XPHM-SpinTaylor release. Source-frame remnant mass is $62.86655\,M_\odot$ with marginal 90% interval $[61.80426,63.91568]\,M_\odot$. Detector-frame mass is $68.31215\,M_\odot$ with interval $[67.31812,69.14067]\,M_\odot$. The spin is 0.6787392 with interval [0.6663976, 0.6896643]. The GW250114 calculation uses the median and the four source-mass/spin rectangle corners, which are sensitivity points. GW150914 and GW190519_153544 use the inherited median parameters. The primary channel is $(2,2)$ and the secondary channels are $(2,1)$ and $(3,3)$. [GWOSC event and preferred analysis](https://gwosc.org/eventapi/html/GWTC-5.0/GW250114_082203/v2/), [frozen sample digest and byte ranges](posterior_summary.json).

The untrusted HDF5 was opened with isolated Python. Only the released parameter-estimation dataset was read. Authenticated HTTPS ranges avoided copying the full 1.74 GB file, including unrelated groups. The canonical little-endian array ordered as source mass, detector mass and spin has a separate SHA-256. The reported SNR of 76.6 is GstLAL, and the GWOSC headline 78.6 is MBTA. The preregistration preserves the [frozen 19F preflight](../wave19-track19f-dr3-bao-and-derived-falsifiers-2026-12-03/echo_preregistration.json) and its [X19F corrections](../wave19-audit-x19f-dr3-bao-and-derived-falsifiers-2026-12-03/echo_audit.json).

The port is the $s=-2$ Teukolsky near-horizon field in the X16E/X17E signed unit-flux convention. Use $e^{-i\omega t+im\phi}$ and $k=\omega-m\Omega_H$. In units $M=1$, $r_\pm=1\pm\sqrt{1-a^2}$, $\Omega_H=a/(2r_+)$, $R_A=\sqrt{2r_+}$ and $\kappa_H=(r_+-r_-)/(4r_+)$. An equatorial wall at proper distance $\rho=\ell_P$ has $r_w-r_+=(r_+-r_-)(\ell_P/M)^2/(4r_+^2)$ to leading order from Kerr $g_{rr}=r^2/\Delta$ at the equator. This sets a constant Boyer–Lindquist radius. Proper distance on that surface varies with latitude. The code evaluates the logarithm of the offset directly. The signed loop is $L=R_{\rm bh,c}(1-Z)/(1+Z)\,e^{-2ikr_*(r_w)}$. Its real-frequency modulus is independent of the explicit propagation phase. The boundary embedding still enters $Z$.

**MINOR m1.** The full trace and radial costs of the benchmark depend on the verification caps $j\le6$, $k\le19$. The manuscript quotes the state count and the interaction but omits these caps from its benchmark description.

## T1. Constraint reduction and the canonical source force

**Certified within the weak-field patch.** Let $q=(\hat h_+,\hat h_\times)$ be the radiative variables in Paper II's $\gamma=\exp(\kappa H(q)/\sqrt{2})$. The Einstein-Hilbert prefactor and this field normalization give $M_{\rm red}=-P^2 I_2$ after eliminating the linear constraints, with unit wave-operator residue for $k_v\ne0$. Write $E(P)=(I,-K_c^{-1}M_{cq})^t$. To cubic order the eliminated constraints are $c=C_1q+O(\kappa q^2)$. The quadratic cross term vanishes after the Schur shift. Consequently the $O(\kappa q^2)$ correction to $c$ enters the reduced action at quartic order, and the reduced cubic kernel is $V^{(3)}[Eq,Eq,Eq]$. Paper II, pinned base, Proposition 1 and Eqs. (L0), (dL0), (bs_expand) and (schur_prop).

For an external flux-normalized Kerr port amplitude $u_{\ell m}$, a linearized extension $f_{\ell m}$ to the reduced shear gives $q=q_P+u_{\ell m}f_{\ell m}$ for one real quadrature. Differentiating the cubic gives the bulk insertion

$$
F_{\ell m}^{\rm bulk}
= \frac{\kappa}{2}\, P_{N,B}\, \widehat{V^{(3)}[Ef_{\ell m},E\hat q,E\hat q]}\, P_{N,B}.
$$

The sign of a Hamiltonian source can be absorbed into the definition of $u$ and drops out of the diagonal force measure. For a derivative source, the displayed insertion is the action derivative before boundary integrations by parts. Those integrations give surface terms that must enter a true boundary-force definition. The port impedance is the source-to-force boundary functional derivative divided by the boundary velocity, including any contact term. The plan uses a real quadrature and its paired opposite-frequency response.

Extracting an overall $R^{-1}$ in a single-scale, dimensionless Hamiltonian yields $g=c_g\kappa/R$. Here $c_g$ is the dimensionless projected cubic matrix element divided by the specified benchmark matrix element. It contains normalized mode overlaps, the radial integral of the two-derivative cubic, the angular and magnetic projection, and the chosen extension of the external unit-flux port. With $R=R_A$ in physical units and $\kappa^2=32\pi G_R$, one gets $\kappa/R=4\sqrt2\pi/\sqrt{s}$. The local kinetic normalization and contraction fix this scaling.

**OPEN O1.** The weak-field flat-patch residue fixes an interior field normalization. The Kerr radial and spheroidal boundary profile, the relation between the exterior flux current and the interior symplectic current, and the reduced boundary action require separate derivations. In particular, the focusing/lapse-like $F$ variable whose spin-weight-zero mode enters the benchmark is in the eliminated constraint set of the reduced continuum calculation. Its treatment as a freely occupied scalar oscillator in the finite diagnostic is an additional assumption. The benchmark leaves $c_g$, the finite port overlap $\Lambda$, and the bare impedance undetermined. Varying the strength of the boundary insertion leaves the bulk unit residue and the source-free benchmark invariant. The allowed passive ambiguity includes positive multiplication of the paired response and addition of a real nonnegative parallel contact impedance. These correspond to different boundary data.

**VERIFIED_PASS V2. Numerical.** Independent SymPy Wigner and exact-Racah angular symbols, followed by an exact-rational-energy pole sum, reproduce the benchmark dimension 2,497 and $\|\Sigma_P(3)\|=0.16047711694$, $0.13210156751$, and $0.02525885844$ at $B=6,14,24$. The $B=6$ probe-to-pair edge is 6.5, with resolvent distance 3.5 from its probe cost. This checks the published toy calibration at $g=0.08$ separately from the boundary force. [Calibration](calibration.json).

## T2. Retained KMS response

The finite diagnostic sets $D_g=D+gV$, with $D$ the published free cost convention. In the retained model $V=A+A^\dagger$, $A=\sum_{ab}v_{ab}a_{F,a}^\dagger a_{Z,b}^\dagger a_{Z,p}$. Its bosonic lift keeps one shear and up to two scalar spectators. Its scalar-only layer keeps up to three scalars and is included in the finite Gibbs trace. The derivative from shifting the oscillator coordinate $q_p=(a_p+a_p^\dagger)/\sqrt{2e_p}$ by one real source quadrature is

$$
F/g=\sqrt{e_p/2}\,P_{N,B}
\left[\sum_{ab}v_{ab}\big(a_{F,a}^\dagger a_{Z,b}^\dagger
+\delta_{bp}\,a_{F,a}^\dagger a_{Z,p}\big)+{\rm h.c.}\right]P_{N,B}.
$$

This second term follows from displacing the creation leg. The matrix uses the bosonic factor $\sqrt{1+n_a}$ and includes disconnected states in the partition function. The source is taken in the $p=(\ell,1)$ cost mode. Extending the reduced Wigner coefficient from probe $j=2$ to $j=\ell$, using the absolute reduced vertex without magnetic degeneracies, using the same bath for the two $\ell=2$ values of $m$, and retaining the benchmark's oscillator scalar are explicit diagnostic assumptions. Higher layers introduce new occupation factors, upward and downward transitions, dressed levels and additional thermal populations. They can also change the stability of the generator.

Take $D_g$ to be already corotating. For each time map $\nu=\lambda k$, the model's Kerr-time generator and temperature in mass units are $K=P D_g P/\lambda$ and $T_H=\kappa_H/(2\pi)$. Its Gibbs exponent in cost units is $\beta_c D_g$ with $\beta_c=1/(\lambda T_H)$. The four separate maps are $r_+$, $R_A$, $1/\kappa_H$ and $(R_A/\ell_P)/\kappa_H$. The last map further assumes the corotating lapse $\kappa_H\rho$ at leading order and local cost time $R_A$. It produces a much hotter finite Gibbs trace in cost units. Neither scale nor local-time choice is measured by the remnant posterior.

For ordered energy pairs $E_n<E_m$ of $P D_gP$, set $\Delta=E_m-E_n$ and $w=(p_n-p_m)|F_{nm}|^2$. The retarded susceptibility and the once-subtracted impedance are

$$
\chi(z)=\sum_{\Delta>0}w\left(\frac{1}{z-\Delta}-\frac{1}{z+\Delta}\right),
\qquad
Z(z)=i\Lambda\frac{\chi(z)-\chi(0)}{z}
=i\Lambda\sum_{\Delta>0}\frac{w}{\Delta}
\left(\frac{1}{z-\Delta}+\frac{1}{z+\Delta}\right).
$$

Here $z$ is complex cost frequency. Static subtraction is a local real stiffness counterterm in $\chi$. The diagnostic has $\Lambda=1$ and zero bare contact impedance. Pairing gives the reality condition and makes the bilateral impedance measure positive. Its real part is $\gamma_{\ell m}$ in the frozen, frequency-dependent diagnostic. The imaginary part determines the reactive phase.

**VERIFIED_PASS V3. Numerical and analytic.** The operator-space solution of $(z+\operatorname{ad}_{D_g})X=[\rho,F]$, using a matrix exponential for $\rho$ and a Sylvester solve for $X$, reproduces the spectral $\operatorname{Tr}(F X)$ to $4.45\times10^{-16}$ in the 191-state $N=32,B=10,\ell=2,g=0.08$ check. The archive contains the resolved individual positive-frequency Lehmann transitions of each finite model with $g^2$ factored out. Equal gaps appear as separate transition contributions. The finite stress model uses an exact numerical diagonalization. The three geometry-scaled coupling slots use the unequal-bare-gap leading coefficient, with unresolved/coalescing weight and an exact finite-$g$ all-line upper bound recorded separately. The numerical catalogue resolves gaps above $10^{-12}$ cost units and force matrix elements above $10^{-13}$ in $F/g$. In a block whose gaps coalesce as $g\to0$, static subtraction and the weak-coupling limit can fail to commute. The all-line bound covers that block. [Atoms](atoms.json.gz), [independent Kubo check](independent_response.json).

**Certified in the retained diagnostic.** At $B=6$ in the primary channel, the retained dynamics are diagonal and the second term of the source derivative connects $Z_p$ at cost 3 to $F(2,2)$ at cost 3.5. The nonzero $2,2,2$ vertex gives a resolved line at $\Delta=0.5$ with weight $\tfrac32 g^2 v_{(2,2),p}^2(e^{-3\beta_c}-e^{-3.5\beta_c})/\mathcal{Z}$. In the $r_+$ time slot the signed $(2,2)$ cost band extends from $-a$ to 0, so the mirrored line lies inside the gain band throughout the frozen GW250114 spin interval. This line exists even when the excluded probe-pair block is gapped. Its use of a scalar bath oscillator is precisely one of the assumptions that needs a physical check.

For finite resolution convolve the even measure with a normalized triangular kernel of half-width $h$ in cost units. This replaces the point masses by triangles in $\operatorname{Re}Z$ and uses their Hilbert transform in $\operatorname{Im}Z$. The real part has exact compact support about each atom. At a fixed finite truncation, $h\to0$ returns atoms. A continuum claim would require weak limits at fixed $h$, uniform control of the subtracted Cauchy transform, and only then a small-$h$ boundary limit. Widths 0.20, 0.10 and 0.05 measure diagnostic resolution, with no inferred physical linewidth.

**OPEN O2.** The choice $P D_gP/\lambda$ is a self-adjoint finite thermal model. A derivation of the physical retained Kerr generator, including its magnetic labels and constraint and corner sectors, remains open.

## T3. Cutoff and response

**Certified for the finite prescription.** Since the retained generator is the literal compression $P D_gP$, the retained response at fixed $N,B$ is identical at all three $B_{\rm ext}$ values when the retained basis is complete. The cutoffs 26, 40 and 60 at $B=12$ test that identity. $B_{\rm ext}$ still changes the excluded spectrum. The Feshbach function depends on spectral energy. The Gibbs exponent requires a single self-adjoint operator. A dynamical treatment that integrates out $Q$ in the thermal state needs a separate matching prescription.

**MAJOR M1. Fixed-rank instability of the bare lift.** Fix a pair $F_iZ_p$ of energy $e>B$ and take the principal star formed with its triples with created radial indices in $[K,2K]$ in one nonzero $j=2,2$ angular channel. The radial factors stay bounded below. For a fixed test energy $z<e$, the triple diagonal denominators are $O(K)$ and there are at least $K^2$ distinct triples. Their Schur shift is negative with magnitude bounded below by $C g^2 K$ for some $C>0$. The variational principle then gives $\inf\mathrm{spec}(Q D_g Q)\to-\infty$ at fixed nonzero $g$ as the radial cutoff is removed. The same star is eventually inside $P$ if $B$ is removed at fixed $g$, so the unrenormalized generator cannot define a lower-bounded infinite-volume Hamiltonian and its trace Gibbs state by this cutoff trajectory. The static source stiffness subtraction cannot affect this zero-source instability. The proof uses the displayed $2,2$ lift with nonzero angular coupling, a property checked directly from the two exact Racah radical squares.

**Numerical.** With $N=32,B=6,g=0.08$, the probe-visible edge falls from 6.3768104 at cutoff 26 to 4.3596159 at 80, 2.7397263 at 104 and 2.1409257 at 112. The residue remains between $5.17\times10^{-4}$ and $5.27\times10^{-4}$ across these rows. The condensed Schur edge agrees with direct diagonalization at cutoff 14 within $8.9\times10^{-16}$ cost units. These are excluded-block pole energies, with a different meaning from retained transition frequencies. [Edge and ultraviolet calculations](edge_and_uv.json).

For the fixed-rank vacuum diagonal pair control, the large radial shell $n=k_1+k_2$ contains $O(n)$ pairs per angular channel, with bounded weight per pair. A nonzero channel away from the shell ends gives a matching lower bound so $|\chi(0)|=\Theta(B_{\rm ext})$, while the subtracted reactive summand is $O(|z|w/n^3)$. On each separated compact frequency set the remaining tail is $O(B_{\rm ext}^{-1})$ at fixed rank. For example at $\nu=-1$ the same finite scan increases the raw magnitude from 0.44680 to 14.20029 and the subtracted reactive magnitude from 0.0014595 to 0.0047086. The remaining finite-cutoff trend is sizable. This proof addresses the source counterterm for the vacuum pair tail. It gives no interacting or growing-rank uniform estimate. [Figure](cutoff_response.pdf).

**OPEN O3.** The small diagnostic $B$ sweep takes $Q_*=B/s$ event by event. At fixed physical non-tiny $Q_*$ the event entropy makes $B$ roughly of order $10^{81}$ for $Q_*\sim1$. The fixed-$g$ lower-edge argument is nonuniform as $g=c_g4\sqrt2\pi/\sqrt{s}\to0$ and requires a separate argument when rank and cutoff grow with $s$. At fixed rank each active pair row has $O(B_{\rm ext}^2)$ bounded entries and every triple column has at most two entries. Thus $\|QVQ\|=O(B_{\rm ext})$. Along a sequence with bounded $B_{\rm ext}/B$ and $g\to0$, this perturbation is $o(B)$ for the excluded edge. The estimate leaves retained low-energy gaps and growing-rank multiplicities open. For example, the bare pair source has a linear fixed-rank tail, and $g^2 B=32\pi^2 c_g^2Q_*$ exactly on the frozen geometry scaling. Thus a bare low-frequency virtual correction proportional to $g^2 B$ can remain finite there despite $g\to0$. Therefore the proof gives a generator obstruction for the declared stress lift and no physical regulator-removal verdict. The table retains these distinctions.

## T4. Passivity and gain screen

**VERIFIED_PASS V4. Certified under the conditional map.** For a real measure with positive masses $w/\Delta$, $\operatorname{Re}[i/(z-t)]=\operatorname{Im}z/|z-t|^2\ge0$ in the upper half-plane. Broadening by an even nonnegative kernel preserves the claim. It follows that $|R_w|\le1$. Passivity at the corotating port is compatible with exterior superradiant gain. For $0\le D=\operatorname{Re}Z<1$, $|(1-Z)/(1+Z)|\ge(1-D)/(1+D)$, with the minimum reached at zero reactance. The bound $p_n-p_m\le\beta_c\Delta$ bounds $D$ at any frequency by $\pi\beta_c g^2\|F/g\|_F^2/h$ for the broadened exact finite-$g$ model. This uses the full force matrix and covers line coalescences excluded from the displayed leading response.

**MAJOR M2. Numerical exterior and conditional gain.** For each spin and mode, the exterior scattering solver evaluates five interior real frequencies and reruns the strongest witness with tighter tolerances and different far radius and series order. The guard uses both runs and both horizon flux residuals. A single guarded witness above unity fails the uniform screen. The empirical guard applies to the sampled real frequencies. Continuum error bounds and the complex cavity spectrum remain open. In Teukolsky's signed scattering formula the horizon transmission flux has the sign of $k$, so a transmitted wave at $k<0$ gives superradiance. The comparison with unity here uses the computed magnitude. [Kerr exterior and gain witnesses](kerr_and_gain.json), [per-mode and per-clock response table](response.csv).

The table has 8,064 rows. All 6,048 geometry-scaled rows fail at a guarded witness using the exact finite-coupling absorption bound. It gives a maximum all-line absorption bound of 4.729e-73. The smallest guarded witness remains above unity by 1.998e-06. At the separate stress coupling, 2,016 of 2,016 rows have a guarded failing witness.

| Remnant median | Kerr barrier gain (2,2) | (2,1) | (3,3) |
|---|---:|---:|---:|
| GW250114_082203 | 1.000967520 | 1.000002266 | 1.000014102 |
| GW150914 | 1.001142998 | 1.000002536 | 1.000017593 |
| GW190519_153544 | 1.004991142 | 1.000006327 | 1.000125095 |

The following response slice uses the GW250114 primary median, $N=32$, $B=12$, $B_{\rm ext}=26$, $c_g=1$ and $h=0.10$. The full table has the three couplings, the stress coupling, all four maps, all three channels, the posterior rectangle, both response parts, and the passivity and gain status.

| Clock slot | Resolved transitions in band | Peak Re Z | Sampled peak absolute Im Z |
|---|---:|---:|---:|
| r_plus | 35 | 3.258e-100 | 3.118e-80 |
| R_A | 35 | 1.112e-98 | 3.352e-80 |
| 1/kappa_H | 111 | 3.999e-86 | 8.815e-80 |
| (R_A/l_P)/kappa_H | 355 | 2.178e-118 | 1.045e-118 |

At $g=0.08$, the GW250114 median modular slot shows the diagnostic budget and window dependence below. The reactive column is a sampled peak. Increasing the retained budget from 6 to 8 admits vacuum-to-pair transitions that contribute reactive weight off resonance. At $B=12$ the dissipative peak doubles when the width halves, as expected for a resolved narrow line. Varying the extended cutoff at fixed retained rank and budget leaves every retained response entry identical.

| Rank | B | Half-width | Peak Re Z | Sampled peak absolute Im Z |
|---:|---:|---:|---:|---:|
| 16 | 8 | 0.10 | 2.919436e-10 | 1.686705e-04 |
| 32 | 8 | 0.10 | 2.945823e-10 | 1.701950e-04 |
| 64 | 8 | 0.10 | 2.952395e-10 | 1.705747e-04 |
| 32 | 6 | 0.10 | 2.913446e-10 | 1.698504e-10 |
| 32 | 10 | 0.10 | 2.998878e-10 | 3.658979e-04 |
| 32 | 12 | 0.20 | 1.559333e-10 | 7.132059e-04 |
| 32 | 12 | 0.10 | 3.118666e-10 | 7.126931e-04 |
| 32 | 12 | 0.05 | 6.237333e-10 | 7.125660e-04 |

**OPEN O4.** The unit-overlap diagnostic phase and response magnitude are conditional. Establishing even the sign of the physical correction to the classical ingoing impedance requires a boundary matching calculation. For comparison, a bare contact $Z=1$ yields exactly zero reflection and zero gain.

## T5. Gate disposition and handoff

**VERIFIED_PASS V5.** The preregistration fixes a 370-independent-window floor, single-event bank-family threshold 0.0027 and criteria for calibrated power before any future strain exclusion. The inherited $\alpha_{50}=1.156677$ and 1.186161 are GW150914 injection recovery thresholds in 17F's relative template amplitude convention. The GW190519 primary stayed below 50% recovery through $\alpha=10$. GW250114 requires its own power curve. The 64 conditional injections, 16 separate thermal rows, 8 null controls and 24 gain-flagged exclusions remain the audited categories. The 19F preflight still governs any later phenomenological test. The observational input consisted of remnant posterior data.

**Gate 4.** The passive paired Lehmann construction and the distinction between an ultraviolet source subtraction and generator renormalization sharpen the regulator test. A physical normalized wall and control of the interacting regulator limit are still required. **Gate 5.** No derived falsifier or strain band qualifies. **Gate 1** lies outside the scope of this result.

**Wave 20 action.** Match one nonzero $(2,2)$ boundary-to-two-retained-mode cubic matrix element at the frozen proper-distance surface. Use the boundary term of the Kerr constraint-reduced action and the Teukolsky symplectic flux to fix the canonical incoming field, contact term and cost-time generator of that matrix element. This finite calculation would supply a normalization target for the other channels and expose any missing UV postulate at the earliest step. Another larger diagonalization with a free overlap cannot decide the branch.

Use [wave20_handoff.json](wave20_handoff.json), [response.csv](response.csv), [atoms.json.gz](atoms.json.gz), [edge_and_uv.json](edge_and_uv.json), and [the preregistration](prereg_19e.json) for the audit. The [decision ledger](decisions.tsv) records the methodological choices. [Provenance and replay](provenance.md) give the commands and upstream pins.

## Honest Open Limits

- The bulk force formula requires a Kerr surface source embedding. The source response and coherent excitation needed for strain are still underdetermined.
- The oscillator lift retains the illustrative constrained scalar as a bath oscillator and leaves all magnetic transition strengths unresolved. Its matrix elements and level counts belong to that diagnostic.
- The gain failures use a finite Gibbs model and the frozen normalization. The cutoff instability concerns the bare fixed-coupling lift. A renormalized or differently scaled physical generator can behave differently.
- No uniform coupled $N,B,B_{\rm ext}$ limit, linewidth or continuum density was established. Finite-width peaks can depend on line placement, width and the retained budget.
- The posterior sensitivity rectangle uses separate marginal intervals. An eventual strain prediction would also require the joint detector-frame posterior and a detector-specific source norm.
- Paper II uses its own occupation-budget projector in this analysis. No statement about Paper I's nonlinear regulator or gravitational consistency follows.
