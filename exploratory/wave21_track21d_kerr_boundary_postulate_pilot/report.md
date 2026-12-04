# Wave 21D Kerr boundary-postulate pilot

**POSTULATED-extension · STOP. Recommend KILL within the tested pilot and for a derived Kerr echo prediction from Paper II's present postulates.** The added-wall routes remain candidates for reopening if their Kerr boundary physics can be established. This is a recommendation for the orchestrator and user to decide.

| Task | POSTULATED-extension verdict | Evidence |
|---|---|---|
| 0 | FROZEN | `ef0db239a3c4f70b442590cbb686d7515d62755a` froze six postulates, the screen and conditional template logic before any 21D result. |
| 1 | SCREENED | 68 reduced wall members, 120 distinct Kerr gain comparisons and 168 at seven remnant draws. Each contact was checked against 8,064 19E rows and 9,072 archived 20E aggregates. |
| 2 | NOT TRIGGERED | Zero PARAMETER-FIXED-PASS candidates. The familywise and detectability rules are frozen, and the conditional template and search-cost estimate were not triggered. |
| 3 | STOP | Two FAIL, four UNDETERMINED, zero FAMILY-PASS and zero PARAMETER-FIXED-PASS. No derived Gate 5 credit. |

Severity tally (POSTULATED-extension) is **CRITICAL 0, MAJOR 0, MINOR 0, VERIFIED_PASS 5, OPEN 4**. The five VERIFIED_PASS findings record checks of logic, arithmetic and scope.

## POSTULATED-extension candidate results

The signed margin is $G|R|-1$. The sampled column uses the worst numerical value for each member and gives the range across members. Signs are separately tested with exact arithmetic relative to the numerical $G\pm5\times10^{-10}$ guard. The peak column counts members for which the analytic wall-envelope upper bound, multiplied by the estimated peak plus guard, clears all 21 draw/mode pairs. Bath-free contacts in this table use $\Lambda=0$. Positive $\Lambda$ diagnostics are in the serialized screens.

| Candidate | Outcome | Members clearing 168 samples | Members with a sampled failure | Members clearing all 21 peak envelopes | Worst sampled margin across each member, range |
|---|---|---:|---:|---:|---:|
| P-M membrane | FAIL (zero echo control) | 1/1 | 0/1 | 1/1 | −1 exactly |
| P-D Dirichlet | FAIL (gain) | 0/1 | 1/1 | 0/1 | +0.00531884 |
| P-B regularized Boltzmann | UNDETERMINED | 3/3 | 0/3 | 0/3 | −2.80784e−6 for each |
| P-AQ finite absorption lines | UNDETERMINED | 22/50 | 28/50 | 12/50 | −0.134388 to +0.00531884 |
| P-II mixed corner load | UNDETERMINED | 9/12 | 3/12 | 6/12 | −0.177466 to +0.00340720 |
| P-FN fixed curvature datum | UNDETERMINED | 1/1 | 0/1 | 1/1 | −0.497341 |

**VERIFIED_PASS V1 (POSTULATED-extension).** The first commit on the approved base contains the two frozen files. No quarantined ref is an ancestor of the base or pinned input copies. The input manifest records each Git blob and SHA-256. This track used only theoretical results and the saved high-SNR remnant quantiles. The three GW250114 spin quantiles are 0.6663975724242576, 0.6787392437573332 and 0.6896642708483579, from X19E's XPHM-SpinTaylor audit. Each pair of source-mass corners at the same spin gets its own surrogate draw, and the dimensionless barrier responds to spin. The masses and quantiles are a diagnostic rectangle as in 19E.

**VERIFIED_PASS V2 (POSTULATED-extension, certified wall algebra).** With $Z=F/v$, $R=(1-Z)/(1+Z)$ and $v=\partial_t U$ in the rotating frame, the unit-normalized power is the difference of incident and returned powers. Consequently $G|R|\le1$ for $G>1$ is the disk
$$
(\operatorname{Re}Z-C)^2+(\operatorname{Im}Z)^2\le C^2-1,
\qquad C=\frac{G^2+1}{G^2-1}.
$$
Its lower real intercept is $D_{\rm need}=(G-1)/(G+1)$. The frozen weakest witness is $9.991054975\times10^{-7}$ and the largest empirical-band threshold is $2.652368271342\times10^{-3}$. The latter corresponds to about 1.055% absorption in flux. The often cited 0.4% result applies to the tested scalar modes of Maggio–Pani–Ferrari (Sec. III and conclusion). The spin-2 band input here comes from the X19E MST calculation and the 20E freeze. [Maggio, Pani and Ferrari](https://www.alphaxiv.org/pdf/1703.03696v3)

**VERIFIED_PASS V3 (POSTULATED-extension, certified reduced passivity and causality).** For P-B, P-AQ, P-II and the constant P-FN diagnostic, the analytic scattering response is contractive in $\operatorname{Re}s>0$, with the appropriate paired real-field convention. Their Cayley impedances have nonnegative real part, which implies corotating passivity. The retarded kernels satisfy Kramers–Kronig after handling constant feedthrough terms or subtracting as needed. P-M is instantaneous matched absorption and P-D is instantaneous lossless reflection in the reduced model. The independent complex transfer and amplitude routes agree within $7.78\times10^{-16}$ on the tested samples. The complex phase used for the reduced clamp and the fixed FN load is a convention of those diagnostic implementations.

The corresponding half-line transport initial-boundary problem has a direct reduced estimate. Propagate the incident characteristic to the wall, apply the causal convolution, and propagate the returned characteristic into the exterior. The $L^2(0,T)$ norm of the returned trace is bounded by that of the incident trace by Plancherel and causality. The integrated boundary term in the transport energy is therefore nonpositive for homogeneous auxiliary data. This argument uses no Brown–York inverse. It applies to the reduced principal propagation and boundary load with positive local characteristic energy. The full Kerr exterior and constraint subsystem need separate estimates.

**VERIFIED_PASS V4 (POSTULATED-extension, numerical surrogate data with certified inequalities).** Pair each archived 19E row to an X19E row by draw, angular mode, clock, regulator, regime, coupling and width. The 6,048 geometric and 2,016 stress rows reproduce their unit-overlap bath-only failures at the selected witnesses. The minimum guarded geometric mirror margin is $1.9977129915\times10^{-6}$. The 20E overlay scan covers 9,072 old aggregates, or 217,728 underlying comparisons. Each of the four $\Lambda$ values has 252 distinct bath groups, with nine old contact labels per group. The pilot replaces the old contact and reports both raw and deduplicated numbers. The inherited all-line absorption bound $A$ also gives $|\operatorname{Im}Z_b|\le 2A/\pi$. For finite Cayley loads the additive change obeys
$$
\left|R(Z+\Lambda Z_b)-R(Z)\right|
\le \frac{2\Lambda|Z_b|}{|1+Z|\,|1+Z+\Lambda Z_b|}\le 4\Lambda A .
$$
The largest geometric $A$ is $4.72928170955\times10^{-73}$ before the relative $10^{-11}$ rounding pad. For each wall member the replay applies the inequality at the witness and to a whole-band wall envelope. Stress rows receive their own wider $A$ bounds. The candidate contact is primary at $\Lambda=0$ except for P-II's frozen family overlay, and the separate additive-bath sensitivity results have no physical overlap calibration. For P-D the ideal clamp is held fixed under finite additions. In the separate X20E bath-only model, 5,985 geometric rows fail at a sampled absorption hole and 63 on phase for every $\Lambda$ under the audited ray assumptions. These last counts are inherited from X20E, with the sampled-hole field distinguished from the broader band-hole field. [Pinned input manifest](inputs/manifest.json)

## POSTULATED-extension boundary actions and remaining gates

### P-M and P-D controls

**VERIFIED_PASS V5 (POSTULATED-extension, control logic).** P-M adopts the membrane action's shear coefficient $1/(16\pi G)$ and a matched regular ingoing load. In the limit of a classical horizon this coefficient corresponds to $Z=1$. Here $R=0$ is imposed at the finite diagnostic surface and the echo condition fails exactly. For P-D, EH plus GHY and joints with fixed induced Kerr cylinder data fixes the homogeneous metric variations and gives zero boundary symplectic flux. In a diagonal single-channel reduction the wall has $|R|=1$, so it fails gain at the sampled superradiant witnesses. The retarded state for each control has no independent boundary forcing. The conservative clamp's $R=-1$ phase is the choice for the reduced port. The bath-only normalized-ray result assumes zero contact in the model, with no separately imposed reactive term. [Parikh and Wilczek, gravitational membrane action](https://www.alphaxiv.org/pdf/gr-qc/9712077v2), [Arslanaliev and Nurmagambetov, Eq. (32)](https://www.alphaxiv.org/pdf/2208.12001v2), [An and Anderson, Theorem 1.1 and §8](https://www.alphaxiv.org/pdf/2505.07128v2)

**OPEN O1 (POSTULATED-extension, numerical geometry and theorem scope).** The inherited finite cylinder's Brown–York eigenvalue ratio ranges from $2.76724\times10^{-81}$ to $1.05512\times10^{-80}$. An–Anderson's Dirichlet theory gives a qualitative result under the Lorentzian Brown–York/common-time and compatibility hypotheses, including the change in orientation for the exterior. Its constants depend on nondegeneracy, and the local construction has an $O(\lambda)$ existence time in its small parameter. A physical radius, perturbation range and Kerr-time lifetime covering the response have not been controlled by that result. The new dissipative or curvature proposals need their own estimates. [An and Anderson, Theorem 4.1, Remark 6.3 and §8](https://www.alphaxiv.org/pdf/2505.07128v2)

### P-B thermal completion

**OPEN O2 (POSTULATED-extension).** The literature law has flux modulus $\exp(-|k|/T_H)$ with dissipation parameter $\gamma$ entering the phase and effective location. Exact full-axis amplitude modulus $\exp(-\pi|k|/\kappa_H)$ violates the integrability condition on the logarithm of the modulus of a nonzero bounded analytic function. The new postulate replaces it with
$$
R_B(s)=\exp\!\left[-2\int_0^{32}\log(1+s/t)\,dt-s\tau_\gamma\right],\qquad
\tau_\gamma=-2\log\gamma.
$$
Each factor before the continuum limit has a first-order passive response. In the right half-plane $|1+s/t|\ge1$ and $\tau_\gamma\ge0$ for the chosen grid, so the continuum limit is Schur. At $s=ix$, the real attenuation is
$$
A_B(x)=\int_0^{32}\log(1+x^2/t^2)\,dt
      =32\log(1+x^2/32^2)+2|x|\arctan(32/|x|).
$$
The missing high-$t$ part is at most $x^2/32$ by $\log(1+u)\le u$. Therefore $A_B\ge 3|x|-x^2/32$, providing an exact rational upper bound on $|R_B|$ via $e^a\ge1+a$. Its large-$|x|$ decay is a power law. All three $\gamma$ values clear the sampled screen, with a greatest guard-relative squared-loop upper margin of $-5.36156\times10^{-6}$. A uniform wall bound is 1 at corotation, so using the barrier peak alone cannot certify it. The choice of cutoff and the phase/delay prescription are additions at the fixed cylinder. A Kerr action, its constraints and a quantitative finite-wall estimate are missing. [Oshita, Wang and Afshordi, §§2.1–2.4 and Appendix A](https://www.alphaxiv.org/pdf/1905.00464v3), [Wang, Oshita and Afshordi, Eqs. (12)–(15)](https://www.alphaxiv.org/pdf/1905.00446v2)

### P-AQ and P-II families

**OPEN O3 (POSTULATED-extension).** P-AQ uses line spacing $h=\alpha/(8\pi)$ in $\kappa_H$ units. Its Cayley kernel is the reduced load action of a cascade of single-pole notches. Each factor $(s+inh)/(s+w+inh)$ has magnitude at most one in $\operatorname{Re}s\ge0$ and admits a stable retarded realization for $w>0$. The partner with negative $m$ uses conjugate pole data. Its open superradiant band is below the positive-$n$ line centers. The $n=0$ corotation line and positive-width tails can absorb there. In the $w=0$ limit all ten grid members fail; the $w/h=1/30$ grid also has no member clearing all 168 guarded samples. With $\alpha=8\pi$, $w/h=1$ and the $n=0$ line included, the worst peak-envelope margin is $-0.0996234$. This deliberately overlapping case illustrates the effect of adding broadband tails to a comb. It leaves area quantization, widths and line shapes undetermined by the candidate principles. [Cardoso, Foit and Kleban, §§1.1 and 2.2–2.3](https://www.alphaxiv.org/pdf/1902.10164v1), [Agulló et al., Eq. (4) and Fig. 1](https://www.alphaxiv.org/pdf/2007.13761v2), [Luo and Zhang, §II](https://www.alphaxiv.org/pdf/2404.10742v3)

P-II postulates a York trace condition and a traction law for free reduced shear. It replaces the GHY coefficient 2 by $2/3$ in the trace ensemble, keeps the signed corner terms and adds a retarded shear influence functional. The variation is defined at reduced level by $F=Z*v$. For finite $\sigma$ and dimensionless time $u=\kappa_H t$, its first-order equation is $\partial_u F+\sigma F=\sigma d v$. Integrating $Fv=F^2/d+\partial_u(F^2)/(2\sigma d)$ proves passivity in that time variable. The corotating characteristic boundary load defines a contraction for the reduced evolution. Neither that calculation nor imposing mean curvature supplies the boundary momentum constraint $D_a\Pi^a{}_b=0$ for the reconstructed metric traction. The scalar, lapse, shift and tensor constraints and a well-posedness estimate for the resulting mixed Einstein equations are open. The illustrative $d=0.003$, $\sigma=\infty$ choice has $|R|=0.9940179462$ and a worst peak-envelope margin $-6.95027\times10^{-4}$. This member still clears all 6,048 geometric bath bounds at $\Lambda=10^{66}$. This is a gain diagnostic with a chosen normalization. The 19E stress sector is separate, and the Paper II occupation-budget projector supplies neither this relaxation nor Paper I's nonlinear regulator.

The passing reduced-load regions in P-AQ and P-II are choices of postulate parameters. The two papers supply no principle selecting one. A FAMILY-PASS requires full Kerr gates even for an unselected region. No region reaches that class here.

### P-FN fixed curvature datum

**OPEN O4 (POSTULATED-extension).** Friedrich–Nagy Eqs. (7.14)–(7.26) impose $Q=-\Psi_4+\alpha_{\rm FN}\Psi_0+\beta_{\rm FN}\bar\Psi_0$. For the added choice $\alpha_{\rm FN}=0$, $\beta_{\rm FN}=1/2$, the right side of the dissipativity quadratic estimate in Eq. (7.15) has coefficient $3/8$, and its matrix $B$ vanishes. Smooth compatible gauge and boundary data give local vacuum existence in Theorem 8.1. Geometric uniqueness in that theorem has an additional special case with constant mean curvature and vanishing gauge acceleration. The fixed-offset Kerr cylinder has latitude-dependent mean curvature. Friedrich–Nagy does not invoke a Brown–York convexity condition, and its result gives no quantitative bound through a round-trip echo time for this Kerr wall and data. The background curvature datum and retarded perturbation state leave no free reflection coefficient within this chosen prescription. The Weyl components depend on the boundary tetrad. A tetrad boost has opposite weights on $\Psi_0$ and $\Psi_4$, so curvature characteristic amplitudes require a normalization and reconstruction to identify the energy-flux ratio and its phase. The interpretation $R=1/2$ is verified here as a reduced Cayley load, with worst peak-envelope margin $-0.497341$. A geometric boundary action and the finite Kerr flux correspondence for that load remain open. Dailey, Afshordi and Schnetter provide a reflecting scalar model in spherical symmetry, a useful formulation check whose physical degree of freedom is different. [Friedrich and Nagy, §§7–8](https://users.math.msu.edu/users/gnagy/papers/hFgN99.pdf), [Dailey, Afshordi and Schnetter, §§I–II](https://www.alphaxiv.org/pdf/2301.05778v2)

## POSTULATED-extension disposition and reproduction

The dispatch ledger and O58 identify one earlier explicit added-postulate observational protocol frozen at dispatch, the dormant 21F CPL protocol. The 21D freeze reserves eight program slots including the four O58 routes, 21F and three earlier empirical protocol groups. It charges each of the six 21D postulates and each of three remnants, for a per-event/postulate threshold $27/(10,000\cdot8\cdot6\cdot3)$. The independent-window resolution is 370 at $p\le0.0027$ before multiplicity and 53,333 at the corrected floor with zero exceedances. This floor concerns resolution only. Matched prospective power would require calibrated injections, a fixed waveform source and identical gates around fitted IMR-peak-referenced anchors after whitening or line notching. The GW250114 matched floor is open. The finite candidate screen did not trigger a waveform freeze or a search.

Run `python3 -B reproduce.py` in this folder with the caps in the addendum and a one-minute CPU load at most 24. `pytest -p no:cacheprovider -W error -v` reruns the screen and tests the handoff and hygiene. The pure-Init Lean freeze covers candidate count, threshold pins and order, failure without an echo or required estimate, the GO logic, and the independent-window arithmetic. Its theorems make no claim about numerical barriers, geometry, or the gravity initial-boundary value problem. [Screen](screen_21d.json), [handoff](wave22_handoff.json), [method decisions](decisions.tsv)

The live Lean mutations alter the weakest-witness numerator by one, reduce the number of reserved program slots to seven, and replace fixed pass with family pass in the GO gate. Each makes Lean compilation fail. A numerical contact mutation from $d=0.003$ to $d=0.0003$ fails the guard-relative assertion at the largest estimated peak. The handoff consistency test changes every serialized leaf individually and checks each change against fresh regeneration.

## Honest Open Limits

- **POSTULATED-extension.** The wall modulus bounds and comparisons are exact or enclosed conditional on the tabulated input. The barrier values and peaks remain numerical. Coverage of $0<\omega<m\Omega_H$ and of the complex Kerr feedback spectrum is unverified.
- **POSTULATED-extension.** The coupled nonlinear constraint evolution, physically normalized port action and long-enough uniform finite-offset control are open for the partial-echo candidates. The passive reduced boundary maps establish local input-output control only in their designated flux variables.
- **POSTULATED-extension.** The all-$\Lambda$ no-go is confined to the fitted geometry and finite surrogate's sampled holes and phase witnesses under its zero-contact hypotheses. Continuum absorption or an independently chosen curvature/metric wall can change the problem.
- **POSTULATED-extension.** The pilot has no observed-data result. An echo prediction from an added timelike boundary law would test that law and its waveform source. It supplies no derived Gate 5 credit for either paper.
