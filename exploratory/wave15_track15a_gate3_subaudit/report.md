# Wave 15 Track 15A · Gate 3 cross-family sub-audit

**Recommendation to the lead: HOLD the single-operator and cosmological handoffs.** Retain the projector theorem for linear real spectral weights, the finite Attack 1 threshold evidence, and the conditional entropy implication. Release the area fluctuation as a calibrated geometric estimate.

| | |
|---|---|
| Audited snapshot | Wave 14 Gate 3, 89cf71b102ab93445035fc9917d84d5a8a8e188f. The supplied mirror matches the archived Git snapshot byte for byte. |
| Audit baseline | Main at 35f67a9beda43ede9f3e26620517ffbb4a975e1b. The Attack 1 builder blob 82275979e40dc70cf6c5edacb1766eee665a461f matches main. |
| Compute | Local CPU, Clarabel 0.11.1 and offline Lean 4.36.0. Remote GPU spend $0. The audit imports no Gate 3 modules. |
| Scope | Paper II finite models and a separate finite dispersive benchmark. No conclusions about Paper I's regulator. |

## Executive verdict

| ID | Probe | Severity | Evidence | Evidence file |
|---|---|---|---|---|
| G3-1V | Projector rigidity | VERIFIED_PASS | Universal algebraic defect reproduced. Four smooth or positive nonprojectors fail the independent optical check. | algebra_results.json |
| G3-1M | Ward-only converse | MAJOR | An invisible channel can carry defect 1/4 while accessible split probes pass. The physical pairings need a completeness argument. | algebra_results.json |
| G3-2V | Attack 1 threshold | VERIFIED_PASS | Physical distances 0.01451 at 40 and 6.74e-9 at 41. Exact physical-pole exclusion at 40 and exact inverted-pole exclusion on the full grid. | attack1_results.json, farkas_results.json |
| G3-2C | Attack 1 coupling bracket | CRITICAL | The quoted feasible endpoint 3.00625 and every larger relaxed value are exactly excluded. The Schur point 2.995435 is numerical. | attack1_results.json, farkas_results.json, primal_results.json |
| G3-3M | Single operator | MAJOR | Exact examples give a nonprojector product, empty meet, and nonempty meet with Gibbs mismatch 0.02861. | algebra_results.json |
| G3-4V | Lean compilation | VERIFIED_PASS | All 29 theorems compile with clean axioms. All three mutations fail. | lean_results.json |
| G3-4M | Lean statement scope | MAJOR | Integer proofs stop short of operators, general finite-k results, the SOCP, and evolving gravity. | lean_results.json, report.md §4 |
| G3-5V | Gate 6 arithmetic and sign | VERIFIED_PASS | Gamma 12.85096227, area RMS 1.236800272e-61, and the conditional entropy-sign implication. | algebra_results.json |
| G3-5C | Gate 6 fluctuation observable | CRITICAL | Random constant density offsets give nonzero density RMS and identically zero delta w. | algebra_results.json |
| G3-5M | Gate 6 falsification scope | MAJOR | Separate conservation gives a sign identity. The real-time entropy law needed to impose the sign remains open. | algebra_results.json |
| G3-6V | Corner spectrum | VERIFIED_PASS | Gate 3 uses the defining formula and correct limit. Literal floors 1.0396 and 1.039596 fail at 302 and 1213. | spectrum_results.json |
| G3-6I | Import provenance | VERIFIED_PASS | Dynamic import resolves to main's Attack 1 builder. The specified Track 2, Track 4 and Wave 12 imports are absent. | spectrum_results.json |
| G3-6P | Track 1 data provenance | MAJOR | Two quoted Track 1 literals drive the Wave 10 equivalence and Module 1 pass check. The calibrated Gamma and Gate 6 area RMS are independent of those literals. | spectrum_results.json |

Severity follows Wave 13. **CRITICAL** denotes a false headline claim or an evidentiary argument true by construction. **MAJOR** denotes a material overstatement, unverified numerics or a substantive gap. **MINOR** denotes an issue without a change in conclusion. **VERIFIED_PASS** denotes a claim that survived independent reproduction or stress testing.

## 1. Projector rigidity

For an inner product linear in its second argument, the Ward split is
$\langle u,Rv\rangle+\langle (I-R)u,(I-R)v\rangle-\langle u,v\rangle
=\langle u,(R^\dagger R-R^\dagger)v\rangle$.
This uses Gate 3's quadratic complement flux. When all independent pairs $u,v$ are available, defect zero implies $R^\dagger=R^\dagger R$. The right side is self-adjoint, hence $R=R^\dagger=R^2$. The converse includes non-diagonal orthogonal projectors. For physical Ward terms, the converse additionally requires the actual composite-field pairings to detect the operator. For example $R=\operatorname{diag}(1,1/2)$ has zero defect on first-mode probes with full defect $R(I-R)=\operatorname{diag}(0,1/4)$. Gate 3's nonzero closed form is the finite-band $W_3^R$. The split targets the continuum value, reported as zero for its packet.

With real linear weights $r_J$ on already elastic $T_J$, Legendre orthogonality and $\operatorname{Im}T_J=|T_J|^2/2$ give optical defect $8\pi\sum_J(2J+1)r_J(1-r_J)|T_J|^2$. Exciting one channel at a time forces each $r_J$ to be 0 or 1. In a positive contraction a mixture can detect every fractional weight on its support. Unexcited modes can go undetected and signed weights can cancel on a single packet. The same positivity argument covers a continuous diagonal filter that takes fractional values on a set of positive measure and is probed by states supported there.

The independent screened-kernel calculation uses 192 Gauss–Legendre nodes and complex elastic waves through $J=40$. Relative defects are 0.00329 (smooth spectral), 0.04012 (impact sigmoid), 0.00837 (Gaussian-smoothed sharp cut), and 0.58463 (seeded positive contraction). The sharp cutoff gives $2.10\times10^{-13}$ in absolute relative value. An independent non-diagonal contraction gives Ward split defect −0.19694 on a tested eigenvector. A smooth damping of the real K-matrix followed by unitarisation gives elastic unitarity error $6.94\times10^{-18}$. It falls outside the premise of linear weighting of an already elastic amplitude.

## 2. Attack 1 threshold and coupling

The main builder supplies 57 equations, 5,543 scalar states and 2,591 PSD blocks at $R=8$, $p_{\max}=0.995$, $p_{\rm IR}=0.01$. The independent primal uses half-trace, half-diagonal-difference and off-diagonal SOC variables for each PSD block. The full matrix is equilibrated once before subsetting heavy states. Finite cuts retain forward and pure dB3 rays and discard the infinite-spin and infinite-impact rays.

| Impact cutoff (inverse gap units) | Scalar states | PSD blocks | Physical phase-1 distance | Inverted phase-1 distance |
|---:|---:|---:|---:|---:|
| 40 | 4131 | 1902 | 1.4511e-2 | 0.98906 |
| 41 | 4168 | 1918 | 6.7354e-9 | 0.98906 |
| 45 | 4296 | 1982 | 1.2095e-8 | 0.98906 |
| 500 | 5493 | 2590 | 9.9504e-9 | 0.98906 |
| inf | 5543 | 2591 | 9.8749e-9 | 0.98906 |

**Threshold.** The exclusion at 40 is exact on the raw binary64 system. The more than six-order phase-1 shift between 40 and 41 is robust to the tested tolerances. The published $(40,45]$ is a coarse-grid bracket. The numerical bracket tightens to $(40,41]$ under the same distance screens. The rational repair attempt enforces raw equational consistency but fails cone signs at the positive cutoff. The inverted pole is exactly excluded by a single full-grid rational functional, which also excludes it from every nested subset.

**Exact separators.** After transforming each candidate dual vector to raw coordinates, the verifier treats the binary64 inputs as exact dyadic rationals. It annihilates the free $f_0$ direction exactly, then checks all scalar columns, the $g_0$ direction, both diagonals and $4d_0d_4-d_{04}^2$ on every PSD dual block. With remaining coefficients $c_a,c_t$ the relaxed coupling $t\ge a^2$ has minimum dual contribution $-c_a^2/(4c_t)$ for $c_t>0$. The verifier compares that exactly to the target evaluation. Fixed $a$ uses its exact rational $a,a^2$ contribution in the right-hand side. With separately normalized dual vectors the exact gaps are approximately $2.93\times10^{-4}$ at physical $b_D=40$, $2.62\times10^3$ for the full inverted pole, 1.00000015 at fixed $a=3.00625$, and $1.11\times10^{-8}$ at fixed $a=3.009375$. Magnitudes depend on the normalization of the functional. For the 3.00625 separator, $c_t\ge0$ and $c_a+2c_t a\ge0$ hold exactly at the endpoint, extending the exclusion to every $a\ge 3.00625$ with $t\ge a^2$.

**Schur versus fixed coupling.** The reproduced Schur estimate is 2.9954352, squared 8.972632. The same point is Solved at requested tolerance $10^{-7}$ and AlmostSolved at $10^{-8}$ and $10^{-9}$. Its gap is $2.96\times10^{-7}$, its minimum scalar/g0 entry is $-1.56\times10^{-6}$ and its minimum block SOC slack is $-1.63\times10^{-6}$ in solver coordinates. At fixed 3.00625 the direct result is AlmostSolved with scalar and block slacks about $-8.5\times10^{-6}$. Its phase-1 distance of $5.57\times10^{-7}$ passes the numerical feasibility screen despite exact infeasibility. Invertible equality preconditioning changes the direct status to PrimalInfeasible and gives the rational candidate that survives exact verification against the original raw columns. At fixed 3.009375 the distance is $1.11\times10^{-6}$, in the ambiguous numerical band, and another rational separator excludes it. Gate 3's bisection raises its lower endpoint on a status flag and lowers its upper endpoint when the flag is false or missing. Its claimed feasible endpoint is false, and the exact bound rules out the entire bracket. The Schur estimate agrees with the main numerical benchmark without defining a certified 0.3% error budget.

[Phase-1 figure](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-gate3-subaudit-2026-12-02/phase_one.pdf). Panel a shows the transition and the numerical indifference band. Panel b shows fixed-coupling distances on the full grid. Its vertical line marks the approximate Schur maximizer, and the horizontal line marks the numerical feasibility screen. The point at 3.00625 falls below that screen even though the rational separator excludes it. The data are deterministic solver diagnostics.

## 3. Single operator

Gate 3 tests an angular-impact mask, a dispersive state mask, a Ward harmonic window, a physical Krein slice, and an oscillator energy window. Even the two impact labels differ, $2J/m$ and $2\sqrt{J(J+1)}/m$. No map identifies the Hilbert spaces and cone labels as compatible restrictions of one operator.

For commuting orthogonal projectors, $PQ$ is the orthogonal projector onto their meet, which can be zero. If $PQ$ is an orthogonal projector then self-adjointness forces $PQ=QP$. The exact two-dimensional control with $P$ onto $e_1$ and $Q$ onto $(e_1+e_2)/\sqrt2$ has empty meet and $(PQ)^2=PQ/2$. In the exact four-dimensional control, the rank-two meet fails to commute with $H$. At inverse temperature 1 the restriction gives the mixed vector Boltzmann weight $e^{-3/2}\cosh(1/2)$, and compression gives $e^{-3/2}$. The spectator's weight is unchanged, so normalization leaves a trace distance of 0.02861. Thus replacing the product by the orthogonal meet does not ensure the claimed KMS condition.

For an illustrative embedding we rebuilt the 120-dimensional oscillator and assigned fixed-mass impact labels monotonically to occupation number. Its lowest 40 energy levels and first 40 occupation levels have projector commutator norm 0.49978 and product idempotency defect 0.37280. Apparent meet dimension changes from 25 to 19 when the singular-value tolerance tightens from $10^{-6}$ to $10^{-14}$. The exact meet of the physical projectors is an undefined comparison without an embedding. The report's caveat agrees. Its headline and JSON flag need the same scope.

## 4. Lean statement audit

The exact pinned source compiled offline. The script inventoried axiom output for all 29 theorems, found zero warnings and zero admitted proofs, and confirmed only propext, Classical.choice and Quot.sound. Three live mutations failed as intended: change the dimension sum from 12 to 11, reverse the entropy-sign premise, and reverse the rate sign.

The split, rational sign, finite Cauchy–Schwarz and positivity proofs are meaningful arithmetic with satisfiable premises. D4, for example, accepts $P/Q=22/7$ and proves the cleared integer inequality. Lean never mentions the real number $\pi$, a Hilbert-space adjoint, physical Ward fields or a PSD witness. A1–A7 capture integer and scaled-rational forms plus two diagonal modes. C1 is a forward scalar rescaling identity. D8–D10 cover two or three terms, and E1 bounds a scalar component from three direction cosines. F2 adds supplied literals and proves no link to quantum dimensions. F3 proves determinant nonnegativity under $d\ge1$. The comment's iff for $d\ge0$ would also need to handle $d=0$, where the determinant expression is zero. G1 is a ratio identity. G2/G3 cancel a positive factor or multiply quantities whose signs are premises. They do not derive the first law, entropy monotonicity, or cosmic evolution.

## 5. Gate 6 geometry and conditional sign

For a thermal geometric mode with $\bar n=(\nu-1)/2$, modular gap $\epsilon=\log(1+1/\bar n)$, $S=\log(1+\bar n)+\bar n\epsilon$ and $C=\bar n(1+\bar n)\epsilon^2$. The limiting $\nu$ gives $S=0.0976433853$ and $C=0.3137028651$, hence $\Gamma=12.8509622699751365$. At $L=200$ the ratio is 12.84186153. The two calibrations $S=A/(4l_P^2)$ and $\delta A/(4l_P^2)=K-\langle K\rangle$ give $\operatorname{Var}\delta A=\Gamma l_P^2 A$. Substituting the flat-FLRW apparent-horizon area $A=4\pi(c/H)^2$ gives dimensionless RMS $\sqrt{\Gamma/(4\pi)}\,l_P H/c$. With $l_P=1.6162550\times10^{-35}$ m and $H_0=2.2685455\times10^{-18}$ s$^{-1}$ at 70 km/s/Mpc, this is $1.236800272\times10^{-61}$. At 67 and 73 the corresponding values are $1.18379455\times10^{-61}$ and $1.28980600\times10^{-61}$. If $\rho\propto A^{-1}$ for the same horizon, linear area and density fluctuations have opposite signs and equal fractional RMS. A dark-only density in the presence of matter requires a change of identification.

The handoff assigns this number to the $w$ fluctuation. Separate conservation gives $w=-1-\tfrac13\,d\ln\rho/d\ln a$, hence at fixed $a$, $\delta w=-\tfrac13\,d(\delta\rho/\rho)/d\ln a$ to first order. A random constant fractional shift of a constant positive density gives nonzero fractional density RMS and $w=-1$ in every realization. A time scale or response is required to turn an equal-time geometric RMS into $\delta w$.

With $S_{\rm DE}=3/(8G^2\rho_{\rm DE})$, separate conservation gives $\dot S_{\rm DE}=9H(1+w)/(8G^2\rho_{\rm DE})$. In an expanding domain with $H>0$, $\rho_{\rm DE}>0$ and nondecreasing specified entropy, $w(z)\ge-1$. An entropy maximizer does not by itself constrain the derivative along an unspecified path. The finite Fock comparisons therefore do not establish cosmological monotonicity. If $Q$ transfers energy into dark energy, that dark-entropy assumption would give $3H\rho_{\rm DE}(1+w)\ge Q$. Independently, in flat GR, nondecreasing geometric apparent-horizon area gives $\dot H\le0$. For dust plus positive dark density it bounds $w_{\rm DE}\ge-1-\rho_m/\rho_{\rm DE}$, with additional components contributing their enthalpies. A concrete example with $\rho_m=1/3$, $\rho_{\rm DE}=2/3$ and $w_{\rm DE}=-5/4$ gives positive total enthalpy $1/6$. Generalized entropy can include matter contributions. Its monotonicity alone does not provide the geometric area sign.

## 6. Spectrum and imports

The exact enclosing interval is
$$\left(\frac{8}{\sqrt{6}\pi},\;\frac{105}{\sqrt{864}\pi}\right]$$
for integer $l\ge2$, a discrete decreasing sequence with upper endpoint attained at 2 and lower endpoint unattained. After removing $\pi^{-2}$, the derivative of the squared spectrum has nonpositive numerator coefficients and nonnegative denominator coefficients in $u=l-2$, with strict constant terms of the indicated signs. A 70-digit scan through $l=10{,}000$ gives $\nu_2=1.137057835132444324\ldots$, $\nu_\infty=1.039595734978234811\ldots$, $\nu_{301}=1.0396000237424664\ldots$, and $\nu_{302}=1.0395999954331535\ldots$. Even the literal half-open decimal $(1.039596,1.137058]$ fails at $l=1213$. Rounded endpoints are display values. Use exact endpoints for inequalities.

Gate 3 encodes the defining spectrum in its common library and analytic limit in Module 1. Module 1's JSON records the correct limit and finite-band minima. The report quotes $\nu_2=1.1371$ and uses $\nu_l\ge1$. The Lean source makes the conditional strict inequality for its integer formulas. Neither the Gate 6 handoff nor the other pinned sources use either rounded range as a bound.

The scan inventories all Python imports and traces the only external dynamic call to main's Attack 1 directory. The pinned package contains a local Track 1 port (4cea7e9) with documented reference constants and blob identifiers. It contains no runtime import from Track 4 a0a5f68, Track 2 417c8be or the Wave 12 folder. The scan does not traverse or import those objects and does not establish the provenance of all copied expressions.

The lead confirmed that Track 1 commit 4cea7e9 has the quarantined commit in its ancestry. The pinned common module describes its quoted Track 1 values as reproduction targets. In Module 1, lines 527–534 use the quoted ratio 0.07587116699689006 and Wave 10 $\gamma_J=4$ directly as inputs. With the hemisphere convention in that source, the comparison is $4[0.07587116699689006/(12\Gamma)]^2=9.68232665516\times10^{-7}$. The input-dependent output drives the comparison prose, its threshold check and the Module 1 aggregate pass. Doubling the quoted ratio quadruples the comparison. Doubling the quoted $\gamma_J$ doubles it. Increasing the ratio by a factor of 100 makes the check fail. The other referenced numerical literals in Module 2 serve as reproduction checks for the optical, Ward and Krein calculations.

The separate calibrated $\Gamma$ calculation uses the locally ported Track 1 spectrum and thermal model. Module 1 computes $4C/S$ before the comparison, and Module 3 reads only the exported Gamma field for the geometric amplitude. In the independent replay, every comparison-input change leaves $\Gamma=12.8509622699751365\ldots$ and the geometric RMS at 70 km/s/Mpc identical. This establishes independence from the two quoted numerical inputs. The model and calibration still carry Track 1 provenance. Treat the Wave 10 equivalent as an imported-input comparison and withhold it from quarantine-independent results. The Gate 6 geometric RMS keeps its prior conditional arithmetic grade and its assignment to $\delta w$ keeps the critical finding.

## Release blockers

- Replace the Gate 6 field fluctuation_amplitude_delta_w with calibrated geometric area RMS. Withhold any derived $w$ fluctuation amplitude until the temporal or dynamical response is specified and evaluated.
- Keep the phantom criterion conditional on separate conservation, the dark entropy identification and real-time monotonicity. State the interacting total NEC implication with its background and geometric-entropy assumptions.
- Withhold a single-operator reading of all_pass=true. The subsystem checks do not establish a common physical operator.
- Use the impact-cutoff bracket as finite numerical evidence with an exact lower exclusion. Withdraw the fixed-$a_3$ bracket. The exact relaxed bound is $a_3<3.00625$ on the raw finite grid, while 2.995435 remains a numerical estimate.
- State the Ward-only converse with a separation hypothesis, and keep exact $\nu_l$ endpoints for certification.
- Label the Wave 10 equivalence and Module 1 pass aggregate as dependent on literals obtained through Track 1. Keep the ported spectrum and calibration provenance on the separately reproduced Gamma and area RMS.

## Honest Open Limits

- Exact certificates treat raw binary64 input as given. They do not transfer to interval-enclosed arbitrary-precision row generation, the full dispersion cone, or an IR-removed physical theory.
- The positive endpoint and the exact cutoff in $(40,41]$ remain open at rational precision. The other fixed-spin and ghost scans were outside the independent reproduction.
- The intersection counterexamples are exact for their own models. The illustrative oscillator label assignment is artificial.
- The Ward algebra and arbitrary-input opticality were checked independently. The audit did not recompute the full spin-weighted Ward benchmark or nonlinear corner construction.
- The calibrated arithmetic and conditional implication supply no likelihood, Type II$_1$ evolution or empirical dark-energy test.

## Reproduce

Run from this folder in the repository checkout.

~~~sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 algebra_probe.py
python3 attack1_probe.py
python3 farkas_probe.py
python3 primal_certificate.py
python3 lean_probe.py
python3 spectrum_probe.py
python3 make_figure.py
/opt/homebrew/bin/pdffonts phase_one.pdf
python3 -m pytest -p no:cacheprovider -W error test_wave15_track15a_gate3.py
~~~
