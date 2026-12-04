# Wave 21 cross-check of X21D

**PROMOTABLE-WITH-CORRECTIONS.** The leading real-frequency flux identity survives. Its exact finite-wall interpretation, the direct transfer of the GW250114 limit, and the universal literature claim require correction. All wall calculations concern a **POSTULATED-extension**. The Kerr echo line remains on **HOLD** pending the user's decision.

| Claim | Verdict | Severity |
|---|---|---|
| P-FN curvature-to-flux identity | CORRECTED. Exact in the leading near-horizon model for total paired real-frequency flux. | MAJOR |
| Reflectivity units | CORRECTED. Leading amplitude 1/2 and energy fraction 1/4. | MINOR |
| GW250114 | PARTIAL. The conjugate pair is in the template and the dominant-channel projection gives an equivalent amplitude of about 0.465–0.476 under the assumptions below. | MAJOR |
| F1, reachability | CONFIRMED for the code and the recorded inputs. | VERIFIED_PASS |
| Candidate completeness | CONTESTED as a universal claim. The independently screened cases supplied no complete parameter-free Kerr law with partial reflection. | MAJOR |
| Retirement statement | CORRECTED. Use the conditional statement below. | MAJOR |
| Archive reproduction and ancestry | CONFIRMED. 39 tests, five Lean mutations, clean ancestry, byte-identical outputs. | VERIFIED_PASS |
| Exact finite-wall map and quantitative well-posedness | OPEN | OPEN |
| Full FN likelihood at the wall delay | OPEN | OPEN |

Tally: 0 CRITICAL, 4 MAJOR, 1 MINOR, 2 VERIFIED_PASS, 2 OPEN. Findings refer to X21D at commit c2682f335f6e88d227ae24684f6c16e28403ee19. The 21D pre-registration and result commits are ef0db239a3c4f70b442590cbb686d7515d62755a and 66f69d9fe779cd58a206de319a5c539edddf229b.

## 1. P-FN flux identity

**Certified algebra and background geometry.** Use signature $(-+++)$, ingoing $s=+2$ Teukolsky master variable $\Psi_0^K$, outgoing $s=-2$ master variable $\rho^{-4}\Psi_4^K$, and dependence $e^{im\phi-i\omega t}$. The inward normal into the exterior domain is $e_3=+\sqrt{\Delta/\Sigma}\partial_r$. The Friedrich–Nagy condition (7.14) with homogeneous linearized datum and $\alpha=0$ gives $\delta\Psi_4^B=\beta\overline{\delta\Psi_0^B}$. Eq. (7.15) has maximum cross-term eigenvalue $2|\alpha\beta|$, giving $|\alpha|+|\beta|\leq 1$ in the principal boundary norm. Eq. (7.21) explicitly makes $\beta$ invariant under any local tangent dyad rotation. Theorem 8.1 supplies a local result. [Friedrich–Nagy, CMP 201 (1999), pp. 646–652](https://users.math.msu.edu/users/gnagy/papers/hFgN99.pdf)

Write $A_0=r^2+a^2$, $\Xi=A_0^2-a^2\Delta\sin^2\theta$, and $\Sigma=r^2+a^2\cos^2\theta$. The unit Carter timelike vector is $(A_0\partial_t+a\partial_\phi)/\sqrt{\Sigma\Delta}$. Relative to the ZAMO frame with lapse $\sqrt{\Sigma\Delta/\Xi}$ and angular shift $2Mar/\Xi$, it is a tangential Lorentz boost with

$$v=\frac{a\sin\theta\sqrt{\Delta}}{A_0},\qquad \gamma=\frac{A_0}{\sqrt{\Xi}}.$$

This follows by taking the ZAMO time projection of the Carter vector, and its $\partial_\phi$ projection orthogonal to that time vector. The Carter radial normal equals $e_3$. From the Carter null dyad to Kinnersley the exact background spin-boost is $c_1^2=2\Sigma/\Delta$ and $m_K=e^{-i\chi}m_{\rm Carter}$ with $\chi=\arctan(a\cos\theta/r)$. From the ZAMO null dyad there is also the tangential boost. For example the radial-null projection of $l_K$ is $c_1(1+\gamma)/2$, while the tangential projection is nonzero away from the axis at finite offset. CWC Eq. (9) uses the leading near-horizon approximation. [Chen–Wang–Chen, arXiv:2012.10842, Eqs. (5)–(10)](https://www.alphaxiv.org/abs/2012.10842)

**Certified within the leading approximation.** Drop the tangential tilt and use the leading ingoing/outgoing Frobenius coefficients. Under $(l,n,m)\mapsto(c_1 l,c_1^{-1}n,e^{-i\chi}m)$, $\Psi_0$ transforms by $c_1^2 e^{-2i\chi}$ and $\Psi_4$ by $c_1^{-2}e^{2i\chi}$. Conjugating $\Psi_0$ gives it the same spin phase as $\Psi_4$. Therefore the corrected curvature equation and master-variable equation are

$$
\Psi_4^K \simeq \beta\left(\frac{\Delta}{2\Sigma}\right)^2\overline{\Psi_0^K},
\qquad
\rho^{-4}\Psi_4^K \simeq \frac{\beta}{4}e^{-4i\chi}\Delta^2\overline{\Psi_0^K},
\qquad \rho=-\frac1{r-ia\cos\theta}.
$$

The angular phase comes from $\rho^{-4}/\Sigma^2$, so placing it in the curvature equation would double count it when converting to the master variable. At fixed wall tortoise coordinate $b_*$, the outgoing angular coefficient at $(m,\omega)$ is $\beta e^{-2ikb_*}e^{-4i\chi}/4$ times the conjugate of the incident angular function at $(-m,-\omega)$, for real $\omega$. An overall harmonic convention phase can be absorbed in that conjugation map. CWC Eqs. (14)–(21), (29), (33)–(36) give the decompositions and the same mixing structure. At finite offset the Lorentz transformation mixes other Weyl components into these two scalars. Subleading radial solutions and the perturbation of the boundary frame or surface also require control for an exact physical wall map. [Chen–Wang–Chen, arXiv:2012.10842](https://www.alphaxiv.org/abs/2012.10842)

In units $M=1$, set $k=\omega-m\Omega_H$ and $\epsilon=\kappa_H/2$. The signed Killing-energy weight of an incident $Y^{\rm hole}_{\ell m\omega}$ is $W=\omega/[64\pi k(k^2+4\epsilon^2)(2r_+)^3]$ and of a reflected $Z^{\rm refl}_{\ell m\omega}$ is $16W$. Both weights are independent of $\ell$. Incident $Z^{\rm hole}$ must first be converted using $Y^{\rm hole}=(D/C)Z^{\rm hole}$, with $D=64(2r_+)^4(ik)(k^2+4\epsilon^2)(4\epsilon-ik)$ and the angular and frequency dependent $|C|^2$ in Eq. (106), with $\operatorname{Im} C=12\omega$ in Eq. (107). For the conjugate real-frequency pair, $k\mapsto-k$, $W\mapsto W$, and $D/C$ conjugates. Hence the energy ratio uses **both** the TS conversion in the incident amplitude and the opposite-spin output weight. In a formula using only incident $Z^{\rm hole}$, the TS factor enters the input norm as $|D/C|^2$. [Chen–Wang–Chen, arXiv:2012.10842, Eqs. (104)–(109), (125)–(127)](https://www.alphaxiv.org/abs/2012.10842)

At real nondegenerate frequency the spin-weighted angular eigenfunctions form orthonormal bases. Conjugation is an isometry between the partner spaces and multiplication by $e^{-4i\chi}$ is unitary. Parseval and the relative factor 16 give

$$
\frac{\sum_\ell|F^{\rm out}_{\ell,m,\omega}|}
     {\sum_{\ell'}|F^{\rm in}_{\ell',-m,-\omega}|}
=16\frac{|\beta|^2}{16}=|\beta|^2.
$$

The absolute weights handle the signed superradiant Killing flux. The paired weights have the same sign before absolute values. This applies to real modes for which the horizon flux and ratio are defined, including the sampled open band. Zero flux and $k=0$ require a separate limit. Complex-frequency modes have no such real spectral energy weight. Their angular problem need not be self-adjoint, and the propagation phase need not have unit modulus. The identity concerns total angular flux, with no per-output-$\ell$ identity when mixing is present. In the stationary, axisymmetric leading model, the same norm argument gives $\|R\|\le \sup_\theta (|\alpha|+|\beta|)$ by the triangle inequality on the real-frequency paired block if the spin-weighted $\alpha$ datum is admissible. It supplies a full-channel sufficient gain condition only with a full-channel barrier norm.

**Numerical.** An independent Jacobi-basis angular eigensolve used all 168 draw/mode/frequency rows and produced the following results. The incident radial coefficient was set to one in the partner channel. I converted it to the incident opposite-spin amplitude, applied the phase pointwise, projected into the outgoing basis, and summed the weighted powers. Refinement from 14 basis functions and 80 nodes to 22 and 120 changed a diagonal flux ratio by at most $7.3\times10^{-16}$. The separation constants reproduce the pinned values to $1.5\times10^{-14}$. The archived gains themselves are inputs.

| Quantity | Value |
|---|---:|
| Maximum deviation from total energy fraction 0.25 | $1.12\times10^{-15}$ |
| Energy fraction in the matching output multipole | 0.15833–0.21608 |
| $\lvert D/(4C)\rvert$ over the sampled band | $2.654\times10^{-7}$–5.232 |
| Largest Carter/ZAMO tangential speed over seven draws and four latitudes | $1.488\times10^{-41}$ |
| Maximum squared radial-boost projection discrepancy | $1.107\times10^{-82}$ |
| Maximum archived amplitude gain $G$ | 1.005318844075952 |
| Diagnostic $\beta=1/2$ margin $G/2-1$ | −0.497340577962024 |
| Guarded empirical-envelope diagnostic margin | −0.497340577712024 |
| Largest projected margin retaining only the matching output multipole | −0.5351528910315974 |
| Tracked threshold $1/G_{\rm peak}$ | 0.9947092963518048 |
| Guarded tracked threshold $1/(G_{\rm peak}+5\times10^{-10})$ | 0.9947092958570816 |
| Guarded margin at literal 0.99471 | $+7.0789\times10^{-7}$ |
| Conditional ceiling at $G^2\le2.38$ | 0.6482037235521644 |
| Margin at 0.6482 under $G^2\le2.38$ | $-5.7444\times10^{-6}$ |

Use 0.99470929 if printing eight decimal places as a sufficient guarded ceiling. Both 21D margins reproduce as tracked-mode diagnostics. The real-axis mixed-channel sufficient condition is $\|G R\|\le\|G\|\,\|R\|$ with the barrier supremum over every output channel in the block. The archives give three modes and finite samples, so applying the 0.99470929 ceiling to all FN/FIDO channels would require a separate gain enclosure. The 0.6482 figure is conditional on the rounded numerical literature input of 138% maximum energy amplification. It is neither a proved all-spin inequality nor a stability result in complex frequency. [Teukolsky–Press, ApJ 193 (1974), Sec. V](https://adsabs.harvard.edu/pdf/1974ApJ...193..443T)

## 2. Reflectivity units

**MINOR, corrected wording.** “In the leading near-horizon paired flux model, $\beta=1/2$ gives a total flux-normalized amplitude reflectivity of $1/2$ and reflects $1/4$ of incident energy.” $G$ is an amplitude gain, so its product uses the amplitude. $R_s$ in GW250114 is also an amplitude, for the paper's model. Its energy fraction is $|R_s|^2$. An FN total energy fraction and the observed template-channel amplitude are distinct quantities. [Prasad–Sarkar–Sarkar, arXiv:2610.12429, Eqs. (4), (7), (S18)–(S22)](https://www.alphaxiv.org/abs/2610.12429)

Apply this correction to X21D's prose, handoff field names and Fig. 1b labels. The horizontal value 0.5 and the gain limit $1/G$ in that figure both belong on an amplitude axis.

## 3. Bound transfer

**MAJOR, PARTIAL.** The arXiv preprint 2610.12429v1 reports no evidence for the echo model ($\ln B=-2.9$) and a 90% credible amplitude upper limit $|R_s|<0.059$, or energy fraction below 0.003481. Eq. (7) marginalizes over the uniform 12–300 ms delay prior and a constant complex $R_s$ fitted using a prior uniform in amplitude and phase. Fig. 4 reports separate 6 ms bins. Supplement III reports fixed-delay limits from 0.029 to 0.077 in the fixed-DW variant. Eq. (3) maps the delay interval to equatorial proper distances of order $10^{-41}$–$10^{-1}M_f$, including one Planck length, about 292 ms for the paper's fiducial remnant. Applying Eq. (3) independently to the five archived GW250114 wall offsets gives 291.052–296.109 ms with the 67.9-solar-mass detector-frame conversion. Geometry alone does not transfer a waveform likelihood. [Prasad–Sarkar–Sarkar, arXiv:2610.12429, Eqs. (3), (6), (7), Fig. 4 and Supplement I, III](https://www.alphaxiv.org/abs/2610.12429)

The positive-frequency $(2,2)$ incident mode first populates the negative-frequency $m=-2$ family. Its source partner at negative frequency also populates the $m=2$ family. Both signs enter the detector projection in Eq. (S3). Eqs. (S17)–(S19) explicitly begin with the conjugate-mode tidal law. Equatorial source symmetry relates partner incident amplitudes, and their template then drops angular mixing. In these assumptions the dominant mode remains in the search channel up to the frequency-dependent diagonal angular factor and a constant sign absorbed by the fitted phase. In curvature conventions here the tidal law has $R_s=-\bar{\beta}$ before angular projection. Additional $\ell$ channels remain in the FN waveform. Bound transfer cannot be inferred solely from total reflectivity, but antilinearity alone does not send the signal into an orthogonal detector channel. [Prasad–Sarkar–Sarkar, arXiv:2610.12429, Eqs. (S3), (S15)–(S22), footnotes 2–3](https://www.alphaxiv.org/abs/2610.12429)

**Numerical projection estimate.** For the paper's $a/M=0.6725$, detector mass $67.93M_\odot$, a single incident $\ell=2$ pair, the paper's normalization, unchanged diagonal barrier transmission, and positive diagonal spectral weights, take the weighted complex average of

$$
\beta M_{22}(\omega)=\beta\int |{}_{-2}S_{22\omega}(\theta)|^2 e^{-4i\chi(\theta)}\,\sin\theta\,d\theta .
$$

The freely fitted scalar phase absorbs the common angular phase. The grid-bound estimate takes the minimum real projection on the middle phase direction and the maximum modulus across the sampled frequencies. At 250–700 Hz, $|M_{22}|=0.932$–0.951 and the phase varies by 0.079 rad. Around 9.5–13.2% of returned wall energy is outside the diagonal multipole. The estimated equivalent amplitude is 0.465–0.476, or 0.457–0.491 on the full 50–2000 Hz display band. The narrower band estimate is roughly 7.9–8.1 times the paper's scalar limit. It is an amplitude comparison under the stated assumptions. Scaling the paper's SNR illustrations (approximately 6 at 0.1, 11 at 0.2) by the narrow projection gives about 26–29 purely illustratively. Those injections and template shapes, including the examples at 20–30 ms, cannot calibrate an FN likelihood at 291–296 ms. The time-domain covariance, additional incoming and returned multipoles, distinct mode transmission coefficients, detector geometry, and long-delay window matter. This check used the paper and angular equations alone. [Prasad–Sarkar–Sarkar, arXiv:2610.12429, Figs. 3–4 and S3, Eqs. (6), (S3)–(S5)](https://www.alphaxiv.org/abs/2610.12429)

## 4. Reachability and literature

**VERIFIED_PASS, F1.** The pre-registration file is unchanged from ef0db23 to 66f69d9. Its two PASS definitions demand all full gates, including a quantitative well-posedness estimate at the actual Kerr wall over the relevant response time, with Brown–York eigenvalue ratio of order $10^{-80}$. In the frozen text a hypothetical candidate with all gates met can qualify. The implemented classifier in 21D's `reproduce.py`, `summarize_candidates`, returns FAIL for P-M or no surviving member and UNDETERMINED otherwise. The handoff selects GO only from PARAMETER-FIXED-PASS, so STOP is guaranteed by the code and conveys no additional physical viability information. The pilot retains its frozen STOP and the pointwise diagnostics retain their own evidence. See the pinned 21D `prereg_21d.json` and `reproduce.py`.

**MAJOR, completeness scoped.** The independent spot check covered six X21D IDs by alphaXiv full text and the two search rounds screened further leads. The ledger records what each paper actually fixes. 1904.05363 is a review with reflecting and transmitting cases, 1807.08840 fixes the modulus of the ideal lossless control and explores variable absorption, and 2012.10842 leaves the complex tidal response a constitutive input. The Boltzmann modulus can be parameter-independent while its phase and effective location are free. The fixed-viscosity membrane's exact absorption refers to characteristic matching at the horizon or a high-frequency limit in the Schwarzschild finite-radius model. Its finite-radius axial boundary is frequency-dependent even at black-hole shear viscosity and the paper does not supply a Kerr counterpart. [Cardoso–Pani](https://www.alphaxiv.org/abs/1904.05363), [Maggio et al. on ergoregion instability](https://www.alphaxiv.org/abs/1807.08840), [Chen–Wang–Chen](https://www.alphaxiv.org/abs/2012.10842), [Oshita–Wang–Afshordi](https://www.alphaxiv.org/abs/1905.00464), [Maggio et al. on the membrane](https://www.alphaxiv.org/abs/2006.14628)

The closest new literature hit, 2508.13272, calls its Boltzmann modulus parameter-free. Its demonstrated spin-2 model uses a spherical Schwarzschild potential, and the complex reflected-to-incident ratio in Eqs. (8b)–(9) contains the phase $A^*/A$ which depends on $\gamma$. Its unsquared amplitude ratio from Eq. (8b) is $e^{-|\omega|/(2T_H)}$, while the right-hand Boltzmann factor in Eq. (10) is the squared modulus. Kerr–de Sitter 2611.20627 likewise treats its reflectivity or Robin coefficient as an input. I found no complete parameter-free partially reflecting Kerr wall law in this bounded search. A universal classification would require a separate completeness argument. Use “none found among the screened complete Kerr responses.” [Amaro Seoane](https://www.alphaxiv.org/abs/2508.13272), [Ji et al.](https://www.alphaxiv.org/abs/2611.20627)

## 5. Decision wording

**MAJOR, corrected retirement statement.** The GW250114 template limit applies at multiple wall locations. Its restricted waveform and prior, as well as the window of delays, define its scope. X21D's recommendation should drop the claim that the FN value has already been excluded or that all dissipative survivors are covered. The replacement goes to the orchestrator for a recommendation and to the user for any decision.

If the user elects to close this route, record that Paper II’s current postulates leave the Kerr wall response undetermined. The six added models in 21D produced no certified pass under the frozen criteria. The tested diagonal lossless wall fails the sampled gain screen, and the matched absorbing control gives no echo. The partially reflecting families remain open as added postulates. GW250114 constrains the specific constant-reflectivity equatorial-plunge first-echo template over 12–300 ms. FN reflection keeps a large overlap in the dominant angular channel in a simplified calculation. Its mixed-mode waveform and likelihood remain open. This closes only the current derivation route, if approved, and can be reopened by a derived Kerr wall response.

**Definition of Done.** This corrects the audit record and supplies a provisional waveform-projection diagnostic for a boundary extension. No gate moves. In particular Gate 5 earns zero derived credit. The frozen experimental accounting remains six postulates, eight program slots and three events, with one prior added-postulate protocol recorded at the 21D freeze. The exact threshold remains $3/160000$, requiring at least 53,333 independent windows at zero exceedances. This check freezes zero new empirical tests.

## 6. Audit reproduction and handoff

**VERIFIED_PASS.** `verify_archive.py` creates a throwaway archive of the pinned audit folder, uses a local object alternate so the audit can check its actual Git ancestry, and reruns its pytest, its Lean and its generator. The audit suite passed 39 tests with zero failures, skips or warnings. Lean 4.36.0 compiled 18 theorems with zero warnings, zero `sorry` and five live mutations rejected. The seven axiom reports use only `propext`, `Classical.choice` and `Quot.sound`. Its algebraic and decision certificates leave the tetrad and physical flux map outside Lean. This checker adds no Lean theorems.

The pinned base is an ancestor of the audit, and the three quarantined commits are not. The original audit archive and the regenerated audit both match its mirror under `diff -r` (exit 0, empty output). Five regenerated assets, three JSON files and two figures, are byte-identical. Hashes and the Lean axiom reports are in [audit_hygiene.json](audit_hygiene.json). No strain, remote compute, push or PR was involved.

The checker suite passed 9 tests with zero failures, skips or warnings. The two audit reruns used under 0.1 local CPU core-hours in total.

Run with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`. Run `python3 -B reproduce.py` for the numerical tables and `python3 -B handoff.py` to regenerate [wave22_check_handoff.json](wave22_check_handoff.json) from the numerical and archive verification records. Run `python3 -B -m pytest -p no:cacheprovider -W error -v` from this folder. The data files were copied byte-for-byte from the permitted sources recorded in [decisions.tsv](decisions.tsv). The [flux rows](flux_rows.json), [frame rows](frame_rows.json) and [GW250114 angular projection](gw250114_projection.json) record the calculations.

## Honest Open Limits

The first unresolved physics step is a constrained finite-offset FN-to-Kerr scattering map with an error bound uniform on the required band. The computed tilt measures the difference between the background frames. Bounding the complete perturbative boundary problem also requires control of the perturbed frame and subleading radial terms. Full angular feedback, quantitative well-posedness and upper-half-plane mode stability remain open. The 138% input is a numerical estimate. The GW250114 transfer is a dominant-mode projection without a strain analysis or matched likelihood. The literature search is bounded. The user's retirement decision stays pending.
