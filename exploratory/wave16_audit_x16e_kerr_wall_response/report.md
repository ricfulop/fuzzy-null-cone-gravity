# X16E independent Kerr wall audit

**HOLD for promotion to a physically calibrated search.** The single-channel Kerr exterior and the oscillator-bath algebra reproduce. The 16E catalog is usable as a conditional phenomenological bank. Its phase convention, wall physics, and universal modal-instability claim need narrower wording.

## Verdicts

| Claim | Verdict | Independent evidence |
|---|---|---|
| T1 edge-mode wall | **QUALIFIED** | Correct passive, causal oscillator transfer, with sampled KMS/FDT. Compatibility of the continuum bath with the finite Paper II state space remains an assumption. |
| T2 Kerr exterior | **CONFIRMED** | Eight independent QNMs including an overtone. Ten scattering comparisons at the two remnant spins. No provenance problem found. |
| T3 wall matching and stability | **QUALIFIED** | Delay, phase convention, Ohmic window and all sampled gain flags reproduce. The uniform gain condition differs from a complex pole test. |
| T4 echo template | **QUALIFIED** | Strict JSON and correct detector-frame conversion. The bank supports conditional injections. The phase basis and symmetric-source amplitudes are model inputs. |
| T5 non-uniqueness | **QUALIFIED** | The non-identification conclusion is exact under the stated kinematic and Gibbs hypotheses. The exact Ohmic continuum witnesses do not establish a finite projected gravitational model. |
| M1 gapped walls | **QUALIFIED** | Uniform gain-screen failure is exact within the near-horizon loop. Representative catalog poles grow. The every-threshold modal claim remains open. |
| M2 Boltzmann modulus | **CONFIRMED** | The full-axis bounded-causal obstruction follows from Jensen's formula. The thermal-Ohmic difference reaches 0.13825572. |
| Hygiene | **QUALIFIED** | 49 upstream tests, 21 Lean declarations, 8 live Lean mutations. The full upstream suite missed two of five deliberately corrupted data fields. |

## Findings and severities

| Claim | Severity | Finding |
|---|---|---|
| T1 | VERIFIED_PASS | The boundary variation, retarded sign, passivity and Cayley transform agree with the action. |
| T1 | VERIFIED_PASS | Independent quadrature agrees with the Drude and Ohmic formulas, and positive oscillator occupations reproduce KMS and FDT on both sides of corotation. |
| T1 | MAJOR | A continuum oscillator reservoir and unbounded Ohmic spectra are model inputs. Commuting with the cost projector does not furnish the projected finite wall Hilbert space or a normalized coupling to the gravitational field. |
| T1 | MINOR | The sampled Wightman checks omit zero detuning. The current numerical expression divides by zero there. Its correct limit is finite for these samples. |
| T2 | VERIFIED_PASS | All seven reported fundamentals reproduce. An independent first overtone passes the same gate. |
| T2 | VERIFIED_PASS | Ten remnant scattering checks, eight small-frequency comparisons, and both quoted peak amplifications agree at the documented scales. |
| T2 | VERIFIED_PASS | Complex reflection and transmission coefficients agree in the specified angular channel and common basis. |
| T2 | MINOR | The printed Huang–Li Starobinsky term fails the flux identity. The audit accepts the BCP form used by 16E and makes no inference about the formula used for Huang–Li's numerical plots. |
| T2 | OPEN | The audit's double-precision scattering solver tests conservation at its own numerical precision. It does not certify 16E's high-precision error bound across its entire grid. |
| T3 | VERIFIED_PASS | Independent detector-frame fits give 0.298982777 s and 0.698536096 s, and phase agrees to about 2.4e-6 rad in the chosen basis. |
| T3 | VERIFIED_PASS | The Ohmic real-axis gain windows and all 112 gain/status labels reproduce. |
| T3 | MAJOR | A flux normalization fixes magnitudes. A local Kerr master-field map is needed to set the wall boundary condition and physical phase. The Schwarzschild phase comparison uses different couplings if it holds the wall coefficient fixed. |
| M1 | VERIFIED_PASS | Any positive dissipative gap overlapping the superradiant interval gives gain above one in the adopted cavity. Selected catalog gaps have growing complex poles. |
| M1 | MAJOR | A real-axis gain violation and the existing rational theorem do not imply a growing mode for every positive threshold at fixed epsilon. |
| M1 | OPEN | Complex mode existence for arbitrary narrow gaps and a fixed physical matching surface remains undetermined. |
| T4 | VERIFIED_PASS | The template parses as strict JSON, has 112 sets and 7 caveats, retains the numerical payload from the intermediate commit, and converts every non-null delay consistently. |
| T4 | MINOR | The detector-frame mass is a product of marginal medians. The labeled 90% delay ranges are fixed-redshift rectangular envelopes of marginal intervals, without joint 90% coverage. |
| T4 | OPEN | No calibrated false-alarm rate, injection recovery, or predictive strain amplitude follows from the catalog. |
| T5 | VERIFIED_PASS | In a preserved Gibbs sector, scaling a nonzero projected force changes its spectral weight while detailed balance and the sector support survive. No Paper II equality fixing that normalization was found. |
| T5 | VERIFIED_PASS | Exact degree-zero covariance and holomorphy make the impedance constant. Reality and passivity give one real gamma for the stated real diagonal model. |
| T5 | MAJOR | The exact Ohmic witnesses are continuum walls, and a regular boundary density alone does not specify a general positive-real impedance in the presence of allowed reactive terms. |
| T5 | MINOR | The signed-superradiance Lean example proves identities for negative values and separately asserts positivity of unrelated positive constants. The actual oscillator Wightman formula has the correct sign. |
| T5 | OPEN | The projected Kerr force operator, coupling, redshift of bath frequencies, and matching surface are undetermined. |
| M2 | VERIFIED_PASS | A nonzero bounded causal amplitude cannot have the exact Boltzmann modulus over the whole axis. |
| M2 | VERIFIED_PASS | The independent subtracted Hilbert transform gives a maximum absolute modulus difference of 0.13825572 at absolute detuning over temperature 4.62254. |
| M2 | MINOR | The causal thermal-Ohmic model is an alternative modulus. The dispersive construction of Oshita, Wang and Afshordi supplies a model-specific phase, distinct from their modulus-only detailed-balance argument. |
| Hygiene | VERIFIED_PASS | Both ancestry chains exclude the quarantined ancestor. All 45 pinned tracked files agree with the supplied mirror, which also has nine logs. |
| Hygiene | VERIFIED_PASS | Clean archive pytest replay passes all 49 tests, with zero failures, skips and warnings. Original 300-dpi/Arial tests pass and all six PNGs were inspected. |
| Hygiene | VERIFIED_PASS | Pure Init Lean 4.36.0 checks 21 declarations, approved axioms only, zero warnings and zero sorry, and rejects all 8 single mutations. |
| Hygiene | MINOR | Three live data mutations were caught. Corrupting an underlying Kerr grid row and a stored detector-frame remnant mass independently left the full suite green. |

**Severity tally** 0 CRITICAL, 4 MAJOR, 6 MINOR, 16 VERIFIED_PASS, 4 OPEN. These count the audit findings above. They are independent of 16E's own severity table.

## T1. Retarded oscillator wall

Completing the square gives the wall bath Hamiltonian
`H_b = sum [(p_n^2 + nu_n^2 (q_n + c_n X/nu_n^2)^2)/2]`.
For `exp(-izt)`, solve `(nu_n^2 - z^2) q_n = -c_n X` at Im z > 0. The lower endpoint of the bulk spatial integration gives a boundary contribution `+X' delta X`. Consequently,
`X' = Lambda X` with `Lambda = sum c_n^2 [1/nu_n^2 - 1/(nu_n^2-z^2)]`.
The counterterm subtracts the static spring. With `J(nu) = (pi/2) sum (c_n^2/nu_n) delta(nu-nu_n)` and even `g(nu) = J(|nu|)/|nu|`, the result is
`Z(z) = i Lambda/z = (i/pi) integral g(nu)/(z-nu) dnu`.
The integral is interpreted symmetrically or with its high-frequency constant subtracted. The Poisson kernel makes Re Z nonnegative in the upper half plane. At real frequency the real part is g and the imaginary part its subtracted principal value. This is a causal effective boundary response. Infinite Ohmic tails are continuum idealizations with a subtraction.

At the wall write `X = a exp(-ik(r*-r*w)) + b exp(+ik(r*-r*w))`. Then `ik(b-a)=Lambda(a+b)`, including the sign of the inner endpoint. Hence `b/a = (1-Z)/(1+Z)` and `|b/a| <= 1` for passive Z. Re-referencing both amplitudes at zero tortoise coordinate multiplies this ratio by `exp(-2ik r*w)`. Throughout, k is the corotating frequency. Wall passivity refers to energy defined by the corotating generator.

For positive nu, a thermal oscillator gives `G> = 2 J(nu)(1+n_B)` and `G< = 2 J(nu)n_B`. At negative k the two weights exchange. This gives positive Wightman functions, `G< = exp(-k/T) G>` and `G>-G< = 2 k Re Z`. At zero k the two weights approach `2 T g(0)` when g is continuous. The audit's Ohmic and Drude samples at four signed frequencies had real UHP positivity, absolute KK error at most 3.5e-9 with a finite PV integration interval, and KMS/FDT errors at floating-point roundoff. This independently checks two families. Positivity and stationarity of the stipulated oscillator reservoir give the analytic argument for the other two. Fourteen passing test sets do not establish a coincident real-frequency continuum in a finite sector.

## T2. Exterior

The independent implementation starts from `Delta R'' + (s+1) Delta' R' + V R = 0`. Its QNM coordinate is `x=(r-r+)/(r-r-)`, with radial prefactor `exp(i omega r) x^p (1-x)^q`, `p=-s-i(2r+ omega-am)/(r+-r-)`, `q=1+2s-2i omega`. Substitution gives the tridiagonal coefficient problem
`x(1-x)^2 f''+(P0+P1 x+P2 x^2)f'+(Q0+Q1 x)f=0`.
The angular separation uses a spin-weighted spherical harmonic spectral projection. A backwards continued fraction and its first inversion find the fundamental and the first overtone. All eight references reproduce within relative error 9.23e-8, and the seven common frequencies agree with 16E within 6e-16 absolute. The first overtone at spin 0.75 is `0.546963533089-0.237357372250 i`. The high-spin fundamental at 0.9 is `0.671614272132-0.064869235876 i`. Page-level sources are in [sources.md](sources.md).

For real-frequency scattering, the audit solves the raw spin-minus-two radial equation by DOP853 from horizon Frobenius and infinity asymptotic boundary series, matching by Wronskians at a finite radius. A separate incoming-infinity integration gives the reflection flux as a cross-check. 16E uses its own high-precision Taylor stepping. At the ten test frequencies, the independent signed-greybody factors agree within 1.6e-8 absolute. Infinity and horizon flux defects in the audit are at most 3.0e-8 and 4.1e-10 respectively. Reflection and transmission phases require the same tortoise origin and flux basis. The numerical checks used both incident directions. Replaying six points with the pinned 16E high-precision implementation gives absolute flux residuals at most 5.3e-20. That replay is a separate reproducibility check.

| M omega | Gamma at a=0.69 | Gamma at a=0.79 |
|---:|---:|---:|
| 0.12 | -0.0000178391 | -0.0000249793 |
| 0.23 | -0.0003970058 | -0.0005754456 |
| 0.31 | -0.0015407335 | -0.0024199988 |
| 0.44 | 0.0192751838 | -0.0105539259 |
| 0.60 | 0.9335699935 | 0.6698679969 |

On the superradiant side the signed absorption Gamma is negative and the horizon-side `|R_bh|^2 = 1-Gamma`. Peak amplification is 0.273209% at spin 0.7 and 6.420069% at spin 0.9. Low-frequency benchmarks are the leading asymptotic BCP values at 0.0025, 0.005, 0.01 and 0.02. Their relative discrepancy grows with frequency as expected. The spectrum and greybody outputs are in [audit_results.json](audit_results.json).

The Track 16E pinned import graph stays within its own package and scientific/system libraries. There is no exact Kerr-source blob overlap with the two prohibited lineages and no quarantine ancestry. The reviewed Track 16E solver is a Taylor/Frobenius radial implementation with Leaver's recurrence and the BCP flux normalization. The audit solver was written from published equations before opening that implementation. This audit checks recorded lineage, source and imports. Authorship history outside the repository remains unobservable. See [verification.json](verification.json).

## T3 and M1. Matching and stability

The signed flux amplitudes can be used as effective ports in a specified basis. Multiplying the incident and outgoing horizon amplitudes by frequency-dependent factors p_in and p_out requires multiplying the wall reflection by p_out/p_in and the barrier reflection by p_in/p_out. Their product stays invariant. Transmission and the incident source must transform as their corresponding output and input ports. The sign splice `sgn(k) R_bh` removes the numerical phase jump in 16E's convention. Implementing the resulting phenomenological wall as a local metric or real master-field boundary condition takes a transformation at the surface and a specified force coupling. Maggio et al.'s Detweiler wall conditions illustrate this distinction. A Regge–Wheeler wall with unchanged numerical Z models a different coupling unless the factors are applied. Therefore greybody agreement does not calibrate a physical phase; the benchmark below is a reproduction in 16E's stated basis.

| Event | Detector mass plug-in | Geometric delay | Fitted delay | Fitted phase |
|---|---:|---:|---:|---:|
| GW150914 | 68.779 solar masses | 0.296227489 s | 0.298982777 s | +0.2506555 rad |
| GW190519_153544 | 145.440 solar masses | 0.692435084 s | 0.698536096 s | +2.2976218 rad |

At epsilon = 1e-80 and Ohmic gamma = 0.1, the geometric part is twice the absolute wall tortoise radius. The fit adds 8.13320 M and 8.51664 M via the independently integrated transmission and the specified prompt spectrum. The mass, spin and redshift come from [GWTC-1 Table III, PDF p. 12](https://arxiv.org/pdf/1811.12907v3#page=12) and [GWTC-2 Table VI, PDF p. 27](https://arxiv.org/pdf/2010.14527v3#page=27). The translation factor gives `d phase_n/d delay_n=-m Omega_H` holding the wall, basis and source fixed. Independent fits at epsilon = 1e-40 and 1e-80 satisfy it to below 4e-14 rad because the translation was factored out before optimizing. The 16E scan reports a finite-fit residual of 7.5e-6 rad across 1e-5 to 1e-90.

Writing `s=max |R_bh|`, the strict uniform gain screen for a constant Ohmic wall gives `(s-1)/(s+1) < gamma < (s+1)/(s-1)`. The audit obtains the following open intervals. Endpoints mark marginal gain.

| Event | Peak frequency M omega | s | gamma lower | gamma upper |
|---|---:|---:|---:|---:|
| GW150914 | 0.360553 | 1.001174552 | 0.000586931 | 1703.7774 |
| GW190519_153544 | 0.446910 | 1.005318844 | 0.00265237 | 377.02 |

All 24 amplification-flagged rows, all 8 zero-echo controls and all 80 rows that passed the screen agree with independent sampling. The worst A/B gain in the injection subset is under 0.961. Family C approaches unit gain as k approaches zero from below. Its finite evaluated maximum below unity is a sampled result. Positive absorption also imposes an upper pointwise bound on g when using the rational reflectivity floor. Dissipation can be too large to impedance-match.

**Exact M1 scope.** For a passive sharp gap, Re Z vanishes on `-nu_th < k < 0`, so the wall has exactly unit reflection modulus there. In the overlap with `0 < omega < m Omega_H`, the spin-2 signed transmitted flux is negative. The near-horizon loop has gain above one on an open interval for every positive threshold. This rules out the *uniform gain screen*. A cavity pole must additionally satisfy `1-L(omega)=0` after complex continuation. At fixed epsilon the phase can miss the narrow gain interval. The large-cavity limit at a fixed nonzero gap differs from letting the gap shrink at fixed radius.

Complex outgoing-wave solves in the same effective convention find growing poles for gaps 0.05 and 0.2 and for a fully reflecting Ohmic example. At gap 0.05 and epsilon = 1e-80, examples are `M omega = 0.35910694 + 1.26133e-6 i` and `0.44581838 + 5.12571e-6 i`. At epsilon = 1e-10 the same gap produces growth of about 7.03e-6 and 3.03e-5 per M. The narrow-gap GW150914 probe at epsilon = 1e-80 and threshold 1e-6 has peak gain above one. Its sampled in-gap phase is about -3.12 to -0.20 rad with no phase match on that interval. This does not exclude every complex pole. The audit therefore treats 16E's “unstable_ergoregion” label as a conservative gain flag, with growing modes demonstrated separately on representative cases.

## T4. Template and Wave 17 admissibility

A strict parse rejects duplicate keys and non-finite constants. Each row has three entries, consistent mass-unit conversion, and an explicit status. The scalar echoes are fits to a tapered source through a chosen transfer. The taper and the assumed relation between the observer strain and the horizon-bound pulse enter the phase and amplitude. Keep all four catalog epsilons conditional on a wall interpretation. Use the 64 robust-gain Ohmic and Drude rows for the primary injection study. Keep the 16 thermal-Ohmic rows as separate threshold-sensitive probes. Use the eight matched-impedance rows as no-echo controls. Exclude the 24 gain-flagged rows from stationary echo hypotheses.

The time and phase may serve as modeled correlations after specifying the field and source. For calibrated observational inference, use joint remnant draws and measure false alarms with the full search pipeline near merger. The prior published echo p-values did not reproduce for GW190519, 0.041 versus 0.151. Echo evidence remains inconclusive. Exact wording and the family table are in [wave17_handoff.md](wave17_handoff.md).

## T5. Paper II and Lean witnesses

The Paper II manuscript states a total-state occupation budget. Its mask bounds intermediate-state cost. It does not equate occupation cost to Kerr-frequency transition energies. Even a gapped cost eigenvalue spectrum and an independently specified sector-preserving generator can have different transition spectra. The exact finite-sector argument uses a fixed sector projector P, thermal generator K that preserves the sector, and a nonzero projected force F=PFP. Replacing F by uF scales every Wightman spectral weight by u², keeps the projector and Gibbs state, and preserves the KMS ratio. A symmetry acting linearly on F is also preserved by scalar rescaling. Extra dynamical relations could disallow the rescaling. No such Kerr normalization is supplied by the read-only cost, corner/clock and gluing passages reviewed. This is a kinematic non-identification argument, independent of making an oscillator continuum obey the finite count.

The Lean witnesses at gamma 1/2 and 1/3 are passive rational Cayley transforms with reflection 1/3 and 1/2. The separate KMS theorem gives the same ratio for either nonzero spectral weight. Neither theorem embeds those continua in the Paper II Hilbert space. The correctly signed rational superradiant sample has q=3, signed spectral density -2 and Wightman pair (1,3), so `(1-q)G>=-2` and `G<=qG>`. The archived Lean sample's equations instead use unsigned +2 in the numerator together with negative Wightman values.

A holomorphic impedance with `Z(lambda z)=Z(z)` for all lambda>0 satisfies `z Z'(z)=0`. Within the specified real diagonal channel this implies one real gamma greater than or equal to zero. Scale covariance is an additional assumption on the impedance. Exact nonzero Ohmic response also needs a scale-free continuum idealization, or an effective frequency band for finite cutoff. In a general retarded wall, even supplying the regular dissipative density is insufficient until fixing allowed analytic reactive terms. For instance, adding `-i b z` with b>0 preserves boundary Re Z on the real axis and upper-half-plane positive reality, while changing R. The wall coupling, field normalization and matching surface are part of the extra input.

## M2. Full-axis obstruction

A stable passive causal reflection transfer is bounded by unity and holomorphic in the upper half plane in its physical port convention. For a nonzero such transfer, map a point where the transfer is nonzero to the center of the disk. Jensen's formula bounds the angular mean of the log modulus below by its value at that interior point. Fatou's lemma yields integrability of the negative boundary log modulus against the Poisson weight. That weight is comparable to `1/(1+k^2)` for a fixed interior point. For the Boltzmann amplitude modulus, the weighted negative log integral on [-B,B] is `log(1+B^2)/(2 T_H)`. It diverges. This proves the exact, all-frequency exclusion for passive causal transfer. A finite-band fit can alter the high-frequency tail and the phase while satisfying this necessary condition. The bound does not decide whether a specific finite-band microphysical construction exists.

Independent principal-value quadrature gives a discrepancy 0.13825572 for the thermal-Ohmic gamma=1 alternative, near `|k|=4.62254 T_H`. This comparison evaluates the modulus with the dispersive term retained. The original dispersive scattering model presents a phase through its complex coefficient even though the detailed-balance modulus alone leaves it free. [Oshita, Wang and Afshordi, Eqs. (2.14)–(2.19)](https://arxiv.org/pdf/1905.00464v3#page=6).

## Reproduction and gate impact

- Archive the exact 16E folder with `git archive 7ae8031a5e100f925038c4944a8cf8ba3e92a8ed -- exploratory/wave16_track16e_kerr_wall_response`. Extract outside the git worktree. From this audit folder use `python3 reproduce.py /path/to/extracted/16E`. The audit code imports only its own exterior implementation. Run `python3 verify_snapshot.py /path/to/16E-mirror` for clean upstream pytest, Lean and five file mutations. Use the thread caps in the common addendum.
- The baseline isolated Track 16E run returned 49 passed, 0 failed, 0 skipped and 0 warnings. Lean 4.36.0 admitted 21 theorems with no imports beyond implicit Init, zero warnings and zero sorry. The only observed axioms were propext, Classical.choice, and Quot.sound. Eight counterfactual changes failed compilation.
- The mutation replay caught changes to the QNM relative error, thermal discrepancy and an epsilon scan phase. A replacement greybody field at row 20 of the a=0.79 grid and a replacement detector mass in the echo file were missed. All five probes changed one file in a disposable archive and restored the original bytes.
- Definition-of-Done Gate 4 advances through validation of a model-family response and the independent Kerr exterior. A physical projected wall and unique normalized matching remain open. Gate 5 receives a conditional injection bank and a causality exclusion. It remains open pending a derived response and calibrated observable.
- Handoff files are [wave17_handoff.md](wave17_handoff.md), [audit_results.json](audit_results.json) and [verification.json](verification.json). Work was local with zero remote spend, no push, and no PR.

## Honest Open Limits

A full complex pole or contour search at finite wall radius for arbitrary positive gaps remains open. The present poles are for the near-horizon single-channel effective convention. A local canonical wall matching and retarded port map at the physical surface remain to be derived, in particular close to the superradiant threshold. Only s=-2, ell=m=2 was integrated, so other modes, spin posterior coverage, and nonlinear stability remain open. The scattering and fit convergence checks supply numerical accuracy estimates without validated error enclosures. Detector calibration and promotion to a predictive echo waveform require a source and physical wall model beyond the illustrated symmetric closure. The Paper II causal-diamond projector enters as a regulator or bootstrap truncation and does not supply the missing wall dynamics.
