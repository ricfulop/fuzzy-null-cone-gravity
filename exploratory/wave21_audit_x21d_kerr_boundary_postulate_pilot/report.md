# Audit X21D: Kerr boundary-postulate pilot (Track 21D)

**Label.** POSTULATED-extension throughout. Nothing here is a derived Paper II or Paper I prediction, and nothing here earns derived Gate 5 credit. Paper II's occupation-budget projector is not Paper I's nonlinear regulator, and neither supplies any wall law tested here.

**Audited.** Branch `research/wave21-track21d-kerr-boundary-postulate-pilot-2026-12-03`, pre-registration `ef0db239a3c4f70b442590cbb686d7515d62755a`, results `66f69d9fe779cd58a206de319a5c539edddf229b` (gpt-6.2-sol). Auditor: claude-opus-5.5, own code in this folder, base `35f67a9`.

**Verdict line.** STOP confirmed and the scoped KILL of the echo line supported, but STOP was predetermined (PASS unreachable) and P-FN converts to an exact energy reflectivity 1/2 that clears the gain gate yet sits 8.5x above the published GW250114 bound.

**Severity tally (this audit).** CRITICAL 0, MAJOR 2, MINOR 2, VERIFIED_PASS 7, OPEN 5.

## Verdicts per required task

| Task | Verdict | Key numbers |
|---|---|---|
| (a) Pre-registration | CLEAN; PASS classes unreachable by construction; UNDETERMINED reclassification: none | `prereg_21d.json` byte-identical at `ef0db23` and `66f69d9`; `66f69d9` adds 17 files and changes none |
| (b) Candidate list | COMPLETE | 25 arXiv IDs checked; every parameter-free proposal is lossless ($\lvert R\rvert=1$, fails like P-D) or a total absorber ($R=0$, like P-M) |
| (c) Screen and certificates | CONFIRMED | 68 members, 168 samples each; 0 count differences; max margin difference $4.4\times10^{-16}$; 0 surrogate mismatches over 8,064 rows and 9,072 aggregates |
| (d) P-FN (Probe 4) | PASS-CONVERTED | energy reflectivity $\lvert\beta\rvert=1/2$ exactly; max margin $-0.497340577962024$; envelope margin $-0.497340577712024$ |
| (e) Multiplicity and testability | VERIFIED, conservative by a factor 6; testability: NO with public event files; exclusion already published | $\alpha_{\rm loc}=3/160000$, $z=4.122$; floor 53,333 windows; a 4,096 s file holds 12,800 or 2,432 windows |
| (f) Overall | STOP; echo line: KILL (scoped) | Gate 5: no movement |

## Findings

| ID | Label | Claim | Finding |
|---|---|---|---|
| F1 | MAJOR | Outcome classes | PASS classes need quantitative well-posedness at a Brown–York ratio near $10^{-80}$; no candidate can supply it, and 21D's code emits only FAIL or UNDETERMINED. STOP was fixed before the look. |
| F2 | MAJOR | Testability | 2610.12429 bounds a constant reflectivity at the 21D wall location for GW250114 ($\lvert R_s\rvert<0.059$, 90%); 21D called the GW250114 floor unknown without citing it. |
| F3 | MINOR | Multiplicity | Charging all six postulates is conservative by a factor 6 for a data-blind theory screen. |
| F4 | MINOR | Candidate list | The FIDO tidal-response family (2012.10842), which contains P-FN, and Terashima's dissipation estimate (2506.20462) are not cited. Neither is parameter-free. |
| V1 | VERIFIED_PASS | Pre-registration integrity | Frozen file unchanged; results commit only adds files. |
| V2 | VERIFIED_PASS | Screen | All 68 members re-screened with independent code; zero count differences. |
| V3 | VERIFIED_PASS | Certificates | P-B bound and integrability, P-AQ Schur, P-II positive-real, $\lvert\Delta R\rvert\le4\Lambda A$. |
| V4 | VERIFIED_PASS | P-FN diagnostic | The diagnostic margin equals the flux-converted margin (auditor computation). |
| V5 | VERIFIED_PASS | Multiplicity arithmetic | $27/(10000\cdot8\cdot6\cdot3)=3/160000$; floors 53,333 and 370. |
| V6 | VERIFIED_PASS | Hygiene | 13 tests, Lean 11 theorems and 3 live mutations, fresh-archive rerun byte-identical, mirror identical. |
| V7 | VERIFIED_PASS | Input provenance | All nine inherited inputs match their source commits byte for byte. |
| O1 | OPEN | Well-posedness | No quantitative initial-boundary-value estimate exists for any candidate at the wall. |
| O2 | OPEN | Whole-band certification | Gains exist only at sampled frequencies; whole-band passes need a certified Teukolsky gain enclosure. |
| O3 | OPEN | Probe 4 promotion | The FN flux identity is the auditor's own derivation and needs a cross-family check. |
| O4 | OPEN | GW250114 bound transfer | The published bound assumes a constant, mode-diagonal reflectivity; the FN law is antilinear and mixes $\ell$. |
| O5 | OPEN | Bulk strain | Availability of hours of coincident strain around GW250114 was not checked. |

### Severity per 21D claim

| 21D claim | Audit severity | Note |
|---|---|---|
| Overall STOP, zero PASS | VERIFIED_PASS, with F1 | Literal consequence of the frozen GO rule; predetermined (F1). |
| P-M FAIL ($R=0$) | VERIFIED_PASS | Exact zero echo. |
| P-D FAIL, margin $+0.00532$ | VERIFIED_PASS | $+0.005318844075952$ reproduced exactly. |
| P-B UNDETERMINED, 3/3 clear, $-2.81\times10^{-6}$ | VERIFIED_PASS | $-2.8078414\times10^{-6}$; the "impossible at corotation" remark is about the guard, see (c). |
| P-AQ UNDETERMINED, 22/50 clear | VERIFIED_PASS | 22 clear all 168, 28 fail, 12 clear all 21 envelopes. |
| P-II UNDETERMINED, 9/12, $d=0.003$ margin $-6.95\times10^{-4}$ | VERIFIED_PASS | $-6.950269\times10^{-4}$ envelope, $\sigma=\infty$. |
| P-FN UNDETERMINED, $R=1/2$, $-0.497$ | VERIFIED_PASS, with F2 | Flux conversion closes 21D's O4 at the gain level (d); 2610.12429 disfavors $\lvert\beta\rvert=1/2$. |
| V2 disk geometry, $D_{\rm need}=(G-1)/(G+1)$ | VERIFIED_PASS | Weakest witness $9.991054975\times10^{-7}$, largest peak $2.652368271342\times10^{-3}$ as frozen. |
| V3 passivity and causality | VERIFIED_PASS | Certificates below. |
| V4 overlay, $\lvert\Delta R\rvert\le4\Lambda A$ | VERIFIED_PASS | $\lvert Z_b\rvert\le1.5031A$. |
| Multiplicity freeze, floor 53,333 | VERIFIED_PASS, with F3 | Arithmetic exact; accounting conservative. |
| O1–O4 open | VERIFIED_PASS | O4 (flux normalization) is now closed at the gain level by the auditor's computation, pending O3. |
| GW250114 floor "unknown" | MAJOR (F2) | A published exclusion exists at this wall location. |
| Candidate sources | MINOR (F4) | Two relevant omissions, neither parameter-free. |

## (a) Pre-registration integrity and reachability

**Certified.** `inputs/21d_prereg_21d.json` is byte-identical at `ef0db23` and `66f69d9` (`provenance_checks.json`). The diff `ef0db23..66f69d9` adds 17 files (decisions, inputs, report, reproduce, screen, tests, walls, handoff) and modifies none. The six candidates, the screen, the four outcome classes and the GO rule ("GO iff at least one PARAMETER-FIXED-PASS, otherwise STOP") were all frozen before any screen output existed.

**STOP follows literally.** No candidate meets the frozen well-posedness gate, so no PASS class is attainable, so GO is impossible. The Lean theorem `noPassWithoutWellPosedness` encodes the frozen rule and proves that no PASS class can be emitted while `wellPosed = false`. `passUnreachableInCode` proves the same for the rule as coded in 21D's `summarize_candidates`, which assigns `"FAIL" if name == "P-M" or not survives else "UNDETERMINED"` and has no PASS branch at all.

**Were the classes designed so only FAIL or UNDETERMINED was reachable? (F1, MAJOR).** Yes, in effect, though not through tampering. FAMILY-PASS reads "a nonempty pre-frozen parameter region satisfies all full screen gates", and the frozen full gates include `well_posedness`: "Supply an estimate or theorem applicable to the actual Kerr boundary problem at the ~1e-80 Brown–York eigenvalue ratio and yielding control over the relevant response time... A fixed-offset unquantified local Dirichlet theorem or a scalar energy estimate is insufficient." So FAMILY-PASS does require the full Kerr gates, and that requirement was frozen before the look. No such estimate exists in the literature for any boundary law at a Kerr wall:

- An–Anderson give local-in-time well-posedness for Dirichlet data when the Brown–York tensor is Lorentzian (2505.07128), and for conformal-mean-curvature and conformal-volume data (2503.12599, 2507.15567). None of these is quantitative over a round-trip echo time.
- Friedrich–Nagy (CMP 201, 1999, Theorem 8.1) give local existence for their maximally dissipative curvature data, again without a quantitative bound.
- Conformal boundary conditions have growing modes for a round boundary (2310.08648), and the linearized Cauchy problem with conformal data is ill-posed in a cavity (2505.20410).

The PASS classes therefore required new mathematics that a pilot could not produce, and STOP was the only reachable decision. The pre-registration is honest about this: it is conservative in the sense the errata demand, and it states the gate in words. But the STOP carries no information about whether a dissipative wall is physically viable. That information is in the reduced screen, which 21D reports correctly as UNDETERMINED.

**Reclassification.** None. P-M and P-D are decisive FAILs under the frozen definitions. P-B, P-AQ, P-II and P-FN each have at least one member with no guarded failure, and no full pass, so UNDETERMINED is the correct frozen class. The converted P-FN (Probe 4) also stays UNDETERMINED: Lean `pfnConvertedStillUndetermined` evaluates the frozen rule with gain, constraint and flux-map gates met and well-posedness open.

## (b) Completeness of the candidate list

I searched with alphaXiv for timelike-boundary and reflectivity proposals at a near-horizon Kerr surface. All 25 arXiv IDs cited in this report were verified through alphaXiv, by full text, by a search hit with title and abstract, or by an ID-title match in the reference list of an alphaXiv full text. `literature.tsv` records the route for each.

| Proposal | Parameter-free? | Screen outcome if added |
|---|---|---|
| Dirichlet / brick wall / perfectly reflecting ECO (Cardoso–Pani review 1904.05363; Maggio et al. 1807.08840) | Yes | $\lvert R\rvert=1$: fails like P-D (ergoregion instability; 1807.08840 criterion $\lvert R\rvert^2>1/(1+Z)$) |
| Neumann / Robin metric data, conformal data (2310.08648, 2505.20410, 2503.12599, 2507.15567, 2512.10930, 1805.11559) | Yes for the pure conditions | Conservative (no flux), $\lvert R\rvert=1$: fails like P-D; conformal data also have growing modes |
| Membrane paradigm with BH viscosity (2006.14628) | Yes | $R=0$: no echo, like P-M |
| Boltzmann reflectivity (1905.00464, 1905.00446, 2001.11642) | No ($\gamma$ and phase free) | Already P-B |
| Area quantization (1902.10164, 2112.10109) | No (line widths, spacing law) | Already P-AQ |
| FIDO tidal response (Chen–Wang–Chen 2012.10842) | No (Love number $\eta$ free) | Contains P-FN exactly: $\lvert R\rvert=\lvert\beta\rvert$ (F4) |
| Stretched-horizon dissipation (Terashima 2506.20462) | No (coupling $c_0$, $P_0$) | Partial reflection with frequency-dependent damping; passes for strong enough damping (F4) |
| BTZ corotating passive wall (2611.30092) | No (wall impedance free); scalar, 2+1 | Not a Kerr spin-2 candidate |
| Echo searches and waveforms (2610.12429, 2105.12313) | Not proposals | Inputs to (d) and (e) |

Three recent search hits are context, not candidates (abstracts only): 2610.13109 argues that a Boltzmann flux reflectivity alone does not define a causal response, consistent with erratum 15 and P-B's regularization; 2611.41157 studies which echoes survive horizon backreaction; 2512.24730 is a model-agnostic LVK echo search.

No parameter-free candidate was missed. The parameter-free proposals in the literature are lossless or totally absorbing, and the frozen controls P-D and P-M already represent both. Every partially reflecting proposal carries at least one free parameter, so a scoped retirement is not undermined by the list. F4 records two omissions that sharpen the picture without changing it.

## (c) Screen and certificates

Own code: `audit_core.py` (moduli, samples, classification, surrogate overlay, frame and flux checks) and `reproduce.py`. Inputs are byte-checked against `inputs/manifest.json`. No 21D code was imported or executed in the audit pipeline (21D's scripts were run only inside throwaway checkouts for hygiene).

**Numerical (reproduced, not certified).**

- All 68 members (P-M 1, P-D 1, P-B 3, P-AQ 50, P-II 12, P-FN 1) on all 168 draw/mode/frequency samples: every guarded count (fails / clears / unresolved) equals 21D's. The largest margin difference is $4.4\times10^{-16}$ (sampled) and $0$ (envelope).
- Envelope clearances (21 pairs) agree for every member.
- Surrogate overlay at $\Lambda\in\{0,1,10^{60},10^{66}\}$: 6,048 lead rows and 2,016 stress rows from X19E (8,064) and 252 distinct points and 2,268 aggregates per $\Lambda$ from 20E (9,072): 0 mismatches across 68 members.
- Per-candidate: P-D worst $G\lvert R\rvert-1=+0.005318844075952$; P-B worst $-2.8078414\times10^{-6}$, 3/3 clear, 0 envelopes; P-AQ 22 clear, 28 fail, 12 envelope-clear, margins $-0.13439$ to $+0.00532$; P-II 9 clear, 3 fail, 6 envelope-clear, margins $-0.17747$ to $+0.00341$, with $d=0.003,\sigma=\infty$ envelope margin $-6.950269\times10^{-4}$; P-FN $-0.497340577962024$.
- Band monotonicity behind every envelope (all members, all pairs, grid check): holds.
- Barrier and peak inputs: the 21 pair peaks and 168 sample gains come from X19E's MST data (`track19e_response.csv.gz`, `kerr_gains_own.json`), byte-identical to commits `84b24ac` and `427b03c`; frequencies and spins pass the $\Omega_H$, $\kappa_H$ and $\omega=f\,m\Omega_H$ route checks to $10^{-12}$.

**Certified (exact or rigorous, conditional on the tabulated gains).**

- Disk geometry: $G\lvert R\rvert\le1\iff\lvert Z-Z_\star\rvert\le\rho$ with $D_{\rm need}=(G-1)/(G+1)$ (Lean `cayleyDifference` gives the Cayley difference identity used in the overlay).
- P-B: the quadrature equals the closed form $A_B(x)=32\log(1+x^2/1024)+2x\arctan(32/x)$ to $10^{-25}$ at every sample, and $A_B(x)\ge\pi x-x^2/32\ge3x-x^2/32$ (minimum slack $3.2\times10^{-30}$). Erratum 15: $\int_0^\infty\log\lvert R_B\rvert\,dx/(1+x^2)=-14.078$ is finite, so the regularized modulus is admissible, while the exact Boltzmann modulus $e^{-\pi x}$ gives a divergent integral ($-43.40$ already at cutoff $10^6$, growing as $\log$).
- P-AQ: each notch factor $(s+inh)/(s+wh+inh)$ is Schur on $\operatorname{Re}s\ge0$ (Lean `notchSchur`).
- P-II: the first-order law $\partial_uF+\sigma F=\sigma d\,v$ is positive-real; with $y=x/\sigma$, $\lvert R\rvert^2=((1-d)^2+y^2)/((1+d)^2+y^2)<1$.
- $\lvert\Delta R\rvert\le4\Lambda A$: the triangle-line Hilbert transform peaks at $f(1/\sqrt2)=1.762747$, so $\lvert Z_b\rvert\le\sqrt{1+(2f/\pi)^2}\,A=1.5031A\le2A$, and the Cayley difference gives $\lvert\Delta R\rvert\le2\lvert\Delta Z\rvert\le4\Lambda A$ (Lean `bathConstant` checks $4f^2\le3\pi^2$ with rational bounds).

**Note on P-B near corotation.** 21D says a whole-band P-B certificate is impossible at corotation. That is true for a guarded sampled certificate, because $G\to1$ and $\lvert R_B\rvert\to1$ as $x\to0$, so the guard $5\times10^{-10}$ cannot be beaten. It is not a physical obstruction: at the near-corotation samples $(G^2-1)/x\le0.135$, far below the attenuation slope $2\pi$. A certified slope enclosure for $G$ would close it (O2).

## (d) Probe 4: P-FN flux conversion (auditor computation)

**Status.** This is my computation, labeled POSTULATED-extension. It needs its own cross-family check before promotion (O3). Cost: well under 1 CPU core-hour of the 12-hour cap.

**Is P-FN parameter-fixed?** Formally yes: the frozen definition counts parameters "fixed by the postulate", and 21D fixed $(\alpha_{\rm FN},\beta_{\rm FN})=(0,1/2)$ before screening. Physically no: Friedrich–Nagy Eq. (7.14) reads $q=-\Psi_4+\alpha\Psi_0+\beta\bar\Psi_0$, admissible (maximally dissipative) for $\lvert\alpha\rvert+\lvert\beta\rvert\le1$ (Eq. 7.15; Lean `fnDissipative`), a continuous two-complex-parameter family. 21D's own prereg says "Friedrich–Nagy does not select it." No principle selects an element: $\beta=0$ gives no echo, $\lvert\beta\rvert=1$ is the lossless mirror that fails, and the equivalent FIDO law of 2012.10842 ties the reflectivity to a free Love number.

**Conversion.** For a homogeneous perturbation ($\delta q=0$, $\alpha=0$) the condition is $\Psi_4^{\rm FN}=\beta\,\overline{\Psi_0^{\rm FN}}$ in the boundary-adapted frame with $e_0$ the ZAMO normal and $e_3=\sqrt{\Delta/\Sigma}\,\partial_r$, $l,k=(e_0\pm e_3)/\sqrt2$. The step to the Kinnersley tetrad is a boost with $c_1^2=2\Sigma/\Delta$ plus a spin rotation by $\chi=\arctan(a\cos\theta/r)$, so

$$\Psi_4^{K}=\beta\left(\frac{\Delta}{2\Sigma}\right)^2 e^{-4i\chi}\,\overline{\Psi_0^{K}} .$$

With the Teukolsky horizon flux prefactors (2012.10842 Eqs. 125–126), whose ratio is 16, the reflected-to-incident energy-flux ratio at the wall is

$$\frac{F_{\rm out}}{F_{\rm in}}=\lvert\beta\rvert^2$$

exactly, for every $\omega$, every $m$ and any $\ell$-mixing, because $e^{-4i\chi}$ and complex conjugation act unitarily on the angular data (Lean `fluxConstant`: $(64/4)(1/4)^2=1$). It is the CWC FIDO law with $\lvert R_{\rm CWC}\rvert=\lvert\beta\rvert$.

**Numerical checks.** On all 168 samples at the 21D wall:

- the frame boost matches $c_1^2\Delta/(2\Sigma)=1$ to $1.1\times10^{-82}$ at $\cos\theta\in\{0,0.5,0.9,1\}$ for all seven draws, and the tilt of the frame is below $7.4\times10^{-42}$;
- two independent forms of the Teukolsky–Starobinsky constant $\lvert C\rvert^2$ agree to $8.6\times10^{-41}$.

**Result: PASS-CONVERTED (gain gate).** With energy reflectivity $1/2$, the worst sampled margin is $G\cdot\tfrac12-1=-0.497340577962024$ and the guarded envelope margin is $-0.497340577712024$, identical to 21D's diagnostic. 21D's reduced $R=1/2$ was the right number for the right reason. The family passes the sampled gain gate for $\lvert\alpha\rvert+\lvert\beta\rvert\le0.99471$ on these remnants and for $\le0.6482$ for any Kerr spin (138% maximum amplification, a literature input; Lean `pfnClearsAnyKerr`).

**Why the conversion matters.** If $\beta$ were read as $\lvert\Psi_4/\Psi_0\rvert$ of the Teukolsky radial functions, the implied energy reflectivity would be $4\beta/\lvert\sigma\rvert$ with $\sigma$ from 2105.12313 Eq. 52. That ranges over $[0.0956,\,1.88\times10^{6}]$ on the band and fails badly (Figure 1b). The flux normalization is not cosmetic.

**What remains.** P-FN stays UNDETERMINED under the frozen rules: the quantitative well-posedness gate (O1) and a whole-band gain certificate (O2) are open. Converting removes 21D's O4 at the gain level only.

![Figure 1. a, inherited X19E amplitude gains (median and mass-high draws). b, P-FN energy reflectivity: flux-converted value 1/2 (black) against the psi4-only misreading (dashed) and the gain limit.](fig_probe4_fn_conversion.png)

## (e) Multiplicity and practical testability

**Certified arithmetic.** $27/(10000\cdot8\cdot6\cdot3)=3/160000=1.875\times10^{-5}$, one-sided $z=4.122$. With zero exceedances in $N$ independent windows, $p=1/(N+1)$, and the least $N$ reaching the threshold is 53,333 (Lean `floorFrozenLocal`). Without multiplicity the floor is 370 (`floorSingleWindow`).

**Accounting (F3, MINOR).** Charging every postulate and every event is valid Bonferroni and safe. It is conservative for this design, because the gain screen is data-blind: only postulates that survive it would ever be tested. Charging one surviving postulate gives 8,888 windows; a single joint statistic over three events gives 2,962. I would keep the eight program slots.

**Data needed per event at the frozen threshold.** With 0.32 s windows (first-echo spacing near 0.3 s) 53,333 windows are 4.74 hours; with the program's $32/19$ s windows they are 24.95 hours. A public 4,096 s event file holds 12,800 or 2,432 such windows (Lean `eventFileShort`). Even the least conservative accounting needs 0.26–1.39 hours.

**Plain answer.** No POSTULATED-extension echo, even one that reached GO, could be tested at the corrected threshold with the public event files. A test would need hours of coincident bulk strain around each event, whose availability for GW250114 I did not check (O5), plus the matched-injection floor the frozen template demands.

**What is already tested (F2, MAJOR).** The opposite question, exclusion, has been answered at this wall location. 2610.12429 searched GW250114 for echoes from a constant flux-normalized reflectivity with walls from $0.1M_f$ to one Planck length (delays 12–300 ms) and found $\lvert R_s\rvert<0.059$ at 90% ($\ln B=-2.9$). The 21D wall sits at proper distance $1.00\,\ell_P$ with round trip $0.265$–$0.279$ s in the source frame and $291$–$296$ ms in the detector frame (detector-frame mass $67.9M_\odot$), inside that range near its upper end. Their injections at $R=0.1$ and $0.2$ reach SNR 6 and 11, so a flux reflectivity of $1/2$ would imply an echo SNR near 27–30 by linear scaling (a rough inference). Taken at face value, $\lvert\beta\rvert=1/2$ is disfavored by a factor $0.5/0.059\approx8.5$. 21D's prereg forbids an upper limit as a detectability proxy, which is right, but the exclusion itself bears on the retirement decision and was not mentioned. Transfer of the bound to the antilinear, $\ell$-mixing FN law is unchecked (O4).

## (f) Overall and decision support

**Overall: STOP** under the frozen rule, scoped as below. Gate 5 has no movement and no derived credit; the echo line remains a conditional falsifier of added postulates at best.

**Recommendation for the echo line: KILL (scoped).**

1. No derived wall law exists: Paper II's present postulates do not fix a Kerr port response (X20E).
2. The parameter-free walls are lossless or absorbing, and both kinds fail (P-D) or give no echo (P-M).
3. The surviving dissipative families are unselected and sit in a range the GW250114 search already disfavors for constant $\lvert R\rvert\gtrsim0.06$ at this wall.
4. A data test at the frozen threshold is out of reach with public event files.

The orchestrator decides; the user decides any retirement.

**Scoped retirement statement.** Retire the derived-echo line in this scope: (i) Paper II's present postulates do not determine a Kerr port response (X20E); (ii) of the six added boundary postulates frozen at ef0db23, none is certifiable as a pass, because the frozen well-posedness gate is open mathematics; the lossless members (P-D and $\lvert R\rvert=1$ limits) fail the gain screen and P-M has no echo. This does not exclude dissipative walls: FN/FIDO walls with $\lvert\beta\rvert\le0.9947$ for these remnants ($\le0.648$ for any Kerr spin) and the clearing P-AQ, P-II and P-B members pass the sampled gain screen. They stay unselected, since no principle fixes their parameters, and constant walls with $\lvert R\rvert$ above about 0.06 at the Planck-length surface are disfavored by the published GW250114 analysis. The retirement is reopenable by a derived boundary law.

**What it does not exclude.** It does not exclude:

- partially reflecting walls in general;
- walls with $\lvert R\rvert\lesssim0.06$;
- frequency-dependent walls whose reflectivity is small in the GW250114 band;
- any wall at a location other than the one-Planck-length cylinder;
- a future derived boundary law from Paper II.

**HOLD alternative (one computation).** Upper-half-plane mode stability for Kerr with $\Psi_4=\beta\bar\Psi_0$ at the 21D wall, $\lvert\beta\rvert\le1/2$, for the 21 draw/mode pairs. This is a small-gain argument in the complex frequency plane, done with an MST or Leaver quasinormal-mode search that includes the antilinear $m\leftrightarrow-m$ coupling.

- Cost: about 1–3 CPU-days locally.
- Chance of success: about 70–80% for linear mode stability, since $\lvert\beta\rvert G\le0.77$ even at the universal 138% bound (my estimate).
- What it would not do: meet the frozen quantitative well-posedness gate, select $\beta$, or earn Gate 5 credit. Also, $\beta=1/2$ is already disfavored by GW250114.

I do not recommend HOLD.

## Hygiene of the audited deliverable (Probe 7)

Recorded in `hygiene_21d.json`, produced by `hygiene_21d.py` in a throwaway clone and a fresh `git archive` of `66f69d9` in the session scratchpad:

- pytest: 13 passed.
- Lean `Freeze21D.lean`: 11 theorems, 0 warnings, no `sorry` or `native_decide`, axioms $\subseteq$ {propext}. All three of 21D's live mutations break compilation.
- `reproduce.py` from the fresh archive: exit 0, `screen_21d.json` and `wave22_handoff.json` byte-identical.
- Field mutations: the STOP verdict, P-AQ's outcome class and the P-FN margin were each caught (1 failed, 12 passed), with bytes restored and the clone clean afterwards.
- Ancestry: `35f67a9` is an ancestor of `66f69d9` and of this audit's HEAD, and `ef0db23` is an ancestor of `66f69d9`. None of `c3c4dca`, `a0a5f68` or `417c8be` is an ancestor of either.
- 21D mirror: `diff -r` is empty.
- Control bytes: 0 in 16 text files.
- No strain-like files, no network or GWOSC code, and handoff `strain_data_opened: false`.

## Lean: exactly what it covers

`AuditX21D.lean` uses Lean 4.36.0 with pure Init. It has 18 theorems, 0 warnings, no `sorry` and no `native_decide`. The decide-only theorems use no axioms; the `grind` theorems use {propext, Classical.choice, Quot.sound}.

**Covered:**

1. 21D's coded outcome rule cannot emit a PASS class, and the frozen rule cannot emit one without well-posedness. Converted P-FN stays UNDETERMINED.
2. The window floors 53,333, 8,888, 2,962 and 370, and the event-file window counts.
3. Rational gain-gate inequalities for reflectivity 1/2: against the guarded peak, and against any gain with $G^2\le2.38$, taken as a hypothesis.
4. Algebra behind the certificates: the Cayley difference, Schur notch, Blaschke factor, FN dissipativity, the flux constant, and $4f^2\le3\pi^2$ with rational hypotheses.

**Not covered:** Kerr gains, Teukolsky or spheroidal numerics, the tetrad boost, transcendental functions, and the Einstein initial-boundary value problem.

**Live mutations.** Each of these breaks compilation and is checked in `test_audit_x21d.py`:

- $53333\to53332$;
- 21D's rule returning FAMILY-PASS;
- the peak bound raised above 2;
- the Blaschke hypothesis flipped;
- P-FN's well-posedness flag set true.

## Reproduction

Run from this folder with the thread caps:

- `python3 -B stage_inputs.py` copies the inputs from git and checks their provenance.
- `python3 -B reproduce.py` writes `audit_results.json`, `probe4_rows.json`, `wave22_audit_handoff.json` and the figure. It takes about 55 s.
- `python3 -B hygiene_21d.py <scratch>` needs a clone at `66f69d9` in `<scratch>/clone21d`.
- `python3 -B -m pytest -p no:cacheprovider -W error -v` runs the tests: 39 passed, 0 failed, 0 skipped, 0 warnings. They cover hygiene, headline numbers, stratified recomputation, two key-input mutations, a mutation of every handoff leaf, and the five Lean mutations.

The FN paper was read from a local download recorded in `downloads_manifest.json`, which gives the URL and sha256; the file is not redistributed.

## Honest Open Limits

- **POSTULATED-extension.** Every pass in this audit is a sampled gain-gate pass on 168 archived frequencies with a numerical guard. A whole-band certificate needs a certified Teukolsky gain enclosure (O2).
- **POSTULATED-extension.** The FN-to-flux identity $F_{\rm out}/F_{\rm in}=\lvert\beta\rvert^2$ is my derivation. Its numerical checks cover the frame and the Teukolsky–Starobinsky constant, not an independent time-domain evolution. It needs a cross-family check before promotion (O3).
- **POSTULATED-extension.** No candidate has a quantitative well-posedness estimate at the wall, and the converted P-FN remains UNDETERMINED (O1). The mode-stability computation proposed for HOLD would not supply one.
- **POSTULATED-extension.** The GW250114 exclusion is read from 2610.12429, not recomputed. Its transfer to an antilinear, $\ell$-mixing reflection law and its template systematics are unchecked (O4). The SNR 27–30 figure is a linear-scaling inference.
- **POSTULATED-extension.** Bulk strain availability around GW250114 was not checked, and no strain was opened (O5).
- **POSTULATED-extension.** Candidate-list completeness rests on an alphaXiv search of 25 verified IDs, not an exhaustive survey. A parameter-free partially reflecting proposal outside it would reopen (b).
- **POSTULATED-extension.** Nothing here gives derived Gate 5 credit or touches the papers. The PASS / HOLD / KILL line is a recommendation.
