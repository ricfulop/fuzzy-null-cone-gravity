# Wave 16 Audit X16F | Independent audit of Track 16F

**Recommendation: HOLD.** 16F's phantom-crossing preference with spectral CMB likelihoods reproduces (Q = 12.88 DES-SN5YR, 7.22 Pantheon+), and its calibration holds against an exact-in-dark-energy null (3.14σ and 2.19σ at the least favourable tested null). It rests on A_L = 1, however: freeing the lensing amplitude cuts Q to 5.39 and 2.06. The GW150914 echo rank 0.0032 is an artefact of gating only the on-source window (calibrated p = 0.27). Tally: 0 CRITICAL, 4 MAJOR, 5 MINOR, 11 VERIFIED_PASS, 3 OPEN. No Definition-of-Done gate closes, and the binding errata below must be applied before any Wave 17 reuse.

Auditor: claude-opus-5.5 (xhigh), cross-family with respect to 16F's author. Audited commit
`39e51fae62d53faf9dab2fea2c41ace140b1a04e`, read only through `git show` and `git archive`.
All code here is independent; 16F's code ran only inside a temporary archive extraction (Probe 5).

## Verdicts

| Question | Verdict | Key numbers |
|---|---|---|
| (a) Phantom preference | **SURVIVES** at 16F's baseline (A_L = 1); **WEAKENS** with A_L free | Q = 12.883 / 7.220 (16F 12.843 / 7.197). Nonlinear-in-dark-energy calibration at the Λ corner: p = 0.00085 (3.14σ, MC 3.01–3.32σ) and 0.0141 (2.19σ). TT + low-ℓ: 9.42 / 4.73 (≈2.6σ / 1.6σ). A_L free (fitted 1.17–1.23): 5.39 / 2.06 (≈1.8σ / 0.8σ). No CMB: 1.68 / 0.07 |
| (b) GW150914 echo rank 0.0032 | **ARTEFACT** | Gate-matched slide p = 0.267 (95% interval over 19 independent windows 0.09–0.51); gate after whitening 0.727; lines notched 0.595; no gate 0.720; IMR-subtracted 0.635. The resolution limit with 32 s of data is p = 0.05. |
| GW190519_153544 echo | INCONCLUSIVE (no gate artefact) | Gate-matched p = 0.074 against nominal 0.067; resolution limit 0.11 (8 windows); IMR peak 77–80 ms after the rounded GPS (A03); IMR subtraction removes only 32% of merger power |

### Severity tally

**0 CRITICAL · 4 MAJOR · 5 MINOR · 11 VERIFIED_PASS · 3 OPEN.**

| ID | Severity | Finding |
|---|---|---|
| A01 | MAJOR | GW150914 echo rank 0.0032 is a gate-exchangeability artefact: raw strain is gated on-source only, so the gate's line leakage (L1 331.25 Hz at 4,724× median PSD) inflates the on-source statistic by about +9. With a gate-matched background p = 0.267; every exchangeable variant gives p > 0.2. |
| A02 | MAJOR | Dossier echo entries: the GW150914 entry omits the gate caveat (gate-matched p is 84× the nominal p), and both entries set p ≤ 0.0027, which 32 s of data cannot reach (floors 0.05 and 0.11). |
| A03 | MAJOR | Echo time origin: delays and gate centre are measured from the GWOSC GPS, which is rounded to 0.1 s. The IMR peak lies 77–80 ms (64–86 ms across mass scales) later for GW190519_153544, against a ±26 ms search half-width, so no GW190519 template could align its own three-pulse train with the merger. For GW150914 the offset is 16–23 ms (L1 to H1; 16–25 ms across the three mass scales): the search is skewed but still covers them. |
| A04 | MINOR | Phantom z ranges quote Monte Carlo point estimates; 16F's own tabulated intervals take the lower edges to 3.07σ (DES-SN5YR) and 2.20σ (Pantheon+). |
| A05 | MINOR | The BAO z = 0.934 dossier entry has no frozen ΛCDM prediction, so its residual threshold cannot be evaluated from the dossier. |
| A06 | MINOR | The GW190519 dossier entry omits the gate caveat. Immaterial: the gate-matched p is 1.12× the nominal p. |
| A07 | MINOR | 16F's `slide_5percent` Lean theorem is correct but not sharp: denominators 4096 and 4099 also compile. |
| A08 | MINOR | Two of seven input mutations survive 16F's tests: the ungated GW150914 statistic (the number that exposes A01) and the BAO data sha256 (only its format is checked). |
| A09 | MAJOR | The spectral phantom preference depends on the Planck lensing anomaly, which 16F's robustness grid did not vary. With A_L free (fitted 1.17–1.23) Q falls from 12.88 to 5.39 for DES-SN5YR (≈1.8σ by chi-bar²) and from 7.22 to 2.06 for Pantheon+ (≈0.8σ). The high-ℓ share of DES Q falls from 7.75 to 2.67. |
| V01 | VERIFIED_PASS | Echo replication: on-source 30.96156579749892 / 16.32123561880871 to 7e-15 and rank 12/4096 from an independent filter. |
| V02 | VERIFIED_PASS | Spectral refit with an independent wrapper: Q = 12.883 (DES-SN5YR) and 7.220 (Pantheon+), against 16F's 12.843 and 7.197; optima agree to 0.003 in (w₀, wₐ). |
| V03 | VERIFIED_PASS | plik-lite v22 provenance: reference log-likelihoods match planck-lite-py to 1e-12; SimAll units verified (−2 ln L = 396.13). |
| V04 | VERIFIED_PASS | No double counting: no compressed block alongside the spectra; the components sum to Q. |
| V05 | VERIFIED_PASS | 16F's CAMB order (dark energy before the θ_MC solve) is correct. |
| V06 | VERIFIED_PASS | The restoration (1.68 → 10.80 → 12.88 DES-SN5YR; 0.07 → 5.68 → 7.22 Pantheon+) is the CMB's early-universe distance calibration, reproduced with this audit's own compression. |
| V07 | VERIFIED_PASS | 16F's tangent calibration: the nonlinear-in-dark-energy calibration gives a supremum p of 0.00085 (3.14σ) and 0.0141 (2.19σ) at the Λ corner, within Monte Carlo error of 16F's lower ends. The emulator matches exact re-profiles to 0.024 in χ². |
| V08 | VERIFIED_PASS | Dossier: strict JSON; five entries, all phenomenological; values, the crossing redshifts, Euclid distances and the DESI DR2/DR3 scaling match. |
| V09 | VERIFIED_PASS | Hygiene: 16F's pytest gives 10 passed, 0 skipped from a clean archive; Lean 0 warnings, axioms allowed; 5 of 7 input mutations killed. |
| V10 | VERIFIED_PASS | Ancestry: neither 39e51fa, 6cc111e nor this HEAD descends from c3c4dca, a0a5f68 or 417c8be. |
| V11 | VERIFIED_PASS | 16F's robustness numbers reproduce. TT + low-ℓ gives Q = 9.415 / 4.731 (16F 9.388 / 4.712). The tight box leaves Q unchanged (12.883). At 1.4× CAMB accuracy Q = 12.719 (16F 12.717). |
| O01 | OPEN | 4,096 s strain was unobtainable (160 probes, 0 files), so there is no long-data background. |
| O02 | OPEN | Composite-null calibration is linear in nuisances and sampled at five null points; there is no MCMC and no CamSpec or ACT. |
| O03 | OPEN | The A_L dependence (A09) was not tested with Planck PR4 likelihoods, ACT DR6 or the Planck lensing reconstruction, which measures A_L directly. |

## Probe 1 | GW150914 echo rank 0.0032, tested to destruction

**Replication (numerical).** An independent filter (`echo_core.py`) written from 16F's report reproduces 16F's
on-source statistics exactly: 30.96156579749892 gated and 16.32123561880871 ungated (absolute differences
7e-15), and the rank 12/4096 (p = 13/4097 = 0.003173). Two definitions had to be matched for this:
the wall distance uses the source-frame mass, and 16F's slides use the series gated only at the true merger.

**Why the rank is small: the gate is not applied to the background.** 16F zeroes the raw strain for
|t| < 0.12 s around the event and ramps back over 0.12 s (sin² taper). The on-source statistic is computed
on that gated series. The 4,096 slide anchors (−12 to −3 s and 3 to 11 s) sit in ungated data. The on-source
and background statistics therefore come from different filters. The two are exchangeable only if every
anchor receives the same gate. With that gate-matched background:

| Gate domain (GW150914, 14,760 pairs) | On-source | Background median / 95% / 99% | p (gate-matched) | p (16F construction) |
|---|---:|---:|---:|---:|
| Raw strain (16F) | 30.96 | 27.49 / 38.08 / 43.60 | 0.267 | 0.0030 |
| 20 Hz high-passed | 30.89 | 27.40 / 37.94 / 43.46 | 0.266 | 0.0032 |
| Whitened, then gated | 16.12 | 18.01 / 24.75 / 28.11 | 0.727 | 0.744 |
| Lines notched, then gated | 17.66 | 18.44 / 25.21 / 28.71 | 0.595 | 0.564 |
| No gate | 16.32 | 18.17 / 25.13 / 28.44 (ungated) | 0.720 | — |

Gating raw strain raises the median background statistic by +9.12. Gating after whitening changes it
by −0.18, and gating after notching by +0.21. The excess comes from narrow spectral lines inside the
116–496 Hz template band. L1 has 331.25 Hz at 4,724× the local median PSD, plus 180, 300 and 306.25 Hz.
H1 has 332 Hz (1,398×), 120 and 180 Hz. Truncating colored strain with a 0.12 s ramp spreads line power
across the template band near the gate edges. The gated argmax is template 4 (about 300 Hz) at 0.298 s after
the event GPS, and L1 carries 24.24 of the 30.96. Without the gate, after whitening or after notching, the argmax
moves to 0.279 s and the two detectors contribute comparably (H1 7.1–7.6, L1 8.8–10.5). Among the
34 coincident off-source controls, 7 exceed the on-source value under raw gate-matched gating
(16F also reported that 2 of its 13 adjacent controls exceed its slide cutoff).

**Gate widths (numerical).** Seven geometries (inner/ramp, s): 0.03/0.03, 0.06/0.06, 0.12/0.06, 0.12/0.12 (16F),
0.18/0.06, 0.06/0.18 and 0.20/0.10. With gate-matched backgrounds the raw-strain p is 0.26–0.49 and the
whitened p is 0.71–0.84. The raw on-source statistic varies from 21.4 to 41.5 with the gate geometry,
while the whitened statistic stays at 14.0–16.3. No width gives p < 0.25.

**Merger leakage with an independent waveform (numerical).** IMRPhenomXPHM (lalsuite 7.26.1,
lalsimulation 6.2.0) at the GWTC-1 medians and three mass scales (0.95, 1.00, 1.05) was fitted per detector
(amplitude, phase, arrival time within ±120 ms) and subtracted. **GW150914.** The fits reach SNR 19.9–20.6 in H1 and 13.6–14.2 in L1, with arrival times 16–25 ms after the event GPS. They remove 86% of the in-band power within ±30 ms of each detector's fitted peak (116.7 → 16.0–16.7). After subtraction the ungated statistic is 17.02–17.09, with p = 0.631–0.637. The gated statistic is unchanged at 30.96, with gate-matched p = 0.266. The 0.12 s gate already removes the merger, so the gated excess is not merger leakage; it is line leakage at the gate edges, as shown above.

**GW190519_153544.** The fits reach SNR 9.2–9.4 in H1 and 11.4–11.6 in L1, at 64–86 ms after the GPS. They remove only 32% of the in-band merger power (59.7 → 39.2–40.8). The ungated p moves from 0.131 to 0.058–0.073, and the gate-matched p stays at 0.074. This subtraction is not clean enough to separate residual merger power from an echo, so the GW190519 arm stays INCONCLUSIVE.

**Independent trials and look-elsewhere (certified arithmetic + numerical count).** One anchor's footprint
(earliest search start to the end of the longest three-pulse template, plus the lag range) is 0.929 s
for GW150914 and 2.230 s for GW190519. The off-source span therefore holds 19 and 8 non-overlapping windows
per detector. The 4,096 or 14,760 slides reuse these few seconds of noise, so the resolvable p is bounded
below by 1/(N+1): 0.05 and 0.11. The Lean file proves that every attainable rank with N = 19 exceeds 0.0027,
and that reaching 0.0027 needs N ≥ 370 (sharp: N = 369 fails). With 0.93 s footprints that is at least 344 s of
clean data per detector. The two-event Sidak correction of 16F's nominal minimum (13/4097) is
106353/16785409 = 0.00634 (certified). Applied to the calibrated minimum (GW190519, 0.074) it gives 0.143.

**Long data (OPEN).** The 4,096 s GWOSC files could not be obtained. Ten URLs (GWOSC event API, GWOSC archive and the OSDF director, for both detectors and both events) were range-probed repeatedly (`long_strain_attempts.json`). There were 160 probes in 16 rounds between 03:53 and 05:18 UTC on 2026-12-03: 87 got no response within 30 s, 60 returned HTTP 500, 9 HTTP 503 and 4 HTTP 307. No file was obtained. The gwosc.org URLs gave no response within 30 s or HTTP 503; the OSDF director gave HTTP 500, or a 307 redirect that did not resolve. The background-from-days
test therefore could not run, and the calibrated p above is limited by 32 s of data. Its central value
does not depend on long data: the on-source sits at the 73rd percentile of the gate-matched background.

**Time origin (finding).** GWOSC quotes the event GPS to 0.1 s (1126259462.4 and 1242315362.3). The fitted
IMR peaks lie 16–23 ms (GW150914) and 77–80 ms (GW190519) later. 16F measures echo delays and the gate
centre from the rounded GPS with a ±26 ms search half-width. For GW150914 the search is skewed but still covers
the intended delays. For GW190519 the bank's delays are offset by about three search half-widths from the
intended values.

**Literature, page-level (numerical comparison).**
- Abedi, Dykaar and Afshordi, arXiv:1612.00266v2. They quote GW150914 alone at p = 0.11 (1.6σ) and the
  combined events at p = 0.011 (2.5σ) (Table I, p. 4; text p. 5). The predicted GW150914 delay is
  0.2925 ± 0.0092 s (Table II, p. 4). Their background used 32 s with overlapping intervals.
- Westerweck et al., arXiv:1712.09966v3. With the original priors they find GW150914 at p = 0.199 (16 s) and
  0.238 (32 s), and 0.705 / 0.365 with widened priors. The combination gives 0.020 / 0.032 (Table I, p. 7).
  They note "a few tens" of independent background samples (p. 8). Enforcing the phase flip removes
  the peak (p. 9, Fig. 11).
- Nielsen et al., arXiv:1811.04904v2. They find ln B = −1.81 for GW150914 (Table II, p. 5) and rule out
  echo amplitudes of about 0.2 and larger (p. 5).
- LVK GWTC-2 tests of GR, arXiv:2010.14529v3. Sec. VII B, Table X (p. 22) gives log₁₀ B = −0.57 for GW150914
  and −0.10 for GW190519; there is no evidence for echoes.

The gate-matched p = 0.27 agrees with every independent analysis above. The nominal 0.0032 was below
even ADA's single-event 0.11, which was itself not reproduced.

**Relay item (Track 16E delays, numerical).** Track 16E's `echo_template.json` (6cc111e, read with `git show`) lists 56 parameter sets per event: 40 valid, 12 unstable_ergoregion and 4 without an echo, so 80 valid sets in all.

- **16E delays.** Its valid Planck-wall (ε = 1e-80) first-echo delays are 0.2975–0.3015 s for GW150914 and 0.6950–0.7059 s for GW190519_153544.
- **GW150914 match.** 16F's gated GW150914 argmax, 0.298 s after the event GPS, falls inside that range. This holds by construction: the range lies inside 16F's searched window (0.224–0.381 s), and both models put the wall at one Planck length.
- **Measured from the IMR peak.** From the fitted H1 IMR peak the argmax is at 0.275 s, 23–27 ms short of the 16E delays. Every exchangeable variant peaks at 0.279 s after GPS (0.256 s after the IMR peak), 42–46 ms short.
- **GW190519.** The argmax is 0.684 s after GPS (0.606 s after the IMR peak), outside the 16E range.
- **Trials.** Restricting a bank to the 80 valid sets would define a new statistic. It would not change a trials factor. The binding limits stay the 19 and 8 independent windows and the two-event look-elsewhere factor.

The delay coincidence is therefore not evidence. The JSON's status note reads "derived family of templates, not a prediction; parameters are free (see caveats)". Its caveats, quoted verbatim as the relay requires:
  - "The edge-mode model gives a family; every listed parameter is free. No Paper II principle fixes it."
  - "Echo phases are locked to the delay: phase_n = phase_n0 + 2 n m Omega_H rstar_w (mod 2 pi), i.e. d phase_n / d delay_n = -m Omega_H (about -0.40 rad/M for GW150914, -0.49 rad/M for GW190519). rstar_w = (2 r+/(r+ - r-)) ln(epsilon) + O(1), so the phase is free unless ln(epsilon) is known to better than about 0.5, or the delay is measured to better than about 2 M."
  - "Absolute phases and O(1-10) M delay offsets depend on which master field the edge modes couple to (Teukolsky vs Regge-Wheeler at a = 0: phase differences of 0.9-2.0 rad, delay offsets 0.8-8 M); the rms ratios |h_n|/|h0| agree to 1e-8 (data/convention_check.json)."
  - "Amplitudes use the symmetric-source closure; a different horizon-going source changes them."
  - "Parameter sets with status unstable_ergoregion have sup |R_bh R_w| > 1 on the superradiant band: the stationary echo template is not a physical late-time signal there."
  - "Spin and mass are GWTC medians; leading_delay_s_90_range propagates the 90% intervals into 2|rstar_w| only."
  - "Echo evidence in LIGO data is inconclusive (published p-values do not reproduce: 0.041 vs 0.151 for GW190519); this template does not claim a detection."

**Verdict (b): ARTEFACT.** The calibrated single-event p is 0.27 (95% interval over 19 independent windows
0.09–0.51) with 16F's own raw-strain gate, and 0.6–0.7 for any exchangeable conditioning. The 0.0032 is a
property of the background construction, not of the data.

## Probe 2 | Spectral CMB refit and calibration

**Independent likelihood (numerical).** `cosmo_like.py` reads plik-lite v22 (613 bins: TT 215, TE 199, EE 199)
from Cobaya's distribution. It uses the two low-ℓ TT bins of planck-lite-py and the native SimAll low-ℓ EE
table, with its own DESI DR2 BAO and SN wrappers. Spectra come from CAMB 2.0.5 with PPF dark energy,
mν = 0.06 eV and N_eff = 3.044. The plik-lite reference log-likelihoods match planck-lite-py's published
values to about 1e-12: −291.33481235418, −101.58123068722 and −293.95586501795. The SimAll table is a
natural-log likelihood on a D_ℓ grid in μK², with absolute −2 ln L = 396.13 at τ = 0.0544 against Planck's
lowE value of about 396. A_planck carries the 1 ± 0.0025 prior and divides every CMB block, as in 16F.

**A parameterization trap (fixed here; 16F is correct).** CAMB solves H0 from cosmomc_theta inside
`set_cosmology` using the dark-energy model current at that moment. My first draft set the dark energy
afterwards, which turns 100θ_MC into a ΛCDM-equivalent H0 proxy. The profile χ² is unaffected, but a
compressed (θ, ω_b, ω_c) prior would not be. All results below use the corrected order. 16F's `cosmo.py`
assigns `DarkEnergy` before `set_cosmology`.

**Primary fits (numerical).**

| | DES-SN5YR (audit) | DES-SN5YR (16F) | Pantheon+ (audit) | Pantheon+ (16F) |
|---|---:|---:|---:|---:|
| χ² ΛCDM | 2267.155 | 2267.123 | 2023.383 | 2023.350 |
| χ² CPL | 2247.735 | 2247.739 | 2014.624 | 2014.620 |
| χ² non-phantom | 2260.618 | 2260.582 | 2021.843 | 2021.816 |
| Q | **12.883** | 12.843 | **7.220** | 7.197 |
| CPL (w₀, wₐ) | (−0.758, −0.821) | (−0.758, −0.818) | (−0.845, −0.566) | (−0.846, −0.563) |
| non-phantom (w₀, wₐ) | (−0.923, −0.077) | (−0.923, −0.077) | (−0.961, −0.039) | (−0.961, −0.039) |

Both non-phantom optima lie on the face w₀ + wₐ = −1. Q by component (non-phantom minus CPL) for DES
is high-ℓ 7.75, BAO 3.01, SN 2.32, low-ℓ TT −0.84, low-ℓ EE 0.57 and calibration 0.06. For Pantheon+ it is high-ℓ 5.68,
BAO 1.64, SN 0.05, low-ℓ TT −0.61, low-ℓ EE 0.42 and calibration 0.05. At 1.4× CAMB accuracy DES-SN5YR gives Q = 12.719, a shift of −0.164 (16F: 12.717, shift −0.126) (VERIFIED_PASS).

**No double counting (verified by code read and numerically).** 16F's likelihood pieces are high-ℓ, low-ℓ TT,
low-ℓ EE, BAO, SN, optional RSD and calibration. No compressed Planck block appears alongside the spectra,
and the components sum to the totals. My wrapper has no compressed block and reproduces 16F's Q to 0.04.

**Why the spectra "restore" Q (numerical).** Three BAO+SN refits separate the pieces (`cosmo_compressed.py`,
late-time distances and r_d from CAMB with the dark energy set first):

| Prior added to DESI DR2 BAO + SN | DES-SN5YR Q | Pantheon+ Q | Wave 15 |
|---|---:|---:|---:|
| ω_b from BBN only (0.02218 ± 0.00055), no CMB | 1.677 | 0.071 | 1.64 / 0.07 |
| Three-number compression of this audit's spectral likelihood | 10.796 | 5.680 | 10.69 / 5.61 |
| Same block, correlations dropped | 11.801 | 6.395 | — |
| Full plik-lite TTTEEE + low-ℓ spectra | 12.883 | 7.220 | — |

The compression is a Fisher fit of my own spectral likelihood onto (ω_b, ω_c, 100θ_MC), with the other
nuisances profiled: 0.022358 ± 0.000149, 0.12014 ± 0.00136 and 1.040863 ± 0.000311, with correlations −0.57, +0.38 and −0.37.
It reproduces Wave 15's compressed and no-CMB values to within 0.11, although it is built from different code.

The mechanism is the early-universe calibration of distances. Without the CMB, the non-phantom fit
moves to ω_c = 0.1070 and 100θ_MC = 1.0318 (DES-SN5YR). These are 9.6σ and 29σ from the values the spectra allow.
That freedom changes r_d and Ω_m enough to mimic the CPL distance shape. With the compressed block, DES Q splits into
5.69 (CMB prior), 3.07 (BAO) and 2.04 (SN). With the full spectra the CMB parts carry 7.54 (DES) and 5.54 (Pantheon+).

So 84% (DES-SN5YR) and 79% (Pantheon+) of the spectral Q comes back through the same three numbers that Wave 15
used. The remaining 2.1 and 1.5 come from spectral information beyond the compression. Wave 15's "collapse"
removed all CMB information, not a compressed approximation of it. The restoration is therefore expected rather than
a double count (VERIFIED_PASS). Dropping the block's correlations moves Q by about one unit, so the
correlations matter at that level.

**Calibration (numerical).** 16F's simulations are Gaussian and linear in (w₀, wₐ) around two null points.
Its own validation found tangent-versus-CAMB χ² deviations of up to 2.5. This audit keeps the seven nuisances
linear (a Jacobian at every node, profiled analytically) but makes the dark-energy dependence exact.

- **Grid.** A 16 × 19 CAMB grid covers w₀ from −1.30 to −0.55 and wₐ from −1.95 to 0.75. Values are exact at the nodes and bicubic between them.
- **Excluded nodes.** CAMB rejects nodes with w₀ + wₐ > −0.02. They are filled by extrapolation and excluded from the fit domains.
- **Simulations.** Each simulated data vector is drawn at a null point. Both profiles are then redone on a fine point set (box and non-phantom polygon). There are 20,000 simulations per null.
- **Emulator accuracy.** The emulator reproduces the exact fits: Q = 12.857 against 12.883 for DES, and 7.215 against 7.220 for Pantheon+.
- **Validation.** Four exact CAMB re-profiles (all nuisances refitted) at off-node points agree with the emulator to within 0.024 in χ². The points are (−0.90, −0.40), (−1.10, 0.35), (−0.80, −0.90) and (−0.95, −0.05); the differences are +0.003, +0.024, +0.012 and −0.009. 16F's tangent model deviated by up to 2.5 over its six offsets.

| Null point (w₀, wₐ) | DES-SN5YR p | z (one-sided) | Pantheon+ p | z (one-sided) |
|---|---:|---:|---:|---:|
| Λ corner (−1, 0) | **0.00085** [0.00046, 0.00130] | **3.14** [3.01, 3.32] | **0.0141** [0.0125, 0.0158] | **2.19** [2.15, 2.24] |
| face w₀+wₐ = −1 (−0.85, −0.15) | 0.00035 | 3.39 | 0.0035 | 2.70 |
| face w₀+wₐ = −1 (−0.70, −0.30) | 0.00020 | 3.54 | 0.0037 | 2.67 |
| face w₀ = −1 (−1, 0.30) | 0.00020 | 3.54 | 0.0031 | 2.74 |
| constrained fit | 0.00040 | 3.35 | 0.0048 | 2.59 |
| chi-bar² at the corner (weights 0.10 / 0.50 / 0.40) | 0.00080 | 3.16 | 0.0143 | 2.19 |

Brackets are 95% Monte Carlo intervals. The emulator grid box is narrower than 16F's wide box. It does not bind:
the simulated CPL optimum reached the grid edge in 0 of 20,000 simulations at the corner, and in at most 62 of
20,000 at the other nulls.

**Result.** The Λ corner is the least favourable tested null for both samples. The supremum p is 0.00085
(3.14σ one-sided) for DES-SN5YR and 0.0141 (2.19σ) for Pantheon+. 16F's tangent ranges are 3.16–3.43σ and
2.22–2.67σ, so their lower ends agree with the nonlinear calibration within Monte Carlo error. The chi-bar² mixture at the
corner's cone angle (0.63 rad for DES) agrees with the simulations. The boundary geometry, not dark-energy nonlinearity,
therefore sets the calibration. *Inference:* the 2.5-χ² tangent deviations do not move p, because Q is a difference
of two profiles that share most of that deviation.

**Grade.** VERIFIED_PASS for 16F's calibration. There is one MINOR: 16F's z range quotes Monte Carlo point estimates,
and its own tabulated intervals put the lower edges at 3.07σ (DES-SN5YR) and 2.20σ (Pantheon+). The DES-SN5YR
interval at the least favourable null stays above 3σ (upper p 0.00130 < 0.00135), but only just.

## Probe 3 | Robustness spot checks (numerical)

Each variant is a full refit with this audit's wrapper. σ for the variants uses the chi-bar² mixture with the baseline corner weights. That mixture matched the simulations at baseline, but it is an approximation for the variants, which were not simulated.

| Variant | DES-SN5YR Q (audit / 16F) | ≈σ | Pantheon+ Q (audit / 16F) | ≈σ |
|---|---:|---:|---:|---:|
| Baseline: TTTEEE + low-ℓ, A_L = 1 | 12.883 / 12.843 | 3.14 (simulated) | 7.220 / 7.197 | 2.19 (simulated) |
| High-ℓ polarization removed (TT + low-ℓ) | 9.415 / 9.388 | 2.60 | 4.731 / 4.712 | 1.63 |
| Tight box w₀ ∈ [−1.2, −0.65], wₐ ∈ [−1.15, 0.55] | 12.883 / 12.843 | 3.15 | inside box (containment) | — |
| A_L free | **5.394** / — | **1.79** | **2.063** / — | **0.79** |
| 1.4× CAMB accuracy | 12.719 / 12.717 | 3.13 | — | — |

- **TT + low-ℓ.** Removing high-ℓ polarization reproduces 16F to 0.03 and moves DES-SN5YR below 3σ, as 16F reported. The tight box contains both wide-box optima for both samples (DES: CPL (−0.758, −0.821), NP (−0.923, −0.077); Pantheon+: (−0.845, −0.566), (−0.961, −0.039)), so the tight-box optima are the same points; the DES refit confirms this to 1e-4.
- **A_L free (new; not in 16F's grid).** Every model nests: the A_L-free χ² is lower for ΛCDM, non-phantom and CPL, and both starts agree to 3e-4. ΛCDM takes A_L = 1.186 (DES) and 1.192 (Pantheon+), the familiar plik lensing excess. The non-phantom model takes the largest value (1.230 / 1.218) and CPL the smallest (1.167 / 1.179). The non-phantom χ² improves by 15.2 against 7.7 for CPL, so Q falls to 5.39 and 2.06. The high-ℓ part of DES Q falls from 7.75 to 2.67, and the BAO and SN parts from 5.33 to 3.42.
- *Inference.* With A_L = 1, part of the phantom preference comes from CPL mimicking the extra lensing smoothing that plik prefers (Ω_m 0.318 against 0.312). Freeing A_L also reopens part of the low-ω_c escape that the CMB otherwise blocks (non-phantom ω_c 0.1160 with A_L free against 0.1169).
- **Grade.** This is a MAJOR robustness finding (A09). It does not show an error in 16F's arithmetic, but every phantom statement must carry it. Whether it persists with Planck PR4 likelihoods, ACT DR6 or the Planck lensing reconstruction (which measures A_L directly) is OPEN.

## Probe 4 | Dossier v1

The dossier is strict RFC-8259 JSON with five entries, all labelled "phenomenological"; no derived claim
is made. `dossier_check.py` derives each finding from the data: 16F's committed fits and echo results, the DESI DR2
files, and this audit's calibrations. The result is 9 VERIFIED_PASS, 4 MINOR and 3 MAJOR (`dossier_check_results.json`).

- **VERIFIED_PASS.**
  - Both w(z) entries equal the committed fits: Q, the crossing redshift (0.4187 and 0.3777) and the accuracy shift.
  - Their Euclid DR1 distances agree with the grid-cell CAMB distances to 2e-5. The CPL/non-phantom split is 0.11–0.17.
  - Their tangent z ranges are consistent with this audit's nonlinear calibration.
  - The BAO z = 0.934 entry matches DESI DR2: D_M/r_d = 21.5756 ± 0.1618. Its DR3 σ of 0.1253 follows the 3/5-year exposure scaling.
  - Both echo entries equal 16F's statistics and ranks.
- **MINOR.**
  - Both z ranges omit their Monte Carlo interval ends.
  - The BAO entry carries no frozen ΛCDM prediction for D_M(0.934)/r_d, so its 3σ residual threshold cannot be evaluated from the dossier alone.
  - The GW190519 entry omits the gate caveat. This is immaterial there: the gate-matched p is 1.12 times the nominal p.
- **MAJOR.**
  - The GW150914 entry records the gated statistic and the nominal rank 0.0032 without the gate caveat. The gate-matched p is 84 times larger.
  - Both echo entries set a familywise threshold of p ≤ 0.0027. The data behind them cannot reach it: the floor is 0.05 for GW150914 and 0.11 for GW190519 with 32 s of data.

As written, the echo statements cannot be falsified or confirmed with the data the dossier names.

## Probe 5 | Hygiene replay of 16F

16F's pytest was run from a clean `git archive` of 39e51fa, with W16F_INPUTS pointing at the audit download
cache. Inputs resolved by sha256 and no network was used. The result was **10 passed, 0 failed, 0 skipped**
under `-p no:cacheprovider -W error` (VERIFIED_PASS).

`Counting.lean` compiles with Lean 4.36.0: 5 theorems, 0 warnings, and axioms within {propext,
Classical.choice, Quot.sound}. 16F's three mutations are killed. Two audit mutations of `slide_5percent`
survive: replacing 4097 by 4096 or by 4099 still compiles. Any constant in [4080, 4099] is equivalent to
k ≤ 203, so the theorem is correct but not sharp in the rank denominator (MINOR).

Seven input mutations were applied to committed result files, each rerun against the tests that should guard it:

| Mutation | Result |
|---|---|
| DES Q 12.843 → 12.50 | killed |
| Pantheon+ CPL χ² + 0.5 (breaks Q bookkeeping) | killed |
| GW150914 gated on-statistic 30.96 → 30.0 | killed |
| echo-GW150914 dossier label → "derived" | killed |
| GW190519 SNR-5 recoveries 59 → 72, fraction left stale | killed |
| GW150914 **ungated** on-statistic 16.32 → 31.0 | **survived**: no test reads the number that exposes the gate artefact (MINOR) |
| DESI DR2 BAO mean sha256 → 64 zeros | **survived**: the hygiene test checks only the hash format (MINOR) |

Ancestry: 39e51fa and this audit's HEAD descend from 35f67a9. Neither they nor the relayed 16E commit
6cc111e descend from c3c4dca, a0a5f68 or 417c8be (`git merge-base --is-ancestor` fails for every pair).

## Certified versus numerical

**Certified (Lean 4.36.0, pure Init, `lean/EchoCounting.lean`).** There are 7 theorems with 0 warnings, 0 sorry and no native_decide.
Axioms are within {propext, Classical.choice, Quot.sound}. All 6 live mutations are killed. The theorems state:
- every attainable rank (k+1)/20 exceeds 0.0027;
- 1/(N+1) ≤ 0.0027 if and only if N ≥ 370, with sharpness witnesses at 369 and 370;
- 0.003173 ≤ 13/4097 < 0.003174;
- 1 − (1−p)² ≤ 2p on [0, 1];
- the exact two-event Sidak value 106353/16785409.

**Numerical.** Everything else is numerical: every χ², Q, p-value, background quantile, gate-inflation
figure and calibration. In particular the calibrated p-values are Monte Carlo or slide estimates with the stated
intervals, and the effective-N intervals assume 19 (or 8) independent windows.

## Binding errata for Waves 17+

These replace erratum B.5 of the Wave 16 common addendum where they conflict.

1. **Echo, GW150914 (withdrawn).** "The Track 16F GW150914 echo rank 0.0032 (12/4096) is an artefact of the
   background construction and is withdrawn. The on-source statistic was computed on raw strain gated at |t| < 0.12 s,
   while the slide anchors were ungated. With the identical gate at every anchor the single-event p is 0.27
   (95% interval over 19 independent windows 0.09–0.51). It is 0.6–0.7 when the gate follows whitening or line
   notching, and 0.72 without a gate. There is no echo evidence for GW150914 in this program."
2. **Echo method.** "Every gated echo statistic must be calibrated against a gate-matched background, in which every
   slide anchor receives the identical gate geometry. Gate only whitened or line-notched strain. Never quote a rank
   from on-source-only gating."
3. **Echo time origin.** "Echo delays and gate centres are measured from the fitted IMR peak in each detector, not
   from the GWOSC event GPS, which is rounded to 0.1 s. The IMR peak lies 16–23 ms (L1 to H1; 16–25 ms across the three mass scales) after it for GW150914 and
   77–80 ms (64–86 ms across mass scales) for GW190519_153544. Track 16F's GW190519 bank, searched within ±26 ms of GPS-referenced
   delays, could not align any template's pulse train with the merger."
4. **Echo trials.** "With 32 s of GWOSC data per detector the smallest resolvable p is 0.05 (GW150914, 19 independent
   windows) and 0.11 (GW190519_153544, 8). Reaching p ≤ 0.0027 requires at least 370 independent windows
   (Lean-certified), which is at least 344 s of clean data per detector for GW150914's footprint. Slide counts
   (4,096, 14,760) are never trials. Echoes remain INCONCLUSIVE for GW190519_153544 (gate-matched p = 0.074,
   two-event Sidak 0.14) and show no evidence for GW150914."
5. **Phantom preference.** "With Planck plik-lite TTTEEE + low-ℓ, DESI DR2 BAO and DES-SN5YR, the profile preference for unrestricted CPL over non-phantom CPL is Q = 12.8–12.9. Calibrated at the least favourable tested null it is p = 0.00085, 3.1σ one-sided (95% MC 3.0–3.3σ). With Pantheon+, Q = 7.2 and p = 0.014 (2.2σ). This is a phenomenological preference for w crossing −1 within CPL. It is not a detection and not evidence of phantom physics, and every statement names its SN sample. It assumes A_L = 1. With the lensing amplitude free (A_L ≈ 1.17–1.23) Q falls to 5.4 (DES-SN5YR, ≈1.8σ) and 2.1 (Pantheon+, ≈0.8σ). With TT + low-ℓ only it falls to 9.4 and 4.7 (≈2.6σ and 1.6σ). Every phantom statement must carry the A_L caveat."
6. **CMB dependence (replaces the B.5 sentence).** "Removing all CMB information from DESI DR2 BAO + SN
   (BBN ω_b only) leaves Q = 1.6–1.7 (DES-SN5YR) and 0.07 (Pantheon+). A three-number (ω_b, ω_c, 100θ_MC)
   compression restores 10.7–10.8 and 5.6–5.7. The full plik-lite spectra give 12.8–12.9 and 7.2.
   The preference is carried by the CMB's early-universe calibration of r_d and the acoustic angle, which
   forbids the low-ω_c, low-θ escape that the non-phantom sector uses without it. Never phrase this as
   'dropping the compressed Planck block'. Say 'removing all CMB information'."
7. **Calibration wording.** "Quote Monte Carlo interval ends with every z, and quote the supremum over tested null
   points as the headline. At the Λ corner DES-SN5YR gives 3.14σ (95% MC 3.01–3.32σ) and Pantheon+ gives 2.19σ
   (2.15–2.24σ). The calibration is exact in (w₀, wₐ), linear in nuisances and sampled at five null points. It is not a global
   composite-null exclusion."
8. **Freezing (unchanged).** "Freezing dark energy is disfavoured relative to unrestricted CPL among the tested
   histories, not excluded."
9. **Dossier v1.** "Before reuse, the echo entries must carry the gate-matched p and the resolution floor, and
   their 0.0027 threshold must be tied to a data volume that can reach it. The BAO z = 0.934 entry must gain a frozen
   ΛCDM prediction. Every dossier statement stays labelled 'phenomenological'."

## Definition-of-Done gates

- **Gate 5 (derived pre-registered falsifiers): stays OPEN (phenomenological only).**
  - *Evidence moved.* The phantom-crossing preference is now independently reproduced with spectral CMB likelihoods.
  - Its calibration is confirmed with an exact-in-dark-energy null.
  - The Wave 15 "CMB-block dependence" is explained as early-universe distance calibration.
  - *Evidence qualified.* The preference assumes A_L = 1. With A_L free it falls to about 1.8σ (DES-SN5YR) and 0.8σ (Pantheon+) (A09).
  - *Evidence removed.* The only small echo p in the program (GW150914, 0.0032) is withdrawn.
  - *Closing condition.* Gate 5 still needs w(z) and a wall reflectivity derived from a stabilized vacuum.
  - *Echo data.* Any echo arm needs ≥ 370 independent windows per detector before it can reach its own threshold.
- **Gate 4 (non-perturbative bridge, Kerr R(ω)): unchanged.** The 16E delay comparison is consistent by construction
  and tests nothing. No echo evidence feeds back into the wall-response programme.
- **Gates 1–3:** not touched by this audit.

## Honest Open Limits

- **Long strain (OPEN).** No 4,096 s GWOSC file could be retrieved during the audit window, so the background
  uses the same 32 s that 16F used. The calibrated echo p-values have wide effective-N intervals
  (0.09–0.51 for GW150914). Their central values, and the artefact verdict, do not depend on long data. A
  background from hours of data, and any statement at p ≤ 0.0027, need at least 370 independent windows per detector.
- **Analysis-variant multiplicity.** The gate domains, gate widths and ringdown mass scales are diagnostics, not a
  planned family. No variant is selected and none is trials-corrected. Every variant gives p > 0.2 for GW150914.
- **A_L (OPEN).** The A_L-free fits were not simulated; their σ uses the baseline chi-bar² weights. PR4
  likelihoods, ACT DR6 and the lensing reconstruction, which could show whether the A_L dependence is a plik
  feature, were not run.
- **GW190519 subtraction.** The IMRPhenomXPHM fit, at the catalog medians with free amplitude, phase and time,
  removes only 32% of GW190519's in-band merger power. A full parameter fit was not attempted.
- **Echo bank.** I replicated and attacked 16F's 18-template bank. I did not build a new bank from 16E's 80 valid
  wall parameter sets. The time-origin finding means that GW190519's searched delays should be re-centred
  on the IMR peak before any reuse.
- **Calibration scope.**
  - The nonlinear calibration is exact in (w₀, wₐ) at the CAMB nodes and bicubic between them, but linear in the seven nuisances.
  - It samples five null points on the non-phantom boundary, not the full composite null.
  - The supremum over those points is the Λ corner. A finer scan could find a slightly larger p.
  - No MCMC chain or Bayes factor was run.
- **Likelihood scope.**
  - Plik-lite is a foreground-marginalized compression of the Planck high-ℓ likelihood.
  - CamSpec, ACT DR6, SPT and the Planck lensing reconstruction were not tested.
  - The DES-SN5YR and Pantheon+ systematics follow their public covariances.
  - Cross-survey covariance between DESI and either SN sample is ignored, as in 16F.
- **CMB block.** The compressed block is this audit's own Fisher compression. It is not the Wave 15 block,
  which was not re-read here; only its Q values are compared.
- **Literature.** The literature comparison is page-level reading of four papers. It is not a reanalysis of their pipelines.
- **What is certified.** Lean certifies only counting facts: the window floor, the 370-window requirement, the
  13/4097 bracket and the Sidak arithmetic. No physics statement here is certified.
- **Gate 5.** Nothing here derives w(z) or a wall reflectivity from a stabilized vacuum. Every cosmology statement is
  phenomenological, and Gate 5 stays OPEN.
