# Wave 16F | Spectral CMB likelihood and near-merger echo calibration

**HOLD for a derived falsifier.** Gate 5 gains a phenomenological spectral-likelihood comparison and an explanation for the historical filter discrepancy. A stabilized vacuum prediction for the relevant observables remains open.

## Verdicts

| Severity | Finding | Verdict |
|---|---|---|
| VERIFIED_PASS | Planck spectrum likelihood reference | The three reference log likelihoods match to better than 1e-9. |
| MAJOR | Non-phantom versus unrestricted CPL | Survives with Plik-lite TTTEEE plus low multipoles. DES-SN5YR gives Q = 12.843, with 3.16–3.43σ across the two tangent nulls and Pantheon+ gives Q = 7.197, with 2.22–2.67σ across the two tangent nulls. |
| MAJOR | Robustness grid | High-ℓ polarization removal puts DES-SN5YR below 3σ under the Λ-corner calibration. For Pantheon+, TT alone can put the result below 2σ under that calibration. SDSS and the tested bounds move these ranges less. |
| VERIFIED_PASS | Historical GW190519 discrepancy | The two historical rank counts reproduce on fixed data and waveform. |
| MAJOR | Near-merger echoes | Inconclusive. The 4,096 asynchronous pairs per event reuse short noise records. |
| MINOR | Sensitivity to phase and arrival lag | 288 actual near-merger injections per event characterize the tested bank at four amplitudes. |
| VERIFIED_PASS | Phenomenological falsifier dossier | The strict JSON contains five conditional statements and forecasting assumptions. |
| VERIFIED_PASS | Integer bookkeeping | Five Lean theorems and three failing live mutations. |
| OPEN | Full CMB and composite-null calibration | Independent CMB systematics, full null simulations and nonlinear posterior chains remain open. |
| OPEN | UV-derived observables | The analysis does not supply a stabilized-vacuum prediction for w(z) or wall reflectivity. |

## Numerical cosmology

In Wave 15, dropping the compressed Planck block reduced the non-phantom versus unrestricted CPL Δχ² from 10.69 to 1.64 (DES-SN5YR) and from 5.61 to 0.07 (Pantheon+). The tables below use angular power spectra instead of those three distance-prior numbers. The new fits also use CAMB distances and the drag horizon, different early-universe nuisances, and model-linked growth. Comparing the absolute size of the change between waves therefore includes these implementation choices.

| Model | DES-SN5YR Δχ² | Pantheon+ Δχ² |
|---|---:|---:|
| ΛCDM | 0.000 | 0.000 |
| Freezing | -5.413 | -1.166 |
| Thawing | -10.182 | -2.817 |
| Non-phantom CPL | -6.541 | -1.534 |
| Unrestricted CPL | -19.384 | -8.730 |

The baseline combines Planck 2018 foreground-marginalized Plik-lite TT/TE/EE, two low-ℓ temperature bands from the reference package and interpolated SimAll low-ℓ EE, with DESI DR2 BAO and one SN Hubble diagram. The primary comparison omits SDSS growth to match the requested BAO-plus-SN refit. Plik-lite acts on binned angular spectra (613 high-ℓ measurements in TTTEEE, 215 in TT). Lensed CAMB spectra enter the likelihood, with a shared amplitude calibration prior 1 ± 0.0025. The standalone Planck CMB-lensing reconstruction, CamSpec, and ACT were outside this comparison. The TT sensitivity arm retains the two low-TT bands and low-EE likelihood. [Planck 2018 spectra and likelihoods](https://doi.org/10.1051/0004-6361/201936386), [Plik-lite data and reference implementation](https://github.com/heatherprince/planck-lite-py/tree/2c0d0f67e59ce781654cf62dd7fb10757b0e60be)

CAMB uses flat geometry, PPF dark-energy perturbations, 0.06 eV summed neutrino mass and N_eff = 3.044. Unrestricted CPL is w(a) = w₀ + wₐ(1−a). Non-phantom CPL enforces w₀ ≥ −1 and w₀ + wₐ ≥ −1 for 0 < a ≤ 1. The thawing family scales w+1 as a⁴/(a+Ωᵣ/Ωₘ) and vanishes towards early times. Freezing evolves a decaying excess density into a residual cosmological constant with a constant rate and a locally declining w+1 today. Freezing is disfavoured among the tested dark-energy histories but remains viable under this study's thresholds. The DES-SN5YR likelihood adds the tabulated diagonal statistical variance to its systematics matrix. Pantheon+ uses zHD > 0.01 and the published full covariance. Both profile a shared additive magnitude. The optional SDSS DR12 arm uses the fσ8 marginal covariance and CAMB's predicted growth amplitude. The data are in each combination as specified, with SDSS and DESI cross-survey covariance unavailable for this check. [DESI DR2](https://doi.org/10.1103/tr6y-kpc6)

### Robustness and calibration

| SN | Planck | SDSS fσ8 | Bounds | Q | Two nulls, one-sided σ |
|---|---|---|---|---:|---:|
| DES-SN5YR | TTTEEE+low | No | wave15 | 12.843 | 3.16–3.43 |
| DES-SN5YR | TTTEEE+low | No | tight | 12.843 | 3.16–3.43 |
| DES-SN5YR | TTTEEE+low | Yes | wave15 | 12.463 | 3.12–3.43 |
| DES-SN5YR | TTTEEE+low | Yes | tight | 12.463 | 3.13–3.43 |
| DES-SN5YR | TT+low | No | wave15 | 9.388 | 2.61–3.05 |
| DES-SN5YR | TT+low | No | tight | 9.388 | 2.61–3.05 |
| DES-SN5YR | TT+low | Yes | wave15 | 9.085 | 2.57–3.00 |
| DES-SN5YR | TT+low | Yes | tight | 9.085 | 2.57–3.00 |
| Pantheon+ | TTTEEE+low | No | wave15 | 7.197 | 2.22–2.67 |
| Pantheon+ | TTTEEE+low | No | tight | 7.197 | 2.23–2.68 |
| Pantheon+ | TTTEEE+low | Yes | wave15 | 6.831 | 2.13–2.61 |
| Pantheon+ | TTTEEE+low | Yes | tight | 6.831 | 2.13–2.61 |
| Pantheon+ | TT+low | No | wave15 | 4.712 | 1.64–2.17 |
| Pantheon+ | TT+low | No | tight | 4.712 | 1.64–2.17 |
| Pantheon+ | TT+low | Yes | wave15 | 4.399 | 1.55–2.10 |
| Pantheon+ | TT+low | Yes | tight | 4.399 | 1.55–2.10 |

Wide bounds are w₀ ∈ [−2, −0.35], wₐ ∈ [−3, 1.5]. Tight bounds are w₀ ∈ [−1.2, −0.65], wₐ ∈ [−1.15, 0.55]. The observed statistic Q is χ²(non-phantom) minus χ²(unrestricted). Each grid cell draws 50,000 Gaussian tangent experiments at the fitted constrained point and at the Λ corner. The cases share a fixed random seed for stable paired sensitivity comparisons. The nuisance directions are profiled before drawing in the two dark-energy coordinates. The two fits within each simulated experiment are metric projections to the respective polygons. The alternative includes all CPL histories in the declared box; the best-fit histories cross w = −1. The test statistic measures improvement over the non-phantom sector. Low-EE likelihood terms are treated locally as signed deviance residuals. The quoted range spans the two null calibrations and uses Φ⁻¹(1−p). The tabulated simulation intervals quantify finite draws under that approximation. A threshold crossing within a simulation interval is marginal.

DES-SN5YR Q = 12.717 at 1.4× CAMB accuracy (shift -0.126). The largest local-versus-direct change in χ² over six validation offsets was 2.509. Pantheon+ Q = 7.100 at 1.4× CAMB accuracy (shift -0.097). The largest local-versus-direct change in χ² over six validation offsets was 2.375. Across grid cells the largest R-hat was 1.00108 and the smallest bulk ESS was 4783 of 5,600 draws. The central fit ordering and the significance calibration have different numerical checks.

The optimization evaluates CAMB and the data objective at each accepted step. A linear residual model proposes the trust step. The freezing polish includes the dependence of H₀ on the acoustic-scale solve and validates the late-time freezing inequality at the accepted point. The posterior diagnostics use four independent rejection streams of 1,400 draws per grid cell for a flat-prior local Gaussian approximation to unrestricted CPL. Rank-normalized folded split R-hat and bulk ESS therefore diagnose draws from the approximation. The profile-fit convergence record consists of step sizes and objective changes. [Rank and folding diagnostics](https://doi.org/10.1214/20-BA1221)

## Numerical echo calibration and replay

The old Wave 14 ranks were nominal and inconclusive. Using the same GW190519 H1/L1 32-second strain, historical waveform, band and window spacing, the Wave 15 setting gives 3/73 = 0.04110 and the Wave 14 setting gives 11/73 = 0.15068. The statistics on source are 18.66848 and 14.28580. At fixed Tukey α = 0.08, changing the PSD scheme alone moves the old p to 8/73 with 2 s Welch segments. Changing the segment length alone moves it to 7/73 with the original PSD scheme. The complete factorial records both directions, including the detailed PSD support choices. Across the original two schemes the tested Tukey taper and sample rounding leave the ranks unchanged. Starting from the Wave 14 settings, changing only the segment length, only edge cropping, only the post-merger PSD exclusion or only arm weighting gives 7/73, 7/73, 9/73 and 12/73, respectively. The shifts interact because each change re-estimates the spectrum.

The new bank uses one proper Planck length at the equator, the prograde photon orbit for the exterior barrier, and the Berti–Cardoso–Will 220 fit for frequency and damping. Each event has 18 templates from three mass scales (0.88, 1.00, 1.12), three benchmark spin offsets (−0.07, 0, +0.07), and either one pulse or a three-pulse train with amplitude ratio 0.55. The center spins are 0.69 (GW150914) and 0.79 (GW190519). The statistic is the maximum summed quadrature powers with a shared arrival-time window, bank maximization and five detector arrival lags within ±10 ms. The primary scan estimates each detector PSD from off-source seconds and gates the merger. This bank is a phenomenological search prescription. [Berti, Cardoso and Will, Table VIII](https://arxiv.org/abs/gr-qc/0512160)

| Event | On statistic gated / ungated | Nominal async / coincident rank | One-second deletion range | Recovery at SNR 5 / 8 / 12 |
|---|---:|---:|---:|---:|
| GW150914 | 30.962 / 16.321 | 0.0032 / 0.0286 | 0.0026–0.0034 | 77.8% / 100.0% / 100.0% |
| GW190519_153544 | 22.916 / 21.276 | 0.0666 / 0.0857 | 0.0570–0.0700 | 81.9% / 100.0% / 100.0% |

Each event has 4,096 distinct asynchronous anchor pairs separated by at least two seconds. The same statistic is also evaluated at coincident off-source control times and at a small number of adjacent control times. Public event-centered 4,096-second HDF5 requests returned HTTP 503. The fallback data-federation requests returned HTTP 500. The 32-second data therefore supply far less independent background than the slide count suggests. GW150914 is particularly conditioning-sensitive: removing the gate nearly halves the statistic, and two of its 13 adjacent control windows exceed the nominal slide cutoff. GW190519 has zero such exceedances among 13 controls. Removal of one-second anchor intervals gives a sensitivity range, with no independent-slide binomial interpretation.

Near-merger injections are added in the actual gated strain via the linear filter response, with random phase, timing jitter and a member of the detector lag grid. Equal noise-weighted SNR per detector is the injection convention. An injection is recovered when the loudest searched candidate passes the nominal 95th background percentile and has a first-arrival error of at most 25 ms. The matched off-source injections use the same protocol over coincident control anchors. The figure's intervals are descriptive phase-draw binomial intervals conditional on the fixed strain and bank. No detector population or waveform mismatch uncertainty is included.

[Near-merger injection recovery](figures/echo_recovery.pdf)

## Certified arithmetic

Lean 4.36.0 with pure Init checks integer positivity and upper bounds for the slide rank, the integer cutoff for 5% at 4,096 slides, the ordering of the two historical rank fractions, and cancellation of the common reference when subtracting two Δχ² values. The signed cancellation theorem uses integers as a bookkeeping identity. The five theorems have zero warnings and zero uses of sorry. The union of printed axioms is propext, Classical.choice, and Quot.sound. All three live mutations fail compilation. The proofs concern arithmetic alone.

## Falsifier dossier and provenance

The five entries in [the strict JSON dossier](falsifier_dossier_v1.json) state a current observable, uncertainty or sensitivity, threshold, model scope, and status. Euclid DR1 supplies conditional model-point predictions for D_M/r_d and D_H/r_d at z = 0.9, 1.1, 1.3, 1.5, 1.7. DR1-Foundation contains catalogs. The DR1 cosmology products are planned for June 2027 according to the release paper. The DESI DR3 example scales the DR2 marginal distance uncertainty by √(3/5) under a constant information rate, fixed selection and zero systematic floor. It does not infer the actual release covariance and must not be combined with DR2 as independent evidence. [Euclid DR1 processing and schedule](https://pubs.euclid-ec.org/public/dr1/aussel.pdf), [DESI DR2 measurement](https://doi.org/10.1103/tr6y-kpc6)

The data manifest records public URLs and SHA-256 hashes. DESI, SDSS, supernovae, and GW150914 metadata and 32-second strain come from the pinned Wave 14 Gate 0 data cache. GW190519 metadata and strain are read from the corresponding event release data products. The Wave 15 historical numerical statements were checked against commits 312f661, 47eb843, and 3386a51. The frozen historical waveform CSV was retrieved as output data from 90ccf207dba76260721ac9f98326e2b9e073a5d5 at exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/GW190519_153544_template.csv. Its numeric arrays are used only for the historical discrepancy replay. No historical exterior or filter code was imported, copied or run. The new bank and filter are standalone.

## Honest Open Limits

The Planck comparison holds early-universe, neutrino and perturbation assumptions fixed. TT versus TTTEEE probes internal Planck spectrum choices and shares sky data. The Gaussian tangent calibration evaluates two specified null points. Nonlinear simulated observations, nuisance profiling outside the tangent neighborhood, survey systematics and independent replicate data are needed for a global exclusion level. Neither a Bayes factor nor a full CAMB MCMC chain is inferred.

The GW background has too little independently sampled strain to certify either rank, and injections cover only the prescribed bank. The historical discrepancy is explained without converting either historical rank into a calibrated null probability. Near-merger background exchangeability, realistic detector amplitudes and phases, additional nuisance parameters, and a physically matched wall response are open. No Track 16E template had been relayed for this analysis.

The observational tests move the evidence for Definition-of-Done Gate 5. A prediction of w(z) and a detector waveform or reflectivity from a stabilized vacuum is still required to close it.
