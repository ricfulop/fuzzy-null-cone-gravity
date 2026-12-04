# Wave 14 Gates 5a and 6 — CPU pre-flight and observational tests

**Gate 5a holds.** The deformed SU(2) spectral rule reproduced the exact finite-regulator time extent. The SU(3) angular quadrature had insufficient overlap to establish a reference, and the physical logarithmic drift retained power-law tails. Two SU(4) non-Abelian stationary orbits passed the full-gradient test. Their thimble intersection numbers remain open. **Gate 5b stays locked. Remote GPU spend was $0.**

**Gate 6** ran a late-time, canonical thawing model against both supernova compilations and both DESI releases. The CMB contribution uses Planck distance compression. Two additional public GWOSC events passed the waveform grid control and showed no significant first-echo excess in the fixed-window test. The searches and instrument benchmarks use a declared passive wall response. A Kerr boundary response derived from Gate 3 remains open.

## Gate 5a — phase-corrected finite IKKT integral

We use the Track 3 damping and soft mass `epsilon = m² = 1` for the traceless 10D model. The integrand is the complete fermionic Pfaffian times the complex bosonic weight. On a continuous linear contour homotopy the nine spatial rows rotate by +π/16 and the time row by −3π/16. The endpoint spatial-spatial and time-spatial quartic coefficients are both positive real, and the quadratic retains positive real part throughout. The polynomial integrand is entire. The positive quadratic provides a uniform convergence bound on the homotopy even along commuting directions. The Jacobian is the exact constant product of the row phases, repeated for each color, with modulus one. It cancels in normalized observables and is included in the SU(2) spectral ratio. The HMC proposal uses a positive softened determinant with regulator floors `0.16` and `0.30`. The acceptance step targets that proposal exactly up to numerical evaluation, and the signed importance factor reinstates the Pfaffian and bosonic phase. Errors below use delete-one-block jackknife, with separate whole-chain blocking for HMC.

| Test | Real temporal extent ± SE | Phase overlap | Phase-adjusted weight ESS |
| --- | ---: | ---: | ---: |
| SU(2) exact Track 3 rule, recomputed | 0.0538362979 ± 0.0000000099 | — | — |
| SU(2) rotated spectral importance, 8 × 2¹⁷ draws | 0.05383298 ± 0.00003279 | 0.8806 | 230,922 |
| SU(2) HMC, floor 0.16 | 0.05225 ± 0.01104 | 0.4339 | 764 |
| SU(2) HMC, floor 0.30 | 0.05411 ± 0.00878 | 0.4416 | 742 |
| SU(3) Wishart angular cubature, 8 × 2¹² draws | 0.1158 ± 0.0729 | 0.1442 | 2.76 |
| SU(3) HMC, floor 0.16 | 0.07148 ± 0.01473 | 0.2174 | 153 |
| SU(3) HMC, floor 0.30 | 0.10133 ± 0.01723 | 0.1990 | 86 |

The exact SU(2) reference analytically integrates the three temporal components with a determinant-lemma insertion and refines ordered spatial eigenvalue quadrature from 80 to 104 points per axis. The independently scrambled spectral rule uses gamma/beta proposals over these eigenvalues and integrates the time Gaussian on the deformed contour. Its real part differs from the reference by 0.00616% and 0.101 combined SE. The imaginary part differs by 0.646 combined SE. The real-contour importance control has much lower phase overlap (0.0448) and misses the exact mean by 3.17 estimated SE. The lower-floor HMC arm misses the 2% point criterion. Effective weight counts ignore time correlations, so HMC precision is determined from the blocking calculation.

For SU(3), spatial SO(9) rotations remove the left orthogonal factor of the 9-by-8 real coordinates. We push the spatial shape measure to an 8-by-8 upper-triangular Bartlett factor and retain the 8 temporal coordinates. This gives 44 cube variables before applying homogeneous radial separation. At fixed shape, `u = r²` leaves a one-dimensional weight proportional to `u^71 exp(−a u−b u²)` with complex `a` and real nonnegative `b`. Refining that radial integration from 48 to 96 nodes changes the sampled controls by at most 2.08e−10. The angular integral still has denominator signal 1.97 standard errors and only 2.76 phase-adjusted effective draws. Refinement leaves angular overlap unresolved. The color commutators have SU(3) invariance. An arbitrary diagonalization of the spatial Gram in O(8) would erase independent color invariants.

The physical log drift favors a positive-shape Pareto tail in all three checked windows for each SU(3) floor. No tested window favors a Pareto tail for the smooth proposal force. These finite-window fits are descriptive because HMC samples are serially dependent. There is also an analytic obstruction on this linear contour. Along a cone of directions with nonzero Pfaffian, homogeneity gives `y·∇ log Pf = P`, where `P = 8(N²−1)`. The radial full log drift has magnitude at least `P/r−O(r)` as `r → 0`. The phase-quenched target assigns small radii probability proportional to `r^(D+P)` on that cone, where `D = 10(N²−1)`. This supplies an algebraic lower bound on the physical drift-tail probability even when a finite sample sees no outliers. The softened proposal has positive density near the origin and still exhibits the pole when the original log drift is evaluated there. This conclusion concerns the stipulated drift gate. Positive HMC with exact reweighting itself uses the smooth force and does not require the Complex Langevin drift criterion. [Nagata, Nishimura and Shimasaki, §2](https://www.alphaxiv.org/pdf/1606.07627).

### Full SU(4) saddle computation

Let `J_i` be the spin-3/2 irreducible generators, with `Tr J_i² = 5`. Put `X_i = r J_i` on three spatial axes. Diagonal SO(3) covariance, the spin-1 multiplicity one in `su(4)`, the SO(6) spectator symmetry, and absence of a color singlet in the time direction make the full gradient radial on this ansatz. The bosonic action along it is `30[r²+(1−i)r⁴]`. The Pfaffian scales as `r^120`, yielding `2(1−i)u²+u−2=0` for `u=r²`. We evaluated the exact Pfaffian score at each root in all 150 complex coordinates.

| u | Full gradient RMS | Max commutator norm | Near-zero Hessian singular values |
| --- | ---: | ---: | ---: |
| −0.909072 − 0.463776i | 2.57e−15 | 2.282 | 33 |
| +0.659072 + 0.213776i | 1.70e−15 | 1.549 | 33 |

The 33 near-zero values agree with the dimension of the combined SU(4) and SO(9) orbit after removing the diagonal SO(3) and spectator SO(6) stabilizers. The resolved normal Hessian has smallest singular value 2.34 and 6.99, respectively, on the tested grids. The real effective action of the first saddle is lower by 46.7563. This is a bare local exponential comparison. A contour contribution requires the intersection with a gauge-fixed upward cycle and a treatment of the orbit measure and other saddles. The data establish neither global dominance nor spontaneous symmetry breaking.

A one-dimensional intersection check does distinguish the two roots. Restrict the integral to the positive-radius line and put the Jacobian factor `u^(-1/2)` in the prefactor. On the log cover the effective action is `S_s(u)=30[(1−is)u²+u]−60 log(u)`, with `0 ≤ s ≤ 1`. At `s=0`, `(0,∞)` is the steepest cycle of the positive root. The negative root lies on a different cycle. The imaginary-action difference is at least `60π` across any log sheets. The root equation gives `2|u|² ≤ 2+|u|` and hence `|u|<1.3` throughout. At a root, `dS_s/ds=−30 i u²`. The imaginary-action gap can change by at most `2×30×1.3²=101.4<60π`, so these roots do not cross a Stokes wall on this homotopy. The positive line thus retains intersection coefficient one for the root with real part `+0.659072` and zero for the root with real part `−0.909072`, in the orientation from zero to positive infinity. This result applies to the radial slice. Transverse gauge-fixed upward flows remain necessary for the full IKKT integral.


## Gate 6 — canonical thawing test

The working hypothesis is that a light effective modulus in a stabilized sector can thaw under Hubble friction. Gate 4 gives a dilaton runaway in its single-exponential truncation and a separate obstruction to stabilizing the Kähler modulus. These results motivate testing motion along a light scalar direction while treating stabilization of all other modes as an assumption. Neither the potential nor its amplitude is matched to the compactification. Gate 4 provenance is the checkpoint `4d63c02`, section “Hidden breaking and obstruction to stabilization”. In an era with `H = p/t`, the regular solution of `φ̈ + 3Hφ̇ = −V_φ` for a nearly constant force has `φ̇ ∝ t`, giving `1+w ∝ a⁴` in radiation domination and `a³` in matter domination. We interpolate these limits with

```text
a = 1/(1+z)
t_eq = Ω_r0 / Ω_m0
1+w(a) = A (1+t_eq) a⁴ / (a+t_eq),    0 ≤ A ≤ 1
ρ_DE(a) = ρ_DE0 exp[3 A (1+t_eq) (F(1)−F(a))]
F(a) = a³/3 − t_eq a²/2 + t_eq² a − t_eq³ log(1+a/t_eq).
```

The derivative of `F` is `a³/(a+t_eq)`, so the density obeys the continuity equation. For `A > 0`, the monotonic canonical reconstruction is `dφ/d ln a = M_Pl √[3 Ω_DE(a)(1+w)]` and `V(φ(a)) = ρ_DE(a)(1−w)/2`. Here `K = ρ_DE(1+w)/2` is positive along the trajectory, the kinetic operator is canonical with `c_s²=1`, and the Einstein-Hilbert term has constant positive `M_Pl²`. The potential decreases on the fitted interval. The `A=0` limit is a cosmological constant. This canonical family stays on the `w ≥ −1` side. It cannot cross the phantom divide. Early-time energy fractions are reported explicitly below. The cosmology uses standard recombination and no new early energy injection. [Scherrer and Sen, thawing dynamics](https://www.alphaxiv.org/pdf/0712.3450).

We fit free `Ω_m, H0, ω_b, σ8`, a profiled magnitude intercept for the selected SN sample, and either zero additional parameters (ΛCDM), two (CPL), or one (the thawing amplitude). The 27-file Gate 0 manifest and its loader are byte-identical to the requested source. Each fit uses DESI DR2 or DR1 BAO with the source covariance, SDSS DR12 `fσ8` with its 3-by-3 marginal covariance, one full SN covariance (1,829 DES-SN5YR or 1,590 Pantheon+ rows), and the Planck PR3 three-component distance compression. The SDSS 9-by-9 block is verified and evaluated at the primary fits as a stress diagnostic. The primary likelihood does not re-add SDSS BAO, and includes no estimated DESI–SDSS cross-covariance. DR1/DR2 and DES-SN5YR/Pantheon+ are evaluated as paired robustness checks because the surveys share data. The 215 released Planck TT/TE/EE bins are SHA-checked and audited against the published fiducial spectra. The posterior weights come from the compressed CMB distance likelihood. These fits do not use a Boltzmann temperature/polarization transfer likelihood or constrain primordial `A_s`. The linear-growth solver treats late DE as smooth on SDSS scales and fits present-day `σ8`. [Planck distance priors, Table I](https://www.alphaxiv.org/pdf/1808.05724), [DESI DR2 likelihood scope](https://www.alphaxiv.org/pdf/2503.14738).

Each model used two independently seeded ensembles of 32 walkers, 600 burn-in steps, and 3,200 retained steps per walker. Signs are thawing minus the comparator. Negative values favor thawing for that criterion. BIC counts the scalar data-vector length as its nominal sample size. Its penalty is heuristic for correlated likelihoods.

| BAO + SN | χ² Λ / CPL / thawing | Δχ² / ΔAIC / ΔBIC vs Λ | Δχ² / ΔAIC / ΔBIC vs CPL |
| --- | ---: | ---: | ---: |
| DR2 DES-SN5YR | 1667.01 / 1649.07 / 1656.39 | −10.62 / −8.62 / −3.10 | +7.32 / +5.32 / −0.20 |
| DR1 DES-SN5YR | 1666.91 / 1651.76 / 1658.50 | −8.41 / −6.41 / −0.89 | +6.74 / +4.74 / −0.78 |
| DR2 Pantheon+ | 1423.27 / 1415.76 / 1420.21 | −3.06 / −1.06 / +4.32 | +4.44 / +2.44 / −2.94 |
| DR1 Pantheon+ | 1424.22 / 1418.07 / 1422.28 | −1.94 / +0.06 / +5.45 | +4.21 / +2.21 / −3.18 |

| BAO + SN | Thawing Ωm, median [68%] | Thawing w(0), median [68%] | Best-fit ΩDE(z*) |
| --- | ---: | ---: | ---: |
| DR2 DES-SN5YR | 0.316 [0.311, 0.322] | -0.852 [-0.897, -0.808] | 1.46e-09 |
| DR1 DES-SN5YR | 0.320 [0.313, 0.327] | -0.863 [-0.909, -0.816] | 1.42e-09 |
| DR2 Pantheon+ | 0.309 [0.304, 0.315] | -0.917 [-0.959, -0.872] | 1.41e-09 |
| DR1 Pantheon+ | 0.313 [0.306, 0.319] | -0.927 [-0.968, -0.882] | 1.38e-09 |

This late-thawing shape lowers χ² relative to ΛCDM in each combination. CPL reaches smaller χ² throughout. The improvement and the preferred information criterion depend on the SN sample. DESI release substitution preserves the χ² ordering, with changes in the size of the improvement.

The most conservative chain-length ratio was 43.1 steps per estimated autocorrelation time. The four CPL fits fall below the conventional 50-times heuristic. The largest split ensemble-mean R-hat was 1.072. These are diagnostics of finite-chain estimates. All walkers and both ensembles contribute to the parameter intervals. The maximum change in SN χ² from evaluating the full covariance directly was 2.3e-12. Doubling growth resolution changed SDSS χ² by at most 1.4e-05 on the recorded checks.

## GWOSC and multi-messenger benchmarks

We reuse the Track 4 spin −2, azimuthal m=2, (2+1)D Kerr exterior propagator. A one-pole wall model supplies `R(ω)=−gγ/[γ−i(ω−2Ω_H)]`, with `g=0.5` and `γ=κ_H` fixed before the two checks. The pole is in the lower half-plane and `|R|≤g`. A finite positive transfer on a causal diamond does not determine either parameter or the wall coupling to Kerr. The specific Gate 3 output and a matching map to this scattering channel were unavailable. The single reflected pulse is propagated through the exterior with no cavity feedback. The waveform cutoff is one anchored delay window with an equatorial proper wall distance equal to the Planck length. We maximize the incoherent two-detector statistic over a common time offset in the window. Off-source windows and fixed-template injections provide nominal calibration. Equal detector SNR in injections is a test convention. We did not marginalize over remnant parameters, evaluate a waveform-calibrated absolute reflectivity, or apply the test to a larger catalog. [Echo Green functions](https://www.alphaxiv.org/pdf/1706.06155).

| Event | Fixed remnant spin | First arrival delay (s) | Ringdown frequency (Hz) | Nominal off-source p | Recovery at injected network SNR 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| GW190519_153544 (GWTC-2.1) | 0.82 benchmark | 0.7305 | 133.30 | 0.151 | 90.3% |
| GW200208_222617 (GWTC-3) | 0.83 catalog median | 0.5159 | 193.06 | 0.945 | 88.9% |

Both events used 72 off-source windows. The H1 and L1 4-kHz segments were acquired from the public event releases, placed in a separate SHA-256 pinned cache, and checked for finite strain and DATA coverage. Two radial/angular grid settings yielded phase-maximized waveform overlaps above 0.99999999. The GW190519 benchmark lies inside its catalog remnant spin interval `0.79 +0.07/−0.12`. The published GW200208 remnant spin interval is wide. A separate sensitivity run at the published GW190519 median spin (0.79) returned nominal p=0.151. The GW200208 spin endpoints (0.57, 0.97) gave p=0.822 and p=0.265. Each control recomputed the delay, frequency, template and its off-source comparison at fixed mass and z. These comparisons are local to the benchmark waveforms. The 1,268 HEASARC rows were independently loaded through the hardened loader. No new LIV coefficient fit was made from the catalog tables. [GW190519 event release](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190519_153544/v2), [GWTC-3 remnant spins, §VI A](https://www.alphaxiv.org/pdf/2111.03606).

| Channel | Frozen test or sensitivity scenario |
| --- | --- |
| LIGO O5 / ET / CE | For an 80-solar-mass source at z=0.15 and spin 0.85, test a 217.68 Hz ringdown and a 0.4879 s echo delay. With assumed network ringdown SNRs 30/100/150, an echo network SNR 8 needs detector-weighted echo/ringdown norms of 0.267/0.080/0.0533. These are required ratios conditional on the stated SNRs, Detector sensitivity curves, event rates, and a source excitation amplitude are outside this scenario. |
| LISA / MCG-06-30-15 | For a detected merger remnant at the host's fiducial mass 1.6 million solar masses, z=0.00775 and spin 0.90, test 13.35 mHz and a 10,756 s delay. At assumed ringdown SNR 100, the template needs norm ratio 0.08 for echo SNR 8. The measured AGN mass sets the scenario scale. An active nucleus gives no merger trigger. [Bentz et al., reverberation mass](https://www.alphaxiv.org/pdf/1608.01229). |
| Euclid DR1 | The frozen primary vector is `(D_M/r_d, D_H/r_d, fσ8)` at z=0.9, 1.1, 1.3, 1.5 and 1.7. `euclid_forecast.json` contains joint means and 15-by-15 theory covariances for all 12 models and likelihood variants. Each uses 6,400 draws across all walkers and both ensembles. Compare published measurements through the matching survey window and covariance. A Euclid DR1 survey covariance was unavailable for significance estimates. The preliminary marginals in the run output use a stride on flattened chains. Use the separately frozen all-walker vector for inference. |
| CMB-S4-type design | For the declared sensitivity scenario `σ(N_eff)=0.03`, a 95% Gaussian shift of 0.0588 tests the fixed standard-radiation assumption `N_eff=3.044`. With `σ(r)=0.001`, the truncated Gaussian null illustration gives a 95% upper scale 0.00196. The late-time scalar model does not predict primordial `r`. Fix the dimension-five photon-propagation coefficient `a3=0` as stipulated. The convention is distinct from Gate 4’s on-shell all-plus graviton coefficient, whose zero benchmark would also set the parity-even on-shell Weyl-cubic coupling to zero. For a departure governed by the specified `C³` curvature operator, the FLRW Weyl tensor vanishes and the first perturbative insertion is cubic. A linear CMB power spectrum is insensitive at this order. Tensor bispectrum transfer and UV matching are needed for a coefficient forecast. [Maldacena and Pimentel, graviton three-point structures](https://www.alphaxiv.org/pdf/1104.2846). |

## Reproduction and verification

The branch starts from `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. The two Gate 0 files are imported from `2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd` without merging other paths. Their SHA-256 values are `4ede505d00e259e1c1dc48a2d49700430d796a4cf72aa319fdd5034a813051b6` and `7a7e32710119e9c462268d6f397c5e9c2a752af4869859a6a815369598b0af9c`. The IKKT basis, Clifford matrices, Pfaffian engine and spectral reference come from the pinned base and Wave 13 Track 3. The standalone exterior and PSD/matched-filter routines come from Wave 13 Track 4 at `a0a5f68`. The quarantine was not used as a code or data dependency. All new source and checked-in results are inside this campaign directory.

From here, `bash run_cpu.sh ikkt`, `bash run_cpu.sh cosmology`, and `bash run_cpu.sh messengers` reproduce the computations with Python 3.12 and the declared dependency versions. The runner writes JSON, chains or templates under `run_output`. Set `QG_DATA_CACHE` to a Gate 0 cache root when reproducing off this machine. Run `messengers.py --fetch` in the same Python environment to populate the independent GWOSC file paths with SHA validation. The full chain arrays remain available in the local run archive and the compact posterior summaries are packaged in `cosmology_results.json`. To reproduce the Euclid package from those arrays, invoke `make_euclid_forecast.py <chain directory> euclid_forecast.json` in the same Python environment.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR=/private/tmp/wave14-matplotlib-cache
export UV_CACHE_DIR=/private/tmp/wave14-uv-cache
uv run --no-project --python 3.12 --with-requirements requirements.txt python -W error make_figures.py
uv run --no-project --python 3.12 --with-requirements requirements.txt python -m pytest -p no:cacheprovider -W error -q test_wave14_gate5_6.py
pdffonts figures/ikkt_contour_checks.pdf
pdffonts figures/thawing_posterior.pdf
```


Successful CPU records are `3cf1dea5-783c-4dfd-a369-17dc135e27da` (IKKT, `8ad8cbc`), `d316c0e3-13bd-464a-8da2-c9b8db12d12d` (cosmology, `ac48cd5`), `5c4fad1c-d716-4073-84c7-e494dcced2b6` (GWOSC, `2cddf22`), and `9fe66970-17be-47fb-897d-869c6a8ed110` (spin sensitivity, `1f780dc`). The first cosmology attempt `1076cdd3-c04e-49cd-b21f-bed82bed3b2e` stopped when SDSS growth refinement shifted χ² by 0.00010845 against the 0.0001 numerical cutoff. The second run doubled both the evaluation grid and the reference grid. This repair did not change the cutoff or chain length.

The Lean file certifies the cleared-denominator radial, passive-pole, and thawing algebra and the radial integer exponents. Its printed dependencies are confined to Lean's standard kernel axioms. It does not validate numerical quadrature, the empirical likelihood, or the physical assumptions stated above.

The offline suite passed 12 tests with zero skips and zero warnings under `-W error`. Lean 4.36.0 compiled with zero warnings and no placeholders. Both PDFs embed only ArialMT and Arial-BoldMT. The package scan found zero occurrences of the prohibited three-letter token.

**Figure 1.** `figures/ikkt_contour_checks.pdf`. SU(2) real temporal extent against exact quadrature (dashed line) and SU(3) phase-adjusted weight ESS against the 16-draw overlap floor. The spectral errors use eight independent scrambles. The HMC errors use 32 blocks over four independent chains. The weight ESS does not include serial dependence.

**Figure 2.** `figures/thawing_posterior.pdf`. Canonical thawing fits for the two SN compilations and DESI releases. Shading spans the 16th–84th percentiles of the thawing amplitude propagated at the best-fit equality scale. The dotted line marks ΛCDM. Each fit uses two independent ensembles.

[IKKT results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/ikkt_results.json) · [Cosmology results](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/cosmology_results.json) · [Euclid prediction vector](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/euclid_forecast.json) · [Messenger ledger](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/messenger_results.json) · [Decisions](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/decisions.tsv)
