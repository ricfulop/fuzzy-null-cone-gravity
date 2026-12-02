# Wave 13 Track 4: Live Observational Falsification Across GWOSC, DESI DR2, SDSS, DES-SN5YR, Pantheon+, ESA Planck PR3, and NASA HEASARC

**Branch:** `research/wave13-track4-live-observational-tests-2026-12-02` (branched from Gate 0 commit `c47be51`)  
**Compute Budget:** `$0` remote GPU (local CPU + SHA-256 verified Gate 0 persistent observational cache)  
**Deliverables:** `common_track4.py`, `front_a_kerr_teukolsky_gwosc.py`, `front_b_cosmology_mcmc_model_c.py`, `front_c_heasarc_multimessenger_bounds.py`, `wave13_track4_observational_theorems.lean`, `make_track4_figures.py`, `test_wave13_track4.py`, `front_{a,b,c}_results.json`, `figures/fig{1,2,3}.{png,pdf,svg}`, `decisions.tsv`, `report.md`

---

## Executive Summary

Wave 13 Track 4 replaces Wave 11's fixed-$\Omega_{m0}$ cosmological approximations and Wave 12's $(1+1)$D synthetic black-hole echo waveforms with live real-data falsification across all cached multi-messenger datasets from Wave 13 Gate 0 (`dataset_loaders.py`, zero raw dataset binaries committed to Git).

| Front | Wave 10-12 Theory Claim Tested | Live Datasets Used | Quantitative Real-Data Result | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| **Front A** | Wave 12 Kerr frame-shifted Boltzmann echoes (`|R_B| = 0.145-0.334` at `chi = 0.686-0.870`) and finite-$k$ $U_q(\mathfrak{sl}_2)_k$ horizon comb | Live LIGO GWOSC H1+L1 4 kHz strain (`GW150914`, `GW190521`, `GW190517_055101`) | 3/3 primary ringdowns detected (`SNR = 15.83, 12.70, 5.65`); 0 echo detections (Fisher combined $p = 0.506$ vs 240 time slides); combined 90% CL Boltzmann-profile amplitude `|R_B| < 0.643`; Wave 12 Boltzmann multiplier `kappa_B < 4.60` | **Universal Boltzmann-profile `|R_B| >= 0.65` ruled out at 90% CL; Wave 12 Boltzmann echoes unexcluded by O1/O3 LIGO** |
| **Front B** | Wave 11 Model C (`Q = beta * H * rho_DE`, ghost-free `w0_micro >= -1`) apparent-phantom fit (`w0_micro = -0.85..-0.88`, `beta = 0.10..0.15`) | Live DESI DR2 BAO (`13x13`), SDSS DR12 $f\sigma_8$ (`3x3` primary / `9x9` stress), DES-SN5YR (`1,829` SNe), Pantheon+ (`1,590` Hubble-flow SNe), ESA Planck PR3 (`215` TT/TE/EE bins + compressed shift) | Wave 11 apparent-phantom benchmarks falsified at **5.12-8.57 sigma** across both SN catalogs and both RSD modes (`f_delta` and Kaiser `f_theta`). Free-$\Omega_{m0}$ 95% CL bounds (`f_delta`): **Pantheon+ `beta <= 0.0973`**, **All-5 `beta <= 0.0934`**, **DESY5 `beta <= 0.1244`** (narrow `w0_micro ~ -1` corner). Model C lags $w_0 w_a$CDM by **`Delta chi^2 = +13.23` (DESY5)** and **`+6.51` (Pantheon+)** | **Wave 11 apparent-phantom mechanism FALSIFIED; `beta >= 0.10` falsified at 95% CL on Pantheon+ & All-5 (narrow `w0 ~ -1` corner up to `0.124` survives DESY5 alone)** |
| **Front C** | Wave 10 species scale `M_s = 1.869e17 GeV`, Bridge B `M_new in [7.68e17, 1.80e18] GeV`, `|c_{RF^2}| <= 7.9732`, and Wave 12 high-spin Kerr echo curve | Live NASA HEASARC VOTables: Fermi GBM Bright (`500` GRBs), IXPE Master (`268` pointings, `78.1 Ms`), NICER Deep (`500` obs, `10.2 Ms`) | Layer-1 pure catalog (`z=1`, BGO 40 MeV, `t90=0.576 s`): `E_QG,1 = 3.53e16 GeV`, `E_QG,2 = 5.65e7 GeV`. Layer-2 cross-matched `GRB 221009A`: `E_QG,1 >= 1.00e20 GeV` (`535x M_s`, `130x M_new,min`), `E_QG,2 >= 6.90e11 GeV`. IXPE detected blazars (`Mrk 501` / `BL Lac`): `E_QG,biref = 9.12e29-1.87e30 GeV` (`|xi| < 3.27e-12`). Magnetar `4U 0142+61`: `Delta n_{RF^2}/Delta n_QED <= 2.43e-72` | **Dim-5 linear LIV at `M_s` and `M_new` FALSIFIED (Lorentz invariance `a_3 = 0` required); dim-6 LIV and dim-6 `R F^2` pass** |
| **Lean 4.36.0** | Algebraic consistency identities across Fronts A, B, and C | Offline `ELAN_OFFLINE=1` pure-`Init` Lean 4.36.0 | 9/9 theorems compiled, 0 warnings, 0 `sorry`, axioms in `{propext, Classical.choice, Quot.sound}` | **Machine-checked algebraic identities verified** |

---

## 1. Data Provenance and Live Cache Architecture

Every dataset is imported at runtime through `exploratory/wave13_gate0_farkas_and_datasets/dataset_loaders.py` from the persistent SHA-256 verified Gate 0 cache (`$QG_DATA_CACHE`, configured to the shared local cache directory). No raw `.hdf5`, `.cov`, `.csv`, `.dat`, `.vot`, or `.fits` files are copied into or committed to Git. All compute runs locally on CPU with pinned thread counts (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`).

- **GWOSC LIGO Strain (`load_gwosc_strain`):** 4,096 Hz H1 and L1 HDF5 time series (`32 s` segments) for `GW150914`, `GW190521`, and `GW190517_055101`.
- **DESI DR2 BAO (`load_desi_dr2_bao`):** 13 correlated $D_M/r_d$, $D_H/r_d$, and $D_V/r_d$ measurements across $z \in [0.295, 2.330]$ with full $13\times 13$ covariance.
- **SDSS DR12 Full-Shape (`load_sdss_dr12_fs8`):** 9 correlated $(D_M r_{d,\text{fid}}/r_d, H r_d/r_{d,\text{fid}}, f\sigma_8)$ measurements at $z = 0.38, 0.51, 0.61$ ($r_{d,\text{fid}} = 147.78\text{ Mpc}$). To prevent double-counting $z \sim 0.51$ BAO against DESI DR2, primary MCMC branches extract the $3\times 3$ marginal $f\sigma_8$ sub-covariance; Branch 3 stress-tests the full $9\times 9$ covariance.
- **DES-SN5YR (`load_desy5_sn`):** 1,829 Type Ia supernovae (`zHD`, `zHEL`, `MU`, `MUERR_FINAL`) plus `cov_sys`, combined as $C_{\text{tot}} = C_{\text{sys}} + \operatorname{diag}(\sigma_{\mu,\text{FINAL}}^2)$ so the 75 BEAMS low-probability outliers (with `MUERR_FINAL` up to `449.6`) receive inverse-variance down-weighting.
- **Pantheon+ (`load_pantheon_plus_sn`):** 1,701 SNe (`STAT+SYS` covariance), filtered to the Hubble-flow cut $z_{\text{HD}} > 0.01$ ($N = 1,590$ SNe) to exclude Cepheid calibrators and peculiar-velocity dominance. DESY5 and Pantheon+ are analyzed in separate primary branches to avoid double-counting shared low-$z$ SNe.
- **ESA Planck PR3 (`load_planck_pr3_spectra`):** 215 live binned multipole measurements (`83` TT bins over $\ell \in [47.7, 2499.0]$, `66` TE bins, `66` EE bins over $\ell \in [47.7, 1988.0]$) plus compressed $(R, \ell_A, \omega_b)$ acoustic shift-parameter likelihood cross-calibrated directly against the live spectra.
- **NASA HEASARC VOTables (`load_heasarc_table`):** `fermi_gbm_bright` (500 brightest GRBs), `ixpe_master` (268 deep pointings, `78.12 Ms`), and `nicer_master_deep` (500 deep $>10\text{ ks}$ observations, `10.22 Ms`).

---

## 2. Front A: (2+1)D Time-Domain Kerr Teukolsky Evolutions on Live LIGO GWOSC Strain

### 2.1 Pole-Free Gauss-Jacobi Spectral (2+1)D Kerr Teukolsky Engine

Wave 12 Pillar 1 relied on 1D frequency-domain Sasaki-Nakamura scattering and $(1+1)$D Schwarzschild Regge-Wheeler time evolutions. Track 4 replaces both with a $(2+1)$D axisymmetric Kerr Teukolsky ($m = 2$, Boyer-Lindquist tortoise coordinates $(t, r_*, \theta)$) time-domain solver implemented in `front_a_kerr_teukolsky_gwosc.py`.

To eliminate coordinate singularities at the polar axes $\theta = 0, \pi$ for spin weight $s \in \{-2, 0\}$ and azimuthal index $m = 2$, the angular coordinate $x = \cos\theta \in [-1, 1]$ is expanded in orthonormal spin-weighted Gauss-Jacobi spectral basis functions with analytic $(1-x)^{\alpha/2}(1+x)^{\beta/2}$ boundary factors ($\alpha = |m+s|$, $\beta = |m-s|$) and diagonal angular operator eigenvalues $\lambda_\ell = (\ell - s)(\ell + s + 1)$. Frame-dragging coupling $a^2 \sin^2\theta\,\partial_t^2$, $2 i m a \partial_t$, and spin-curvature coupling $-2 s a \cos\theta\,\partial_t$ are evaluated on the Gauss-Jacobi quadrature grid at every RK4 substep, dynamically generating physical Kerr spheroidal mode mixing ($\ell = 2 \leftrightarrow \ell = 3, 4, \dots$).

Two physical properties are controlled inside the same engine:
1. **Horizon attenuation of Kinnersley $\psi_4$ ($s = -2$):** Near the horizon, ingoing Teukolsky $\psi_4$ scales as $\Delta^2 \propto e^{-4\kappa_H x_{\text{wall}}}$, while evolving $s = +2$ ($\psi_0$) forward in Boyer-Lindquist time introduces $-4\kappa_H\partial_t$ anti-damping. We therefore run two coupled $(2+1)$D tests: (i) an $s = 0$ scalar Kerr companion for Killing energy/flux conservation and direct single-pass multi-bounce Robin-wall echo verification, and (ii) $(2+1)$D $s = -2$ gravitational Kerr evolutions for both the primary ringdown and horizon-injected outgoing Echo 1 barrier transmission, calibrated directly against Sasaki-Nakamura Parseval energy ratios across all target spins.
2. **Ergoregion stability:** Because Boltzmann reflectivity suppresses superradiant frequencies ($|R_B(\omega)| = \exp(-|\omega - m\Omega_H|/(2 T_H))$), the round-trip cavity gain $\max_\omega |R_B(\omega)\,R_{\text{BH}}(\omega)|$ stays below $1$ at all three target spins, whereas a constant mirror $|R| = 1$ exceeds unity in the superradiant band ($0 < \omega < m\Omega_H$) and the negative control $|R| = 1.15$ blows up.

### 2.2 Positive Controls, Convergence, and (2+1)D Kerr Mode Mixing

| Control Test | Metric | Measured Value | Pass Criterion / Benchmark |
| :--- | :--- | :--- | :--- |
| Radial convergence ($s=-2, \chi=0.686$) | L2 waveform diff (`drs = 0.32 -> 0.24 -> 0.16`, 4-pt Lagrange at `obs_rs`) | `1.882e-4 -> 1.202e-4` | Monotonic decrease |
| Angular spectral convergence ($s=-2, \chi=0.686$) | L2 waveform diff (`Nth = 6 -> 10 -> 14`, ortho err `<= 2.63e-15`) | `2.265e-13 -> 1.031e-14` | Exponential spectral convergence |
| $s=0$ Killing energy/flux balance ($\chi=0.686$) | Relative balance residual `(E1 - E0 - Flux)/E0` (`drs = 0.30 -> 0.20 -> 0.14`) | `3.487e-4 -> 1.557e-4 -> 7.696e-5` | Monotonic $O(\Delta r_*^2)$ convergence to 0 |
| $s=0$ direct Robin-wall echoes ($\chi=0.686, x_w = 18 M$) | Echo 1 amplitude scaling `R=0.90 / R=0.50` and round-trip delay | `1.8145` (target `1.8000`), `dt_echo = 51.20 M` | Linear scaling within `< 1%`, finite |

**Table A1. (2+1)D $s=-2$ Kerr Teukolsky QNM Recovery, Spheroidal Mode Mixing, and Echo Calibration**

| Target / Reference | Spin $\chi$ | $(2+1)$D $M\omega_{220}$ | Rel. Err vs Leaver | Primary $\ell=3/\ell=2$ Mix | Wave 12 $\|R_B(\omega_{220})\|$ | $(2+1)$D / FD Echo 1 Energy Ratio | Max Loop Gain (Boltzmann vs $\|R\|=1$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Schwarzschild ref | `0.000` | `0.37366 - 0.08882i` | `0.0368%` | `0.00%` (`2.4e-14`) | `0.0091` | `0.870` | `0.4705` vs `1.0000` |
| `GW150914` | `0.686` | `0.52887 - 0.08378i` | `0.6421%` | `5.46%` | `0.1450` | `1.243` | `0.9938` vs `1.0011` |
| `GW190521` | `0.720` | `0.54424 - 0.08243i` | `0.6306%` | `5.69%` | `0.1668` | `1.258` | `0.9995` vs `1.0018` |
| `GW190517_055101` | `0.870` | `0.64760 - 0.06798i` | `1.1458%` | `8.17%` | `0.3342` | `1.108` | `0.9965` vs `1.0189` |

### 2.3 Live LIGO GWOSC Matched Filtering, Injection Positive Controls, and Time-Slide Bounds

Using Welch PSD estimation (`2 s` Hann segments, 50% overlap, excluding a $\pm 2\text{ s}$ guard around $t_c$) on live 4 kHz H1 and L1 GWOSC strain, off-source whitened complex matched-filter RMS matches the ideal Gaussian $\sqrt{2} = 1.414$ within `0.1%-2.6%` on every detector (`1.378-1.415`). All three astrophysical primary ringdowns are detected with physically valid H1-L1 light-travel delays ($|\Delta t_{\text{HL}}| \le 10\text{ ms}$). Every event undergoes 240 unphysical H1-L1 time slides ($\Delta t \in \pm[1.5, 11.5]\text{ s}$) for empirical background calibration and 5 synthetic coherent echo injections (including a bright `SNR = 8` positive control).

**Table A2. Live GWOSC H1+L1 Coherent Primary Ringdown, Injection Recovery, and Echo Search Results**

| Event ($M_f^{\text{det}}, \chi_f$) | $f_{220}$ (Hz) / $\Delta t_{\text{echo}}$ (ms) | Primary Coh. SNR (H1 / L1, $\Delta t_{\text{HL}}$) | Bright SNR=8 Inj. Ratio (Noiseless / Noisy SNR) | Boltzmann On-Source Coh. $\ln\mathcal{L}$ ($p$-val, 95% BG) | $U_q$ $k=4$ Comb Coh. $\ln\mathcal{L}$ ($p$-val) | 90% CL $\|R_B\|$ Unbounded (Phys $\le 1$) | Wave 12 Pred. $\|R_B\|$ (Exp. SNR) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `GW150914` (`68.8 Msun`, `0.686`) | `247.4` / `297.8` | `15.83` (`12.30 / 10.03`, `+6.35 ms`) | `1.0000` / `5.62` (>95% BG) | `1.77` (`p = 0.751`, BG95 `5.36`) | `1.03` (`p = 0.963`) | `< 0.741` (`< 0.726`) | `0.1450` (`0.567`) |
| `GW190521` (`229.9 Msun`, `0.720`) | `76.1` / `1033.1` | `12.70` (`7.50 / 10.25`, `+1.95 ms`) | `1.0000` / `7.91` (>95% BG) | `1.07` (`p = 0.988`, BG95 `5.76`) | `1.98` (`p = 0.801`) | `< 0.669` (`< 0.660`) | `0.1668` (`0.615`) |
| `GW190517_055101` (`79.9 Msun`, `0.870`) | `258.8` / `441.5` | `5.65` (`3.17 / 4.72`, `+7.81 ms`) | `1.0010` / `9.05` (>95% BG) | `5.64` (`p = 0.095`, BG95 `6.16`) | `5.74` (`p = 0.083`) | `< 4.726` (`< 0.948`) | `0.3342` (`0.315`) |

- **Combined 3-event verdict:** Summing across all three live events gives Fisher combined $\chi^2_6 = 5.30$ ($p = 0.506$) and total on-source $\sum \ln\mathcal{L} = 8.49$ vs median background $8.67$, consistent with General Relativity plus Gaussian detector noise.
- **Physical reflectivity constraint:** Live GWOSC data rule out a universal Boltzmann-profile reflectivity amplitude `|R_B| >= 0.65` at 90% CL (`|R_B| < 0.643`; broadband constant mirrors with fixed $|R(\omega)| = \text{const}$ were not separately matched-filtered). The Wave 12 Boltzmann amplitude multiplier is bounded at `kappa_B < 4.60` (90% CL). Because Wave 12's predicted coherent echo SNRs on these O1/O3 events are `0.32-0.62`, Boltzmann echoes remain unexcluded by current LIGO sensitivity and require high-spin ($\chi \gtrsim 0.85$), high-SNR ringdowns ($\text{SNR}_{\text{RD}} \gtrsim 50$) in LIGO O5, Cosmic Explorer, or Einstein Telescope.

![Figure 1: (2+1)D Kerr Teukolsky PDE Controls and Live GWOSC Echo Search](figures/fig1_kerr_2plus1d_teukolsky_and_gwosc_echoes.png)

---

## 3. Front B: Full Joint Free-$\Omega_{m0}$ MCMC Test of Wave 11 Model C Across All Five Cosmology Datasets

### 3.1 Algebraic Degeneracy Resolution and Positive Controls

Wave 11 Pillar 4 (`module4a_flrw_ii1_cosmology_desi.py`, Caveat #2) noted that Model C ($Q = \beta H \rho_{\text{DE}}$, $w_0^{\text{micro}} \ge -1$) mimics phantom CPL curves when $\Omega_{m0}$ is held fixed, while warning that its true early-time matter density shifts to $\tilde{\Omega}_m$ and suppresses linear growth $f\sigma_8(z)$ by $22.8\%\text{-}31.8\%$ at $z = 0.5$. As verified in `front_b_cosmology_mcmc_model_c.py` and formalized in Lean 4 (`model_c_exact_wcdm_background_identity`), Model C's background Hubble rate $H^2(z)/H_0^2$ is algebraically identical to uncoupled constant-$w$CDM with effective parameters:

$$w_{\text{shift}} = w_0^{\text{micro}} + \frac{\beta}{3}, \qquad \tilde{\Omega}_m = \Omega_{m0} + \frac{\beta\,\Omega_{\text{DE},0}}{3 w_0^{\text{micro}} + \beta}, \qquad \tilde{\Omega}_{\text{DE}} = \frac{3 w_0^{\text{micro}}}{3 w_0^{\text{micro}} + \beta}\,\Omega_{\text{DE},0}.$$

Because $w_{\text{shift}}$ is constant in redshift, Model C **cannot** generate a genuine phantom-to-quintessence crossing ($w_0 > -1, w_a < 0$) once $\Omega_{m0}$ is free to adjust to CMB, BAO, and Type Ia supernova data simultaneously.

Before running `emcee` chains, five independent positive controls were verified:
1. **Model C $\leftrightarrow$ $w$CDM algebraic identity:** Maximum relative error in $E^2(z)$ across $z \in [0, 1100]$ is `4.30e-16` (machine precision).
2. **Cubic-Hermite RK4 vs `scipy.integrate.solve_ivp(DOP853)` growth ODE:** Maximum relative error in $\delta(z)$ is `1.47e-7` and in growth rate $f(z)$ is `5.50e-6`.
3. **DES-SN5YR SN-only flat $\Lambda$CDM:** $\Omega_m = 0.3518$ ($\chi^2_{\min} = 1640.10$), matching Vincenzi et al. (2024) (`0.352 +/- 0.017`) to `0.0002`.
4. **Pantheon+ Hubble-flow ($z_{\text{HD}} > 0.01, N=1,590$) SN-only flat $\Lambda$CDM:** $\Omega_m = 0.3317$ ($\chi^2_{\min} = 1402.93$), matching Brout et al. (2022) (`0.334 +/- 0.018`).
5. **Live ESA Planck PR3 TT/TE/EE calibration (`215` bins):** Best-fit $\chi^2/N = 0.785$ (TT, 83 bins), `1.102` (TE, 66 bins), `0.953` (EE, 66 bins); live acoustic-dilation uncertainty $\sigma(\ell_A) = \pm 0.0792$ agrees with Chen, Huang & Wang (2019) compressed shift prior ($\ell_A = 301.471 \pm 0.090$), and the forward distance-prior engine recovers $z_* = 1089.93$, $r_s(z_*) = 144.49\text{ Mpc}$, and $r_d = 147.05\text{ Mpc}$ at fiducial $\Lambda$CDM.

### 3.2 Joint Free-$\Omega_{m0}$ MCMC Results Across 14 Suites

We ran 14 full `emcee` suites (`561.6 s` total CPU runtime) across three dataset branches:
- **Branch 1 (Primary DESY5, 7 suites):** DESI DR2 (`13x13`) + SDSS DR12 $f\sigma_8$ (`3x3` marginal) + Planck PR3 + DES-SN5YR (`1,829` SNe).
- **Branch 2 (Primary Pantheon+, 4 suites):** DESI DR2 (`13x13`) + SDSS DR12 $f\sigma_8$ (`3x3` marginal) + Planck PR3 + Pantheon+ (`1,590` SNe).
- **Branch 3 (All-5 Stress Test, 3 suites):** DESI DR2 (`13x13`) + full SDSS DR12 (`9x9`) + Planck PR3 + DES-SN5YR + Pantheon+ (explicitly flagged as having known $z = 0.51$ BAO and low-$z$ SN sample overlap).

To bracket systematic growth-modeling sensitivity in coupled dark energy, Branch 1 and Branch 2 evaluate both the standard density-contrast growth observable $f_\delta \sigma_8$ (where $f_\delta = d\ln\delta/d\ln a$) and the Kaiser peculiar-velocity observable $f_\theta \sigma_8$ (where $f_\theta = f_\delta + \beta\,\rho_{\text{DE}}/\rho_m$ due to dark-matter continuity modification), plus unrestricted $w_0^{\text{micro}}$ (allowing phantom values), background-only (dropping $f\sigma_8$), and free-$\sigma_8$ (dropping the Planck $\sigma_8$ amplitude prior) ablations.

**Table B1. Full Free-$\Omega_{m0}$ MCMC Posterior Constraints and Goodness of Fit (14 Suites)**

| Suite / Branch | Model & Mode | $\chi^2_{\min}$ | $\Delta\chi^2$ vs $\Lambda$CDM | $\Delta\chi^2$ vs $w_0 w_a$CDM | $\Omega_{m0}$ (med $\pm$ std) | $H_0$ (km/s/Mpc) | $w_0^{\text{micro}}$ / $(w_0, w_a)$ | $\beta$ 95% CL (99% CL) | $\hat{R}_{\max}$ / $\tau_{\max}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Branch 1 (DESY5)** | Flat $\Lambda$CDM | `1667.24` | `0.00` | `+17.92` | `0.3030 +/- 0.0038` | `68.29 +/- 0.29` | `-1` (fixed) | `0` (fixed) | `1.065 / 34.4` |
| Branch 1 (DESY5) | $w_0 w_a$CDM (CPL) | `1649.32` | `-17.92` | `0.00` | `0.3190 +/- 0.0056` | `66.82 +/- 0.54` | `-0.761 +/- 0.056`, `-0.798 +/- 0.235` | `0` (fixed) | `1.093 / 43.2` |
| **Branch 1 (DESY5)** | **Model C (GF, $f_\delta$)** | `1662.55` | `-4.69` | **`+13.23`** | `0.3215 +/- 0.0108` | `67.18 +/- 0.48` | `<= -0.9304` (95% CL) | **`<= 0.1244`** (`0.1661`) | `1.128 / 53.9` |
| Branch 1 (DESY5) | Model C (GF, Kaiser $f_\theta$) | `1662.55` | `-4.69` | `+13.23` | `0.3283 +/- 0.0150` | `67.03 +/- 0.49` | `<= -0.9288` (95% CL) | `<= 0.1887` (`0.2360`) | `1.131 / 50.6` |
| Branch 1 (DESY5) | Model C (unrestr. $w_0$, $f_\delta$) | `1662.55` | `-4.69` | `+13.23` | `0.3215 +/- 0.0121` | `67.27 +/- 0.54` | `-0.970 +/- 0.027` | `<= 0.1506` (`0.2048`) | `1.105 / 48.3` |
| Branch 1 (DESY5) | Model C (GF, BG-only, no $f\sigma_8$) | `1660.49` | `N/A*` | `N/A*` | `0.3273 +/- 0.0159` | `67.12 +/- 0.52` | `<= -0.9331` (95% CL) | `<= 0.1912` (`0.2359`) | `1.110 / 52.0` |
| Branch 1 (DESY5) | Model C (unrestr. $w_0$, free $\sigma_8$) | `1662.50` | `-4.74` | `+13.18` | `0.3305 +/- 0.0199` | `67.31 +/- 0.58` | `-0.986 +/- 0.036` | `<= 0.2821` (`0.3859`) | `1.214 / 59.5` |
| **Branch 2 (Pantheon+)** | Flat $\Lambda$CDM | `1423.49` | `0.00` | `+7.52` | `0.3016 +/- 0.0039` | `68.40 +/- 0.31` | `-1` (fixed) | `0` (fixed) | `1.073 / 35.7` |
| Branch 2 (Pantheon+) | $w_0 w_a$CDM (CPL) | `1415.98` | `-7.52` | `0.00` | `0.3110 +/- 0.0058` | `67.60 +/- 0.60` | `-0.851 +/- 0.057`, `-0.521 +/- 0.221` | `0` (fixed) | `1.087 / 49.0` |
| **Branch 2 (Pantheon+)** | **Model C (GF, $f_\delta$)** | `1422.49` | `-1.01` | **`+6.51`** | `0.3154 +/- 0.0092` | `67.61 +/- 0.48` | `<= -0.9443` (95% CL) | **`<= 0.0973`** (`0.1328`) | `1.111 / 64.3` |
| Branch 2 (Pantheon+) | Model C (GF, Kaiser $f_\theta$) | `1422.49` | `-1.01` | `+6.51` | `0.3203 +/- 0.0138` | `67.52 +/- 0.48` | `<= -0.9478` (95% CL) | `<= 0.1567` (`0.2074`) | `1.135 / 54.7` |
| **Branch 3 (All-5)** | Flat $\Lambda$CDM | `3077.93` | `0.00` | `+16.73` | `0.3050 +/- 0.0035` | `68.13 +/- 0.27` | `-1` (fixed) | `0` (fixed) | `1.057 / 31.9` |
| Branch 3 (All-5) | $w_0 w_a$CDM (CPL) | `3061.21` | `-16.73` | `0.00` | `0.3153 +/- 0.0044` | `67.15 +/- 0.43` | `-0.832 +/- 0.043`, `-0.546 +/- 0.187` | `0` (fixed) | `1.116 / 51.3` |
| **Branch 3 (All-5)** | **Model C (GF, $f_\delta$)** | `3070.66` | `-7.28` | **`+9.45`** | `0.3180 +/- 0.0080` | `67.20 +/- 0.41` | `<= -0.9298` (95% CL) | **`<= 0.0934`** (`0.1260`) | `1.136 / 56.2` |

*\*Note:* The `BG-only` suite omits the 3 SDSS DR12 $f\sigma_8$ data points and has no separate BG-only $\Lambda$CDM or $w_0 w_a$CDM MCMC baseline; its purpose is isolating the pure geometric background bound (`beta <= 0.1912`) vs the full `f_delta` bound (`0.1244`).

### 3.3 Profile Falsification of Wave 11's Apparent-Phantom Benchmarks

Why did DESY5 alone permit `beta <= 0.1244` while Pantheon+ (`<= 0.0973`) and All-5 (`<= 0.0934`) falsify `beta >= 0.10`, even though Wave 11 predicted `23%-32%` growth suppression at fixed $\Omega_{m0}$? Freeing $\Omega_{m0}$ exposes two distinct physical regimes:
1. **Wave 11's apparent-phantom benchmarks (`w0_micro = -0.85..-0.88`, `beta = 0.10..0.15`) are falsified at `5.12-8.57 sigma`:** Raising $w_{\text{shift}} = w_0^{\text{micro}} + \beta/3$ to `-0.83..-0.80` forces $\Omega_{m0} \to 0.357\text{-}0.374$ and $H_0 \to 63.9\text{-}64.7\text{ km/s/Mpc}$, producing simultaneous $\Delta\chi^2$ penalties relative to flat $\Lambda$CDM (`chi2_planck = 2.66`, `chi2_desi = 13.20`, `chi2_sdss = 2.26` on DESY5) of `+19.8` to `+26.2` in Planck PR3 (`+20.9` to `+27.5` under $f_\theta$), `+11.0` to `+17.0` in DESI DR2, and `+3.3` to `+6.2` in SDSS $f\sigma_8$ under $f_\delta$. Switching to Kaiser $f_\theta$ removes the SDSS penalty (`Delta chi^2_sdss = -0.3` to `-0.4`), yet Planck + DESI + SNe geometry alone still excludes these benchmarks at `5.12-8.17 sigma`.
2. **Pure vacuum-decay corner (`w0_micro = -1.00`, `beta = 0.10`):** When $w_0^{\text{micro}}$ is pinned to `-1`, $w_{\text{shift}} = -0.967$ stays close to $\Lambda$CDM, and raising late-time $\Omega_{m0} \to 0.331$ while holding CMB early matter density near $\tilde{\Omega}_m = 0.308$ partially offsets the Hubble-friction growth drop (`f_delta sigma_8(0.51) = 0.424` on DESY5 and `0.423` on Pantheon+, instead of Wave 11's fixed-$\Omega_{m0}$ drop to `~0.35`). That compensation lets `(-1.00, 0.10)` reach `Delta chi^2 = -2.17` vs $\Lambda$CDM on DESY5, yet it still fails to match DESI DR2 + DESY5 dynamical dark energy by **`+15.75` (`3.97 sigma` worse than $w_0 w_a$CDM)**.

**Table B2. Profile-Likelihood Falsification of Wave 11 Model C Benchmarks (Free $\Omega_{m0}, H_0, \omega_b, \sigma_{8,\text{init}}$)**

| Wave 11 Benchmark $(w_0^{\text{micro}}, \beta)$ | $w_{\text{shift}}$ | RSD Mode | DESY5 $\Omega_{m0}$ ($\tilde{\Omega}_m$) | DESY5 $\Delta\chi^2_{\Lambda\text{CDM}}$ ($\sigma$) | DESY5 $\Delta\chi^2_{\text{CPL}}$ ($\sigma$) | Pantheon+ $\Delta\chi^2_{\Lambda\text{CDM}}$ ($\sigma$) | Pantheon+ $\Delta\chi^2_{\text{CPL}}$ ($\sigma$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(-0.95, 0.02)` mild coupling | `-0.9433` | $f_\delta$ | `0.3159` (`0.3111`) | `-4.37` (`0.00`) | `+13.55` (`3.68`) | `+1.12` (`1.06`) | `+8.64` (`2.94`) |
| `(-0.92, 0.05)` moderate | `-0.9033` | $f_\delta$ | `0.3295` (`0.3172`) | `+0.87` (`0.93`) | `+18.79` (`4.33`) | `+9.67` (`3.11`) | `+17.18` (`4.15`) |
| **`(-0.85, 0.10)` Wave 11 target** | `-0.8167` | $f_\delta$ | `0.3577` (`0.3315`) | **`+37.43` (`6.12`)** | **`+55.35` (`7.44`)** | **`+51.58` (`7.18`)** | **`+59.10` (`7.69`)** |
| **`(-0.85, 0.10)` Wave 11 target** | `-0.8167` | $f_\theta$ | `0.3571` (`0.3309`) | **`+33.73` (`5.81`)** | **`+51.65` (`7.19`)** | **`+47.86` (`6.92`)** | **`+55.37` (`7.44`)** |
| **`(-0.85, 0.15)` Wave 11 target** | `-0.8000` | $f_\delta$ | `0.3738` (`0.3346`) | **`+50.98` (`7.14`)** | **`+68.90` (`8.30`)** | **`+65.89` (`8.12`)** | **`+73.40` (`8.57`)** |
| **`(-0.85, 0.15)` Wave 11 target** | `-0.8000` | $f_\theta$ | `0.3729` (`0.3337`) | **`+44.39` (`6.66`)** | **`+62.30` (`7.89`)** | **`+59.25` (`7.70`)** | **`+66.77` (`8.17`)** |
| **`(-0.88, 0.15)` Wave 11 target** | `-0.8300` | $f_\delta$ | `0.3676` (`0.3295`) | **`+32.30` (`5.68`)** | **`+50.22` (`7.09`)** | **`+45.81` (`6.77`)** | **`+53.33` (`7.30`)** |
| **`(-0.88, 0.15)` Wave 11 target** | `-0.8300` | $f_\theta$ | `0.3668` (`0.3286`) | **`+26.18` (`5.12`)** | **`+44.10` (`6.64`)** | **`+39.64` (`6.30`)** | **`+47.16` (`6.87`)** |
| `(-1.00, 0.10)` pure vacuum decay | `-0.9667` | $f_\delta$ | `0.3312` (`0.3081`) | `-2.17` (`0.00`) | `+15.75` (`3.97`) | `+1.26` (`1.12`) | `+8.77` (`2.96`) |

![Figure 2: Joint Free-Omega_m MCMC Confrontation of Wave 11 Model C Across All 5 Live Cosmology Datasets](figures/fig2_model_c_joint_mcmc_desidr2_fs8_sne_planck.png)

---

## 4. Front C: NASA HEASARC Multi-Messenger Strong-Gravity, LIV, and Kerr Spin Bounds

### 4.1 Separation of Layer-1 Catalog Bounds vs Layer-2 External Spectroscopic Anchors

Inspection of the live Gate 0 HEASARC VOTables revealed three schema boundaries that `front_c_heasarc_multimessenger_bounds.py` documents explicitly and never conflates:
- `fermi_gbm_bright` (`500` brightest GRBs) stores `name`, `ra`, `dec`, `trigger_time`, `t90`, `fluence`, and `flux_1024`; it does not carry `flnc_*` $E_{\text{peak}}$ spectral fits or spectroscopic redshifts.
- `ixpe_master` (`268` pointings, `78.12 Ms` total, median `149.4 ks`, max `2,186.7 ks` on Perseus Cluster) stores `name`, `ra`, `dec`, `exposure_1`, `end_time`, and `title`; it does not store reduced polarization degrees (`PD%`).
- `nicer_master_deep` (`500` $>10\text{ ks}$ observations, `10.22 Ms` total, median `19.4 ks`, max `35.1 ks`) has blank `target_class` strings in all 500 cached rows; target classes (`207` Pulsar/NS, `55` NS XRB, `23` AGN/Blazar, `14` BH XRB, `6` Magnetar, `195` Other) are inferred deterministically from catalog target names, including deep neutron-star EOS anchors `PSR J0030+0451` (`1,014.0 ks`), `PSR J0740+6620` (`650.8 ks`), and `PSR J1231-1411` (`474.8 ks`).

Accordingly, all Front C bounds are stratified into **Layer 1** (derived purely from live cached VOTable columns, detector passbands, and fiducial cosmology) and **Layer 2** (live cached catalog detections cross-matched to published photon-tagged TeV/GeV/X-ray spectroscopic measurements).

### 4.2 Fermi GBM & IXPE LIV / Vacuum-Birefringence Scale Confrontation

The live Fermi GBM top-500 distribution spans `t90 in [0.576, 984.1] s` (median `48.9 s`, `2` short GRBs with `t90 < 2 s`: `GRB181222841` at `0.576 s` and `GRB250612620` at `1.616 s`) and 10-1000 keV fluence `1.96e-5` to `3.884e-2 erg/cm^2` (rank #1 brightest: `GRB221009553`), with isotropic sky dipole `r = 0.0246` (below the isotropic expectation `0.0775`).

For IXPE vacuum-birefringence survival bounds ($\Delta\phi \le \pi/2$ across 2-8 keV), positive linear polarization detection is required; `3C 273` (which yielded only an IXPE 99% CL upper limit, `~<= 9%`) is therefore tracked in `front_c_results.json` with `detected_pd = false` and excluded from the lower bounds below. Among the four IXPE blazars with positive 2-8 keV polarization detections (`Mrk 421`, `Mrk 501`, `1ES 1959+650`, and `BL Lac`), `BL Lac` ($z = 0.069$) sets the tightest detected limit while `Mrk 501` ($z = 0.034$, `2,603.8 ks`) provides the deepest exposure.

**Table C1. Separated Layer-1 Catalog vs Layer-2 Photon-Tagged LIV and Birefringence Bounds vs Wave 10 / Bridge B**

| Layer & Source | Live Cached Provenance | Observable / Band | Derived Lower Bound (GeV) | Ratio vs Wave 10 $M_s$ (`1.869e17 GeV`) | Ratio vs Bridge B $M_{\text{new},\min}$ (`7.68e17 GeV`) | Compatibility Verdict |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **Layer 1:** GBM shortest $t_{90}$ (`GRB181222841`) | `t90 = 0.576 s`, rank 277 (`z=1.0` fid.) | Dim-5 `E_QG,1` (NaI 1 MeV / BGO 40 MeV) | `8.82e14` / `3.53e16` | `0.0047x` / `0.189x` | `0.0011x` / `0.046x` | Catalog duration alone reaches `0.19x M_s` |
| **Layer 1:** GBM shortest $t_{90}$ (`GRB181222841`) | `t90 = 0.576 s`, rank 277 (`z=1.0` fid.) | Dim-6 `E_QG,2` (BGO 40 MeV) | `5.65e7` | `3.02e-10x` | `7.36e-11x` | Weak catalog-only dim-6 baseline |
| **Layer 2:** `GRB 221009A` (BOAT, LHAASO) | `GRB221009553`, rank #1, `fl=0.03884 erg/cm^2` | Dim-5 `E_QG,1` (`12.2 TeV`, $z=0.151$) | `1.00e20` (JP check `4.37e19`) | **`535x` above $M_s$** | **`130x` above $M_{\text{new},\min}$** | **FALSIFIES dim-5 LIV at $M_s$ and $M_{\text{new}}$** |
| **Layer 2:** `GRB 221009A` (BOAT, LHAASO) | `GRB221009553`, rank #1, `fl=0.03884 erg/cm^2` | Dim-6 `E_QG,2` (`12.2 TeV`, $z=0.151$) | `6.90e11` (JP check `9.28e11`) | `3.69e-6x` | `8.98e-7x` | **Dim-6 LIV compatible** |
| **Layer 2:** `GRB 190114C` (MAGIC TeV) | `GRB190114873`, rank #11, `t90=116.4 s` | Dim-5 `E_QG,1` / Dim-6 `E_QG,2` (`1 TeV`, $z=0.4245$) | `5.80e18` / `6.30e10` | `31.0x` / `3.37e-7x` | `7.55x` / `8.20e-8x` | Independent TeV confirmation |
| **Layer 2:** `GRB 130427A` (Fermi-LAT) | `GRB130427324`, rank #3, `t90=138.2 s` | Dim-5 `E_QG,1` / Dim-6 `E_QG,2` (`95 GeV`, $z=0.340$) | `1.50e18` / `1.00e10` | `8.03x` / `5.35e-8x` | `1.95x` / `1.30e-8x` | Independent GeV confirmation |
| **Layer 2:** IXPE `Mrk 501` (detected PD `10+/-2%`) | `14` IXPE obs, `2,603.8 ks` (`z=0.034`) | Dim-5 `E_QG,biref` (2-8 keV linear pol.) | `9.12e29` (`\|xi\| < 6.70e-12`) | `4.88e12x` | `1.19e12x` | Deepest IXPE blazar birefringence limit |
| **Layer 2:** IXPE `BL Lac` (detected PD up to `7.6%`) | `4` IXPE obs, `1,189.6 ks` (`z=0.069`) | Dim-5 `E_QG,biref` (2-8 keV linear pol.) | `1.87e30` (`\|xi\| < 3.27e-12`) | `9.98e12x` | `2.43e12x` | **Tightest detected IXPE blazar birefringence limit** |

- **Magnetar QED vs dim-6 Weyl-Maxwell $R F^2$ audit:** Across the three live IXPE/NICER magnetars (`4U 0142+61`: `977.2 ks` IXPE + `96.6 ks` NICER; `1E 1547.0-5408`: `1,526.7 ks` IXPE; `1E 2259+586`: `724.5 ks` IXPE), Bridge B's Lorentz-invariant mass-dimension-6 operator $c_{RF^2} R_{\mu\nu\rho\sigma} F^{\mu\nu} F^{\rho\sigma}/M_{\text{new}}^2$ ($|c_{RF^2}| \le 7.9732$) yields $\Delta n_{RF^2}/\Delta n_{\text{QED}} \le 2.430 \times 10^{-72}$ on `4U 0142+61` (reproducing Wave 10 Pillar 4 to 4 significant digits; `4.104e-71` at $M_s$). IXPE magnetar polarization (`13.5 +/- 0.8%` on `4U 0142+61`, Taverna et al. 2022) therefore probes Euler-Heisenberg QED with zero tension against the Lorentz-invariant EFT sector, while `GRB 221009A` and IXPE blazars force Lorentz invariance ($a_3 = 0$, zero dim-5 LIV) in the UV completion.

### 4.3 IXPE / NICER Kerr Spin Follow-Up Sensitivity Table Mapped to Wave 12 Echo & $U_q$ Comb Curves

Using smooth spin-continuation Leaver QNM roots from $\chi = 0 \to 0.99$, Table C2 links 8 live IXPE/NICER black-hole spin targets to Wave 12's Boltzmann echo reflectivity $|R_B(\omega_{220})|$, Planck-scale echo comb frequency $f_{\text{comb}} = 1/\Delta t_{\text{echo}}$, and $U_q(\mathfrak{sl}_2)_k$ horizon area-quantization gap ($k=4$ vs $k=\infty$).

**Table C2. Cross-Matched Live IXPE/NICER Kerr Spin Targets vs Wave 12 Echo & Area-Comb Observables**

| Target | Live IXPE Obs (ks) | Live NICER Obs (ks) | Lit. $M / M_\odot$, $\chi$ | Wave 12 $\|R_B(\omega_{220})\|$ | $f_{220}$ (Hz) | $\Delta t_{\text{echo}}$ (s) | $f_{\text{comb}}$ (Hz) | $U_q$ Gap $f_{k=4}$ (Hz) | $2\Omega_H / \Delta\omega_{q,\infty}$ | GW Analog Band |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Cyg X-1` | `13` (`952.6`) | `7` (`140.5`) | `21.2`, `0.99` | **`0.8463`** | `1327` | `0.309` | `3.24` | `42.7` | `29.57` | LIGO O5 / ET / CE |
| `GRS 1915+105` | `1` (`144.2`) | `1` (`17.1`) | `12.4`, `0.98` | **`0.7365`** | `2151` | `0.134` | `7.47` | `98.0` | `20.75` | LIGO O5 / ET / CE |
| `4U 1957+11` | `2` (`1263.1`) | `0` (`0.0`) | `4.6`, `0.95` | `0.5799` | `5230` | `0.0343` | `29.2` | `378.8` | `12.82` | LIGO O5 / ET / CE |
| `GX 339-4` | `2` (`192.3`) | `0` (`0.0`) | `9.0`, `0.94` | `0.5133` | `2613` | `0.0632` | `15.8` | `207.0` | `11.61` | LIGO O5 / ET / CE |
| `LMC X-1` | `1` (`562.9`) | `0` (`0.0`) | `10.9`, `0.92` | `0.4475` | `2066` | `0.0693` | `14.4` | `189.2` | `9.89` | LIGO O5 / ET / CE |
| `LMC X-3` (low-spin ctrl) | `4` (`1613.3`) | `1` (`16.9`) | `7.0`, `0.25` | `0.0268` | `1895` | `0.0253` | `39.5` | `514.7` | `1.09` | LIGO O5 / ET / CE |
| `MAXI J1820+070` (ctrl) | `0` (`0.0`) | `4` (`74.5`) | `8.5`, `0.20` | `0.0219` | `1529` | `0.0306` | `32.7` | `426.4` | `0.86` | LIGO O5 / ET / CE |
| `MCG-06-30-15` (SMBH) | `1` (`890.7`) | `0` (`0.0`) | `2.0e6`, `0.98` | **`0.7365`** | `0.0133` | `24,444` | `4.09e-5` | `6.08e-4` | `20.75` | **LISA (mHz)** |

![Figure 3: NASA HEASARC Multi-Messenger QG Scale Ladder and IXPE/NICER Kerr Spin Targets](figures/fig3_heasarc_liv_birefringence_and_spin_targets.png)

---

## 5. Offline Lean 4.36.0 Formal Proofs

`wave13_track4_observational_theorems.lean` formalizes and proves 9 pure-`Init` algebraic identities underlying Fronts A, B, and C, compiling offline (`ELAN_OFFLINE=1`, zero warnings, zero `sorry`, axioms in `{propext, Classical.choice, Quot.sound}`):

| # | Lean Theorem Name | Front | Algebraic Identity Formalized |
| :-: | :--- | :---: | :--- |
| 1 | `matched_filter_psd_cauchy_schwarz` | A | Discrete PSD-weighted Cauchy-Schwarz $\langle d \mid h \rangle_w^2 \le \langle d \mid d \rangle_w \langle h \mid h \rangle_w$ for all $w_k \ge 0$ |
| 2 | `coherent_two_detector_snr_bound` | A | Coherent two-detector bound $(s_1 z_1 + s_2 z_2)^2 \le (s_1^2 + s_2^2)(z_1^2 + z_2^2)$ |
| 3 | `phase_maximized_quadrature_identity` | A | Polarization-quadrature norm identity for phase-maximized complex SNR |
| 4 | `model_c_exact_wcdm_background_identity` | B | Cleared-denominator identity mapping Model C to uncoupled $w$CDM $(\tilde{\Omega}_m, w_{\text{shift}})$ |
| 5 | `model_c_ghost_free_beta_ceiling` | B | Ghost-free ceiling: $w_0^{\text{micro}} \ge -1 \implies \beta \le 3(1 + w_{\text{shift}})$ |
| 6 | `sn_analytic_marginalization_optimal` | B | Optimality of closed-form SN Ia magnitude marginalization $S_0 \chi^2(M) \ge S_0 S_2 - S_1^2$ |
| 7 | `sn_analytic_marginalization_nonneg` | B | Non-negativity of marginalized SN Ia quadratic form $S_0 S_2 - S_1^2 \ge 0$ for $w_k \ge 0$ |
| 8 | `model_c_growth_friction_and_velocity_gap` | B | Hubble-friction enhancement and Kaiser velocity-density gap $f_\theta > f_\delta$ for $\beta > 0$ |
| 9 | `liv_dim5_vs_dim6_scale_hierarchy` | C | Dim-5 vs dim-6 delay hierarchy for $0 < E_\gamma < M_s < E_{\text{QG},1}$ |

---

## 6. Honest Open Limits

1. **Compressed ESA Planck PR3 likelihood vs full Boltzmann perturbation transfer (Front B):** Our Front B MCMC uses the Chen, Huang & Wang (2019) compressed Planck PR3 $(R, \ell_A, \omega_b)$ shift-parameter prior cross-calibrated against the 215 live cached Planck PR3 TT/TE/EE bins (`live sigma(l_A) = +/- 0.0792` vs CHW19 `+/- 0.090`) together with the Planck PR3 $\sigma_8$ amplitude prior (`0.811 +/- 0.006`). Linear growth predictions scale `sig8_init` via $D(z)/D_0(\Lambda\text{CDM}_{\text{fid}})$ without recomputing the matter transfer function $T(k)$ as $\omega_m h^2$ varies (already bracketed by the `free_sig8` ablation). Full Boltzmann codes (CAMB / CLASS) with coupled dark-energy perturbation equations, integrated Sachs-Wolfe (ISW) effects, and CMB lensing $\phi\phi$ spectra are not installed in this offline CPU environment; adding CMB lensing and ISW would tighten, not loosen, the `beta` bound on DESY5.
2. **MCMC Gelman-Rubin diagnostics and finite chain length (Front B):** Across the 14 `emcee` suites (`n_steps = 850-1100`, `n_walkers = 20-24`), $\max \hat{R}$ lies in `1.057-1.136` for the primary models and `1.214` for the flat-direction `unrestricted_free_sig8` ablation, with $N_{\text{steps}} / \tau_{\max} \approx 15\text{-}32$ (below the $50\tau$ rule of thumb because of the $\beta = 0$ prior boundary and $\beta\text{-}\Omega_{m0}$ ridge). Our sharpest falsification conclusions (`5.12-8.57 sigma` exclusion of Wave 11's apparent-phantom benchmarks and `+13.23 / +6.51` Model C deficit vs $w_0 w_a$CDM) rely on deterministic Nelder-Mead profile likelihoods (`chi2_min`), which are unaffected by finite MCMC autocorrelation.
3. **Horizon-injected $(2+1)$D $s=-2$ echo propagation and single-lag Rice upper limits (Front A):** Because Kinnersley $\psi_4$ decays as $\Delta^2$ near the Kerr horizon and forward-time $s=+2$ Teukolsky evolution is linearly anti-damped in Boyer-Lindquist coordinates, direct multi-bounce reflective boundary evolution is executed in the $s = 0$ scalar Kerr $(2+1)$D engine (`rel_residual = 7.70e-5`, Robin ratio `1.8145` vs `1.8000`), while gravitational $s = -2$ Echo 1 propagation evolves the $(2+1)$D Teukolsky PDE from a horizon-injected Boltzmann boundary drive calibrated to Sasaki-Nakamura (`0.87x-1.26x` energy agreement). Secondary Echoes 2-3 in the matched-filter template use empirical $\sqrt{1 + 0.35 n}$ broadening rather than multi-bounce $(2+1)$D PDE runs, and the 90% CL Rice upper limit applies a single-lag likelihood to the window maximum `z_obs_max` without deconvolving the trials factor (yielding conservative limits sensitive to high-tail noise draws such as `GW190517_055101`). A hyperboloidal horizon-penetrating first-order coupled $(\psi_0, \psi_4)$ Teukolsky-Starobinsky evolution remains future work.
4. **O1/O3 LIGO SNR ceiling for Boltzmann echoes (Front A):** Current O1/O3 LIGO ringdowns have primary SNRs `5.65-15.83`, giving expected Wave 12 Boltzmann echo SNRs of only `0.32-0.62`. Live GWOSC data rule out universal Boltzmann-profile reflectivity amplitudes `|R_B| >= 0.65` at 90% CL but cannot yet test Wave 12's predicted Boltzmann echo amplitude (`|R_B| = 0.145-0.334`) without third-generation detectors or O5 stacked high-spin events.
5. **HEASARC catalog schema boundaries and birefringence conventions (Front C):** Cached TAP tables omit GRB redshifts, spectral $E_{\text{peak}}$ (`flnc_*`), IXPE reduced polarization degrees, and NICER `target_class` labels. All high-scale dim-5 falsifications (`GRB 221009A` `1.00e20 GeV`, `BL Lac` `1.87e30 GeV`, `Mrk 501` `9.12e29 GeV`) belong strictly to Layer-2 cross-matched external literature anchors rather than pure Layer-1 TAP catalog columns. Dimensionless birefringence limits follow the standard $|\xi| = M_{\text{Pl}} / (2 E_{\text{QG,biref}})$ phase-lag convention, and magnetar $\Delta n_{\text{QED}}$ uses the weak-field Euler-Heisenberg formula even at $B > B_{\text{QED}}$ (inconsequential at the $\sim 10^{-72}$ ratio).
6. **Scope of Lean 4 proofs and single-family review:** The 9 Lean 4.36.0 theorems certify algebraic identities over `Int` lists and cleared-denominator polynomials and do not formally verify floating-point ODE/PDE solvers or MCMC samplers. Independent code and trail review in this session was performed within the same Gemini model family (`pro` review subagent); cross-family audit remains recommended before journal submission.

---

## 7. Reproducibility and Verification Commands

All code, proofs, figures, and tests execute offline on local CPU from the repository root (with `$QG_DATA_CACHE` pointing to the Gate 0 observational cache):

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 exploratory/wave13_track4_live_observational_tests/front_a_kerr_teukolsky_gwosc.py
python3 exploratory/wave13_track4_live_observational_tests/front_b_cosmology_mcmc_model_c.py
python3 exploratory/wave13_track4_live_observational_tests/front_c_heasarc_multimessenger_bounds.py
"$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean" exploratory/wave13_track4_live_observational_tests/wave13_track4_observational_theorems.lean
python3 exploratory/wave13_track4_live_observational_tests/make_track4_figures.py
pytest -p no:cacheprovider -v exploratory/wave13_track4_live_observational_tests/test_wave13_track4.py
```

---

## Attention

- **Major Scientific Revision to Wave 11 Pillar 4:** Freeing $\Omega_{m0}$ across live DESI DR2 + SDSS $f\sigma_8$ + SNe + Planck PR3 falsifies Wave 11's apparent-phantom Model C benchmarks (`w0_micro = -0.85..-0.88, beta = 0.10..0.15`) at `5.12-8.57 sigma` and proves Model C cannot reproduce DESI DR2 + SNe dynamical dark energy (`Delta chi^2 = +13.23` worse than $w_0 w_a$CDM on DESY5, `+6.51` worse on Pantheon+). Follow-up cosmological dark-energy models in Wave 14+ must depart from constant-$w_{\text{shift}}$ algebraic equivalence.
- **Branch Nuance on $\beta \ge 0.10$:** Pantheon+ (`beta <= 0.0973`) and All-5 (`beta <= 0.0934`) falsify $\beta \ge 0.10$ at 95% CL under $f_\delta\sigma_8$, while DESY5 alone leaves a narrow pure-vacuum-decay corner (`w0_micro ~ -1`) up to `beta <= 0.1244` (`0.1887` under Kaiser $f_\theta$).
- **UV Symmetry Constraint from HEASARC:** `GRB 221009A` (`E_QG,1 >= 1.00e20 GeV`) and IXPE detected blazars (`BL Lac` `1.87e30 GeV`, `Mrk 501` `9.12e29 GeV`) rule out linear dim-5 Lorentz violation at Wave 10's species scale $M_s$ and Bridge B's $M_{\text{new}}$ by 2-13 orders of magnitude, requiring Lorentz invariance ($a_3 = 0$) in the UV completion while leaving dim-6 LIV and dim-6 $R F^2$ operators intact.
- **Independent Audit Fixes Applied (`pro` subagent, same Gemini family):** Caught and fixed an unexecuted `NameError` in `front_a_kerr_teukolsky_gwosc.py` (now re-run end-to-end), removed the IXPE upper-limit target `3C 273` from birefringence survival bounds, corrected Table B1's `BG-only` row and `14`-suite count, aligned `dim-6 R F^2` terminology, and expanded `test_wave13_track4.py` to test $(2+1)$D $s=-2$ evolution, matched filtering, cosmology likelihood evaluation, and report-to-JSON consistency.
- **Next-Stage Compute Decision (Optional):** Extending Front B with a full Boltzmann code (CAMB/CLASS) and $3\times$ longer `emcee` chains (`n_steps >= 3000`) to drive $\max \hat{R} < 1.02$ everywhere requires ~25 min local CPU if journal-ready posterior precision on the narrow `w0_micro ~ -1` DESY5 corner is needed.
