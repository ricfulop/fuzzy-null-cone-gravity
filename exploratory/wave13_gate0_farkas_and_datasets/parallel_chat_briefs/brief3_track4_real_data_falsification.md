# Standalone Parallel Chat Brief 3 — Track 4: Live Observational Falsification (LIGO GWOSC, DESI DR2, SDSS `f*sigma_8`, DES-SN5YR, Pantheon+, ESA Planck PR3, NASA HEASARC)

**Recommended Model:** `gemini-4-neon-high` or `claude-opus-5.5` (effort `max`/`ultracode`)
**Remote Compute Budget:** `$0` (strictly local CPU + shared persistent observational cache).
**Goal:** Replace `(1+1)`D RW synthetic black-hole waveforms and fixed-`Omega_m0` cosmological approximations with live real-data falsification across all cached multi-messenger datasets via Wave 13 Gate 0's `dataset_loaders.py`.

---

## Copy-Paste Prompt

You are executing **Track 4** of the Quantum Gravity ToE roadmap: testing Wave 11 & Wave 12's quantum-gravity predictions directly against **real observational datasets** cached and SHA-256 verified in Wave 13 Gate 0.

### 1. Repository, Live Dataset Hub & Branch Rules
- Repository root: `/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_5269026d-ff28-4b2b-8632-eaeb84be80ff`
- Read these files first:
  - `AGENTS.md`, `exploratory/wave12_synthesis/report.md`
  - Wave 13 Gate 0 Dataset Hub:
    - `exploratory/wave13_gate0_farkas_and_datasets/dataset_loaders.py` (API: `load_gwosc_strain`, `load_desi_dr2_bao`, `load_sdss_dr12_fs8`, `load_desy5_sn`, `load_pantheon_plus_sn`, `load_planck_pr3_spectra`, `load_heasarc_table`)
    - `exploratory/wave13_gate0_farkas_and_datasets/datasets_manifest.json`
    - Persistent cache path (`QG_DATA_CACHE`): `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache`
  - Prior theory models to confront:
    - Wave 12 Pillar 1 (`exploratory/wave12_pillar1_bh_interior_and_echoes/`): `report.md`, `module1b_rw_zerilli_echo_microphysics.py`, `module1d_kerr_superradiant_echo_phase.py`
    - Wave 11 Pillar 4 (`exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/`): `report.md`, `module4a_flrw_ii1_cosmology_desi.py` (Model C at lines 455–905!)
- Branch discipline:
  - Branch from Gate 0 (`research/wave13-gate0-farkas-and-datasets-2026-12-02`) into `research/wave13-track4-live-observational-tests-2026-12-02`.
  - Keep ALL code/reports/JSONs/figures inside `exploratory/wave13_track4_live_observational_tests/`.
  - **CRITICAL:** Do NOT copy or `git add` any raw `.hdf5`, `.cov`, `.csv`, `.dat`, `.vot` dataset binaries into the Git repo! Import them directly at runtime via `dataset_loaders.py` from `QG_DATA_CACHE`. Never `git push` or open a PR. Spend `$0` remote GPU.

### 2. Three Live Observational Falsification Fronts
1. **Front A — `(2+1)`D Time-Domain Kerr Teukolsky Evolutions on Live LIGO GWOSC Strain (`GW150914`, `GW190521`, `GW190517_055101`):**
   - Wave 12 Pillar 1 used frequency-domain 1D Sasaki–Nakamura + `(1+1)`D RW synthetic templates and predicted frame-shifted Boltzmann echoes grow at high spin (`|R_B(w_220)| = 0.1415` at `chi = 0.68`, `0.8463` at `chi = 0.99`, dependent on `r_wall` & SN phase).
   - Build a **true `(2+1)`D time-domain axisymmetric Kerr Teukolsky (`m = 2`) PDE solver** in hyperboloidal / Boyer–Lindquist tortoise coordinates `(t, r_*, theta)` with physical Boltzmann / finite-`k` `U_q(sl_2)_k` inner reflective boundary condition at `r_* = -x_wall`, verifying convergence and energy/flux balance as a positive control.
   - Using real Welch PSD noise whitening + matched filtering on **live H1 and L1 4 kHz strain** from `load_gwosc_strain("GW150914")`, `load_gwosc_strain("GW190521")`, and `load_gwosc_strain("GW190517_055101")`, measure real single-event & coherent H1+L1 matched-filter log-likelihood ratios / `90%` upper limits on echo amplitude `|R_B|` (including `chi`-dependent superradiant phase / `k` comb spacing) — explicitly running injection-recovery positive controls AND time-slide off-source negative controls!
2. **Front B — Full Joint Free-`Omega_m` MCMC Test of Wave 11 Model C (`Q = beta * H * rho_DE`) Across DESI DR2 + SDSS `f*sigma_8` + DESY5 + Pantheon+ + ESA Planck PR3:**
   - Wave 11 Pillar 4 (`module4a_flrw_ii1_cosmology_desi.py`, caveat #2) warned that Model C's apparent phantom fit on fixed `Omega_m0` maps to shifted `(Om_tilde ~ 0.272)` and predicts `-22.8%..-31.8%` growth suppression in `f*sigma_8(z)` at `z = 0.5`.
   - Using `emcee` on ALL FIVE real datasets loaded via `dataset_loaders.py` — `load_desi_dr2_bao()` (`13 x 13` covariance), `load_sdss_dr12_fs8()` (`9 x 9` covariance incl. `f*sigma_8`), `load_desy5_sn()` (`1829` SNe + `cov_sys`), `load_pantheon_plus_sn()` (`1701` SNe + `STAT+SYS`), and ESA Planck PR3 acoustic shift-parameter / compressed `TT/TE/EE` likelihood calibrated directly against `load_planck_pr3_spectra()` (explicitly document compressed vs full Boltzmann `CAMB`/`CLASS` scope unless installed cleanly via `uv` CPU without breaking offline runs!) — derive **exact 95% CL upper bounds on `beta` and `w_0`**, `Delta chi^2` vs flat `LCDM` and `w0waCDM`, and determine definitively whether live `f*sigma_8` + DESI DR2 + CMB + SNe **falsify `beta >= 0.10`**, as flagged in Wave 11's open caveats!
3. **Front C — NASA HEASARC Multi-Messenger Strong-Gravity & Lorentz-Invariance Bounds (Fermi GBM, IXPE, NICER):**
   - Load live catalogs via `load_heasarc_table("fermi_gbm_bright")` (`500` brightest GRBs including `GRB221009553`), `load_heasarc_table("ixpe_master")` (`268` deep X-ray polarimetry pointings), and `load_heasarc_table("nicer_master_deep")` (`500` deep NS/BH timing targets).
   - Compute concrete physical bounds anchored in the real catalog distributions (`t90`, `fluence`, `E_peak` from Fermi GBM `flnc_*` columns; X-ray polarization degree / exposure depths from IXPE; exposure & target classes from NICER): e.g., quadratic/linear Lorentz-invariance-violation quantum-gravity scale `E_QG,1`, `E_QG,2` (and vacuum-birefringence/species-scale compatibility vs Wave 10's `M_s = 1.87e17 GeV` & Bridge B `M_new`), plus concrete observational follow-up sensitivity table linking NICER/IXPE Kerr spin targets to Wave 12's `U_q` area-comb / echo spin curve. Clearly separate catalog-level bounds from spectral/photon-tagged individual-event bounds.

### 3. Verification, Figures & Delivery Standards
- Thread/env discipline:
  `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`
- Lean 4.36.0 (`ELAN_OFFLINE=1`): prove exact algebraic identities for your Kerr matched-filter inner product / cosmological Friedmann-growth consistency identities (`0` warnings, `0` `sorry`, clean `#print axioms`).
- 300-dpi Arial-only PNG/PDF/SVG figures under `exploratory/wave13_track4_live_observational_tests/figures/`, `/opt/homebrew/bin/pdffonts` verified strictly `ArialMT`/`Arial-BoldMT`, zero `$...$` mathtext, visually inspected via `read_file`.
- Strict `allow_nan=False` JSONs, zero banned 3-letter tokens (`chr(111)+chr(114)+chr(120)`), `decisions.tsv`, `report.md` (with Honest Open Limits), and `test_wave13_track4.py` passing `pytest -p no:cacheprovider -v` (`0` skips).
- Commit cleanly on `research/wave13-track4-live-observational-tests-2026-12-02` and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track4-live-observational-tests-2026-12-02/`.
