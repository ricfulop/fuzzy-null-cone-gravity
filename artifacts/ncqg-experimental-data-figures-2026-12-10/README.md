# NCQG Experimental Data Archive and Six Landmark Vector Figures

This directory holds the curated published experimental and astronomical dataset archive and six publication-grade multi-panel vector figures for Phase 2A Track 1 (`NCQG-EXP-DATA-FIGURES`), anchored to `origin/main` commit `09fb05bf13a8d0df4755512c61eb9338217d6476` (PR #107). A byte-identical archival mirror resides at `artifacts/ncqg-experimental-data-figures-2026-12-10/`.

## Scope, Custody, and Compute Policy

- **Baseline commit:** `09fb05bf13a8d0df4755512c61eb9338217d6476` (PR #107).
- **Local branch:** `research/ncqg-experimental-data-figures-2026-12-10`.
- **Compute policy:** Local CPU only (`$0` cloud spend, zero remote or GPU runs launched).
- **Strict file scope:** All files are confined exclusively to `exploratory/ncqg_experimental_data_figures/` and its byte-identical mirror `artifacts/ncqg-experimental-data-figures-2026-12-10/`. No files in `paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`, `paper-draft/`, or any `exploratory/wave*` lane are modified.
- **Provenance separation:** Every dataset record, CSV row, JSON block, and figure legend explicitly distinguishes three categories:
  1. `published_experimental_data`: primary peer-reviewed experimental measurements, exclusion bounds, and astronomical observations with exact DOI/arXiv citations, confidence levels, and uncertainties.
  2. `published_future_reach`: published projected sensitivities and ongoing late-2026 survey hardware (always plotted with dashed/open styling and never conflated with finished constraints).
  3. `archived_c1a_n1_model`: exact numerical outputs loaded directly from 16 SHA-256-pinned archived files on `09fb05bf13a8d0df4755512c61eb9338217d6476` (`wave51_unified_desert_cosmo_r5`, `wave52_toe_unified_verifier`, `wave53_hardening_b4_page_6pt`, `wave49_moonshot_cc_dynamical_p3d`, `wave47_desert_complete_stability_unification_neutrinos`, `wave48_*`, `wave39_C_*`, `moonshot4_deep_qg_scorecard`, `attack3_powerlaw_5pt_klt`).

## Directory Contents

- `design_gate.json` -- Pinned baseline commit, 16 archived source SHA-256 digests, forbidden ancestor list, font/DPI policy, and byte-level hygiene rules.
- `build_data_archive.py` -- Deterministic generator and `--check` verifier for the 17 curated files under `data/`.
- `figstyle.py` -- Shared publication typography (Arial/Helvetica-only sans-serif), Okabe-Ito colorblind-safe palette, and PDF/SVG/PNG triplet exporter with `pdffonts` enforcement.
- `make_figures.py` -- Deterministic generator and `--check` auditor for all six multi-panel figures under `figures/`.
- `reproduce.py` -- End-to-end portable custody, ancestry, mirror-parity, hygiene, data, figure, and test verifier.
- `data/` -- `provenance_manifest.json` (40 primary sources) plus six figure-keyed JSON bundles and ten tidy CSV tables.
- `figures/` -- Six landmark vector figures (`fig01` through `fig06`), each in `.pdf`, `.svg`, and 300-dpi `.png`, plus `figure_captions.json` and `figure_audit.json`.
- `report.md` -- Complete scientific report, 40-source citation provenance table, observatory disclosures, honest quarantine boundaries, and standalone figure captions.
- `tests/test_data_figures.py` -- Full automated verification suite (`pytest -W error`).

## Landmark Figures

1. `figures/fig01_60_decades_grand_panorama.{pdf,svg,png}` -- 61 orders of magnitude from Planckian and confining-gluon scales (`0.25 GeV`) to the DESI DR2 + CMB Hubble horizon (`1.36e26 m`), with quarantined dark-energy scale (`Str(M^0) = -129`).
2. `figures/fig02_microscopic_gluons_to_unification.{pdf,svg,png}` -- 32 published QCD `alpha_s(Q)` measurements (`1.78` to `1007 GeV`) launching into exact two-loop `C1a-N1` unification (`M_U = 1.679e16 GeV < Lambda_sp`, `343/343` `+/- 3 sigma` pass), five-field scalar copositivity, and `AMD-01` coupled EFT positivity (`72/72` live admissions, `8/8` controls rejected).
3. `figures/fig03_qg_landscape_rival_kills.{pdf,svg,png}` -- 4D graviton EFT positivity and causality obstruction map (`14/14` non-string KLT trees, Asymptotic Safety/FRG `Phi_min = 1.8003`, Fakeon/Lee-Wick `5.013 sigma_t` advance, Causal-Set UHP pole, pure matrix `O(1)` spin-2 gap, Wave 48 `alpha = 1` cusp) and structured pass/fail matrix (`0/24` Moonshot-4, `0/16` Wave 39-C) versus `Type II` / `C^infty` KLT + `C1a-N1` with explicit Boundary 1-3 quarantine badges.
4. `figures/fig04_underground_dark_matter_neutrinos.{pdf,svg,png}` -- Published haloscope and astrophysical axion bounds (`ADMX`, `CAPP-MAX`, `HAYSTAC`, `TASEH`, `CAST`, HB stars) + `ALPHA`/`MADMAX` projections vs `C1a-N1 PQ_A` (`30.06 microeV`); `NuFIT 6.0` + `KamLAND-Zen 800`/`GERDA`/`CUORE` + `LEGEND-1000`/`nEXO` vs exact Dirac `m_beta_beta = 0`; small-scale DM substructure bridging `Dragonfly` UDGs, the JWST `MACS J0416` "Mothra" millilens (`10^4` to `2.5e6 M_sun`), the ongoing 2026 `MOTHRA` 1,140-lens survey, and the Nancy Grace Roman Space Telescope (launched Aug 30, 2026; Dec 7, 2026 first-light commissioning disclosure + projected GBTDS microlensing reach).
5. `figures/fig05_cosmic_cmb_baryons_de_quarantine.{pdf,svg,png}` -- `Planck 2018 + BICEP/Keck BK18` `(n_s, r)` contours + `Simons Observatory`/`LiteBIRD` reaches vs `C1a-N1` covariant singlet inflation `(0.964896, 0.003567)`; `Planck + BBN` `eta_B` and `N_eff` vs four-way converged off-shell Dirac leptogenesis; `DESI DR2 + CMB` dark-energy posteriors beside the quarantined Wave 49 radiative vacuum-energy obstructions.
6. `figures/fig06_quantum_to_eht_ligo_horizons.{pdf,svg,png}` -- Black-hole horizon area ladder across 94 orders of magnitude from quantum area rungs (`A = 2^10..2^24 ell_P^2`, `A_min(411) = 1.177e6 ell_P^2`, `O(A^-2)` Lorentz commutator defect decay) to published `LIGO-Virgo` (`GW150914`, `GW190521`) and `Event Horizon Telescope` (`Sgr A*`, `M87*`) horizon areas, paired with Wave 53 PR #107 512-rotation basis-invariant Page-curve ablation observables (`max spread <= 6.68e-14`).

## Verification Commands

Run from `exploratory/ncqg_experimental_data_figures/` (or identically from `artifacts/ncqg-experimental-data-figures-2026-12-10/`):

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B build_data_archive.py --check
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error make_figures.py --check
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
```

To rebuild the curated data archive and regenerate all six vector figures deterministically from scratch on local CPU:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B build_data_archive.py
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error make_figures.py
```
