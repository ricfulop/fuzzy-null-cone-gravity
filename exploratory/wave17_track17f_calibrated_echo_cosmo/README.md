# Wave 17 Track 17F: gate-matched calibrated echo search and the A_L-robust phantom test

Every statement here is **phenomenological**. Every echo bank row is a conditional phenomenological injection:
no derived nonzero echo exists within the tested hypothesis class (17E; X17E), and that claim is conditional
because Paper II's projected self-energy Sigma_P has not been computed at a Kerr port. Every phantom statement
names its SN sample and carries the A_L treatment. Results and verdicts are in `report.md`; the machine-readable summary is `track17f_handoff.json`.

## Layout

| Path | What it is |
|---|---|
| `acquisition/` | Strain and likelihood acquisition scripts and their logs (URLs, sha256, every failure) |
| `data_manifest.json` | sha256 of every input; `common.pinned()` refuses a file whose hash differs |
| `falsifier_dossier_v2.json`, `_v2_1_addendum.json`, `_v2_2_addendum.json` | Pre-registration (sha256 and times in `decisions.tsv` D17, D21, D22) |
| `bank.py`, `bank_summary.json` | 64 conditional rows, 16 thermal rows (separate family), 8 Ohmic gamma = 1 null rows, 24 gain-flagged rows excluded |
| `echo_core.py`, `echo_search.py` | Whitening, IMR-peak fit, gate, statistic, background, exchangeability, injections, null controls, on-source, combination |
| `cosmo_like.py` | Likelihood blocks: plik-lite, low-l TT/EE, PR4 lensing, ACT DR6 lensing, CamSpec PR4, ACT DR6 lite, DESI DR2 BAO, three SN samples |
| `cosmo_reference.py` | Runnability tests against each package's reference values (`cosmo_reference*.json`) |
| `cosmo_fit.py` | A_L-free profile fits: LCDM, CPL, non-phantom, freezing, thawing |
| `cosmo_grid.py` | CAMB (w0, wa) grid, linear nuisance profile, seeds, calibration at 9 null points, validation, and the 200,000-simulation supplement at the Lambda corner (grid-box sensitivity) |
| `cosmo_robustness.py` | Q at the exact best fits re-evaluated with AccuracyBoost 2, recfast_planck and the ACT package accuracy (first order, no re-profiling) |
| `lean/Track17FArithmetic.lean`, `verify_lean.py` | Window-count, rank-to-p, trials and Sidak arithmetic (pure Init) with live mutations |
| `make_figures.py`, `figures/` | Figures (Arial, 300-dpi PNG + PDF) |
| `make_handoff.py`, `track17f_handoff.json` | Headline numbers recomputed from the result files, and the verdicts |
| `test_track17f.py` | Hygiene, headline consistency (every handoff leaf), mutation tests |
| `reproduce.py` | Every stage and its exact command |

## Environments

* Echo, Lean, figures, tests: system `python3` (numpy, scipy, matplotlib) with `-s`.
* Cosmology: `uv run --isolated --no-project --python 3.12 --with numpy==2.5.5 --with scipy==1.18.1 --with camb==2.0.5 python -s ...`.
* Period check: the same with `camb==1.5.9` (reproduces the ACT DR6 lite and lensing package tests; see `cosmo_reference_period_camb.json`).
* Thread caps OMP/OPENBLAS/MKL/VECLIB = 2, TORCH = 4; `ELAN_OFFLINE=1`; `PYTHONDONTWRITEBYTECODE=1`.
* Large intermediates (whitened strain, CAMB grids, simulated Q arrays) live in
  `scratch-db17dab4/wave17-track17f-cache/` and are not part of the repository.

## Run

```
python3 -s reproduce.py              # list stages
python3 -s reproduce.py --run lean,figures,handoff,tests
python3 -s -m pytest -p no:cacheprovider -W error -v test_track17f.py
```

The CAMB grids take about 40 min (lmax 3000) and 90 min (lmax 6400) on 2 threads; each Q calibration uses
20,000 simulations at each of 9 null points.
