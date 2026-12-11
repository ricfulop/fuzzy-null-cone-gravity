# Null-Cone Quantum Gravity 0: AI Discovery Methodology

Introductory and methodology paper for the Null-Cone Quantum Gravity series (`paper0_ncqg_ai_methodology.pdf`, 12 pages). This folder owns the manuscript, BibTeX bibliography, anonymized audited telemetry archive, three Arial-only vector figures, editorial and hygiene scanner, offline verifier, and test suite.

## Contents

- `paper0_ncqg_ai_methodology.tex` and `references_ncqg.bib`: single-column review manuscript (`article` 11pt, 0.95 in margins) and verified bibliography.
- `paper0_ncqg_ai_methodology.pdf`: compiled 12-page PDF matching `reviewed_pdf_sha256.json`.
- `telemetry_audit.py`: extracts and verifies Git custody, the December 1 baseline, repository and Lean 4.36.0 source counts, read-only GigaLean pins, optional read-only SQLite telemetry (`--telemetry-db <path>`), and optional read-only GigaLean GET statistics (`--live-gigalean`).
- `results/campaign_telemetry_waves1_55.json`: anonymized audited telemetry dataset through pinned base commit `4b398291063aafcf5cf3ff5d8033d91481df7460`.
- `make_figures.py` and `figures/`: deterministic generator and three colorblind-safe Okabe-Ito vector figures (`fig01_ai_discovery_architecture`, `fig02_campaign_telemetry_and_scale`, `fig03_series_story_and_reading_map`) in PDF, SVG, and 300-dpi PNG formats, embedding Arial only with zero raster images in PDF and SVG files.
- `audit_prose.py`: enforces editorial vocabulary, internal-jargon exclusion, zero TeX lists, zero private host paths, zero IP addresses, and zero restricted platform tokens across source files and PDF text.
- `reproduce.py`: end-to-end offline verifier for custody, telemetry invariants, figure reproducibility, font and raster checks, editorial hygiene, and clean LaTeX/BibTeX PDF rebuild.
- `tests/test_paper0.py`: local CPU pytest suite.

## Local CPU verification

Run all checks from `paper0_ai_discovery_methodology/` on local CPU. No command launches remote compute or writes to external services.

```sh
python3 -B reproduce.py --check
PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
```

To rebuild the PDF manually inside `paper0_ai_discovery_methodology/`:

```sh
pdflatex -halt-on-error -interaction=nonstopmode paper0_ncqg_ai_methodology.tex
bibtex paper0_ncqg_ai_methodology
pdflatex -halt-on-error -interaction=nonstopmode paper0_ncqg_ai_methodology.tex
pdflatex -halt-on-error -interaction=nonstopmode paper0_ncqg_ai_methodology.tex
```

To re-extract local SQLite aggregates in read-only URI mode (`?mode=ro`) without storing private paths in the repository, pass database paths explicitly on the command line:

```sh
python3 -B telemetry_audit.py --telemetry-db /path/to/primary.db --telemetry-db /path/to/archive.db
```
