# Null-Cone Quantum Gravity V

[Matter, Scattering, and Horizons in Regions Bounded by Light](paper5_ncqg.pdf) ties a fixed lepton-triality benchmark to finite scattering and horizon calculations. Its prospective tests specify the measurements and model inputs needed for an observational exclusion.

The companion manuscripts are [Paper I](../paper1/paper1_ncqg.pdf), [Paper II](../paper2/paper2_ncqg.pdf), [Paper III](../paper3_su3_kms/paper3_ncqg.pdf), [Paper IV](../paper4_4d_graviton_bootstrap/paper4_ncqg.pdf) and [Paper VI](../paper6_finite_lorentz_obstruction/paper6_ncqg.pdf). The [discovery methodology](../paper0_ai_discovery_methodology/) and [technical supplement](../supplement/ncqg_technical_supplementary.pdf) are sibling suite tracks referenced from Paper V. Their canonical paths are reserved for their own promotions.

## Reproduce the publication

Run from this directory in a Git checkout using Python 3, pytest, Poppler and TeX Live with Latin Modern, microtype, natbib and xurl.

    PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider
    python3 -B reproduce.py --check

The check reads the pinned evidence at commit 8ae4e25ce59094b0a9005e48bd44e8be02d71f3c and rebuilds the manuscript in a temporary directory with pdfLaTeX and BibTeX. On the publication toolchain, the rebuilt PDF matches byte for byte. The two driver metrics use maximum matrix entries. The 60-digit comparison divides each operator's maximum entrywise error by its maximum reference entry.

Regenerate the six PDF, SVG and 300-dpi PNG triplets with Python, NumPy, Pillow and Matplotlib. The publication build used Python 3.13, Matplotlib 3.10.6 and Arial regular and bold. Set PAPER5_ARIAL_REGULAR and PAPER5_ARIAL_BOLD to the font files if Arial is outside the font index.

    python3 -B figures/make_paper5_figures.py
    python3 -B figures/make_paper5_figures.py --check
    python3 -B reproduce.py --build

## Roman commissioning inventory

The [frozen snapshot](data/roman_s3_commissioning_snapshot.json) records the UTC query interval, file counts, byte sizes from the listing, and examples by program and product. Counts cover all returned objects in the four prefixes, including previews and sidecars. Filter counts describe tags in object filenames. A filename can carry several tags. Object inventory is a view over the query interval, and a new query can see a later archive state.

    python3 -B roman_s3_commissioning_audit.py --check

To refresh the snapshot intentionally, run the live mode and then rebuild the PDF. The refresh needs only the public S3 listing and updates the LaTeX counts from the same inventory. It reads zero object bodies. The December data support discovery and checkout. Physical exclusions require survey products and a calibrated inference model.

    python3 -B roman_s3_commissioning_audit.py --live
    python3 -B reproduce.py --build
