# Null-Cone Quantum Gravity V

The [review manuscript](paper5_v2/paper5_ncqg_v2.pdf) links a fixed particle benchmark to finite horizons, scattering calculations and selected astronomical observations. The [review and audit](PEER_REVIEW_AND_UNSLOP_AUDIT.md) records which claims survived independent comparison and the limits of those comparisons. The source register pins the Git inputs, including the experimental archive, formal count and audit evidence.

From this directory in the project checkout, run the following using Python 3.13, Matplotlib 3.10.6, Pillow, pytest, Poppler and TeX Live with Latin Modern, natbib and xurl. The regenerated plots use installed Arial regular and bold. When these fonts are outside the system font index, set `PAPER5_ARIAL_REGULAR` and `PAPER5_ARIAL_BOLD` to their font files.

```sh
python3 -B audit_prose.py
python3 -B -m pytest -q -W error -p no:cacheprovider tests
python3 -B reproduce.py --check
```

The Git mirror can run the same commands. For an exported artifact copy, supply `--repo` pointing to the project checkout with the pinned source and both staged trees. Exact rendering uses the same TeX Live, Matplotlib, Arial and Poppler versions. The check operates on temporary outputs. Regenerate the six figure PDFs and the two companion SVG and PNG downloads with `python3 -B paper5_v2/figures/make_paper5_figures.py`. The four inherited figures reproduce directly from pinned Git blobs.

The PDF and all 300-dpi renderings are inside `paper5_v2/`. The pinned source register records the build inputs separately from the byte inventory of this review edition. The proof and data source commands replay their respective archives. The review tests exercise the manuscript and its custody.
