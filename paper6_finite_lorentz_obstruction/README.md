# Null-Cone Quantum Gravity VI

The letter proves a partial-trace obstruction for a prescribed longitudinal matter source on a finite gravity-matter tensor product. It also derives the classical top-shell commutator identity, documents the measured real deformation window, and gives the degree condition for agreement of balanced angular contractions.

The [manuscript](paper6_ncqg.pdf) and both sets of figures are checked in. Run the following from this directory:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider
python3 -B reproduce.py --check
python3 -B reproduce.py --build
```

Use Python 3 with NumPy, Matplotlib, Pillow and pytest, a PDFLaTeX and BibTeX installation with the manuscript packages, Poppler, and regular and bold Arial TrueType fonts visible to Matplotlib. Verification runs locally without network connections. The build regenerates both figure triplets and the numerical TeX macros, then replaces the PDF. TeX intermediates go to a temporary directory. The tests compare the rebuilt PDF's page count and extracted text with the published file.

The numerical generator reads Git blobs at `555dc9ba6f3f0ca7b04ccd3ddd44d4a98d95397f`. Keep that revision in the clone when running the suite. The source paths are recorded in the scripts and the archive links in the letter. The Lean records concern finite models and certificates. The offline suite uses independent matrix checks and verifies the committed certificate records.
