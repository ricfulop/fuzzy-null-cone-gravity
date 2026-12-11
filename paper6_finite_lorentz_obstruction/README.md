# Null-Cone Quantum Gravity VI

The letter proves a partial-trace obstruction for a prescribed longitudinal matter source on a finite gravity-matter tensor product. It derives the classical top-shell commutator identity, documents the measured real deformation window, and gives the degree condition for agreement of balanced angular contractions. The final section tests Gauss-coupled edge modes, active matter rotations, and independent and shared observer clocks.

The [manuscript](paper6_ncqg.pdf) and both sets of figures are checked in. Run the following from this directory:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider
python3 -B reproduce.py --check
python3 -B reproduce.py --build
```

Use Python 3 with NumPy, Matplotlib, Pillow and pytest, a PDFLaTeX and BibTeX installation with the manuscript packages, Poppler, and regular and bold Arial TrueType fonts visible to Matplotlib. Verification runs offline on local CPU. The build uses the checked-in vector figures, regenerates the numerical TeX macros and replaces the PDF. TeX intermediates go to a temporary directory. The tests regenerate the figures in a temporary directory and compare the rebuilt manuscript's page count and extracted text with the checked-in PDF.

The numerical generator reads the original evidence at `555dc9ba6f3f0ca7b04ccd3ddd44d4a98d95397f` and the edge-mode, matter and clock evidence at `2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3`. Keep both revisions in the clone's ancestry. The source paths are recorded in the scripts and the archive links in the letter. The custody check uses the pinned history and compares Paper VI files to the second revision. Unrelated commits elsewhere in the repository may precede or follow the paper update. The offline suite uses independent matrix checks and verifies the archived numerical and Lean certificate records.
