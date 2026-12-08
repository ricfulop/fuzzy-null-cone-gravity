# Wave 34-B reproduction

From this directory, use Python 3.13 with NumPy 2.3.3, SciPy 1.16.2, SymPy 1.14.0, python-flint 0.9.0, Matplotlib 3.10.6, Pillow 11.3.0 and pytest 8.4.2. Lean 4.36.0 and the Poppler `pdffonts` command must be available. The environment variables `W34B_LEAN` and `W34B_ARIAL` optionally supply an exact Lean binary and an Arial TrueType font. The pinned Git objects are required for source verification.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 MPLBACKEND=Agg
nice -n 19 python -B -m pytest -p no:cacheprovider -W error
nice -n 19 python -B reproduce.py --check
```

Without `--check`, the reproducer writes or refreshes the evidence directory and its durable mirror. The manifest covers all other artifact files. The byte-for-byte check also includes the manifest itself. The report is maintained alongside the source, and the reproducer validates its copied bytes along with the computed evidence and figures.
