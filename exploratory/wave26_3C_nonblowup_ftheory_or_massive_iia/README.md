# Wave 26 Track 3C

The report gives the scoped tests for massive IIA and smooth non-point-blowup F-theory. The decision gate was committed at `1e5623fb2b9b305798d69bad3c2f539f4d453355`, directly above baseline `37e2de51df4232ac5de1b33b1e43e86c6a74e3d4`. The JSON contains exact rational strings, null-free grade routing, and evidence locators into the report. Historical measurements are marked as such.

Run locally from this directory or its standalone mirror. The figure replay uses Python 3.13, Matplotlib 3.10.6, Arial and Poppler. Set `ARIAL_FONT` if Arial is installed somewhere the font manager cannot discover. The certificate requires Lean 4.36.0, discovered via `LEAN`, the shell path, or the standard Elan installation.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 pytest -p no:cacheprovider -W error
nice -n 19 python3 reproduce.py --check
```

Omit `--check` to rebuild the four generated outputs. The certificate covers necessary-condition arithmetic. The report states which geometry, light spectra, localized equations and stabilization questions rely on external premises or remain open.
