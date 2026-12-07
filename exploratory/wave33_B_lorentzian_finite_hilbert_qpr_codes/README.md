# Wave 33-B finite Hilbert-space tests

Task-0 freeze: `8a30166817718602b6ab318b2cc8f4496d87695e`.

The [report](../../artifacts/wave33-B-lorentzian-finite-hilbert-qpr-codes-2026-12-06/report.md) presents the energy-ceiling theorem, the finite-matrix controls, and the claim boundaries. The result packet includes the exact witnesses, interval checks, Ward-relation residuals, finite matter tests, audited infrared corridor, Lean diagnostics, and figure hashes.

Use Python 3.13 with the pinned packages, Lean 4.36.0, Poppler's `pdffonts`, and Arial Regular. The verification used macOS arm64 and its system Arial. Bitwise agreement of SciPy or rendered figure outputs across operating systems, BLAS implementations, and font files is outside the verification. The pinned Lean binary is located through the standard local toolchain directory or `W33_LEAN`.

From this track directory and an environment with the requirements installed:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nice -n 19 python3 -W error reproduce.py --check
nice -n 19 python3 -m pytest -W error -p no:cacheprovider
```

Use `reproduce.py` to regenerate machine outputs and `reproduce.py --mirror` to regenerate and verify the durable mirror. The report is a hand-authored interpretation included in the SHA-256 manifest.
