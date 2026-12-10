# W51-XHORIZON-5PT audit

[Audit report](report.md) · [Frozen verdict evidence](results/audit_verdict.json) · [Spark ledger](results/spark_ledger.json)

Run `python3 -I -B reproduce.py --check` and `python3 -I -B -m pytest -W error -p no:cacheprovider` from the research lane or the committed mirror. For the downloadable standalone mirror, pass `--repo /path/to/research-checkout` to the reproduction script. The checkout needs the pinned author, freeze and compute snapshot Git objects. The verification uses Lean 4.36.0, Poppler, NumPy, SciPy and Pillow. Set `W51_LEAN` if the Lean executable is outside the standard Lean toolchain path.

Rechecking the original live replay is optional on top of the archived evidence check. Pass `--original-log /path/to/wave50.log` to `reproduce.py --check`. Regenerate the figures with `python3 -I -B make_figures.py` where Arial is installed, setting `W51_ARIAL` to the font path if needed.

The primary Spark transport was harvested byte-for-byte. The initial completed run has a companion payload and ledger so the series-truncation convergence can be inspected. The source and results use dimensionless tension or Planck units unless a quantity declares physical units.
