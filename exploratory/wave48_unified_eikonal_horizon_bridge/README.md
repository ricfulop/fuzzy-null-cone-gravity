# Wave 48 Track 2 replay

Read [the report](report.md) for the frozen verdict, numerical controls and limitations. The three compact JSON files in `results/` match the Spark payload bytes exactly. The ledger records their hashes, the raw log digest and the chunk counts.

From this directory in the source checkout:

```bash
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -B -W error -m pytest -p no:cacheprovider tests
python3 -B -W error reproduce.py --check
python3 -B -W error figures/plot.py
```

The replay uses NumPy, SciPy, mpmath and Lean 4.36.0. Use `W48_LEAN` to select a specific Lean binary. Figures use Matplotlib and installed Arial fonts. The external artifact copy uses `--repo /path/to/checkout` to find the numerical dependencies and local replay code. Pass `--log /path/to/complete/run.log` to include lossless transport replay. The check uses local CPU work and archived results only.

The script `spark_run.sh` is the historical tracked run entry point. It enforces the pinned Spark host and AArch64 admission, emits result chunks and hashes, and records the Spark ledger. The paired numerical sources for this run are pinned in `integrity.json`.
