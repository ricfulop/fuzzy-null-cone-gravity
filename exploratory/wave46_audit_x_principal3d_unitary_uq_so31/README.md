# Wave 46 independent principal-series audit

Baseline `a3877c2a74acfb918fc71d9095581578be6c5df8`, source `e0a76d1d548a4aa6d7b9bb06a42eed93f8499b3c`,
source freeze `3f5afd8bdb97e983d88049e231b46af256c01503`, audit freeze
`d0ed1a4f1795fdc67637ee7f677eb0f3c3cd6335`.

Use Python 3.13.7, NumPy 2.3.3, SciPy 1.16.2, mpmath 1.3.0, SymPy 1.14.0,
Matplotlib 3.10.6, pytest 8.4.2, Arial, and Lean 4.36.0. Run the commands from this
folder in the Git checkout. Each numerical command uses one CPU thread.

```sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -W error -B custody.py
python3 -W error -B custody.py --replay pytest
python3 -W error -B custody.py --replay lean
python3 -W error -B custody.py --replay full
python3 -W error -B reproduce.py --check
python3 -W error -B squared.py --check
python3 -m pytest -W error -p no:cacheprovider -q
```

The pinned replay uses a temporary snapshot of the source and its declared
dependencies, with Git metadata resolving the pinned commit. The current W46
checkout contains additional files, so its worktree would fail W45's original
scope assertion. `results/baseline.json` records the live pinned test and Lean
outcomes and the full upstream reproduction. The independent check rebuilds
the measurements, algebra diagnostics, squared cutoff, custody, Lean certificate summary,
frozen verdict, and figures byte for byte. The source and audit tests use
separate Python modules.

The report is [report.md](report.md). Full per-pair numbers are in
[measurements.json](results/measurements.json) and the same-factor and cross-factor
relations in [algebra.json](results/algebra.json). The evidence is for finite
principal-series compressions, fixed infrared input spaces and a counting
model. The Paper I and Paper II regulators are distinct from each other and
from the deformation parameter.
