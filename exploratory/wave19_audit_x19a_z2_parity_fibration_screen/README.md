# X19A reproducibility

Run from this folder with Python 3 and SymPy installed.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 reproduce.py
python3 -m pytest -p no:cacheprovider -W error -v test_audit.py
```

`report.md` gives the physics verdict and its scope. `handoff.json` and `evidence.json` contain the independent calculations. `upstream_hygiene.json` records the pinned clean checkout, its test and Lean replay, and the serialized mutations. In the project worktree, run `python3 upstream_check.py` to repeat that replay. It uses the installed Lean 4.36.0 and the frozen source mirror, and waits for a one-minute load of at most 24 before each subprocess.
