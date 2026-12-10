# Wave 54 Boundary 2

Read [the research report](report.md) for the finite-shell results, the joint-path estimate, and the limits of the matter model. The machine-readable outputs are under `results/`.

From either repository copy, use Python with NumPy, SciPy, matplotlib, Pillow and pytest, Lean 4.36.0, and Poppler tools.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2
python3 -m pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

The check hashes the frozen gate and package, checks the Git base and exclusion set when available, and compares both repository trees. It validates the decoded run payloads and all summary fits, replays five representative cells from each production run, and runs the Lean and figure audits. The archived completion receipts identify both compressed and decoded hashes. The suite also reconstructs the Wave 46 (A=128,N=5) full mixed exchange as an independent regression check.
