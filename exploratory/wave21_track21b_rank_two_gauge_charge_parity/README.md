# Wave 21B rank-two gauge-charge screen

Read [report.md](report.md) for the stop/go conclusion and [handoff.json](handoff.json) for the audit headlines. The polynomial, charge and flux matrices are in [evidence.json](evidence.json). [product_sweep.json](product_sweep.json) records an exact integral image test for each product-base row.

Run from this folder. The calculation uses Python 3, SymPy 1.14 and pytest.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 reproduce.py
pytest -p no:cacheprovider -W error -v
```

The full reproduction includes 27 independent product-base lattice calculations. For a quicker replay of the other certificates with the committed sweep, run `python3 reproduce.py --reuse-sweep`.
