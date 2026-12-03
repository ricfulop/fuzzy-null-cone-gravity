# Wave 16F reproducibility

The pinned run uses Python 3.12 and local CPU only. The entry point enforces the thread caps before loading numerical libraries. Run from this directory.

```sh
uv run --script reproduce.py
```

Individual stages accept `cosmo`, `freezing_refine`, `validation`, `echoes`, `verify_lean` or `deliver`. Each stage guards hashes before reading a public data input. The default input directory is an ignored `.inputs` folder. `W16F_INPUTS` may point to another local cache containing the same relative paths. Otherwise the loader checks the pre-existing shared data cache and downloads missing inputs. The historical CSV is a frozen numerical input for the discrepancy replay.

For the artifact and numerical checks, run from this directory.

```sh
env OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  uv run --isolated --no-project --python 3.12 --with numpy==2.5.5 --with scipy==1.18.1 \
  --with camb==2.0.5 --with h5py==3.16.0 --with matplotlib==3.11.2 --with pytest==9.2.0 \
  pytest -p no:cacheprovider -W error -v
```

The main inputs, fit traces, simulations, convergence diagnostics, band-specific replay, injections, and forecasts are compact JSON files except for the frozen waveform CSV. The report explains their scope and the conditions that would change each verdict.
