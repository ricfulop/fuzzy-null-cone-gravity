# X24L independent replay

The pinned audit and archives use local CPU only. From this directory, run

```sh
python3 run_job.py independent_reproduce . python3 reproduce.py
python3 run_job.py independent_lean . python3 lean_check.py
python3 run_job.py independent_pytest . python3 -m pytest -p no:cacheprovider -W error -v
```

The wrapper checks the 1-minute load inside its own process, sets the numerical-library thread limits and appends observed CPU totals to the ledger. The Python calculations use SymPy and NumPy. Lean is pinned to 4.36.0 and uses pure Init. The handoff generator does not read or import the archived implementation.

The historical replay records come from the untouched Track 24L snapshot at `3790efd3aa589170fced67be44b3997e3e568d6a`. Its gate is `32fd56f2612167506efc622fb2cdf76da53c1f23`. The first test transcript captures the missing branch context of an isolated export. The second captures the run with the pinned branch identity and the repository's read-only objects. Archived PDFs and PNGs were inspected in the disposable export. Their digests and font metadata are recorded without shipping copies.
