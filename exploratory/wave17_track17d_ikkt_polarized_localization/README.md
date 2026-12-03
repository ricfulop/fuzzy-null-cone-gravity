# Wave 17D polarized IKKT localization

Run from this folder with Python 3.13, NumPy 2.3.3, SciPy 1.16.2, mpmath and Matplotlib 3.10.6. The recorded figure uses Arial on macOS. The Lean check uses the pinned Lean 4.36.0 installation and core Init.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4
export ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
uptime
python3 reproduce.py
python3 lean_checks.py
python3 plot_sectors.py
pytest -p no:cacheprovider -W error -v
```

Check the 1-minute load before running and defer above 24. Run the commands serially. The benchmark executable enforces a 7200-second process CPU budget for the fixed-mass sectors and the N=3,4 residue tests, and saves completed real sectors after each one. The executable also records the separate SU(2) controls. Replay timings and the start timestamp vary by machine and invocation.

- [Report](report.md) and [Gate 4 bridge](bridge_note.md)
- [Handoff summary](handoff.json) and [per-sector values and error estimates](sectors.tsv)
- [Real-moduli raw results](real_benchmarks.json), [SU(2) controls](anchor_results.json), [exact residues](residue_results.json), and [Lean results](lean_results.json)
- [Source manifest](sources.tsv) and [decisions](decisions.tsv)
