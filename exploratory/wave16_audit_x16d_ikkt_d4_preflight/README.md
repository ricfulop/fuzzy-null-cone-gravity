# X16D audit reproduction

See [report](report.md) for the disposition and scientific scope.

Run from this folder with Python 3.13, NumPy 2.3.3, SciPy 1.16.2, SymPy 1.14.0, Clarabel 0.11.1, pytest 8.4.2 and Lean 4.36.0.

```sh
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 -B -W error reproduce.py physics mc archive sdp
pytest -p no:cacheprovider -W error -v
```

The independent HMC run takes roughly 43 CPU seconds. `archive` uses the pinned commit in a temporary extraction from the Git worktree. It requires the local parent commits, quarantine marker and archived-test tools, including the configured Lean and PDF font utilities. With the supplied data, `physics`, `mc`, and the standalone tests can run from the artifact copy. `sdp` uses the exported rational matrices and needs no clone. The reproduction of the archived rational endpoint bytes depends on the solver environment. The Python checker verifies each regenerated certificate in exact arithmetic.

`physics.json` holds the sign controls, anchor and localization targets. `mc.json` holds the SU(2) control and SU(3) HMC. `replayed_duals.json` holds raw SDP coefficients and rational dual multipliers. `sdp.json` holds independent checks and strict primal witnesses. `archive.json` records the baseline suite, adversarial mutations and audited axiom output. All computations were local CPU. [Source and log manifest](sources.tsv).
