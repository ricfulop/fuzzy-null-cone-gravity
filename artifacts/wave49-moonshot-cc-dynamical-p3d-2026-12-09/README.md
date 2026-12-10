# Wave 49 Track 4: `W49-MOONSHOT-CC-DYNAMICAL-P3D`

Read the report: [report.md](report.md). Frozen verdict: `PARTIAL_PROGRESS_WITH_NOGOS` (W1 OBSTRUCTED, W2 OBSTRUCTED, W3 PARTIAL, W4 PARTIAL).

The lane tests four mechanisms against the cosmological-constant problem on the C1a-N1 content:
- W1: unimodular / WTDiff trace-free gravity;
- W2: a non-local CKN mode-density regulator;
- W3: a $C^\infty$-ramped Principal3D compression with a dynamical back-reaction;
- W4: Kaloper–Padilla sequestering with the Bridge A $k_{dS}$ level.

The design gate, the reducer and its tests were frozen at Task-0 (`46121737`). The four modules ran once on Spark. The frozen reducer decides every label from the harvested results.

## Files

| Path | Role |
|---|---|
| `design_gate.json` | Frozen Task-0 gate: grids, thresholds, label rules, custody, integrity contract |
| `verdict.py` | Frozen reducer (labels, overall rule, ledger check) |
| `tests/` | Gate tests (frozen) and module, driver and harvest tests |
| `w1_unimodular.py`, `w2_ckn_regulator.py`, `w3_p3d_ramp.py`, `w4_sequester.py` | Mechanism modules (raw numbers only; no pass/fail flags) |
| `lane_common.py` | Shared constants, strict JSON and the DESI DR2 + Planck likelihood |
| `inputs/` | DESI DR2 BAO mean vector and covariance |
| `spark_run.sh`, `spark_sweep.py`, `harvest.py` | Spark launch wrapper, sweep driver, and log-to-results harvest |
| `results/` | Harvested results, ledger, `verdict.json`, `replay.json`, `lean.json` |
| `w2_missed_roots.py` | Report-only W2 rescan for roots of $\lvert\rho\rvert = \rho_\Lambda$ that the frozen 0.25-dex bracket misses (not read by `verdict.py`) |
| `results/w2_missed_roots.json` | Output of that rescan, with the frozen reducer re-run on the added rows |
| `decisions.tsv` | Decision log (D01–D15) |
| `make_figures.py`, `figures/` | Arial-only deterministic figures (PDF + PNG) |
| `make_lean.py`, `lean_check.py`, `lean/` | Pure-`Init` Lean 4.36 certificate and its mutation check |
| `reproduce.py` | Local custody check, spot replays, verdict, Lean source and figure byte checks |
| `hygiene.py` | Token, host-path, wording, network, JSON, dropping and mirror-parity scan |
| `report.md`, `report_numbers.json` | Final report, and the JSON path behind every number in it |

## Reproduce

Run from this folder. Nothing here launches remote compute.

```bash
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -B -W error -m pytest -p no:cacheprovider tests
python3 -B verdict.py --check        # frozen reducer vs results/verdict.json
python3 -B reproduce.py --check      # custody, spot replays, verdict, Lean source and figure byte checks
python3 -B make_figures.py           # rewrite figures/ from results/
python3 -B make_lean.py --check      # Lean source vs a fresh generation
python3 -B lean_check.py --check     # compile, axioms and one mutation per theorem
python3 -B hygiene.py                # lane and mirror scan (--lane-only skips the mirror)
python3 -B w2_missed_roots.py --check  # recompute the report-only W2 rescan, compare with reproduce.py tolerances
```

Dependencies: NumPy, SciPy, mpmath, Matplotlib with Arial, and Lean 4.36.0. Set `W49_LEAN` to choose the Lean binary. `spark_run.sh` runs `spark_sweep.py` on the Spark host with 4 BLAS threads and at most 3 workers, which needs a separately authorized compute budget. `python3 -B harvest.py LOG --run-id RUN --commit SHA` rebuilds `results/` from the run log and checks every hash.
