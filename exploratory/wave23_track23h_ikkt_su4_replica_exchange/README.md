# Wave 23 Track 23H: polarized IKKT replica exchange in Omega (SU(3) start independence, SU(4) pilot)

Read `report.md` first. Verdicts and every headline number are in `results.json` and `wave24_handoff.json`.

## Layout

| Path | What |
|---|---|
| `design_gate.py` -> `design_gate.json` | Task 0, frozen before any Stage 1 measurement (commit 7ed65ad) |
| `freeze_ladder.py` -> `ladder.json` | final SU(4) ladders and checkpoints, frozen after the pilot whatever its verdict; Stage 2 needs PILOT-PASS |
| `verdicts.py` | the verdict code (erratum 51): metrics -> per-item grades -> verdicts |
| `ikkt_a.py`, `ikkt_b.py`, `analysis.py`, `npzclean.py`, `oneloop.py` | byte-identical copies of 18D `6d56f12` (sha256 in `sources.tsv`) |
| `sampler_c.py` | kernel C: leapfrog HMC on sampler B's representation (ladder 2) |
| `kernels.py`, `pt.py`, `adapt.py`, `driver.py` | replica-exchange engine, warm-up adaptation, stage driver with CPU caps |
| `basins.py`, `labels.py` | gradient-flow basin labels for every partition of N |
| `analyze_1a.py`, `analyze_pilot.py`, `analyze_stage2.py`, `controls.py`, `common.py`, `pt_analysis.py` | analyses |
| `kernel_checks.py`, `oneloop_su4.py`, `lean_checks.py`, `Track23H.lean` | exact-kernel checks, one-loop cross-check, Lean |
| `ward_pilot.py` -> `results/ward_pilot.json` | SU(4) Ward diagnostics on the pilot chains (no verdict uses them) |
| `build_results.py` -> `results.json`; `build_handoff.py` -> `wave24_handoff.json` | assembly (grades and verdicts recomputed) |
| `make_figures.py` -> `figures/` | figures (Arial only) |
| `run_stage.sh`, `run_stage2.py`, `reproduce.py` | how everything was run and how to rerun it |
| `runs/` | ledger (`ledger.jsonl`), states, warm-up records, labels and all `.npz` chains (40.5 MB, committed) |
| `test_track23h.py` | tests |

## Commands (from this folder)

    export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
    python3 -m pytest -p no:cacheprovider -W error -v test_track23h.py
    python3 reproduce.py check        # seconds
    python3 reproduce.py analysis     # CPU minutes, needs the chains
    python3 reproduce.py full         # CPU hours, regenerates the chains from the frozen seeds
