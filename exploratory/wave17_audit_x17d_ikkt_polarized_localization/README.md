# Wave 17 Audit X17D: polarized IKKT localization benchmarks (Track 17D)

This folder is an independent audit of Track 17D (commit `7b7c4ac`), which reports finite-N localization benchmarks for the polarized D = 10 IKKT matrix integral at N = 3 and 4. The source is Komatsu, Martina, Penedones, Vuignier and Zhao, arXiv:2411.18678 v2. The audit was branched from `main` at `35f67a9`.

**Verdict.** 17D's PASS is CONFIRMED, with no CRITICAL or MAJOR findings. The full argument and every finding are in [report.md](report.md); the machine-readable handoff is [x17d_handoff.json](x17d_handoff.json).

## Files

| File | Role |
|---|---|
| `ikkt_core.py` | Independent integrand, normalization chain, first-principles eigenvalue check and trapezoid rule. Written before any 17D code was read. |
| `residues.py` | Independent exact residue engine: Gaussian rationals, common-contour treatment of colliding poles, optional pole-splitting deformation. |
| `run_trapezoid.py` | Probe 1/3: sector table at Ω = 2, 4.2, 8 for N = 3, 4, with step and anchor error checks and the derivative identity. Writes `results/trapezoid.json`. |
| `refine_omega8.py` | Refines the Ω = 8 sectors (step ×0.65, plus 40-digit mpmath for two-block sectors). |
| `compare_17d.py` | Sector-level and total comparison with 17D's `sectors.tsv` and `handoff.json`. Writes `results/comparison.json` and `sector_table.tsv`. |
| `mutation_probe.py`, `mutation_child.py` | Probe 2: nine textual mutations of extracted copies of 17D's code, each run in a child process. |
| `identity_17d_child.py` | Probe 3 on an unmodified copy of 17D's code. |
| `run_residues.py`, `run_residues_high.py` | Probe 4: exact residues for N = 2–4 (all coordinate choices, deformation limit), N = 5, and N = 6 under a CPU cap. |
| `run_anchors_n2.py` | Probe 5: the five Wave-16 N = 2 anchors and the normalization chain. |
| `hygiene_17d.py`, `rerun_17d.py`, `json_mutation_17d.py` | Probe 6: byte scan of 17D's files; clean-clone pytest and Lean replay; JSON mutations. |
| `make_lean.py`, `X17DAudit.lean`, `lean_checks_x17d.py` | Pure-Init Lean bookkeeping, with 5 live mutations. |
| `plot_audit.py` | Draws `audit_overview.png` and `audit_overview.pdf` (Arial, 300 dpi). |
| `build_handoff.py` | Single source of `x17d_handoff.json`. |
| `test_x17d_audit.py` | Hygiene, headline numbers, ledgers, live mutations and handoff guards. |
| `reproduce.py` | Runs the pipeline; `--full` adds the heavy steps. |
| `logs/` | Run logs. |

## Commands

Run everything from this folder, with these settings: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.

- Tests: `python3 -m pytest -p no:cacheprovider -W error -v`
- Light rebuild: `python3 reproduce.py`. Heavy rebuild: `python3 reproduce.py --full`, about 40 CPU-min.

The audit used local CPU only. It made no remote or GPU jobs, no push and no pull request.
