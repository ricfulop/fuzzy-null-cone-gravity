# Wave 24 Audit X24C (M02 high-scale SUSY tier)

This folder audits Track 24C (`a52a69b`). Start with `report.md`; `wave24_handoff.json` is the machine-readable handoff.

| file | role |
|---|---|
| `extract_inputs.py` | copies the frozen data (git show of pinned commits, sha256 per blob) into `inputs/frozen_inputs.json` |
| `rge.py` | own SM (2/3-loop) and MSSM (2-loop) running, offsets, g_str scan |
| `thresholds.py` | missing-partner and split LPs, exact Farkas certificates, supply bounds |
| `proton.py` | C6, lambda'lambda'', D5 and D6 screens |
| `yukawa_types.py` | perturbative charge screen and BBCL type-1 vanishing for the 22B sheets |
| `higgs.py` | BGSS matching and the tan beta band |
| `bhop_dflat.py` | BHOP B-L traces, FI, soft breaking, triality |
| `verdict.py` | grades from evidence and M02 from grades (erratum 51) |
| `findings.py` | severity labels (judgments) |
| `replay_24c.py` | hygiene replay of 24C in a scratch archive (`inputs/replay_24c.json`) |
| `reproduce.py` | writes `results.json`, `wave24_handoff.json`, `findings.tsv` and (with `--figures`) the figure |
| `figure.py` | `figures/x24c_audit.png` / `.pdf` |
| `AuditX24C.lean`, `verify_lean.py` | Lean 4.36 exact checks and mutations (`lean_results.json`) |
| `test_audit.py`, `conftest.py` | pytest suite |

Run from this folder with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`:

    python3 reproduce.py --figures
    python3 verify_lean.py
    python3 -m pytest -p no:cacheprovider -W error -v
