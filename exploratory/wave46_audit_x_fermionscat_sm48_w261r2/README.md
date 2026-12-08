# W46-XFERMIONSCAT audit lane

This lane is an independent, cross-family adversarial audit of `W45-FERMIONSCAT` (`exploratory/wave45_fermionscat_sm48_chiral_w261r2/`, final commit `6578ac8c`).

The frozen verdict is **REFUTED**. `report.md` gives the findings, figures and file/line evidence; `decisions.tsv` lists the interpretation choices.

## Task-0 freeze

Commit `552534e5` holds `design_gate.json`, `verdict.py` and `tests/test_gate.py`, committed before any replay or probe. `reproduce.py --check` compares their bytes with that commit.

## Requirements

All runs are local and single-threaded, with no network or remote compute:

- Python 3.12 with mpmath, sympy, numpy, scipy, python-flint, matplotlib, pillow and pytest;
- Lean 4.36.0 on `PATH` (Pure-`Init`, no Mathlib).

Set the thread variables before running:

```
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
```

## Commands

Run every command from this folder:

```
python -B reproduce.py --check        # replay derived records, Lean, figures, hygiene, mirror, pytest
python -B reproduce.py --full         # rerun all seven probes first (long)
python -B -m pytest -W error -p no:cacheprovider tests
python -B lean_check.py --check       # Lean certificate and 35 mutations
python -B hygiene.py --check
```

`reproduce.py` writes only into a temporary directory and compares the results with `results/` and `figures/` byte for byte. Two flags skip parts of the check:

- `--no-mirror` skips the mirror comparison;
- `--no-pytest` skips the test run.

## Order of the pipeline

1. Custody: `c_custody_replay.py`.
2. Probes: `p1_reference_50d.py`, `p1_exact_levels.py`, `p1_rebuild.py`, `p1_prefactor_feynman.py`, `p2_species_audit.py`, `p3_taylor_gate_audit.py`.
3. Static evidence: `s_static_evidence.py`.
4. Assembly: `a_assemble_verdict.py`, which writes `w45_verdict_replay.json`, `trigger_evidence.json`, `verdict_inputs.json` and `verdict.json`.
5. Lean: `lean_check.py`.
6. Figures: `make_figures.py`.

All records are strict JSON (RFC 8259, no NaN) and hold no timings.

## Mirror

`artifacts/wave46-audit-x-fermionscat-sm48-w261r2-2026-12-08/` is a byte-identical copy of this folder at the final commit.
