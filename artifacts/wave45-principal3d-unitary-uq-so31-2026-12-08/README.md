# W45-PRINCIPAL3D: unitary truncated principal-series 3+1D U_q(so(3,1)) with outgoing-sign Koszul chiral matter

W44-LORENTZ3D found that finite (j_A, j_B) modules of U_q(sl2)_A (x) U_q(sl2)_B have no Lorentz-star-invariant
positive-definite form (the weight-shift no-go), which gives a p-independent IR boost-Hermiticity floor of 8 on
two gravitons. This lane replaces those modules with orthogonal compressions of the unitary Gel'fand-Naimark
principal series of so(3,1) and compares two designs. P3D-A sits at real q = exp(-pi/p) and uses the
Curtright-Zachos map with the Drinfeld-Jimbo coproduct. P3D-B is the exact q = 1 control with a spin cutoff.
The |q| = 1 variant A1 is recorded as a diagnostic only.

The verdict comes from the reducer frozen at the Task-0 commit `3f5afd8bdb97e983d88049e231b46af256c01503`:
**PRINCIPAL3D_UNITARY_BREAKTHROUGH**, as preregistered. The label is a statement about the declared finite
truncations. It is not a claim of four-dimensional quantum-gravitational consistency. Read `report.md` for the
results and the open limits, and `decisions.tsv` for the decision log.

## Layout

| file | role |
| --- | --- |
| `design_gate.json`, `verdict.py`, `test_gate.py` | Task-0 freeze: thresholds, flags, label rules, reducer and its synthetic tests (never edited after Task-0) |
| `common.py` | principal-series compression, Curtright-Zachos map, coproduct, R-matrix factors, link-state sewing, Bisognano-Wichmann statistics, strict JSON, figures |
| `s0_baseline.py` | reproduces the W44 finite-module floor and the W44 audit charged gff sector; checks construction validity |
| `s1_unitarity_comm15.py` | Hermiticity, IR boost Hermiticity, the 15 commutators, the P3D-B UV-edge law and the A1 diagnostic |
| `s2_hopf.py` | Hopf closure, coassociativity, R-matrix factor tests, QYBE, star compatibility, R unitarity diagnostic |
| `s3_chirality_sewing_area.py` | chirality Casimir, Weyl intertwiners, anomaly sums, outgoing-sign Koszul sewing (including the charged gff), area law |
| `s4_theorem_a.py` | Theorem A for all three boost directions and both transverse rotations |
| `lean/Wave45Principal3D.lean`, `lean_verify.py` | pure-Init Lean 4.36.0 core (124 theorems), axiom audit and 73 mutation kills |
| `s5_summary.py` | builds `results/summary.json` and applies the frozen reducer (`results/verdict.json`) |
| `make_figures.py` | four figures (Arial, PDF and 300-dpi PNG) |
| `reproduce.py` | end-to-end rebuild; `--check` rebuilds in a temporary directory and compares byte for byte |
| `test_*.py` | gate, physics (records, Lean literals and live recomputations), Lean and hygiene tests |
| `sources.json`, `freeze_record.json` | read-only prior-lane files with digests; Task-0 freeze digests |

## Commands

Run every command from this folder. Each one is local, single-threaded and CPU-only. Nothing runs remotely
and nothing uses a GPU.

```
python3 reproduce.py            # about 45 minutes: results/, figures/, the stage rows of decisions.tsv
python3 reproduce.py --check    # rebuild into a temporary directory and compare byte for byte
python3 -m pytest -W error -p no:cacheprovider -q
```

Requirements: Python 3 with numpy, scipy, mpmath, sympy, matplotlib (with Arial installed) and pytest, and the
Lean 4.36.0 toolchain under `~/.elan/toolchains/leanprover--lean4---v4.36.0`. The committed results were
produced with Python 3.13.7, numpy 2.3.3, scipy 1.16.2, mpmath 1.3.0, sympy 1.14.0, matplotlib 3.10.6 and
pytest 8.4.2. The byte-for-byte check assumes the same versions.

## Mirror

`artifacts/wave45-principal3d-unitary-uq-so31-2026-12-08/` is a byte-identical copy of this folder.
`test_hygiene.py` and `reproduce.py --check` both verify it.
