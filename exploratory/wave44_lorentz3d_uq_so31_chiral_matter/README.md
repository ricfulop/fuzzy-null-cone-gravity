# W44-LORENTZ3D: six-generator 3+1D q-Lorentz Hopf algebra with Koszul-graded chiral matter

This lane upgrades the W43-FUSION-B 2+1D Drinfeld-Jimbo U_q(su(1,1)) model to the full six-generator
3+1D q-Lorentz Hopf algebra U_q(sl2)_A (x) U_q(sl2)_B. It compares two parameterizations: 3D-A, at the root of
unity q = exp(i pi/p), and 3D-B, at real q = exp(-pi/p). A third, 3D-B1 at q = exp(-1/p), is recorded as a
diagnostic only. Both 3D-A and 3D-B use the factor-exchanging Lorentz star.

The verdict comes from the reducer frozen at the Task-0 commit `b010ac5132db8516928dff36324feb5bd962b2b6`:
**OBSTRUCTED_3D_EXACT_NOGO**, as preregistered. Read `report.md` for the results and `decisions.tsv` for the
decision log.

## Layout

| file | role |
| --- | --- |
| `design_gate.json`, `verdict.py`, `test_gate.py` | Task-0 freeze: thresholds, flags, label rules, reducer and its synthetic tests (never edited after Task-0) |
| `common.py` | modules, coproduct, R-matrix, star structures, invariant forms, q-GN comparison model, statistics, strict JSON, figures |
| `s0_baseline.py` | reproduces the W43-FUSION-B IR series and the W42-INV2 closed forms; checks the construction |
| `s1_hopf_comm15.py` | the 15 commutators (closed form and numerics), Hopf closure, coassociativity, R-matrix, QYBE, star orientation |
| `s2_unitarity.py` | UV: Lorentz-star-invariant forms, isotropic certificate, margins; IR: the p-independent Hermiticity bound |
| `s3_chirality_sewing_area.py` | Gamma_A/Gamma_B chirality, Weyl intertwiners, the 48-component anomaly sums, Koszul-graded sewing, area law |
| `s4_theorem_a_3d.py` | Theorem A for all three boost directions on the Hermitian q-GN comparison model |
| `lean/Wave44Lorentz3D.lean`, `lean_verify.py` | pure-Init Lean 4.36.0 core (81 theorems), axiom audit and 39 mutation kills |
| `s5_summary.py` | builds `results/summary.json` and applies the frozen reducer (`results/verdict.json`) |
| `make_figures.py` | four figures (Arial, PDF and 300-dpi PNG) |
| `reproduce.py` | end-to-end rebuild; `--check` rebuilds in a temporary directory and compares byte for byte |
| `test_*.py` | gate, physics (live and record), Lean and hygiene tests |

## Commands

Run every command from this folder. Each one is local, single-threaded and CPU-only; nothing runs remotely and
nothing uses a GPU.

```
python3 reproduce.py            # about 20 minutes: results/, figures/, the stage rows of decisions.tsv
python3 reproduce.py --check    # rebuild into a temporary directory and compare byte for byte
python3 -m pytest -W error -p no:cacheprovider -q
```

Requirements: Python 3 with numpy, scipy, mpmath, matplotlib (with Arial installed) and pytest, and the Lean
4.36.0 toolchain under `~/.elan/toolchains/leanprover--lean4---v4.36.0`. The committed results were produced with
Python 3.13.7, numpy 2.3.3, scipy 1.16.2, mpmath 1.3.0, matplotlib 3.10.6 and pytest 8.4.2. The byte-for-byte
check assumes the same versions.

## Mirror

`artifacts/wave44-lorentz3d-uq-so31-chiral-matter-2026-12-08/` is a byte-identical copy of this folder.
`test_hygiene.py` and `reproduce.py --check` both verify it.
