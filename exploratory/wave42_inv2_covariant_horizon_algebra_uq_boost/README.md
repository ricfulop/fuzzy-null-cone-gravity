# W42-INV2: covariant, quantum-group and state-dependent horizon algebras

This folder asks whether a boost-covariant, quantum-group or state-dependent horizon algebra can remove
the finite-Hilbert boost-compression wall of the Paper II Prop 3 probe |2,+-2;3,+-3>. The wall has two
values: the probe defect ||D psi|| = 5 sqrt(109)/7 = 7.45736 and the diagonal value 50/7. Three
inventions are scored on ten horizon areas A = 128 .. 65536 (Planck units):

* **2A**: a dynamical area-ceiling register (U_q(sl_2) at the common level k(A) = floor(A/4)).
* **2B**: a q-deformed Gel'fand-Naimark Lorentz algebra at the root of unity q = exp(i pi/(k + 2)).
* **2C**: a state-dependent, complexity-graded modular code.

**Frozen verdict: PARTIAL_BREAKTHROUGH + STRONGER_NOGO_PROVED.** 2B and 2C remove the probe and IR
defects at large area, while 2A only moves the defect elsewhere. No invention removes the defect in its
own boost-stationary (Bisognano-Wichmann) KMS state. Theorem A explains why: in finite
positive-metric models a state that commutes with the boost generator has ||D||_rho >= ||L_z||_rho >= 1.
The theorem has a numerical check, an exact check and a pure-Init Lean 4.36.0 proof. See `report.md`.

## Layout

| Path | Role |
| --- | --- |
| `design_gate.json`, `verdict.py`, `test_gate.py` | Task-0 freeze (commit `ecffb66b`): thresholds, flags, rules, frozen reducer and its tests; never edited afterwards |
| `freeze_record.json` | SHA-256 of the three frozen files and the Task-0 and baseline commits |
| `common.py` | shared numerics: GN shells and generators, q-numbers, defect norms, KMS and stationarity residuals, JSON/TSV writers, figure style |
| `s0_baseline.py` | exact (sympy) reproduction of 5 sqrt(109)/7, 50/7 and the depth profile; read-only Paper II cross-check |
| `s1_inv2a.py` | Invention 2A: register, dressed boosts, relocation sectors, IR family, stationary and BW KMS states, mirror floor, signaling |
| `s2_inv2b.py` | Invention 2B: q-GN module, deformed closure, probe and IR closed forms, BW ladders, U_q(su(1,1)) diagnostic |
| `s3_inv2c.py` | Invention 2C: reduced-state code, IR in own codes, signaling (reduced-state vs branch-wise), scalar-stress test |
| `s4_corner.py` | SU(2)_k corners: Temperley-Lieb sewing Grams, chain T_N, F-blocks, area law and subdivision, twisted diagnostic |
| `lean/Wave42Inv2.lean`, `lean_verify.py` | pure-Init Lean core (39 theorems) and the verifier with 16 mutation kill tests |
| `s5_summary.py` | assembles `results/summary.json` and applies the frozen reducer (`results/verdict.json`) |
| `make_figures.py` | four Arial-only figures (PDF and 300 dpi PNG) from the result JSON files only |
| `reproduce.py` | end-to-end rebuild; `--check` rebuilds into a temporary directory and compares byte for byte |
| `test_physics.py`, `test_lean.py`, `test_hygiene.py` | physics, Lean and deliverable-hygiene tests |
| `results/`, `figures/`, `decisions.tsv` | generated records, figures and the decision log |
| `sources.json`, `report.md` | prior tracks, literature read and the full report |

## Reproduce (local CPU only, single-threaded)

```
cd exploratory/wave42_inv2_covariant_horizon_algebra_uq_boost
python3 reproduce.py            # about 6 to 7 minutes; rewrites results/, figures/ and the stage rows of decisions.tsv
python3 reproduce.py --check    # rebuild in a temporary directory; byte-for-byte comparison, freeze, ancestry, mirror
python3 -B -m pytest -p no:cacheprovider -W error
```

Requirements: Python 3.13 with numpy, scipy, sympy, mpmath and matplotlib (Arial installed), and the
Lean 4.36.0 toolchain under `~/.elan/toolchains/leanprover--lean4---v4.36.0` (run offline, `-j1`). No
GPU and no remote service is used; the remote spend is $0.

## Scope

Every model here is finite-dimensional. Nothing in this folder claims four-dimensional gravitational
consistency. The Paper I occupation cost is used only as the budget unit of the Paper II probe, and
Paper I and Paper II regulators are not identified. The folder
`artifacts/wave42-inv2-covariant-horizon-algebra-uq-boost-2026-12-07/` is a byte-identical mirror of
this folder.
