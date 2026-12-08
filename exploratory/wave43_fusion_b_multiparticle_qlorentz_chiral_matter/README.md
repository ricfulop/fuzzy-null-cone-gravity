# W43-FUSION-B: multi-particle Hopf q-Lorentz upgrade of 2B, 48-Weyl chiral matter, spectral softening

Exploratory lane on branch `research/wave43-fusion-b-multiparticle-qlorentz-chiral-matter-2026-12-07`, based on
`41c9103d4139b2107d9999b92626c6f3e0ee792d`. Task-0 freeze: `4de67bcbf5b4270e329fe3649d4c89f56d94ad34`
(`design_gate.json`, `verdict.py`, `test_gate.py`, `conftest.py` and the T0 rows of `decisions.tsv`).

**Verdict:** `PARTIAL_HOPF_ONLY + OBSTRUCTED_EXACT_NOGO` (the preregistered expected label). See `report.md`.

Two tests:

- **B1.** A genuine Hopf coproduct (Drinfeld-Jimbo U_q(su(1,1)) on L_z, K_x, K_y, with R-matrix) on
  two-graviton and graviton + Weyl-fermion states at level k = A/4, against the unbraided (primitive)
  truncation and the W42-INV2 2B q-Gel'fand-Naimark modules: commutator defect scaling, Hopf closure,
  coassociativity, full-product indefiniteness, braiding statistics, Temperley-Lieb sewing with chiral
  edge fermions (naive versus Koszul-graded), the area exponent, and Theorem A on 43 Bisognano-Wichmann rungs.
- **B2.** The spin-2 absorptive density of the SM48 matter (48 chiral Weyl fermions plus 4 scalars and 12
  vectors) on the finite 2B q-momentum lattice, tested against the W42-INV3 zero-pole condition.

## Layout

| File | Role |
| --- | --- |
| `design_gate.json`, `verdict.py`, `test_gate.py` | frozen at Task-0: thresholds, rules, reducer, reducer tests |
| `common.py` | q-numbers, helicity modules, coproducts, R-matrix, q-GN generators, Bisognano-Wichmann statistics, strict JSON, figure helpers |
| `s0_baseline.py` | W42-INV2 closed forms and W42-INV3 Euclidean root; single-particle construction validity |
| `s1_b1_hopf.py` | B1 defects (40-digit sparse), closure, coassociativity, R-matrix, full-Hopf certificate, braiding |
| `s2_b1_sewing_area.py` | B1 Temperley-Lieb Grams (bosonic, naive Fermi-loop, Koszul-graded), mixed graviton + fermion Grams, F-blocks, area law |
| `s3_b1_theorem_a.py` | Theorem A on the Hopf physical sectors, the unbraided products and the q-GN products |
| `s4_b2_spectral.py` | B2 q-lattice zeros, residues, sum rule, windings, IR log, unitary diagnostic, envelopes, q-Clebsch-Gordan weights |
| `lean/Wave43FusionB.lean`, `lean_verify.py` | pure-Init Lean 4.36.0 core, axiom audit, 27 mutation kill tests |
| `s5_summary.py` | summary for the frozen reducer; verdict record |
| `make_figures.py` | four Arial-only figures (PDF and 300-dpi PNG) |
| `reproduce.py` | end-to-end replay; `--check` rebuilds and compares byte for byte |
| `test_physics.py`, `test_lean.py`, `test_hygiene.py` | live physics checks, Lean checks, deliverable hygiene |
| `results/`, `figures/`, `decisions.tsv` | pinned outputs (no timings) |
| `freeze_record.json`, `sources.json` | Task-0 hashes; prior tracks read (read-only) |

## Run

```
python3 reproduce.py             # about 4 minutes on one CPU thread
python3 reproduce.py --check     # rebuild into a temporary directory and compare byte for byte
python3 -B -m pytest -p no:cacheprovider -W error -q
```

Local CPU only (one numerical thread, `lean -j1`); no remote or GPU jobs. Python 3 with numpy, scipy,
mpmath and matplotlib; Lean 4.36.0 from the elan toolchain directory.
