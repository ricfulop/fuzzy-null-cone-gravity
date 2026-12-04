# Wave 19 Track 19A: Z2 matter-parity fibration screen

This track catalogs F-theory constructions that carry a Z2 matter parity or R-parity on an SM-containing spectrum, and screens them three ways:
- **S1:** exact tree-level unification LP;
- **S2:** dimension-4 selection rule;
- **S3:** cheap flux and hypercharge-flux screen on the tau_* hit bases.

The verdict, findings and Honest Open Limits are in `report.md`. Headline: the best candidate (G01, SU(5) x Z2 tau_{4,1}) is OBSTRUCTED; SM-direct is NONE-IN-CATALOG; the recommendation is HOLD (scoped), with option (ii).

## Reproduce

Run from this folder, local CPU only:

```
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 reproduce.py            # results/*.json, results/catalog.tsv, handoff.json (about 1 min)
python3 make_figure.py          # figures/s1_tree_ratio.{png,pdf} (Arial only)
python3 mutate_lean.py          # Lean baseline + 6 live mutations -> results/lean_mutations.json
python3 -m pytest -p no:cacheprovider -W error -v test_track19a.py
```

Python 3 with sympy and matplotlib is all that is needed. No solver or extra package is used, and all arithmetic is exact (Fractions and sympy).

## Files

| file | role |
|---|---|
| `tops.py` | F2 fibre conventions, coefficient classes, SU(2)/SU(3) top enumeration (16 combinations), D4 orbits, Y31/Y32 reference data |
| `chow.py` | Chow ring of the P1 x P1 bundle with Segre-class blow-up push-forward, plus 8 self-tests |
| `f2_engine.py` | crepant blow-up sequences, Cartan corrections, height pairing b = -pi_*(sigma^2 . Y); the fibre-ray variant for the d8/d3 escapes |
| `matter.py`, `loci.py` | node surfaces, toric and Minkowski splittings, U(1) charges, matter-locus polynomials and residual classes |
| `screen_s1.py` | exact unification LP, SM hypercharge identification, Y31 slice, escapes |
| `screen_s2.py` | Z2 selection rules on all MSSM and SU(5) operators (cited parities) |
| `gut_screen.py` | G01 S3: toric-S hypercharge-flux lemma, Kbar nefness, nef-class flatness scan, P3 table |
| `catalog.py` | the 19-entry catalog |
| `reproduce.py` | writes every result file and `handoff.json` |
| `Unification.lean` | 15 arithmetic certificates (pure Lean 4.36 core); `mutate_lean.py` runs the live mutations |
| `x18a_ring.py` | byte-identical copy of X18A `ring.py` (commit 3dd2915); see `inputs/provenance.tsv` |
| `inputs/` | 17B hit bases (33e9d78), provenance, downloads manifest, literature log and IDs |
| `results/` | all JSON outputs, `catalog.tsv`, `lean_mutations.json` |
| `decisions.tsv` | one row per methodological choice |
| `handoff.json` | serialised headline fields for other tracks; every field is checked in `test_track19a.py` |

## Provenance and constraints

- **Base:** clean `main` 35f67a9. No code from c3c4dca, a0a5f68 or 417c8be.
- **Spend:** \$0 remote.
- **Git:** no push and no PR.
- **Downloads:** the arXiv LaTeX sources of 1807.01320 and 1408.4808 live outside the repository, in their own directory. Their sha256 values are in `inputs/downloads_manifest.tsv`.
