# W29-R3B: compact and deformed corner-algebra sewing

Route III-B test of Paper II's corner sector: two explicit corner algebras are coupled to Paper II's finite-ball Brown-York budget and tested for three things:
- sewing positivity;
- the area-law exponent across multi-diamond interfaces;
- the Prop 3 boost-compression defect (`7.46 = 5 sqrt(109)/7`).

The track also audits the Wave 12 infrared lock. The two algebras are:
- A: a periodic Euclidean boost with a KMS clock;
- B: U_q(sl_2) at `q = exp(i pi/(k+2))`.

Read [report.md](report.md) for the verdict, the numbers and the Honest Open Limits.

## Reproduce (local CPU, single-threaded)

```
python3 reproduce.py            # recompute results/, decisions.tsv, figures/, verdict.json (~40 s)
python3 reproduce.py --check    # recompute into .check_tmp/ and compare byte for byte
python3 -m pytest -p no:cacheprovider -W error
```

Lean needs the 4.36.0 toolchain under `~/.elan/toolchains/leanprover--lean4---v4.36.0`, run offline. Paper II's Prop 3 script is imported read-only from `paper2/verification/`, so run from a checkout of the repository.

## Files

| file | role |
|---|---|
| `design_gate.json`, `verdict.py`, `test_gate.py`, `conftest.py` | Task-0 freeze (commit `21541e5b`), hashes in `freeze_record.json` |
| `common.py` | spin-2 Gel'fand-Naimark generators, projector algebra, strict JSON, Arial figure writer |
| `m1_baseline_prop3.py` | exact `5 sqrt(109)/7` baseline and budget profile |
| `m2_construction_A.py` | periodic KMS clock, thermal floor theorem checks, cyclic variant |
| `m3_construction_B_defect.py` | U_q and classical windows with the Brown-York ceiling, undeformed control |
| `m4_sewing_entropy.py` | sewing Grams, N-diamond chains, F-moves, corner entropies, subdivision |
| `m5_ir_lock.py` | Wave 12 lock elasticity, ablation, Lambda-free candidates |
| `lean/Wave29Route3B.lean`, `lean_verify.py` | pure-Init Lean core, axioms and mutation kills |
| `make_figures.py`, `figures/` | Arial-only PDF, 300-dpi PNG and SVG figures |
| `results/`, `verdict.json`, `decisions.tsv` | outputs |
| `sources.json` | literature anchors with pages and equations |
