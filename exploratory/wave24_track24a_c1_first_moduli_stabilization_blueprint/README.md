# Wave 24 Track 24A: C1-first controlled moduli-stabilization blueprint

Scope: small-W0 KKLT, heterotic stabilization on 22B and BHOP, and type IIA / non-geometric vacua, scored against frozen gates G1-G8. Leading-order diagonal type IIB LVS is the negative control only (user decision D2).

**Verdict:** no candidate reaches C1. The mechanism verdicts, from `verdict.py`, are KKLT HOLD, HET HOLD and IIA_NG HOLD. The best Wave 25 route is K3. See `report.md` and `wave25_blueprint.md`.

## Files

**Frozen gates and verdict code**
- `design_gate.json`, `rubric.json`: frozen in the Task 0 commit `d8c297f`, before any scoring. Their hashes are in `decisions.tsv` row D01.
- `verdict.py`: computes the G1-G4 grades from numbers and every verdict from grades. It also holds the reachability controls.

**Computation**
- `data_sources.py`: public data, with URL, sha256, licence and safe loaders. Nothing downloaded is committed; the cache is `W24A_CACHE`.
- `toric.py`, `kklt_k1.py`, `run_k1.py`: DKMMR reproduction (K1, and the K1x cross-check), the non-favorable sector, the volume check and the chirality tension.
- `kklt_k2.py`: MMNS aule (K2) and the W0 window.
- `heterotic_potential.py`: exact 22B and BHOP topology, Bianchi margins, slopes, and the 4D potential with its SUSY points, Hessians and no-go branch.
- `iia_ng.py`: the DGKT spectrum, the rigid chiral index, Landau-Ginzburg g_s bounds and the DGKT scalings.

**Synthesis**
- `scores.py`: writes `scores.tsv` (every candidate x every gate) and `results/summary.json`.
- `figures.py`: writes `figures/` (Arial only, 300-dpi PNG plus PDF).
- `lean/W24A_exact.lean` and `verify_lean.py`: the exact arithmetic, with 8 live mutations. The result is `results/lean_check.json`.
- `handoff.py`: writes `wave24_handoff.json`. Its `validate()` checks every field.

**Records**
- `reproduce.py`: reruns everything and compares with the committed files.
- `report.md`, `wave25_blueprint.md`, `decisions.tsv`, `compute_ledger.tsv`, `sources.tsv`.

## Commands

Run these from this folder:

```
PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v tests
python3 reproduce.py --no-download
python3 reproduce.py    # also verifies and uses the public data (W24A_CACHE)
```

Budget: 16 CPU core-hours hard cap and `$0` remote spend. Usage is in `compute_ledger.tsv`.
