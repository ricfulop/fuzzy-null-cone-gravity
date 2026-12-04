# Wave 24 Track 24A: C1-first controlled moduli-stabilization blueprint

Scope: small-W0 KKLT, heterotic stabilization on 22B and BHOP, and type IIA / non-geometric vacua, scored against frozen gates G1-G8. Leading-order diagonal type IIB LVS is the negative control only (user decision D2).

- `design_gate.json`, `rubric.json`: frozen in the Task 0 commit, before any scoring (hashes in `decisions.tsv` row D01).
- `verdict.py`: computes G1-G4 grades from numbers and every verdict from grades; reachability controls.
- `tests/`: run `PYTHONDONTWRITEBYTECODE=1 python3 -m pytest -p no:cacheprovider -W error -v tests` from this folder.

Budget: 16 CPU core-hours hard cap, `$0` remote spend; usage in `compute_ledger.tsv`.
