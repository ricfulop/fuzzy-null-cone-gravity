# Wave 53 Boundary 3

[Report](report.md) · [Frozen design](design_gate.json) · [Verdict](results/verdict.json) · [Evidence summary](results/summary.json)

Run from this folder or its tracked artifact mirror with Python, NumPy, SciPy, mpmath, Pillow, pytest, Poppler, and Lean 4.36.0 on the path or available through Elan.

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

Replay checks the branch scope, freeze hashes, mirrors, SHA-256 receipts, reducer, Arial vector and 300 dpi preview formats, and live Lean mutations. Full numerical sweeps run on the Spark CPU. Their verified payloads ship with this folder. Plot regeneration uses `python3 -B figures.py --arial <Arial-font-file>`.

The result distinguishes the leading cut of the available Hermitian Born projection from the scalar toy ansatz and from a complete physical one-loop amplitude. The report gives the assumptions and missing data for each claim.
