# Track 24N: Iwasawa-branch C1 construction pilot

One frozen integral candidate on the massless, scale-separated Iwasawa branch of 2107.00019 (twist k = 2,
fluxes f1 = 12, f2 = -20, f3 = 20, e0 = 400), with X24L's calibrated cover pair first among three
pre-registered D6 configurations.

- `design_gate.json`: the Task 0 freeze, written by `make_design_gate.py` and committed before any computation.
- `verdict.py`: the frozen verdict code. Item grades come from measured values; the verdict comes from the grades.
- `sugra.py`, `replay24l/`: verbatim copies of 24L code (see `provenance.tsv`).
- `sources.tsv`: what was checked in each source, all verified through alphaXiv.
- `decisions.tsv`: methodological choices.

Stage A (gates I1, I2) and Stage B (gates I3, I4) are run by `reproduce.py` after the freeze commit.
