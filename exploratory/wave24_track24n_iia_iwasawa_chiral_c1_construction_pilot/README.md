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

Result: **SEED-PARTIAL [I3:massless_zero] -> HOLD** (I1 PASS, I2 PASS at P1, I3 FAIL on 15 certified-flat open
moduli plus 48 uncomputed twisted sectors, I4 NOT_RUN). See `report.md`.

Reproduce (from this folder, local CPU only):

    python3 -B reproduce.py A          # control.json, seed.json, d6_sector.json
    python3 -B reproduce.py B          # spectrum.json (only after a Stage A PASS)
    python3 -B reproduce.py assemble   # results.json, wave24_handoff.json
    python3 -B make_figures.py         # figures/
    pytest -p no:cacheprovider -W error -v

- `stagea.py`, `stageb.py`, `iwasawa.py`: the Stage A and Stage B computations and the Iwasawa geometry.
- `handoff.py`: builds and checks `wave24_handoff.json`.
- `lean/Iwasawa24N.lean`: exact arithmetic (Lean 4.36.0, pure Init).
- `cpu_ledger.tsv`: every process, including debug, stopped and verification (stage V) runs.
