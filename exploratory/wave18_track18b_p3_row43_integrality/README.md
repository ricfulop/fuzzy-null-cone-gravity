# Wave 18 Track 18B: matter-parity ℙ³ row (3,1,5,1)

**Result.** Row 43 is OBSTRUCTED (certified): x·S = 11/3 on an explicit smooth surface of an explicit smooth member. Row 33 is OPEN, with one 2-primary order-4 gap. The recommendation for the ℙ³ hot backup is HOLD. Read `report.md` first. The headline record is `track18b_handoff.json`.

| File | Role |
|---|---|
| `toric43.py` | 6-dimensional fan (17A rays, X17A twist), SR ideal, P monomials, coefficient degrees |
| `members43.py` → `members43.json` | explicit integer members gen, tun, e1s, e0y |
| `smooth43.py`, `run_smooth.sh` → `smooth_*.json` | GF(p) smoothness certificates on 39 charts, 2 primes |
| `hodge43.py` → `hodge43.json` | Hodge numbers from toric line-bundle cohomology |
| `surfaces43.py` → `surfaces43.json` | ℚ certificates: 16 surfaces in Y, smooth; 7 split identities |
| `chow43.py`, `geometry43.py` → `geometry43.json` | Chow ring, χ, c₂, Gram matrix, unique flux, surface pairings |
| `engine7.py`, `rows7.py` → `rows7.json` | X17A's 7-dimensional engine: rows 33 and 43, section surfaces, family lines |
| `analysis43.py` → `analysis43.json` | discriminant group, glue, obstruction finder, primary parts |
| `phases43.py`, `phase_geometry43.py` → `phases43.json`, `phase_geometry43.json` | flips and flux transport |
| `parity43.py` → `parity43.json` | parametric Chow ring, parity polynomials |
| `nl_escape43.py` → `nl_escape43.json` | escape scan along S⊥ |
| `gen_lean43.py` → `Track18B.lean`, `lean_mutations.json` | Lean 4.36.0 arithmetic certificates and mutations |
| `fig43.py` → `fig_row43_obstruction.{pdf,png}` | figure |
| `handoff43.py` → `track18b_handoff.json` | headline record with a consistency checker |
| `reproduce.py` | runs every stage in order (load guard, thread caps) |
| `test_track18b.py` | `pytest -p no:cacheprovider -W error -v test_track18b.py` |
| `decisions.tsv` | methodological choices |
| `paper_data.py`, `lattice43.py` | transcriptions and helpers copied from X17A, with provenance noted in each file |
| `logs/` | stage logs |
