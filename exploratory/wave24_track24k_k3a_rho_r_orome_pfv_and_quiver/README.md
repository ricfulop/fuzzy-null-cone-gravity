# Track 24K reproduction

Run from this folder using Python 3 with SciPy, NumPy, and pandas for input
reconstruction, matplotlib and Pillow for figures and their checks, and
pytest. The local guarded driver uses clang++ with C++17 and exact integer
arithmetic. The proof verifier uses Lean 4.36.0 and imports only Init.

- `PYTHONDONTWRITEBYTECODE=1 python3 reproduce.py` rebuilds headline results,
  handoff and figures using the archived evidence.
- `PYTHONDONTWRITEBYTECODE=1 python3 reproduce.py --stage1` repeats the
  frozen search and exact rational checks.
- `PYTHONDONTWRITEBYTECODE=1 python3 reproduce.py --stage2` reruns the quiver
  checks from the Stage 1 file committed to this branch. Stage 1 must have
  passed. The standalone mirror includes the exact Stage 2 measurements.
- `PYTHONDONTWRITEBYTECODE=1 python3 job.py lean python3 lean_verify.py`
  rebuilds the proof and retries the four live mutations.
- `PYTHONDONTWRITEBYTECODE=1 python3 job.py pytest pytest -p no:cacheprovider -W error -v`
  runs the full test and hygiene suite.

To rebuild the input, use the pinned `mmns` and `dkmmr` URLs in
[sources.tsv](sources.tsv), save them to `downloads/mmns/data.p` and
`downloads/dkmmr/src.tar.gz`, and run
`PYTHONDONTWRITEBYTECODE=1 python3 reproduce.py --prepare`. The isolated
reader checks the SHA-256 pins before decoding them. The source archives
are excluded from the research record. The existing
[period and geometry file](inputs/period_geometry.json) is sufficient for
ordinary replay.

The 24K phases, reference checks and measured scopes are described in the
[report](report.md). The [handoff](wave24_handoff.json) pins its supporting
files.
