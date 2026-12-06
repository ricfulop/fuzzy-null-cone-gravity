# Verification record

The audit branch starts at `35f67a9beda43ede9f3e26620517ffbb4a975e1b`. The three quarantined commits were individually checked and excluded from the audit and audited commit ancestry. The audited package was materialized from `b7c3df6c02d5a1c54cf1f229498ca6e5b22897d7` in a disposable directory.

| Archived 24A replay | Result |
| --- | --- |
| `python3 -m pytest -p no:cacheprovider -W error -v` | 129 passed, zero failures, skips or warnings. |
| `python3 verify_lean.py` | 26 theorems, eight live mutations killed. Zero warnings and zero sorry. |
| `python3 reproduce.py --no-download` | Six of six stages reproduced, including figure bytes, Lean and handoff. |
| Public input provenance | Four download hashes and two project-blob hashes matched. The raw downloads stayed outside Git. |
| Figures | Three PDFs used ArialMT exclusively after stripping the subset prefix. All three PNGs report 300 dpi and were inspected. |
| Local jobs | J17 and J21 exceeded the 1-minute load ceiling by 2.6 and 1.3. The archived ledger groups some historical timings as estimates. |

The local audit runs are recorded in [the CPU ledger](compute.tsv). The audit's test suite validates verdict reachability, a live grade flip, the numerical headlines, each serialized handoff field, and text and JSON hygiene. The independent Lean compile and its live mutations are recorded in [the Lean output](lean.json). [Provenance](sources.tsv)

The independent suite passed 80 tests with zero failures, skips or warnings. It killed 77 handoff field mutations. Lean compiled 11 named certificates with zero warnings or sorry and reported only propext and Quot.sound across the printed certificates. All three independent Lean mutations were killed. Total measured local CPU was about 0.021 core-hours, including the historical replay and two early implementation attempts that failed and were corrected.
