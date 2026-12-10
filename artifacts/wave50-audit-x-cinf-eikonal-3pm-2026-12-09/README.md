# W50-XCINF-EIKONAL: audit of W49-CINF-EIKONAL-3PM

This lane is an independent cross-family audit of the Wave 49 lane `exploratory/wave49_cinf_eikonal_3pm_bridge/`, merged at `731667c7` (PR #86).

**Frozen audit verdict: `AMENDED`.** The triggers are A1, A2, A3, A4, A5, A7, A9, A11 and A13; no refutation or invalidity trigger fired. The findings, figures, Spark ledger and Honest Open Limits are in [report.md](report.md).

## Task-0 (frozen at `ccbb33ec`, byte-unchanged since)

| File | Role |
|---|---|
| [design_gate.json](design_gate.json) | thresholds, evidence schema, probe definitions |
| [verdict.py](verdict.py) | reducer: `INVALID_AUDIT_FAIL_CLOSED` > `REFUTED` > `AMENDED` > `VERIFIED` |
| [tests/test_gate.py](tests/test_gate.py) | reducer tests |

## Pipeline

| Step | Script | Output |
|---|---|---|
| W49 custody and isolated live replay | [custody.py](custody.py) | `results/custody.json` |
| Static tautology and proof-language audit | [static_audit.py](static_audit.py) | `results/static.json` |
| Every printed number in W49's report | [report_numbers.py](report_numbers.py) | `results/report_numbers.json` |
| P1 high-precision rebuild | [p1_rebuild.py](p1_rebuild.py) | `results/p1_rebuild.json`, `results/p1_cache/` |
| P1 live AMD-01 scoring | [p1_amd01.py](p1_amd01.py) | `results/p1_amd01.json` |
| P2 Wave 48 box control | [w48_control.py](w48_control.py) | `results/w48_control.json` |
| P2 literature normalizations | written from the full text of arXiv 2008.12743v2 and 2104.03256v2 | `results/p2_lit.json` |
| Spark sweep (12 task kinds) | [spark_probe.py](spark_probe.py), [spark_runner.py](spark_runner.py), [spark_run.sh](spark_run.sh) | run log |
| Transport check | [harvest.py](harvest.py) | `results/spark/*.json`, `results/spark_ledger.json` |
| W49 reducer under repair sets | [repair_sets.py](repair_sets.py) | `results/repair_sets.json` |
| Evidence and frozen verdict | [analysis.py](analysis.py), [audit_common.py](audit_common.py) | `results/evidence.json`, `results/analysis_details.json`, `results/verdict.json` |
| Follow-up for the alpha = 2.5 plateau (not part of the verdict) | [boundary_diag.py](boundary_diag.py) | `results/boundary_diag.json` |
| Lean checks | [lean/Wave50Audit.lean](lean/Wave50Audit.lean), [lean_check.py](lean_check.py) | `results/lean_check.json` |
| Figures | [figures.py](figures.py) | `figures/fig1`–`fig6` (.pdf, .png) |
| Hygiene, integrity, replay | [hygiene.py](hygiene.py), [reproduce.py](reproduce.py) | `integrity.json` |

[decisions.tsv](decisions.tsv) records every design choice (D01–D25).

## Running

Use the repository's pinned environment (`exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/local.sh`, Python 3.12):

```
local.sh -I reproduce.py --check            # a few minutes
local.sh -I reproduce.py --check --full     # adds the P1 rebuild (about 15 minutes) and the other local probes
```

No check launches compute. The Spark evidence comes from one tracked run (`cf36e786`, recorded in `results/spark_ledger.json`), and the checks re-verify its payloads from their SHA-256 hashes. The report's ledger lists all three Spark runs.
