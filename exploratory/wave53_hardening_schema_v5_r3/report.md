# Wave 53 Track 1R3 Schema v5 v3 Hardening Report

**Verdict: `SCHEMA_V5_R3_VERIFIED`.** This local CPU hardening pass (`$0` paid spend, zero Spark launches, zero GigaLean VBM writes) upgrades Schema v5 v2 into **Schema v5 v3**, closing all 8 Level-6 documented-check contradictions (`L6-09`, `L6-10`, `L6-13`, `L6-14`, `L6-19`, `L6-20`, `L6-21`, `L6-23`) and all 11 cross-file and Git-blob evidence-binding gaps (`L6-27`, `L6-28`, `L6-30` through `L6-36`, `L6-38`, `L6-39`) identified by PR #115 (`41d9149f01f08568e2121e3861969948736ed4a0`). Across all adversarial suites, `108/108` hostile vectors fail closed in isolated subprocesses (`36/36` hostile Level-6, `18/18` Level-5, `10/10` Level-4, `5/5` `G02`, `1/1` `G02f`, and `38/38` PR #103 tampers), all `3/3` documented RFC-8259/IEEE-754 numeric spelling normalizations (`L6-01`, `L6-03`, `L6-05`) match the written contract, and both clean Boundary 4 bundles (PR #107 and PR #109) return `SCHEMA_V5_R3_VERIFIED`. [Frozen gate](design_gate.json) · [Final verdict](results/verdict.json) · [Audit ledger](results/schema_v5_r3_audit.json)

## Custody and Task-0 freeze

The branch `research/wave53-hardening-schema-v5-r3-2026-12-10` starts directly from `41d9149f01f08568e2121e3861969948736ed4a0` (PR #115). All excluded historical commits are verified absent from ancestry using portable `git cat-file -e` and `git rev-list` probes. Task-0 froze `design_gate.json`, `verdict.py`, and `tests/test_gate.py` in both `exploratory/wave53_hardening_schema_v5_r3/` and its byte-identical mirror `artifacts/wave53-hardening-schema-v5-r3-2026-12-10/` at commit `26bfe785ee755ab966687a27b1674d573ee05464` (parent `41d9149f01f08568e2121e3861969948736ed4a0`, `6` paths touched). Those three files remain byte-unchanged through final `HEAD`.

`reproduce.py --check` checks commit scope per commit across `git rev-list 41d9149f01f08568e2121e3861969948736ed4a0..HEAD -- <lane> <mirror>`, so unrelated sibling PRs merged before or after a squash commit on `main` do not break offline verification.

## Closure of all 19 Level-6 gaps and 108/108 isolated matrix

PR #115 tested 39 Level-6 fixtures against PR #113: 17 failed closed, 3 exercised permitted JSON numeric spellings, 8 contradicted advertised parser/schema/Lean checks, and 11 exposed unchecked cross-file bindings. Schema v5 v3 closes all 19 gaps directly inside frozen `verdict.py` and `gigalean_pin_verifier_v3.py`:

| IDs | Category | PR #113 outcome | Schema v5 v3 outcome | Structural fix |
|---|---|---|---|---|
| `L6-09`, `L6-10` | Contradiction (2) | Accepted | `INVALID_FAIL_CLOSED` | Recursive `validate_schema_tree` with `type(x) is int` and `strict_json_equal` across `record`, `card`, `figure_data`, `lean_audit`, and `gigalean` |
| `L6-13`, `L6-14` | Contradiction (2) | Accepted | `INVALID_FAIL_CLOSED` | Global printable-ASCII key guard (`key.isascii()` and `32 <= ord(c) <= 126`) plus recursive exact closed key sets on every nested dict |
| `L6-19`, `L6-21` | Contradiction (2) | Accepted | `INVALID_FAIL_CLOSED` | Parse SHA-256-verified `.lean` source and require `mutations[thm]["original"] == declared_exprs[thm]` for every theorem |
| `L6-20` | Contradiction (1) | Accepted | `INVALID_FAIL_CLOSED` | Live `lean -j1 -DwarningAsError=true` subprocess execution in `verify_lean_audit_v5_r3` verifying clean zero-axiom compilation and semantic `decide` false diagnostics on every substituted mutation |
| `L6-23` | Contradiction (1) | Accepted | `INVALID_FAIL_CLOSED` | `strict_json_equal(record["lean_certificate"], lean_audit)` in bundle validation plus live Lean check in `reduce_wave53_r3` |
| `L6-27`, `L6-28` | Cross-file gap (2) | Accepted | `INVALID_FAIL_CLOSED` | Bind `own_repo_index_disclosure.indexed_head_sha` to own-repo pin record heads and `target_baseline_sha` to the pinned comparison commit |
| `L6-30` | Cross-file gap (1) | Accepted | `INVALID_FAIL_CLOSED` | Bind `figure_data["04_b4c_6pt_klt_multiregge"]["mrk_max_slope_pr109"]` to the pinned PR #109 B4c slope (`1.999090204933584`) |
| `L6-31`..`L6-33`, `L6-39` | Cross-file gap (4) | Accepted | `INVALID_FAIL_CLOSED` | Strictly cross-bind `record["pillar_B4a"]`, `record["pillar_B4b"]`, and `record["pillar_B4c"]` (including `multi_regge_rows == 48`) against `figure_data` and pinned PR #107/PR #109 sources |
| `L6-34` | Cross-file gap (1) | Accepted | `INVALID_FAIL_CLOSED` | Bind `card["gigalean_v5_summary"]["pins_file_sha256"]` and disclosure summary to the supplied pin ledger's computed SHA-256 |
| `L6-35`, `L6-36`, `L6-38` | Cross-file gap (3) | Accepted | `INVALID_FAIL_CLOSED` | Pin authoritative Git-blob `semantic_sha256` digests of PR #107 and PR #109 `b4a`/`b4b`/`b4c` payloads in `design_gate.json` and `verify_b4_sources_v5_r3`, blocking coordinated figure+source forgery |
| `L6-01`, `L6-03`, `L6-05` | Spelling contract (3) | Accepted | `SCHEMA_V5_R3_VERIFIED` | Documented explicitly in `design_gate.json` (`-0.0` and `0E+09` as finite float `0.0` in real norms, `-0` as exact int `0`; while `-0.0` and `5.12e2` in exact-int fields, leading zeroes `00`, and `1e9999` fail closed) |

Every one of the `108` hostile vectors (`36` Level-6 + `18` Level-5 + `10` Level-4 + `5` G02 + `1` G02f + `38` PR #103 tampers) and `3` spelling contracts runs in its own isolated `python3 -B` subprocess, achieving `108/108` fail-closed rejections (`0` survivors) and `3/3` documented spelling matches. Both clean PR #107 and PR #109 Boundary 4 bundles pass both the single-record reducer and full cross-file bundle validator with `SCHEMA_V5_R3_VERIFIED`. [Level-5 results](results/level5_r3.json) · [Level-6 results](results/level6_r3.json)

![Rejection matrix across 108 isolated adversarial vectors and 39 Level-6 cases](figures/01_rejection_matrix_108.svg)

![Closure of all 19 Level-6 gaps by verifier boundary and recursive closed key cardinalities](figures/02_level6_gap_closures.svg)

## Live read-only GigaLean pins and Lean 4.36.0 certificate

`gigalean_pin_verifier_v3.py` fetched all `12/12` read-only GET pins from `https://api.gigalean.org/api/v1/decls` (`9` PR #103 + `3` B4b entropy pins, `320/320` declarations matching cryptographic digests, `7` `exact` heads + `5` `advanced_signature_preserved` heads, `0` sorries, `0` axioms, `0` VBM writes). All four own-repository files are verified byte-identical across the live indexed head (`af3a873cf942618a11eb3af8f24d527ebe325524`), pinned head (`b2ac9714176dbbc3a8415a0509b8a2edc3650be9`), and PR #115 baseline (`41d9149f01f08568e2121e3861969948736ed4a0`), and the pin CLI self-tests reject `G02a`–`G02f`, `L10`–`L12`, `L15`, `L6-18`, and `L6-24`–`L6-28` in isolated subprocesses. [Pin ledger](results/gigalean_pins_v5.json)

`lean_cert_r3.py` generated and compiled `lean/Wave53SchemaV5R3.lean` under Lean 4.36.0 (`lean -j1 -DwarningAsError=true`), proving `36/36` zero-axiom Pure-`Init` theorems (`0` explicit imports, `0` sorries, `0` warnings, `axioms = []`) with `36/36` (`100%`) live semantic mutations killed. [Lean certificate](lean/Wave53SchemaV5R3.lean) · [Lean audit](results/lean_audit.json)

![Live read-only GigaLean pins and Pure-Init Lean 4.36.0 certificate lineage](figures/03_gigalean_and_lean_audit.svg)

## Portable reproduction

Run both commands from either `exploratory/wave53_hardening_schema_v5_r3/` or `artifacts/wave53-hardening-schema-v5-r3-2026-12-10/`:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

Both commands pass in the lane, in the byte-identical mirror, and in a disposable single-branch clone simulating a squash merge onto `41d9149f01f08568e2121e3861969948736ed4a0` with unrelated commits before and after the squash. All three vector PDFs embed Arial only (`pdffonts`) with zero raster images (`pdfimages -list`), all three SVGs contain zero embedded raster elements, and all three 300-dpi PNGs were inspected visually.
