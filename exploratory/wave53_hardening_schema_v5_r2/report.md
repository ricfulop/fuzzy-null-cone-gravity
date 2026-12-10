# Wave 53 Track 1R Schema v5 v2 Hardening Report

**Verdict: `SCHEMA_V5_R2_VERIFIED`.** This local CPU repair pass (`$0` spend, zero Spark launches) closes all 12 Level-5 verifier and CLI defects (`L01` through `L12`) uncovered by PR #109 (`b50525048a8bd52d5964c599cd2cb1967f596fcb`). All 71 adversarial cases now fail closed (`18/18` Level-5, `10/10` Level-4, `5/5` `G02` GigaLean vectors, and `38/38` PR #103 tampers), while the clean Boundary 4 physics results from both PR #107 (`09fb05bf13a8d0df4755512c61eb9338217d6476`) and PR #109 pass the hardened Schema v5 v2 gate. [Frozen gate](design_gate.json) · [Final verdict](results/verdict.json) · [Audit ledger](results/schema_v5_r2_audit.json)

## Custody and Task-0 freeze

The branch `research/wave53-hardening-schema-v5-r2-2026-12-10` starts directly from `b50525048a8bd52d5964c599cd2cb1967f596fcb` (PR #109). All four excluded historical commits are absent from ancestry under portable `git cat-file -e` and `git rev-list` checks. Task-0 froze `design_gate.json`, `verdict.py`, and `tests/test_gate.py` in commit `537ed3845da015b09a155e639d99a0f191f62b5a` before any verifier, Lean, or figure code existed, and all three files remain byte-unchanged through final `HEAD`. Every commit touching this lane writes only inside `exploratory/wave53_hardening_schema_v5_r2/` and its byte-identical mirror `artifacts/wave53-hardening-schema-v5-r2-2026-12-10/`.

The offline checker `reproduce.py --check` verifies custody per commit on `git rev-list BASELINE..HEAD -- <lane> <mirror>`, so sibling PRs sitting between `b50525048a8bd52d5964c599cd2cb1967f596fcb` and a squash merge, or unrelated commits stacked on top after merging onto `main`, do not cause false failures.

## Closure of all 12 Level-5 defects and 71/71 rejection matrix

PR #109 demonstrated that PR #107 rejected 6 of 18 Level-5 perturbations (`L13` through `L18`) and accepted 12 (`L01` through `L12`). Schema v5 v2 closes every defect at the validation boundary in `verdict.py`, `schema_v5_verifier_v2.py`, and `gigalean_pin_verifier_v2.py`:

| ID | Entry | Mutated path | New value | PR #107 | Track 1R v2 verdict | Structural guard added |
|---|---|---|---|---|---|---|
| L01 | record | `pillar_B4c.ward_diffeo_max` | `-1` | Survived | `INVALID_FAIL_CLOSED` | Two-sided non-negative norm bound `0 <= val <= 1e-20` |
| L02 | record | `pillar_B4c.multi_regge_max_slope` | `-1` | Survived | `INVALID_FAIL_CLOSED` | Near-forward spin-2 graviton grid max bound `0 < val < 2.0` |
| L03 | record | `pillar_B4a.unified_max_evr_vs_evx` | `1e-4` | Survived | `OBSTRUCTED` | Required closed key + `0 <= val < 1e-15` cross-driver gate |
| L04 | record | `pillar_B4b.min_trace_distance_ablation` | `3` | Survived | `INVALID_FAIL_CLOSED` | Exact density-operator trace-norm bound `0 <= val <= 2.0` |
| L05 | record | `pillar_B4b.total_rotated_pairs` | `0` | Survived | `INVALID_FAIL_CLOSED` | Exact `int` cross-bind `total_rotated_pairs == configs * rotations == 512` |
| L06 | record | `spark_custody.runId` | `"0"*36` | Survived | `INVALID_FAIL_CLOSED` | Required closed key + non-nil RFC-4122 UUID + authorized run allow-list |
| L07 | lean_audit | `source_sha256` | `"0"*64` | Survived | `INVALID_FAIL_CLOSED` | Cryptographic `sha256` recomputation from actual `.lean` file on disk |
| L08 | lean_audit | `mutations` | `{}` | Survived | `INVALID_FAIL_CLOSED` | Non-empty bijection between `mutations` keys and declared `.lean` theorems |
| L09 | figure_data | `04_b4c_6pt_klt_multiregge.mrk_max_slope` | `2.1` | Survived | `INVALID_FAIL_CLOSED` | Strict `(0, 2.0)` ceiling and B4c source cross-binding |
| L10 | pin | `records[0].declaration_count` | `0` | Survived | `INVALID_FAIL_CLOSED` | Exact `int` check `declaration_count == len(declarations) == pinned > 0` |
| L11 | pin | `records[0].role` | `"unassigned"` | Survived | `INVALID_FAIL_CLOSED` | Strict role allow-list `{"pr103_pin", "b4b_entropy_pin"}` + pin binding |
| L12 | pin | `records[0].head_sha` | `"0"*40` | Survived | `INVALID_FAIL_CLOSED` | Strict closed key sets (16 keys v2, 14 keys v1) rejecting unknown keys |
| L13 | record | `pillar_B4c.ward_u1_max` | `1` | Rejected | `OBSTRUCTED` | Preserved upper gate `val <= 1e-20` with lower bound `0 <= val` |
| L14 | lean_audit | `axioms` | `["auditHypothesis"]` | Rejected | `INVALID_FAIL_CLOSED` | Preserved empty axiom list check `axioms == []` |
| L15 | pin | `records[0].declarations[0].signature_sha256` | `"0"*64` | Rejected | `INVALID_FAIL_CLOSED` | Non-degenerate 64-hex check + `declarations_sha256` lock |
| L16 | figure_data | `pr103_anchors.regge_primary_max` | `2.1` | Rejected | `INVALID_FAIL_CLOSED` | Closed anchor keys + `(0, 2.0)` bound + card cross-binding |
| L17 | card | `provenance["103"].commit` | `"0"*40` | Rejected | `INVALID_FAIL_CLOSED` | Exact 13-PR provenance SHA lock (`83` through `109`) |
| L18 | record | `pillar_B4a.unified_max_evr_vs_evd` | `1e-4` | Rejected | `OBSTRUCTED` | Preserved cross-driver gate `< 1e-15` with lower bound `0 <= val` |

Every JSON parse rejects duplicate keys via `object_pairs_hook`, rejects non-finite numbers (`NaN`, `Infinity`), rejects booleans masquerading as integers (`type(x) is int`), and enforces exact closed key sets on every record, sub-pillar, card section, Lean audit object, figure-data section, and GigaLean pin record. Signed quantities such as `multi_regge_max_slope` (maximum over the near-forward spin-2 graviton grid reaching `t_1 = -0.002` near `j = 2`) are distinguished from non-negative error norms, spreads, and density-operator trace distances (`0 <= ||rho_full - rho_abl||_1 <= 2.0`).

Across all four adversarial suites, Schema v5 v2 achieves `71/71` fail-closed rejections: `18/18` Level-5 (verified in isolated subprocesses on both upgraded PR #107 artifacts and Track 1R native artifacts), `10/10` Level-4 (`G01` through `G10`), `5/5` `G02` GigaLean variants (`G02a` through `G02e`, plus bonus `G02f` unapproved advanced-head forgery), and `38/38` PR #103 tampers (`17/38` caught physically or structurally and `21/38` by pinned content digests). [Level-5 results](results/level5_r2.json)

![Rejection matrix across 71 adversarial cases](figures/01_rejection_matrix_71.png)

## Clean Boundary 4 physics verification

Without rerunning any Spark physics sweeps, `schema_v5_verifier_v2.py` and `assemble_verdict_r2.py` score the pinned read-only Boundary 4 outputs from both PR #107 and PR #109 through the frozen `reduce_wave53_r2` reducer:

- **PR #107 primary B4a/B4b/B4c:** `unified_max_evr_vs_evd = 1.143e-23`, `unified_max_evr_vs_evx = 1.066e-23`, `min_trace_distance_ablation = 0.197566`, `total_rotated_pairs = 512`, `ward_diffeo_max = 0.0`, `multi_regge_max_slope = 1.9990902049335826`. Verdict: `SCHEMA_V5_R2_VERIFIED`.
- **PR #109 independent B4a/B4b/B4c:** `unified_max_evr_vs_evd = 1.060e-23`, `unified_max_evr_vs_evx = 1.060e-23`, `min_trace_distance_ablation = 0.197566`, `total_rotated_pairs = 512`, `ward_diffeo_max = 0.0`, `multi_regge_max_slope = 1.999090204933584`. Verdict: `SCHEMA_V5_R2_VERIFIED`.

![Two-sided physical domain intervals and strict closed key sets](figures/02_domain_bounds_and_schema.png)

## Live read-only GigaLean pins and Lean 4.36.0 certificate

`gigalean_pin_verifier_v2.py` separates mandatory cryptographic content verification (`declarations_sha256`, `declaration_count == len(declarations) > 0`, `theorem_names`, `sorry_count == 0`, `axiom_count == 0`, `custom_axioms == []`, `vbm_writes_performed == 0`) from upstream repository head advancement (`head_status` in `{"exact", "advanced_signature_preserved"}`). Offline verification requires any advanced head to match the pinned witnessed head list and (for own-repo files) byte-identical git blobs, so arbitrary head forgery (`G02e`, `G02f`) and extra `head_sha` key injection (`L12`) still fail closed. Live read-only GET verification against `https://api.gigalean.org/api/v1/decls` confirmed `12/12` pins (`9` PR #103 + `3` B4b entropy pins), `320/320` declarations matching digests, `7` `exact` heads, `5` `advanced_signature_preserved` heads (`1` TauCeti + `4` own-repo files byte-identical to baseline), `0` sorries, `0` axioms, and `0` VBM writes. [Pin ledger](results/gigalean_pins_v5.json)

`lean_cert_r2.py` generated and compiled `lean/Wave53SchemaV5R2.lean` with Lean 4.36.0 (`lean -j1 -DwarningAsError=true`), producing `28/28` zero-axiom Pure-`Init` theorems (`0` imports, `0` sorries, `0` warnings, `axioms = []`) with `28/28` (`100%`) live semantic mutations killed. [Lean certificate](lean/Wave53SchemaV5R2.lean) · [Lean audit](results/lean_audit.json)

![Live GigaLean pins and Pure-Init Lean 4.36.0 mutation kill summary](figures/03_gigalean_and_lean_audit.png)

## Portable reproduction

Run both commands from either `exploratory/wave53_hardening_schema_v5_r2/` or `artifacts/wave53-hardening-schema-v5-r2-2026-12-10/`:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

Both commands pass in the lane, in the byte-identical mirror, and in a fresh single-branch simulated squash-merge clone onto `b50525048a8bd52d5964c599cd2cb1967f596fcb` with a sibling commit before the squash and an extra unrelated commit on top. All three PDF figures embed Arial only (`pdffonts`) with zero raster images (`pdfimages -list`), and all three 300-dpi PNGs were inspected visually.
