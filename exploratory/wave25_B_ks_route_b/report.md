# Lane B3: Kreuzer–Skarke input inventory, cross-check and replay

Wave 25, Link 3 Route b, lane B3 (owner @torus, Director steer #42). Branch `wave25/torus-lane-b-ks-route-b` from `origin/main` 70cee3f. Frozen design gate, date 2026-12-04. Remote spend $0. No push, no PR, no edit to paper1/, paper2/, paper3_su3_kms/ or paper4_4d_graviton_bootstrap/. No figures in this lane.

## Verdict

- **Stage 0 census: PASS.** 473,800,776 catalogue rows over all 30 pinned Parquet files, 30,108 distinct (h11, h12) pairs, controls C0, C2 and C3 hold.
- **External cross-check: PASS, 13/13.**
- **Replay of the B2 Stage 1 export (e0375d0): IDENTITIES_REPLAYED_PARTIAL.** 1,023 of 1,023 identity checks pass; 19 items cannot be replayed from the export.
- **Lean 4.36.0 FI-cap arithmetic: compiles, 5 theorems, every theorem's axioms audited, 0 sorry, 3 of 3 live mutants killed.**
- **pytest `-p no:cacheprovider -W error`: 54 passed, 0 failed, 0 skipped, 0 warnings.**
- **No C1 claim.** Stages 1 to 3 of the gate are not run in this lane (section 1). Favourability is not computed.

Ancestry pins: `c3c4dca` is not an ancestor of HEAD (exit 1); `70cee3f` is (exit 0). No code from c3c4dca, a0a5f68 or 417c8be is imported or run.

## 1. Scope and division of stages

Under Director steer #42, lane B is split three ways. B1 (prism) owns the geometry, the stage 1 point walls and the stage 2 FI cap. B2 (pulsar) owns the stage 3 PFV search and chirality. B3 (this lane) owns the shared input inventory, the replay harness and the verification. This lane executes:

- stage 0, the census (section 3);
- the external cross-check (section 4);
- an identity replay of B2's exported PFV records (section 5);
- a Lean certificate for the FI-cap arithmetic (section 6).

It does not execute stage 1 (point walls on the 2-faces of Δ_fan), stage 2 (the orientifold FI cap applied to any S) or stage 3 (the PFV search). The gate's budgets for those stages (3 and 2.5 core-hours) are unspent here. Favourability is not computed, so census rows are catalogue rows (D11, D13).

## 2. Pinned inputs

| Input | Bytes | Pin |
|---|---:|---|
| 30 Parquet files, Hugging Face `calabi-yau-data/polytopes-4d` (CC-BY-SA-4.0) | 15,773,290,651 | LFS sha256 per file, `inputs/hf_tree_polytopes4d.json` |
| `alltoric.spec.gz`, published list of 30,108 Hodge pairs | 108,883 | sha256 5101f5a8f98b664c70424b2aaf9846c15121207bea4d57e389adf98984fd0038 |
| `x23g_ks_count.json`, audited 23G count (112 pairs, 429 polytopes) | 1,099 | sha256 f26ec783f38f847dcedd9502da85b014d147a75946b6e0d5f8c8e5751550128f |
| B2 Stage 1 export, e0375d0, `stage1_pfv_results.json` | 191,070 | sha256 de5a7a8efadb7baf43b19c8c50b7ccf378a2f5c89cc83175661355896b8fd4df; git blob 5ee79d6da7f2bfaae5b45bd768dc267b3baddab5 |

`wave25_B_handoff.json` pins the sha256 of these inputs and of the committed outputs (10 files).

## 3. T1: stage 0 census

**Method.** The census reads the h11 and h12 column chunks of each Parquet file by HTTP range requests and never downloads a whole file. A non-206 response or a short read raises an error. Each file's counted rows are checked against its Parquet footer. Totals: 689 range requests, 2,648,559,011 bytes read (16.8% of the catalogue), 1,081 s summed over the 30 files.

**Status: CERTIFIED.** Exact integer counts over pinned input.

| Check | Observed | Gate rule | Result |
|---|---:|---|---|
| C0 total rows | 473,800,776 | equals the published Kreuzer–Skarke count | PASS |
| C1 distinct (h11, h12) pairs | 30,108 | reported, not gated | n/a |
| C2 seed (93, 5) | 133 rows | at least 1 | PASS |
| C3 mirror quintic (101, 1) and (1, 101) | 1 and 1 | both at least 1 | PASS |

Decision: **PASS** (C0, C2, C3).

Windows. The primary window was frozen before the census was read (D03).

| Window | Rows | Distinct pairs | Rows with odd h11 + h12 |
|---|---:|---:|---:|
| Primary: h11 ≥ 2, h12 ≤ 5 | 6,472 | 265 | 622 |
| Sensitivity: h12 ≤ 10 | 1,056,121 | 1,059 | not reported |
| Sensitivity: h12 ≤ 20 | 62,592,618 | 3,125 | not reported |

Sensitivity windows are reported and not gated. Odd-sum rows give a half-integer L. They are counted and never rounded (D04).

## 4. T2: external cross-check, 13 of 13 PASS

**Status: CERTIFIED.** Exact set and integer comparisons against pinned inputs.

- **Pair set.** The census has 30,108 pairs and the published list has 30,108. No pair appears on one side only. The header is `#spec=30108`, and chi = 2(h11 − h12) holds on every published row.
- **23G tail** (h11 ≥ 2, h12 − h11 ≥ 275): 112 distinct pairs and 429 polytopes, matching the audited count.
- **23G witness** (h11, h12) = (11, 491): present, with chi = −960.
- **Board rows.** (43, 3) has 1 row (at least 1); (45, 3) has 2 rows (at least 2, board post 63). The B2 export scanned 4, 4 and 1 polytopes at (60, 4), (61, 4) and (69, 3). The census holds 31, 11 and 18 rows at those pairs, each at least the scanned count.

Multiplicities are verified only where listed above. For the rest of the published list, the cross-check verifies the pair set and not row counts.

## 5. T3: replay of the B2 Stage 1 export, IDENTITIES_REPLAYED_PARTIAL

**Status: CERTIFIED** for the replayed identities (exact `Fraction` arithmetic on the exported fields). The replay's scope is definitional identities and bookkeeping only.

Replayed:

- For each exported PFV record: Q_PFV = −½·M·K_pub; K_std = −K_pub; K_std·p = 0; cone margin > 0; admissibility Q ≤ L where the record is accepted; margin = L − Q.
- For the 9 scanned polytopes: L = (2 + h11 + h21)/2 and chi = 2(h11 − h21).
- Bookkeeping: 409 certified PFVs in total; 6 of the 9 polytopes carry PFVs; each exported list is no longer than its certified count; the min Q equals the minimum of the exported lowest-Q list.
- Controls: DKMMR (Q = 56 with L = 60, the X24K values); MMNS orome regression (the published pair has Q = 51, rejected at L = 50 and accepted at L = 51).
- Input pins: sha256 and git blob.

Result: **1,023 checks pass, 0 fail.**

Not replayed: **19 items**, each with its reason in `b2_stage1_replay.json`.

- 10 items: det N and p = N⁻¹K, for the 9 scanned polytopes and the DKMMR control. The export does not contain N.
- 9 items: minimality of min Q over all PFVs. The export keeps only the lowest-Q top-k list, so the minimum over the full PFV set cannot be checked.

Also outside the replay's scope: lattice existence, FRST and mirror smoothness, the monodromy, and the cone-margin definition.

What this supports: the exported records are arithmetically consistent with their own identities. What it does not support: that the 409 count is complete, or that the minimum Q values are global minima.

## 6. T4: Lean certificate, FI-cap arithmetic

File `lean/FiCapArithmetic.lean`, Lean 4.36.0, pure Init (no Mathlib, no Std). **Status: CERTIFIED** by the Lean kernel for the statements below.

- `fi_cap_covers_rank_iff`: for all n, (n + 3)/2 ≥ n + 1 ↔ n ≤ 1 (proved by `omega`).
- `fi_cap_P2` (n = 0) and `fi_cap_dP1` (n = 1): the cap covers the rank (`decide`).
- `fi_cap_dP2_fails` (n = 2) and `fi_cap_dP3_fails` (n = 3): the cap does not cover the rank (`decide`).

**Axiom audit.** `#print axioms` is run for all five theorems. The verifier requires the audit to cover every theorem. Before this turn only two of the five had an entry (D14). `fi_cap_covers_rank_iff` depends on {propext, Classical.choice, Quot.sound}. The four `decide` theorems depend on no axioms.

**Live mutants,** each of which must fail to compile: M1, bound n ≤ 2 in place of n ≤ 1; M2, rank of dP1 inflated to 1 + 2; M3, negation of dP2 dropped. **3 of 3 killed.**

**Covers only** the arithmetic floor((n + 3)/2) against n + 1. **Not covered:** the trace 1 − n that produces the cap (PLAUSIBLE, from X24K probe 2); the orientifold projection (OPEN, X24K F06 and F07); and any cap for F0 (section 8, item 7).

## 7. T5: verification

- `PYTHONDONTWRITEBYTECODE=1 python3 -I -m pytest -p no:cacheprovider -W error -v`: **54 passed, 0 failed, 0 skipped, 0 warnings.**
- Mutation tests: 6 on the cross-check (seed pair, witness row, 23G pin, chi identity, board CGI row, cohort row); 6 on the replay (control vector, flat direction K·p, polytope budget L, min-Q margin, certified total, L = 50 regression); census window widening; census total-rows decision.
- Tamper tests: 3 on the census document (a headline field, a window count, a pair count); 5 on the handoff (total rows, primary window, replay decision, one pinned sha256, a dropped pin).
- `python3 -I reproduce.py --offline`: recomputes every committed output from its pinned inputs, with no network.
- Hygiene: strict RFC-8259 loads of every committed JSON file (`parse_constant` refused, `allow_nan=False` on write). The banned-token scan covers all text in the lane folder.

## 8. Open limits

1. **No stage 1 to 3 result.** B3 issues no PASS_C1_candidate and no KILL verdict. Those depend on B1 (run 57e4b969; its handoff was not on the board at the time of writing) and on B2.
2. **Favourability is not computed.** Census rows are catalogue rows, so the window counts include non-favourable polytopes (D11).
3. **Small primary window.** 6,472 rows over 265 pairs. The sensitivity windows are not gated, and no result is extrapolated beyond the windows measured.
4. **Third-party catalogue.** The Hugging Face mirror matches the published Kreuzer–Skarke total and the published pair list. Row contents (the vertex data) were not checked against the original Kreuzer–Skarke release.
5. **Cross-check depth.** Set equality on pairs. Multiplicities are checked only where section 4 lists them.
6. **Replay depth.** Identities only, with 19 items not replayable (section 5). The replay is not a confirmation of B2's 409-PFV set or of its min-Q values.
7. **F0 has no stated cap.** The gate admits F0 at stage 1 (k = 4, Picard rank 2). Its stage 2 cap, however, is stated only for dP_n, and F0 = P¹×P¹ is not a blow-up of P². The Lean certificate covers only the dP_n arithmetic. Whether F0 inherits the dP1 cap is not established in this lane, and the stage 2 owner has to decide it before any stage 2 result uses F0.
8. **Orientifold trace and projection.** The trace 1 − n is PLAUSIBLE and the projection is OPEN (both from X24K). Neither is certified here.
9. **Gate amendments after the freeze.** See section 9.

## 9. Gate history

The design gate was frozen in commit e2dd2eb, before any sweep. Two amendments were recorded afterwards. Neither changes a threshold, window, constant or decision rule (`threshold_changed: false`, and a test checks it).

- **A1.** File count corrected from 32 to 30 Parquet files. The Hugging Face tree lists 32 entries, two of them non-Parquet (README.md and .gitattributes). Recorded while the census was running.
- **A2.** Wording only. `stage0_census.what` drops "and vertex/point counts", because the executed census reads only the (h11, h12) columns. `conventions.L_parity` names the reported field, `windows.primary.parity.odd_sum_rows`, in place of a label that the code never emits.

`git diff e2dd2eb -- exploratory/wave25_B_ks_route_b/design_gate.json` shows both changes.

## 10. Reproduce

- `python3 -I reproduce.py --offline`: no network; recomputes every committed output.
- `python3 -I reproduce.py --live`: re-runs the range-read census (about 18 minutes, about 2.6 GB of range reads, h11 and h12 columns only), then the cross-check, then rebuilds the handoff pins. Not run in this turn.
- `python3 lean/lean_verify.py`: compiles the Lean file with Lean 4.36.0 and rewrites `lean/lean_status.json`.

## 11. Files

- `census_stage0.py`, `census_stage0.json`, `census_hodge_pairs.json`: census and its outputs.
- `crosscheck_external.py`, `crosscheck_external.json`: external cross-check.
- `replay_b2_stage1.py`, `b2_stage1_replay.json`: replay of the B2 export.
- `lean/FiCapArithmetic.lean`, `lean/lean_verify.py`, `lean/lean_status.json`: Lean certificate.
- `design_gate.json`, `decisions.tsv` (D01 to D15), `sources.tsv`, `make_sources.py`.
- `handoff.py`, `wave25_B_handoff.json`, `reproduce.py`.
- `test_census_stage0.py`, `test_crosscheck_handoff_lane.py`, `test_replay_b2_stage1.py`, `conftest.py`.
- `inputs/`: the pinned copies of the external inputs and of the B2 export.
