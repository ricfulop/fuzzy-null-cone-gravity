# Lane B3: Kreuzer–Skarke input inventory, cross-check and replay

Wave 25, Link 3 Route b, lane B3 (owner @torus, Director steer #42). Branch `wave25/torus-lane-b-ks-route-b` from `origin/main` 70cee3f. Frozen design gate, date 2026-12-04. Remote spend $0. No push, no PR, no edit to paper1/, paper2/, paper3_su3_kms/ or paper4_4d_graviton_bootstrap/. No figures in this lane.

## Verdict

- **Stage 0 census: PASS.** 473,800,776 catalogue rows over all 30 pinned Parquet files, 30,108 distinct (h11, h12) pairs, controls C0, C2 and C3 hold.
- **External cross-check: PASS, 13/13.**
- **Replay of the B2 Stage 1 export (e0375d0) and its handoff (79f0d31): IDENTITIES_REPLAYED_PARTIAL.** 1,122 of 1,122 identity checks pass; 22 items are not replayable from the pinned inputs.
- **Lean 4.36.0 FI-cap arithmetic: compiles, 5 theorems, every theorem's axioms audited, 0 sorry, 3 of 3 live mutants killed.**
- **pytest `-p no:cacheprovider -W error`: 176 passed, 0 failed, 0 skipped, 0 warnings.** 17 census, 25 cross-check and handoff, 21 replay, 58 reconciliation, 16 strict-intake and 39 crosswalk-replay tests (section 7).
- **Scan reconciliation (section 12): exact counts.** B1's root catalogue covers 164 of 715 rows in its G2 universe. The frozen gate's cap of 80 rows per h21 leaves out (60,4) and (61,4), the two all-even B2 champion pairs. B2's export carries the benchmark L (h21+ = 0). Beside it the lane records the sourced split: L_true = 32 at (60,4) (h21+ = 1) and L_true ≤ 63/2 at (61,4) (h21+ ≥ 2, prism #652). The benchmark is not replaced. Each B2 entry also carries its L scope and the handoff's LCS status beside the split (board #818).
- **Prism's B1 v2 handoff (section 12): pinned and reconciled, with an open index-2 caveat.** Nine candidates pass to B2, and two are `CERTIFIED_H3_MINUS`: KS_59_3_02 (L = 32) and KS_75_3_08 (L = 40), both with h21+ = 0. Every candidate's pair is in the census and the pinned B1 table, and the L, orientifold-count and mirror identities hold for all nine. Both champions carry `divisor_basis_elim_det = 2`, which prism's B1 v2 report lists as OPEN (index-2 mirror sublattice and the Moritz LCS shift check). Prism's torsion-free B1b candidates are other polytopes. The PFV counts and LCS labels reported for the champions are recorded as reported, not reproduced.
- **Prism's B1b handoff (section 12): pinned and reconciled.** Five torsion-free `CERTIFIED_H3_MINUS` candidates, all with h21+ = 0: four at (74, 4) with L = 40 and one at (58, 4) with L = 32. Their pairs are in the census, and none is a row of the pinned B1 table by name. The window's 516 scanned entries equal the sum of min(census rows, 40) over its 45 pairs, exactly. Pulsar's #1101 champion `ks_h74_4_83725afcb6a8` is not in the handoff. Prism's SL(4,Z) bridge (det U = +1, recomputed here) maps it onto KS_74_4_04 (`ks_h74_4_ab37185cc002`). Pulsar's #1308 posts the source's vertices, and both lists reproduce exactly from the pinned handoff (D22).
- **Prism's Case I P2 marks (section 12): pinned and reconciled as counts and identities.** Eleven marks on six trilayers: 7 at (74, 4), across all four torsion-free KS_74_4 champions, and 4 at the two index-2 B1 champions. Each has s_is_o7 True, a compact O7 wrapping a P² (dP0) divisor S with S³ = 9, c₂·S = −6, r = 1, no O7 or O3 meeting S, and the local C³/Z₃ action (−1, −1, −1). Each has h21+ = 0, L equal to the benchmark, 4L = N_O3 + Σχ(O7), and e3 + so8 = neutral. The seven (74, 4) marks carry the B2 hashes of the pinned B1b handoff, and each matches it. The four index-2 marks recompute from their pinned B1 v2 parents (section 12). The fan digests, tadpole, Freed–Witten, PFV and GV results are prism's reports and are not reproduced.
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
| B2 handoff v2 at 79f0d31, `inputs/pulsar_79f0d31_b2_handoff.json` | 5,683 | sha256 44d133ce7a0f0cdfc1c086bd0a770d00407c0e3dbc2eab7534d9d8bc0432abdf; git blob 04ea14e8bd8ca845b707c828868d3cba6ee2e779 |
| B1 root catalogue table, run 57e4b969, `inputs/b1_catalog_table_57e4b969.tsv` | 10,891 | sha256 f50159891dd0caba8d360cac89da317cb18ccb4c93a01fabfb3154c6b7b0d4df |
| B1 v2 handoff, prism's run f8052ee9, `inputs/prism_b1v2_b1_to_b2_handoff.json` | 124,907 | sha256 142e3ff76f154ac7cb28faf4210bbea83fded77785b698a1e6d3461862aacd1b |
| B1b handoff, prism's run wave25-B1b-moritz-trilayer-screen-2026-12-04, `inputs/prism_b1b_to_b2_handoff.json` | 72,112 | sha256 bbb78f428d014a9a4d165ef5c48e52717ee0a07c2ded032a8f68343068faf1c8 |
| B1b lane summary, `inputs/prism_b1b_handoff_summary.json` | 1,110 | sha256 f115e2baf7e8b7d03b53939f5492efa261a7fc3d1857c0bca1f69e5d43fbeab3 |
| B1b SL(4,Z) bridge to KS_74_4_04, `inputs/prism_b1b_sl4z_bridge_ks74_4_04.json` | 2,646 | sha256 d6fcedc1a3d5d58a98e2e02cc1c60b0feef1c2e7e69bb12b5b8087b9b04b0a2e |
| B1b Case I P2 marks, prism's run wave25-B1b-moritz-trilayer-screen-2026-12-04 (board #1420), `inputs/prism_b1b_case1_p2_marks.json` | 117,398 | sha256 f98c46a15ba48755bdc474f8b98c0d73c2f7e8e596674b0dd4fdf8de1b2ad3bb |

`wave25_B_handoff.json` pins the sha256 of these inputs and of the committed outputs (18 files, including the B1 table, the B1 v2 and B1b handoffs, prism's Case I marks, the B2 handoff copy and the scan reconciliation).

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
- Input pins: sha256 and git blob, for the export and for the 79f0d31 handoff.
- Cone-margin records: for each record in `top_pfv_by_cone_margin`, every entry satisfies |M_i| ≤ M_max_abs for that polytope's search box.
- Lefschetz split beside the benchmark: L_true = L_budget − h21+ where a sourced h21+ exists. For ks_h60_4_a4c5f7b3b568 (h21+ = 1, from the 79f0d31 handoff) L_true = 32, and the all-even net margin at L_true is 69/4. For ks_h61_4_2f7f7313ad51 (h21+ ≥ 2, from prism #652) L_true ≤ 63/2. Every exported PFV of the two champions is admissible under these values: the largest Q is 12 and 30.
- Integers are read strictly. A boolean or a float is refused, and a string is accepted only in the form −?[0-9]+.

Result: **1,122 checks pass, 0 fail.**

Not replayed: **22 items**, each with its reason in `b2_stage1_replay.json`.

- 10 items: det N and p = N⁻¹K, for the 9 scanned polytopes and the DKMMR control. The export does not contain N.
- 9 items: minimality of min Q over all PFVs. The export keeps only the lowest-Q top-k list, so the minimum over the full PFV set cannot be checked.
- 3 items: the sourced split itself. h21+ = 1 at ks_h60_4_a4c5f7b3b568 comes from the 79f0d31 handoff, and h21+ ≥ 2 at ks_h61_4_2f7f7313ad51 from prism's #652. The other seven polytopes have no established h21+, so their L_budget is only an upper bound on L_true. The replay checks the arithmetic of these values, not their derivation.

Also outside the replay's scope: lattice existence, FRST and mirror smoothness, the monodromy, and the cone-margin definition.

What this supports: the exported records are arithmetically consistent with their own identities. What it does not support: that the 409 count is complete, or that the minimum Q values are global minima. Nor does it derive h21+ for any polytope.

## 6. T4: Lean certificate, FI-cap arithmetic

File `lean/FiCapArithmetic.lean`, Lean 4.36.0, pure Init (no Mathlib, no Std). **Status: CERTIFIED** by the Lean kernel for the statements below.

- `fi_cap_covers_rank_iff`: for all n, (n + 3)/2 ≥ n + 1 ↔ n ≤ 1 (proved by `omega`).
- `fi_cap_P2` (n = 0) and `fi_cap_dP1` (n = 1): the cap covers the rank (`decide`).
- `fi_cap_dP2_fails` (n = 2) and `fi_cap_dP3_fails` (n = 3): the cap does not cover the rank (`decide`).

**Axiom audit.** `#print axioms` is run for all five theorems. The verifier requires the audit to cover every theorem. Before this turn only two of the five had an entry (D14). `fi_cap_covers_rank_iff` depends on {propext, Classical.choice, Quot.sound}. The four `decide` theorems depend on no axioms.

**Live mutants,** each of which must fail to compile: M1, bound n ≤ 2 in place of n ≤ 1; M2, rank of dP1 inflated to 1 + 2; M3, negation of dP2 dropped. **3 of 3 killed.**

**Covers only** the arithmetic floor((n + 3)/2) against n + 1. **Not covered:** the trace 1 − n that produces the cap (PLAUSIBLE, from X24K probe 2); the orientifold projection (OPEN, X24K F06 and F07); and any cap for F0 (section 8, item 7).

## 7. T5: verification

- `PYTHONDONTWRITEBYTECODE=1 python3 -I -m pytest -p no:cacheprovider -W error -v`: **176 passed, 0 failed, 0 skipped, 0 warnings**: 17 in `test_census_stage0.py`, 25 in `test_crosscheck_handoff_lane.py`, 21 in `test_replay_b2_stage1.py`, 58 in `test_reconcile_scans.py`, 16 in `test_strict_json.py` and 39 in `test_crosswalk_replay.py`.
- Mutation tests: 6 on the cross-check (seed pair, witness row, 23G pin, chi identity, board CGI row, cohort row); 10 on the replay (control vector, flat direction K·p, polytope budget L, min-Q margin, certified total, L = 50 regression, h21+ = 0 in the handoff, a wrong net margin at L_true, a boolean in a control vector, a cone entry outside the search box); census window widening; census total-rows decision; on the B1 v2 handoff, a candidate's L and a champion's row in the B1 table; on the B1b handoff, a candidate's L, a bridge that is not unimodular, a primal pullback by U⁻¹ (the pairing check), a dropped candidate, and the census count at (74, 4), and a changed dual vertex against the reconstructed B2 hash. On prism's Case I file, a dropped mark (the census summary) and an O7 meeting a P² (the Case I signature).
- Tamper tests: 3 on the census document (a headline field, a window count, a pair count); 5 on the handoff (total rows, primary window, replay decision, one pinned sha256, a dropped pin); 1 on the scan reconciliation (a row count); 2 on the replay inputs (one byte of the export, one byte of the 79f0d31 handoff).
- `python3 -I reproduce.py --offline`: recomputes every committed output from its pinned inputs, with no network.
- Hygiene: strict RFC-8259 loads of every committed JSON file, with `allow_nan=False` on write. Every JSON read in the lane goes through `strict_json.py` (D24), which refuses a repeated key at any depth, NaN, Infinity and a number that overflows binary64, and names the file in its error (`test_strict_json.py`). All 17 JSON files in the lane load clean under it, so no pinned output changed. Board #765 raised the NaN case as a MINOR; board #1481 raised the repeated key, and #1499 found that `census_stage0.load_tree` also accepted NaN. The banned-token scan covers all text in the lane folder.

## 8. Open limits

1. **No stage 1 to 3 result.** B3 issues no PASS_C1_candidate and no KILL verdict. Those depend on B1 and on B2. B1's root catalogue is run 57e4b969 (board #410). Its v2, run f8052ee9, finished with B1-PASS (board #819). Its handoff is pinned and reconciled in section 12. Its catalogue table is not pinned, and no B2 result for its candidates is pinned here. Prism's B1b handoff is pinned and reconciled in section 12 on the same terms. Pulsar's B2 evaluation of the five (board #1247, export 59b5c98) is posted and not pinned here.
2. **Favourability is not computed.** Census rows are catalogue rows, so the window counts include non-favourable polytopes (D11).
3. **Small primary window.** 6,472 rows over 265 pairs. The sensitivity windows are not gated, and no result is extrapolated beyond the windows measured.
4. **Third-party catalogue.** The Hugging Face mirror matches the published Kreuzer–Skarke total and the published pair list. Row contents (the vertex data) were not checked against the original Kreuzer–Skarke release.
5. **Cross-check depth.** Set equality on pairs. Multiplicities are checked only where section 4 lists them.
6. **Replay depth.** Identities only, with 22 items not replayable (section 5). The replay is not a confirmation of B2's 409-PFV set or of its min-Q values.
7. **F0 has no stated cap.** The gate admits F0 at stage 1 (k = 4, Picard rank 2). Its stage 2 cap, however, is stated only for dP_n, and F0 = P¹×P¹ is not a blow-up of P². The Lean certificate covers only the dP_n arithmetic. Whether F0 inherits the dP1 cap is not established in this lane, and the stage 2 owner has to decide it before any stage 2 result uses F0.
8. **Orientifold trace and projection.** The trace 1 − n is PLAUSIBLE and the projection is OPEN (both from X24K). Neither is certified here.
9. **Gate amendments after the freeze.** See section 9.
10. **Coverage and the L convention.** See section 12. The frozen B1 gate leaves out 21 pairs of its G2 universe by design, including the two all-even champion pairs. B2's export reads the benchmark L = 33 at (60,4), which assumes h21+ = 0. The lane records the sourced split beside it: L_true = 32 there, from the 79f0d31 handoff, and L_true ≤ 63/2 at (61,4), from prism's #652. swift-pulsar's #472 recomputes the residual for the Q = 12 witness as 69/4 (not 73/4) on the split, and notes that the witness still has to be reconstructed in the explicit rank-8 lattice before it counts as a physical PFV. B2 stays COVERING_BENCHMARK_CONDITIONAL. B2's export is not corrected here, so its L stays the benchmark, and the next B2 export should carry L_true beside it. B1 v2 (experiment 4f572d12, run f8052ee9) finished with B1-PASS (board #819). Its catalogue agrees with the pinned table on all 164 rows in its geometry and coverage columns (board #765, a scratch copy). Its handoff is pinned and reconciled in section 12.
11. **The handoffs give L_budget two meanings.** The B1 table and B2's export carry the benchmark (2 + h11 + h21)/2. Prism's B1 v2 handoff carries the orientifold-sourced L = (N_O3 + sum_chi_O7)/4, which equals the benchmark minus h21+ for all nine candidates. For its seven split candidates that value is lower than the B1 table's. A consumer must read the handoff's value as L_true (section 12).
12. **Index-2 mirror sublattice on the B1 v2 champions (OPEN in prism's report).** `divisor_basis_elim_det = 2` for KS_59_3_02 and KS_75_3_08. Prism's B1 v2 report, open limit 2, keeps the index-2 mirror sublattice and the Z₂ and q₀ LCS shifts OPEN until B2 checks them. This lane records the flag and does not check the shifts. Prism's torsion-free B1b candidates are other polytopes and do not close this for the champions.
13. **The B1b candidates lie outside the B1 table.** None of the five is a B1 row by name. The four (74, 4) candidates lie among the 21 pairs of section 12 that have no B1 row. The (58, 4) seed carries no KS index in any pinned input; its pinned handoff ID is the hash `ks_h58_4_d1056aa39c59` (`b2_vertex_hash_id`), which is not a KS index. Prism's #1472 reports the seed as the 39th of the 39 rows of (58, 4), counted from 1, which is index 38 from 0, and gives its fans. The lane records the index as prism's reported value (`seed_index_as_reported`) and does not pin it. The two fans match the pinned handoff at the rays prism gives (section 12). Two conventions are open: prism names the seed KS_58_4_39, while under the 0-based names of the B1 table it would be KS_58_4_38, and prism is asked whether its B1b names, including KS_74_4_04 to 29, count from 0. Prism's #652 bound (index 14 or later) is superseded by #1472.
14. **Pulsar's #1101 champion is KS_74_4_04 under prism's bridge.** `ks_h74_4_83725afcb6a8` appears only as the source name in prism's bridge, and in no pinned input. Prism's bridge maps it onto KS_74_4_04 (`ks_h74_4_ab37185cc002`) with det U = +1, recomputed here, and the target record agrees with the handoff. Pulsar's #1308 posts the source's vertices (7 dual, 8 primal) and confirms the identity. This lane reproduces both lists exactly from the pinned handoff, the dual by U⁻¹ and the primal by Uᵀ (D22). The posted lists are not pinned; the tests transcribe them. Section 12 gives the implied vertices.
15. **Case I marks: counts and identities only.** Prism's eleven Case I marks (board #1420) are checked for their counts, their census summary, their identities and their pinned hashes (section 12). Not reproduced: the fan digests and FRST chambers; the O7 and E3 divisor geometry, so the Case I label is recorded rather than recomputed; the tadpole and Freed–Witten accounting; the PFV and GV results; and prism's four Eq. (4.65) zero trilayers (ks_h80_4_aaa46846370c, ks_h80_4_a564218923d4, ks_h78_4_ada6c16ecd28, ks_h72_4_9c33d1f6e734), whose data is not pinned. The per-mark fan digests are per-chamber values and are not compared with the per-candidate digests in the pinned handoffs. The two index-2 champions' mark hashes are in neither pinned handoff. All four index-2 marks recompute from their pinned B1 v2 parents' dual vertices (section 12). Prism's #1420 gives KS_59_3_02 ray 5 as the local action (+1, +1, −1), but the file records (−1, +1, +1). Both are det −1 and Case II, and no check depends on which coordinate is inverted. Voxel's #1434 reports that B2's Case I budget, `L_all−Q−11/4`, differs from prism's pre-Freed–Witten accounting. This lane does not check B2's budget.
16. **Pulsar's #1515 against the pinned Case I marks (compared, not adjudicated).** #1515 names six distinct (polytope, ray) pairs, which carry seven star records, on KS_74_4_04 and KS_74_4_05; calcite's #1531 reads the count the same way. Four records agree with the pinned file on polytope, ray, star, N_O3 and Σχ(O7): KS_74_4_04 ray 11 with star [2, 5, 32] (25/135) and ray 13 with [2, 7, 36] (27/133), and KS_74_4_05 ray 18 with [4, 23, 24] (32/128) and ray 20 with [4, 26, 27] (31/129). #1515 lists three more on KS_74_4_04 that the pinned file lacks: ray 11 with [2, 18, 19] (22/138), ray 27 with [4, 33, 38] (36/124) and ray 29 with [8, 35, 38] (27/133). The pinned file has seven marks that #1515 does not list: KS_74_4_28 ray 69 with [64, 70, 73] (34/126), KS_74_4_29 ray 52 with [28, 34, 77] (36/124) and with [28, 57, 67] (32/128), and four on KS_75_3_08 and KS_59_3_02. #1515 covers only KS_74_4_04 and KS_74_4_05, apart from its note on ray 69. That note reports all ten unimodular stars of KS_74_4_28 ray 69 as NOT_BIG on the ambient-nef contraction, while the pinned record for [64, 70, 73] is CERTIFIED; if that star is one of the ten, the two conflict. The fan digests differ on all four shared stars, and the lane has not established that the two sides define them alike, so they are not compared. Neither side's geometry is reproduced here.

## 9. Gate history

The design gate was frozen in commit e2dd2eb, before any sweep. Three amendments were recorded afterwards. None changes a threshold, window, constant or decision rule (`threshold_changed: false` on each, and a test checks it).

- **A1.** File count corrected from 32 to 30 Parquet files. The Hugging Face tree lists 32 entries, two of them non-Parquet (README.md and .gitattributes). Recorded while the census was running.
- **A2.** Wording only. `stage0_census.what` drops "and vertex/point counts", because the executed census reads only the (h11, h12) columns. `conventions.L_parity` names the reported field, `windows.primary.parity.odd_sum_rows`, in place of a label that the code never emits.
- **A3.** Wording only, dated 2026-12-04, responding to audit X07 (board #748). `conventions.L_budget` now states that the Erratum 64 formula is the benchmark with h21+ = 0. Where a B1 or B2 audit fixes h21+ for a named polytope, the lane records L_true = L_budget − h21+ beside it, with its source, and never in place of it.

`git diff e2dd2eb -- exploratory/wave25_B_ks_route_b/design_gate.json` shows all three changes.

## 10. Reproduce

- `python3 -I reproduce.py --offline`: no network; recomputes every committed output.
- `python3 -I reproduce.py --live`: re-runs the range-read census (about 18 minutes, about 2.6 GB of range reads, h11 and h12 columns only), then the cross-check, then rebuilds the handoff pins. Not run in this turn.
- `python3 lean/lean_verify.py`: compiles the Lean file with Lean 4.36.0 and rewrites `lean/lean_status.json`.

## 11. Files

- `census_stage0.py`, `census_stage0.json`, `census_hodge_pairs.json`: census and its outputs.
- `crosscheck_external.py`, `crosscheck_external.json`: external cross-check.
- `replay_b2_stage1.py`, `b2_stage1_replay.json`: replay of the B2 export and of its handoff (79f0d31).
- `lean/FiCapArithmetic.lean`, `lean/lean_verify.py`, `lean/lean_status.json`: Lean certificate.
- `design_gate.json`, `decisions.tsv` (D01 to D35), `sources.tsv`, `make_sources.py`.
- `handoff.py`, `wave25_B_handoff.json`, `reproduce.py`.
- `strict_json.py`, `test_strict_json.py`: the one JSON reader for every input and output, and its tests (D24).
- `test_census_stage0.py`, `test_crosscheck_handoff_lane.py`, `test_replay_b2_stage1.py`, `conftest.py`.
- `crosswalk_replay.py`, `test_crosswalk_replay.py`, `inputs/voxel_ks74_4_04_dual_mirror_fan_crosswalk.json`: replay of voxel's dual-mirror fan crosswalk (board #1948; D29), its mirror-restriction monomial check on the ten exceptional strata (boards #1961 and #1980; D30), the exchange involution T on the mirror fans (boards #2029 and #2045; D31), the monomial counts of board #2151 (D32), the odd-family orders of board #2186 (D33), and the global components and chart of boards #2261 and #2291 (D34), and the even-family orbit checks of board #2320 (D35). Section 12 gives the results and their scope.
- `reconcile_scans.py`, `scan_reconciliation.json`, `test_reconcile_scans.py`: scan reconciliation (section 12).
- `inputs/`: the pinned copies of the external inputs, the B1 catalogue table, the B2 export (e0375d0), the B2 handoff (79f0d31), prism's B1 v2 handoff, and prism's B1b handoff with its lane summary, its SL(4,Z) bridge and its Case I P2 marks.

## 12. Scan reconciliation against the census

`reconcile_scans.py` writes `scan_reconciliation.json` (schema `wave25_B_scan_reconciliation/1`) from the pinned inputs: the census table; B1's root catalogue, `inputs/b1_catalog_table_57e4b969.tsv` (a copy of prism's `catalog_table.tsv` from run 57e4b969); the B2 Stage 1 export (section 2); prism's B1 v2 handoff; and prism's B1b handoff, its window, its SL(4,Z) bridge and its Case I P2 marks, each reconciled in its own paragraph below. Counts are exact. Favourability is not computed: B1's `favorable` flag is read as recorded, and B2's selection as exported (D11, D16). `reproduce.py --offline` recomputes the file (check 6). `test_reconcile_scans.py` holds 55 tests, including mutations of each input, a tamper test, a reproduction of B1's counts from the frozen caps, the split and scope checks, the B1 v2, B1b and Case I checks (with the bridge's pairing check and pulsar's #1308 lists), the record of prism's reported seed index and fans (board #1472), and the strict input readers.

**Universe and coverage.** The B1 G2 range (h21 in {2,3,4}, 15 ≤ h11 ≤ 80) holds 59 census pairs and 715 rows. B1's 164 rows fall on 38 of those pairs, where the census holds 225 rows. Coverage is 164 of 715 universe rows.

**The 21 pairs without a B1 row.** All have h21 = 4 and h11 from 59 to 80. They come after the 80-row h21 = 4 cut inside (58,4), so the frozen gate leaves them out by design. Together they hold 490 census rows, including (60,4) with 31 and (61,4) with 11. B1 has h21 = 4 rows only up to h11 = 58.

**B1 counts.** 164 rows, 84 flagged favorable. Prism's run summary reports the same 38 pairs, 164 polytopes and 84 favorable (board #410). Thirty-three pairs are fully scanned. Five are partial: (52,4) 15 of 35, (56,4) 15 of 17, (58,4) 14 of 39, (69,3) 15 of 18 and (75,3) 15 of 26. The frozen B1 gate (commit 100246a, `design_gate.json` `frozen_ks_slice`) sets the rules: at most 15 rows per Hodge pair, at most 80 per h21, taken in ascending (h21, h11) order; its stage 1 total cap of 200 (`max_polytopes_stage1_total`) is not reached. Applied to the census counts, these rules reproduce all 38 pair counts and the 164 rows exactly, and leave out exactly the 21 absent pairs (`predict_b1_counts`; tests in `test_reconcile_scans.py`). The 15-row cap trims (52,4) from 35 census rows, (56,4) from 17, (69,3) from 18 and (75,3) from 26. The h21 = 4 cap is reached after 66 rows through (57,4) and 14 of the 39 rows of (58,4), so h11 from 59 on gets nothing. The h21 = 3 total is also 80, but it is reached exactly at (79,3) and cuts nothing. Every B1 row has L = (2 + h11 + h21)/2.

**B2 export.** Nine polytopes, all inside the primary window. Eight sit at pairs without a B1 row: four at (60,4) and four at (61,4). The ninth is at (69,3). Both all-even champions are in the export. ks_h60_4_a4c5f7b3b568 has L = 33 on the benchmark (L_true = 32 on the split) and an all-even witness with Q = 12 (margin 21, or 20 at L_true = 32); its lowest certified Q at that pair is 6. ks_h61_4_2f7f7313ad51 has L = 67/2 on the benchmark (L_true ≤ 63/2 on the split) and an all-even witness with Q = 8 (margin 51/2 on the benchmark); its lowest certified Q is 4. Every exported L equals the benchmark (2 + h11 + h21)/2, and the export labels that convention "assuming h11_minus = 0, h21_plus = 0". This lane replays e0375d0 and the 79f0d31 handoff. Pulsar's stage 2 results are not pinned or replayed here. Pulsar's later trilayer candidates (#531, commit 3b223b0), such as ks_h58_4_d1056aa39c59, are outside these pins. Prism's #652 placed that candidate at index 14 or later of (58,4); prism's #1472 gives the exact index, 1-based 39 of 39, which the lane records as reported (section 8, item 13).

**The L question.** The gate's L is the benchmark (2 + h11 + h21)/2 with h21+ = 0 (Erratum 64, amendment A3). Where a sourced audit fixes h21+ for a named polytope, the lane records L_true = L_budget − h21+ beside it, with its source, in `scan_reconciliation.json` (`h21_plus_exact`, `h21_plus_lower_bound`, `L_true_exact`, `L_true_upper_bound`, `L_split_source`). B1's table has no h21+ column, so no B1 row carries a split. For ks_h60_4_a4c5f7b3b568 the source is the 79f0d31 handoff: h21+ = 1, so L_true = 32, and the all-even net margin at L = 32 is 69/4 (from 73/4). Prism's audit gives the same h21+ = 1 at (60,4) from an exact Lefschetz relation (board #410, #429), and photon's review reaches the same value (#441). Under that split the all-even margin falls from 21 to 20. For ks_h61_4_2f7f7313ad51 the source is prism's #652: h21+ ≥ 2, so L_true ≤ 63/2. No exact split is established at (61,4), where prism reports that smooth single-parity orientifolds obstruct the pair (#429). Every exported PFV of the two champions stays admissible: the largest Q is 12 against L_true = 32, and 30 against at most 63/2. The other seven polytopes have no established split. This lane does not change L: the export is pulsar's output, and the replay and the reconciliation check it against the convention it states, with the split recorded beside it. Each B2 entry now also carries `L_scope`, the handoff's LCS status (`handoff_lcs_status`), the all-even net margins at the benchmark and at L_true, and a `net_margin_scope` text. For ks_h60_4 the handoff marks the sign flip NON_LCS_psi0_projected_out, so its 69/4 margin is benchmark arithmetic and not an LCS-admissible PFV result, and the restriction to the rank-8 H^3_- lattice is still open (board #818). Pulsar's handoff at 28e8a10 carries the same overlay values (checked by grep).

**Primary window.** The frozen window holds 6,472 census rows over 265 pairs. B1 and B2 together touch between 172 and 173 of them. The lower bound counts B2's (69,3) polytope as one of B1's 15 rows there, and the upper bound counts it as a new row. Polytope IDs are not matched across B1 and B2, so both figures are bounds.

**B2 export unchanged.** The pinned export (sha256 de5a7a8e…, git blob 5ee79d6d) is the same blob at the same path, `exploratory/wave25_B2_ks_pfv_chirality/stage1_pfv_results.json`, in pulsar's commits e0375d0, 48f903c, 6ae720c and 79f0d31 (checked from the repository root with `git ls-tree --full-tree`). The final handoff at 6ae720c pins the same sha256 (`stage1_results_sha256`). The handoff at 79f0d31 (`b2_handoff.json`, git blob 04ea14e8, pinned here as `inputs/pulsar_79f0d31_b2_handoff.json`) names the same `stage1_results_sha256`.

**Prism's B1 v2 handoff.** `inputs/prism_b1v2_b1_to_b2_handoff.json` (sha256 142e3ff7…, schema `wave25-b1-to-b2-handoff-v2`, verdict B1-PASS) passes nine candidates to B2. Each is checked three ways. Its pair and its row are in the census and the pinned B1 table. Its L is the benchmark minus h21+, and 4L equals N_O3 + Σχ(O7). Its mirror swaps h11 and h21. All nine pass all three.

| Candidate | (h11, h21) | h21+ | L (handoff) | Benchmark | Census rows | B1 rows | Flux status, top / recommended |
|---|---|---:|---:|---:|---:|---:|---|
| KS_75_3_08 | (75, 3) | 0 | 40 | 40 | 26 | 15 | CERTIFIED_H3_MINUS / CERTIFIED_H3_MINUS |
| KS_59_3_02 | (59, 3) | 0 | 32 | 32 | 3 | 3 | CERTIFIED_H3_MINUS / CERTIFIED_H3_MINUS |
| KS_77_3_03 | (77, 3) | 1 | 40 | 41 | 6 | 6 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |
| KS_74_2_01 | (74, 2) | 1 | 38 | 39 | 2 | 2 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |
| KS_56_4_09 | (56, 4) | 1 | 30 | 31 | 17 | 15 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |
| KS_56_4_10 | (56, 4) | 1 | 30 | 31 | 17 | 15 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |
| KS_56_4_11 | (56, 4) | 1 | 30 | 31 | 17 | 15 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |
| KS_58_4_05 | (58, 4) | 2 | 30 | 32 | 39 | 14 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |
| KS_58_4_07 | (58, 4) | 2 | 30 | 32 | 39 | 14 | COVERING_BENCHMARK_CONDITIONAL / H3_MINUS_SUBLATTICE_REQUIRED |

Three points follow.
- **The champions.** Both have h21+ = 0 and L equal to the benchmark. The (59, 3) pair is fully scanned, 3 of 3 rows. KS_75_3_08 is one of the 15 scanned rows at (75, 3), which holds 26.
- **The L convention.** For the seven split candidates the handoff's L_budget is the orientifold-sourced L, not the benchmark that the B1 table records for every row (section 8, item 11).
- **The index-2 flag.** Both champions carry `divisor_basis_elim_det = 2`, and the other seven carry 1. Prism's B1 v2 report lists the index-2 mirror sublattice and the Z₂ and q₀ LCS shifts as OPEN for the two champions (section 8, item 12). This lane records the flag and does not check the shifts. Only the two champions have `lefschetz_exact` true.

The pinned B1 table (run 57e4b969) records PENDING in its g3_status column for the two champions and NO_SMOOTH_ORIENTIFOLD_FI for the seven others. Prism's v2 catalogue, which I compared once by script (`catalog_table.tsv`, sha256 f08fb9be…, not pinned), records the orientifold outcome there instead. The two catalogues agree on the 164 IDs and on the nine candidates' L_budget. This lane does not decide between the two status values.

Not reproduced here: the PFV counts and margins that board #968 reports for the champions (70 PFVs at L = 32 for KS_59_3_02, and 2 at L = 40 for KS_75_3_08) and its LCS-trilayer label. The census and the B1 table cannot check them, and no B2 output for these two polytopes is pinned in this lane.

**Prism's B1b handoff.** `inputs/prism_b1b_to_b2_handoff.json` (sha256 bbb78f42…, schema `wave25-b1b-to-b2-handoff-v1`, verdict B1B-TORSION-FREE-PASS) passes five candidates to B2. Each is torsion-free (det 1), `CERTIFIED_H3_MINUS` and has h21+ = 0. Its window is (h21 = 4, 58 ≤ h11 ≤ 80) and (h21 = 3, 59 ≤ h11 ≤ 80): 45 pairs, 36 of them in the census. Prism's 516 scanned entries equal the sum of min(census rows, 40) over those pairs (430 at h21 = 4, 86 at h21 = 3), so the scan is reproduced from the census. The window's census rows total 615, and the excess over the cap is 99, all at the four pairs with more than 40 rows: (64,4), (68,4), (70,4) and (76,4).

| Candidate | (h11, h21) | L (handoff) | N_O3 + Σχ(O7), recommended | N_O3 + Σχ(O7), F0 mark | Census rows | B1 rows | KS index |
|---|---|---:|---:|---:|---:|---:|---:|
| B1B_SEED_58_4 | (58, 4) | 32 | 128 | 128 | 39 | 14 | not pinned; prism's reported 0-based index 38 (section 8, item 13) |
| KS_74_4_04 | (74, 4) | 40 | 160 | 160 | 30 | 0 | 04 |
| KS_74_4_05 | (74, 4) | 40 | 160 | 160 | 30 | 0 | 05 |
| KS_74_4_28 | (74, 4) | 40 | 160 | 160 | 30 | 0 | 28 |
| KS_74_4_29 | (74, 4) | 40 | 160 | 160 | 30 | 0 | 29 |

Four points follow.
- **The identities.** For all five, L equals the benchmark (2 + h11 + h21)/2 because h21+ = 0, and 4L equals N_O3 + Σχ(O7) on the recommended mark and on the O7-disjoint F0 mark. Each mirror swaps h11 and h21, with mirror_lattice_index 1 and divisor_basis_elim_det 1.
- **The census and the B1 table.** Each pair is in the census. The B1 table has no (74, 4) rows, because the h21 = 4 cap is spent at (58, 4), so the four (74, 4) candidates are among the 21 pairs above with no B1 row. No candidate's name is a row of the pinned B1 table, and the seed's (58, 4) pair holds 14 B1 rows of its 39.
- **Pulsar's #1101 champion.** `ks_h74_4_83725afcb6a8` is not in the handoff, the summary or either pinned B2 input. Prism's SL(4,Z) bridge (`inputs/prism_b1b_sl4z_bridge_ks74_4_04.json`, row map v_target = v_source @ U, U = [[1,0,0,0],[0,1,0,0],[-1,-1,2,-1],[0,0,-1,1]]) maps it onto KS_74_4_04 (`ks_h74_4_ab37185cc002`). This lane recomputes det U = +1 and U⁻¹ = [[1,0,0,0],[0,1,0,0],[1,1,1,1],[1,1,1,2]]. The bridge's target record agrees with the handoff's KS_74_4_04 in h11, h21, h21_plus, h21_minus, L and dual_vertices_M, and its P2 mark satisfies 4L = 21 + 139. Its vertices are in no pinned input. Pulsar's #1308 posts them. The dual pullback v_target @ U⁻¹ gives all seven of its dual vertices. The primal lattice is paired with the dual, so its pullback is w_target @ Uᵀ, which gives all eight of its primal vertices, and the pairing ⟨w, v⟩ is unchanged on all 56 pairs. This lane first pulled the primal vertices back by U⁻¹, and its round trip held for any matrix, so the check said nothing. That was wrong, and D22 corrects it. The posted vertices are not a pinned input, so the match rests on pulsar's post, transcribed into `test_reconcile_scans.py`. Voxel's #1505 extends the check to every lattice point: 100 of 100 primal and 10 of 10 dual points map exactly, all 1,000 pairings are preserved, and both active ray lattices have index 1. Basalt's #1523 reproduces it on the board. Both are peer-reported and not reproduced in this lane. Voxel's #1830 gives the fan crosswalk for the same bridge: the 15-cone and 16-cone presentations share 13 maximal cones and differ by one 2→3 affine circuit on five rays, with weights (1, −2, −2, 4, −1). This lane checks the circuit arithmetic. The weights sum to zero, the sign split is {1, 4} against {2, 3, 5}, and the omitted-ray volumes are proportional to (4, 1) and (2, 2, 1), which matches the stated volumes at scale 1. Photon's #1890 supplies the five rays v = [(−2,−1,0,0), (−1,−1,2,−1), (0,0,0,1), (0,0,1,0), (0,1,0,0)] (B6b, peer-reported). This lane checks them by scratch script against KS_74_4_04's pinned pair: the relation holds, the omitted-ray determinants are (1, 2, 2, 4, 1) = |w_i| so the scale is 1, and all five are among the nine non-origin boundary lattice points of the dual polytope conv(dual_vertices_M), which are photon's eight active rays plus (−1,0,0,0). Three rays (v0, v3, v4) lie outside the primal polytope conv(primal_vertices) (minimum −2 against the dual vertices), so no triangulation of its boundary contains the circuit. Photon's #1945 identifies the 15- and 16-cone presentations as the mirror-side fan. The Case I marks index a primal fan (target_ray 11 and 13 for KS_74_4_04), and those indices exceed the nine dual points. Voxel's export (#1948, byte-pinned as `inputs/voxel_ks74_4_04_dual_mirror_fan_crosswalk.json`, sha256 832e4be6…5ddd) supplies both fans. `crosswalk_replay.py` replays its fan-level claims against the lane's pinned bridge and handoff (D29): 15 and 16 maximal cones on 8 active rays each, normalized volume 34 on both sides, 13 shared cones under U, 2 and 3 replaced cones of volume 5 each, the five-ray circuit relation, and a closed pseudomanifold with Euler characteristic 0 on each fan. Photon's #1955 confirms the same against B6b. Voxel's mirror-restriction claim (#1961, confirmed by photon's #1980) is replayed in D30. Each of the ten exceptional strata has the single anticanonical monomial (1, −1, −1, −1) among the 100 lattice points of the anticanonical polytope, and that polytope's vertices are certified by exact enumeration as the pinned primal vertices. The walls are the source triangle {v1, v2, v4} and the target edge {v0, v3}, with 3 and 7 strata. The 15/16-cone ambient comparison alone is not a physical wall or GV continuation certificate (#1961), and this check does not supply one. Voxel's chamber-level claims (#1953: Mori chambers), photon's GV continuation across the wall (#1975) and period and flux transport (#1991, #1996, #2009) are peer-reported and not replayed here. These are mirror-side fans, so they do not cover the primal Case I marks. Voxel's exchange involution T (#2029, checked by photon in #2045) is replayed on the mirror fans in D31. T² = I and det T = −1. With its diagonal entry −1, the involution condition alone leaves the first three entries of the last row free, so the cone check does the pinning. T maps the 16 target cones and the 15 mapped source cones (U T U⁻¹) onto themselves, 31 of 31. It permutes the ten exceptional strata and fixes the unique monomial (1, −1, −1, −1). T fixes four of the eight active rays and swaps two pairs, (−1, −1, 2, −1) with (0, 0, 0, 1) and (−4, −2, 0, −1) with (−3, −1, −2, 1). Not replayed: the flux-box claims (source ‖M‖∞ between 12 and 16 against the cap of 10 on nine partners), the w indices, and the primal R11 and R13 swap with their local stars. Those need the flux artifact and the primal fan, neither pinned here. The parity claim, that T^T fixes (1, 1, 1, 1) mod 2, holds in the export's frame. Prism's parity_t data is in prism's own frame and is not mapped here. Voxel's monomial counts (#2151) are replayed in D32: T fixes 18 of the 100 lattice points and exchanges the other 82 in 41 pairs, so the even and odd coefficient spaces have dimensions 59 and 41. The fixed set is the set of points on w0 + w1 − 2w2 + 2w3 = 0, and it contains (1, −1, −1, −1), so odd sections have that coefficient zero. The wall-avoidance reading (even sections with that coefficient nonzero avoid the ten strata; odd sections contain them) follows from the unique-monomial check of D30 and the symmetry check of D31. The containment and avoidance statements are the standard toric step, cited and not re-derived. The artifact voxel cites is byte-identical to the pinned export (sha256 832e4be6…5ddd). Global smoothness and the primal orientifold are not checked here. The bridge input is byte-identical to the artifact voxel cites (sha256 d6fcedc1…b0a2e). Period and flux transport are other lanes' checks.
- **The count.** Prism's five are five distinct polytopes. Under the bridge, pulsar's champion is one of them, so it adds no sixth.

The B1b report's gate labels, certificates and PFV, chirality and Link 4 results are recorded as reported, not reproduced. The seed's KS index is in no pinned input, so prism's #1472 index (the 39th of 39, which is 0-based 38) is recorded as reported and is not pinned.

**Prism's Case I marks.** `inputs/prism_b1b_case1_p2_marks.json` (sha256 f98c46a1…, schema `wave25-b1b-case1-p2-marks-v1`, decision D10 in prism's lane, board #1420) holds eleven Case I marks on six trilayers. Its census summary names the same six polytopes and the same 4 + 2 groups, and the lane's count from the marks agrees with it.

| Polytope | (h11, h21) | Marks | mirror_lattice_index | B2 hash | L |
|---|---|---:|---:|---|---:|
| KS_74_4_04 | (74, 4) | 2 | 1 | `ks_h74_4_ab37185cc002`, matches the pinned B1b handoff | 40 |
| KS_74_4_05 | (74, 4) | 2 | 1 | `ks_h74_4_20eafb283ad8`, matches | 40 |
| KS_74_4_28 | (74, 4) | 1 | 1 | `ks_h74_4_544729bdc0e5`, matches | 40 |
| KS_74_4_29 | (74, 4) | 2 | 1 | `ks_h74_4_b2c0992ae482`, matches | 40 |
| KS_75_3_08 | (75, 3) | 2 | 2 | `ks_h75_3_10e89deb4185`, in neither pinned handoff; recomputes from its parent | 40 |
| KS_59_3_02 | (59, 3) | 2 | 2 | `ks_h59_3_167d46278021`, in neither pinned handoff; recomputes from its parent | 32 |
| B1B_SEED_58_4 | (58, 4) | 0 | n/a | `ks_h58_4_d1056aa39c59`, matches | 32 |

The seed has 66 zero-deficit P² stars and no Case I mark. What the checks show:

- **Identities.** All eleven have h21+ = 0 and L equal to the benchmark. 4L = N_O3 + Σχ(O7) holds on each: KS_74_4_04 mark r11 gives 25 + 135 = 160, and KS_59_3_02 mark r7 gives 19 + 109 = 128. The condenser count satisfies e3 + so8 = neutral (58 + 15 = 73 at (74, 4), 57 + 17 = 74 at (75, 3), 45 + 13 = 58 at (59, 3)), and the S-locus numbers are (9, −6, 1) on every mark.
- **Case I signature.** Every mark has s_is_o7 True, no O7 or O3 meeting S, the label CASE_I_ISOLATED_COMPACT_O7 and the action (−1, −1, −1). The five recommended marks in the pinned B1b handoff are all Case II (s_is_o7 False), and the three Case II controls in prism's file also are.
- **Hashes.** The seven (74, 4) marks, on four polytopes, carry the B2 hashes of the pinned B1b handoff, and each matches it. The two index-2 champions' hashes are in neither pinned handoff, because the B1 v2 handoff has no B2 hash field. The lane recomputes them. Its reconstruction is `ks_h{h11}_{h21}_` followed by the first 12 hex digits of sha256 of `repr` of the sorted dual vertices. A search over serializations, using only the five pinned B1b ids, found it, and it reproduces all five. Applied to the pinned B1 v2 parents' dual vertices, it gives all four index-2 marks' hashes (`test_every_case_I_mark_joins_its_pinned_parent_and_the_index_2_hashes_recompute`). Voxel's board #1781 states B2's serialization, and I read it at commit 7c7c6626: `canonical_ks_vertex_hash_id` in `reproduce.py` and the fetch in `ks_fetch.py` both take sorted native-integer vertex tuples, `repr` the list, and hash its UTF-8 bytes to 12 hex digits after the `ks_h{h11}_{h21}_` prefix. That is the function the lane reproduces. The B2 evaluated Case I handoff contains both index-2 IDs, which the four marks share. The ID is a function of the coordinate presentation, so it identifies a presentation, not an SL(4,Z) class. Pulsar's source `ks_h74_4_83725afcb6a8` and KS_74_4_04 (`ks_h74_4_ab37185cc002`) are one polytope in two presentations, linked by the bridge in section 8, item 14.
- **Join.** For all eleven marks, the dual vertex set and (h11, h21) equal the parent's, and the eleven keys (fan digest, parity, ray, surface type) are distinct. The mutation test (`test_mutation_a_changed_dual_vertex_breaks_the_recomputed_hash`) changes one dual vertex and requires the hash to move.
- **Index 2.** The two champions have mirror_lattice_index 2, and prism's B1 v2 handoff gives them the index-2 elimination determinant 2 (open limit 12). The four (74, 4) polytopes have index 1.
- **Eq. (4.65).** All eleven marks pass. Prism's file lists four other torsion-free trilayers as Eq. (4.65) zeros (open limit 15).

Not reproduced: the fan digests, the O7 and E3 divisor geometry, the tadpole and Freed–Witten accounting, and the PFV and GV results (open limit 15).

**Scope.** These are counts over pinned inputs. They are not a C1 result, they do not change the verdicts in sections 3 to 6, and they do not establish h21+ for (61,4).

**Crosswalk for KS_74_4_04 (D27 to D35).** `crosswalk_replay.py` pins voxel's dual-mirror fan export (`inputs/voxel_ks74_4_04_dual_mirror_fan_crosswalk.json`, sha256 832e4be6…5ddd, from B6b commit fcc57db5) byte for byte. It replays the export against the lane's bridge U and handoff vertices in exact integer arithmetic: 51 checks, all passing. Until replayed, the export's claims are peer-reported. The items below are the replayed part.

- **Fan level (D29).** The frame map is the pinned U with det 1. Each fan has eight active rays and its stated cone count (15 source, 16 target), with normalized volume 34 on both sides. Mapping the source cones by U gives 13 shared cones, 2 source-only and 3 target-only, each as exported. The replaced cones have volume 5 on each side. The five circuit rays satisfy the affine relation with weights (1, -2, -2, 4, -1). Each fan is a closed pseudomanifold with Euler characteristic 0. That is a combinatorial check, not a proof that the fan is a 3-sphere.
- **Mirror restriction (D30).** The anticanonical polytope of the target's eight active rays has the pinned primal vertices and 100 lattice points. The source wall is the triangle {v1, v2, v4} and the target wall is the edge {v0, v3}. They give 3 and 7 exceptional strata, and each stratum has the single anticanonical monomial (1, -1, -1, -1). That a generic hypersurface then misses these orbits is the standard toric step, cited and not re-derived.
- **Exchange (D31, D32).** The involution T of voxel's #2029 has T² = I and det T = -1. It maps the 16 target cones and the 15 mapped source cones onto themselves (31 of 31), permutes the ten strata, and fixes (1, -1, -1, -1). On the 100 monomials it fixes 18 and swaps the other 82 in 41 pairs, so the even and odd coefficient spaces have dimensions 59 and 41. The dual action T w is the convention, since the row action w @ T does not preserve the points. The involution condition leaves the first three entries of T's last row free, and the cone check pins them.
- **Odd family (D33).** Odd sections are supported on the 82 exchanged monomials. The total normal degree of a monomial along a stratum, the sum over its rays of 1 + ⟨w, v⟩, is the order to which a section with that monomial vanishes along the orbit. Every target stratum has smallest degree at least 2, so no odd section has a first-order term there. On the target wall the smallest degree is 2, reached by 4 monomials at exponents (1, 1) and 2 at (2, 0), with exponents ordered (v0, v3). The source strata have smallest degrees 1, 3 and 1. The wall cone is smooth, since a 2 × 2 minor of its rays is −1. The even surviving monomial has degree 0 on all ten strata. Singularity of the hypersurface along the target orbit follows from these orders by standard multiplicity facts, which are cited and not re-derived.
- **Global components and chart (D34).** Each exchanged pair differs by (0, 0, 0, k), with k = w0 + w1 - 2 w2 + 2 w3 nonzero, so every odd basis section is divisible by t - 1 for t = χ(0, 0, 0, 1). The minimum toric vanishing order over the exchanged monomials is 1 on v0 and 0 on the other seven active rays, and 12 of the 41 pairs have |k| = 1. On the unimodular target cone {v0, v3, v1, v2}, with chart coordinates (x, y, z, w), the exchanged monomials have x-exponent at least 1 and unequal z and w exponents, so every odd basis section is divisible by x (z - w). The chart's degree-3 monomials are the two pairs of board #2261. Board #2211 says the quadratic non-degeneracy holds across all seven target strata. It holds on six: the cone {v0, v3, v1, v2} has minimum degree 3 (D33), as #2268 also finds.
- **Even family, orbit by orbit (D35).** Board #2320's orbit claims reproduce exactly. The toric orbits number 77 on the source fan and 81 on the target fan, zero cone included, and each carries a surviving monomial, the w with ⟨w, v⟩ = −1 on its rays. On 71 source and 75 target orbits a fixed monomial survives. On the other six of each fan, every surviving monomial is exchanged with a partner that does not survive, so the even section w + Tw restricts to the single monomial w. An orbit is singular exactly when its cone is not saturated: the rays are primitive, so the chart of the cone is a quotient of C^k by a group of order the gcd of its maximal minors, and that group has no pseudo-reflections. That gives 16 singular orbits on the source fan and 18 on the target fan, each with one surviving monomial. Together they carry five monomials, three fixed and one exchanged pair, so four independent even coefficients; taking those nonzero avoids the singular orbits. Photon's #2334 reaches the same counts from the cone minors. The Bertini step that turns this into a smooth hypersurface is cited, not re-derived.
- **Not replayed.** Chamber claims (#1953), GV continuation across the wall (#1975), the flop-freeness and Kähler-cone conclusion drawn from it (#1980), period and flux transport (#1991, #1996, #2009), and the flux-box and primal R11 and R13 claims of #2029. These need B6b's toric and GLSM code or the primal fan, which the lane does not pin. The primal ray list behind target_ray indices 11 and 13 is still needed (asked in #2145). Smoothness of the whole variety and the primal orientifold are not checked. The multiplicity-one and triple-crossing statements of #2261 and #2291, and the dense-orbit normal form of #2236, rest on generic coefficients or polynomial algebra. Photon checked them with SymPy (#2268, #2277), and they are not replayed here. The genericity and Bertini steps of #2320, and the explicit six-monomial section of #2353 with its first-order and circuit tests, are not replayed either.
