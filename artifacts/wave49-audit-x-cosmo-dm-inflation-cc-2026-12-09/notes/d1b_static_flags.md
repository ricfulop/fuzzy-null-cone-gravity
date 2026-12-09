# D1b: P3b static flag scan (amend trigger A4)

Script: `static_flags.py` (stdlib, read-only `git show` of W48 at the audit commit, no W48 import).
Output: `results/static_flags.json`. Run `python3 -I -B static_flags.py` and then `--check`.

**Result: `a4_fired = true`, with 18 qualifying findings.** Line numbers refer to W48 files at the audit commit.

| id | site | class | reducer input |
|---|---|---|---|
| F01 | pillar_m1.py:1004 `n2_dm_ok = n1_dm_ok` | IDENTITY_BY_CONSTRUCTION | N2 m1_dm_dw_isocurvature_viable |
| F02/F03 | pillar_m1.py:122,123,131,132 compatibility `True` (PQ_A, PQ_E) | HARD_CODED_TRUE | both m1_dm flags (via ndw1_viable_ids) |
| F04 | pillar_m1.py:119,128 `two_N` Fraction literals | LITERAL_NUMERIC_STANDIN | both m1_dm flags |
| F05 | pillar_m1.py:999 `len(ndw1_viable_ids) >= 1` | CONSTANT_STRUCTURE_COUNT | both m1_dm flags |
| F06 | pillar_m1.py:852 `h_inf_typ = 1.4e13` | LITERAL_NUMERIC_STANDIN (no effect on the outcome) | both m1_dm flags |
| F07 | pillar_m1.py:773 `bbn_safe_decay_if_VEV_bearing` (folded from literals at 735-741) | HARD_CODED_TRUE | both m1_dm flags |
| F08 | reproduce.py:244-245 M1 flags copied from Spark JSON | SELF_ATTESTED | all four m1 flags |
| F09 | pillar_m2.py:1248-1249 `strict_c_*_zero: True` | HARD_CODED_TRUE | global m2_inflation_sweep_and_controls_verified |
| F10 | pillar_m3.py:361 Str_M0 from literal rung counts (-130, -136) | CONSTANT_STRUCTURE_COUNT | both m3_cc flags (never True); cc_obstruction_certified |
| F11 | reproduce.py:152-153 `== -130` / `== -136` | CONSTANT_STRUCTURE_COUNT | lean global and controls_resolved (via replay) |
| F12 | reproduce.py:265 `len(assignments) == 8` | CONSTANT_STRUCTURE_COUNT | global m1_ndw_and_dm_sweep_completed |
| F13 | reproduce.py:276-277 `len(rungs) == 6 / 9` | CONSTANT_STRUCTURE_COUNT | global m3_cc_19decade_budget_and_supertraces_computed |
| F14 | reproduce.py:264,269 grid totals versus thresholds | CONSTANT_STRUCTURE_COUNT | globals m1 and m2 sweep |
| F15 | reproduce.py:198 lean_status.json record (Lean is not re-run) | SELF_ATTESTED | lean global and controls_resolved |
| F16 | reproduce.py:281-282 host and arch in the ledger | SELF_ATTESTED | spark_provenance_verified |
| F17 | spark_sweep.py:268 `"paid_usd": 0.0` | LITERAL_NUMERIC_STANDIN | spark_provenance_verified |
| F18 | harvest_spark.py:89 `"summary_complete": True` | HARD_CODED_TRUE | spark_provenance_verified and controls_resolved |

Two more items are recorded but do not fire A4. H01 is the literal `False` passed as `exact_global_nogo_proven` at reproduce.py:297, which is HARD_CODED_FALSE. The four M2 candidate flags have only recomputed traces (R01 to R06).

Scope: A4 is a provenance finding about how W48 produced its reducer inputs. It does not show that any physics value is wrong. N_DW and Str(M^0) are exact properties of the field content W48 declared. The W48 checks are limited EFT/RGE checks; they do not establish full nonperturbative 4D quantum-gravity consistency.
