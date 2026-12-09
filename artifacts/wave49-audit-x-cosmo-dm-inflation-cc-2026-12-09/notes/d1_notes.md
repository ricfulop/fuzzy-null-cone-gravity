# D1 notes: custody, replay harness, controls, static flags, report numbers

Audit target: W48-COSMO-DM-INFLATION-CC at 4d4348c9 (Task-0 75be76a0, merged main 9a33928b).

| Item | Result | Record |
|---|---|---|
| R1 (a)-(g) | no clause broken; R1 does not fire | results/custody.json `r1` |
| F0 replay | COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED (= frozen label) | results/custody.json `r1.clauses.g` |
| A10 | does not fire: reproduce --check, pytest 21/21, verify_lean --check, hygiene --check, lane/mirror diff pass on both clones; independent Lean 20 theorems, 0 sorry, 0 warnings, 20/20 mutations rejected | results/custody.json `a10` |
| A11 | does not fire: 5/5 controls replay to the stated status | results/negative_controls.json |
| A4 | fires (18 qualifying findings) | results/static_flags.json |
| A5 | fires (540 claims: 525 MATCH, 3 MISMATCH, 2 CONTRADICTS_CODE, 10 UNSUPPORTED) | results/report_audit.json |

Key facts:
- The W48 lane tree is bf6261d0 at the audit commit, at baseline main and at this audit's HEAD. The mirror tree at baseline main is the same tree object, so all 30 per-file blobs are equal.
- The audit commit is not an ancestor of baseline main (squash merge), so custody rests on tree equality.
- `replay_flip.derive_from_records()` transcribes W48 reproduce.py:192-297. Applied to the committed records, it reproduces the committed F0 inputs exactly.
- Two W48 controls are input-validation guards rather than physics walls: scale_only_missing_keys (missing keys) and weak_coupling_wall_half_MP (weak-coupling scope guard).
- These checks are limited EFT/RGE and bookkeeping checks. They make no statement about full nonperturbative 4D quantum-gravity consistency.

Commands: `python3 -I -B <script>` writes the record, and `--check` recomputes it and compares byte-exactly. custody_replay.py re-runs the clone replays under `--check`; its `--quick` mode re-runs R1 only.
