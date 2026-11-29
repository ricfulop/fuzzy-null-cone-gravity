# Independent Delta Review: `canonical-modal-driver-repair` (`CANON-MODAL-DRIVER-R2`)

**Verdict:** **EXACT-SOURCE GO for staging and one bounded local CPU control run** (subject to root's synthetic test reproduction, staging reconciliation, and explicit launch authorization). All three `CANON-MODAL-DRIVER-R1` blockers (`B1`–`B3`) are cleanly resolved with no introduced regressions.

**Reviewed exact delta** (`coordination/original-goals-sprint-2026-11-28/canonical-modal-driver-repair/`):
- `canonical_modal_control_driver.py`: SHA256 `1728a3976cf3c5029f8d5178439de902b1cfed4cb75aabc88cfe7283b62d242c` (diffed directly against `0553522d...`)
- `test_canonical_modal_control_driver.py`: SHA256 `9aceca5af05f664af0840b7a4687ce05df1c2297c738461c56dc1a2815fdb603` (diffed directly against `ad55e755...`)
- Supporting docs: `repair-summary.md` (`8ee3623a...`), `test-transcript.txt` (`4a1e00b8...`: author-reported `18/18 OK`, `5.522 s`, isolated Python `3.12.11 -I -B`). Root verified unchanged supervisor (`a2f3892b...`), config (`b4a247ca...`, `launch_authorization: null`), and held modal module (`1f90823c...`). Accepted core mathematics, helper pins, and supervisor lifecycle are unchanged and not re-audited.

---

## Verification of `B1`–`B3` Repairs

1. **B1 — Independent profile & support-summary reconciliation (`driver:715-720, 795-930, 1058-1075, 1338`):** **PASS.**
   - `_verify_case_modal_plan` now independently computes `modes`, `max_ell`, `max_s_degree`, `min_r_power`, and `max_r_power` from each verified `profiles` map, checking strict `int`/`None` equality (`_strict_opt_int_eq`, rejecting `bool`/`float` coercion) and exact mode-tuple order against every profile entry. `profile_rows` stores the independently derived values.
   - All 16 fields of `expected_support` (`declared_max_*`, `measured_*_max_cartesian_degree`, `measured_*_max_ell`, `component_modes`, `divergence_modes`, `radial_dot_modes`, `all_modes`, `nonzero_source_indices`, `exact_zero_source_indices`) match the exact schema of accepted `spatial_canonical_modal.py` (`1f90823c:746-763`)—including all-zero edge cases (`0` degrees, `None` max-$\ell$, empty tuples)—and are reconciled field-by-field against `modal_plan["support"]`. `case_summary["measured_support"]` now serializes `verified_support` rather than unverified self-reported data.
   - `_aggregate_measured_support` separates `independent_verification_maximum_coefficient_bits` (`verify_work.max_seen_bits`) from `reported_modal_work_maximum_coefficient_bits_diagnostic` alongside `fischer_internal_bits_unchecked: True`.
   - Fake modules were aligned (`max_scalar_ell` for scalars, `min_r_power`/`max_r_power`, zero-index tuples), and `test_17` verifies rejection on all four injected corruptions (`support.measured_scalar_max_ell`, `support.component_modes`, per-profile `max_ell`, and per-profile `max_r_power`).

2. **B2 — Complete 10×10 `gram_bar` replay & offline congruence check (`driver:736-740, 1294`; `test_03`):** **PASS.**
   - `_verify_case_modal_plan` validates `catalog["gram_bar"]` as a 10×10 exact `Fraction` matrix (matching frozen `spatial_canonical_sources.py:564`), and every hashed `case-<name>-replay.json` persists `"gram_bar": exact_to_json(catalog["gram_bar"])` under `_EvidenceBudget`.
   - `test_03` reloads `gram_bar` from all three replay JSONs and `matrix_M` from `canonical-modal-control-results.json`, verifying all 100 exact entries of $M^TGM = G'$ offline via pure stdlib `Fraction` arithmetic (plus off-diagonals `1/2`, `-1/3`).

3. **B3 — Compiler `failure_result` & primary-preserving failure work snapshots (`driver:1106-1107, 1246, 1487-1515`; `test_08`, `test_18`):** **PASS.**
   - `on_compiler_progress` now logs `"failure_result": ev.get("failure_result")` on `compiler_stage` rows, matching frozen `spatial_canonical_sources.py:595`.
   - `budget` and `verify_work` are initialized to `None` before `try:` and safely refreshed inside `except` (capturing secondary snapshot failures in `envelope["snapshot_refresh_errors"]` without replacing the primary exception) and mirrored into `driver_failure` ledger rows.
   - `test_08` verifies failure `shared_budget` reflects case-2 compiler and failed-modal charges; `test_18` verifies realistic compiler `failure_result` ledger retention, tight `VerificationLimitError` (`bounded_resource_failure=True`, current local/shared counts), and secondary snapshot-crash isolation.

---

## Optional Notes (Non-Blocking) & Unchanged Production Boundary
- **Optional notes:** R1 minor nits (`driver:751, 764` `beta != F(1)` vs `type(...) is not F`; uncharged temporary `expected_profiles` storage in `_verify_shear_covector`) remain non-blocking and out of scope for this targeted repair. A future production offline replay script should decode `{"fraction_hex": ...}` if any rational exceeds 4,300 decimal digits (handled in `exact_to_json`, not needed by small synthetic test fixtures).
- **Production-only uncertainties (unchanged):** Real physical degrees/angular bands, Fischer intermediate bit growth, and cap/wall/RSS adequacy remain unmeasured (`cap_adequacy_measured=False`); `g_York`, `g_total`, `kappa`, `Ec`, `gram_square_energy`, `u4`, independent `H6`, and amplitudes remain unavailable.
