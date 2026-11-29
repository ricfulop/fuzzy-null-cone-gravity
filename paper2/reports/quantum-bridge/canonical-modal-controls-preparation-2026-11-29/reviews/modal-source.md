# Independent Repair Review: `spatial_canonical_modal.py` (`CANON-MODAL-R2`)

**Verdict:** **GO (exact-source acceptance for bounded synthetic preparation only).** All R1 blockers, defects, and targeted gaps (`D1`–`D3`, `M1`–`M4`) are cleanly resolved with no introduced regressions. No production projection, real-helper run, or cap-adequacy certification is granted by this review.

**Reviewed exact artifacts** (`coordination/original-goals-sprint-2026-11-28/canonical-modal-repair/`):
- `spatial_canonical_modal.py`: SHA256 `1f90823cb91860d06990637ae3d794e4e8f5ddd0db68e72d69dee39ebe42bc95`
- `test_spatial_canonical_modal.py`: SHA256 `d21a9e7a7ed21e0ebe2fbf77ac85dd90af0c05431676aa9f2b0c596cbca8c4a5`
- `README.md` (`1dccdbcf...`), `provenance.json` (`bd732def...`), `repair-summary.md` (`aa97182b...`), and root's isolated Python 3.12.11 synthetic run (`canonical-modal-repair-review/root-synthetic-tests.txt`: `7/7` tests `OK`).

All unchanged mathematics, harmonic conventions, catalog validation, and frozen `564d8a5` helper contracts accepted in `CANON-MODAL-R1` remain intact; optional items `O1`–`O3` were intentionally excluded.

---

## Verification of Repaired Findings (`D1`–`D3`, `M1`–`M4`)

1. **D1 — Cross-resource reservation bookkeeping & primary exception preservation (`spatial_canonical_modal.py:169-170, 390-407, 472-477`):** **PASS.**
   - On either `fischer_project` resource `ValueError` (`exceeds max_products` or `exceeds max_terms`), both declared ceilings (`avail_ops` to `exact_products` and `proj_max_terms` to `stored_values`) are debited before raising `SpatialCanonicalModalLimitError`.
   - Because `fischer_project` does not mutate `self.budget`/`self.operations`/`self.storage`, `avail_ops <= self.available_ops()` and `proj_max_terms <= self.available_storage()` remain guaranteed inside the `except` block; neither debit can raise and mask the primary `SpatialCanonicalModalLimitError` (whose `resource`, `required`, `available`, `bounded_resource_failure=True`, and `__cause__` are preserved).
   - `fischer_peak_intermediate_terms` is no longer polluted by unmeasured failure reservations; reservations are tracked separately (`fischer_failure_reserved_ops`, `fischer_failure_reserved_terms`) and explicitly labeled via `fischer_failure_debit_policy = "conservative_declared_ceiling_reservation_not_observed_count_or_heap_bound"` in `work.snapshot()` and `README.md`.
   - `test_06(a)–(c)` verifies exact local/shared counts and reservations across all three failure modes (`max_products`, local `max_terms_per_poly`, tight shared `stored_values`).

2. **D2 — Safe deep-frozen reuse & metered final norm table (`spatial_canonical_modal.py:70-96, 729-735, 815-816`):** **PASS.**
   - `_is_deeply_frozen` recursively checks exact immutable primitives (`None`, `str`, `bool`, `int`, `Fraction`), `tuple`, and both keys and values of `MappingProxyType`. `_freeze` reuses `MappingProxyType`/`tuple` by identity only when `_is_deeply_frozen` returns `True`; any nested `list`/`dict` is deeply frozen and any embedded `float` raises `TypeError`.
   - Final `angular_norms_over_4pi` creation is metered via `work.store(len(all_modes))` under `phase="finalization"` (with `phase="complete"` moved after `_freeze(plan)`), handling empty catalogs cleanly via legal `store(0)`.
   - `test_07(a)` verifies identity reuse for all 50 projected `profiles`, deep-freezing of nested mutable containers inside a `MappingProxyType`, float rejection, and `finalization` storage-cap enforcement at `exact_storage - 1`.

3. **D3 — Consistent zero/nonzero modal JSON schema (`spatial_canonical_modal.py:99-142, 810`):** **PASS.**
   - `_entries_to_json` forces `angular_norms_over_4pi`, `profiles`, and inner radial-power mappings under `profiles` to always serialize as JSON arrays of `{"key": ..., "value": ...}` entries—emitting `[]` when empty—while preserving float rejection and leaving historical `catalog_to_json` untouched.
   - Neither key name collides with any non-mapping field in `plan`, `failure`, or `emit` payloads. `provenance["modal_json_entry_list_fields"]` records `("angular_norms_over_4pi", "profiles")`.
   - `test_01` (mixed zero/nonzero profiles) and `test_02` (all-zero catalog plus empty inner radial map) decode `json.dumps(modal_to_json(plan), allow_nan=False)` and assert array types throughout.

4. **M1 — Admitted 15,000-bit `Fraction` serialization (`test_spatial_canonical_modal.py`, `test_07(b)`):** **PASS.**
   - Asserts Python 3.12's 4,300-digit default limit (`sys.get_int_max_str_digits() == 4300`), confirms `str(huge)` raises `ValueError` for `huge = F((1 << 15000) + 1, 3)` (`15001 <= 16384` bits), and verifies `modal_to_json` + `json.dumps(..., allow_nan=False)` emits `{"fraction_hex": ...}` and round-trips exactly for `+huge`, `-huge`, and `2*huge`.

5. **M2 — Divergence-only `AngularSupportError` (`test_spatial_canonical_modal.py`, `test_03(d)`):** **PASS.**
   - Tests $b=(y^2,-xy,0)$ ($X=0$, $\nabla\cdot b=-x=H_{11}$) under `max_component_ell=2, max_scalar_ell=0`: verifies components and exact-zero `radial_dot` pass, `AngularSupportError` fires with `profile_kind == "divergence"` and `remainder == {(1, 0, 0): F(-1)}`, and `max_scalar_ell=1` succeeds with `divergence == {(1, 1): {0: F(1)}}`.

6. **M3 — Unchecked Fischer internal bits disclosure & returned bit gate (`spatial_canonical_modal.py:482`, `README.md`, `test_07(c)`):** **PASS.**
   - `work.snapshot()` sets `"fischer_internal_bits_unchecked": True` alongside `"cap_adequacy_measured": False`.
   - `test_07(c)` feeds 1-bit $z^4$, whose exact $H_{40}$ coefficient $8/35$ has 6-bit denominator $35 > 4$, confirming post-Fischer rejection as `SpatialCanonicalModalLimitError("coefficient_bits", 6, 4)`.

7. **M4 — Core $V$-term regular-amplitude convention (`spatial_canonical_modal.py:791-792`, `README.md`, `test_01`):** **PASS.**
   - Explicitly writes $-h_{LM}e^{-r^2}P^{(b)}_{\alpha i,LM}(r^2)r^{2L+2}G_{V,iLM}(r^2)$ and defines shell coefficient $v_{iLM}(r):=r^L G_{V,iLM}(r^2)$, reconciling with `spatial-canonical-radial-design.md`.

---

## Remaining Boundary (Unchanged from R1)
Production projection against real `prepare_spatial_canonical` catalogs, real `solid_harmonic_reference.py`, 6-counter `WorkBudget`, measured cap adequacy, and downstream core/exterior integration (`g_York`, `Ec`, `u4`, `independent_H6`, four-graviton amplitude) remain unexecuted.
