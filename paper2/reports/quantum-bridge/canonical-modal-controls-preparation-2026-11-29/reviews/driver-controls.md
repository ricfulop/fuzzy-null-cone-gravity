# Independent Control-Logic Review: `canonical-modal-control-driver` (`CANON-MODAL-DRIVER-R1`)

**Verdict:** **NO-GO for staging/launch as-is; conditional GO after fixing 3 small concrete control/replay gaps (`B1`–`B3`, ~25 lines + targeted regressions).** Core mathematics, fresh physical input construction, 150-profile independent Cartesian reconstruction, monomial sphere-moment norm checks, 50-profile covector shear math, and real-helper API/WorkBudget wiring are sound.

**Reviewed exact artifacts** (`coordination/original-goals-sprint-2026-11-28/canonical-modal-control-driver/`):
- `canonical_modal_control_driver.py`: SHA256 `0553522dd1eae6ed4939716a58e965f08dc89062dd5d0434dda5419651c732e2` (1,468 lines)
- `canonical_modal_control_config.json`: SHA256 `b4a247ca8d634615a0d6d75e747b9a5eb2b4570bc7edb7c13923991d7ee4d465`
- `test_canonical_modal_control_driver.py`: SHA256 `ad55e755ee8af15b2f940f13715767502ecc955d7f5d74eced13d1134f3c83ba` (1,299 lines)
- Checked read-only against frozen Git `564d8a5e9216a572c8296940407846f84acec07d` (`canonical_control_driver.py`, `spatial_canonical_controls.py`, `spatial_canonical_sources.py`, `reduced_gaunt_exact.py`, `reduced_gaunt_vertices.py`, `higher_local_geometry.py`, `spherical_york_reference.py`, `solid_harmonic_reference.py`, `run.py`) and accepted modal module `1f90823c`. Supervisor lifecycle delta, staging/pins, and synthetic test reproduction are root-owned and not duplicated here.

---

## 1. Verified Sound Scientific & Helper Contracts

1. **Fresh physical inputs & shear orientation:** `_build_inputs` (`driver:627-662`) matches accepted frozen `canonical_control_driver.py:222-251` verbatim: `five_polarizations()`, ten ordered `tensor_from_labels` basis tensors (`E0..E4, B0..B4`), `pure_momentum_axis` (`q=0`, `s=axis`) and `monopole_mixed` (`q=axis`, `s=xz`), `local_geometry(..., local_R_order=0, density_order=0, york_order=1)`, and zero archived targets. `_build_sheared_basis` (`driver:665-697`) matches frozen `spatial_canonical_controls.py:797-830` (`basis' = basis * M`, `e'_a = sum_b e_b M[b,a]`, `M[0,1]=1/2`, `M[7,8]=-1/3`, checking both $MM^{-1}=I$ and $M^{-1}M=I$ while keeping physical $Q,S$ and `local_by_direction` unchanged).
2. **Independent 150-profile Cartesian reconstruction & norm checks:** `_VerifyWork` (`driver:448-560`) derives expected `radial_dot` and Gaussian-envelope `divergence` ($\beta=1$) directly from `catalog["b1"]`, reconstructs all 150 profiles (including exact zeros) via `solid_harmonic(ell, m).polynomial` without calling `spatial_canonical_modal`'s reconstruction helper, checks complete key unions `set(actual) | set(expected)`, and verifies every encountered harmonic norm against both exact monomial sphere moments $\frac{(2a-1)!!(2b-1)!!(2c-1)!!}{(2a+2b+2c+1)!!}$ and closed-form $h_{\ell m}$.
3. **50-profile covector shear & Gram math:** `_verify_shear_covector` (`driver:853-972`) checks physical $Q,S$ invariance, all 100 entries of $G'=M^TGM$ plus nonzero off-diagonals `gram_bar[0][1]`, `gram_bar[7][8]`, and exact $P'=M^TP$ over complete `(ell,m)` and `k` key unions across all 50 profiles (explicitly tracking cancellations to zero and exact zeros).
4. **Actual helper APIs & six-counter `WorkBudget`:** Config's 6-key `shared_budget`, 5-key `compiler_caps`, and 7-key `modal_caps` match frozen `WorkBudget`, `spatial_canonical_sources.HARD_LIMITS`, and accepted `spatial_canonical_modal.HARD_MODAL_LIMITS` (`1f90823c`). All `progress` callbacks match real JSON-safe payloads (`higher_local_geometry.py:65-67`, `1f90823c:726,817,843`). Transitive `run.py:24` adds `paper2/verification` to `sys.path`, so `common_regulator_identities` imports cleanly under `-I -B`.

---

## 2. Concrete Blockers Requiring Minimal Targeted Repair

### B1 (P1) — Self-reported `measured_support` and per-profile band metadata accepted unverified
- **Lines:** `canonical_modal_control_driver.py:774-822, 975-989, 1247`; `test_canonical_modal_control_driver.py:386-398, 449-464`.
- **Defect:** `_verify_case_modal_plan` independently checks reconstruction, `exact_zero`, `source_terms`, `cartesian_degree`, `angular_norms_over_4pi`, and `support.all_modes`. However, it copies `entry["max_ell"]` and `entry["max_s_degree"]` straight into `profile_rows` (`lines 798-799`), and copies `modal_plan["support"]` straight into `case_summary["measured_support"]` (`line 1247`) and `measured_support_aggregate` (`lines 975-989`) **without verifying** per-profile `max_ell`, `max_s_degree`, `min_r_power`, `max_r_power`, `modes`, or per-band `support` fields (`component_modes`, `divergence_modes`, `radial_dot_modes`, `measured_*_max_ell`, `measured_*_max_cartesian_degree`) against the independently verified `profiles`. A misreported `measured_scalar_max_ell` or `entry["max_ell"]` would pass and corrupt the run's primary support measurement.
- **Minimal repair:** In `_verify_case_modal_plan`, compute expected `max_ell`, `max_s_degree`, `min_r_power`, `max_r_power`, and `modes` from each verified `profiles` map, plus expected per-band mode sets, max-$\ell$, and max-degree across the 50 profiles, and assert exact equality with `entry` and `modal_plan["support"]`.
- **Minimal regression:** Populate `min_r_power`/`max_r_power` in fake `project_canonical_sources` to match `1f90823c`, and add a negative fault test corrupting `support["measured_scalar_max_ell"]` (and `entry["max_ell"]`) confirming rejection.

### B2 (P1) — Full 10×10 `gram_bar` missing from replay evidence (breaks offline Gram-congruence replay)
- **Lines:** `canonical_modal_control_driver.py:878-885, 1197-1226`.
- **Defect:** Each `case-<name>-replay.json` enables complete offline stdlib replay of all 150 Cartesian reconstructions, all encountered angular norms, and all 50 $P'=M^TP$ shear rows. However, neither the replay files nor `shear_verification["gram_congruence"]` saves the 10×10 `gram_bar` matrices (only two scalar entries `gram_bar_0_1`, `gram_bar_7_8` plus summary counts). An offline stdlib auditor therefore cannot independently replay the 100-entry congruence check $G'=M^TGM$.
- **Minimal repair:** Add `"gram_bar": exact_to_json(catalog["gram_bar"])` to each `replay_payload` (`line 1211`, 100 rationals).
- **Minimal regression:** Extend `test_03`'s offline replay check (`lines 916-929`) to reload `gram_bar` from `case-monopole_mixed-replay.json` and `case-monopole_mixed_sheared-replay.json` plus `shear_verification["matrix_M"]` and independently verify $M^TGM == G'$.

### B3 (P2) — Failure evidence drops compiler `failure_result` and leaves `shared_budget`/`verification_work` stale
- **Lines:** `canonical_modal_control_driver.py:1146-1157, 1413-1436`; frozen `spatial_canonical_sources.py:595`.
- **Defect (real-helper mismatch hidden by fake):**
  1. On `"spatial_canonical_sources_failure"`, real `spatial_canonical_sources.py:595` emits `{"stage": "spatial_canonical_sources_failure", "failure_result": failure}` (work/resource/checks sit inside `failure_result`, not top-level `ev["work"]`). `on_compiler_progress` (`lines 1153-1157`) logs `ev.get("work")` (`None`) and drops `ev.get("failure_result")` (unlike `on_modal_progress:1181`). The fake compiler never emits a failure event, hiding this mismatch.
  2. In `run_driver`'s `except` block (`lines 1413-1436`), `envelope["shared_budget"]` and `envelope["verification_work"]` are never refreshed from `budget.snapshot()` / `verify_work.snapshot()`, leaving them `None` on case-1 failure or stale from the prior case on case-2/3/shear failure (including `VerificationLimitError`, which is also untested).
- **Minimal repair:** Include `"failure_result": ev.get("failure_result")` in `on_compiler_progress`; initialize `budget = verify_work = None` before `try:` and snapshot both into `envelope` inside `except` when non-`None`.
- **Minimal regression:** In `test_08` (case-2 failure), assert `res["shared_budget"]` reflects case-2 charges; add one tight `max_verification_exact_operations` test confirming `VerificationLimitError` sets `bounded_resource_failure=True` and preserves up-to-date `verification_work`/`shared_budget` (and one compiler-failure progress check confirming `failure_result` reaches the ledger).

---

## 3. Non-Blocking Minor Notes & Fake-Module Discrepancies
- **Fake-module fidelity:** Fake `project_canonical_sources` (`test:377, 747`) passes `caps["max_component_ell"]` for scalar projections instead of `caps["max_scalar_ell"]` (masked because config locks both to `16`), omits `provenance` and `min_r_power`/`max_r_power`, and fake `WorkBudget.snapshot()` (`test:186, 671`) uses `"caps"` instead of real `"limits"` (harmless because the driver stores `budget.snapshot()` opaquely).
- **Minor type/accounting nits:** `driver:751, 764` check `beta != F(1)` instead of `type(beta) is not F or beta != F(1)` (line 722 already checks exact `F`); `_verify_shear_covector` (`lines 903-928`) charges `verify_work.ops` but not `verify_work.store` for temporary `expected_profiles` entries (bounded by already-charged modal terms).

---

## 4. Production-Only Uncertainties (Not Defects)
- Actual physical `b1` degrees, measured `max_component_ell`/`max_scalar_ell` (whether `ell<=16`, `deg<=32` hold on real catalogs), unguarded Fischer intermediate bit growth (`fischer_internal_bits_unchecked=True`), and adequacy of `shared_budget` (`250M` ops / `10M` stored), `modal_caps`, `control_caps` (`64 MiB` evidence / `16 MiB` ledger), and `300 s` / `2 GiB` sampled RSS remain unmeasured (`cap_adequacy_measured=False`).
- `g_York`, `g_total`, `kappa`, `Ec`, `gram_square_energy`, `u4`, `independent_H6`, and four-graviton amplitudes remain unavailable.
