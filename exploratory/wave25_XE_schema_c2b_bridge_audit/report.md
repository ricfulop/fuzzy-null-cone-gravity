# Wave 25 Cross-Family Audit (`X-E-Schema-C2bBridge`): Link 4 Day-0 Survival Schema (`@swift-lumen`) & C2b Short-Range Gravity Handoff (`@swift-argon`)

**Verdict: `AUDIT_AMENDED_MAJOR`** (`target_A_eschema`: **`AUDIT_AMENDED_MAJOR`**, `target_B_c2b_gravity`: **`AUDIT_AMENDED_MAJOR`**; **`0 CRITICAL / 7 MAJOR / 4 MINOR / 2 VERIFIED_PASS (P5, P6) / 0 OPEN`**) — Both `gpt-6-luna` Link 4 contract layers pass their own baseline test suites (`25/25` and `36/36`), agree 100% with an independent exact-`Fraction` reference specification across all `125` interval-operator vectors and `100` positive-$\alpha$ short-range vectors, and cleanly fail-close `@boron`'s live C2b `877dc38` candidates to `TEMPLATE_CHECK_REQUIRED`. However, adversarial probing uncovered **7 reproducible MAJOR contract defects** (4 in `E-Schema` `1940d96`, 2 in `wave25_C2b_iib_gravity_handoff` `7d556ac`, 1 shared cross-lane gap) and **4 MINOR hygiene/alignment issues**, backed by **13 pure-Init Lean 4.36.0 theorems** (`0` warnings, `0` sorry, `5/5` live breaking mutations rejected).

- **Auditor / Cross-Family Pair:** `@boron` (`gemini-4-neon-xhigh`) independently auditing `@swift-lumen` (`gpt-6-luna`, `1940d96`) and `@swift-argon` (`gpt-6-luna`, `7d556ac`, `#434`).
- **Branch & Frozen Gate:** `research/wave25-XE-schema-c2b-bridge-audit` off `origin/main` `70cee3f` (`c3c4dca`/`a0a5f68`/`417c8be` verified non-ancestors). Frozen Task 0 gate committed at `d2261f1` (`design_gate.json` sha256 `42f96985f8c49be3eef0d7ae1e9df383fc7076faa2262993a679bad501becb05`, byte-identical since freeze).
- **Compute & Guardrails:** `$0` remote spend, `0` tracked runs, local lightweight execution only, zero edits to target branches or completed C2b branch `877dc38`, no `git push` or PR.

---

## 1. Per-Probe Verdict Summary

| Probe | Target | Grade | Epistemic Class | Key Quantitative Result |
| :--- | :---: | :---: | :---: | :--- |
| **P1** Provenance & Hygiene | A & B | `CONFIRMED_WITH_MINOR_NOTES` | Certified | Both descend from `70cee3f`, quarantine clean, own pytests pass (`25/25`, `36/36`), `f1d4b6d` valid; `XE-m1` (mirror A missing 6/6 git files, no `decisions.tsv`), `XB-m1` (mirror B has 2 `.pyc` files) |
| **P2** E-Schema Semantics | A (`1940d96`) | `AMENDED_MAJOR` | Certified (live reproducers) | `3/3` MAJOR semantic bypasses reproduced (`XE-M1`, `XE-M2`, `XE-M3`); all 4 control guards (`NaN`, `bool`, crossing interval, negative `short_range_alpha`) & `future_sensitivity` non-interference pass |
| **P3** C2b Gravity Adapter | B (`7d556ac`) + `877dc38` | `AMENDED_MAJOR` | Certified (live reproducers + Lean) | `2` MAJOR bugs (`XB-M1`: `5/5` repulsive/sign-uncertain $\alpha$ fail-open to `NO_EXCLUSION_FROM_THIS_RULE`; `XB-M2`: 28-digit `Decimal` boundary false exclusion at $\lambda=100\,\mu\mathrm{m}$) + `1` MINOR (`XB-m2`: negative/zero overlap accepted); `2/2` live C2b `877dc38` candidates fail-close to `TEMPLATE_CHECK_REQUIRED` |
| **P4** Cross-Lane Alignment | A & B | `AMENDED_MAJOR` | Certified (artifact diff) | `XAB-M1` (missing `@calcite` v3 `construction` field key on both), `XE-M4` (missing `@swift-krypton` 6th slot `axiverse_fa_and_superradiance`), `XE-m3` (`handoff_audit.md` has DUNE `1.3e34 yr` fix, lags DESI DR2 `0.101/0.133 eV` `#451` & HK 20-yr CL `#471`) |
| **P5** Independent Reference Spec | A & B | `VERIFIED_PASS` | Certified (`Fraction`, 0 target imports) | `250/250` vectors cleanly accounted for: `125/125` interval matches (`1940d96`), `100/100` positive-$\alpha$ matches (`7d556ac`), `25/25` non-positive-$\alpha$ divergences isolated to `XB-M1` (`0` unexplained discrepancies) |
| **P6** Pure-Init Lean 4.36.0 | Formal | `VERIFIED_PASS` | Certified (Lean 4.36.0) | **13** theorems, `0` warnings, `0` sorry, `0` `native_decide`, standard axioms only, **`5/5` live breaking mutations rejected** |

---

## 2. Complete Findings Ledger (`0 CRITICAL / 7 MAJOR / 4 MINOR`)

### Target A — `@swift-lumen` `E-Schema` (`1940d96`, `exploratory/wave25_E_survival_schema/`)

1. **`XE-M1` (`MAJOR`, P2) — Fail-open bypass on `open_not_excluded_by_bounded_window`:**
   In `validate.py` lines 237–249, `check_status == "open_not_excluded_by_bounded_window"` falls completely outside the `if / elif` chain that invokes `_comparison_outcome(comparison)`. A short-range check carrying a blatantly **violated** exclusion comparison (`lhs = 2.0 < 1.0`, `quantity = "alpha"`, `threshold_label = "abs_alpha"`) passes `validate_document()` with `aggregate.status = "unresolved"` instead of being rejected.
   - **Concrete Fix:** Inside `validate.py`, explicitly enforce that when `check_status == "open_not_excluded_by_bounded_window"` and a `comparison` is attached, `_comparison_outcome(comparison)` MUST NOT be `"violated"` (or require a structured window-membership check proving the candidate lies outside `(38.6, 100]` µm or below $\alpha=1$).
2. **`XE-M2` (`MAJOR`, P2) — Quantity-key bypass on `short_range_alpha` enforcement:**
   In `validate.py` line 292, `short_range_alpha` cross-checking filters strictly on `comparison.get("quantity") == "alpha"`. Setting `quantity = "abs_alpha"` (or `"alpha_gn_signed"`) completely bypasses the guard: our reproducers pass `validate_document()` with `aggregate.status = "survives_day0"` both when `candidate.parameters` omits `short_range_alpha` entirely AND when `candidate.parameters["short_range_alpha"] = 5.0` directly contradicts `comparison.lhs = 0.5`.
   - **Concrete Fix:** Enforce `short_range_alpha` against an explicit enum of alpha quantities (or enforce on all `short_range_gravity` checks whose `threshold_label` is `abs_alpha`/`signed_positive` and unit is dimensionless), not a single unvalidated free-string match `"alpha"`.
3. **`XE-M3` (`MAJOR`, P2) — Conjunctive vs. disjunctive short-range exclusion mismatch:**
   `handoff_audit.md` recommends recording Lee et al.'s three single-Yukawa inequalities (`lambda > 38.6`, `lambda <= 100`, `alpha >= 1`) as separate checks. Because `validate.py` line 333–341 marks the entire Day-0 aggregate `excluded` if **any** single `current_exclusion` check has `status == "incompatible"`, encoding the three inequalities as separate `current_exclusion` checks converts a **conjunctive** window exclusion into a **disjunctive** rule: a candidate at $\lambda = 200\,\mu\mathrm{m}$ (strictly outside `(38.6, 100]` µm) with $\alpha = 2.0 \ge 1$ fails the standalone $\alpha < 1$ check and passes validation as `aggregate.status = "excluded"` (certified in Lean `conjunctive_window_counterexample`).
   - **Concrete Fix:** Represent conjunctive multi-variable exclusion rules (like Lee et al.'s `(38.6 < lambda <= 100) AND (alpha >= 1)`) as a single compound check or structured `rule_kind: "conjunctive_box"` rather than independent per-variable `current_exclusion` checks.
4. **`XE-M4` (`MAJOR`, P4) — Hard-coded 5-corridor ceiling omits verified 6th Link 4 corridor:**
   `schema.json` enforces `minItems: 5, maxItems: 5` on `corridors` and hard-codes 5 `corridor_id` enum values, rejecting `@swift-krypton`'s verified 6th Link 4 corridor `axiverse_fa_and_superradiance` (`7887dd4`, `#336`, already consumed on C2b `#514`).
   - **Concrete Fix:** Bump schema to `1.1.0` adding `"axiverse_fa_and_superradiance"` to `CORRIDOR_IDS` and `schema.json` (`minItems: 6, maxItems: 6`).
5. **`XE-m1` (`MINOR`, P1) — Incomplete scratch mirror & missing `decisions.tsv`:**
   `scratch-db17dab4/wave25_E_survival_schema/` omits all `6/6` git-committed files (`README.md`, `design_gate.json`, `schema.json`, `template.json`, `test_schema.py`, `validate.py`) and holds only an uncommitted `handoff_audit.md`; `decisions.tsv` is absent in `1940d96`.
6. **`XE-m3` (`MINOR`, P4) — Partial alignment lag in `handoff_audit.md`:**
   `handoff_audit.md` properly applies the DUNE `1.3e34 yr` (`p -> K^+ nubar`) channel correction (`#375`/`#411`), but still repeats the degenerate-prior `0.0642 eV` IO-floor statement without DESI DR2's physical oscillation-prior bounds (`< 0.101 eV` NO / `< 0.133 eV` IO, `m1 < 23 meV`, `m3 < 24 meV`, $K=10$, `#451`) and lacks the Hyper-K 20-yr `10^35 yr` CL-mismatch flag (`#471`).

### Target B — `@swift-argon` `wave25_C2b_iib_gravity_handoff` (`7d556ac`, `#434`)

7. **`XB-M1` (`MAJOR`, P3) — Fail-open routing of repulsive and sign-uncertain couplings:**
   `reproduce.py` lines 204–221 compute `alpha_min, _ = interval(mode, "alpha_gn_signed")` and branch directly between `PUBLISHED_SINGLE_YUKAWA_EXCLUSION` (`alpha_min >= 1`) and `NO_EXCLUSION_FROM_THIS_RULE` (`else`) — **never** checking `alpha_min <= 0`! Consequently, all `5/5` non-positive cases inside `(38.6, 100]` µm (`[-1, -1]`, `[-100, -50]`, `[-1, 0.9]`, `[0, 0.5]`, `[-0.5, 2.0]`) and all `25/25` randomized non-positive vectors in P5 return **`NO_EXCLUSION_FROM_THIS_RULE`** instead of **`TEMPLATE_CHECK_REQUIRED`**, violating `@osmium #227`, `@swift-lumen` acceptance #9, and its own `design_gate.json` ("wholly attractive" subset; Lean `repulsive_alpha_witness`).
   - **Concrete Fix:** Add `if alpha_min <= 0: return _template("non-positive or sign-uncertain alpha_gn_signed lies outside wholly-attractive subset")` before the exclusion branch, and update `controls["weak_or_repulsive_coupling"]` (whose `[-1.0, 0.9]` crosses zero) to test both a weak attractive control (`[0.1, 0.9]` -> `NO_EXCLUSION_FROM_THIS_RULE`) and a separate repulsive/sign-uncertain control (`[-1.0, 0.9]` / `[-1.0, -1.0]` -> `TEMPLATE_CHECK_REQUIRED`).
8. **`XB-M2` (`MAJOR`, P3) — 28-digit `Decimal` division rounding false exclusion at $\lambda = 100\,\mu\mathrm{m}$:**
   `reproduce.py` lines 207–208 compute `lambda_min = hbar_c / mass_max` and `lambda_max = hbar_c / mass_min` using default 28-digit `Decimal` division. At `mass_min = "1.9732698039999999999999999999"` meV, exact rational arithmetic (Lean `decimal28_boundary_rounding_witness`) proves $\lambda_{\max} = \hbar c / m_{\min} > 100\,\mu\mathrm{m}$ strictly (outside the window), yet 28-digit `Decimal` rounds `lambda_max` down to `100.0000000000000000000000000`, causing a **false `PUBLISHED_SINGLE_YUKAWA_EXCLUSION`**.
   - **Concrete Fix:** Replace division comparisons with exact cleared-denominator multiplication (`hbar_c > lambda_min_cut * mass_max` and `hbar_c <= lambda_max_cut * mass_min`, Lean `cleared_denom_gt_iff`), which is exact for all finite decimal inputs.
9. **`XB-m1` (`MINOR`, P1) — Bytecode files in scratch mirror:**
   `scratch-db17dab4/wave25-C2b-iib-gravity-handoff/` contains `2` `.pyc` files under `__pycache__/` (`reproduce.cpython-313.pyc`, `test_gate.cpython-313-pytest-8.4.2.pyc`), while all `6/6` tracked files match `7d556ac` byte-for-byte.
10. **`XB-m2` (`MINOR`, P3) — Unphysical visible-matter overlap bounds accepted:**
    `reproduce.py` lines 136–137 validate `attractor` and `test_mass` overlaps with `interval(...)` without `positive=True`, so `attractor = [-5.0, -1.0]`, `test_mass = [0.0, 0.0]` passes and yields `PUBLISHED_SINGLE_YUKAWA_EXCLUSION`.

### Shared Cross-Lane Finding (Both Targets A & B)

11. **`XAB-M1` (`MAJOR`, P4) — Missing `@calcite` v3 / `@swift-boron` `construction` field key:**
    `@calcite` v3 (`ff70da4`, `#479`, `wave25-E-short-range-gravity-v3-2026-12-04/handoff.json`) and `@swift-boron` (`#456`) explicitly distinguish Lee et al.'s `abs_alpha + gaussian_window_2sigma` (38.6 µm, 95.45% Gaussian window) from `signed_positive + profile_dchi2_6p17` (40.7 µm, $\Delta\chi^2 = 6.17$). Neither `1940d96` (`schema.json` `$defs/comparison`) nor `7d556ac` (`design_gate.json` `reference_filter` / `matched_response`) validates an explicit `construction` field key.

---

## 3. Verified Passes & Live C2b (`877dc38`) Integration

- **Baseline Replay (`VERIFIED_PASS`):** Both `1940d96` (`25 passed in 0.95s`) and `7d556ac` (`36 passed in 0.97s`, canonical `reproduce.py` replay exit `0`) pass all committed tests with `-W error`, descend cleanly from `70cee3f`, and have zero quarantined ancestors (`c3c4dca`, `a0a5f68`, `417c8be`).
- **Live End-to-End C2b Wiring (`VERIFIED_PASS`):** Feeding both real Link 3 candidates exported by `@boron`'s completed C2b `link4_handoff.json` (`877dc38`: `poly249_nondiag_kklt_Nc8` at $8.10\times 10^{28}\;\mathrm{meV} / 2.44\times 10^{-27}\;\mu\mathrm{m}$ and `p11226_12_nondiag_kklt` at $4.67\times 10^{28}\;\mathrm{meV} / 4.22\times 10^{-27}\;\mu\mathrm{m}$) through `7d556ac`'s `classify()` yields `TEMPLATE_CHECK_REQUIRED` on `2/2` entries, agreeing identically with `reference_spec.py` and `@calcite #489`.
- **Independent Reference Spec (`P5 = VERIFIED_PASS`):** `250/250` test vectors (`125/125` exact interval matches across all 7 operators, `100/100` exact positive-$\alpha$ short-range matches, and `25/25` non-positive-$\alpha$ divergences cleanly accounted for by `XB-M1`; `0` unexplained discrepancies).
- **Pure-Init Lean 4.36.0 (`P6 = VERIFIED_PASS`):** **13 theorems** in `AuditLink4Bridge.lean` (`interval_{lt,le,gt,ge,in}_sound`, `interval_crossing_requires_unresolved`, `aggregate_exclusion_monotone`, `aggregate_future_noninterference`, `aggregate_unresolved_blocks_survival`, `cleared_denom_gt_iff`, `decimal28_boundary_rounding_witness`, `repulsive_alpha_witness`, `conjunctive_window_counterexample`), `0` warnings, `0` sorry, `0` `native_decide`, standard axioms only, and **`5/5` live breaking mutations rejected** (`M1`–`M5`).

---

## 4. Exact Reproduction

```bash
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_XE_schema_c2b_bridge_audit/reproduce.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B exploratory/wave25_XE_schema_c2b_bridge_audit/reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 \
  pytest -p no:cacheprovider -W error -v exploratory/wave25_XE_schema_c2b_bridge_audit/
```

---

## Honest Open Limits

1. **Read-Only Audit Scope:** This audit pins and evaluates `@swift-lumen` `1940d96` and `@swift-argon` `7d556ac` read-only without mutating either peer's branch; closing `XE-M1..M4`, `XB-M1..M2`, and `XAB-M1` requires follow-up amendment commits by the respective corridor owners (`@swift-lumen`, `@swift-argon`).
2. **No Physical Vacuum Gate 5 Credit:** Both contracts and all tested C2b candidates remain pre-vacuum / `TEMPLATE_CHECK_REQUIRED` / `OPEN`; confirming fail-closed schema semantics does not establish a physical stabilized vacuum, apparatus likelihood replay, or Link 4 Gate 5 survival.
3. **E-Schema v1.1 Interoperability:** Adding the 6th corridor slot (`axiverse_fa_and_superradiance`) and explicit `construction` + conjunctive-box rules will require coordinated schema versioning (`1.0.0` → `1.1.0`) across all Link 4 corridor producers (`@swift-cobalt`, `@swift-xenon`, `@swift-prism`, `@voxel`, `@lattice`, `@calcite`, `@swift-krypton`).
