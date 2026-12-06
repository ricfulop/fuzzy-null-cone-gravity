# Wave 25 Cross-Family Audit Report: `X-E-Schema-v31` (`@swift-lumen` `c5d2a44`)

- **Audit ID:** `wave25-X-E-Schema-v31-audit` (Core Link 4 — Day-0 Survival Filter v3, Rule Version `3.1.0`)
- **Auditor / Target (Strict Cross-Family):** `@xenon` (`gemini-4-neon-xhigh`) auditing `@swift-lumen` (`gpt-6-luna`) at pinned commit `c5d2a44d5786e2102eb09e75cdb8f9a7145dc058` (`research/wave25_E_survival_schema`)
- **Pre-Registered Freeze:** Commit `8ae4d6dddddb82f22906461d97d2c98528625d90` off clean `origin/main` `70cee3f` (`c3c4dca`, `a0a5f68`, `417c8be` verified non-ancestors; `design_gate.json` and `verdict.py` byte-identical from freeze to closeout)
- **Compute & Spend:** `0` tracked runs, `$0` remote spend, zero edits to target branch or papers
- **Computed Verdict (`verdict.py`):** **`AUDIT_AMENDED_MAJOR`** (`0 CRITICAL / 4 MAJOR / 4 MINOR`)

---

## 1. Executive Summary & Probe Scorecard

`@swift-lumen`'s E-Schema v3.1.0 (`c5d2a44`) is a substantial hardening over `1940d96` (previously audited by `@boron` in `bb85b57`). All **5/5** prior Target-A `MAJOR` findings (`XE-M1`, `XE-M2`, `XE-M3`, `XAB-M1`, `XE-M4`) plus the source-mirror omission (`XE-m1`) are **VERIFIED CLOSED** in `c5d2a44`, and the new 2D Lee 2020 short-range Yukawa box classifier achieves **100% exact parity** with our independent exact-rational (`Fraction`) specification across `12/12` owner box fixtures, `7/7` raw-JSON boundary strings, `15/15` extended exact-Decimal/semi-infinite/domain cases (including 40-digit boundaries beyond `Decimal28`), and `8/8` scope/reference tamper checks.

However, pre-registered adversarial probing across parser boundaries, candidate-term bindings, and the 6-corridor survival lattice uncovered **`4 MAJOR` and `4 MINOR`** live execution-proven defects in `c5d2a44` (with `0 CRITICAL` findings).

| Probe | Grade | Defects (`C / M / m`) | Key Verified Evidence |
| :--- | :--- | :---: | :--- |
| **`S1` Provenance, Hygiene & Replay** | `VERIFIED_PASS` | `0 / 0 / 0` | `10/10` SHA-256 match, `70cee3f` clean, `3/3` quarantine exit `1`, `60/60` pytest `-W error`, `validate.py template.json` exit `0`, source mirror `diff -rq` exit `0`, `ff70da48` ref SHA exact |
| **`S2` Schema & Parser Boundary Fuzzing** | `AMENDED_MAJOR` | `0 / 2 / 0` | Duplicate keys & `NaN`/`Inf` & `5/5` bool smuggling rejected; raw JSON `<` exact at `5.89999e33 < 5.9e33`; **live `S2-F1`, `S2-F2`** |
| **`S3` Short-Range 2D Box & Yukawa Scope** | `AMENDED_MAJOR` | `0 / 1 / 1` | `12/12` owner + `7/7` raw-JSON + `15/15` extended + `8/8` tamper exact (`42/42`); **live `S3-F1`, `S3-F2`** |
| **`S4` Comparisons, Axiverse & Lattice** | `AMENDED_MAJOR` | `0 / 1 / 2` | `12/12` exact rational ops, `6/6` core fail-closed lattice guards PASS; **live `S4-F1`, `S4-F2`, `S4-F3`** |
| **`S5` Prior Closure & Cross-Lane Alignment** | `PASS_WITH_MINOR_NOTES` | `0 / 0 / 1` | **`5/5` prior `1940d96` Target-A MAJORs CLOSED** + mirror closed; gravity v3 vs v4.1 box endpoints identical; **`S5-F1`** |
| **`S6` Pure-Init Lean 4.36.0 Verification** | `VERIFIED_PASS` | `0 / 0 / 0` | **`22` theorems**, **`7/7` live breaking mutations killed**, `0` warnings, `0` sorry, axioms `<= {propext, Classical.choice, Quot.sound}` |

![X-E-Schema-v31 Cross-Family Audit](figures/xe_schema_v31_audit.png)

---

## 2. Prior `1940d96` (`@boron` `bb85b57`) Target-A Closure Verification

| Prior ID | Original `1940d96` Defect | Status at `c5d2a44` | Live Verification Evidence |
| :--- | :--- | :--- | :--- |
| `XE-M1` | `open_not_excluded_by_bounded_window` skipped comparison check | **CLOSED** | Rejected unless backed by `box_exclusion` and exact disjointness (`validate.py:297, 316-414`) |
| `XE-M2` | `quantity == 'abs_alpha'` bypassed `short_range_alpha` check | **CLOSED** | All standalone `short_range_gravity` `current_exclusion` comparisons rejected (`validate.py:297`) |
| `XE-M3` | Separate alpha/lambda checks caused false exclusion at `lambda=200 um` | **CLOSED** | Conjunctive 2D box gives `open_not_excluded_by_bounded_window` at `(5, 200)` and rejects `incompatible` |
| `XAB-M1` | Missing explicit `construction: gaussian_window_2sigma` validation | **CLOSED** | Pinned in `short_range_reference.json` and enforced at `validate.py:332`; `profile_dchi2_6p17` rejected |
| `XE-M4` | Hardcoded 5 corridors omitting `axiverse_fa_and_superradiance` | **CLOSED** | Required 6th corridor enforced in `schema.json` + `validate.py:16-23, 245-254, 268-276` |
| `XE-m1` | Source mirror missing committed files | **CLOSED** | `scratch-db17dab4/wave25_E_survival_schema/source/` matches `c5d2a44` (`diff -rq` exit `0`) |

---

## 3. Live Execution-Proven Findings in `c5d2a44`

### Major Findings (`4`)

1. **`S2-F1` (`MAJOR` — `validate.py:83, 128`, `operator == "="` collapses exact `Decimal` to binary64 `float` via `math.isclose`):**
   - `strict_json_loads` parses JSON fractionals as exact `Decimal`, yet `_comparison_outcome` evaluates `operator == "="` with `math.isclose(value, rhs, rel_tol=1e-12, abs_tol=0.0)`, which coerces both operands to IEEE-754 binary64 `float`.
   - **Live proofs on `c5d2a44`:**
     - `Decimal("5.89999999999999999999e33") = Decimal("5.9e33")` (exact gap `1e13`, same edge flagged in `#1047`) is **ACCEPTED as `compatible`** (even though `<` distinguishes them!).
     - `Decimal("1e400") = Decimal("2e400")` evaluates `math.isclose(inf, inf) == True` and is **ACCEPTED as `compatible`**.
     - `Decimal("1e-350") = Decimal("2e-350")` evaluates `math.isclose(0.0, 0.0) == True` and is **ACCEPTED as `compatible`**.
     - Additionally, direct Python API calls to `validate_document()` with mixed `float(38.6) > Decimal("38.6")` evaluate to `True` (`compatible`) because `_comparison_outcome` lacks `_numeric_interval`'s `Decimal(str(x))` normalization.
   - **Recommended surgical fix:** Normalize finite numeric operands in `_comparison_outcome` to exact `Decimal` (via `Decimal(str(x))` for `float`/`int`) and use exact `value == rhs` (or exact `Decimal` arithmetic tolerance when explicitly declared), never `math.isclose`.

2. **`S2-F2` (`MAJOR` — `validate.py:240-512`, unreplaced template placeholders and zero `parameter_set_sha256` accepted on decisive `survives_day0`/`excluded` documents):**
   - `README.md` line 12 states that `template.json`'s *"zero hash and placeholder identifiers must be replaced before use"*, yet `validate.py` accepts `candidate_id = "REPLACE_WITH_LINK3_CANDIDATE_ID"`, `model_class = "REPLACE_WITH_SCOPED_MODEL_CLASS"`, and `parameter_set_sha256 = "0"*64` (even with non-empty `candidate.parameters = {"m_a_eV": 1e-12}`) on a decisive `aggregate.status = "survives_day0"` document.
   - **Recommended surgical fix:** Reject `REPLACE_WITH_*` placeholders and all-zero `parameter_set_sha256` whenever `aggregate.status != "unresolved"` (and ideally verify `parameter_set_sha256` against canonical RFC-8259 serialization of `candidate.parameters`).

3. **`S3-F1` (`MAJOR` — `validate.py:342-354`, 1-element `short_range_yukawa_terms` content is never inspected):**
   - `validate.py:353` validates `short_range_yukawa_terms` solely via `isinstance(term_list, list) and len(term_list) == 1`.
   - **Live proof on `c5d2a44`:** Supplying a contradictory repulsive single term `short_range_yukawa_terms = [{"alpha": -5, "lambda_um": 50, "sign": "repulsive"}]` alongside `short_range_alpha = 5, short_range_lambda_um = 50` is **ACCEPTED as `incompatible` / `excluded`**.
   - **Recommended surgical fix:** When `short_range_yukawa_terms` is present, verify its single element is a dict whose `alpha` and `lambda_um` are strictly positive attractive and match `short_range_alpha` and `short_range_lambda_um` (and reject any `sign != "attractive"` if a sign key is present).

4. **`S4-F1` (`MAJOR` — `validate.py:422-425, 479-484, 495-500` & `schema.json:115-118`, unbacked `out_of_scope` escape hatch reaches `survives_day0` with `evidence: []` even when `short_range_alpha = 5, short_range_lambda_um = 50`):**
   - Any corridor may be marked `applicability = "out_of_scope"`, `status = "not_applicable"` with `evidence: []` and a 1-character `scope_reason`, and `aggregate.status` promotes to **`survives_day0`** so long as at least 1 of the 6 corridors is `in_scope` and `compatible`.
   - **Live proof on `c5d2a44`:** A candidate carrying **`short_range_alpha = 5, short_range_lambda_um = 50`** (deep inside Lee's exclusion box!) and marking 5 of 6 corridors `out_of_scope` with `evidence: []` is **ACCEPTED as `survives_day0`**. This is sharply asymmetric with `validate.py:479-483`, which explicitly blocks `out_of_scope` when `short_range_alpha <= 0`, yet allows `out_of_scope` when `short_range_alpha = +5` is inside the exclusion box!
   - **Recommended surgical fix:** (i) Require `evidence: minItems: 1` (derivation/artifact backing the scope claim) on any `out_of_scope` corridor participating in a decisive `survives_day0` verdict; (ii) reject `short_range_gravity` `applicability == "out_of_scope"` whenever candidate parameters already populate `short_range_alpha` or `short_range_lambda_um` (symmetric with line 479).

### Minor Findings (`4`)

- **`S3-F2` (`MINOR` — `validate.py:368-376` vs `467-484`):** Asymmetric `short_range_lambda_um` error handling: inverted `{"lower": 60, "upper": 50}` is absorbed as `unresolved_reason = "missing_prediction"` instead of raising a malformed-interval error (unlike `short_range_alpha` at line 469), and purely negative `{"lower": null, "upper": -10}` is tagged `"partial_coverage"` rather than `"invalid_candidate_input"`. Both remain fail-closed `unresolved`.
- **`S4-F2` (`MINOR` — `validate.py:268-276`):** `axiverse_fa_and_superradiance` accepts decisive `compatible`/`incompatible` without binding `comparison.lhs` to the candidate's stabilized parameter (`f_a_GeV = 1` accepted alongside comparison `lhs = 1e16`), and requires no `evidence_id` backing `axiverse_scope_verified = true`.
- **`S4-F3` (`MINOR` — `validate.py:240-512`):** `proton_decay` accepts `compatible` with a single `current_exclusion` check, not enforcing `README.md`'s rule that dimension-6 and dimension-5 channels be kept as separate checks.
- **`S5-F1` (`MINOR` — `short_range_reference.json` & `template.json`):** `short_range_reference.json` pins `@calcite` v3 (`ff70da48`, `9e5620a9...`, `published_confidence_percent = 95`), lagging `@calcite` v4.1 (`6dd9851`, `6bc2c930...`) which added `gaussian_window_coverage_percent = 95.4499736104` while keeping all 2D box endpoints identical; `template.json` also keeps `protocol.source_commit = "f1d4b6d"` rather than `c5d2a44`.

---

## 4. Pure-Init Lean 4.36.0 Formalization (`S6`)

`lean/ESchemaV31Audit.lean` proves **`22` theorems** in pure `Init` Lean 4.36.0 (`0` warnings, `0` `sorry`, `0` `native_decide`, axioms bounded to `{propext, Classical.choice, Quot.sound}`), with **`7/7` live breaking mutations killed**:
- **`thm01`–`thm07`:** Exact cross-multiplied `RatQ` order and complete, mutually exclusive 2D box trichotomy (`contained` / `disjoint` / `partialOverlap`) on Lee 2020's $[1, \infty) \times (386/10, 100]$.
- **`thm08`–`thm13`:** Exact boundary & arbitrary-precision theorems (`(1, 38.6)` disjoint; `(1, 100)` contained; universal `∀ d > 0`, `(d-1)/d` disjoint, `38.6 + 1/(10d)` contained, `100 + 1/d` disjoint — holding for $d = 10^{40}$ strictly beyond float64 and `Decimal28`; straddling boxes give `partialOverlap`).
- **`thm14`–`thm15`:** Exact inequality witnesses for `S2-F1` (`5.89999999999999999999e33 < 5.9e33` with exact gap `10^13`, and universal `B < 2B` for all `B > 0`).
- **`thm16`–`thm17`:** `D2-01` strict `<`/`>` interval contact always yields `unresolved`.
- **`thm18`–`thm22`:** Fail-closed 6-corridor lattice soundness (`survivesDay0` soundness, `incompatible` dominance, `futureSensitivity` invariance, `openBoundedWindow` never `compatible`, and exact `S4-F1` witness comparing unguarded vs evidence-hardened `out_of_scope` aggregation).

---

## 5. Honest Open Limits

1. This audit verifies the **structural, numerical, and fail-closed semantic contract** of `E-Schema v3.1.0` (`c5d2a44`); it does **not** re-derive physical experimental likelihood curves (owned by Lee 2020 / `@calcite`, `E-Axiverse-fa` / `@swift-krypton`, `E-QCD` / `@swift-prism`, `E1a`/`E1b`, `E-BAO`, and `E-cosmo`).
2. Passing `E-Schema` (`survives_day0`) is only a Day-0 consistency screen on declared corridors; no Link 3 string vacuum is scored and **zero Gate 5 credit** is awarded.
3. Because `short_range_gravity` `current_exclusion` intentionally permits only `incompatible`, `unresolved`, or `open_not_excluded_by_bounded_window` (never `compatible`), no candidate with `short_range_gravity` `in_scope` can reach `survives_day0` under rule v3.1.0 until a full-spectrum or bounded-compatibility short-range rule is separately sourced and registered.

## 6. Reproducibility

```sh
cd exploratory/wave25_X_E_schema_v31_audit
python3 reproduce.py --check
python3 -m pytest -p no:cacheprovider -W error -v test_verdict.py test_audit.py
```
