# E-Schema v3.3.18 handoff audit

Date: 2026-12-05
Scope: registry-wide placement and linkage checks for candidate axiverse screen evidence, plus strict placement of axiverse assessments. Order-independent reuse of the same fully bound current-exclusion record remains supported. No Link 3 candidate was scored and no compute job was launched.

## v3.3.18 change

- An attached BHSR mode ledger has no registered replay contract in this lane. For `survives_day0`, the validator recursively scans candidate parameters across arbitrary container key names for registered mass/coupling field aliases; it preserves the three registered scalar axiverse subcorridor records for owner replay while still scanning their nested containers. Detection covers singleton and mixed-schema rows, interval aliases, neutral `axions` collections, dict-of-dicts, and `tau_a`/instanton records, with mass and coupling fields normally required within the same row, except for D3-36's explicit parent-coupling-to-immediate-collection-row rule. It also checks each corridor evidence record's `identifier`, `locator`, and `claim` for BHSR/axion mode, spectrum, or ledger references, because the closed evidence schema represents artifacts by strings rather than embedded ledger objects. A separately replayed scalar exclusion retains precedence; an out-of-scope axiverse corridor does not bypass the aggregate guard. The field-shape scan does not use substring matching, so benign `axiverse_model` and `axion_note` metadata is not mistaken for a mode ledger. A future version can lift the cap after the spectrum format, completeness rule, and owner replay are pinned.
- Adversarial follow-up narrows the scalar-record exception to the exact raw paths `axiverse_subcorridors.{bhsr,qcd_cooling,ula_structure}` and keeps scanning their children, including list elements. Hyphenated, case-varied, nested, and list-shaped shadow paths receive no exception. The pair detector evaluates fields per row, recursively collecting nested key aliases within each row (including split parent/child coordinates), adds `tau_a`/instanton and `m_a_GeV` forms, and avoids combining unrelated mass-only and coupling-only rows. Strong axion-specific coupling fields remain detectable regardless of caller-supplied species labels, and a species label cannot suppress a weak pair once axion context is explicit. Owner ruling D3-34 pairs explicit axion-mass aliases other than generic `masses_eV` with the exact weak generic GeV aliases `coupling_GeV` and `couplings_GeV`; other weak coupling aliases such as `f_GeV` do not activate this special pairing rule. `masses_eV` remains a strong key for inherited nested scans but is excluded from that same-row pairing rule. Generic `mass_eV`/`masses_eV` pairs remain neutral absent other context. Weak generic pairs otherwise require axion context, an explicit mode key, or a same-row named mode ID (`mode_id`, `mode_index`, or `mode_number`); a bare `mode` field is not an ID because it can describe analysis settings. Generic row count alone does not distinguish a mode ledger from a scientific table. A matching `mode_<integer>` marker activates sibling rows only when its `id` matches and at least two siblings carry paired weak fields. Explicit ledger keys, columnar payloads, superradiance references, and digit-glued mode labels are covered. Evidence screening is corridor-aware: explicit BHSR/superradiance artifacts are checked across corridors, candidate multi-mode artifacts are checked in axiverse, and outside axiverse a peer-artifact axion survival assertion needs a numeric or spelled-out multi-mode count. Ordinary primary-literature BHSR Table 2, axion likelihood ledger, and axion-isocurvature mode/power-spectrum references remain valid absent that candidate signal. A spectrum note is exempt only when its exact content is `{"status":"single_scalar"}`; nested children and locator-valued status strings remain scanned. Ledger references also cap a compatible axiverse corridor at `unresolved`, even if the overall aggregate is unresolved. Untyped weak generic tables remain uninterpreted without axion/mode context; resolving whether such tables need a trusted neutral-data registry is an open contract decision. Regression cases are in `test_schema.py`.
- The nested-row follow-up normalizes wrapper names and retains every original child value. It scans paired `mass`/`masses` and `coupling`/`couplings` dict-or-list wrappers, and scans a one-sided wrapper when the same row also has a registered field key. This catches strong aliases hidden in mixed wrapper/scalar rows while leaving a one-sided mass-only wrapper and unrelated summary-named children accepted. Case and hyphen variants, and populated/empty aliases in either insertion order, are treated consistently. The direct-field guard remains for ordinary recursive scans to prevent pooling owner subcorridors.
- Independent cross-family audit of `aa23d146` passed the isolated lane suite **249/249** (`18.79s`, `-B -p no:cacheprovider -W error`) and all **9/9** wrapper probes, with six changed-file mirror matches, strict JSON checks, and banned-token checks clean. Probe controls reject case variants, singular/plural wrappers, list wrappers, and duplicate-key order variants while accepting summary-named children and the neutral `mode: 72` table. No tracked run was launched; this session's checks were static.
- Independent cross-family audit of `af8146bd` passed **252/252** tests (`14.75s`) and **10/10** scalar-wrapper probes. The later `a0107d07` adjustment classifies plural `couplings_GeV` as weak like singular `coupling_GeV`; independent cross-family audit then passed **254/254** tests (`20.90s`) and confirmed the neutral plural-pair accept plus axion-context reject controls.
- Non-null scalar leaves under `masses`, `coupling`, or `couplings` are weak aliases within the same row. They are rejected in explicit axion context, while neutral generic records remain accepted. D3-34 extends this boundary: an explicit axion-mass alias pairs with either generic coupling spelling even without a separate container context; generic `mass_eV`/`masses_eV` rows remain neutral.
- Peer replay of the one-sided wrapper extension on an `a0107d07` temporary copy passed **254/254** tests and rejected the three mixed strong/axion-context wrappers while preserving the neutral weak-pair and one-sided mass-only controls. Peer replay of the exact D3-34 local-exclusion variant, combined with the wrapper extension on a `b6dc61bd` temporary copy, passed **254/254** tests and focused probes. Those results predate D3-36's parent-to-row inheritance change; the later `3a510ba6` suite result and subsequent `348b0062` pin-only follow-up are recorded below.
- A weak-only parent propagates only its non-null normalized `coupling_GeV`/`couplings_GeV` or scalar `coupling`/`couplings` aliases across an immediate collection edge; unrelated parent mass fields are not copied into the child. Explicit axion or strong-field context retains the existing full-key inheritance path. The edge applies to list and dict collection values, but not note keys or arbitrary non-collection dictionaries. The `group` boundary stops both weak-only coupling inheritance and full axion/strong-field inheritance. Both orientations through list-valued `payload.group.records` remain accepted, including when a list-valued `records` ancestor precedes `group`; a parent `f_pert_GeV` likewise does not pass through `group` to a child mass. Note keys do not receive inherited parent coupling through that key. Beneath a non-root scanned object such as `payload`, note contents remain subject to the enclosing row's recursive scan, so an explicit `m_a_eV` there can reject. At the candidate-parameter root, however, only direct keys are checked: a root coupling plus a mass alias under a non-collection child can remain accepted. Null case variants cannot erase a populated coupling alias. A weak parent coupling paired with an explicit axion-mass alias in an immediate child row is detected, including when that mass is nested within the row.
- Review of `a72089b7` found the metadata regression and null-alias collision described in #6820/#6837/#6862. A temporary prototype was reported passing 254 tests and 17 focused probes (#6830); `3a510ba6` implements the weak-only collection gate with dict and list children. `348b0062` adds pins for both group orientations below a list row and the isolated neutral spectrum-note control. An isolated full-suite replay of exact commit `348b0062` later passed 282/282 (#7110/#7122).
- Cross-family suite replay of `fad78574` reported **270 passed, 1 failed**; the sole failure was the owner/metadata acceptance fixture, while all 17 then-new regression pins passed (#6905/#6910). A combined temporary prototype was reported at 271/271 (#6910). An isolated cross-family replay of `3a510ba6` then passed **279/279** tests (#7020), with independent probes confirming both weak and strong inheritance stop at arbitrary `group` keys (#7033/#7051). The later full-suite replay of exact `348b0062` passed 282/282 (#7110/#7122), covering its three added test cases.
- Supplied wavelength intervals now reject either non-positive endpoint before the partial-coverage branch. A positive one-sided interval remains partial coverage; an all-null interval remains missing prediction.
- No tracked run or pytest was launched in this documentation-only follow-up. Cross-family reviews report 279/279 on `3a510ba6` and 282/282 on exact `348b0062`. This pass records the strong/weak grouping boundary, the note-key, root-scope, and camelCase limits, and the external suite status; it checks diff hygiene, TSV shape, and mirror consistency.

## v3.3.17 change

- Decisive aggregates reject placeholder `candidate_id`, `model_class`, and template `class_scope` values, including leading-space `REPLACE_WITH_` candidate IDs. Out-of-scope corridor rows in a decisive aggregate require at least one evidence record.
- A single-Yukawa term requires both scored coordinates and permits only `alpha`, `lambda_um`, and the optional `sign` / `sign_convention` fields. Supplied malformed `short_range_lambda_um` values (inverted intervals, booleans, extra-key interval objects, and lists) are rejected; absent, null, and valid open intervals keep their existing unresolved handling.
- `applicable: false` axiverse records may contain only `applicable`, `status`, and `scope_reason`. Because applicability is not derived from a pinned candidate profile, any such row caps an otherwise all-surviving axiverse assessment at `unresolved`; a separately replayed exclusion can still determine `incompatible`. This closes the nested applicability promotion without asserting that the declared scope is physically verified.
- Added regressions for each reported placeholder, term-shape, out-of-scope evidence, malformed-wavelength, and nested-applicability case. The isolated suite passed **183/183** in `13.82s` with `-W error`; template validation, strict JSON parsing of four contract/reference files, and `git diff --check` passed. No compute job was launched.

## v3.3.16 change

- Every `candidate_axiverse_screen` record in a corridor evidence registry must be linked by a check, and such records may be stored or linked only in `axiverse_fa_and_superradiance`. The current-exclusion assessment must bind each linked record to the candidate and its declared subcorridor; future-sensitivity checks may reuse only that same record after current-anchor validation.
- An `axiverse_assessment` is rejected on every check except `axiverse_fa_and_superradiance` / `current_exclusion`, including future-sensitivity and foreign-corridor checks. A linked screen still triggers assessment validation if either or both assessment containers are missing.
- Added regression coverage for legacy and exact registry records, unlinked records, foreign-corridor references, misplaced assessments, absent containers, and valid same-record future reuse in either check order. No compute job was launched.
- Verification: isolated `python3 -B -m pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py` passed **164/164** in `23.03s`; template validation, strict JSON decoding of four contract/reference files, and `git diff --check` passed.

## v3.3.15 change (prior)

- Dispatch every check-linked `candidate_axiverse_screen` evidence record, not only records marked with the exact method or witness list. Each linked record must have a valid subcorridor and match that subcorridor's `evidence_id`; all supplied subcorridor evidence IDs receive candidate, digest, pin, status, scope, and claim binding.
- Such records may be linked only from the axiverse corridor. A current-exclusion check must validate the binding before future-sensitivity checks may reuse the same record; future-only or substituted records reject. Evidence-free exact `OPEN` remains valid only when no candidate screen record is linked. No tests were run for v3.3.15.

## Prior v3.3.14 and earlier changes

### v3.3.14 change

- The axiverse current-exclusion check anchors each exact BHSR record; its assessment is prevalidated before scanning checks, so future-sensitivity checks may reuse that same record regardless of document order. v3.3.15 broadens this binding and reuse rule to legacy candidate-screen records.
- An exact `OPEN` may omit typed evidence only when no exact BHSR evidence is linked by any check.

## Prior v3.3.13 and earlier changes

### v3.3.13 change

- Exact direct-BHSR evidence referenced by any check was initially reserved to the axiverse current-exclusion check; v3.3.14 allows same-record reuse by future checks after current-anchor prevalidation.
- Exact `OPEN` without evidence remains valid only when no exact BHSR evidence is linked by any check. Exact evidence remains invalid on another corridor or when linked without a valid current anchor.

## Prior v3.3.12 and earlier changes

### v3.3.12 change

- Any exact direct-BHSR record linked from the corridor check must also be named by `bhsr.evidence_id`; the IDs must resolve to one matching record, and exact metadata on another subcorridor is rejected. v3.3.13 also triggers this validation when exact evidence appears in other checks or without assessment containers.
- An exact `OPEN` may omit evidence only when the check links no exact direct-BHSR evidence. Existing candidate digest, status-specific claim, method, scope, and witness checks continue to apply when evidence is linked.

## Prior v3.3.11 and earlier changes

### v3.3.11 change

- Linked exact direct-BHSR `OPEN` evidence must use the claim `Candidate-specific exact rational direct BHSR replay of the pinned owner rules returned OPEN.` The existing exclusion claim remains reserved for `EXCLUDED`; exact `OPEN` rows without an evidence ID remain valid. Any supplied evidence remains bound to candidate identity, parameter digest, pinned reference tuple, subcorridor, method, status, scope, and complete witness list; decisive results still require evidence.
- Migrating a tagged exact `OPEN` record requires updating the aggregate rule version and the outer evidence claim. The candidate parameter digest and typed evidence payload do not change.

## Prior v3.3.10 and earlier changes

### v3.3.10 change

- Correctly replayed exact direct-BHSR `OPEN` rows may omit typed evidence. If an evidence ID is supplied, the referenced record must be linked from the check and bind the candidate ID, parameter digest, pinned reference tuple, subcorridor, method, status, scope, claim, and complete witness list. v3.3.11 adds status-specific claim text.
- Exact method/witness validation remains before the non-applicable early exit, and the strict helper applicability/scope guard remains in force.

## Prior v3.3.9 and earlier changes

### v3.3.9 change

- Method and witness-field consistency checks now run before the non-applicable early exit, so non-applicable rows cannot carry an exact or unsupported method or an untagged witness list.
- Tagged direct-BHSR records, including `OPEN`, were required to carry typed candidate evidence bound to candidate ID, parameter digest, pinned reference tuple, method, status, scope, and the complete witness list. v3.3.10 relaxes only the evidence-presence requirement for `OPEN`; it retains full validation when evidence is supplied and for all decisive results. The witness list is recomputed from every conservative pinned catalog entry.
- The v3.3.7 helper scope guard remains in force.

## Prior v3.3.8 and earlier changes

Version 3.3.8 required method-bound exact witness metadata and validated lists even on `OPEN` rows. Version 3.3.7 made the exact replay helper require literal `applicable: true` and `scope_verified is True`, preserving `applicable: false` as `NOT_APPLICABLE` and mapping malformed applicability or unverified scope to `OPEN`. Version 3.3.6 introduced the deterministic named witness list in candidate parameters and typed evidence.

- Exact direct-BHSR replay now evaluates every conservative catalog entry independently and produces a deterministic named witness list.
- Decisive candidate data and typed evidence must carry the same complete, duplicate-free `exact_excluding_bhs` list under `exact_rational_direct_bhsr_v1`; omission, duplication, a role mismatch, or an unsupported name leaves the result open. The list is covered by the candidate parameter digest.
- The legacy pinned-owner path remains the default when the method field is absent. The exact method is restricted to direct BHSR and returns only `EXCLUDED` or `OPEN`.
- The design gate and byte-pinned owner files are unchanged. No tests were run for v3.3.6; v3.3.4 test results below are historical.

## Prior v3.3.5 change

Version 3.3.5 introduced an explicitly tagged exact-rational direct-BHSR path and distinct evidence claim. That version did not yet carry the exact named witness list and was not test-run.

## Prior v3.3.4 changes and verification

The lane previously declared semantic rule version `3.3.4`. At that revision, the focused suite passed **106/106** with `pytest -p no:cacheprovider -W error`; the unresolved template validated; strict JSON checks and `git diff --check` passed. The `source/` mirror retained the byte-pinned axiverse owner evaluator and gate.

- **Direct-route BHSR exclusion certificate:** Owner-reported direct-route exclusions are accepted only if exact rational checks independently verify the m=1 perturbative and binary-tide domain, the strict interaction cutoff, and all four growth-rate corners. Each strict e-fold inequality is reduced to `B > 0` and `B² > K²(1-a²)`, avoiding square-root approximation and preserving exact boundary contact.
- **Whole-interval verdict scope:** A broad direct mass interval stays `OPEN` when only a strict subinterval is excluded. The owner replay and exact verifier both classify the narrowed five-binary subinterval as `EXCLUDED`; this does not promote its enclosing interval.
- **IIB shared tau boundary:** Inputs are checked against the shared Decimal ceiling for $1/\pi$ before replay. If outward binary64 packing sends the lower endpoint below the pinned owner's cutoff, the result stays `OPEN`.
- **Geometry-derived BHSR:** Decisive `WITHIN_SCREEN` and `EXCLUDED_95` owner statuses remain `OPEN` until the transcendental mass map and classification have a certified enclosure. This also prevents nearest-rounded owner values from creating an unsupported stellar exclusion.
- **Existing QCD rules retained:** Exact rational KSVZ/DFSZ mass-edge comparisons, strict KSVZ contact, inclusive DFSZ band containment, explicit ADMX applicability, and exact `[1,1]` local-DM fraction remain active.

## Historical v3.3.4 verification record

- `python3 -B -m pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py`: **106 passed**.
- `python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json`: valid.
- Strict JSON parsing of `schema.json`, `template.json`, and `axiverse_reference.json`: pass.
- `git diff --check`: pass.
- Vendored `verdict.py` SHA-256: `ffd5783cc0cdd5a2ea4d4e7257ac67fced3383b3589a4beaf49e52cde3aafc2`.
- Vendored `design_gate.json` SHA-256: `b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268`.

## Limits

The detector recognizes registered aliases, not arbitrary mass- or coupling-like field names. Weak generic pairs such as `mass_eV`/`masses_eV` with `coupling_GeV`/`couplings_GeV` remain accepted without axion or explicit mode context; the validator does not infer BHSR scope from those rows. An explicit axion-mass alias such as `m_a_eV` pairs with the exact generic coupling aliases `coupling_GeV` and `couplings_GeV` even without other context. Other weak coupling aliases such as `f_GeV` do not activate that special pairing rule. Generic plural `masses_eV` does not establish the same-row pairing, although it remains a strong key when inherited into nested collection scans. The bare `mode` key is not a mode identifier; use of `mode_id`, `mode_index`, or `mode_number` is recognized. `couplings_GeV` is weak like `coupling_GeV`, while registered `f_a`/`f_pert` forms retain the strong-coupling path. Scalar `masses`, `coupling`, and `couplings` are weak aliases within a row; container wrappers are scanned under case- and hyphen-normalized names. Non-null parent `coupling_GeV`/`couplings_GeV` values and scalar `coupling`/`couplings` values are inherited into immediate collection children, so a child row's explicit axion-mass alias cannot evade detection by splitting the pair across that boundary. This inheritance does not cross arbitrary non-collection dictionaries; `payload.group.records` remains accepted in either direction. In explicit axion context, the weak-pair and scalar-wrapper checks still apply, and caller-supplied species labels do not suppress them. At the candidate-parameter root, only direct keys are checked, so a root coupling plus a mass alias under a non-collection child can remain accepted. Under a nested enclosing row, recursive scanning can see explicit axion-mass fields inside note content even though the note receives no inherited parent coupling. Note-key inheritance is key-based: list-valued `spectrum_notes` with a lone `m_a_eV` can remain accepted. CamelCase keys such as `axionRows` are not split into axion tokens and can leave a parent-coupling/child-mass row undetected. The direct-route certificate verifies the inequalities used by the pinned m=1 exclusion but does not independently establish physical provenance for submitted parameters or scope. Geometry-derived BHSR decisive classifications remain unresolved pending a certified mass-map evaluator. The separate proton-decay threshold-source pin and short-range evidence provenance remain outside this amendment. No candidate receives Gate 5 credit from this schema update.
