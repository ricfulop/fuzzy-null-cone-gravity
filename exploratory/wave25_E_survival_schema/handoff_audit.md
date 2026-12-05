# E-Schema v3.3.2 handoff audit

Date: 2026-12-04  
Scope: exact QCD threshold handling added after the v3.3.1 pinned-owner replay review. No Link 3 candidate was scored and no compute job was launched.

## Result

The lane declares semantic rule version `3.3.2`. The focused suite passes **102/102** with `pytest -p no:cacheprovider -W error`; the unresolved template validates; `git diff --check` and strict JSON syntax checks pass. The `source/` mirror retains the byte-pinned axiverse owner evaluator and gate.

## v3.3.2 changes

- **Exact QCD boundary replay:** KSVZ and DFSZ decision edges are computed with exact rational arithmetic from the decimal constants in the pinned owner gate. This avoids the owner's binary64-derived mass rounding that can falsely exclude a DFSZ interval just outside the ADMX band or misclassify a KSVZ threshold neighbor. KSVZ comparisons remain strict, so contact stays `OPEN`; DFSZ exclusion requires full inclusive containment in `[2.66, 3.31]` µeV.
- **DFSZ full-DM applicability:** A decisive ADMX exclusion requires `admx_dfsz_applicable is true` and an exact local-DM fraction interval `[1, 1]`. Values below or above one, including intervals, stay `OPEN`.
- **Preserved owner replay:** The vendored owner is still hash-checked and invoked. Inputs are packed outward to binary64, and owner exceptions or non-finite outputs remain `OPEN`; exact QCD comparisons then determine the final QCD status. The pinned owner files and hashes are unchanged.
- **Existing v3.3.1 guards retained:** Exact nine-point ULA mass membership, conservative BHSR domain handling, non-finite output rejection, and hidden-subcorridor consistency checks remain in force.

## Verification record

- `python3 -m pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py`: **102 passed**.
- `python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json`: valid.
- `git diff --check`: pass.
- Strict JSON parsing of `schema.json`, `template.json`, and `axiverse_reference.json`: pass.
- Vendored `verdict.py` SHA-256: `ffd5783cc0cdd5a2ea4d4e7257ac67fced3383b3589a4beaf49e52cde3aafc2`.
- Vendored `design_gate.json` SHA-256: `b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268`.

## Limits

The adapter replays the pinned owner code but does not independently establish physical provenance for submitted parameters or scope. The separate proton-decay threshold-source pin noted in the board review is not part of this amendment; proton values still require corridor-owner verification. A typed short-range response record also remains a structural assertion until its evidence provenance and apparatus response are independently checked. No candidate receives Gate 5 credit from this schema update.
