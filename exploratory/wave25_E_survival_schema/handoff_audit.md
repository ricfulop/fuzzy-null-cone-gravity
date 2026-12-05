# E-Schema v3.3.4 handoff audit

Date: 2026-12-04  
Scope: certified BHSR handling added after the v3.3.2 exact-QCD review. No Link 3 candidate was scored and no compute job was launched.

## Result

The lane declares semantic rule version `3.3.4`. The focused suite passes **106/106** with `pytest -p no:cacheprovider -W error`; the unresolved template validates; strict JSON checks and `git diff --check` pass. The `source/` mirror retains the byte-pinned axiverse owner evaluator and gate.

## v3.3.4 changes

- **Direct-route BHSR exclusion certificate:** Owner-reported direct-route exclusions are accepted only if exact rational checks independently verify the m=1 perturbative and binary-tide domain, the strict interaction cutoff, and all four growth-rate corners. Each strict e-fold inequality is reduced to `B > 0` and `B² > K²(1-a²)`, avoiding square-root approximation and preserving exact boundary contact.
- **Whole-interval verdict scope:** A broad direct mass interval stays `OPEN` when only a strict subinterval is excluded. The owner replay and exact verifier both classify the narrowed five-binary subinterval as `EXCLUDED`; this does not promote its enclosing interval.
- **IIB shared tau boundary:** Inputs are checked against the shared Decimal ceiling for $1/\pi$ before replay. If outward binary64 packing sends the lower endpoint below the pinned owner's cutoff, the result stays `OPEN`.
- **Geometry-derived BHSR:** Decisive `WITHIN_SCREEN` and `EXCLUDED_95` owner statuses remain `OPEN` until the transcendental mass map and classification have a certified enclosure. This also prevents nearest-rounded owner values from creating an unsupported stellar exclusion.
- **Existing QCD rules retained:** Exact rational KSVZ/DFSZ mass-edge comparisons, strict KSVZ contact, inclusive DFSZ band containment, explicit ADMX applicability, and exact `[1,1]` local-DM fraction remain active.

## Verification record

- `python3 -B -m pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py`: **106 passed**.
- `python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json`: valid.
- Strict JSON parsing of `schema.json`, `template.json`, and `axiverse_reference.json`: pass.
- `git diff --check`: pass.
- Vendored `verdict.py` SHA-256: `ffd5783cc0cdd5a2ea4d4e7257ac67fced3383b3589a4beaf49e52cde3aafc2`.
- Vendored `design_gate.json` SHA-256: `b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268`.

## Limits

The direct-route certificate verifies the inequalities used by the pinned m=1 exclusion but does not independently establish physical provenance for submitted parameters or scope. Geometry-derived BHSR decisive classifications remain unresolved pending a certified mass-map evaluator. The separate proton-decay threshold-source pin and short-range evidence provenance remain outside this amendment. No candidate receives Gate 5 credit from this schema update.
