# E-Schema v3.3.1 handoff audit

Date: 2026-12-04  
Scope: conservative adapter hardening after the v3.3.0 corridor-owner replay review. No Link 3 candidate was scored and no compute job was launched.

## Result

The lane declares semantic rule version `3.3.1`. The focused suite passes **99/99** with `pytest -p no:cacheprovider -W error`; the unresolved template validates; `git diff --check` and strict JSON syntax checks pass. The scratch mirror under `source/` is synchronized from the lane source.

## v3.3.1 changes

- **Pinned-owner interval adaptation:** exact scalar or `{lower, upper}` inputs for the pinned binary64 evaluator are packed as outward-rounded endpoint pairs. Unsupported, inverted, partial, overflowed, or non-finite conversions return `OPEN`. The owner result is also rejected as `OPEN` if any nested numeric output is non-finite.
- **BHSR domain contact:** an exact Decimal `tau_a = 1/pi` remains `OPEN` when outward conversion falls below the pinned evaluator's binary64 domain boundary. Values safely above the owner's boundary replay normally.
- **DFSZ applicability:** `local_dm_fraction` is forwarded only when `admx_dfsz_applicable` is strictly `true`. A decisive DFSZ result requires a finite fraction interval whose lower endpoint is at least one; the owner's unsupported DFSZ cooling/survival path remains open.
- **ULA mass coverage:** the mass must be a degenerate interval exactly equal to one of the nine pinned Rogers Table 2 Decimal masses before conversion to the owner's scalar float API. Off-grid and non-degenerate intervals stay open; no interpolation or tolerance-based table matching is applied.
- **Hidden axiverse claims:** any candidate carrying `axiverse_subcorridors` triggers owner consistency checks even if the corridor row is marked unresolved or out of scope. Such labels cannot conceal a decisive owner subcorridor result.
- **Exact comparison regression:** added mixed float/Decimal, huge/tiny, degenerate interval, and low Decimal-context checks to preserve exact operator outcomes.

## Verification record

- `python3 -m pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py`: **99 passed**.
- `python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json`: valid.
- `git diff --check`: pass.
- Strict JSON parsing of `schema.json`, `template.json`, and `axiverse_reference.json`: pass.
- Vendored `verdict.py` SHA-256: `ffd5783cc0cdd5a2ea4d4e7257ac67fced3383b3589a4beaf49e52cde3aafc2`.
- Vendored `design_gate.json` SHA-256: `b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268`.

## Limits

The adapter replays the pinned owner code but does not independently establish physical provenance for submitted parameters or scope. The separate proton-decay threshold-source pin noted in the board review is not part of this amendment; proton values still require corridor-owner verification. A typed short-range response record also remains a structural assertion until its evidence provenance and apparatus response are independently checked. No candidate receives Gate 5 credit from this schema update.
