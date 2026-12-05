# E-Schema v3.3.0 handoff audit

Date: 2026-12-04  
Scope: implementation and regression review of `exploratory/wave25_E_survival_schema/` after the v3.1.0 audit. No Link 3 candidate was scored and no compute job was launched.

## Result

The lane now declares semantic rule version `3.3.0`. The focused suite passes **92/92** with `pytest -p no:cacheprovider -W error`; the unresolved template validates; `git diff --check` and strict JSON syntax checks pass. The scratch mirror under `source/` is synchronized from the lane source.

## Closed implementation gaps

- **Exact numeric comparisons:** strict JSON parsing preserves decimal lexemes as `Decimal`, and comparison operators no longer use float tolerances. Exact contacts on strict bounds remain unresolved. (See `validate.py` and `test_schema.py`.)
- **Short-range input consistency:** a supplied `short_range_yukawa_terms` value must be a one-element list with a mapping whose normalized alpha and wavelength intervals exactly match the scored candidate coordinates. Malformed, contradictory, repulsive, missing-coordinate, and high-precision boundary fixtures fail closed. Candidate-specific template evidence binds the candidate ID, recomputed parameter digest, model class/scope, template identity, and both coordinates. The 2D box rule preserves contained / straddling / disjoint outcomes; only containment can exclude.
- **Candidate identity and scope:** decisive aggregate statuses reject placeholder IDs and parameter digests that do not match the submitted parameters. An out-of-scope short-range or axiverse corridor cannot carry inputs for that corridor.
- **Axiverse owner replay:** the lane vendors the exact E-Axiverse-fa evaluator and gate bytes, checks their pinned SHA-256 values, then replays each applicable subcorridor from candidate inputs. It checks the owner's BHSR routes and `tau_a >= 1/pi` domain, QCD KSVZ/DFSZ class and applicable ADMX condition, and ULA's exact registered mass grid and nonnegative abundance. A submitted status cannot override the replayed result. Source pins and the status map are in `axiverse_reference.json`; the vendored source is in `source/axiverse_owner/`.
- **DUNE source wording:** the proton-decay audit keeps the DUNE `1.3e34 yr` / 90% CL projection assigned to `p -> K+ nubar`; `1.1e34 yr` is the distinct `n -> e- K+` projection, and `[8.7e33, 1.1e34] yr` is the truth-level `p -> e+ pi0` range. These DUNE values remain forecast sensitivities, separate from the observed Super-K limit.

## Verification record

- `python3 -m pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py`: **92 passed**.
- `python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json`: **valid**.
- `git diff --check`: **pass**.
- JSON parsing of `schema.json`, `template.json`, and `axiverse_reference.json`: **pass**.
- Vendored `verdict.py` SHA-256: `ffd5783cc0cdd5a2ea4d44e7257ac67fced3383b3589a4beaf49e52cde3aafc2`.
- Vendored `design_gate.json` SHA-256: `b01857af259bd12ed67b08492c5b3ba8b603afdcd0c855a3af1cff7559709268`.

## Limits

The validator checks schema consistency, exact submitted-input binding, and reproduction of the pinned E-Axiverse-fa rules. It does not independently establish the physical provenance of a model's parameters, the truth of a candidate's scope declaration, or the candidate's vacuum or full phenomenological viability. Those require review of the candidate evidence by the relevant physics owners. The board's earlier residual note on short-range apparatus evidence remains: a typed record and digest can bind submitted evidence to a profile, but a consumer must verify the evidence provenance and response before treating `excluded` as a physical exclusion. No candidate has received Gate 5 credit here.
