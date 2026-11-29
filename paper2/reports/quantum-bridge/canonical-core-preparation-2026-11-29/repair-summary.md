# CANON-CORE-FIX1 Repair Summary

Focused B1–B4 repair of `spatial_canonical_core.py`, `test_spatial_canonical_core.py`, `README.md`, and `provenance.json` inside owned `artifacts/coordination/original-goals-sprint-2026-11-28/canonical-core-repair/`. The original `canonical-core-preparation/` files, frozen repository sources at `86b649c839e3b4351c31dd69878d548e63f999e2`, core $V/\chi$ formulas, nominal partition/stencil algebra, bitwise origin verification, `0..68` preflight, and existing caps remain unchanged.

## Repairs Applied

- **B1 (Authenticated whole-interior provider contract):**
  - Replaced duck-typed provider acceptance with exact class-identity authentication (`type(node) is ...`, rejecting subclasses and per-instance method shadowing) against the five pinned audited classes imported from inert existing modules: `GaussianExteriorTail`, `GaussianDivergenceTail`, `LocalizedExteriorTail`, `LocalizedDerivativeTail`, and recursive `SumProviders`.
  - `_validate_provider_contract` performs cycle-safe, depth-bounded (`<= 64`), pre-charged DFS traversal over `SumProviders.providers` validating common `radius`/`radius_exact`, strictly sorted unique `mode_keys`, exact aggregate child union, and recursive `provenance()["kind"]`.
  - Preserves the original `SumProviders` object, nesting, repeated non-cyclic leaf multiplicity, and binary64 `fsum` order (never flattening or rebuilding). Midpoint and $R^-$ probes remain strictly secondary runtime consistency diagnostics (`provider_interior_probes_are_secondary_diagnostics_only=True`).
  - Records `provider_contract_authentication` topology evidence and distinguishes top-level wrapper `provider_calls_made` (matching `WorkBudget.provider_calls`) from recursive `provider_leaf_calls_dispatched` (accounting for `SumProviders.response_error_bounds` central+bound fan-out) without claiming provider-internal op or heap bounds.
- **B2 (Corrected future real-field comparison gate):**
  - Updated `plan["required_future_checks"]` (adding `w1_gradient_and_hessian_excluded=True`) and `README.md` so held-out public checks compare `W1.V[i].regular_jet(..., order=1)` and `W1.chi.regular_jet(..., order=1)` (value + first $s$-derivative, or converted radial value/first derivative) and `W1.jet(point, order=0)["value"]` ONLY, explicitly excluding `W1.jet(order>=1)` gradient/Hessian (which rely on `chi`'s ODE-derived second/third derivatives).
- **B3 (Pre-charged logical metadata, `source_limits`, and provider-error accounting):**
  - `_exact_metadata_tree` now guards cycles/depth and pre-charges logical `work.ops` and `work.store` before converting/allocating containers and leaves (including `ops(2), store(1)` for float-to-Fraction conversions).
  - `_capture_scalar_field` validates `isinstance(spec.source_limits, Mapping)`, mode-subset keys (`key=repr` safe), and per-mode mapping values, then pre-charges `work.ops(1 + 3*n)` and `work.store(1 + 3*n)` before trace conversion/insertion.
  - Pre-charges `work.ops` and `work.store(4)` before constructing `provider_error_bounds_map[mode]` on both provider-covered and zero-record modes, and explicitly states `accounting_convention` in `work.snapshot()` as logical accounting rather than heap measurement.
  - Corrected the 5-line comment drift at the higher origin formula (`spherical_york_reference.py:495 & spherical_green_reference.py:569`).
- **B4 (Verified provenance):**
  - Programmatically verified every Git `86b649c` blob/SHA256 (fixing `noncompact_first_response.py` SHA256 to `aacf659eb0e63ae28d80259a89adeac635b08dc454d3b3b540261fd9e8aa589d`), all owning document hashes, and the newly imported inert existing provider modules.

## Synthetic Verification & Remaining Unmeasured Scope

Under isolated Python `3.12.11 -I -B`, AST/compile/import-isolation checks, automated `provenance.json` pin verification, and all 12 stdlib-only manufactured synthetic tests pass (`test_01`–`test_07` preserved plus targeted discriminating regressions `test_08`–`test_12` covering nested `SumProviders` `fsum` order/multiplicity/cycles/DAG caps, interior-bubble rejection despite matching old probes, realistic partial-provider non-axisymmetric `chi` with `-0.0` origin check, nominal `V`/`chi`/`W1`-value match vs ODE `W1`-gradient divergence, and strict pre-charge spy tests on metadata, `source_limits`, and zero-record provider error bounds).

No real project modules were imported or executed. Real live `W1` capture, held-out public `V`/`chi` order-1 and `W1` value checks, actual Gaussian power support (degree-67 remains conditional), cap/wall/RSS adequacy, and all downstream quantities (`g_York`, `g_total`, `kappa`, `Ec`, `gram_square_energy`, `u4`, `independent_H6`, `four_graviton_amplitude`) remain unmeasured/unavailable.
