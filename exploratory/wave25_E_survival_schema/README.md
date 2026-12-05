# Wave 25 Link 4 Day-0 survival filter contract

This lane defines the integration envelope for Link 4 observational corridors as a conservative Day-0 screen for Link 3 model candidates. It does not compute any observational threshold or endorse a candidate. Corridor owners retain responsibility for their physics, data release, model-class translation, assumptions, and validation.

## Files

- `design_gate.json` freezes the scope and acceptance rules before implementation.
- `schema.json` is the RFC-8259 JSON Schema Draft 2020-12 contract. Version 3 uses an integer `schema_version`, retains the sixth axion-decay/superradiance slot, and applies rule version 3.1.0 for registered short-range construction, candidate-level template evidence, and stabilized axiverse inputs.
- `template.json` is deliberately unresolved; its zero hash and placeholder identifiers must be replaced before use.
- `validate.py` checks syntax, evidence references, labeled comparisons, interval outcomes, the short-range exclusion box, and aggregate decision consistency.
- `test_schema.py` contains synthetic fixtures and mutation tests. Synthetic thresholds are test-only and are not observational limits.
- `decisions.tsv` records post-freeze interface and scope amendments.
- `short_range_reference.json` pins the active Lee v3 single-Yukawa construction and its source-handoff SHA-256.
- `short_range_raw_json_fixtures.json` preserves the seven owner-provided exact-decimal boundary strings used by the validator regression suite.
- `short_range_box_fixtures.json` preserves the 12 owner-provided two-dimensional containment, partial-overlap, and disjointness cases.

## Corridor slots

The v3 contract has six required slots. The original five are frozen in `design_gate.json`; the sixth was added after the E-Axiverse-fa handoff made a candidate-specific requirement explicit:

1. Proton decay, with dimension-6 and dimension-5 channels kept as separate checks.
2. Primordial tensor-to-scalar ratio and axion isocurvature.
3. Thermal axiverse contribution to $\Delta N_{\mathrm{eff}}$.
4. Axion decay constant and superradiance.
5. BAO and neutrino mass.
6. Short-range gravity.

The template records the current lane owners and marks each slot unresolved pending its evidence-backed handoff. It contains no threshold values.

## Decision rule

Each numerical check declares either `current_exclusion` or `future_sensitivity`. Every comparison names its physical quantity and threshold label; when a candidate value is supplied, its candidate label must match. The implemented short-range exclusion box accepts only the `abs_alpha` likelihood with an attractive-positive candidate sign. Signed-positive contours require a separately sourced rule and remain unresolved in this contract. Non-positive or sign-uncertain Yukawa strength also remains unresolved for the attractive-template rule.

A candidate interval is compatible only when its full interval satisfies the comparison, incompatible only when its full interval violates it, and unresolved when it straddles a boundary. Exact contact with a strict `<` or `>` bound remains unresolved. Every unresolved check records an `unresolved_reason`. When a source threshold is known but the candidate prediction is absent, store the threshold as `rhs`, set `lhs` to `null`, cite its source, and keep the check unresolved. Future sensitivity checks use `projected_test_priority` or `beyond_projected_sensitivity`; neither status is a present-day exclusion. `open_not_excluded_by_bounded_window` records a rule that does not cover the full candidate region. Decided checks need evidence identifiers, and every identifier must resolve to a source record in that corridor.

Short-range gravity uses one conjunctive `box_exclusion` check. The candidate must declare an evidence-backed `single_attractive_yukawa` template with one term; an explicitly multi-term prediction or a missing template remains unresolved. The validator also matches construction, likelihood, sign scope, and endpoints against the pinned Lee v3 reference, and requires a candidate ID plus evidence ID for the apparatus/response match. It compares the full closed candidate rectangle in $(\alpha,\lambda)$ with $[1,\infty)\times(38.6,100]$ $\mu$m: containment is `incompatible`, partial overlap is `unresolved`, and disjointness is `open_not_excluded_by_bounded_window`. A wavelength interval with a non-positive lower endpoint is unresolved. Raw JSON decimals are preserved through this boundary comparison. Separate alpha and wavelength checks cannot be combined as independent exclusions.

The `axiverse_fa_and_superradiance` corridor cannot be decisive unless candidate parameters contain strict boolean `axiverse_scope_verified: true` and at least one supported stabilized pair: $(\tau_a,\text{instanton prefactor})$, $(m_a,f_{\rm pert})$, $(f_a,\text{is_qcd_axion}=true)$, or $(m_a,\Omega_a h^2)$. Missing, non-finite, non-positive, or unverified inputs keep the row unresolved.

For the required corridor set:

- `excluded` follows from any required, in-scope, evidence-backed incompatible current-exclusion check.
- `survives_day0` requires all six required corridors to be compatible or justified as out of scope, with at least one required corridor in scope. A corridor cannot be made optional to bypass a failed check.
- `unresolved` is the fail-closed result whenever the other two conditions are not met.

Projected reach is recorded for planning and prioritization only. For example, a predicted lifetime below a future Hyper-K or DUNE sensitivity is not a current proton-decay exclusion. Likewise, `NO_EXCLUSION_FROM_THIS_RULE` maps to `open_not_excluded_by_bounded_window`, never to an allowed or compatible result. An in-scope corridor with no applicable current exclusion check remains unresolved.

The validator recomputes this result and rejects a contradictory aggregate field. A Day-0 survivor is only a candidate that passed these declared screens; it does not establish full phenomenological viability, a vacuum, or a complete theory.

## Validation

Run from the repository root:

```sh
pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py
python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json
```
