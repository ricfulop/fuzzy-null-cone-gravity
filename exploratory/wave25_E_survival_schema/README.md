# Wave 25 Link 4 Day-0 survival filter contract

This lane defines the integration envelope for Link 4 observational corridors as a conservative Day-0 screen for Link 3 model candidates. It does not compute any observational threshold or endorse a candidate. Corridor owners retain responsibility for their physics, data release, model-class translation, assumptions, and validation.

## Files

- `design_gate.json` freezes the scope and acceptance rules before implementation.
- `schema.json` is the RFC-8259 JSON Schema Draft 2020-12 contract.
- `template.json` is deliberately unresolved; its zero hash and placeholder identifiers must be replaced before use.
- `validate.py` checks syntax, evidence references, labeled comparisons, interval outcomes, and aggregate decision consistency.
- `test_schema.py` contains synthetic fixtures and mutation tests. Synthetic thresholds are test-only and are not observational limits.

## Corridor slots

The contract has one slot for each of the five inverse-filter areas:

1. Proton decay, with dimension-6 and dimension-5 channels kept as separate checks.
2. Primordial tensor-to-scalar ratio and axion isocurvature.
3. Thermal axiverse contribution to $\Delta N_{\mathrm{eff}}$.
4. BAO and neutrino mass.
5. Short-range gravity.

The template records the current lane owners and marks each slot unresolved pending its evidence-backed handoff. It contains no threshold values.

## Decision rule

Each numerical check declares either `current_exclusion` or `future_sensitivity`. Every comparison names its physical quantity and threshold label; when a candidate value is supplied, its candidate label must match. This prevents applying an absolute-coupling bound to a signed-positive bound. The short-range lane requires the explicit `abs_alpha` or `signed_positive` label. Non-positive or sign-uncertain Yukawa strength remains unresolved for the attractive-template rule.

A candidate interval is compatible only when its full interval satisfies the comparison, incompatible only when its full interval violates it, and unresolved when it straddles the boundary. A current-exclusion comparison records the condition that must hold for compatibility. When a source threshold is known but the candidate prediction is absent, store the threshold as `rhs`, set `lhs` to `null`, cite its source, and keep the check unresolved. Future sensitivity checks use `projected_test_priority` or `beyond_projected_sensitivity`; neither status is a present-day exclusion. `open_not_excluded_by_bounded_window` records a rule that does not cover the full candidate region. Decided checks need evidence identifiers, and every identifier must resolve to a source record in that corridor.

For the required corridor set:

- `excluded` follows from any required, in-scope, evidence-backed incompatible current-exclusion check.
- `survives_day0` requires every required corridor to be compatible or justified as out of scope, with at least one required corridor in scope.
- `unresolved` is the fail-closed result whenever the other two conditions are not met.

Projected reach is recorded for planning and prioritization only. For example, a predicted lifetime below a future Hyper-K or DUNE sensitivity is not a current proton-decay exclusion. Likewise, `NO_EXCLUSION_FROM_THIS_RULE` maps to `open_not_excluded_by_bounded_window`, never to an allowed or compatible result. An in-scope corridor with no applicable current exclusion check remains unresolved.

The validator recomputes this result and rejects a contradictory aggregate field. A Day-0 survivor is only a candidate that passed these declared screens; it does not establish full phenomenological viability, a vacuum, or a complete theory.

## Validation

Run from the repository root:

```sh
pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py
python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json
```
