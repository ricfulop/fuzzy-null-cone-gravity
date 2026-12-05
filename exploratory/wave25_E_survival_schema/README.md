# Wave 25 Link 4 Day-0 survival filter contract

This lane defines the integration envelope for Link 4 observational corridors as a conservative Day-0 screen for Link 3 model candidates. It does not compute any observational threshold or endorse a candidate. Corridor owners retain responsibility for their physics, data release, model-class translation, assumptions, and validation.

## Files

- `design_gate.json` freezes the scope and acceptance rules before implementation.
- `schema.json` is the RFC-8259 JSON Schema Draft 2020-12 contract.
- `template.json` is deliberately unresolved; its zero hash and placeholder identifiers must be replaced before use.
- `validate.py` checks syntax, evidence references, the interpretation of comparison operators, and aggregate decision consistency.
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

Each numerical check records a comparison as the condition that must hold for compatibility. A compatible check must satisfy it; an incompatible check must fail it. Compatible or incompatible checks need at least one evidence identifier, and every evidence identifier on a check must resolve to a source record in that corridor.

For the required corridor set:

- `excluded` follows from any required, in-scope, evidence-backed incompatible check.
- `survives_day0` requires every required corridor to be compatible or justified as out of scope, with at least one required corridor in scope.
- `unresolved` is the fail-closed result whenever the other two conditions are not met.

The validator recomputes this result and rejects a contradictory aggregate field. A Day-0 survivor is only a candidate that passed these declared screens; it does not establish full phenomenological viability, a vacuum, or a complete theory.

## Validation

Run from the repository root:

```sh
pytest -p no:cacheprovider -W error exploratory/wave25_E_survival_schema/test_schema.py
python3 exploratory/wave25_E_survival_schema/validate.py exploratory/wave25_E_survival_schema/template.json
```
