# Wave 25 Link 4 Day-0 survival filter contract

This lane defines the integration envelope for Link 4 observational corridors as a conservative Day-0 screen for Link 3 model candidates. It does not derive observational thresholds or endorse a candidate. Corridor owners retain responsibility for their physics, data release, model-class translation, assumptions, and validation. For E-Axiverse-fa, the validator replays the pinned owner evaluator against the vendored, hash-checked source and gate.

## Files

- `design_gate.json` freezes the scope and acceptance rules before implementation.
- `schema.json` is the RFC-8259 JSON Schema Draft 2020-12 contract. Version 3 uses an integer `schema_version`, retains the sixth axion-decay/superradiance slot, and applies rule version 3.3.18 for exact numeric comparisons, typed single-term records, conservative replay through the pinned axiverse evaluator, rational QCD threshold decisions, and method-bound exact rational direct-route BHSR exclusions with named witnesses and strict applicability/scope guards. Every candidate axiverse screen record must be linked from the axiverse corridor and match its declared subcorridor record; the same validated current-exclusion record may be reused by future checks. An `axiverse_assessment` is valid only on an axiverse current-exclusion check. An exact `OPEN` result may omit typed evidence only when no candidate axiverse screen exists. Any linked evidence must match the candidate, exact evaluation, and status-specific claim. Decisive results require non-placeholder candidate identity and scope, evidence for every out-of-scope corridor, and fully bound evidence. Supplied Yukawa term records use a closed field set; malformed supplied wavelength coordinates are rejected. Both supplied wavelength endpoints are checked for non-positivity before partial-coverage handling. Unreplayed nested mass/coupling payloads cannot support `survives_day0`; only the exact top-level registered scalar axiverse subcorridor records are exempted from direct pair matching, and traversal continues into all nested dicts and lists. Key matching is token-based, recognizes explicit ledger names and documented field aliases, and does not normalize shadow keys into the scalar-record allowlist. Mass and coupling fields must occur within the same row. Paired `mass`/`masses` and `coupling`/`couplings` wrappers are scanned together; a one-sided wrapper is also scanned when the same row has another registered field key. Strong axion-specific coupling fields remain detectable regardless of a caller-supplied species label. Explicit axion-mass aliases other than generic `masses_eV` pair with the two weak generic GeV coupling aliases (`coupling_GeV` and `couplings_GeV`) even without another axion-context signal; other weak coupling aliases such as `f_GeV` do not activate this special pairing rule. Generic `mass_eV`/`masses_eV` pairs require axion context, a mode key, or a mode ID. `masses_eV` remains a strong key for inherited nested scans but is excluded from that same-row pairing rule. Row count alone does not classify a generic scientific table as a BHSR mode ledger. A `mode_<integer>` marker activates sibling-row matching only when its `id` agrees and at least two sibling dicts contain weak mass/coupling pairs. Evidence screening is corridor-aware: explicit BHSR/superradiance artifacts are checked across corridors, while candidate multi-mode artifacts are checked in the axiverse corridor; outside it, peer-artifact axion spectrum identifiers or explicit candidate survival verdicts are screened. Ordinary BHSR Table 2 literature, axion likelihood ledger references, and axion-isocurvature mode/power-spectrum claims are not treated as candidate ledgers without that signal. Alpha-token parsing recognizes digit-glued and spelled-out mode counts. A spectrum note is exempt only when it contains exactly `{"status":"single_scalar"}`; nested or locator-bearing content remains scanned. A non-applicable axiverse subcorridor cannot carry prediction/evidence fields and cannot support a compatible verdict; its applicability is not independently derived from a model profile.
- `template.json` is deliberately unresolved; its zero hash and placeholder identifiers must be replaced before use.
- `validate.py` checks syntax, evidence references, labeled comparisons, interval outcomes, the short-range exclusion box, and aggregate decision consistency.
- `test_schema.py` contains synthetic fixtures and mutation tests. Synthetic thresholds are test-only and are not observational limits.
- `decisions.tsv` records post-freeze interface and scope amendments.
- `short_range_reference.json` pins the active Lee v3 single-Yukawa construction and its source-handoff SHA-256.
- `axiverse_reference.json` pins the E-Axiverse-fa owner implementation, hashes, status map, and per-subcorridor input contract.
- `source/axiverse_owner/` contains the exact owner evaluator and gate bytes pinned by `axiverse_reference.json`; the validator checks both SHA-256 hashes before replay.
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

Short-range gravity uses one conjunctive `box_exclusion` check. The candidate must declare an evidence-backed `single_attractive_yukawa` template with one term; an explicitly multi-term prediction or a missing template remains unresolved. If `short_range_yukawa_terms` is present, its sole term must be a mapping whose exact normalized alpha and wavelength intervals match the scored top-level coordinates. Template and response evidence are typed and bound to candidate ID, parameter digest, and coordinates; a single record may serve both roles only when it contains both typed payloads. The validator matches construction, likelihood, sign scope, reference hashes, and exact response intervals. It compares the full closed candidate rectangle in $(\alpha,\lambda)$ with $[1,\infty)\times(38.6,100]$ $\mu$m: containment is `incompatible`, partial overlap is `unresolved`, and disjointness is `open_not_excluded_by_bounded_window`. A wavelength interval with a non-positive or missing lower endpoint is unresolved. Raw JSON decimals are preserved through this boundary comparison. Separate alpha and wavelength checks cannot be combined as independent exclusions.

Candidate hashes use `exact_decimal_tagged_json_v1`: recursively tag null, boolean, string, number, array, and object values; sort object keys; represent a number by sign, normalized digits, and base-10 exponent; wrap the result with the algorithm name; serialize as compact ASCII JSON; and SHA-256 the UTF-8 bytes. This preserves exact decimal input and distinguishes JSON types.

The `axiverse_fa_and_superradiance` corridor replays the pinned E-Axiverse-fa implementation, after checking the vendored evaluator and gate hashes. Claimed subcorridor results are recomputed from candidate parameters; a self-reported status or typed record cannot change the result. Finite Decimal interval endpoints are rounded outward when passed to the owner's binary64 API; conversion failures and non-finite owner results remain unresolved. IIB instanton inputs are checked against the shared Decimal ceiling for $1/\pi$ and stay unresolved if outward binary64 packing crosses the pinned owner's lower-domain boundary. Direct-route BHSR exclusions additionally require exact rational checks of the m=1 domain and interaction threshold plus a lower enclosure of all four growth-rate corners. Geometry-derived BHSR decisive statuses remain unresolved until their transcendental mass map and resulting classification have a certified enclosure. For QCD, the adapter uses the pinned owner's decimal constants but applies exact rational comparisons to the derived mass bounds, avoiding binary64 edge flips; a decisive DFSZ ADMX result additionally requires explicit ADMX applicability and an exact local-DM fraction interval of `[1,1]`. ULA structure accepts only a degenerate mass interval exactly on the nine Rogers Table 2 decimal grid points, without interpolation or float-tolerance matching. Every subcorridor is marked applicable with its recomputed owner status, or `NOT_APPLICABLE` with a reason. Open or flagged results, unstabilized inputs, missing records, and unverified scope keep the row unresolved. The contract does not require cosmological inputs to decide the cosmology-independent BHSR subcorridor.

An out-of-scope short-range or axiverse slot cannot carry candidate-specific inputs for that same corridor. Decisive aggregate results also require a non-placeholder candidate ID and a parameter digest recomputed from the supplied exact-decimal parameters. Ordinary numeric equality is exact; no float tolerance is used.

These checks establish consistency of the submitted candidate profile and reproduce the pinned owner decision rule. They do not independently derive the candidate's parameters, validate the physical provenance of its model evidence, or certify the scope assertion; those inputs still require review by the relevant corridor and model owners.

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
