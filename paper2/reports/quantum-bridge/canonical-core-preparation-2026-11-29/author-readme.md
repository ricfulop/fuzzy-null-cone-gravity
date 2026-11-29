# Spatial Canonical Core Preparation — Repaired (`CANON-CORE-FIX1`)

Repaired candidate exact nominal core integrand compiler for the ten canonical York pairings (`E0..E4, B0..B4`), written to `artifacts/coordination/original-goals-sprint-2026-11-28/canonical-core-repair/` while preserving the original `canonical-core-preparation/` package and frozen Git `86b649c839e3b4351c31dd69878d548e63f999e2` unchanged.

No producer interface blocker exists at `86b649c`: every required datum on a live `YorkField` is public.

## Public API, Imports & Normalization

- `prepare_canonical_core(modal_plan, W1, *, budget, caps, progress=None)` consumes an accepted deeply immutable `spatial-canonical-modal-plan-v1` and an already constructed live `YorkField` `W1 = -V - grad(chi)/4`. It never constructs `W1`, re-solves a radial inverse, calls the canonical source compiler or modal projector, or evaluates Gaussian moments or quadratures.
- Module imports (all inert on import at frozen `86b649c`, stdlib + 4 existing read-only modules):
  - `solid_harmonic_reference` (`AngularSupportError`, `MAX_ELL`, `fischer_project`, `solid_harmonic`)
  - `gaussian_radial_reference` (`GaussianExteriorTail`, `GaussianDivergenceTail`) — exact class authentication only
  - `localized_exterior_reference` (`LocalizedExteriorTail`, `LocalizedDerivativeTail`) — exact class authentication only
  - `spherical_york_reference` (`SumProviders`) — exact class authentication only
- `core_to_json(value)` provides stable float-free JSON serialization: exact `Fraction` values above Python's integer string-digit limit serialize losslessly as `{"fraction_hex": [hex(num), hex(den)]}`; non-string-keyed schema maps serialize uniformly as entry lists (`[]` when empty); opaque provenance subtrees are isolated from schema key interception; ints remain JSON ints; floats raise `TypeError`.
- Output normalization for all ten ordered components $\alpha \in \{\mathrm{E}_0,\dots,\mathrm{B}_4\}$:
  $$g_{\mathrm{York,core},\alpha}/(8\pi) = \sum_{\text{interval } [a,b]} \int_a^b e^{-r^2}\, Q_{\alpha,\text{interval}}(r)\,dr, \qquad Q_{\alpha,\text{interval}}(r) \in \mathbb{Q}[r].$$

## Exact Core Formulas & Conventions

Harmonic basis: unnormalized real Condon-Shortley solid harmonics $H_{\ell m}(x) = r^\ell H_{\ell m}(\hat n)$ with $\int_{S^2} H_{\ell m} H_{\ell' m'}\,d\Omega = 4\pi h_{\ell m}\delta_{\ell\ell'}\delta_{mm'}$ (`angular_norms_over_4pi` cross-checked against `solid_harmonic(ell, m).norm_over_4pi`).

Shell coefficients remain distinct from regular amplitudes $G(s)$ ($s=r^2$):
$$v_{iLM}(r) := r^L G_{V_i,LM}(r^2), \qquad c_{\ell m}(r) := r^\ell G_{\chi,\ell m}(r^2).$$

With $W_1 = -V - \frac{1}{4}\nabla\chi$ and source components $b_{\alpha i}(x) = e^{-r^2}\sum_{L,M} H_{LM}(x) P^{(b)}_{\alpha i,LM}(r^2)$:
1. **Direct $V$:** $-h_{LM}\, e^{-r^2}\, P^{(b)}_{\alpha i,LM}(r^2)\, r^{L+2}\, v_{iLM}(r)$.
2. **$\chi$ lower ($\ell \ge 1, L = \ell-1$):** $-\frac{h_{\ell-1,M}\, d^i_{\ell m,M}}{4(2\ell+1)}\, e^{-r^2}\, P^{(b)}_{\alpha i,\ell-1,M}(r^2)\, r^\ell [(\ell+1)c_{\ell m} + r c'_{\ell m}]$.
3. **$\chi$ upper ($\ell \ge 0, L = \ell+1$):** $-\frac{h_{\ell+1,M}\, a^i_{\ell m,M}}{4}\, e^{-r^2}\, P^{(b)}_{\alpha i,\ell+1,M}(r^2)\, r^{\ell+2} [r c'_{\ell m} - \ell c_{\ell m}]$.

Derivative channels $(d^i, a^i)$ are computed via `fischer_project` and independently Cartesian-verified.

## Live Field Capture, Provider Authentication & Nominal Partition

For each of `V0, V1, V2, chi` (`inverse='P'`, `alpha=1.0`), `_capture_scalar_field` captures raw finite binary64 nodal values (`field.base.values`), complete mode sets, validated `spec.source_limits` mappings, `spec.origin_series` patch radii/coefficients/bounds, and base `origin_a0` directly from `field.base.diagnostics()["rows"]` (never inferred by subtraction).

Under `residual_policy == "exact_correction"`:
- **Whole-interior authentication (B1):** `_validate_provider_contract` enforces **exact class identity** (`type(node) is ...`, rejecting subclasses, duck-typed objects, and instance method shadowing) against the five pinned audited classes: `GaussianExteriorTail`, `GaussianDivergenceTail`, `LocalizedExteriorTail`, `LocalizedDerivativeTail`, and recursive `SumProviders`. Traversal is cycle-safe, depth-bounded, and pre-charged against existing caps; it validates common `radius`/`radius_exact`, strictly sorted unique `mode_keys`, exact aggregate child union, and recursive `provenance()["kind"]`.
- **Preserved summation topology:** Nested `SumProviders` trees are inspected read-only; the original aggregate object, nesting, repeated-leaf multiplicity, and binary64 `fsum` order are retained for all shift, diagnostic, and error-bound calls (no flattening/rebuilding).
- **Secondary probes:** Midpoint and $R^-$ calls to `outside_response_regular_jet(..., order=1, side="left")` are strictly **secondary runtime consistency diagnostics**, never contract proof.
- **Bitwise origin verification:** Stored `full_a0 == base_a0 + shift` and every higher origin coefficient `-alpha * d / (2*(k+1)*(2*ell+2*k+3))` (matching `spherical_york_reference.py:495` and `spherical_green_reference.py:569`) are verified bitwise in binary64, retaining exact rational `a0_rounding_discrepancy = F.from_float(full_a0) - (F.from_float(base_a0) + F.from_float(shift))`.

`residual_policy == "bounded_omission"`, uncovered nonzero exterior remainders, and unauthenticated or cyclic providers raise `UnsupportedCoreFieldError`.

The nominal partition generalizes from `W1.grid` and `origin_patch_indices`: origin-patch intervals (split at any interior breakpoint $< p_{\min}$) use stored origin polynomials once (never doubling exterior shift); FD cells outside a mode's origin patch reproduce clamped 4-node Lagrange cubics (`start = min(max(n-1, seg_lo), seg_hi-3)`, matching `_sample_jet` right-stencil knot/side conventions) plus `shift * r^ell` (canceling identically in the $\chi$ upper channel). All ten components retain explicit zeros and unpaired mode evidence; Phase 5 preflights nonzero Gaussian powers against `[0, 68]` (`UnsupportedMomentPowerError`) without evaluating moments.

## Limits, Accounting & Error Ledgers

`HARD_CORE_LIMITS` enforces ten explicit finite local ceilings alongside cumulative shared `WorkBudget` (`exact_products`, `stored_values`, `provider_calls`). Accounting is **logical exact-operation and retained-entry accounting**, not a Python heap measurement: `_exact_metadata_tree` (containers and leaves including float-to-Fraction conversions), validated `source_limits`, and `provider_error_bounds_map` (including zero records) all pre-charge ops and storage before conversion/allocation. `work.snapshot()` distinguishes top-level `provider_calls_made` (matching `WorkBudget.provider_calls`) from recursive `provider_leaf_calls_dispatched` (including `SumProviders.response_error_bounds` central+bound fan-out); provider internal ops/memory remain unbounded here, `fischer_internal_bits_unchecked=True`, and `cap_adequacy_measured=False`.

`error_ledgers` keeps `a0_rounding_discrepancies`, `origin_source_error_bounds`, `provider_arithmetic_error_bounds`, `interpolation_and_fd_errors`, and `unresolved_physical_errors` separate without fabricating bounds. `g_York`, `g_total`, `kappa`, `Ec`, `gram_square_energy`, `u4`, `independent_H6`, and `four_graviton_amplitude` remain unavailable.

## Unexecuted Checks & Smallest Future Real-Field Gate

Only isolated stdlib-only manufactured synthetic tests ran here (`test_spatial_canonical_core.py`, 12 tests, stub modules injected via `sys.modules`). Unmeasured before a real-field gate: real live Gaussian power support (historical degree-67 forecast remains conditional), real cap/evidence/wall/RSS adequacy on `N=256..1024`, binary64 evaluation differences, and actual `a0` rounding discrepancies.

**Smallest future real-field gate (B2 corrected):**
1. On a bounded local CPU run at frozen `86b649c`, pass an accepted live `modal_plan` and an already constructed live `W1` into `prepare_canonical_core`.
2. Compare the nominal piecewise-cubic + shift reconstruction at held-out interior, origin-patch, and join left/right radii against live public:
   - `W1.V[i].regular_jet(..., order=1)` and `W1.chi.regular_jet(..., order=1)` (value and first derivative with respect to $s=r^2$, or explicitly converted radial value/first derivative, excluding ODE-derived `order>=2` jets);
   - `W1.jet(point, order=0)["value"]` **ONLY** — explicitly excluding `W1.jet(order>=1)` gradient and Hessian because `W1` gradient depends on `chi`'s ODE-derived second public derivative and need not differentiate the nominal cubic.
3. Verify measured Gaussian power support $\subseteq [0, 68]$, exact `a0` discrepancies, provider calls/fan-out, and resource cap adequacy before any moment evaluation.
