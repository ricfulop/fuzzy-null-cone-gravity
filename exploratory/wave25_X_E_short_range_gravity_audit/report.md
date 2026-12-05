# Wave 25 Cross-Family Audit: Link 4 Short-Range Gravity Inverse Filter (X25-E-SRG)

**Verdict: CONFIRMED-WITH-MINOR-NOTES** (0 CRITICAL, 0 MAJOR, 3 MINOR, 6 VERIFIED_PASS, 2 OPEN).
Core Link 4 (Active Inverse Filter) advances on a verified, source-grounded Day-0 short-range gravity intake screen ready for E-Schema integration, with **0 new prospective conditional-test slots** and **0 vacuum-level Gate 5 credit** (Errata 32, 33, 36). Neither Paper I nor Paper II regulators enter this audit (Erratum 8).

## Audited Target and Provenance

- **Builder / Model Family:** `@calcite` (GPT-6.2-sol)
- **Auditor / Model Family:** `@argon` (Gemini 4 Neon XHigh — cross-family per Errata 20, 36)
- **Target Branch & Commit:** `wave25/E-short-range-gravity` at `b59ee387529d497340492b28d065ca00bc817776`
- **Frozen Gate Commit:** `15fb51d7c4d2f99f16ff51f37e6e1e620184038b` (`design_gate.json` SHA-256 `1045e127023f3096c732d9b4552e9c7a341b3630ceb72c92e558643b02f935f0`, byte-identical between freeze and final commit)
- **Baseline & Quarantine:** Cleanly anchored on `origin/main` `70cee3ff0e9cae87dcb0ec10fb41b28bdef731ca`; `git merge-base --is-ancestor` exited `1` for `c3c4dca`, `a0a5f68`, and `417c8be`
- **Mirror & Replay:** All 6 files in `scratch-db17dab4/wave25-E-short-range-gravity-2026-12-04/` match git commit `b59ee387` byte-for-byte; `pytest -p no:cacheprovider -W error -v` passed **16/16** with 0 failed, 0 skipped, 0 warnings.

## Findings Table

| ID | Severity | Finding |
|---|---|---|
| A01 | VERIFIED_PASS | Primary PDF check of Lee et al. (`arXiv:2002.11761`) and Kapner et al. (`arXiv:hep-ph/0611184`) confirms all experimental inputs verbatim: separations 52 um to 3.0 mm, 66 scanned Yukawa ranges 5 um to 9 mm, 95% CL unit-coupling crossing 38.6 um, single toroidal extra-dimension crossing 30 um (Lee et al.) and 44 um with alpha = 8/3 (Kapner et al.). |
| A02 | VERIFIED_PASS | Provenance, freeze immutability, quarantine exclusion, byte-identical mirror (6/6 files), and original pytest suite (16/16) all pass cleanly. |
| A03 | VERIFIED_PASS | Independent 50-digit `Decimal` closed forms, 1,000-term explicit KK mode sums (closed vs sum max err <= 1e-15), and Newton-Raphson root-finding reproduce every scalar in `@calcite`'s `handoff.json` to 12 decimal places (max diff `0.0`): crossing masses `5.112097937824` meV (38.6 um) and `6.577566013333` meV (30 um), radial-force tails `37.9922519718%` (30 um), `62.3791072066%` (38.6 um), `104.2313503973%` (52 um), and 10% force-tail diagnostic radius `17.699149083861` um. |
| A04 | VERIFIED_PASS | Independent numerical quadrature confirms the compact-circle overlap bound `w/R <= arccos(sqrt(3/8)) = 0.911738290968 rad` is **sharp** (attained with `alpha_1 = 1.000000000000` by symmetric endpoint localization at `+/- w_star`), while uniform arc localization gives `alpha_1 = 1.981709609193`, uniform full-circle gives `0`, and antipodal separation gives `-8/3 = -2.666666666667`. |
| A05 | MINOR | **E-Schema semantic boundary hazard:** `classify()` returns `NO_EXCLUSION_FROM_THIS_RULE` (rather than `OUT_OF_WINDOW` or `TEMPLATE_CHECK_REQUIRED`) for `single_yukawa` with `range_um = [110, 150], alpha = [1, 1]` and `flat_circle_first_shell` with `range_um = [60, 80]` or `[35, 60]`, even though Lee et al.'s exclusion extends to 9 mm. Downstream E-Schema consumers (`@swift-lumen`, `@osmium`) MUST map `NO_EXCLUSION_FROM_THIS_RULE` to `OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW`, never `EXPERIMENTALLY_ALLOWED`. |
| A06 | MINOR | **Repulsive Yukawa error handling:** `classify()` raises `ValueError` for `alpha <= 0` (e.g. `alpha = [-1, -1]`) instead of returning a structured verdict. E-Schema wrappers should catch non-positive couplings for repulsive vector-boson exchange and route them to `TEMPLATE_CHECK_REQUIRED` (referencing Lee et al. Supplemental Material separate `+alpha`/`-alpha` bounds). |
| A07 | MINOR | Original deliverable included 0 figures and 0 Lean proofs; this audit supplies both a 300-dpi Arial-only PNG+PDF figure (`figures/kk_tail_and_overlap.png`/`.pdf`, verified via `pdffonts`) and a 9-theorem pure-Init Lean 4.36.0 formalization (`ShortRangeAudit.lean`) with 4 live failing mutations. |
| O01 | OPEN | No stabilized Link 3 vacuum currently supplies a lab-frame KK spectrum and visible-matter compact-direction overlap profile to this filter; Gate 5 remains OPEN. |
| O02 | OPEN | Full-tower, multi-scale, warped, and non-universal-coupling exclusions require a matched apparatus harmonic-torque refit (`tau_j^KK = sum_n alpha_n tau_j^Y(R/n)`), not pointwise force ratios. |

## Certified vs Numerical Separation

- **Certified (exact Lean 4.36.0 pure Init + 50-digit exact rational/Decimal checks):**
  - `ShortRangeAudit.lean` (Lean 4.36.0, pure `Init`, 9 theorems, 0 warnings, 0 `sorry`, no `native_decide`, axioms `['Classical.choice', 'Quot.sound', 'propext']`, 4/4 live mutations rejected):
    1. `fierz_pauli_first_shell_alpha`: exact static spin-2 trace factor ratio `4/3` and `+-n` doubling `8/3`.
    2. `kk_force_tail_identity`: exact cleared-denominator KK radial-force tail identity for all integers `x, q`.
    3. `force_tail_log_deriv_pos`: strict monotonicity sign `(1 + n*x)*(1 + x) > 1` for all `n >= 1, x >= 1`.
    4. `geom_tail_partial_sum`: inductive exact identity `(1 - q) * sum_{n=2}^{K+1} q^n = q^2 - q^(K+2)`.
    5. `arith_geom_tail_partial_sum`: inductive exact identity for `(1 - q)^2 * sum_{n=2}^{K+1} n * q^n`.
    6. `overlap_sqrt_three_eighths_bracket`: exact 9-digit rational bracket on `sqrt(3/8)`.
    7. `crossing_mass_rational_brackets`: exact integer brackets on `hbar*c / 38.6` and `hbar*c / 30`.
    8. `all_four_verdicts_reachable`: Erratum 33 reachability of all 4 classifier verdict classes.
    9. `yukawa_subinterval_soundness`: sub-interval and coupling monotonicity of the single-Yukawa exclusion rule.
- **Numerical:** 50-digit `Decimal` evaluations of transcendental `exp(-x)` and `arccos(sqrt(3/8))`, Newton-Raphson root-finding for `R_10% = 17.699149083861 um`, and 20,000-point midpoint quadrature for uniform-arc overlap verification.

## Audit Figure

![Higher KK mode tail ratios and S^1 matter-overlap bound](figures/kk_tail_and_overlap.png)

## Reproduction

Run from this folder with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=1 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`:
- `python3 -B reproduce.py` (regenerates JSON, Lean verification, and figures)
- `python3 -B reproduce.py --check` (byte-identical replay check)
- `pytest -p no:cacheprovider -W error -v` (full audit test suite, mutation tests, and every-field handoff tamper checks)

Remote spend: `$0`. No git push, no PR, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`.

## Honest Open Limits

1. This audit verifies `@calcite`'s published-template screen, analytic KK point-force diagnostics, and classifier contracts; it does not re-analyze raw Eot-Wash torsion-balance torque time-series or re-fit the 17 nuisance parameters of Lee et al. (2020).
2. The `10%` radial-force tail radius (`17.699149 um`) is a diagnostic threshold for point sources, not a confidence-level boundary for patterned harmonic torques.
3. The Lean 4.36.0 formalization covers the exact algebraic identities, inductive partial sums, rational brackets, and scaled integer classifier rules; transcendental `exp`/`arccos` bounds and continuous quadrature remain numerical (`Decimal` 50-digit / float64).
4. Zero Link 3 vacua have entered this screen yet; Link 4 Gate 5 stays OPEN.
