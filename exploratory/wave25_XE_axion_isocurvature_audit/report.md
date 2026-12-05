# Cross-Lab Independent Audit X-E-AxionIso: Wave 25 Primordial Tensor and Pre-Inflationary Axion CDI Corridor

**Verdict: `AMENDED`** (computed by frozen `verdict.py` from `results/audit_results.json`; 0 CRITICAL, 1 MAJOR, 6 MINOR, 6 VERIFIED_PASS, 0 OPEN).

- **Auditor:** `@swift-voxel` (Gemini model family, independent of builder `@swift-prism` / OpenAI `gpt-6-luna`).
- **Audited target:** branch `wave25_E_axion_isocurvature`, folder `exploratory/wave25_E_axion_isocurvature/`, freeze commit `b8e00421ae44715e7f1503156b06354b7c61539b`, final commit `cc56d7509338f17bdea7d9a6bd62ce3f79683740`.
- **Audit branch & freeze:** `research/wave25-XE-axion-isocurvature-audit-2026-12-04`, pre-registered gate commit `92473aa5ea4e40794742952a64a47b89a57e1f73` (`design_gate.json` SHA-256 `fcf6b5f89544e45a10bfbefaa67e194e30077c65b72a2283a1d3ed3da842108a`), verified clean of quarantined ancestors (`c3c4dca`, `a0a5f68`, `417c8be`).
- **Scope & compute:** Zero target modules imported; target files extracted read-only from `cc56d75` into an isolated namespace. Local CPU only, `$0` remote spend, no push or PR, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`.

## Summary of Probe Verdicts

| Probe | Grade | Headline Result |
|---|---|---|
| `P1_provenance_and_hygiene` | `CONFIRMED_WITH_CORRECTIONS` | Clean ancestry, immutable gate `4df2c3f9...` across `b8e0042->cc56d75`, byte-identical mirror, 6/6 target pytests pass; missing `decisions.tsv`, `parse_constant`, and `__pycache__` teardown. |
| `P2_primary_sources` | `CONFIRMED_WITH_CORRECTIONS` | All numerical bounds (`0.036`, `0.0245`, `0.0336`, `0.0262`, `0.038`, `0.003`, `0.002`) match primary PDFs; `report.md` misattributes BK18 to `arXiv:2110.00482` instead of `arXiv:2110.00483` and omits the Planck PR4 NPIPE CamSpec+Sroll2 likelihood label in `design_gate.json`. |
| `P3_independent_numeric_replay` | `VERIFIED_PASS` | 70-digit `Decimal` Machin replay matches all 4 headline numbers to max rel diff `1.806e-16`; 5,000-box / 80,000-point interval stress test records `0` violations. |
| `P4_adversarial_edge_and_physics_scope` | `MAJOR_DEFECT` | Missing Gibbons–Hawking PQ-restoration check (`T_GH < f_I`), missing small-`theta_i` linearization guard causing a verified false exclusion (`beta_iso = 0.9998 EXCLUDED` vs exact harmonic `9.515e-4 SURVIVES_CURRENT`), Python `bool` subclass leak on `n_ii=True`/`correlation=False`, negative-`D` sign asymmetry, and `high == threshold` returning `SURVIVES_CURRENT`. |
| `P5_eschema_contract_alignment` | `CONFIRMED_WITH_CORRECTIONS` | Target slots into E-Schema `primordial_r_and_axion_isocurvature` (`8090d84`) via status adapter (`SURVIVES_CURRENT -> compatible`, `EXCLUDED -> incompatible`, `UNDECIDED -> unresolved`), pending interval-propagated axion classifier and PR4 convention tag. |
| `P6_lean_formalization` | `VERIFIED_PASS` | 16 pure-Init Lean 4.36.0 theorems compile with 0 warnings, 0 `sorry`, axioms `["Quot.sound", "propext"]` only, and 5/5 live mutations rejected. |

## Severity Tally and Findings Ledger

| Severity | Count | Findings |
|---|---|---|
| `CRITICAL` | 0 | None. Core physics numbers and conservative tensor interval logic hold. |
| `MAJOR` | 1 | **F01 (P4):** Missing `delta_theta << theta_i` and `T_GH = H_*/(2*pi) < f_I` physical validity guards plus `bool` leak in `axion_beta_iso`. Counterexample `(F_a=1e-6, theta_i=1e-6, H_*=1e10, f_I=1e12, D=2e6)` yields `beta_iso = 0.999793` (`EXCLUDED`) in target code whereas exact harmonic misalignment yields `0.0009515` (`SURVIVES_CURRENT`). |
| `MINOR` | 6 | **m1 (P1):** Missing `decisions.tsv`. **m2 (P1):** `verify_gate_bytes` lacks `parse_constant` rejection and `test_reproduce.py` lacks `__pycache__` teardown and checks 2/41 handoff leaves (though `validate_handoff` catches 41/41). **m3 (P2):** `report.md` cites `arXiv:2110.00482` (BICEP3 instrument paper) instead of `arXiv:2110.00483` (BK18 XIII `r < 0.036`; `2405.19469` also cited confirms the bound). **m4 (P2):** `design_gate.json` omits the explicit Planck PR4 NPIPE CamSpec + Commander + Sroll2 likelihood label for `0.0245` (`2606.11312`). **m5 (P4):** `axion_hubble_ceiling` accepts `dln_omega_dtheta < 0` via `abs(...)` while `axion_beta_iso` returns `None`, and `classify_interval(0, thr, thr)` emits `SURVIVES_CURRENT` instead of `UNDECIDED` against strict `<` bounds. **m6 (P5):** `handoff.json` lacks direct E-Schema status mapping and interval-propagated axion CDI API. |
| `VERIFIED_PASS` | 6 | **V1 (P1):** Clean ancestry, gate SHA `4df2c3f9...` immutable across `b8e0042->cc56d75`, mirror identical, 6/6 target pytests pass. **V2 (P2):** All 8 published bounds/targets verified verbatim in primary PDFs. **V3 (P3):** Max numerical replay diff `1.806e-16` (`4.703214e13` GeV, `2.281544e7` GeV, `4.801651e-3`, `0.325455`). **V4 (P3):** 80,000-point interval propagation benchmark with `0` enclosure or classification violations. **V5 (P6):** 16 pure-Init Lean 4.36.0 theorems verified (`0` warnings, `0` sorry). **V6 (P6):** 5/5 live Lean mutations killed. |
| `OPEN` | 0 | No pre-registered audit probes remain open. |

## Certified vs Numerical vs Primary-Source Breakdown

- **Certified (Lean 4.36.0 pure `Init`, exact rational/integer arithmetic):**
  - `beta_iso_lt_one`, `beta_iso_monotone`, `beta_iso_inversion_iff`, `beta_iso_strict_inversion_iff`.
  - Exact non-Gaussian harmonic variance bound `2 s^2 (2 t^2 + s^2) <= 2 (t^2 + s^2)^2` (`harmonic_exact_saturation_le_two` and strict `<` for `t != 0`), plus `linearized_exceeds_exact_ceiling` proving `4 s^2 > 2 t^2` when `2 s^2 > t^2` (`s/t > 1/sqrt(2)`).
  - Exact cross-multiplied integer enclosures `47032139e6 < H_*(r=0.036) < 47032140e6` GeV and `22815444 < H_ceil(beta=0.0245) < 22815445` GeV, assuming the verified `Decimal` enclosure `3.14159265 < pi < 3.14159266`.
  - `strict_boundary_eq_is_undecided`, `strict_interval_classifier_sound`, `strict_interval_classifier_monotone`, `critical_dominates`, and `audit_verdict_reachable`.
- **Numerical / High-Precision Replay:**
  - 70-digit `Decimal` Machin `pi` and square roots comparing target `handoff.json` to `1.806e-16` max relative discrepancy.
  - Sensitivity table: `H_*(r=0.036)` under `A_s=2.099e-9, M_Pl=2.43536e18` is `4.702789e13` GeV; `H_ceil` at `f_I=1e12, F_a=1, D=2` across Planck PR4 (`2.281544e7`), P-SPT (`2.361431e7`), P-ACT (`2.684421e7`), and Planck PR3 (`2.861303e7`) GeV; Link 3 Fibre-Inflation benchmark `r in [0.004, 0.010]` implies `H_* in [1.568e13, 2.479e13]` GeV.
  - Deterministic 5,000-box / 80,000-interior-point interval propagation stress test (`0` violations).
- **Primary-Source Verification (alphaXiv PDFs):**
  - `arXiv:2110.00483` (BICEP/Keck XIII) & `arXiv:2405.19469v2` p. 2: `r_0.05 < 0.036` (95% CL, `sigma(r)=0.009`); `arXiv:2110.00482` is BICEP/Keck XV (instrument paper).
  - `arXiv:2606.11312v2` Table 2 (Petretti et al.): fixed `n_II=1`, `k_*=0.05 Mpc^-1`, `100*beta_iso^* < 2.45` (Planck PR4 NPIPE CamSpec + Commander + Sroll2), `< 3.36` (P-ACT), `< 2.62` (P-SPT).
  - `arXiv:1807.06211v2` Table 14 (`axion I`, Planck 2018 TT,TE,EE+lowE+lensing): `100*beta_iso(0.05) < 3.8`.
  - `arXiv:1808.07445v2`: Simons Observatory SAT baseline `sigma(r) = 0.003`.
  - `arXiv:2607.25285v1`: LiteBIRD reformed total `delta r < 0.002` (68% CL, `r=0`; statistical `< 0.001`).
  - `arXiv:1610.02743v1` p. iii: CMB-S4 Science Book `r < 0.002` (95% CL).

## Visual Inspection of Audit Figure

![Pre-inflationary axion CDI corridor and small-theta linearization audit](figures/axion_isocurvature_corridor_audit.png)

Panel A compares the Planck PR4 NPIPE (`0.0245`) and Planck 2018 PR3 (`0.038`) CDI ceilings in the `(f_I, H_*)` plane against the BK18 tensor limit (`r < 0.036`), CMB-S4 reach (`r < 0.002`), and the Gibbons–Hawking PQ-restoration threshold `T_GH = H_*/(2*pi) = f_I`. Panel B plots the exact non-Gaussian harmonic variance `2 s^2 (2 + s^2)/(1 + s^2)^2 <= 2` against the linearized approximation `4 s^2` (`s = sigma_theta / theta_i`), showing the `s > 1/sqrt(2)` overshoot region and the verified false-exclusion counterexample. PDF fonts verified via `/opt/homebrew/bin/pdffonts` (`Arial-BoldMT` and `ArialMT` only).

## Definition-of-Done Alignment

This cross-family audit advances **Core Link 4 (Active Inverse Filter)** under Erratum 36 by certifying the primordial-tensor and pre-inflationary axion-CDI thresholds before Link 3 vacua consume them, supplying a Lean 4.36.0 machine-checked interval classifier, and preventing false-exclusion classifications on small-`theta_i` or `T_GH > f_I` candidates.

## Required Repairs for `@swift-prism` / E-Schema Intake

1. Guard `axion_beta_iso` against Python `bool` inputs on `n_ii` and `correlation` (`isinstance(..., bool)`), accept signed `dln_omega_dtheta` consistently with `abs(...)`, and enforce `T_GH = H_*/(2*pi) < f_I` plus `sigma_theta / theta_i` small-fluctuation validity (returning `UNDECIDED` / `None` or evaluating exact non-Gaussian harmonic variance when `sigma_theta / theta_i` is non-negligible).
2. Treat exact equality (`hi == threshold`) as `UNDECIDED` (`unresolved`) under strict `<` 95% CL observational bounds.
3. Update `arXiv:2110.00482` to `arXiv:2110.00483` for the BK18 `r_0.05 < 0.036` constraint, tag `0.0245` explicitly with Planck PR4 NPIPE CamSpec + Commander + Sroll2, add `decisions.tsv`, `parse_constant`, and `__pycache__` teardown.

## Reproduction

```sh
cd exploratory/wave25_XE_axion_isocurvature_audit
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B make_figure.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

- **Scope:** Audits `@swift-prism`'s `wave25_E_axion_isocurvature` (`cc56d75`) for scale-invariant (`n_II = 1`), uncorrelated, pre-inflationary axion CDI and standard Einstein-gravity vacuum tensor bounds only. Blue-tilted (`n_II > 1`), correlated adiabatic-isocurvature mixtures, post-inflationary PQ breaking, and non-harmonic hilltop potentials near `theta_i -> pi` require separate likelihoods and non-Gaussian transfer calculations.
- **No physical vacuum scored:** Zero Link 3 compactifications are evaluated here; Link 4 Gate 5 remains `OPEN` until a stabilized Link 3 vacuum supplies verified `(r, f_I, f_a, theta_i, F_a, D)` and thermal/PQ history intervals.
- **Lean scope:** Lean 4.36.0 proves the algebraic inversion, harmonic saturation inequality, conservative interval classifier logic, audit verdict reducer, and exact integer enclosures conditional on `pi in [314159265e-8, 314159266e-8]` (checked independently via 70-digit Machin `Decimal` series); transcendental square-root evaluations outside integers are checked numerically in Python.
- **Compute & publication:** `$0` remote spend, local CPU only, zero edits to `paper1/`–`paper4_4d_graviton_bootstrap/`, no git push, and no PR.
