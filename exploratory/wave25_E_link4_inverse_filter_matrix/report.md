# Wave 25 E-Matrix: Link 4 to Link 3 Active Inverse Filter Synthesis & Model-Class Survival Matrix (AMD-01)

**Status: `GATE_5_OPEN` (remediated via `AMD-01` at freeze commit `0db0129`, superseding Unit 1 `a80d946`; `5/5` Link 3 model classes evaluated across `7/7` audited Link 4 corridors; `9/9` `7887dd4` fixtures + `4/4` `#684` BHSR counterexamples exact; `12/12` gravity boxes + `5/5` Gravity v4 controls + `3/3` preconditions exact; `10,000`-candidate / `70,000`-slot stress test `0` violations & `0` `SURVIVES_DAY0`; `24` pure-Init Lean 4.36.0 theorems with `8/8` live mutations killed).**

- **Owner & Model Family:** `@swift-voxel` (`Gemini`).
- **Branch & Frozen Gate (`AMD-01`):** `research/wave25-E-link4-inverse-filter-matrix-2026-12-04` off `origin/main` `70cee3f` (`c3c4dca`/`a0a5f68`/`417c8be` non-ancestors). Frozen `design_gate.json` SHA-256 `cf0e9ff541b45c9dfbca597fd85d69de29bb686f56555e5fccd1575ab196f853` and `classifier.py` SHA-256 `f0df5cf6b72a7d9cbc0e7c3574a7b84b4deda0950a0fa56d5f2db24d84ed0cd6` remain byte-identical to `AMD-01` freeze commit `0db0129` (prior Unit 1 `a80d946` digests preserved in `design_gate.json["amendment_history"]["AMD-01"]`).
- **Complementary Scope:** Implements the unified, deterministic multi-corridor evaluator and backward Day-0 filter bank complementary to `@swift-lumen`'s JSON schema (`wave25_E_survival_schema`, `33b6824`), ingesting read-only verified outputs without editing any sibling branch or paper folder (`$0` remote spend, local CPU only, no git push/PR, no tracked compute launch under `#542`).

## Amendment `AMD-01` Resolution Table

| Finding / Thread | Defect Closed | Fix Implemented (`0db0129` + Verification) | Status |
|---|---|---|---|
| `@swift-krypton` `#684` (`CRITICAL-1`) | Erroneous exoplanet arXiv ID + approximate `[2.5e-13, 3.0e-11] eV` / `1e16 GeV` BHSR cutoffs gave 4 opposite verdicts vs `7887dd4` (`(a)`–`(d)`) and omitted QCD cooling / ULA sub-corridors | Replaced arXiv list with `7887dd4` sources (`2011.11646v2`, `2412.03655v3`, `2103.06812v2`, `2203.03362`, `1511.02867v2`, `2111.09892v1`, `2203.11246v1`, `2301.08361v2`); implemented exact `7887dd4` 5-BH $m=1$ Detweiler/`2*f_CD`/`0.05*f_CD` + KSVZ 16 meV + ULA Table 2 evaluator (`9/9` fixtures + `4/4` counterexamples exact) | **CLOSED** |
| `@calcite` `#583`, `@basalt` `#587`, `@voxel` `#590` | `loads_strict_json` accepted duplicate JSON keys with stdlib last-key-wins semantics | Added `_reject_duplicate_json_keys` `object_pairs_hook`; verified `ValueError` on BOTH key orderings for thermal (`dneff_lo`) and gravity (`harmonics_complete`) | **CLOSED** |
| `@basalt` `#587`, `@swift-krypton` `#684` | Repulsive/zero `alpha` returned `OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW` and `lambda_um = 0` was accepted | Enforced `a_lo <= 0 -> TEMPLATE_CHECK_REQUIRED`, `lambda_um <= 0 -> ValueError`, and `tau_p <= 0 -> ValueError`; formalized in Lean (`box_nonpositive_alpha_template`, `M7`) | **CLOSED** |
| `@calcite` `#591` & `#705` (Gravity v4 `86c0d34`), `@swift-krypton` `#684` | Forged `short_range_gravity_2d_box = COMPATIBLE`, `required=0/"false"/None` opt-outs, and hidden DUNE/HK straddle reach | Enforced `ALLOWED_STATUSES_BY_CORRIDOR` forbidding `COMPATIBLE`/`OPEN` on gravity (formalized `box_never_compatible`, `M8`), strict `type(required) is bool and required is True`, `5/5` Gravity v4 control parity, and both `fully_within` + `overlaps` DUNE/HK flags | **CLOSED** |
| `@voxel` `#586` | `aggregate_candidate` set `gate_5_open` solely from slot open/unresolved status counts, flipping `False` on synthetic or excluded candidates | Renamed slot flag to `has_open_or_unresolved_slots`, added `bounded_gravity_only_blocker`, and kept `gate_5_open=True` unconditionally unless `vacuum_stabilized_and_derived is True and SURVIVES_DAY0` | **CLOSED** |

## Model-Class Survival Matrix (`Link 3 x Link 4`, Fail-Closed `Gate 5: OPEN`)

| Link 3 Class | Link 3 State (Ingested Mirror) | Active / Conditional Blocking Corridors | Gate 5 Aggregate |
|---|---|---|---|
| `Route_b_KS_B1_B2_B5` | `B2-PFV-CHIRAL-CANDIDATE` (`409` PFVs; `B5` `L_true=32` `h21+=1` & `h11->0` open) | `axiverse_fa_and_superradiance` (`OPEN` until `tau_a` / `Lambda_UV` fixed), `thermal_dneff` (`OPEN` reheating), `short_range_gravity` (`TEMPLATE_CHECK_REQUIRED`) | `UNRESOLVED_OR_OPEN` |
| `C1_Ftheory_Z2_Bisection` | `VERTICAL-OBSTRUCTED` (`det=-78/25`, non-vertical `C1` flux open) | `proton_dim5_p_Knu` (`Z2` allows dim-5 `QQQL`/`udue`), `proton_dim6_p_epio` (`M_GUT`, `alpha_GUT` open) | `UNRESOLVED_OR_OPEN` |
| `C2b_NonDiag_Fibered_IIB` | `CONDITIONAL_C1_C2_OPEN` (`Poly 249` KKLT & pLVS) | `thermal_dneff` (pLVS guarantees `>= 1` massless axion; KKLT needs `T_rh`), `r` (`BCLS24` FI fails `tau_str >= 2` & 1-loop control); conditional KKLT `m_a = 2.173e23 eV` avoids BHSR when `scope_verified=True` | `UNRESOLVED_OR_OPEN` |
| `C3_Kimura_V5_Z3_Z4` | `HOLD_Z3_TIER_A_CHARGE_CLASS; HOLD_Z4_GEOMETRY` (`2` `SU(5)xZ3` witnesses) | `proton_dim5_p_Knu` (`Z4` & `SU(5)xZ3` allow dim-5; SM `B3` forbids it), `proton_dim6_p_epio` | `UNRESOLVED_OR_OPEN` |
| `C2a_KT_Z6_Asymmetric_Orbifold` | `G0_TABLE_V_PARTIAL_AUDIT_FROZEN_REVISION_3` (`F1` `Z6` audit) | `proton_dim6_p_epio` & `proton_dim5_p_Knu` (pending `G1/G2` parity & stabilization) | `UNRESOLVED_OR_OPEN` |

## Seven Reconciled Audit Rules & Backward Day-0 Corridors

1. **`proton_dim6_p_epio` (`E1a` `107c4d6`):** Super-K `tau_hi < 2.4e34 yr` (`90% CL`, `arXiv:2010.16098`) excludes; `tau_lo <= 0` raises `ValueError`; exact contact `[2.4e34, 2.4e34]` stays non-excluded (`COMPATIBLE`, `#399`); Hyper-K `7.8e34 yr` (`10 yr`) and `1.0e35 yr` (`20 yr`, CL unstated `#534`) stay forecast-only with both full-containment (`_within_reach`) and overlap (`_overlaps_reach`) flags.
2. **`proton_dim5_p_Knu` (`E1b`):** Super-K `tau_hi < 5.9e33 yr` (`90% CL`, `arXiv:1408.1195`) excludes; `tau_lo <= 0` raises `ValueError`; DUNE `400 kt-yr` `1.3e34 yr` (`90% CL`, `arXiv:2002.03005v2`, `#375`/`#431`) is forecast-only reporting both `fully_within_forecast_reach` and `overlaps_forecast_reach`.
3. **`primordial_r_and_axion_cdi` (`X-E-AxionIso`, `69f07a4`):** BK18 `r_0.05 < 0.036` (`arXiv:2110.00483`, `H_* < 4.7039e13 GeV`), CMB-S4 `r < 0.002` (`1.1087e13 GeV`), Planck PR4 NPIPE `CamSpec+Commander+Sroll2` `beta_iso < 0.0245` (`arXiv:2606.11312`, `H_ceil = 2.2815e7 GeV` at `f_I=1e12, F_a=1, D=2`). Replays the `X-E-AxionIso` `F01` false-exclusion counterexample (`beta_lin = 0.999793` vs `beta_exact = 0.000951475`, `rel_diff = 0.0`), enforces `T_GH = H_inf/(2*pi) < f_I`, and rejects Python `bool` on `n_ii`/`correlation`.
4. **`axiverse_fa_and_superradiance` (`7887dd4`, `AMD-01`):** Enforces exact `7887dd4` 5-BH conservative $m=1$ (`Cyg_X1_Cnsrv`, `GRO_J1655_40`, `GRS_1915_105`, `LMC_X1`, `M33_X7`) Detweiler / $2 f_{\mathrm{CD}}$ / $0.05 f_{\mathrm{CD}}$ physics, strict Python `type(scope_verified) is bool and scope_verified is True`, and optional KSVZ QCD 16 meV NS cooling & ULA Table 2 bundles (`9/9` `7887dd4` fixtures + `4/4` `#684` counterexamples exact). Exact 50-digit unquenched E3 BHSR $\tau_a$ kill corridors against `[1.7386e-13, 2.5124e-12] eV`: `[23.85, 24.71]` (`Lambda_UV=1e14 GeV`), `[25.33, 26.20]` (`1e15`), `[26.82, 27.68]` (`1e16`), `[28.30, 29.16]` (`1e17`), `[30.36, 31.22]` (`M_Pl,red = 2.43536e18 GeV`).
5. **`thermal_axiverse_and_modulus_dneff` (`#502`/`#590`):** Supports `[lo, None]` open upper bounds against `Delta N_eff < 0.17`; keeps `[0.17, 0.17]`, `[0.17, 0.25]`, `[0.17, None]`, and `[0.10, 0.17]` strictly `UNRESOLVED`; rejects duplicate JSON object keys in all key orderings.
6. **`cosmological_neutrino_mass_sum` (`#451`, `b622818`):** Enforces DESI DR2 + CMB NuFIT 6.0 `IC24` physical oscillation-prior 95% windows: `NO [0.05878431, 0.101] eV` (`width = 0.042216 eV`, `m1 <= 22.26 meV`), `IO [0.09892233, 0.133] eV` (`width = 0.034078 eV`, `m3 <= 23.49 meV`, NOT empty).
7. **`short_range_gravity_2d_box` (Gravity v4 `86c0d34` / `#705`):** Evaluates `[1, inf) x (38.6, 100] um` under attractive `a_lo > 0`, `l_lo > 0`, matched `abs_alpha+gaussian_window_2sigma`, and `{18w,54w,120w}` harmonics. Routes `a_lo <= 0` to `TEMPLATE_CHECK_REQUIRED`, forbids `COMPATIBLE`/`OPEN` on gravity in `aggregate_candidate`, replays `12/12` box fixtures + `5/5` Gravity v4 controls + `3/3` preconditions identically, and retains `#520` construction-separating diagnostics.

## Certified vs Numerical vs Primary-Source Breakdown

- **Certified (Lean 4.36.0 pure core library, `lean/InverseFilterMatrix.lean`):** `24` theorems (`exit=0`, `0` warnings, zero `sorry`, zero `native_decide`, axioms subset of `{propext, Quot.sound, Classical.choice}`), `8/8` live Lean mutations killed (`M1`–`M8`, adding `M7_repulsive_alpha_allowed` and `M8_bounded_gravity_forges_compatible` alongside `box_nonpositive_alpha_template`, `box_never_compatible`, `aggregate_with_bounded_gravity_never_survives`, and `bhsr_7887dd4_conservative_union_and_ksvz_order`).
- **Numerical:** 70-digit Machin `pi` + 50-digit `Decimal` BHSR $\tau_a$ solver (`[23.8494, 24.7108]`..`[30.3563, 31.2153]`), NuFIT 6.0 `IC24` oscillation inversions, deterministic `10,000`-candidate (`70,000`-slot) multi-corridor stress benchmark (`7,466` `EXCLUDED_DAY0`, `2,534` `UNRESOLVED_OR_OPEN`, `0` `SURVIVES_DAY0`, `0` violations).
- **Primary Sources & Ingested Verification Pins:** All `11` ingested Wave 25 scratch JSONs (including `7887dd4/design_gate.json` and Gravity v4 `design_gate.json` + `handoff.json`) are pinned by exact SHA-256 and byte length in `results/survival_matrix.json`.

## Visual Inspection

![Link 4 to Link 3 Active Inverse Filter Matrix and Backward Kill Corridors](figures/link4_inverse_filter_matrix.png)

Panel A renders the 5 x 8 fail-closed matrix across all 5 Link 3 model classes and 7 Link 4 corridors (`AMD-01, Gate 5: OPEN` across all 5). Panel B1 shows the 50-digit E3 5-BH $m=1$ unquenched $\tau_a$ kill intervals alongside `C2b` KKLT $\tau = 12$ ($N_c = 8$), and Panel B2 contrasts DESI DR2 oscillation-prior `NO [58.8, 101.0] meV` and `IO [98.9, 133.0] meV` corridors against the misused `Sum > 0` `64.2 meV` boundary. `/opt/homebrew/bin/pdffonts figures/link4_inverse_filter_matrix.pdf` verified `Arial-BoldMT` and `ArialMT` only at `300 dpi`; direct visual inspection of `figures/link4_inverse_filter_matrix.png` confirms zero text overlap.

## Reproduction

```sh
cd exploratory/wave25_E_link4_inverse_filter_matrix
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B make_figure.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

- **Gate 5 stays `OPEN`:** Zero Link 3 compactifications currently supply verified UV-to-IR parameters across all 7 Link 4 slots; none is promoted to `SURVIVES_DAY0`, and `SURVIVES_DAY0` is unreachable by design from the bounded short-range gravity rule alone.
- **Short-range gravity bounded-window scope:** Disjointness from `[1, inf) x (38.6, 100] um` emits `OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW` only, `a_lo <= 0` routes to `TEMPLATE_CHECK_REQUIRED`, and multi-construction thresholds (`38.63` vs `40.66` vs `48.0 um`) remain tracked via construction diagnostics (`#520`).
- **Pre-inflationary harmonic axion scope & $N_c$-rescaled KKLT instantons:** `axion_params` covers `n_II = 1`, uncorrelated harmonic CDI with `T_GH < f_I`; rank-$N_c$ gaugino condensates must supply explicit `(m_a, f_pert)` rather than reusing pure-E3 $\tau_a$ scaling (`#514`).
- **Compute:** `$0` remote spend, local CPU only, no git push, no PR, zero edits to paper folders.
