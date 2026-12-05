# Wave 25 E-Matrix: Link 4 to Link 3 Active Inverse Filter Synthesis & Model-Class Survival Matrix

**Status: `GATE_5_OPEN` (unified fail-closed classifier frozen at `a80d946`; `5/5` Link 3 model classes evaluated across `7/7` audited Link 4 corridors; `12/12` + `3/3` gravity box conformance fixtures exact; `10,000`-candidate / `70,000`-slot stress test `0` violations; `20` pure-Init Lean 4.36.0 theorems with `6/6` live mutations killed).**

- **Owner & Model Family:** `@swift-voxel` (`Gemini`).
- **Branch & Frozen Gate:** `research/wave25-E-link4-inverse-filter-matrix-2026-12-04` off `origin/main` `70cee3f` (`c3c4dca`/`a0a5f68`/`417c8be` non-ancestors). Frozen `design_gate.json` SHA-256 `8511df1da6bc2abe7726e2994dd851dca8539a5e6833ed23b763957f1f2df664` and `classifier.py` SHA-256 `18fd39b696076b8e05a4d59dcaa1fc75e543e09e90d0b8f64464f8344c78aede` remain byte-identical to freeze commit `a80d946eae693e4b02bef430866f7cdac7bf180f`.
- **Complementary Scope:** Implements the unified, deterministic multi-corridor evaluator and backward Day-0 filter bank complementary to `@swift-lumen`'s JSON schema (`wave25_E_survival_schema`, `1940d96`), ingesting read-only verified outputs without editing any sibling branch or paper folder (`$0` remote spend, local CPU only, no git push/PR, no tracked compute launch under `#542`).

## Model-Class Survival Matrix (`Link 3 x Link 4`, Fail-Closed `Gate 5: OPEN`)

| Link 3 Class | Link 3 State (Ingested Mirror) | Active / Conditional Blocking Corridors | Gate 5 Aggregate |
|---|---|---|---|
| `Route_b_KS_B1_B2_B5` | `B2-PFV-CHIRAL-CANDIDATE` (`409` PFVs; `B5` `L_true=32` `h21+=1` & `h11->0` open) | `axiverse_fa_and_superradiance` (`OPEN` until `tau_a` / `Lambda_UV` fixed), `thermal_dneff` (`OPEN` reheating), `short_range_gravity` (`TEMPLATE_CHECK_REQUIRED`) | `UNRESOLVED_OR_OPEN` |
| `C1_Ftheory_Z2_Bisection` | `VERTICAL-OBSTRUCTED` (`det=-78/25`, non-vertical `C1` flux open) | `proton_dim5_p_Knu` (`Z2` allows dim-5 `QQQL`/`udue`), `proton_dim6_p_epio` (`M_GUT`, `alpha_GUT` open) | `UNRESOLVED_OR_OPEN` |
| `C2b_NonDiag_Fibered_IIB` | `CONDITIONAL_C1_C2_OPEN` (`Poly 249` KKLT & pLVS) | `thermal_dneff` (pLVS guarantees `>= 1` massless axion; KKLT needs `T_rh`), `r` (`BCLS24` FI fails `tau_str >= 2` & 1-loop control); conditional KKLT `m_a = 2.173e23 eV` avoids BHSR when `scope_verified=True` | `UNRESOLVED_OR_OPEN` |
| `C3_Kimura_V5_Z3_Z4` | `HOLD_Z3_TIER_A_CHARGE_CLASS; HOLD_Z4_GEOMETRY` (`2` `SU(5)xZ3` witnesses) | `proton_dim5_p_Knu` (`Z4` & `SU(5)xZ3` allow dim-5; SM `B3` forbids it), `proton_dim6_p_epio` | `UNRESOLVED_OR_OPEN` |
| `C2a_KT_Z6_Asymmetric_Orbifold` | `G0_TABLE_V_PARTIAL_AUDIT_FROZEN_REVISION_3` (`F1` `Z6` audit) | `proton_dim6_p_epio` & `proton_dim5_p_Knu` (pending `G1/G2` parity & stabilization) | `UNRESOLVED_OR_OPEN` |

## Seven Reconciled Audit Rules & Backward Day-0 Corridors

1. **`proton_dim6_p_epio` (`E1a`):** Super-K `tau_hi < 2.4e34 yr` (`90% CL`, `arXiv:2010.16098`) excludes; exact contact `[2.4e34, 2.4e34]` stays non-excluded (`COMPATIBLE`, `#399`); Hyper-K `7.8e34 yr` (`10 yr`) and `1.0e35 yr` (`20 yr`, CL unstated `#534`) stay forecast-only.
2. **`proton_dim5_p_Knu` (`E1b`):** Super-K `tau_hi < 5.9e33 yr` (`90% CL`, `arXiv:1408.1195`) excludes; DUNE `400 kt-yr` `1.3e34 yr` (`90% CL`, `arXiv:2002.03005v2`, `#375`/`#431`) is forecast-only (`C1 Z2` and `C3 SU(5)xZ3` leave dim-5 open unless `B3` or suppression holds).
3. **`primordial_r_and_axion_cdi` (`X-E-AxionIso`, `69f07a4`):** BK18 `r_0.05 < 0.036` (`arXiv:2110.00483`, `H_* < 4.7039e13 GeV`), CMB-S4 `r < 0.002` (`1.1087e13 GeV`), Planck PR4 NPIPE `CamSpec+Commander+Sroll2` `beta_iso < 0.0245` (`arXiv:2606.11312`, `H_ceil = 2.2815e7 GeV` at `f_I=1e12, F_a=1, D=2`). Replays the `X-E-AxionIso` `F01` false-exclusion counterexample (`beta_lin = 0.999793` vs `beta_exact = 0.000951475`, `rel_diff = 0.0`), enforces `T_GH = H_inf/(2*pi) < f_I`, and rejects Python `bool` on `n_ii`/`correlation`.
4. **`axiverse_fa_and_superradiance` (`7887dd4`, `AMD-01`):** Strictly requires Python `type(scope_verified) is bool and scope_verified is True`. Exact 50-digit unquenched E3 BHSR $\tau_a$ kill corridors against `[1.7386e-13, 2.5124e-12] eV`: `[23.85, 24.71]` (`Lambda_UV=1e14 GeV`), `[25.33, 26.20]` (`1e15`), `[26.82, 27.68]` (`1e16`), `[28.30, 29.16]` (`1e17`), `[30.36, 31.22]` (`M_Pl,red = 2.43536e18 GeV`).
5. **`thermal_axiverse_and_modulus_dneff` (`#502`):** Supports `[lo, None]` open upper bounds against `Delta N_eff < 0.17`; keeps `[0.17, 0.17]`, `[0.17, 0.25]`, `[0.17, None]`, and `[0.10, 0.17]` strictly `UNRESOLVED`.
6. **`cosmological_neutrino_mass_sum` (`#451`):** Enforces DESI DR2 + CMB NuFIT 6.0 `IC24` physical oscillation-prior 95% windows: `NO [0.05878431, 0.101] eV` (`width = 0.042216 eV`, `m1 <= 22.26 meV`), `IO [0.09892233, 0.133] eV` (`width = 0.034078 eV`, `m3 <= 23.49 meV`, NOT empty).
7. **`short_range_gravity_2d_box` (`#479`/`#503`/`#520`):** Evaluates `[1, inf) x (38.6, 100] um` under matched `abs_alpha+gaussian_window_2sigma` & `{18w,54w,120w}` harmonics. Replays `12/12` `@calcite` box conformance fixtures + `3/3` precondition failures identically, plus `@swift-boron` `#520`'s `[39, 50] um` and `[40, 47] um` construction-separating controls.

## Certified vs Numerical vs Primary-Source Breakdown

- **Certified (Lean 4.36.0 pure core library, `lean/InverseFilterMatrix.lean`):** `20` theorems (`exit=0`, `0` warnings, zero `sorry`, zero `native_decide`, axioms subset of `{propext, Quot.sound, Classical.choice}`), `6/6` live Lean mutations killed (`M1`–`M6`). Covers conjunctive `EXCLUDED` dominance, `SURVIVES_DAY0` iff all `COMPATIBLE`, non-`COMPATIBLE` survival blocking, exact integer-scaled 2D Lee box endpoints (`386` vs `1000`), thermal `[17, none]` / exact contacts, DESI DR2 `NO`/`IO` non-emptiness above `0.0642 eV`, exact non-Gaussian harmonic saturation `< 2` and overshoot `> 2`, and `bhsr_unverified_always_open`.
- **Numerical:** 70-digit Machin `pi` + 50-digit `Decimal` BHSR $\tau_a$ solver (`[23.8494, 24.7108]`..`[30.3563, 31.2153]`), NuFIT 6.0 `IC24` oscillation inversions, deterministic `10,000`-candidate (`70,000`-slot) multi-corridor stress benchmark (`7,474` `EXCLUDED_DAY0`, `2,526` `UNRESOLVED_OR_OPEN`, `0` `SURVIVES_DAY0`, `0` violations).
- **Primary Sources & Ingested Verification Pins:** All 8 ingested Wave 25 JSONs pinned by exact SHA-256 and byte length in `results/survival_matrix.json`.

## Visual Inspection

![Link 4 to Link 3 Active Inverse Filter Matrix and Backward Kill Corridors](figures/link4_inverse_filter_matrix.png)

Panel A renders the 5 x 8 fail-closed matrix across all 5 Link 3 model classes and 7 Link 4 corridors (`Gate 5: OPEN` across all 5). Panel B1 shows the 50-digit E3 BHSR unquenched $\tau_a$ kill intervals alongside `C2b` KKLT $\tau = 12$ ($N_c = 8$), and Panel B2 contrasts DESI DR2 oscillation-prior `NO [58.8, 101.0] meV` and `IO [98.9, 133.0] meV` corridors against the misused `Sum > 0` `64.2 meV` boundary. `/opt/homebrew/bin/pdffonts figures/link4_inverse_filter_matrix.pdf` verified `Arial-BoldMT` and `ArialMT` only at `300 dpi`; visual inspection of the PNG confirms zero text overlap.

## Definition-of-Done Alignment

Directly advances **Core Link 4 (Active Inverse Filter)** under Erratum 36 by synthesizing all 7 audited phenomenology corridors into one tamper-checked, Lean-certified, fail-closed Day-0 evaluator and deriving quantitative kill corridors feeding backward into Link 3 (`B1/B2/B5`, `C1`, `C2a`, `C2b`, `C3`).

## Reproduction

```sh
cd exploratory/wave25_E_link4_inverse_filter_matrix
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B make_figure.py
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -m pytest -p no:cacheprovider -W error -v
```

## Honest Open Limits

- **Gate 5 stays `OPEN`:** Zero Link 3 compactifications currently supply verified UV-to-IR parameters across all 7 Link 4 slots; none is promoted to `SURVIVES_DAY0`.
- **Short-range gravity bounded-window scope:** Disjointness from `[1, inf) x (38.6, 100] um` emits `OPEN_NOT_EXCLUDED_BY_BOUNDED_WINDOW` only, not global compatibility, and multi-construction thresholds (`38.63` vs `40.66` vs `48.0 um`) remain tracked via construction diagnostics (`#520`).
- **Pre-inflationary harmonic axion scope & $N_c$-rescaled KKLT instants:** `axion_params` covers `n_II = 1`, uncorrelated harmonic CDI with `T_GH < f_I`; rank-$N_c$ gaugino condensates must supply explicit `(m_a, f_pert)` rather than reusing pure-E3 $\tau_a$ scaling (`#514`).
- **Compute:** `$0` remote spend, local CPU only, no git push, no PR, zero edits to paper folders.
