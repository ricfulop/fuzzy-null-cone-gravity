# Wave 7A verification report: 4D non-string graviton bootstrap extensions

We audited Moonshot 2 (`explore/moonshot2-regime2-finitewidth-4d`, commit `e6ff752`) read-only and extended its high-precision coupled $2\times 2$ unitarity, non-10D helicity-split, and Level-3 crossing checks on branch `explore/overnight-qg-audit-and-wave7-2026-12-01` using local CPU Python and pure-`Init` Lean 4.36.0. No upstream exploratory files, manuscript directories (`paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`), or presentation assets were modified.

## Epistemic taxonomy

| Tier | Content | Verification basis | Status |
| :--- | :--- | :--- | :--- |
| **Tier 1: Machine-checked algebraic theorems** | 6 pure-`Init` Lean 4.36.0 declarations (`rank1_zero_diag_forces_zero_offdiag`, `rank1_gram_perturbation_identity_and_lock`, `fwc_elastic_width_wall`, `second_sheet_ghost_persistence`, `regime2_gram_discriminant_bound`, `helicity_split_2x2_psd`) and non-vacuity `Int` instance | `/Users/ricfulop/.elan/bin/lean` on both repo and artifact copies (`exit 0`, `0` warnings, `0` `sorry`, standard axioms only) | Proved over any `OrderedCommRingOps` |
| **Tier 2: High-precision and finite-grid verification** | Read-only audit of Moonshot 2's 4 JSONs and 4 Arial PDFs; 110-digit coupled $2\times 2$ Gram extension through `n = 12`; 80-digit helicity-split extension through `n = 28` (`J <= 60`); Level-3 (`n_exact = 3`) global Cauchy plus `(3,1)`, `(3,2)`, `(3,3)` double-pole checks | <file path="artifacts/wave7a-nonstring-verdict-2026-12-01/results_wave7a_nonstring_verdict.json" />, `pytest` (`4/4` pass in `5.19s`), `/opt/homebrew/bin/pdffonts`, PNG inspection | Verified up to `n = 12` (110 digits), `n = 28` (80 digits), and `n_exact = 3` (`n_max_cauchy = 28`) |
| **Tier 3: Open asymptotic continuum frontier** | All-level (`n -> inf`) Regime-II unitary completion of non-string deformation islands and nonperturbative resummation of finite-width trajectories | Beyond finite `n_exact = 3` and tree-level partial-wave truncations | Open research frontier |

---

## Lean 4.36.0 formal verification

Both copies of `wave7a_nonstring_theorems.lean` compile with zero warnings, zero unfinished proofs, and standard axioms only (`[]` for `second_sheet_ghost_persistence` and `[propext, Classical.choice, Quot.sound]` for the remaining five declarations). Each theorem proves an exact structural mechanism observed in the 4D bootstrap:

1. `rank1_zero_diag_forces_zero_offdiag`: Vanishing diagonal spectral weight `g_11 = 0` combined with $2\times 2$ determinant positivity `g_11 g_22 - g_12^2 >= 0` forces `g_12 = 0`, ruling out nonzero off-diagonal `a_3` or `g_{S24}` perturbations whenever Type II Virasoro-Shapiro has `rho_0+ = 0`.
2. `rank1_gram_perturbation_identity_and_lock`: Exact expansion of `det([[a^2 + c d_11, a b + c d_12], [a b + c d_12, b^2 + c d_22]])` proves `c = 0` whenever the rank-1 tangent vanishes and `d_11 d_22 < d_12^2`.
3. `fwc_elastic_width_wall`: Coupling constant `G_N > 0` cancels between the peak resonance residue and gravitational self-energy width, enforcing `c_Gamma >= 1/4` at the leading `n = 1`, `J = 0` pole regardless of `G_N`.
4. `second_sheet_ghost_persistence`: A negative residue ghost (`c_ghost < 0`) with positive broadening `Gamma > 0` preserves negative peak sign `c_ghost * Gamma < 0`.
5. `regime2_gram_discriminant_bound`: Sylvester quadratic equivalence for positive diagonal `g_11 > 0`, explicit negative vector witness `(-g_12, g_11)` when `det < 0`, and the rank-shifting diagonal perturbation formula `det(M + c E_11) = det(M) + c d_11 g_22`.
6. `helicity_split_2x2_psd`: Exact equivalence between parity-split spectral nonnegativity (`rho_0+ >= 0`, `rho_0- >= 0`) and `|c_h| <= c_f`, plus coupled determinant propagation `K^2 g_04^2 <= c_f rho_4+`.

---

## Read-only audit of Moonshot 2 deliverables

We audited Moonshot 2 without altering any file in `exploratory/nonstring_4d_graviton/` or `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot2-regime2-finitewidth-4d-2026-12-01/`.

- **Numerical integrity:** All four JSON outputs contain zero `NaN` entries and zero occurrences of forbidden tokens. Only one non-finite `Infinity` value appears across all four files, located inside the explicitly rejected negative control `CHR_lam05` (`gate2_delta_arc_p2_007`) in `prongB1_finite_width_results.json`.
- **Gate reproduction:** `unitA1` reproduces the exact `W / tr5` identity (`9.18e-41`) and `VS - EH` multi-line crossing (`multiline_crossing_Co_max_rel_diff = 9.26e-4`). `prongA` passes `VS - EH` in `FullDegen_AllowN1` (`in_max_rel = 5.84e-5`) while certifying infeasibility in `SpinCap_NoN1` (`dual_LB = 0.766`) and rejecting `NEG_DoublePole_n2` (`dual_LB = 0.422`). `prongB1` verifies `zero_physical_sheet_poles = True`, passes `VS + 5.0 H_3^(2)` (`c_Gamma >= 0.25`, `15/20` grid points), and rejects `Coon_q085` and `Curved_n085` (`0/20` pass). `prongB2` verifies the Bosonic rank-1 control (`ratio_err < 1e-70`), `8` passing helicity-split models, and `2` failing obstructed controls (`first_fail_n` at `1` and `2`).
- **Fonts and hygiene:** `/opt/homebrew/bin/pdffonts` confirms all four Moonshot 2 PDF figures embed only `ArialMT` and `Arial-BoldMT`. Both copies of `decisions.tsv` satisfy the 6-column schema, and `git diff --name-only 1bae6e2` across all manuscripts and presentations is empty.

---

## Coupled 2x2 Gram extension (`n = 2..12`) and helicity-split extension (`n = 1..28`)

![Wave 7A high-order coupled 2x2 unitarity extension](artifacts/wave7a-nonstring-verdict-2026-12-01/figures/fig1_wave7a_coupled_gram_and_helicity_n28.png)

### 110-digit coupled `|hh>, |h sigma_1>` extension (`n = 2..12`)

Using precomputed 110-digit Gauss-Jacobi quadrature tables (`36` tables loaded), we computed all `77` partial-wave Gram blocks across `n = 2..12` and projected `(n^4) * res` for `S_{2,4}` and `H_3^{(2)}` in `D4_s`.

1. **Persistent Rank-1 trajectory:** Every leading Regge state `J_lead = 2n - 2` (`n = 2..12`) satisfies `|lambda_min / G_11| < 5e-106`, confirming exact Rank-1 factorization at all 11 levels. Both `S_{2,4}` (`<= 4.31e-113`) and `H_3^{(2)}` (`<= 3.40e-109`) vanish identically on `J = 2n - 2`, avoiding Lean Theorem 2 collapse.
2. **Smooth subleading decay:** On subleading spins (`J <= 2n - 4`), the minimum Cauchy-Schwarz margin `min(lambda_min / G_11)` decreases monotonically from `1.00000` (`n = 2`) to `0.93634` (`n = 5`), `0.85709` (`n = 10`), and `0.82878` (`n = 12`).
3. **Coupled `J >= 2` tightening vs joint `J >= 0` lock:** Because `|h - sigma_1| = 2`, the spin-0 sector has `G_22 = 0` (`1x1` block). On `J >= 2`, the coupled $2\times 2$ determinant narrows `S_{2,4}` from `[-21.717048, +10.186567]` (uncoupled `J >= 2`) to `[-21.708091, +10.163490]` and narrows `H_3^{(2)}` from `[-50.000000, +40.779356]` to `[-48.884298, +40.779300]`. Including `J = 0` locks the joint windows at `[-3.262195, +2.545455]` (`S_{2,4}`) and `[-10.000000, +11.187509]` (`H_3^{(2)}`) with zero new violations through `n = 12`.
4. **Rank-1 negative controls:** Adding `0.01 a_3` or `g_{S24}` to Type II Virasoro-Shapiro triggers immediate rank-1 failure at `n = 1` and `n = 2` (`min_2x2_det_rel = -1.0`), matching Lean Theorems 1 and 2.

### 80-digit non-10D helicity-split extension (`n_max = 28`, `J <= 60`)

Extending the 80-digit coupled 3-helicity (`f, g, h`) audit from `n_max = 20` (`J <= 44`) to `n_max = 28` (`J <= 60`, `7.73s`) leaves all eight non-10D survivor windows intact with unchanged minimum determinants: `Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65` holds `min_2x2_det_rel = +0.279318` inside Attack 1 bounds, and `Heterotic + c_g g_{S24}` (`a_3 = 0`) retains `max |c_g| = 3.2578284316612165` identically across `n = 1..28`.

---

## Level-3 (`n_exact = 3`) global Cauchy and `(3,1)/(3,2)/(3,3)` double poles

![Wave 7A Level-3 global Cauchy verification and finite-width elastic obstruction](artifacts/wave7a-nonstring-verdict-2026-12-01/figures/fig2_wave7a_level3_cauchy_and_width_wall.png)

We upgraded `GlobalPartialFractionCauchyModel` from `n_exact = 2` to `n_exact = 3` (`n_max_cauchy = 28`), adding explicit `n = 3` channel residues across all 3 massive orbits and `(3,1)`, `(3,2)`, `(3,3)` double-pole crossing constraints (`2,719` total rows).

| Regime (`n_exact`) | Columns (`overdet`) | `VS - EH` `in_max` (`dual_LB`) | `S_{2,4}` `in_max` (`dp_L3`) | `H_3^{(2)}` `in_max` (`dp_L3`) | `NEG_DoublePole_n2` `dual_LB` | `NEG_Spin2_n2_viol` `dual_LB` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `SpinCap_NoN1` (`n_ex = 2`) | `428` (`4.30x`) | `1.00e+00` (`0.791`) | `2.26e-4` (`n/a`) | `1.15e-4` (`n/a`) | `0.418` | `4.75e-3` |
| `SpinCap_NoN1` (`n_ex = 3`) | `821` (`3.31x`) | `1.00e+00` (`0.790`) | `2.61e-4` (`2.61e-4`) | `7.91e-5` (`7.44e-5`) | `0.422` | `9.06e-4` |
| `SpinCap_AllowN1` (`n_ex = 3`) | `1,383` (`1.97x`) | `7.74e-2` (`0.0248`) | `1.73e-3` (`1.73e-3`) | `7.69e-4` (`7.69e-4`) | `0.422` | `1.66e-3` |
| `FullDegen_NoN1` (`n_ex = 3`) | `2,149` (`1.27x`) | `1.00e+00` (`0.803`) | `1.22e-4` (`1.20e-4`) | `2.75e-5` (`2.75e-5`) | `0.422` | `5.61e-4` |

Two findings follow from the Level-3 upgrade:

1. In both `NoN1` regimes (`SpinCap_NoN1_nExact3` and `FullDegen_NoN1_nExact3`), `S_{2,4}` and `H_3^{(2)}` satisfy Level-3 double-pole crossing (`dp_L3 <= 2.61e-4`) while `VS - EH` (`dual_LB = 0.790` to `0.803`) and `NEG_DoublePole_n2` (`dual_LB = 0.422`) stay strongly excluded.
2. In `SpinCap_AllowN1_nExact3`, massless boundaries (`bnd = 1.51e-4` for `S_{2,4}`, `7.74e-5` for `H_3^{(2)}`) remain accurate, whereas Level-3 double-pole residuals rise modestly (`dp_L3 = 1.73e-3` for `S_{2,4}`, `7.69e-4` for `H_3^{(2)}`, `dual_LB = 2.30e-4` and `1.19e-4`) while still sitting `108x` to `3,546x` below the `NEG_DoublePole_n2` obstruction (`0.422`) and `14x` to `208x` below `VS - EH` (`NoN1`). Whether spin-capped partial fractions persist identically at `n >= 4` stays open under Tier 3.

---

## Verification summary and artifacts

All post-edit checks passed with zero skipped tests, zero non-Arial PDF fonts, and zero forbidden tokens:
- `/Users/ricfulop/.elan/bin/lean` on repo and artifact `wave7a_nonstring_theorems.lean`: exit `0`, `6/6` theorems proved, `0` warnings, `0` `sorry`.
- `PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v exploratory/wave7a_nonstring_verdict/test_wave7a_nonstring_verdict.py`: `4 passed in 5.19s` (`0` failed, `0` skipped).
- `/opt/homebrew/bin/pdffonts` on both Wave 7A figure PDFs: strictly `Arial-BoldMT` and `ArialMT` (`emb = yes`, `sub = yes`, `0` Type 3); visual inspection of both 300-dpi PNGs verified zero overlapping text or clipping.
- Artifacts: <file path="artifacts/wave7a-nonstring-verdict-2026-12-01/results_wave7a_nonstring_verdict.json" />, <file path="artifacts/wave7a-nonstring-verdict-2026-12-01/wave7a_nonstring_theorems.lean" />, <file path="artifacts/wave7a-nonstring-verdict-2026-12-01/report.md" />, <file path="artifacts/wave7a-nonstring-verdict-2026-12-01/figures/fig1_wave7a_coupled_gram_and_helicity_n28.png" />, and <file path="artifacts/wave7a-nonstring-verdict-2026-12-01/figures/fig2_wave7a_level3_cauchy_and_width_wall.png" />.
