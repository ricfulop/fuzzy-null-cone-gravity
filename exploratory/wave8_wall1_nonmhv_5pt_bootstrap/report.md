# Wave 8 Wall 1 Report: Non-MHV 5-Point Bootstrap, Coupled Double-Pole Unitarity, and Non-String 4D Deformation Search

**Bottom line:** After constructing the exact 5-point Heterotic KLT amplitude $M_5^{\mathrm{Het}}(1^-2^-3^+4^+5^+)$, resolving the Window (i) `sigma_2^2 H_3^(2)` `n=2, J=4` ghost (`1/525` vs `0` in Type II VS), solving the `2x2` Clarabel Gram SDP (`|c_g| <= 2.3036` on Heterotic vs `2.10e-8` on Type II VS), and screening non-string 4D deformations across four independent gates, **Wall 1 remains closed at five points**: only linear Type II Virasoro-Shapiro (`g0 = 2.4041`) and Heterotic KLT (`g0 = 3.4041`) pass all four gates, whereas every surviving 4-point non-string deformation fails Gate 4 (5-point consistency) or Gate 3 (dispersive 4-point crossing / B2 arc positivity).

---

## 1. Plain-English Outcome

Before Wave 8, two apparent cracks in Wall 1 remained open:
1. **Window (i) and Window (ii):** Could 5-point couplings $(c_h, c_g)$ be turned on inside Type II Virasoro-Shapiro or Heterotic string theory, or tested on the non-MHV `(-++++)` channel where Weinberg soft limits vanish in pure Einstein-Hilbert?
2. **Non-string 4-point deformations:** Could multi-family sums (`VS+Multi`, `Het+Multi`), nonlinear Bent Regge trajectories, shifted/CHR trajectories, or `Curved`/`Shifted` Finite-Width (`FW-B`) deformations clear both 4-point dispersive bounds and 5-point consistency?

Wave 8 resolves both questions negatively:
- **Window (i) (`sigma_2^2 * H_3^(2)`)** is killed cleanly on Type II Virasoro-Shapiro by a pure spin-4 partial-wave obstruction at level $n=2, J=4$ (exact rational coefficient `1/525` against `0` in Type II VS, forcing `c_h = 0`), and it violates 5-point BCFW shift-invariance (`2.252e-5`) and reference-spinor independence (`1.013e-2`) in `M_5(-++++)`.
- **Window (ii) (`(stu)^2 S_24`)** survives the `2x2` Heterotic Gram SDP at `N_cut <= 8` (`|c_g| <= 2.3036`, Schur-verified to `1.41e-13`) and the finite non-degenerate 5-point double-pole factorization control, yet breaks 5-point BCFW shift-invariance (`0.9996`, `1.0101`), reference-spinor independence (`0.9657`), and `O(z^{-2})` soft-theorem universality (`beta_cov = -10.66, -11.99, -6.55`).
- **Four-gate non-string screen:** Several non-string families clear Gates 1–3 at four points (`VS+Multi`, `Het+Multi`, `Win2`, `FW-B`), and Curved `FW-B` explicitly develops a negative partial-wave ghost (`-0.0453` at `n=20, J=17`), while Bent Regge (`0.85, 0.90` -> `-1.38e-3, -1.65e-6` in `D4_d22`; `1.05, 1.10` -> `1.03e-3, 1.92e-3` crossing defect) and Shifted/CHR (`2.74e-3` crossing defect, `12.53` `B2` arc deficit at `lam=2, rho=1.25`) fail earlier gates.

---

## 2. Prong 1: Exact 5-Point MHV / Heterotic KLT and Non-MHV BCFW Soft Audit

Implemented in [`prong1_nonmhv_5pt_bcfw_soft.py`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/prong1_nonmhv_5pt_bcfw_soft.py) (runtime `201.43s`), output in [`prong1_nonmhv_5pt_results.json`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/prong1_nonmhv_5pt_results.json), and plotted in [`fig1_nonmhv_5pt_bcfw_and_soft.png`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/figures/fig1_nonmhv_5pt_bcfw_and_soft.png).

### 2.1 Exact 5-Point MHV & Heterotic KLT Construction

We constructed $M_5^{\mathrm{Het}}(1^-2^-3^+4^+5^+)$ via the exact 5-point KLT kernel pairing $A_5^{\mathrm{open\ super}}$ with the 5-point open bosonic disk amplitude reduced to the 2D basis $(I_1, I_2)$ through 432-monomial IBP/PF relations at `dps=65` (upgraded to `dps=70`, collinear offset `eps_c = 1e-12` for high-precision collinear scaling checks).

| Amplitude (`1^-2^-3^+4^+5^+`) | `(-+)_6` col. | `(++)_3` col. | `<12>` pole | Antiholo max | Soft `S0` | Soft `S0+S1` | BCFW `beta` (`[1,2>`, `<1,2]`, `[2,3>`) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `Pure_EH` | `3.03e-20` | `1.54e-20` | `1.29e-165` | `1.02e-23` | `2.52e-7` | `2.42e-12` | `-1.9996`, `-2.0004`, `-1.9998` |
| `TypeII_VS` | `3.03e-20` | `1.54e-20` | `1.29e-165` | `1.01e-23` | `2.52e-7` | `2.42e-12` | `-1.9138`, `-2.0613`, `-1.9540` |
| `Heterotic_KLT` | `3.04e-12` | `1.18e-3` | `2.56e-71` | `9.96e-16` | `2.52e-7` | `2.42e-12` | `-1.9138`, `-2.0613`, `-1.9540` |

Additional `Heterotic_KLT` invariants:
- **Bose symmetry:** `bose_12 = 1.33e-68`, `bose_34 = 1.84e-69`.
- **Low-energy match:** `low_E(0.08) vs EH = 3.34e-9`.
- **Dilaton channel explanation of `(++)_3 = 1.18e-3`:** Halving momentum scale on the `(3,4)` `(+ +)` collinear slice from `scale = 0.45` (`0.0011889`) to `scale = 0.225` (`4.652e-6`) yields ratio `0.0039128` against exact `(1/2)^8 = 1/256 = 0.00390625`, confirming the expected Heterotic $\alpha'^2 s^2$ dilaton subleading channel while all six `(-+)` graviton channels agree to `3.04e-12`.

### 2.2 Non-MHV `M_5(-++++)` BCFW, Reference-Spinor, and Soft Audit

| `M_5(-++++)` Probe | `shift_var` | `xi_dep` | `leg1_S01` (`cov`) | Covariant / `beta_cov` Diagnostics |
| --- | ---: | ---: | ---: | --- |
| `R4_local_1` | `9.626e-50` | `9.761e-49` | `5.089e-41` | Exact BCFW & Weinberg soft baseline |
| `D4R4_local_sig2` | `9.720e-50` | — | `6.559e-14` | Exact BCFW baseline |
| `D6R4_local_stu` | `0.9672` | `0.9887` | — | `beta_cov[2,3> = 5.98` |
| `Win1_H3_m2` | `2.252e-5` | `1.013e-2` | `3.003e-15` | `beta_cov[2,3> = 3.86` |
| `Window (ii) (stu)^2 S24` | `0.9996` (`02 vs 03`), `1.0101` (`02 vs 12`) | `0.9657` | `6.17e-6` | `cov_[12]=1.55e-6`, `cov_[13]=1.46e-5`, `cov_[23]=3.71e-2`, `beta_cov = -10.66, -11.99, -6.55` |

Both candidate non-MHV windows (`Win1_H3_m2` and `Window (ii) (stu)^2 S24`) fail shift-invariance and reference-spinor independence cleanly, whereas the local polynomial controls `R4_local_1` and `D4R4_local_sig2` pass at `~1e-50`.

---

## 3. Prong 2: Coupled Double-Pole Unitarity and Four-Gate Non-String Search

Implemented in [`prong2_5pt_double_pole_and_nonstring_search.py`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/prong2_5pt_double_pole_and_nonstring_search.py) (runtime `19.38s`), output in [`prong2_nonstring_search_results.json`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/prong2_nonstring_search_results.json), and plotted in [`fig2_double_pole_unitarity_and_nonstring_search.png`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/figures/fig2_double_pole_unitarity_and_nonstring_search.png).

### 3.1 Window (i), Window (ii) Clarabel Gram SDP, and 5-Point Double-Pole Factorization

- **Bosonic positive calibration (`Bosonic_K_cs = 1.0`):** `c0 = 1/280`, `c4 = 4.0`, `c04 = 1/sqrt(70)`.
- **Window (i) exact `n=2, J=4` ghost (`Win1 n=2..6`):** Earlier scalar `s^4 H_3^(2)` projections had `J_max = 2n-4`. By contrast, the $S_4$-invariant $M_4(++++) = \phi_4\,\sigma_2^2 H_3^{(2)}$ carries `deg_z = 2n` and deposits exact rational spin-4 weight `1/525 = 0.0019047619047619048` (`|c - 1/525| = 1.83e-53`) at `n=2, J=4`, versus `0.0` in `TypeII_VS` (forcing `c_h_max = 0.0` on Type II VS). On `Heterotic`, `c_(2,4) = 0.3047619` allows `|c_h|_max = 12.38095` at 4 points.
- **Window (ii) `2x2` Clarabel Gram SDP:**
  - `TypeII_VS`: `c_g_max = 2.10e-8` (`n=4, J=8` / `n=2, J=4` zero diagonal `r0p=0`).
  - `Heterotic`: `c_g_max(N=2,4,6,8) = [7.9201, 2.3036, 2.3036, 2.3036]` (`driving_level: n=4, J=4`, `sdp_vs_schur_diff = 1.41e-13`), alongside a 16-ray joint `(c_g, c_h)` ellipse solved at `N_cut = 8`.
- **5-Point Double-Pole Control:** On non-degenerate kinematics across cascade double poles `(n,m) in {(2,1),(3,1),(3,2),(4,2)}`, the extracted double-pole residues are `[1.7262, 0.7976, 6.5328, 2.0202]` with rank-1 factorization `det_rel < 1e-50`.

### 3.2 Four-Gate Non-String 4D Search Scorecard

Families are tested sequentially against:
- **Gate 1:** Partial-wave positivity across `D4_s`, `D4_d22`, `D4_d44` plus `2x2` PSD unitarity.
- **Gate 2:** Attack 1 `R=12` Wilson islands (`std g0 <= 34.6939`, `pg_gap4 <= 9.2010`, `no_j0 <= 5.5492`).
- **Gate 3:** CEMZ Shapiro delay (`Re delta >= 0`), Regge intercept (`j(-0.37) < 2`), and 4-point crossing defect (`< 1e-5`).
- **Gate 4:** 5-point factorization / BCFW consistency.

| Candidate Family | Gate 1 | Gate 2 | Gate 3 | Gate 4 | Key Measured Evidence |
| --- | :---: | :---: | :---: | :---: | --- |
| `Type II VS (Ctrl)` | PASS | PASS | PASS | PASS | `g0 = 2.4041`, `j(-0.37) = 1.253`, linear crossing `9.07e-8` |
| `Heterotic KLT (Ctrl)` | PASS | PASS | PASS | PASS | `g0 = 3.4041`, exact 5-pt KLT + Bose symmetry |
| `VS+Multi` | PASS | PASS | PASS | FAIL | `g0 = 2.5098`, `Re delta >= 0.101`, `j(-0.37) = 1.39` |
| `Het+Multi` | PASS | PASS | PASS | FAIL | `g0 = 3.4951`, `Re delta >= 0.094`, `j = 1.52` |
| `Win2` | PASS | PASS | PASS | FAIL | `|c_g| <= 2.3036`; fails 5-pt BCFW / `xi` / soft |
| `FW-B (VS/H3)` | PASS* | PASS* | PASS* | FAIL | `Re delta >= 0.506`; `Curved FW-B ghost = -0.0453` (`n=20, J=17`) |
| `Bent Regge` (`0.85, 0.90`) | FAIL | — | — | — | `D4_d22` ghosts `-1.38e-3`, `-1.65e-6` |
| `Bent Regge` (`1.05, 1.10`) | PASS | PASS | FAIL | — | 4-pt crossing defects `1.03e-3`, `1.92e-3` (vs linear `9.07e-8`) |
| `Shifted / CHR` | PASS | — | FAIL | FAIL | 4-pt crossing `2.74e-3`; `B2` arc deficit `12.53` (`lam=2, rho=1.25`) |

\*`FW-B (VS/H3)` clears the flat 4-point gates on the baseline slice, while its `Curved` extension fails `n=20, J=17` positivity (`-0.0453`).

---

## 4. Formal Verification (Lean 4.36.0) and Automated Checks

- **Lean 4:** [`wall1_nonmhv_5pt_theorems.lean`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/wall1_nonmhv_5pt_theorems.lean) verifies 9 machine-checked theorems (`0` warnings, `0` `sorry`): `weinberg_soft_nonvanishing_no_klt`, `block_psd_zero_diag_forces_zero_offdiag`, `schur_3x3_rank1_coupling_vanishing`, `bcfw_residue_plus_boundary_conservation`, `win1_typeII_n2_spin4_ghost_obstruction`, `quadratic_2x2_psd_positivity_certificate` (`[propext]`), `catch_c2_exact_degree_theorem`, `win1_rational_n2_j4_nonzero_certificate`, and `four_gate_conjunction_exclusion` (`does not depend on any axioms`).
- **Pytest:** [`test_wall1_nonmhv_5pt.py`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/test_wall1_nonmhv_5pt.py) passes `7/7` tests.
- **Figures & Fonts:** [`fig1_nonmhv_5pt_bcfw_and_soft.pdf`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/figures/fig1_nonmhv_5pt_bcfw_and_soft.pdf) and [`fig2_double_pole_unitarity_and_nonstring_search.pdf`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/figures/fig2_double_pole_unitarity_and_nonstring_search.pdf) use strictly embedded `Arial-BoldMT` + `ArialMT` fonts (`pdffonts` verified), and PNG renders passed visual inspection.
- **Decisions log:** [`decisions.tsv`](file:///Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_032ffc3c-cb0d-45cc-8a8d-58acc05d852d/exploratory/wave8_wall1_nonmhv_5pt_bootstrap/decisions.tsv).
