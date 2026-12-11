# Wave 58 Track 2: Einstein 1PM/2PM Light-Bending Equivalence and Crossing-Symmetric 1-Loop Dispersion Causality (`W58-EINSTEIN-LIGHTBENDING-1LOOP-DISPERSION`)

**Frozen Verdict:** `EINSTEIN_1LOOP_PARTIALLY_CLOSED`
**Baseline Commit:** `2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3` (PR #146)
**Task-0 Immutable Freeze Commit:** `847e08af54fa06394433cf08f07f9b151e1834d6` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` in both lane and mirror, preserved byte-unchanged through final `HEAD`)
**Compute Custody:** Strictly local single-machine CPU (`$0` paid spend, `0` Spark launches, `0` GigaLean VBM writes, `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`).

---

## Executive Summary

Following Einstein's 1PM/2PM light-bending equivalence and the crossing-symmetric 1-loop dispersion analysis from PR #139 and PR #142, this track closes the missing ordered crossed mixed-species 4D KLT Born amplitudes, implements PR #142's `sinpi(eg)` backward-pole kernel fix, benchmarks the universal massless GR IR light-bending and Shapiro sector against solar, Cassini, and VLBI observations, computes the IR-subtracted heavy Friedrichs-Regge `s + u` dispersive phase across `b / R_s in {1, 2, 5, 10}` and energies up to `alpha = 1000`, and verifies strict Einstein causality (`Delta t >= 0`) and unitarity (`||S_el|| <= 1`) on physical gauge-invariant projected elastic (`P_el Q P_el`) and one-sided causal (`W S`) EWS observables.

Under the frozen Task-0 gate (`design_gate.json`), the evidence classifies directly from disk (`results/evidence.json`) as **`EINSTEIN_1LOOP_PARTIALLY_CLOSED`**:
- All **L1**, **L2**, and **L3** physical, formal, and verification gates pass with zero causality or unitarity obstructions.
- The two genuine open theoretical boundaries -- the unknown twice-subtracted polynomial constant `c_2(t)` (which grows relative to the Regge-softened heavy-UV integral at high `alpha`) and the non-factorized massless two-graviton box-vs-triangle remainder -- remain explicitly tracked and unclosed (`c2_uniquely_fixed = false`, `massless_2grav_nonfactorized_closed = false`), preventing premature promotion to `EINSTEIN_1LOOP_CAUSAL_UV_VERIFIED`.

---

## L1. `sinpi(eg)`-Fixed Kernel and Ordered Crossed Mixed-Species 4D KLT Born Amplitudes

### L1a. Backward-Pole Kernel Fix (`kernel_l1.py`)

Evaluating `sinpi(eg), cospi(eg)` at the symmetric argument `eg = min(yg, zg)` rather than `yg = x * theta` eliminates the float64 cancellation on the backward boundary layer `theta = 1 - q` (`q ~ 1e-13`) identified in PR #142 (`results/pillar_l1.json`):

| Diagnostic | Buggy `sinpi(yg)` | Fixed `sinpi(eg)` | Improvement |
| --- | ---: | ---: | ---: |
| `bare_v_minus_1` `theta <-> 1-theta` max rel error (`q >= 1e-13`) | `9.69e-04` | `0.0` (exact) | exact |
| Forward `hh_pp` cut vs transverse pole (`alpha = 316.23`) | `1.305e-05` | `3.485e-10` | `37,434x` |
| `hh_pp, 2J=0` `lvl1 -> lvl2` drift (`alpha = 1000`) | `5.1223` | `2.619e-09` | `1.96e9x` |
| Converged `hh_pp, 2J=0` perturbative deficit (`alpha = 1000`) | `-238670.130827` | `-238671.85392503` | exact lock |
| `hg_pp, 2J=2` perturbative deficit (`alpha = 1000`) | `-238667.081418617` | `-238667.081418617` | exact match |
| 26-probe 60-digit `mpmath` Gamma-product reflection max rel err | `3.64e-14` | `3.64e-14` | verified |

### L1b. First-Principles 4D KLT Ordered Crossed Mixed-Species Born Amplitudes (`klt_mixed_l1.py`)

PR #139 mapped the three coupled opposite-helicity annihilation amplitudes (`hh_to_gg_pm`, `hh_to_psi_pm`, `gg_to_psi_pm`) under `(2 4)` crossing at fixed `t = s_13` to ordered mixed-species transitions (`h+g+ -> g+h+`, `h+psi+ -> psi+h+`, `g+psi+ -> psi+g+`) but left those crossed amplitudes unconstructed. We construct all `6` ordered crossed mixed-species amplitudes (3 processes and their 3 parity conjugates) plus their `6` annihilation sources (`12` channels total) directly from BOTH covariant Feynman-gauge color-ordered 4-point Yang-Mills/scalar/fermion diagrams via KLT (`M_4 = -s_12 A_L(1,2,3,4) A_R(1,2,4,3)`, with exact dilaton-canceling two-flavor scalar quartic matching for pure Einstein-Maxwell-Dirac `g+psi+ -> psi+g+`) AND closed-form 4D spinor-helicity expressions.

Across `12` distinct 4D CM kinematic configurations per channel and `6` complexified 16-point Cauchy-contour soft/pole families:

| Ordered Crossed Process | `(2 4)` Source | Gauge Ward (`eps -> p`) | Ref-Spinor Indep. | Soft / `u`-Pole Fact. | Exact `s <-> u` Crossing | Little-Group Scaling |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `h+ g+ -> g+ h+` (`hg_to_gh_pp`) | `hh_to_gg_pm` | `2.65e-14` | `1.14e-14` | `1.18e-15` | `6.65e-16` | `1.07e-15` |
| `h- g- -> g- h-` (`hg_to_gh_mm`) | `hh_to_gg_mp` | `3.15e-14` | `1.68e-14` | `1.68e-15` | `6.50e-16` | `2.46e-15` |
| `h+ psi+ -> psi+ h+` (`hpsi_to_psih_pp`) | `hh_to_psi_pm` | `2.42e-14` | `1.39e-14` | `1.34e-15` | `9.08e-16` | `9.69e-16` |
| `h- psi- -> psi- h-` (`hpsi_to_psih_mm`) | `hh_to_psi_mp` | `3.15e-14` | `1.39e-14` | `1.69e-15` | `9.23e-16` | `2.14e-15` |
| `g+ psi+ -> psi+ g+` (`gpsi_to_psig_pp`) | `gg_to_psi_pm` | `5.84e-15` | `2.83e-15` | `4.68e-16` | `5.75e-16` | `1.05e-15` |
| `g- psi- -> psi- g-` (`gpsi_to_psig_mm`) | `gg_to_psi_mp` | `5.18e-15` | `3.50e-15` | `2.34e-16` | `5.75e-16` | `1.28e-15` |

Maximum residuals across all 12 channels: covariant Feynman vs spinor-helicity `1.12e-14`, on-shell gauge Ward (`eps_i -> p_i`) `4.66e-14`, Weinberg soft-graviton / `u`-channel graviton pole factorization `1.69e-15`, exact `(2 4)` `s <-> u` crossing `9.23e-16`, and little-group scaling `2.46e-15` (all strictly `< 1e-13`).

![L1 sinpi(eg) kernel fix and 4D KLT mixed-species identities](figures/01_l1_sinpi_fix_and_klt_crossing.png)

*Figure 1.* **(a)** Relative error and convergence drift comparison showing the `37,434x` forward-cut improvement (`3.49e-10`) and `1.96e9x` `hh_pp, 2J=0` improvement (`1.10e-14` relative, `2.62e-9` absolute) from the `sinpi(eg)` fix. **(b)** Max relative residuals across all 6 ordered crossed mixed-species 4D KLT channels clearing the frozen `1e-13` gate on every identity. Vector PDF: `figures/01_l1_sinpi_fix_and_klt_crossing.pdf`.

---

## L2. IR-Factorized `s + u` Heavy-Cut Dispersion, Einstein 1PM/2PM Lensing, and Causal EWS Observables

### L2a. Universal Massless GR IR Sector: Einstein 1PM/2PM Light Bending & Shapiro Delay

Splitting the universal massless GR IR sector from the heavy UV cut reproduces all weak-field Einstein benchmarks (`results/pillar_l2.json`):
- **1PM Einstein Light Deflection & Equivalence Principle:** Leading `t -> 0` pole residues of `hh_pp` (spin-2), `hg_pp` (spin-1), and `hpsi_32` (spin-1/2) coincide identically (`max rel diff = 0.0`), yielding `theta_1PM = 4 G M / (c^2 b) = 1.75119''` at the solar limb (`b = R_sun`), consistent with VLBI (`gamma - 1 = (-0.8 +/- 1.2)e-4`, `0.667 sigma`).
- **2PM Schwarzschild Deflection:** Independent turning-point geodesic quadrature (`2 I_1 + 3 I_2 = 11.780972450961725`, rel err `2.22e-16` vs `15 pi / 4`) and 2D Bessel-Laplace Fourier transform of the GR triangle `1/|q|` residue (`11.780972450955833` at `eps/b = 1e-6`, rel err `5.00e-13`) yield `theta_2PM = 15 pi G^2 M^2 / (4 c^4 b^2) = 10.947 uas` at the solar limb (`theta_2PM / theta_1PM = 6.251e-6`).
- **Positive Shapiro Delay & Cassini Benchmark:** At the Cassini June 2002 conjunction (`b = 1.6 R_sun`, `r_E = 1.016 AU`, `r_R = 8.43 AU`), GR yields a strictly positive round-trip Shapiro delay `Delta t_Shapiro = +262.74 us` (`+131.37 us` one-way), matching Bertotti, Iess & Tortora (2003) (`gamma - 1 = (2.1 +/- 2.3)e-5`) at `0.913 sigma`.
- **UV Scale Suppression at Astrophysical Scales:** At `M_SMG = 3.29e15 GeV`, `(ell_UV / R_sun)^2 = 7.43e-81` (`3.55e-83` at `Lambda_sp = 4.76e16 GeV`), proving complete compatibility with solar, Cassini, and VLBI constraints while isolating heavy-UV dispersion to the strong-scattering regime `b / R_s in {1, 2, 5, 10}` and `alpha = s / M^2 <= 1000`.

### L2b. IR-Subtracted Heavy Friedrichs-Regge `s + u` Dispersion on `0 < -t < 2 M^2`

- **Open Analyticity Strip:** Removing the massless `1/t` exchange leaves heavy cuts starting at `s', u' >= M^2`, opening the symmetric real analyticity strip `s' in (q^2 - M^2, M^2)` around `s_0 = q^2 / 2` if and only if `0 < q^2 = -t < 2 M^2` (`10/10` strip points verified, compact Friedrichs bump dispersion matches exact Stieltjes sum to `5.55e-16`).
- **Absolute Twice-Subtracted UV Convergence:** Across `q^2 in [0.05, 1.90]`, the high-`s` heavy Friedrichs-Regge spectral slope lies strictly below `2` (`1.7087 < 1.80` at `q^2 = 0.25`; max `1.9391 < 2.0` at `q^2 = 0.05`; dual quadrature drift `4.29e-7`).
- **Impact-Parameter Dispersive Phase & `c_2(t)` Sensitivity:** Integrating over the simultaneous physical forward hemisphere and open analyticity strip `0 < q^2 < min(alpha/2, 2 M^2)` across all `11` energies (`alpha in [1e-3, 1000]`), `4` impact ratios (`b / R_s in {1, 2, 5, 10}`), and `2` sub-ceiling UV masses (`M_SMG`, `Lambda_sp`, `88` anchors total) shows clean `O(s^2 / M^4)` IR decoupling (`Re delta_1(UV) = +9.27e-17` at `alpha = 1e-3`, `Lambda_sp, b/R_s = 1`), smooth cut turn-on above `alpha = 1` (`Im delta_1(UV) = +3.22e-11` at `alpha = 2.5` to `+1.17e-8` at `alpha = 1000`), and transparent sensitivity to the open subtraction constant `c_2(t)` (`|c_2 = +/- 1|` relative width growing from `0.108` at `alpha = 1e-3` to `8.916` at `alpha = 1000` because `c_2 nu^2` grows as `s^2` faster than the Regge-softened dispersive integral).

### L2c. Physical Causal EWS Observables (`P_el Q P_el`, `W S`) vs Unphysical `W S W^dag` Artifact

Evaluating all `88` impact-parameter unitary causal dilations plus `5` causal Breit-Wigner widths (`Gamma in {10, 2, 0.5, 0.1, 0.04}`) on the strongly inelastic coupled `3x3, 2J=8` partial-wave block at `alpha = 10` (`93` EWS checks total, `max ||S_el|| = 1.0 <= 1 + 1e-9`, max unitarity error `7.82e-16`, max optical error `3.92e-16`, max `Delta^2` error `7.08e-17`):
- **Physical projected elastic observable `P_el Q P_el`:** Strictly nonnegative across all `93/93` evaluations (`min = +2.096e-4 M_P^-1` on the 88-anchor grid, `+0.2383 -> +1.1709 M^-1` on the coupled `3x3` block under causal Breit-Wigner factors; minimum causal shift `>= 0.0`). Remains strictly positive (`>= +2.095e-4`) even across `c_2 in [-1, +1]`.
- **Physical one-sided causal outgoing observable `W S`:** Strictly nonnegative across all `93/93` evaluations (`min = +2.096e-4 M_P^-1` on the 88-anchor grid, `+0.2326 -> +0.2383 M^-1` on the coupled `3x3` block; minimum causal shift `>= 0.0`, shifting `+0.2693 .. +0.2750` above the undressed `K_XX = 0` dark-sector baseline `-0.0367`).
- **Unphysical two-sided conjugation artifact `W S W^dag`:** Explicitly reproduced on the coupled `3x3, 2J=8` block (`min eig = -0.044` at `Gamma = 10` plunging to **`-11.532`** at `Gamma = 0.04` via the `-sigma_max(S_in)` mode of traceless `Delta = S^dag P_X S - P_X`, while `S_el` and inelastic flux stay invariant).

![L2 heavy-UV dispersion and causal EWS observables vs two-sided artifact](figures/02_l2_heavy_dispersion_and_causal_ews.png)

*Figure 2.* **(a)** IR-subtracted heavy Friedrichs-Regge 1-loop dispersive phase magnitude across `alpha in [1e-3, 1000]` at `b / R_s = 1` for `Lambda_sp` and `M_SMG`, showing clean `O(s^2/M^4)` IR decoupling, heavy-cut turn-on above `alpha = 1`, and the transparent `c_2 in [-1, +1]` envelope. **(b)** Minimum EWS eigenvalues on the `alpha = 10, coupled 3x3, 2J=8` block contrasting strictly positive physical observables (`P_el Q_conj P_el` and `W S`) against the unphysical unbounded negative two-sided `W S W^dag` artifact. Vector PDF: `figures/02_l2_heavy_dispersion_and_causal_ews.pdf`.

---

## L3. Honest Boundary Ledger, Lean `4.36.0` Proofs, GigaLean Pins, and Verification

### Open Boundaries and Four-Regulator Non-Conflation
1. **Unknown Subtraction Constant `c_2(t)`:** The twice-subtracted heavy-cut dispersion determines the dispersive integral uniquely up to `c_2(t) nu^2`, whose relative weight reaches `8.92` at `alpha = 1000`. Fixing `c_2(t)` requires an independent UV-matching or arc-sum prescription (`c2_uniquely_fixed = false`).
2. **Massless Two-Graviton Non-Factorized Remainder:** While the universal 1PM Shapiro phase, massive 2PM triangle normalization, and heavy Friedrichs-Regge UV cut (`s', u' >= M^2`) are cleanly separated, the full on-shell massless two-graviton non-factorized box-vs-triangle quantum remainder at `s = u = 0` remains explicitly open (`massless_2grav_nonfactorized_closed = false`).
3. **Strict `R1..R4` Separation:** `R1` (Paper I Galerkin matrix cutoff, mass dim `0`, slope `0`), `R2` (Paper II binary Gaunt projection, mass dim `0`, slope `0`), `R3` (RG scale `k`, mass dim `1`, slope `+1`), and `R4` (discrete cavity representation level `k(A)`, mass dim `0`, slope `-2`) are formally separated (`slope_R3 * slope_R4 = -2 < 0`) and never equated. Finite-grid 1-loop dispersion and EWS checks are never promoted into an unconditional proof of all-loop 4D quantum gravity.

### Formal Certificates, Read-Only Pins, and Replay Custody
- **Lean `4.36.0` (`lean/Wave58EinsteinLightBending.lean`):** **`26`** substantive universally-quantified public theorems (`14` private constructive helpers, `0` imports, `0` sorry/admit, `0` axioms via `#print axioms` on all 40 declarations, `0` warnings under `-j1 -DwarningAsError=true`, `0` ground `decide` filler, **`26/26` live semantic mutations killed**).
- **Read-Only GigaLean Pins (`results/gigalean_pins.json`, `0` VBM writes):** **`5/5`** pins verified via HTTPS GET covering **`295` declarations** (`0` sorry, `0` axioms):
  - `leanprover-community/mathlib4`: `Mathlib/Algebra/Order/Ring/Defs.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `10` decls);
  - `leanprover-community/mathlib4`: `Mathlib/Algebra/Order/Field/Basic.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `139` decls);
  - `leanprover-community/mathlib4`: `Mathlib/LinearAlgebra/Matrix/PosDef.lean` (`c023b122913af98d2d33f8f20ace221de3b6688b`, `95` decls);
  - `ricfulop/fuzzy-null-cone-gravity`: `exploratory/wave49_cinf_eikonal_3pm_bridge/lean/Wave49.lean` (`8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`, `15` decls);
  - `ricfulop/fuzzy-null-cone-gravity`: `exploratory/wave25_X_U2_T1_photon_control_audit/lean/PhotonControlAudit.lean` (`8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`, `36` decls).
- **Dynamic Tamper Suite & Replay:** `37` fail-closed tamper vectors measured live in `assemble.py` + `47/47` pytest checks (`42` frozen Task-0 gate tests in `tests/test_gate.py` + `5` integration tests in `tests/test_integrity.py`). Lane (`exploratory/wave58_einstein_lightbending_1loop_dispersion/`) and mirror (`artifacts/wave58-einstein-lightbending-1loop-dispersion-2026-12-10/`) are byte-identical (`diff -rq` exit `0`) and pass full offline verification in lane, mirror, and a disposable single-branch simulated squash clone bracketed by unrelated sibling commits.
