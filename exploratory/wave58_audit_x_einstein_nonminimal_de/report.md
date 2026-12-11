# Wave 58 Track 1A: Independent Cross-Family Adversarial Audit of PR 152

**Frozen audit verdict: `AMENDED`.** Independent zero-import verification of PR 152 (`exploratory/wave58_einstein_nonminimal_sequestered_de/`, commit `e34e9d9952945b08879c50993fb4a7c5b1254a13`, target verdict `EINSTEIN_NONMINIMAL_DE_OBSTRUCTED`) finds zero decisive contradictions against PR 152's scoped headline claims. Fresh non-shallow clone replay passes cleanly (`40/40` pytest, `reproduce.py --check` exit 0). All 20 archived input SHA-256 digests, all 144 background grid branches (`129` stable expanding, `61` positive-density crossings), all 14 reference LCDM/CPL fits (`max |Delta chi^2| = 3.93e-11`), all 84 archived nonminimal optima (`max |Delta chi^2| = 1.07e-4` matching PR 152's documented `<= 1.1e-4` tight-tolerance shift), all 24 PR 152 Lean 4.36.0 theorems and 24 live mutations, all 5 live read-only GigaLean HTTPS GET pins (`0` VBM writes), and the non-Abelian `S_3` orbifold (`a0 = 669 - 320 = +349`, exact `SO(3,1)` Lorentz invariance, exact `Spin(6)` and `Spin(16)` double-cover lifts with zero `(-1)^F` obstruction, and `< 8.48e-94` full 18-block and direct Hamiltonian twisted-sector modular invariance across 3 generic modular points at 95 dps) all verify independently. All five counterfactual substitutions (`F0`, `F1`, `F2`, `F3`, `F123`) preserve `EINSTEIN_NONMINIMAL_DE_OBSTRUCTED` through PR 152's unchanged `verdict.py`.

However, four concrete verifier hardening gaps and physical scope amendments require **`AMENDED`** under the Task-0 frozen gate (`design_gate.json`, `verdict.py`, `tests/test_gate.py`, commit `5f16b049837afec97afda9363d688f4f08f93ae1`):

1. **Five live `reproduce.py` boundary bypasses and 13/31 standalone `verdict.py` acceptances (Probe 1):** PR 152 tightened its `evidence.json` type and input-blob guards relative to PR 141 (`18/18` broken-certificate, bool-coercion, `NaN`/`Inf`, duplicate-key, extra-key, and traversal tampers rejected by both `verdict.py` and `reproduce.py`; `5/5` input tampers caught by `reproduce.py`), but **5 of 31** hostile tampers bypass BOTH standalone `verdict.py` AND PR 152's live `reproduce.py` verifier (`likelihood.json` `converged=False` + forged `optimizer_status`/`feasible_trials`, boolean `False` inside `parameter_bounds` coerced by `np.array`, arbitrarily widened `parameter_bounds`, undeclared extra top-level keys + corrupted `nonminimal_parameter_order` in `likelihood.json`, and forged `live_head`/`response_sha256` in `pins.json`). In addition, PR 152's frozen `verdict.py` line 120 rejects PR 152's own true `S_3` counterexample fields (`a0=349, tachyon_free=True, modular_dps=95`) whenever `target_constructed=False`, forcing `evidence.json` to zero them out (`a0=null, tachyon_free=false, modular_dps=0`).
2. **Unnormalized `F(0) != 1` bare-Planck unit artifact in `r_d = 150.720 Mpc` and `rd_om` fits (Probe 2a):** PR 152's `background.py` multiplied `h2` by `F(0)` when computing `H2_early_shift` and `rho_DE`, identifying `M_{P,obs}^2 = F(0) M_{P,bare}^2`, whereas `likelihood.py` passed unnormalized bare `h2 = (m + r + v)/F(z)` (`F(0) = 1.04779` for `theta_rd_DESY5` `plus_ads` screened). This inflates the reported sound horizon from **`147.243 Mpc` to `150.720 Mpc`** (`+3.477 Mpc` pure unit artifact) and deflates `H0` from **`67.010` to `65.464 km/s/Mpc`** while leaving `theta*`, `D_M/r_d`, `D_H/r_d`, and `theta_rd` `Delta chi^2 = -13.566` strictly invariant (`|Delta chi^2| = 1.2e-11`). In `rd_om_DESY5`, where `r_d` is fixed by the Planck prior, omitting `F(0)` is NOT a gauge symmetry: refitting with consistent `F(0)=1` normalization shifts `plus_pnGB` screened by **`+2.472`** (`-13.239 -> -10.767`), `minus_pnGB` screened by **`-2.615`** (`-10.767 -> -13.381`), and `plus_ads` screened by **`-0.352`** (`-13.265 -> -13.616`). Integrating a 3-level Peebles hydrogen recombination ODE confirms that the physical `+0.236%` early `G` shift shifts `z*` by `+0.0013` and `r_d` by `-0.00014 Mpc` (`Delta chi^2` shift `< 1e-4`), whereas treating the bare `-4.53%` `1/F` factor as a real early `G` change shifts `z*` by `-0.53` and `chi^2` by `+2.07`.
3. **Releasing PR 152's fixed `f = M_P` hilltop cap beats CPL on `rd_om_DESY5` and halves unscreened gaps (Probe 2b):** Across 32 expanded ghost-free nonminimal fits releasing `f in [0.1, 2.0] M_P` and adding exponential Brans-Dicke coupling `F(phi) = exp(beta phi / M_P)`, screened `hilltop_varf_minus_pos` (`f = 0.10 M_P`, `xi = -0.206`, `V_offset >= 0`, `Q_t > 0`, `Q_s > 0`, `c_s^2 = c_t^2 = 1`, positive-density phantom crossing, `BBN = 1.73%`) achieves **`Delta chi^2 = -14.693`** on `rd_om_DESY5`, beating CPL (`-14.138`) by **`-0.555`** (with `hilltop_varf_minus_ads` at `-14.668`, beating CPL by `-0.530`). On `theta_rd_DESY5` (CPL `-15.421`), screened `hilltop_varf_minus_ads` reaches `-14.479` (gap `+0.942`, half PR 152's `+1.854`), while unscreened `exp_BD_hilltop` cuts PR 152's unscreened gaps from `+3.083` to **`+0.894`** (`rd_om_DESY5`, `-13.244`) and from `+5.509` to **`+2.481`** (`theta_rd_DESY5`, `-12.940`). Crucially, unscreened models still miss CPL under Cassini + LLR (`10^-13/yr`), and screened models still lack a derived nonlinear screening completion (linear Sun charge ratio `~ 1.000`).
4. **Exhaustive `S_3` gauge-embedding and discrete-torsion extension (Probe 3d):** We prove `H^2(S_3, U(1)) = 0` (all 18 commuting pairs are cyclic, ruling out non-trivial discrete torsion) and enumerate all 72 level-matched, parent-GSO-orthogonal `S_3 -> Spin(16)_1 x Spin(16)_2` embeddings, obtaining 7 distinct spectra `a0 in {-326, -272, -218, -164, +25, +133, +349}` (4 top alternatives modular-verified to `< 1.7e-59` at 60 dps). Every negative `a0` is even (nearest `-164`, distance `35`) and every odd `a0` is positive (nearest `+25`, distance `154`), rigorously extending PR 152's no-go for `a0 = -129` across the full gauge-embedding class without equating distinct regulators `R1`, `R2`, `R3`, or `R4`.

All computations ran strictly on local CPU at `$0` paid compute spend with zero remote launches, zero remote pushes, zero PRs opened, and zero GigaLean VBM writes.

---

## Probe 1: Fresh-Clone Replay and 31-Fixture Hostile Tamper Suite

In a disposable non-shallow clone (`is_shallow = false`) of `e34e9d9952945b08879c50993fb4a7c5b1254a13` (removed cleanly afterward), PR 152 passed:
- `pytest -q -W error -p no:cacheprovider`: **40 passed** (`rc = 0`)
- `python3 -B reproduce.py --check`: exit `0` (`custody PASS 47 files per copy`, `input provenance PASS 21 files, exact base bytes`, `background grid and orbifold replay PASS`, `likelihood replay PASS 14 reference refits, 84 archived optima re-evaluated`, `Lean 4.36.0 PASS 24 theorems and 24 live kills`, `live declaration pins PASS 5/5 HTTPS GET, 0 VBM writes`, `figures PASS`, `EINSTEIN_NONMINIMAL_DE_OBSTRUCTED`).

We executed **31 hostile tamper fixtures** in isolated temporary copies of PR 152's lane (zero imports from PR 152; subprocess execution) against both standalone `verdict.py` and PR 152's actual `reproduce.py` verifier boundary:
- **Standalone `verdict.py`:** `18/31` rejected (`INVALID_FAIL_CLOSED`), **`13/31` accepted** (`EINSTEIN_NONMINIMAL_DE_OBSTRUCTED`).
- **`reproduce.py` boundary:** `26/31` rejected, **`5/31` BYPASSES** (all in Group C unpicked JSON subfields).

| Fixture ID | Group | Standalone `verdict.py` | `reproduce.py` Boundary | Catch Stage / Root Cause |
|---|---|---|---|---|
| `cert_axioms_1` .. `cert_lean_version_fake` (7) | A: Broken cert | REJECTED (7/7) | REJECTED (7/7) | `assemble_match` |
| `bool_as_int_axioms_false` .. `int_as_bool_stable` (5) | B: Bool coercion | REJECTED (5/5) | REJECTED (5/5) | `assemble_match` (`strict_equal` rejects `0 == False`) |
| `json_nan_delta_chi2` .. `json_duplicate_key_schema` (4) | B: Nonfinite / dup | REJECTED (4/4) | REJECTED (4/4) | `load_evidence` |
| `json_extra_key_evidence`, `sha256_path_traversal` (2) | B: Extra / path | REJECTED (2/2) | REJECTED (2/2) | `assemble_match` |
| `unpicked_likelihood_converged_false` | C: Unpicked field | **ACCEPTED** | **BYPASS** | `likelihood_replay` checks `type(converged) is bool`, not `is True` |
| `unpicked_likelihood_bounds_bool` | C: Unpicked field | **ACCEPTED** | **BYPASS** | `np.array(row["parameter_bounds"])` coerces `False -> 0.0` |
| `unpicked_likelihood_bounds_widened` | C: Unpicked field | **ACCEPTED** | **BYPASS** | `parameter_bounds` never checked against documented box |
| `unpicked_likelihood_extra_top_key` | C: Unpicked field | **ACCEPTED** | **BYPASS** | `likelihood.json` top keys & `nonminimal_parameter_order` unchecked |
| `unpicked_pins_forged_live_head` | C: Unpicked field | **ACCEPTED** | **BYPASS** | `live_pins` excludes `live_head` & `response_sha256` from `compare()` |
| `unpicked_orbifold_a0_tampered` | C: Unpicked field | **ACCEPTED** | REJECTED | `orbifold_replay` (`assemble()` only checks `a0 != -129`) |
| `unpicked_background_grid_corrupted` | C: Unpicked field | **ACCEPTED** | REJECTED | `background_replay` (`assemble()` only checks `len == 144`) |
| `unpicked_lean_payload_corrupted` | C: Unpicked field | **ACCEPTED** | REJECTED | `assemble_match` |
| `input_desy5_gz_tampered_only` .. `forged_unused_gz` (5) | D: Input custody | **ACCEPTED (5/5)** | REJECTED (5/5) | `inputs` (exact git blob match vs `design["base"]`) |

See [Probe 1 results](results/probe1_replay_tamper.json) and [Figure 2B](figures/s3_orbifold_and_tamper_audit.pdf).

---

## Probe 2: Independent Jordan-Frame ODE, `r_d` Audit, and Expanded Nonminimal Family

### Baseline Verification (20 Inputs, 144 Grid Points, 14 Controls, 84 Optima)
- **Inputs:** All 20 files in `inputs/` match `inputs/provenance.json` compressed and uncompressed SHA-256 digests (`0` mismatches).
- **Background grid & implicit `Radau` cross-check:** All 144 points match PR 152's stability/failure classification (`129` stable expanding, `61` positive-density crossings). Independent implicit `Radau` solves on the 3 refined crossing examples match DOP853 to `<= 1.13e-10` in crossing redshift `z_cross` and `<= 1.87e-11` in `w(0)`.
- **Likelihood & observables across 7 datasets:** `max |Delta chi^2|` is `3.93e-11` on all 14 LCDM/CPL controls and `1.07e-4` across all 84 archived nonminimal optima (matching PR 152's documented `<= 0.00011` coarse-vs-refined integrator shift); `max |Delta r_d| = 1.23e-11 Mpc`, `max |Delta gamma_PPN| = 1.31e-13`, `max |Delta gdot| = 3.23e-21 /yr`, `max |Delta bbn_tensor| = 2.33e-12`, `max rel |Delta mu^2| = 4.11e-12`, `max |Delta charge_ratio| = 5.62e-8` (exact hyperbolic/trig vs PR 152 Taylor series).

### Stress Test 2(a): `r_d = 150.720 Mpc` Bare-Planck Normalization Artifact and Peebles Recombination
In PR 152's coupled `theta_rd_DESY5` `plus_ads` screened optimum (`xi = 0.010823`, `phi_i = 2.04636`), `F(z = 10^11) = 1.04532`, `F(z = 1090) = 1.04767`, and `F(0) = 1.04779` (`sqrt(F(0)) = 1.02362`). The field is frozen to `0.224%` from `z = 10^11` to `1090` (and the `z > 10^11` tail contributes `2.67e-6 Mpc` to `r_d`). However, because `likelihood.py` uses bare `h2 = (m + r + v)/F(z)` without normalizing `F(0) = 1`, `r_d` is artificially inflated by `sqrt(F(0))` (`147.243 -> 150.720 Mpc`, `+3.477 Mpc`) and `H0` is deflated (`67.010 -> 65.464 km/s/Mpc`), while `theta*`, `D_M/r_d`, `D_H/r_d`, and `Delta chi^2 = -13.566` are strictly scale-invariant (`|Delta theta*| = 0.0`, `|Delta chi^2| = 1.23e-11`).

In `rd_om_DESY5`, where `r_d` carries a direct Planck prior (`147.09 +- 0.26 Mpc`), omitting `F(0)` shifts the physical matter density to `omega_m / F(0)`. Refitting PR 152's box with consistent `F(0) = 1` normalization (`h2_phys = F(0) h2_bare`) shifts `rd_om_DESY5` screened fits substantially:

| Model (`rd_om_DESY5`, screened) | PR 152 `F(0)` | Effective `omega_m / F(0)` | PR 152 Bare `Delta chi^2` | `F(0)=1` Refit `Delta chi^2` | Shift |
|---|---:|---:|---:|---:|---:|
| `plus_quadratic` | 1.0247 | 0.1395 | -13.260 | -13.289 | -0.030 |
| `plus_ads` | 1.0265 | 0.1393 | -13.265 | -13.616 | -0.352 |
| `plus_pnGB` | 1.0611 | 0.1348 | -13.239 | -10.767 | **+2.472** |
| `minus_pnGB` | 1.0000 | 0.1430 | -10.767 | -13.381 | **-2.615** |

Integrating a 3-level Peebles hydrogen recombination ODE (`z = 1800 -> 200`) gives GR `z* = 1078.990`, `z_d = 1059.339`. At the actual `F(0)/F(1090) = 1.00012` (`+0.236%` BBN `G` shift), Peebles shifts are negligible (`Delta z* = +0.0013`, `Delta z_d = +0.0015`, `Delta r_d = -0.00014 Mpc`, `Delta chi^2 = +1.0e-4`). At `+4.26%` early `G` (`plus_pnGB`), `Delta z* = +0.484` and `Delta z_d = +0.546`. Treating PR 152's bare `1/F(1090)` (`-4.53%`) as a genuine early `G` reduction would shift `z*` by `-0.529`, `z_d` by `-0.597`, `r_d` by `+0.056 Mpc`, and `chi^2` by **`+2.073`**.

### Stress Test 2(b): Expanded Ghost-Free Family (`f in [0.1, 2.0] M_P` & `F(phi) = exp(beta phi / M_P)`)
All 32 expanded models (8 coupling/potential combinations x 2 regimes x 2 DESY5 calibrations) converged feasibly under consistent `F(0)=1` normalization (`Q_t > 0`, `Q_s > 0`, `c_s^2 = c_t^2 = 1`):

| Calibration (CPL target) | Model | Regime | `Delta chi^2` | Gap vs CPL | `f / M_P` | Coupling | Cross | `|gamma-1|` | `|d ln G/dt|` (/yr) | `BBN_max` |
|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|
| `rd_om_DESY5` (-14.138) | `exp_BD_hilltop_ads` | unscreened | **-13.244** | **+0.894** | 0.203 | -0.0019 | True | 3.54e-6 | 1.00e-13 | 0.03% |
| `rd_om_DESY5` (-14.138) | `hilltop_varf_minus_pos` | unscreened | -12.973 | +1.165 | 0.116 | -0.0048 | True | 4.22e-6 | 1.00e-13 | 0.02% |
| `rd_om_DESY5` (-14.138) | `hilltop_varf_minus_pos` | screened | **-14.693** | **-0.555** | 0.100 | -0.2063 | True | 1.01e-2 | 1.55e-11 | 1.73% |
| `rd_om_DESY5` (-14.138) | `hilltop_varf_minus_ads` | screened | **-14.668** | **-0.530** | 0.129 | -0.2172 | True | 1.45e-2 | 2.15e-11 | 2.34% |
| `rd_om_DESY5` (-14.138) | `exp_BD_hilltop_pos` | screened | -13.882 | +0.257 | 0.247 | -0.0591 | True | 3.40e-3 | 2.78e-12 | 0.85% |
| `theta_rd_DESY5` (-15.421) | `exp_BD_hilltop_pos` | unscreened | **-12.940** | **+2.481** | 0.128 | -0.0020 | True | 3.92e-6 | 9.99e-14 | 0.03% |
| `theta_rd_DESY5` (-15.421) | `hilltop_varf_minus_ads` | screened | **-14.479** | **+0.942** | 0.432 | -0.0960 | True | 5.26e-3 | 5.02e-12 | 0.46% |
| `theta_rd_DESY5` (-15.421) | `hilltop_varf_minus_pos` | screened | -13.816 | +1.605 | 0.422 | -0.0464 | True | 3.24e-3 | 2.71e-12 | 0.30% |

Releasing PR 152's fixed `f = M_P` cap strictly beats CPL on `rd_om_DESY5` in the screened regime (`-14.693` vs `-14.138`), cuts the `theta_rd_DESY5` screened gap nearly in half (`+1.854 -> +0.942`), and cuts unscreened gaps by `2.2` to `3.0` `chi^2` units. However, LLR (`10^-13/yr`) still prevents unscreened closure, and screened models retain linear Sun charge ratios `0.9999989 - 1.0000000` (unscreened locally).

### Stress Test 2(c): GW Propagation and Weak-Lensing Slip Verification
For `theta_rd_DESY5` `plus_ads` screened across `z in [0, 0.5, 1, 2, 5, 10, 20, 1100]`:
- Direct quadrature of `exp((1/2) int alpha_M dN)` matches closed-form `sqrt(F(0)/F(z))` to `4.75e-11` and PR 152 to `1.52e-10` (at `z = 1`: **`0.995113`**).
- Weak-lensing slip `eta_slip = (F + F_phi^2)/(F + 2 F_phi^2)` matches PR 152 to `1.64e-11` (at `z = 1`: **`0.997634`**), satisfies `eta_slip(0) = gamma_PPN` exactly (`0.0` residual), and verifies the conformal lensing identity `((1 + eta_slip)/2) * (8 pi G_eff) = 1/F` to **`1.11e-16`**.

See [Probe 2 results](results/probe2_jordan_de.json) and [Figure 1](figures/jordan_expanded_and_rd_audit.pdf).

---

## Probe 3: Independent First-Principles Audit of the Non-Abelian `S_3` Orbifold (`a0 = +349`)

- **(a) Exact 4D `SO(3,1)` Lorentz invariance and freely acting geometry:** Both `r` and `s` act as `I_4` on external `R^{1,3}` (`max_err = 1.11e-16`), preserve `SO(6)` (`det = +1`) on internal `(x,y,z,u,v,t)`, satisfy all 36 affine torus products on the hexagonal `A_2` lattice plus 4 circles, commute identically with the external 4D helicity generator `J_{23}` (`err = 0.0`), and act freely (`r, r^2` shift `z -> z +- 1/3`; `s, rs, r^2s` shift `t -> t + 1/2`).
- **(b) Explicit `Spin(6)`, `Spin(8)`, and `Spin(16)` double-cover matrix verification:** Constructing explicit `8x8` Euclidean `Cl(6)` gamma matrices (`{G_a, G_b} = -2 delta_{ab}`), `8x8` Weyl `S_8`/`C_8`, `16x16` vector, `120x120` explicit wedge-square adjoint, and `128x128` Weyl `Spin(16)` matrices confirms directly:
  - `R^3 = +I` (`err = 2.48e-16`), `S^2 = +I` (`err = 0.0`), `S R S = R^{-1}` (`err = 0.0`) on BOTH `Spin(6)` and `Spin(16)` with **zero `(-1)^F` sign obstruction** (contrasted against obstructed controls: naive `+pi/3` lift gives `R^3 = -I` and 2-coord reflection gives `S^2 = -I`).
  - Direct matrix traces match PR 152 identically: `V_8 = (8, 5, 0)`, `S_8 = C_8 = (8, -4, 0)`, `V_16 = (16, 13, 8)`, `Adj_16 = (120, 78, 24)`, `S_16 = (128, -64, 0)` -> `bosons = (1984, 1015, 0)`, `fermions = (4096, -1088, 0)` -> `n_B = 669`, `n_F = 320`, **`a0 = +349`** (odd).
- **(c) All 18 commuting pair blocks at 3 generic `tau` points at 95 dps + direct twisted Hamiltonian cross-check:**
  Assembling `Z_{S_3}(tau) = (1/6) sum_{(g,h)} Z(g, h; tau)` over all 18 commuting pairs at `tau in {0.23+0.87i, 0.11+1.31i, -0.37+0.92i}` at 95 working digits verifies:
  - Full `Z_{S_3}` `S`-invariance `<= 5.15e-94` and `T`-invariance `<= 5.33e-95`;
  - Pairwise 18-block `S` covariance `<= 5.71e-94` and `T` covariance `<= 8.48e-94`;
  - Independent direct Hamiltonian twisted-sector traces `Z_Ham(r, e; tau)` and `Z_Ham(s, e; tau)` (built directly from twisted oscillators, shifted winding lattices, fixed-point multiplicities `3` and `8`, and twisted GSO phase `exp(-2 pi i t sum(da))` without applying `S`!) match the `S`-transformed untwisted blocks to **`<= 3.56e-94`** across all 3 points!
  - Discrete Fourier projection of the `m = w = 0` oscillator traces over `tau_1` recovers `c_ee = -2112.0000000000`, `c_er = +2103.0000000000`, `c_es = 0.0`, **`a0 = 349.000000000001`** (`err = 1.09e-12`).
  - Exact twisted ground-state energies are `E_L + E_R = -1/2` (order 2, tachyon-free for `R^2 > 4`) and `-7/6` (order 3, tachyon-free for `R^2 > 21`), confirming PR 152's conservative `R^2 > 27` threshold and exact tachyon freedom at `R^2 = 64` (exact gaps `15/2` and `43/18`; conservative gaps `13/2` and `37/18`).
- **(d) Discrete torsion and exhaustive alternative `S_3` gauge embeddings:**
  - All 18 commuting pairs of `S_3` generate cyclic subgroups, proving **`H^2(S_3, U(1)) = 0`** (no non-trivial discrete torsion exists).
  - Enumerating all 72 level-matched, parent-GSO-orthogonal `S_3 -> Spin(16)_1 x Spin(16)_2` embeddings yields **7 distinct `a0` values: `{-326, -272, -218, -164, +25, +133, +349}`** (and swap-compatible `a0 = +25`). All 4 negative values are even (nearest `-164`, distance `35`), all 3 odd values are positive (nearest `+25`, distance `154`), and 4 top alternatives (`-164, -218, -272, +25`) pass full 60-dps `S, T < 1.7e-59` and exact Fourier `a0` verification. None hits `-129`.

See [Probe 3 results](results/probe3_s3_orbifold.json) and [Figure 2A](figures/s3_orbifold_and_tamper_audit.pdf).

---

## Probe 4: Independent Lean 4.36.0 Verification and Live Read-Only GigaLean Pins

- **PR 152 Lean replay (`Wave58.lean`):** **24/24** universally quantified theorems verified under Lean `4.36.0 -j1 -DwarningAsError=true` (`0` imports, `0` axioms, `0` sorry, `0` warnings) and **24/24** live negated-conclusion mutations killed.
- **New Pure-Init audit Lean module (`lean/Wave58AuditXEinstein.lean`):** **28/28** new substantive universally quantified theorems (`0` imports, `0` axioms confirmed via `#print axioms` on every theorem, `0` sorry, `0` warnings under `-DwarningAsError=true`, `0` ground `decide` filler, **28/28** explicit counterexample witnesses, and **28/28** live negated-conclusion mutations killed) covering Horndeski `Q_s` positivity, exact conformal lensing identity `((1+eta)/2)(8pi G_eff) = 1/F`, `F(0)` Friedmann rescaling and `D_M/r_d` invariance vs strict `r_d` inflation, Cassini/BBN windows, exponential Brans-Dicke global `Q_s > 0`, `Spin(2d)` 4-reflection even-pair (`s^2 = +1`) vs 2-reflection odd-pair (`s^2 = -1`) arithmetic, `S_3` odd boson / even fermion lifting, `R^2 > 27 -> R^2 > 21` twisted gap, `Z_2`/`Z_3` level-matching, and inductive `2*k != 129` parity obstruction.
- **Live read-only GigaLean HTTPS GET pins (`0` VBM writes):** All **5/5** pins returned HTTP `200` with exact `declarations_sha256`, `declaration_count`, `theorem_count`, `0` sorries, and `0` axioms (`cc_dynamical_pin` 65/30, `supertrace_pin` 31/19, `c1a_n1_card_pin` 56/48, `cinf_kernel_pin` 15/14 at `8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`; `entropy_pin` 24/22 at `d8a2ea77eb8236dfa564bdd421ed75f41b6ed21c`).

See [Probe 4 results](results/probe4_lean_pins.json).

---

## Probe 5: Counterfactuals, Arial Vector Figures, and Triple Replay

- **Counterfactuals through PR 152 unchanged `verdict.py`:** `F0`, `F1`, `F2`, `F3`, and `F123` all return **`EINSTEIN_NONMINIMAL_DE_OBSTRUCTED`**. (Diagnostic substitution of PR 152's true `S_3` numbers `a0=349, tachyon_free=True, modular_dps=95` with `target_constructed=False` returns `INVALID_FAIL_CLOSED`.)
- **Counterfactuals through our Task-0 frozen `verdict.py`:** Actual disk `results/evidence.json` yields **`AMENDED`**; flipping any of `F0..F123` or raising any decisive physics/Lean/pin witness yields **`REFUTED`**; clearing all hardening gaps and scope amendments yields **`VERIFIED`**; any broken audit Lean certificate (`axioms=1`), nonzero VBM writes (`vbm_writes=1`), or disk SHA-256 mismatch yields **`INVALID_FAIL_CLOSED`**.
- **Vector figures:** [Figure 1](figures/jordan_expanded_and_rd_audit.pdf) and [Figure 2](figures/s3_orbifold_and_tamper_audit.pdf) pass `pdffonts` (Arial-BoldMT and ArialMT TrueType only), `pdfimages -list` (`0` rasters), SVG Arial + zero `<image>`, and 300-dpi PNG `pHYs` metadata checks.
- **Triple replay:** `PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider && python3 -B reproduce.py --check` passes identically in (1) `exploratory/wave58_audit_x_einstein_nonminimal_de/`, (2) byte-identical mirror `artifacts/wave58-audit-x-einstein-nonminimal-de-2026-12-10/` (`diff -rq` exit `0`), and (3) a disposable single-branch simulated squash clone onto `e34e9d9952945b08879c50993fb4a7c5b1254a13` with unrelated sibling commits both before and after the squashed audit commit (`task0_reachable=False`, clone removed cleanly afterward).

See [counterfactuals](results/counterfactuals.json) and [frozen disk evidence](results/evidence.json).
