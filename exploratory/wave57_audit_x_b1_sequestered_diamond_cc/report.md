# Wave 57 Track 1A: Independent Cross-Family Adversarial Audit of PR 141

**Frozen audit verdict: `AMENDED`.** Independent zero-import verification of PR 141 (`exploratory/wave57_b1_sequestered_diamond_cc/`, commit `061503cf851400874321e38560697e05b385cc2e`, frozen target verdict `BOUNDARY1_PARTIALLY_RESOLVED`) finds zero decisive contradictions against PR 141's headline claims: fresh-clone replay passes (`37/37` pytest, `reproduce.py --check` exit 0), all S1 shift identities and 7 FLRW causal-diamond histories match to `< 2e-15`, all 17 S2 `a0` and `a(1/2)` values and 120/145-dps Schwinger sums match exactly (`0.00` dex discrepancy), all 42 baseline S3 fits match to `< 6e-8` in `chi^2`, all 26 PR 141 Lean 4.36.0 theorems and 26 mutations pass with zero axioms, all 5 live read-only GigaLean pins verify at HTTP 200 with zero VBM writes, and all five counterfactual substitutions (`F0`, `F1`, `F2`, `F3`, `F123`) preserve `BOUNDARY1_PARTIALLY_RESOLVED`.

However, five concrete hardening gaps and physical/numerical scope amendments require `AMENDED` under the Task-0 frozen gate (`design_gate.json`, `verdict.py`, `tests/test_gate.py`, commit `efb4bb9a86c4a43be69e724ca9d77d7d8e4b0878`):

1. **Verifier fail-closed leaks and Python `bool == int/float` boundary bypass (Probe 1):** PR 141's standalone `verdict.py` leaks `BOUNDARY1_PARTIALLY_RESOLVED` on `8/8` broken `s4` certificates (`axioms=5`, `sorries=1`, `imports=1`, `warnings=1`, `theorems=0`, `pins=0`, `version="fake"`, `killed=0/mutations=10`), accepts `5/5` payload-contradicting `results/*.json` files with recomputed SHA-256 digests, and accepts `5/5` input-custody tampers (`18/29` standalone acceptances). Worse, PR 141's post-commit `reproduce.py` boundary accepts `3/29` tampers: two via Python's `0 == False` / `0.0 == False` equality trap (`s4.axioms = false` and `s1.shift_residual = false`, where `assemble() == load(evidence.json)` evaluates `True` and `reproduce.py` classifies `assemble()` instead of the disk `evidence.json`), plus `forged_provenance_plus_unused_gz`.
2. **S2 lattice box-truncation bug in 7 of 17 scan rows (Probe 2):** PR 141's `spectrum.py` line 119 used `sqrt(limit * r)` instead of `sqrt(4 * limit * r)` in `shifted_lattice()`, dropping momentum modes such as `m = +-9` at `R^2 = 9` (`h_L = h_R = 9/4 <= 3`) and corrupting `7/17` reported `GCD through level 3` entries (notably `geometric R^2 = 9`: reported `32` vs exact `96`, contradicting PR 141's own `compact_tower` 13-shell vector) as well as shell counts for `mixed [9,9]` and `mixed [4,9]`.
3. **Constructive mod-8 breaking and exact mod-2 parity wall (Probe 2c):** Explicit tachyon-free, modular-invariant (`S, T < 4e-49` at 50 dps) freely-acting chiral `Z_3` worldsheet-fermion orbifolds (`R^2 = 36`) constructively break PR 141's pure-Narain `0 mod 8` congruence (`a0 = -654 == 2 mod 8` at generic `T^5`, `-634 == 6 mod 8` with 5 enhanced circles). Yet `a0 = -129` remains obstructed by an exact `mod 2` parity barrier (`a0 == 0 mod 2` across all diagonal complex-fermion `Z_N` orbifolds and all 1,806 level-matched real-fermion/boson `Z_2` twists of `SO(16) x SO(16) x T^6`).
4. **Uncapped thawing, cosine/hilltop axions, and 4096-Sobol posterior truncation bias (Probes 3a, 3c):** PR 141's `rd_om_DESY5` and `rd_om_Union3` thawing fits hit the artificial `fraction <= 1.0` cap. Uncapping `fraction <= 10` shows `> 57%` of the true `rd_om_DESY5` posterior lies above `fraction = 1.0` (`fraction = 1.071 [0.728, 1.440]`, `ESS = 2027.2`), shifting `w0` median by `+0.032` (`-0.907 -> -0.874`) and expanding `w0`/`wa` 68% widths by `1.88x`/`2.18x`. Scanning mass ratios `m/H0 in {0.5..3.0}` and physical cosine/hilltop axion potentials (`w >= -1`) reduces the DESY5+DESI gap-to-CPL from `+3.679` to `+3.093` for strictly positive `V_base = 0` PNGB (`Delta chi^2 = -11.045`) and `+2.746` for sequestered AdS-offset `V_base = -9.098 < 0` (`Delta chi^2 = -11.392`), confirming that even unconstrained ghost-free canonical scalars still trail phantom-crossing CPL (`-14.138`) by `+2.746`.
5. **Physically coupled `theta* + r_d(omega_b, omega_m)` calibration shift (Probe 3b):** Replacing PR 141's uncoupled free nuisance `r_d in [138, 158]` with a physically coupled drag-epoch sound horizon (`CAMB`-calibrated Hu-Sugiyama `z_drag` + baryon-loaded sound-horizon integral) raises DESY5 rigid `chi^2` by `+1.868` and sharpens thawing `Delta chi^2` by `-1.610` (`-7.891 -> -9.501`) and CPL `Delta chi^2` by `-1.852` (`-13.569 -> -15.421`).

All computations ran locally on CPU at $0 paid spend with zero cloud launches, zero remote pushes, zero PRs opened, and zero GigaLean VBM writes.

---

## Probe 1: Fresh-Clone Replay and 29-Fixture Hostile Tamper Suite

In a disposable fresh clone of `061503cf851400874321e38560697e05b385cc2e` (removed cleanly afterward), PR 141 passed:
- `pytest -q -W error -p no:cacheprovider`: **37 passed in 0.63s**
- `python3 -B reproduce.py --check`: exit 0 (`custody PASS: 51 files each`, `input provenance PASS: 20 pinned input files`, `s1/s2/s3/lean replay PASS`, `cached HTTPS pins PASS (5); BOUNDARY1_PARTIALLY_RESOLVED`, `figures PASS`).

We then executed **29 hostile tamper fixtures** in isolated temporary copies of PR 141's lane (zero imports from PR 141; subprocess execution) against both standalone `verdict.py` and the post-commit `reproduce.py` verifier boundary (`inputs()`, cached `pins`, `load(evidence.json)`, `assemble() == load(evidence.json)`, `classify(assemble())`, and targeted module replay):

- **Standalone `verdict.py`:** `11/29` rejected (`INVALID_FAIL_CLOSED`), **`18/29` accepted** (leaking `BOUNDARY1_PARTIALLY_RESOLVED`).
- **Post-commit `reproduce.py` boundary:** `26/29` rejected, **`3/29` accepted** (`type_bool_as_int_axioms`, `type_bool_as_float_shift`, and `forged_provenance_plus_unused_gz`).

| Fixture ID | Group | Standalone `verdict.py` | `reproduce.py` Boundary | Catch Stage / Root Cause |
|---|---|---|---|---|
| `s4_axioms_5` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` (standalone omits `require(certificates)`) |
| `s4_sorries_1` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `s4_imports_1` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `s4_warnings_1` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `s4_theorems_0` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `s4_pins_0` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `s4_version_fake` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `s4_killed_0_mutations_10` | A: Broken `s4` | **LEAK** (`PARTIALLY_RESOLVED`) | REJECTED | `assemble_match` |
| `payload_mismatch_s1` | B: Payload vs hash | **ACCEPTED** | REJECTED | `assemble_match` (standalone checks digest only, not contents) |
| `payload_mismatch_s2` | B: Payload vs hash | **ACCEPTED** | REJECTED | `assemble_match` |
| `payload_mismatch_s3` | B: Payload vs hash | **ACCEPTED** | REJECTED | `assemble_match` |
| `payload_mismatch_lean` | B: Payload vs hash | **ACCEPTED** | REJECTED | `assemble_match` |
| `payload_mismatch_pins` | B: Payload vs hash | **ACCEPTED** | REJECTED | `pins` |
| `type_bool_as_int_theorems` | C: JSON/type | REJECTED | REJECTED | `assemble_match` (`26 != True`) |
| `type_bool_as_int_axioms` | C: JSON/type | REJECTED | **BYPASS** | Python `0 == False` passes `assemble() == ev`; classifies `assemble()` |
| `type_bool_as_int_supertrace` | C: JSON/type | REJECTED | REJECTED | `assemble_match` (`-2016 != False`) |
| `type_bool_as_float_shift` | C: JSON/type | REJECTED | **BYPASS** | Python `0.0 == False` passes `assemble() == ev`; classifies `assemble()` |
| `type_bool_as_float_pvalue` | C: JSON/type | REJECTED | REJECTED | `assemble_match` |
| `json_nan_shift` | C: JSON/type | REJECTED | REJECTED | `load_evidence` |
| `json_inf_decades` | C: JSON/type | REJECTED | REJECTED | `load_evidence` |
| `json_neginf_dex` | C: JSON/type | REJECTED | REJECTED | `load_evidence` |
| `json_duplicate_key` | C: JSON/type | REJECTED | REJECTED | `load_evidence` |
| `json_extra_undeclared_key` | C: JSON/type | REJECTED | REJECTED | `assemble_match` |
| `sha256_path_traversal` | C: JSON/type | REJECTED | REJECTED | `assemble_match` |
| `tampered_gz_desy5_only` | C: Input custody | **ACCEPTED** | REJECTED | `inputs` (`.gz` files absent from `design_gate.json` `source_files`) |
| `tampered_gz_pantheon_cov_only` | C: Input custody | **ACCEPTED** | REJECTED | `inputs` |
| `forged_provenance_hash_mismatch` | C: Input custody | **ACCEPTED** | REJECTED | `inputs` |
| `forged_provenance_plus_sn_gz` | C: Input custody | **ACCEPTED** | REJECTED | `replay_s3` (`inputs()` and `assemble_match` both pass) |
| `forged_provenance_plus_unused_gz` | C: Input custody | **ACCEPTED** | **BYPASS** | `provenance.json` not in `FROZEN`; `config.dataset.gz` unused by `cosmology.py` |

See [Probe 1 machine-readable report](results/probe1_replay_tamper.json).

---

## Probe 2: Independent First-Principles Rebuild of S1, S2, and Chiral Orbifolds

### S1: Global & Four-Form Sequestering, Nonlinear Counterexample, and FLRW Diamonds
- **Exact rational shift sweep:** On an independent 4-epoch partition across 120 decades (121 signed magnitudes, plus QCD, EW, SUSY, unification, and species rungs), both Kaloper-Padilla global trace subtraction (`4 Lambda = <T^mu_mu>`) and fixed-flux linear four-form equations return exact `0` residual vs `1e120` unsequestered control.
- **Explicit nonlinear `sigma(Lambda)` fixed-flux counterexample:** Setting `mu = M_P = kappa = Phi = hatPhi = hatsigma' = 1`, `Delta Lambda(Lambda) = -1 / (2 sigma'(Lambda))`. For linear `sigma(x) = x`, the residual shift is identically `0`. For quadratic `sigma(x) = x + (1/10) x^2` with `Lambda_0 = 1` shifted by `C = -5`, `Delta Lambda` shifts from `-5/12` to `-5/22`, leaving an exact nonzero residual `25/132` unless fluxes are fine-tuned by ratio `11/6`. For exponential `sigma(x) = exp(x)`, a shift `C = 10` amplifies `Delta Lambda` by `e^10 = 2.20265e+04`.
- **Conformal radiation benchmark & 7 FLRW diamonds:** Direct exact antiderivative of `x^4 min(x, 1-x)^3` gives `99/35840` (verified to `2.20e-15` relative error by 64-node Gauss-Legendre). Independent `u = sqrt(a)` re-integration of all 7 causal-diamond histories matches PR 141 to `max_rel_diff = 1.99e-15`, confirming at `(a_i = 0, a_f = 1)` post-transition EW `7.6011e-56`, QCD `3.3209e-44`, and pre-transition backreaction `-1.4590e+56` (EW) and `-6.3745e+43` (QCD).

### S2: Euler-Pentagonal `SO(16) x SO(16)` Rebuild, Box-Truncation Bug, and Schwinger Sums
- Using an independent Euler pentagonal recurrence for `eta^{-k}` and direct `theta_2, theta_3, theta_4` expansions, all 17 `Z_3`-shifted Narain lattice cases reproduce PR 141's `a0 in {-2016, -2032, -2048}` and `a(1/2)` identically, with `50`-dps `S` and `T` modular invariance residuals `<= 6.4e-50`.
- **120-dps and 145-dps Schwinger sums through level 2000:** Exact agreement with PR 141 (`max_schwinger_dex_diff = 0.00e+00`): 4D quotient cancellation depth `34.9074` dex (`tau_2 = 0.08`) and `59.7629` dex (`tau_2 = 0.05`) vs 10D parent `33.9776` dex and `61.3484` dex, with zero negative terms in the symmetric-square control and destroyed cancellation in detuned controls.
- **Discovery of PR 141 `shifted_lattice()` box-truncation bug:** In PR 141 `spectrum.py` line 119, `bounds = [(int(2+sqrt(limit*float(r))), ...)]` omits the factor of `4` required by `m^2/R^2 + w^2 R^2 = 2(h_L + h_R) <= 4 * limit`. At `limit = 4, R^2 = 9`, exact completeness requires `|m| <= 12`, whereas PR 141 truncated at `|m| <= 8`, silently dropping `m = +-9` (`h_L = h_R = 9/4 <= 3`). This corrupted 7 of 17 rows in PR 141's `results/s2.json` and `report.md`:

| Family | Parent `R^2` | PR 141 `gcd` | Exact `gcd` | PR 141 `shells<=3` / non-half | Exact `shells<=3` / non-half |
|---|---|---:|---:|---|---|
| `geometric` | `9` | 32 | **96** | 13 / 6 | 13 / 6 (matches `compact_tower[:13]` bit-for-bit) |
| `mixed` | `9, 1` | 16 | **32** | 81 / 74 | 81 / 74 |
| `mixed` | `9, 4` | 8 | **16** | 145 / 138 | 145 / 138 |
| `mixed` | `9, 9` | 8 | **16** | 244 / 237 | **248 / 241** |
| `mixed` | `4, 9` | 8 | **16** | 553 / 546 | **555 / 548** |
| `opposed_mixed` | `2, 2` | 8 | **16** | 94 / 87 | 94 / 87 |
| `opposed_mixed` | `9, 9` | 8 | **16** | 296 / 289 | 296 / 289 |

### Probe 2c: Constructive Asymmetric/Chiral Worldsheet-Fermion Orbifold Stress Test
Moving outside PR 141's pure Narain shift family, we constructed explicit freely-acting chiral `Z_3` and `Z_2` orbifolds acting directly on the `SO(8)_R x SO(16)_1 x SO(16)_2` worldsheet fermion characters paired with an order-`N` winding shift on `S^1(R^2)` (`R^2 = 36` for `Z_3`, `R^2 = 16` for `Z_2`, analytically guaranteeing `Delta h_L + Delta h_R >= R^2 / (2 N^2) >= 2 > 3/2`, hence 100% tachyon-free across all `(m, w)` in every twisted sector):

| Model | Twist `(v_R; v_L1, v_L2)` | `n_B(0)` | `n_F(0)` | `a0` | `a0 mod 8` | `50`-dps `S` / `T` err |
|---|---|---:|---:|---:|---:|---|
| `Z3_chiral_A_generic_T5` | `(0,1/3,1/3,-2/3); (0,1/3,1/3,-2/3,0^4), 0^8` | 562 | 1216 | **-654** | **2** | `3.24e-49` / `1.61e-50` |
| `Z3_chiral_A_1enh_T5` | same + 1 self-dual circle | 566 | 1216 | **-650** | **6** | inherited |
| `Z3_chiral_A_5enh_T5` | same + 5 self-dual circles | 582 | 1216 | **-634** | **6** | inherited |
| `Z3_chiral_B_generic_T5` | `(0,1/3,1/3,-2/3); (0,1/3^4,-2/3^2,0), (0,1/3^2,-2/3,0^4)` | 640 | 1384 | -744 | 0 | `3.10e-49` / `2.42e-50` |
| `Z2_chiral_A_generic_T5` | `(0,0,1/2,-1/2); (0,1/2,-1/2,0^5), 0^8` | 992 | 2048 | -1056 | 0 | `3.13e-49` / `2.05e-50` |
| Real-fermion/boson `Z_2` sweep | 1,806 level-matched `(k, m_1, m_2, r_B)` configs | even | 2048 | even | `{0, 2, 6}` | parity theorem |

**Conclusion:** PR 141's `0 mod 8` congruence is constructively broken by tachyon-free modular-invariant chiral `Z_3` orbifolds (`a0 = -654 == 2 mod 8`, `-634 == 6 mod 8`). However, exact `a0 = -129` (odd) remains strictly obstructed by an exact **`mod 2` parity barrier**: 4D Lorentz CPT forces `n_F(0)` even; diagonal complex-fermion `Z_N` orbifolds pair every GSO-allowed massless NS state via fixed-point-free `p -> -p` (and pair twisted sectors `h <-> N - h`); and every real-fermion/boson `Z_2` twist of `SO(16) x SO(16) x T^6` satisfies `n_B = (8 - k) N_L(+) + k N_L(-) == k * N_L_tot == 0 mod 2` because `N_L_tot = 248 + 2 n_enh` is even. See [Probe 2 results](results/probe2_s1_s2.json) and [Figure 2](figures/orbifold_diamond_probes.pdf).

---

## Probe 3: Independent S3 Likelihood Rebuild and Physical Stress Tests

### Baseline Verification (42 Fits Across 7 Datasets)
Independently parsing all archived DESI DR2 BAO, DESY5 (`N = 1829`), Pantheon+ (`N = 1590` after `zHD > 0.01`), Union3 (`N = 22`), Planck `rd_om`, DESI Appendix A `theta*`, and public CPL chain files with zero imports from PR 141 reproduces all 42 fits to:
- `max |Delta chi^2| = 5.16e-08`, `max |Delta(Delta chi^2)| = 6.26e-08`, `max |Delta p_value| = 6.55e-10`, `max |Delta best_fit| = 1.91e-04`, `max |Delta early_H2| = 4.63e-06`.
- Key benchmarks confirmed: `rd_om_DESY5` thawing `Delta chi^2 = -10.459` (vs CPL `-14.138`, gap `+3.679`), `theta_DESY5` thawing `-7.891`, `rd_om_PantheonPlus` thawing `-3.386` (vs CPL `-4.723`, gap `+1.337`).
- **Covariance symmetry audit:** `max |C - C^T|` is `0.0` (BAO, DESY5), `1.01e-16` (Union3), and **`3.000e-08` (Pantheon+)**, matching PR 141's symmetrization note.
- **Active boundary hits in PR 141:** Both `rd_om_DESY5` and `rd_om_Union3` thawing fits hit PR 141's artificial `fraction = 1.0` upper bound (`active_bounds = [0, 0, 0, 1]`).

### Stress Test 3a: Uncapped Quadratic & Cosine/Hilltop Axion Scan (`w >= -1`)

| Sample | Model | `V_base` regime | `chi^2` | `Delta chi^2` vs LCDM | Gap vs CPL | Best `(w0, wa)` |
|---|---|---|---:|---:|---:|---|
| DESY5 | LCDM / rigid | `+0.695` | 1659.623 | 0.000 | +14.138 | `(-1.000, 0.000)` |
| DESY5 | PR 141 Thawing (`m/H0=1, f<=1`) | `+0.125` (`>=0`) | 1649.163 | -10.459 | +3.679 | `(-0.883, -0.181)` |
| DESY5 | Uncapped Quad `m/H0=1.0` (`f=1.054`) | `+0.094` (`>=0`) | 1649.140 | -10.482 | +3.656 | `(-0.876, -0.194)` |
| DESY5 | Uncapped Quad `m/H0=0.5` (`f=3.883`) | `-1.842` (AdS `<0`) | 1648.961 | -10.662 | +3.477 | `(-0.870, -0.243)` |
| DESY5 | Cosine Hilltop PNGB (`A=0.465, f=0.35, th=0.75pi`) | `0.000` (`>=0`) | **1648.577** | **-11.045** | **+3.093** | `(-0.868, -0.341)` |
| DESY5 | Cosine Hilltop AdS (`A=5.0, f=1.0, th=0.94pi`) | `-9.098` (AdS `<0`) | **1648.230** | **-11.392** | **+2.746** | `(-0.804, -0.733)` |
| DESY5 | CPL Phantom (`w0, wa` free) | phantom-crossing | 1645.485 | -14.138 | 0.000 | `(-0.789, -0.655)` |
| Pantheon+ | LCDM / rigid | `+0.697` | 1416.203 | 0.000 | +4.723 | `(-1.000, 0.000)` |
| Pantheon+ | PR 141 Thawing (`m/H0=1, f=0.590`) | `+0.359` (`>=0`) | 1412.817 | -3.386 | +1.337 | `(-0.930, -0.094)` |
| Pantheon+ | Cosine Hilltop PNGB (`A=0.386, f=0.25, th=0.88pi`) | `0.000` (`>=0`) | **1412.672** | **-3.531** | **+1.192** | `(-0.918, -0.273)` |
| Pantheon+ | CPL Phantom (`w0, wa` free) | phantom-crossing | 1411.480 | -4.723 | 0.000 | `(-0.879, -0.371)` |

Removing PR 141's artificial cap and scanning hilltop/AdS-offset canonical potentials closes nearly a full `chi^2` unit on DESY5 (`+3.679 -> +2.746`), while demonstrating that no ghost-free canonical scalar (`w >= -1`) eliminates the `+2.746` DESY5+DESI preference for phantom crossing.

### Stress Test 3b: Physically Coupled `theta* + r_d(omega_b, omega_m)` Calibration
Removing PR 141's unphysical independent `r_d in [138, 158]` nuisance parameter and deriving `r_d(omega_b, omega_m, E(z))` from the `CAMB`-calibrated Hu-Sugiyama drag epoch (`z_drag = 1059.94` at Planck fiducial) + baryon-loaded sound-horizon integral (`r_d ~ 147.3 - 147.7 Mpc`) shifts every fit sharply toward dynamical dark energy:

| Sample | Model | Coupled `chi^2` | Coupled `Delta chi^2` | Shift in `chi^2` vs PR 141 `theta` | Shift in `Delta chi^2` vs PR 141 `theta` | Derived `r_d` (Mpc) |
|---|---|---:|---:|---:|---:|---:|
| DESY5 | `rigid` | 1660.905 | 0.000 | +1.868 | 0.000 | 147.47 |
| DESY5 | `entropic` | 1660.292 | -0.613 | +1.260 | -0.608 | 145.10 |
| DESY5 | `running` | 1660.802 | -0.103 | +1.807 | -0.061 | 147.14 |
| DESY5 | `thawing` | 1651.404 | **-9.501** | +0.258 | **-1.610** | 147.67 |
| DESY5 | `cpl` | 1645.484 | **-15.421** | +0.016 | **-1.852** | 147.32 |
| Pantheon+ | `rigid` | 1417.350 | 0.000 | +0.939 | 0.000 | 147.51 |
| Pantheon+ | `thawing` | 1414.566 | **-2.784** | +0.300 | **-0.640** | 147.62 |
| Pantheon+ | `cpl` | 1411.652 | **-5.697** | +0.073 | **-0.867** | 147.38 |
| Union3 | `rigid` | 40.003 | 0.000 | +0.891 | 0.000 | 147.52 |
| Union3 | `thawing` | 35.690 | **-4.313** | +0.268 | **-0.623** | 147.67 |
| Union3 | `cpl` | 28.885 | **-11.118** | +0.001 | **-0.890** | 147.29 |

(Raw uncalibrated 1998 Eisenstein-Hu `z_drag = 1020.7` is also archived as a sensitivity check: its known `+2.4%` ruler bias pushes `r_d ~ 150.2 Mpc` and inflates DESY5 `rigid chi^2` to `1678.138`.)

### Stress Test 3c: 4096-Sobol Boundary-Truncation Posterior Audit (`rd_om_DESY5` Thawing)

| Parameter | PR 141 512-draw (`f<=1`, ESS 154.1) | Audit 4096-draw (`f<=1`, ESS 922.4) | Audit 4096-draw Uncapped (`f<=10`, ESS 2027.2) | Median Shift | Width Ratio |
|---|---|---|---|---:|---:|
| `Omega_m` | `[0.3078, 0.3172]` | `0.3129 [0.3080, 0.3178]` | `0.3162 [0.3104, 0.3222]` | +0.0033 | 1.19x |
| `H0` (km/s/Mpc) | `[67.093, 67.952]` | `67.507 [67.074, 67.964]` | `67.091 [66.517, 67.679]` | -0.415 | 1.30x |
| `w0` | `[-0.9326, -0.8873]` | `-0.9067 [-0.9330, -0.8897]` | `-0.8745 [-0.9140, -0.8328]` | **+0.0323** | **1.88x** |
| `wa` | `[-0.1707, -0.0904]` | `-0.1351 [-0.1674, -0.0891]` | `-0.1983 [-0.2924, -0.1216]` | **-0.0632** | **2.18x** |
| `fraction` | not reported | `0.790 [0.564, 0.939]` | `1.071 [0.728, 1.440]` | **+0.2812** | **1.90x** |

More than half (`> 57%`) of the true uncapped posterior mass lies above PR 141's artificial `fraction = 1.0` wall. See [Probe 3 results](results/probe3_s3_cosmology.json) and [Figure 1](figures/canonical_scalar_vs_cpl.pdf).

---

## Probe 4: Independent Lean 4.36.0 Verification and Live Read-Only GigaLean Pins

- **PR 141 Lean replay (`Wave57B1SequesteredCC.lean`):** Independently verified **26/26** universally-quantified theorems under Lean `4.36.0` (`-j1 -DwarningAsError=true`), `0` imports, `0` sorries, `0` warnings, empty `#print axioms`, and **26/26** independent semantic mutations killed in target theorem line ranges.
- **New Pure-Init audit Lean module (`lean/Wave57AuditXB1.lean`):** **24/24** new substantive universally-quantified theorems (0 imports, 0 sorry, 0 warnings under `-DwarningAsError=true`, empty `#print axioms` on every theorem, 0 ground `decide` filler) covering sequestered multi-epoch shift cancellation and nonlinear `sigma(Lambda)` slope breakdown (6 theorems), FLRW causal-diamond volume monotonicity and rational `99/35840 < 1` scaling bounds (6 theorems), mod-8 and Probe 2c real-`Z_2` mod-2 parity barriers blocking `129` (6 theorems), and canonical non-phantom scalar energy-density and AdS-offset positivity bounds (6 theorems), with **24/24** targeted semantic mutations killed.
- **Live read-only GigaLean pins (`0` VBM writes):** All **5/5** pins returned HTTP 200 with exact `declarations_sha256`, `declaration_count`, `theorem_count`, `0` sorries, and `0` axioms (`cc_dynamical_pin` 65/30, `supertrace_pin` 31/19, `c1a_n1_card_pin` 56/48, `cinf_kernel_pin` 15/14 at `8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`; `entropy_pin` 24/22 at `d8a2ea77eb8236dfa564bdd421ed75f41b6ed21c`). See [Probe 4 results](results/probe4_lean_pins.json).

---

## Probe 5: Counterfactuals, Arial Vector Figures, and Triple Replay

- **Counterfactuals through PR 141 unchanged `verdict.py`:** `F0`, `F1`, `F2`, `F3`, and `F123` all return **`BOUNDARY1_PARTIALLY_RESOLVED`**.
- **Counterfactuals through our Task-0 frozen `verdict.py`:** Actual audit evidence yields **`AMENDED`**; flipping any of `F0..F123` yields **`REFUTED`**; clearing all hardening gaps and scope amendments yields **`VERIFIED`**; any broken audit Lean certificate (`axioms=1`, `sorry=1`, `version="fake"`) yields **`INVALID_FAIL_CLOSED`** (never leaking `AMENDED`). See [counterfactuals](results/counterfactuals.json) and [frozen evidence](results/evidence.json).
- **Vector figures:** [Figure 1: Canonical Scalar vs CPL](figures/canonical_scalar_vs_cpl.pdf) and [Figure 2: Chiral Orbifolds and Coupled Calibration](figures/orbifold_diamond_probes.pdf) pass `pdffonts` (Arial-BoldMT and ArialMT TrueType only), `pdfimages -list` (0 rasters), SVG Arial + zero `<image>`, and 300-dpi PNG inspection.
- **Triple replay:** `pytest -q -W error -p no:cacheprovider` and `python3 -B reproduce.py --check` pass identically in (1) `exploratory/wave57_audit_x_b1_sequestered_diamond_cc/`, (2) byte-identical mirror `artifacts/wave57-audit-x-b1-sequestered-diamond-cc-2026-12-10/` (`diff -rq` exit 0), and (3) a fresh disposable single-branch simulated squash clone onto `061503cf851400874321e38560697e05b385cc2e` with unrelated sibling commits both before and after the audit commit.
