# Wave 13 cross-family audit: Wave 12 Pillar 2, analytic and string-amplitude parts

**Executive summary.**
1. The numerical building blocks are sound. The Virasoro–Shapiro (VS) partial waves are exact rationals that match the JSON exactly. An independent quadrature reproduces the genus-one integrals to ≤ 2.3e-10, and a known D = 8 closed form to ≤ 1.1e-10. The benchmark couplings, the g_s exit points, the N_eff counts and the δa_3 values all recompute, and the Lean file compiles with standard axioms only.
2. **Two headline claims are circular (CRITICAL).** (C1) In every one of the 33 SDP rows, the 1-loop IR floor `g_0,min(μ)` equals the hand-inserted leading-log input `dg0` to within 1.2e-4. The SDP right-hand side is the same vector for Pure GR, SM and MSSM (difference 3.6e-15), so every SM vs MSSM vs Pure-GR difference in the `g_0` window is an input, not a result. (C2) The Module 2a statement that the "widths exceed Moonshot 2's floor" compares the unitarity floor with itself (0.25 = 0.25). 11/36 is 1/4 + 1/18 by construction, and 6.283 and 18.85 are 2π and 6π: ratios of hand-set prefactors that do not depend on the VS amplitude. No genus-one width is computed anywhere in Module 2a.
3. **Five MAJOR issues.** The wrong-sign winding control works only at the tuned γ = 0.10: at the physical width it returns W ≈ 0 for both signs. The "decompactification → 4.4e-4" and "larger volume halves I_E2" statements are artifacts of the regime and of the shape. The leading-log `dg0` formula and the `c_gr_lowj = (261/30)/120` proxy are unverified, and they set every floor. The δa_3 versus "CEMZ 0.5" comparison never enters any constraint, uses a ceiling hard-coded without derivation, and its 12.15× MSSM suppression is a log ratio by construction.
4. **Seven MINOR issues**: Lean theorem names vs content, tautological original tests, the 11/36 width choice, the omitted gravitino weight, the E_3 log-scheme constant, mixed ceilings in the exit points, and the "Goroff–Sagnotti running" attribution.
5. Everything is reproducible with `probes_pillar2_analytic.py`: 9 probes in 48–55 s full and about 16 s with `--quick`, with no changes outside this folder. `test_pillar2_analytic_probes.py` checks the key outcomes in 16 tests (about 4 s).

Conventions. `W12/` means `exploratory/wave12_pillar2_loop_positivity_and_modular_gravity/`. `PROBE` means `exploratory/wave13_cross_family_audit/pillar2_analytic/probes_pillar2_analytic.py`. Every reproduction command is run from the repository root with the prefix `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`. An `--only <probe>` run prints the probe's verdict and merges its result into `probe_results_pillar2_analytic.json`; the numbers quoted below come from the full run in that file. "Observed" marks a measured output. "Inference" marks a reasoned conclusion that was not measured. "Literature" marks a statement taken from a cited paper and not re-derived here.

Out of scope and not assessed: the Clarabel SDP construction itself, the `svd_tol` filtering, the conditioning of the R = 8 and R = 10 islands, the Farkas certificates, and the Wave 13 Gate 0 Lean files. The SDP code was read only to establish how analytic inputs enter it.

---

## CRITICAL

### P2A-C1 — The 1-loop IR floor and every SM/MSSM/Pure-GR difference in `g_0` are hand inputs that the SDP returns unchanged
- **Severity:** CRITICAL
- **Claims** (`W12/report.md`):
  - §3, bullet 3 (line 56): "lifting the IR floor `g_0,min(mu)` to `+0.0141` in SM+GR vs `+0.0003` in Pure GR".
  - §6.1 (line 107): "MSSM lifts the positive 1-loop IR floor `g_0,min(M_Z)` from `0.2296` (SM) to `0.3216`".
  - Table at lines 103–105, and the executive summary at line 5: "direct Clarabel 4D IR-smeared 1-loop SDP solutions … (`g_0 in [0.0141, 22.8865]`".
- **Code:**
  - `W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:442-448` builds `dg0 = (λ/(8π))·(c_sm_g0 + c_gr_lowj)·2 ln(M_new/μ)` and adds `dg0·v_g0` to `v_ir`.
  - `W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:488-490` reparametrises `g_0 = g_0_floor + δg_0` with `δg_0 ≥ 0` and sets `b_raw = v_rhs + g0_fl·v_g0`. Here `v_rhs = v_pole − v_ir`, so `b_raw = v_pole − v_eik` whatever the theory.
  - `:624` adds the floor back to the reported value.
  - `W12/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py:41-87,274-298` does the same per theory.
- **Reproduction:** `python3 PROBE --only floor_circularity_and_c_gr_lowj`
- **Observed:**
  - The probe compares 33 rows: 8 from module2c and 25 from module2d's Bridge B R = 8, Bridge B R = 10 and Wave 10 R = 8 tables. In all of them, `g0_min − dg0` lies in [3.4e-6, 1.2e-4].
  - The closed-form `dg0` reproduces every JSON floor exactly (maximum relative difference 0.0).
  - At R = 10 and μ = M_Z, `b_raw` differs across Pure GR, SM and MSSM by at most 3.6e-15 (‖b_raw‖ = 55.6).
  - The UV part `g0_max − dg0` agrees across the three theories to 1.3e-4 at μ = M_Z and 2.5e-3 at H_0 (R = 10), while the floors differ by 0.32 and 0.92.
  - At R = 8, the same identical problems give UV parts that differ by up to 0.142, which is solver noise rather than physics.
- **Why it matters:** The report presents the SM > Pure GR and MSSM > SM floor orderings, and the `[g_0,min, g_0,max]` windows, as outputs of a "direct" 1-loop SDP. They are the closed-form leading-log input, translated through an SDP whose feasible set does not depend on the theory. Any "1-loop SDP discriminates SM from MSSM" reading is circular. The test assertion `assert loop_g0_min["obj_phys"] > 0.01` (`W12/test_wave12_pillar2.py:149`) checks the input 0.01407.
- **Remediation:**
  - Report `g_0,min` as "the imposed RG floor `dg0`" and drop the SDP attribution.
  - State that the SDP feasible set is theory-independent.
  - Either make theory dependence enter the constraints (for example matter loops in the absorptive density), or present the floor as an analytic estimate with its own uncertainty.

### P2A-C2 — The Module 2a "1-loop widths exceed the Moonshot 2 floor" result is a comparison of the floor with itself, plus amplitude-independent constants
- **Severity:** CRITICAL
- **Claims:**
  - `W12/report.md` line 5: "exact 70-digit Virasoro–Shapiro (VS) partial-wave optical decay widths (per-channel `J = 0` elastic wall `c_Gamma >= 0.2500`, multi-channel … `11/36 = 0.3056`) and inclusive Regge string decay rates (`c_Gamma = 6.283` in 4D, `18.85` in 10D) exceed Moonshot 2's crossing-symmetric second-sheet Herglotz floor (`c_Gamma >= 0.2500`)".
  - Line 21: "all strictly at or above Moonshot 2's `c_Gamma >= 0.2500` floor".
  - The same claim is repeated in `exploratory/wave12_synthesis/report.md` (Pillar 2 paragraph, line 16).
- **Code:**
  - `W12/module2a_vs_1loop_widths_herglotz.py:120-121` sets the floor `c_Γ ≥ n² c_{n,J}/(4(2J+1))`.
  - `:142` sets the d4d44 floor `n² c/(2(2J+1))`.
  - `:211-212` hard-codes the prefactors `c_ot_4d_pref = 1/(4π V6)` and `c_gs_10d_pref = 1/(4π)`.
  - `:230-235` computes `c_Γ = prefactor·g_s² / (G_N M_n²)`.
  - The Moonshot 2 bound comes from the same formula: `exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/prongB1_finite_width_audit.py:762` ("Im a_0^{++}(1) = 1/(2 c_G) ≤ 2 ⇔ c_G ≥ 1/4").
- **Reproduction:** `python3 PROBE --only vs_partial_waves_exact,inclusive_rates_by_construction`
- **Observed:**
  - Exact rationals give the n = 1, J = 0 floor `1/4`, the n = 1, J = 4 d4d44 floor `1/18`, and `opt_hh_sum = 11/36 = 1/4 + 1/18` exactly.
  - Over every (n ≤ 10, J, channel), the maximum floor is `0.25`, attained at n = 1, J = 0 in d4s. So "≥ 0.25" is "the largest floor is ≥ itself".
  - For all 81 combinations of v6 ∈ {1, 3, 6}, g_s ∈ {0.05, 0.471, 1.7} and VS amplitude data scaled by {0, 1, 100}, `c_Γ(4D) = 2π/n` (maximum deviation 8.9e-16) and `c_Γ(10D) = 2π v6/n` (1.8e-15). Hence 6.283 = 2π and 18.85 = 6π at v6 = 3.
  - The column `Γ_OT/M_n = 5.887e-3` equals `g_s²/(4π v6)` for every n.
  - `grep -n -i "genus|torus|modular" W12/module2a_vs_1loop_widths_herglotz.py` returns nothing. No genus-one imaginary part, which would be the actual 1-loop width, is evaluated.
- **Why it matters:** The "positivity preserved at string one loop" headline rests on this comparison. It contains no information about the string amplitude. 0.25 ≥ 0.25 is an identity. 11/36 is a sum of two floors, which exceeds either one trivially. The inclusive rates are prefactors chosen by hand, so no Virasoro–Shapiro input can change the verdict.
- **Remediation:**
  - Rename these quantities as tree-residue unitarity floors, not 1-loop widths.
  - Remove the "exceed Moonshot 2" claim, or replace it with an actual one-loop width: the imaginary part of the genus-one four-graviton amplitude at `s = M_n²`, compared with the floor.
  - Cite the source and normalisation of the 1/(4π v6) and 1/(4π) prefactors.

---

## MAJOR

### P2A-M1 — The wrong-sign winding control is tuned to γ = 0.10 and cannot detect the ghost at the physical widths
- **Severity:** MAJOR
- **Claim** (`W12/report.md` line 5 and line 22): "Flipping to wrong-sign width (`-Gamma`) produces UHP ghost winding `W = +1.0000`". The same claim appears in the synthesis paragraph.
- **Code:**
  - `W12/module2a_vs_1loop_widths_herglotz.py:318-411` uses the toy self-energy `F(s) = (2/π)(−s ln(−s) + π/2)/(s²+1) − 1/2`, which contains no VS data. The contour is the box `[0.2, 2] × [0.005, 2]` (`:368-374`).
  - The control is only ever called at `gamma_scale = 0.10` (`:449-450`). The test asserts `|W − 1| < 1e-12` on that stored value (`W12/test_wave12_pillar2.py:63-71`).
- **Reproduction:** `python3 PROBE --only herglotz_winding_control`
- **Observed:**
  - F(1+i0) = i exactly, and min Im F on a 61 × 40 upper-half-plane grid is 1.8e-7 > 0, so F is Herglotz.
  - With the wrong sign, the zero of `1 − s + γF` sits at Im s = 0.928γ, 0.992γ, 0.995γ and 0.99977γ for the four widths tested.
  - Winding numbers from the original routine:

    | γ | wrong-sign W |
    | --- | --- |
    | 0.10 | 1.0000 |
    | 0.01 | 1.0017 |
    | 5.887e-3 (inclusive) | 1.0576 |
    | **2.863e-4** (physical `Γ_hh`) | **−0.0022** |

  - With the right sign at 2.863e-4, W = −0.0011. At the physical width the two signs are indistinguishable, because the ghost at Im s = 2.86e-4 lies below the contour edge y = 0.005.
- **Why it matters:** The control is designed to show that an anti-causal width is detected. It succeeds only because its own γ = 0.10 is 350 times the physical width. It is a property of the toy F, which holds by construction, and does not involve the string amplitude.
- **Remediation:**
  - Scale the contour with γ (for example `y_lo = γ/10`), or locate the zero directly.
  - Run the control at the physical widths actually used in the broadening.
  - State that the self-energy is a toy that carries no VS input.

### P2A-M2 — Genus-one volume trends are misstated, and the 10D baseline is mischaracterised
- **Severity:** MAJOR
- **Claims** (`W12/report.md`):
  - Line 33: "Volume decompactification (`v_6 = 1000` at `L = 4`) drives `(I_E2, I_E3)` back toward `4.4e-4`".
  - Line 122: "increasing volume to Wave 10's large-area benchmark (`v_6 = 6.0, A = (1.5, 2.0, 2.0)` …) halves `I_E2` to `0.4682`".
  - Lines 5 and 33, plus the synthesis: compactification "breaks 10D Type IIB D^4R^4 non-renormalization".
- **Code:** `W12/module2b_genus1_modular_graph_integral.py:360-376`. Only the `v6_1000_decompact_L4` row uses `L = 4`, which is below the torus areas A_i = 10, together with the **10D** cusp subtraction. Every other row uses `L = 24` and the 4D subtraction.
- **Reproduction:** `python3 PROBE --only genus1_independent`. See the `isotropic_volume_scan_4D_RN`, `T6_geometries` and `D8_T2_closed_form_check` entries.
- **Observed:**
  - With the 4D subtraction and L ≫ a, which is converged (L and 1.5 L agree to < 1e-9), isotropic `I_E2` grows monotonically with volume:

    | a | v6 | I_E2 |
    | --- | --- | --- |
    | 1.442 | 3 | 0.2357 |
    | 2 | 8 | 0.4933 |
    | 3 | 27 | 0.8484 |
    | 4 | 64 | 1.1665 |
    | 6 | 216 | 1.7769 |
    | 10 | 1000 | 2.9764 |

    `I_E2/a` tends to 0.298. Module 2b's own L = 24 rows agree (v6 = 1, 8, 27 give 0.0203, 0.4933, 0.8484). Only the L = 4 row with the 10D subtraction gives 4.4e-4.
  - At fixed isotropic shape, doubling v6 from 3 to 6 **raises** `I_E2` from 0.2358 to 0.4172. The anisotropic step from (0.75, 2, 2) to (1.5, 2, 2) lowers it from 0.8619 to 0.4682, so the "halving" comes from reduced anisotropy, not from the larger volume.
  - The D = 8 analogue `RN∫_F Γ_{2,2}(T = iA, U = i) E_s = Γ(s) E_s(T) E_s(U)` (s = 2, 3; A = 1 to 5) is reproduced to ≤ 1.1e-10. It grows like A^{s−1} and is nonzero at every finite volume.
- **Why it matters:**
  - The decompactification row is a regime artifact: L < A, with the 10D subtraction applied to a 4D integrand. It is presented as a physical limit that contradicts the module's own trend.
  - The v6 = 6 discussion credits volume for an effect that comes from shape.
  - Literature, not re-derived here:
    - The vanishing of the genus-one D^4R^4 coefficient in 10D type II is a property of that particular modular integral (Green–Vanhove, hep-th/9910056; Green–Russo–Vanhove, [arXiv:0801.0322](https://www.alphaxiv.org/abs/0801.0322)). It is not a non-renormalisation theorem: D^4R^4 still receives a genus-two contribution in 10D (D'Hoker–Gutperle–Phong, hep-th/0503180).
    - A nonzero one-loop D^4R^4 after toroidal compactification is the standard result (Green–Russo–Vanhove, [arXiv:1002.3805](https://www.alphaxiv.org/abs/1002.3805); Obers–Pioline, hep-th/9903113).
  - "Breaking non-renormalization" therefore overstates a known, expected effect.
- **Remediation:**
  - Remove or redo the decompactification row with L ≫ A and a consistent subtraction, in units where the 10D limit is defined (rescale by the volume).
  - Separate the effects of shape and volume.
  - Rephrase "breaks non-renormalization" as "nonzero compactified genus-one D^4R^4, as expected", and cite the literature.

### P2A-M3 — The leading-log `dg0` formula, which sets every IR floor, is an unverified load-bearing approximation
- **Severity:** MAJOR
- **Claim** (`W12/report.md` line 56): "`G_N/(8*pi)` Leading-Log Matching … leading-log 1-loop RG vector `dg0 * v_g0` (`dg2 = 0.0` at leading `ln(M_new/mu)` order …)". The code comment says it is "scaled consistently in G_N/(8*pi) units".
- **Code:**
  - `W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:438-447` and `W12/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py:36-38` compute `c_sm_g0 = (4·16 + 45·58 + 12·232)/1575`.
  - The per-species weights 16/1575, 58/1575 and 232/1575 are the `g0` entries of `_Matter1LoopWeights`, documented as "exact 1-loop 4h weights" (`exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/verify_positive_controls_physics.py:384-389`). That table also has a "vector_massive" row.
- **Reproduction:** `python3 PROBE --only floor_circularity_and_c_gr_lowj` (keys `closed_form_dg0_vs_json_max_rel`, `matter_weight_source_lines`).
- **Observed:** The JSON floors follow exactly from `dg0 = (λ/(8π))·C·2 ln(M_new/μ)` with C_SM = 5458/1575 and C_MSSM = 7890/1575 (relative difference 0.0). The repository contains no derivation and no citation linking these per-species weights, or the factor 1/(8π) times 2 ln, to the coefficient of ln μ² in the massless one-loop four-graviton amplitude.
- **Inference:** The weights look like heavy-particle threshold Wilson coefficients from integrating out massive matter, of the kind tabulated by Bern–Kosmopoulos–Zhiboedov ([arXiv:2103.12728](https://www.alphaxiv.org/abs/2103.12728)). Reusing them as log-running coefficients is a modelling assumption, not a matching calculation. The claim `dg2 = 0` "at leading-log order" is also asserted without a calculation.
- **Why it matters:** By C1, every reported `g_0,min` equals this formula. An error in its normalisation or in the per-species weights changes every floor and every SM/MSSM ordering in proportion.
- **Remediation:**
  - Derive the ln μ² coefficient of the `s²` term for each massless species from the one-loop amplitude, or cite it with equation numbers.
  - Show the matching between `g_0` normalisation and `G_N/(8π)` explicitly.
  - Add a check of the coefficient against an independent computation.

### P2A-M4 — The `c_gr_lowj = (261/30)/120` "pure-GR low-spin proxy" has no traceable derivation, yet it sets the whole Pure-GR floor
- **Severity:** MAJOR
- **Claims:**
  - `W12/report.md` line 54: "`261/30` non-eikonal rational `++--` coefficient". Line 56 and line 87: "`c_gr_lowj = (261/30)/120` is a rational pure-GR low-spin proxy".
  - The module comment says "matching 2103.12728 eq:doubleminusGR1loop (261/30)" (`W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:435`).
- **Code:**
  - `W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:81-83` stores both "261/30" and an unused "dunbar_norridge_erratum_printed_coeff": "341/30".
  - The constant is set at `:443`, and again in `W12/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py:38`.
- **Reproduction:** `python3 PROBE --only floor_circularity_and_c_gr_lowj` (keys `c_gr_lowj_translation_closed_form`, `c_gr_lowj_sdp_runs_R10`). This is 6 Clarabel solves at R = 10 with `svd_tol = 3e-5`, monkey-patching `C_GR_LOWJ` in memory and restoring it afterwards.
- **Observed:**
  - `c_gr_lowj = 0.0725`, which is 2.1 % of C_SM.
  - For SM+GR at μ = M_Z, scaling it by ×0.5, ×1 and ×2 moves the floor to 0.22727, 0.22962 and 0.23432. `g0_max − floor` stays at 22.7747, 22.7744 and 22.7745, and `g0_min − floor` is ≤ 2.9e-5. So the effect is a pure translation that changes no inside/outside verdict.
  - The Pure-GR floor, however, *is* this constant: 0.0047 at M_Z (table line 103) and 0.0003 at 0.1 M_new (line 56). Doubling `c_gr_lowj` doubles them.
  - **Literature check, not re-derived:** a full-text query of arXiv:2103.12728 located 261/30 only as a coefficient in the polynomial multiplying a `log(s/u)/t^7` term of the one-loop pure-GR amplitude (its eq. F35). It is not a low-spin partial-wave coefficient. No source for the division by 120 appears anywhere in the repository.
- **Why it matters:** The pure-GR row is quoted as a 1-loop SDP result, but it is entirely an undocumented constant. The SM/MSSM conclusions are insensitive to it, so the damage is limited to the Pure-GR numbers and to the provenance claim.
- **Remediation:**
  - Derive the pure-GR ln μ² coefficient of the `s²` term, or label the Pure-GR floor "illustrative".
  - Remove the "matching 2103.12728" wording unless the equation and the factor 1/120 are documented.
  - Drop the unused 341/30 entry or explain it.

### P2A-M5 — The two-loop δa_3 vs "CEMZ 0.5" comparison is decorative, its ceiling is not normalised, and the 12.15× MSSM suppression holds by construction
- **Severity:** MAJOR
- **Claims** (`W12/report.md`):
  - Line 55: "2-loop running stays over two orders of magnitude below the CEMZ shockwave ceiling (`c_CEMZ = 0.5`)"; "violates CEMZ at `M_new / M_Pl >= 0.5540`".
  - Line 107: "suppressing `|delta a_3(M_Z)|` by `12.15x`". The synthesis repeats "keeps Bridge B `|delta a_3(M_Z)| = 6.74e-4` … far below CEMZ".
- **Code:**
  - `W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:25` hard-codes `C_CEMZ_SHOCK = 0.50` with no derivation. `:88-92` implements `δa_3 = −N_eff/(160π²)·λ²·ln(M_new/μ)`, and `:124-125` turns it into boolean checks.
  - In module 2d, δa_3 is used only in comparisons (`W12/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py:659-673`).
  - `H0_COSMIC_GEV` is 1.4e-42 in module2c (`:24`) but 1.44e-42 in module2d (`:25`).
- **Reproduction:** `python3 PROBE --only two_loop_rg`
- **Observed:**
  - `sdp_builders_reference_delta_a3 = False`: δa_3 never enters any SDP constraint.
  - `SM/MSSM = 12.150777026798265`, and `ln(M_new/M_Z)/ln(M_SUSY/M_Z)` is the same number to every printed digit. With M_SUSY = 1 TeV and 10 TeV the ratio is 15.67 and 7.99.
  - |δa_3(M_Z)| = 6.736e-4, so the hard-coded 0.5 is 742 times larger.
  - **Inference:** a crude threshold bracket that decouples massive SM states and runs only massless photon, graviton and neutrino content below them gives δa_3(H_0) ≈ 6.0e-4 to 8.1e-4, compared with the reported 2.485e-3 from running all 118 species to H_0. That direction is conservative.
- **Why it matters:** The "causality window" and the CEMZ crossing values 0.5540 and 0.7614 are statements about an arbitrary constant. CEMZ ([arXiv:1407.5597](https://www.alphaxiv.org/abs/1407.5597)) constrains the R³ coupling relative to the scale of new physics; it does not give an O(1) ceiling in this normalisation of a_3. The suppression factor reflects the assumed SUSY threshold, not a calculation. The arithmetic itself is correct (V5).
- **Remediation:**
  - Derive the CEMZ bound in the `a_3` normalisation used here, or present 0.5 as an illustrative ceiling.
  - Make the M_SUSY dependence explicit.
  - Decouple massive states when running to H_0.
  - Unify `H0_COSMIC_GEV`.
  - State that δa_3 is not an SDP input.

---

## MINOR

### P2A-m1 — The Lean theorem names claim physics that the statements do not contain
- **Severity:** MINOR. The report's scope note (line 77) discloses that these are "integer/rational algebraic identities", which mitigates this.
- **Claim** (line 77): "proving … `modular_cutoff_L_cancellation_identity`, `goroff_sagnotti_rg_cemz_window_bound`, `herglotz_positive_width_causal_sign` …".
- **Code:** `W12/wave12_pillar2_loop_modular_theorems.lean:83`, `:121`, `:141` and `:151`.
- **Reproduction:** `python3 PROBE --only lean`. This compiles the original and then a temporary scratch copy with three added vacuity theorems; the original file is never edited.
- **Observed:**
  - `herglotz_h1_floor_quarter : ∀ u v : Int, 2*u*v ≤ u*u + v*v`. This has nothing to do with the 1/4 = c_{1,0}/4 floor.
  - `modular_cutoff_L_cancellation_identity` states a = c, b = c ⇒ a = b over an uninterpreted `RatQ` structure.
  - `goroff_sagnotti_rg_cemz_window_bound` is the integer triangle inequality.
  - `herglotz_positive_width_causal_sign` states `M*G > 0` for positive integers.
  - The added theorems `AuditVacuity.modular_identity_is_eq_trans` (for any type), `cemz_window_is_triangle` (pure `omega`) and `herglotz_is_int_mul_pos` compile, `rc = 0`.
  - The file never mentions Real, Complex, π or log.
- **Why it matters:** The names suggest that Herglotz, modular or Goroff–Sagnotti content was formalised. None of the 12 theorems refers to a quantity computed in Modules 2a–2d.
- **Remediation:** Rename the theorems to describe what they state (for example `int_am_gm`, `eq_trans_on_RatQ`), or formalise an actual link, such as floor = n²c/(4(2J+1)) evaluated on the exact c_{1,0} = 1.

### P2A-m2 — A large share of the original test suite is tautological
- **Severity:** MINOR
- **Claim** (line 79): the suite "re-executes partial-wave, modular-quadrature, RG, Clarabel SDP … checks live".
- **Code:** see the table below.
- **Reproduction:** `python3 PROBE --only original_tests`. The full mode also runs the original suite from a temporary directory with bytecode writing disabled.
- **Observed:** The live run passes (`8 passed`, 15–18 s across repeated runs) and creates no new git entries. Of the asserts, 13 are self-referential:

  | Line in `W12/test_wave12_pillar2.py` | Assert | Why it is self-referential |
  | --- | --- | --- |
  | `:126` | `== "209/2880"` | Compares a string literal with itself |
  | `:127` | `== "261/30"` | Compares a string literal with itself |
  | `:56` | floor `0.25` | Checks the definition of the floor |
  | `:58` | `11/36` | Holds by construction (1/4 + 1/18) |
  | `:149` | `g0_min > 0.01` | Checks the hand-input floor 0.01407 (see C1) |
  | `:220` | `C_MSSM > C_SM` | Compares hard-coded constants |
  | `:221` | δa_3 ratio `> 10` | It is a log ratio by construction (see M5) |
  | `:80`, `:109`, `:247` | JSON booleans | Re-reads booleans the module itself wrote |
  | `:94` | C111 = E3 + ζ(3) | Asserted at 1e-8, while the report quotes 2.14e-14 |
  | `:260` | L = 24 vs L = 36 | Same quadrature order at both L, so it does not test quadrature error |

- **Why it matters:** A green suite gives false assurance on exactly the points where C1 and C2 apply.
- **Remediation:** Replace self-comparisons with independent recomputations, as this audit's test file does, and add negative controls at the physical parameters.

### P2A-m3 — The "exclusive width" uses the multi-channel floor sum 11/36, a modelling choice that moves the FW-B shift by about 10 %
- **Severity:** MINOR
- **Claim** (line 21): `-2.932%` shift of `g_0` "in the exclusive `4d_optical_hh` branch".
- **Code:** `W12/module2a_vs_1loop_widths_herglotz.py:123,144` accumulates `opt_hh_sum += n·cg_min`, and the result is used as the width at `:224`.
- **Reproduction:** `python3 PROBE --only inclusive_rates_by_construction` (key `fw_b_shift_vs_width_choice_at_benchmark`).
- **Observed:** The FW-B shift δg_0 is −2.932 % with γ = (11/36)·G_N M², −2.622 % with 1/4 and −1.350 % with 1/18. The corresponding δg_2 is −4.096 %, −3.664 % and −1.891 %.
- **Why it matters:** The sum of separate per-channel unitarity floors is not itself a derived width.
- **Remediation:** Justify the sum as a width, or report the spread across the 1/4 and 11/36 choices.

### P2A-m4 — The MSSM `g_0` coefficient omits the gravitino that N_eff counts
- **Severity:** MINOR
- **Claim** (line 99): "MSSM (98 real scalars, 61 Weyl fermions, 12 vectors, plus `N = 1` SUGRA `graviton + gravitino`)". Line 107: "`C_MSSM = 526/105`".
- **Code:** `W12/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py:31-37` uses scalars, Weyl fermions and vectors only. The repository's spin-3/2 weight `g0_over_G2 = 1676/1575` is at `exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/exact_sum_rules_4d.py:2128`.
- **Reproduction:** `python3 PROBE --only floor_circularity_and_c_gr_lowj` (key `mssm_floor_MZ_with_gravitino_1676_over_1575`).
- **Observed:** The MSSM floor at M_Z rises from 0.3216 to 0.3850 when the gravitino is included.
- **Why it matters:** The bookkeeping is inconsistent with the N_eff = 0 cancellation, which does count the gravitino. The underlying weight issue is covered by M3.
- **Remediation:** Include the gravitino, or state why it is excluded.

### P2A-m5 — The `ln L` subtraction in `I_E3` leaves an unstated scheme constant that moves `g_3` by 2–6 %
- **Severity:** MINOR
- **Code:** `W12/module2b_genus1_modular_graph_integral.py:328` subtracts `(3ζ(5)/(4π²))·ln L / v6`, and so do `:380` and `W12/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py:454`. `I_0` and `I_E2` involve only pure powers.
- **Reproduction:** `python3 PROBE --only genus1_independent` (key `I_E3_log_scheme_ambiguity`).
- **Observed:**

  | Subtraction | δI_E3 | δg_3 |
  | --- | --- | --- |
  | ln(L/e) | 0.0263 | 0.183 |
  | ln(L/2π) | 0.0483 | 0.337 |
  | ln(L/4π) | 0.0665 | 0.463 |

  The benchmark is g_3 = 8.276. With the ln(L/2π) subtraction, `I_E3` = 0.6071 instead of 0.5588.
- **Remediation:** State the scheme for `I_E3`, `I_C111` and `g_3`, or quote scheme-independent combinations.

### P2A-m6 — The `g_0` exit points mix hard-coded Attack 1 ceilings with Wave 12's own ceilings
- **Severity:** MINOR
- **Claim** (line 44): "exit Attack 1 `R = 10` `g_0` corners at `g_s_cross_no_j0 = 0.7859`".
- **Code:** `W12/pillar2_common.py:60` hard-codes `ATTACK1_BENCHMARKS` (`no_j0` g0_max = 5.8553).
- **Reproduction:** `python3 PROBE --only genus1_exit_points`
- **Observed:**
  - The reported exits reproduce: 0.7859, 1.1308, 2.4259, 0.7134, 0.7162, 0.9717 and 1.3693.
  - Wave 12's own R = 8 tree `no_j0` ceiling, g0_max = 10.914, would put the `g_0` exit at 1.234 instead.
  - A ±10 % change in `I_E2` moves the R = 10 g_2 exit from 0.716 to 0.683 or 0.755.
- **Remediation:** Label which ceiling each exit uses, and quote the range across ceilings. The report already flags higher-genus corrections near g_s ≈ 0.7.

### P2A-m7 — Attributing the running to "Goroff–Sagnotti", with 209/2880 "matching", is decorative
- **Severity:** MINOR
- **Claim** (line 54, and the §3 title): "`N_eff = +2` (… matching `-209/2880` 2-loop C^3 divergence …)". The section is titled "2-Loop Goroff–Sagnotti Running".
- **Code:** `W12/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py:54-55,79-80`. The value 209/2880 is stored, and never used in any computation.
- **Reproduction:** `python3 PROBE --only two_loop_rg` (keys `lines_mentioning_209_in_module2c`, `delta_a3_function_uses_209`).
- **Observed:** `delta_a3_function_uses_209 = False`. In the normalisation of Bern–Chi–Dixon–Edison eq. (14) ([arXiv:1701.02422](https://www.alphaxiv.org/abs/1701.02422)), the ln μ² coefficient for pure GR is (N_b − N_f)/8 = 1/4, whereas the divergence is 209/24.
- **Literature:** that paper stresses that the two are not directly linked.
- **Why it matters:** The running is governed by N_b − N_f, not by the Goroff–Sagnotti divergence, so "matching" is not meaningful.
- **Remediation:** Call it "two-loop R³ renormalisation-scale dependence (Bern et al. 2017)". Keep 209/2880 as context only.

---

## VERIFIED_PASS

### P2A-V1 — VS partial waves are exact, and the 70-digit precision is unnecessary
- **Reproduction:** `python3 PROBE --only vs_partial_waves_exact`
- **Observed:**
  - Exact sympy rationals for n ≤ 10 match every JSON `c_nJ`, floor and `opt_hh_sum` to a relative difference of 0.0.
  - Odd-J and above-Regge components are exactly zero.
  - The original quadrature run at 16 digits is already accurate to 4.0e-14.

### P2A-V2 — The genus-one integrals reproduce independently
- **What was independent:** a different grid with τ1 symmetry and log-τ2 panels, a Lagrangian lattice sum checked against the Hamiltonian form (agreement 8.7e-16), and E_s checked against a direct lattice sum (E_3: 4.6e-12).
- **10D controls:** the volume matches π/3 − 1/L exactly, and RN E_2 and E_3 match to ≤ 1.1e-14.
- **Observed:**
  - The (T²)³ values at L = 36 agree with the Wave 12 JSON to ≤ 2.2e-11 (`I_E2`) and ≤ 1.2e-9 (`I_D6R4`) across all four geometries.
  - The spread over L ∈ {24, 36, 48} and three quadrature orders is ≤ 1.6e-8.
  - The anisotropy ratio is 3.6550.
- **Reproduction:** `python3 PROBE --only genus1_independent`

### P2A-V3 — The renormalised-cusp machinery reproduces a known closed form
- **Observed:** `RN∫Γ_{2,2}(iA, i) E_s = Γ(s) E_s(iA) E_s(i)` holds for s = 2, 3 and A ∈ {1, 1.5, 2, 3, 5} to ≤ 1.1e-10.
- **Literature:** this is the Obers–Pioline / Angelantonj–Florakis–Pioline type of result ([arXiv:1110.5318](https://www.alphaxiv.org/abs/1110.5318)).
- **Reproduction:** as for V2.

### P2A-V4 — The benchmark couplings and exit values recompute
- **Observed:**
  - (g_0, g_2, g_3) = (3.644156, 2.238771, 8.276421), against the reported (3.6442, 2.2388, 8.2764).
  - At the v6 = 6 point, (g_0, g_2) = (4.0975, 2.6611).
  - All seven reported exits reproduce to 4 decimals.
- **Reproduction:** `python3 PROBE --only genus1_exit_points`

### P2A-V5 — The N_eff counts and the δa_3 arithmetic are correct
- **Observed:**
  - SM: (N_b, N_f) = (30, 90), so N_eff = −60. MSSM with gravitino: (124, 124), so N_eff = 0.
  - Matter species counts: N_sp = 118 (SM) and 244 (MSSM).
  - The prefactor 6·64/(256·240) = 1/160.
  - δa_3(M_Z) = 6.7359e-4 recomputes exactly.
  - The formula agrees with BCDE eq. (14) up to the stated a_3 normalisation.
- **Reproduction:** `python3 PROBE --only two_loop_rg`

### P2A-V6 — The implementation matches the stated `dg0` formula
- **Observed:** the closed form reproduces all 33 JSON floors to a relative difference of 0.0. The issue is the formula's provenance (M3) and the circularity of reporting it as an SDP output (C1), not the code.
- **Reproduction:** `python3 PROBE --only floor_circularity_and_c_gr_lowj`

### P2A-V7 — The Lean file compiles cleanly
- **Observed:** Lean v4.36.0, offline: `rc = 0` in 1–3 s, no warnings, no `sorry`. The axioms of all 12 theorems are a subset of {propext, Classical.choice, Quot.sound}, and 5 theorems use no axioms at all.
- **Reproduction:** `python3 PROBE --only lean`

### P2A-V8 — The original suite passes and has no side effects
- **Observed:** `8 passed` in 15–18 s, run read-only from a temporary working directory. `git status` shows no new entries attributable to the suite.
- **Reproduction:** `python3 PROBE --only original_tests`

### P2A-V9 — The toy self-energy is Herglotz and the right-sign control is consistent
- **Observed:** F(1+i0) = i, and min Im F on the upper-half-plane grid is 1.8e-7 > 0. The issue is the contour's reach (M1), not F.
- **Reproduction:** `python3 PROBE --only herglotz_winding_control`
