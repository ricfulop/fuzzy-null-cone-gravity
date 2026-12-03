# Cross-family audit: Wave 13 Track 4, Front B (cosmology), Front C (HEASARC) and the Track 4 Lean file

**Auditor:** Anthropic Claude Opus 5.5, a cross-family sub-auditor (the audited work was produced by a Gemini model).
**Audited commit:** `a0a5f68`, folder `exploratory/wave13_track4_live_observational_tests/`. The git blobs equal the archived copy byte for byte (SHA-256, all 8 files).
**Method:** read-only. Each audited file is materialised from git into a private `mkdtemp` directory and imported through a shim that supplies the hardened Wave 14 Gate 0 loaders. The audited files are never edited. Every number below comes from `probes_front_bc.py` → `probes_front_bc_results.json`, and `test_front_bc.py` recomputes it live.
**Reproduce:** `python3 probes_front_bc.py` (about 15 min, 2 CPU threads), then `python3 -m pytest -p no:cacheprovider -q test_front_bc.py`.

Citations use `front_b:<line>` for `front_b_cosmology_mcmc_model_c.py`, `front_c:<line>` for `front_c_heasarc_multimessenger_bounds.py`, `lean:<line>` for `wave13_track4_observational_theorems.lean`, and `report:<line>` for `report.md`, all at `a0a5f68`.

## Summary

| ID | Severity | Claim audited | Verdict | Key probe number |
| :-- | :-- | :-- | :-- | :-- |
| T4C-C1 | CRITICAL | "Lorentz invariance `a_3 = 0` required by data" (report:17, 186, 258) | Hard-coded literal (front_c:607). Finite bounds cannot force a coefficient to zero, and the symbol collides with the Lorentz-invariant graviton EFT `a_3`. Already propagated into Wave 14 briefs. | `verdict["lorentz_invariant_a3_eq_0_required_by_data"] = True` is an AST constant; brief2:24 says it "forces `a_3 = 0`, NOT nonzero `a_3`" |
| T4B-C1 | CRITICAL | "`beta >= 0.10` falsified at 95% CL on Pantheon+" (report:16, 134, 257) | False on reproduction. All 4 replicates of the audited suite give q95 ≥ 0.10, and the profile-likelihood 95% bound is 0.108. | replicate q95 = 0.1042, 0.1042, 0.1049 (950 steps) and 0.1059 (2,850 steps, R̂_β = 1.048) vs audited 0.0973; profile Δχ²(β=0.10) = 2.261 < 2.71 |
| T4B-M1 | MAJOR | β bounds 0.0973 / 0.0934 / 0.1244 | Rest on a ΛCDM-derived Planck σ8 = 0.8111 ± 0.0060 prior applied inside a coupled-DE model with no transfer-function dependence | Pantheon+ profile bound 0.108 → 0.134 without the prior; MCMC DESY5 0.1506 → 0.2821 |
| T4C-M1 | MAJOR | dim-5 "FALSIFIED" / dim-6 "compatible" verdicts | Verdict booleans at front_c:603-605 are literals. The only computed check compares against a hard-coded Δt = 20 s. Perturbing the catalogs leaves every Layer-2 number unchanged. | 3 verdict literals at front_c:603-605 (the 4th, line 607, is T4C-C1); all Layer-2 numbers unchanged under catalog perturbation |
| T4B-m1 | MINOR | "falsified at 5.12-8.57 sigma" | Uses √Δχ² (1 dof) for 2 fixed parameters and mixes the ΛCDM and w0waCDM references; the conclusion survives | 2-dof range vs ΛCDM 4.75-7.83; vs Model C minimum 5.20-7.89 |
| T4B-m2 | MINOR | Planck prior "cross-calibrated against the 215 live spectra" | Circular and decorative: it returns its own fiducial `l_A` and never alters the prior | fiducial set to 299 gives best fit 299.000 |
| T4B-m3 | MINOR | z_* fitting formula | Undocumented `-1.93` offset (front_b:95). Without it the CHW19 prior is 4.7σ off; with it a 0.73σ `l_A` residual remains | `l_A` = 301.536 vs 301.471 at the Planck 2018 mean |
| T4B-m4 | MINOR | "seed=101..303" MCMC provenance | emcee copies the unseeded global NumPy RNG, so the chains are not reproducible | two fresh processes give different chains |
| T4B-m5 | MINOR | "z_HD > 0.01 ... to exclude Cepheid calibrators" (report:30) | 10 of the 77 calibrator light curves pass the cut (standard practice; wording only) | 1,590 kept, 10 calibrators retained |
| T4C-m1 | MINOR | IXPE `\|xi\| < 3.27e-12` | `xi = M_Pl/(2 E_QG)` combined with Δφ ≤ π/2 is 2× (Myers-Pospelov) to 4× (Jacobson-Liberati-Mattingly) tighter than the standard rotation-angle bound | BL Lac `\|xi\|` < 6.54e-12 (MP) or 1.31e-11 (JLM) |
| T4C-m2 | MINOR | Layer-2 literature anchors | Several attributions and values do not match the auditor's recollection, and one anchor is inconsistent with the code's own Jacob-Piran (JP) check by 218× | GRB 160625B: anchor 5.0e16 GeV vs JP check 1.09e19 GeV |
| T4C-m3 | MINOR | "Layer-1 pure catalog E_QG,1 = 3.53e16 GeV" | A hypothetical sensitivity (fiducial z = 1, band edge 40 MeV, Δt = t90), not a bound | scales exactly as 1/t90 (ratio 0.13699 for t90 × 7.3) |
| T4C-m4 | MINOR | magnetar ratio 2.43e-72 | Uses α/45π; the weak-field Euler-Heisenberg birefringence n∥ − n⊥ is α/30π, and B = 2.95 B_QED is outside the weak-field regime | ratio 1.62e-72 with α/30π |
| T4L-m1 | MINOR | Lean theorems 4, 5, 7, 8 "formalise" Model C, the ghost-free ceiling, growth and LIV | They restate hypotheses or ring identities over free integers; they also hold for non-physical inputs | vacuity examples (ρ_m = −5, A3 = −11) compile |
| T4B-V1 | VERIFIED_PASS | DES-SN5YR covariance, BEAMS, zHEL/zHD, SN-only control | Holds | independent Ω_m = 0.35180 ± 0.0168 (lit. 0.352 ± 0.017) |
| T4B-V2 | VERIFIED_PASS | Pantheon+ cut, slicing, M marginalisation, d_L convention, SN-only control | Holds | independent Ω_m = 0.33142 ± 0.0182 (lit. 0.334 ± 0.018) |
| T4B-V3 | VERIFIED_PASS | Model C ↔ constant-w wCDM identity, sign of Q, no phantom crossing | Holds symbolically | all 8 SymPy residuals = 0 |
| T4B-V4 | VERIFIED_PASS | χ² reproduction on hardened loaders | Holds exactly | 14 MAPs and 28 benchmark rows: max \|Δχ²\| = 0.0 |
| T4B-V5 | VERIFIED_PASS | CHW19 compressed-prior constants | Match the auditor's recollection exactly (flagged) | R reproduced to 1e-5 at the Planck mean |
| T4B-V6 | VERIFIED_PASS | Wave 11 apparent-phantom benchmarks excluded | The qualitative falsification survives every σ convention tested | ≥ 4.75σ (2-dof vs ΛCDM), ≥ 5.20σ (2-dof vs Model C minimum) |
| T4C-V1 | VERIFIED_PASS | JP dim-5/dim-6 delays, IXPE E_QG,biref, magnetar arithmetic, detected-PD gating | Arithmetic reproduced to 6 significant figures; only detected-PD targets are used | 4.37e19 / 9.28e11 / 1.866e30 / 3.272e-12 / 2.430e-72 |
| T4L-V1 | VERIFIED_PASS | Lean compiles offline with clean axioms | Holds; 5/5 live mutations rejected | 0 warnings, 0 `sorry`, axioms ⊆ {propext, Classical.choice, Quot.sound} |

**Severity counts:** CRITICAL 2, MAJOR 2, MINOR 10, VERIFIED_PASS 8.

---

## CRITICAL

### T4C-C1: "`a_3 = 0` required by data" is a hard-coded literal, cannot follow from finite bounds, and collides with the graviton-EFT `a_3`

**Where.** `front_c:607` sets `"lorentz_invariant_a3_eq_0_required_by_data": True` as a Python literal (the AST probe finds the constant at line 607). Nothing in the module computes it. The report promotes it to a headline: report:17 "(Lorentz invariance `a_3 = 0` required)"; report:186 "force Lorentz invariance (`a_3 = 0`, zero dim-5 LIV) in the UV completion"; report:258 "requiring Lorentz invariance (`a_3 = 0`) in the UV completion".

**Why the claim is false as stated.**
1. *True by construction.* The flag cannot evaluate to anything but `True`, whatever the data.
2. *Finite bounds cannot force exact zero.* The inputs are lower bounds on a scale: `E_QG,1 ≥ 1.0e20 GeV` (a literature constant), and `|xi| < 3.27e-12` from IXPE. These bound the magnitude of a dim-5 photon-sector coefficient. They are consistent with any nonzero value below the bound, so they cannot "require `a_3 = 0`".
3. *Symbol collision with a different physical coefficient.* In this programme `a_3` denotes the Lorentz-invariant cubic graviton (R³) coefficient of the local 4-graviton sector. Bridge C uses `a3` as the R³ coefficient (`toe_bridges/bridgeC_last_nonstring_verdict/prong2a_cemz_shockwave.py:6, 9, 228, 249`). The Wave 13 Track 1 SDP report (commit `4cea7e9`, `nonstring_4d_graviton/attack1_extremal_spectrum/report.md:13, 61`) uses the `(a_3^2, g_0)` islands, with the bosonic string at `a3 = 1`. A photon dispersion or birefringence bound constrains a Lorentz-*violating* photon operator. It says nothing about a Lorentz-*invariant* graviton coupling.

**It has already propagated.** `wave14_gate0_hardening_and_dispatch/parallel_chat_briefs/brief2_phase2a_1loop_4d_graviton_dispersion_resolution.md:24` instructs the next wave to test "(g_0, g_2, a_3 = 0) — remembering Track 4's GRB 221009A + IXPE proof forces **a_3 = 0**, NOT nonzero a_3". `toe_master_roadmap.md:58, 93, 108` repeat "`a_3 = 0` forced by GRB 221009A + IXPE". This would wrongly exclude any `a_3 ≠ 0` graviton EFT island on the basis of photon-sector data.

**What would be correct.** A conditional statement: *if* a dim-5 photon LIV operator with coefficient `xi/M` existed, then `|xi| < O(1e-11)` (convention-dependent; see T4C-m1) and a linear time delay with unit coefficient at `M = M_s` (predicted Δt = 4,674 s at 12.2 TeV, z = 0.151) is excluded. It should use a distinct symbol (`xi_5` or `c_5^γ`, not `a_3`), and the downstream Wave 14 briefs should be corrected.

### T4B-C1: "`beta >= 0.10` falsified at 95% CL on Pantheon+" does not reproduce

**Where.** The headline (report:16 executive summary, report:134, report:257) rests on the Bayesian marginal quantile `q95(beta) = 0.0973` from one unseeded `pantheon_model_c_ghostfree_fdelta` chain. The code flags it as `beta_ge_0p10_falsified_at_95CL: bool(q95 < 0.10)` (front_b:1237). The claim is a binary verdict with a margin of 0.0027.

**Evidence.**
- *Replicates of the audited chain.* I re-ran the audited suite through the audited `make_log_prob` and `run_mcmc_suite` with the audited settings (24 walkers, 350 burn, 950 steps, `seed=203`), seeding NumPy's global RNG so the chains are reproducible (see T4B-m4). The likelihood is the same one the audit run used: χ²_min = 1422.49 in every replicate, and the reported χ² values reproduce exactly (T4B-V4).

| Replicate | Steps | q95(β) | R̂_β | max τ |
| :-- | :-: | :-: | :-: | :-: |
| audited run (report) | 950 | **0.0973** | 1.105 | 64 |
| global seed 1 | 950 | 0.1042 | 1.138 | 56.5 |
| global seed 2 | 950 | 0.1042 | 1.125 | 59.5 |
| global seed 3 | 950 | 0.1049 | 1.124 | 53.1 |
| global seed 4 | 2,850 | **0.1059** | **1.048** | 87.9 |

  All 4 replicates, including the only one that is close to converged (3× length, R̂_β = 1.048), put the 95% quantile above 0.10, so the verdict `q95 < 0.10` flips in 4 of 4. The audited 0.0973 lies 0.007 below every replicate. The single-chain Monte Carlo SE of q95 from the audited diagnostics is 0.0054 (quantile density) or 0.0049 (half-normal), so the verdict margin of 0.0027 was never resolved. The replicate spread (0.0007) is smaller than that SE because all replicates share the `seed=203` initial ball; they are not fully independent draws. `test_front_bc.py` re-runs the seed-3 replicate live and reproduces q95 = 0.104915 to 1e-6.
- *Profile likelihood.* I profiled χ² over (Ω̃_m, H0, ω_b, σ8,init, w_shift) with `w0_micro = w_shift − β/3 ≥ −1` at fixed β, using the audited likelihood on the hardened loaders, multi-start Nelder-Mead, and fixed starts.

| Branch | Δχ²(β = 0.05) | Δχ²(β = 0.10) | Profile β at Δχ² = 2.71 (one-sided 95%) | Profile β at Δχ² = 3.84 | MCMC q95 (report) |
| :-- | :-: | :-: | :-: | :-: | :-: |
| Pantheon+ (σ8 prior) | 0.637 | **2.261** | **0.108** | 0.127 | 0.0973 |
| DESY5 (σ8 prior) | 0.730 | 2.177 | 0.114 | 0.142 | 0.1244 |
| All-5 (σ8 prior) | 1.468 | 3.831 | 0.078 | 0.100 | 0.0934 |
| Pantheon+ (no σ8 prior) | 0.652 | 1.544 | 0.134 | 0.158 | n/a |

  On Pantheon+, β = 0.10 sits at Δχ² = 2.261 (one-sided p ≈ 0.066, about 93% CL), and the one-sided 95% profile bound is β < 0.108. The frequentist profile agrees with the replicates, not with the audited chain. For β ≥ 0.075 the Pantheon+ profile sits on the ghost-free edge w0_micro = −1, so the bound there is effectively a bound on w_shift = −1 + β/3 from the background, plus growth. The audited Nelder-Mead benchmark is an independent cross-check of my optimiser: the profile at β = 0.10 (w0 = −1) gives χ² = 1424.75, and the audited benchmark row `(-1.00, 0.10)` gives 1423.493 + 1.256 = 1424.749. DESY5 is consistent with the report (profile 0.114 vs MCMC 0.124; neither excludes 0.10). All-5 excludes β = 0.10 in both statistics (Δχ² = 3.831; profile bound 0.078).

**Consequence.** The executive-summary verdict "β ≥ 0.10 falsified at 95% CL on Pantheon+" is false on reproduction. The supported statement is "β < 0.106-0.108 at 95% on Pantheon+ (β = 0.10 disfavoured at about 93%)". Only the All-5 combination excludes β = 0.10, and All-5 is the report's own stress test with known BAO and SN overlap (report:59). The physical picture changes only modestly, since the coupling is still bounded near 0.1, but the binary falsification flag that the report headlines is wrong. Every bound is also conditional on the σ8 prior (T4B-M1).

---

## MAJOR

### T4B-M1: the β bounds rest on a ΛCDM Planck σ8 prior used inside a coupled-DE model

**Where.** front_b:83-85 and 613-615 add `((sig8_init − 0.8111)/0.0060)^2`, where σ8(z) = sig8_init · D(z)/D_0,ΛCDM-fid (front_b:641). The value 0.8111 ± 0.0060 is a *derived* parameter of the Planck ΛCDM fit. Here it fixes the early-time amplitude to 0.74% with no dependence on ω_m h², the transfer function, or the coupling. Every MAP sits on the prior (sig8_init = 0.8108-0.8111).

**Evidence.** Removing the prior relaxes the Pantheon+ profile bound from 0.108 to 0.134. Without the prior the fit raises sig8_init to absorb the growth suppression: it reaches 0.865 at β = 0.10. The audited MCMC ablations show the same sensitivity: DESY5 unrestricted w0 goes from 0.1506 with the prior to 0.2821 without it, and the background-only bound is 0.1912 (front_b_results.json `summary_verdict`). The report acknowledges the scaling approximation (report:229) but headlines the anchored bounds.

**Consequence.** The quoted β upper limits are conditional on an amplitude prior that is not legitimate for Model C. A defensible anchor would be a prior on A_s with a ω_m-dependent transfer function, or the free-σ8 numbers.

### T4C-M1: Front C dim-5/dim-6 verdicts are hard-coded, and the cross-match changes no bound

**Where.** front_c:603-605 set `dim5_linear_LIV_at_Wave10_Ms_falsified_by_GRB221009A`, `..._BridgeB_Mnew_...` and `dim6_quadratic_LIV_at_Wave10_Ms_compatible` to the literal `True`. The computed companions at front_c:246-247 compare predicted delays against a hard-coded Δt = 20 s (front_c:162). That 20 s is not derived from any cached data; the cached GBM t90 for GRB221009553 is 325.8 s.

**Evidence.** I multiplied every catalog column the code reads (t90 × 7.3, fluence × 0.11, flux_1024 × 3.7, IXPE exposure × 3.1, NICER exposure × 0.37) and re-ran the audited `analyze_fermi_gbm_catalog` and `analyze_ixpe_and_nicer_catalogs`. All 4 Layer-2 GRB anchors (published *and* "JP check" values), every IXPE blazar `E_QG,biref` and `xi`, and every magnetar ratio came out bit-identical. Only Layer 1 moved, by 1/7.3 = 0.13699. The "cross-match" is a membership test that changes no bound. The verdict flags cannot fail.

**Consequence.** The numbers are correct today: the predicted dim-5 delay at M_s is 4,674 s at 12.2 TeV, far above any plausible LHAASO window. But the verification chain cannot catch an error, and the report presents literature constants under "Live Datasets Used: NASA HEASARC VOTables" (report:17). The code's own docstrings and report:233 do state that the high-scale numbers are Layer-2 literature anchors.

---

## MINOR

### T4B-m1: σ conversions use √Δχ² with mixed references

front_b:1016-1017 convert with √Δχ² (1 dof), although each benchmark fixes two parameters (w0_micro, β). The headline range "5.12-8.57σ" (report:135) combines the minimum against ΛCDM (5.117, DESY5 (−0.88, 0.15) f_θ) with the maximum against w0waCDM (8.568, Pantheon+ (−0.85, 0.15) f_δ), two different references.

| Convention (12 Wave 11 target rows) | Range |
| :-- | :-: |
| code √Δχ² vs ΛCDM | 5.12-8.12 |
| code √Δχ² vs w0waCDM | 6.64-8.57 |
| 2-dof vs ΛCDM | **4.75-7.83** |
| 2-dof vs Model C global minimum (the proper reference) | **5.20-7.89** |
| 2-dof vs w0waCDM (Wilks heuristic; non-nested) | 6.32-8.29 |

The "(−1.00, 0.10): +15.75, 3.97σ worse than w0waCDM" (report:136, 150) becomes 3.55σ with 2 dof. Against Model C's own minimum, that corner is only Δχ² = 2.52, which is 1.07σ with 2 dof. This is a non-nested comparison, so no Wilks conversion is strictly valid. The qualitative conclusion is unchanged (see T4B-V6).

### T4B-m2: the "live cross-calibration" of the Planck prior is circular and does not alter the prior

`calibrate_live_planck_pr3` (front_b:471-556) rescales ℓ in a spline of the Planck *best-fit* spectrum and fits that dilation to the binned spectra with diagonal errors. At zero dilation the template is the best fit, so the minimum sits at whatever fiducial is supplied. With the fiducial moved to 299.0 the "live best-fit `l_A`" returns 299.000 (σ = 0.0785). The quantity `sig_lA_live` appears only in the returned dict and a string (front_b:520, 541, 553). `PLANCK_PR3_SIG` and `PLANCK_PR3_INVCOV` are unchanged after the call (hash equal). The prior keeps σ(`l_A`) = 0.090. The "agreement" claim at report:100 compares a fixed-template ℓ-dilation curvature, with no marginalisation and no bin correlations, against a marginalised compressed-likelihood width.

### T4B-m3: z_* fitting formula carries an undocumented −1.93 offset

front_b:95 subtracts 1.93 from the Hu-Sugiyama formula; the docstring calls this "calibrated to Recfast/HyRec 1089.92". At the Planck 2018 TT,TE,EE+lowE mean (ω_b = 0.02236, ω_c = 0.1202, H0 = 67.27), the audited convention gives z_* = 1089.95, R = 1.75021 and `l_A` = 301.536, that is (Δ`l_A`)/σ = +0.73 and χ²_CMB = 0.67. My independent quad implementation agrees to 0.001. Plain Hu-Sugiyama gives z_* = 1091.88 and `l_A` = 301.895: +4.71σ, χ²_CMB = 28.1. The compressed prior is therefore usable only because of this ad hoc constant, and a 0.73σ `l_A` residual remains. Switching N_eff from 3.044 to CHW19's 3.046 moves `l_A` by +0.020 (0.22σ).

### T4B-m4: MCMC chains are not reproducible

`run_mcmc_suite` passes `seed` only to `np.random.default_rng` for the initial ball (front_b:801). `emcee.EnsembleSampler` (front_b:825) copies NumPy's *global* RNG state, which is never seeded (`np.random.seed` does not occur in the file). Two fresh interpreters running the same sampler from the same seeded ball produced different chains. Within one audit run, every suite's sampler copies the same process-wide, OS-seeded global state, unless something else draws from it between suites (inference from the emcee 3.1.6 source, which copies `np.random.get_state()` at construction). With the global RNG seeded, the chains are bit-reproducible; `test_front_bc.py` re-runs one replicate live and matches it to 1e-6.

### T4B-m5: Pantheon+ cut wording

z_HD > 0.01 keeps 1,590 of 1,701 light curves. It retains 10 of the 77 `IS_CALIBRATOR` light curves and removes 44 non-calibrators. This matches standard Pantheon+-only practice, but report:30 says the cut is "to exclude Cepheid calibrators".

### T4C-m1: birefringence `|xi|` convention is 2-4× too tight

front_c:435-437 compute E_QG,biref from Δφ = Δ(E²) K_1/(ħ H0 E_QG) ≤ π/2 and then `xi = M_Pl/(2 E_QG)`. The factor ½ is right only if Δφ is the *phase* lag, which is twice the rotation angle. In that case the standard survival criterion (rotation ≤ π/2) means Δφ ≤ π, not π/2. Under either consistent convention the bound is looser:

| BL Lac (z = 0.069), E_QG,biref = 1.866e30 GeV | `\|xi\|` bound |
| :-- | :-: |
| code (`M_Pl/2E`, Δφ ≤ π/2) | 3.27e-12 |
| Myers-Pospelov ω² = k² ± 2ξk³/M_Pl, rotation ≤ π/2 | 6.54e-12 |
| Jacobson-Liberati-Mattingly ω² = k² ± ξk³/M_Pl, rotation ≤ π/2 | 1.31e-11 |

The distance measure K_1(z) = ∫(1+z)/E dz is correct for birefringence. No conclusion about M_s changes, since E_QG,biref/M_s ≈ 1e13.

### T4C-m2: Layer-2 literature anchors (from recollection; flagged)

These are the auditor's recollections, not re-read offline.
- front_c:178-186 attribute GRB 130427A (E_QG,1 ≥ 1.5e18 GeV) to Vasileiou et al. 2013, PRD 87, 122001. That paper analysed GRBs 080916C, 090510, 090902B and 090926A, not 130427A.
- front_c:187-196 give GRB 160625B (Wei et al. 2017) as 5.0e16 / 7.0e7 GeV; I recall 0.5e16 / 1.4e7 GeV. The code's own JP check for that anchor gives 1.09e19 GeV, 218× the anchor, and the code does not flag the inconsistency.
- front_c:427 attributes the BL Lac X-ray PD "up to 7.6%" to Peirson+23. I recall Peirson+23 reported an X-ray upper limit, with an IXPE detection at about 7.6% reported later (Agudo et al. 2025).
- LHAASO (Cao et al. 2024, PRL 133, 071501): I recall E_QG,1 > 10 E_Pl ≈ 1.2e20 GeV and E_QG,2 > about 6e-8 E_Pl ≈ 7e11 GeV (subluminal). The code's 1.0e20 / 6.9e11 is within about 20%.

None of these changes a verdict, but Layer-2 provenance is the evidential basis of Front C.

### T4C-m3: the "Layer-1 pure catalog bound" is a sensitivity estimate

front_c:129-151 use a fiducial z = 1 (GRB181222841 has no redshift in the cache), the BGO band edge 40 MeV as ΔE (no detected photon energy), and Δt = t90. E_QG,1 = 3.529e16 GeV is a hypothetical reach, not a lower bound derived from data. It scales exactly as 1/t90 (0.13699 under t90 × 7.3).

### T4C-m4: magnetar QED coefficient and regime

front_c:394 uses Δn_QED = (α/45π)(B/B_QED)², replacing its own first formula at front_c:390, α/30π. Adler's weak-field result gives n∥ − n⊥ = (3/2)(α/45π)(B/B_QED)² sin²θ = (α/30π)(B/B_QED)² sin²θ. With α/30π the ratio is 1.620e-72 rather than 2.430e-72. Both use the weak-field formula at B/B_QED = 2.95, where it does not apply (acknowledged at report:233). At the 1e-72 level nothing changes.

### T4L-m1: four Lean theorems restate hypotheses or ring identities

- `model_c_exact_wcdm_background_identity` (lean:151) is a polynomial identity in free `Int` variables `A3, Ag`. No ODE, no (1+z) power and no continuity equation appear. It compiles for A3 = −11, Ag = 0.
- `model_c_ghost_free_beta_ceiling` (lean:162) follows from its two hypotheses by `omega` alone.
- `model_c_growth_friction_and_velocity_gap` (lean:242) is x < x + positive; it holds for ρ_m = −5.
- `liv_dim5_vs_dim6_scale_hierarchy` (lean:257) orders three integer products (instance 1 < 2 < 3 compiles) and contains no delay formula.
- The SN marginalisation theorems (lean:201, 222) cover diagonal integer weights only, while the analysis uses full 1,829 × 1,829 and 1,590 × 1,590 covariances.

The report's "Algebraic identity formalized" column (report:§5) overstates what these four certify. Report:234 does disclose the integer and algebraic scope.

---

## VERIFIED_PASS

### T4B-V1: DES-SN5YR covariance convention, BEAMS outliers, zHEL/zHD, SN-only control

- The code builds `c_dy = cov_sys + diag(MUERR_FINAL^2)` (front_b:440). This is the official DES-SN5YR convention (as in the public DES-Y5 SN likelihood). The bare `cov_sys` is never factorised; its other only occurrence is the docstring at front_b:7.
- The bare `cov_sys` is indefinite (832 negative eigenvalues, minimum −6.51e-4) and its Cholesky fails. `cov_tot` is SPD (minimum eigenvalue 2.23e-3).
- The stale Gate 0 `cov_sys` that the audited code ran against equals the hardened one exactly (max |Δ| = 0.0). The audited marginalised precision matrix equals one rebuilt from the hardened `cov_tot` to 1.6e-17 relative.
- 75 SNe have MUERR_FINAL > 1 mag (max 449.61). Their total weight in the GLS magnitude offset is 4.6e-5. Dropping them moves Ω_m by −5e-5.
- d_L = (1 + zHEL) D_M(zHD) (front_b:672). Using (1 + zHD) instead shifts Ω_m by −0.0021.
- An independent SN-only flat ΛCDM fit (my own distance integrator, Cholesky, analytic M marginalisation) gives Ω_m = 0.35180 ± 0.0168 (χ² = 1640.08). The audited control gives 0.35185 and DES 2024 reports 0.352 ± 0.017 (pull −0.01σ).

### T4B-V2: Pantheon+ handling

- The cut zHD > 0.01 keeps 1,590 of 1,701. Rows and columns are sliced consistently with `np.ix_` (front_b:460).
- The audited marginalised precision equals one rebuilt from the hardened symmetrised covariance to 6e-19 relative. The raw asymmetry is 3e-8.
- The code uses m_b_corr with analytic M marginalisation and d_L = (1 + zHEL) D_M(zHD) (front_b:682). It does not use IS_CALIBRATOR, which is correct for a Pantheon+-only (no SH0ES) analysis.
- Independent SN-only fit: Ω_m = 0.33142 ± 0.0182 (χ² = 1402.92), against audited 0.33169 and Brout et al. 2022 0.334 ± 0.018 (pull −0.14σ).

### T4B-V3: Model C ↔ constant-w wCDM identity

SymPy residuals are exactly 0 for each of the following:
- ρ_DE' + 3(1+w0)ρ_DE + βρ_DE = 0 and ρ_m' + 3ρ_m − βρ_DE = 0 (in N = ln a, so Q = +βHρ_DE flows DE → matter);
- the matter initial condition;
- ρ_m + ρ_DE = Ω̃_m a⁻³ + Ω̃_DE a^{−3(1+w_shift)} with w_shift = w0 + β/3, Ω̃_m = Ω_m0 + βΩ_DE0/(3w0 + β) and Ω̃_DE = 3w0Ω_DE0/(3w0 + β);
- `dsolve` uniqueness for ρ_DE.

The audited mapping (front_b:127-153, 302) matches SymPy at a test point, and E²(z) agrees to 4.4e-16 over z ∈ [0, 1100]. For w0 ≥ −1 and β > 0, 1 + w_shift = (1 + w0) + β/3 > 0 on the whole ghost-free grid (minimum 3.3e-5 at the grid edge β = 1e-4), so w_eff is constant and above −1: no phantom crossing once Ω_m is free.

Two side checks also pass. The growth equation in the code (front_b:258-262, 335-338) and f_θ = f_δ + γ_Q follow exactly from δ' = −u − γδ, u' = −(2 + dlnH/dN)u − 1.5Ω_mδ, which is DM-frame energy transfer with smooth DE (residual 0), and γ' = γ(3 − g − γ) has residual 0. The "apparent phantom" exists only for an observer who holds Ω_m0 fixed: at (−0.85, 0.15), w_app(z) = −0.850, −0.947, −1.160 and −4.48 at z = 0, 0.5, 1, 2.

Note that every Model C MAP has β ≈ 1e-8 (front_b_results.json). The "Model C vs w0waCDM" gaps (+13.23 and +6.51) are therefore the familiar wCDM (w ≥ −1) vs w0waCDM gap and say nothing specific about the coupling.

### T4B-V4: χ² reproduction on the hardened loaders and an independent likelihood

The audited `chi2_components`, run on the hardened loaders at all 14 reported MCMC MAPs and all 28 benchmark best fits, reproduces every reported χ² with max |Δ| = 0.0. My independent DESI DR2 BAO (quad distances) and CHW19 compressed-CMB χ² agree with the audited components to ≤ 0.004 at the three ΛCDM MAPs.

### T4B-V5: CHW19 constants

The code's (R, `l_A`, ω_b) = (1.7502, 301.471, 0.02236), σ = (0.0046, 0.090, 0.00015) and correlation [[1, 0.46, −0.66], [0.46, 1, −0.33], [−0.66, −0.33, 1]] match my recollection of Chen, Huang & Wang 2019 (JCAP 02 (2019) 028, Planck 2018 TT,TE,EE+lowE) exactly. My uncertainty is about the last quoted digit (for example `l_A` σ +0.089/−0.090). With the offset of T4B-m3, R at the Planck mean is reproduced to 1e-5.

The σ8 prior's numerical value is the Planck 2018 ΛCDM σ8 = 0.8111 ± 0.0060 (TT,TE,EE+lowE+lensing). Its *use* is the problem (T4B-M1).

### T4B-V6: the Wave 11 apparent-phantom benchmarks are excluded under every convention

All 12 Wave 11 target rows (w0 = −0.85 or −0.88, β = 0.10 or 0.15, both RSD modes and both SN catalogs) are excluded at ≥ 4.75σ (2-dof vs ΛCDM) and ≥ 5.20σ (2-dof vs Model C's own minimum). The audited Nelder-Mead minimisation of the (−1.00, 0.10) row agrees with my multi-start profile (T4B-C1). The qualitative revision of Wave 11 Pillar 4 stands.

### T4C-V1: Front C arithmetic

These independent recomputations agree with the audited values to 6 significant figures:
- K_1(0.151) and K_2(0.151);
- the JP checks for GRB 221009A (12.2 TeV, Δt = 20 s): 4.368e19 and 9.276e11 GeV;
- predicted delays at 12.2 TeV: dim-5 4,674 s at M_s, 1,138 s at M_new,min and 71.6 s at M_Pl; dim-6 4.9e-10 s at M_s;
- Layer-1 values 3.529e16 and 5.649e7 GeV;
- IXPE E_QG,biref: BL Lac 1.866e30 GeV, Mrk 501 9.117e29 GeV;
- `|xi|` in the code's convention: 3.272e-12;
- the magnetar Weyl curvature 2.067e-9 m⁻², Δn_RF² = 1.088e-75, and ratio 2.430e-72.

Birefringence bounds are computed only for the four detected-PD blazars; 3C 273 (`detected_pd = False`) gets `null`. The ratios 535× M_s and 130× M_new,min are pure constant arithmetic (1e20/1.869e17, 1e20/7.68e17).

### T4L-V1: Lean compiles cleanly; mutations rejected

Lean 4.36.0 compiled `wave13_track4_observational_theorems.lean` offline (`ELAN_OFFLINE=1`, pure Init) in a mkdtemp copy: return code 0, 0 errors, 0 warnings. `#print axioms` for all 9 named theorems gives ⊆ {propext, Classical.choice, Quot.sound}; `model_c_ghost_free_beta_ceiling` uses only {propext, Quot.sound}. There are no `sorry`, `native_decide`, `admit`, `axiom` declarations or `implemented_by` in code (the only "sorry" is in the header comment). Five live mutations that make each statement false were all rejected:
- M1: β < 3(S + w_shift)
- M2: sign flip in theorem 4
- M3: 0 ≤ β in theorem 7
- M4: reversed Cauchy-Schwarz
- M5: 0 ≤ E_g in theorem 8

What the theorems mean is assessed in T4L-m1.

---

## Honest Open Limits

1. **Recollection-based references.** The CHW19 numbers and correlation matrix, the DES-SN5YR and Brout Ω_m values, the LHAASO, MAGIC, Fermi-LAT and Wei+17 numbers, the IXPE PD citations, and the Vasileiou et al. 2013 GRB list come from the auditor's knowledge; I did not re-read them offline. T4B-V5 and T4C-m2 carry this caveat explicitly.
2. **Profile-likelihood numerics.** The β profiles use multi-start, bounded Nelder-Mead on the audited (grid-integrated) likelihood, with β grids of 0.025-0.05 and linear interpolation of the Δχ² crossings. Nelder-Mead is not a global optimiser, so a missed lower minimum would *raise* the profile bounds further. The Δχ² = 2.71 threshold treats β ≥ 0 as a boundary parameter (a χ² mixture), which is standard but approximate.
3. **MCMC re-runs.** Only the Pantheon+ Model C f_δ suite was re-run (3 replicates at audited length and 1 at 3× length). All replicates share the audited `seed=203` initial ball, so their spread (0.0007) understates the Monte Carlo error. The other 13 suites were checked through their stored diagnostics only; the DESY5 (0.124) and All-5 (0.093) quantiles were not replicated, although the profiles support their verdicts.
4. **Physics scope not re-derived.** I confirmed that the growth equation follows from DM-frame energy transfer with smooth DE. Alternative coupling frames, DE perturbations, and the code's coupling of baryons together with dark matter (γ_Q uses total ρ_m) were not tested. The validity of the compressed CMB prior for Model C (early-time Ω̃_m) is accepted as the report states it (report:229).
5. **Out of scope.** Front A, the Front C Kerr spin and echo table (Table C2), and figures were not audited. The Kerr QNM solver is stubbed in the shim and its rows are ignored.
6. **Environment.** Deleting the mkdtemp directory of still-imported shim modules made CPython 3.13 segfault at interpreter-exit garbage collection (exit 139, reproduced). The probes therefore leave their mkdtemp trees in place. This does not affect any number.
