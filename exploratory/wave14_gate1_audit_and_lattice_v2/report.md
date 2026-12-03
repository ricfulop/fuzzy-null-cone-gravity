# Wave 14 Gate 1: Cross-Family Audit and Reverse-Physics Lattice v2

- **Date:** 2026-12-02
- **Branch:** `research/wave14-gate1-audit-and-lattice-v2-2026-12-02`. It is main `35f67a9` plus the Wave 14 Gate 0 commit `2e64ac6`. The quarantined Wave 12 commit `c3c4dca` is not an ancestor.
- **Audited commits** (read only through `git show`, `git diff` and `git archive`):
  - Wave 13 Track 4, `a0a5f68`;
  - Reverse-Physics Lattice + Paper II v0.5.3, `d0e2d6f`.
- **Auditors.** The audited work came from Gemini models. The cross-family auditors are:
  - claude-opus-5.5, lead and two sub-audits;
  - claude-fable-5.2, the Reverse-Physics and Paper II sub-audit.
- **Compute:** local CPU and offline Lean 4.36.0 only. No remote GPU, Modal or cloud launch, so the cost is zero.
- **Git:** committed locally. Not pushed, no PR.
- **Mirror:** [scratch mirror](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/)

## Executive summary

**Totals:** **12** CRITICAL, **19** MAJOR, **26** MINOR and **24** VERIFIED_PASS, across 81 findings in five areas.

1. **Track 4 keeps its measurements, but two headline claims fall.**
   - **What holds:**
     - The three primary ringdown detections and the null echo result.
     - The Teukolsky operator and its sign conventions.
     - The DES-SN5YR and Pantheon+ handling.
     - Exact chi-squared reproduction on the hardened Gate 0 loaders.
     - The Model C = constant-`w` wCDM identity.
     - The Front C arithmetic.
   - **What falls:**
     - **T4C-C1:** "Lorentz invariance `a_3 = 0` required by data" is a hard-coded `True`. Finite bounds cannot force a coefficient to zero, and photon data carry no information on the graviton `a_3`.
     - **T4B-C1:** "`beta >= 0.10` excluded at 95% on Pantheon+" does not reproduce. Four replicates give q95 = 0.104-0.106, and the profile bound is 0.108.
2. **Track 4 cannot be integrated as committed (L-M1).**
   - `a0a5f68` descends from the quarantined `c3c4dca`.
   - Fronts A and C import `module1d_kerr_superradiant_echo_phase`, which exists only in the quarantined Wave 12 Pillar 1 folder.
   - Front B imports cleanly once rewired to the Wave 14 Gate 0 loaders.
3. **Reverse-Physics Lattice v1 compiles cleanly, but its headline theorems are much weaker than claimed.**
   - It compiles with 0 warnings and standard axioms.
   - Six of its 17 public theorems are true by construction, and two more are in part (RPL-C1..C5). Its four "negative controls" cannot fail (RPP-C1).
4. **Paper II v0.5.3 is on HOLD.**
   - It has two CRITICAL content findings (P2V-C1, P2V-C2) and two CRITICAL citation findings (CIT-1, CIT-2).
   - The cited theorems state different equivalences from what the paper attributes to them.
   - The paper2-only cherry-pick recipe is prepared and tested, but it refuses to run without `--override-hold`.
5. **Lattice v2 is built.**
   - 57 pure-`Init` Lean theorems; 0 warnings, 0 `sorry`; axioms within `propext`, `Classical.choice`, `Quot.sound`; no `native_decide`.
   - 21 typed edges: 8 iff, 5 implies, 6 independent, 2 excludes.
   - 8 live mutation controls, all rejected by Lean.
   - It corrects the brief's framing in three places:
     - `a_3 = 0` is independent of the photon bounds, not forced by them.
     - `nu_l` lies in `(1.039596, 1.137058]`, not the closed interval `[1.0396, 1.1371]`.
     - `W3 <-> Q-flux = 0` is a Ward identity that is independent of the corner data.

**Act before the next dispatch.** The T4C-C1 overclaim has already been copied into the Wave 14 Gate 0 dispatch documents:
- `parallel_chat_briefs/brief2*.md` line 24: "Track 4's GRB 221009A + IXPE proof forces `a_3 = 0`, NOT nonzero `a_3`".
- The same brief at line 29 asks for "`a_3 != 0` slices" excluded by GRB 221009A.
- `toe_master_roadmap.md` lines 58, 93 and 108.

As written, Brief 2 would restrict the graviton `(g0, g2, a3)` SDP to `a3 = 0` on the strength of photon data. This audit does not edit those Gate 0 files, which belong to commit `2e64ac6`.

![Severity by area, and the four Lattice v2 obstruction modules](figures/fig2_audit_and_obstructions.png)

## Severity table

Counts come from [audit_summary.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_summary.json), which `consolidate_audit.py` generates from each area's summary table. Each finding ID is counted once. Two lead observations were merged into the sub-audit IDs that reached them independently: the `a_3` flag into T4C-C1, and the Model C identity into T4B-V3.

| Area | Auditor | CRITICAL | MAJOR | MINOR | VERIFIED_PASS | Total |
|---|---|---:|---:|---:|---:|---:|
| Track 4 Front A (Kerr Teukolsky, GWOSC echoes) | opus sub-audit | 0 | 4 | 5 | 6 | 15 |
| Track 4 Fronts B+C and Track 4 Lean | opus sub-audit | 2 | 2 | 10 | 8 | 22 |
| Paper II v0.5.3 citations | lead | 2 | 2 | 1 | 0 | 5 |
| Reverse-Physics lattice v1 and Paper II v0.5.3 | fable sub-audit | 8 | 10 | 8 | 8 | 34 |
| Lead: ancestry, lattice obligations, brief framing | lead | 0 | 1 | 2 | 2 | 5 |
| **Total** | | **12** | **19** | **26** | **24** | **81** |

Severity taxonomy, from the Wave 13 cross-family audit:
- **CRITICAL:** a headline claim is false, or its cited evidence is true by construction.
- **MAJOR:** a claim is materially overstated, rests on unverified numerics, or has a verification gap that could let a false result through.
- **MINOR:** provenance, wording or a latent issue that changes no conclusion today.
- **VERIFIED_PASS:** independently reproduced or stress-tested, and it holds.

## Findings index

Each finding has a full section, with the quoted claim, the probe and the numbers, in its area file:
- [Front A](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_track4_front_a/findings_front_a.md)
- [Fronts B+C](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_track4_front_bc/findings_front_bc.md)
- [Reverse Physics and Paper II](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_revphys_paper2/findings_revphys_paper2.md)
- [Citations](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_citations/citation_evidence.json)
- [Lead](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_lead/findings_lead.md)

### CRITICAL (12)

| ID | Area | Finding |
|---|---|---|
| T4C-C1 | Track 4 Front C | "`a_3 = 0` required by data" is the literal `True` at `front_c_heasarc_multimessenger_bounds.py:607`. It cannot follow from finite bounds, and the symbol collides with the graviton-EFT `a_3`. Lattice v2 module M2 is the formal basis. |
| T4B-C1 | Track 4 Front B | "`beta >= 0.10` excluded at 95% CL on Pantheon+" fails on re-run. Replicate q95 values are 0.1042, 0.1042, 0.1049 and 0.1059 (2,850 steps, R-hat 1.048), against an audited 0.0973. Profile delta-chi-squared at `beta = 0.10` is 2.261, below 2.71. |
| CIT-1 | Paper II tex:758, 762 | Thm 11 of arXiv:2608.27543 is a classical-limit equivalence: CL-HBAR (small hbar), CL-HENT (high entropy) and CL-CST. Paper II presents it as "Planck-scale quantization <=> `S >= 0`, forcing the Moyal bracket". |
| CIT-2 | Paper II tex:583 | BR-ORME means "orthogonal states are mutually exclusive", and Thm 7 makes it equivalent to the Born rule and von Neumann entropy. Paper II reads "not BR-ORME" as giving up rank-1 projections. |
| RPL-C1 | Lattice v1 T1 | "P1 derived / eliminated" is circular: the spin cap `2*j_max = k_BY` is a hypothesis. |
| RPL-C2 | Lattice v1 T8 | The "[B]FINENT via Type II_1" conjunct is `exists S : Int, S <= 0`. The boost-defect conclusion is assumed by the floor hypotheses. |
| RPL-C3 | Lattice v1 T7 | "Double Entropic Bound refutes volume law" amounts to "a cubic beats a quadratic"; the bound itself is never used. |
| RPL-C4 | Lattice v1 T10, T15 | The four-wall "iff" is `Iff.rfl` on a definition, and a static sub-10D model with `alpha_CS != 0` is valid. |
| RPL-C5 | Lattice v1 T17 | The reduction ledger is `decide` on six typed numerals, and it undercounts the file's own model. |
| RPP-C1 | `build_reverse_physics_lattice.py` | The "4/4 negative controls" cannot fail: two are literal `True` and two are constant arithmetic. |
| P2V-C1 | Paper II Sec. 13.1 | The Double Entropic Bound is asserted, not derived, and its lower half contradicts the Type II_1 claim in the same commit. |
| P2V-C2 | Paper II Sec. 11.2 | The Type II_1 "cure without rank-1 projections" rests on a finite-dimensional analogue that has rank-1 projections. |

### MAJOR (19)

| ID | Area | Finding |
|---|---|---|
| L-M1 | Lead | Track 4 descends from quarantined `c3c4dca`, and Fronts A and C import a quarantined-only module. The live import matrix is in `audit_lead/probes_lead_results.json`. |
| T4A-M1 | Front A | Every `|R_B|` and `kappa_B` bound depends on the echo calibration slope, and no independent check of that slope exists. The injection controls are circular: the noiseless ratio is 1.0000078 for slope x0.5, x2 and x3.7. |
| T4A-M2 | Front A | The "ruled-out" region holds only unphysical reflectivities: the implied peak `|R|` is 4.43, 3.85 and 1.92. Among passive walls, L(`kappa`=1)/L(0) = 1.38. |
| T4A-M3 | Front A | "Boltzmann loop gain < 1" is a grid artifact: the loop gain at `omega = 2 Omega_H` is 1 to within 6e-8. |
| T4A-M4 | Front A | 21 of the 27 Front A test asserts only re-read stored JSON, and the tolerances would admit m1 and m2. |
| T4B-M1 | Front B | The `beta` bounds rest on a LambdaCDM Planck `sigma8` prior. Without it the Pantheon+ profile bound moves from 0.108 to 0.134, and DESY5 from 0.151 to 0.282. |
| T4C-M1 | Front C | The dim-5 "FALSIFIED" and dim-6 "compatible" verdicts are literals at front_c:603-605. Perturbing the catalogs changes no Layer-2 number. |
| CIT-3 | Paper II tex:314 | QSTO:H and [B]WDQ are mischaracterized. |
| CIT-4 | Paper II tex:758 | Slide 68 conjectures a quantum-gravity lower bound on the DOF count. Volume scaling applies only to distant points, and "holographic" is absent. |
| RPL-M1 | Lattice v1 | The independence results are equation counting on a hand-built predicate, and all six witnesses break the driver's own P2-M_s lock. |
| RPL-M2 | Lattice v1 T14 | Regulator "non-equivalence" proves only that a tag field is injective. Two of the six regulators share all four booleans. |
| RPL-M3 | Lattice v1 | The "equivalences" are injectivity of hypothesised relations. The single P2-P4-M_s-g_s/v_6 class is not proved. |
| RPP-M1 | build driver | The 4x4 "QSTO:V + Type II_1 witness" is trivial: `0.3997 = 0.65*0.55*sqrt(1.25)`. |
| RPP-M2 | RAD Gate 6 | The gate accepts a proof of `False` from a custom axiom, misses 5 of 6 regulator-conflation phrasings, and compiles only 1 of the 31 files it counts. |
| P2V-M1 | Paper II Sec. 6.2 | "Exact gravitational QSTO:V cure" restates the known interior zero. The paper's own boundary-shell defect is 5.14-36.24. |
| P2V-M2 | Paper II Table 7 | The table inherits RPL-C1..C5 and puts three regulator tags in one "Equivalent" row. |
| P2V-M3 | Paper II Sec. 13.1 | The paper cites a Lean file and a "452 / 31" count that do not exist on main, which has 435 / 30. |
| HYG-M1 | d0e2d6f | One commit on a non-paper branch mixes 19 files across four areas. |
| HYG-M2 | d0e2d6f | "Gate 6 integrated into the gatekeeper skill" exists in 1 of 59 worktree copies, 0 global copies, and outside git. |

### MINOR (26)

- **Lead.**
  - L-m1: the brief's closed `nu_l` interval fails for `l >= 302`.
  - L-m2: Track 2's 119/132 PrimalInfeasible are status codes, not certificates.
- **Front A.**
  - T4A-m1: the "mixing" is a window-maximum ratio. The true values are 6.90, 7.45 and 10.57%.
  - T4A-m2: the 0.6-1.1% error is an extraction floor. The solver itself is good to 3e-6-1.7e-5.
  - T4A-m3: the whitening check is in-sample, with on-source `|Z|^2` 8-10% high.
  - T4A-m4: the time-slide seed uses Python `hash()`, so the Fisher p-value ranges over 0.246-0.593.
  - T4A-m5: the `dt_HL` check holds by construction.
- **Fronts B+C.**
  - T4B-m1: sigma values come from 1-dof `sqrt(delta-chi2)` with mixed references. 2-dof values are 4.75-7.83 sigma against LambdaCDM.
  - T4B-m2: the Planck "cross-calibration" is circular.
  - T4B-m3: the `z_*` formula carries an undocumented -1.93 offset.
  - T4B-m4: the emcee chains are unseeded.
  - T4B-m5: Pantheon+ cut wording (10 calibrators kept).
  - T4C-m1: the IXPE `|xi|` convention is 2-4x too tight.
  - T4C-m2: Layer-2 literature anchors are doubtful, one disagreeing by 218x.
  - T4C-m3: the Layer-1 "bound" is a sensitivity estimate.
  - T4C-m4: the magnetar coefficient should be alpha/30pi, not alpha/45pi.
  - T4L-m1: four Track 4 Lean theorems restate hypotheses.
- **Citations.** CIT-5: arXiv:2611.40005 is a decorative citation.
- **Reverse Physics and Paper II.**
  - RPL-m1: witnesses are misquoted.
  - RPP-m1: 3 of 8 tests only read JSON.
  - RPP-m2: "452 / 31" is true on one commit only.
  - RPP-m3: six vs seven regulators.
  - P2V-m1: wrong section numbers.
  - P2V-m2: the documented wave5 `unittest` command gives 28/37.
  - HYG-m1: stale base `9bc6a7f`.
  - HYG-m2: partial scratch mirror.

### VERIFIED_PASS (24)

- **Front A:**
  - T4A-V1: the Teukolsky operator, signs, spin-weighted harmonics and horizon BC match Teukolsky 1973 to 6.4e-16.
  - T4A-V2: an independent Leaver solver matches Berti-Cardoso-Will to 6.7e-7 and the audited solver to 1.3e-14.
  - T4A-V3: energy balance and the Robin wall.
  - T4A-V4: injection linearity. The 5.62 recovery is a noise draw; 20 other sites give 7.91 +/- 0.76.
  - T4A-V5: Fisher and Rice arithmetic.
  - T4A-V6: primary detections, p < 0.0052 each.
- **Fronts B+C:**
  - T4B-V1: DES-SN5YR `cov_tot`, BEAMS, SN-only `Omega_m` = 0.3518.
  - T4B-V2: Pantheon+ `z_HD > 0.01`, SN-only `Omega_m` = 0.3314.
  - T4B-V3: Model C = wCDM, no phantom crossing.
  - T4B-V4: exact chi-squared on the hardened loaders.
  - T4B-V5: CHW19 constants.
  - T4B-V6: the Wave 11 benchmarks are excluded under every sigma convention.
  - T4C-V1: Front C arithmetic to 6 significant figures.
  - T4L-V1: Track 4 Lean is clean, with 5/5 mutations rejected.
- **Reverse Physics and Paper II:**
  - RPL-V1: the v1 Lean is clean.
  - RPL-V2: 12/12 v1 mutations rejected.
  - RPP-V1: headline numbers reproduce, with byte-identical JSON.
  - RPP-V2: the RAD self-tests are live.
  - P2V-V1: the Paper II suite gives 200/200 through the pytest + uv route.
  - P2V-V2: the 63-page PDF builds with 0 undefined references.
  - P2V-V3: the new numbers are arithmetically right.
  - HYG-V1: the three-branch split is lossless in throwaway clones.
- **Lead:**
  - L-V1: P2S-C1 is reproduced formally.
  - L-V2: the corner pullback, `nu_l` and Ward independence.

### Coverage of the brief's checklist

| Brief item | Findings |
|---|---|
| (2+1)D Kerr Teukolsky mode-mixing signs | T4A-V1, T4A-V2, T4A-m1, T4A-m2 |
| Welch PSD whitening dof, injection SNR scaling | T4A-m3 (`nu_eff` = 39.9), T4A-V4, T4A-M1 |
| DES-SN5YR `cov_tot` vs `cov_sys` | T4B-V1 |
| Pantheon+ `z_HD > 0.01` cut | T4B-V2, T4B-m5 |
| Planck PR3 shift-prior calibration | T4B-m2, T4B-m3, T4B-V5, T4B-M1 |
| GRB 221009A / IXPE / NICER provenance stratification | T4C-M1, T4C-m1, T4C-m2, T4C-m3, T4C-m4, T4C-V1, T4C-C1 |
| All 9 Track 4 Lean theorems | T4L-V1, T4L-m1 |
| Reverse-physics Lean, build driver, RAD audit | RPL-*, RPP-* |
| Paper II v0.5.3 and its verification suite (run inside `paper2/`) | P2V-*, CIT-* |
| Rebase/split blueprint, paper2-only recipe | HYG-*, L-M1, section below |

## Lattice v2

The Lean file is [wave14_reverse_physics_lattice_v2.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/lattice_v2/wave14_reverse_physics_lattice_v2.lean), in namespace `W14LatticeV2`, 918 lines.

| Property | Value |
|---|---|
| Build | `lean` exit code 0, 0 warnings, 0 errors (about 6 s) |
| Theorems | 57, each with `#print axioms` |
| Axioms | All within `propext`, `Classical.choice`, `Quot.sound`. Eleven theorems use no axioms. |
| Static scan | No `sorry`, `admit`, `native_decide`, `axiom` declaration or `import` |
| Python cross-checks | Pass, in `lattice_v2/build_lattice_v2.py` |

The Python cross-checks cover:
- SymPy residuals, which are 0;
- ODE vs closed-form wCDM, agreeing to 1.8e-12;
- CPL literals against the pinned Track 4 `front_b_results.json`;
- `nu_l` in mpmath;
- Ward closure in `so(3)` (1.8e-15) and `gl(3)` (1.7e-13);
- the island literals against the Wave 13 audit's `p2s_module2b_benchmark`.

![Lattice v2: nodes, typed edges and the Lean theorem behind each edge](figures/fig1_lattice_v2.png)

| Module | Edge | Type | Lean theorem |
|---|---|---|---|
| M1 Model C | Model C ansatz <-> wCDM map (`w_shift = w0 + beta/3`) | iff | `ModelC.modelC_ansatz_iff_wcdm_map` |
| M1 | constant-`w` wCDM -> no crossing of `w = -1` | implies | `ModelC.modelC_no_phantom_crossing` |
| M1 | ghost-free prior -> never phantom | implies | `ModelC.modelC_ghost_free_never_phantom` |
| M1 | CPL crossing <-> endpoint signs differ | iff | `ModelC.cpl_crossing_iff_endpoints` |
| M1 | CPL crossing is independent of (not reachable by) Model C | independent | `ModelC.cpl_with_running_not_modelC` |
| M2 LIV | `xi = 0` <-> bound for every `eps > 0` | iff | `LIV.xi_zero_iff_every_bound` |
| M2 | `xi = 0` <-> symmetry `xi -> -xi` | iff | `LIV.xi_zero_iff_symmetric` |
| M2 | `xi = 0` <-> birefringence zero at all energies | iff | `LIV.biref_vanishes_iff_xi_zero` |
| M2 | finite bounds do not settle `xi = 0` | independent | `LIV.finitely_many_bounds_admit_nonzero_xi` |
| M2 | photon bounds do not settle graviton `a3` | independent | `LIV.a3_independent_of_photon_bounds` |
| M3 Corner | pullback -> full-sphere variance 0 | implies | `Corner.capVar_special_values` |
| M3 | full-sphere variance 0 <-> monopole empty | iff | `Corner.fullSphereVar_zero_iff_monopole_empty` |
| M3 | pullback -> all `l >= 2` mixed, given a `pi` bound | implies | `Corner.nu_mixed_of_pi_bound` |
| M3 | `W3 = 0` <-> `Q-flux = 0` | iff | `Corner.LieTrunc.w3_zero_iff_qflux_zero` |
| M3 | Ward closure independent of monopole / mixing data (2 edges) | independent | `Corner.ward_closure_independent_of_corner_data` |
| M4 Island | island membership -> box test | implies | `Island.box_necessary` |
| M4 | box test <-> support on 4 axis directions | iff | `Island.box_iff_axis_support` |
| M4 | box test does not imply island (P2S-C1 countermodel) | independent | `Island.box_not_sufficient` |
| M4 | slice certificate excludes the benchmark | excludes | `Island.slice_certificate_excludes` |
| M4 | lifted Farkas certificate excludes | excludes | `Island.lifted_farkas_excludes` |

**What Lattice v2 says about the brief's four obstructions:**
- **Model C.** Constant-`w` wCDM cannot cross `w = -1`, and ghost-free Model C is never phantom. All three recorded CPL fits do cross:
  - DESY5 at `z = 0.427`;
  - Pantheon+ at `z = 0.399`;
  - All-5 at `z = 0.444`.
  This is an algebraic obstruction to Model C. It is independent of the sigma levels, which T4B-C1 and T4B-m1 revise.
- **`a_3 = 0`.** The data do not force it. Finite bounds admit `xi != 0`, for example `xi = 1.635e-12` under `|xi| < 3.27e-12`. Exact `xi = 0` is equivalent to a symmetry, and the graviton `a3` is invisible to every photon observable. The correct statement is "dim-5 LIV with an O(1) coefficient at `M_s` is excluded (`E_QG,1 >= 535 M_s`)".
- **TT corner pullback vs `W3 + Q-flux = 0`.**
  - The pullback empties `l = 0` and `l = 1`, which is the same as zero full-sphere variance.
  - Every `l >= 2` is mixed, with `nu_l` strictly decreasing from `nu_2 = 1.137058` to the limit `sqrt(32/(3 pi^2)) = 1.039596`, which is never attained.
  - `W3 <-> Q-flux = 0` holds in every truncated Lie model with an additive projector. W3 itself fails in an `so(3)` oblique-projector model with the same corner data.
  - So the two sides are logically independent: neither proves or refutes the other.
- **Island vs box (P2S-C1).**
  - The box test is necessary, and equivalent to a 4-direction support test, but not sufficient: 136 of 289 quarter-grid box points of a triangle lie outside it.
  - The module2b benchmark `g2 = 2.2388` is below the box ceiling `3.7932`, and 47.7% above the no_j0 slice maximum `1.5162` (35.3% above std `1.6547`).
- **Track 2.** "119/132 PrimalInfeasible" stays as an unchecked status node, because no certificate exists (L-m2).

**Mutation controls.** `test_wave14_gate1.py` recompiles 8 mutated copies of the file in a temporary directory. Lean must reject each one:
- `ghost_free_prior_weakened`
- `desy5_wa_sign_flipped`
- `ixpe_xi_literal_inflated`
- `corner_identity_constant`
- `so3_ward_residual_zeroed`
- `box_countermodel_point_inside`
- `slice_max_above_benchmark`
- `nu_floor_at_l_100`

**Scope.** Lattice v1 (`d0e2d6f`) is not imported. It is audited separately (RPL-*), and its true-by-construction theorems are not reused. The lattice is a logical scaffold over FLRW-background, EFT and truncated-algebra models. It is not a proof of full gravitational consistency, and it does not identify Paper I's and Paper II's distinct nonlinear regulators with each other.

## Rebase / split blueprint

None of the commands below was run in this worktree or in the user's checkout. All of them avoid `c3c4dca`.

### Reverse Physics and Paper II (`d0e2d6f`): three branches, tested; paper2-only verdict HOLD

The sub-audit built and checked a three-commit split twice in throwaway clones: once in archive form and once index-only. Both runs reproduced all 19 files (14 + 3 + 2), and both gave the same merged tree, `c57ccbf`. The exact commands are in [findings_revphys_paper2.md](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_revphys_paper2/findings_revphys_paper2.md), section "Rebase / split blueprint". In outline:

1. `research/wave12-reverse-physics-lattice-rebased` from `35f67a9`, containing only `exploratory/wave12_reverse_physics_postulate_lattice/` (14 files), streamed with `git archive d0e2d6f`.
2. `paper2/v0.5.3-reverse-physics-framing` from `35f67a9`, containing only `paper2/README.md`, `paper2/paper2_einstein_gravity.tex` and `paper2/paper2_einstein_gravity.pdf`. `paper2/` is byte-identical between `9bc6a7f` and `35f67a9`, so this applies cleanly.
3. `docs/wave12-root-navigation` from `35f67a9`, applied as a three-way patch of `README.md` and `exploratory/README.md`, so that main's v6 map line survives.

The order is 1, then 2, then 3. Commit 3's counts must be recomputed if anything else lands first: on top of `2e64ac6` the count is 657 / 32, not 452 / 31.

**Paper2-only cherry-pick recipe: HOLD.** [paper2_only_cherry_pick_recipe.sh](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_revphys_paper2/paper2_only_cherry_pick_recipe.sh) takes the target repository as its first argument. It refuses the shared worktree, linked worktrees and existing branches. Without `--override-hold` it exits 3 and changes nothing. It is on hold for three reasons:
- The brief allows APPLY only if Paper II passes; it has four CRITICAL findings (P2V-C1, P2V-C2, CIT-1, CIT-2).
- A paper2-only pick would cite a Lean path and a "452 / 31" count that do not exist on main (P2V-M3).
- Table 7 inherits the lattice v1 defects (P2V-M2).

What moves it to APPLY:
- remove or reframe Eq. (32) and the word "refutes";
- restore the finite-dimensional qualifier at tex:583;
- reword tex:314;
- relabel or drop Table 7, and remove the cross-regulator "Equivalent" row;
- correct CIT-1..CIT-5;
- drop or recount "452 / 31".

### Track 4 (`a0a5f68`): do not cherry-pick; split by front

`a0a5f68` contains `c3c4dca`, so neither a cherry-pick nor a merge of it is allowed. The live import matrix gives three routes:

```bash
BASE=35f67a9beda43ede9f3e26620517ffbb4a975e1b      # or main after Gate 0 lands
G0=2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd        # Wave 14 Gate 0 (hardened loaders)
T4=a0a5f688fbb2e7f5059e872d5cf42876024236f8
D=exploratory/wave13_track4_live_observational_tests
C=/path/to/standalone/clone
git -C "$C" merge-base --is-ancestor c3c4dca "$T4" && echo "quarantined ancestry: stream files, never pick commits"
git -C "$C" switch -c research/wave13-track4-front-b-rebased "$G0"
git -C "$C" archive "$T4" -- "$D" | tar -x -C "$C"
# one-line rewire: the hardened loaders replace the quarantined-line Gate 0 folder
sed -i '' 's/"wave13_gate0_farkas_and_datasets"/"wave14_gate0_hardening_and_dispatch"/' "$C/$D/common_track4.py"
# then remove the WAVE12_P1_DIR sys.path entry and the Front A / Front C modules, results and figures from this branch
git -C "$C" add -- "$D" && git -C "$C" commit -m "wave13(track4): Front B only, on hardened Gate 0 loaders"
```

- **Front B: splittable.** With the rewire, `common_track4` and Front B import cleanly, and every `dl.*` call exists in the hardened loaders (`audit_lead/probes_lead_results.json`). Before landing, fix:
  - T4B-C1: re-state the Pantheon+ bound as about 0.108 (profile), or run longer seeded chains;
  - T4B-M1: the `sigma8` prior;
  - T4B-m4: seed emcee explicitly;
  - T4B-m1: 2-dof sigma conversion.
- **Front C: blocked on one call.** It uses `m1d.solve_leaver_kerr_qnm_*` only for the Kerr spin follow-up table. The Front A sub-audit's independent Leaver solver agrees with the audited one to 1.3e-14 (T4A-V2). It is the natural clean-room replacement, but it needs review before it becomes production code. T4C-C1 and T4C-M1 (literal verdicts) must be computed, not typed.
- **Front A: blocked.** It needs both the Leaver solver and `compute_kerr_sn_scattering`, the Sasaki-Nakamura scattering routine. It cannot land until one of two things happens:
  - a clean-room re-implementation lands on a clean branch;
  - the user explicitly releases that single Wave 12 file from quarantine.
- **Lean file.** `wave13_track4_observational_theorems.lean` is pure `Init` and self-contained, so it can travel with Front B. T4L-m1 should be addressed in the theorem statements or docstrings.

## Reproduction

```bash
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
cd exploratory/wave14_gate1_audit_and_lattice_v2
python3 lattice_v2/build_lattice_v2.py            # Lean compile + axioms + Python cross-checks -> lattice_v2_results.json
python3 audit_lead/track4_split_probe.py          # L-M1 import matrix (git archive into a temp dir)
python3 consolidate_audit.py                      # audit_summary.json from the five areas
python3 make_wave14_gate1_figures.py              # figures/fig1_*, fig2_* (PNG 300 dpi, PDF, SVG; Arial only)
python3 -m pytest -p no:cacheprovider -q          # all suites: lattice, mutations, sub-audits, hygiene, ancestry
```

**Full suite:** 91 passed, 0 skipped, 0 warnings, in about 2 minutes. This holds under `-W error`, with the four test files collected together:
- `test_wave14_gate1.py`: 28 tests;
- `test_revphys_paper2.py`: 36;
- `test_front_a.py`: 11;
- `test_front_bc.py`: 16.

**Where to run the tests.** Run the suite from a checkout of this branch. The three sub-audit test files read the audited commits through the repository that encloses the folder (`HERE.parents[2]`), and the paper2 recipe guard names this worktree's path. From the scratch mirror, which sits outside any repository, only `test_wave14_gate1.py` is self-sufficient:
- it passes 28/28 there, with the ancestry and split probes falling back to the main checkout and the branch ref;
- the three sub-audit files raise setup errors (49) because they find no enclosing repository.

The sub-audit probes regenerate their own JSON. They take longer: Front A about 90 s, Fronts B+C several minutes, and Reverse Physics / Paper II includes a single 33-minute run of the Paper II suite.
- `audit_track4_front_a/probes_front_a.py`
- `audit_track4_front_bc/probes_front_bc.py`
- `audit_revphys_paper2/probes_revphys_paper2.py`

## Deliverables

- [report.md](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/report.md), this file.
- [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/decisions.tsv), the lead decisions. Each sub-audit also keeps its own `decisions_*.tsv`.
- [audit_summary.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_summary.json) and [consolidate_audit.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/consolidate_audit.py).
- [lattice_v2/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/lattice_v2/): the Lean file, `build_lattice_v2.py` and `lattice_v2_results.json`.
- [figures/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/figures/): `fig1_lattice_v2` and `fig2_audit_and_obstructions`, each as PNG, PDF and SVG. `pdffonts` reports only ArialMT and Arial-BoldMT, and no file uses mathtext.
- [test_wave14_gate1.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/test_wave14_gate1.py).
- Sub-audit folders, each with a findings file, probes, results JSON, tests and a decisions log:
  - [audit_track4_front_a/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_track4_front_a/)
  - [audit_track4_front_bc/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_track4_front_bc/)
  - [audit_revphys_paper2/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_revphys_paper2/)
  - [audit_citations/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_citations/)
  - [audit_lead/](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/audit_lead/)

## Honest Open Limits

- **Pure `Init` has no real numbers.** Every `pi` statement in Lattice v2 takes a rational `pi` bound as a hypothesis (`pi^2 >= 9.8696`, `pi < 22/7`). The `nu_l` values in mpmath and SymPy are cross-checks, not Lean facts. The same holds for all transcendental quantities: `ln`, `sqrt` and the Planck mass ratio enter only as rational literals.
- **Lattice v2 formalizes logical structure over explicit models.** Those models are an FLRW background, a photon-dispersion map, a truncated Lie algebra with an additive projector, and planar convex sets. A result about those models carries over to the physics only as far as the model does. In particular:
  - the `a3` independence theorem says nothing about graviton bounds from non-photon data;
  - the Ward identity says nothing about whether the actual corner algebra has W3.
- **The Model C obstruction is background-level.** Perturbation-level effects are outside it: growth, `sigma8` and transfer functions. Those are what drive T4B-M1.
- **Citations.** The lead read the three sources in full: alphaXiv text for the two arXiv papers, and `pdftotext` for the Wayne State slides. Paraphrase checks are judgement calls. Exact quotes are recorded in `citation_evidence.json` so the user can check them.
- **Some sub-audit literature checks come from memory, not documents.** The Fronts B+C checks of the Layer-2 anchors and the CHW19 constants were made from the auditor's recollection without a network call, and are flagged as such (T4C-m2, T4B-V5).
- **Front B was only import-tested on the hardened loaders.** It was not re-run end to end under the L-M1 rewire. The Fronts B+C sub-audit separately reproduced every chi-squared on the hardened loaders exactly (T4B-V4).
- **The Paper II suite was run once,** about 33 minutes in an exported tree plus a 7-minute git-checkout re-run. The Gate 1 tests check its recorded counts and re-run one cheap script live. They do not repeat the full suite.
- **The Track 4 Front B Pantheon+ re-runs cover four replicates and one profile likelihood.** A fully converged chain (R-hat < 1.01) was not run.
- **The split blueprints were tested only in throwaway clones.** No real merge, push or PR was attempted. The Track 4 blueprint is the import matrix plus a written recipe; it was not built as a branch.
- **Quarantine is a user decision.** This audit read `a0a5f68`, which contains `c3c4dca`, only through `git show` and `git archive`. It did not apply, merge or cherry-pick either commit. Whether any Wave 12 file may be released is for the user to decide.
- **One full-suite run aborted.** The first combined run aborted after about 75 s with a fatal interpreter error, and its head was not captured. Four later runs, with identical command and environment, passed 91/91. The cause is unknown. A native-extension crash (h5py, astropy or SciPy) under `-W error` is the likeliest suspect, but this is not established.
- **No full-consistency claim.** Nothing here, including any VERIFIED_PASS, is a proof of full gravitational consistency. The papers' distinct nonlinear regulators are not equated anywhere in this audit.
