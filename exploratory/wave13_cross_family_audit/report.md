# Wave 13 Cross-Family Adversarial Audit of Wave 12 and Gate 0

| | |
| :--- | :--- |
| Auditors | Claude Opus 5.5 (Anthropic) as lead auditor for Gate 0, the dataset hub, the Pillar 2 SDP and repository hygiene. Four Claude Opus 5.5 sub-auditors covered Pillar 1, Pillar 2 (analytic and string-amplitude parts), Pillar 3 and Pillar 4. |
| Why cross-family | The Wave 12 adversarial review (`07d1928c`) ran inside the model family that produced Wave 12. Every auditor here is from a different family. |
| Baseline | Gate 0 commit `c47be51` (`research/wave13-gate0-farkas-and-datasets-2026-12-02`). It descends from the synced Wave 12 commit `c3c4dca`, which descends from `origin/main` at `9bc6a7f`. All three ancestry checks pass. |
| Audit branch | `research/wave13-cross-family-audit-2026-12-02`, created at `c47be51`. It is local only: not pushed, no PR. |
| Compute | Local CPU with 2 BLAS threads, offline Lean 4.36.0, Clarabel 0.11.1, NumPy 2.3.3, SciPy 1.16.2. Remote spend: $0. |
| Mode | Read-only. Audited files are imported or read, never edited. Mutated copies and source-patched variants live in memory or in temporary directories. |

## Verdict

1. **Two Wave 12 headline claims are false.**
   - **Pillar 2 (this report, P2S-C1).** Wave 12 says all four loop-shifted Wave 10 string points sit "strictly inside" the live R = 8 (`std`, `no_j0`) and R = 10 (`no_j0`) 1-loop SDP islands. The test behind this is a per-coordinate bounding box.
     - On module2d's own discretised problem, every point is infeasible, with exact-rational Farkas certificates: 8 of 8 at R = 8, and 8 of 8 at R = 10 with module2d's own 39-row truncation.
     - At the string g0, the string g2 is 35 % (`std`) and 47 % (`no_j0`) above the island's true g2 maximum.
     - Under a 16-fold heavy-mass grid refinement that maximum converges geometrically to about 1.78 (`std`) and 1.65 (`no_j0`). That is still 23 % and 33 % below the string g2.
     - The module2b benchmark point itself, (3.6442, 2.2388), is also exactly certified outside in both corners.
     - Measured against the 2D island, the same loop-shifted trajectory leaves it at g_s ≈ 0.17–0.24 on the 8× grid, not at the quoted g_s = 0.7134–0.7162.
   - **Pillar 3 (P3-C1).** The OTOC result "strictly below 2πT" does not survive a 4× finer time grid, which gives 1.39 × 2πT. The g = 0 harmonic control, printed as λ_L = 0, is 0.72 in the committed JSON.
2. **Seven headline claims rest on evidence that is true by construction.** The sub-audits found circular evidence behind:
   - the Page-circuit purification and release fraction (Pillar 1);
   - the 1-loop g0 floor and the "widths exceed the Moonshot 2 floor" comparison (Pillar 2 analytic);
   - the KMS-SDP containment check, which cannot fail, and the ν = 1/4 GAHS fit, which is an exact scaling identity (Pillar 3);
   - the isometry/CPTP bounds and the Goldilocks window (Pillar 4).

   Several of these physics statements are textbook-true. What fails is the claim that Wave 12's computation demonstrates them.
3. **Gate 0's Lean certificates are right, but the machine-checked chain around them has gaps.**
   - Both negative-control certificates are valid. This audit re-checked them in exact rational arithmetic against the raw float64 Pillar 2 system; the margins are 100 % and 4.3 %.
   - The certificate file never connects to the soundness theorems and states no infeasibility.
   - Its robustness radius is a trusted literal: Lean accepts a radius of 0.
   - Its "≤ 1 ULP" rounding ball undercovers the real quantization error of the whitened right-hand side by 147× to 3248×. The certificates hold only because their slack is 10⁹ to 10¹⁶ times larger.
4. **Gate 0's dataset hub is sound, with one caveat.** All 27 files match their SHA-256 hash and byte size, and tampered or missing files are detected. The caveat: the DES-SN5YR matrix returned as `cov_sys` is indefinite, with 832 negative eigenvalues.
5. **Much of the underlying numerics is sound.** The following reproduce independently and are converged where tested:
   - Leaver QNMs, Sasaki–Nakamura scattering and the χ = 0.99 cavity numbers (Pillar 1);
   - the VS partial waves and the genus-1 integrals (Pillar 2 analytic);
   - the classical Benettin exponents and the Myers-cliff location x_c (Pillar 3);
   - the Petz fidelities and the fusion rules (Pillar 4);
   - both Gate 0 certificates.

   The defects lie mostly in how these numbers are turned into claims.

### Severity counts

| Area | CRITICAL | MAJOR | MINOR | VERIFIED_PASS | Details |
| :--- | ---: | ---: | ---: | ---: | :--- |
| Gate 0 Lean verifier, datasets, hygiene (lead) | 0 | 2 | 4 | 5 | this report |
| Wave 12 Pillar 2 SDP (lead) | 1 | 3 | 1 | 1 | this report |
| Wave 12 Pillar 1 (sub-audit) | 1 | 7 | 6 | 10 | [pillar1/findings_pillar1.md](pillar1/findings_pillar1.md) |
| Wave 12 Pillar 2 analytic (sub-audit) | 2 | 5 | 7 | 9 | [pillar2_analytic/findings_pillar2_analytic.md](pillar2_analytic/findings_pillar2_analytic.md) |
| Wave 12 Pillar 3 (sub-audit) | 3 | 8 | 8 | 10 | [pillar3/findings_pillar3.md](pillar3/findings_pillar3.md) |
| Wave 12 Pillar 4 (sub-audit) | 2 | 8 | 5 | 8 | [pillar4/findings_pillar4.md](pillar4/findings_pillar4.md) |
| **Total** | **9** | **33** | **31** | **43** | |

### Severity scale

- **CRITICAL:** a headline claim is false, or the evidence cited for it is true by construction, so the claim is unsupported as stated.
- **MAJOR:** a claim is materially overstated or rests on unconverged or unverified numerics, or a verification chain has a gap that could let a false result through.
- **MINOR:** provenance, wording, presentation, or a latent issue that changes no conclusion today.
- **VERIFIED_PASS:** independently reproduced or stress-tested, and it holds.

## Reproduction

```bash
cd exploratory/wave13_cross_family_audit
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
# QG_DATA_CACHE defaults to the Gate 0 cache path in dataset_loaders.py, which is the path the brief specifies.
python3 audit_probes.py                          # lead probes -> audit_probe_results.json (about 15 min; see timings_sec)
python3 audit_probes.py --merge --only p2sexit   # re-runs one section in place (also p2sr10, p2smod2b, gate0, datasets, hygiene)
python3 -m pytest -q -p no:cacheprovider test_cross_family_audit.py          # 18 passed, 1 skipped in 15 s
W13_AUDIT_LEAN=1 python3 -m pytest -q -p no:cacheprovider test_cross_family_audit.py   # 19 passed in 76 s (live Lean mutations)
(cd figures && python3 make_fig_island.py)       # Figure 1 (uses cached fig_island_data.json; --recompute rebuilds it)
(cd pillar1 && python3 -W ignore probes_pillar1.py)              # sub-audit probes; each folder has its own test file
(cd pillar2_analytic && python3 probes_pillar2_analytic.py)
(cd pillar3 && python3 probes_pillar3.py)
(cd pillar4 && python3 probes_pillar4.py)
```

The recorded `audit_probe_results.json` comes from one full run (gate0 166 s, datasets 3 s, p2sdp 611 s, hygiene 19 s). Sections added later were then merged in with `--merge --only`: p2sr10 (9 s), p2sexit (226 s, which adds the module2b trajectory) and p2smod2b (3 s). The probes are deterministic: the re-run exit section reproduces the earlier hh/FW-B exits exactly. A single full run of the current script produces every section.

The sub-audit test files pass 21 (Pillar 1), 16 (Pillar 2 analytic), 21 (Pillar 3) and 18 (Pillar 4) tests.

`audit_probes.py` never writes into an audited folder. The Lean mutation tests compile copies in a temporary directory. The refined spectral grids are built by substituting literals into the source of `module2c._build_ir_smeared_system` in memory.

## Findings index

| ID | Severity | Area | Finding |
| :--- | :--- | :--- | :--- |
| P2S-C1 | CRITICAL | Pillar 2 SDP | The four string points, and the module2b benchmark point, are outside the R = 8 and R = 10 islands they are claimed to be strictly inside; the bounding-box test cannot see this |
| P1-C1 | CRITICAL | Pillar 1 | The Page-circuit "purification" is a hard-coded `return 0.0`; `f_rel_min ≥ 84.63 %` and `1 − 1.42e-79` are closed-form arithmetic |
| P2A-C1 | CRITICAL | Pillar 2 analytic | The 1-loop IR floor `g_0,min` and every SM/MSSM/Pure-GR g0 difference are hand inputs that the SDP returns unchanged |
| P2A-C2 | CRITICAL | Pillar 2 analytic | "VS 1-loop widths exceed the Moonshot 2 floor" compares the floor with itself; 6.283 and 18.85 are 2π and 6π from hand-set prefactors |
| P4-C1 | CRITICAL | Pillar 4 | Isometry `< 1e-13` and CPTP `≤ 7.93e-15` hold for any input, random tensors included (explicit polar step and kernel padding) |
| P4-C2 | CRITICAL | Pillar 4 | The Goldilocks window, the collapse and the "Fisher 1/8" slope are properties of the Gamma clock; the code drops out at k = ∞ |
| P3-C1 | CRITICAL | Pillar 3 | The OTOC "strictly below 2πT" maximum becomes 1.39 × 2πT on a 4× finer time grid; the g = 0 harmonic null, printed as 0, is 0.72 in the committed JSON |
| P3-C2 | CRITICAL | Pillar 3 | The KMS-SDP containment check cannot fail: every ED value doubled still lies inside bands that are a median 12.6× the ED value |
| P3-C3 | CRITICAL | Pillar 3 | The GAHS ν = 1/4 fit is an exact scaling identity of the μ = α = 0 Hamiltonian |
| G0-M1 | MAJOR | Gate 0 Lean | The certificate file is not linked to the soundness theorems, states no infeasibility, and trusts its robustness radius (Lean accepts radius 0) |
| G0-M2 | MAJOR | Gate 0 Lean | The rounding ball assumes ≤ 1 integer unit per literal; the whitened right-hand side is off by up to 5.5 × 10⁵ units. The certificates survive on slack alone |
| P2S-M1 | MAJOR | Pillar 2 SDP | `svd_tol = 3e-5` drops 7 of 46 R = 10 rows, making R = 10 a relaxation: 10 of 44 R = 10 bounds exceed the nested R = 8 bounds, and the full 46-row problem disagrees by 8.1 % between formulations or fails |
| P2S-M2 | MAJOR | Pillar 2 SDP | "Certified Clarabel bounds" are mostly `AlmostSolved` solves with no dual certificate. Refining the mass grid raises module2d's own island bounds by 9–24 %, and they are still rising |
| P2S-M3 | MAJOR | Pillar 2 SDP | The g_s exit couplings are 1D projections (`no_j0` g2 exits 0.7134 and 0.7162); the same module2b trajectory leaves the 2D island at g_s ≈ 0.24 (`std`) and 0.17 (`no_j0`) on the 8× grid |
| P1-M1 to P1-M7 | MAJOR | Pillar 1 | Ergoregion margin is a grid artifact; critical spins are fragile; LISA SNR is low by √5; Kerr wall phase unverified (×20 echo energy at χ = 0.99); TD/FD agree only in total energy; Lean premises assume the results; tests re-read stored flags |
| P2A-M1 to P2A-M5 | MAJOR | Pillar 2 analytic | Wrong-sign winding control tuned to γ = 0.10; genus-1 volume trends misstated; the `dg0` formula is unsourced; `c_gr_lowj = (261/30)/120` untraceable; δa₃ vs "CEMZ 0.5" is decorative |
| P3-M1 to P3-M8 | MAJOR | Pillar 3 | The N = 4 "full exact" h_KS has 45 positive exponents against 27 physical; K_tan partial sums capture 64 % / 14 % / ~4 % at N = 6 / 8 / 12; level statistics use unconverged Fock levels; the SFF threshold is fragile; thermal ED is unconverged at T ≥ 4; the "certified" KMS edges move 2.5× with solver tolerance; Lean and tests are proxies; the scar count runs 3–8 |
| P4-M1 to P4-M8 | MAJOR | Pillar 4 | Finite-k results depend on an unforced inner-product convention (8.4× at k = 4); whitened codes not U_q-invariant; curvature attribution confounded; fit uses 19 of "35" points; "40 %" RT is a heavy-tailed mean; spin-1 crossover at k = 7, not k ≥ 8; Lean restates hypotheses; tests are tautological |
| G0-m1 | MINOR | Gate 0 Lean | No `0 < bs` guard in Lean; the positivity of `bs_Z = 754951104400042` is trusted |
| D-m1 | MINOR | Datasets | DES-SN5YR `cov_sys` is indefinite (832 negative eigenvalues); the SN covariances are never checked for positive-definiteness |
| D-m2 | MINOR | Datasets | DESI DR1 is cached and hashed but has no loader; the Pantheon+ covariance is asymmetric at 3.0e-8 |
| H-m1 | MINOR | Hygiene | `verify_wave12_hygiene.py` diffs `origin/main..HEAD`, so it fails on Gate 0 and every descendant branch |
| P2S-m1 | MINOR | Pillar 2 SDP | module2d's comment says `svd_tol = 3e-5` keeps 42/46 rows; the runs keep 39/46 |
| (sub-audits) | MINOR | Pillars 1–4 | 6 + 7 + 8 + 5 items; see the findings files |
| G0-V1 to G0-V4 | VERIFIED_PASS | Gate 0 Lean | Clean offline compile; bit-exact literals; exact end-to-end validity on the raw float64 system; the +v_pole control is exactly feasible |
| D-V1 | VERIFIED_PASS | Datasets | 27/27 SHA-256 and size matches; tamper and missing-file detection; the BAO, RSD and Pantheon+ covariances are positive definite |
| P2S-V1 | VERIFIED_PASS | Pillar 2 SDP | The two module2c negative controls are genuinely infeasible; the R = 8 rows lie in the R = 10 row space to 1.2e-15 |
| (sub-audits) | VERIFIED_PASS | Pillars 1–4 | 10 + 9 + 10 + 8 items, including Leaver QNMs, Sasaki–Nakamura convergence, VS partial waves, genus-1 integrals, Benettin exponents, x_c and the Petz fidelities |

---

## Wave 12 Pillar 2 SDP: conditioning and island membership (lead)

![Island membership: bounding-box test vs true cross-section](figures/fig1_island_box_test_vs_cross_section.svg)

**Figure 1. The module2d bounding box contains the string points; the island does not.** (a, b) R = 8 SM+GR island at the Wave 10 benchmark (λ = G_N M_gap² = 9.37 × 10⁻⁴, μ = M_Z), sliced at the string-point a₃ = 1.2 × 10⁻⁶. Shading is the original module2c grid (44 heavy-mass bins). The dark dashed line is the upper edge on a 4× denser mass grid. The grey dashed rectangle is the per-coordinate box module2d uses as its membership test. Red crosses mark points inside the box that are infeasible. (c) The slice maximum g2_max at the 4d_optical_hh/FW-B g0 as the mass grid is refined. Dotted lines are geometric extrapolations; the orange line is the string g2. Single deterministic solves; no seeds involved. PDF: [figures/fig1_island_box_test_vs_cross_section.pdf](figures/fig1_island_box_test_vs_cross_section.pdf); data: [figures/fig_island_data.json](figures/fig_island_data.json) and `p2s_grid_convergence` in [audit_probe_results.json](audit_probe_results.json).

### P2S-C1 (CRITICAL): the loop-shifted string points are outside the islands they are claimed to be strictly inside

- **Claims:**
  - [wave12_synthesis/report.md:16](../wave12_synthesis/report.md#L16): "places all four Stage 2 `(branch x FW-B/FW-flat)` loop-shifted Wave 10 string points strictly inside live `R = 8` (`std`, `no_j0`) and `R = 10` (`no_j0`) 1-loop SDP islands".
  - The cross-pillar table in the same report says Wave 10 string branches "stay inside certified Clarabel bounds once SVD/SOC scaling is properly conditioned".
  - [Pillar 2 report:111](../wave12_pillar2_loop_positivity_and_modular_gravity/report.md#L111), §6.2, and its table at lines 113–118 mark every point `(True, True, True)`.
  - [Pillar 2 report:5](../wave12_pillar2_loop_positivity_and_modular_gravity/report.md#L5) keeps the module2b benchmark (`g_0 = 3.6442`, `g_2 = 2.2388`) "inside the `R = 8` Clarabel `no_j0` `g_2 <= 3.7932` ceiling".
- **Code:** [module2d…py:651-686](../wave12_pillar2_loop_positivity_and_modular_gravity/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py#L651). Membership is tested as `g0_min <= g0 <= g0_max and g2_min <= g2 <= g2_max and a3 <= a3_max_soc`. Each bound is the extreme of a separate SDP. For a convex island this per-coordinate box is necessary for membership but not sufficient.
- **Reproduction:**
  - `audit_probes.py` sections `p2s_island_membership`, `p2s_exclusion_certificates`, `p2s_r10_truncated_exclusion`, `p2s_module2b_benchmark`, `p2s_grid_convergence` and `p2s_certificate_transfer`.
  - Tests `test_finding_box_test_false_positive_inside_reported_r8_noj0_box`, `test_finding_string_point_is_outside_r8_noj0_cross_section`, `test_finding_exact_farkas_certificate_excludes_string_point`, `test_finding_module2b_benchmark_point_is_exactly_excluded_from_r8_noj0_island`, `test_finding_string_point_stays_outside_on_4x_refined_grid` and `test_finding_string_point_excluded_at_r10_even_with_module2d_truncation`.
  - The membership problem reuses module2d's cone structure, caps, column scaling and right-hand side (`_build_ir_rhs_and_floors`, `SM_plus_GR`, `M_gap`, `M_Z`), with g0, g2 and a3 pinned to the string values and `a3sq = a3² + t`, `t ≥ 0`.
- **Observed on the module2d grid:**

  | Point (g0, g2) | `std`: slice g2 range at string g0 | Excess over max | `no_j0`: slice g2 range | Excess over max |
  | :--- | :---: | ---: | :---: | ---: |
  | 4d_optical_hh/FW-B (3.5731, 2.1960) | [0.211, 1.622] | 35.4 % | [0.454, 1.489] | 47.5 % |
  | 4d_optical_hh/FW-flat (3.6349, 2.2325) | [0.219, 1.650] | 35.3 % | [0.469, 1.513] | 47.6 % |
  | 4d_ot_inclusive/FW-B (3.3295, 2.0519) | [0.184, 1.512] | 35.7 % | [0.399, 1.394] | 47.2 % |
  | 4d_ot_inclusive/FW-flat (3.5342, 2.1667) | [0.207, 1.605] | 35.0 % | [0.446, 1.474] | 47.0 % |

  - **Exact certificates:** each pinned point is `PrimalInfeasible`. Converting Clarabel's dual vector to exact rationals and re-checking it against the unscaled float64 system certifies infeasibility in all 8 cases. The relative margins are 0.985–0.988 (`no_j0`) and 0.9999–1.0 (`std`), with zero failing cone conditions. Two `std` points needed a fallback solver setting (`InsufficientProgress` first).
  - **The module2b benchmark itself.** The un-broadened benchmark point (VS tree plus genus-1 shifts at g_s = 0.4711, a₃ = 0) is (3.6442, 2.2388). It is also exactly certified infeasible in both corners, with relative margins 0.99994 (`std`) and 0.9936 (`no_j0`). Its g2 is 35.3 % and 47.7 % above the slice maxima, which are 1.655 and 1.516.
  - **R = 10:** with module2d's own truncation (`svd_tol = 3e-5`, 39 of 46 rows), the slice maximum is 1.493 (`no_j0`) and 1.625 (`std`). All 8 point–corner pairs are exactly certified infeasible: relative margins 0.926–0.946 (`no_j0`) and 0.9999 (`std`). The slice maxima are 1.396–1.517 (`no_j0`) and 1.513–1.653 (`std`), against string g2 values of 2.05–2.23.
  - **The box test fails in both directions.** (0.05, 3.70) and (10.5, 0.01) lie inside the reported R = 8 `no_j0` box but are `PrimalInfeasible`. The island's lower g2 edge rises with g0, and its upper edge stays far below the box top.
- **Grid robustness:** the discretised spectrum is an inner approximation of the continuum, so a discrete upper bound can only grow under refinement.
  - Re-solving on refined grids at the hh/FW-B g0 gives the following slice maxima:

    | Refinement | `std` g2_max | `no_j0` g2_max |
    | :--- | ---: | ---: |
    | Original (44 mass bins, J ≤ min(40, 2.5√m² + 8), 56 impact-parameter columns) | 1.6224 | 1.4888 |
    | 4× impact-parameter sampling in [0.5, 300] | 1.6223 | 1.4891 |
    | 4× sampling extended to b ∈ [0.25, 600] | 1.6222 | 1.4902 |
    | Spin cutoff raised to J ≤ min(80, 5√m² + 16) | 1.6245 | not solved |
    | Mass range extended from m² = 2000 to 2 × 10⁴ | 1.6222 | 1.4887 |
    | 2× mass density | 1.7028 | 1.5734 |
    | 4× | 1.7424 | 1.6134 |
    | 8× | 1.7621 | 1.6333 |
    | 16× | 1.7721 | 1.6432 |
    | Geometric extrapolation (step ratio 0.51 `std`, 0.50 `no_j0`) | 1.782 | 1.653 |

  - Only the mass density matters, and its effect converges at first order with a step ratio near 1/2. At the extrapolated limit the string g2 = 2.196 is still 23.2 % (`std`) and 32.8 % (`no_j0`) above the slice maximum. For 4d_ot_inclusive/FW-B the limits are 1.661 and 1.546 against g2 = 2.052, so the string point is 23.6 % and 32.7 % above them.
  - Limit of the evidence: the exact certificates are proofs for the discretised problem that module2d itself solves. They do not transfer to the refined grid as they stand. Re-checking the coarse dual vectors against the 8× grid with every truncation relaxed (18,100 scalar states, 8,993 PSD blocks, J ≤ 80, m² ≤ 2 × 10⁴, 224 impact-parameter columns) fails for all 8 points. The failures are at 14–33 PSD blocks per point, all of them impact-parameter columns between or beyond the original sample points. Exclusion from the continuum island therefore rests on the convergence study, not on a certificate.
- **Why it matters:**
  - Wave 12's central compatibility statement, that loop-corrected Type II string points sit inside the 1-loop bootstrap islands, is reversed by Wave 12's own SDP.
  - The tree-level VS point (2ζ(3), ζ(5)) is inside the `std` island and marginal for `no_j0`: `InsufficientProgress` on the original grid, feasible on the 2× grid. The tension is therefore created by the loop shifts. At g_s = 0.4711 the genus-1 term adds 2π I_E2 g_s² = +1.20 to g2, against +1.24 to g0, while the island's g2 ceiling rises much more slowly with g0.
  - The cross-pillar wording "stay inside certified Clarabel bounds" inherits the error.
  - `module2b`'s "inside all three Attack 1 g0 bounds" and "inside the `R = 8` `no_j0` g2 ≤ 3.7932 ceiling" are literally true. But each is a one-coordinate projection, so neither says anything about membership.
- **Remediation:**
  - Replace the box test with the pinned-point feasibility problem, and ship its Farkas certificate. The rational check in `exact_farkas_check` (or the Gate 0 Lean pipeline) can verify it.
  - Report membership on a converged grid, with a margin.
  - Restate the compatibility claim. With the current SDP, the loop-shifted points violate the 1-loop island by roughly 23–33 % in g2.

### P2S-M1 (MAJOR): `svd_tol = 3e-5` turns R = 10 into a relaxation and hides an unconverged, ill-conditioned problem

- **Claims:**
  - [wave12_synthesis/report.md:42](../wave12_synthesis/report.md#L42) discloses "exact `39/46` kept SVD rows on equilibrated `R = 10` (`svd_tol = 3e-5`, `max_rel_eq_res = 3.60e-5`, `<= 0.419%` Bridge B / `3.17%` Wave 10 shifts) plus the `svd_tol = 1e-8` (`45/46`, `AlmostSolved`, `g0_max = 22.7524`) sensitivity check".
  - [Pillar 2 report:89](../wave12_pillar2_loop_positivity_and_modular_gravity/report.md#L89) makes the same claim.
- **Code:**
  - [module2d…py:145-148](../wave12_pillar2_loop_positivity_and_modular_gravity/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py#L145) keeps rows with `s > svd_tol * s[0]` and switches the row whitening `p_exp` at `svd_tol = 1e-6`.
  - Lines 593, 643 and 644 use `3e-5` for every R = 10 solve.
- **Reproduction:**
  - `audit_probes.py` sections `p2s_nesting` and `p2s_svd_sweep`.
  - Tests `test_finding_r10_bounds_exceed_nested_r8_bounds` and `test_finding_r10_svd_truncation_changes_bridge_b_bound_by_more_than_3pct`.
- **Observed:**
  - **Nesting.** Every R = 8 constraint row is an exact linear combination of the R = 10 rows (least-squares residual 1.24e-15). So the full R = 10 island is contained in the R = 8 island, and every R = 10 upper bound must be ≤ its R = 8 counterpart.
  - **Recorded violations.** 10 of 44 recorded comparisons violate this. Examples: Wave 10 `no_j0` g0_max 10.666 → 11.005 (+3.17 %); a3_max (`std`) +2.58 %; Bridge B g0_max up to +0.29 %; the `no_j0` tree g2 3.786 → 3.815. The disclosed "shifts" are relaxation artifacts, not R-convergence.
  - **svd_tol sweep** (Bridge B, SM + GR, μ = M_Z, g0_max):

    | Rows kept | `svd_tol` | Whitening p = 0 | Whitening p = 1 | Status |
    | ---: | :--- | ---: | ---: | :--- |
    | 38 (R = 8) | 1e-12 | 22.938 | | AlmostSolved |
    | 39 | 3e-5 | 23.004 | 23.003 | Solved |
    | 42 | 1e-6 | 22.887 | 22.890 | AlmostSolved |
    | 45 | 1e-8 | 22.778 | 22.752 | AlmostSolved |
    | 46 | 1e-10, 1e-12 | 21.786 | 20.145 | AlmostSolved |

    With all 46 rows the two algebraically equivalent formulations disagree by 8.1 %. The kept-39 value is 5.6 % above the full-rank p = 0 value.
  - **The Wave 10 benchmark problem fails at full rank.** It is the problem behind the string-point R = 10 box: both `no_j0` objectives return `InsufficientProgress` with all 46 rows, under either whitening.
- **Why it matters:**
  - The disclosed 3e-5 vs 1e-8 comparison (0.1 % apart) looks like a convergence check, but the 46-row problem is where the answer moves (−5.6 % to −12 %).
  - Truncation drops exactly the constraints that distinguish R = 10 from R = 8. The R = 10 numbers are therefore not refinements of R = 8.
- **Remediation:**
  - Solve R = 10 at full rank in extended precision, or with a better-conditioned functional basis (orthogonalised against the column measure, as done for R = 8).
  - Check nesting explicitly (R = 10 bound ≤ R = 8 bound) as a gate before reporting.

### P2S-M2 (MAJOR): "certified" Clarabel bounds are uncertified and under-resolved

- **Claims:**
  - The synthesis cross-pillar table: "certified Clarabel bounds".
  - The Pillar 2 report and the synthesis quote island bounds to 4–5 significant figures (for example `g_2 ≤ 3.7932`, `g_0,max ~ 31.61..31.74`).
- **Observed:**
  - The recorded R = 8 Wave 10 bound bundles are mostly `AlmostSolved`: 6/6 (`std`) and 4/6 (`no_j0`) in `module2d_results.json` → `loop_shifted_string_compatibility.bounds_R8_*.statuses`. None ships a dual certificate.
  - Gate 0's Lean pipeline certifies only the two negative controls (G0-V3), not any bound.
  - Under heavy-mass refinement, module2d's own box bounds move as follows (`p2s_grid_convergence`, module2d's solver and settings, Wave 10 benchmark):

    | Bound | Original (44 bins) | 4× (176) | 16× (704) | Change |
    | :--- | ---: | ---: | ---: | ---: |
    | `std` g0_max | 31.661 | 34.311 | 34.656 | +9.5 % |
    | `std` g2_max | 14.163 | 16.477 | 16.764 | +18.4 % |
    | `no_j0` g0_max | 10.666 | 12.109 | 12.388 | +16.1 % |
    | `no_j0` g2_max | 3.766 | 4.494 | 4.677 | +24.2 % |

    All twelve solves end `AlmostSolved`, and the bounds are still rising between 4× and 16×.
  - The slice maxima above rise by 9.2 % (`std`) and 10.4 % (`no_j0`) from the original grid to the 16× grid.
- **Why it matters:**
  - The discretised spectrum is an inner approximation, so every reported upper bound underestimates its continuum value. The gap is 9–24 % here, while Wave 12 quotes the bounds to 4–5 significant figures.
  - Exit couplings defined by "a trajectory crosses a bound" inherit this error directly. For example, module2d's own 1-loop `no_j0` g2 ceiling rises from 3.77 on the original grid to at least 4.68 on the 16× grid. The tree-level R = 8 ceiling behind the 0.7134 exit is 3.7932.
  - This does not rescue P2S-C1: the island's cross-section at the string g0 converges well below the string g2 (Figure 1c).
- **Remediation:** report each bound with its grid-refinement extrapolation and its solver status. Call a bound "certified" only when a verified dual certificate accompanies it.

### P2S-M3 (MAJOR): exit couplings are 1D projections; the 2D exit of the same trajectory is far earlier

- **Claims:**
  - [Pillar 2 report:44](../wave12_pillar2_loop_positivity_and_modular_gravity/report.md#L44): the module2b trajectories cross "the `R = 8` Clarabel `no_j0` ceiling `g_2 <= 3.7932` at `g_s = 0.7134`. The Wave 10 benchmark `g_s = 0.4711` remains strictly inside both".
  - [Pillar 2 report:122](../wave12_pillar2_loop_positivity_and_modular_gravity/report.md#L122): anisotropy shifts "the `R = 10` `no_j0 g_2` perturbative exit from `g_s_cross = 1.3693` down to `0.7162`".
  - The synthesis (line 16) repeats `no_j0 g_2` exits at `g_s = 0.7162`.
- **Code:** each exit solves one coordinate against one recorded bound. For example, `g_s_cross_no_j0` solves g0_tree + 2π I_0 g_s² = g0_max ([module2b…py:445-447](../wave12_pillar2_loop_positivity_and_modular_gravity/module2b_genus1_modular_graph_integral.py#L445)). The g2 exits at [module2d…py:484-485](../wave12_pillar2_loop_positivity_and_modular_gravity/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py#L484) invert ζ(5) + 2π I_E2 g_s² = g2_max in the same way: (3.7932 − ζ(5)) / (2π · 0.8619) = 0.7134².
- **Reproduction:**
  - `audit_probes.py` section `p2s_true_exit`. It bisects g_s along two trajectories, with I_0 = 0.8893 and I_E2 = 0.8619 from `Wave10_aniso_v6_3`, a₃ = 0 and 10 bisection steps.
    - **module2b**, the trajectory behind the quoted exits: g0 = 2ζ(3) + 2π I_0 g_s² and g2 = ζ(5) + 2π I_E2 g_s².
    - **4d_optical_hh/FW-B**: the same shifts added to the broadened FW-B point (g0_FW(g_s), g2_FW(g_s)).
  - At each g_s the probe compares g2 with the island's g2 maximum at that g0.
  - The section `p2s_module2b_benchmark` certifies the benchmark point itself (P2S-C1).
- **Observed:** the 2D exit coupling, with the g2 excess over the slice maximum at g_s = 0.4711 in brackets:

  | Grid | module2b `std` | module2b `no_j0` | hh/FW-B `std` | hh/FW-B `no_j0` |
  | :--- | ---: | ---: | ---: | ---: |
  | Original (44 mass bins) | 0.137 (+0.58) | 0 * (+0.72) | 0.141 (+0.57) | 0 * (+0.71) |
  | 8× mass density | 0.236 (+0.44) | 0.172 (+0.58) | 0.239 (+0.43) | 0.176 (+0.56) |
  | Wave 12 (1D g2 projection) | — | 0.7134 (R = 8), 0.7162 (R = 10) | — | — |

  \* Marginal. At g_s = 0.001 both trajectories sit essentially at the VS tree point, which is 0.011 above the `no_j0` slice maximum on the original grid and 0.087 below it on the 8× grid.

  - The two trajectories differ by less than 0.005 in exit coupling: the FW broadening barely matters, and the genus-1 shift decides the exit.
  - The slice maxima rise by about another 1 % between the 8× grid and the extrapolated limit, so the continuum exits lie slightly above the 8× values.
- **Why it matters:**
  - "Inside until g_s ≈ 0.71" is the statement used to place the benchmark g_s = 0.4711 safely inside the island.
  - Measured against the island rather than its projections, the benchmark is outside. Its point on the module2b trajectory is exactly certified infeasible in both corners (P2S-C1).
  - On the 8× grid the 2D exits are 0.24–0.33 times the quoted 0.7134, and the margin at the benchmark is negative.
- **Remediation:** define exits against the 2D (or 3D, with a₃) island, using the pinned-point feasibility problem, on a converged grid.

### P2S-m1 (MINOR): row-count comment

[module2d…py:613](../wave12_pillar2_loop_positivity_and_modular_gravity/module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py#L613) says `svd_tol=3e-5 (42/46 rows)`, but every run keeps 39/46 rows. The report quotes 39/46 correctly.

### P2S-V1 (VERIFIED_PASS): the module2c negative controls and the nesting identity hold

- The `−v_pole` (Im M < 0) and overshoot (`v_pole + 60 V_IR` at λ = 0.25) controls are infeasible in exact arithmetic on the raw system (see G0-V3).
- The R = 8 constraint rows lie in the R = 10 row space to 1.24e-15. The R-truncation therefore has the nested structure it should; module2d's truncated solves are what break it.

---

## Gate 0 Lean 4 Farkas verifier (lead)

### G0-M1 (MAJOR): the certificate file is not linked to the soundness theorems, and its robustness radius is an unchecked literal

- **Claims:**
  - [Gate 0 report:63](../wave13_gate0_farkas_and_datasets/report.md#L63): "it formally links the integer cone pairing soundness theorems in `wave13_farkas_soundness.lean`".
  - [Gate 0 report:13](../wave13_gate0_farkas_and_datasets/report.md#L13): a "Machine-Checked … Ball-Robust Conic Farkas Dual Verifier … certifying … `PrimalInfeasible` negative controls".
- **Code:**
  - [certificates.lean:1-8](../wave13_gate0_farkas_and_datasets/wave13_farkas_4d_graviton_certificates.lean#L1) has no `import`, no `open` and no reference to `Wave13Farkas`.
  - [certificates.lean:55-58](../wave13_gate0_farkas_and_datasets/wave13_farkas_4d_graviton_certificates.lean#L55): `scalarBallOk` checks `delta < zlo` and `2 * yL1 ≤ delta`, where `yL1` is passed in as a literal.
  - [certificates.lean:2270](../wave13_gate0_farkas_and_datasets/wave13_farkas_4d_graviton_certificates.lean#L2270): the theorem is a conjunction of `List.all … = true` facts that use the literal `17295032803`.
  - [soundness.lean:211-218](../wave13_gate0_farkas_and_datasets/wave13_farkas_soundness.lean#L211): `conic_farkas_infeasibility_sound` takes the pairing identity `hcons` as a hypothesis and concludes `False`. No matrix and no right-hand side appear in it. The ball lemmas (`:127`, `:134`) are never applied to the certificate data.
- **Reproduction:**
  - `audit_probes.py` sections `g0_lean_linkage` and `g0_lean_mutations`. The mutations run on a reduced, `neg_im_m`-only copy compiled in a temporary directory.
  - Tests `test_finding_certificate_file_is_not_linked_to_soundness_theorems`, plus `test_finding_lean_accepts_zero_robustness_radius_but_rejects_plus_v_pole` with `W13_AUDIT_LEAN=1`.
- **Observed:**

  | Mutation of the reduced certificate | Lean 4.36.0 result |
  | :--- | :--- |
  | none (baseline) | accepted; "does not depend on any axioms" |
  | right-hand side b → −b (the +v_pole control) with the same y | rejected: `decide` proves the proposition false (line 2269) |
  | `yL1`, every `delta`, `du`, `dv`, `dw` and the b margin set to 0 | accepted; "does not depend on any axioms" |
  | `yL1` understated 1000× (deltas recomputed from it) | accepted; "does not depend on any axioms" |

- **Why it matters:**
  - The kernel checks integer arithmetic on literals. Everything that turns those facts into "the Pillar 2 SDP is infeasible" lives in Python comments: the pairing identity, the cone-membership translation, the ball argument and the radius ≥ Σ|y|.
  - A certificate with a wrong radius would also count as "machine-checked". The shipped literals are correct (G0-V2), but Lean is not what establishes that.
- **Remediation:**
  - Import `Wave13Farkas` and compute `yL1 := Σ |y_i|` inside Lean instead of passing a literal.
  - State a theorem whose conclusion is infeasibility of the integer system, for example `¬ ∃ x ∈ K, A_Z x = b_Z` or its ball-robust form, and derive it from the pairing lemmas.
  - Both radius mutations above should then fail.

### G0-M2 (MAJOR): the rounding ball does not cover the actual quantization error; the certificates hold only on slack

- **Claims:**
  - [Gate 0 report:21](../wave13_gate0_farkas_and_datasets/report.md#L21): "Quantizes … `A_pre` at `S_A = 10^16` and dual vector at `S_y = 10^14` (`<= 1` float64 ULP perturbation)".
  - [Gate 0 report:63](../wave13_gate0_farkas_and_datasets/report.md#L63): "uniform `L1` rounding-ball margins (`<= 1` float64 ULP around Clarabel's SVD `A_pre` / `b_pre`)".
  - [export_farkas_certificates.py:221](../wave13_gate0_farkas_and_datasets/export_farkas_certificates.py#L221) and [:314](../wave13_gate0_farkas_and_datasets/export_farkas_certificates.py#L314) allocate at most one integer unit per literal entry.
- **Code:**
  - [export…py:211-212](../wave13_gate0_farkas_and_datasets/export_farkas_certificates.py#L211) computes `b_Z = round(b_pre[r] * S_A)`.
  - `b_pre = U^T v / s` is whitened by the smallest singular value, s_min = 7.74 × 10⁻⁶.
  - A float64 product above 2⁵³ ≈ 9 × 10¹⁵ is not integer-exact.
- **Reproduction:** `audit_probes.py` section `g0_rounding_gaps`; test `test_finding_ball_radius_undercovers_b_pre_rounding_but_slack_absorbs_it`.
- **Observed:** exact (rational) rounding errors, in integer units of 1/S_A:

  | Literal family | max abs value | max rounding error | allocated |
  | :--- | ---: | ---: | ---: |
  | `A_pre` | 0.595 | 0.740 | 1 |
  | `col_sc` | 5.82 | 3.99 | 1 |
  | `a_s` | 5.20 | 2.27 | 1 |
  | `b_s` | 0.0755 | 0.039 | 1 |
  | `b_pre` (`neg_im_m`) | 9.08 × 10⁴ | 5.17 × 10⁴ | 1 |
  | `b_pre` (`neg_overshoot`) | 1.10 × 10⁶ | 5.48 × 10⁵ | 1 |

  - The worst-case perturbation of the b-pairing is 3248× (`neg_im_m`) and 147× (`neg_overshoot`) the allocated b margin. The overshoot margin also allocates one unit per cap term.
  - The actual slack still dwarfs it. The `bTotal` check exceeds the actual b gap by 1.8 × 10¹⁶ and 3.6 × 10⁹; the capped scalar checks by ≥ 2.3 × 10¹⁰; the EFT `ze2` checks by ≥ 6.5 × 10¹¹.
  - Both certificates are therefore valid, and G0-V3 confirms this independently.
  - "≤ 1 ULP" is wrong in both directions. A 0.5 × 10⁻¹⁶ absolute rounding is many ULPs for small entries. Large `b_pre` entries are within about 1 relative ULP but up to 5.5 × 10⁵ integer units off.
- **Why it matters:** the verifier's correctness argument, not just its wording, is wrong. A future certificate with thinner margins could pass Lean and the exporter's assertions while being invalid for the float64 system it claims to certify.
- **Remediation:** use one of the following.
  - Allocate each literal's exact rounding error, computed with rationals.
  - Quantize `b_pre` on its own scale, keeping |b_pre| · S_b < 2⁵³.
  - Certify the unwhitened raw system directly, with z_raw = U S⁻¹ y, as this audit does.

### G0-m1 (MINOR): positivity of `bs_Z` is trusted

- Lean multiplies the EFT rows through by `754951104400042` ([certificates.lean:2264](../wave13_gate0_farkas_and_datasets/wave13_farkas_4d_graviton_certificates.lean#L2264)) but never asserts `0 < bs`.
- It is positive. Lean `Int` is unbounded, so overflow is impossible. The rounding of `b_s` is 0.039 units against EFT second-order-cone relative margins of 0.059 and 0.197.
- So there is no sign, overflow or zero degeneracy today, but a nonpositive literal would silently void the EFT check. Add `decide (0 < 754951104400042)` to the conjunction.

### G0-V1 (VERIFIED_PASS): clean offline compile

`ELAN_OFFLINE=1 lean` (4.36.0):

- **Soundness file:** 2.2 s, 0 warnings, 0 errors. Axioms are within {`propext`, `Classical.choice`, `Quot.sound`}.
- **Certificate file:** 46.3 s, 0 warnings, 0 errors. Both `*_full_certificate_verified` theorems "do not depend on any axioms".
- No `sorry`, no `native_decide`, no `ofReduceBool`.

### G0-V2 (VERIFIED_PASS): bit-exact regeneration of every literal

An independent regeneration on this machine reproduces all of the following:

- the 80,256 `A_Z` entries;
- both y vectors and both b vectors;
- the 812 scalar and 432 PSD tuples per case;
- `yL1` (= Σ|y|);
- the cap constant `7989464921786784667234677036160996` and both b margins;
- `as_Z`, `bs_Z` and the `wRob` offsets.

The EFT second-order-cone relative margins are 0.059 and 0.197.

### G0-V3 (VERIFIED_PASS): exact end-to-end validity on the raw float64 system

The Lean y literal is mapped back through z_raw = U S⁻¹ y. It is then checked in exact rationals against the unscaled module2c matrices: 812 scalar columns with caps, 432 PSD blocks (bounded by the infimum of the caps' eigenvalues) and the EFT parabola.

- `neg_im_m`: zᵀb = −1.0000027 and inf ≥ −1.3 × 10⁻²⁶, relative margin 1.0.
- `neg_overshoot`: zᵀb = −3996.22 and inf ≥ −3824.65, margin 171.57 (4.29 %).
- No cone condition fails.

The negative controls are therefore genuinely infeasible for the float64 system, independently of the quantization argument.

### G0-V4 (VERIFIED_PASS): the +v_pole control cannot have a certificate, because it is feasible

- Clarabel returns `AlmostSolved` (max g0) and `Solved` (feasibility), and the exporter's assertion fails with "Expected PrimalInfeasible for pos, got AlmostSolved".
- This audit builds an exact-rational feasible point. A structural fact makes this possible: the PSD off-diagonal and a3 columns touch only the M04 rows, where v_pole vanishes.
  - The exact residual is 0 on all 38 rows.
  - The minimum scalar is 1.6 × 10⁻⁹ > 0 and the minimum PSD determinant is 1.7 × 10⁻¹⁷ > 0.
  - (g0, g2, a3sq, a3) = (6.858, 2.222, 0.445, 0).
- No Farkas certificate can exist. In Lean, flipping b → −b with the same y is rejected.

---

## Gate 0 dataset hub and repository hygiene (lead)

### D-V1 (VERIFIED_PASS): integrity checks work

- All 27 files match the manifest SHA-256 and byte size (`QG_DATA_CACHE` as in the brief).
- A one-bit flip in the DESI DR2 mean is detected ("SHA-256 mismatch for desi_dr2_mean"), and a missing file raises `FileNotFoundError`.
- Minimum eigenvalues: DESI DR2 5.79 × 10⁻³ (equal to the manifest), DESI DR1 2.24 × 10⁻², SDSS DR12 fσ8 4.08 × 10⁻⁴, Pantheon+ STAT+SYS 8.03 × 10⁻⁴. All are positive definite.

### D-m1 (MINOR): DES-SN5YR `cov_sys` is indefinite, and SN covariances are never checked for positive-definiteness

- [dataset_loaders.py:110-122](../wave13_gate0_farkas_and_datasets/dataset_loaders.py#L110) returns `cov_sys`, the systematics-only matrix. It has 832 negative eigenvalues out of 1829, with minimum −6.51 × 10⁻⁴ (−1.3 × 10⁻⁴ relative).
- Only `cov_sys + diag(MUERR_FINAL²)` is positive definite (minimum 2.23 × 10⁻³).
- [Gate 0 report:35](../wave13_gate0_farkas_and_datasets/report.md#L35) says the fetch script "validates schemas/SPD covariances". But [fetch_and_verify_datasets.py:141-150](../wave13_gate0_farkas_and_datasets/fetch_and_verify_datasets.py#L141) and [test_wave13_gate0.py:111-115](../wave13_gate0_farkas_and_datasets/test_wave13_gate0.py#L111) check positive-definiteness only for the BAO/RSD matrices; the SN matrices are checked for finiteness only.
- A χ² that uses `cov_sys` alone fails Cholesky or is not a valid χ².
- Remediation: return the full covariance (or document the composition), and assert positive-definiteness in the tests.

### D-m2 (MINOR): loader coverage

- DESI DR1 files are cached and hashed, but no loader exists.
- The Pantheon+ covariance is asymmetric at 3.0 × 10⁻⁸; symmetrize it before Cholesky.

### H-m1 (MINOR): the Wave 12 hygiene script is not descendant-safe

- [verify_wave12_hygiene.py](../wave12_synthesis/verify_wave12_hygiene.py) diffs `origin/main..HEAD` and requires every path to lie under `exploratory/wave12_*`.
- On the Gate 0 commit, and so on this audit branch, it exits 1 with "Path isolation violated" (22 paths).
- Gate 0's own test diffs against a pinned `SYNC_COMMIT`, which is the reusable pattern.

---

## Delegated pillar audits

Each sub-auditor worked cold from a standalone brief, ran its own probes, and wrote a findings file with exact file:line, a reproduction command and observed output. It also wrote a strict-JSON results file, a pytest file and a decisions log. The lead auditor confirmed the code location of every CRITICAL finding against the audited source:

- **P1-C1:** `module1c_bounce_page_remnant_audit.py:82-83` returns `0.0` before reading the state, and `:213` is `1 − s_bek/s_bh0`.
- **P2A-C1:** `module2d…py:116-117` shifts g0 by its floor.
- **P2A-C2:** `module2a…py:120`, `:225` and `:233-235`.
- **P4-C1:** `module4a…py:58-65` applies an explicit Löwdin polar step after `G_q^{1/2}`, and `common_pillar4_qec.py:499-510` pads the Petz Kraus set with `Π_ker`.
- **P4-C2:** `module4c…py:144-151`.

### Pillar 1: BH interior, Kerr echoes, Page remnant ([findings](pillar1/findings_pillar1.md))

The Kerr numerics are sound. Leaver QNMs, Sasaki–Nakamura convergence, the +55.52 % superradiant gain, |R_B| and the χ = 0.99 cavity sensitivities all reproduce exactly and are converged. The headline evidence is weaker than claimed:

- **P1-C1:** the "purification at n_core = 0" is the identity S = 0 for a pure state, and `f_rel_min` and `1 − 1.42e-79` are definitions.
- **P1-M1:** `max |R_BH R_B| ≤ 0.9998` is a coarse-grid artifact. The dense supremum is 1 − O(10⁻⁷) at ω = mΩ_H for every spin: stability is marginal, not strict.
- **P1-M2:** the critical spins are fragile. O5 never reaches SNR 8, ET χ_c moves 0.161 → 0.198 on a dense grid, and SNR normalization choices move the O5 χ_c across 0.52–0.86.
- **P1-M3:** the LISA SNR applies the sky average twice (low by √5); correcting it strengthens the claim.
- **P1-M4:** the Kerr left-reflection phase is borrowed from the real-potential case. Rotating the wall phase moves the χ = 0.99 echo energy over 0.030–0.603 (×20).
- **P1-M5:** "PDE verifies echoes 1–3" holds for total energy only. Echo 2 is off by up to 13.8×.
- **P1-M6, P1-M7:** the Lean premises assume the results, and the tests re-read stored flags.

### Pillar 2, analytic and string-amplitude parts ([findings](pillar2_analytic/findings_pillar2_analytic.md))

The VS partial waves (exact rationals), the genus-1 integrals (independent quadrature to ≤ 2.2 × 10⁻¹¹), a known D = 8 closed form, the benchmark couplings and N_eff all reproduce. The issues are:

- **P2A-C1:** the g0 floors are inputs, and the SDP right-hand side is identical across Pure GR, SM and MSSM to 3.6 × 10⁻¹⁵.
- **P2A-C2:** the widths-versus-floor comparison is circular.
- **P2A-M1 to P2A-M5:**
  - The wrong-sign winding control works only at the tuned γ.
  - "Decompactification → 4.4e-4" is an L = 4 artifact, and I_E2 actually grows with volume.
  - The `dg0` formula and `c_gr_lowj = (261/30)/120` have no traceable source. They only shift the window (width changes ≤ 10⁻⁴ under ×0.5 and ×2).
  - The 12.15× MSSM suppression is a ratio of logarithms.

### Pillar 3: matrix chaos, scars, KMS ([findings](pillar3/findings_pillar3.md))

The classical numerics hold. Energy and Gauss drift reproduce exactly, λ_max is stable in dt and QR cadence (≤ 0.9 %), the Myers-cliff x_c = 2.59–2.89 and β_ε = 0.251 ± 0.007 survive 3 seeds × 2 integration times, and the scar ED and the parity-mixing control reproduce. The issues are:

- **P3-C1:** the OTOC bound is fit-grid dependent (0.90 → 1.39 × 2πT; window choice 1.87–5.95), and the null control is misreported. Confirmed: the committed `module3a_results.json` stores λ_L = 0.7186 (T = 1) and 0.4547 (T = 4) for the g = 0 control.
- **P3-C2:** the KMS bands are uninformative. The M₃ upper edge is imposed by hand, the μ = 4.5 lower edge is the zero-point energy, and the ED Gibbs states break the SDP's own virial equality by up to 2.62.
- **P3-C3:** ν = 1/4 follows from homogeneity of the quartic potential.
- **P3-M1:** the N = 4 "full exact" h_KS has 45 positive exponents against a physical count of 27 (top-32 overstates top-27 by 6.5 %). At N = 6 / 8 / 12 the K_tan = 32 / 10 / 6 partial sums capture 64 % / 14 % / ~4 %. x_c is unaffected.
- **P3-M2:** level statistics use Fock levels that are not converged in the bulk window, and the SE is 2.5× too small.
- **P3-M5:** the "certified" ⟨H⟩_max at μ = 1, α = 2, T = 1 moves 105.57 → 261.44 at tolerance 10⁻¹⁰.
- **P3-M8:** the scar count is 3–8 depending on analysis choices.

### Pillar 4: U_q QEC, MMI/RT, Type II₁ clock ([findings](pillar4/findings_pillar4.md))

The Petz fidelities (an independent explicit Petz map, to ≤ 6.7 × 10⁻¹⁶), the fusion rules, the k = ∞ erasure recovery, the η quadrature and the 5-valent optimiser all reproduce. The issues are:

- **P4-C1:** isometry and CPTP hold for random tensors run through the same pipeline (isometry 2.95 × 10⁻¹⁵, CPTP 2.74 × 10⁻¹⁵).
- **P4-C2:** at k = ∞, F_Petz = (1 + η²)/2 and D_A = D_clock to 10⁻¹⁵, so the window is just η ≥ 0.98995.
- **P4-M1:** other valid inner-product conventions change ε_KL 8.4× at k = 4 and turn the (k+2)^−3.28 scaling into about (k+2)^−1.
- **P4-M2:** the analysed codes are not U_q-invariant (0.68 at k = 4).
- **P4-M3:** curvature is confounded with legs per vertex (correlation −0.94).
- **P4-M4:** the "35-point" fit uses 19 points.
- **P4-M5:** the "40 %" RT reduction spans 12–95 % across seeds.
- **P4-M6:** the spin-1 crossover is at k = 7.

---

## Answers to the brief's specific questions

| Brief item | Answer | Evidence |
| :--- | :--- | :--- |
| Echo wall position r_wall, χ → 0.99, SNR threshold | The χ = 0.99 cavity numbers reproduce and are grid-converged. Moving the wall 35 M → 360 M raises the χ = 0.99 SNR (O5 5.97 → 10.15, ET 34.8 → 59.0). The unverified Kerr wall phase moves the χ = 0.99 echo energy ×20. Threshold 8 vs 5 and SNR normalization move χ_c by up to 0.3, and O5 never reaches SNR 8. | P1-V3, P1-M4, P1-M2 |
| Does `svd_tol = 3e-5` drop constraining UV rows or hide ill-conditioning? | Both. It drops 7 of 46 R = 10 rows, which turns R = 10 into a relaxation that violates R = 8 nesting in 10 of 44 bounds. At full rank the problem is ill-conditioned: 8.1 % formulation spread, and the Wave 10 `no_j0` problem fails. | P2S-M1 |
| K_tan partial sums (32, 10, 6) and finite-N OTOC plateaus | The partial sums bias h_KS/N² low: they capture 64 % / 14 % / ~4 % of the physical positive spectrum at N = 6 / 8 / 12, and N = 4 is not "full exact" (top-32 overstates top-27 by 6.5 %). The cliff location x_c is unaffected (2.59–2.89 across seeds and times). The quantum OTOC exponent depends on the fit grid and window (0.90 → 1.39 × 2πT), and the harmonic null is 0.72, not 0. | P3-M1, P3-V4, P3-C1 |
| Finite k = 4 vs k ≥ 8 | The spin-1 crossover with spin-1/2 is at k = 7, and the k = 5, 6 slack contradicts the "2 j_max = k" story. Finite-k ε_KL and its exponent depend on an unforced inner-product convention (8.4× at k = 4). The whitened codes are not U_q-invariant at k = 4. | P4-M6, P4-M1, P4-M2 |
| I_3 tails | With tolerance 10⁻¹², I_3 values up to +0.0047 count as MMI violations. At tolerance 5 × 10⁻³ every tree reaches 100 %. The 10-leg MMI is sampled, and MMI does not separate the curvature classes. | P4-m4, P4-M3 |
| Do `S_A = 10^16`, `S_y = 10^14` close every rounding gap? | Not by the stated argument: `b_pre` is off by up to 5.5 × 10⁵ units against 1 allocated, and `col_sc` and `a_s` by up to 4 and 2.3. In effect yes: the slack exceeds the actual errors by a factor of at least 3.5 × 10⁹, and the exact raw-system check confirms both certificates. | G0-M2, G0-V3 |
| Does multiplying by `bs_Z` cause sign, overflow or zero degeneracy? | No. `bs_Z = 754951104400042 > 0`, Lean `Int` is unbounded, and the EFT margins (0.059, 0.197) dwarf the 0.039-unit rounding. Positivity is not asserted in Lean. | G0-V2, G0-m1 |
| Does Lean pass with zero warnings and axioms? | Yes: 0 warnings, and the certificate theorems depend on no axioms. But they are statements about literals that are not linked to the soundness theorems. | G0-V1, G0-M1 |
| Does +v_pole fail to produce a dual certificate? | Yes, and rigorously: the problem is exactly feasible, with an exact-rational witness and zero residual. | G0-V4 |
| Dataset SHA-256 and SPD checks | The SHA-256 checks work (27/27, tamper and missing-file detection). SPD is checked only for BAO and RSD, and the DES-SN5YR `cov_sys` is indefinite. | D-V1, D-m1 |

## Limits of this audit

- The P2S-C1 exclusion certificates are exact proofs for the discretised problem Wave 12 solved. For the continuum, the conclusion rests on a geometric-convergence extrapolation, which is numerical evidence and not a proof. The coarse certificates do not transfer to refined grids.
- Wave 12 and this audit share the spectral column functionals: Legendre and Jacobi kernels integrated by Gauss–Legendre quadrature against a Chebyshev functional basis. They were reused, not re-derived. The physical model was taken as given: the IR-subtracted right-hand side, the unitarity caps and the eikonal impact-parameter columns. The audit tests internal consistency and claims, not the model's physical validity.
- The lead auditor confirmed the code location of every delegated CRITICAL finding, but did not independently re-derive the delegated MAJOR and MINOR findings.
- All five auditors are Claude Opus 5.5. The audit is cross-family relative to Wave 12 but not internally diverse.
- No GPU or remote compute was used. Lean ran offline.

## Files

| File | Content |
| :--- | :--- |
| [audit_probes.py](audit_probes.py) | Lead probes: Gate 0 Lean, rounding, exact checks, datasets, Pillar 2 SDP, hygiene |
| [audit_probe_results.json](audit_probe_results.json) | Full-run results (strict JSON) |
| [test_cross_family_audit.py](test_cross_family_audit.py) | Regression tests pinning each lead finding |
| [decisions.tsv](decisions.tsv) | Decision log: lead rows plus every sub-audit row |
| [figures/make_fig_island.py](figures/make_fig_island.py) | Figure 1 script and cached slice data ([fig_island_data.json](figures/fig_island_data.json)) |
| [pillar1/](pillar1/), [pillar2_analytic/](pillar2_analytic/), [pillar3/](pillar3/), [pillar4/](pillar4/) | Sub-audit probes, results, tests, findings and decision logs |
