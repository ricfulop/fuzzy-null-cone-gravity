# Wave 13 cross-family audit of Wave 12 Pillar 4 (U_q QEC, Petz recovery, curvature/MMI, Type II_1 JLMS)

## Executive summary

- **Two headline claims hold by construction.** The isometry bound (`< 1e-13`) and the CPTP bound (`<= 7.93e-15`) are forced by an explicit polar step and the Petz trace identity. Random tensors pushed through the identical pipeline reach `4e-15`. The `G_q` used is the inverse Gram matrix of the code's own fusion-tree basis (P4-C1).
- **The Goldilocks window comes from the clock alone.** At `k = inf`, the window, the `(beta*Delta_E)^2/(k_cl-1)` collapse and the "Fisher 1/8" slope are fixed by the Gamma-clock overlap `eta`. The holographic code drops out: `F_Petz = (1+eta^2)/2` and `D_A = D_clock_marginal` to `1e-15` (P4-C2).
- **The finite-k QEC numbers depend on an arbitrary convention.** The invariant inner product is unique only up to a metric on each multiplicity space. Other equally valid forms change the `k = 4` defect up to 8x and turn the `(k+2)^-3.28` scaling into about `(k+2)^-1` (P4-M1).
- **The analysed codes are not `U_q`-invariant.** Their invariance error is 0.68 at `k = 4`; the reported `< 1e-14` was measured on the raw tensors (P4-M2).
- **"Curvature" is confounded.** The ring controls `C_3`/`C_4`/`C_5` (spherical, flat and hyperbolic faces) give the same RT error, and the hyperbolic `C_5` ring loses rank. MMI does not separate H^2 from S^2, even in Wave 12's own JSON (P4-M3).
- **Several quantitative claims are fragile.** These are the Goldilocks count and fit domain (P4-M4), the "40%" RT reduction (a mean of a heavy-tailed ratio: 12-95% across seeds; P4-M5), and the spin-1 finite-k narrative (P4-M6).
- **The Lean file and pytest suite compile and pass but do not test the prose.** The Lean theorems are mostly integer restatements of their hypotheses (P4-M7). The tests check tautologies (P4-M8).
- **What survives stress.** The Petz-fidelity arithmetic, the truncated fusion rules, exact single-erasure recovery at `k = inf`, the Type II_1 quadrature, optimizer convergence, the HHM cut lemma in Lean, and the read-only Wave 12 tests (P4-V1..V8).

## Reproduction

All commands run from the repository root with `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1 ELAN_OFFLINE=1` prefixed:

```
python3 exploratory/wave13_cross_family_audit/pillar4/probes_pillar4.py            # full, 125 s
python3 exploratory/wave13_cross_family_audit/pillar4/probes_pillar4.py --quick    # 40 s
python3 exploratory/wave13_cross_family_audit/pillar4/probes_pillar4.py --only <probe_name>
python3 -m pytest -q -p no:cacheprovider exploratory/wave13_cross_family_audit/pillar4/test_pillar4_probes.py   # 18 passed, 1.7 s
```

All numbers below are from `probe_results_pillar4.json` (full mode). The probes import the Wave 12 functions read-only and never call `run_module*`. `git status --porcelain` showed no change outside `exploratory/wave13_cross_family_audit/` after every run.

| ID | Severity | One line |
| :--- | :--- | :--- |
| P4-C1 | CRITICAL | Isometry `< 1e-13` and CPTP `<= 7.93e-15` hold for any input; `G_q` is the inverse Gram of the code's own basis |
| P4-C2 | CRITICAL | Goldilocks window, collapse and 1/8 slope are properties of the Gamma clock; the code drops out at `k = inf` |
| P4-M1 | MAJOR | Finite-k `eps_KL`, `F_Petz` and exponent depend on an unforced inner-product convention; "Wenzl-Kirillov" not derived |
| P4-M2 | MAJOR | Analysed (whitened) codes violate `U_q` singlet invariance by 0.12-0.83; `< 1e-14` was on raw tensors |
| P4-M3 | MAJOR | Curvature attribution confounded by topology and legs per vertex; MMI and rank do not track curvature |
| P4-M4 | MAJOR | "35 points, R^2 = 0.9989" fit used 19 points (x undefined at 5); window count 9-16 under F threshold 0.98-0.995 |
| P4-M5 | MAJOR | "40%" RT reduction is a mean of a heavy-tailed ratio: 12%-95% across seeds; robust median gives 39.6% |
| P4-M6 | MAJOR | Spin-1 "2 j_max = k at k = 4" slack story contradicted at k = 5, 6; crossover is k >= 7, not k >= 8 |
| P4-M7 | MAJOR | Lean KL/JLMS/capacity/spin-1 theorems are integer restatements of hypotheses, not the prose claims |
| P4-M8 | MAJOR | Pytest suite asserts tautologies (isometry, CPTP, literal rank 16, JSON-to-constant counts) and no fair controls |
| P4-m1 | MINOR | "Naive non-G_q" isometry failure is an unnormalised-map strawman; 13x..17x quotes cherry-picked endpoints |
| P4-m2 | MINOR | "O(k^-3.5)" outside-wedge locality is really `(k+2)^-7.95`; eps exponents 3.3-3.6 are pre-asymptotic (local -> 3.0) |
| P4-m3 | MINOR | Spin-1 5-valent 0.8613 vs HaPPY qubit code is not like-for-like; chi = 3 Haar codes reach 0.854 |
| P4-m4 | MINOR | MMI fractions at tol 1e-12 count +0.003 I_3 as violations; 10-leg MMI is sampled; "rank 16" is a literal |
| P4-m5 | MINOR | Wording and consistency (distance-2 phrasing, stale decisions.tsv numbers, "closed S^2" with open legs, "H^2 tree" = path) |
| P4-V1 | VERIFIED_PASS | F_Petz reproduced by an independent explicit Petz map to `<= 6.7e-16` (6 cases, chi = 2 and 3) |
| P4-V2 | VERIFIED_PASS | `G_q` is a genuine `*`-invariant positive form; conjugated generators annihilate the whitened code |
| P4-V3 | VERIFIED_PASS | k-admissible truncated fusion counts match SU(2)_k fusion matrices for k = 3..32, inf |
| P4-V4 | VERIFIED_PASS | k = inf singlet codes recover every single erasure exactly (F = 1) and give F = 0.5 on 2 erasures |
| P4-V5 | VERIFIED_PASS | Type II_1 quadrature eta matches mpmath to 2.8e-14 at all 35 points; exact JLMS at k = inf |
| P4-V6 | VERIFIED_PASS | Spin-1 5-valent subcode optimizer is converged (8 x 800 BFGS reproduce 0.86132) |
| P4-V7 | VERIFIED_PASS | Lean compiles, standard axioms only, no sorry; Theorem 1 correctly formalises the HHM cut lemma |
| P4-V8 | VERIFIED_PASS | Wave 12 pytest 9/9 pass read-only; Wave 12 RT/MMI states reproduced by independent planar constructions |

---

## CRITICAL

### P4-C1 (CRITICAL): isometry and CPTP Petz headline numbers are true by construction

- **Claim.** Synthesis (`exploratory/wave12_synthesis/report.md` line 22): "Wenzl–Kirillov `G_q^{1/2}` whitening restores exact bulk-to-boundary isometry (`< 1e-13`) and polar-SVD CPTP Petz recovery (`<= 7.93e-15`)". The Pillar 4 report (summary item 1, line 7, and Module 4a paragraph, line 16) adds: "every recovery channel verifies CPTP to `<= 7.93e-15`".
- **Code.** `exploratory/wave12_pillar4_qec_holography_and_mmi/common_pillar4_qec.py:347-369` computes `G_q` from the SVD of the fusion-tree basis `B`, with the comment at line 366: `G_q_blk = (B^+)^dag B^+`. `module4a_uq_diamond_qec_petz.py:58-65` then applies `G_q^{1/2}` and a second explicit polar step `V (V^dag V)^{-1/2}`. `common_pillar4_qec.py:499-510` pads the Petz Kraus set with `pi_ker`. By construction this gives `sum R^dag R = U U^dag + (I - U U^dag) = I` for any input.
- **Reproduction.** `probes_pillar4.py --only gq_inverse_gram_circularity,isometry_forced_by_polar_step,petz_cptp_tautology_and_independent_fidelity`.
- **Observed.**
  - `G_q` equals `pinv(B B^dag)` to relative error `<= 2.2e-12` in all 7 cases (n = 4, 6, 8, 10 legs; k = 4, 8, inf). So `G_q^{1/2} B` is the polar factor of `B`: its columns are orthonormal to `1.4e-13`. The same recipe on a random complex `B` of identical shape gives `8.2e-14`.
  - For the glued networks, `G_q^{1/2}` alone leaves `||V^dag V - I||_F` = `1.3333 / 1.4472 / 1.4957 / 1.5000` (2-diamond, k = 4 / 8 / 32 / inf) and `3.8001` (4-diamond 10-leg, k = 4). The explicit polar step then brings it to `1.3e-15` and `4.2e-15`.
  - Replacing every `U_q` vertex by a random `2x2x2x2x2` tensor and running the identical glue + `G_q^{1/2}` + polar pipeline gives isometry error `2.95e-15` and Petz CPTP error `2.74e-15` at k = 4. That passes the report's bars; its 1-edge `min F_Petz` is `0.902`.
  - The Petz routine returns CPTP error `<= 3.0e-15` on garbage inputs: maps scaled by 3.7, rank-deficient maps, and norm-1e-6 maps.
- **Why it matters.** Neither number carries quantum-group content. `G_q` is not independent quantum-group data (it is never compared with quantum dimensions or 6j symbols). The isometry of every multi-diamond code comes from Löwdin orthonormalization. Content lives only in `eps_KL` and `F_Petz`, and those depend on a convention (P4-M1).
- **Remediation.** Drop isometry and CPTP from the headline, or present them as numerical sanity checks. State that `G_q := (B B^dag)^+` on each weight block. Report the random-tensor control next to every `U_q` number.

### P4-C2 (CRITICAL): Goldilocks window, `(beta Delta_E)^2/(k_cl-1)` collapse and the 1/8 "Fisher" slope come from the clock model

- **Claim.** Synthesis line 22: the Type II_1 clock "collapses `1 - eta` and `1 - F_Petz` across `35` `(beta, k_cl)` grid points onto `(beta * Delta_E)^2 / (k_cl - 1)` (`R^2 = 0.9989`, slope `0.1236` matching Fisher `1/8 = 0.125`), picking a `12/35`-point Goldilocks window". The same claim appears in Pillar 4 report summary item 5 (line 11) and line 106.
- **Code.** `module4c_typeII1_clock_jlms_entropy.py:44-53`: the clock amplitude `f^2` is a Gamma(k_cl+1, beta) density. Lines 144-151 build the clock Kraus operators from the 2x2 Gram `[[1, eta], [eta, 1]]`, which is a pure dephasing channel. `module4d_spin1_higher_bond_and_jlms_phase.py:979-986` applies the window test and lines 1025-1062 do the fit.
- **Reproduction.** `probes_pillar4.py --only jlms_goldilocks_by_construction`. The probe reads `module4d_results.json` and evaluates the Gamma overlap independently with mpmath.
- **Observed.**
  - At `k = inf`, over all 35 grid points: `max |F_Petz_dressed - (1+eta^2)/2| = 7.8e-16` and `max |D_A_012 - D_clock_marginal| / D_clock_marginal = 3.6e-15`. So the dressed Petz fidelity is the Petz composition of a dephasing channel with an exactly correctable code, and the boundary relative entropy equals the bulk one. `delta_JLMS_vs_II1` reduces to `(D_II1 - D_clock_marginal) / D_II1`, a two-level-plus-clock quantity with no code in it.
  - At `F >= 0.99`, the counts are identical (12) for `delta_JLMS < 0.5% / 1% / 2%`. The JLMS criterion never binds, and the window is `{eta >= sqrt(0.98) = 0.98995}`. Computing the window from bulk-clock quantities alone gives `12/35`, equal to the reported count.
  - `(1 - eta) / ((beta Delta_E)^2/(k_cl-1))` at `beta Delta_E = 1e-3` is `0.12499999` (k_cl = 4), `0.125000` (16) and `0.125000` (64). The 1/8 is the leading Taylor coefficient of the Bhattacharyya overlap of the chosen Gamma clock. The literature relation is `1 - BC(theta, theta + d) = d^2 I_F / 8 + O(d^3)`, with location Fisher information `beta^2/(alpha - 2)` for shape `alpha = k_cl + 1` (standard information geometry, e.g. Amari & Nagaoka 2000). The reported `0.1236` is the finite-shift average over the selected points.
  - At `k = 4` the code enters only through a `<= 3.7e-3` deviation of `F` from `(1+eta^2)/2`. That trims the count from 12 to 10.
- **Why it matters.** The collapse, the slope and the window are not evidence about holographic QEC or JLMS. They restate the input clock model. The phrase "matching Fisher 1/8" presents an identity as a confirmation.
- **Remediation.** Present `F = (1+eta^2)/2` and `D_A = D_marg` at `k = inf` analytically. Report the window as `eta(beta Delta_E, k_cl) >= 0.98995`. Confine claims about the code to the finite-k deviations (2 of 35 points at k = 4).

## MAJOR

### P4-M1 (MAJOR): finite-k `eps_KL`, `F_Petz` and the `(k+2)^-3.28` scaling depend on an unforced inner-product convention

- **Claim.** Report summary item 2 (line 8): "`F_Petz = 0.999916` at `k = 4` ... scaling as `(k+2)^(-3.28)` in `eps_KL`". The construction is labelled "Wenzl-Kirillov `G_q`" throughout.
- **Code.** `common_pillar4_qec.py:296-344` Euclidean-normalises each new highest-weight vector (line 330), lowers it with `sqrt([j+m][j-m+1])` (lines 335-341) and declares every fusion-path vector orthonormal (lines 347-369). Wenzl's or Kirillov's form is never computed or compared. For the literature definitions see H. Wenzl, J. Amer. Math. Soc. 11 (1998) 261; A. Kirillov Jr., J. Amer. Math. Soc. 9 (1996) 1135.
- **Reproduction.** `probes_pillar4.py --only multiplicity_metric_convention`.
- **Observed.**
  - Invariance only fixes the form up to a positive metric on each multiplicity space. Rescaling whole fusion paths gives other forms; seven choices were tested:
    - unit weights (Wave 12),
    - quantum-dimension path weights `prod sqrt([2j+1]_q/(2j+1))`,
    - second singlet path x2,
    - four random weight sets in `[0.5, 2]`.
  - All seven satisfy `||G Delta(J+) - Delta(J-)^dag G|| / ||G|| <= 2.0e-14` with `min eig(G) >= 0.059`, and all agree at `k = inf` (`eps <= 9.2e-16`).
  - **k = 4, 1-edge `max eps_KL`:** `0.0183` (Wave 12) versus `0.0541`, `0.117` and `0.096-0.155`, an 8.4x range. `min F_Petz` ranges from `0.99399` to `0.999916`.
  - **k = 32:** `5.71e-5` versus `5.0e-4 ... 2.68e-2`, a 469x range.
  - **Fitted exponent:** `3.28` (Wave 12) and `3.13` (q-dim weights) versus `1.03` and `0.91-1.01` for the others.
  - **Why the unit-weight choice converges fastest:** with unit weights, the polar factor of `B(q)` is the unitary nearest to the classical basis. The code projector sits at distance `0.142` from the SU(2) singlet projector at k = 4. The Euclidean-orthonormalised q-singlet subspace sits at `0.798`.
- **Why it matters.** The finite-k numbers and the convergence exponent describe one normalization convention, not `U_q(sl_2)_k`. Convergence `F -> 1` as `k -> inf` is guaranteed by continuity in `q -> 1`.
- **Remediation.** Derive and implement Wenzl's or Kirillov's actual path norms, or state the convention explicitly. Report finite-k results as a band over admissible invariant forms. Remove the "Wenzl-Kirillov" label until the form is derived.

### P4-M2 (MAJOR): the analysed codes are not `U_q`-invariant; the `< 1e-14` invariance was measured on raw tensors

- **Claim.** Module 4a paragraph (line 16): "Multi-diamond gluing contracts adjacent edges ... preserving `singlet_invariance_error < 1e-14`". Module 4b: "`U_q` singlet invariance holds to `<= 3.16e-16`".
- **Code.** `module4a_uq_diamond_qec_petz.py:190-191` computes `uq_err_2d = singlet_invariance_error(t_2d, ...)` on the raw tensor, before `G_q^{1/2}` and the polar step that produce the analysed `V_iso`. Module 4b likewise checks invariance on `psi_*_raw` (lines 274-276 and others).
- **Reproduction.** `probes_pillar4.py --only whitened_code_uq_invariance`.
- **Observed.** The single 4-valent invariance error is `6.8e-16` on the raw tensor and `0.678 / 0.405 / 0.119` on the whitened code (k = 4 / 8 / 32). For the 2-diamond code it is `0.827 / 0.517 / 0.155`. The whitened code is annihilated only by the conjugated generators `G^{1/2} J G^{-1/2}` (`2.7e-15`). Those are non-local: the operator-Schmidt rank of `G_q^{1/2}` across leg 0 | rest is `4` (maximal) at finite k and `1` at k = inf.
- **Why it matters.** The erasure analysis uses the Euclidean qubit factorisation of legs. In that frame the symmetry acts non-locally, so the codes analysed are not `U_q`-singlet codes on independent legs. The report's own phrase "non-factorizing `G_q^{1/2}`" concedes this without quantifying it.
- **Remediation.** Report invariance on the analysed object. State that leg erasure is defined in the whitened Euclidean frame, where the quantum-group action is non-local.

### P4-M3 (MAJOR): the curvature attribution is confounded by topology and boundary-legs-per-vertex

- **Claim.** Report summary item 3 (line 9): "Spatial curvature controls code capacity and Ryu-Takayanagi adherence". Synthesis line 22: "Hyperbolic `H^2` trees retain full rank (`16/16`) with `8.16%..11.00%` RT error and `93.1%..100%` MMI, whereas closed `S^2` loops (`C_4, K_4, Q_3, cap`) collapse rank ... and inflate RT error to `24.38%..29.44%`".
- **Code.** `module4b_curvature_h2_vs_s2_mmi_phase.py:254-381`. The "H^2 3-diamond tree" is a 3-vertex path graph with `int_edges = [(0,1),(1,2)]`. The 4b "capacity" column is the counting boolean `bulk_hilbert_dim <= boundary_intertwiner_dim` (line 424), not a computed rank.
- **Reproduction.** `probes_pillar4.py --only curvature_topology_controls`. The probe builds rings `C_n` exactly as Wave 12 builds `R2_sq2x2` (planar chain closed with `cup . K^{-2}`), plus planar paths and a braided flat 2x3 grid, using the Wave 12 metrics.
- **Observed.**
  - **Mean RT relative error at k = inf, by geometry:**

    | Geometry | Face / graph type | Mean RT error |
    | :--- | :--- | :--- |
    | `C_3` | {3,4} spherical face | 0.1381 |
    | `C_4` (= Wave 12 R^2) | {4,4} flat | 0.1059 |
    | `C_5` | {5,4} hyperbolic face | 0.1035 |
    | `C_6` | hyperbolic | 0.1060 |
    | flat 2x3 grid | flat | 0.1338 |
    | path `P_3` (= Wave 12 "H^2 tree3") | tree | 0.0816 |
    | path `P_4` | tree | 0.0892 |
    | star (Wave 12 tree4) | tree | 0.0894 |
    | Wave 12 cube | "S^2" | 0.2438 |
    | Wave 12 cap | "S^2" | 0.2944 |

    The rings are flat in the face size, and the RT error tracks boundary legs per vertex: correlation `-0.94` across the 11 k = inf geometries.
  - **MMI does not separate the classes.** Wave 12's own JSON at k = inf has the cube at `1.000` MMI versus the "H^2" tree3 at `0.931`. The rings `C_3` and `C_5` are at `1.000`. At tolerance `5e-3`, every tree is at `1.000`: their violations are `max I_3 = +0.0032..+0.0047`.
  - **Rank loss tracks loops, not curvature.** The hyperbolic `C_5` ring encoder has rank `27/32`, although `dim Inv(V^{x10}) = 42 > 32` (k = inf; 27/32 with dim Inv 41 at k = 4). `C_4` has `12/16` with dim Inv 14. The `K_4` rank of 2 is forced by `dim Inv(V^{x4}) = 2`.
  - **At k = 4** the hyperbolic `C_5` has the largest cut-bound violation of all graphs (`min(RT - S) = -0.294` nats).
- **Why it matters.** With 3-8 vertices, "curvature" is a relabelling of trees versus cycle-rich graphs and of legs per vertex. The data do not isolate curvature.
- **Remediation.** Rename the classes (tree / single loop / multi-loop) or add genuine curvature controls: {p,4} patches at fixed legs per vertex and equal cycle count, with larger graphs. Drop MMI from the dichotomy claim. Compute ranks instead of counting booleans.

### P4-M4 (MAJOR): the Goldilocks fit and count are presented beyond their support and are threshold-fragile

- **Claim.** Synthesis line 22: "across `35` `(beta, k_cl)` grid points ... (`R^2 = 0.9989` ...) picking a `12/35`-point Goldilocks window".
- **Code.** `module4d_spin1_higher_bond_and_jlms_phase.py:1026-1053`. Point selection is at line 1029, and the fit uses `log(1/(k_cl+1))` as a free regressor (line 1040).
- **Reproduction.** `probes_pillar4.py --only jlms_goldilocks_by_construction` (fields `collapse_fits` and `threshold_grid_counts`).
- **Observed.**
  - **Fit domain.** The fit uses 19 of 35 points. `x = (beta Delta_E)^2/(k_cl - 1)` is undefined for the 5 points with `k_cl = 1`.
  - **Which fit gives the R^2.** `R^2 = 0.9989` belongs to a free 3-parameter log-log fit whose `1/(k_cl+1)` exponent is `1.157`, not to the stated collapse variable.
  - **All usable points.** Over all 30 points with `k_cl >= 2`, the ratio `(1-eta)/x` is `0.110 +/- 0.025` with minimum `0.022`. The unit-slope collapse `R^2` drops to `0.978` for `1-eta` and `0.959` for `1-F`.
  - **Threshold sensitivity.** The window count at `k = inf` is `9 / 12 / 16` for `F >= 0.995 / 0.99 / 0.98`. At `k = 4` it is `6 / 10 / 15`. The `delta` threshold (0.5-2%) changes nothing at `F >= 0.99`.
  - **Within the 19 points** the prefactor is stable (leave-one-out `0.12357-0.12403`).
- **Why it matters.** "Across 35 points" overstates the domain. The `12/35` count is a property of the chosen `F` threshold on a coarse 5x7 grid.
- **Remediation.** State "19 asymptotic points". Report the unit-slope collapse `R^2` and the full-grid deviations. Give the window as the analytic boundary `eta >= 0.98995` instead of a grid count.

### P4-M5 (MAJOR): the "40% generic-bulk RT reduction" is a single-seed mean of a heavy-tailed ratio

- **Claim.** Synthesis line 22 and report line 11: "cuts generic-bulk RT error by `40%` (`0.2989 -> 0.1803`) and raises generic MMI (`88.5% -> 95.9%`)", from 12 random trials and one seed.
- **Code.** `module4d_spin1_higher_bond_and_jlms_phase.py:516-517` (relative error `|S - mc ln chi| / S`, kept whenever `S > 1e-12`), 563-567 (one seed) and 626-659.
- **Reproduction.** `probes_pillar4.py --only spin1_rt_reduction_seed_robustness` (40 seeds x 12 trials, plus a 300-trial sample, k = inf).
- **Observed.**
  - **Across seeds.** The 12-trial reduction ranges `12.1%-95.1%` (median `51.8%`, p10-p90 `25.2%-77.6%`). The spin-1/2 12-trial mean RT error ranges `0.233-3.448`.
  - **Large sample, mean-based.** The 300-trial reduction is `86.6%`, with spin-1/2 mean `1.50 +/- 0.93` (SEM) — not a usable estimate.
  - **Heavy tail.** The largest single-state spin-1/2 error is `277.6` (27,760%), and `6.3%` of spin-1/2 states exceed 100%, because near-product bulk draws make `S` tiny.
  - **Robust estimators.** The median-based reduction is `39.6%` (medians `0.181` vs `0.300`); removing the top 2% gives `49.8%`.
  - **MMI lift** stays positive in every seed (`+2.4` to `+10.8` pp).
- **Why it matters.** The reported number comes from an estimator with no stable mean. The qualitative direction survives; the stated magnitude is luck of the seed.
- **Remediation.** Report medians or log-errors with bootstrap CIs over many trials, or switch to an absolute error metric.

### P4-M6 (MAJOR): the spin-1 finite-k narrative is contradicted by k = 5, 6 and is a sampling artefact

- **Claim.** Synthesis line 30: "At `k = 4`, spin-1 (`j=1`) sits at `2 j_max = k`, temporarily enlarging RT slack (`-0.0783` nats) before overtaking `j = 1/2` for `k >= 8` (`6.14% -> 4.92%`)". Report line 12 is similar.
- **Code.** `module4d_spin1_higher_bond_and_jlms_phase.py:618-623` (optimal spin-1 vertex `SPIN1_OPT_BULK_VEC`) and 638-647 (matched spin-1/2 highest-symmetry state). The sweep `K_LEVELS = (4, 6, 8, 12, 16, 32, None)` (line 71) skips 5 and 7.
- **Reproduction.** `probes_pillar4.py --only spin1_vs_spinhalf_k_scan`.
- **Observed.**
  - **Spin-1 `min(RT - S)` slack by k:**

    | k | 4 | 5 | 6 | 7 | 8 | 10 | 32 |
    | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
    | slack | -0.0783 | **-0.1644** | **-0.0987** | -0.0388 | -0.0178 | -0.0041 | -2.3e-6 |

    The k = 6 value is already in Wave 12's own `module4d_results.json`. The worst slack is at `k = 5`, not at the "`2 j_max = k`" point k = 4.
  - **Crossover.** The optimal-vertex spin-1 RT error falls below the spin-1/2 highest-symmetry value from **k = 7** onward (`0.0677 < 0.0700`), not from k >= 8. k = 7 was not sampled. At k = 8 the comparison is `0.0614` vs `0.0699`.
- **Why it matters.** The stated mechanism for the k = 4 anomaly is falsified by neighbouring k. The threshold is an artefact of the grid.
- **Remediation.** Scan every integer k. Replace the "`2 j_max = k`" explanation, or test it directly.

### P4-M7 (MAJOR): the Lean theorems do not formalize what the prose says

- **Claim.** Report lines 110-121 list:
  - "exact 2-branch scalar Knill-Laflamme projection recovers arbitrary `2x2` bulk states",
  - "additive clock and UV gap decomposition with monotonic convergence and outside-wedge separation",
  - "`N_b = 4V - 2E_int` forces ... hyperbolic ... versus ... spherical",
  - "induction proof of `2^n < 3^n`, higher-bond RT reduction, and additive Goldilocks ... preservation".

  The synthesis (line 44) says only a scope note was needed.
- **Code.** `wave12_pillar4_qec_holography_theorems.lean:175-196, 211-224, 237-260, 280-301`.
- **Reproduction.** `probes_pillar4.py --only lean_vacuity` compiles a scratch copy of the original and `lean_vacuity_checks_pillar4.lean`.
- **Observed.**
  - Both files compile with exit 0.
  - **Knill-Laflamme theorem.** The statement is `E0 = w0 I, E1 = w1 I, w0^2 + w1^2 = 1 over Int => E0 rho E0 + E1 rho E1 = rho`. It contains no code, no Kraus operators and no Petz map (probe field `kl_theorem_statement_mentions_code_kraus_or_petz = false`); it is the identity channel. The docstring of `concrete_kl_2x2_recovery_witness` describes `K_1 = |0><0| - |1><1|`, which does not appear in the statement.
  - **JLMS theorem.** It assumes DPI through integer gap equations. Its hypothesis `h_d1_nn` is unused, and the source marks this with `have _unused := h_d1_nn`; the vacuity file proves the same statement without it.
  - **Capacity theorem.** It is leg counting: {3,4}, {4,4} and {5,4} rings all satisfy `E = V` and are all labelled "flat single-loop ring". It also calls `2V + 2` "strictly super-linear".
  - **Spin-1 theorem.** Its RT and Goldilocks conjuncts restate the hypotheses. The concrete witnesses `decide` numerals copied from JSON (`10 <= 12 <= 35`, `9 <= 11 <= 15`).
  - No theorem uses real numbers, logarithms or matrices beyond `Mat2 Int`.
- **Why it matters.** Calling these "machine-checked" overstates what is proved. Only Theorem 1 has mathematical content (P4-V7).
- **Remediation.** Rename the theorems to describe what they prove (integer bookkeeping). Mark KL, JLMS and spin-1 as "not formalized". If kept, state the hypotheses as assumptions in the prose.

### P4-M8 (MAJOR): the pytest suite checks tautologies and self-consistency, not the headline claims

- **Claim.** Report line 123: the tests check "live `G_q` ..., live `[[5,1,3]]`, `module4a/4b/4c/4d` JSONs, ... Lean 4 offline compilation".
- **Code.** `test_wave12_pillar4.py`:
  - line 85 asserts `isometry_err < 1e-13`, which is true by construction (P4-C1);
  - line 72 asserts CPTP `< 1e-13`, also by construction;
  - lines 101-104 assert `rank == 16`, where `module4a...py:424` writes the literal `16`;
  - lines 129-132 assert counting booleans;
  - line 286 asserts `goldilocks_count == [10, 12, 12]`, comparing JSON to a constant;
  - lines 87-93 compare against the raw unnormalised "naive" map;
  - the Lean test (lines 293-321) checks only compilation and axiom printing.
- **Reproduction.** `probes_pillar4.py --only wave12_tests_readonly` gives `9 passed in 5.44s`, git unchanged.
- **Observed.** No test compares `U_q` codes with a random-tensor or fair Euclidean control or with an alternative invariant form. None checks invariance of the analysed code or robustness across seeds or thresholds. All 9 pass.
- **Why it matters.** A passing suite does not support the claims it is cited for.
- **Remediation.** Add the controls in `test_pillar4_probes.py`: random-tensor isometry, convention band, whitened invariance, `F = (1+eta^2)/2`, seed spread and ring controls.

## MINOR

### P4-m1 (MINOR): the "naive non-G_q" control is an unnormalised-map strawman, and 13x..17x quotes endpoints

- **Claim.** Synthesis line 22: "non-`G_q` projection fails isometry (`0.2236..1.1325`) and inflates 1-edge defects `13x..17x`".
- **Code.** `module4a...py:343` evaluates the raw map `v4_alg` with no normalisation at all. `module4d...py:601-603` has a fair Euclidean-polar control, but only for spin-1.
- **Reproduction.** `probes_pillar4.py --only euclidean_vs_gq_whitening`.
- **Observed.** The `0.2236` and `1.1325` "failures" are `||T^dag T - I||` of unnormalised vectors; any orthonormalisation removes them (`6.6e-16`). The fair Euclidean-polar control gives these ratios of `eps_KL` (Euclid over `G_q`):

  | k | 4 | 6 | 8 | 12 | 16 | 32 |
  | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
  | spin-1/2 | 15.2x | 38.7x | 72.7x | 153x | 257x | 931x |
  | spin-1 | 1.14x | 1.64x | 2.79x | 4.64x | 6.39x | 13.0x |

  So `G_q` does change the code substantially for spin-1/2, but "13x..17x" mixes a spin-1 k = 32 value with a spin-1/2 k = 4 raw-map value.
- **Remediation.** Use the Euclidean-polar control everywhere and report the full k dependence.

### P4-m2 (MINOR): exponent labels

- **Claim.** Synthesis lines 22 and 30: "`O(k^{-3.5})` outside-wedge cutoff locality"; "`eps_KL ~ (k+2)^{-3.3..-3.6}`".
- **Reproduction.** `probes_pillar4.py --only convergence_exponents`.
- **Observed.**
  - `D_out` (module4c) decays as `(k+2)^-7.95` overall, with pairwise local exponents `-11.9, -9.0, -7.8, -7.2, -6.6`. That is about `eps_KL^2`, as expected for a relative entropy, so the stated locality is conservative.
  - The `eps_KL` local exponents drift to the same asymptote: `4.13 -> 3.01` for 4-valent, `5.90 -> 3.09` for 6-valent and `4.47 -> 3.07` for the 2-diamond `q_0`. The 3.3-3.6 spread is a pre-asymptotic fitting-window effect.
- **Remediation.** Quote local and asymptotic exponents, and correct the `D_out` label.

### P4-m3 (MINOR): spin-1 5-valent 0.8613 versus HaPPY is not like-for-like

- **Claim.** Report Module 4d table: "`0.8613 / 0.7778` ... Below HaPPY `[[5,1,3]]` (`1.0000`) due to `SU(2)` singlet constraint".
- **Reproduction.** `probes_pillar4.py --only spin1_5valent_2edge_optimum`.
- **Observed.** HaPPY is a qubit code (boundary dimension 32); the spin-1 code lives on qutrits (243). Random chi = 3, 2-dimensional codes on 5 legs reach 2-edge `min F = 0.854 +/- 0.007` (24 trials), about the same as the SU(2)-constrained 0.8613. The attribution "due to the SU(2) singlet constraint" is not tested; a qutrit perfect-code control is missing.
- **Remediation.** Add chi = 3 random and qutrit-perfect-tensor baselines.

### P4-m4 (MINOR): MMI tolerance and sampling; literal rank

- **Observed.**
  - `mmi_nonpos_fraction` uses `I_3 <= 1e-12` (`module4b...py:232`), so `+0.0032` counts as a violation. At tolerance `5e-3`, the Wave 12 trees at k = inf go from `93.1% / 97.7%` to `100%`.
  - The 10-leg MMI is a 1500-sample estimate (`module4b...py:202-218`), not exhaustive.
  - `"rank": 16` is a literal (`module4a...py:424`). It is implicitly guaranteed by the rank-deficiency guard at lines 62-63.
- **Remediation.** Report `max I_3` and a tolerance sweep, flag sampled fractions, and compute the rank.

### P4-m5 (MINOR): wording and consistency

- **Distance-2 phrasing.** "Remain distance `d = 2` on 1-edge erasure" (report line 12) and "staying `d = 2` on 4-valent single erasures" (synthesis) read as if single erasures were a limitation. A distance-2 code corrects any single known-location erasure (Grassl, Beth & Pellizzari, PRA 56, 33, 1997). The data show exactly that (P4-V4). The limitation is 2 erasures.
- **Stale decision log.** `decisions.tsv` (module4d row) says "37%", "95.8%" and "`O((k+2)^{-4})`", while the report says 40%, 95.9%, and `1-F` exponent 6.56 / `eps` 3.28.
- **Mislabelled geometries.** The "closed S^2" cube has 8 open boundary legs, and the "H^2 3-diamond tree" is a 3-vertex path.
- **k label.** The synthesis "MMI 88.5% -> 95.9% at k >= 8" is the k = inf value; at k = 8 it is 88.3% -> 97.1%.

## VERIFIED_PASS

### P4-V1 (VERIFIED_PASS): Petz fidelity arithmetic

- **What was tested.** An independently written Petz map `R(X) = sigma^1/2 N^dag(N(sigma)^-1/2 X N(sigma)^-1/2) sigma^1/2`, with `sigma = I/d` and a pseudo-inverse, and its entanglement fidelity. The cases were:
  - 4-valent at k = 4, erasing {0}, {1} and {0,1};
  - 2-diamond `q_0` at k = 4, erasing {3,4,5};
  - HaPPY, erasing {0,1};
  - spin-1 4-valent at k = 4 (chi = 3).
- **Result.** Agreement with Wave 12 `F_Petz` to `<= 6.7e-16`. The chi-formula (`module4d...py:299-366`) agrees with the chi = 2 formula to `< 1e-12` in F and in `eps_KL`.
- **Reproduction.** `--only petz_cptp_tautology_and_independent_fidelity`.

### P4-V2 (VERIFIED_PASS): `G_q` is a legitimate (non-unique) `*`-invariant positive form

- **Result.** For n = 4 at k = 4..32, `||G Delta(J+) - Delta(J-)^dag G|| / ||G|| <= 2.0e-14`, and `G > 0`. The conjugated generators annihilate the whitened code (`<= 7.6e-15`). So the construction is internally consistent; the issues are uniqueness (P4-M1) and locality (P4-M2).
- **Reproduction.** `--only multiplicity_metric_convention,whitened_code_uq_invariance`.

### P4-V3 (VERIFIED_PASS): truncated fusion rules and q-integers

- **Result.** `dim Inv` from the code matches `(N_j^n)_00`, built from SU(2)_k fusion with `j1 + j2 + j3 <= k`, for `V_1^{x4}`, `V_1^{x6}` and `V_{1/2}^{x6}` at k = 3, 4, 5, 6, 7, 8, 10, 12, 16, 32, inf, with zero mismatches. For `V_1^{x6}` the values are `11` (k = 4), `14` (k = 5) and `15` (k >= 6). `[n]_q = sin(n pi/(k+2))/sin(pi/(k+2))` is correct for `q = exp(i pi/(k+2))`.
- **Reproduction.** `--only spin1_vs_spinhalf_k_scan`.

### P4-V4 (VERIFIED_PASS): k = inf single-erasure recovery is exact

- **Result.** The 4-valent singlet code gives 1-edge `F = 1.000000` (`eps <= 3e-16`) and 2-edge `F = 0.5000`. The 6-valent 5-dimensional code also gives 1-edge `F = 1`. HaPPY gives exactly 1 on 1- and 2-edge erasures. This is the expected behaviour of distance-2 SU(2) singlet codes, whose single-site marginals are `I/2`. Note for the lead auditor: the brief's premise that a d = 2 code "cannot correct an arbitrary single erasure" does not hold for erasures (known location).
- **Reproduction.** `--only kinf_singlet_code_distance`.

### P4-V5 (VERIFIED_PASS): Type II_1 quadrature and exact JLMS at k = inf

- **Result.** The quadrature `eta` matches an mpmath evaluation of `e^{-a/2}/Gamma(k+1) * integral of (x(x+a))^{k/2} e^{-x}` to `2.8e-14` at all 35 `(beta, k_cl)` points. `D_A = D_clock_marginal` to `3.6e-15` at k = inf, consistent with exact recoverability. These quantities are correct; P4-C2 concerns their interpretation.
- **Reproduction.** `--only jlms_goldilocks_by_construction`.

### P4-V6 (VERIFIED_PASS): spin-1 5-valent subcode optimizer convergence

- **Result.** The Wave 12 setting (4 starts, maxiter 140) gives `0.8613073`. 8 starts x 800 iterations reach the same loss `0.692115` and `min F = 0.8613187`.
- **Reproduction.** `--only spin1_5valent_2edge_optimum`.

### P4-V7 (VERIFIED_PASS): Lean compilation, axioms and Theorem 1

- **Result.** Exit 0 with no warnings and no `sorryAx`. The axioms are `propext`, `Classical.choice` and `Quot.sound` only.
- **Theorem 1.** `rt_cut_submodularity_implies_mmi_nonpos` correctly formalises the Hayden-Headrick-Maloney edgewise re-gluing inequality for weighted graphs (Hayden, Headrick & Maloney, PRD 87, 046003, 2013). It applies to min-cut entropies, not to the computed states, which have 8-29% RT error and positive-`I_3` tails.
- **Reproduction.** `--only lean_vacuity`.

### P4-V8 (VERIFIED_PASS): Wave 12 tests, reproducibility, and controls that reproduce Wave 12 numbers

- **Tests.** `test_wave12_pillar4.py` gives `9 passed`, and `git status` is unchanged.
- **Independent planar constructions** reproduce Wave 12 states exactly:
  - path `P_3` equals "H2_tree3" (RT `0.0816` at k = inf, `0.0912` at k = 4, slack `-0.0453`);
  - ring `C_4` equals "R2_sq2x2" (`0.1059` / `0.1115`, slack `-0.1501`).
- **Robust directions.** The spin-1 MMI lift is positive in all 40 seeds. The 300-trial sample gives `95.7%` vs `88.7%`.
- **Reproduction.** `--only wave12_tests_readonly,curvature_topology_controls,spin1_rt_reduction_seed_robustness`.

## Probe runtimes (full mode, 2 BLAS threads)

| Probe | Time (s) |
| :--- | :--- |
| gq_inverse_gram_circularity | 6.1 |
| isometry_forced_by_polar_step | 14.1 |
| petz_cptp_tautology_and_independent_fidelity | 0.1 |
| euclidean_vs_gq_whitening | 12.1 |
| multiplicity_metric_convention | 0.2 |
| whitened_code_uq_invariance | 0.4 |
| kinf_singlet_code_distance | 0.0 |
| spin1_5valent_2edge_optimum | 23.8 |
| spin1_vs_spinhalf_k_scan | 8.5 |
| spin1_rt_reduction_seed_robustness | 17.2 |
| curvature_topology_controls | 30.5 |
| jlms_goldilocks_by_construction | 1.4 |
| convergence_exponents | 0.0 |
| lean_vacuity | 2.3 |
| wave12_tests_readonly | 7.2 |
| **Total** | **124.6** |

Quick mode takes 38 s. `test_pillar4_probes.py` runs 18 tests in 1.7 s.
