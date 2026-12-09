# W47-XEIKONAL: cross-family audit of W46-EIKONAL-BRIDGE

**Frozen verdict: `AMENDED`** (rule 2: at least one amend trigger fired and no refute trigger fired).

- **Audited lane:** `exploratory/wave46_eikonal_transplanckian_horizon_bridge/`. Its Task-0 freeze is `6994be7c`, its final commit `f84ba1e7`, and it was merged into main at `56500fcf`.
- **Committed W46 verdict:** `EIKONAL_UNITARY_BRIDGE_VERIFIED` / `SM48_ACV_EIKONAL_UNITARY_CAUSAL_EXTERIOR_AND_PRINCIPAL3D_BRIDGE_COMPATIBLE`.
- **Audit branch:** `research/wave47-audit-x-eikonal-horizon-bridge-2026-12-08`, created from `56500fcf`.
- **Task-0 freeze:** `c3ed0380` holds `design_gate.json`, `verdict.py` and `tests/test_gate.py`. They were committed before any replay or probe and have not changed since.
- **Compute:** local single-threaded CPU only, with no remote or GPU compute.
- **Independence:** no audit script imports from the W46 lane. W46 code runs only through the child harness `w46_child_replay.py`, launched as a separate `python -I -B` process.

**File:line conventions.** References are to commit `f84ba1e7`:

| Short name | File |
|---|---|
| `e1` | `e1_acv_eikonal_resummation.py` |
| `e2` | `e2_tidal_horizon_crossover.py` |
| `e3` | `e3_principal3d_horizon_bridge.py` |
| `reproduce` | W46 `reproduce.py` |
| `report` | W46 `report.md` |

## Bottom line

The W46 numbers are faithful. The custody chain is intact and the faithful replay passes 34 of 34 tests and 20 of 20 Lean mutations. An independent rebuild reproduces every E1, E2 and E3 flag. On every point checked, the unitarity and causality outcome flags survive:

- the W46 grids;
- a dense grid of 3,388 points;
- the repaired W45 model, with the five fermion corrections of the predecessor audit.

Re-run on these inputs, W46's frozen reducer returns the committed pair every time. So no refute trigger fires.

The claims are broader than the evidence, and six amend triggers fire:

1. **The bridge depends on the ceiling (Probe 3).** The predecessor audit tightened the SM48 species ceiling to λ = 0.01943 M_P (4.73e16 GeV, with α_max = 100.5).
   - At that ceiling, no W45 ladder area reaches A_min = 836,340.
   - W46's subdominance check is then true only because it runs over an empty set.
   - W46's own reducer returns `REFUTED`, because α_cg = 0.830 at A = 2^24.
2. **Splice discontinuities (Probe 2).** The eikonal phase jumps at every α = 1 and α = 25 splice point.
   - Re δ falls by up to 0.161 as √s crosses the splice upward. That is a time advance concentrated at the splice.
   - W46's same-mode finite difference never tests it.
3. **Inherited defects (Probe 1).** W46 consumes all five W45 definitions that the predecessor audit found defective.
4. **Hard-coded flags.** Eight flags that the W46 reducer consumes are set by literals or by algebraic identities.
5. **Report numbers.** Two printed numbers disagree with the committed results.
6. **Counting rounding.** The PRINCIPAL3D counting check exceeds the frozen 1e-12 tolerance (2.09e-12), solely because of the 12-digit rounding of the W45 rows.

![Frozen-gate triggers](figures/fig5_trigger_board.png)

## Verdict and trigger table

| Trigger | Fired | Evidence (W46 file:line at f84ba1e7) |
|---|---|---|
| R.custody_breach | no | C1–C7 all pass: frozen bytes, ancestry, freeze tree, lane and mirror unchanged from final to main, parity, quarantine, pinned W45 inputs |
| R.replay_breach | no | faithful clone at `f84ba1e7`: `reproduce.py --check` exits 0; pytest 34 passed, 0 failed, 0 skipped; Lean 38 theorems compile clean and 20/20 mutations are rejected |
| R.frozen_verdict_flip | no | the W46 reducer gives the committed pair under F1, F2 and F3 |
| A.inherited_w45_defects | **yes** | prefactors `e1:303-306`, off-diagonal sign `e1:309`, kernels `e1:82-85`, off-diagonal entries `e1:435,481,515,562`, float64 kernel `e1:197,289,418` |
| A.regime_boundary_discontinuity | **yes** | 110 of 110 splice pairs jump and every pair has a Re δ drop; mode switch `e1:402-410`; same-mode difference `e1:852-854`, `e1:937-940` |
| A.evaluator_dense_artifact | no | 0 one-sided and 0 confirmed violations on 3,388 points; the evaluators agree to 4.0e-9 relative |
| A.ceiling_horizon_conditional_bridge | **yes** | under F4 the W46 reducer gives `REFUTED`; the subdominance set is empty (`e3:182-187`); species test `e3:230-233` |
| A.hardcoded_or_tautological_certification | **yes** | H1–H9 below; 8 reducer-consumed flags |
| A.accuracy_claim_overstated | no | every recomputed accuracy is within 10× the W46 threshold |
| A.principal3d_counting_mismatch | **yes** | 2.09e-12 against the frozen 1e-12, caused only by 12-digit rounding of the W45 rows |
| A.report_number_mismatch | **yes** | `report:43` (2.44e-10 against 0.0); `report:108` (1.0009 against 0.98885) |

Every note is raised. Notes never change the verdict.

| Note | Raised | Evidence |
|---|---|---|
| N.check_not_portable_to_main | yes | on a clone of `56500fcf`, 2 hygiene tests fail and `reproduce.py --check` exits non-zero |
| N.cemz_ir_log_dominance | yes | the UV-sector delay is negative at 259 of 264 grid points; the 1PM logarithm carries positivity |
| N.born_violation_trivial | yes | on the grid, Born S†S > 1.01 at exactly the 184 points with max \|δ\| ≥ 0.053; all others have max \|δ\| ≤ 0.033 |
| N.attestation_literals | yes | `reproduce:107-109`, `e3:239-241` |
| N.arb_check_scope | yes | `e2:176-183` reuses the 64 float nodes |
| N.lean_scope | yes | the W46 Lean file works over Nat, Int, Rat and RatC only; no lemma reaches the phases |
| N.model_jmin_clamp | yes | `e1:359`, `e1:462`: j_eff is clamped at the lowest wave for all b in [R_s, 10 R_s] |
| N.principal3d_counting_model_not_dynamics | yes | W45 `report.md:424-425` |

Scope invariants S.1 to S.8 all hold. This lane cites no refuted commit. It makes no claim about black-hole interiors or full gravitational consistency. It does not equate the Paper I and Paper II regulators, and it identifies neither with the level k.

## Pillar C: custody and replay

**Custody.** All seven custody conditions hold (`results/c_custody.json`):
- The three frozen W46 files are byte-identical at `6994be7c` and `f84ba1e7`.
- `6994be7c` → `f84ba1e7` → `56500fcf` is an ancestor chain.
- The lane and mirror are unchanged from `f84ba1e7` to `56500fcf` and are byte-identical to each other.
- No quarantined commit is an ancestor.
- Every pinned W45 input matches its SHA-256.

**Faithful replay** (`results/c_replay.json`). This runs in a fresh local clone at `f84ba1e7` on the W46 branch:
- `reproduce.py --check` exits 0.
- pytest passes 34 tests with 0 failures and 0 skips. The split is 18 gate, 10 physics, 2 Lean and 4 hygiene tests, as the W46 report states.
- W46's hygiene script exits 0.

**Main-branch replay.** A clone of `56500fcf` fails two tests:
- `tests/test_hygiene.py::test_git_baseline_quarantine_scope_and_freeze`;
- `tests/test_hygiene.py::test_lane_and_mirror_hygiene_and_byte_identity`.

Its `reproduce.py --check` also fails, with `S.baseline_and_quarantine` and `S.file_scope` false. W46's check compares the whole HEAD diff against its own base, so it cannot pass on main once other work has merged. This raises `N.check_not_portable_to_main`.

**W46 Lean** (`results/c_lean.json`). Compiled independently with `lean -j1`:
- 38 theorems, clean, with no warnings and no `sorry`;
- 2 theorems use no axioms; the rest use only the standard three (`propext`, `Classical.choice`, `Quot.sound`);
- all 20 of W46's own mutations are rejected.

## Pillar E rebuild (input set F1)

The audit rebuilds W46's numerics with its own code: `e_model.py`, `e1_rebuild.py`, `e2_rebuild.py`, `e3_rebuild.py`. It uses the Fourier–Bessel transforms of the smeared Regge continuum, the ACV Gaussian, the contact Stieltjes transforms, the spherical partial waves, the 3x3 helicity block, S†S, energy derivatives, PM coefficients, bisected roots and the PRINCIPAL3D counting.

- **E1.** All 8 flags agree with the committed ones.
  - The largest relative deviation is 3.98e-9, in the minimum CEMZ delay, a finite difference.
  - S†S agrees to 1.8e-14 absolute.
  - Minimum delay 0.008224; maximum S†S 1 + 8.3e-14; minimum Im δ −2.07e-14, inside the W46 tolerance of −1e-12.
- **E2.** All 5 flags agree. The Gaussian roots agree to 6.6e-14 relative and the full-Γ root to 3.96e-9.
- **E3.** All 5 flags agree, to 4.2e-15 relative.
- **W46 reducer on F1:** the committed pair.

## Probe 1: inherited W45 defects

**Static finding.** `results/p1_inherited.json` shows that W46 uses every W45 definition the predecessor audit (`bf6caf0a`) found defective. W46 also builds its eikonal kernels from them.

| Definition | W46 use (f84ba1e7) | Repair rule |
|---|---|---|
| g ψ, J = 1/2 prefactor s^(3/2) \|u\|^(5/2) | `e1:305`; kernel (1 − ξ)^(3/2) at `e1:84` | s^(5/2) \|u\|^(3/2); kernel (1 − ξ)^(1/2) |
| g ψ, J = 3/2 prefactor s^(1/2) \|u\|^(7/2) | `e1:306`; kernel (1 − ξ)^(5/2) at `e1:85` | s^(3/2) \|u\|^(5/2); kernel (1 − ξ)^(3/2) |
| ψψ, ++ monomial s^4 | `e1:303`; kernel 1/(1 − ξ) at `e1:82` | s^2 \|s^2 − (3/2) t u\| |
| ψψ, +− monomial u^4 | `e1:304`; kernel (1 − ξ)^3 at `e1:83` | u^2 \|u^2 − (3/2) s t\| |
| γγ → ψψ̄ off-diagonal \|t\|^(1/2) \|u\|^(7/2), sign +1 | `e1:309`; entries `e1:435,481,515,562` | −\|t\|^(3/2) \|u\|^(5/2) |
| float64 threshold kernel log((1 + v)/(1 − v)) | `e1:197,289,418` (W45 source `p1_chiral_5channel_smatrix.py:186`) | the same kernel at 50 digits |

The W45 d²_{0,−1} sign error (W45 `sm48_chiral_content.py:301`) does not reach W46. W46 has no d² reference, and it loads that module only as a transitive import (`common.py:136,148`).

**Dynamic finding** (input set F3, all five repairs applied in memory under the frozen repair rule).
- The largest relative changes of the channel phases on the W46 grids are 3.64% (ψψ ++), 2.59% (g ψ 1/2), 2.49% (ψψ +−) and 1.46% (g ψ 3/2).
- No threshold violation and no resolved violation appears on the W46 grids under F3, or under F3a (the three-repair diagnostic).
- The minimum CEMZ delay moves from 0.008224 (F1) to 0.008304 (F3) and 0.008290 (F3a).
- The maximum S†S stays at 1 + 8.3e-14.
- The 50-digit kernel changes W46's contact phase by at most 6.0e-11 relative over 156 points.
- The W46 reducer on F3 returns the committed pair.
- So the defects are real and consumed, but they do not move any verdict-bearing flag.

![Probe 1](figures/fig3_inherited_repairs.png)

## Probe 2: dense grid and regime boundaries

**Dense grid** (`results/p2_dense.json`). 3,388 points:
- the 264 W46-grid points;
- 3,124 dense points: 22 values of b/R_s in [1, 10], crossed with 25 log-spaced values of √s in [0.01, 10] M_P, the W46 √s grid and the splice neighbours m√α_b (1 ∓ 1e-7), on all four rungs.

Each point is evaluated twice: by W46's own evaluator (child replay) and by the audit rebuild with node doubling.
- **Evaluator agreement.** The largest differences are \|ΔS†S\| = 3.7e-10, \|Δ min Im δ\| = 9.5e-11 and 4.0e-9 relative in the minimum delay, with 0 mode mismatches.
- **Violations.** There are 0 one-sided, 0 confirmed and 0 resolved violations, in the W46 model, F3 and F3a alike.
- **Flags and reducer.** The four F2 outcome flags stay true, and the W46 reducer on F2 returns the committed pair. `A.evaluator_dense_artifact` does not fire.
- **Unitarity margin.** The smallest Im δ eigenvalue on the dense set is 0, exactly, below threshold. The −2.07e-14 minimum occurs only on the W46 grid.

**Regime boundaries.** For each splice, I evaluated W46's evaluator one-sidedly at √s = m√α (1 ∓ 1e-9) for every dense b:
- 44 pairs at α = 1, on the two rungs where the splice lies inside the window;
- 66 pairs at α = 25, on three rungs.

The large-b tail switch b = 9 b_I,max never lies inside [R_s, 10 R_s]: its smallest position is 575.9 R_s, over 99 candidates. So it contributes no pairs.

All 110 pairs jump by more than 2% in at least 7 of the 30 compared quantities (the real and imaginary parts of the 12 channels, and the real and imaginary parts of the three 3x3 eigenvalues): 7 to 10 at α = 1, and 27 at α = 25.

Every pair also shows Re δ decreasing as √s increases:
- at α = 1, by up to 0.0080, in the smallest eigenvalue of the 3x3 block;
- at α = 25, by up to 0.161, in gg_pm, from 0.511 to 0.351 at M_UV = 4.01e17 GeV, b = R_s, √s = 0.8233 M_P;
- relative drops reach 52%.

The audit's independent rebuild reproduces every jump, so the discontinuity lies in the model definition, not in W46's code. The mode switch is `e1:402-410` and the threshold `ALPHA_SPHERICAL_MAX = 25.0` is at `e1:90`.

W46's CEMZ delay never sees the jump. It is a central difference with ε = 1e-4√s, and both sides are forced into the mode of the central point (`e1:852-854` on the primary grid, `e1:937-940` across rungs). So the difference never straddles a splice.

A drop ΔRe δ over a step h in √s is a delay of about −ΔRe δ / h:
- across the 2e-9 relative step of the worst pair it is about −9.8e7 M_P^-1;
- it diverges as h → 0.

In other words, the energy derivative of Re δ has a negative delta-function part at the splice, which is a concentrated time advance. A wave packet whose energy spread straddles the splice sees this advance. `A.regime_boundary_discontinuity` fires.

![Probe 2](figures/fig2_dense_grid.png)

## Probe 3: tightened species ceiling (input set F4)

W46 takes its SM48 ceiling λ = 0.16465 M_P (4.00987e17 GeV, α_max = 20.5) from three places:
- the W45 species results (`e3:86-89`);
- its own gate's rung list (`design_gate.json:35-41`);
- the primary rung 4.01e17 GeV, written into `e1:704,779,831`.

The predecessor audit tightened the ceiling at α_max = 100.5 to λ_SM48 = 4.732563972775e16 GeV (0.01943270798886 M_P) and λ_Nf48 = 0.1057954233702 M_P. The audit reads these values from its committed `p2_species_audit.json`, and they match the frozen gate.

| Quantity (`results/p3_ceiling.json`) | F1 (W46 ceiling) | F4 (tightened) |
|---|---|---|
| A_min = 32 π² / λ² | 11,649.7 | 836,340 |
| W45 ladder rows with A ≥ A_min (largest ladder area 65,536) | 3 | 0 (empty set) |
| species cell a_cell = 8 π / λ² | 927.1 | 66,554 |
| cell headroom over 200 ln 2 = 138.63 | 6.69× | 480× |
| N_cell(2^24), N_cell(2^23) | 18,224, 9,216 | 256, 144 |
| α_cg(SM48 cell, A = 2^24) | 0.98365 | 0.83008 |
| W46 species test \|α_cg − 1\| < 0.02 (`e3:230-233`) | passes | fails |
| W46 reducer | committed pair | `REFUTED` (`e3_required_false:E3.species_bound_vs_area_exponent_compared`) |

How each pillar fares under F4:
- **E1** at the F4 primary rung: all flags pass. The minimum delay is 0.008572 and the maximum S†S is 1 + 1.6e-15.
- **E2** with the rung list sorted: all flags pass.
- **E2 in list order.** Placing 4.73e16 GeV in the old 4.01e17 slot, as an unsorted list, breaks W46's list-order monotonicity check, so `E2.s_bh_dominance_scale_bracketed` becomes false. This is recorded as a sensitivity; the trigger uses the sorted order.
- **E3** fails, and only through the species test.

The subdominance check `all(... for r in ladder_rows if r["above_SM48_BH_threshold"])` (`e3:182-187`) is true under F4 only because its set is empty. The species cell is not below 200 ln 2. Its headroom grows, to 480×. But the coarse-grained exponent at W46's evaluation area 2^24 is 0.830. It is within 0.02 of 1 only for A ≥ 2^27.

So the bridge verdict depends on the species ceiling: the same code with the audited ceiling reaches the opposite W46 verdict. `A.ceiling_horizon_conditional_bridge` fires.

The Lean certificate checks this arithmetic exactly, with rational bounds on π and ln 2:
- `f4_cells_2_24`, `f4_cells_2_23`, `ncell_252`, `ncell_126`, `alpha_cg_f4_lt_098` and `alpha_cg_f4_lt_090` certify α_cg < 0.9;
- `f4_amin_above_ladder` certifies A_min > 65,536;
- `f4_area_headroom_480` certifies the 480× headroom;
- `f1_amin_between` certifies 8,192 < A_min(F1) < 16,384.

![Probe 3](figures/fig1_ceiling_bridge.png)

## Hard-coded and tautological certifications

`results/s_static.json`, at f84ba1e7. Each finding sets a flag that the W46 reducer consumes (`results/verdict_inputs.json` of W46).

| Id | Location | Finding | Flag |
|---|---|---|---|
| H1 | `e1:392,713,715` | The 1PM Shapiro reference is the evaluator's own K_0 phase. At b = 200 ℓ_UV no UV phase enters, so the relative error is 0.0 by construction. | E1.shapiro_1pm_2pm_3pm_certified |
| H2 | `e1:393,760` | The massless 2PM classical phase is the literal 0.0. | E1.shapiro_1pm_2pm_3pm_certified |
| H3 | `e1:747-748` | Im T − \|T\|² with T = (sin δ cos δ, sin² δ) vanishes for every real δ (Lean `elastic_identity`). | E1.born_violation_and_elastic_iteration_certified |
| H4 | `e2:354` | It counts a fixed four-element list. | E2.four_muv_rungs_evaluated |
| H5 | `e2:322-325,351` | It compares the closed-form rows at b = R_s with the same closed-form constants. | E2.classical_breakdown_boundary_quantified |
| H6 | `e3:236,238,243` | The honest-boundary flag is computed from a literal dictionary. | E3.honest_bh_interior_boundary_enforced |
| H7 | `e3:223` | A = 2s at √s = 8 and 10 is compared with 128 and 200, the formula it was built from (Lean `area_map_s64`, `area_map_s100`). | E3.area_level_map_certified |
| H8 | `reproduce:120` | The deliverable set comes from a literal; there is no scan. | D.zero_remote_compute |
| H9 | `reproduce:179,197` | `D.reproduce_check_pass` is passed as the literal True in both assemblies. | D.reproduce_check_pass |

## Report audit

I parsed `report.md` at f84ba1e7 for 207 printed numbers: 206 stated as exact and 1 stated as approximate. Each was compared with the committed W46 JSON and with the audit's full-precision recomputation. The tolerance is the larger of half a unit in the last printed digit and 1e-3 relative.

Two numbers mismatch (`results/r_report.json`):
- **`report:43`** prints 2.44e-10 as the Shapiro relative error. The committed `max_shapiro_gr_rel_err` is exactly 0.0, and so is the rebuild (H1). No other W46 file contains 2.44e-10.
- **`report:108`** prints α_cg = 1.0009 next to the N_f = 48 species cell. For that cell the exponent at 2^24 is 0.98885. The value 1.0009 (1.000864) belongs to the 200 ln 2 cell.

I also checked five qualitative statements; none is contradicted. The line-19 claim that strict CEMZ causality holds "continuously" is true pointwise on all 3,388 points. The splice time advance is recorded separately, as A.regime_boundary_discontinuity.

The approximate item is a note. `report:104` gives the Hopf non-cocommutativity as "≈ 109.6/A". In fact A times the Hopf defect rises from 103.0 at A = 128 to 109.42 at A = 65,536.

![Report audit](figures/fig4_report_audit.png)

## Accuracy claims (trigger not fired)

| Metric | Audit value | W46 threshold | 10× threshold |
|---|---|---|---|
| Overlap, pole sum against Regge | 5.84e-4 | 0.02 | 0.2 |
| Regge kernel, 50-digit replay | 3.95e-14 | 1e-12 | 1e-11 |
| Unitarity: max(S†S − 1, −min Im δ) | 8.30e-14 | 1e-12 | 1e-11 |
| Shapiro | 0.0 | 1e-3 | 1e-2 |
| 3PM coefficient, 60 digits | 2.7e-16 | 1e-12 | 1e-11 |
| Elastic cut | 0.0 | 1e-12 | 1e-11 |
| Root brackets (the 7 bisected roots) | 4.75e-14 | 1e-10 | 1e-9 |
| Arb cross-check (W46 committed residual) | 1.04e-12 | 1e-11 | 1e-10 |
| α_P3D reference | 0.0 | 1e-10 | 1e-9 |

The exactness clause also does not fire: no committed value lies outside tolerance.

## PRINCIPAL3D counting (trigger fired by rounding)

W46's formula S = 2 log Cat(N/2) + (48N − 1) ln 2 + 2 ln dim_g matches the exact-Catalan evaluation to 2.1e-41. Against the committed W45 rows it deviates by up to 2.09e-12 relative.

That exceeds the frozen 1e-12 threshold, so `A.principal3d_counting_mismatch` fires. But every W45 row lies within half a unit of its 12th significant digit. Lean `w45_row512_rounding` checks this for the A = 512 row: the difference is 2.5e-8, below the 5e-8 half-unit, yet 1.38e-12 relative.

The large-area limit is right. At A = 2^40, S/(A/4) is within 1.9e-6 of 200 ln 2, which is 4(48 + 2) ln 2 (Lean `p3d_asymptote`). The trigger fires on presentation precision, not on a formula defect (see Honest Open Limits).

## Observations recorded as notes

- **CEMZ positivity rests on the IR logarithm.**
  - The UV-sector part of the delay is negative at 259 of 264 grid points.
  - The 1PM logarithmic term keeps the total positive: its fraction of the total is at least 0.979, with median 1.11.
  - The most negative UV-sector delay is −6.30, at 3.29e15 GeV, b = 2R_s and √s = 10 M_P.
- **The Born threshold is set by phase size.** On the 264 grid points, Born S†S exceeds 1.01 at exactly the 184 points with max \|δ\| ≥ 0.053, and every other point has max \|δ\| ≤ 0.033. So the Born-violation flag measures \|δ\|, not a dynamical effect.
- **The spherical regime collapses to one wave.**
  - j_eff = max(0.5 b√s − 0.5, 0) is clamped at the lowest tabulated wave (`e1:359`, `e1:462`).
  - At b = 10 R_s and α = 25, j_eff is negative on all four rungs; the largest is −0.23, at 4.01e17 GeV (Lean `jeff_clamped`).
  - So in [R_s, 10 R_s] the spherical regime always uses one partial wave.
- **The Arb check reuses the float quadrature.** The 55-digit Arb check re-evaluates the same 64-node float quadrature (`e2:176-183`). It certifies root residuals, not the quadrature or the model.
- **The W46 Lean file stays rational.** It works over Nat, Int, Rat and a rational complex type, with no Real, Float, Complex, Gamma or Bessel token. No lemma reaches the eikonal phases, the K_0 transform or the Regge kernel.
- **PRINCIPAL3D's area law is a counting model.** W45-PRINCIPAL3D calls it that itself (`report.md:424-425`), not a dynamical entropy.
- **The PM convention is unstated.**
  - `report:82` gives Θ_3PM/Θ_1PM = 2/3 at b = R_s and 8/3 at b = R_s/2. That holds in the b_J convention (θ₃ = 4/3).
  - In the b convention (θ₃ = 7/3) the ratios are 7/6 and 14/3 (Lean `breakdown_ratio_bJ`, `breakdown_ratio_b`).
  - The report does not say which convention its b = R_s refers to.
- **"Every" covers three areas.** `report:104` states 41× to 166× subdominance "across every semiclassical SM48 black-hole area A ≥ A_min". On the committed ladder that set is the three rows A = 16,384, 32,768 and 65,536. Under F4 it is empty.
- **Hankel quadrature for the contact transform.**
  - The rule's relative error is 8.6e-7 to 4.5e-5 for m_b from 0.01 to 40.
  - The contact phase error reaches 2.4e-4 at b = 1000 R_s, where contact/channel is 2.6e-67.
  - Its effect on the channel phases is at most 1.5e-7 relative. No committed value lies outside tolerance.

## Lean certificate of this audit

`lean/W47XEikonalAudit.lean` is pure `Init` with no imports, checked with Lean 4.36.0 and `lean -j1` (`results/l_lean.json`):
- 30 theorems, compiled clean: 0 warnings, 0 errors, no `sorry`, `admit` or `native_decide`;
- 12 theorems use no axioms, and the rest use only `propext`, `Classical.choice` and `Quot.sound`;
- 32 of 32 mutations are rejected (exit code ≠ 0 with an error).

The theorems cover:
- the area-to-level map;
- the 3PM coefficients in both conventions and the breakdown ratios;
- the elastic identity and the Shapiro self-comparison behind H1–H3;
- the F4 cell counts and A_min, the entropy bounds that give α_cg(F4) < 0.9, and the 480× headroom;
- the F1 A_min bracket;
- the j_eff clamp on all four rungs;
- the 200 ln 2 asymptote and the 12-digit rounding of the W45 A = 512 row;
- the F4 in-place rung order.

Statements involving π or ln 2 take rational bounds on them as hypotheses. The certificate checks arithmetic. It does not model the eikonal phases or prove anything about black-hole interiors.

## Reproduce

- `python reproduce.py --check` takes a few minutes and writes nothing in the lane. It:
  1. verifies the Task-0 bytes;
  2. re-runs custody, the static scan, the E3 rebuild, Probe 3, the report audit and the Lean certificate in memory, and compares each byte for byte with `results/`;
  3. re-assembles the verdict inputs and re-runs the frozen `verdict.py`;
  4. re-renders every figure into a temporary directory and compares the bytes;
  5. runs `hygiene.py`, which includes the mirror.
- The check works on main: the scope scans use the audit's own tip, not HEAD.
- `python reproduce.py` re-runs every stage on one core, about 2.5 h, mostly Probe 2. It then rebuilds the figures and the mirror.
- The tests run with `pytest -W error -p no:cacheprovider tests`.
- The environment and the uv command are listed in `README.md`.

## Honest Open Limits

- **The counting trigger fires on rounding.** It applies the frozen relative tolerance 1e-12 literally to W45 rows printed to 12 significant digits. Every row is within half a unit of its last digit, so the trigger reports presentation precision, not a formula defect. A rule that allowed for the printed precision would not fire. The frozen rule was kept.
- **The F4 rung order is a choice.** The E2 input under F4 sorts the rung list. W46's E2 monotonicity flag depends on list order, and the in-place replacement makes it false. Both orders give `REFUTED` through the E3 species test; the in-place case is recorded as a sensitivity.
- **How report numbers were compared.** The tolerance max(half a unit, 1e-3 relative) is applied to the audit's full-precision recomputation and to W46's committed JSON. A number counts as mismatched when both references disagree. The approximate claim at `report:104` is recorded as a note.
- **Dense-grid coverage.** It is a finite grid: 22 values of b in [R_s, 10 R_s], 25 log-spaced energies plus the W46 grid and splice neighbours, and four rungs. Exterior unitarity and causality between grid points are not proven. The splice analysis uses one-sided steps of 1e-9 relative.
- **What the splice result shows.** It shows a discontinuity of the W46 model. It does not quantify the time advance for any particular wave packet.
- **Ceiling inputs are taken as given.** The F4 ceiling comes from the predecessor audit's committed results (`bf6caf0a`). This audit checks the values and their provenance, not the α_max = 100.5 choice behind them.
- **Repairs are tested only through F3 and F3a.** The repaired model includes only the pre-registered substitutions. No other W45 definition was re-derived. The γγ → ψψ̄ sign and prefactors follow the predecessor audit's repair rule.
- **What the Lean certificate covers.** It is integer and rational arithmetic, with π and ln 2 entering through rational bounds. It certifies the counting, ceiling and convention arithmetic, not the transcendental transforms.
- **Exterior only.** Everything here concerns the exterior eikonal (b ≥ R_s) of the W46 model. It does not bear on black-hole interior microstates or on full four-dimensional gravitational consistency. This audit does not equate the Paper I and Paper II regulators, and it identifies neither with the level k.

## Files

- `design_gate.json`, `verdict.py`, `tests/test_gate.py`: the Task-0 freeze.
- `audit_common.py`, `w46_child_replay.py`: shared helpers and the child harness, the only code that runs W46.
- `c_custody_replay.py`: custody, clone replays, W46 Lean.
- `e_model.py`, `e1_rebuild.py`, `e2_rebuild.py`, `e3_rebuild.py`: the independent rebuild.
- `p1_inherited.py`, `p2_dense.py`, `p3_ceiling.py`: Probes 1 to 3.
- `s_static.py`, `r_report.py`: the static scan and the report audit.
- `l_lean.py`, `lean/W47XEikonalAudit.lean`: the audit's Lean certificate.
- `a_assemble_verdict.py`: scope invariants, input sets F1–F4, trigger mapping and the frozen reducer.
- `make_figures.py`, `figures/`: five figures, each as an Arial-only PDF and a 300 dpi PNG.
- `hygiene.py`, `reproduce.py`, `tests/test_audit.py`, `decisions.tsv`, `README.md`.
- `results/`: one strict-JSON file per stage, plus `verdict_inputs.json`, `audit_summary.json` and `verdict.json`.
