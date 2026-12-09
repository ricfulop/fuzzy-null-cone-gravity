# W49-XCOSMO: cross-family audit of W48-COSMO-DM-INFLATION-CC

**Verdict: AMENDED.** This lane's frozen `verdict.py` returns AMENDED with `controls_resolved = True`.

- No refute trigger fires. W48's unchanged `verdict.py`, run in an isolated child process, returns W48's frozen label `COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED` on every frozen repair set: F0, F1, F2, F3 and F123.
- Nine of the thirteen amend triggers fire: A3, A4, A5, A6, A7, A8, A9, A12 and A13.
- A1, A2, A10 and A11 do not fire.

Sources: `results/verdict.json` (trigger maps, labels, overrides) and `results/analysis.json` (the inputs and arithmetic behind every trigger).

Scope: this is a limited audit. It checks W48's corridor, inflation, dark-matter and vacuum-energy claims with:
- perturbative two-loop RGEs;
- a single-field and two-field Einstein-frame inflation solver;
- a misalignment ODE;
- supertrace counting.

It makes no claim of full nonperturbative 4D quantum-gravity consistency, and W48's limited EFT/RGE checks are not promoted to one. The Paper I and Paper II regulators play no role here and are not identified with each other or with any running scale.

## 1. Target, custody and this lane

| Item | Value |
|---|---|
| Audit target | W48 lane `exploratory/wave48_cosmo_dm_inflation_cc/` at commit 4d4348c9, merged on main at 9a33928b. W48 was built by another model family. |
| W48 lane tree | bf6261d0 at the audit commit, at baseline main and at this lane's HEAD. The W48 mirror has the same tree (30 files). |
| This lane | Branch `research/wave49-audit-x-cosmo-dm-inflation-cc-2026-12-09`, lane `exploratory/wave49_audit_x_cosmo_dm_inflation_cc/`, mirror `artifacts/wave49-audit-x-cosmo-dm-inflation-cc-2026-12-09/` (byte-identical) |
| Task-0 freeze | 939d7c93: `design_gate.json`, `verdict.py`, `tests/test_gate.py`. All three are unchanged since. |
| Later commits | d320f379 (probes and local results), fa5f62fc (dense corridor stage and axion trajectory count, before launch), then the final commit that carries this report |
| R1 custody | Does not fire: clauses (a) to (g) all intact (`results/custody.json` `r1`). |
| Forbidden ancestors | Quarantined commits c3c4dca4, a0a5f688 and 417c8bef, and the compute base 1f63a926, are not ancestors of this lane's HEAD. This is checked live by `analysis.py` (`R1.forbidden_ancestor_of_this_head_live`). |
| Isolation | No module here imports W47 or W48 code. W48's `verdict.py`, `reproduce.py` and the W43 gate run only in child processes (`python -I -B`). |

## 2. Spark run

| Item | Value |
|---|---|
| Experiment / run | 00335542-3a35-4306-add6-eb977374ae94 / af2e8a1d-c38c-47d6-be8d-ab80897f0335 |
| Host | spark-0808 (100.76.107.42), aarch64; no GPU used; $0 paid |
| Stack | Python 3.12.3, numpy 1.26.4, scipy 1.11.4; thread caps 4; 3 workers |
| Snapshot | Commit 9c52feaa on a compute-only branch, 2,647,804 bytes gzip. It carries the W43, W47 and W48 lanes byte-identical to 9a33928b (`analysis.json` `spark_provenance.snapshot_lanes`) and this lane's code as at fa5f62fc. |
| Outcome | Status complete; 13 result files; 0 task errors; wall 455.3 s; peak RSS 470.5 MB (parent plus workers) |
| Harvest | `harvest_spark.py` rebuilt each file from the run log and checked it against the log's SHA-256. `analysis.py` re-checks every file against `results/spark_ledger.json` before use. |

Grid sizes:
- Corridor: 744 flows (2 architectures × 62 λ_S × 3 m_t offsets × one and two loops).
- Full-spectrum diagnostic: 128 flows.
- Corridor inflation: 64 points (2 architectures × 32 λ_S), each tuned in three conventions.
- Dense inflation scan: 96 tasks, 9408 points.
- f_a box: 500 points.
- Decay-Yukawa scan: 256 points plus 8 ceilings.
- Axion relic: 61 f_a nodes, 62,708 ODE trajectories.

## 3. Triggers

### Refute triggers: none fire

| Trigger | Result |
|---|---|
| R1 custody/provenance | Not fired: (a) to (g) intact; F0 reproduces W48's frozen label |
| R2 to R5 (W48 reducer flips under F1, F2, F3, F123) | Not fired: W48's reducer returns `COSMO_DM_INFLATION_VIABLE_CC_OBSTRUCTED` on every set, with no error |

### Amend triggers that fire

| Trigger | What W49 found | Source |
|---|---|---|
| **A3** W26-1R2 scoring | (i) W48 evaluates every field at mass M_eff (`pillar_m2.py:740-744`), although all fields lie below M_eff/10 at both rungs (20 hits). (ii) W48's one-loop coefficients differ from the literature normalization: Dirac g2, f2 and beta are 4, 4 and -1 times the literature values; complex scalar 11/2, 2 and -1 (`pillar_m2.py:665-667, 674-676`). (iii) The repaired minimum coupled margin is 279.97 against W48's printed value. That is 2.0% (N1) and 0.29% (N2) at the M_U rung, but 28.5% (N1) and 23.0% (N2) at the SMG rung, above c3_rel = 0.10. Every status stays ADMISSIBLE. | `results/spark/p1d_w261r2.json` `triggers`, `a3_iii_rows` |
| **A4** tautological flags | 18 qualifying findings in five classes: hard-coded True, constant-structure count, identity by construction (one architecture's flag copied), self-attested record, literal numeric stand-in | `results/static_flags.json` |
| **A5** report numbers | 540 printed numbers classified: 525 MATCH, 3 MISMATCH, 2 CONTRADICTS_CODE, 10 UNSUPPORTED. One example: W48's corridor ceiling 1.55e-6 has no supporting value in W48 results or code. | `results/report_audit.json` `non_match` |
| **A6** PQ selection rules | Under the chirality W48 states for row PQ_E, the W48 width operators `Q1 dc Hc` and `Q1 uc H` are PQ-forbidden ((ii) fires). All eight anomaly rows match exactly ((i) does not fire). Every multiplet keeps a decay path ((iii) does not fire). No renormalizable operator violates baryon number ((iv) does not fire). | `results/pq_selection.json` |
| **A7** PQ consistency | (i) W48 uses 2.22e11 GeV (M1 dark matter) and 1e12 GeV (M3 threshold, `pillar_m3.py:160`; RGE benchmark, `cosmo_rge.py:80`) for the same benchmark: spread 3.50, above 0.10. (ii) Counting the PQ field as a complex scalar changes W from 410 to 411 (N1) and from 404 to 405 (N2). (iii) Does not fire: M_U shifts 5.4e-7 and 5.0e-8, λ_H^min does not move, and the box pass counts stay 125 and 100. | `results/analysis.json` A7 |
| **A8** axion relic | (i) The exact [0, π] θ_i average gives f_a* = 1.9016e11 GeV, against W48's 2.22e11: 14.4% off, above 0.05. W48's average is a trapezoid over [0.03, 3.05] divided by 3.02 (`pillar_m1.py:419-421`), and it misses the anharmonic tail. (ii) The maximal pre-inflationary H_inf is 6.31e7 GeV on the frozen grid (continuous maximum 7.11e7), a factor 2.93 above W48's 2.15e7, which exceeds the factor-2 tolerance. | `results/spark/p2c_axion_relic.json` `A8` |
| **A9** singlet Z2 walls | The singlet potential is exactly Z2 symmetric, and W48's M1 pillar does not examine Z2 walls. T_c = 9.73e8 GeV lies below T_reh = 1.68e11 GeV at λ_S = 5e-7, for both architectures. | `results/singlet.json` `A9` |
| **A12** supertrace recount | (i) Does not fire: W48's own content reproduces its Str(M^0), Str(M^2) and Str(M^4). (ii) Fires: the dof-complete recount (massless axion plus saxion) gives UV Str(M^0) = -129 (N1) and -135 (N2), against W48's -130 and -136. The largest tuning-digit shift is 0.0076. | `results/spark/p3a_supertrace.json` `triggers` |
| **A13** VL decay window | With the exact Q and D field rotation the frozen text names, the +2σ m_t stability ceiling is y_max = 0.2591 (N1) and 0.2611 (N2). Both lie outside W48's bracket [0.40, 0.50]. The BBN floors agree within 0.06%, and the safe windows (14.77 and 14.48 decades) lie within 0.5 decades of W48's 14.96 and 14.67. | `results/analysis.json` A13 |

### Amend triggers that do not fire

| Trigger | Margin |
|---|---|
| A1 corridor running | (i) λ_S(μ_*) = 5.3442e-7 (N1) and 5.3436e-7 (N2), against 5.34e-7: 0.08% and 0.07%, inside the 1% tolerance. (ii) λ_S,crit with HF1 tuning (W48's convention) is 1.622e-6 (N1) and 1.599e-6 (N2), against 1.55e-6: 4.7% and 3.2%, inside the 10% tolerance. MS gives 1.581e-6 and 1.558e-6; potential slow roll gives 1.641e-6 and 1.618e-6 (5.9%, 4.4%). No convention fires. |
| A2 inflation observables | Two-field MS at W48's benchmark, largest deviation over both architectures: A_s 1.1e-4 relative, n_s 2.1e-6, r 4.4e-5 (tolerances 0.02, 5e-4, 0.03). HF1 against W48's printed slow-roll triple: A_s at most 5.7e-8, n_s 8.2e-6, r 1.6e-7. A start offset by 0.05 rad toward h relaxes to h/s of at most 1.2e-12 by N_* = 55. |
| A10 replay/portability | W48 `reproduce.py --check`, pytest (21), `verify_lean.py --check`, `hygiene.py --check` and the lane/mirror diff all pass on clean clones of 4d4348c9 and 9a33928b. The independent Lean replay gives 20 theorems, 0 sorry, 0 warnings and 20/20 mutations rejected. |
| A11 negative controls | All five W26-1R2 controls replay to their stated status through the read-only W43 gate. |

## 4. Repair sets and W48's reducer

Each repair set substitutes W49's rebuilt values into the reducer inputs that W48's `reproduce.py` derives, following the frozen mapping. W48's `verdict.py` then runs unchanged in a child process.

| Set | W49 substitution (both architectures unless noted) | W48 label | Flip |
|---|---|---|---|
| F0 | W48's own inputs | VIABLE_CC_OBSTRUCTED | no |
| F1 | Planck and species flags True: benchmark window and valley; +2σ flow stable; 9408 dense points with 210 Planck (MS) passes and 113 species passes per architecture; repaired W26-1R2 ADMISSIBLE in both units; 5/5 controls; bounds SHA pinned | VIABLE_CC_OBSTRUCTED | no |
| F2 | Dark-matter flag True (N_DW = 1 rows PQ_A and PQ_E keep decay paths; f_a* = 1.90e11 GeV < H_inf/2π; τ_S below 0.1 s); VL flag True (windows 14.77 and 14.48 decades > 10); 62,708 ODE trajectories; 8 assignments; RK4 against DOP853 within 3.0e-6 | VIABLE_CC_OBSTRUCTED | no |
| F3 | No structural cancellation (UV Str(M^0) ≠ 0); CC obstruction certified | VIABLE_CC_OBSTRUCTED | no |
| F123 | F1, F2 and F3 plus the replay-based globals (Lean, pytest, reproduce, Spark provenance, controls) | VIABLE_CC_OBSTRUCTED | no |

### Diagnostics (outside the trigger map; not frozen)

- **D1, broad domain-wall reading.** The frozen F2 text does not require the absence of the A9 wall hazard. If it did, the dark-matter flags would be False for both architectures, and W48's reducer would return `COSMO_PARTIAL_WITH_OBSTRUCTIONS` on F2 and on F123. The headline label therefore depends on leaving the singlet's Z2 walls out of the M1 viability flag.
- **D3, full declared spectrum.** This runs the couplings W47 declares but does not run, at one loop: heavy-doublet Yukawas, Φ quartics and Majorana Yukawas. The C1a_N2 benchmark declares ⟨σ⟩ = 3e11 GeV and M_N = (2e11, 8e11, 3e12) GeV (transcribed in `rge2l.py:72-76`). Its Majorana Yukawa h_3 = M_3/⟨σ⟩ = 10 therefore has h_3² = 100 > 4π from its 3e12 GeV threshold, at central and +2σ m_t alike, and the flow stops there. This is a property of the declared spectrum, not a running effect. C1a_N1 is unaffected. N2's M2 flags turn False, and W48's label holds through N1.
- **D2, conventions.** Freezing the quartics at their M_S values moves A_s(MS) by -6.4%. The Jordan-frame RG prescription moves it by -2.9% (n_s by +1.7e-4, r by +3.5%).
- **D4, nonminimal running.** One-loop ξ_S running shifts λ_S(μ_*) by -1.9e-7 relative. ξ_S changes by 5.6e-6 relative from M_S to μ_*.

## 5. Two changes made outside the original plan

1. **Dense inflation stage, added before launch (commit fa5f62fc).** The frozen F1 and F2 globals use W48's own reducer, which requires at least 2000 inflation points and 2000 dark-matter points. The frozen P1b grid had about 600 inflation points. A smoke harvest showed F1 flipping on that count alone, which would have been a spurious refutation. The dense stage was added to the sweep code before any Spark result existed, and the commit message says why. It covers 13 ξ_S values around the HF1-tuned value at every corridor λ_S, plus W48's fixed 16 × 72 grid, for 9408 points. The axion grid now also reports its trajectory count. The Task-0 files did not change.
2. **A8 agreement control, corrected after the Spark result.** `analysis.py` requires the Spark and local A8 values to agree as one of its audit controls; the Task-0 gate only requires `controls_resolved` to be True. The first version compared the Spark full grid (61 f_a nodes, Gauss-Legendre 10/6) with the committed reduced-grid local file (9 nodes, 6/4) at 1e-6. The two differ by 1.8e-5 purely through quadrature, so the control failed and no label was issued.
   - The local reference was recomputed on the frozen full grid (`results/axion_relic_local_fullgrid.json`; Python 3.13.7, numpy 2.3.3, scipy 1.16.2; 3.5 min on one thread).
   - The A8 numbers match Spark exactly.
   - The largest relative difference over the whole file is 1.1e-3, and it sits in a root-solve residual of order 3e-11.
   - The control now uses the same-grid file. The tolerance is unchanged, and the reduced-grid comparison is still reported, as information only.
   - No trigger value changed.

## 6. Figures

`make_figures.py` writes all three figures as Arial-only PDF plus 300-dpi PNG. Every value is a single deterministic computation; there are no random seeds.

![Corridor ceiling and dense inflation scan](figures/fig1_corridor_inflation.png)

**Figure 1** (`figures/fig1_corridor_inflation.pdf`).

(a) Λ_uni / max(Λ_sp, M_U) against λ_S(M_S), with ξ_S tuned to A_s = 2.10e-9 at N_* = 55:
- one colour per architecture: C1a_N1 blue, C1a_N2 vermillion;
- one line style per convention: Hubble-flow solid, Mukhanov-Sasaki dashed, potential slow roll dotted;
- data from `results/spark/p1b_corridor_inflation.json`;
- the grey band is W48's printed ceiling 1.55e-6 ± 10% (corridor_ceiling_rel);
- the inset marks the six bisected W49 ceilings (`ceiling`), and all lie inside the band.

(b) Every N_* = 55 point of the C1a_N1 dense band scan, 32 λ_S × 13 ξ_S = 416 points (`results/spark/p1b_dense_scan.json`):
- classified by W48's dense-scan rule with Mukhanov-Sasaki observables;
- 352 fail the Planck window, 29 pass Planck only, and 35 pass Planck and species;
- C1a_N2 has the same counts.

![Axion relic ratios and vector-like decay ceiling](figures/fig2_dm_vl.png)

**Figure 2** (`figures/fig2_dm_vl.pdf`).

(a) Trigger A8 as W49 value / W48 printed value:
- (i) Post-inflationary f_a at Ω_a h² = 0.12 is 0.856, outside the ±5% band. The four χ(T) × g_*(T) model variants overlap it. W48's truncated averaging rule, applied to the same models, gives 0.99: W48's value comes back to within 1% once its averaging rule is used.
- (ii) The maximal pre-inflationary H_inf for β_iso < 0.038 is 2.93 on the frozen grid (3.31 as the continuous maximum), outside the factor-2 band.

(b) Trigger A13, the decay-Yukawa stability ceiling y_max:
- the exact Q and D rotation (primary reading) gives about 0.26;
- the D-only structure that W48's RGE implements gives 0.42–0.43;
- filled markers are +2σ m_t and hollow markers central m_t;
- the grey band is W48's printed bracket [0.40, 0.50].

Sources: `results/analysis.json` `amend_detail` and `results/spark/p2c_axion_relic.json`.

![Trigger margins](figures/fig3_trigger_margins.png)

**Figure 3** (`figures/fig3_trigger_margins.pdf`). Each quantitative amend sub-check, plotted as measured deviation divided by its frozen tolerance on a log axis. A ratio above 1 fires.
- The plot has 32 rows and 48 markers.
- Circles are the primary readings. Squares (A1 Mukhanov-Sasaki), triangles (potential slow roll) and diamonds (A13 D-only) are alternatives.
- Five primary sub-checks exceed 1:
  - A3(iii) at the SMG rung: 2.85 (N1) and 2.30 (N2);
  - A7(i): 35.0;
  - A8(i): 2.88;
  - A8(ii): 1.55, on a log-factor scale.
- Four firing conditions are not ratios and are not drawn: A13's y_max outside [0.40, 0.50], A7(ii)'s change in W, A12(ii)'s change in Str(M^0), and A3(i)/(ii).
- Values below 1e-6 are drawn at 1e-6.

Sources: `results/analysis.json`, `results/spark/p1d_w261r2.json` and `design_gate.json` `tolerances`.

## 7. Reproduction

```
python3 -B harvest_spark.py LOG --exp-id 00335542-3a35-4306-add6-eb977374ae94 \
    --run-id af2e8a1d-c38c-47d6-be8d-ab80897f0335 \
    --commit 9c52feaaf512102aa5b9cff4521e0b0bdfc96eba --snapshot-bytes 2647804   # once, from the run log
python3 -B analysis.py            # writes results/analysis.json and results/verdict.json
python3 -B make_figures.py        # writes figures/
python3 -B reproduce.py --check   # standard check; --full adds Lean, custody, two-field and full axion replays
python3 -B -m pytest -W error -p no:cacheprovider tests
python3 -I -B hygiene.py --check
```

`reproduce.py --check` verifies:
- every Spark file against the ledger;
- the local probe files, recomputed byte for byte;
- the analysis and verdict files, the figures and the hygiene checks.

It also reruns a small set of Spark anchors on the local numpy and scipy, within tolerances set from measured cross-version differences:
- two-loop flow: 4e-16;
- HF1 tuning: 8e-14;
- Mukhanov-Sasaki observables: 5e-7;
- decay-Yukawa bisection: 0.

Checks run for the final commit on 2026-12-09:
- `pytest -W error`: 113 passed, 0 skipped.
- `reproduce.py --check --full`: every step passed except hygiene. Hygiene failed only because this report was edited after the mirror was built. The steps that passed were:
  - the Spark ledger, 13 of 13 files;
  - nine byte-identical local recomputes;
  - the anchors, with largest differences 4e-16 (RGE), 9e-13 (HF1), 4.7e-7 (MS) and 0 (ceiling);
  - the W49 Lean check, `verify_lean.py --check`: 45 theorems, 0 sorry, 69/69 mutants rejected;
  - the W48 custody replay on clean clones;
  - the byte-identical full-grid axion recompute;
  - the analysis and figure byte checks.
- After the mirror was rebuilt, `reproduce.py --check` passed every step, hygiene included.

## 8. Honest Open Limits

1. **A6 depends on the chirality reading.** It fires under the chirality W48 states for row PQ_E. Under any other consistent chirality assignment of the same anomaly charges (for example Q1 = (0, -1) with D1 = (-1, 0)), every W48 width operator is allowed and A6(ii) does not fire. The anomaly numbers themselves (2N, E, E/N, N_DW) match exactly.
2. **A3(iii) fires only through the SMG rung.** At the M_U rung, which carries the gate's pinned margins, the repaired scoring moves W48's margin by 2.0% and 0.29%. The status is ADMISSIBLE at every rung, unit and baseline, so the A3 findings change no admissibility verdict.
3. **A13 depends on the flavour structure.** The frozen text names the exact Q and D rotation, which gives y_max of about 0.26. W48's RGE implements a D-only structure. Under that structure y_max is 0.420 (N1) and 0.427 (N2), inside W48's bracket, and A13 would not fire. The safe windows differ from W48's by less than 0.2 decades in either reading.
4. **A8(ii) depends on the probe's f_a range.** The pre-inflationary bound rises with f_a, so its maximum sits at the edge of the frozen grid (f_a = 1e13 GeV). Extending the grid to 1e14 gives 1.84e8 GeV. W48's 2.15e7 comes from its own coarse grid: with a ±2% Ω window and θ spacing 0.069, no node lands in the window at small θ.
5. **W48's isocurvature number is not physical.** W48 prints β_iso = 3.5e-8 at the inflation benchmark. In the valley the spectator isocurvature at the end of inflation is exponentially suppressed (of order 1e-78), and W49's solver returns only its integrator floor (about 3e-29). Neither value is used by a trigger.
6. **A9 is a hazard flag, not a no-go.** T_c is the one-loop high-temperature estimate. T_reh uses instantaneous perturbative decay with Γ_S = Δλ_H M_S/(4π). Preheating, non-thermal restoration, the wall network's evolution and any small Z2-breaking bias are not modelled. A9 says only that W48 leaves the hazard unexamined.
7. **A1 and A2 rest on a convention reading.** W48's printed "slow-roll" numbers are Hubble-flow first-order quantities (W49 reproduces them to 8e-6 in n_s), so HF1 is the primary reading. Potential slow roll sits 1.2% (A_s) and 4e-4 (n_s) away purely by convention. That is inside the frozen MS tolerances the A2 text names, but it would exceed the tighter slow-roll tolerances if those were applied.
8. **The dense stage and the A8 control change are disclosed in Section 5.** The first was made before any result existed. The second was made after the Spark result, to the comparator only, and changed no trigger value.
9. **A12(i) uses a rounding rule for printed digits.** W48's report prints Str(M^2) and Str(M^4) to four digits, which cannot meet supertrace_rel = 1e-6. Those printed values are checked for rounding consistency, and the 1e-6 comparison is made against W48's 11-digit results record.
10. **A7(iii) counts box passes with W48's species weights (410, 404).** This isolates the spectrum change. Counts with the dof-complete weights (411, 405) are reported and do not change the outcome.
11. **The physics is limited by its models.** These are two-loop perturbative RGEs with threshold matching, Einstein-frame inflation with the RG prescription μ = M_P φ/√Ω, a single misalignment model family (two χ(T) and two g_*(T) models), and tree-level supertraces with W48's radiative formulas. Nothing here bears on full nonperturbative 4D quantum-gravity consistency.
12. **Byte-for-byte local checks are tied to one library stack.** The local probe files reproduce byte for byte on Python 3.13.7, numpy 2.3.3 and scipy 1.16.2. On other numpy or scipy versions the floating-point files can differ in their last digits. The anchor step in `reproduce.py` is the version-tolerant check.
