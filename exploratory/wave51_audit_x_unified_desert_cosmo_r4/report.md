# W51-XUNIFIED-DESERT-COSMO-R4: cross-family audit of the R4 unconditional closure

Wave 51, Track 10. This is an independent, adversarial audit of PR #97 (`W51-UNIFIED-DESERT-COSMO-R4`, claimed label
`UNIFIED_DESERT_COSMO_R4_UNCONDITIONAL_CLOSURE`), merged at `13da79c2f7c572b31acecbc4225a4e1188e9d71d`.

**Verdict: REFUTED.** The frozen reducer `verdict.py` (Task-0 commit `48554796`) evaluated 96 pre-registered criteria
from `design_gate.json`:

| Class | Criteria | Failed |
|---|---|---|
| integrity | 37 | 0 |
| core | 24 | 2 |
| noncore | 35 | 7 |

Both core failures have one root cause. R4's declared Lagrangian contains two exactly degenerate vector-like
quark doublets Q with identical Yukawa rows and no PQ charge, so one combination of them has no Yukawa coupling
at all. That state is exactly stable, which contradicts R4's claimed maximum lifetime of 1.442e-17 s. The other 22
core criteria pass: the gauge β coefficients, the one-loop oracle, threshold sequence and handoff, the Spark boxes
(125/125 rows at 2σ and 343/343 at 3σ), angular positivity, the backward SM run, charm FCNC, reheating, domain walls,
leptogenesis, gauge rates, ΔN_eff, the flavour zero and AMD-01 admissibility.

## 1. Custody and scope

- **Baseline.** `origin/main` was `13da79c2…` at audit start, from the reflog at branch creation (01:54:57 -0500;
  `results/custody_start.json`, decision D08). `origin/main` later fast-forwarded to `9861f1d2` (PR #98), which
  touches only the Track 9 audit lane and its mirror.
- **Branch.** `research/wave51-audit-x-unified-desert-cosmo-r4-2026-12-10`, cut from `13da79c2`. Local commits
  only: nothing pushed, no PR opened.
- **Forbidden ancestors.** `git merge-base --is-ancestor <sha> HEAD` exits 1 for all four: `c3c4dca4`, `a0a5f688`,
  `417c8bef` and `1f63a926`.
- **Files touched.** Only this lane and its byte-identical mirror
  `artifacts/wave51-audit-x-unified-desert-cosmo-r4-2026-12-10/`.
- **Task-0 freeze.** `design_gate.json` (sha256 `4c0ba51c…`), `verdict.py` (`eb76ab5c…`) and `tests/test_gate.py`
  (`c413f5e0…`) were committed in `48554796` before any probe or Spark run. They are byte-identical at HEAD, and a
  test checks this against `git show 48554796:<path>`.
- **Independence.** Each physics probe is new code built from first principles (Fractions for group theory, the
  LWX two-loop formulae, own ODE solvers). R4 modules are called only where a criterion audits R4's own engine
  (the oracle comparison, the replay, the repair sets).

## 2. Failed criteria

| Criterion | Class | Value | Limit | Cause |
|---|---|---|---|---|
| `B_vl_tau_max_s` | core | 1.7977e308 (stable) | < 0.1 s | Yukawa-inert Q combination is exactly stable (§4.3) |
| `D_repair_F123_closure` | core | false | true | R4's reducer rejects the audited lifetime: "pillar R1, VL_decay" (§6.3) |
| `A_tamper_escalated_survivors` | noncore | 9 | 0 | R4's reducer accepts 9 of 18 escalated tampers (§3) |
| `B_charm_fcnc_abs_log10_vs_R4` | noncore | 2.467 dex | ≤ 1 | R4 divides an LL box by the LR (C_4) bound and omits V_cs² (`decay.py:79`) |
| `B_vl_tau_abs_log10_vs_R4` | noncore | 325.1 dex | ≤ 1 | Same stable state; the decaying states agree with R4 to 0.090 dex |
| `C_neff_gated_over_physical` | noncore | 0.678 | ≥ 0.9 | R4 gates ΔN_eff at T_frag; the physical ν_R decoupling is at T_dec = 2.0e7 GeV |
| `C_reheat_max_rel_err_T` | noncore | 1.285e-3 | ≤ 1e-3 | R4's 220-point linear Bose table (`reheating.py:33, 53-61`) |
| `D_repair_F1_closure` | noncore | false | true | The decay substitution alone (the stable state) |
| `D_wilson_max_rel_err` | noncore | 7/13 = 0.538 | ≤ 1e-6 | R4 applies both top-chirality kernels to each vector-like field (§6.2) |

![Gate scorecard: 96 criteria by class and source, failed ids labelled](figures/fig1_scorecard.png)

## 3. Probe A: isolated replay and tampers

**Replay.** The replay of `13da79c2` ran in an isolated checkout, which was removed afterwards.
- R4's tests pass 37/37.
- `reproduce.py --check` exits 0.
- Lean compiles 32/32 theorems and kills 32/32 mutations.
- The Spark payload SHAs match: boxes `1b824a0f…`, controls `67ab156b…`.
- The mirror holds 94 files with 0 differences, and R4's Task-0 files are identical.

**Tampers.** The four Track 7 tampers T1–T4 are all detected (`INVALID_FAIL_CLOSED`). Of the 18 escalated tampers,
**9 survive**: R4's reducer returns its closure label on evidence that was tampered with.

| Tamper | Outcome | Why R4's reducer misses it (code read in `verdict.py`) |
|---|---|---|
| E02 oracle and engine shifted at one entry | survives | lines 266-318 compare the two stored vectors with each other only |
| E03 oracle and engine replaced by constants | survives | lines 298-302 reject only near-zero oracle vectors |
| E04 2x payloads undoubled (ulp nudge) | survives | lines 679-684 test only string equality of sub_S c_hpsi; nothing checks 2x = 2 × 1x |
| E09 fragmented dominant rate rescaled | survives | lines 462-463 test only open_rate ≥ 0.5 H_eq; T_reh is never recomputed |
| E11 3-generation ΔN_eff below 1-generation | survives | lines 1015-1024 check only 0 < value ≤ cap |
| E12 charm FCNC inflated below unity | survives | line 890 checks only 0 ≤ ratio < 1; the value is not bound to its details |
| E14 sub_S scale shifted, stale scores | survives | lines 627-640 bind scale_GeV to payload M_s only; the AMD-01 gate uses min(M_s, M_KK) |
| E15 sub_S scale shifted, rescored | survives | same as E14 |
| E17 r_QD = 1 control M_U doubled, rehashed | survives | lines 345-364 bind the Spark manifest to the evidence's own rehashable copy |

The other nine escalated tampers are detected: E01, E05, E07, E16 and E18 fail closed; E06, E08, E10 and E13 lose
the closure label. Section 3 records reducer weaknesses, not physics errors.

![Probe A tamper outcomes](figures/fig2_tampers.png)

## 4. Probe B: RGEs, Spark boxes and decays

### 4.1 Gauge β and dense oracle

- **One- and two-loop gauge β.** Recomputed with exact Fractions for all 8 phases on the shifted thresholds
  M_sub_S 5e7 < M_S 1e8 < M_Phi1 2e8 < M_D 2.294e8 < M_Phi2 8e8 < M_Q 2.753e9 < M_PQ_radial 8.50e10 GeV. The
  maximum error is 0 for b_i and 2.6e-13 for b_ij.
- **Dense oracle.** `dense_oracle.py` uses its own field layout, generators and LWX two-loop formulae. Against R4's
  engine at 4 or more points per phase, the maximum relative error is 1.26e-15 at one loop and 3.50e-15 at two loops.

### 4.2 Spark re-integration of the boxes

Tracked run `012db7e1` on spark-0808 (§8) re-integrated all 343 box offsets, the central row, the 27 degenerate
r_QD = 1 rows and 4 thermal rows, with 243 to 251 certified knots per row.

- **Boxes.** 125/125 pass the 2σ criteria and 343/343 the 3σ criteria. M_U agrees with R4 exactly (relative error 0).
- **Degenerate control.** 0/27 pass, as R4 states: M_U lies in 5.4e15–9.5e15 GeV, below the 1.11e16 GeV floor.
- **Threshold sequence and handoff.** 0 sequence errors over 371 rows and 0 handoff errors over 2,597 events. A D or
  Q event counts as correct when it matches R4's rotated-basis Yukawa-trace rule (decision D11; `flow.py:225-229`).
  The earlier literal reading, under which every D event's d11 update was a wrong-field reset, is kept in the
  diagnostics.
- **Angular positivity.** The minimum certified lower bound on the 5-field unit-sphere quartic is 1.25e-7 > 0, with
  lower bound ≤ upper bound at every knot. The minimum sits on the S face at M_S and equals λ_S/4 for R4's input
  λ_S = 5e-7, so the margin there is set by an input parameter. R4's per-knot lower bounds never exceed this lane's
  upper bounds by more than 1.6e-16 relative.
- **Backward SM run.** The run from m_t to M_Z has minimum λ_H = 0.12546 over the 343 offsets. The central minimum
  0.1261738 equals R4's full-precision record (decision D12; the six-figure print 0.126174 differs from it by 1.6e-6
  relative).

![Spark box sweep: minimum certified lower bound per row and the degenerate control](figures/fig7_boxes.png)

### 4.3 Vector-like lifetimes and charm FCNC

**The core finding.** R4's mass matrix puts two exactly degenerate Q at m_q, with identical y_mix rows
(`decay.py:30-33`). The RGE carries only the rotated combination, with yQ = √2 y_mix (`flow.py:229`,
`tensor_rge.py:1186-1189`), and Q has no PQ charge (`parameters.json` PQ_charges). The orthogonal combination
Q_perp therefore has only gauge interactions. An exact vector-like U(1) acting on Q_perp alone survives every
renormalisable coupling of R4's Lagrangian, so Q_perp never decays. R4's own check (`verdict.py:888`,
0 < tau_max_s < 0.1) is the criterion it fails.

The D sector escapes the obstruction: only D1 is PQ-charged, so the PQ Yukawa splits D1 from D2 and both D
eigenstates decay through y_mix. A read-only cross-check by a second model family returned CONFIRMED (decision D10).

**Decaying states.** They reproduce R4: τ_D = 1.4422e-17 s at the central point. Over the 25 rows at m_t + 2σ the
maximum is 1.774e-17 s, 0.090 dex from R4.

**Charm FCNC.** Φ1 box into x_12, using HFLAV 2023, FLAG 2024 f_D and the ETM B_1 bag parameter at 3 GeV, with LO
running:

| Quantity | Value |
|---|---|
| This lane, LL operator C_1 with V_cs² (core pass) | 1.557e-20 |
| R4, reproduced | 4.565e-18 |

R4 divides an LL box coefficient by the LR (C_4) bound and omits V_cs², so its ratio is about 2.5 dex
conservative.

![Vector-like eigenstate lifetimes and charm FCNC](figures/fig3_decay.png)

## 5. Probe C: reheating and kinetics

### 5.1 Reheating and domain walls

- **Regimes.** All 9 solved, with scipy BDF on log variables and LSODA and BDF cross-checks within 1e-7. The minimum
  T_reh/M_Phi1 is 3.069, in the fragmented regime.
- **T_frag stress grid.** All 24 variants solved (statistics, phase space and rate normalisation); minimum 3.061.
- **Agreement with R4.** The largest deviation, 1.285e-3 in the perturbative-coherent regime, comes from R4's coarse
  linear Bose table. With R4's quadrature choices this lane reproduces R4 to within 3e-5 in every regime.
- **Domain walls.** The minimum T_ann/T_dom is 491.9, with physical g*; R4's convention gives 510.53, matching to
  1e-16. Walls form before they annihilate in both the coherent and the fragmented histories.
- **Ungated finding.** T_frag is fixed by R4's broken-phase tanh switch. At T_frag the S S → H H channel is
  kinematically closed (m_H(T) ≈ 2.6 E_S), yet R4's reducer demands a strictly positive G_22
  (`verdict.py:415-418`), so it cannot accept a physically closed channel. Removing the channel moves T_frag by
  0.28 %, and rescaling its rate between 0.25 and 2 moves it by 0.6 %, so the closure margin stands.

![Reheating regimes, stress grid and deviation from R4](figures/fig4_reheat.png)

### 5.2 Leptogenesis, g*, gauge rates and ΔN_eff

- **Leptogenesis.** All four histories solved: coherent or fragmented, each with an empty or equilibrium Φ1
  initial state. η_B ≈ 6.12e-10 at R4's phase, within 0.0152 σ of the Planck value. The spread across histories is
  3.0e-6, and the deviation from R4 is 9.7e-5, which this lane attributes to R4's interpolated annihilation table.
- **g\*.** Agrees with R4 to 1.5e-13.
- **Gauge relaxation.** The minimum rate is 119.3 H_total; the deviation from R4 is 5.0e-3, which comes from R4
  using g*_s in H (`kinetic.py:255-266`).
- **ΔN_eff.** The worst case is 0.1388, in the SM + axion bath: below the Planck 2018 + BAO 95 % limit of 0.28 and
  the frozen 0.17 cap. With the physical value 0.1385, N_eff = 3.183, a 1.1σ pull against 2.99 ± 0.17
  (arXiv:1807.06209).
- **Gated vs physical ΔN_eff.** R4 gates ΔN_eff at T_frag, giving 0.0939. The physical ν_R decoupling, dominated by
  Φ2 exchange, sits at T_dec = 2.0e7 GeV and gives 0.1385. The ratio 0.678 is the noncore failure; both values pass
  the bounds.
- **Ungated finding: Φ2 washout.** R4's washout keeps only Φ1 inverse decays and Φ1-mediated scattering
  (`kinetic.py:88-96`), yet Φ2 couples the same L and ν_R with y_nu2 = 0.1. Including Φ2 inverse decays and contact
  washout lowers η_B to 1.73e-10 at R4's phase; matching the observed value would then need sin δ = 1.66 > 1.
- **Ungated finding: VL final states.** R4 also treats the vector-like Q and D, both heavier than M_Phi1, as
  massless annihilation final states, which shifts η_B by 9.8 %.

These two findings are diagnostics only. The frozen gate has no criterion for them.

![ΔN_eff and leptogenesis per history](figures/fig5_kinetic.png)

## 6. Probe D: hardened EFT and repair sets

### 6.1 AMD-01 gate and flavour

- **AMD-01 gate.** Run live (`exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py`, BOUNDS_SHA256 `eef277c3…`,
  pins matching) on this lane's 72 payloads: 36 of 36 are admissible at 1x and 36 of 36 at 2x. All 8 controls match
  their native status, and R4's 72 archived payloads are admissible. Margins agree to 0 and 2.2e-16.
- **Flavour.** The direct Φ–top Yukawa is exactly 0 at every scale. A U(1) under which Φ1, Φ2, qL2, uc2, lL2 and
  nuc2 carry charge leaves R4's whole texture invariant.

### 6.2 Wilson coefficients

The audit covers 7 channels × 9 rungs. Except for c_hpsi, every per-field mass term agrees with R4 to ≤ 5e-16 and
every payload entry to ≤ 1.5e-14.

| Field | Lane / R4 (fixed h++ helicity) | Lane / R4 (helicity-averaged) |
|---|---|---|
| D | 6/13 | 1/2 |
| Q | 7/13 | 1/2 |

Rebuilt with R4's counting, both terms reproduce R4's archived values to 2e-16, so the whole disagreement is in
`eft.py:54, 541-544, 608`. The copy counts agree: two D copies feed t_L (decision D13, the same D content the decay
and handoff probes use). What differs is that R4 applies both top-chirality kernels to each vector-like field,
whereas D feeds only t_L and Q only t_R. R4's 2x payloads double only c_R2F2 and c_hpsi.

![Wilson-coefficient agreement with R4 per channel and heavy field](figures/fig6_eft.png)

### 6.3 Repair sets through R4's unchanged reducer

Each set rebuilds R4's result files with this lane's substitutions and runs R4's own `verdict.py` in a fresh checkout.

| Set | Substitutions | R4 label |
|---|---|---|
| F0 | none (identity; output equals R4's archived verdict) | closure |
| F1 | Spark boxes + decay | PARTIAL ("pillar R1, VL_decay") |
| F2 | reheating + kinetics, with one CP phase re-fitted (sin δ = 0.46899) | closure |
| F3 | EFT | closure |
| F123 | all | PARTIAL ("pillar R1, VL_decay") |

Rebuilding F1 from each substitution file alone (decision D14) gives closure with `subs_F1_boxes.json` and PARTIAL
with `subs_F1_decay.json`. Both core failures therefore trace to the stable Q state.

## 7. Lean certificate

`lean/Audit.lean` is pure Init on Lean 4.36.0 (`lean -j1`).

- **Theorems.** 27, with 0 imports, 0 sorry and 0 warnings, and no axioms used (`#print axioms` is empty for every
  theorem).
- **What it certifies.** The one- and two-loop gauge coefficients of every phase, the threshold ordering, the
  fragmentation energy margin, the ΔN_eff transfer bounds, the wall-ratio bracket, and the audit decision lattice:
  integrity dominates, then core, then noncore, and the result is VERIFIED exactly when nothing failed.
- **Mutations.** All 23 are rejected.

## 8. Spark execution

| Field | Value |
|---|---|
| Host | spark-0808 |
| Experiment | `876e172a-69b0-4be1-9405-1812ad66332a` |
| Run | `012db7e1-dcad-49d5-91b4-2720ce250f1e` (exit 0, about 17 minutes) |
| Snapshot | `41676d7c` on compute base `1f63a926`, 83,448 gzip bytes; never merged |
| Workers | 3 |
| Thread caps | OPENBLAS/OMP/MKL/VECLIB/NUMEXPR = 2 |
| MemAvailable at start | 122,364,056 KiB (admission needs ≥ 4,194,304) |
| Peak sampled tree RSS | 407,072 KiB (limit 2,441,406) |
| Rows | 375, row errors 0 |
| Spend | $0 |
| Payloads | lossless chunked base64(zlib), SHA-256 verified on harvest: boxes `58d95bc0…` (590 chunks), controls `d5126652…` (51 chunks) |

The payloads are bound in `results/spark_ledger.json` and stored as `results/spark_payload_*.json.zlib.hex`: the
hex of the run's own zlib stream, decoded by `spark/harvest.py`'s `load_stored`. Hex is used because base64 text
can contain the lane's banned token by chance, and the knot arrays are base64-encoded. The ledger also records
the SHA-256 of every file in the executed snapshot. A check confirms that this lane's `angular.py`,
`sm_backward.py`, `spark/sweep.py` and `spark/run.sh`, and the audited R4 files the snapshot carried, still match
those bytes.

## 9. Reproduce

```
python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/reproduce.py --check
python3 -m pytest -W error -p no:cacheprovider exploratory/wave51_audit_x_unified_desert_cosmo_r4/tests
python3 exploratory/wave51_audit_x_unified_desert_cosmo_r4/verdict.py
```

- `reproduce.py --check` reruns every local step, restores the outputs if anything differs, and checks:
  - the Task-0 digests,
  - the Spark payload digests against the ledger,
  - the executed-snapshot code digests (§8),
  - the probe A recount,
  - the frozen verdict,
  - the hygiene scan.
- At the final commit, pytest passes 391 tests with 0 skipped, and `reproduce.py --check` exits 0 in this lane, in
  the mirror and in a checkout of `origin/main` with this branch merged.
- `repair_sets.py` and probe A build isolated checkouts of `13da79c2`.
- Decisions are logged in `decisions.tsv` (D01–D14).

## Honest Open Limits

- **Scope.** This audit covers a finite-IR effective field theory:
  - perturbative two-loop gauge, Yukawa and quartic RGEs between m_t and the Planck scale,
  - two-fluid reheating ODEs and kinetic Boltzmann equations,
  - FLRW cosmology,
  - the AMD-01 gravitational EFT gate.

  Nothing here claims nonperturbative or full four-dimensional quantum-gravity consistency.
- **Regulators.** The Paper I and Paper II regulators are distinct. This audit touches neither paper and equates
  nothing between them.
- **Why the stable state is stable.** Q_perp's stability is exact for R4's declared renormalisable Lagrangian. It
  rests on three choices: two exactly degenerate Q, identical y_mix rows, and no PQ charge. A declared split texture
  or a Q_perp–q mass mixing would let Q_perp decay. So would a Planck-suppressed transition operator; R4 declares
  none.
- **Whether a higher-dimension operator saves it depends on the operator.**
  - The lane's illustration of a dimension-6 four-fermion operator at the reduced Planck mass gives about 8.7e5 s,
    still above 0.1 s.
  - A unit-coefficient dimension-5 chromomagnetic transition would give about 1e-14 s. This is an order-of-magnitude
    estimate from the excited-quark width α_s M³/(3Λ²), not a lane computation.
  - The verdict therefore refutes the stated unconditional closure of the declared model. It does not show that no
    variant of the model can close.
- **Relic abundance.** The cosmological abundance of a stable Q_perp relic was not computed.
- **Interpretive decisions.** Four readings shape reported values; none changes the verdict.
  - D09: B_vl_tau_max_s is read over all mass eigenstates.
  - D11: rotated-basis handoff rule.
  - D12: full-precision backward-SM reference.
  - D13: two D copies in c_hpsi. The earlier D1-only count gave 10/13 instead of 7/13; the criterion fails either way.
- **Positivity.** Certified on 243 or more knots per row, not proven on the continuum. The global minimum is R4's
  input λ_S/4.
- **Matching not re-derived.** The lane does not re-derive R4's one-loop λ_H matching shift at M_S (about 6.4e-5).
  Its tree-level states differ from R4's by up to 6.5e-5 above M_S.
- **Charm.** The estimate uses LO QCD running and a single bag parameter.
- **ΔN_eff.** Uses R4's convention that ν_R is excluded from the bath.
- **Ungated findings.** The Φ2 washout, the vector-like final states and the closed S S → H H channel are diagnostics
  outside the frozen gate. They do not enter the verdict.
- **Tamper survivors.** These show weaknesses of R4's reducer, not errors in its physics. The repair sets test only
  R4's reducer.
- **Spark rows.** All come from one host. The lane checks the central row against R4's archived evidence (M_D to
  6e-8, M_U to 2e-9), but runs no second-host replay.
