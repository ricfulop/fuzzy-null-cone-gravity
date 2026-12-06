# Audit X24P: independent cross-family audit of Track 24P (massless Omega = 0 IKKT SU(5), Spark CPU pilot)

Auditor: claude-opus-5.5 lineage, auditing gpt-6.2-sol's Track 24P at `99925516696aa2730ba11846063545de13d03381` (Task 0 gate `f608a02b`). Audit Task 0 freeze: `81c9ef556f2667982a55711d0d48b8b55289eaa2` (`audit_design.json` and `verdict.py` byte-identical through the final commit). Every number below is in `results/analysis.json` and is rebuilt by `reproduce.py`.

## Verdict

Computed by the frozen reducer `verdict.py` from the measured grades:

| Field | Label |
|---|---|
| Overall 24P verdict | **AMENDED** |
| `dynamics` diagnosis | **REAL-HMC-INTEGRATION-DEFECT** (frozen label; detailed balance is exact, the defect is integration accuracy near small-Pf passages) |
| `radial_cutoff` diagnosis | **PHYSICAL-TAIL-OVERLAP** |
| D10 / D11 procedural | **GRADE-NEUTRAL** (D10 GRADE-NEUTRAL, D11 CLEAN, freeze PASS) |
| Link 2 strategy | **(d) HOLD** |

Why AMENDED: Probe D (the independent SU(5) chain) is BLOCKED. Tracked run `7e7237cb` sat in `submitting` for 15 min 08 s and was cancelled by the Erratum 68 circuit breaker before it ran (X01). With `d_phase = OPEN` and the dynamics label REAL-HMC-INTEGRATION-DEFECT, the frozen rule returns AMENDED. Every other input confirms 24P. Its numbers reproduce to 8.9e-15. The regrade of its ten gates is SAME, and its reducer returns SU5-MARGINAL. The reducer's answer for every possible Probe D grade is proved in Lean (`measured_overall_any`): PASS would give CONFIRMED-WITH-SCOPE, TENSION or OPEN would give AMENDED, and FAIL would give REFUTED.

Core Link: Link 2 stays PARTIAL and Gate 4 stays OPEN. Three things move. The SU(5) kernel is certified free of an N = 5 bug. The radial-cut FAIL is shown to be physics, not a sampling defect. And the dynamics FAIL is shown not to bias the measurement. No progress toward large-N emergence follows.

## Per-task verdicts

| Task | Grade(s) | Key numbers |
|---|---|---|
| Probe A: kernel, phase anchor, sampled chain | a_fixed PASS, a_chain PASS | 5 fixed cases vs 24P macOS and Spark records: external <= 9.4e-14 (tolerance 1e-12 / 1e-8 force); 24 chain configurations (8 chunk endpoints, 16 replayed extremal-radius and large-jump sweeps): two Pfaffian algorithms and two su(5) bases agree <= 4.5e-14, Pf^2 = det <= 1.1e-13, reflection identity exact, FD force <= 2.5e-12. Chunk finals reproduce 24P's archived phase <= 1.5e-14. No N = 5 bug or phase-anchor mismatch. |
| Probe B: `dynamics = FAIL` | b_reversibility PASS, b_scaling FAIL, b_singular PASS, b_replay OPEN | 24 of 24P's own high-jump trajectories (9 accepted, 15 rejected; all exact-match replays) and 8 controls, re-integrated at eps, eps/2, eps/4: forward-backward residuals <= 1.2e-13 (x), 2.2e-13 (p), 3.8e-12 (H). Controls: median dH ratio 3.6, endpoint ratio 4.05 (eps^2). High-jump: median abs dH 2.00 / 0.59 / 0.049, median ratio 4.47 but only 12/24 ratios in [1.5, 10] (rule needs 75 percent). Min sigma_min/sigma_max 5.1e-4. Max node increment shrinks from eps to eps/4 in 24/24. Replays track 22-96+ sweeps before chaotic drift, with no discrete mismatch. |
| Probe C: `radial_cutoff = FAIL` | c_identity PASS, c_robust ROBUST, c_assoc PASS, c_equil PASS | 314 archived numbers to 8.9e-15, 39 z-scores exact; pooled 0.21370 +- 0.02754; 95 percent cut shift -0.0315 (z -3.55) / -0.0259 (z -4.55), robust median abs z 4.41 / 4.80; tail mean Re w 0.80 / 0.70 vs bulk 0.13 / 0.22, pooled tail-minus-bulk 0.576 +- 0.059 (z 9.75); pq_lambda2 z = -3.00 is FINITE-SAMPLE |
| Probe D: independent SU(5) chain | d_phase OPEN (BLOCKED) | Plan frozen before launch: warm-up 600 sweeps (<= 660 core-s) plus 4 x 1170 core-s, expected 4,700-7,800 sweeps, SE about 0.030-0.038 on abs(w). Run 7e7237cb was cancelled at 15 min 08 s in `submitting` (0 core-s). |
| Probe E: procedure, multi-N, strategy | e_freeze PASS, D10 GRADE-NEUTRAL, D11 CLEAN, e_ledger PASS, regrade SAME, su6_cost HIGH, llr_pilot CPU-FEASIBLE | ledger 5,625.930 core-s in 30 rows; decay rate per (N^2 - 1): 0.0437 (N = 3, real sign), 0.0423 (N = 4), 0.0643 (N = 5); central SU(6) abs(w) 0.070, SNR-5 cost 18.8 core-h per start; SU(8) 0.0042, 3.1e4 core-h; SU(6) LLR pilot 17.1 core-h |

Severity tally (`findings.tsv`, 25 rows): 0 CRITICAL, 3 MAJOR (P12, X01, X02), 7 MINOR (P11, P16, X06, X07, X09, X10, X11), 10 VERIFIED_PASS (P01, P02, P04, P05, P06, X03, X04, X05, X08, X13), 5 OPEN (P03, P07, P08, P09, X12).

## Certified

These are exact or rigorous; nothing below depends on sampling.

- The frozen reducers, re-expressed in pure-Init Lean 4.36.0 (`Audit.lean`, 33 theorems, 0 warnings, 0 sorry, no native_decide, axioms {propext}, 6 of 6 mutations rejected). Every label is reachable. Any b_scaling FAIL gives REAL-HMC-INTEGRATION-DEFECT for all other grades. REAL-HMC-INTEGRATION-DEFECT forces strategy (d) for all inputs. The measured grades give AMENDED and (d), and the overall label is stated for every possible Probe D grade.
- Integer facts: radial Ward target 4<S_B> = 18 d = 432 (d = 24), Pfaffian degree 8 d = 192, radial Gamma shape 108, 24P ledger 5,625,930 milli-core-s under its 7,200,000 cap, the b_scaling count 12/24 below 75 percent, and the audit budget 816 + 0 + 1080 <= 9000 core-s.
- Phase scale invariance (analytic): Pf(D(lambda X)) = lambda^192 Pf(D(X)) with lambda > 0, so the phase of a configuration depends only on its angular part. Combined with S_B = r^4 s(Omega) and the Gamma(108) conditional law of S_B, large radius selects small normalized commutator s(Omega). A radius cut is therefore a cut in angular space. This explains why 24P's frozen radial robustness test fails for the phase, and the measured stratification confirms it.
- Volume preservation and time reversibility of leapfrog with Metropolis on abs(Pf) e^{-S_B} give exact detailed balance for any step size (standard HMC theorem). Measured reversibility of 3.8e-12 confirms the implementation meets that premise on the worst trajectories.

## Numerical

### Probe A: kernel and phase anchor

The independent kernel descends from X24I `309b2bb4` and 23H `eaab1194`, byte-identical, with SHA-256 checked. The adaptation to Omega = 0 is by parameter only. It never imports, copies or executes 24P's `kernel/` or `sampler.py`. It reproduces 24P's five fixed cases on macOS and on Spark (Python 3.12.3, NumPy 1.26.4, SciPy 1.11.4, one thread). The signed phase is anchored on the irreducible spin-2 triple. It agrees between a Householder and a Parlett-Reid Pfaffian and between two su(5) bases (kernel A structure constants, kernel B Kronecker adjoint). Pf(D(X^P)) = conj(Pf(D(X))) holds to 0 on all 29 configurations. Twenty-four configurations sampled directly from 24P's chains include the extremal-radius and largest-accepted-jump sweeps of every replay window. They pass every internal tolerance. The SU(5) phase depression from F2 0.3165 to 0.2137 is not a kernel or anchor artefact.

### Probe B: node phase jumps

The selection follows the frozen rule. The two forced targets (near-commuting_2 sweep 248, near-commuting_0 sweep 404) were not reached in exact-match form, because the replays diverged chaotically at sweeps 96 and 22, after tracking to 1e-8. All 24 high-jump trajectories are exact-match replays of 24P's own trajectories. Forward-backward integration is reversible to round-off at every level. On controls, energy errors and endpoints converge as eps^2. On high-jump trajectories, which pass close to Pfaffian zeros (sigma_min/sigma_max down to 5e-4 and angular log-Pf dips up to -7.4), 24P's step (about 0.044) sits outside the asymptotic regime. abs(dH) is large (median 2.0, up to 29), and reaches eps^2 behaviour only between eps/2 and eps/4. The frozen b_scaling rule therefore FAILs. It is labelled REAL-HMC-INTEGRATION-DEFECT under the brief's definition (step-refinement convergence breaks near phase jumps).

Scope of that label: reversibility and volume preservation hold, so the Metropolis step corrects the integration error exactly. The consequences are a lower acceptance on these trajectories (9 of 24 high-jump vs 0.79-0.80 overall) and a node-path diagnostic that is resolution-limited. The maximum node increment drops below its eps value in 24/24 refinements, and the median falls from 2.48 to 1.08 rad. The 6.91 / 6.50 percent node-flag rate measures the integrator's node spacing near Pfaffian zeros, not a sampling bias. This is an inference, and it is not tested by an independent chain because Probe D is blocked.

### Probe C: radial cut and start splitting

Independent replay of all six archives confirms the SHA-256 hashes, each matching one admitted ledger row. It also confirms PCG64 state, position, step and sweep continuity (D11 CLEAN), 4,068 / 3,912 sweeps, tau_max 9.08 / 7.31, B 182 / 147, K 22 / 26, doubled SNR 3.42 / 6.65, radial Ward z (pq 0.82 / -0.11; rw -0.46 / -2.74; radial-sector check only, target 432) and cross-start z (pq_lambda2 -3.002, phase modulus -1.48).

Radius-quantile stratification (pooled production, mean Re w): 0-50 percent 0.019, 50-80 percent 0.275, 80-95 percent 0.498, 95-99 percent 0.713, 99-100 percent 0.901. The commutator ratio S_B/(N r^2)^2 falls monotonically from 0.059 to 0.029 across the same bins. Both starts show the same rise. Removing the top 5 percent therefore removes the sector with phase near 1, and the modulus drops. The shift is robust to block size B, 4B and a 2000-draw bootstrap (median abs z 4.41 / 4.80, ROBUST). The tail is well sampled: 45 and 48 separated excursions, chunk-1 vs chunk-2 tail fraction z -0.97 / -0.19, half-vs-half radius z -0.16 / 0.54, and start-wise tail means agreeing (z 0.95). The diagnosis is PHYSICAL-TAIL-OVERLAP, not EQUILIBRATION-DEFICIT and not ESTIMATOR-ARTIFACT. The power-law radial tail along near-commuting directions is expected from convergence of the D = 10 integrals with only finitely many moments (Austing-Wheater, hep-th/0103159: correlators of degree k < 14). pq_lambda2 z = -3.00 is FINITE-SAMPLE: half drifts 0.88 / 0.39, doubled SE ratios 1.15 / 0.75. Per-bin log abs(Pf) is available only below the 95 percent quantile (231 replayed configurations, angular part 19.3-21.3).

### Probe D: independent chain

The sampler is the audit's own: Omelyan 2MN HMC with uniformly drawn trajectory length, a Metropolis dilatation (so the radial Ward identity is a genuine test), and a Parlett-Reid phase with node monitoring on every second sweep. It differs from 24P in integrator, trajectory law, radial move and Pfaffian algorithm. The plan was frozen before launch. Tracked run `7e7237cb` (commit `2c2201a0`, job `s3`) stayed in `submitting` for 15 min 08 s and was cancelled by the circuit breaker. It never executed and used 0 core-s. Stage 1-2 run `142b2184` also took about 15 min 02 s to leave `submitting`, and two concurrent W26-2 runs were cancelled at 15 min 03 s and 15 min 07 s. The snapshot is the whole repository (249.5 MB gzip; this folder is 1.55 MB). The independent abs(w), Ward 432, cut-shift sign, node-flag rate and Spark c5 are therefore unmeasured. The commit is ready to rerun unchanged.

### Probe E: procedure, scaling, recommendation

- Freeze: `design_gate.json`, `verdict.py` and `test_verdict.py` are byte-identical from `f608a02b` to `99925516`.
- D10, GRADE-NEUTRAL: the pin commit `2c4af4a4` touches only the runner's version check and records, which alone would be CLEAN. The full failed-run-to-retry span (`c16ce671` to `060b7203`) also contains `6d1caa4e`, which changed `sampler.py`, `analysis.py`, `blocked.py` and `storage.py` (checkpoint plumbing). `kernel/`, the tolerances and the frozen files are unchanged, and the retry reran 5/5 fixed cases under the pinned Spark stack.
- D11: CLEAN.
- Ledger: 5,625.930 core-s, which is 1.5628 core-h (PASS).
- Regrade: the independent recomputation of all ten frozen gates equals 24P's grades, and 24P's reducer, restated from its text, returns SU5-MARGINAL.
- Multi-N: the N = 4 to N = 5 jump in -ln abs(w)/(N^2 - 1), from 0.0423 to 0.0643, reproduces. d ln abs(w)/d N^2 steepens from -0.041 (N = 3 to 4) to -0.101 (N = 4 to 5). The N = 3 point is a real sign (d = 8 < 10, so Pf is real), so only N = 4 and 5 test a complex phase. With two complex points, F1, F2 and F3 cannot separate a steepening from noise. The F2 refit misses N = 5 by -3.73 SE, F3 misses it by -4.87 SE, and the N <= 4 F2 prediction was 0.321. The likely cause, an inference: N = 4 is the first N with a complex Pfaffian, and its phase fluctuations are still mild.
- Costs, by the frozen projection: SU(5) 0.72 core-h per start; SU(6) central abs(w) 0.070 and 18.8 core-h per start (HIGH, above 16); SU(8) 0.0042 and 3.1e4 core-h.

## Strategic recommendation for Link 2

The frozen reducer gives **(d) HOLD**, because of the dynamics label.

Concrete conditions to lift the HOLD:

1. Rerun Probe D unchanged (commit `2c2201a0`, 5,340 core-s cap on Spark CPU) once a tracked submission completes in under 15 minutes. That needs a lean snapshot or a host-side cached archive, which is an orchestrator-level fix.
2. Re-tune the SU(5) integrator so that its high-jump trajectories reach the eps^2 regime: step about eps/4 near small-abs(Pf) passages, or an Omelyan or adaptive step. Verify with the frozen b_scaling rule.

If both pass, the measured costs point to (b). Plain reweighting at SU(6) costs 18.8 core-h per start for SNR 5, and SU(8) is out of reach. The matched-precision alternative is an SU(6) LLR / phase-DOS pilot (Langfeld-Lucini-Rago, 1204.3243): 16 wrapped-phase intervals, 2 replicas, 20 Robbins-Monro iterations of 50 sweeps (32,000 sweeps), plus 600 warm-up sweeps per replica, about 17.1 core-h on Spark CPU at one thread. Stop rule: abort if any interval's Robbins-Monro coefficient fails to settle within 20 iterations, or if the reconstructed abs(w) at SU(5) disagrees with the reweighted 0.2137 +- 0.0275 by more than 3 SE. Factorization (Anagnostopoulos-Azuma-Nishimura, 1509.05079) is the alternative. Option (c), a GB10 FP64 micro-benchmark, needs separate Gate i authorization and is not needed for these CPU-scale pilots.

## Compute and procedure

- Spark CPU only, on host 100.76.107.42 (spark-0808, aarch64), always through the tracked runner and with one thread.
- Run `142b2184` (Stages 1-2): 815.2 core-s of process CPU (Stage 1: 185.7 against 1,260; Stage 2: 629.1 against 1,260). Peak RSS 81 MB, load1 2.5-3.2, 14.7-17.0 GB available.
- Run `7e7237cb` (Stage 3): 0 core-s, cancelled.
- Local Stage 4 packaging is logged in `results/cpu_ledger.jsonl`, and the total stays under 9,000 core-s.
- $0 remote spend, no GPU, no Modal, no raw ssh, scp or rsync. Neither `ricfulopdgx` nor `spark-5da5.local` was used, and no Complex Langevin or contour deformation was run.
- No push, PR or paper edit. W26-2 was not touched.

## Honest Open Limits

- Probe D is blocked, so no independent SU(5) phase modulus exists. The AMENDED label comes from that missing grade, not from any measured disagreement with 24P.
- The claim that the node-flag FAIL causes no bias rests on the HMC detailed-balance theorem plus measured reversibility. An independent sampler has not tested it at SU(5).
- b_replay is OPEN: chaotic divergence ended exact tracking after 22-96 sweeps in four windows, so the forced 24P targets at sweeps 248 and 404 could not be re-integrated.
- The a_chain PASS uses the design's reading that the archived 1e-10 tolerance applies to configurations with archived positions. Under the stricter reading, one replayed configuration (1.1e-10 drift) would flip a_chain to FAIL and the overall label to REFUTED, by artifact (X06).
- D10 GRADE-NEUTRAL depends on judging the whole failed-run-to-retry span. The pin commit alone is CLEAN.
- Per-bin abs(Pf) is missing above the 95 percent radius quantile.
- Multi-N rests on one real-sign point and two complex-phase points. The SU(6) and SU(8) projections are extrapolations with unquantified model error.
- 24P's own Lean was not re-run, because the audit executes no 24P code.
- Scope: finite-N Euclidean massless SU(5) method audit. It says nothing about large-N SO(10) breaking, Lorentzian time, dynamical (3+1)D emergence or gravitational consistency. The Ward identity is a radial-sector check only.
