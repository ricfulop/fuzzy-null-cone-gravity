# Wave 18 Track 18D: polarized IKKT SU(3) Monte Carlo of the unprotected ⟨Tr X3²⟩ and ⟨Tr X10²⟩

**One-line verdict.** The acceptance gate passes at all three Ω: Omega = 8 PASS (z = −0.77), Omega = 4.2 PASS (z = −0.10), Omega = 2 PASS (z = +1.75). Two independent samplers agree on every reported observable (max |z_AB| = 1.92). This gives the first unprotected values at combined errors ≤ 2%:

| Ω | ⟨Tr X3²⟩ | ⟨Tr X10²⟩ |
| --- | --- | --- |
| 8 | 18.223 ± 0.017 | 0.2365 ± 0.0010 |
| 4.2 | 4.056 ± 0.048 | 1.702 ± 0.028 |
| 2 | 4.597 ± 0.043 | 12.83 ± 0.17 |

The D29 rule gives the recommendation **PASS**, with two MAJOR caveats. At Ω = 8, the local samplers reach the dominant (3) sector from other starts only rarely: one chain in six did. At Ω = 4.2 the ≤ 2% precision rests on sampler A; sampler B confirms it only at 4–6%.

**Scope (errata 8 and 20).** This is the polarized (mass-deformed) SU(3) model of 2411.18678 v2 at finite N, with Pfaffian-phase reweighting of the exact Euclidean integral. It is not full-phase unpolarized IKKT, and it is not evidence of full gravitational consistency. No regulator of Paper I or Paper II is involved, and none is equated with anything here. Complex Langevin and contour deformations are not used anywhere (D10). All computation is local CPU: 12.04 core-hours of Monte Carlo out of the 48-hour cap, and $0 remote spend.

Every number below comes from `results/results.json` and `track18d_handoff.json`, as printed by `report_tables.py`. The conventions, the gate and every amendment are in `decisions.tsv` (D01–D41), each committed before the data it governs (see `git log 35f67a9..HEAD`).

## Verdict per task

| Task | Verdict | Key numbers |
| --- | --- | --- |
| Task 1: conventions and the Tr φ² map | VERIFIED_PASS | D01–D21 were committed before any Monte Carlo data (d84cc26). At one loop around the spin-1 fuzzy sphere, ⟨Tr φ²⟩ = 9Ω²/32 exactly, with no 1/Ω² term. The 1/Ω² coefficient is 536/35 for both ⟨Tr X3²⟩ and ⟨Tr X10²⟩. Fermion-mass mutations break the cancellation: 20.38, 18.77 and 18.21 instead of 18. |
| Task 2: two independent samplers | PASS, MAJOR caveat (M2) | A is HMC; B is Metropolis-within-Gibbs with exact conditionals. They share no basis, gamma transcription or Pfaffian code. 11 observables per Ω give 33 A–B comparisons, all with \|z_AB\| ≤ 1.92. SU(2) validation: 4 of 4 runs within 1.6σ of the exact localization values. |
| Task 3: acceptance gate | Omega = 8 PASS; Omega = 4.2 PASS; Omega = 2 PASS. MAJOR caveat (M1) at Ω = 8 | 17.987 ± 0.017 against 17.9999999852 (z = −0.77); 2.353 ± 0.075 against 2.36040006537 (z = −0.10); −8.231 ± 0.132 against −8.46128485904 (z = +1.75). |
| Task 4: unprotected observables | PASS: ≤ 2% at Ω = 4.2 and 8, and at Ω = 2 | Rel. errors 0.09% / 0.40% (Ω = 8), 1.19% / 1.62% (4.2), 0.93% / 1.32% (2). ⟨cos θ⟩ = 1.0000, 0.9720 ± 0.0019, 0.9867 ± 0.0019. Against 2611.03807 Fig. 8: \|z\| ≤ 1.74 on all four comparisons. |
| Task 5: budget and error scaling | Stopped by the pre-registered futility rule (D41) at 12.04 core-hours | A errors fall as n^(−1/2). B at Ω = 4.2 falls slower than 1/√chains: 7.98% → 6.61% → 6.39% on Tr X10² for 4 → 8 → 12 chains, so 2% for B there would need about 43 core-hours. N = 4 is CPU-feasible (measured 3.3× per HMC trajectory), so no GPU spec is required and a GPU pre-flight is not justified. |
| Task 6: fallback (N = 6 trivial-sector integral) | Not triggered | The fallback was conditional on the gate failing at every Ω; it passed at every Ω. |

**Severity tally:** CRITICAL 0, MAJOR 2, MINOR 7, VERIFIED_PASS 11, OPEN 4.

## Task 1: conventions and the Tr φ² map

Every convention is in `decisions.tsv`. D01–D21 were committed in d84cc26 before any Monte Carlo data existed. Each amendment from D22 on was committed before the data it governs. None changed after the gate was evaluated: the single `analyze.py` run that evaluated the gate came after D41.

- **Model (D01–D04).** The bosonic action is 2411.18678 v2 Eq. (3.4):
  - S_B = Tr[−¼[X_I,X_J]² + 3Ω²/64 X_iX_i + Ω²/64 X_pX_p + iΩ/3 ε_ijk X_iX_jX_k], with i = 1..3 (SO(3)) and p = 4..10 (SO(7)).
  - The fermion matrix is M = −Σ_I γ̄^I ⊗ ad(X_I) + (iΩ/4) γ̄^123 ⊗ 1. For SU(3) it is 128 × 128.
  - It is identical to 2611.03807 App. F with ω = 3Ω/8.
- **Map (D05).** ⟨Tr φ²⟩ = ⟨Tr X3²⟩ − ⟨Tr X10²⟩ holds exactly.
  - The cross term −2i⟨Tr X3X10⟩ vanishes. A π rotation in the (9,10) plane lies in SO(7) and leaves S_B and Pf M invariant.
  - X10 → −X10 maps Pf M to its complex conjugate. Hence ⟨O⟩ = ⟨O cos θ⟩_pq / ⟨cos θ⟩_pq for X10-even O (D07).
  - Both facts are tested. The Monte Carlo also reports ⟨Tr X3X10 cos θ⟩ as a Ward-type check: |z| ≤ 1.97 everywhere.
- **Analytic check at large Ω (D16; `oneloop.py`, `Track18D.lean`).** The expansion is around the spin-1 fuzzy sphere X_i = (3Ω/8)L_i, on the gauge slice. It includes the Gaussian fluctuations and the bosonic, fermionic and Faddeev–Popov tadpoles.
  - ⟨Tr X10²⟩ = (536/35)/Ω².
  - ⟨Tr X3²⟩ = 9Ω²/32 + (6032/945 + 1688/189)/Ω², and 6032/945 + 1688/189 = 536/35.
  - So ⟨Tr φ²⟩ equals the classical 9Ω²/32 with no 1/Ω² term. This is consistent with X17D's 17.9999999852 at Ω = 8. The 1.5e-8 deviation of that value from 18 is the (1,2)-sector admixture: 1.07e-9 × (4.143 − 18) = −1.5e-8.
  - The cancellation is SUSY-exact. Changing the fermion mass breaks it, giving Tr φ² = 20.38, 18.77 or 18.21 instead of 18 for factors −1, 2 and 0 (tested).
  - The unprotected observables carry the 1/Ω² term; the protected difference does not.
- **Observables (D06).** Primary estimators are symmetrized: ⟨Tr X3²⟩ := (1/3)Σ_i⟨Tr X_i²⟩ and ⟨Tr X10²⟩ := (1/7)Σ_p⟨Tr X_p²⟩, per matrix. The literal single-matrix estimators (X3 and X10 themselves) are reported alongside. They agree: the gate on the literal estimator gives |z| ≤ 1.69.

## Task 2: two independent samplers

The two samplers share only the action definition, the 3 × 3 matrix representation and LAPACK. Each has its own su(3) basis, its own gamma-matrix transcription, its own assembly of M and its own Pfaffian.

| | Sampler A (`ikkt_a.py`, `run_a.py`) | Sampler B (`ikkt_b.py`, `run_b.py`) |
| --- | --- | --- |
| Algorithm | Phase-quenched HMC on e^{−S_B}\|Pf M\|. Omelyan 2MN integrator; trajectory length drawn uniformly from [0.5, 1.5] τ. | Metropolis-within-Gibbs. Each single-matrix proposal is drawn from the exact bosonic conditional Gaussian (pCN form) with memory ρ ∈ {0, 0.5, 0.8, 0.95} and accepted on the \|Pf\| ratio. Each sweep ends with a global SO(3)/SO(7) dilatation move carrying its exact Jacobian. |
| Force or proposal | Exact force ½ Re Tr(M⁻¹∂M) | No gradient anywhere |
| \|Pf\| and phase | \|Pf\| from scipy LU; phase from a Householder tridiagonal Pfaffian | Both from Parlett–Reid elimination |
| su(3) basis and gammas | Gell-Mann/√2; Eq. (A.1) as products | A different orthonormal basis; Eq. (A.1) transcribed as a sign table |
| Settings (D25) | (ε, τ) = (0.10, 1.1), (0.09, 2.1), (0.06, 4.4) at Ω = 8, 4.2, 2. Acceptance 0.98, 0.97, 0.955. | δ = 0.08, 0.35, 0.20; one measurement every 1, 4, 4 sweeps |

**Agreement checks.**

- Before any production run, the two models agree on S_B and on Pf M (modulus and phase) to 1e-10 or better (tested).
- **SU(2) validation (D24).** Here Pf M > 0 and localization gives exact targets. Both samplers reproduce them. Its table is below.
- That validation caught an N-specific bug: B's dilatation Jacobian was hard-coded for SU(3) (D31). It does not affect SU(3). The buggy run is kept in `runs/superseded/`, and a test checks that it shows the bug (W1 off by more than 10σ).
- **Production.** 11 observables per Ω, 33 comparisons in total, all with |z_AB| ≤ 1.92. No comparison is flagged under D12 (flagged means 2 < |z_AB| ≤ 3).

| sampler, Ω | MC ⟨Tr φ²⟩ (SU(2)) | exact | z | W1 z | W2 z |
| --- | --- | --- | --- | --- | --- |
| A, 2 | -4.816 ± 0.365 | -4.48356 | -0.91 | +0.40 | +0.20 |
| B, 2 | -4.260 ± 0.532 | -4.48356 | +0.42 | -0.82 | -0.66 |
| A, 4.2 | -0.161 ± 0.098 | -0.00515 | -1.59 | +1.32 | +1.04 |
| B, 4.2 | -0.225 ± 0.178 | -0.00515 | -1.23 | +0.16 | +0.18 |

**Estimators and errors (D07, D13, D35).**

- Reweighting is ⟨O cos θ⟩ / ⟨cos θ⟩.
- τ_int comes from the Γ method (Wolff, S = 1.5) per chain.
- Quoted errors are pooled-block delete-one jackknife errors across all chains of one sampler at one Ω, with block length ≥ max(50, 20 τ_int).
- When a chain is too short for that block (it is capped at n_chain/8), D35 also forms the delete-one-chain jackknife and quotes the larger of the two errors. This applies to B at Ω = 4.2 and 2, where the chain jackknife is larger by factors of 1.3–1.6.
- Ward identities are monitored throughout (D17):
  - W1 (SUSY): ⟨S_B⟩ + (3Ω²/128)⟨Tr φ²⟩ = 36.
  - W2 (Schwinger–Dyson): ⟨4S4 + 3S3 + 2S2⟩ + ⟨t_m⟩ = 144.

## Task 3: acceptance gate (numerical)

**Gate (D11, pre-registered).** The gate takes the inverse-variance A+B combination of the symmetrized ⟨Tr X3²⟩ − ⟨Tr X10²⟩, phase-reweighted, with τ_int-corrected errors. It passes if the result lies within 2σ of X17D's audited value (X17D `8cdf148`, `inputs/sector_table.tsv`, sha256 in `sources.tsv`). It was evaluated once, after the last pass.

| Ω | X17D target | A | B | A+B combined | z | verdict | z_A | z_B | z literal A / B |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 18.000000 | 17.990 ± 0.019 | 17.966 ± 0.046 | 17.987 ± 0.017 | -0.77 | **PASS** | -0.53 | -0.74 | -1.69 / -0.43 |
| 4.2 | 2.360400 | 2.355 ± 0.078 | 2.332 ± 0.280 | 2.353 ± 0.075 | -0.10 | **PASS** | -0.07 | -0.10 | -0.09 / -0.05 |
| 2 | -8.461285 | -8.218 ± 0.141 | -8.316 ± 0.366 | -8.231 ± 0.132 | +1.75 | **PASS** | +1.72 | +0.40 | +1.12 / +0.21 |

- Omega = 8: PASS (z = −0.77).
- Omega = 4.2: PASS (z = −0.10).
- Omega = 2: PASS (z = +1.75; sampler A alone gives +1.72, B +0.40).

Each sampler passes on its own too: |z_A|, |z_B| ≤ 1.72.

![Gate z-scores](figures/fig2_gate_z.png)

*Figure 2.* z = (MC − localization)/σ at the three SU(3) gate points, filled markers, and at the SU(2) validation points, open markers. The shaded band is |z| ≤ 2. Errors are τ_int-corrected jackknife errors (D13, D35).

### Ω = 8: does the sampler reach and equilibrate in the (3) sector?

X17D's sector weights at Ω = 8 are (3) ≈ 1 − 1.1e-9, (1,2) 1.07e-9 and (1,1,1) 1.8e-13. The production pools (D26) are two chains per sampler started in (3). The gate uses only those. The sector-resolved diagnostics are separate chains started in (1,2) and from the trivial configuration (D14, D26, D32), with no thermalization discarded. Each stored configuration is labelled by gradient flow to its classical basin (D28).

| sampler | start | steps | first measurement in (3) | basin switches | segment estimates (post hoc, D33/D38) |
| --- | --- | --- | --- | --- | --- |
| A | fs12 | 3000 | None | 0 | (1,2): Tr φ² = 4.172 ± 0.017 (n = 2700) |
| A | triv | 3000 | None | 1 | (1,2): Tr φ² = 4.111 ± 0.015 (n = 2700) |
| B | fs12 | 3000 | None | 0 | (1,2): Tr φ² = 4.087 ± 0.057 (n = 2700) |
| B | triv | 3000 | None | 1 | (1,2): Tr φ² = 4.086 ± 0.063 (n = 2685) |
| A | triv | 20000 | 7300 | 2 | (1,2): Tr φ² = 4.154 ± 0.014 (n = 5300); (3): Tr φ² = 18.009 ± 0.013 (n = 12700) |
| B | triv | 20000 | None | 1 | (1,2): Tr φ² = 4.146 ± 0.023 (n = 18000) |

What the diagnostics show:

- **From the trivial start.** Every chain leaves the trivial basin within about 60–350 steps. It does not land in (3); it lands in the (1,2) basin, which is metastable at Ω = 8.
- **Reaching (3).** Only one of the six chains reaches (3): sampler A's 20000-trajectory chain, after about 7300 trajectories (one tunnelling event). It then stays in (3) for the remaining 12700 measurements. Its (3) segment gives Tr φ² = 18.009 ± 0.013, against X17D's 18.0 (z = +0.7). That segment also gives W1 = 35.88 ± 0.09 and W2 = 143.74 ± 0.31.
- **Sampler B** never reaches (3) in 20000 sweeps from the trivial start.

So the evidence splits into three statements:

- **Equilibration in (3).** Shown for both samplers when started there: the production pools, where the gate passes. It is also shown for A after it tunnels in.
- **Reaching (3).** Shown for A once, with a tunnelling time of order 10⁴ trajectories. Not shown for B.
- **No tempering.** Tempering in Ω, which the brief allows, was not used.

This is finding M1 (MAJOR). Post hoc (D33/D38, outside the gate), the metastable (1,2) segments give Tr φ² = 4.09–4.17. That is close to X17D's (1,2)-sector value of 4.143, a sector-resolved comparison localization makes possible. The estimates scatter by more than their individual errors (4.087 to 4.172), so the agreement is approximate.

![Sector-start chains and occupations](figures/fig4_sectors.png)

*Figure 4.* (a) The symmetrized Tr X3² along the Ω = 8 sector-start chains, with no thermalization discarded. The x axis is symlog. The dotted line is the classical (3) value, 18. (b) Phase-reweighted basin occupation of the production pools against X17D's sector weights z_R/Z.

### Occupation against X17D's weights

| Ω | sector | X17D z_R/Z | A | B |
| --- | --- | --- | --- | --- |
| 8 | (3) | 1 | 1.000 | 1.000 |
| 8 | (1,2) | 1.07e-09 | 0.000 | 0.000 |
| 8 | (1,1,1) | 1.791e-13 | 0.000 | 0.000 |
| 4.2 | (3) | 0.5441 | 0.534 | 0.532 |
| 4.2 | (1,2) | 0.3115 | 0.303 | 0.296 |
| 4.2 | (1,1,1) | 0.1445 | 0.163 | 0.172 |
| 2 | (3) | 0.02435 | 0.008 | 0.015 |
| 2 | (1,2) | 0.272 | 0.104 | 0.079 |
| 2 | (1,1,1) | 0.7036 | 0.889 | 0.907 |

- **Ω = 8.** The production pools stay in (3) by construction (fs3 starts, D26). This is consistent with X17D but is not an independent test (M1).
- **Ω = 4.2.** Gradient-flow basin occupations match X17D's sector weights within 0.01–0.03, for both samplers and both start types. This is VERIFIED_PASS (V8). Here the samplers mix between sectors (A: τ_int ≤ 31 trajectories).
- **Ω = 2.** Occupations do not match the weights: (1,1,1) is 0.89 and 0.91 against 0.70, and (1,2) is 0.10 and 0.08 against 0.27. This is MINOR (m2). A basin-of-attraction label is not a localization sector weight. The weight z_R/Z is the contribution of the R saddle to Z, while the label records the classical basin a configuration flows to. The two need not coincide when fluctuations are large compared with the classical barriers, as at Ω = 2 (inference). The gate at Ω = 2 uses ⟨Tr φ²⟩, not occupations, and passes.

## Task 4: the unprotected observables (numerical)

| Ω | observable | A | B | z_AB | combined | rel. err. | one-loop (3) sector | 2611.03807 Fig. 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | ⟨Tr X3²⟩ | 18.226 ± 0.018 | 18.203 ± 0.045 | +0.47 | 18.223 ± 0.017 | 0.09% | 18.239 | — |
| 8 | ⟨Tr X10²⟩ | 0.236 ± 0.001 | 0.237 ± 0.001 | -0.80 | 0.236 ± 0.001 | 0.40% | 0.239 | — |
| 4.2 | ⟨Tr X3²⟩ | 4.056 ± 0.050 | 4.050 ± 0.170 | +0.03 | 4.056 ± 0.048 | 1.19% | 5.829 | 4.080 ± 0.193 (interp.), z = -0.13 |
| 4.2 | ⟨Tr X10²⟩ | 1.701 ± 0.028 | 1.718 ± 0.110 | -0.15 | 1.702 ± 0.028 | 1.62% | 0.868 | 1.533 ± 0.094 (interp.), z = +1.74 |
| 2 | ⟨Tr X3²⟩ | 4.587 ± 0.045 | 4.687 ± 0.137 | -0.69 | 4.597 ± 0.043 | 0.93% | — | 4.634 ± 0.204, z = -0.18 |
| 2 | ⟨Tr X10²⟩ | 12.805 ± 0.181 | 13.002 ± 0.498 | -0.37 | 12.828 ± 0.170 | 1.32% | — | 13.453 ± 0.796, z = -0.77 |

Traces are per matrix and symmetrized over SO(3) and SO(7) (D06). The more precise values at Ω = 8 are ⟨Tr X3²⟩ = 18.2226 ± 0.0168 and ⟨Tr X10²⟩ = 0.23647 ± 0.00095.

- **Precision.** Every combined relative error is ≤ 2%: 0.09% and 0.40% at Ω = 8, 1.19% and 1.62% at 4.2, and 0.93% and 1.32% at 2. Sampler A alone also meets 2% everywhere. Sampler B does not: 4.21% and 6.39% at 4.2, 2.91% and 3.83% at 2 (M2, Task 5).
- **Phase average.** ⟨e^{iθ}⟩_pq = ⟨cos θ⟩_pq + i⟨sin θ⟩_pq. ⟨sin θ⟩ is zero within errors everywhere (|⟨sin θ⟩| ≤ 3.5e-4), as the X10 → −X10 symmetry requires.

| Ω | ⟨cos θ⟩ A | ⟨cos θ⟩ B | combined | frac cos θ < 0 (A / B) |
| --- | --- | --- | --- | --- |
| 8 | 1.0000 | 1.0000 | 1.0000 (deviation < 1e-14) | 0 / 0 |
| 4.2 | 0.9752 ± 0.0026 | 0.9687 ± 0.0027 | 0.9720 ± 0.0019 (z_AB = +1.75) | 0.0124 / 0.0155 |
| 2 | 0.9872 ± 0.0020 | 0.9824 ± 0.0064 | 0.9867 ± 0.0019 (z_AB = +0.71) | 0.0064 / 0.0088 |

  - The sign problem is mild. About 1–1.5% of configurations have cos θ < 0, nearly all with cos θ ≈ −1 (Figure 5).
  - 2611.03807 §10 reports ⟨e^{iθ}⟩ ≈ 0.95 at N = 3. Its worst point is ω ≈ 1.125–1.3125, that is Ω = 8ω/3 ≈ 3.0–3.5, which is not one of the Ω here. The values here, 0.97–0.99 at Ω = 2 and 4.2, are consistent with that minimum lying between them (inference).
- **Comparison with 2611.03807.** It publishes no table of SU(3) values; its Fig. 8 shows plotted points for Ω ≤ 6. Those points were digitized from the embedded raster (D20, `digitize_fig8.py`; digitization uncertainty ±4.4% for X3 and ±5.9% for X10).
  - At Ω = 2 the points are used directly. Both agree: z = −0.18 for X3 and −0.77 for X10.
  - At Ω = 4.2 the values come from log-linear interpolation between the Ω = 4 and 5 points (D30, indicative). Both agree: z = −0.13 and +1.74.
  - At Ω = 8 there is nothing to compare: the figure stops at Ω = 6.
  - These are VERIFIED_PASS within the digitization and interpolation limits (m7).

![Observables against Omega](figures/fig1_observables_vs_omega.png)

*Figure 1.* (a) The unprotected traces from both samplers. Shown with them are the one-loop (3)-sector curves 9Ω²/32 + (536/35)/Ω² for Tr X3² and (536/35)/Ω² for Tr X10², and the digitized 2611.03807 Fig. 8 points. (b) ⟨Tr φ²⟩ from A, B and the gate estimator, against the localization curve from X17D's audited core and the classical fuzzy-sphere value 9Ω²/32. Error bars are mostly smaller than the markers.

### Physical reading: SO(3) and SO(7) block sizes against the fuzzy sphere

The classical fuzzy-sphere saddle X_i = (3Ω/8)L_i gives a per-matrix Tr X3² of 9Ω²/32 for the irreducible (3) sector and 9Ω²/128 for (1,2). The SO(7) block vanishes classically. That is 18, 4.961 and 1.125 for (3) at Ω = 8, 4.2 and 2 (Lean: `classical_omega8`, `classical_omega42`).

- **Ω = 8: a fuzzy sphere with thin transverse fluctuations.**
  - The SO(3) block is ⟨Tr X3²⟩ = 18.223 ± 0.017, the classical 18 plus 1.24%. The excess, 0.223 ± 0.017, matches the one-loop prediction (536/35)/Ω² = 0.239 (z = −0.99).
  - The SO(7) block is ⟨Tr X10²⟩ = 0.2365 ± 0.0010: pure fluctuation, with no classical part. It is 1.2% below the one-loop 0.2393, which is −2.95σ. That is consistent in size with an O(Ω⁻⁴) two-loop term (coefficient about −12, not computed; O3).
  - The ratio of block sizes is SO(3)/SO(7) = 77.
- **Ω = 4.2: a fuzzy sphere for half the measure, inflated by fluctuations.**
  - ⟨Tr X3²⟩ = 4.056 ± 0.048 is 82% of the (3)-sector classical value of 4.961.
  - It exceeds the X17D-weighted classical mixture, 0.544 × 4.961 + 0.311 × 1.240 + 0.144 × 0 = 3.086, by about 0.97.
  - The SO(7) block, 1.702 ± 0.028, is 42% of the SO(3) block. Transverse fluctuations are comparable to the sphere radius.
  - The (3)-sector one-loop values, 5.829 and 0.868, do not describe the mixture. This is expected, since (3) carries only 54% of the weight.
- **Ω = 2: no fuzzy-sphere geometry.**
  - The SO(7) block is larger than the SO(3) block: ⟨Tr X10²⟩/⟨Tr X3²⟩ = 12.83/4.60 = 2.79.
  - The SO(3) block, 4.597 ± 0.043, is 4.1 times the classical (3) value of 1.125, and (3) carries only 2.4% of X17D's weight.
  - The ratio 2.79 is close to the inverse mass-squared ratio m_i²/m_p² = (3Ω²/64)/(Ω²/64) = 3. The block shapes are set by the polarization masses rather than by the Myers term (inference).

In short, the SO(3) block crosses over from mass-dominated to fuzzy-sphere-dominated between Ω = 2 and 8. At Ω = 8 the sphere is classical to 1.2%, and its fluctuations match one loop.

## Task 5: compute budget, error scaling, N = 4 and GPU

**Stopping.** The brief's rule is: stop at 2% or 48 core-hours (D15). D27 extends any (sampler, Ω) group above 2%. D34 adds a futility rule: a group whose projected total to 2% exceeds the remaining budget stops. D34 was fixed before any extension pass and uses error sizes and costs only.

| Pass | Contents |
| --- | --- |
| 1 | All groups |
| 2 | Ω = 8 diagnostics (D32) |
| 3 | A at 4.2 and 2; B at 4.2; B at 2's single doubling (D37) |
| 4 | B at 4.2 (D40) |

After pass 4, B at 4.2 projected 43.2 core-hours to reach 2%, against 33.96 remaining, so it stopped (D41). Production ended at 12.04 core-hours:

| pilots | SU(2) validation | production | sector-start | total |
| --- | --- | --- | --- | --- |
| 0.44 | 0.13 | 10.90 | 0.56 | 12.04 |

Outside the Monte Carlo ledger:

- `analyze.py` used about 0.47 core-hours, mostly gradient-flow basin labels.
- The N = 4 timing probe below used 6.5 CPU-seconds.

**Error scaling with run length** (Figure 3; `error_vs_length` in `results.json`).

- **Sampler A** follows n^(−1/2) within noise.
  - Ω = 4.2, Tr X3²: 2.70% → 1.89% → 1.24% at 16k, 32k and 64k measurements.
  - Ω = 2, Tr X3²: 2.11% → 1.50% → 0.98%.
  - Ω = 8, Tr X3²: 0.27% → 0.19% → 0.14% → 0.10% for 750 to 6000 measurements.
  - τ_int ≤ 31 trajectories at Ω = 4.2 and 2, and ≤ 2.2 at Ω = 8.
- **Sampler B** has τ_int up to 340 measurements (1360 sweeps) at Ω = 4.2 and 181 at Ω = 2. Its quoted (chain-jackknife, D35) errors scale worse than 1/√chains at Ω = 4.2:

  | chains | Tr X3² | Tr X10² |
  | --- | --- | --- |
  | 4 | 5.00% | 7.98% |
  | 8 | 4.26% | 6.61% |
  | 12 | 4.21% | 6.39% |

  1/√chains would give 5.40% on Tr X10² at 12 chains. At Ω = 2, B went from 5.30% / 7.50% (4 chains) to 2.91% / 3.83% (8 chains).
- **Per unit CPU at Ω = 4.2**, A reached 1.24% / 1.67% for 0.98 core-hours; B reached 4.21% / 6.39% for 4.23 core-hours. A is about 50–60 times more efficient there (inference from error² × cost).

![Error scaling](figures/fig3_error_scaling.png)

*Figure 3.* Relative error against the measurements used, taking the first 1/16 … 1 of every chain. The errors use the pooled-block jackknife at the group's fixed block length. For B at Ω = 4.2 and 2, the quoted D35 errors are 1.3–1.6 times larger than the plotted block errors. The grey line has slope −1/2.

**N = 4 and GPU.**

- **Measured cost.** On this machine, with 2 threads at load about 3, one N = 4 HMC trajectory at Ω = 4.2 (ε = 0.09, τ = 2.1) takes 0.115 s, against 0.035 s at N = 3: 3.3 times longer.
  - Acceptance drops from 0.97 to 0.83 at equal ε, so ε must shrink by about 20%. That puts the cost per unit trajectory length at about 4 times N = 3.
  - One N = 4 Gibbs sweep of sampler B costs 4.6 times an N = 3 sweep (0.161 s against 0.035 s).
  - The probe used 30 trajectories and 10 sweeps per N, run in scratch outside the deliverable.
- **Phase.** 2611.03807 reports ⟨e^{iθ}⟩ ≥ 0.86 at N = 4, so the sign problem stays mild.
- **CPU estimate.** Wave 19, at the same targets as here, scaled from the N = 3 costs by the measured factors, assuming τ_int grows by at most 2:

  | Item | Estimate (core-hours) |
  | --- | --- |
  | A at Ω = 4.2, to about 1.3% | 4–8 |
  | A at Ω = 8 | 0.5 |
  | A at Ω = 2 | 11–22 |
  | B at about 6% at Ω = 4.2 | about 20 |
  | Total | about 25–30 at Ω = 4.2 and 8; 36–51 with the bonus Ω = 2 |

- **Conclusion.** N = 4 is decisive (see the recommendation) but CPU-feasible, so the brief's condition for a GPU job spec (Section E, Task 5) is not met. A GPU pre-flight is not justified.
- **Why a GPU would not help.** A 240 × 240 complex LU per molecular-dynamics step is latency-bound on a GPU. A gain needs a batched rewrite, with tens of chains per device sharing batched LU and Pfaffian kernels, which is engineering rather than compute.
- **If the orchestrator wants a GPU variant anyway.**
  - Hardware: 1 × A100 40 GB on demand.
  - Job: a batched-chain port of sampler A (torch, complex128 batched LU), 64 chains at Ω = 4.2 and 8.
  - Runtime and cost: an estimated 2–4 GPU-hours, about $5–15 at $2–4 per hour. This is an estimate, not measured.
  - Metering: per-job wall-clock cap of 6 h and a cost cap of $20.
  - Teardown: delete the instance and volume on exit, and copy the chains back with sha256.
  - Pre-requisites: an audited CPU pre-flight showing that the batched port reproduces the N = 3 gate.
  - Recommendation: not recommended over the CPU route.

## Task 6: fallback

Not triggered. The brief makes the N = 6 trivial-sector integral (z_(1⁶) ≈ 0.036944, two quadratures) conditional on the gate failing at every Ω. The gate passed at every Ω, so no fallback computation was run, and none is claimed.

## Certified results

These are exact and are checked by Lean or by exact rational arithmetic. Nothing in this section is a Monte Carlo statement.

- **`Track18D.lean`.** Pure Init, Lean 4.36.0. 8 theorems, 0 warnings, 0 sorry, no native_decide; `#print axioms` ⊆ {propext, Classical.choice, Quot.sound} (`adjoint_split` uses none). Lean covers exactly these rational identities:
  1. `classical_omega8`: the classical (3)-sector trace (3Ω/8)²(N³ − N)/12 = 18 at N = 3, Ω = 8.
  2. `classical_omega42`: the same equals 3969/800 = 4.96125 at Ω = 21/5. This is X17D's (3)-sector Tr φ².
  3. `oneloop_xp_coefficient`: 64 (3/20 + 5/56) = 536/35. This is the SO(7) one-loop mode sum over the spin-1 and spin-2 parts of the adjoint.
  4. `adjoint_split`: 3 + 5 = 3² − 1.
  5. `oneloop_cancellation`: 6032/945 + 1688/189 = 536/35.
  6. `radial_potential`: the stationary points a = 3Ω/8 and a = Ω/8 of the radial potential and its values there.
  7. `ward_w1`: the algebra combining the scaling and SUSY identities into W1.
  8. `barrier_omega8`: radial barrier height 5 at Ω = 8 for the N = 3 irreducible block.
- **Live mutations.** 5 are recorded in `results/lean_checks.json`, and each breaks compilation:
  - 18 → 19;
  - 536/35 → 537/35;
  - 1688/189 → 1689/189;
  - barrier 5 → 7;
  - W1 normalization 3/128 → 3/64.

  The tests rerun the compile and one mutation live.
- **Outside Lean.** Lean does not cover:
  - the Monte Carlo;
  - the one-loop computation that identified the rationals (`oneloop.py`, floating point exact up to rounding by construction, D16);
  - the Tr φ² map's symmetry argument (tested numerically);
  - any physical statement.

## Numerical results

Every item here is a Monte Carlo or floating-point statement with a statistical error.

- Gate: Omega = 8 PASS, Omega = 4.2 PASS, Omega = 2 PASS (table above).
- Unprotected traces, phase average and the 2611.03807 comparison: Task 4.
- Ward identities, combined z per Ω:

  | Ω | W1 | W2 | ⟨Tr X3X10 cos θ⟩ |
  | --- | --- | --- | --- |
  | 8 | −2.27 | −2.91 | −0.34 |
  | 4.2 | −0.19 | −0.48 | −0.01 |
  | 2 | −2.33 | −1.87 | +0.66 |

  Per sampler, the largest are A at Ω = 8 (W1 −2.57, W2 −2.80) and A and B at Ω = 2 (W1 −1.63 and −1.68). See m1 and O2.
- SU(2) validation: 4 of 4 runs within 1.6σ, Ward identities within 1.4σ.
- Sector-start diagnostics at Ω = 8: Task 3.

## Findings

**CRITICAL.** None.

**MAJOR**

- **M1 (MAJOR): Ω = 8 sector reachability.** The Ω = 8 gate PASS uses chains started in the dominant (3) sector (D26). Of six sector-resolved chains, five never reach (3) within 3000 or 20000 steps. Each settles in the metastable (1,2) basin, whose X17D weight is 1.07e-9.
  - Sampler A tunnels once, after about 7300 trajectories, and then equilibrates in (3): Tr φ² = 18.009 ± 0.013.
  - Sampler B does not reach (3) in 20000 sweeps.
  - The brief's "reaches and equilibrates" is therefore shown for A only, once.
  - An unbiased start-independent Ω = 8 estimate needs tempering in Ω or a sector-exchange move (Wave 19).
- **M2 (MAJOR): the 2% values at Ω = 4.2 rest on one sampler.** Sampler B's errors at Ω = 4.2 are 4.21% / 6.39% after 12 chains. They shrink slower than 1/√chains, and 2% is not reachable within the cap (projected 43 core-hours).
  - The A+B combination therefore carries B at weight (0.048/0.170)² ≈ 8%.
  - The independent-implementation cross-check (erratum 20) confirms A's 4.2 values to within B's 4–6% resolution, not to 2%.

**MINOR**

- **m1 (MINOR): Ward-identity tensions.** None is a pass criterion.
  - Combined W1 at Ω = 2 is −2.33σ. A and B are independently low by the same amount: 35.950 ± 0.031 and 35.945 ± 0.033.
  - Combined W2 at Ω = 8 is −2.91σ. It is driven by sampler A, whose two production chains differ by 2.5σ in Tr φ² (18.033 ± 0.027 against 17.935 ± 0.028).
  - The independent long A chain's (3) segment gives W1 = 35.88 ± 0.09 (−1.3σ) and W2 = 143.74 ± 0.31 (−0.8σ). This points to a fluctuation or modestly underestimated two-chain errors at Ω = 8, not to a bias.
  - If A's Ω = 8 errors were twice as large, no verdict would change: the gate |z| would shrink, and the relative errors stay below 1%.
- **m2 (MINOR): basin occupation at Ω = 2** does not match X17D's weights ((1,1,1) 0.89–0.91 against 0.70). The cause is the label-versus-weight distinction explained in Task 3. The gate at Ω = 2 passes.
- **m3 (MINOR): the Ω = 2 gate passes near its edge,** at z = +1.75 (A alone +1.72). Together with m1 this is a consistent 2σ-level pattern at Ω = 2 that these statistics cannot resolve (O2).
- **m4 (MINOR): Figure 3 plots block-jackknife errors.** For B at Ω = 4.2 and 2 the quoted D35 errors are 1.3–1.6 times larger. The caption says so.
- **m5 (MINOR): sampler B bug, found and fixed.** B's dilatation Jacobian was hard-coded for SU(3). The SU(2) validation found it (W1 = 25.7 against 13.5). It was fixed before any SU(3) production (D31), and a test guards it.
- **m6 (MINOR): the 2611.03807 comparison is limited.** It depends on digitizing a raster figure, and the Ω = 4.2 value is interpolated, so it is indicative only (D20, D30). 2611.03807 gives no table.
- **m7 (MINOR): 36 of 48 core-hours were left unused,** because the pre-registered futility rule (D34, D40, D41) stopped B. B at Ω = 2 would have projected 10.1 core-hours to reach 2%, but D37 had already stopped it after one doubling. The rule was not amended after seeing results.

**VERIFIED_PASS**

- **V1 (VERIFIED_PASS):** gate at Ω = 8, 17.987 ± 0.017 against 17.9999999852 (z = −0.77).
- **V2 (VERIFIED_PASS):** gate at Ω = 4.2, 2.353 ± 0.075 against 2.36040006537 (z = −0.10).
- **V3 (VERIFIED_PASS):** gate at Ω = 2, −8.231 ± 0.132 against −8.46128485904 (z = +1.75).
- **V4 (VERIFIED_PASS):** A–B agreement on all 33 observable comparisons (|z_AB| ≤ 1.92).
- **V5 (VERIFIED_PASS):** SU(2) validation of both samplers against exact localization (4 of 4 within 1.6σ).
- **V6 (VERIFIED_PASS):** unprotected traces ≤ 2% (combined) at Ω = 8 and 4.2, and at the bonus Ω = 2.
- **V7 (VERIFIED_PASS):** exact one-loop cancellation in Tr φ² (Lean bookkeeping), and the MC's Ω = 8 SO(3) excess matches one loop (0.223 ± 0.017 against 0.239).
- **V8 (VERIFIED_PASS):** basin occupation at Ω = 4.2 matches X17D's weights within 0.01–0.03.
- **V9 (VERIFIED_PASS):** phase average ⟨cos θ⟩ ≥ 0.969 with ⟨sin θ⟩ = 0, consistent with 2611.03807's N = 3 statement.
- **V10 (VERIFIED_PASS):** 2611.03807 Fig. 8 agreement at Ω = 2 (direct) and 4.2 (interpolated), |z| ≤ 1.74.
- **V11 (VERIFIED_PASS):** Lean: 8 theorems, 0 warnings, 0 sorry, standard axioms, 5 of 5 live mutations rejected.

**OPEN**

- **O1 (OPEN):** start-independent sector equilibration at Ω = 8 (tempering in Ω or a sector-exchange move). See M1.
- **O2 (OPEN):** whether the 2σ-level Ω = 2 pattern (gate +1.75, combined W1 −2.33) is statistical. Settling it needs roughly 4 times A's Ω = 2 statistics, about 8–11 more core-hours.
- **O3 (OPEN):** the two-loop O(Ω⁻⁴) term in ⟨Tr X10²⟩ at Ω = 8. MC is −2.95σ from one loop, which implies a coefficient of about −12; it is not computed.
- **O4 (OPEN):** N-dependence. Only N = 3 is computed, so nothing here extrapolates to large N.

## Recommendation and Wave 19

**Recommendation (D29 rule): PASS** for the polarized NP Monte Carlo route. The D29 conditions are all met:

- the gate passes at every Ω;
- no |z_AB| exceeds 3;
- SU(2) validation is within 3σ for both samplers;
- the combined relative error is ≤ 2% on both traces at Ω = 4.2 and 8.

This recommendation carries M1 and M2: the Ω = 8 sector reachability is shown once and for A only, and B confirms the Ω = 4.2 values at 4–6%, not 2%. KILL or PIVOT is the orchestrator's decision. Nothing here argues for a kill.

**The single most decisive Wave 19 NP computation** is the SU(4) polarized Monte Carlo at Ω = 4.2 and 8, gated on X17D's audited N = 4 values: 10.7867059753 and 45 (and −12.0364472851 at Ω = 2 as a bonus).

- **What it decides.** Whether the unprotected-trace route survives the first step in N. That covers the phase average (2611.03807: ≥ 0.86), the cost growth (measured 3.3–4.6 times per update), and sector mixing with five sectors at Ω = 4.2 (X17D: (4) 0.844, (1,3) 0.099, (1,1,2) 0.031, (2,2) 0.017, (1,1,1,1) 0.009).
- **What it gives.** The first N-trend of ⟨Tr X3²⟩ and ⟨Tr X10²⟩ against the fuzzy-sphere classical values. A pass at N = 4 opens N = 5–6; a gate failure at N = 4 limits the route to N = 3.
- **How to run it.** Sampler A as here, plus a B made tempering-capable (replica exchange in Ω between 4.2 and 8). That closes O1 in the same wave.
- **Cost.** About 25–30 local CPU core-hours at Ω = 4.2 and 8 (36–51 with Ω = 2), $0. A GPU pre-flight is not justified (Task 5).

## Reproduce

```
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python reproduce.py                 # Lean checks, analysis (about 30 min, mostly basin flows), figures, handoff
python report_tables.py             # the tables quoted in this report
python -m pytest -p no:cacheprovider -W error -v test_track18d.py
python reproduce.py --rerun         # also re-runs any missing chain from runs/manifest.json (about 11 core-hours)
```

The chains are stored in `runs/` (50 chain files, 67 MB in total, plus one superseded run in `runs/superseded/`); seeds and settings are in `runs/manifest.json`. Every launch, exit and lossless re-encoding is in `logs/production_log.txt`. Handoff files for other tracks:

- `track18d_handoff.json`: the gate, the unprotected values, phase, agreement, Ward, validation, Ω = 8 sector-start results, CPU, Lean status, and the recommendation with its rule. It includes the sha256 of `results.json` and `lean_checks.json`.
- `results/results.json`: every quoted number.
- This report.

## Honest Open Limits

- **Statistical, not certified.** Every Monte Carlo number here is statistical. The gate is a 2σ test at three Ω values, not a proof that the samplers are exact. A 2σ pass leaves room for biases of order the quoted error; at Ω = 2 the central value sits 1.75σ from the target.
- **Ω = 8 start dependence.** The production pools were started in the dominant (3) sector. Start-independent equilibration across sectors at Ω = 8 is not demonstrated: one tunnelling event for A and none for B (M1, O1). A sampler started elsewhere would sit in the metastable (1,2) basin for more than 10⁴ steps and return Tr φ² ≈ 4.1 instead of 18.
- **Independence of the cross-check at Ω = 4.2.** It is limited to sampler B's 4–6% resolution (M2). The ≤ 2% values there are effectively sampler A's.
- **Error bars at Ω = 8** come from two production chains per sampler. A's two chains differ by 2.5σ. A factor-2 underestimate would change no verdict, but it cannot be excluded (m1).
- **Ward tensions.** The W1 tension at Ω = 2 (−2.3σ, both samplers) and the W2 tension at Ω = 8 (−2.9σ, A) are unresolved (O2).
- **Basin labels** are classical gradient-flow basins, not localization sector weights. They match X17D at Ω = 4.2 and do not at Ω = 2 (m2). Occupation is therefore not a test of localization at strong coupling.
- **Literature comparison.** 2611.03807 publishes no numbers for these observables, only a raster figure. The comparison rests on digitization, and at Ω = 4.2 on interpolation (m6).
- **Large-Ω check.** The one-loop expansion is checked only at leading order. The −2.95σ residual in ⟨Tr X10²⟩ at Ω = 8 is attributed to a two-loop term that was not computed (O3).
- **N.** Only N = 3 is computed. Nothing here says anything about large N or the continuum (O4). The N = 4 cost estimate scales measured per-update timings; τ_int at N = 4 is unknown.
- **Unused budget.** The futility rule left 36 of 48 core-hours unused (m7). B at Ω = 2 could have reached 2%, but the frozen rule had stopped it.
- **Scope.** This is the polarized, mass-deformed model at finite N. It is not full-phase unpolarized IKKT, it is not evidence of full gravitational consistency, and it equates no Paper I or Paper II regulator with anything (errata 8 and 20).
- **What Lean covers.** Lean covers only the eight rational identities listed under Certified results. It does not cover the Monte Carlo, the one-loop computation itself, or any physical claim.
