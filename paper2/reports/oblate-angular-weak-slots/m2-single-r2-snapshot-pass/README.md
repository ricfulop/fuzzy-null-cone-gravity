# Accepted m=2, r=2 angular snapshot

Run `dffa852b-84c3-40f3-a6ef-bd29e7882e8b` from frozen source `46df61279bab5b6b70952d2e08d961cb3d7f80eb` passed `m2-single-r2-snapshot-probe`. This is the second declared radius of the original metric-coefficient Galerkin angular diagnostic: L=2, m=2, r=2, epsilon=1/4. The distinct reduction-first Gaunt candidate is outside this calculation.

The [case](m2-single-snapshot-m2-r2.json) and [aggregate](m2-single-r2-snapshot-checks.json) contain one completed snapshot. All four potential/lapse density and radial-flux families contain all four derivative slots, 00/01/10/11: 16 matrices and 336 complex entries. Potential matrices are 6x6 and lapse matrices 1x6; their positive-sine realifications are 12x12 and 2x12. The convention is [[Re H, Im H],[-Im H, Re H]], with P=11, Q=01, R=10, S=00. Entries are evaluated without symmetry mirroring.

## Accepted checks

All three controls, 16 slot matrices, 16 phase family pairs and 16 reconstruction comparisons passed. Exact component checks split into 516 synthetic-slot identities and 1212 actual-profile identities (1036 per-column and 176 independently dense), totaling 1728. Synthetic spatial components are compacted over QQ(i)(x) after differentiation and exact radial substitution; lapse harmonics are unchanged. The independent phase arm guards 336 complex contributions, 64 pointwise realification identities and 64 zero-imaginary identities. It evaluates 16 complex and 64 real quadrature ladders at orders 24/48/96.

Maximum scaled 48/96 refinement: **2.7033930649622562e-14**. Maximum scaled reconstruction error: **3.8362162264971965e-16**. Both are below the unchanged 2e-10 gates. All three potential-Hermiticity residuals, four structural flux-zero residuals and four integrated phase-matrix residuals are numerical zero. These numerical residuals are distinct from the exact component and pointwise proofs. Twelve of sixteen absolute-error nonincrease flags are false at small floating-point differences; these are retained diagnostic metadata, not the acceptance gate. Refinement indicators are not certified error bounds. Family-partial maximum-refinement fields accumulate the maximum seen so far; individual slot fields retain their own values.

The actual imaginary-function witness is nonzero and odd in x in potential density, family (0,0), channel (0,1). Its order-96 integral is approximately 1.17e-14. The same pointwise function rejects the wrong sine sign exactly, so angular cancellation cannot hide the sign error. The witness is not a claim of a nonzero integrated imaginary entry.

## Radius comparison

The first-radius archive remains unchanged. Both runs have identical label/layout conventions, but twelve of sixteen full raw slot matrices differ between r=3/2 and r=2; the four equal matrices are the structural-zero flux slots 10 and 11. All sixteen direct phase values and the profile vectors differ. The [audit](archive-status.json) records per-slot matrix differences. These separate calculations establish two fixed-radius snapshots; they do not construct radial coefficient functions or prove radial convergence.

## Resources and provenance

Case construction: 149.965081959032 s. Aggregate construction: 149.973819958977 s. Checker export: 149.982977499953 s. Supervisor: 152.070515916916 s. Peak sampled group RSS: 221,249,536 bytes (211.000 MiB), across 513 samples. The 300-second wall cap and sampled 2-GiB threshold were respected. The RSS threshold is not an operating-system hard limit. Final cleanup and an independent process-table check found the process group empty.

Slot family evaluation took 26.386854083 s for potential density, 0.559629375 s for lapse density, 3.719703375 s for potential flux and 0.160938667 s for lapse flux. The phase core took 115.473455999978 s. These are observed one-process timings, not a controlled benchmark.

The [execution record](execution.json), [raw log](verification.log), [timing events](timing-events.json) and [manifest](manifest.json) accompany all 42 byte-preserved runtime files and six executed source copies. The archive contains 52 payloads plus manifest.json. Source copies match the isolated run and frozen Git blobs. Per-slot files remain incomplete-family diagnostics; the sixteen nested phase partials retain phase-only metadata and r=2. Only the completed case and aggregate establish the snapshot.

Independent raw-result review: `msg_43acfccb`. Final source review: `msg_2e275270`. Preparation authentication: `msg_e6b3eb41`. The standing approval quote was “you dont need to ask me for approval till 10am”, with cutoff 2026-11-28T15:00:00Z / 10:00 America/New_York. The reference msg_908bb84e may expand to the following assistant response; the literal quote and deadline are preserved. No environment or credential records are included.

## Limits

This accepts only m=2,r=2. With the separate first-radius run, both declared m=2 radii now pass, as do the earlier m=0 radii. Both m=1 snapshots remain pending. No single six-case export, radial interpolation/projection/operator, endpoint domain, finite K/E/D, kernel preservation, rank/spectrum, admissible seed, nonlinear consistency, or equivalence of the papers' distinct regulators follows. Journal submission remains held pending a justified joint story.
