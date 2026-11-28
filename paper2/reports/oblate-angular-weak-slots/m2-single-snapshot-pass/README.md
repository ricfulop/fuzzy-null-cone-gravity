# Accepted m=2, r=3/2 angular snapshot

Run `ec785ffe-7794-4501-a558-2e3dbae6a05a` from frozen source `ee640a8711ef20ac7a30facd27416b4e6a1fd7a8` passed the single `m2-single-snapshot-probe`. This is one original metric-coefficient Galerkin angular snapshot at L=2, m=2, r=3/2, epsilon=1/4. It is separate from the reduction-first Gaunt candidate.

The [complete case](m2-single-snapshot-m2-r3_2.json) contains the four potential/lapse density/radial-flux families, each with derivative slots 00/01/10/11. There are 336 complex entries: potential matrices are 6x6, lapse matrices 1x6. Corresponding positive-sine real matrices are 12x12 and 2x12, with convention [[Re H, Im H],[-Im H, Re H]]. The formal slot map is P=11, Q=01, R=10, S=00. No uncomputed entry is supplied by symmetry mirroring.

## Checks and numerical result

All three control batches, 16 slot matrices, 16 pointwise phase family pairs and 16 reconstruction checks completed. There are 516 exact synthetic-slot component equalities and 1,212 independent actual-profile component equalities (1,036 per-column plus 176 dense), for 1,728 total. Synthetic value/derivative jets are differentiated before exact radial substitution and rational component compaction; the 516 identities precede unchanged weak contractions. Lapse harmonics are not compacted. The independently built actual-profile phase core still checks 336 complex contributions, 64 pointwise real-channel identities and 64 zero-imaginary identities, with 16 complex and 64 real 24/48/96 quadrature ladders. All 16 phase partials reproduce the separately accepted `dad3db0d-37f6-4550-8a96-94f545efeb43` quantities after timing fields are removed.

The largest scaled 48/96 refinement indicator is **1.3830901868516384e-14**, and the largest scaled raw-slot reconstruction error is **3.516264533028271e-16**, both below the unchanged 2e-10 gates. All three potential-Hermiticity residuals, all four structural flux-zero residuals and all four integrated phase-matrix residuals are recorded as numerical zero. These matrix residuals are numerical checks, distinct from the exact component and pointwise identities. Eight of sixteen slot absolute-error nonincrease flags are false at small floating-point differences; those diagnostic flags are retained and are not the acceptance gate. Refinement differences are empirical indicators, not certified quadrature error bounds.

The actual imaginary-function witness remains nonzero and odd in x in potential density, family (0,0), channel (0,1); its 96-node integral is approximately -8.33e-16. The wrong-sign control is exact and pointwise, so angular parity cancellation cannot hide it. The witness is not a nonzero integrated matrix entry.

## Timing and resources

Case construction: 144.380720333895 s. Aggregate construction: 144.389623458963 s. Checker export: 144.398351874901 s. Supervisor: 145.654526750091 s. Peak sampled group RSS: 229,801,984 bytes (219.156 MiB), across 492 samples. Both the 300-second wall cap and sampled 2-GiB budget were respected. The memory budget is not a hard operating-system limit. Terminal cleanup and a separate process-table read both found the process group empty.

Synthetic component compaction plus its 516 equalities took 2.380858041 s; symbolic slot construction including compaction took 2.710785459 s. Slot family evaluation took 25.382257542 s for potential density, 0.521149750 s for lapse density, 3.165706375 s for potential flux and 0.117546416 s for lapse flux. The nested actual-profile phase core took 112.146305167116 s. These are observed one-process timings, not a controlled performance benchmark.

The first attempt `6cd93770-95f4-4e9e-ae25-19c52d3bd0d4` from `a577b1e49f98e33a74921fb7fd1e1c519cc87891` stopped at 300 seconds before any complete slot family was saved. Its archive `5d0685e68447ca22f210a03addace7c3e04e74d3` is preserved. The successful retry reused no failed partial. The repair changed the synthetic component representation and reporting; physics modules, scalar guards, grids, tolerances, wrapper and resource limits stayed unchanged.

## Evidence and provenance

The [aggregate](m2-single-snapshot-checks.json), [execution record](execution.json), [archive audit](archive-status.json), [raw log](verification.log), [timing events](timing-events.json) and [manifest](manifest.json) accompany all 16 per-slot, four family and 16 phase partials. The 42 original runtime files are byte copies; six executed source files are copied under sources/ and match the isolated run and Git blobs. There are 52 payloads plus manifest.json. Per-slot and phase partials retain their diagnostic-only scope; the final case and aggregate establish the completed snapshot.

Independent raw-result audit: `msg_d537c567`; author interpretation: `msg_475cf60c`; source review: `msg_7faf22d9`; preparation authentication: `msg_5e579dad`. The literal standing approval was “you dont need to ask me for approval till 10am”, with cutoff 2026-11-28T15:00:00Z / 10:00 America/New_York. The stored reference msg_908bb84e may expand to a following assistant response; the literal quote and deadline are preserved. No environment or credential records are included.

## Limits

This accepts one m=2,r=3/2 snapshot. It does not accept m=2,r=2, either m=1 snapshot, a complete six-snapshot invocation, radial interpolation/projection or an operator, a physical endpoint domain, finite K/E/D, kernel preservation, rank or spectrum, an admissible seed, nonlinear consistency, or equivalence with the distinct reduction-first regulator. The two earlier m=0 snapshots and the separate m=1 arithmetic row remain separate evidence. Journal submission remains held pending a justified joint story.
