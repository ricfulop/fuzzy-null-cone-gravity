# Accepted one-family m=1 half-root phase diagnostic

Run `35dbcde3-458c-4104-a278-03f4232110ac` from frozen source `acdc32f9e912c8c03e1ae3959b3bb0a646950116` passed `m1-half-root-phase-pair-probe`. The fixed slice is L=2,m=1,r=3/2,epsilon=1/4,lf=rf=0, with all ten spatial columns and both lapse rows. This checks one profile-family pair in the original metric-coefficient Galerkin regulator. It is not an angular snapshot or a full m1 phase result.

## What passed

All three control batches and all four potential/lapse density and radial-flux blocks completed. Component identities comprise 864 per-column plus 88 independently dense half-root checks (952 original), followed by 88 additional dense Gaussian-denominator rewrite checks, totaling 1040. Both actual-profile arms differentiate before exact fixed-radius substitution. The real arm uses independently dense fields; the complex arm uses per-column fields. The rewrite changes representation only and leaves the final scalar regularity guard unchanged.

The four blocks contain 240 individually guarded complex terms (100,100,20,20), sixteen exact positive-sine pointwise identities, sixteen exact zero-imaginary proofs, four complex and sixteen real 24/48/96 quadrature ladders. The exact phases are 1,i,-1,-i, equivalent to four uniform azimuthal nodes at m=1. The [aggregate](m1-half-root-phase-pair-checks.json) embeds all four byte-preserved block partials.

Maximum scaled 48/96 refinement was **2.461364445593972e-13**, below the unchanged 2e-10 gate. All four integrated realification-matrix errors were numerical zero; these are distinct from the exact pointwise identities. Root recomputed all twenty saved refinement diagnostics and all four realification matrices using standard-library arithmetic. 18 of twenty ladders have a larger 48/96 absolute difference than 24/48; these roundoff-scale diagnostics are preserved, not separate acceptance gates. Refinement indicators are not certified error bounds.

The required nonzero imaginary-function witness is potential density, family(0,0), channel(0,1). Its exact value at x=0 is `19583985537449/198486288000`, and its saved order-96 integral is 4.3683297457481185. This witness has mixed parity; it should not be described as the odd, nearly-zero-integral witness from m2. The wrong-sign comparison fails exactly on the same pointwise function.

## Repair and resources

The [first attempt](../m1-phase-pair-first-attempt/README.md) is unchanged. It stopped with a scalar-splitting exception before its first real channel completed. The retry rationalizes Gaussian coefficients only in the dense real arm, cancels each QQ(x) real/imaginary channel separately, and adds 88 exact equalities before realification. The complex path, half-root helper, physics, final scalar splitter, numerical tolerances and resource limits are unchanged. No failed partial result was reused.

Result construction took 95.494724625023 s, checker export 95.498385250103 s, and supervision 96.874606000027 s. Peak sampled process-group RSS was 215,072,768 bytes (205.109 MiB), across 329 samples. The original half-root checks took 17.409729084 s and the new dense rewrite/equality checks 8.537187875 s. The four blocks together took 68.244843209 s; potential density dominated at 57.047556584 s. These are one-process timings, not a controlled benchmark or a promise for other family pairs.

The unchanged 300-second wall cap and sampled 2-GiB threshold were respected. RSS is not an OS hard limit. The supervisor recorded exit0 with no stop reason, and both final cleanup and an independent process-table check found the group empty.

## Provenance and scope

The manifest covers twenty payloads: nine original runtime files, seven executed sources, the full raw log, parsed timing events, derived archive status and this README. All source copies match the isolated run and frozen Git blobs. No environment or credential records are included. The literal standing approval was “you dont need to ask me for approval till 10am”, ending 2026-11-28T15:00:00Z / 10:00 America/New_York; the stored msg_908bb84e can expand to the following assistant reply, so the quote and deadline remain separate.

Only family pair(0,0) at m1,r3/2 is accepted. The other three family pairs, full m1 phase coverage, raw slots, synthetic-slot compaction, slot reconstruction, both m1 snapshots, a single six-case export, radial/domain/operator assembly, finite K/E/D, kernel/rank/spectrum and nonlinear consistency remain unestablished by this run. The separate m0/m2 snapshot archives retain their scope. This result does not test or identify the distinct reduction-first Gaunt regulator.
