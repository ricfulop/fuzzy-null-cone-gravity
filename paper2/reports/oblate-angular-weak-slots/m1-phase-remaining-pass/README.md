# Accepted remaining three m=1 phase-family pairs

Run `61d3c897-8e47-43a8-a690-2ebcb004dc4c` from frozen source `23a6a61901e5a7b0b6d4d9a9f5e1311c69268de9` passed `m1-half-root-phase-remaining-probe`. At L=2,m=1,r=3/2,epsilon=1/4, it checks exactly profile-family pairs (0,1),(1,0),(1,1), all ten spatial columns and both lapse rows in the original metric-coefficient Galerkin regulator. This is an actual-field phase diagnostic; it writes no angular snapshot.

## Verified results

All three control batches and twelve block/family pairs completed. Each pair covers potential density, potential radial flux, lapse density and lapse radial flux. The [aggregate](m1-half-root-phase-remaining-checks.json) embeds the twelve original partial records exactly.

The component proof is 1728 per-column plus 176 independently dense half-root equalities, followed by 176 dense Gaussian-denominator rewrite equalities: 2080 in total. Profile-weighted fields are differentiated before exact r,epsilon substitution. Per-column complex and independently dense real fields stay separate; the denominator rewrite applies only to the dense arm. All 720 complex contributions pass the existing strict final scalar guard. Four exact phases 1,i,-1,-i produce 48 pointwise positive-sine identities and 48 real-channel zero-imaginary proofs, with 12 complex and 48 real 24/48/96 quadrature ladders.

The maximum scaled 48/96 refinement indicator is **5.135891711915974e-13**, below the unchanged 2e-10 gate. All twelve integrated realification matrices have numerical zero residual. The root archive audit replays all sixty stored ladder diagnostics and all twelve matrices at all three orders using only standard-library arithmetic. 60 of sixty ladders have a larger 48/96 absolute difference than 24/48; the tiny differences remain recorded and are not separate pass conditions. Refinement is a numerical indicator, not a certified error bound.

The required imaginary-function witness is potential density, family(0,1), channel(0,1), with exact value `961321103543/8339760000` at x=0 and saved order-96 integral 5.725610772562459. The opposite sign fails the exact pointwise comparison. The witness has mixed parity and a nonzero integral; it is not the nearly-zero-integral odd witness from the m2 check.

## Relation to the separately accepted parent

The [family coverage record](family-coverage.json) identifies both original runs and their distinct archives. Family(0,0) belongs to run `35dbcde3-458c-4104-a278-03f4232110ac`, source `acdc32f9e912c8c03e1ae3959b3bb0a646950116`, archive `6079bb629aa3d2082c283068921b4e12e2a5ba78`. This new run does not recompute or import that result. The union covers all four declared family pairs at the same fixed m1,r3/2 point: 960 complex terms, 64 pointwise identities, 64 reality checks and 80 ladders across two runs. Component check executions overlap between runs and must not be called 3120 unique components.

Every pre-existing scientific function/class AST, including the accepted family00 verifier, is unchanged; only the CLI dispatches change alongside the new sibling verifier. The common control results and profile-span determinants agree exactly with the parent. Both per-run results correctly retain `full_m1_phase_performed=false`: neither invocation alone checked all four pairs. Neither the union nor either run supplies raw derivative slots, synthetic-slot compaction, reconstruction or a snapshot.

## Resources and review flag

Result construction took 265.371394250076 s, checker export 265.376485374989 s, and supervision 266.839861124987 s. Peak sampled process-group RSS was 228,360,192 bytes (217.781 MiB), across 904 samples. The half-root checks took 33.725932958 s, the dense Gaussian rewrite/equalities 17.378602125 s, and the twelve block calculations 212.480268209 s. These are one-process timings, not a controlled benchmark or a promise for a snapshot.

The unchanged local 300-second cap and sampled 2-GiB threshold were respected. Sampling is not an OS hard memory limit. Exit was 0, with no stop reason; final cleanup and an independent process-table check found the group empty.

Review flag `fd57cdf09` concerned a minute without a completed block counter. The cited raw lines458-463 show a completed 7.30-second real-channel normalization followed by the next channel. Subsequent evidence reaches all twelve blocks and final export. Root settled the flag as kept after reading the raw log and terminal records. Future launches should expose real substage progress; the frozen source was not altered. The stale checkpoint describes the last saved block and is superseded by [execution.json](execution.json). A generated watcher sentence about training was unrelated to this diagnostic and is not scientific evidence.

## Archive and limits

The manifest covers 29 payloads: seventeen original runtime files, seven executed source copies, full raw log, parsed timing/arithmetic replay, derived archive status, family coverage and this README. All original runtime files and the raw log are byte-preserved. The source copies match the isolated run and frozen Git blobs. The durable package has identical payloads and uses only internal links. No environment or credential records are included.

The literal standing approval was “you dont need to ask me for approval till 10am”, ending 2026-11-28T15:00:00Z / 10:00 America/New_York. The stored msg_908bb84e can render as the following assistant reply, so the literal quote and deadline are retained separately.

Four of six declared angular snapshots remain accepted: both m0 and both m2 radii. Both m1 snapshots, m1 phase coverage at r=2, raw-slot reconstruction, a single six-case export, radial projection, physical endpoint domains, finite K/E/D assembly, kernel/rank/spectrum, admissible nonlinear seeds and nonlinear consistency remain unestablished here. Earlier archives are unchanged. This original-regulator result does not test or identify the distinct reduction-first Gaunt candidate.
