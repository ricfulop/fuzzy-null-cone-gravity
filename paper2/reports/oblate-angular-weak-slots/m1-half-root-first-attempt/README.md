# m=1 half-root arithmetic attempt: wall-time stop

Status: incomplete diagnostic, not a probe pass. Run `6ad7b501-2acb-46e8-a2a2-b118b07b2565` used source `bd192f1f2ceb9a44f27f5dcddf3f546095bdcf87` in `m1-half-root-arithmetic-probe` mode. The original log, partials and seven executed sources are preserved byte-for-byte. No runtime environment or credential records are included.

The local supervisor stopped the child at 300.243665416 seconds under the unchanged 300-second cap. Child return code was 143, stop reason `wall_budget`. Peak sampled process-group RSS was 539754496 bytes (514.75 MiB), well below the 2-GiB sampled threshold. The intermediate permission-error cleanup probe retained visible members; final disposition was empty, and an independent later process-table check found no members of group 59994. No scientific assertion traceback was found.

## Completed evidence and unfinished pair

All three control batches completed, including the m=1 helper's six known-coefficient positives, two exact-nonzero controls and eleven typed rejections. Eleven actual-profile jets passed all 473 exact component identities in 5.208758375 seconds. The fixed slice was L=2, m=1, r=3/2, epsilon=1/4, left C_polar ell=2 row 8, families 0/0, with ten required right columns.

Nine saved pair partials (right indices 0 through 8) passed exact raw-minus-compact density equality, all raw/compact 24/48/96 quadrature comparisons and the unchanged 2e-10 refinement gate. Raw and compact numerical values reproduce exactly in those partials. Each has a nonzero exact density expression witness; this does not imply a nonzero angular integral. Maximum saved scaled refinement difference was 1.4453993557594913e-12. The checkpoint after pair 8 was at 280.975865875 checker seconds.

Right index 9 started both independent density constructions and raw 24-point normalization. Raw `expand_split` finished in 6.92922483291477 seconds; the stop occurred in raw `cancel_qq_root_guard`. No pair 9 partial or final result JSON was written, and no final pass metric was emitted. These nine partials do not establish the complete ten-pair probe.

## Measured cost and interpretation

Across the nine completed pairs, raw quadrature ladders took 172.045729628 seconds, compact ladders 8.484358331 seconds, and the additional exact raw-density-difference cancellations 94.272579331 seconds. Pair8 alone took 112.79302199999802 seconds, including 39.17754062497988 seconds for its final exact difference. The 1-minute stall flag during that difference was reviewed and kept under the existing cap; that identity subsequently completed before the later right 9 timeout. Shared-process timings retain SymPy caching caveats and are not a controlled speedup benchmark.

The evidence indicates a symbolic CPU-time bottleneck, not exhaustion of the sampled memory budget. The component helper passed its declared identities; the full scalar row remains unfinished. Any retry must preserve actual-profile differentiation before substitution, independent raw and compact densities, strict final rational/endpoint guards and exact equality obligations.

## Scope and provenance

This is a row arithmetic diagnostic for the original metric-coefficient Galerkin regulator. It computes no angular slot matrix, complete profile block, actual real-field oracle, snapshot, six-case export, radial operator/domain, finite K/E/D, kernel preservation, spectrum, seed or nonlinear theorem. It does not concern the distinct reduction-first Gaunt candidate.

Standing approval uses the literal instruction “you dont need to ask me for approval till 10am”, ref `msg_908bb84e`, with cutoff 2026-11-28T15:00:00Z / 10:00 America/New_York. The UI can expand that ref to the following assistant reply; the literal user instruction is authoritative. Failed-run records and the preparation archive remain unchanged by any later retry.

`manifest.json` authenticates every payload below it; it intentionally does not hash itself. `archive-status.json` records reconciled facts, and `timing-events.json` transcribes the raw SUBSTAGE records with line numbers. The repo archive and durable artifact are byte-identical.
