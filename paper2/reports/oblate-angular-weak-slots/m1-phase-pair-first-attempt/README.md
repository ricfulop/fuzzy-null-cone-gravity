# Failed one-family m=1 real-field phase diagnostic

Run `7343c19b-b063-4dbb-be14-d2981beead40` from source `0de65c8d5617cd12d205ca5a7019e16dc06e57db` exited 1 after 61.588439916959 seconds. This was a `RegularityError` in the first potential-density dense real channel, before any phase identity comparison. Neither the 300-second wall cap nor the sampled 2-GiB memory threshold stopped the run. Peak sampled process-group RSS was 199,786,496 bytes (190.531 MiB), across 208 samples. Final cleanup and a later independent process-table check found the group empty.

## Completed work and limits

All three controls completed. The run established 864 per-column and 88 independently dense half-root component equalities, totaling 952. The complex potential-density arm completed all 100 individually guarded pair terms and normalized their sum. Reaching the first real channel implies the first complex 24/48/96 ladder returned through its gate, but no values or refinement numbers from that ladder were saved. This control-flow inference is not a saved numerical result.

The first real channel, potential density at family (0,0) and cosine/cosine channel (0,0), entered `normalized_scalar_parts` and raised `RegularityError: nonlinear I residual after split`. The full traceback and unabridged expression are retained in [verification.log](verification.log), lines 332–342. It did not reach final scalar regularity certification for that real channel, a pointwise cross-product identity, reality proof, or the actual imaginary-function wrong-sign test. The initial manufactured sign control did pass, but is a separate control.

No complete block, block partial, aggregate checker result, snapshot or success signal was written. The runtime contains exactly four base records. The reported zero refinement indicator is initialization and is unmeasured. The checkpoint retains the earlier manufactured-control payload with status `running`; the terminal execution record supersedes it.

## Diagnosis

The traceback includes reciprocal expressions with complex polynomial denominators. Source inspection shows the scalar splitter uses `expand` followed by syntactic `coeff(I,0)` / `coeff(I,1)`. The working diagnosis is a representation mismatch at that split: such coefficient extraction does not generally separate rational expressions containing I in denominators. This is an inference from the expression and source, not a demonstrated correction or a phase pass. A repair must preserve both independently constructed arms, exact scalar identities and final rational denominator guards. This attempt must not be recast as a timeout or an accepted partial phase result.

## Provenance

The [manifest](manifest.json) hashes 15 payloads: four original runtime records, seven executed sources, the exact raw log, parsed timing events, derived status and this README. Each source matches its frozen Git blob and isolated run copy. No environment or credential records are included. Flag `f6ac5a9e0` was settled after terminal failure and empty-group verification.

The standing approval quote was “you dont need to ask me for approval till 10am”, ending 2026-11-28T15:00:00Z / 10:00 America/New_York. The stored reference msg_908bb84e can expand to the following assistant response; the literal quote and deadline are preserved separately. The RSS threshold is sampled, not a hard operating-system limit.

## Scope

Original metric-coefficient Galerkin regulator, L=2,m=1,r=3/2,epsilon=1/4,lf=rf=0 only. No full m1 phase result, remaining-family result, raw-slot export, synthetic-slot compaction, reconstruction, angular snapshot, second-radius result, six-case export, radial/domain/operator assembly, finite K/E/D, kernel/rank/spectrum, nonlinear consistency, or equivalence to the distinct reduction-first Gaunt candidate is established.
