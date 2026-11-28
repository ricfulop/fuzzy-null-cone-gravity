# Preserved exact-algebra interruption in the third-response pilot

Run `733638d0-8380-4093-bdb5-31eab44e9524`, source
`6d0b850bc8094120d1a698470d62e504675db831`, stopped during exact harmonic
operator closure. It did not construct any third-source shell or solve u3/W2.
The [declared protocol](third-response-pilot-protocol.md) and all acceptance
thresholds were unchanged during execution.

The completed evidence comprises 18 original-algebra groups, six localized
exterior groups, five diagnostic-transfer groups and 30 point-oracle groups.
All four suites returned `passed=true`. The first scalar/York responses and
the eleven archived first-field reproduction points also completed. The
driver retained 258 required reported checks with zero failed comparisons,
but its overall status is **failed**: this count does not turn an incomplete
source construction into a pass.

## Cause and resource evidence

The failure was `ValueError: Exact harmonic algebra exceeds max_products`,
inside `fischer_project` called by `SourceAlgebra.product_channels` while
assembling the first York variation. The assembly cap was 10,000,000 exact
operation units. The recorded assembly counter reached that cap, with 2,283
cached angular couplings and 252,422 cumulative stored-term allocations.
The shared exact counter was 10,111,503 against its separate 20,000,000 cap.

These counters are accounting units, not hardware FLOPs or timings. On a
failed nested projection, the wrapper conservatively charges its remaining
reservation; the final 10-million count does not measure exactly how many
arithmetic instructions executed before rejection. The total work needed to
finish closure was not measured.

Recorded wall time was 64.94834945793264 seconds and sampled peak RSS was
99,155,968 bytes, below the 1,800-second and 8-GiB limits. This was not a
memory failure. Increasing RAM alone would not remove the exact-operation
guard. Any retry must explicitly declare its resource change or exact
algebraic repair while preserving all angular channels and accuracy gates.

## Preserved evidence

- [Complete result](data/third-response-initial-results.json): 2,586,999 bytes,
  SHA-256 `d39a2323ad9af2f8e6c4efd7314475b826bb8b5b91b90961e5db171a67c1c486`.
- [Complete checkpoint ledger](data/third-response-initial-checkpoints.jsonl):
  663 events, 2,754,299 bytes, SHA-256
  `db3c3e21ac2b5ffebaf3e9085f0bf639fa822a882315ac09bf612e7197f23565`.
- [Provenance](data/third-response-initial-provenance.json) records the exact
  configuration, 22 source/fixture hashes, counters and original output paths.
- The complete raw log is retained as the durable project artifact
  `paper2-quantum-bridge/third-response-initial.log`: 2,797,937 bytes, SHA-256
  `ca46de5caa0f3ca37ecf837f7311907c08abaf3b43c21ee24b799f6d8af3dc83`.

All 663 checkpoint objects match the raw-log objects exactly, and the ledger
size/hash match the final result. All 22 recorded source hashes agree with
both the run snapshot and its pinned commit. The exception retains the
partial source records and work counters before rethrowing.

This establishes the completed controls and first-field reproduction for
this invocation only. Exact source closure, source reconstruction gates,
u3/W2, second-response refinement, u4 and the independent mixed H6 comparison
remain unestablished. The run has no four-point amplitude or large-N result.
It concerns the fixed ten-mode reduction-first candidate, with no new
equivalence claim about Paper I's coefficient-Galerkin regulator.
