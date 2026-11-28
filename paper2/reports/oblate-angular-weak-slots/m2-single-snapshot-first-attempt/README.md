# Incomplete m=2 single angular snapshot: first attempt

Run `6cd93770-95f4-4e9e-ae25-19c52d3bd0d4` used frozen source `a577b1e49f98e33a74921fb7fd1e1c519cc87891` with mode `m2-single-snapshot-probe`. It stopped at the 300-second wall budget after **300.368554542 s**, with peak sampled process-group RSS **218,644,480 bytes (208.516 MiB)** across 1017 samples. The 2-GiB memory guard was not reached. The supervisor sent SIGTERM; the final process group and an independent later process-table check were empty.

## What the evidence contains

All three controls completed. Symbolic slot construction completed in 0.389054875 s. The log then entered the potential-density family and printed slot starts `00`, `01`, `10`; the budget expired while slot `10` was active. The exact entry and quadrature order are unknown because this version did not report them. Advancing to the next slot is consistent with the previous slot returning through its checks, but no completed family or matrix values were saved. Those control-flow breadcrumbs are not an accepted partial matrix result.

No complete slot family was exported, and the actual-profile phase core and 16 reconstruction comparisons were not reached. No raw-family partial, phase partial, case JSON, final checker result or success signal exists. The reported refinement value zero is initialization, not a measured error. The checkpoint retains the final manufactured-control payload and is superseded by the terminal execution record.

The whole log contains no assertion traceback or numerical comparison failure. This is an incomplete time-limited attempt, not a validated snapshot. Low sampled memory and the active symbolic normalization path suggest an expression-simplification bottleneck; the log does not contain CPU profiling or per-entry timing, so that explanation is an inference.

## Provenance and preservation

The archive contains four original runtime records, six executed source files, the exact raw log, parsed timing/stage events, this README and derived archive status. Each source matches both the isolated run repository and its frozen Git blob. The manifest hashes every payload and deliberately does not self-hash. No environment or credential records are included. The original run source and the independently accepted phase result `999de480d8f2ab490247520affcc987e611b085c` remain unchanged.

Standing user authorization was the literal “you dont need to ask me for approval till 10am”, with cutoff 2026-11-28T15:00:00Z / 10:00 America/New_York. The source stores `msg_908bb84e`; the UI can expand that reference to the following assistant reply, so the exact user quote and cutoff are retained separately. Limits were 300 seconds and sampled 2 GiB; this was not a hard OS memory limit. Flag `f7e465c7d` was settled after checking the terminal log and empty process group.

## Scope

Fixed L=2, m=2, r=3/2, epsilon=1/4 in the original metric-coefficient Galerkin regulator. This attempt establishes no angular snapshot, phase/reconstruction result, six-snapshot export, radial operator, endpoint domain, finite K/E/D, kernel/rank/spectrum, admissible seed, nonlinear consistency or equivalence with the distinct reduction-first Gaunt candidate. A retry must preserve this attempt and independently satisfy every declared gate.
