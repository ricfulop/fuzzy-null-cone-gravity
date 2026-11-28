# Second m=0 angular snapshot: accepted local diagnostic

Run `0d868aab-fbff-4858-9dab-3b6f72903118` from frozen source `733bc03e38030b4ce0a43a9ac2b59c44aea67f8d` passed compact-profile-r2-probe. Independent raw-result review msg_02def5ca agrees. This is one fixed-radius angular snapshot for the original metric-coefficient Galerkin regulator: **L=2, m=0, r=2, epsilon=1/4**. The separate first-radius run 47d66179-da34-4f4e-809e-2eb2d7f19c96 checked r=3/2. Together they establish the two declared m=0 snapshots, with different evaluated matrices; the four m>0 snapshots remain pending.

## Completed checks

All twelve spatial and three lapse labels were retained. The four derivative slots for potential/lapse bulk densities and the four separate radial-flux slots contain 1,440 scalar entries at order 96. The measure is dx/2 with Sigma once; P=11,Q=01,R=10,S=00. Every final real/imaginary scalar integrand passed strict exact rationality and endpoint/interior denominator-root checks before numerical integration.

All **2,064 spatial and 12 lapse component equalities** passed before using the compacted actual-profile objects. The actual fields were differentiated before radius substitution and component compaction. All four family combinations passed for each of the four forms: potential density, potential flux, lapse density, lapse flux. This is 16 reconstruction comparisons, supported by 576+576+144+144 direct pair integrals. The largest scaled reconstruction residual was 4.402075369483044e-16 under the unchanged 2e-10 gate. Potential Hermiticity and structural left-derivative flux-zero residuals were zero in the saved arrays. The exact profile-span determinants were nonzero: left -17/5, right -140/9, lapse -27/8 for their respective component families.

All three control batches passed, including exact round weak/flux identities, Legendre normalization, final-scalar/component pole controls and manufactured realification with wrong-sign rejection. Actual m>0 real-field averaging was not performed: this m=0 sector is already real. No half-root component extension was tested.

The maximum 48/96 scaled refinement indicator was **7.2414296781175835e-14**, under 2e-10. The 24/48/96 differences are numerical indicators, not certified quadrature errors. 10 of 16 block-level absolute-error ratios were nonmonotone at small floating-point differences; that metadata was preserved and was not an acceptance gate.

## Runtime and provenance

Result-construction elapsed was 270.479801165871 s; the later export progress reported 270.486479707994 s. Supervised elapsed was 271.729019291000 s under 300 s. Peak sampled group RSS was 227819520 bytes = 217.26562500 MiB across 928 samples. The 2 GiB memory threshold is sampled, not an OS hard limit. Raw density-slot integration took 127.937361375 s, raw flux slots 13.425354667 s, and the actual-profile oracle 128.210807250 s, including 5.820628292 s for compaction/equalities. These are workload timings, not a controlled performance benchmark against the other radius.

The stream reached setup 1/1, controls 3/3, angular_export 1/1, export 1/1 and emitted compact_profile_r2_probe_passed=1. The initial notification's zero-snapshot counters were stale. The pre-export checkpoint still says running and is retained verbatim; the completed result and final execution record establish termination. Child exit was zero with no stop reason, final group 34919 empty, and a subsequent process-table check also found no members.

The six executed sources match execution hashes and the committed 733bc03 Git blobs. The six runtime files and complete 58,846-byte raw log are copied verbatim. This archive and the durable copy are byte-identical, and manifest.json hashes every payload except itself. No environment-launch or credential record is included.

The manifest preserves the actual user quote “you dont need to ask me for approval till 10am”, with America/New_York cutoff 15:00 UTC on November 28, 2026. The ref msg_908bb84e can render as the following assistant reply; authority comes from the directly read user instruction and literal quote, not that rendering. Journal submission/publication remains held pending convergence; normal reviewed GitHub research workflow continues through the coordinating owner.

## Scope

This is the second fixed-radius m=0 snapshot, not the six-case export or a statement that the two radii give identical matrices. No radial coefficient functions, radial operator/projection, common physical endpoint domain, finite K/E/D, finite-basis kernel preservation, rank/spectrum, admissible seed, or nonlinear consistency follows. It does not identify the original coefficient-Galerkin model with the reduction-first Gaunt candidate.
