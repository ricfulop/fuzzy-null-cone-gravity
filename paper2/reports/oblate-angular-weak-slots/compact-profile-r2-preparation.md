# Second-radius compact angular snapshot

Status: independently source-reviewed and statically checked; no scientific execution.

The parent [first snapshot](compact-profile-pass/README.md), run 47d66179-da34-4f4e-809e-2eb2d7f19c96 from frozen source 7d4b90ced87473ae3124878a75a74cef012e0562, passed at m=0,r=3/2. The independent result review is msg_c0ce11d6 and follow-on recommendation is msg_12d4d048. It established all 2,076 component equalities, all 16 reconstruction comparisons, and angular regularity/Hermiticity/refinement gates for one snapshot. Its 253.311-second supervised runtime leaves limited margin under 300 seconds; changing radius has not been timed.

This child tests exactly L=2,m=0,r=2,epsilon=1/4 using the same 12 spatial and 3 lapse labels. It changes the selected exact radius and mode/output metadata only. Arithmetic helpers, raw slot export, actual profile definitions, symbolic differentiation before substitution, component compaction/equality proofs, final scalar regularity guards, quadrature orders 24/48/96, all tolerances and all four family combinations for each density/flux form remain unchanged. The expected component equality count remains 2,064 spatial plus 12 lapse. The default full mode and all previous probe modes retain their cases and behavior.

The distinct mode is compact-profile-r2-probe. It writes compact-profile-r2-probe-checks.json and a single radius-2 snapshot, and emits compact_profile_r2_probe_passed only after the result write. Its plan is setup 1, controls 3, angular_export 1, export 1. Metadata identifies the second fixed radius, not the first case or the six-case export. The component field remains QQ(I)(x); no odd-m half-root support is added.

One local scientific process is bounded by 300 seconds wall and 2 GiB sampled group RSS, with a fixed approval cutoff of November 28, 2026 at 15:00 UTC (10:00 America/New_York). The directly read user quote is “you dont need to ask me for approval till 10am”, msg_908bb84e; its UI expansion may point at the following assistant reply, so the literal quote and author context are retained. The fixed command and isolated Python 3.12 / NumPy 2.3.5 / SymPy 1.14.0 recipe are unchanged. No GPU or remote budget is used. Runtime remains unknown.

Even a pass would establish only this second fixed-radius m=0 snapshot. Together with the parent, it would give two separately evaluated m=0 radii; the four m>0 snapshots and all radial coefficient/operator/projection, boundary-domain, finite K/E/D, kernel preservation, spectrum, seed and nonlinear claims remain pending. This original metric-coefficient regulator remains distinct from the reduction-first Gaunt candidate. Only journal submission/publication is held pending convergence. Normal reviewed GitHub backup, PR and merge workflow continues through the coordinating owner.

## Static review

Independent source review msg_4595530f found no blocker. AST comparison against parent source confirms that only mode_cases, verify_export and parse_args changed; arithmetic/formula helpers are identical. AST compilation without scientific imports, JSON/XML parsing and unchanged source byte comparisons passed. All nine mocked supervisor tests passed. The preflight records the exact seven selected source hashes and expected 2,076 equality checks.
