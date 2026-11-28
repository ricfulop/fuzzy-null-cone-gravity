# Oblate angular weak-slot snapshot diagnostics

Status: **both declared radii passed for m=0 and m=2; both m=1 snapshots remain pending**. Two earlier timeouts and the successful twelve-pair arithmetic diagnostic are preserved unchanged.
This child follows the completed [bounded local weak-form validation](../oblate-weak-curvature-validation/full-recheck-pass/README.md).
It belongs to the original Paper I metric-coefficient Einstein–Hilbert Galerkin regulator. It does not test the distinct reduction-before-cutoff Gaunt candidate.

The question is whether the validated local densities can be integrated into consistently labelled angular matrices at a small, declared set of radii. This is an interface diagnostic, not a finite radial operator calculation.

The [first attempt](first-attempt/README.md) preserves run `b092637e-9aa2-406e-86a8-963593e30f47` unchanged. Its source hashes and cleanup were verified. The [narrow follow-up preparation](direct-profile-probe-preparation.md) targeted only `m=0,r=3/2` under the same resource and numerical limits. Its [preserved attempt](profile-pair-attempt/README.md) also hit the wall limit: profile jets built in 0.522 seconds, and at least 120 pair integrals in the first 144-term potential-density family block completed before row 10 was interrupted. No block reconstruction or snapshot passed. The subsequent [arithmetic comparison passed](arithmetic-pass/README.md): 559 exact component equalities, twelve exact raw-versus-compact density identities and all quadrature gates on row 10. Recorded symbolic normalization/integration work was substantially smaller after component compaction, with the one-process timing caveat retained. The subsequent [compact first-snapshot test passed](compact-profile-pass/README.md) at m=0,r=3/2: all 2,076 component identities, all 16 profile-family reconstruction comparisons, strict angular regularity, Hermiticity and refinement gates passed. The saved matrices cover all twelve spatial and three lapse labels. The [second-radius snapshot also passed](compact-profile-r2-pass/README.md) at m=0,r=2 with the same 2,076 identities and 16 reconstruction comparisons. The [two-radius summary](m0-two-radius-summary.json) records these as separate runs with different evaluated matrices. Both subsequent m=2 snapshots are accepted below; both m=1 snapshots remain pending.

The [first m=1 half-root arithmetic attempt](m1-half-root-first-attempt/README.md) passed all 473 component identities and nine of ten scalar pairs before its 300-second wall limit. The [reviewed exporter repair](m1-normalform-identity-repair.md) compares independently guarded rational density forms exactly, retaining both calculation paths and all limits. Its [fresh retry passed](m1-half-root-pass/README.md): 473 component identities, ten raw/compact scalar comparisons with exact real/imaginary cross-products, and all 24/48/96 refinement gates. The first nine saved numerical ladders and exact witnesses reproduce the failed attempt. This accepts only the fixed C_polar_2_1 row at m=1,r=3/2; no m=1 snapshot or actual real-field oracle was computed. The historical source preparation and failed attempt remain unchanged. The [m=2 rational row probe also passed](m2-rational-pass/README.md): all six scalar pairs and 301 component identities, with maximum scaled refinement 3.2652573269196476e-14. The [historical source preparation](m2-rational-preparation.md) is retained. Neither row probe computes an angular snapshot or actual real-field phase average.

The [m=2 real-field phase diagnostic passed](m2-realfield-pass/README.md) at m=2,r=3/2: 1212 component identities, 64 pointwise real-channel identities, 64 exact imaginary-zero checks, all 16 family comparisons and an actual nonzero imaginary-function wrong-sign control. Its maximum scaled refinement was 7.026980081155201e-15. The independent dense real fields agree with per-column complex sums; the pointwise guard retains sign information even when the angular integral vanishes. This result exports no raw angular slot matrices or snapshot. The [source preparation](m2-realfield-preparation.md) remains frozen as historical preparation.

## Fixed scientific scope

- Cutoff `L=2`; all retained labels in complex sectors `m=0,1,2`.
- Radii `r=3/2,2`, each with `epsilon=1/4`: six angular snapshots.
- Spatial column counts `12,10,6`; lapse row counts `3,2,1`, respectively.
- All four derivative slots `00,01,10,11` for the potential and rectangular lapse bilinear.
- Separate radial flux matrices in the same four-slot layout. Left-derivative flux slots are evaluated and checked; they are not folded into the bulk density.
- Conjugate-left angular measure `dx/2` after equal-`m` azimuthal averaging. The prepared densities already contain `Sigma` once; there is no extra `r^2` or `2*pi` multiplier.

For radial coefficient vectors `v,u`, slot `ab` means derivative order `a` on the conjugated left profile and `b` on the right profile. Thus the later formal weak expression would be

```
v'* P u' + v* Q u' + v'* R u + v* S u,
P = B11, Q = B01, R = B10, S = B00.
```

No symmetry mirroring supplies uncomputed entries. The potential bulk checks are `B00=B00^dagger`, `B11=B11^dagger`, and `B01=B10^dagger`. The complete weak bulk form is already Hermitian; its Hermiticity does not require subtracting the radial Green flux. Rectangular lapse blocks have no analogous Hermiticity requirement.

## Evaluation and controls

Tensor jets are differentiated with symbolic `r` before substituting a radius, retaining the radial dependence of the angular tensor basis. The exporter then substitutes exact rational `r,epsilon` before constructing and cancelling paired integrands. At these fixed radii, accepted integrands must reduce to rational functions of `x`; unsupported radical remnants are rejected. Cancelled real and imaginary denominators are checked exactly for endpoint or interior zeros before numerical quadrature. This regularity check concerns the exported scalar angular integrands, not a physical radial endpoint domain.

The quadrature is float64 Gauss–Legendre at orders `24,48,96`. The acceptance comparison is componentwise `48` versus `96`, scaled by `max(1,abs(left),abs(right))`, with threshold `2e-10`; the `24` versus `48` difference is also retained. Refinement differences are numerical indicators, not certified quadrature error bounds. Nonfinite values fail.

Reconstruction uses the same `2e-10` scaled threshold. Potential Hermiticity uses absolute tolerance `2e-9`, actual-field realification uses `1e-9`, structural flux zeros and `m=0` imaginary leakage use `1e-11`, and the manufactured realification anchor uses `1e-12`. The exact round anchor, Legendre symbolic norms, profile-span determinants and denominator-root tests use exact arithmetic. These thresholds are fixed before execution.

The control surface includes:

1. Exact associated-Legendre normalization under `dx/2`, using `(ell+m)!/((2*ell+1)*(ell-m)!)`, checked through the actual quadrature routine at all three orders, plus an exact round radial weak-density/flux anchor.
2. Fresh polynomial-profile tensor jets, comparing direct integrated density/flux pair sums for the declared field combinations with the raw exported slot contractions. The accepted m=0 first snapshot compacts each differentiated, fixed-radius component only after proving its exact equality to the raw component. Two profile families on each side have an exactly nonzero two-slot jet determinant at each selected radius; all four family combinations are checked. These are assembly controls; their recorded combinations do not constitute a theorem for arbitrary profiles.
3. Positive-sine realification of square and rectangular matrices, checked against direct real-field azimuthal averaging and a manufactured imaginary rectangular block. The convention is `[[Re(H),Im(H)],[-Im(H),Re(H)]]` for `m>0`, corresponding to complex coefficients `a-i*b` for real cosine/sine coefficients `(a,b)`. The actual-field control transforms the already differentiated complex jets and lapse gradients, including the azimuthal derivative, then contracts real fields before angular averaging. A wrong-sign control must fail.
4. Independent potential Hermiticity, exact angular regularity, and quadrature refinement checks for each snapshot.

The exact round anchor has passed independent analytic/source review. For `epsilon=0`, `m=0`, the `ell=0` radial tensor `h=F(r) dr^2`, right tensor `k=G(r) dr^2`, and constant lapse harmonic give the identities

```
potential density = -2*F*G - r*(F*G' + F'*G)
potential radial flux = r*F*G
lapse density = -r*f'*G
lapse radial flux = r*f*G.
```

All formulas here use the prepared action normalization. The source review and executable exact anchor, rather than this prose alone, determine acceptance.

The first control batch also exercises the same rationality/regularity guard with two positive expressions and eight typed rejection cases, including endpoint/interior poles, unsupported functions and coefficients, accidental floating coefficients and nonfinite values.

## Resource and provenance plan

One local scientific process is approved, with a **300-second wall cap** and **2-GiB sampled process-group RSS threshold**. RSS sampling is not an OS hard memory limit. Runtime for this new workload is unknown; the parent’s local weak-validation timing is not a performance estimate for angular integration.

The inherited fixed launch command continues through the existing supervisor. This child's wrapper selects the new exporter and distinct output directory. Its cleanup, source-hash recording, isolated Python 3.12 environment, NumPy 2.3.5 and SymPy 1.14.0 remain pinned. The physics modules and prior scientific verifier are unchanged.

Historical preparation and failed-attempt records retain their original approval and unrun/partial status. The first attempt used the user’s “run it” instruction, the row arithmetic probe used explicit approval msg_37a2dc0f, and the first compact snapshot used the directly read standing instruction “you dont need to ask me for approval till 10am” (msg_908bb84e). The current local cutoff is November 28, 2026 at 10:00 America/New_York, equivalent to 15:00 UTC. Execution records preserve the literal quote because that ref can render as the following assistant reply in the interface. Physics modules and numerical tolerances remain unchanged.

Full six-case success is `angular_export_passed`; the accepted one-case run instead emitted `compact_profile_probe_passed`. Both are emitted only after their distinct completed result JSON is written. Partial case files, stage timings and resource records do not count as a completed diagnostic. The result records the exact labels, radii, slot convention, angular measure, quadrature orders, control coverage and source hashes.

## Completed preparation checks

Independent source reviews `msg_3412be83` and `msg_24db192f` found no remaining mathematical or provenance blocker for this bounded diagnostic. The exporter and supervisor pass AST parsing and in-memory bytecode compilation. All nine stdlib-only mocked supervisor tests pass, including the unapproved-launch guard; no scientific module was imported or executed by these tests. The plan JSON, view XML and whitespace checks pass. See [design review](design-review.json) and [preflight record](preflight.json).

Those historical preparation records are source-only. The later accepted [first snapshot archive](compact-profile-pass/README.md) supplies its own completed runtime evidence: 252.407 seconds to result construction, 253.311 seconds supervised, 220.28125 MiB peak sampled RSS, and maximum scaled 48/96 refinement difference 5.1181281435219717e-14. This is a numerical refinement indicator, not a certified error bound; 12 of 16 block-level absolute-error ratio flags were nonmonotone at small floating-point differences and are retained as metadata. The second-radius run completed in 270.480 seconds to result construction, 271.729 seconds supervised, with 217.265625 MiB peak sampled RSS and maximum scaled refinement 7.241429678117584e-14. These two separate m=0 results do not supply a radial interpolation/operator or the remaining m>0 snapshots.

## Limits and later decisions

Two fixed-radius matrices are diagnostic snapshots, not coefficient functions over a radial interval. This work does not select radial basis functions, perform radial projection or integration, choose an endpoint domain, establish finite-basis kernel preservation, invert a constraint bracket, assemble finite `K,E,D`, compute rank or spectrum, identify an admissible seed, or establish nonlinear consistency. No change to either paper's action or regulator is proposed.

Later radial work must explicitly choose the projection order and test-space inclusions described in [canonical assembly](../oblate-quadratic-preparation/canonical-assembly.md) and [boundary/domain preparation](../oblate-quadratic-preparation/boundary-domain.md). A passing angular snapshot diagnostic alone will not settle those choices.

The user’s latest clarification holds only journal submission/publication pending a supported joint story. Normal reviewed GitHub backups, PRs and merges continue through the coordinating owner. Earlier archived workflow notes are historical and remain unchanged. These original-regulator checks do not establish equivalence with the reduction-first Gaunt candidate.

## First m=2 snapshot attempt

The [first single m=2, r=3/2 snapshot attempt](m2-single-snapshot-first-attempt/README.md), run `6cd93770-95f4-4e9e-ae25-19c52d3bd0d4` from `a577b1e49f98e33a74921fb7fd1e1c519cc87891`, stopped at the 300-second wall budget during potential-density slot `10`. Peak sampled memory was 218,644,480 bytes. No complete raw family, phase/reconstruction result or snapshot was saved. The unchanged accepted m=2 phase diagnostic remains separate; the timeout archive preserves all original evidence. The [fresh repaired snapshot passed](m2-single-snapshot-pass/README.md): all 16 derivative-slot matrices, 1,728 component equalities, 64 pointwise real-channel identities and 16 independent actual-profile reconstruction checks completed. Its maximum scaled refinement was 1.3830901868516384e-14 and reconstruction error 3.516264533028271e-16. Supervised runtime was 145.655 seconds with 229,801,984 bytes peak sampled memory. That run closes only m=2,r=3/2; the separate second-radius result follows below. The preparation package and failed evidence retain their historical status.

## Second m=2 radius

The [m=2,r=2 snapshot passed](m2-single-r2-snapshot-pass/README.md) in run `dffa852b-84c3-40f3-a6ef-bd29e7882e8b` from frozen source `46df61279bab5b6b70952d2e08d961cb3d7f80eb`. All four families, 16 slot matrices, 1728 component equalities, 64 pointwise realification identities, 64 reality checks and 16 reconstruction comparisons completed. Maximum scaled refinement was 2.7033930649622562e-14; maximum reconstruction error was 3.8362162264971965e-16. The supervisor recorded 152.071 seconds and 221,249,536 bytes peak sampled RSS.

The [two-radius m=2 summary](m2-two-radius-summary.json) records the separate runs and per-slot value differences: twelve nonzero matrices differ, while four structural-zero flux matrices agree. Together with the separate earlier m=0 results, four of six declared fixed-radius snapshots are accepted. Both m=1 snapshots remain pending, and neither the separate passes nor their summary constitutes radial convergence, a six-case invocation, or finite operator assembly. Historical m=0 and first-m=2 archive scope statements remain unchanged.

## First m=1 phase-pair attempt

The [one-family m=1 phase attempt](m1-phase-pair-first-attempt/README.md), run `7343c19b-b063-4dbb-be14-d2981beead40` from frozen `0de65c8d5617cd12d205ca5a7019e16dc06e57db`, failed in the scalar real/imaginary splitter after 61.588 seconds. All 952 component equalities and 100 complex potential-density terms completed, but the first dense real channel raised `RegularityError` before any pointwise phase identity. This was neither a wall-budget stop nor a completed phase block. The full traceback, seven executed source files and four runtime records are preserved. That failed attempt establishes no m=1 phase pass or snapshot; the accepted retry follows below.

## Accepted one-family m=1 phase check

The [repaired m=1 phase-pair diagnostic passed](m1-phase-pair-pass/README.md), run `35dbcde3-458c-4104-a278-03f4232110ac` from frozen `acdc32f9e912c8c03e1ae3959b3bb0a646950116`. At m=1,r=3/2,epsilon=1/4, family pair (0,0), all four potential/lapse density and radial-flux blocks passed: 952 original half-root component identities plus 88 dense Gaussian-denominator rewrite identities, 240 guarded complex terms, 16 pointwise positive-sine identities, 16 reality checks and 20 quadrature ladders. The actual nonzero imaginary-function witness rejects the wrong sign exactly. Maximum scaled refinement was 2.461364445593972e-13; all four integrated realification-matrix residuals were numerical zero. Supervision took 96.875 seconds with 215,072,768 bytes peak sampled RSS. That run covers only family(0,0); the other three family pairs are reported separately below. Both m=1 snapshots and all radial/domain/operator conclusions remain pending. The preserved failed attempt and four accepted m=0/m=2 snapshot archives are unchanged.

## Remaining m=1 phase families

The [remaining three-family diagnostic passed](m1-phase-remaining-pass/README.md), run `61d3c897-8e47-43a8-a690-2ebcb004dc4c` from frozen `23a6a61901e5a7b0b6d4d9a9f5e1311c69268de9`. At the same m=1,r=3/2,epsilon=1/4 point, pairs (0,1),(1,0),(1,1) completed all twelve potential/lapse density and radial-flux blocks: 1728 per-column, 176 dense half-root and 176 dense Gaussian-rewrite identities, totaling 2080; 720 guarded complex terms; 48 pointwise identities; 48 reality checks; and sixty 24/48/96 ladders. Maximum scaled refinement was 5.135891711915974e-13, below 2e-10, and the twelve integrated realification-matrix residuals were numerical zero. The actual imaginary-function witness rejected the wrong sign exactly. Supervision took 266.840 seconds, with 228,360,192 bytes peak sampled RSS. A coarse-progress flag was settled after the raw channel advancement and terminal pass were verified.

The [coverage summary](m1-phase-remaining-pass/family-coverage.json) records all four declared m1 family pairs across this run and the separately archived family(0,0) pass: 960 guarded complex terms, 64 pointwise identities, 64 reality checks and eighty ladders. Neither invocation alone is a full four-pair phase run, and component checks overlap between runs. The new run imports no parent values. This completes the declared phase-family coverage only at m=1,r=3/2; it exports no raw slots, synthetic-slot compaction, reconstruction or snapshot. Both m1 snapshots and m1 phase coverage at r=2 remain pending. The total accepted snapshot count remains four of six.
