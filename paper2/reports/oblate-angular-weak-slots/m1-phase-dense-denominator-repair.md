# Preparation: exact dense-component denominator repair

This is unrun preparation for the same `m1-half-root-phase-pair-probe` experiment. The failed run `7343c19b-b063-4dbb-be14-d2981beead40`, source `0de65c8d5617cd12d205ca5a7019e16dc06e57db`, remains byte-preserved in [the first-attempt archive](m1-phase-pair-first-attempt/README.md), committed at `d9416d459119d1713ee9e3926cae0d7c91b150b8`.

The failure was an exception after 61.588 seconds, not a resource stop. All 952 component equalities and the first 100 complex potential-density terms completed. The first dense real-channel scalar contained Gaussian polynomial denominators which the syntactic `coeff(I)` split did not resolve. No phase identity or completed block was saved. This diagnosis motivates the repair; it does not establish that a rerun will pass.

## Exact representation change

Only the independently constructed dense real arm of the m1 phase-pair mode receives the additional transform. After the original half-root compaction and all 952 equality checks, split each dense component as `A + sqrt(1-x**2) B` using the unchanged component helper. For each Gaussian-rational coefficient write its numerator and denominator as `Nr + I*Ni` and `Dr + I*Di`, with four polynomials in QQ[x]. Rewrite it as

```
(Nr*Dr + Ni*Di)/(Dr**2 + Di**2)
    + I*(Ni*Dr - Nr*Di)/(Dr**2 + Di**2).
```

Reject zero denominators and unsupported coefficients exactly. Construct the two rational channels separately and recombine without a global Gaussian or radical cancellation that could recreate complex denominators. Assert that the returned rational channels have numerator and denominator in QQ[x]. This component layer continues to allow coordinate poles; only the unchanged final assembled-scalar guard excludes endpoint/interior poles.

Each real and imaginary rational channel may cancel its own QQ[x] common factors before recombination. Structural controls inspect the returned expression directly: re-running the half-root splitter for that inspection would internally cancel the Gaussian coefficient again and could recreate the complex denominator. Exact equality uses the unchanged half-root predicate separately. A small rationalized chart-real projection must also pass the unchanged scalar splitter with its known exact result.

The additional map covers two dense spatial jets and one dense lapse scalar/radial-derivative pair. Check exact half-root equality between every transformed component and its input: `2*43 + 2 = 88` new equalities. Retain the original split `864 per-column + 88 dense = 952`; record the new 88 separately, and 1040 as the combined count.

The per-column complex arm, profile recipes, differentiations, fixed substitutions, phase definitions, physics contractions, half-root helper, scalar normalizers and quadrature gates remain unchanged. In particular the real arm is still built as a dense actual field before differentiation. It does not use the complex arm's scalar functions as its answer. Rationalization preserves each component exactly; conjugation, differentiation and the existing bilinear sums/products then retain real coefficient denominators before the original scalar split.

## Controls and acceptance

Add exact controls inside the first existing control batch, opted in only by this m1 phase-pair mode. Include a nonconstant Gaussian denominator, a nontrivial numerator and denominator, a half-root coefficient and mixed A/B components. Verify exact equality and real-denominator structure. Reject tiny rational offsets and imaginary sign errors exactly. Reject unsupported roots, mixed half-root denominators, functions, Float, pi, Abs, extra symbols, nonfinite values and a zero denominator. Preserve a positive coordinate-pole control.

The fixed slice remains L=2,m=1,r=3/2,epsilon=1/4,lf=rf=0, ten spatial columns and two lapse rows. All four blocks must independently complete: 240 guarded complex terms, four complex and sixteen real 24/48/96 ladders, sixteen exact pointwise realification identities and sixteen zero-imaginary proofs. Require an actual nonzero imaginary function and exact wrong-sign rejection before using the integrated result. The existing final QQ[x] and interval-pole guards are unchanged. All 952 original and 88 added component checks must pass. New per-side timing breadcrumbs and explicit method/count metadata identify the repair.

The plan remains setup 1 / controls 3 / realfield 4 / export 1. All four block partials and the aggregate are recomputed in a fresh run; nothing from the failed attempt is reused. Emit `m1_half_root_phase_pair_probe_passed` only after the complete result JSON is written.

## Execution contract and limits

One reviewed local CPU rerun, through the unchanged fixed launcher, with a 300-second wall cap and 2-GiB sampled process-group RSS threshold. Python 3.12, NumPy 2.3.5 and SymPy 1.14.0 remain pinned. The supervisor, shim and mocked supervisor tests remain byte-identical. The standing authorization ends 2026-11-28T15:00:00Z / 10:00 America/New_York. Runtime for all real channels is unmeasured; the 61.588-second failed attempt is not an estimate of complete runtime.

This remains a one-family diagnostic. It does not compute the other three family pairs, a full m1 phase result, raw angular slots, synthetic-slot compaction, slot reconstruction, a snapshot, m1 at r=2, a six-case export, radial projection/domain/operator data, finite K/E/D, kernel/rank/spectrum, or nonlinear consistency. It does not test the distinct reduction-first Gaunt regulator.
