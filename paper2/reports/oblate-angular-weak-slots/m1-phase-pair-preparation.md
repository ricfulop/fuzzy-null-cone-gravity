# Preparation: one m=1 half-root profile-family phase pair

This is source-only preparation for one local `m1-half-root-phase-pair-probe`, not a completed result. The accepted checkpoint `b7cc2e55133859b34b43c21acea055f871ba546a` preserves both m=2 radii and the earlier m=0 results. The new child builds on their independently constructed complex/dense-real phase strategy and the accepted m=1 half-root row arithmetic from `83ac7d5a73b8e8ce864fbe83cf8dd6a0a35599c9`. Both m=1 snapshots remain pending. This is the original metric-coefficient Galerkin track, distinct from the reduction-first Gaunt candidate.

## Fixed question and size

At L=2, m=1, r=3/2, epsilon=1/4, do the compacted actual profiles in family pair lf=rf=0 obey the positive-sine phase identities pointwise for all four potential/lapse density and radial-flux blocks?

The ten spatial labels must be exactly lambda_1_1, X_1_1, V_polar_1_1, V_axial_1_1, lambda_2_1, X_2_1, V_polar_2_1, V_axial_2_1, C_polar_2_1, C_axial_2_1. The two lapse labels are a_1_1 and a_2_1. Label, dimension, family and total-count guards precede heavy work.

The per-column complex arm builds each coefficient times radial profile times basis tensor, differentiates with `tensor_jet` before exact radius/epsilon substitution, then compacts over QQ(i)(x,sqrt(1-x^2)). It exact-checks 430 left spatial components, 430 right components and four lapse scalar/radial-derivative components: 864 in total. The real arm independently builds dense profile-weighted sums before differentiation and substitution; its two dense spatial jets and one lapse pair require 86+2=88 checks. The total is 952 exact half-root component equalities before scalar contractions. No dense real object is reconstructed from the compact complex columns.

The four complex blocks contain respectively 100 potential-density terms, 100 potential-flux terms, 20 lapse-density terms and 20 lapse-flux terms: 240 in total. Every contribution and each summed real/imaginary scalar must pass the unchanged rational QQ[x] final-scalar and interval-denominator guards. Component coordinate poles are allowed only before scalar assembly. Residual unsupported radicals fail; no floating or sampled substitute is allowed.

For each block, independently average the dense real fields over four exact phases 1,i,-1,-i, equivalent to four uniform phi nodes for m=1. Realify the full lapse gradient, including its original i*m*scalar azimuthal derivative. Require four exact pointwise cross-products against [[Re H,Im H],[-Im H,Re H]] and four zero-imaginary proofs. Across the four blocks this is 16 pointwise and 16 reality identities. Require an actual nonzero imaginary function witness and exact rejection of the opposite sign before quadrature. A nearly zero angular integral cannot substitute for the pointwise witness.

The four complex summed functions and sixteen real channels each use the existing 24/48/96 ladder and unchanged 2e-10 scaled refinement gate. Numeric realification comparisons retain the existing gates. One completed block partial precedes each advancing progress event. Existing m0/m1-row/m2 paths, scalar guards, compaction kernel, physics modules and numerical tolerances remain unchanged.

## Reporting and execution contract

- Mode: `m1-half-root-phase-pair-probe`.
- Plan: setup 1 / controls 3 / realfield 4 / export 1.
- Runtime: `m1-half-root-phase-pair-runtime`.
- Partials: `m1-half-root-realfield-{block}-lf0-rf0.json`.
- Aggregate: `m1-half-root-phase-pair-checks.json`.
- Final signal: `m1_half_root_phase_pair_probe_passed`, only after aggregate JSON write.
- Include `chart_component_compaction.py` in both checker and supervisor source hashes. First control batch opts into rational components, half-root components and normalized-cross-product controls.

One immutable committed local CPU run is permitted under the standing instruction “you dont need to ask me for approval till 10am”: 300 seconds wall time, 2 GiB sampled process-group RSS, ending within 2026-11-28T15:00:00Z / 10:00 America/New_York. The reference msg_908bb84e can render as the following assistant response, so the literal quote and cutoff remain recorded. The fixed launch command and isolated Python 3.12 / NumPy 2.3.5 / SymPy 1.14.0 pins are unchanged. The RSS threshold is sampled, not an operating-system hard limit. No remote/GPU job or larger cap is authorized here.

Runtime is unknown for the odd-m dense half-root workload. The accepted m2 phase core took about 112 seconds for 336 rational terms and 64 real channels; the present workload has 240 terms and 16 channels but changes the component field and dimensions. That is motivation for the bounded diagnostic, not a runtime guarantee. The full m1 two-family surface would have 960 terms and 64 channels and is excluded.

## Scope limits

Only family pair (0,0) is evaluated. No raw slot export, synthetic-slot compaction, raw Hermiticity/flux-zero gate, slot reconstruction, snapshot, other three family pairs, second radius, full m1 phase, six-case export, production compaction integration, radial projection, finite K/E/D, endpoint domain, kernel/rank/spectrum, admissible seed, nonlinear theorem or regulator-equivalence claim is made. Passing this child would establish the stated one-family phase diagnostic only. Journal submission remains held pending the supported joint story.
