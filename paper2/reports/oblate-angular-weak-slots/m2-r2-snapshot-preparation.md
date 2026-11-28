# Preparation: m=2 angular snapshot at the second radius

This unrun child tests L=2, m=2, r=2, epsilon=1/4. Parent experiment `d42977d4-658e-4790-bf13-d501c48374c5` established the synthetic-slot-compacted m=2,r=3/2 snapshot in run `ec785ffe-7794-4501-a558-2e3dbae6a05a`, frozen source `ee640a8711ef20ac7a30facd27416b4e6a1fd7a8`, accepted archive `bd4b4684a29128aa0ff377760d812d83a61cf02a`. The new experiment is `2ffffc0c-e033-40c5-b7e8-7464e4fed089`. It inherits the fixed launch command and all prior archives without modifying their frozen sources.

## Scientific change and invariants

Change only the fixed evaluation radius scientifically. Use the same m=2 QQ(i)(x) representation and independent calculation paths. Synthetic value/derivative tensor jets are differentiated before exact radius/epsilon substitution, compacted componentwise, and checked by 516 exact identities before weak contractions. Independently differentiated actual profile-weighted fields supply the complex pair sums and dense real phase averages, retaining 1,036 per-column and 176 dense component identities. Total component identities remain 1,728; lapse harmonics stay uncompacted.

Keep the six spatial labels lambda_2_2, X_2_2, V_polar_2_2, V_axial_2_2, C_polar_2_2, C_axial_2_2, and single lapse label a_2_2. All four potential/lapse density/radial-flux families retain 00/01/10/11 derivative slots: 16 matrices with 336 entries. Potential matrices are 6x6, lapse 1x6; realified matrices are 12x12 and 2x12. Preserve native profile value/derivative vectors and label guards through all 16 reconstruction checks.

The phase core still guards 336 complex contributions, 64 pointwise positive-sine identities, 64 real-channel imaginary-zero identities,16 complex and 64 real 24/48/96 ladders, and an actual nonzero imaginary-function wrong-sign control. Keep the full 2x2 family coverage in all four blocks. The sign convention remains [[Re H, Im H],[-Im H, Re H]]. No expected radius 2 values are copied from the parent; all are recomputed.

Final assembled scalar real/imaginary functions must still lie in QQ[x] rational functions and have no denominator roots on [-1,1]. Intermediate component coordinate poles remain allowed only before scalar assembly. Preserve float64 Gauss-Legendre 24/48/96, scaled refinement and reconstruction gates 2e-10, potential Hermiticity 2e-9 absolute, structural flux zeros 1e-11, and integrated phase-matrix gate 1e-9. Refinement is an empirical indicator, not a certified error bound.

## Narrow implementation boundary

Parameterize only the fixed-radius boundaries in the accepted m2 phase and snapshot paths. Accept exact rational 3/2 or 2, with m fixed at 2 and all existing shape/label guards. The accepted standalone phase and first snapshot retain their default radius 3/2 and their existing result/case/pass names. The new default-off mode is `m2-single-r2-snapshot-probe`, with result `m2-single-r2-snapshot-checks.json`, case `m2-single-snapshot-m2-r2.json`, and final signal `m2_single_r2_snapshot_passed`.

The wrapper routes to isolated output `m2-single-r2-snapshot-runtime`. Per-slot, family and phase partials may retain their existing basename patterns within that new output directory, but must carry radius 2 consistently. Nested phase outputs retain phase-only scope; the completed case/aggregate alone can claim the snapshot. Source hashes accompany the result. No failed or accepted parent partial is reused. Do not call the old uncompacted m>0 real-field oracle or any half-root helper.

## Progress, limits and authorization

Plan: setup 1, controls 3, slots 4, realfield 16, reconstruction 16, export 1. Global completed_slot_matrices advances 1..16 after per-slot partial writes; the main slots phase advances only after each whole family. Preserve slot/order/row/entry breadcrumbs and distinct numerical refinement/reconstruction errors. Emit success only after the case and aggregate files are written.

One local CPU scientific process, 300-second wall cap, 2-GiB sampled process-group RSS threshold, same isolated Python 3.12 / NumPy 2.3.5 / SymPy 1.14.0. This is a sampled guard rather than a hard OS memory limit. The parent completed in 145.655 seconds with 219.15625 MiB peak sampled RSS; the runtime at radius 2 is unknown and no completion time is promised. The existing user approval is the literal “you dont need to ask me for approval till 10am”, ending 2026-11-28T15:00:00Z / 10:00 America/New_York. The stored ref msg_908bb84e may expand to a following assistant response; preserve the literal quote and deadline. No remote/GPU/additional spending authority is added.

## Scope and review

A pass would add only the second m=2 fixed-radius angular snapshot. It would not establish either m=1 snapshot, a single complete six-case export, radial interpolation/projection/operator or a physical endpoint domain, finite K/E/D, kernel preservation, rank/spectrum, an admissible seed, nonlinear consistency or regulator equivalence. Report single_snapshot=true, second_radius_only=true, m_values=[2], r_values=["2"], and negative broader-scope flags. Keep the original metric-coefficient regulator distinct from the reduction-first Gaunt candidate.

Author design `msg_475cf60c` and independent design/archive review `msg_51601f25` are GO. Final source review, static preflight, source freeze and preparation authentication precede the single bounded launch. No scientific execution has been performed for this child.

Final independent source/wrapper review `msg_75e15b30`, with strict guard reconciliation `msg_2e275270`, is GO for exporter SHA-256 `028042fa67fcb85c01aec86e1eeff7c2f2161496aeb0834680b8667b51aa9db7`. Fresh static preflight and nine mocked supervisor tests passed without scientific imports; see `m2-r2-snapshot-preflight.json`. Preparation authentication remains required before launch.
