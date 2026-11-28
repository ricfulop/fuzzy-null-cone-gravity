# Preparation: remaining m=1 half-root phase family pairs

Status: source preparation, not a calculation result. Experiment `1321f7a3-a879-4e72-bb89-560854a09e0c` is a child of the accepted one-family m1 phase experiment. The parent run `35dbcde3-458c-4104-a278-03f4232110ac`, frozen source `acdc32f9e912c8c03e1ae3959b3bb0a646950116`, is preserved in [the accepted archive](m1-phase-pair-pass/README.md) at `6079bb629aa3d2082c283068921b4e12e2a5ba78`. The failed first attempt remains unchanged.

## Question and fixed scope

Do the three remaining actual-profile family pairs `(0,1),(1,0),(1,1)` satisfy the pointwise positive-sine real-field phase identities at `L=2,m=1,r=3/2,epsilon=1/4`? Family `(0,0)` is excluded from this fresh calculation. No saved parent values or failed partials are computational inputs.

The default-off mode is `m1-half-root-phase-remaining-probe`; aggregate `m1-half-root-phase-remaining-checks.json`; final signal `m1_half_root_phase_remaining_probe_passed`; runtime directory `m1-half-root-phase-remaining-runtime`. The exact spatial sequence is `lambda_1_1, X_1_1, V_polar_1_1, V_axial_1_1, lambda_2_1, X_2_1, V_polar_2_1, V_axial_2_1, C_polar_2_1, C_axial_2_1`; lapse rows are `a_1_1, a_2_1`.

Build profile families 0 and 1 once on each side. The complex arm separately differentiates each coefficient/profile/tensor column; the dense real arm independently sums the profile-weighted fields before differentiation. Both substitute exact r and epsilon afterward. Compact components in QQ(i)(x,sqrt(1-x^2)) with the unchanged helper; only the dense real arm receives the accepted exact Gaussian-denominator rewrite. Component coordinate poles remain allowed only before the final scalar guard.

Family indexing is explicit: each pair uses left spatial family lf, right spatial family rf, lapse family lf, and independently dense counterparts with those same indices. All four blocks are tested per pair: potential density, potential radial flux, lapse density and lapse radial flux. The real arm averages phases 1,i,-1,-i, equivalent to four uniform azimuthal nodes at m=1. Lapse density realifies the full original gradient including i*m*scalar.

## Counts and acceptance

- Per-column component equalities: `2*10*43 + 2*10*43 + 2*2*2 = 1728`.
- Independently dense component equalities: `2*43 + 2*43 + 2*2 = 176`.
- Additional dense Gaussian rewrite equalities: `176`; combined `2080`.
- Three family pairs times four blocks: `12` block/family partials.
- Individually guarded complex terms: `300 + 300 + 60 + 60 = 720`.
- Exact pointwise real-channel identities: `48`; exact imaginary-zero checks: `48`.
- Full quadrature ladders: `12` complex plus `48` real, each at `24,48,96`.
- Require an actual nonzero imaginary-function witness and an exact wrong-sign rejection in this new run.

Each scalar still traverses the unchanged final QQ[x] real/imaginary guard and exact endpoint/interior denominator-root checks. The positive-sine expected channels are `[[Re H, Im H],[-Im H, Re H]]`. Quadrature uses the existing scaled 48/96 threshold `2e-10`; refinement is an indicator, not a certified bound. Each selected family pair has its own 2x2 real-channel matrix comparison. The missing family00 entry is never filled with zero and presented as a complete family matrix.

Write each block/family partial before advancing progress. The plan is `setup1 / controls3 / realfield12 / export1`; progress counts completed block/family pairs, not just starts or individual complex terms. Keep compaction, dense rewrite, per-term normalization and real-channel breadcrumbs. The final pass metric follows the aggregate write only after all hard counts and gates pass. A timeout preserves completed partials but does not pass this aggregate.

## Runtime and provenance

The accepted family00 run took 96.875 seconds supervised: about 17.41 seconds for original component checks, 8.54 for dense Gaussian rewriting, and 68.25 for four blocks. Potential density accounted for 57.05 seconds. Doubling component preparation and tripling block work gives an uncertain 258-262 second extrapolation on the same local CPU. Family1 expression complexity and cache effects may change this substantially; the five-minute cap may bind. This is not a measured runtime for the child. The run-card estimate scales the entire parent realfield stage, including preparation, by three and reports about 4 minutes 48 seconds; it is a coarser estimate with still less cap headroom.

Keep the same fixed launch command, isolated Python3.12/NumPy2.3.5/SymPy1.14.0, 300-second wall cap, sampled 2-GiB process-group RSS threshold, and 2026-11-28T15:00:00Z standing cutoff. Sampled RSS is not a hard OS memory limit. The user's literal approval is “you dont need to ask me for approval till 10am”; the stored UI ref msg_908bb84e can expand to the following assistant reply, so the quote and deadline are retained separately. No GPU or remote compute is involved.

Root owns supervisor/docs/config; the author owns the exporter. Independent source review precedes one tracked launch. All physics, scalar normalization, half-root and Gaussian rationalization helpers stay unchanged. The accepted pair00 mode retains its old defaults, filenames and scope. Static checks import no scientific modules; the supervisor's nine mocked standard-library tests check launch guards and cleanup without a scientific child.

## Limits

The result labels `already_accepted_family_pairs=[[0,0]]` as context only and `full_m1_phase_performed=false`. A pass would cover the remaining pairs; all four pairs would be covered only by the union of two separately archived runs. This child exports no raw slots, performs no synthetic-slot compaction or slot reconstruction, and writes no snapshot. Both m1 snapshots, m1 at r=2, radial/domain/operator work, finite K/E/D, kernel/rank/spectrum and nonlinear consistency remain outside this run. Four accepted m0/m2 snapshots remain unchanged. This original metric-coefficient Galerkin check does not test or identify the distinct reduction-first Gaunt regulator.
