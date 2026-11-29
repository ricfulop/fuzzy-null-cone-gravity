# Reviewed canonical core-integrand preparation

This package freezes source preparation and twelve manufactured synthetic checks. No live field was captured and no radial moment or energy integral was evaluated. The accepted compiler consumes an already constructed first York field and prepares all ten nominal core pairings; the original field and scientific helper sources are unchanged.

## What is prepared

`prepare_canonical_core(modal_plan, W1, *, budget, caps, progress=None)` captures actual nodal and origin operands, provider shifts and rounding discrepancies, reconstructs the declared piecewise nominal core, and collects exact rational Gaussian-polynomial integrands for all ten components of `g_York,core/(8*pi)`. It retains zeros, preflights the complete requested moment powers against 0..68, and distinguishes nominal interpolation from physical field accuracy. See the [source snapshot](source-snapshots/spatial_canonical_core.py), [author contract](author-readme.md) and [pinned provenance](preparation-provenance.json).

The [initial review](reviews/initial.md) accepted the integrand algebra and identified four implementation/documentation repairs. The [final delta review](reviews/repaired.md) cleared exact provider-class authentication and recursive SumProviders validation, preservation of nested floating summation, corrected derivative-comparison scope, logical resource accounting, and one mistyped source hash. The original unaccepted source and exact repair diff are retained as deterministic gzip records; they are historical evidence, not runnable accepted alternatives.

## Evidence and reproduction boundary

- [Acceptance record](acceptance.json): exact source/preparation scope and unexecuted gates.
- [Root inspection](root-inspection.json): delivered hashes, nine source pins, seven document pins, five unchanged baseline artifacts and unchanged hard caps.
- [Twelve-test transcript](root-synthetic-tests.txt) and [execution record](root-synthetic-verification.json): isolated Python 3.12.11 manufactured synthetic tests only. These do not import real project modules or evaluate the physical data.
- [Test snapshot](source-snapshots/test_spatial_canonical_core.py): faithful module/class stubs replace real providers before loading the candidate. The original seven tests and five targeted regression families exercise provider topology/rounding, rejection of an unknown interior bubble, realistic mode/metadata shapes, the ODE-derivative distinction, and precharged accounting.

To reproduce only these synthetic tests, copy the two source snapshots into an empty temporary directory and run the test file with Python 3.12.11 `-I -B`. No production constructor, projection, solve, quadrature, launcher or real-field test is included in that instruction. The owning repository files are `paper2/verification/quantum_bridge/spatial_canonical_core.py` and `test_spatial_canonical_core.py`; snapshot bytes match them exactly.

## Next gate and limits

Before moment evaluation, a separately reviewed tracked run must construct one live first field, capture it and compare independent nominal V/chi regular values and first s derivatives with public `regular_jet(order=1)`, and W1 values with `jet(order=0)`. W1 gradients/Hessians are excluded because chi's higher public derivatives are ODE-derived and need not differentiate its nominal cubic. Real Gaussian-power support, wall/RSS/evidence adequacy and numerical evaluation differences remain unmeasured. Resource counts are logical work/storage accounting, not a hard heap guarantee; Fischer intermediate coefficient bits remain unchecked by the wrapper.

The compiler supplies no York pairing integral, total canonical vector, kappa, physical Ec, Gram-square energy, u4, independent mixed H6 or quantum four-point amplitude. No new model, physical cutoff, finite Hilbert-space count or invariant-domain result follows. Existing source/Gram and modal control runs remain frozen. `launch_authorization` is null.

This report has an exact durable mirror at `artifacts/coordination/original-goals-sprint-2026-11-28/canonical-core-preparation-accepted/`. It changes no manuscript or navigation. All payloads and sizes are recorded in [manifest.json](manifest.json).
