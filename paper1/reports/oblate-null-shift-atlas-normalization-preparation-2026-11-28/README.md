# Null-shift atlas exact-comparison retry preparation

This package preserves a narrow repair after [run f529](../oblate-null-shift-atlas-reconstruction-failure-2026-11-28/README.md) failed at input `(X,1,-1)` under the transverse `y` descriptor. Its seven saved columns do not constitute a full atlas. The executed source `1d8392e730f6799de3297bf478850655e55ae746` did not print the residual, so the suspected complex-zero comparison failure remains a diagnosis to test.

## What changes

The [core](sources/verification/oblate_null_shift_atlas_20261128/atlas_core.py) interprets rational Fourier amplitudes in the exact field $mathbb Q(i)(x,r,epsilon,w,w')$. Zero checks use its normalized numerator, and projection contractions and sparse-map inclusion use the same exact field. Any nonzero residual still fails and now carries its component, normalized expression, input and descriptor branch. Floats and expressions outside the field are rejected. The independent controls compare real and imaginary rational parts separately.

The original harmonic formulas, angular degree ranges, descriptors, Lie derivatives, four-metric chain rule and exact integration measure are unchanged. The static AST comparison lists every unchanged definition in [static-validation.json](static-validation.json). A complete run must still reconstruct all 78 inputs, check all three null-shift maps and rotations, and pass all seven independent control groups, including the three deliberately damaged maps.

The new preliminary controls remove an unevaluated imaginary zero, reject $i x(x-1)$ as a nonzero rational function, and test the hand-derived raising branch
$$
\frac12\begin{pmatrix}1&-i x(1-x^2)\\-i x(1-x^2)&-(1-x^2)^2\end{pmatrix}
=\frac13E_{2,0}+\frac{i}{15}B_{3,0}
$$
for input $(X,1,-1)$ and $n_yK_z$. The final map also checks the four transverse tensor coefficients for inputs $(X,1,\pm1)$. The supervisor requires four literal normalization flags and the transverse tensor check in addition to its existing complete-bundle authentication.

## Validation and proposed invocation

[runner-validation.json](runner-validation.json) captures 31 mocked supervisor tests passing in 3.259 seconds (3.417602 seconds process wall), with ResourceWarning treated as an error, and a successful shell syntax check. Source hashes match the frozen copies here. These are infrastructure tests; no scientific checker was imported and none of the new mathematical controls ran during preparation.

The proposed retry starts fresh on the same experiment, with the same 900-second wall limit, 2 GiB sampled process-group RSS threshold, one thread, Python 3.12/SymPy 1.14.0 environment, two archived reference pins and 2026-11-28 16:29 UTC cutoff. Runtime for a complete atlas remains unmeasured. It does not resume partial columns.

This package certifies no complete coefficient atlas, admissible perturbation, Euler pairing, additional nonlinear obstruction, canonical domain, Dirac classification or physical degree count. It changes neither manuscript nor accepted scientific results.
