# Fixed-shell shift-complement checker preparation

This package freezes a reviewed checker for the original coefficient-Galerkin action at $N=3$, $\epsilon=1/100$, on $1\le r\le2$. **The scientific checker and its manufactured controls have not been executed.** No fixed-shell shift-complement certificate is claimed here. The [mathematical contract](../oblate-shift-complement-preparation-2026-11-28/README.md) specifies the proof obligations; the [spatial Gram proof](../oblate-spatial-gram-regularity-2026-11-28/README.md) supplies the separate inverse of $W$.

## Proposed proof

The checker reconstructs three finite-deformation augmented DeWitt Gram matrices of dimensions 16, 14 and 9, corresponding to $m=0,1,2$. It uses the actual finite oblate tangent embedding. Subtracting round tangent columns and dividing the selected shift columns by $\delta=\epsilon/r^2$ removes the round degeneracy without changing the zero set at positive $\delta$. The zero-deformation Schur complements must reproduce the pinned leading Gram matrices.

On the angular chart $-1<x<1$, harmonic amplitudes are real apart from explicit powers of $i$. Conjugation fixes the positive real $\sqrt{1-x^2}$ branch and reverses $i$. After a constant axial phase congruence, all matrix integrands must be exactly real. The implementation reduces their even parts to rational coefficient combinations of
$$
J_{n,k}(a)=\frac12\int_{-1}^1\frac{x^{2n}}{(1+a^2x^2)^k}\,dx,
\qquad a=\frac1{10r}\in[1/20,1/10].
$$
Alternating-series bounds at rational endpoints, together with monotonicity in $a$, enclose these moments on whole parameter cells. Scalar coefficient denominators must also be separated. A rational midpoint inverse $Q^{-1}$ is accepted only when the interval bound for $\|I-Q^{-1}\Gamma\|_\infty$ is strictly below one. All three blocks must cover the entire closed parameter interval without gaps. A singular midpoint or an inconclusive bound triggers bounded subdivision; it is not a mathematical zero result.

The fixed configuration permits 24 moment terms, subdivision depth at most 16, and at most 256 accepted cells per magnetic block. These are search limits, not established performance requirements. No estimate of scientific runtime has been measured.

## Controls and static review

There are 16 named manufactured control groups. Their subcases cover an indefinite nonsingular matrix, a norm bound equal to one, a singular midpoint, a missing interval, an interior matrix singularity, an interior scalar pole, unsupported angular denominators, a genuine imaginary residual, the finite DeWitt trace and density factors, both orders of an $m=1$ Hermitian phase anchor, the actual angular metric lowering, and the exact round tangent subtraction.

The radial fixture differentiates the original metric and shift at fixed $\epsilon$ before substituting $\epsilon=\delta r^2$ and applying the coframe scaling. Finite-deformation kernel fixtures reconstruct two real $m=0$ angular directions, two complex $m=1$ angular directions and the real $m=0$ radial descriptor $b=\lambda$ as retained tensors. Their seven real directions supplement the pinned kernel data. A separate catalog mutation rejects a changed selected-column list; it is a selection check, not a numerical rank calculation.

The remaining subcases check an exact $k=0$ moment, a nontrivial alternating remainder, failure of the remainder-ratio guard, and a JSON writer/reader round trip with rational numerator and denominator exceeding the interpreter's default integer-string limit. The formatter does not disable that global guard.

Two independent static reviews corrected the initial partial-fraction-dependent anchors, angular conjugation, and finite-deformation kernel targets before freezing the source. The final controls compare recomposed rational functions and canceled matrix differences. Static approval does not replace their execution in the proposed run.

## Execution and evidence

The supervisor authenticates eight local source/configuration files, two historical JSON inputs and the spatial Gram report. The historical data and report are independently bound to commit `ccc882e170c2088bc0ebbe8bb582bcaba8de2756`. The child runs from the authenticated snapshot under Python 3.12 and SymPy 1.14.0, using one thread, a 900-second wall limit and a 2 GiB sampled process-group RSS threshold. The authorization cutoff remains 2026-11-28 at 16:29 UTC. No remote or GPU job is part of this package.

The first 31 mocked supervisor tests passed in both the author and root validation runs. Subsequent static review corrected the phase plan and tightened the inconclusive export's denominator-power metadata. The final suite has 32 tests, including rejection of a missing, mistyped or inconsistent denominator-power bound on partial covers. These tests import only the standard-library supervisor and replace child execution, process-table and signal operations. The validation sidecars preserve both earlier records and the final test-time hashes; the scientific controls remain unexecuted.

The successful path declares 12 phase slots, including the repeated manufactured-control phase. A completed bounded search that remains inconclusive exports its completed blocks and failure reason, withholds all certificate pass flags, and ends the tracked verification unsuccessfully. Manufactured controls follow interval coverage in this implementation, so that inconclusive branch records zero executed controls. A timeout or structural failure may have no scientific export. All such evidence must be preserved separately from an accepted result.

On success the child serializes each cell's endpoints, rational midpoint matrix and inverse, and strict row bounds. The supervisor validates the evidence schema, coverage geometry, controls and source hashes. It does not independently recompute the scientific integrals or inverse-residual inequalities. Acceptance is published only after the final marker authenticates the execution and metrics records.

## Scope

A future accepted certificate would supply the algebraic shift-complement inverse throughout this fixed static shell, using the independently established spatial inverse. It would not prove a nonlinear operator inverse, choose or preserve a common boundary domain, complete nonlinear stabilization, establish a final Dirac classification, or count physical modes. It would not identify the original action with the reduction-first candidate. The manuscript checkpoint remains unchanged by this preparation.

The archive manifest covers every payload, including the reviewed source snapshots and validation records. The matching durable package is stored under `artifacts/paper1/oblate-shift-complement-checker-preparation-2026-11-28/`.
