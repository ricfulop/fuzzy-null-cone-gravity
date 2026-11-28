# Fixed-shell odd lapse sign

**Accepted after independent scientific and provenance review.** Run `1b70e176-1fea-49fe-acf5-4fa7486f08dd` at source `cb0f04a0a4ade28b8d5237a89c191abba9f3a6f3` exported a positive reduced lapse bracket in the odd axisymmetric polar channel at $N=3$, $\ell=1$, $m=0$, $\epsilon=1/100$ on $r\in[1,2]$. [Raw certificate](outputs/odd-lapse-certificate.json) · [Archive status](archive-status.json)

The certificate records 30 shared cells covering $a=\sqrt{\epsilon}/r\in[1/20,1/10]$ and eight passing manufactured control groups. The first-cell inertia anchors have four positive and one negative direction for the five-column Gram, and four positive and two negative directions for the six-column Gram. The inferred Schur sign is $-1$. With $k(r)=-\delta^2 g(\delta)/(8r^2)$, the bracket weight is positive and the reduced odd Dirichlet form has a unique inverse for a prescribed source. The original generator endpoint traces, common invariant domain, physical inverse-norm bound, final Dirac classification and physical degree count remain open. [Child log](verification.log) · [Checker source](sources/verification/oblate_odd_lapse_sign_20261128/check_odd_lapse.py)

## Evidence and timing

The uncompressed certificate contains 1,052,521 bytes, SHA-256 `06874495508074860febfe2ebc101ba4e3ac8c912940e0ea1696a8d112e012ac`. Its 21 normalized upper-triangular moment specifications, full rounded entry intervals for both matrices on each cell, rational midpoints and inverses, row bounds, and first-cell congruence data permit exact replay. Independent exact rational replay checked all 60 midpoint inverse pairs, all 330 residual row bounds, both inertia congruences and the nested gap-free cover. The largest recorded strict bounds are approximately 0.9668572493 and 0.3747236641 for the five- and six-column matrices. Re-deriving the angular moment integrands and their entrywise enclosures was outside these audits. [Root audit](root-audit.json) and [review record](review-notes.json). [Raw certificate](outputs/odd-lapse-certificate.json) · [Terminal marker](terminal-evidence.json)

The single scientific child exited zero under Python 3.12.11 and SymPy 1.14.0. Supervisor elapsed time was 3.7745855001267046 s. The coordinator reported 5,509 ms for the framework run. Twelve process-group RSS samples peaked at 104,873,984 bytes under the 300-second, 2 GiB sampled limits. The final process-group probe returned ESRCH, with empty signal, cleanup-error and relay-error lists. [Execution](execution.json) · [RSS samples](resource-samples.json) · [Safe parent exit record](parent/exit.json)

The twelve frozen files match the launch commit and both post-run hash maps. The four historical dependencies also match their pinned Git blobs. The terminal marker authenticates the execution and metrics bytes, and the execution record and final child export event both bind the certificate digest. All 17 child progress records match the engine log byte for byte and in order, between the supervisor setup and terminal metrics. [Launch](launch.json) · [Metrics](metrics.json) · [Engine log](engine.log) · [File manifest](archive-manifest.json)

## Reduced inverse and endpoint compatibility

The [analytical factorization](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md) gives
$$
\mathcal B(F,H)=\int_1^2 k(r)(rF'-F)(rH'-H)\,dr,
\qquad k(r)=-\frac{\delta^2g}{8r^2}>0.
$$
The certificate supplies the previously missing sign on the entire shell. Smoothness and compactness make $k$ bounded away from zero, qualitatively; no numerical physical inverse-norm bound is claimed. Setting $F=ry$ converts the prescribed-source Dirichlet equation to $-(r^4ky')'=rb$, with $y(1)=y(2)=0$. This gives a unique smooth solution for smooth $b$ and the positive weak inverse for the corresponding dual sources.

This inverse concerns the extension of the compact-test scalar form. It does not supply the original generator endpoint conditions. For $B(r)=\int_1^r t b(t)dt$, both endpoint slopes vanish exactly when
$$
\int_1^2 r b(r)dr=0,\qquad
\int_1^2\frac{B(r)}{r^4k(r)}dr=0.
$$
The [original odd momentum-row condition](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md) requires $X_1'=\alpha_1'=0$ under full metric Dirichlet values, Dirichlet lapse values $\alpha=0$, and the free-shift momentum annihilator. The physical source could satisfy these two functionals. No bulk-compatible constrained shell counterexample, invariant common domain or final constraint count follows here.
