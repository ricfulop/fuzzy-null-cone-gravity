# Odd lapse and endpoint compatibility manuscript checkpoint

Both Paper I layouts now include Proposition 6: the positive reduced odd lapse form on the original $N=3$, $m=0$, $\ell=1$ oblate shell at $\epsilon=1/100$, and its scalar Dirichlet inverse for prescribed smooth sources. The proof combines the [accepted sign certificate](../oblate-odd-lapse-sign-pass-2026-11-28/README.md) with the [analytical factorization](../oblate-odd-lapse-sign-preparation-2026-11-28/README.md). Thirty shared cells and eight control groups certify the negative Schur sign; the five- and six-column Grams have inertias (positive, negative) $(4,1)$ and $(4,2)$.

Read the [30-page technical PDF](paper.pdf) or [51-page reading PDF](paper_reading.pdf). The same section states the [original odd momentum-row condition](../oblate-constrained-trace-preservation-preparation-2026-11-28/README.md) with all hypotheses explicit: full metric Dirichlet values, Dirichlet lapse values and the free-shift momentum annihilator. It derives the two source compatibility conditions for zero slopes of the reduced lapse solution. These do not establish an invariant canonical domain or a physical constraint count.

## Validation

Independent source review accepted SHA-256 `a9a48575ed8e72c617b13d6911b16dbcb66417b90e5b45547ade82d2c92a9d4b`. The final section matches those bytes. The diff adds 41 lines and removes none; all previous section lines remain in their original order. The main manuscript, reading wrapper, nonlinear-action section, canonical-rank section and local-obstruction section are byte-identical to the base revision.

Each layout completed two pdfLaTeX passes, all exit zero. First-pass label rerun requests resolved in the second pass. Both final logs have no overfull boxes, unresolved references, multiply defined labels, rerun requests or fatal errors. Existing package/PDF-string and technical deferred-float warning classes remain. All four raw console logs and exact command/timing records are preserved under `build/`; [validation](validation.json) records their checks and the final warning counts.

Poppler verified page counts and extracted the new proposition and endpoint discussion from both PDFs. Root visually inspected technical pages 19-20 and reading pages 36-38: the new equations and report paths fit. This is a focused check of the changed pages, not a new visual review of the whole manuscript. [Review record](review-notes.json).

## Provenance and scope

Base revision: `b6a933b0e11b1886c94a3d1ce99b0d72316eb4c4`. The scientific result comes from run `1b70e176-1fea-49fe-acf5-4fa7486f08dd` on frozen source `cb0f04a0a4ade28b8d5237a89c191abba9f3a6f3`; the accepted evidence archive remains separate. Six supporting report pins and eight owning source snapshots are recorded in `validation.json`. These snapshots are not a standalone copy of unchanged figures and all manuscript dependencies; the base repository supplies them.

No scientific checker was imported or executed during this manuscript integration. There was no new experiment, no frozen-source change and no remote action. The original common-domain, nonlinear stabilization, physical null-boundary and final Dirac/physical-degree questions remain open. The [manifest](archive-manifest.json) covers every package payload, and the durable mirror is byte-identical.
