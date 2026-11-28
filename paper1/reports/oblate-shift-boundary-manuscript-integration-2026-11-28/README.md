# Fixed-shell inverse and boundary-form manuscript checkpoint

This checkpoint incorporates two accepted original-model results into both Paper I layouts:

- The [fixed-shell shift-complement certificate](../oblate-shift-complement-pass-2026-11-28/README.md) establishes the selected algebraic inverse throughout $r\in[1,2]$ at $N=3$, $\epsilon=1/100$. With the spatial Gram proof and seven exact kernel directions, the full shift block has rank 18 and nullity 7 at this background.
- The [curvature-Hessian boundary derivation](../oblate-curvature-hessian-boundary-preparation-2026-11-28/README.md) supplies the normalized formal bulk-Hessian Green form, zero-metric-value endpoint sufficiency, and an unconstrained axial example showing that lapse area traces alone are insufficient.

Read the [29-page technical PDF](paper.pdf) or the [50-page reading PDF](paper_reading.pdf). Both use the same mathematical section. The original sufficiently-small-deformation rank proposition and local-obstruction argument are unchanged. A common invariant canonical domain, nonlinear function-space inversion, physical null-boundary theory and final Dirac/physical degree count remain open.

## Validation

The changed section passed independent scientific review. The subsequent source edit only inserted a line-break opportunity into a long report path. Reversing that formatting edit reproduces the reviewed mathematical-source hash.

Each layout completed four pdfLaTeX passes. The first two passes exposed one overfull report-path line in the technical layout. After its repair, passes 3 and 4 have no overfull boxes, unresolved references, multiply defined labels or fatal errors. Reading pass 3 requested a rerun for changed labels; pass 4 resolved that request. Both final pass-4 logs have no rerun requests. Existing warning classes remain: 17 warning lines in the final technical log and 14 in the final reading log, comprising package/PDF-string warnings and technical-layout deferred-float warnings. All raw console logs and exact build commands/timings are preserved under `build/`.

Poppler confirms the page counts and extracts the fixed-shell argument and curvature-Hessian example from both PDFs. Root visually inspected technical pages 18-19 and reading pages 35-36; the new displays and report paths fit. This is a focused review of the changed pages, not a fresh visual audit of the entire manuscript.

The prior spatial Gram proposition/proof and shift-adjoint passage are byte-identical to the base revision. The canonical-rank and local-obstruction source files are entirely unchanged. `validation.json` records source hashes, supporting report pins, build checks, and PDF metadata. `review-notes.json` records the independent source reviews and the formatting-only change.

## Provenance and scope

Base revision: `76676d820064ca06d251b7f700f823ef0410e4a1`. The scientific result comes from run `ad98cd8e-b973-43be-acb3-801fa9a400d5` on frozen source `a4fc1ecaf90ad73a1d93ed052c9f935c41c473ff`; its accepted archive is separate. The boundary derivation was committed at `9f2179feaf47fc449f33d051226a8b6063eeae7b`.

No scientific checker was imported or executed for this manuscript integration, and no new experiment was launched. The eight source snapshots are the owning manuscript/navigation files used for this checkpoint, not a standalone copy of every figure or dependency; the base repository supplies unchanged assets. The manifest covers every package payload. The durable mirror is byte-identical.
