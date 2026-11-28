# Atlas and domain manuscript checkpoint

This checkpoint integrates three accepted analytic results and the accepted coefficient atlas into both Paper I layouts. It does not include the unexecuted shift-complement checker being prepared separately. Journal submission remains held pending a supported convergence of the two papers.

- [Technical PDF](paper.pdf): 28 pages.
- [Single-column reading PDF](paper_reading.pdf): 48 pages.

The original canonical rank proposition and its sufficiently-small-deformation qualification are unchanged. The original local obstruction proposition and proof are also unchanged. The added transverse paragraph shows two further specified tangent-test pairs at $N=3$, $\epsilon=1/100$, each with $-1/2$ the longitudinal pairing. The transverse pairs are related by axial rotation and yield no independent-constraint count. The coefficient atlas is reported as a complete coefficient map, with the general Euler pairing on admissible histories left separate.

New Proposition 5 proves uniform spatial Gram invertibility on the fixed shell, with inverse norm at most $8/7$ in positive round-normalized coordinates. The following endpoint calculation gives the exact shift Green form and its annihilator for independently free retained descriptor values, acting on $c=W^{-1}p$. It keeps the fixed-deformation shift-complement inverse, full trace preservation, common canonical domain and final Dirac classification open.

## Evidence and source scope

The accepted inputs are the [atlas archive](../oblate-null-shift-atlas-pass-2026-11-28/README.md), [transverse derivation](../oblate-transverse-mixed-tangent-preparation-2026-11-28/README.md), [spatial Gram proof](../oblate-spatial-gram-regularity-2026-11-28/README.md), and [shift-adjoint trace proof](../oblate-shift-adjoint-traces-2026-11-28/README.md). The integration ran no scientific checker. The source pins and preserved-section comparisons are in [validation.json](validation.json).

The manuscript changes are the appended paragraphs in [the local-obstruction section](sources/sections/oblate_local_obstruction.tex), the new [spatial/domain section](sources/sections/oblate_spatial_domain.tex), and its inclusion in [the action appendix](sources/sections/nonlinear_action.tex). The source snapshots also include both entry files, the unchanged canonical section, and the two navigation files. The new section follows the local obstruction, so Proposition 4 retains its number.

Independent mathematical review found no scope or proof blocker. It caught a missing backslash in the kinetic-velocity expression, which was corrected before the final build. The review then confirmed the corrected source. The references are recorded in [review-notes.json](review-notes.json).

## Build verification

Each layout was built with `pdflatex -interaction=nonstopmode -halt-on-error` from `paper1/`. Six passes per layout are retained: the first pair exposed line-width problems in the new technical material, the second pair left one long archive path, and the final pair resolved them. The mathematical text did not change during those layout repairs.

Both final logs have zero overfull boxes, undefined references, multiply defined labels and fatal errors. Their nonfatal warning lines have the same classes and counts as the preceding manuscript checkpoint: 17 in the technical build and 14 in the reading build, including the existing metadata and technical float warnings. All console logs and exact command/timing records are preserved under `build/`; their raw whitespace is part of the archived bytes.

Root visually inspected the added material on technical pages 17--18 and reading pages 33--34. Both PDFs, all source snapshots and all build records are covered by [archive-manifest.json](archive-manifest.json). The durable mirror is byte-identical.
