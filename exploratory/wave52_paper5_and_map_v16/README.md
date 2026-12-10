# Wave 52 Track 2 · Paper V and Visual Map v16

Evidence is pinned to PR #101 at eea387767d2f5a73bf1229915cc41fff4e499398.
The Paper V preprint, Waves 1–51 synthesis and map present the cross-family
results at the same checkpoint. The R3 area calibration and inherited area
calibration are both retained. The production Regge maximum is 1.99813.

## Verify

Run from this lane or its repository mirror. Python 3, pytest, Lean 4.36.0,
pdfLaTeX, BibTeX, Poppler, Node.js and Chrome or Chromium are required. PDF
byte reproduction uses the same TeX distribution and fonts as the delivery.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B -m pytest -W error -p no:cacheprovider
python3 -B -W error reproduce.py --check
~~~

The checker reads the pinned Git objects directly. It computes the values
used in the three outputs, checks the inherited map against its pinned source,
binds the canonical parameter and gate digests, and regenerates the exact
delivery files. The evidence index records report and result digests at their
merge checkpoints. The PR table enumerates the requested range, including
the two dependency PRs absent from the pinned first-parent log.

The Lean arithmetic proofs use the historical subtotal and compare each
subsequent certificate manifest against archived public theorem declarations.
Each local statement has a live false equality mutation. The inherited
campaign subtotal is archival. This run recompiles the Wave 52 ledger.

The publication build checks the six archived Arial figures, the final TeX
diagnostics and the exact PDF bytes. A headless browser exercises keyboard and
click tab switching, all six pillar controls, prediction and PR filtering,
and historical map node controls. The seven final PDF pages were rendered
to temporary PNGs and visually inspected. The checks consume no remote or
Spark compute. The verification concerns archived measurements and document
integrity. The underlying physics calculations are the cited construction
and audit replays.

To regenerate after an intentional source edit, run
`python3 -B verify_facts.py --write` followed by
`python3 -B reproduce.py --build-pdf`.
