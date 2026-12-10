# Editorial and scientific review of Papers II and III

This record contains two internal referee passes. Referee A examined mathematical physics, general relativity and matrix-model claims. Referee B read for a scientist outside those fields. The final disposition is suitable for author review. The open scientific problems remain in the papers.

## Referee A

| Major revision | Disposition |
|---|---|
| The affine constraint inverse has a longitudinal zero mode. Specify the domain before interpreting the induced quartic. | Paper II gives the invertibility condition, derives the quartic by completing the square and states the unresolved zero-mode and quantum-measure requirements. |
| The older projection figure cannot establish the angular Gaunt defect. At higher order the binary product also depends on the parentheses. | Paper II derives the self-adjoint cubic identity and the half-product window, includes exact witnesses and gives all seven audited bands. Its state-space figure now accompanies the separate compressed resolvent and boost algebra. |
| The weak-field amplitude and strong-field runs speak to different limits. The Page model prescribes a corner space. | The paper gives normalized sampled tree residuals, the single-grid response caveat, the assumptions of the classical ringdown calculation, the evaporation splice and both input corner counts. No limiting amplitude or microscopic evaporation law is inferred. |
| Numerical conic endpoints, exact matrix identities and cutoff diagonalization have different error controls. | Paper III states the approximate solver statuses, uses the independent energy check and its cutoff dependence, and describes the scope of both Lean certificates. The raw JSON resolves the free benchmark discrepancy as relative mean-energy error. |
| The spin-one witness separates sizes, while the interblock result assumes a particular quadratic expansion. | The paper states the witness and the associated imposed relaxation separately. It names the core proxy behind the reported thermal residual, the numerical eigenvalue floor and the assumptions required to interpret the effective free energy. |

## Referee B

| Major revision | Disposition |
|---|---|
| Start with an experiment the reader can picture. Explain what changes when a calculation removes angular detail. | Paper II opens with two gravitational ripples and explains in words how a product of broad patterns can generate finer detail. Coordinates and projection are introduced before the reduction. |
| Explain gauge invariance and thermal ordering before giving operator inequalities. | Paper III introduces matrix changes of basis and the Boltzmann-weighted reversal of two measurements before defining its moment matrices. |
| Translate dense legacy plot captions and make the panels legible. | New captions identify the panels, observables and limitations. The Paper III vector panels are stacked or displayed separately within the single column. The six source PDF files retain their bytes and original legends. |
| Give nonexperts a concrete reason why numerical agreement is limited. | Paper II explains why a finite grid samples only some errors. Paper III identifies temperatures at which the finite oscillator trace begins to miss weight, and describes the finite-size crossover before discussing a spacetime limit. |

## Evidence and production checks

The exact evidence packet is generated from the pinned repository and the two archived Paper III JSON records. Its selected values round-trip as a recursive subset of the source JSON, with exact scalar equality. The angular table displays decimal renderings of exact rational squared deficits for seven bands. The independent calculation and original dictionary agree on the common rational channel entries. The diagonalization JSON is byte-identical to the original. The moment-results snapshot changes the machine-specific diagonalization pointer to its basename and preserves the remaining JSON values exactly. The source and snapshot checksums are in the evidence packet.

Lean 4.36.0 directly compiled the angular audit certificate and the three-matrix certificate. The first emitted 20 empty axiom lists. The latter emitted six reports listing the standard axioms used in each algebraic statement. The certificates verify their encoded finite statements. The replay rebuilds the manuscripts and checks source evidence without rerunning the dynamics, conic optimization or diagonalization.

The final pdfLaTeX and BibTeX outputs passed with zero errors, warnings, undefined references or citations, and overfull or underfull boxes. All 17 pages were rendered at 144 dpi and inspected for clipping, legibility and line and float placement. The conclusion of each paper begins after its last figure, keeping the final scope statement intact. The PDF and page-image checksums refer to the inspected builds.

| Edition | Inspected pages | Layout checks |
|---|---|---|
| II | 1 through 8 | Title and opener, equations, angular table, scattering and compression panels, collapse and radiation figure, conclusion and appendix |
| III | 1 through 9 | Title and opener, thermal equations, gauge comparison, three deformation panels, both interblock panels, conclusion and appendix |

The editorial scan counts zero prose flags, internal jargon matches, forbidden tokens, Markdown dashes, invisible characters and narrative TeX lists. The byte scan covers the staging files and filenames, including PDFs and PNGs, and checks extracted PDF text. Cited archival files remain at their pinned source paths.

## Replay

From either checked-in copy in a full Git checkout, run:

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```

The custody check inspects the ancestry and byte parity. It restricts the commit-diff scope test to commits touching either staged path. A fresh single-branch clone exercises a squash onto a main branch with unrelated commits before and after the squash.

Both copies on the feature branch and both copies after the simulated squash passed all 13 pytest checks and the full rebuild. In the simulation, the before, squash and after commits were `86f9232b`, `13ded941` and `090a8527`, respectively. The temporary clone was removed after verification. The digest replay used TeX Live 2026 and Poppler 25.08.0. The two copies each contain 38 files and agree byte for byte.
