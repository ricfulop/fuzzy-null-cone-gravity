# Wave 20 Track 20A: G05 Enriques quotient, flux and parity

Explicit reconstruction of the G05 model (the Wilson-line SU(5) model of
arXiv:2308.13102, built in arXiv:1908.01913 and arXiv:1908.01110) and the
X19A test: descending G4, three families, massless hypercharge, quantization,
tadpole, parity, bulk exotics and the Kähler window.

**Result: G05 is OBSTRUCTED.** The section exchange that defines the quotient
acts on the I5 fibre over the GUT surface as the reflection j -> 3 - j of the
affine A4 diagram. The gauge algebra on the Enriques surface is sp(2) = so(5),
of rank 2. No invariant G4 carries chirality. See `report.md`.

## Layout

| Path | Content |
|---|---|
| `decisions.tsv` | Design gate D00-D10 (committed before heavy computation), later choices D11-D19 |
| `src/model.py` | Coordinates, involution, skew sections, the two explicit members, Tate polynomial |
| `src/involution.py` | Lifts Phi0 and Phi1, exact group law over Q, I5 component action |
| `src/geometry.py` | Fixed points, (4,6,12) points, Higgs nodes, B3 numbers, Hodge counts, Singular input |
| `src/euler.py` | Euler characteristic by Chern-class push-forward |
| `src/resolution_charts.py` | Blow-up charts of the U(1)-restricted SU(5) model |
| `src/nonminimal_fibre.py` | Leading-order model at the (4,6,12) points |
| `src/smooth_singular.py` | Groebner certificates at 32003, 32009 and over Q (passagemath-singular 10.8.15) |
| `src/flux.py` | Diagram automorphisms, weight map, zero-chirality lemma, fixed-fibre maps |
| `src/spectrum.py` | Bulk zero modes for the outer and inner twists |
| `src/tau_window.py` | tau of the quotient GUT surface on the invariant Kähler ray |
| `src/figures.py` | The figure |
| `src/handoff.py` | `handoff.json` and `evidence.json` |
| `lean/G05Fold.lean` | 23 theorems, pure Init, Lean 4.36.0 |
| `results/` | Every computed number (strict JSON) |
| `figures/` | `g05_folding_and_window.png` (300 dpi) and `.pdf` |
| `inputs/sources_manifest.tsv` | Papers, URLs, sha256 of downloads, lines used |
| `tests/test_g05.py` | Hygiene, headline numbers, mutations, handoff consistency, Lean |

## Reproduce

From this folder:

    python3 -B reproduce.py                       # about 75 s on one core
    pytest -p no:cacheprovider -W error -v tests  # about 2 min

`reproduce.py` sets the thread caps itself. The Singular stage runs through
`uv run --isolated --no-project --with passagemath-singular==10.8.15`.
Downloaded paper sources are not in this folder; their URLs and sha256 are in
`inputs/sources_manifest.tsv`.
