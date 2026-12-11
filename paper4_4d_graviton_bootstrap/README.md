# Null-Cone Quantum Gravity IV

**Primary Manuscript (Null-Cone Quantum Gravity IV)**

[Read the manuscript PDF](paper4_ncqg.pdf) · [LaTeX source](paper4_ncqg.tex) · [Bibliography](references_ncqg.bib)

*Causality Obstructions, Spin-2 Positivity, and Black-Hole Entropy Ceilings in Four-Dimensional Graviton Scattering*

The review edition presents conditional obstructions for tested amplitude families, a positive-measure spin-2 bound, and a mass ceiling in a finite black-hole absorption model. It includes independent six-point factorization and five-point disk checks on specified kinematics.

The one-loop analysis compares direct forward sewing with the transverse convolution and quantifies the loss from truncating the partial waves. It documents the backward-pole precision correction, the analyticity interval of the heavy contribution after infrared subtraction, and the effect of retarded phase factors on time delays in unitary optical dilations. Physical massless crossed cuts, ordered mixed-species Born amplitudes, triangle matching, independent non-KLT five-point amplitudes, eight-leg factorization, and all-loop sewing remain open.

## Build the primary manuscript

Run from this directory with pdfLaTeX and BibTeX installed. The fixed epoch sets the PDF timestamp to the evidence revision's commit time.

```bash
export SOURCE_DATE_EPOCH=1796959794 FORCE_SOURCE_DATE=1
pdflatex paper4_ncqg
bibtex paper4_ncqg
pdflatex paper4_ncqg
pdflatex paper4_ncqg
```

The manuscript appendix locates the evidence at revision [`2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3`](https://github.com/ricfulop/fuzzy-null-cone-gravity/tree/2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3).

## Archived manuscript

[Four-Dimensional Graviton S-Matrix Bootstrap, Non-String Causality Obstructions, and Black-Hole Entropy Ceilings](four_d_graviton_bootstrap.pdf) · [LaTeX source](four_d_graviton_bootstrap.tex) · [Calculations](../exploratory/nonstring_4d_graviton/)
