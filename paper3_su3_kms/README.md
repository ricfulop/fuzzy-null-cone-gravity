# Null-Cone Quantum Gravity III

**Primary Manuscript** · [Thermal Equilibrium in Finite Matrix Quantum Mechanics](paper3_ncqg.pdf)

The single-column review edition studies Cayley-Hamilton and Gauss singlet constraints in thermal moment relaxations for three bosonic matrices. A 99,124-state SU(2) singlet diagonalization calibrates the method and resolves a fuzzy-sphere crossover. The SU(3) calculations test the gauge sector and separate the numerical energy floors of the two matrix sizes.

[LaTeX source](paper3_ncqg.tex) · [Bibliography](references_ncqg.bib)

## Initial manuscript and research code

- [Preserved initial manuscript](su3_thermal_kms_bootstrap.pdf) and [LaTeX source](su3_thermal_kms_bootstrap.tex)
- [Three-matrix algebra, diagonalization and moment code](../exploratory/bmn_3mat_kms_bootstrap/) and [Lean 4 certificate](../exploratory/bmn_3mat_kms_bootstrap/bmn3_su2_su3_theorems.lean)
- [Four-matrix Mini-IKKT extension](../exploratory/mini_ikkt_4d_bootstrap/)
- [Archived numerical outputs](../exploratory/ncqg_papers_p2_p3_v2_staging/evidence_sources/) at revision `26d29d13d580c2a014bf83c50076253320c75c74`

## Build the review edition

From this directory, run

```bash
pdflatex paper3_ncqg
bibtex paper3_ncqg
pdflatex paper3_ncqg
pdflatex paper3_ncqg
```
