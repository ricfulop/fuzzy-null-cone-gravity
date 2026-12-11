# Null-Cone Quantum Gravity: Master Technical Supplementary Reference

**Primary document:** [ncqg_technical_supplementary.pdf](ncqg_technical_supplementary.pdf)

**Author:** Ric Fulop, Center for Bits and Atoms, Massachusetts Institute of Technology

This folder owns the single-column Master Technical Supplementary Reference accompanying Papers I through VI of the Null-Cone Quantum Gravity series. It consolidates complete mathematical derivations, retired historical diagnostics from earlier drafts, the provenance-pinned empirical dataset catalog, the anonymous AWS S3 protocol for NASA's December 2026 Roman Space Telescope commissioning archive, the fail-closed verification rules, the reconciled Pure-`Init` Lean 4.36.0 declaration ledger, and copy-pasteable offline CPU reproduction commands.

## Contents of `ncqg_technical_supplementary.pdf`

1. **Series Overview, Unified Notation, and Four-Regulator Non-Conflation:** Reading order across Papers I to VI and companion methodology, master symbol and unit table, exact separation of regulators R1 through R4, and the higher-point parenthesization requirement.
2. **Paper I Full Derivations and Archived Diagnostics:** Occupation budget and conditional finite state count, uniform quadratic clock lower bound, variational vacuum mass conservation, oblate constraint ranks and time-jet codimensions, plus preserved two-loop scaling, Schwarzschild greybody evaporation, and Euclidean fuzzy-sphere HMC diagnostics.
3. **Paper II Full Derivations and Archived Diagnostics:** Continuum affine Bondi-Sachs Schur-complement reduction, exact Gaunt identities across 91 cubic and 337 quartic small-band tuples (and 4,518 zonal projections through L = 16), state compression, Dirichlet Brown-York cavity compactness, one-loop six-vertex structure, plus preserved sixth-order response, classical collapse, Leaver quasinormal-mode ringdown, and planar Page-curve benchmarks.
4. **Paper III Full Derivations and Archived Diagnostics:** Finite-N Cayley-Hamilton and Gauss-singlet thermal moment inequalities, eight-point Gauss-Radau semidefinite formulation, 99,124-state SU(2) reference, plus the preserved Section 6 two-block Born-Oppenheimer free-energy proxy (1e-14 Hessian eigenvalue floor).
5. **Papers IV and VI Full Derivations:** Spin-2 Stieltjes obstruction, nonlocal/Fakeon/discrete causality audits, audited six-point rational Ward and double-soft factorization (8 kinematic configurations; 8-leg explicitly open), 192 multi-Regge slopes (< 2), 160-digit disk secants, omitted one-loop cuts and subtractions, plus the complete algebraic proof of Paper VI's finite-shell partial-trace Lorentz obstruction and 2.77e19x coarse-area conditioning sensitivity.
6. **Paper V Particle-Cosmology, Baryogenesis, and Vacuum-Energy Equations:** Coupled two-loop tensor RGE equations, radiative stability (67-state base engine upgraded to 69 symmetry-closed states), post-inflationary axion and biased domain-wall annihilation scaling, off-shell flavored Dirac leptogenesis Boltzmann equations, and the open cosmological-constant obstructions (misaligned supersymmetry and 0/9 holographic dark-energy DESY5 fits).
7. **Empirical Dataset Archive and Public Roman AWS S3 Commissioning Protocol:** Complete 40-dataset table across 17 deterministic files from 0.25 GeV gluons to the cosmic horizon, observatory disambiguation, and the zero-credential AWS S3 metadata and Level-4 Parquet protocol for Roman commissioning programs 1054, 1062, 1084, and 1086 (strictly separated from January 2027+ routine science surveys).
8. **Cryptographic Verification Specification, Formal Lean 4.36.0 Ledger, and Offline Replay Guide:** Hardened fail-closed verifier rules (137/137 hostile vectors rejected, 3/3 permitted numeric spellings, 2/2 clean controls), reconciled 9,361 merged Pure-`Init` Lean 4.36.0 declarations (9,379 historical tally), 12/12 read-only formal cross-reference pins (320 declarations), and offline CPU reproduction commands for every manuscript.

## Files in this folder

- `ncqg_technical_supplementary.tex`: Complete LaTeX manuscript source.
- `references_supp.bib`: Synchronized BibTeX bibliography.
- `ncqg_technical_supplementary.pdf`: Deterministic compiled PDF reference.
- `reproduce.py`: Offline local CPU verifier (`--check`) and deterministic PDF builder (`--build`).
- `tests/test_supplement.py`: Automated pytest suite checking numerical parity against pinned JSONs on `main`, algebraic sanity identities, prose and PDF hygiene, clean LaTeX/BibTeX rebuild, and Git custody.

## Offline local CPU verification and build

Run all commands from `supplement/` on local CPU (zero cloud compute, zero network calls, zero remote writes). Requires Python 3 with `pytest`, TeX Live (`pdflatex`, `bibtex`), and Poppler (`pdfinfo`, `pdftotext`).

```sh
PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider
python3 -B reproduce.py --check
python3 -B reproduce.py --build
```

The `--check` and `pytest` commands rebuild the PDF inside a temporary directory without leaving `.aux`, `.bbl`, `.blg`, `.log`, `.out`, `.toc`, or Python bytecode files in the working tree. All primary numerical inputs are read from the committed repository archives pinned at base revision `8ae4e25ce59094b0a9005e48bd44e8be02d71f3c`.
