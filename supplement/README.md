# Null-Cone Quantum Gravity: Master Technical Supplementary Reference

**Primary document:** [ncqg_technical_supplementary.pdf](ncqg_technical_supplementary.pdf)

**Author:** Ric Fulop, Center for Bits and Atoms, Massachusetts Institute of Technology

This folder owns the single-column Master Technical Supplementary Reference accompanying Papers I through VI of the Null-Cone Quantum Gravity series. It consolidates complete mathematical derivations, retired historical diagnostics from earlier drafts, the provenance-pinned empirical dataset catalog, the anonymous AWS S3 protocol for NASA's December 2026 Roman Space Telescope commissioning archive, the fail-closed verification rules, the reconciled Pure-`Init` Lean 4.36.0 declaration ledger, and copy-pasteable offline CPU reproduction commands.

## Contents of `ncqg_technical_supplementary.pdf`

1. **Series Overview, Unified Notation, and Four-Regulator Non-Conflation:** Reading order across Papers I to VI and companion methodology, master symbol and unit table, exact separation of regulators R1 through R4, and the higher-point parenthesization requirement.
2. **Paper I Full Derivations and Archived Diagnostics:** Occupation budget and conditional finite state count, uniform quadratic clock lower bound, variational vacuum mass conservation, oblate constraint ranks and time-jet codimensions, plus preserved two-loop scaling, Schwarzschild greybody evaporation, and Euclidean fuzzy-sphere HMC diagnostics.
3. **Paper II Full Derivations and Archived Diagnostics:** Continuum affine Bondi-Sachs Schur-complement reduction, exact Gaunt identities across 91 cubic and 337 quartic small-band tuples (and 4,518 zonal projections through L = 16), state compression, Dirichlet Brown-York cavity compactness, one-loop six-vertex structure, plus preserved sixth-order response, classical collapse, Leaver quasinormal-mode ringdown, and planar Page-curve benchmarks.
4. **Paper III Full Derivations and Archived Diagnostics:** Finite-N Cayley-Hamilton and Gauss-singlet thermal moment inequalities, eight-point Gauss-Radau semidefinite formulation, 99,124-state SU(2) reference, plus the preserved Section 6 two-block Born-Oppenheimer free-energy proxy (1e-14 Hessian eigenvalue floor).
5. **Papers IV and VI Full Derivations:** Spin-2 Stieltjes obstruction, nonlocal/Fakeon/discrete causality audits, audited six-point rational Ward and double-soft factorization (8 kinematic configurations; 8-leg explicitly open), 192 multi-Regge slopes (< 2), 160-digit disk secants, crossed one-loop cuts with the backward-pole `sinpi(eg)` fix (37,400x forward-cut gain, `-238671.85392503`), the `0 < -t < 2 M^2` heavy-cut analyticity strip (slope `1.7087`), the `Delta^2` causal Breit-Wigner vs. two-sided EWS shift theorem, plus Paper VI's complete algebraic proof of the finite-shell partial-trace Lorentz obstruction, 2.77e19x coarse-area conditioning sensitivity, and edge-mode, matter-covariant, and observer-clock Lorentz stress tests (480-dim slab, `2 sqrt(2/3)`, `1.013e+5` shared-register boost residual, `3.32e+9` Lanczos norm).
6. **Paper V Particle-Cosmology, Vacuum Sequestering, and Palatini-Holst FRG Equations:** Coupled two-loop tensor RGE equations, radiative stability (67-state base engine upgraded to 69 symmetry-closed states), post-inflationary axion and biased domain-wall annihilation scaling, off-shell flavored Dirac leptogenesis Boltzmann equations, open cosmological-constant obstructions, causal-diamond vacuum sequestering (global and local four-form equations, nonlinear `sigma` `25/132` counterexample, `99/35840` radiation benchmark, EW/QCD diamond histories), chiral `Z_3` orbifolds (`a0 = -654, -634`) and exact `mod 2` parity barrier against `-129`, uncapped canonical scalar vs. CPL (`+2.746` gap), coupled `theta* + r_d(omega_b, omega_m)` fits, single 4D Palatini-Holst action (9/9 torsion/CS/corner identities, `5.33363e16 TeV` `4 pi` axial scale, `5.87150e41 Hz` extensive ringdown mode), and the decisive plateau `xi_E = -xi_inf` sign obstruction (`B_mat = +280.8`, `B_tot = +234.8`) ruling out 1-loop Wetterich Asymptotic Safety.
7. **Empirical Dataset Archive and Public Roman AWS S3 Commissioning Protocol:** Complete 40-dataset table across 17 deterministic files from 0.25 GeV gluons to the cosmic horizon, observatory disambiguation, and the zero-credential AWS S3 metadata and Level-4 Parquet protocol for Roman commissioning programs 1054, 1062, 1084, and 1086 (strictly separated from January 2027+ routine science surveys).
8. **Cryptographic Verification Specification, Formal Lean 4.36.0 Ledger, and Offline Replay Guide:** Hardened fail-closed verifier rules (137/137 hostile vectors rejected, 3/3 permitted numeric spellings, 2/2 clean controls), reconciled 9,569 merged Pure-`Init` Lean 4.36.0 declarations (9,361 baseline + 208 new zero-axiom theorems; 9,587 historical tally), read-only formal cross-reference pins (0 remote writes), and offline CPU reproduction commands for every manuscript and audited frontier dossier.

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

The `--check` and `pytest` commands rebuild the PDF inside a temporary directory without leaving `.aux`, `.bbl`, `.blg`, `.log`, `.out`, `.toc`, or Python bytecode files in the working tree. All primary numerical inputs are read from the committed repository archives pinned at base revision `2e6ebd772c36f6f740da8f6e2afa4dcfa628f4d3`.
