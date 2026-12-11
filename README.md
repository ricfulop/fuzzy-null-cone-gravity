# Null-Cone Quantum Gravity (NCQG)

**Author:** Ric Fulop, Center for Bits and Atoms, Massachusetts Institute of Technology.

Most approaches to quantum gravity split into two camps. String theory obtains clean graviton scattering by adding extra spatial dimensions and supersymmetry, at the cost of a vast space of competing vacua. Loop Quantum Gravity quantizes spatial geometry directly in four dimensions, but struggles to recover flat-space graviton scattering and Standard Model particle physics. **Null-Cone Quantum Gravity (NCQG)** takes a distinct third route that starts directly in four-dimensional Lorentzian spacetime and ties horizon quantum geometry, graviton scattering, and particle cosmology onto one falsifiable parameter point.

This repository presents the complete **Null-Cone Quantum Gravity (NCQG)** research series (`Paper 0` through `Paper VI`, `62` pages across the concise review manuscripts) alongside its 37-page [Master Technical Supplementary Reference](supplement/ncqg_technical_supplementary.pdf) (`99` pages combined across all eight canonical PDFs), preserved first-edition drafts (`228` archive pages), formal Lean `4.36.0` proofs, curated empirical datasets, and reproducible local CPU verification suites.

Across `55` falsification-first inquiry cycles, verified artifacts on `main` establish **9,361 merged Pure-`Init` Lean `4.36.0` source declarations** (`9,379` under the historical ledger tally with 18 unmerged early entries, zero `sorry`, zero extra axioms), **137/137 fail-closed verifier checks**, **12/12 read-only GigaLean pins** covering `320` indexed declarations (`0` VBM writes), **38,703,313,479 audited multi-model I/O tokens** across `469` sessions, **40 published empirical datasets** spanning `0.25 GeV` confinement scales to the cosmic horizon, a live zero-credential AWS S3 audit of NASA's public December 2026 **Roman Space Telescope** commissioning catalog (`830,952` listed objects, `0` body bytes downloaded), and **`$0` remote cloud GPU spend** across the final `46` cycles.

> **Scientific Scope:** Every manuscript, figure, and verification ledger separates formally proved theorems, certified finite-dimensional checks, and genuinely open physics frontiers. The four distinct regulators across the series (`R1` Paper I finite-matrix cutoff, `R2` Paper II continuum/Gaunt projected cutoff, `R3` renormalization group scale `k`, and `R4` discrete cavity representation level `k(A)`) are never equated. Finite-dimensional, tree-level, one-loop, or semiclassical checks do not constitute an unconditional proof of nonperturbative 4D quantum gravity, and December 2026 Roman commissioning data serve as engineering and pipeline calibration rather than cosmological or microlensing exclusions.

---

## Recommended Reading Order

1. **Methodology & Origins:** Start with [Paper 0](paper0_ai_discovery_methodology/paper0_ncqg_ai_methodology.pdf) to understand why we pursued a causal-diamond approach to quantum gravity and how adversarial multi-model AI agents, immutable pre-run verification gates, Lean `4.36.0` proofs, and read-only GigaLean search drove the work.
2. **Act 1 (Finite Diamonds, Continuum Interactions & Exact Obstructions):** Read [Paper I](paper1/paper1_ncqg.pdf) (finite causal-diamond state counts, clock floor, and angular obstructions), [Paper II](paper2/paper2_ncqg.pdf) (continuum constraint reduction, four-graviton trees, and Brown-York cavity requirements), and [Paper VI](paper6_finite_lorentz_obstruction/paper6_ncqg.pdf) (exact partial-trace obstruction to finite-shell Lorentz covariance with matter back-reaction, plus four-regulator separation).
3. **Act 2 (4D Graviton Scattering & Rival Exclusions):** Read [Paper IV](paper4_4d_graviton_bootstrap/paper4_ncqg.pdf) for spin-2 positivity, causality tests on rival proposals, six-point factorization, high-precision disk secants, and black-hole entropy mass ceilings.
4. **Act 3 (Standard Model, Cosmology & Experimental Falsifiability):** Read [Paper V](paper5/paper5_ncqg.pdf) for the shared particle benchmark, data comparisons across `40` empirical records (`0.25 GeV` to horizon scales), the live Roman AWS S3 commissioning audit, and prospective 2026 to 2030 observational falsifiers.
5. **Standalone Thermal Matrix Methodology & Complete Derivations:** Read [Paper III](paper3_su3_kms/paper3_ncqg.pdf) for finite-`N` `SU(2)`/`SU(3)` thermal KMS matrix bounds (independent numerical methodology), and consult the [Technical Supplementary](supplement/ncqg_technical_supplementary.pdf) for all complete mathematical proofs, retired draft sections, and cryptographic replay specs.

---

## Complete Series Overview (8 Canonical Documents, 99 Pages)

| Document | Title | Folder | Primary PDF | Length | Key Scope & Verified Results |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **Paper 0** | *Adversarial Multi-Agent Discovery in Theoretical Physics: Motivation, Verification Architecture, and Roadmap for Null-Cone Quantum Gravity* | [`paper0_ai_discovery_methodology/`](paper0_ai_discovery_methodology/README.md) | [Read PDF](paper0_ai_discovery_methodology/paper0_ncqg_ai_methodology.pdf) | `12p` | Audited `38.70B` I/O tokens (`469` sessions, `312.08` h), `252`-node map, `9,325` Lean baseline census, `12/12` GigaLean pins, `3` Arial vector figures, `7/7` CPU tests |
| **Paper I** | *Finite State Counting and Constraint Obstructions in Null-Cone Gravity* | [`paper1/`](paper1/README.md) | [Read PDF](paper1/paper1_ncqg.pdf) | `7p` | Area-bounded state count, uniform quadratic clock lower bound, vacuum mass conservation, oblate mixed-tangent obstruction; `23/23` archived CPU tests |
| **Paper II** | *Graviton Interactions in a Region Bounded by Light: Continuum Reduction and Finite Angular Resolution* | [`paper2/`](paper2/README.md) | [Read PDF](paper2/paper2_ncqg.pdf) | `6p` | Continuum Bondi-Sachs affine reduction, four-graviton KLT matching, exact Gaunt projection defects (`91` cubic / `337` quartic rational tuples), Dirichlet cavity requirements |
| **Paper III** | *Thermal Equilibrium in Finite Matrix Quantum Mechanics: Singlet Constraints and Fuzzy-Sphere Crossovers* | [`paper3_su3_kms/`](paper3_su3_kms/README.md) | [Read PDF](paper3_su3_kms/paper3_ncqg.pdf) | `7p` | Cayley-Hamilton & Gauss-singlet KMS bootstrap, 8-point Gauss-Radau matrix logarithm bound, `99,124`-state `SU(2)` control, `SU(3)` thermal crossover |
| **Paper IV** | *Causality Obstructions, Spin-2 Positivity, and Black-Hole Entropy Ceilings in Four-Dimensional Graviton Scattering* | [`paper4_4d_graviton_bootstrap/`](paper4_4d_graviton_bootstrap/README.md) | [Read PDF](paper4_4d_graviton_bootstrap/paper4_ncqg.pdf) | `9p` | Spin-2 Stieltjes positivity, Fakeon/Lee-Wick/causal-set obstructions, audited 6-pt rational Ward/factorization, `192/192` dressed Regge `< 2`, `160`-dps disk secants (`S <= 1600`), entropy ceiling |
| **Paper V** | *Matter, Scattering, and Horizons in Regions Bounded by Light* | [`paper5/`](paper5/README.md) | [Read PDF](paper5/paper5_ncqg.pdf) | `14p` | Shared benchmark across `40` datasets (`6` Arial vector figures), `9,361` Lean census, full-precision BLAS bounds, live Roman S3 commissioning audit (`830,952` objects), 2026 to 2030 falsification tables |
| **Paper VI** | *Null-Cone Quantum Gravity VI: An Exact Partial-Trace Obstruction to Finite-Shell Lorentz Covariance with Matter Back-Reaction* | [`paper6_finite_lorentz_obstruction/`](paper6_finite_lorentz_obstruction/README.md) | [Read PDF](paper6_finite_lorentz_obstruction/paper6_ncqg.pdf) | `7p` | Exact partial-trace identity `Tr_G R_xy = -i D_G lambda_eff T`, top-shell split (`1.40e-12` interior vs `164.95`), `2.77e19x` coarse-area conditioning sensitivity, `R1` to `R4` theorem, `19/19` tests |
| **Technical Supplement** | *Null-Cone Quantum Gravity: Complete Mathematical Derivations, Archived Diagnostics, and Verification Protocol* | [`supplement/`](supplement/README.md) | [Read PDF](supplement/ncqg_technical_supplementary.pdf) | `37p` | Unified derivations, retired drafts from Papers I to IV, full Paper VI proof, cosmology/RGE equations, `40`-dataset table, live Roman S3 protocol, fail-closed `9,361`-decl Lean & replay spec |

---

## Preserved First-Edition Archives (228 Pages)

All original draft manuscripts, reports, and simulation scripts remain intact in their canonical folders for full provenance:

| Archived Work | Folder | Preserved PDF | Pages | What Remains Preserved Inside |
| :--- | :--- | :--- | :---: | :--- |
| **Paper I (Technical & Reading Editions)** | [`paper1/`](paper1/README.md) | [Technical PDF](paper1/paper.pdf) / [Reading PDF](paper1/paper_reading.pdf) | `36p` / `64p` | Two-loop scaling diagnostics, Schwarzschild greybody checks, fuzzy-sphere HMC, `69` original Lean 4 proofs, `closure_20261129` tests |
| **Paper II (Working Draft v0.5.2)** | [`paper2/`](paper2/README.md) | [Draft v0.5.2 PDF](paper2/paper2_einstein_gravity.pdf) | `61p` | Fixed-grid sixth-order response bookkeeping, 3+1 collapse, Leaver QNM ringdown, planar Page curves, `200` CPU tests |
| **Paper III (Initial Draft)** | [`paper3_su3_kms/`](paper3_su3_kms/README.md) | [Initial PDF](paper3_su3_kms/su3_thermal_kms_bootstrap.pdf) | `23p` | Two-block Born-Oppenheimer free-energy calculation (`1e-14` Hessian floor), early `SU(2)`/`SU(3)` moment tables |
| **Paper IV (Initial Draft)** | [`paper4_4d_graviton_bootstrap/`](paper4_4d_graviton_bootstrap/README.md) | [Initial PDF](paper4_4d_graviton_bootstrap/four_d_graviton_bootstrap.pdf) | `44p` | Full 4-gate tree scan, 70-digit Fakeon/IDG/AS/BD tables, extended high-energy dispersion derivations |

---

## Five Core Frontiers & Audited Status

| Frontier | Current Audited Status | Key Quantitative Result & Primary Reference |
| :--- | :--- | :--- |
| **1. Vacuum Energy & Dark Energy** | **Open** | Misaligned supersymmetry achieves `33.98` and `61.35` dex UV oscillator cancellations (`tau_2 = 0.08, 0.05`), while EW/IR thresholds stay open, integer-lattice matching misses `-129` (`-132096/7`), and `0/9` holographic fits clear DESY5 ([Paper V](paper5/paper5_ncqg.pdf)). |
| **2. Finite-Shell Lorentz Covariance** | **Exact Obstruction Proved** | Perturbative `A^{-2}` decoupling holds in the compact interior (`1.40e-12` vs `164.95` top shell at `A=2^{23}, N=24`), while any Hermitian gravity-side deformation fails under prescribed matter insertion (`||R_xy||_2 >= |lambda_eff| ||T||_2`, complement amplification `>= N/6`), pointing to non-factorized edge modes ([Paper VI](paper6_finite_lorentz_obstruction/paper6_ncqg.pdf)). |
| **3. One-Loop Eikonal & Dispersion** | **Partially Scoped** | High-precision (`160`-dps) disk secants decay cleanly below `2.0` (`1.1567` to `1.8262` at `S=1600`); crossed-channel discontinuities, full inelastic sums, triangle matching, and dispersive subtractions remain open ([Paper IV](paper4_4d_graviton_bootstrap/paper4_ncqg.pdf)). |
| **4. Finite Radiation Entropy & 6-Point Trees** | **Verified Finite** | Covariant basis invariance holds within `7.42e-14` over `512` protocol-consistent rotations; BLAS vs 60-digit discrepancy bounded at `1.143e-23` / `3.804e-16`; six-point rational Ward and double-soft factorization verified across `8` kinematic configs with `192` Regge slopes `< 2` (`8`-leg open) ([Paper V](paper5/paper5_ncqg.pdf)). |
| **5. Four-Regulator Non-Conflation** | **Verified Exact** | `R1` (Paper I Galerkin), `R2` (Paper II binary Gaunt projection), `R3` (RG scale `k`), and `R4` (cavity level `k(A)`) operate on distinct domains and cannot be equated ([Paper VI](paper6_finite_lorentz_obstruction/paper6_ncqg.pdf), [Technical Supplement](supplement/ncqg_technical_supplementary.pdf)). |

---

## Empirical Data, Live Roman Audit, Presentation & Map

- **Empirical Dataset Archive & Figures (`40` datasets in `17` files):** [`exploratory/ncqg_experimental_data_figures/`](exploratory/ncqg_experimental_data_figures/README.md) (compiled into Paper V's six Arial-only zero-raster figures covering `0.25 GeV` confinement through GWTC-5/EHT horizons and CMB/DESI cosmology).
- **Live Roman Space Telescope Public AWS S3 Audit:** [`paper5/roman_s3_commissioning_audit.py`](paper5/roman_s3_commissioning_audit.py) enumerates `830,952` public December 2026 commissioning objects (`53,773,136,184,820` bytes across programs `1054`, `1062`, `1084`, `1086`, zero body bytes read) via `s3://stpubdata/roman/public/`.
- **Hardened Verification Suite & Reconciled Master Ledger:** [`exploratory/wave55_schema_v5_v4_closure/`](exploratory/wave55_schema_v5_v4_closure/report.md) (`137/137` fail-closed hostile vectors, `3/3` numeric spellings, `2/2` clean controls, `12/12` read-only GigaLean pins covering `320` declarations, `9,361` merged Pure-`Init` Lean `4.36.0` declarations / `9,379` historical tally).
- **MIT Presentation & Interactive Campaign Explorer:** [MIT Talk PDF (`33p`)](presentations/mit-2026-12-01/MIT_Quantum_Gravity_Talk_2026-12-01_v2.pdf), [Visual Map v16 (`252` nodes HTML)](presentations/mit-2026-12-01/campaign_visual_map_v16.html), and [Telemetry Baseline JSON](presentations/mit-2026-12-01/campaign_metrics_audit_v2.json).

---

## Offline Local CPU Verification (`$0` Remote GPU Spend)

All commands below run offline on local CPU without launching remote GPUs or performing external writes (see each folder's `README.md` for prerequisites):

```sh
# Paper 0 (methodology, telemetry invariants, 3 Arial figures, 12p PDF)
(cd paper0_ai_discovery_methodology && PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider && python3 -B reproduce.py --check)

# Paper I (7p review PDF rebuild + 23/23 offline closure tests; see paper1/README.md for optional fixture symlink)
(cd paper1 && pdflatex paper1_ncqg && bibtex paper1_ncqg && pdflatex paper1_ncqg && pdflatex paper1_ncqg)

# Paper II (6p review PDF + 91 cubic / 337 quartic rational Gaunt identities)
(cd paper2 && pdflatex paper2_ncqg && bibtex paper2_ncqg && pdflatex paper2_ncqg && pdflatex paper2_ncqg && python3 -B verification/common_regulator_identities.py)

# Paper III (7p review PDF) and Paper IV (9p review PDF)
(cd paper3_su3_kms && pdflatex paper3_ncqg && bibtex paper3_ncqg && pdflatex paper3_ncqg && pdflatex paper3_ncqg)
(cd paper4_4d_graviton_bootstrap && pdflatex paper4_ncqg && bibtex paper4_ncqg && pdflatex paper4_ncqg && pdflatex paper4_ncqg)

# Paper V (14p PDF, 6 Arial figures, offline Roman S3 snapshot, 15/15 tests)
(cd paper5 && PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider tests/test_paper5.py && python3 -B reproduce.py --check)

# Paper VI (7p theorem letter, exact partial-trace checks, 2 Arial figures, 19/19 tests)
(cd paper6_finite_lorentz_obstruction && PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider tests/test_paper6.py && python3 -B reproduce.py --check)

# Technical Supplementary (37p reference, parity & algebraic checks, 6/6 tests)
(cd supplement && PYTHONDONTWRITEBYTECODE=1 pytest -q -p no:cacheprovider tests/test_supplement.py && python3 -B reproduce.py --check)

# Schema v5 v4 Verifier & Waves 1-55 Reconciled Master Ledger (13/13 tests)
(cd exploratory/wave55_schema_v5_v4_closure && PYTHONDONTWRITEBYTECODE=1 pytest -q -W error -p no:cacheprovider && python3 -B reproduce.py --check)
```

---

## Repository Organization & License

- Each paper owns its manuscripts, figures, verification scripts, and archived reports inside its dedicated folder (`paper0_ai_discovery_methodology/`, `paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`, `paper5/`, `paper6_finite_lorentz_obstruction/`, `supplement/`).
- Exploratory proof certificates, adversarial audits, and datasets live in [`exploratory/`](exploratory/README.md) with matching mirrors in `artifacts/`. Presentation decks and interactive visual maps live in `presentations/`.
- MIT License, see [LICENSE](LICENSE).
