# Wave 52 Finish Line A unified verifier

The Schema v4 card binds six numerical and algebraic pillars at the PR #101 merge `eea387767d2f5a73bf1229915cc41fff4e499398`. The benchmark uses the C1a-N1 pure-Dirac spectrum, with weighted species count 411, thermal count 186, supertrace −129, and one PQ domain wall. The low-energy endpoint at 0.25 GeV identifies the confining gluon regime. The high-energy endpoint at 20 reduced Planck masses belongs to the registered eikonal model. The card records distinct Paper I and Paper II nonlinear regulators, a separate RG scale `k`, and a separate integer cavity level `k(A)`. [Parameter card](results/toe_parameter_card.json) · [Evidence](results/evidence.json)

## Physical results and scope

| Pillar | Verified statement |
| --- | --- |
| INV-1 SM48 | All 4,608 registered current-current tensors carry zero baryon number. Both proton-decay operator projections and all eight anomaly traces vanish. Lepton triality and the assigned $B-L$ charges protect the pure-Dirac model and give $m_{\beta\beta}=0$. |
| Principal3D, cavity and Page | The inherited area floor of 1,163,623 Planck areas uses the smooth-kernel calibration. The W48-calibrated floor is 1,177,177.75 and both lie below $2^{21}$. The compact projected commutator and adapted intertwiner decay as $A^{-2}$. The fitted entropy coefficient is −1.500005. All 128 rotations retain a nonzero ablation signal. The signed step-7 difference takes both signs for each tested sector and cavity level. |
| Smooth scattering and KLT | The smooth four-point scan has no resolved linear negatives in 72,846 registered entries. The 50 exact KLT residue blocks are PSD in the registered $n=1,\dots,5$ basis, with normalized determinant $+1/72$ at $n=1,J=3$. The registered five-point Ward, soft, collinear and double-soft tests pass. The 24 production Regge rows peak at 1.9980665003. The sampled central-photon and central-fermion maxima round to 1.50058 and 1.25237. Alternative finite-energy prescriptions allow overshoot. The protected Wilson channels $c_{hh}$ and $c_{R^2}$ vanish. |
| Eikonal and 3PM | The archived positive delay to $20 M_P$ uses the phase with the one-loop box remainder omitted. A3 records the negative delay bound at the matched subtraction anchor. A4 and A5 record the magnitude and absorption of the remainder. A7 records negative delay in the IR variant and after removing universal Shapiro dominance. A13 retains the endpoint dependence of the W292 mass root, which reaches $0.00430828 M_P$ at $\alpha=1000.5$. The W411 perturbative calibrations are $3.989027\times10^{16}$ GeV for W48 and $4.012194\times10^{16}$ GeV for the smooth kernel. |
| Unified Desert/Cosmo R5 | The baseline grids pass 125/125 and 343/343 with mass splitting. The degenerate control clears the proton floor at 0/27. Both VL Yukawa blocks have rank two and zero stable VL states. The PQ assignment gives $f_a=1.9016\times10^{11}$ GeV and $\Omega_a h^2=0.119994$. Live AMD-01 scores all 72 baseline cases and rejects 8/8 controls, of which four fail scope or input validation. |
| Coupled audit | F0, F1, F2, F3 and F123 retain closure in the pinned counterfactual audit. CP-normalized off-shell $\Phi_2$ kinetics give $\sin\delta=0.646933$, $\Delta N_{\rm eff}=0.138538$ and $T_{\rm dec}=2.02194\times10^7$ GeV. The covariant two-field baseline gives $n_s=0.964896$, $r=0.003567$ and $A_s=2.07767\times10^{-9}$. The spurion-extended shift in $M_U$ is $-1.88865\times10^{-7}$ relative, with maximum FCNC reference ratio $1.92790\times10^{-23}$. |

The finite-shell Theorem A UV edge has norm 193.4054. The W49 Moonshot W1 and W2 obstructions and W4 graviton-loop, eternal-inflation and non-circularity walls remain in the structural quarantine. The benchmark leaves a uniform Regge remainder, a full box-corrected eikonal derivation, and full dynamical four-dimensional gravitational consistency open.

## Tamper and formal checks

The Task-0 freeze `8992928ab2804b13eff4eca43b6a0016a52092b5` fixes the source digests, reducer and tests. The unaltered packet passes, and all 38 registered tamper vectors fail closed. The inputs include 4 legacy, 18 escalated, 10 Level-3 and 6 Horizon vectors. The six Horizon cases repack the transport and recompute its ledger, including the forged run ID and commit. The reducer binds the metadata to the pinned packet and checks the normalized KLT determinant. The Level-3 checks bind both Yukawa records, reject nonfinite leaves, reconstruct rank-two singular values against rates and lifetimes, and compare fresh quadrature, reheating stress, wall and four-history output with the archived values. [Frozen design](design_gate.json) · [Frozen reducer](verdict.py) · [Tamper tests](tests/test_gate.py)

The Pure-Init Lean 4.36.0 certificate compiles using `lean -j1`. It covers exact charge and species arithmetic, the normalized KLT residue, the finite Regge, stress and cavity bounds, the Page sign intervals, and other cross-pillar implications of the pinned numerical intervals. It has 91 theorems and 91 live rejected statement mutations, zero warnings, zero explicit imports and zero unfinished proofs. Its statement audit enumerates the axioms for each theorem. The nine GigaLean records are read-only declaration metadata. The stored index commit for this repository is PR #100, even though the numerical benchmark is anchored at PR #101. [Lean certificate](lean/ToEUnifiedMaster.lean) · [Lean audit](results/lean_audit.json) · [GigaLean pins](results/gigalean_crossref.json)

## Figures

The figures show deterministic archived values, finite sampled ranges and controls. Each PDF embeds Arial only, and each PNG is 300 dpi. All five final PNGs were visually checked for label overlap and clipping. [Figure data](results/figure_data.json)

| Figure | PDF | PNG |
| --- | --- | --- |
| Energy anchors and horizon-dependent species roots | [PDF](figures/01_scale_and_species.pdf) | [PNG](figures/01_scale_and_species.png) |
| Compact defects and signed Page response | [PDF](figures/02_cavity_and_page.pdf) | [PNG](figures/02_cavity_and_page.png) |
| KLT and finite double-Regge checks | [PDF](figures/03_regge_and_klt.pdf) | [PNG](figures/03_regge_and_klt.png) |
| Desert unification and quartic grids | [PDF](figures/04_desert_grid.pdf) | [PNG](figures/04_desert_grid.png) |
| Fragmentation variants and wall temperatures | [PDF](figures/05_reheating_and_walls.pdf) | [PNG](figures/05_reheating_and_walls.png) |

## Offline verification

From this directory or its byte-identical mirror, use Python 3 with pytest, matplotlib and Pillow, Lean 4.36.0, Git and Poppler `pdffonts`. The offline check re-verifies committed Git objects, rebuilds the card, matches the archived Spark result, recompiles the Lean statements and mutations, validates the saved declaration metadata and checks figure metadata. It also runs the frozen tamper tests.

```shell
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```
