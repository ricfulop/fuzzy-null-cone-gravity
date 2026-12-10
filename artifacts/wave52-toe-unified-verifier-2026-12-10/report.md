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

## DGX Spark replay

The admitted replay ran on `spark-0808` using its aarch64 CPU for 281.52 seconds, with $0 paid spend. The 600,002-byte gzip snapshot descends directly from the slim base `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`. The replay checked 18 canonical and corner RGE points, the mass-degenerate controls, CP-normalized off-shell kinetics, all 98 AMD-01 invocations, area-scaled compact convergence, 50 exact KLT blocks, and 11 W292 horizon roots alongside the W292 and W411 perturbative calibrations. The 98 scores include 72 Desert cases, 8 negative controls and 18 Horizon and smooth-kernel scores with their registered outcomes.

The archive also includes the fresh 24-variant fragmentation sweep, no-scattering control, quadratures and wall histories, and the four-history spread. Six calls in the no-scattering control recovered under LSODA after a BDF divide-by-zero warning. LSODA emitted machine-step diagnostics. The accepted control gave $T_{\rm frag}=6.1221291475\times10^8$ GeV and agreed with the local BDF archive to about $1.6\times10^{-10}$ relative. The transport SHA-256 is `41feae5546af32cc54793e7226afaaa7cb0f0b516ca92fd86e28ae2033b053c0`. All 11 chunk digests and six uncompressed payload digests were verified. [Spark transport and ledger](results/spark_replay.json)

| Run | Slim snapshot commit | Terminal result |
| --- | --- | --- |
| `19dc4fbd-5084-4704-8784-c93118fde8ce` | `4458a864afc16f816ebc4f49a310af86cdc17f3c` | Missing tensor-oracle module at startup. |
| `e186ede1-34ec-4e46-9e5d-28fa7d1cbce8` | `00104e9dc90796335231a132ea25ac89b4388cd7` | All 18 RGE points completed. BDF stopped at the no-scattering control. |
| `8f99f9fc-c44b-4728-87af-911f1682307e` | `a5881c9ab60c19194a6fe6ac8fa7539ad61cb3fc` | The reheating child exited successfully. The parser stopped on a native diagnostic line. |
| `fd515cd9-35e7-416e-8e0e-2db87cf0ec7f` | `11af4d35fcdc80dfcb895ef47b48859f6d898b84` | Complete, verified and harvested. |

The accepted experiment ID is `b0d271a5-33c6-4897-abc6-00ab2e2a6f6b`. The earlier experiment ID is `fb9b5e71-4ae1-4ff9-b567-defc7093c8a8`.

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

From the committed repository lane or its byte-identical mirror, use Python 3 with pytest, matplotlib and Pillow, Lean 4.36.0, Git and Poppler `pdffonts`. Both the research branch and a full single-branch clone of squash-merged `main` verify the frozen SHA-256 digests, repository custody, archived Spark receipt and transport, all chunk and payload digests, and numerical parity against the pinned source commits. Both rebuild the card, compile the Lean statements and mutations, validate saved declaration and figure metadata, and run the frozen tamper tests. With the Task-0 commit in the checkout's ancestry, the verifier also checks its parent and research branch scope. With both compute commits present, it independently checks the slim ancestry, archive size and bundled source bytes.

```shell
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
python3 -B reproduce.py --check
```
