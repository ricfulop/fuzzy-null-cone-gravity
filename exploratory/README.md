# Exploratory Research Suites: 4D Graviton Bootstrap, Matrix Quantum Gravity, & Unification Moonshots

This directory contains the reproducible Python verification suites, Lean 4.36.0 formal proofs (`0 sorry`), audited reports (`report.md`), decision trails (`decisions.tsv`), and 300-dpi Arial-only figures generated across the Nov 30 – Dec 1, 2026 campaign. All code here is strictly isolated from [`paper1/`](../paper1/) and [`paper2/`](../paper2/).

## 1. Unification & Operator-Algebraic Synthesis (Lean 4 Verified)

| Suite | Lean 4 Proofs | Summary | Report |
| :--- | :---: | :--- | :--- |
| **Sprint 2 Front 4** (`observer_dressed_typeII1_prop3/`) | `5` (`0 sorry`) | Observer-dressed crossed-product Type $\mathrm{II}_1$ resolution of Paper II Propositions 2 & 3 (`8.5e7x` 2-body IR boost-defect collapse + `57x–135x` GSL tightening via smooth Gamma clock). | [report.md](observer_dressed_typeII1_prop3/report.md) |
| **Moonshot 3** (`unified_cavity_ii1/`) | `17` core / `24` decls (`0 sorry`) | Welds smooth-Gamma Type $\mathrm{II}_1$ algebra onto Paper II's pure-GR Dirichlet Brown–York cavity ($E_{\max}=R_*/G$) + braided $U_q(\mathfrak{sl}_2)_k$ corners: eliminates Postulate P1, derives P3 extensivity (`4 -> 2` UV postulates), `1.30e10x` cavity boost collapse, Kaul–Majumdar `c_log = -3/2`, live cooled-pulse GSL (`2.73e-14`), positive glued transfer operator `T_glue >= 7.97e-14`, and `65,536`-dim unitary Page curve (`4.44e-16` nats). | [report.md](unified_cavity_ii1/report.md) |

## 2. 4D Graviton S-Matrix Bootstrap & Causality Obstructions (`nonstring_4d_graviton/`)

| Suite | Summary | Report |
| :--- | :--- | :--- |
| **Attack 1** (`attack1_extremal_spectrum/`) | Exact zero-truncation coupled $(f,g,h)$ non-SUSY 4D graviton bootstrap (`p_max = 0.995`, `R = 8, 10, 12`); universal threshold pileup + fixed-$b$ eikonal plateau. | [report.md](nonstring_4d_graviton/attack1_extremal_spectrum/report.md) |
| **Attack 2** (`attack2_dynamical_eikonal_bh/`) | Finite-$s$ 4D dynamical eikonal + absorptive BH core bootstrap (`4,926` certified solves); unconstrained core converges dynamically to 4D Schwarzschild `J_BH ~ s^{0.990}`. | [report.md](nonstring_4d_graviton/attack2_dynamical_eikonal_bh/report.md) |
| **Attack 3** (`attack3_powerlaw_5pt_klt/`) | 110-digit 4-gate obstruction killing `14/14` local/KLT non-string tree families; concave-spectrum $D=4$ spinning ghost theorem; `112,876x` $D_4/D_{10}$ positivity gap. | [report.md](nonstring_4d_graviton/attack3_powerlaw_5pt_klt/report.md) |
| **Attack 4** (`attack4_nonprojective_sampling/`) | First non-projective 4D spinning graviton bootstrap; exact analytical Bessel ceiling `19.9754`; constant-$b$ quadratic zebra bands (`s ~ J^2`). | [report.md](nonstring_4d_graviton/attack4_nonprojective_sampling/report.md) |
| **Sprint 2 Front 1** (`sprint2_nonklt_5pt/`) | Exact leading-Regge isolation (`delta G_11 = 0`), Rank-1 `M_5^{VS}` (`7.25e-108`), Regime I vs II split, and Basis-Independent Cauchy Dispersion Law (`1.33e-12` on EH, `1.95e-3` on `VS-EH`). | [report.md](nonstring_4d_graviton/sprint2_nonklt_5pt/report.md) |
| **Sprint 2 Front 3** (`sprint2_as_bh_entropy/`) | `0/17` AS/IDG/LW/Fakeon models pass (`Phi_min = 0.9622`, 2-Point Spin-2 Stieltjes Obstruction); No Pure-Gravity $2\to N_{\mathrm{BH}}$ Self-Completion (`12/12` BH-disk Farkas infeasible; zero greyzone forces `M_new <= 0.6016 M_Pl,std` at `R=12`; zebra dissolution + `42.1%` island contraction). | [report.md](nonstring_4d_graviton/sprint2_as_bh_entropy/report.md) |
| **Moonshot 1** (`moonshot1_minimal_greyzone/`) | Minimal 4D greyzone inverse-design (`1,795` solves, `675` certified Farkas/conic witnesses): sub-linear $\gamma < 1$ Farkas-infeasible everywhere ($\gamma_c = 1.0$ forced); `J_max,grey <= 12` dead across `11/11` grids; purely absorptive greyzone ($\rho_{\max}=1$) triggers `>14.5x` reflective-mirror cliff (`0.3565 M_Pl,std` at `R=12`, `-70%` `g_0^max`). | [report.md](nonstring_4d_graviton/moonshot1_minimal_greyzone/report.md) |
| **Moonshot 2** (`moonshot2_regime2_finitewidth/`) | Hodges/BGK `W_{12\|345}` cure (`VS-EH` passes `5.84e-5`, Regime II honestly OPEN); finite-width 5-gate survivors (`VS + 5 H_3^{(2)}` ceiling `3.85 -> 4.53`, `c_Gamma >= 0.250`) vs Second-Sheet Ghost Persistence (`Coon`/`Curved` `0/20`); `3` new non-10D 4D helicity-split / $w_{1+\infty}$ windows. | [report.md](nonstring_4d_graviton/moonshot2_regime2_finitewidth/report.md) |
| **Moonshot 4** (`moonshot4_deep_qg_scorecard/`) | 26-model 6-gate 4D QG Master Scorecard (`2/26` Strings pass, `0/24` non-string/IR-EFT); coupled vertex-dressed AS `Phi_min = 1.8003` (`93,850` evals); anomalous-dimension $\eta_N = 0$ knife-edge (`1.30e-68` Oehme–Zimmermann); exact `5.013257 sigma_t` Fakeon/LW Ehrenfest–Wigner advance (`b_macro = 8.36/M`); exact Benincasa–Dowker Causal-Set UHP pole `s_* = (25.384 + 3.795i)/l_rho^2`. | [report.md](nonstring_4d_graviton/moonshot4_deep_qg_scorecard/report.md) |

## 3. Finite-$N$ Matrix Quantum Gravity & Emergent 4D Spacetime (Lean 4 + Modal GPU)

| Suite | Lean 4 Proofs | Summary | Report |
| :--- | :---: | :--- | :--- |
| **Sprint 2 Front 2** (`bmn_3mat_kms_bootstrap/`) | `6` (`0 sorry`) | Finite-$N$ 3-matrix Yang–Mills / BMN fuzzy-sphere thermal KMS bootstrap (`closed_deg8 + kappa_lmi`), `99,124`-state $SU(2)$ ED, and emergent $SU(3)$ short-range thermal entropic attraction (`dF_W = -1.50`). | [report.md](bmn_3mat_kms_bootstrap/report.md) |
| **Moonshot 5** (`mini_ikkt_4d_bootstrap/`) | `8` (`0 sorry`) | Exact $D=4$ $\mathcal{N}=1$ SUSY confinement cancellation (`1.58e-15`) exposing attractive `-3/8 Y_4/r^3`; $SU(2)$ rank-3 obstruction vs $SU(3)$ 4D separation; `15.4x` Pure $SO(4)$ YM KMS tightening (`36/36` GPU averages inside bounds); `72` Modal H100/A100 GPU ensembles (`>1000:1` Myers $(3+1)$D split; spin-2 `m_2/m_0 = 0.720` lightest quadratic mode yet strictly gapped). | [report.md](mini_ikkt_4d_bootstrap/report.md) |

## Quick Local CPU Verification (Zero GPU Launches)

```bash
# Verify all four Lean 4.36.0 proof suites (36 core theorems / 43 public declarations, 0 sorry)
lean exploratory/observer_dressed_typeII1_prop3/observer_dressed_prop3.lean
lean exploratory/bmn_3mat_kms_bootstrap/bmn3_su2_su3_theorems.lean
lean exploratory/unified_cavity_ii1/unified_cavity_ii1.lean
lean exploratory/mini_ikkt_4d_bootstrap/mini_ikkt_4d_theorems.lean

# Run local CPU pytest suites
pytest -v exploratory/bmn_3mat_kms_bootstrap/test_bmn3_algebra.py
pytest -v exploratory/unified_cavity_ii1/test_unified_cavity_ii1.py
pytest -v exploratory/mini_ikkt_4d_bootstrap/test_mini_ikkt_4d.py
```
