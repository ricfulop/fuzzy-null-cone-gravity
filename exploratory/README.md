# Exploratory Research Suites: 4D Graviton Bootstrap, Matrix Quantum Gravity, & Unification Moonshots

This directory contains the reproducible Python verification suites, Lean 4.36.0 formal proofs (`0 sorry`), audited reports (`report.md`), decision trails (`decisions.tsv`), and 300-dpi Arial-only figures generated across the Nov 30 – Dec 2, 2026 campaign. All code here is strictly isolated from [`paper1/`](../paper1/) and [`paper2/`](../paper2/).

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

## 4. Grand ToE Bridges (`toe_bridges/`, Bridges A–E)

Cross-paper phenomenological, S-matrix, cosmological, critical-dimension, and tensor-spectrum geometry unification suites documented in [`toe_bridges/README.md`](toe_bridges/README.md):

| Suite | Lean 4 Proofs | Tests (`pytest`) | Summary | Report |
| :--- | :---: | :---: | :--- | :--- |
| **Bridge A** (`toe_bridges/bridgeA_ds_p2_p4/`) | `9` core / `14` decls (`0 sorry`) | `7/7` | Positive Dark Energy ($\Lambda > 0$) SdS static patch ($A_b + A_c < A_{\mathrm{dS}}$, `2/3` Nariai saturation), $k_{\mathrm{dS}} = \pi k_{\mathrm{BY}}$ (`118.86` decades headroom), `41.95x` Nariai GSL tightening, `1.301e10x` boost collapse (`0.9865` survival), and exact Horowitz–Polchinski `P2 <-> P4` law (`VS` crossing $M_{\mathrm{corr}} = 7.3851\,M_{\mathrm{Pl,std}}$, `k_BY = 782.2`). | [report.md](toe_bridges/bridgeA_ds_p2_p4/report.md) |
| **Bridge B** (`toe_bridges/bridgeB_sm_gravity_bootstrap/`) | — | `5/5` | Coupled photon–graviton WGC/BH bounds (`25/25` controls, `k2_max = 0.6784`, `99/99` Modal CPU tasks), exact SM ($N_{\mathrm{sp}} = 118, N_T = 283$) $N_{\mathrm{sp}}^{-1/4}$ species-scale tail (`p_tail = 0.2500`, `7.68e17–1.80e18` GeV vs. Compton `p = 0.500`), and Moonshot 2 SM gauge survival (`10/10`). | [report.md](toe_bridges/bridgeB_sm_gravity_bootstrap/report.md) |
| **Bridge C** (`toe_bridges/bridgeC_last_nonstring_verdict/`) | — | `8/8` | Window (iii) Bosonic $R^3$ ($a_3 = 0.65$) killed on 3 grounds (CEMZ `-1.2744e-2`, Attack 1 `-0.21766`, 5-pt `[12]` poles); `n=2..5` multi-level Cauchy + `3x3` Gram closes `c < 0` in Regime I-A; two positive-$c$ helicity-split windows survive with forced `1/[12]` soft-collinear poles. | [report.md](toe_bridges/bridgeC_last_nonstring_verdict/report.md) |
| **Bridge D** (`toe_bridges/bridgeD_critical_ikkt/`) | `10` core / `10` decls (`0 sorry`) | `5/5` | Critical $D=10$ Type IIB IKKT uniquely sets $\mathrm{STr}(M^4), \mathrm{STr}(M^6) \to 0$ (`-2.27e-13`, `3.64e-12`), isolating pure Einstein `-15/16 v^4/r^7` (`0.000` err vs. 400k modes); 6D GW `(S^2)^3`/`(T^2)^3` branes give exact `(+3,-3,0)` 3-generation SM chiral index + 4-anomaly cancellation; `91` Modal H100 production GPUs. | [report.md](toe_bridges/bridgeD_critical_ikkt/report.md) |
| **Bridge E** (`toe_bridges/bridgeE_tensor_spectrum_geometry/`) | `8` core / `10` decls (`0 sorry`) | `7/7` | Audits tensor-spectrum geometry: rules out speedup for fixed-$N$ HMC/KMS/SDPB while proving/verifying CAT(0) $\mathbb{H}^2$/CVZ (`-0.227 / -0.315`) vs. $S^2$/dS (`+1.0`), area $R_*^{2.04}$ vs. Steiner mean width $R_*^{1.02}$, Theorem 4.1 integer crossing (`0` err), $SU(2)$ BMN ED (`<= 0.393%`), and finite-$k$ Plücker breaking (`S13 = 0.6422` at $k=4$). | [report.md](toe_bridges/bridgeE_tensor_spectrum_geometry/report.md) |
| **Overnight Audits** (`overnight_audits/`) | `—` | `4/4` | Isolated parity & fixed-$k_{\max}$ checks for Bridges A & E cleanly wired against post-PR main baselines. | [audit_bridge_a_and_e.py](overnight_audits/audit_bridge_a_and_e.py) |
| **Wave 7 Smooth Ceiling** (`wave7_smooth_ceiling_covariance/`) | `15` theorems (`0 sorry`) | `4/4` | Resolves smooth de Sitter covariance ceiling (`0.1303` unconstrained vs `0.02551` bounded-$k_{\max}$ GSL), Pareto tradeoffs, and Bridge A parity. | [report.md](wave7_smooth_ceiling_covariance/report.md) |
| **Wave 7A Non-String Verdict** (`wave7a_nonstring_verdict/`) | `49` theorems (`0 sorry`) | `4/4` | Extends coupled `2x2` `110`-dig scan to `n=12` and helicity-split `80`-dig scan to `n=28`; audits `n_exact=3` Cauchy (`orth` vs open `VS-EH`). | [report.md](wave7a_nonstring_verdict/report.md) |
| **Wave 7C Bridge B/C Audit** (`wave7c_bridge_bc_audit/`) | `6` theorems (`0 sorry`) | `4/4` | Read-only independent verification confirming Bridge B & C invariance, Regime I-A `c < 0` closure, and open degenerate Regime II slices. | [report.md](wave7c_bridge_bc_audit/report.md) |
| **Wave 8 Wall 1** (`wave8_wall1_nonmhv_5pt_bootstrap/`) | `9` theorems (`0 sorry`) | `8/8` | Non-MHV 5-pt BCFW/soft (`xi_dep = 0.96569` on `Win2`) and double-pole rank-1 factorization separating `Pure_EH`, `TypeII_VS`, `Heterotic_KLT`. | [report.md](wave8_wall1_nonmhv_5pt_bootstrap/report.md) |
| **Wave 8 Wall 2** (`wave8_wall2_nonstring_matrix_gravity/`) | `7` theorems (`0 sorry`) | `7/7` | Planar matrix SDP bootstrap (`59/61` controls) and bosonic NT Complex Langevin confirmation of persistent $O(1)$ spin-2 gap. | [report.md](wave8_wall2_nonstring_matrix_gravity/report.md) |
| **Wave 9 Wall 1** (`wave9_wall1_6pt_and_highlevel_bootstrap/`) | `17` public (`0 sorry`) | `5/5` | 65/80/110-dig 6-pt Hodges/KLT, `[S_5, S_6]` commutator, `4x4` `S24 in [0, 0.377079]`, `H3 in [0, 1.883052]`, Bridge C poly audit, `n_ex<=5` Cauchy (`orth <= 8.59e-16`), `n<=40` scan, `0/18` non-string 6-gate survivors (+ `2` open unconstructed slices). | [report.md](wave9_wall1_6pt_and_highlevel_bootstrap/report.md) |
| **Wave 9 Wall 2** (`wave9_wall2_fermionic_worldline_clm/`) | `6` core / `7` decls (`0 sorry`) | `9/9` | `497` Modal H100/A100 ensembles: unquenched Fermionic/SUSY NT CLM (`67/275` trusted) & `(0+1)D` worldline hopping (`92/120` trusted); negative emergent GR result + `stride=5` NNS calibration caveat. | [report.md](wave9_wall2_fermionic_worldline_clm/report.md) |
| **Wave 10 Pillar 1** (`wave10_pillar1_6pt_multispin_uniqueness/`) | `40` theorems (`0 sorry`) | `5/5` | Multi-spin (`S<=6`, `\|lambda\|=2,4`) 115-dig 6-pt SDP closes `S24`, `H1`, `H2(g=2)`, true `H3(g=3)`, and 2D cones to `[0, 0]` under fixed-`G` (`0` non-string scorecard survivors; open 4D polytope & finite-`eps` caveat). | [report.md](wave10_pillar1_6pt_multispin_uniqueness/report.md) |
| **Wave 10 Pillar 2** (`wave10_pillar2_unified_master_action/`) | `6` theorems (`0 sorry`) | `5/5` | Candidate unified master action (IKKT + `U_q(sl_2)_k` + Type `II_1` clock + `(T^2)^3` 3-gen branes), arctan SUSY benchmark, 4-way closure, `Lambda_obs -> k_dS`, and `6` irreducible UV inputs. | [report.md](wave10_pillar2_unified_master_action/report.md) |
| **Wave 10 Pillar 3** (`wave10_pillar3_fuzzy_bg_graviton_and_thimbles/`) | `4` core / `22` public (`0 sorry`) | `4/4` | Fuzzy `S^2` & `S^2xS^2` gapless `8/(N^2-1)` & `4/(N-1)` spin-2 spectra, unique `D=10` `STr(M^4,M^6)=0`, `N=2` `det(M_F)=0` pole breakdown vs `bos_flow`, planar SUSY SDPs & `U(8)` HMC condensation. | [report.md](wave10_pillar3_fuzzy_bg_graviton_and_thimbles/report.md) |
| **Wave 10 Pillar 4** (`wave10_pillar4_experimental_predictions/`) | `9` theorems (`0 sorry`) | `7/7` | Zero-hype 5-channel falsifiability dossier (`1` Tier A DESI non-phantom DE, `3` Tier B GQuEST/echoes/`M_PS`, `3` Tier C CMB `R^4`/Love/IXPE+UPC). | [report.md](wave10_pillar4_experimental_predictions/report.md) |
| **Wave 11 Pillar 1** (`wave11_pillar1_orientifold_sm_moduli/`) | `12` theorems (`0 sorry`) | `5/5` | Type IIA $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ `k=(0,0,1)`: `1,280` RR+K+SUSY vacua (`min N_H=7`, `0<=6`), `Nf=5,3,4` visible-filler exotic audit, 14-modulus dS (`a=pi` & `E2 a=2pi`), `0.28%` RG match, CIM Siegel Rank-3 Yukawas. | [report.md](wave11_pillar1_orientifold_sm_moduli/report.md) |
| **Wave 11 Pillar 2** (`wave11_pillar2_lorentzian_ikkt_emergent_corner/`) | `27` public (`0 sorry`) | `8/8` | Fuzzy `S^4_N` `8/[n(n+4)]` spin-2, `D=10 STr(M^4)=0`, Lorentzian Sylvester BRST (`2` TT, `0` ghosts), Pfaffian Parity Conjugation No-Go for classical `alpha_CS`, `xi=1/6` `G_N^{ind}>0`, bulk `n^3` vs horizon `n^2`. | [report.md](wave11_pillar2_lorentzian_ikkt_emergent_corner/report.md) |
| **Wave 11 Pillar 3** (`wave11_pillar3_coupled_5pt_6pt_uniqueness/`) | `27` public (`0 sorry`) | `6/6` | `n=6, m<=5` multi-spin 6-pt SDP shrinks 4D polytope `2,750.86x` (`217.53->0.0791`); coupled 5-pt crossing + soft (`18+222` blocks) collapses 1D `S24` by `>2.35e8x` (`<=9.75e-10`), `4D` box `1,023.29`, `3/18` 7-gate survivors. | [report.md](wave11_pillar3_coupled_5pt_6pt_uniqueness/report.md) |
| **Wave 11 Pillar 4** (`wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/`) | `10` pub / `12` tot (`0 sorry`) | `6/6` | FLRW Type `II_1` (`Cai-Kim <=5.89e-16`), DESI DR2 vs Models A/B/C (`-22.8%..-31.8% fs8`), `k_dS` attractor negative audit, `-D(D-1)(D-4)/2 t2` Ward, `2,040x-3.64e6x` iso + `24/24` split SDPs (`D=4` `tr_mk2` closure audit). | [report.md](wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/report.md) |
| **Wave 12** (`wave12_reverse_physics_postulate_lattice/`) | `17` pub / `33` tot (`0 sorry`) | `8/8` | Lean 4 Reverse-Physics Postulate Dependency Lattice (`452` total repo public thms), SymPy 1D `g_s/v_6` scaling orbit, Double Entropic Bound (`R_cross=1.082 l_P`, `+241.4` dec `S^4_n`), `QSTO:V + Type II_1` witness, and RAD Gate 6 auditor (`6/6` tamper self-tests). | [report.md](wave12_reverse_physics_postulate_lattice/report.md) |

## Quick Local CPU Verification (Zero GPU Launches)

```bash
# Verify all 25 exploratory Lean 4.36.0 proof suites (383 public exploratory theorems, 0 sorry)
lean exploratory/observer_dressed_typeII1_prop3/observer_dressed_prop3.lean
lean exploratory/bmn_3mat_kms_bootstrap/bmn3_su2_su3_theorems.lean
lean exploratory/unified_cavity_ii1/unified_cavity_ii1.lean
lean exploratory/mini_ikkt_4d_bootstrap/mini_ikkt_4d_theorems.lean
lean exploratory/toe_bridges/bridgeA_ds_p2_p4/bridgeA_ds_p2_p4.lean
lean exploratory/toe_bridges/bridgeD_critical_ikkt/critical_ikkt_theorems.lean
lean exploratory/toe_bridges/bridgeE_tensor_spectrum_geometry/bridgeE_tensor_spectrum.lean
lean exploratory/wave7_smooth_ceiling_covariance/wave7_smooth_ceiling.lean
lean exploratory/wave7a_nonstring_verdict/wave7a_nonstring_theorems.lean
lean exploratory/wave7c_bridge_bc_audit/wave7c_bridge_bc_theorems.lean
lean exploratory/wave8_wall1_nonmhv_5pt_bootstrap/wall1_nonmhv_5pt_theorems.lean
lean exploratory/wave8_wall2_nonstring_matrix_gravity/wall2_matrix_gravity_theorems.lean
lean exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/wall1_wave9_6pt_highlevel_theorems.lean
lean exploratory/wave9_causal_diamond_bootstrap_bridge/wave9_diamond_bootstrap_theorems.lean
lean exploratory/wave9_wall1_nonmeromorphic_6pt_bootstrap/wall1_wave9_nonmero_6pt_theorems.lean
lean exploratory/wave9_wall2_fermionic_worldline_clm/wall2_wave9_fermion_worldline_theorems.lean
lean exploratory/wave10_pillar1_6pt_multispin_uniqueness/wave10_pillar1_uniqueness_theorems.lean
lean exploratory/wave10_pillar2_unified_master_action/wave10_pillar2_master_action_theorems.lean
lean exploratory/wave10_pillar3_fuzzy_bg_graviton_and_thimbles/wave10_pillar3_fuzzy_graviton_thimble_theorems.lean
lean exploratory/wave10_pillar4_experimental_predictions/wave10_pillar4_falsifiability_theorems.lean
lean exploratory/wave11_pillar1_orientifold_sm_moduli/wave11_pillar1_orientifold_theorems.lean
lean exploratory/wave11_pillar2_lorentzian_ikkt_emergent_corner/wave11_pillar2_lorentzian_ikkt_theorems.lean
lean exploratory/wave11_pillar3_coupled_5pt_6pt_uniqueness/wave11_pillar3_uniqueness_theorems.lean
lean exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/wave11_pillar4_cosmo_susy_theorems.lean
lean exploratory/wave12_reverse_physics_postulate_lattice/wave12_reverse_physics_lattice.lean
python3 exploratory/wave12_reverse_physics_postulate_lattice/rad_reverse_physics_audit.py --scan-repo --self-test

# Run local CPU pytest suites without launching GPU workloads
pytest -v exploratory/bmn_3mat_kms_bootstrap/test_bmn3_algebra.py \
          exploratory/unified_cavity_ii1/test_unified_cavity_ii1.py \
          exploratory/mini_ikkt_4d_bootstrap/test_mini_ikkt_4d.py \
          exploratory/toe_bridges/bridgeA_ds_p2_p4/test_bridgeA_ds_p2_p4.py \
          exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/tests/test_bridgeB.py \
          exploratory/toe_bridges/bridgeC_last_nonstring_verdict/test_bridgeC.py \
          exploratory/toe_bridges/bridgeD_critical_ikkt/test_bridgeD_critical_ikkt.py \
          exploratory/toe_bridges/bridgeE_tensor_spectrum_geometry/test_bridgeE_tensor_spectrum.py \
          exploratory/overnight_audits/test_audit_bridge_a_and_e.py \
          exploratory/wave7_smooth_ceiling_covariance/test_wave7_smooth_ceiling.py \
          exploratory/wave7a_nonstring_verdict/test_wave7a_nonstring_verdict.py \
          exploratory/wave7c_bridge_bc_audit/test_wave7c_bridge_bc_audit.py \
          exploratory/wave8_wall1_nonmhv_5pt_bootstrap/test_wall1_nonmhv_5pt.py \
          exploratory/wave8_wall2_nonstring_matrix_gravity/test_wall2_matrix_gravity.py \
          exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/test_wave9_wall1.py \
          exploratory/wave9_wall2_fermionic_worldline_clm/test_wave9_wall2.py \
          exploratory/wave10_pillar1_6pt_multispin_uniqueness/test_wave10_pillar1.py \
          exploratory/wave10_pillar2_unified_master_action/test_wave10_pillar2.py \
          exploratory/wave10_pillar3_fuzzy_bg_graviton_and_thimbles/test_wave10_pillar3.py \
          exploratory/wave10_pillar4_experimental_predictions/test_wave10_pillar4.py \
          exploratory/wave11_pillar1_orientifold_sm_moduli/test_wave11_pillar1.py \
          exploratory/wave11_pillar2_lorentzian_ikkt_emergent_corner/test_wave11_pillar2.py \
          exploratory/wave11_pillar3_coupled_5pt_6pt_uniqueness/test_wave11_pillar3.py \
          exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/test_wave11_pillar4.py \
          exploratory/wave12_reverse_physics_postulate_lattice/test_wave12_reverse_physics_lattice.py
```
