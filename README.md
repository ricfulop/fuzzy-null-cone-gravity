# Quantum Gravity

**Author:** Ric Fulop, Center for Bits and Atoms, Massachusetts Institute of Technology.

This repository houses four research manuscripts, **`435` public zero-`sorry` Lean 4 declarations across `30` tracked `.lean` files** (`602` total declarations tracked directly in this repository), certified 4D graviton S-matrix and matrix-model bootstrap suites (`Waves 1–11`), nonperturbative GPU/CPU verification labs (`321 + 660 = 981` legacy GPU sweeps/ensembles; **`$0` GPU in Waves 10–11**), and the December 1, 2026 MIT presentation bundle.

> **Scientific Scope:** Every manuscript and verification report distinguishes formally proved theorems, certified numerical dual bounds, and open physical frontiers. Do not equate the distinct nonlinear regulators across papers or waves, and do not extrapolate finite-dimensional or semiclassical checks into an unconditional proof of full 4D quantum gravity.

---

## Research Manuscripts (164 Pages in This Repository)

| Manuscript | Folder | Read PDF | Highlights & Verification |
| :--- | :--- | :--- | :--- |
| **Paper I** — *A Finite-State Model of Quantum Gravity in a Causal Diamond* | [`paper1/`](paper1/) | [Reading PDF](paper1/paper_reading.pdf) · [Technical PDF](paper1/paper.pdf) (`36p`) | Finite-state matrix benchmark; `69` zero-`sorry` Lean 4 proofs; `84× H100/H200` nonperturbative 4-point HMC (`2.31M` configs); `119/120` OS reflection-positivity checks · [README](paper1/README.md) |
| **Paper II** — *Toward Interacting Einstein Gravity from Finite Causal-Diamond States* (**Draft v0.5.2**) | [`paper2/`](paper2/) | [Working Draft v0.5.2 PDF](paper2/paper2_einstein_gravity.pdf) (`61p`) | Exact `10^-15` 5-helicity KLT for Bondi–Sachs & $\bar\gamma=e^Q$ ADM; `2e-7` covariant 6-ghost PV 1-loop match to Dunbar–Norridge; pure-GR Dirichlet Brown–York cavity coercivity ($E_{\max}=R_*/G$, 4/4 Yamabe ray crossings); $SO(3)$-equivariant $U_q(\mathfrak{sl}_2)_k$ corners; `0.0040%` Page greybody; **`200/200` local CPU tests passing** · [README](paper2/README.md) |
| **Paper III** — *Finite-$N$ Gauged Thermal KMS Bootstrap for $SU(3)$ Matrix Quantum Mechanics and BMN Fuzzy Spheres* | [`paper3_su3_kms/`](paper3_su3_kms/) | [Manuscript PDF](paper3_su3_kms/su3_thermal_kms_bootstrap.pdf) (`23p`) | Exact finite-$N$ Cayley–Hamilton & coset-superselection closure (`829x–52,122x` bound collapse); `18` zero-`sorry` Lean 4 proofs; `99,124`-state $SU(2)$ 3-matrix ED; certified BMN KMS separation & emergent thermal attraction · [README](paper3_su3_kms/README.md) |
| **Paper IV** — *Four-Dimensional Graviton S-Matrix Bootstrap, Non-String Causality Obstructions, and Black-Hole Entropy Ceilings* | [`paper4_4d_graviton_bootstrap/`](paper4_4d_graviton_bootstrap/) | [Manuscript PDF](paper4_4d_graviton_bootstrap/four_d_graviton_bootstrap.pdf) (`44p`) | Zero-truncation & non-projective 4D spinning bootstrap (`4,926` certified solves); 110-digit 4-gate kill of `14/14` KLT tree families; `0/17` AS/IDG/LW/Fakeon 4D causality audit (2-Point Spin-2 Stieltjes Obstruction); No Pure-Gravity $2\to N_{\mathrm{BH}}$ Self-Completion (`M_new <= 0.6016 M_Pl,std` at `R=12`, zebra dissolution, `-42.1%` island) · [README](paper4_4d_graviton_bootstrap/README.md) |

---

## MIT Presentation Bundle (December 1, 2026)

All presentation materials live in [`presentations/mit-2026-12-01/`](presentations/mit-2026-12-01/):

- **Plain-English MIT Briefing & Q&A Guide (33-slide prep + 13 physicist Q&As):** [`RIC_PLAIN_ENGLISH_MIT_BRIEFING.md`](presentations/mit-2026-12-01/RIC_PLAIN_ENGLISH_MIT_BRIEFING.md)
- **Slides (33 pages, Arial-only, visually audited, through Grand ToE Bridges A–E):** [PDF](presentations/mit-2026-12-01/MIT_Quantum_Gravity_Talk_2026-12-01_v2.pdf) · [Editable PPTX](presentations/mit-2026-12-01/MIT_Quantum_Gravity_Talk_2026-12-01_v2.pptx) · [Interactive HTML Deck](presentations/mit-2026-12-01/mit_presentation_slides_v2.html)
- **Interactive Campaign Explorer v7 (82 clickable nodes, Waves 1–18 — PRs #1–#45 on `main` plus cross-audited Waves 14–17 & live Wave 18 rolling dispatch, `$0` GPU W10–W18):** [Campaign Visual Map v7 HTML](presentations/mit-2026-12-01/campaign_visual_map_v7.html) (supersedes [Visual Map v6 (53 nodes)](presentations/mit-2026-12-01/campaign_visual_map_v6.html), [Visual Map v5 (39 nodes)](presentations/mit-2026-12-01/campaign_visual_map_v5.html), [Visual Map v4 (35 nodes)](presentations/mit-2026-12-01/campaign_visual_map_v4.html), [Visual Map v3 (31 nodes)](presentations/mit-2026-12-01/campaign_visual_map_v3.html), and [Visual Map v2 (25 nodes)](presentations/mit-2026-12-01/campaign_visual_map_v2.html))
- **Spoken Script & 10-Question MIT Physicist Q&A:** [Narrative & Script](presentations/mit-2026-12-01/MIT_Presentation_Narrative_and_Script_v2.md)
- **Audited Telemetry & Moonshot/Bridge Ledgers:** [`campaign_metrics_audit_v2.json`](presentations/mit-2026-12-01/campaign_metrics_audit_v2.json) · [`moonshots_results.json`](presentations/mit-2026-12-01/moonshots_results.json)

---

## Key Breakthroughs & Exploratory Suites ([`exploratory/`](exploratory/))

Beyond the four compiled manuscripts, [`exploratory/`](exploratory/README.md) contains `35` audited report suites (`Attacks 1–4`, `Sprint 2 Fronts 1–4`, `Moonshots 1–5`, `Grand ToE Bridges A–E`, `Waves 7–11`, plus `Overnight Audits`) with code, Lean 4 proofs, `report.md`, `decisions.tsv`, and 300-dpi Arial figures:

### 1. Operator-Algebraic & Cavity Quantum Gravity Unification (Lean 4 Verified)
- **Observer-Dressed Crossed-Product Type $\mathrm{II}_1$ Resolution** ([Sprint 2 Front 4](exploratory/observer_dressed_typeII1_prop3/report.md) · [Lean 4](exploratory/observer_dressed_typeII1_prop3/observer_dressed_prop3.lean), `5` theorems `0 sorry`): Smooth Gamma thermal clocks crush Paper II's 2-body IR Lorentz boost compression defect by **`8.5 × 10^7×`** (`7.33 → 8.58e-8`) while simultaneously tightening Type $\mathrm{II}_1$ Generalized Second Law accuracy by **`57×–135×`** across all four horizon pulses.
- **Unified Dressed Cavity–Corner Synthesis & Postulate Reduction** ([Moonshot 3](exploratory/unified_cavity_ii1/report.md) · [Lean 4](exploratory/unified_cavity_ii1/unified_cavity_ii1.lean), `17` core theorems / `24` declarations `0 sorry`, `7/7` pytest): Welds the smooth-Gamma Type $\mathrm{II}_1$ clock onto Paper II's pure-GR Dirichlet Brown–York cavity ($0 \le H_{\mathrm{BY}} \le R_*/G$) and braided $U_q(\mathfrak{sl}_2)_k$ corners — **eliminating Paper II Postulate P1** (deriving Planck pixel cap, $\ell_{\max}\sim\sqrt{A_*/G\hbar}$, $k=G E_{\max}^2/(\gamma\hbar)$, $j_{\max}=k/2$) and **deriving Postulate P3 extensivity** (reducing 4 UV postulates to 2). Simultaneously achieves exact Kaul–Majumdar $c_{\log} = -3/2$, **`1.30 × 10^{10}×`** double-cutoff cavity boost collapse (`7.457 → 5.73e-10`), live cooled-pulse GSL (`2.73e-14`), positive Euclidean glued transfer operator $T_{\mathrm{glue}} \succeq 7.97\times 10^{-14}$ (`dim = 108`), and a **`65,536`-dim unitary Page curve** purifying to **`4.44e-16` nats**.

### 2. Certified 4D Graviton S-Matrix & Causality Landscape
- **Minimal 4D Greyzone Inverse-Design** ([Moonshot 1](exploratory/nonstring_4d_graviton/moonshot1_minimal_greyzone/report.md), `1,795` solves, `675` Farkas/conic witnesses): Every sub-linear spin trajectory ($\gamma \in \{0.50, 0.75\}$) is **Farkas-infeasible everywhere (`0.0000`)** on `vs64/96/128`, flipping sharply at **$\gamma_c = 1.0$** (`vs128` crosses Virasoro–Shapiro $\alpha_{\mathrm{VS}}=2.0$ at `M_gap = 0.1949 M_Pl,std`); hard spin cutoffs $J_{\max,\mathrm{grey}} \le 12$ fail across `11/11` grids; removing elastic reflectivity ($\rho_{\max} = 1.0$) triggers a **`>14.5×` first-order reflective-mirror cliff**, tightening refined `R = 12` by `40.8%` to **`0.3565 M_Pl,std`** (`-70.0%` `g_0^max`).
- **Deep Non-Perturbative 4D QG Master Scorecard** ([Moonshot 4](exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/report.md), `48` Modal CPU workers, `70`-digit verification): Coupled vertex-dressed AS/FRG hits strict obstruction **`Phi_min = 1.8003 > 0`** (`93,850` DE evals; $f = F(\sigma_3)/\sigma_3$ strictly violates spin-2 unitarity `min Im a_2 = -0.2952`); anomalous dimension **$\eta_N = 0$ is the unique knife-edge** ($\eta_N < 0$ forces exact Oehme–Zimmermann $\int_{0^+}^\infty \sigma = -1$ to `1.30e-68`, collapsing to exact Stelle ghost at $\eta_N = -2$; $\eta_N > 0$ drives Regge $\alpha_{\max} = 2 + \eta_N > 2$); exact Fakeon/Lee–Wick single-wavepacket Ehrenfest–Wigner advance **`2*sqrt(2*pi) = 5.013257 sigma_t`** (`3.62e-71`, `b_macro = 8.36/M` at `G_N s = 5000`); across **26 models**, only String Theory (`Type II` 6/6, `Heterotic` 6/6) passes (`0/24` non-string/IR-EFT); discovered an exact physical-sheet UHP complex mass pole in 4D Benincasa–Dowker Causal-Set $g_4^{\mathrm{BD}}(s)$ at **`s_* = (25.3840 + 3.7952 i)/l_rho^2`**.
- **Basis-Independent Regime-II Cauchy, Finite-Width Survivors, & Non-10D 4D Helicity Windows** ([Moonshot 2](exploratory/nonstring_4d_graviton/moonshot2_regime2_finitewidth/report.md), `10/10` verified): Cured Front 1's Hurwitz failure in the Hodges/BGK $W_{12|345}$ basis (`VS - EH` passes `5.84e-5`), keeping all-level ($n\to\infty$) Regime II honestly **OPEN**; under crossing-symmetric second-sheet widths (exact Herglotz lower bound `c_Gamma >= 0.2500`), **`VS + 5.0 H_3^{(2)}`** passes 5/5 gates and raises the unitarity ceiling (`3.85 → 4.53`) while **Second-Sheet Ghost Persistence** kills `Coon q=0.85` and `Curved n^{0.85}` (`0/20`); uncovered **3 genuinely new non-10D 4D helicity-split / $w_{1+\infty}$ UV windows** (80-digit $2\times 2$ PSD inside Attack 1 bounds).

### 3. Finite-$N$ Matrix Quantum Gravity & Emergent 4D Spacetime
- **4-Matrix Mini-IKKT / $D=4$ $\mathcal{N}=1$ SUSY Matrix Model** ([Moonshot 5](exploratory/mini_ikkt_4d_bootstrap/report.md) · [Lean 4](exploratory/mini_ikkt_4d_bootstrap/mini_ikkt_4d_theorems.lean), `8` theorems `0 sorry`, `72` Modal H100/A100 GPU ensembles): Commuting BPS cores cancel $+4gr$ linear confinement identically (**`1.58e-15`**), exposing strictly attractive $-3/8\,Y_4^{\mathrm{core}}/r^3$; Lean 4 proves the $SU(2)$ emergent-4D rank-3 obstruction ($\det_{4\times 4} G = 0$) vs. $SU(3)$ 4D separation; `15.4×` Pure $SO(4)$ YM KMS tightening with **36/36** interacting GPU averages strictly inside certified KMS bounds; exact quaternionic SUSY ($\det\mathcal{M} \ge 0$ to `1.8e-12`) inflates $\lambda_1$ `5.2×–7.4×`; Myers flux drives a **`>1000:1` $(3+1)$D spatial-to-temporal split** at $N=16$; honestly finds that while the bosonic spin-2 quadrupole is the lightest quadratic mode (`m_2/m_0 = 0.720`), it remains strictly gapped and grows with $N$.

### 4. Grand ToE Unification Bridges ([`toe_bridges/`](exploratory/toe_bridges/README.md), Bridges A–E)
- **Bridge A — De Sitter ($\Lambda > 0$) + Horowitz–Polchinski `P2 <-> P4` Bridge** ([Report](exploratory/toe_bridges/bridgeA_ds_p2_p4/report.md) · [Lean 4](exploratory/toe_bridges/bridgeA_ds_p2_p4/bridgeA_ds_p2_p4.lean), `9` core theorems / `14` public decls `0 sorry`, `7/7` pytest): Establishes exact Schwarzschild–de Sitter area deficit $A_b + A_c = A_{\mathrm{dS}} - 4\pi r_b r_c$ (`2/3` Nariai saturation), cosmological level lock $k_{\mathrm{dS}} = 3\pi/(\Lambda G\hbar\gamma) = \pi k_{\mathrm{BY}}$ (`1.191e123` for observed Dark Energy, `118.86` decades Nariai headroom), CLPW Type $\mathrm{II}_1$ maximum-entropy and Nariai boost collapse (`1.30e10×` to `5.73e-10`, `98.65%` survival), `41.95×` bounded Nariai GSL tightening, and exact `P2 <-> P4` Horowitz–Polchinski correspondence (`VS` crossing $M_{\mathrm{corr}}^{\mathrm{P2}} = 7.3851\,M_{\mathrm{Pl,std}}$, `k_BY = 782.2`, live Verlinde `797`).
- **Bridge B — Coupled Standard Model & 4D Gravity Bootstrap** ([Report](exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/report.md), `5/5` pytest, `99/99` Modal CPU tasks, `100` Farkas certs): Coupled $(hh, h\gamma, \gamma\gamma)$ WGC and black-hole bounds pass `25/25` positive controls and isolate a Farkas-certified `k2_max = 0.67841796875` cutoff; exact SM ($N_{\mathrm{sp}} = 118, N_T = 283$, `1:3:12` Parseval) $2\to 2$ gravitational inelasticity yields asymptotic species scaling $M_{\mathrm{new}}^{\max}/M_{\mathrm{Pl,std}} \propto N_{\mathrm{sp}}^{-1/4}$ (`p_tail = 0.2500`, SM UV cutoffs `7.68e17–1.80e18` GeV vs. `BH Compton` `p = 0.5000` at `1.99e18` GeV); perturbative SM gauge mixing (`eta_g = 0.011`) preserves `10/10` Moonshot 2 survivors.
- **Bridge C — Final Verdict on the Last Non-String 4D Frontier** ([Report](exploratory/toe_bridges/bridgeC_last_nonstring_verdict/report.md), `8/8` pytest, Modal 16-vCPU `n=2..5` + 110-digit `3x3` 6-pt Gram + $4\times 4$ CEMZ + 40-digit `[12]=0`): Decisively kills Window (iii) parity-tuned Bosonic $R^3$ ($a_3 = 0.65$) on three independent grounds (`lambda_min = -1.2744e-2` CEMZ acausality, Attack 1 `margin = -0.21766`, and uncanceled 5-pt `[12]` poles `9.8162` & `1.3287`) as well as literal `-1/(stu)` Moonshot 2 subtractions (`lambda_min in [-0.1723, -0.0798]`); proves `n=2..5` Regime-II `SpinCap_NoN1` survival (`ho_max = 2.20e-4..5.82e-4`), closes `c < 0` via `3x3` 6-pt Type II SDP (`Regime I-A`), and leaves only two positive-$c$ helicity-split windows (`VS + c_h H_3^{(2)}` and `Heterotic + c_g (stu)^2 S_{2,4}`) with forced `1/[12]` soft-collinear poles.
- **Bridge D — Critical $D=4, 6, 10$ IKKT Emergence & 3-Generation Chiral Branes** ([Report](exploratory/toe_bridges/bridgeD_critical_ikkt/report.md) · [Lean 4](exploratory/toe_bridges/bridgeD_critical_ikkt/critical_ikkt_theorems.lean), `10` core theorems `0 sorry`, `5/5` pytest, `91` Modal H100 production GPU ensembles): Proves and verifies that only critical $D=10$ (16 MW supercharges) annihilates both $\mathrm{STr}(M^4) = -2.274\times 10^{-13}$ and $\mathrm{STr}(M^6) = 3.638\times 10^{-12}$, eliminating $v^2/r^3$ metric distortion and matching a 400,000-mode spectral determinant on pure Einstein $-\frac{15}{16} v^4/r^7$ (`0.000e+00` err); constructs 6D Ginsparg–Wilson `(S^2)^3` / `(T^2)^3` Pati–Salam brane stacks giving exact `(+3, -3, 0)` 3-generation chiral SM index and 4-anomaly cancellation (`Tr(Y^3) = 4.996e-16`); tracks `m_2/m_0` softening (`0.685 -> 0.575`) yet finds no spontaneous $SO(D)$ breaking or massless graviton without fluxes/phase while exposing the $N\ge 6$ complex Pfaffian sign problem (`|<e^{i Gamma_10}>|` drops `0.3966 -> 0.0373`).
- **Bonus Bridge E — Tensor-Spectrum Euclidean Geometry Audit** ([Report](exploratory/toe_bridges/bridgeE_tensor_spectrum_geometry/report.md) · [Lean 4](exploratory/toe_bridges/bridgeE_tensor_spectrum_geometry/bridgeE_tensor_spectrum.lean), `8` theorems + `2` corollaries = `10` public decls `0 sorry`, `7/7` pytest, `$0` GPU): Negative audit proving asymptotic tensor-spectrum exponents (`openai/math`, Nov 24) cannot accelerate fixed-$N$ HMC, $SU(3)$ KMS, or SDPB runs, while verifying structural bounding bridges: CAT(0) separation between $\mathbb{H}^2$ (`[-0.2270, -0.0102]`) / CVZ trees (`-0.3151`) vs. positively curved $S^2$/de Sitter horizons (`+1.0`), horizon area $R_*^{2.040}$ vs. Steiner mean width $R_*^{1.017}$ (`1.35%` superposition overhead at $N_p = 1024$), Theorem 4.1 unimodular free-fermion integer crossing (`0` err, $D_{120} = 39,056,822$), real $SU(2)$ BMN ED (`<= 0.393%`), and finite-$k$ $U_q(\mathfrak{sl}_2)_k$ Plücker breaking (`S13 = 0.6422` at $k=4$ vs. `0` at $k=\infty$).
- **Wave 7 — Smooth-Ceiling Covariance & Non-String 4D Audit (`exploratory/wave7_*` & `exploratory/overnight_audits/`):**
  - *Wave 7 Smooth Ceiling* ([Report](exploratory/wave7_smooth_ceiling_covariance/report.md) · [Lean 4](exploratory/wave7_smooth_ceiling_covariance/wave7_smooth_ceiling.lean), `15` theorems `0 sorry`, `4/4` pytest, `$0` GPU): Reconciles Bridge A's smooth de Sitter covariance ceiling (`0.1303` unconstrained vs `0.02551` fixed-$k_{\max}$ GSL) and `overnight_audits/` (`4/4` pytest).
  - *Wave 7A & Wave 7C Non-String Verdict + Bridge B/C Read-Only Audits* ([7A Report](exploratory/wave7a_nonstring_verdict/report.md) · [7A Lean 4](exploratory/wave7a_nonstring_verdict/wave7a_nonstring_theorems.lean), `49` theorems `0 sorry`, `4/4` pytest; [7C Report](exploratory/wave7c_bridge_bc_audit/report.md) · [7C Lean 4](exploratory/wave7c_bridge_bc_audit/wave7c_bridge_bc_theorems.lean), `6` theorems `0 sorry`, `4/4` pytest; `$0` GPU): Extends coupled `2x2` `110`-digit bootstrap to `n=12` and helicity-split `80`-digit scan to `n=28`; confirms Bridge B & C invariance, Regime I-A `c < 0` closure, and open `n_exact=3` linear Cauchy / positive-`c` slices.
- **Wave 8 — Non-MHV 5-Point Bootstrap & Matrix Gravity Planarity (`exploratory/wave8_*`):**
  - *Wall 1 — Non-MHV 5-Pt Bootstrap* ([Report](exploratory/wave8_wall1_nonmhv_5pt_bootstrap/report.md) · [Lean 4](exploratory/wave8_wall1_nonmhv_5pt_bootstrap/wall1_nonmhv_5pt_theorems.lean), `9` theorems `0 sorry`, `8/8` pytest, `$0` GPU): Exact 5-pt soft/BCFW kinematics (`xi_dep = 0.96569` on `Win2`) and double-pole rank-1 factorization separating `Pure_EH`, `TypeII_VS`, and `Heterotic_KLT`.
  - *Wall 2 — Matrix Gravity Planarity & NT CLM* ([Report](exploratory/wave8_wall2_nonstring_matrix_gravity/report.md) · [Lean 4](exploratory/wave8_wall2_nonstring_matrix_gravity/wall2_matrix_gravity_theorems.lean), `7` theorems `0 sorry`, `7/7` pytest, `$0` GPU): Planar SDP (`59/61` controls) and bosonic NT Complex Langevin confirm persistent $O(1)$ spin-2 gap and zero emergent 4D gravity.
- **Wave 9 — 6-Point Multi-Channel Bootstrap & Fermionic/Worldline NT CLM (`exploratory/wave9_*`):**
  - *Wall 1 — 6-Pt Factorization, `[S_5, S_6]` Double-Soft, `n_exact <= 5` Cauchy & `n <= 40` Scan* ([Report](exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/report.md) · [Lean 4](exploratory/wave9_wall1_6pt_and_highlevel_bootstrap/wall1_wave9_6pt_highlevel_theorems.lean), `17` public theorems `0 sorry`, `5/5` pytest, `$0` GPU): 65-digit Hodges/KLT (`1.25e-64`), `[S_5^+, S_6^+] -> O(eps)` vs `[S_5^-, S_6^+] = 1.16083`, `110`-digit `4x4` Gram collapse shrinking `S_{2,4} in [0, 0.377079]` & `H_3^(2) in [0, 1.883052]` (closing `VS+0.5 S24` & `VS+5 H3`), Bridge C `n=4/5` polynomial audit (confirming `c < 0` closure under exact `n=3..16` polynomials), `n_exact=2..5` Global Cauchy (`orth <= 8.59e-16`), and `n<=40` (`J<=84`) scan: `0/18` non-string candidates pass all 6 gates (`Pure_EH`, `TypeII_VS`, `Heterotic_KLT` pass; `13` killed; `2` positive windows remain linearly/SDP open without constructed 5-pt/6-pt nonlinear completions).
  - *Wall 2 — Unquenched Fermionic/SUSY NT CLM & `(0+1)D` Worldline Hopping* ([Report](exploratory/wave9_wall2_fermionic_worldline_clm/report.md) · [Lean 4](exploratory/wave9_wall2_fermionic_worldline_clm/wall2_wave9_fermion_worldline_theorems.lean), `6` core / `7` public decls `0 sorry`, `9/9` pytest, `497` Modal H100/A100 CUDA ensembles): `67/275` Fermionic/SUSY (`D=4,6,10`) and `92/120` Worldline (`D=4`, `Nt=8,16`) runs pass Dual-Trust with no `SO(9)->SO(3)` breaking, no massless spin-2 (`m2/m0 in [0.569, 2.269]` / `[0.778, 2.139]`), and non-local `w_band/N in [0.332, 0.397]`, openly documenting the `cal_D4_N2_nt_eps0.60_mf0.50` `stride=5` NNS subsampling bias.
- **Wave 10 — Unification, Remaining-Sliver Closure & 5-Channel Falsifiability (`$0` GPU, PR #39):**
  - *Pillar 1 — Multi-Spin 6-Pt Uniqueness & Nonlinear Regimes* ([Report](exploratory/wave10_pillar1_6pt_multispin_uniqueness/report.md) · [Lean 4](exploratory/wave10_pillar1_6pt_multispin_uniqueness/wave10_pillar1_uniqueness_theorems.lean), `40` public theorems `0 sorry`, `5/5` pytest): extends the 115-digit 6-pt + 5-pt Gram hierarchy to spinning/azimuthal states, collapsing `S_{2,4}`, `H_1^(2)`, `H_2^(2)`, true `H_3^(2)`, and both 2D cones to `[0, 0]` under fixed-`G` Gate 5c (`3` completions pass 6/6, `15` killed, `0` non-string survivors on the scorecard; open 4D polytope and finite-`eps` sensitivity documented).
  - *Pillar 2 — Candidate Unified Microscopic Master Action* ([Report](exploratory/wave10_pillar2_unified_master_action/report.md) · [Lean 4](exploratory/wave10_pillar2_unified_master_action/wave10_pillar2_master_action_theorems.lean), `6` core theorems `0 sorry`, `5/5` pytest): combines 10D IKKT, `U_q(sl_2)_k`, smooth-Gamma Type `II_1` clock, and magnetized `(T^2)^3` 3-gen branes (curing Higgs-stack SUSY with an exact arctan benchmark, closing 4-way gravity-gauge-species-DE algebra, and mapping `Lambda_obs` to `k_dS = 1.1907e123` while boxing `6` UV inputs and tadpole/25-Higgs/sign obstructions).
  - *Pillar 3 — Fuzzy-Bg Spin-2, Exact `N=2` Thimbles & Planar SUSY/Myers SDPs* ([Report](exploratory/wave10_pillar3_fuzzy_bg_graviton_and_thimbles/report.md) · [Lean 4](exploratory/wave10_pillar3_fuzzy_bg_graviton_and_thimbles/wave10_pillar3_fuzzy_graviton_thimble_theorems.lean), `4` core / `22` public theorems `0 sorry`, `4/4` pytest): proves gapless `8/(N^2-1)` & `4/(N-1)` spin-2 spectra and unique `D=10` `STr(M^4)=STr(M^6)=0` protection (`62x-975x` 1-loop suppression), pinpoints `det(M_F)=0` poles vs `bos_flow` (`5.8x` phase lift), and brackets `U(8)` HMC Myers condensation (`[0.70, 0.75]` / `[0.90, 1.00]`).
  - *Pillar 4 — Zero-Hype 5-Channel Experimental Falsifiability Dossier* ([Report](exploratory/wave10_pillar4_experimental_predictions/report.md) · [Lean 4](exploratory/wave10_pillar4_experimental_predictions/wave10_pillar4_falsifiability_theorems.lean), `9` core theorems `0 sorry`, `7/7` pytest): classifies Tier A non-phantom dark energy (`2.32-3.47 sigma` pure-DE tension vs DESI DR2+DESY5, `~9.14 sigma` reach at Euclid/Roman, `>= 3.11e122 nats` loophole), 3 Tier B windows (`GQuEST`, BH echoes/gap, `M_PS`/`SO(10)`), and 3 Planck-buried Tier C channels (`BK18 R^4 <= 5.28e-26`, `Love <= 1.043e-228`, `IXPE`/`UPC`).
- **Wave 11 — Standard Model Orientifold, Lorentzian IKKT, Coupled 6-Pt Uniqueness & FLRW/SUSY SDP (`$0` GPU, PR #42):**
  - *Pillar 1 — Orientifold SM, Moduli Stabilization & CIM Yukawas* ([Report](exploratory/wave11_pillar1_orientifold_sm_moduli/report.md) · [Lean 4](exploratory/wave11_pillar1_orientifold_sm_moduli/wave11_pillar1_orientifold_theorems.lean), `12` theorems `0 sorry`, `5/5` pytest): exact Type IIA $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ homology yields `1,280` RR+K-theory+SUSY vacua on `k=(0,0,1)` with global minimum `N_H = 7` (`96` vacua; `0` vacua `<= 6`), transparent `visible_filler_exotics` audit (`N_f = 5, 3, 4` on `USp(2)^3`, `10` extra `SU(2)_L` doublets), 14-modulus dS stabilization (both UV-lifted `a_i=pi` and exotic-free Euclidean D2 `a_i=2*pi` at `w_tw=-3e-5`), `0.28%` `alpha_GUT` 2-loop RG match below Bridge B ceiling, factorizable Rank-2 Yukawa obstruction -> Siegel Rank-3 lift, and `112.6` CC decades remaining.
  - *Pillar 2 — Lorentzian `S^4_N`, Pfaffian Conjugation No-Go & Induced `G_N > 0`* ([Report](exploratory/wave11_pillar2_lorentzian_ikkt_emergent_corner/report.md) · [Lean 4](exploratory/wave11_pillar2_lorentzian_ikkt_emergent_corner/wave11_pillar2_lorentzian_ikkt_theorems.lean), `27` public decls `0 sorry`, `8/8` pytest): exact `8/[n(n+4)]` spin-2 gap on `S^4_N` (`n=1..4`, held-out `n=5`), unique `D=10` `STr(M^4)=0` protection (`159x-1541x`), exact Sylvester Krein/BRST no-ghost audit (`2` TT spin-2, `0` ghosts), exact Pfaffian Parity Conjugation No-Go proving `alpha_CS = 0` in static/`<10D`/commuting-6D/decoupled-`X_0` vacua, strictly attractive 1-loop `G_N^{ind} > 0` (`xi=1/6`), and `n^3/6` bulk vs `n^2` embedded-`S^2` scaling.
  - *Pillar 3 — `n=6` Multi-Spin & Coupled 5-Pt-Crossing-Soft 6-Pt Bootstrap* ([Report](exploratory/wave11_pillar3_coupled_5pt_6pt_uniqueness/report.md) · [Lean 4](exploratory/wave11_pillar3_coupled_5pt_6pt_uniqueness/wave11_pillar3_uniqueness_theorems.lean), `27` public decls `0 sorry`, `6/6` pytest): `n=6, m<=5` null-lock shrinks simultaneous 4D `(S_{2,4}, H_1^{(2)}, H_2^{(2)}, H_3^{(2)})` polytope volume `2,750.86x` (`217.5261 -> 0.07907556`); coupling 5-pt $S_5$ crossing + Weinberg soft across `18 + 222` blocks collapses 1D `S_{2,4} <= 9.75e-10` (`>2.35e8x` at `eps_5=1%`) and holds 4D `Tier C` box at `1,023.29` (`0.312%` `g_0` shift; `3/18` string completions pass 7 gates).
  - *Pillar 4 — FLRW Type `II_1` vs DESI DR2 & Mixed-Trace SUSY SDPs* ([Report](exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/report.md) · [Lean 4](exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/wave11_pillar4_cosmo_susy_theorems.lean), `10` public / `12` total decls `0 sorry`, `6/6` pytest): `Cai-Kim <= 5.89e-16`, Models A/B vs DESI DR2 (`2.72 / >= 3.88 sigma`), Model C coupled `Q = beta H rho_DE` apparent phantom preserving `S_AH` GSL vs CMB shift & `-22.8%..-31.8%` Stage-IV `f*sigma8` drop, honest `k_dS` non-selection (`dynamically_derived = false`), exact `-D(D-1)(D-4)/2 * t_2` deg-4 Ward shift (`<= 1.50e-15`), `2,040x-3.64e6x` isotropic tightening, and `24/24 Solved` split $SO(d)\times SO(D-d)$ SDPs (`D=4` exact `det M >= 0` with explicit planar/split `tr_mk2 <= 0` closure audit; `D=6,10` phase-quenched).

---

## Local Build & Verification (CPU & Lean 4 — Zero GPU Launches)

All local commands run strictly on CPU without launching remote GPU jobs (GPU sweeps require explicit compute authorization):

```bash
# Paper I (build PDFs)
cd paper1 && pdflatex paper.tex && pdflatex paper.tex && pdflatex paper_reading.tex && pdflatex paper_reading.tex

# Paper II v0.5.2 (build 61p PDF & verify 200/200 local CPU tests — see paper2/README.md)
cd paper2 && pdflatex paper2_einstein_gravity.tex && pdflatex paper2_einstein_gravity.tex

# Paper III (23p) and Paper IV (44p)
cd paper3_su3_kms && pdflatex su3_thermal_kms_bootstrap.tex && pdflatex su3_thermal_kms_bootstrap.tex
cd paper4_4d_graviton_bootstrap && pdflatex four_d_graviton_bootstrap.tex && pdflatex four_d_graviton_bootstrap.tex

# Exploratory Lean 4.36.0 proofs (0 sorry) and local CPU pytest suites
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
          exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/test_wave11_pillar4.py
```

---

## Repository Organization & Branch Conventions

- Keep changes for each paper isolated to its own folder (`paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`). Cross-paper or root edits must be intentional and described in the pull request.
- Exploratory verification suites live under [`exploratory/`](exploratory/), and presentation bundles under [`presentations/`](presentations/mit-2026-12-01/).
- Full commit-level history for earlier campaign checkpoints (including the `76` Lean 4 theorems on `explore/24h-qg-campaign` and the individual `explore/attack*`, `explore/sprint2-*`, `explore/moonshot*`, `explore/toe-bridge*`, `explore/bridgeE-tensor-spectrum-geometry`, and `manuscripts/paperA-su3-kms-and-paperB-4d-graviton` branches) is preserved on `origin`.

## License

MIT License — see [LICENSE](LICENSE).
