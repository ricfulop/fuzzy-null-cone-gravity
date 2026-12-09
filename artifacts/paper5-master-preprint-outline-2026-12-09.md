# Paper V Preprint Master Outline: Constructive Chiral Matter, Unitary Truncated 3+1D Quantum Lorentz Kinematics, and Dispersive EFT Positivity Below the SM48 Species Ceiling

**Status:** Master Outline (Post-Wave 48, `3b5960d9d151fe72ea958fad0ef4332e654d9e4d`)  
**Repository Custody Constraint:** `paper1/`, `paper2/`, `paper3_su3_kms/`, and `paper4_4d_graviton_bootstrap/` remain strictly untouched. Paper I and Paper II nonlinear regulators are distinct and are **never** equated with one another or with running scale $k$.  
**Certification Standard:** Sections 1–6 include **only** cross-family audited claims passing strict adversarial replication (`INV-1` + `X-INV1`, `W26-1R2` `AMD-01`, `Principal3D` + `XPRINCIPAL3D` + `W48` high-area IR subdominance, `mech_b_r2` + `W48` eikonal contraction). Unaudited candidates (`W48-COSMO-DM-INFLATION-CC`), refuted/partial pipelines pending R2 rebuild (`C1a-N1` Dirac desert prior to `W49-DESERT-R2`), and genuine mathematical/physical obstructions (high-mass eikonal cusp/3PM, `Principal3D` UV exchange, and the 19-decade vacuum-energy overshoot) are explicitly quarantined in **Section 7 (Open Obstructions and Future Directions)**.

---

## Working Title & Abstract Sketch

- **Title:** *Constructive Proton-Safe 48-Weyl Chiral Matter, Unitary Principal-Series 3+1D Quantum Lorentz Kinematics, and Dispersive EFT Bounds Below the Species Ceiling*
- **Abstract Structure (150–200 words):**
  1. **Context:** Summarize why 16 legacy continuum and lattice 4D quantum-gravity paradigms failed dispersive positivity, Stieltjes 2-point analyticity, or black-hole horizon consistency (`W39-C`, `W40-D1`–`D3`, `W41-A/B`).
  2. **Three Certified Advances:**
     - Exact $\mathbb{Z}_3^{\rm lep} \times U(1)_{B-L}$ selection rules in a constructive 48-Weyl chiral + `Z_2` gauged-slab setting (`W42-INV1` + `W43-X-INV1`), blocking all dimension-6 proton-decay operators while maintaining an anomaly-free gapped mirror (`c_W = 73/30`).
     - An exact no-go theorem forbidding vanishing infrared Lorentz defects in all finite `U_q(so(3,1))` modules (`W44-LORENTZ3D`), resolved on infrared shells via compressions of the unitary Gel'fand–Naimark principal series (`W45-PRINCIPAL3D`, `W46-XPRINCIPAL3D`, `W48` through $A = 2^{21} > A_{\min} = 836,340$) with $O(A^{-2})$ commutator decay (`1.89e-4 * (4*pi/A)`) and zero ghosts under the outgoing Koszul sign across all 48 fermion and 3-line sectors.
     - A clean, pole-free 6-family SM48 + graviton 4-point S-matrix (`W47-FERMIONSCAT-R2`) scoring `ADMISSIBLE` against the audited `W26-1R2` (`AMD-01`) dispersive positivity SDP with strict $c_{hh} = c_{R^2} = 0$, paired with impact-parameter eikonal contraction up to $\sqrt{s} = 20 M_P$ (`W48`) and tightened all-`alpha` SM48 species ceiling $\Lambda_{\rm sp} \approx 4.73 \times 10^{16}\text{ GeV}$.
  3. **Explicit Scope & Open Limits:** State transparently that these results do not establish full nonperturbative 4D quantum gravity, multi-particle ($n \ge 5$) factorization, dynamical matter back-reaction, high-mass eikonal 3PM/causality, or cosmological-constant cancellation.

---

## Section-by-Section Blueprint, Evidence & Lean Certificates

### Section 1. Introduction & Structural Triage of 4D Quantum Gravity
- **Scope:** Set up the four interlocking structural barriers established by Waves 1–41: (i) fermion-doubling / anomalous proton decay in lattice/chiral matter, (ii) non-unitary finite Lorentz representations vs holographic area counting, (iii) dispersive graviton EFT bounds ($A5, A1c, A2d, A3g$) and spin-2 Stieltjes obstructions, and (iv) cosmological-constant / desert hierarchy tension.
- **Evidence & Refs:** `exploratory/wave43_w26_1r2_uv_gate_patch/` (`AMD-01`), `artifacts/wave43-w26-1r2-amd01-acceptance-2026-12-08.json`.

### Section 2. Proton-Safe Chiral SM48 Matter & Exact Lepton-Triality Selection Rules (`Pillar 1`)
- **Core Results:**
  - Exact 48-Weyl generation content ($3 \times 16$, $N_V = 12$, $N_S = 4$), anomaly cancellation ($12$ even Witten doublets, $\sum Q^2 = 16$, $\sum Q^4 = 88/9$), and trace constant $c_W = 73/30$.
  - Constructive dodecic 't Hooft interaction $T + T^\dagger$ breaking $U(1)_L \times U(1)_B$ while preserving exact $\mathbb{Z}_3^{\rm lep} \times U(1)_{B-L}$ (`Mechanism 1A`), alongside confining Gauss-law electric stabilization of a finite $Z_2$ slab (`Mechanism 1B`).
  - Zero overlap across all `48` `QQQL`, `9` `uude`, and `4,608` 4-fermion tensor structures; exact proof (`W48-XDESERT`) that breaking $U(1)_{B-L} \to \mathbb{Z}_6^{B-L}$ via $\sigma^3$ preserves $\Delta B \equiv 0 \pmod 3$, pushing purely SM external $\Delta B = \pm 3$ operators to UV dim 16 / post-VEV dim 15 (and $\sigma^\dagger (u^c d^c d^c)^3 L^\dagger H^\dagger$ to UV 18 / post-VEV 17).
- **Primary Sources:** `exploratory/wave42_inv1_instanton_safe_chiral_smg/`, `exploratory/wave43_audit_x_inv1_instanton_safe_smg/`, `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/`, `exploratory/wave48_audit_x_desert_complete/`.
- **Lean Certificates:**
  - `exploratory/wave42_inv1_instanton_safe_chiral_smg/lean/InstantonSafe.lean` (`18` thms)
  - `exploratory/wave43_audit_x_inv1_instanton_safe_smg/lean/Audit.lean` (`11` thms)
  - `exploratory/wave48_audit_x_desert_complete/lean/XDesertSelection.lean` (`18` thms)
- **Figures (Verified Arial PDFs):**
  - `exploratory/wave42_inv1_instanton_safe_chiral_smg/figures/mechanism_1a.pdf`
  - `exploratory/wave42_inv1_instanton_safe_chiral_smg/figures/mechanism_1b.pdf`
  - `exploratory/wave43_audit_x_inv1_instanton_safe_smg/figures/mirror-gap-and-ward.pdf`

### Section 3. The Finite-Module No-Go Theorem & Unitary Principal-Series 3+1D Kinematics (`Pillar 2`)
- **Core Results:**
  - Exact no-go theorem (`Theorem A` + trace obstruction) proving that any finite-dimensional module of $U_q(\mathfrak{so}(3,1))$ forces nonzero boost defects onto its top shell (`W44-LORENTZ3D`, irreducible floor `8` on finite compressions).
  - Gel'fand–Naimark principal-series compressions via the Curtright–Zachos map (`real q = exp(-pi/p)`, $p = \lfloor A/4 \rfloor + 2$) with Drinfeld–Jimbo coproduct: IR boost Hermiticity $\le 5.3\times 10^{-16}$ (single) and $\le 7.1\times 10^{-16}$ (two-particle), all 15 commutator defects scaling as $A^{-2}$ (slope `-1.9992`), separating `|q| = 1` (which fails 2-particle star compatibility as `1/p`).
  - Outgoing-sign Koszul chiral sewing across all `48` fermion and mixed 2- and 3-line sectors (`ggg`, `ggf`, `gff`): `0` negative-norm ghosts (removing `1` ghost in `gff` and `1`–`3` in `3`-line sectors); exact `[5]_q / [3]_q -> +5/3` charged norm.
  - Genuine high-area Spark verification past the tightened SM48 minimum black-hole area $A_{\min} = 836,340\,\ell_P^2$ ($A = 2^{20}, 2^{21}$): 2-particle IR commutator defect drops to `3.77e-4` and `1.89e-4` of $4\pi / A$ (`> 5,300x` subdominant below 1-loop quantum effects).
- **Primary Sources:** `exploratory/wave44_lorentz3d_uq_so31_chiral_matter/`, `exploratory/wave45_principal3d_unitary_uq_so31/`, `exploratory/wave46_audit_x_principal3d_unitary_uq_so31/`, `exploratory/wave48_unified_eikonal_horizon_bridge/`.
- **Lean Certificates:**
  - `exploratory/wave44_lorentz3d_uq_so31_chiral_matter/lean/Wave44Lorentz3D.lean` (`81` thms)
  - `exploratory/wave45_principal3d_unitary_uq_so31/lean/Wave45Principal3D.lean` (`124` thms)
  - `exploratory/wave46_audit_x_principal3d_unitary_uq_so31/lean/Audit.lean` (`19` thms)
  - `exploratory/wave48_unified_eikonal_horizon_bridge/lean/Wave48.lean` (`13` thms)
- **Figures (Verified Arial PDFs):**
  - `exploratory/wave45_principal3d_unitary_uq_so31/figures/fig1_unitarity_uv_edge.pdf`
  - `exploratory/wave45_principal3d_unitary_uq_so31/figures/fig2_comm15_scaling.pdf`
  - `exploratory/wave46_audit_x_principal3d_unitary_uq_so31/figures/braid_norms.pdf`
  - `exploratory/wave48_unified_eikonal_horizon_bridge/figures/principal_series_evidence.pdf`

### Section 4. Coupled SM48 + Graviton Scattering, `AMD-01` Positivity & the Tightened Species Ceiling (`Pillar 3`)
- **Core Results:**
  - Audited `W26-1R2` UV EFT gate (`AMD-01` `PATCH_VERIFIED`, bounds SHA-256 `eef277c3...`, `237/237` replay + `40,606` fuzz cases), enforcing fail-closed physical-vs-dimensionless normalization and weak-coupling $M_{\rm eff} < M_P / 2$.
  - Explicit 6-family Weyl amplitudes (`h`, `gamma`, `psi`) with `-1` Fermi crossing signs, exact rank-1 `-v v^T` (`v = (1, -sqrt(3), 2*sqrt(3))`, signed cycle `-36`) $J=2$ annihilation channel, and cancellation-free box kernel (`W47-FERMIONSCAT-R2`).
  - Pole-free mechanism `mech_b_r2`: `0` linear partial-wave negatives across `60,200` exact UV blocks and `209,466` dense entries (`431` $\alpha$ points through $J = 60, 79/2$), contrasted against `mech_c_r2`'s `alpha = 1.03` photon-contact dip (`-1.5785e-11`). Live `AMD-01` scores `ADMISSIBLE` with strict $c_{hh} = c_{R^2} = 0$ (exposing and eliminating W45's wrong-dimension $c_{hh} = g_0$ matching).
  - Unresummed high-spin nonlinear onset at `alpha = 32` (`2J = 104`), coupled with tightened all-`alpha` SM48 $J = 2$ species ceiling dropping cleanly from `5.27e17 GeV` (`alpha_max = 10.5`) and `3.71e17 GeV` (`20.5`) down to **`4.73e16 GeV` (`0.01943 M_P`)** at `alpha_max = 100.5`.
- **Primary Sources:** `exploratory/wave43_w26_1r2_uv_gate_patch/`, `exploratory/wave46_audit_x_fermionscat_sm48_w261r2/`, `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/`.
- **Lean Certificates:**
  - `exploratory/wave43_w26_1r2_uv_gate_patch/lean/W43_UV_Gate_Guards.lean` (`31` thms)
  - `exploratory/wave46_audit_x_fermionscat_sm48_w261r2/lean/W46XFermionScat.lean` (`42` thms)
  - `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean` (`14` thms)
- **Figures (Verified Arial PDFs):**
  - `exploratory/wave43_w26_1r2_uv_gate_patch/figures/uv_gate_patch.pdf`
  - `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/figures/partial_wave_boundaries.pdf`
  - `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/figures/species_horizon.pdf`

### Section 5. Impact-Parameter Eikonal Unitarization Across `alpha = 32` (`Pillar 4`, Partial Scope)
- **Core Results (Certified Subset Only):**
  - Eliminating W46's piecewise `alpha = 1` and `alpha = 25` regime splices (`W47-XEIKONAL` finding) via a unified Fourier-Bessel transform of clean `mech_b_r2` (`W48-UNIFIED-EIKONAL-BRIDGE`) restores strict contraction ($S^\dagger S \le I$) across `38,610` Spark grid configurations ($\sqrt{s} \le 20 M_P$, $b \ge R_s$) and directly heals `mech_b_r2`'s isolated $\alpha = 32, 2J = 104$ breakdown (`max singular excess = -2.53e-9`).
  - On both sub-ceiling UV mass rungs ($M/M_P = 0.001351, 0.01943$), sampled time delays remain strictly positive (`>= +0.01785 / M_P`), 1PM Shapiro matches GR to `2.82e-7`, and `AMD-01` scores `ADMISSIBLE`.
- **Primary Sources:** `exploratory/wave47_audit_x_eikonal_horizon_bridge/`, `exploratory/wave48_unified_eikonal_horizon_bridge/`.
- **Figures:** `exploratory/wave48_unified_eikonal_horizon_bridge/figures/eikonal_evidence.pdf`.

### Section 6. Methodology: Adversarial Cross-Family Auditing & Pure-`Init` Lean + Hardware Verification
- Explain the `Task-0` immutable freeze discipline (`design_gate.json`, `verdict.py`, `tests/test_gate.py`), zero shared imports across build vs audit teams, `100%` live semantic mutation killing (`lean -j1`), `aarch64` DGX Spark lossless chunked stdout provenance (`$0` remote cloud spend), and showcase the concrete bugs caught in `W42`–`W48` audits.

### Section 7. Quarantined Results, Open Obstructions, and Future Work (Strictly Non-Certified)
Explicitly mark everything below as **open, candidate, or obstructed** — never claimed as theorems of Paper V:
1. **19-Decade Desert Running & `W48-XDESERT` Split (`C1a-N1` vs `C1a-N2`):** Explain why `C1a-N2` flavon seesaw failed `W48-XDESERT` (`<sigma> = 3e11 GeV` nonperturbativity + `alpha_s = +1.90 sigma` species breach) and `W47` `pillar_c3` failed threshold scale/Euler-Heisenberg checks, while `C1a-N1` Dirac (`2(Q+D) + S + a + Phi_{1,2}`) passed all `125 / 125` box points and BBN-safe decay Yukawas, awaiting a clean `W49-DESERT-R2` package.
2. **Cosmology Candidate (`W48-COSMO-DM-INFLATION-CC`):** Cite `N_DW = 1` KSVZ axion dark matter (`f_a = 8.7e10..2.22e11 GeV`) and the `lambda_S = 5e-7` singlet inflation corridor (`n_s = 0.96490`, `r = 0.00357`) explicitly as *unaudited single-team candidates* pending `W49-XCOSMO` 2-loop radiative-stability verification.
3. **High-Mass Eikonal Contact Cusp & Missing 3PM Phase (`W48-UNIFIED-EIKONAL-BRIDGE`):** Report the `alpha = 1` square-root cusp (`4/3 - pi*sqrt(1 - alpha)`), negative delay (`-485.9 / M_P`) at $20 M_P$, quadrature drift (`0.125`), and missing 2-loop GR 3PM phase (`1.80e-15` vs `2.02e-9`).
4. **Principal3D UV Exchange & Asymptotic Coarse-Graining:** Report full compressed exchange failures at $2^{20}, 2^{21}$ (`9.48e-8, 2.37e-8`) and the slow $O(A^{-1/2})$ approach of `alpha_cg(2^{26}) = 0.9557`.
5. **Certified 19-Decade Vacuum-Energy Obstruction (`W48-COSMO` M3):** Report exact non-zero supertraces (`Str(M^0) = -130 / -136`) and the `10^{95.5}`–`10^{119.5}` radiative overshoot vs $\rho_\Lambda$.
6. **Nonperturbative Quantum Gravity & Dynamical Back-Reaction:** Restate that finite truncations, kinematic matter, and 4-point $b \ge R_s$ eikonal checks do not prove dynamical 4D quantum gravity or resolve black-hole interior microstates.

---

## Pre-Submission Claim Hygiene Checklist
- [ ] Zero references to `paper1/`–`paper4*` modified or Paper I / Paper II regulators equated with each other or $k$.
- [ ] Zero citations of refuted `W26-1` (`ab0ae252`), refuted `W44-SCATTER` (`37538aae`), refuted `W45-FERMIONSCAT` (`6578ac8c`), or refuted `W47-DESERT-COMPLETE` (`c7e1dfc3`) as positive results.
- [ ] Every theorem, number, and figure path traced strictly to its pinned merged SHA and compiled Lean `.lean` certificate (`0` sorry, `0` external imports).
- [ ] All PDF figures verified Arial-only via `pdffonts` and visually inspected at 300 dpi.
