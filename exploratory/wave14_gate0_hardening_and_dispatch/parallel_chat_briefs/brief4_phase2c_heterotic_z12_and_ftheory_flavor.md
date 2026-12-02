# Wave 14 Chat Brief 4 — Phase 2c: Heterotic `Z_12` / F-Theory Flavor Bridge & 4-Way Gravity Closure (Gate 4)

**Suggested Model:** `gpt-6.2-sol` (or `claude-opus-5.5`)  
**Compute Budget:** `$0` remote GPU (local CPU + exact SymPy/NumPy/Clarabel + offline Lean 4.36.0 `ELAN_OFFLINE=1`)  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`), NEVER use quarantined Wave 12 (`c3c4dca`), keep work inside `exploratory/wave14_gate4_heterotic_z12_ftheory/`, NEVER `git push`, NEVER open PR.

---

## Context & Exact Wall Left by Wave 13 Track 2

Wave 13 Track 2 (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track2-nh1-and-exact-1loop-2026-12-02/report.md`, commit `417c8be`) decisively tested Type IIA intersecting D6 orientifolds:
- **D6 Toroidal `N_H = 1` Dead End:** In He–Li–Sun `Model 2` (and across all `64` 1-chiral / `128` 2-chiral non-parallel census entries), separating parallel `bc` branes to achieve `N_H = 1` leaves `U(1)_L x U(1)_R` net charge `(0, -2)` so **both cubic disk Yukawa matrices have Rank `0`** (`Y_u = Y_d = 0`), CKM is undefined at tree level, gauge couplings miss by `19%–20%`, holomorphic Hessian rank is `2` (unstabilized moduli), and Brief 0 (`P4-C1`, `P4-C2`) refuted prior fake anomaly/beta scripts.
- **`Z_6'` & `Z_4 x Z_2` Bounds:** `Z_6'` AAA hits quark Rank `<= 2`; Honecker `Z_4 x Z_2` gives `2` weak bidoublets minimum.
- **Surviving Viable UV Paths Identified by Track 2:**
  1. **Heterotic deformed standard embedding on the free `Z_12` quotient** at `(n_1, n_2, k) = (3, 4, 4)` (Bouchard–Donagi style exact MSSM spectrum): wedge-square characters `(0, 1)` retain doublet Wilson character `3k = 0 (mod 12)` **exactly once (`N_H = 1`)**, project out triplet `10k = 4 (mod 12)`, and saturate Chern-class anomaly (`c_2(V) = c_2(TX)`). **Open blockers left by Track 2:** unbroken hidden `E_8` contributes **`992` light helicity DOF** (`N_sp` jump if unlifted!), and explicit **moduli stabilization (`S, T, U`) + Rank-3 Yukawa textures** were not computed.
  2. **F-Theory local GUT / Higgs curve (`h^0 - chi = 1`):** Needs global lift + Yukawa rank-3 E_6/SO(10) flux data and low-energy Wilson matching.

---

## Required Tasks

1. **Commit to Heterotic `Z_12` `(3,4,4)` and/or F-Theory `h^0 - chi = 1` (Zero D6 Band-Aids):**
   - Formalize the free `Z_12` character/cohomology spectrum, bundle stability (Donaldson–Uhlenbeck–Yau / slope stability inside Kähler cone), and **explicit hidden-sector `E_8'` breaking + gaugino condensation** (lifting/decoupling the `992` hidden helicity DOF well above the 4D EFT cutoff so low-energy `N_sp` stays controlled!).

2. **Full Flavor, Unification, Moduli & Baryon-Number Computation:**
   - Compute explicit **Rank-3** up/down/charged-lepton/neutrino Yukawa textures (top-quark `O(1)` eigenvalue + Froggatt–Nielsen / worldsheet-instanton suppression for light generations + CKM/PMNS angles), proving `det(Y_u) != 0`, `det(Y_d) != 0` with `N_H = 1`.
   - Solve **2-loop MSSM/SM RG running** from compactification scale `M_c` / `M_string` down to `M_Z` (`alpha_1 = alpha_2 = alpha_3` within experimental bounds, `sin^2 theta_W(M_Z) = 0.2312`, `alpha_s = 0.1180`) using exact stabilized `(S, T, U)` (`hessian > 0`, `W_0` flux/non-perturbative minimum).
   - Verify dim-5 (`R`-parity / discrete `Z_N^R` / matter parity) and dim-6 proton decay bounds (`tau_p > 1.6e34 yr` vs Super-K).

3. **4-Way Gravity Closure & Track 4 Lorentz Constraint:**
   - Extract the low-energy species scale `M_s(N_sp, g_s)`, Planck mass `M_Pl`, Einstein-frame higher-curvature coefficients `(c_{R^3}, c_{R^4}, c_{RF^2})` with **`a_3 = 0` exact Lorentz invariance** (forced by Wave 13 Track 4 `GRB 221009A` `E_QG,1 >= 1.00e20 GeV` and IXPE `|xi| < 3.27e-12`).
   - Test those exact Wilson coefficients directly against **Gate 2 / `main` Attack 1** 4D graviton SDP bounds (and compare with Wave 14 Gate 0's Farkas verifier).

---

## Verification, Outputs & Hygienes

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Deliverables inside `exploratory/wave14_gate4_heterotic_z12_ftheory/`: exact integer/rational cohomology + Yukawa/RG/moduli scripts, JSON results, pure-`Init` Lean 4.36.0 (`0` warnings, `0` `sorry`, clean `#print axioms` proving `Z_12` anomaly cancellation, doublet-triplet splitting, `N_H = 1`, and Yukawa rank/charge conservation), Arial-only figures (`pdffonts`), `report.md`, `decisions.tsv`, and `test_wave14_gate4.py` (`pytest -p no:cacheprovider`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); use `file://` links only (no desktop side-panel link schemes).
- Commit cleanly on `research/wave14-gate4-heterotic-ftheory-2026-12-02` (`$0` GPU, no push, no PR) and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate4-heterotic-ftheory-2026-12-02/`.
