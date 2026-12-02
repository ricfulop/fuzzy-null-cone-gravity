# Standalone Parallel Chat Brief 2 — Track 2: Breaking the `N_H >= 7` Orientifold Floor & Exact 4D 1-Loop Dispersion

**Recommended Model:** `gpt-6.2-sol` (effort `xhigh`/`ultra`) or `claude-opus-5.5` (effort `max`/`ultracode`)
**Remote Compute Budget:** `$0` (strictly local CPU + offline Lean 4.36.0).
**Goal:** Close Wave 11 Pillar 1's `N_H = 7` fine-tuning gap by finding `N_H = 1` orientifold/orbifold vacua that pass RR/K-theory/4-way closure, AND replace Wave 12 Pillar 2's rational low-spin GR proxy `c_gr_lowj` with the exact 4D 1-loop graviton + SM dispersive spectral density.

---

## Copy-Paste Prompt

You are executing **Track 2** of the Quantum Gravity ToE roadmap, uniting UV string compactification model building (evading Wave 11's `N_H >= 7` minimal Higgs-pair bottleneck) with exact 4D 1-loop graviton + Standard Model S-matrix positivity (removing Wave 12 Pillar 2's rational proxy `c_gr_lowj`).

### 1. Repository, Isolation Rules & Baseline to Read First
- Repository root: `/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_5269026d-ff28-4b2b-8632-eaeb84be80ff`
- Read these exact baselines first:
  - `AGENTS.md`, `README.md`, `exploratory/wave12_synthesis/report.md`
  - Wave 11 Pillar 1 (`exploratory/wave11_pillar1_orientifold_sm_moduli/`): `report.md`, `module1a_orientifold_tadpoles_higgs.py`, `module1b_flux_moduli_fourway_closure.py`, `module1c_worldsheet_yukawa_textures.py` (`Winner_ClassA_k001_NH7_Clean`: `N_H = 7` on rectangular `T^6/(Z_2 x Z_2)` forced 6 Higgs pairs to decouple at `M_int = 1.088e16 GeV`, plus literal Type IIA `1/sqrt(v_6)` vs `1/v_6` scaling and rank-2 factorizable Yukawa obstruction).
  - Wave 12 Pillar 2 (`exploratory/wave12_pillar2_loop_positivity_and_modular_gravity/`): `report.md`, `module2c_2loop_goroff_sagnotti_and_1loop_sdp.py` (line 443 defines rational proxy `c_gr_lowj = (261.0 / 30.0) / 120.0`), `module2d_sm_vs_mssm_1loop_sdp_and_genus1_convergence.py` (`svd_tol = 3e-5` on `R = 10` equilibrated SDP).
  - Wave 13 Gate 0: `exploratory/wave13_gate0_farkas_and_datasets/wave13_farkas_soundness.lean` & `export_farkas_certificates.py` (reuse for machine-checked Lean 4 Farkas certificates if any negative controls trigger `PrimalInfeasible`).
- Branch discipline:
  - Branch from the synced Wave 12 / Gate 0 branch (`research/wave13-gate0-farkas-and-datasets-2026-12-02`, atop `c3c4dca`) into `research/wave13-track2-nh1-and-exact-1loop-2026-12-02`.
  - Keep ALL new files under `exploratory/wave13_track2_nh1_and_exact_1loop/`. Never modify `paper1/`–`paper4*` or Waves 1–12. Never `git push` or open a PR.

### 2. Concrete Physics & Computational Objectives
1. **Break the `N_H >= 7` Wall -> Exact `N_H = 1` Minimal Higgs Orientifold / Orbifold Search:**
   - Understand structurally why Wave 11's rectangular `T^6/(Z_2 x Z_2)` search stopped at `N_H >= 7` (`3`-generation Pati–Salam / MSSM-like intersection rules + RR tadpoles `[8, 8, 8, 8]`).
   - Expand the exact integer search systematically to:
     - **Tilted tori (`b_r = 1/2`)** in Type IIA intersecting D6-brane `T^6/(Z_2 x Z_2)` and **`Z_6'` / `Z_2 x Z_4`** orbifolds (`I_ab`, K-theory `mod 2` probe cancellation, exact `RR` tadpole cancellation, exact `N = 1` `arctan` SUSY calibration with positive `Re Z > 0`), AND
     - **Heterotic / F-theory / MSSM exact discrete torsion benchmarks** if Type IIA tilted `T^6/(Z_2 x Z_2)` enforces an arithmetic lower bound `N_H >= 2` or `3` — PROVE either an `N_H = 1` (or strict `N_H = 1..2`) tadpole-clean solution OR a Diophantine **Lean 4 No-Go proof** explaining the exact lower bound per orientifold family while exhibiting the winning family that reaches `N_H = 1`!
   - On any surviving `N_H = 1` (or `N_H <= 2`) candidate: run Wave 11 `Module 1b` 4-way closure (`16 pi^2 G_N M_s^2` under both `1/v_6` and literal Type IIA `1/sqrt(v_6)` volume scaling!), 2-loop RK45 SM/PS coupling unification WITHOUT intermediate-scale fine-tuning of 6 decoy Higgses, and `Module 1c` non-factorizable worldsheet Yukawa Rank-3 check + CKM unitarity.
2. **Exact 4D 1-Loop Graviton + SM Dispersive Spectral Density (`c_gr_lowj` Replacement):**
   - Inspect `exploratory/wave12_pillar2_loop_positivity_and_modular_gravity/module2c_2loop_goroff_sagnotti_and_1loop_sdp.py` (lines 430–490) where `c_gr_lowj = (261.0 / 30.0) / 120.0` was used as a rational pure-GR low-spin proxy.
   - Derive and implement the **exact 4D 1-loop 2 -> 2 graviton + SM/MSSM (`n_s, n_f, n_v`) dispersive partial-wave spectral density** `rho_J^{1-loop}(s')` in `++--` and `++++` sectors (properly separating the forward/eikonal `t = 0` IR-regulated Coulomb/graviton exchange from the finite-impact-parameter / subtracted `J >= 2` and `J = 0` absorptive loop partial waves at scale `mu`).
   - Re-solve the Clarabel `R = 8` and `R = 10` IR-smeared 1-loop SDPs (`balanced_soc = True`, checking sensitivity across `svd_tol = 1e-8` vs `3e-5` AND exporting Lean 4 kernel-verified ball-robust Farkas certificates for any `PrimalInfeasible` negative controls via `wave13_farkas_soundness.lean` pattern!).
   - Quantify the exact percentage shift relative to Wave 12's `(g_0, g_2, a_3)` Bridge B (`N_sp = 118, M_new in [7.68e17, 1.80e18] GeV`) and Wave 10/11/Track 2 `M_s` string points! Also check if any `N_H = 1` candidate shifts `N_sp`, `M_new`, or `alpha_GUT`.

### 3. Standards, Verification & Packaging
- Thread/env discipline on all runs:
  `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`
- Pure-`Init` Lean 4.36.0 theorems (`ELAN_OFFLINE=1`, zero warnings, zero `sorry`, clean `#print axioms`) proving your new `N_H = 1` (or Diophantine floor) RR/K-theory/SUSY identities and any new exact rational 1-loop trace weights / Farkas controls.
- 300-dpi Arial-only PNG/PDF/SVG figures under `exploratory/wave13_track2_nh1_and_exact_1loop/figures/`, `/opt/homebrew/bin/pdffonts` verified strictly `ArialMT`/`Arial-BoldMT`, zero `$...$` mathtext, visually inspected via `read_file`.
- Strict `allow_nan=False` JSON outputs, zero banned 3-letter tokens (`chr(111)+chr(114)+chr(120)`), `decisions.tsv`, `report.md`, and `test_wave13_track2.py` passing `pytest -p no:cacheprovider -v` (`0` skips).
- Commit cleanly on `research/wave13-track2-nh1-and-exact-1loop-2026-12-02` and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track2-nh1-and-exact-1loop-2026-12-02/`.
