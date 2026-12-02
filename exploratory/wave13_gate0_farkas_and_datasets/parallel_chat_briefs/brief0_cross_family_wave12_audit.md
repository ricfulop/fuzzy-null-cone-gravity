# Standalone Parallel Chat Brief 0 — Cross-Family Adversarial Audit of Wave 12 & Gate 0

**Recommended Model:** `claude-opus-5.5` (effort `max`/`ultracode`) or `gpt-6.2-sol` (effort `xhigh`/`ultra`) — non-Gemini family required to close Wave 12's cross-family audit gap.
**Remote Compute Budget:** `$0` (strictly local CPU + offline Lean 4.36.0).
**Mode:** Read-only verification & adversarial audit (do not push branches or open PRs; save audit report under `exploratory/wave13_cross_family_audit/` on a fresh audit branch from Gate 0 or `c3c4dca`).

---

## Copy-Paste Prompt

You are an independent **cross-family adversarial reviewer** auditing our Quantum Gravity repository's **Wave 12** research frontier and **Wave 13 Gate 0** additions. Wave 12's earlier adversarial review (`07d1928c`) was performed within the same model family (`pro`), so your mission is to catch any hidden numerical circularity, fragile solver conditioning, overstated physics claim, incomplete Lean formalization, or unverified approximation across Wave 12 and Gate 0.

### 1. Repository & Branch Baseline
- Repository root: `/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_5269026d-ff28-4b2b-8632-eaeb84be80ff`
- Read `AGENTS.md`, `README.md`, and `exploratory/README.md` first.
- Verify git ancestry before starting:
  - `origin/main` is at `9bc6a7f` (Wave 11 merged + PR #42/#43).
  - Synced Wave 12 commit is `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9` (`research/wave12-deep-qg-frontiers-2026-12-02`, with `origin/main` merged in cleanly).
  - Wave 13 Gate 0 branch is `research/wave13-gate0-farkas-and-datasets-2026-12-02`.
- Create an isolated branch `research/wave13-cross-family-audit-2026-12-02` from the Wave 13 Gate 0 branch. Keep ALL new files inside `exploratory/wave13_cross_family_audit/`. Do NOT edit `paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`, or Wave 1–12 files (unless specifically instructed later), do NOT `git push`, and do NOT open a PR.

### 2. Targets to Audit Cold (Run Code & Inspect Outputs Yourself)
1. **Wave 12 Synthesis & All 4 Pillars:**
   - Synthesis: `exploratory/wave12_synthesis/report.md`, `exploratory/wave12_synthesis/verify_wave12_hygiene.py`.
   - Pillar 1 (`exploratory/wave12_pillar1_bh_interior_and_echoes/`): `mu-bar` vs `AOS` vs `mu_0` bounce scaling (`module1a`), Kerr Leaver QNM + `s = -2` Sasaki–Nakamura reflectivity & LIGO O5/ET/LISA SNR claims (`module1b`, `module1d`), `wall_and_phase_sensitivity_chi099`, 14-qubit Page remnant curve (`module1c`). Probe sensitivity to echo-cavity wall position `r_wall`, spin `chi -> 0.99`, and SNR threshold definition.
   - Pillar 2 (`exploratory/wave12_pillar2_loop_positivity_and_modular_gravity/`): 70-digit VS optical widths & Herglotz winding (`module2a`), genus-1 `(T^2)^3` `I_E2` compactification integral (`module2b`), 2-loop Goroff–Sagnotti running + Clarabel 1-loop SDP with `dg2 = 0.0`, rational low-spin GR proxy `c_gr_lowj = (261/30)/120`, and `R = 10` `svd_tol = 3e-5` vs `1e-8` filtering (`module2c`, `module2d`). Attack whether `svd_tol = 3e-5` drops constraining UV rows or hides ill-conditioning.
   - Pillar 3 (`exploratory/wave12_pillar3_matrix_chaos_and_eth/`): `SO(3) + parity` projected BMN ED level repulsion (`module3a`), Yoshida symplectic Benettin trajectories & `SU(N <= 12)` `K_tan` convergence (`module3b`, `module3d`), BPS fuzzy-sphere scar tower vs Clarabel degree-8 KMS SDP bands (`module3c`). Check whether finite-`N` OTOC plateaus or partial `K_tan = 32, 10, 6` KS sums bias `x_c` or `h_KS / N^2`.
   - Pillar 4 (`exploratory/wave12_pillar4_qec_holography_and_mmi/`): `G_q^{1/2}` Wenzl–Kirillov whitening (`module4a`), `H^2` vs `S^2` MMI/RT phase (`module4b`), spin-1 upgrade (`module4d`), smooth-Gamma Type `II_1` clock Goldilocks window (`module4c`). Check finite-`k` `k = 4` vs `k >= 8` behavior and `I_3` tail claims.
2. **Wave 13 Gate 0 Lean 4 Farkas Verifier & Dataset Hub:**
   - Audit `exploratory/wave13_gate0_farkas_and_datasets/wave13_farkas_soundness.lean`, `export_farkas_certificates.py`, and `wave13_farkas_4d_graviton_certificates.lean`.
   - Specifically verify: Does the exported integer quantization `S_A = 10^16`, `S_y = 10^14` really close every rounding gap between Clarabel float64 `A_pre`/`b_pre`/`col_sc`/`b_s` and the Lean `decide` theorems? Does multiplying scalar inequalities by `bs_Z` introduce any sign/overflow/zero degeneracy? Confirm `ELAN_OFFLINE=1 /Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean` passes with zero warnings/axioms and confirm `+v_pole` positive control fails to produce a dual cert.
   - Verify `dataset_loaders.py` SHA-256 verification and covariance SPD checks against `datasets_manifest.json` (`QG_DATA_CACHE=/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache`).

### 3. Execution Environment & Deliverables
- Set env on all commands:
  `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`
- Write standalone adversarial probe scripts (`exploratory/wave13_cross_family_audit/audit_probes.py`, `test_cross_family_audit.py`), `report.md` (graded **CRITICAL / MAJOR / MINOR / VERIFIED_PASS** findings with exact file/line/reproduction outputs), and `decisions.tsv`.
- Any figures must use strictly `Arial` (`ArialMT` / `Arial-BoldMT`, zero `$...$` mathtext, verified by `/opt/homebrew/bin/pdffonts` and visually inspected via `read_file`).
- Mirror `exploratory/wave13_cross_family_audit/` cleanly to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-cross-family-audit-2026-12-02/` upon commit on your branch.
