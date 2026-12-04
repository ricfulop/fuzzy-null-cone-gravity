# Wave 14 Chat Brief 1 — Phase 1: Cross-Family Audit & Reverse-Physics Lattice v2 (Gate 1)

**Suggested Model:** `claude-opus-5.5` (Cross-family independent auditor)  
**Compute Budget:** `$0` remote GPU (local CPU + offline Lean 4.36.0 `ELAN_OFFLINE=1` only)  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`), NEVER rebase onto or cherry-pick quarantined Wave 12 (`c3c4dca`), keep edits scoped cleanly, NEVER `git push`, and NEVER open a PR.

---

## Context & Exact Problem Statement

Wave 13 closed on `main` (`35f67a9`) with five cross-checked tracks plus a standalone **Reverse-Physics Lattice + Paper II `v0.5.3`** branch:
1. **Cross-family audit coverage gap:** Two high-stakes Gemini branches remain unaudited by a second model family (`claude-opus-5.5` or `gpt-6.2-sol`):
   - **Wave 13 Track 4** (`research/wave13-track4-live-observational-tests-2026-12-02`, commit `a0a5f68`, `gemini-4-neon-xhigh`): live GWOSC `(2+1)D` Kerr Teukolsky echo pipeline, DESI DR2 / SDSS DR12 / DES-SN5YR `cov_tot` / Pantheon+ / Planck PR3 MCMC falsifying `Model C` at `5.12–8.57 sigma`, and `GRB 221009A` / IXPE / NICER LIV bounds (`E_QG,1 >= 1.00e20 GeV`, `|xi| < 3.27e-12`). Archived at `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track4-live-observational-tests-2026-12-02/`.
   - **Reverse-Physics Lattice + Paper II `v0.5.3`** (`research/wave12-reverse-physics-lattice`, commit `d0e2d6f8`, `gemini-pro-orchestrator-neon`, worktree `/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_f7b559ef-7eb2-476b-a36c-434d6648e672`): `17` public pure-`Init` Lean 4 theorems (`QSTO:V+DEB` `R_cross = 1.0820 l_P`, `[B]4DQG + [B]FINENT`), RAD Gate 6, and Paper II `v0.5.3` (`63p`, `200` CPU checks). Archived at `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave12-reverse-physics-postulate-lattice-2026-12-02/`.
2. **Ancestry & `AGENTS.md` hygiene bug on `d0e2d6f8`:** `research/wave12-reverse-physics-lattice` branched from an older pre-`main` commit (`9bc6a7f`) and mixed `paper2/` changes with `exploratory/` files (`AGENTS.md` requires reading `paper2/README.md` before changing `paper2/`, keeping paper changes inside `paper2/`, and branching cleanly atop `main` `35f67a9`).
3. **Obstructions missing from Lattice v1:** `wave12_reverse_physics_lattice.lean` predates Wave 13 obstructions (`P2S-C1` falsification of naive 1-loop string-in-island claims, Track 2 `119/132` finite-transfer arc `PrimalInfeasible`, Track 1 `nu_l > 1` empty `l=0,1` pullback vs `W3+Q-flux=0`, Track 4 `Model C` constant-`w`CDM collapse, and `a_3 = 0` forced Lorentz invariance).

---

## Required Tasks

1. **Setup & Clean Ancestry:**
   - Start from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`) on a new branch `research/wave14-gate1-audit-and-lattice-v2-2026-12-02`.
   - Incorporate `exploratory/wave14_gate0_hardening_and_dispatch/` from `research/wave14-gate0-hardening-and-dispatch-2026-12-02` (or inspect its scratch mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/`) for hardened dataset loaders (`dataset_loaders.py`, `DESI DR1` + `DES-SN5YR cov_tot` + symmetrized `Pantheon+ cov`).
   - Do **not** merge or cherry-pick quarantined Wave 12 (`c3c4dca`).

2. **Adversarial Cross-Family Audit of Track 4 (`a0a5f68`) & Reverse-Physics / Paper II `v0.5.3` (`d0e2d6f8`):**
   - Follow Brief 0's severity taxonomy (`CRITICAL`, `MAJOR`, `MINOR`, `VERIFIED_PASS`) from `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-cross-family-audit-2026-12-02/report.md`:
     - Verify Track 4's `(2+1)D` Kerr Teukolsky mode-mixing sign conventions, Welch PSD whitening dof & injection SNR scaling, `DES-SN5YR` `cov_tot` vs `cov_sys`, `Pantheon+` `z_HD > 0.01` Hubble-flow cut, `Planck PR3` shift-prior calibration, `GRB 221009A` / IXPE / NICER provenance stratification, and all `9` Lean theorems.
     - Audit `wave12_reverse_physics_lattice.lean`, `build_reverse_physics_lattice.py`, `rad_reverse_physics_audit.py`, and Paper II `v0.5.3` (`paper2/paper2_einstein_gravity.tex`) — including running Paper II's verification suite from inside `paper2/` per `paper2/README.md`.
   - Output clean rebase/split blueprint (and prepare an isolated `paper2`-only cherry-pick recipe atop `main` `35f67a9` if Paper II `v0.5.3` passes audit).

3. **Build Reverse-Physics Lattice v2 (`exploratory/wave14_gate1_audit_and_lattice_v2/`):**
   - Extend the pure-`Init` Lean 4.36.0 (`ELAN_OFFLINE=1`, `0` warnings, `0` `sorry`, axioms subset of `[propext, Classical.choice, Quot.sound]`, NO `native_decide`) Reverse-Physics dependency lattice to include explicit `iff` equivalences and logical-independence countermodels for Wave 13 obstructions:
     - Constant-`w`CDM impossibility of phantom crossing (algebraic obstruction killing `Model C`);
     - Strict `a_3 = 0` parity/Lorentz symmetry forced by `GRB 221009A` + IXPE birefringence bounds;
     - Linearized TT corner pullback obstruction (`l=0,1` strictly empty, mixed `nu_l in [1.0396, 1.1371]`) vs `W3 + Q-flux = 0`;
     - Convex SDP island membership vs coordinate bounding-box counterexample (`P2S-C1`).

---

## Verification, Outputs & Hygienes

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Write `report.md`, `decisions.tsv`, Arial-only summary figures (`pdffonts` strictly `ArialMT`/`Arial-BoldMT`, zero `$...$` mathtext), and `test_wave14_gate1.py` (`pytest -p no:cacheprovider`, `0` skips, `0` warnings, plus live Lean mutation negative controls).
- Never mention or emit the banned 3-letter token (`chr(111)+chr(114)+chr(120)`); use clickable `file://` links only (never desktop side-panel link schemes).
- Commit cleanly on `research/wave14-gate1-audit-and-lattice-v2-2026-12-02` (`$0` remote GPU, zero `git push`, zero PR) and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/`.
