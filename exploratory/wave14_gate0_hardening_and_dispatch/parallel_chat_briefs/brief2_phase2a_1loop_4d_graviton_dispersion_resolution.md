# Wave 14 Chat Brief 2 — Phase 2a: 1-Loop 4D Graviton Dispersion & Island Closure (Gate 2)

**Suggested Model:** `gpt-6.2-sol` (or `claude-opus-5.5` cross-family verifier)  
**Compute Budget:** `$0` remote GPU (local CPU + Clarabel / multiprecision + offline Lean 4.36.0 `ELAN_OFFLINE=1`)  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`), NEVER use quarantined Wave 12 (`c3c4dca`), work inside `exploratory/wave14_gate2_1loop_dispersion_closure/`, NEVER `git push`, NEVER open PR.

---

## Context & Exact Blocker to Resolve

1. **Brief 0 `P2S-C1` (CRITICAL — Wave 12 Falsification):** Wave 12 Pillar 2 (`module2d`) tested 1-loop string point inclusion using a separate per-coordinate min/max box check rather than joint convex SDP feasibility, falsely claiming loop-shifted string points sit inside the `R=8` islands. On Wave 12's own SDP, Brief 0 (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-cross-family-audit-2026-12-02/report.md`) proved all `8` `(point, corner)` pairs lie strictly outside (`g_2` `35%/47%` above island ceiling; `23%/33%` on `16x` grid).
2. **Wave 13 Track 2 Collapse (`119/132` `PrimalInfeasible`):** Using exact massless 4D optical cuts (`283/240` SM, `85/48` MSSM, rational `++++` `-N_eff/240` with `-60` SM / `0` MSSM+gravitino) and finite-transfer `t = -q` contour arcs (circle centered at `q/2`, radius `1 - q/2`, `q_0 = (0.01)^2`, smearing `p >= 0.01`, `E/M = 0.01`), Track 2 (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track2-nh1-and-exact-1loop-2026-12-02/report.md`) found **`0/44`** matched `R=8, 10` one-loop Clarabel solves feasible (`119 PrimalInfeasible`, `12 InsufficientProgress`, `1 NumericalError`).
3. **Wave 14 Gate 0 Tooling Available Now:** `exploratory/wave14_gate0_hardening_and_dispatch/export_hardened_farkas.py` (merged from `research/wave14-gate0-hardening-and-dispatch-2026-12-02` or read from `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/`) now provides a formally linked pure-`Init` Lean 4.36.0 rational cone (`∀ D ≥ 1`) ball-robust Conic Farkas verifier closing `G0-M1`, `G0-M2`, `G0-m1`.

---

## Required Tasks

1. **Reverse-Physics Premise Isolation of the `119/132` Infeasibility:**
   - Do **not** blindly tweak solver tolerances (`P2S-M1..M3`). Systematically isolate which physical or finite-truncation hypothesis makes Track 2's matched 1-loop system infeasible:
     - **Hypothesis H1 (Restricted local EFT truncation):** Missing higher-derivative operators `(g_3, g_4, ...)` or EFT–Einstein 1-loop interference in the fixed-transfer `q`-expansion;
     - **Hypothesis H2 (Finite-transfer arc vs smeared IR regulator mismatch):** Comparing finite-transfer `t`-arc subtractions at `q_0 = 10^-4` against smeared fixed-`t` IR log prescriptions (`ln(mu_IR / M_s)`), plus `d_g0` normalization;
     - **Hypothesis H3 (Mass-grid / impact-parameter truncation & `U_q` / positive regulator):** Does `4x -> 8x` mass/spin grid refinement (`j_max`, `n_m2`, `n_b`) or including finite thresholds `m_gap != 0` restore feasibility?
     - **Hypothesis H4 (Real UV spectrum constraint):** Test explicit heterotic `Z_12` `(3,4,4)` / Type I / Type IIB tree+1-loop shifted `(g_0, g_2, a_3 = 0)` — remembering Track 4's `GRB 221009A` + IXPE proof forces **`a_3 = 0`**, NOT nonzero `a_3`.

2. **Exact Convex SDP Membership & Dual Certification:**
   - Fix membership testing permanently: evaluate true **joint convex hyperplane / SDP feasibility** (zero coordinate-box hacks!), verified across **`1x -> 4x -> 8x` grid refinement**.
   - Use Wave 14's exact `Fraction` + Lean 4.36.0 universal rational-cone ball-robust Conic Farkas framework (`∀ D ≥ 1`, explicit `eA, eB` `Fraction.from_float` error bounds):
     - If a clean, consistent 1-loop dispersion formulation yields a feasible converged island containing consistent UV spectra: exhibit both **high-precision Clarabel primal witnesses** inside the island AND **Lean 4 ball-robust Farkas infeasibility certificates** ruling out points just outside the island boundary (plus `GRB 221009A`-excluded `a_3 != 0` slices).
     - If an IR/arc ansatz remains genuinely inconsistent: deliver a **machine-checked Lean 4 dual Farkas no-go theorem** pinning down the exact subset of sum rules + IR shifts causing primal infeasibility (`∀ D ≥ 1 ... -> False`).

---

## Verification, Outputs & Hygienes

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Deliverables inside `exploratory/wave14_gate2_1loop_dispersion_closure/`: solver + diagnostic scripts, JSON results, pure-`Init` Lean 4.36.0 Farkas/algebraic theorem file (`0` warnings, `0` `sorry`, clean `#print axioms`), Arial-only figures (`pdffonts` check), `report.md`, `decisions.tsv`, and `test_wave14_gate2.py` (with Lean mutation-rejection negative controls; `pytest -p no:cacheprovider`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); use `file://` links only (no desktop side-panel link schemes).
- Commit cleanly on `research/wave14-gate2-1loop-dispersion-2026-12-02` (`$0` GPU, no push, no PR) and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate2-1loop-dispersion-2026-12-02/`.
