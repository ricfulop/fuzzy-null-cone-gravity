# Standalone Parallel Chat Brief 4 — Track 3a & 3b: Evading the 10D IKKT Pfaffian No-Go & Phase-Full Matrix Emergence

**Recommended Model:** `gpt-6.2-sol` (effort `xhigh`/`ultra`) or `claude-opus-5.5` (effort `max`/`ultracode`)
**Remote Compute Budget:**
- **Track 3a (`CPU`):** **`$0`** (strictly local CPU + Clarabel SDPs + `N = 2..4` exact ED + offline Lean 4.36.0).
- **Track 3b (`Modal GPU`):** **EXPLICITLY AUTHORIZED up to a hard cap of `$100` on Modal GPUs ONLY AFTER Track 3a's CPU `N = 2..4` pre-flight test passes!** You MUST follow the mandatory Modal pre-flight, cost-logging, and hard-stop rules below.

---

## Copy-Paste Prompt

You are executing **Tracks 3a and 3b** of the Quantum Gravity ToE roadmap: testing whether wavefunctions/actions beyond Wave 11 Pillar 2's static/factorized/parity-symmetric 10D IKKT vacua dynamically generate **3+1D causal asymmetry / corner stiffness (`alpha_CS`)** and **4D emergent metric over 6D compactified dimensions (`S^2 x S^2` / fuzzy `(T^2)^3`)**, first via `$0` CPU pre-flight & phase-aware SDPs (Track 3a) and then via bounded `N = 8..32` phase-full complex-Langevin / Lefschetz-thimble GPU simulations up to the user-authorized `$100` Modal cap (Track 3b).

### 1. Repository, Isolation Rules & Baseline to Read First
- Repository root: `/Users/ricfulop/.local/share/openresearch/worktrees/db17dab4-9ce6-4c05-8419-37d96ef81d19/chat_5269026d-ff28-4b2b-8632-eaeb84be80ff`
- Read carefully first:
  - `AGENTS.md`, `exploratory/wave12_synthesis/report.md`
  - **Wave 11 Pillar 2** (`exploratory/wave11_pillar2_lorentzian_ikkt_emergent_corner/`): `report.md`, `module2a_s4_lorentzian_fluctuations_ghosts.py`, `module2b_emergent_corner_cs_and_gn.py` (exact Pfaffian Parity Conjugation Theorem: static `X_0 = 0`, `<10D`, commuting 6D, or decoupled `X_0` gives `Pf in R` -> `alpha_CS^ind = 0`; ONLY `X_0 != 0` coupled across all 6 non-commuting internal directions induces complex Pfaffian phase `i * Gamma_odd` in Euclidean / parity-odd cubic in Lorentzian!).
  - **Wave 11 Pillar 4 Section 3** (`exploratory/wave11_pillar4_flrw_ii1_cosmology_and_susy_sdp/module4b_susy_mixed_trace_planar_sdp.py`, caveats #3): in `D = 6, 10`, `det M` / `Pf` is genuinely complex (`|<Pf phase>| = 0.0373` at `D = 10`), so Wave 11's `SO(3) x SO(7)` and `SO(4) x SO(6)` SDPs only certified the **phase-quenched** relaxation and assumed `<tr_mk2> <= 0`.
  - **Wave 12 Pillar 3** (`exploratory/wave12_pillar3_matrix_chaos_and_eth/`): `module3a_*`, `module3b_*`, `module3c_*` (BMN `SO(3)+P` singlet ED, Yoshida symplectic trajectory integrator, Clarabel KMS SDP).
- Branch discipline:
  - Branch from Gate 0 (`research/wave13-gate0-farkas-and-datasets-2026-12-02`) into `research/wave13-track3-10d-ikkt-phasefull-2026-12-02`.
  - Keep ALL files inside `exploratory/wave13_track3_10d_ikkt_phasefull/`. Never modify `paper1/`–`paper4*` or Waves 1–12. Never `git push` or open a PR.

### 2. Track 3a — Local `$0` CPU Pre-Flight & Phase-Sensitive Bounds
1. **Evading the Pfaffian Parity No-Go Dynamically (`X_0`-Coupled Chiral 6D Sectors):**
   - Analyze both Lorentzian `exp(i S_bos) Pf(D_F)` and Euclidean `exp(-S_bos) exp(i Theta_Pf)` saddle structure when `X_0` couples non-trivially to all 6 non-commuting internal directions (`S^2 x S^2 x S^2` or chiral 6D flux) AND test whether a small SUSY-preserving mass/BMN flux deformation (`mu_0 > 0`) stabilizes an `SO(1,3)`-broken or cosmological time-evolving arrow-of-time (`<Tr(X_0 [X_4, X_5])>` + `I_3`).
   - Run exact `N = 2, 3, 4` finite-`N` benchmarks (Monte Carlo reweighting + exact Pfaffian checks vs Wave 11 `N=4, 6`) verifying exact parity cancellation controls (`X_0 = 0 -> Im log Pf = 0`, `|Pf|` even under `X_a -> -X_a`).
2. **Beyond Phase-Quenched SDPs (Complex-Phase Constraints & Exact `tr_mk2` Test in `D = 4, 6, 10`):**
   - Test explicitly on finite-`N` (`N = 4, 6, 8`) ensembles whether `<tr_mk2_{E,I}> <= 0` holds when including complex Pfaffian weights `exp(i Theta_Pf)`, and incorporate the real part of holomorphic/SUSY Ward identities sensitive to `Re(Pf * ...)` / Chern–Simons correlators in Clarabel SDPs (`R` up to feasible planar level), checking whether complex phase **sharpens** `SO(1,3) x SO(6)` vs `SO(4) x SO(6)` anisotropy symmetry breaking (`<t2_E> / <t2_I>`).
3. **Mandatory Gate Before Any Modal GPU Launch:**
   - Complete & pass a **fast local `N = 2..4` Complex-Langevin (CL) & holomorphic drift benchmark** on CPU: verify exact match against `N = 2, 3` analytic/reweighted observables (`<t2>`, `<S_ym>`, `<X_0^2>`, skewness criterion on the drift force decay `P(|K|) ~ |K|^{-p}` with `p > 3` so CL avoids wrong convergence!), and check adaptive step-size stability + gauge-cooling norm reduction.
   - **ONLY if Track 3a CPU `N = 2..4` CL/drift validation passes** (no runaway, `p > 3` drift decay, verified against exact small-`N` integrals) may you proceed to Track 3b.

### 3. Track 3b — Modal GPU Scaling (`N = 8..32`), Strictly Under `$100` Cap
- **Budget & Cost Discipline:**
  - Read the `modal` skill first (`.agents/skills/modal/SKILL.md` if present).
  - User explicitly authorized **up to `$100` total Modal GPU spend for Track 3b ONLY**. Never exceed `$80` planned / `$100` hard cap!
  - Use a single efficient GPU (e.g., `L4` or `A10G` or single `A100` for short bursts — calculate exact `$/hr * wall_hours` BEFORE launching any job, log the estimate in `decisions.tsv`, set a strict Modal `timeout` on every remote function so a runaway job cannot burn budget, and print actual billed/elapsed runtime at completion).
- **Science Target on GPU (`N = 8, 12, 16, 24, 32`):**
  - Run gauge-cooled Complex Langevin (`D = 10` Lorentzian & Euclidean IKKT with coupled `X_0` + 6D non-commuting mass/flux perturbations) across `N in {8, 12, 16, 24, 32}` on PyTorch/CUDA.
  - Measure eigenvalue extents `lambda_0 >= ... >= lambda_9` of `T_{mu nu} = (1/N) Tr(X_mu X_nu)` (**emergent `3+1` or `1+3` SSB ratio `lambda_max / lambda_min`**, testing whether 3 space + 1 time expand while 6 internal compactify!), Pfaffian phase average `|<exp(i Theta)>|`, induced `I_3` / corner stiffness stability, AND monitor Nagata–Nishimura–Shimasaki **drift-histogram tail slope `p` (must log `p > 3` pass vs `p <= 3` invalidation honestly per point — never suppress wrong-convergence points!)**.
  - Include negative controls (`alpha_CS`/complex-phase switched off -> recovers parity-symmetric phase-quenched extent).

### 4. Verification, Formal Proofs & Deliverables
- Thread/env discipline on local CPU runs:
  `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`
- Pure-`Init` Lean 4.36.0 (`ELAN_OFFLINE=1`, zero warnings, zero `sorry`, clean `#print axioms`) extending Wave 11's `Pfaffian` parity conjugation theorem to your `X_0`-coupled chiral 6D phase-inducing term or drift/moment positivity lemmas.
- Save cached/summarized GPU observable chains as **compact JSON / small `.npz`? NO large binary blobs >1 MiB in Git** — keep summarized observable statistics + drift tails in strict `allow_nan=False` JSONs under `exploratory/wave13_track3_10d_ikkt_phasefull/`, and place any large raw GPU checkpoints in `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13_track3_checkpoints/`!
- 300-dpi Arial-only PNG/PDF/SVG figures under `exploratory/wave13_track3_10d_ikkt_phasefull/figures/`, `/opt/homebrew/bin/pdffonts` verified strictly `ArialMT`/`Arial-BoldMT`, zero `$...$` mathtext, visually inspected via `read_file`.
- Zero banned 3-letter tokens (`chr(111)+chr(114)+chr(120)`), `decisions.tsv` (with Modal cost ledger!), `report.md` (with Honest Open Limits & drift-decay table), and `test_wave13_track3.py` passing locally offline (`ELAN_OFFLINE=1 pytest -p no:cacheprovider -v`, zero GPU calls in local pytest!).
- Commit cleanly on `research/wave13-track3-10d-ikkt-phasefull-2026-12-02` and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track3-10d-ikkt-phasefull-2026-12-02/`.
