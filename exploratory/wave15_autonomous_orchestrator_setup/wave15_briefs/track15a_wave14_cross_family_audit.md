# Wave 15 Track 15A — Cross-Family Adversarial Audit of Wave 14 Gates 1–6

**Target Model:** `claude-opus-5.5` (`effort: xhigh`, `canDelegate: true`, `worktree: "own"`)  
**Compute Budget:** `$0` remote GPU spend (local CPU + offline Lean 4.36.0 `ELAN_OFFLINE=1` only).  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`). **NEVER** use quarantined Wave 12 (`c3c4dca`). Work strictly inside `exploratory/wave15_track15a_wave14_audit/`. Do **not** touch `paper1/`, `paper2/`, `paper3_su3_kms/`, or `paper4_4d_graviton_bootstrap/`. Never equate Paper I and Paper II nonlinear regulators. Never run `git push` or open a PR.

---

## 1. Mission & Strict Cross-Family Rule

Perform an independent, adversarial, recomputation-backed audit (never trust summaries, JSONs, or prose alone) of all finished Wave 14 gates:
- **Audited by you (`claude-opus-5.5`, independent of `gpt-6.2-sol`):**
  1. **Wave 14 Gate 2** (`285d3e7a674d27415b352fa88989df91f90cade2`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate2-1loop-dispersion-2026-12-02/`)
  2. **Wave 14 Gate 4** (`4d63c022111e30aba61ed7f966c549e4509c4330`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate4-heterotic-ftheory-2026-12-02/`)
  3. **Wave 14 Gates 5a & 6** (`90ccf207dba76260721ac9f98326e2b9e073a5d5`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/`)
  4. **Wave 14 Gate 0** (`2e64ac64e1ea8be85bcbd61117dd4b0f1fe780dd`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/`)
- **Mandatory cross-family sub-delegation via OpenResearch MCP `delegate` (`gpt-6.2-sol`, `effort: xhigh`, `worktree: "own"`, `$0` GPU):**
  Because Wave 14 **Gate 3** (`89cf71b102ab93445035fc9917d84d5a8a8e188f`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/`) and **Gate 1** (`chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate1-audit-and-lattice-v2-2026-12-02/` once finalized) were authored by `claude-opus-5.5`, you **MUST** delegate their sub-audits to **`gpt-6.2-sol`** (same-family self-audits are forbidden!).
  - For Gate 1: check `status` of `chat_1ca6ffb7-0065-4285-9d81-8bc5cfc6236b` or check whether its scratch mirror `report.md` and local commit exist; if it completed, spawn a `gpt-6.2-sol` sub-delegate to audit Gate 1 independently too (else log its live state honestly).

Follow the severity taxonomy established in `wave13-cross-family-audit-2026-12-02/report.md`: `CRITICAL`, `MAJOR`, `MINOR`, `VERIFIED_PASS`. Every `VERIFIED_PASS` or `CRITICAL` requires an independent script/calculation or independent theorem inspection executed cleanly with zero cached imports from the audited script.

---

## 2. Specific Adversarial Probes Required per Gate

1. **Gate 2 (`285d3e7`, GPT-6.2-Sol):**
   - Independently re-derive from `exact_sum_rules_4d.py` + `spectral.py` the soft graviton arc integrand (`q_0 = 1e-4`), the 9 `B_3` + 2 reference moments + `g_0, g_2, g_3, g_4` annihilator condition, and verify the integer Farkas separator actually annihilates local couplings across exact `Fraction.from_float` error balls (`0.044651..0.044668`) AND confirm `wave14_gate2_no_go.lean` genuinely covers `∀ D ≥ 1` and `∀ Q ≥ 1` without vacuous premises.
   - Independently probe the two evasion hints in `H1` / `H2` (universal soft EFT interference residual `<= 1.1e-6` and `q_0 = 4e-4` residual `7.95e-8`): verify whether either is genuinely primal-feasible or an equilibration/ill-conditioning artifact.
2. **Gate 3 (`89cf71b`, Opus -> audited by `gpt-6.2-sol` sub-delegate):**
   - Independently re-derive the projector rigidity theorem (`opticality` and `W_3 + Q-flux = 0` iff `R^dagger (1 - R) = 0`), test continuous smooth positive counterexamples, and verify the Clarabel `R = 8` SOCP against `main`'s Attack 1 `cvxpy`/clarabel formulation (`b_D^* in (40, 45]` threshold vs solver tolerances, `AlmostSolved` status, and Schur vs fixed-`a_3` bisection difference `2.995` vs `[3.006, 3.009]`).
   - Verify whether Gate 3's single-operator caveat (`5` distinct projectors across `5` subsystems) conceals hidden incompatibility when intersecting spectral & impact-parameter projections, verify `wave14_gate3_theorems.lean` (`29` theorems) plus live mutations, and audit `gate6_handoff.json` (`Gamma = 12.851`, `delta_w ~ 1.24e-61`, `w(z) >= -1` conditions).
3. **Gate 4 (`4d63c022`, GPT-6.2-Sol):**
   - Independently re-check Braun et al. (`1112.1097`) $\mathbb{Z}_{12}$ `(3,4,4)` equivariant cohomology characters, wedge-square rank-12+6 reduction (`H^1(wedge^2 V*) = (0,1)`), Smith normal form of `g - I` on `H_2(X_tilde, Z)`, order-2 hidden $E_8' \to D_8$ root projection (`112` surviving, `128` projected), two-loop RGE $\alpha_s(M_Z) = 0.12075$, and the no-scale flatness/runaway proof ($\partial_t^2 V = 0$).
   - Verify whether Gate 4's Attack 1 `R=6` `Solved` (`5.96e-7`) / `R=8` `AlmostSolved` (`-1.45e-6` negative weight) heterotic tree test genuinely places the point inside `main`'s Attack 1 cone or slightly outside on exact rational check.
4. **Gates 5a & 6 (`90ccf20`, GPT-6.2-Sol):**
   - Independently verify the analytic `P/r` Pfaffian pole bound in $\nabla\log\mathrm{Pf}$ and re-check `SU(2)` exact spectral importance (`0.05383298` vs `0.05383630`) + one `SU(4)` spin-3/2 saddle gradient RMS (`~1.7e-15`) and 1D steepest-cycle Stokes check.
   - Audit Gate 6's `27`-file loader SHA fidelity vs Gate 0 (`2e64ac6`), re-evaluate best-fit $\chi^2$ across `DR2/DR1 x DES-SN5YR/Pantheon+ + SDSS f*sigma_8 + Planck PR3` (`ΛCDM`, `CPL`, thawing DE), check MCMC diagnostics (`R-hat = 1.072`, `ESS/tau = 43.1`), verify whether any data leakage or double-counting exists between SDSS and DESI, and spot-check the two new GWOSC event templates (`GW190519_153544`, `GW200208_222617`).

---

## 3. Verification, Hygienes & Deliverables

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Write inside `exploratory/wave15_track15a_wave14_audit/`:
  - `report.md` (with executive verdict table: `CRITICAL`, `MAJOR`, `MINOR`, `VERIFIED_PASS` + specific release/promotion blockers for Tracks 15B–15E);
  - `audit_results.json` (machine-readable findings ledger);
  - independent reproduction scripts + sub-audit folders;
  - Arial-only PDF/PNG figure(s) (`pdffonts` verified ArialMT/Arial-BoldMT only, visually inspected);
  - `decisions.tsv`;
  - `test_wave15_track15a.py` (`pytest -p no:cacheprovider -W error`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); clickable `file://` links only (never desktop side-panel link schemes); commit zero raw binaries.
- Commit cleanly on `research/wave15-track15a-wave14-audit-2026-12-02` (`$0` GPU, no push, no PR) and mirror byte-for-byte to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15a-wave14-audit-2026-12-02/`.
