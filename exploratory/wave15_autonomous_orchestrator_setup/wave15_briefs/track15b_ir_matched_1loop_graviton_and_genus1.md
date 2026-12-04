# Wave 15 Track 15B — IR-Matched 1-Loop 4D Graviton Positivity, Diamond Projector & 4D Genus-1 String Matching

**Target Model:** `gpt-6.2-sol` (`effort: xhigh`, `canDelegate: false`, `worktree: "own"`)  
**Compute Budget:** `$0` remote GPU spend (local CPU + Clarabel / high-precision multiprecision + offline Lean 4.36.0 `ELAN_OFFLINE=1`).  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`). **NEVER** use quarantined Wave 12 (`c3c4dca`). Work strictly inside `exploratory/wave15_track15b_ir_matched_1loop_graviton/`. Do **not** edit `paper1/`, `paper2/`, `paper3_su3_kms/`, or `paper4_4d_graviton_bootstrap/`. Never equate Paper I and Paper II nonlinear regulators. Never run `git push` or open a PR.

---

## 1. Exact Context from Wave 14 Gates 0, 2, 3 & 4

1. **Wave 14 Gate 2** (`285d3e7a674d27415b352fa88989df91f90cade2`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate2-1loop-dispersion-2026-12-02/`) **certified a rational Farkas no-go** (`0.044651` / `0.044667` / `0.044668` across `1x/4x/8x`, `0.00185%` drift `4x->8x`) against the *restricted finite-transfer 1-loop graviton SDP* ($q_0 = 10^{-4}, p_{\min} = 0.01, E/M = 0.01$, soft arc vs sharp heavy cut at $m^2 \ge 1$).
2. **Two concrete escape channels surfaced in Gate 2's H1/H2 ablations**, neither yet proven feasible at `8x`:
   - **Einstein–EFT soft/hard interference:** multiplying local contacts by the universal 1-loop soft factor collapsed phase-I residual from `0.375` down to `<= 1.1e-6`, but drove `g_0` up `118 -> 418 -> 956` and `g_3 ~ -2.66e4` across `1x -> 4x -> 8x`, with no validated `8x` primal witness.
   - **Reference/IR shift ($q_0 \to 4\times 10^{-4}$):** collapsed phase-I residual to `7.95e-8` at `4x` (`InsufficientProgress` `1.41e-5` at `8x`).
3. **Wave 14 Gate 3** (`89cf71b102ab93445035fc9917d84d5a8a8e188f`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/`) proved that only **orthogonal projectors** ($R^\dagger(1-R)=0$) preserve opticality + $W_3 + Q\text{-flux} = 0$, and showed the Lorentz-invariant **causal-diamond impact-parameter projector** $b = 2J/m \le b_D$ keeps `main`'s *tree* `R=8` cone feasible for $b_D \ge b_D^* \in (40, 45]/M$. It has **not** yet been tested in Gate 2's *1-loop* SDP.
4. **Wave 14 Gate 4** (`4d63c022111e30aba61ed7f966c549e4509c4330`) confirmed on-shell $a_3 = 0$ (forced by 4D $\mathcal{N}=1$ SUSY Ward identities, distinct from Track 4's photon LIV coefficient) and recorded the generic heterotic tree benchmark `(g_0, a_3, f_0) = (2*zeta(3) + 1, 0, 0)`, noting that **compactification-specific 4D finite genus-1 matching** (heterotic $\mathbb{Z}_{12}$, F-theory/Type IIB, Type I) remains missing.

---

## 2. Required Tasks

1. **Resolve Gate 2's IR / EFT-Interference Escape Channels with Exact `8x` Solves (Zero Box Hacks):**
   - Formulate the complete IR-consistent 1-loop dispersion system including **both** universal 1-loop soft EFT interference **and** finite hard 1-loop EFT interference (consistent with perturbative crossing and $t$-channel Regge/smearing bounds `Bellazzini et al. 2512.13780` & `Fernandez-Ruhdorfer-Serra 2603.15755`), fixing the runaway `g_0 ~ 956` artifact OR proving why EFT-loop interference must violate a physical perturbativity bound.
   - Run true joint convex SDP feasibility (strictly no coordinate-box checks) across nested **`1x -> 4x -> 8x`** (and `16x` check on key slices) at **`R = 8` and `R = 10`**. Solve with quadruple/arbitrary-precision SDPA/Clarabel or exact active-set refinement until solver status is unequivocally `Solved` (not `AlmostSolved`/`InsufficientProgress`).
2. **Test Gate 3's Causal-Diamond Projector Directly in the 1-Loop SDP:**
   - Apply $b = 2J/m \le b_D$ (scanning $b_D \in [10, 500]/M$) directly inside Gate 2's 1-loop finite-transfer system **both** with and without EFT interference, and test whether the diamond cut shifts $b_D^*$, modifies the soft-arc contradiction `0.04467`, or creates/destroys 1-loop positivity islands. Keep Paper II's diamond projector strictly identified as a bootstrap truncation/Paper II regulator (never equate with Paper I).
3. **Actual 4D Compactification Genus-1 Matching (Heterotic $\mathbb{Z}_{12}$ `(3,4,4)` vs Type IIB/F-Theory vs Type I):**
   - Replace H4's generic 10D torus surrogates with actual **4D compactification 1-loop massless thresholds + massive oscillator/KK shifts** (`(g_0, g_2, g_3, a_3 = 0, f_0)`): massless matter trace including hidden $D_8$ / unbroken $E_8$ sector (below vs above $\Lambda_h$), holomorphic/non-holomorphic 1-loop $R^4$ threshold terms (Kaplunovsky–Louis / Kiritsis–Obers / Basu conventions cleanly translated into Attack 1 normalization), and explicit parametric dependence on string coupling $g_s$ and compactification volume $v$.
   - Test true joint 1-loop island membership across `(g_s, v)` windows compatible with $\alpha_{\rm GUT} \approx 1/25$.
4. **Definitive Certification Outcome (Lean 4.36.0 pure-`Init` + High-Precision Primal Witness):**
   - Use Gate 0's exact rational-cone (`∀ D >= 1`) Farkas infrastructure (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/export_hardened_farkas.py`):
     - **Outcome A (Feasible):** Produce validated `8x` primal witnesses (positive PSD blocks, bounded Wilson coefficients, converged `4x -> 8x` island boundary) containing physical 4D genus-1 string points + Lean 4 ball-robust Farkas exclusions of out-of-island & `a_3 != 0` slices.
     - **Outcome B (Full No-Go):** If even IR-matched EFT interference + physically bounded perturbativity + 4D genus-1 shifts remain infeasible across `1x -> 4x -> 8x`, deliver a machine-checked Lean 4 dual Farkas no-go theorem pinning the exact obstruction.

---

## 3. Verification, Hygienes & Deliverables

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Deliverables inside `exploratory/wave15_track15b_ir_matched_1loop_graviton/`: clean Python scripts, JSON results, pure-`Init` Lean 4.36.0 file (`0` warnings, `0` `sorry`, axioms `[propext, Classical.choice, Quot.sound]`, zero `native_decide`, with live Lean mutation rejection tests), Arial-only figures (`pdffonts` verified), `report.md`, `decisions.tsv`, and `test_wave15_track15b.py` (`pytest -p no:cacheprovider -W error`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); clickable `file://` links only (never desktop side-panel link schemes); zero raw binaries.
- Commit cleanly on `research/wave15-track15b-ir-matched-1loop-graviton-2026-12-02` (`$0` GPU, no push, no PR) and mirror byte-for-byte to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15b-ir-matched-1loop-graviton-2026-12-02/`.
