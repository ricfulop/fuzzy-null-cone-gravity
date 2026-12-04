# Wave 15 Track 15E — 10D IKKT Matrix Bootstrap Pivot, Gate 3 vs Gate 6 Cosmology Adjudication & Diamond Operator Lift

**Target Model:** `gpt-6.2-sol` (`effort: xhigh`, `canDelegate: false`, `worktree: "own"`)  
**Compute Budget:** `$0` remote GPU spend (local CPU + Clarabel/SCS + SymPy/SciPy/emcee + offline Lean 4.36.0 `ELAN_OFFLINE=1`; **Gate 5b Modal GPU remains strictly locked at `$0`**).  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`). **NEVER** use quarantined Wave 12 (`c3c4dca`). Work strictly inside `exploratory/wave15_track15e_ikkt_bootstrap_and_cosmo_bridge/`. Do **not** edit `paper1/`, `paper2/`, `paper3_su3_kms/`, or `paper4_4d_graviton_bootstrap/`. Never equate Paper I (`paper1/`) and Paper II (`paper2/`) nonlinear regulators. Never run `git push` or open a PR.

---

## 1. Exact Context from Wave 14 Gates 0, 3 & 5a/6

1. **Gate 5a Held (`90ccf20`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/`):** Rotated linear contour reproduced exact `SU(2)` temporal extent (`0.00616%`), and two true full-gradient `SU(4)` spin-3/2 saddles passed (`RMS ~ 1.7e-15`, `33` orbit zero modes), **but** `SU(3)` angular cubature collapsed to `ESS = 2.76` and an analytic `P/r` pole in `nabla log Pf` forced persistent Pareto power-law drift tails on any linear-contour Monte Carlo. A sign-problem-free pivot is mandatory before ever considering GPU spend.
2. **Gate 3 (`89cf71b`, mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/`)** handed off:
   - An orthogonal-projector class ($b = 2J/m \le b_D$, $b_D^* \in (40,45]/M$) satisfying opticality, $W_3+Q\text{-flux}=0$, Krein non-negativity, RP, KMS, and `main` $R=8$ tree positivity—**but** across `5` separate test projectors with zero boosted-frame check and zero derived Kerr exterior wall $R(\omega)$.
   - `[gate6_handoff.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/gate6_handoff.json)`: non-reducible monotone Type $\mathrm{II}_1$ relaxation ansatz $\dot\rho_{\rm DE} = -\Gamma_r(\rho_{\rm DE} - \rho_\infty)$ in the **freezing** quadrant ($w_0 \ge -1, w_a \ge 0$), falsifiable by any genuine phantom epoch ($w < -1$) for non-interacting dark sector.
3. **Gate 6 (`90ccf20`)** showed canonical **thawing** DE ($w_0 \ge -1, w_a < 0$) beats $\Lambda$CDM (`Δχ² = -10.62` on DESI DR2+DES-SN5YR, `-3.06` on DR2+Pantheon+) using the hardened 27-file Gate 0 hub (`/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/`), though phantom-crossing CPL still fits better (`+4.21` to `+7.32`).

---

## 2. Required Tasks

1. **Task A — Sign-Problem-Free 10D IKKT Matrix Bootstrap Pivot (`$0` GPU CPU Gate):**
   - Formulate the **positivity / Schwinger–Dyson Matrix Bootstrap** (`Lin–Zheng–Han` style tracial moment hierarchy + gauge-invariant loop equations + fermionic Pfaffian/Majorana–Weyl identity constraints) for finite-$N$ (`N = 2, 3, 4`) and large-$N$ regulated Lorentzian/Euclidean 10D IKKT (`epsilon = m^2 = 1` benchmark from Gate 5a, plus regulated limit `epsilon -> 0`):
     - Test at **`N = 2`** directly against Gate 5a's exact spectral quadrature (`0.0538362979` Lorentzian temporal extent) — do certified SDP moment bounds tightly bracket the exact value with **zero sign problem and zero Pareto drift poles**?
     - Compute `N = 3, 4` and `N = \infty` bootstrap bounds on `<Tr X_0^2>`, `<Tr X_i^2>`, and $SO(9) \to SO(3)\times SO(6)$ symmetry-breaking order parameters (testing sensitivity around Gate 5a's `SU(4)` spin-3/2 saddle vs symmetric phase).
     - Separately benchmark whether a single **generalized Lefschetz-thimble flow** (gauge-fixed around the $r$-pole / radial holomorphic flow) avoids the `P/r` drift pole at `SU(3)` or remains inferior to the matrix bootstrap. Deliver clear criteria on whether `Gate 5b` GPU is superseded by bootstrap or warranted.
2. **Task B — Gate 3 Freezing vs Gate 6 Thawing vs CPL Head-to-Head on Hardened 27-File Data Hub:**
   - Using Gate 0's SHA-256 verified 27-file loader (`dataset_loaders.py` + `datasets_manifest.json`), run converged multi-ensemble MCMC (`ESS/tau >= 50` and `R-hat <= 1.02` across all chains, fixing Gate 6's `43.1` / `1.072` borderline CPL diagnostic!) comparing:
     1. $\Lambda$CDM;
     2. Gate 3's **non-reducible freezing relaxation** ansatz (`d rho_DE / dt = -Gamma_r (rho_DE - rho_inf)`, $w \ge -1, w_a \ge 0$);
     3. Gate 6's **canonical thawing** ansatz ($w \ge -1, w_a < 0$);
     4. General $w_0 w_a$CDM (CPL) **both** with $w(z) \ge -1$ prior and unconstrained phantom-crossing allowed;
     5. Explicitly test Gate 3's **interacting escape** ($\dot H \le 0$, $w_{\rm DE} \ge -1 - \Omega_m/\Omega_{\rm DE}$) only if non-reducible (never Gate 1/Track 4's constant-`w` `Q = beta H rho_DE`).
   - Quantify exact $\Delta\chi^2$, $\Delta\text{AIC}$, $\Delta\text{BIC}$, Bayesian evidence / WAIC, and significance of any **phantom-crossing preference (`w < -1`)** that would falsify Gate 3's non-interacting monotone $\mathrm{II}_1$ branch! Output updated pre-registered `euclid_forecast.json` comparison vectors.
3. **Task C — Causal-Diamond Projector Lift, Boosted-Frame Test & Kerr Wall Derivation Bridge:**
   - Address Gate 3's open limits directly:
     - **Single-operator intersection test:** On a single unified partial-wave + corner Hilbert space (`s, J` + angular bands), test whether imposing Gate 3's Lorentz-invariant diamond projector $2\sqrt{J(J+1)/s} \le b_D$ simultaneously satisfies opticality, $W_3+Q\text{-flux}$, Krein positivity, RP/KMS, and $R=8$ tree bounds (or quantify exact residual tradeoffs).
     - **Explicit boosted-frame invariance test:** Boost an explicit massive 2-particle / resonance partial-wave state by rapidity $\eta \in \{0.5, 1.5, 3.0\}$ along $z$ and verify the causal-diamond projector's Casimir invariant $2J/m \le b_D$ preserves its spectral weight and $R=8$ feasibility vs non-covariant $J \le L$ cutoffs which break cleanly under boosts.
     - **Kerr exterior wall response $R(\omega)$:** Check whether Gate 3's KMS Gibbs state + projector window uniquely fixes the frequency-dependent near-horizon wall reflectivity $R(\omega)$ (amplitude $|R(\omega)|$, phase/Boltzmann factor, and ringdown reflection cutoff) for Gate 6's `(2+1)D` Kerr Teukolsky pipeline—or honestly document the exact missing dynamical input connecting Paper II's diamond projector to curved Kerr quasi-normal modes.

---

## 3. Verification, Hygienes & Deliverables

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Deliverables inside `exploratory/wave15_track15e_ikkt_bootstrap_and_cosmo_bridge/`: scripts, JSON results, pure-`Init` Lean 4.36.0 file checking IKKT tracial moment identities / positivity invariants + freezing vs thawing / $\dot H \le 0$ algebraic bounds (`0` warnings, `0` `sorry`, axioms `[propext, Classical.choice, Quot.sound]`, zero `native_decide`, live mutation tests), Arial-only figures (`pdffonts` verified), `report.md`, `decisions.tsv`, and `test_wave15_track15e.py` (`pytest -p no:cacheprovider -W error`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); clickable `file://` links only (never desktop side-panel link schemes); zero raw binaries.
- Commit cleanly on `research/wave15-track15e-ikkt-bootstrap-cosmo-2026-12-02` (`$0` GPU, no push, no PR) and mirror byte-for-byte to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave15-track15e-ikkt-bootstrap-cosmo-2026-12-02/`.
