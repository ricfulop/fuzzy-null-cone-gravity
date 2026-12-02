# Wave 14 Chat Brief 5 — Phase 3: Non-CL 10D IKKT Contours & Evolving-`w(z)` Cosmology (Gates 5 & 6)

**Suggested Model:** `gpt-6.2-sol` (or `claude-opus-5.5`)  
**Compute Budget:**  
- **Gate 5a (10D IKKT CPU Pre-Flight) & Gate 6 (Observational MCMC/Echoes):** **`$0` remote GPU strictly** (local CPU + Wave 14 SHA-256 cached data hub).  
- **Gate 5b (Modal GPU Scaling `N = 16 -> 32 -> 64`):** **`<= $100` hard cap — LOCKED until Gate 5a passes ALL exact `N = 2, 3` CPU checks (`< 1.5` SE, `0` Pareto tail pathologies) AND receives explicit user/coordinator unlock.**  
**Repository Rules (`AGENTS.md`):** Branch cleanly from `main` (`35f67a9beda43ede9f3e26620517ffbb4a975e1b`), NEVER use quarantined Wave 12 (`c3c4dca`), keep work inside `exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/`, NEVER `git push`, NEVER open PR.

---

## Context & Exact Failures from Wave 13 Tracks 3 & 4

1. **Gate 5 Blocker — Complex Langevin (`CL`) Failed CPU Pre-Flight (`Track 3`, `162fe98`):**
   - Archived at `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track3-10d-ikkt-phasefull-2026-12-02/report.md`: at damped Lorentzian `N = 2`, finest `CL` gave `Re<Tr X_0^2 / N> = 0.09082 +/- 0.00395` vs independent exact spectral quadrature **`0.05383630`** (`~9.4` SE bias!), and `5/6` original points favored Pareto power-law tails **despite fitted density exponents `p > 3`** (`6.96..7.61`), failing Nagata–Nishimura–Shimasaki exponential decay. Meanwhile `N = 4` "saddles" had full RMS residuals `1.46..12.81` and commutative/trivial `X_9` witnesses. **`$100` Modal cap was untouched (`$0` spent).**
2. **Gate 6 Blocker — Wave 11 `Model C` Falsified (`Track 4`, `a0a5f68`):**
   - Archived at `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave13-track4-live-observational-tests-2026-12-02/report.md`: Wave 11 `Model C` (`Q = beta H rho_DE`, `w0_micro >= -1`) is algebraically identical (`4.30e-16` max `E^2` rel err) to constant-`w`CDM (`w_shift = w0_micro + beta/3`) and is **falsified at `5.12–8.57 sigma`** across DESI DR2 + SDSS `f*sigma_8` + DESY5 (`Delta chi^2 = +13.23` vs `w0waCDM`) + Pantheon+ (`+6.51`) + Planck PR3 (`All-5 beta <= 0.0934` 95% CL).
   - Meanwhile `GRB 221009A` (`E_QG,1 >= 1.00e20 GeV`) and IXPE (`|xi| < 3.27e-12`) exclude dim-5 LIV (`a_3 = 0` mandatory), and live O1/O3 LIGO bounds `|R_B| < 0.643` (90% CL) leave Wave 12 Boltzmann echoes (`|R_B| = 0.145–0.334`) unexcluded until O5 / ET / LISA.

---

## Required Tasks

### Part A — Gate 5a (`$0` CPU Pre-Flight): Replace Complex Langevin & Beat Exact `N=2, 3` Quadrature
1. **Abandon Naive Complex Langevin:** Implement a bias-controlled sign-problem solver for 10D Lorentzian/phaseful IKKT (e.g., generalized **Lefschetz thimble holomorphic flow + parallel-tempered worldvolume HMC**, or path-optimization neural/basis contour deformation with exact Jacobian + phase reweighting + overlap monitoring).
2. **Mandatory Exact-Quadrature Gate (`N = 2` and `N = 3`):**
   - Reproduce Track 3's exact numerical quadrature `N = 2` observable `0.05383630` (and extend exact spectral quadrature to `N = 3`) within **`< 1.5` combined SE (`<= 2%` rel err)** with verified exponentially decaying drift/Jacobian tails (**`0` Pareto-tail failures**, `ESS` and overlap factor quantified explicitly).
   - Compute true full-gradient **non-Abelian `SO(9)` saddles** at `N = 4` (`max grad RMS < 1e-10`, genuinely non-commuting `[X_mu, X_nu] != 0`) and intersection/dominance structure.
3. **Strict Modal GPU Trigger (`Gate 5b`, `<= $100`):** Do **not** launch GPU jobs unless all Part A `N = 2, 3` CPU tests pass with zero warnings/pathologies and you have explicit authorization to expend up to `$100` on `N = 16 -> 32 -> 64` `SO(9) -> SO(3) x SO(6)` anisotropy scaling.

### Part B — Gate 6 (`$0` CPU via Wave 14 Hardened Data Hub): Evolving `w(z)` Microphysics & Multi-Messenger Ledger
1. **Import Wave 14 Gate 0 Loaders (`dataset_loaders.py`):** Use `research/wave14-gate0-hardening-and-dispatch-2026-12-02` (or `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate0-hardening-and-dispatch-2026-12-02/`): enforces SPD `DESI DR2 (13x13)`, `DESI DR1 (12x12)`, `SDSS DR12 FS (3x3 & 9x9)`, `DES-SN5YR cov_tot`, symmetrized `Pantheon+ cov (z > 0.01)`, live `Planck PR3 (215 TT/TE/EE bins)`, `GWOSC`, and `NASA HEASARC`.
2. **Genuine Dynamical `w(z)` Model (NOT Constant-`w`CDM):**
   - Derive an explicit **time-varying equation-of-state trajectory `w(z)`** (able to exhibit `w(z) > -1` at `z ~ 0` and thawing/crossing behavior compatible with BAO/SN, with ghost/gradient stability `c_s^2 > 0`, `M_Pl^2(z) > 0`, zero early-time recombination destruction) motivated by **Paper II Gate 3 Type `II_1` de Sitter diamond backreaction** or **Gate 4 heterotic modulus/axion runaway**.
   - Run full free-`Omega_m0` joint `emcee` MCMC across all `5` hardened datasets (separately for `DES-SN5YR` and `Pantheon+`, plus `DESI DR1` vs `DR2` stability check) and report honest `Delta chi^2`, `AIC/BIC` vs both `LambdaCDM` and `w0waCDM`.
3. **Multi-Messenger Prediction Ledger:** Combine Track 4's `(2+1)D` Kerr Teukolsky solver with **Gate 3's positive regulator** to extend live GWOSC checks onto additional GWTC-2.1/GWTC-3 high-spin events and freeze falsifiable forecasts for **LIGO O5 / ET / CE, LISA (`MCG-06-30-15`), Euclid DR1, and CMB-S4 (`r`, `N_eff`, dim-6 curvature couplings with `a_3 = 0`)**.

---

## Verification, Outputs & Hygienes

- Environment: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1`.
- Deliverables inside `exploratory/wave14_gate5_6_noncl_ikkt_and_cosmology/`: scripts, JSON results, pure-`Init` Lean 4.36.0 (`0` warnings, `0` `sorry`, clean `#print axioms`), Arial-only figures (`pdffonts`), `report.md`, `decisions.tsv` (explicitly logging `$0` GPU unless Gate 5a passes and Gate 5b is authorized), and `test_wave14_gate5_6.py` (`pytest -p no:cacheprovider`, `0` skips, `0` warnings).
- Zero banned 3-letter token (`chr(111)+chr(114)+chr(120)`); use `file://` links only (no desktop side-panel link schemes).
- Commit cleanly on `research/wave14-gate5-6-ikkt-cosmology-2026-12-02` (no push, no PR) and mirror to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate5-6-ikkt-cosmology-2026-12-02/`.
