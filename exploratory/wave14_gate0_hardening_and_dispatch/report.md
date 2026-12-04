# Wave 14 Gate 0: Hardened Rational Farkas Verification, 27-File Dataset Hub & Master ToE Roadmap Dispatch

**Branch:** `research/wave14-gate0-hardening-and-dispatch-2026-12-02` (branched cleanly from `main` `35f67a9beda43ede9f3e26620517ffbb4a975e1b`)  
**Compute Budget:** `$0` remote GPU spend (local CPU + offline Lean 4.36.0 `ELAN_OFFLINE=1` only; zero raw binaries committed; zero remote push / PR)

---

## Executive Summary

Following the six Wave 13 + Reverse-Physics chats (`6e97ba0`, `4cea7e9`, `417c8be`, `162fe98`, `a0a5f68`, `d0e2d6f8`), Wave 14 Gate 0 establishes a clean, hardened foundation atop `main` (`35f67a9`) and dispatches Phases 1, 2, and 3 across five copy-paste-ready parallel chat briefs:

1. **Formally Linked Rational-Cone Ball-Robust Lean 4.36.0 Farkas Verifier (`G0-M1`, `G0-M2`, `G0-m1` Closed):**
   - `export_hardened_farkas.py` generates `wave14_farkas_certified_4d_graviton.lean` (`3,380` lines, pure core `Init`, zero imports, zero `sorry`, zero `native_decide`) compiling offline (`ELAN_OFFLINE=1`) in `49.85 s` (`55.81 s` total) with `0` warnings and axioms strictly `[propext, Classical.choice, Quot.sound]`.
   - Every certificate universally quantifies over **both** bounded integer perturbations `(dm_nn, dm_psd, db)` inside the exact `Fraction.from_float` error ball (`S_A = 10^15`, `S_Y = 10^12`, `eA = eB = 1` vs max quantization errors `0.970459` / `0.558539`) **and** all positive rational denominators `∀ D : Int, 1 ≤ D` (`= scale45 D (add45 b_Z db) -> False`):
     - `Wave14Farkas.neg_wrong_sign_pole_ball_infeasible`: `Clarabel AlmostSolved` (`t_margin = +0.005037`, `n_nn = 1869`, `n_psd = 783`), minimum SC/PSD safety ratios over the perturbation ball = `2.11e11`, RHS ball headroom = `4.18e13`, plus exact unquantized `Fraction` verification (`b.y = -1.5486e11`, `min_nn = 7.80e8`, `min_psd_rel_slack = 0.05517`).
     - `Wave14Farkas.neg_outside_g0_50_ball_infeasible`: `Clarabel Solved` (`t_margin = +133.8132`, `n_nn = 1867`, `n_psd = 783`), minimum SC/PSD safety ratios = `1.53e10`, RHS headroom = `1.14e8`.
     - Positive control `pos_feasible_vs` (`g_0 = 2 * zeta(3)`): `Solved`, `t_margin = -0.171289` (primal feasible; no Farkas certificate exists).
   - Verified by **3 live Lean 4 mutation-rejection negative controls** (`flip b_neg1`, `eA_neg1 := 0`, `flip y_neg1`) in `test_wave14_gate0.py` — all 3 rejected by the Lean kernel.

2. **Hardened 27-File Multi-Messenger Observational Dataset Hub (`D-m1`, `D-m2` Closed):**
   - `fetch_and_verify_datasets.py` + `dataset_loaders.py` verify `27` files (`89.55 MiB`, `93,903,505` bytes) in `2.38 s` via SHA-256 (`datasets_manifest.json`).
   - Enforces Cholesky SPD checks across `DESI DR2 BAO` (`13x13`, `min_eig = 0.005790`), newly added `DESI DR1 BAO` (`12x12`, `min_eig = 0.022360`, raw asymmetry `0.0`), `SDSS DR12 FS` (`9x9`, `min_eig = 0.000408`), `DES-SN5YR cov_tot` (`1829x1829`, `min_eig = 0.002230`, explicitly rejecting raw `cov_sys` which has `832` negative eigenvalues down to `-0.000651`), and `Pantheon+ STAT+SYS` (`1701x1701`, exact-symmetrized fixing raw `3.00e-8` asymmetry to `min_eig = 0.000803`), plus `GWOSC H1+L1` (`3` events, `131,072` samples), `ESA Planck PR3` (`83` TT + `66` TE + `66` EE bins), and `NASA HEASARC` (`IXPE 268`, `Fermi GBM 500`, `NICER 500`).

3. **6-Gate Master ToE Roadmap & 5 Parallel Chat Briefs:**
   - Synthesizes all surviving foundations and falsified paths across Wave 13 + Reverse-Physics into [toe_master_roadmap.md](toe_master_roadmap.md) and five ready-to-launch briefs under [parallel_chat_briefs/](parallel_chat_briefs/).

---

## Visual Summary

![Wave 14 Gate 0 Farkas Safety Headroom and Dataset Covariance Audit](figures/fig1_wave14_hardened_farkas_and_cov_audit.png)

*Figure 1 (`ArialMT`/`Arial-BoldMT`, 300 dpi): Panel A compares the exact integer Farkas margins over the `Fraction.from_float` quantization error ball (`eA = eB = 1` at `S_A = 10^15`, `S_Y = 10^12`) across all `∀ D ≥ 1` rational scalings. Panel B shows minimum covariance eigenvalues across all BAO/RSD/SNe Ia datasets, contrasting rejected indefinite `DES-SN5YR raw cov_sys` (`832` negative eigenvalues) against Cholesky-safe `cov_tot` and symmetrized `Pantheon+`.*

---

## Master File & Dispatch Index

- [toe_master_roadmap.md](toe_master_roadmap.md) — Unvarnished 6-Gate ToE Roadmap across Phases 1, 2, and 3
- [parallel_chat_briefs/brief1_phase1_cross_family_audit_and_lattice_v2.md](parallel_chat_briefs/brief1_phase1_cross_family_audit_and_lattice_v2.md) — Gate 1: Cross-family audit of Track 4 & Lattice/Paper II `v0.5.3` + Lattice v2
- [parallel_chat_briefs/brief2_phase2a_1loop_4d_graviton_dispersion_resolution.md](parallel_chat_briefs/brief2_phase2a_1loop_4d_graviton_dispersion_resolution.md) — Gate 2: Resolve `P2S-C1` & Track 2's `119/132` 1-loop arc infeasibility
- [parallel_chat_briefs/brief3_phase2b_paper2_nonlinear_corner_and_positive_regulator.md](parallel_chat_briefs/brief3_phase2b_paper2_nonlinear_corner_and_positive_regulator.md) — Gate 3: Nonlinear `O(kappa^2)` corner gluing & positive `R=8`-compatible regulator
- [parallel_chat_briefs/brief4_phase2c_heterotic_z12_and_ftheory_flavor.md](parallel_chat_briefs/brief4_phase2c_heterotic_z12_and_ftheory_flavor.md) — Gate 4: `N_H = 1` Heterotic `Z_12` `(3,4,4)` & F-theory `h^0 - chi = 1` Rank-3 flavor + 4-way closure
- [parallel_chat_briefs/brief5_phase3_non_cl_ikkt_contours_and_evolving_de.md](parallel_chat_briefs/brief5_phase3_non_cl_ikkt_contours_and_evolving_de.md) — Gates 5 & 6: Non-CL IKKT `$0` CPU pre-flight (before conditional `<=$100` Modal GPU) + evolving `w(z)` cosmology
- [export_hardened_farkas.py](export_hardened_farkas.py), [wave14_farkas_certified_4d_graviton.lean](wave14_farkas_certified_4d_graviton.lean), [hardened_farkas_results.json](hardened_farkas_results.json)
- [fetch_and_verify_datasets.py](fetch_and_verify_datasets.py), [dataset_loaders.py](dataset_loaders.py), [datasets_manifest.json](datasets_manifest.json)
- [make_wave14_gate0_figure.py](make_wave14_gate0_figure.py), [test_wave14_gate0.py](test_wave14_gate0.py), [decisions.tsv](decisions.tsv)
