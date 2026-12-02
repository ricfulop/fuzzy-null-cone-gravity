# Wave 13 Gate 0: Machine-Checked Lean 4 Farkas Verifier, Live Multi-Messenger Dataset Hub & Parallel Track Dispatch

**Branch:** `research/wave13-gate0-farkas-and-datasets-2026-12-02` (branched from synced Wave 12 commit `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9` after merging `origin/main` at `9bc6a7f`)
**Scope & Budget:** Repository infrastructure, formal verification, live observational data caching, and parallel launch briefs inside `exploratory/wave13_gate0_farkas_and_datasets/` (`$0` remote GPU spend).

---

## Executive Summary

Gate 0 establishes three shared pillars needed before launching the parallel ToE research fronts:

1. **Wave 12 Sync & Repository Hygiene:** Merged `origin/main` (`9bc6a7f`, Waves 9 & 11 plus PR #42/#43) cleanly into Wave 12 (`c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, zero merge conflicts, `verify_wave12_hygiene.py` -> `CLEAN_ISOLATION`, `30 passed in 35.84s` across Wave 12 pytest suites).
2. **Machine-Checked Lean 4.36.0 Ball-Robust Conic Farkas Dual Verifier:** Formalized pure-`Init` algebraic soundness over mixed nonnegative (`R_+`), second-order cone (`Q_3`), and symmetric `2x2` PSD cones (`wave13_farkas_soundness.lean`) plus exact kernel-checked `38 x 2112` integer Farkas certificates (`wave13_farkas_4d_graviton_certificates.lean`) certifying Wave 12 Pillar 2's Clarabel `R = 8` 4D graviton bootstrap `PrimalInfeasible` negative controls with **zero `sorry`, zero warnings, and zero axioms** (`decide` compile `24.54s` offline).
3. **Persistent SHA-256 Live Observational Dataset Hub (`27` files, `89.55 MiB`):** Populated `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/observational_datasets_cache` (via `QG_DATA_CACHE`, zero binaries committed to Git) covering LIGO GWOSC (`GW150914`, `GW190521`, `GW190517_055101`), DESI DR2 & DR1 BAO, SDSS DR12 Full-Shape `f*sigma_8`, DES-SN5YR (`1,829` SNe Ia), Pantheon+SH0ES (`1,701` SNe Ia), ESA Planck PR3 CMB spectra + IRSA TAP schema, and NASA HEASARC Xamin TAP catalogs (IXPE, Fermi GBM, NICER), exposed via [dataset_loaders.py](dataset_loaders.py).

---

## 1. Machine-Checked Lean 4 Ball-Robust Conic Farkas Certificates

* **Soundness Framework ([wave13_farkas_soundness.lean](wave13_farkas_soundness.lean)):** Compiles offline (`ELAN_OFFLINE=1`) using pure core `Init` with axioms strictly in `{propext, Classical.choice, Quot.sound}`. Proves `nonneg_pairing_nonneg`, `soc3_pairing_nonneg`, `psd2_pairing_nonneg` (via exact Lorentz equivalence `(p+q)^2 - (p-q)^2 - r^2 = 4pq - r^2`), uniform perturbation preservation `scalar_ball_robust` and `soc3_ball_robust`, and `conic_farkas_infeasibility_sound` (`dotList z_nn s_nn + dotSocList z_soc s_soc = b_dot_z < 0 -> False`).
* **Exported 4D Graviton Certificates ([export_farkas_certificates.py](export_farkas_certificates.py) -> [wave13_farkas_4d_graviton_certificates.lean](wave13_farkas_4d_graviton_certificates.lean)):** Quantizes the shared `38 x 2112` Clarabel matrix `A_pre` at `S_A = 10^16` and dual vector at `S_y = 10^14` (`<= 1` float64 ULP perturbation), clearing the EFT `b_s` scaling factor identically over `Int`.

| Control Case (`R = 8, std`) | Clarabel Status | Clarabel `b^T z` | Scalars (`n_sc` / caps) | `2x2` PSD (`n_cp` / caps) | Min Scalar Safety / `L1` Ball | Min PSD Safety / `L1` Ball | Lean 4 Kernel `decide` Axioms |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `neg_im_m` (`-v_pole`) | `PrimalInfeasible` | `-1.00000` | `812` / `0` | `432` / `0` | `3.51e+12` | `1.40e+10` | `does not depend on any axioms` |
| `neg_overshoot` (`v_pole + 60 V_IR`) | `PrimalInfeasible` | `-1.0000` | `812` / `812` | `432` / `376` | `1.75e+10` | `2.41e+04` | `does not depend on any axioms` |
| `+v_pole` positive baseline | `AlmostSolved` | — | — | — | — | — | No infeasibility cert exists (verified) |

![Lean 4 Machine-Checked Ball-Robust 4D Graviton Farkas Certificates](figures/fig1_lean4_farkas_4d_graviton_certificates.png)

---

## 2. Live Multi-Messenger Observational Dataset Hub

Script [fetch_and_verify_datasets.py](fetch_and_verify_datasets.py) downloads, SHA-256 hashes, validates schemas/SPD covariances, and records checksums in [datasets_manifest.json](datasets_manifest.json). All loaders in [dataset_loaders.py](dataset_loaders.py) verify SHA-256 at runtime before opening cached arrays.

| Observatory / Archive | Datasets Cached (`datasets_manifest.json`) | Verified Live Schema / Integrity Check | Size on Disk |
| :--- | :--- | :--- | :---: |
| **LIGO GWOSC API v2** | `GW150914`, `GW190521`, `GW190517_055101` (`H1`+`L1` 32s 4096 Hz HDF5 + JSON meta + `catalogs_v2.json`) | `131,072` samples/det, `dt = 0.000244140625 s`, finite strain, merger GPS inside span | `~5.9 MiB` |
| **DESI & SDSS BAO/RSD** | `DESI DR2` (`13` pts), `DESI DR1`, `SDSS DR12` Full-Shape `f*sigma_8` (`9` pts) + full covariances | `DESI DR2` min eig `5.79e-3 > 0`; `SDSS DR12` min eig `4.08e-4 > 0` | `~6 KiB` |
| **Type Ia Supernovae** | `DES-SN5YR` (`1,829` SNe + `covsys_000.txt`), `Pantheon+SH0ES` (`1,701` SNe + `STAT+SYS.cov`) | Exact row/covariance matrix dimensions (`1829^2` & `1701^2`), zero NaNs | `~83.6 MiB` |
| **ESA Planck PR3 / IRSA** | Binned `TT` (`83` bins), `TE`, `EE` + IRSA TAP `Euclid`/`Planck` table schema | First acoustic peak at `ell = 225.165`, `D_ell = 5793.44 uK^2` | `~31 KiB` |
| **NASA HEASARC TAP** | `ixmaster` (`268` obs, max `2.19 Ms`), `fermigbrst` (`500` bright GRBs), `nicermastr` (`500` deep `>10 ks` obs) | Zero VOTable errors (`Astropy Table` parsed with filtered deprecated `erg` warning) | `~0.6 MiB` |

![Verified Live Multi-Messenger Observational Dataset Hub Overview](figures/fig2_live_observational_datasets_overview.png)

---

## 3. Standalone Parallel Track Briefs Ready for Launch

Five self-contained copy-paste briefs live under [parallel_chat_briefs/](parallel_chat_briefs/):

1. [brief0_cross_family_wave12_audit.md](parallel_chat_briefs/brief0_cross_family_wave12_audit.md) — Cross-family read-only audit of synced Wave 12 (`c3c4dca`) + Gate 0 Lean 4 Farkas verifier (`claude-opus-5.5` or `gpt-6.2-sol`, `$0` CPU).
2. [brief1_track1_paper2_common_regulator.md](parallel_chat_briefs/brief1_track1_paper2_common_regulator.md) — Track 1: Paper II common Galerkin Gaunt master action + fixed-kinematics 1-loop 4-graviton amplitude + pulled-back corner states + single Hamiltonian transfer operator (`claude-opus-5.5` or `gpt-6.2-sol`, `$0` CPU).
3. [brief2_track2_nh1_orientifold_and_exact_1loop.md](parallel_chat_briefs/brief2_track2_nh1_orientifold_and_exact_1loop.md) — Track 2: Breaking Wave 11's `N_H >= 7` floor toward `N_H = 1` + exact 4D 1-loop graviton/SM dispersive density replacing `c_gr_lowj` (`gpt-6.2-sol` or `claude-opus-5.5`, `$0` CPU).
4. [brief3_track4_real_data_falsification.md](parallel_chat_briefs/brief3_track4_real_data_falsification.md) — Track 4: `(2+1)`D Kerr Teukolsky evolutions on live GWOSC strain + full joint DESI DR2 / SDSS `f*sigma_8` / DES-SN5YR / Pantheon+ / Planck likelihoods testing Wave 11 Model C + NASA HEASARC LIV/strong-gravity bounds (`gemini-4-neon-high` or `claude-opus-5.5`, `$0` CPU).
5. [brief4_track3ab_10d_ikkt_nogo_evasion.md](parallel_chat_briefs/brief4_track3ab_10d_ikkt_nogo_evasion.md) — Track 3a (`$0` CPU complex-phase SUSY SDPs + `N=2..4` Complex-Langevin pre-flight gate) & Track 3b (`N=8..32` phase-full GPU complex-Langevin on Modal up to user-authorized `$100` cap, `gpt-6.2-sol` or `claude-opus-5.5`).

---

## Honest Open Limits

1. **Lean 4 Farkas Certificate Scope:** `wave13_farkas_4d_graviton_certificates.lean` certifies fixed-`S_A = 10^16` / `S_y = 10^14` quantized matrix certificates over `Int` using uniform `L1` rounding-ball margins (`<= 1` float64 ULP around Clarabel's SVD `A_pre` / `b_pre`); it formally links the integer cone pairing soundness theorems in `wave13_farkas_soundness.lean`, while float64 SVD extraction (`U, s, Vt` from `C_sc, C_0p, C_4p, C_04`) itself runs in NumPy/LAPACK outside Lean.
2. **Cached Observational Products:** Gate 0 caches 32-second 4096 Hz public GWOSC strain slices (`3` BBH events), compressed/binned Planck PR3 spectra (`TT`, `TE`, `EE` rather than full raw TOD maps), public BAO/RSD/SNe summary vectors/covariances, and HEASARC TAP catalog tables (rather than raw IXPE photon event FITS files, which Track 4 can fetch lazily into `QG_DATA_CACHE` only if spectral event-level analysis is needed).
3. **No Physics Claims Executed Yet on Tracks 1–4:** Gate 0 supplies the verified verifier, dataset hub, and launch briefs; solving `paper2/GOAL.md`, breaking `N_H >= 7`, evading the 10D IKKT Pfaffian No-Go, and falsifying Model C / echoes against live data occur in the parallel Track 1–4 chats.
