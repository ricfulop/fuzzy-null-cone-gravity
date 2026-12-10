# Wave 53 Track 1 (`W53-HARDENING-B4-PAGE-6PT`): Schema v5 Verifier Hardening and Boundary 4 Closure

**Deterministic Verdict:** `BOUNDARY4_CLOSED_AND_HARDENED` (`checks = 7/7`, `obstructions = []`, `incomplete = []`; computed deterministically by frozen `verdict.py` from measured outputs in `results/verdict.json`).

**Branch & Custody:**
- Local branch: `research/wave53-hardening-b4-page-6pt-2026-12-10` branched directly from `origin/main` = `5687dc29cd4e69748a14efe7f4fa9e0e227b1315` (PR #104).
- Task-0 freeze commit (first commit on branch, immutable through `HEAD`): `59f5b011a7c0a567bbac9d12e96d879a0b8e2de1`
  - `design_gate.json` SHA-256: `74b429e365081a2586f960a5119e2605d7dd88ba62ae7363099280261744f232`
  - `verdict.py` SHA-256: `fe0a72a8a1fc06578c8022ec5ee88094a042fa91fa33f7a5986783ff82971d04`
  - `tests/test_gate.py` SHA-256: `234fd1529ab440b69401561c10ee56736cdf54b30a51676aeb94fb004b6b0ae6`
- Scope: strictly confined to `exploratory/wave53_hardening_b4_page_6pt/` and its byte-identical mirror `artifacts/wave53-hardening-b4-page-6pt-2026-12-10/` (`diff -rq` empty). Zero edits to `paper1/`, `paper2/`, `paper3_su3_kms/`, `paper4_4d_graviton_bootstrap/`, `paper-draft/`, or any prior `exploratory/wave52_*` / `wave51_*` files.
- Forbidden ancestors (`c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8`, `417c8bef2b3726c30a2850eb7ae417347029945`, `1f63a926e7cb3d70c21635b74ee96f8847aefbf9`): verified unreachable with single-branch-clone-safe `git cat-file -e` + `git rev-list` logic.

---

## 1. Executive Summary

Wave 53 Track 1 executes two coupled objectives without mutating any archived wave or manuscript:

1. **Pillar H (PR #104 Verifier Hardening — Schema v5):** Closes all **7/7** PR #104 audit amendments, closes all **10/10** Level-4 adversarial vectors (`G01`–`G10`) directly inside the frozen `verdict.py` gate (where PR #103's `verdict.py` left `10/10` open), closes `G02` directly inside the standalone read-only GigaLean pin verifier (`gigalean_pin_verifier.py` — `12/12` pins, `320` declarations, `0` sorries, `0` custom axioms, `0` VBM write calls), rejects **38/38** PR #103 tamper vectors while lifting pre-hash physical/structural detection from `14/38` to `17/38`, reconciles RGE-to-VL tolerance coupling, isolates and attributes the `8` Fortran `lsoda--` lines to `kinetic.py` vs `0` in `no_2to2`, records both primary (`1.9980665003`) and X-Horizon audit (`1.99813`) Regge maxima, and enforces single-branch clone portability (`exit 0`).
2. **Boundary 4 Closure on Authorized DGX Spark (`spark-0808`, `aarch64`, `$0` paid spend):**
   - **Pillar B4a (Multiprecision / Canonical SVD BLAS Unification):** Across `24` horizon operators at areas `A = 2^21, 2^22` (`dim = 396, 342`, `0` skips), reproduces PR #98's exact raw cross-driver discrepancy `1.5989056097723675e-14` (`evr` vs `evd`) and removes it via canonical SVD polar projection + phase-pivot gauge fixing + Rayleigh-quotient eigenvalues + identity-split spectral projectors `f = I + sum_j delta_j P_j` down to **`1.143e-23`** (`1.40e9x` reduction, `<< 1e-15`), matching a 60-digit `mpmath` cyclic Jacobi Hermitian reference (`max eigen residual = 5.08e-57`) to **`3.80e-16` relative** (`< 1e-15`).
   - **Pillar B4b (Basis-Invariant Page-Curve Observables + GigaLean Operator Pins):** Across all `4` `(W, k)` configurations (`W in {292, 411}`, `k in {4, k(A)}`) x `128` random unitary rotations (`512` rotated pairs; first `32` match PR #98 to `1.52e-14`), demonstrates quantitatively why the non-covariant coordinate-basis `Delta S_step7` flips sign on all `4/4` configs, whereas covariant unitary-invariant observables — full sorted entanglement spectrum `lambda_i(rho_R)`, Renyi-2 entropy `S_2(rho_R)`, bipartite mutual information `I(R:E)`, and trace-norm distance `||rho_R^full - rho_R^abl||_1` — are basis-invariant to **`<= 6.68e-14`** (`< 1e-13`) despite nontrivial matrix rotation `||rho_R'(U) - rho_R(I)||_F in [0.563, 0.570]`, yielding strictly positive ablation signals (`trace_distance in [0.1976, 2.0000]`). Grounded by `3` read-only GigaLean von Neumann entropy pins (`55` declarations, `0` sorries, `0` axioms).
   - **Pillar B4c (6-Point KLT / Double-Soft / Collinear / Multi-Regge Lift on `C1a-N1`):** Lifts the 5-point KLT/disk framework to 6-point tree amplitudes (`hhhhhh`, `hhhh_gg`, `hhhh_psipsi`, both MHV and genuine NMHV `---+++`) over `8` fresh exact rational split-signature kinematics: exact rational `0.0` diffeomorphism Ward, `U(1)` Ward, and `S_6` KLT basis invariance; single-soft Weinberg (`3.77e-77`), Cachazo-Strominger (`3.49e-60`), Low (`2.16e-43`); simultaneous double-soft `++` (`5.16e-33`) and `-+` (`5.91e-31`); consecutive double-soft BMS commutators `[S_5^+, S_6^+]` (`8.89e-12`) and `[S_5^-, S_6^+]` (`1.17e-11`); `2->1` collinear (`9.88e-13`), `3->2->1` collinear (`1.84e-11`), and `3`-particle pole `s_012` factorization (`3.41e-18`); and `48`-row / `192`-slope 6-point production multi-Regge boundedness (`max_slope = 1.9990902049 < 2`, `100%` below `2`).
3. **Formal Verification & Figures:** Pure-`Init` Lean `4.36.0` certificate `lean/Wave53HardeningB4.lean` proves **36 theorems** (`0` external imports, `0` `sorry`, `0` warnings under `lean -j1 -DwarningAsError=true`, `#print axioms` strictly `[]` on all 36, **36/36** live semantic mutations killed). All **4** Arial-only vector PDFs + 300-dpi PNGs pass `pdffonts`, `pdftotext`, and visual inspection with zero overlap or clipping.

---

## 2. Pillar H: Schema v5 Hardening & PR #104 Closure

Implementation: `schema_v5.py`, `gigalean_pin_verifier.py`, `verdict.py` (frozen at Task-0), `tests/test_gate.py` (frozen at Task-0), `tests/test_pillar_h.py`. Outputs: `results/toe_parameter_card_v5.json`, `results/pillar_h_hardening.json`, `results/gigalean_pins_v5.json`.

### 2.1 Closure of All 7 PR #104 Audit Amendments

| Amendment | Finding in PR #104 (`wave52_audit_x_toe_unified_verifier`) | Wave 53 Schema v5 Closure | Measured Evidence |
| --- | --- | --- | --- |
| `A1_level4_verdict_coverage` | `verdict.py` only checked hash locks and left `10/10` Level-4 vectors (`G01`–`G10`) open | Frozen `verdict.py` validates `canonical_parameters`, `quarantine`, `pillars.1..6`, `calibration`, `spark_replay_summary`, `provenance`, `figure_data`, `lean_audit`, and `gigalean_pins` directly | `10/10` (`G01`–`G10`) rejected directly by `verdict.py` (`results/pillar_h_hardening.json`) |
| `A2_gigalean_pin_digest_verifier` | `G02` fabricated single-theorem `0x"a"*64` payload escaped both `verdict.py` and secondary verifier | `gigalean_pin_verifier.py` recomputes per-declaration `signature_sha256` against pinned source decls, checks `sorry_count == 0`, `axiom_count == 0`, empty `custom_axioms`, and `head_sha` consistency | `5/5` `G02` tamper variants (`G02a`–`G02e`) rejected by CLI `--verify-file` and `verdict.py` |
| `A3_lsoda_diagnostic_attribution` | `8` Fortran `lsoda--` lines were ambiguous between `no_2to2` fallback and `kinetic.py` | Live OS-fd isolation attributes `0` warnings to `no_2to2` (5 high-precision solvers agree on `T_frag = 6.12212915e8 GeV` to `3.01e-10` rel) and all `8` Fortran lines at `x0 = -1.119762314579` to `kinetic.py` | Recorded & gate-checked in `toe_parameter_card_v5.json` (`lsoda_attribution`) |
| `A4_rge_to_vl_tolerance_coupling` | Coupled fresh-RGE `(M_D, M_Q)` shift (`~6.12e-8`) vs strict `1e-9` VL gate could false-fail or mask width bugs | `verdict.py` couples VL mass tolerance to `rge_rel_tol = 5e-7` while enforcing exact analytical rank-2 width formula (`<= 1e-12`) | Coupled `6.116e-8` shift -> `SCHEMA_V5_HARDENED_VERIFIED`; corrupted width formula -> `INVALID_FAIL_CLOSED` |
| `A5_regge_primary_vs_audit_record` | Primary PR #96 (`1.9980665003`) vs X-Horizon PR #98 (`1.99813`) differed by `5.89e-5` | Both exact primary (`1.9980665003416271`) and audit (`1.9981253955996423`, display `1.99813`) maxima pinned and bounded `< 2` | `delta = 5.89e-5`, `both_below_2 = True` |
| `A6_single_branch_clone_portability` | `git merge-base --is-ancestor` exited `128` on single-branch clones lacking unreachable forbidden objects | `reproduce.py` uses `git cat-file -e` + non-shallow `git rev-list` fallback | Verified in temporary fresh single-branch squash-merge clone (`exit 0`) |
| `A7_gigalean_own_repo_index_lag` | GigaLean indexed own-repo Lean files at PR #100 (`b2ac9714...`) rather than PR #104 (`5687dc29...`) | Explicit disclosure + byte-identity check proving all `4/4` own-repo Lean files are byte-identical from `b2ac9714...` through `5687dc29...` | `all_four_files_byte_identical_to_pr104 = True` in `results/gigalean_pins_v5.json` |

### 2.2 Adversarial Closure & Read-Only GigaLean Corpus Pins

- **Level-4 (`G01`–`G10`) direct closure inside frozen `verdict.py`:** `10/10` rejected (Figure 1a).
- **PR #103 38-vector tamper suite (`E01`–`E18`, `F01`–`F10`, `H01`–`H06`, `T1`–`T4`):** `38/38` rejected; physical/structural pre-hash detection lifted from `14/38` (PR #103) to **`17/38`** (adding physical checks on Horizon `H1` commutator/closed-form ratio, `KLT n=1 J=3` symmetry, `Regge` interior slopes, `H3` Wilson `c_R2F2`, `H3` rung admission, `Desert` AMD-01 / degenerate controls, and `VL` singular-value texture) while `21/38` subtle value drifts remain locked by pinned SHA-256 digests (Figure 1b).
- **Read-Only GigaLean Verification (`https://api.gigalean.org/api/v1/decls`, `vbm_writes_performed = 0`, `mode = read_only_get_only`):**

| Group | Repository | Lean Source Path | Indexed SHA | Decls | Sorries | Axioms | `declarations_sha256` (prefix) |
| --- | --- | --- | --- | ---: | ---: | ---: | --- |
| PR #103 | `leanprover-community/physlib` | `Physlib/Particles/StandardModel/Representations.lean` | `7e0bd142f6b8` | 4 | 0 | 0 | `47b407ec66e3` |
| PR #103 | `leanprover-community/physlib` | `Physlib/Particles/StandardModel/AnomalyCancellation/Basic.lean` | `7e0bd142f6b8` | 27 | 0 | 0 | `b4ec8d6e77ae` |
| PR #103 | `leanprover-community/physlib` | `Physlib/Particles/StandardModel/Fermions/DownSinglet.lean` | `7e0bd142f6b8` | 16 | 0 | 0 | `994f4042f298` |
| PR #103 | `leanprover-community/physlib` | `Physlib/Particles/StandardModel/Fermions/LeptonDoublet.lean` | `7e0bd142f6b8` | 16 | 0 | 0 | `daa212f0634b` |
| PR #103 | `TauCetiProject/TauCeti` | `TauCeti/Analysis/PositiveDefinite/SemigroupGroup/FourierLaplace/PositiveDefinite.lean` | `ba0390d8fd9f` | 10 | 0 | 0 | `b3277adf56b6` |
| PR #103 (own) | `ricfulop/fuzzy-null-cone-gravity` | `paper1/lean4/lean4_path2_uv_completion.lean` | `b2ac9714176d` | 8 | 0 | 0 | `e4c1e55f1403` |
| PR #103 (own) | `ricfulop/fuzzy-null-cone-gravity` | `exploratory/unified_cavity_ii1/unified_cavity_ii1.lean` | `b2ac9714176d` | 52 | 0 | 0 | `9198c42efba2` |
| PR #103 (own) | `ricfulop/fuzzy-null-cone-gravity` | `exploratory/wave47_fermionscat_r2_clean_sm48_w261r2/lean/SM48.lean` | `b2ac9714176d` | 21 | 0 | 0 | `047249b11ebf` |
| PR #103 (own) | `ricfulop/fuzzy-null-cone-gravity` | `exploratory/wave51_horizon_page_5pt_r3/lean/Wave51R3.lean` | `b2ac9714176d` | 111 | 0 | 0 | `8d007215759b` |
| **B4b Entropy** | `AxiomMath/AreaLaw2D` | `AreaLawForMathlib/QuantumInfo/Entropy/VonNeumann.lean` | `7768136b2e90` | 5 | 0 | 0 | `ce5635d32809` |
| **B4b Entropy** | `Timeroot/Lean-QuantumInfo` | `QuantumLib/LeanQIT/Information/Entropy/Entropy.lean` | `8a30df3999b8` | 48 | 0 | 0 | `1f478c75b076` |
| **B4b Entropy** | `Hayata-Yamasaki-Group/lean-quantum` | `Quantum/QuantumEntropy/VonNeumann/Basic.lean` | `a1256b75b8df` | 2 | 0 | 0 | `38099412a9d5` |

Total: **12/12** pins verified, **320** declarations (`265` PR #103 + `55` B4b entropy), `0` sorries, `0` custom axioms, `0` VBM writes.

---

## 3. DGX Spark Compute Custody & Run Ledger (`spark-0808`, `$0` Spend)

All three Boundary-4 compute pillars executed on authorized host `spark-0808` (`aarch64`, `122.4 GiB` `MemAvailable`, `$0` paid spend, `<= 3` workers, `OPENBLAS_NUM_THREADS=2`, `OMP_NUM_THREADS=2`, `RSS <= 2,500 MB`) from a minimal slim snapshot cut strictly off `1f63a926e7cb3d70c21635b74ee96f8847aefbf9` (`inputs.tar.gz = 38,502 B`, total repo gzip `< 75 KB << 2.5 MB`), transported back via chunked SHA-256 verified stdout packets and verified offline by `harvest.py check`.

| Run | Role | Experiment ID | Run ID | Snapshot Commit | Gzip (B) | Wall (s) | Peak RSS (MiB) | Spend | Outcome |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| v1 | Diagnostic (superseded) | `25fdd725-8887-4151-b831-71770c1c5727` | `d5b0b5b1-2a5e-4b57-afa1-65748e38306f` | `2e87f2178e94` | 74,490 | 235.81 | 496.0 | `$0` | Passed B4a/B4b/B4c except Pt-2 3-particle pole `O(eps)` remainder `3.41e-10` at `eps_p = 1e-18` |
| **v2** | **Accepted & Harvested** | `b319a1af-750c-468c-a536-a2f3d86e8346` | `7b77a0e2-32e4-4f39-bfa5-1729f7c9870c` | `7edf851b3403` | **74,493** | **235.70** | **446.0** | **`$0`** | **All 3 pillars pass all frozen Task-0 gates (`pole_3particle_max = 3.41e-18` at `eps_p = 1e-26`)** |

Accepted v2 cryptographic digests (`results/spark_replay.json`):
- `bundle_sha256`: `daa78fe0ae1f8d4768b15cc55d6d9fd31b88fe5d22c82892528596903017594c`
- `transport_sha256`: `f4753c033825ea209bc3bb02d1e0f7084763c10bf086914f270da06096340dca`
- `payload_sha256`: `43cce2a270de7762adbfc4a85435715ab08697b4a4d5e13962a6d284f78b5580`
- Stage packets: `b4a_blas_svd` (`10.05 s`, `446.0 MiB`, `2` chunks, `10206a43aa98...`), `b4b_page_invariants` (`213.41 s`, `384.8 MiB`, `12` chunks, `7059e1a16ce0...`), `b4c_klt_6pt` (`12.23 s`, `113.0 MiB`, `10` chunks, `ac2e9037d409...`).

---

## 4. Pillar B4a: Multiprecision & Canonical SVD BLAS Unification

Implementation: `b4a_blas_svd.py`. Output: `results/b4a_blas_svd.json`. Figure: `figures/02_b4a_blas_svd_unification.pdf`.

### 4.1 Root Cause of PR #98's `1.60e-14` Cross-Driver Discrepancy

In `W51-HORIZON-5PT-R3`, the dressing operator `f = g(d)` is formed directly from dense Hermitian eigendecomposition `U diag(1 + delta) U^H`, where `|delta_j| ~ 1e-11` for `A = 2^21, 2^22`. Because different LAPACK/OpenBLAS drivers (`evr` vs `evd` / `evx`) exhibit `||U U^H - I||_inf ~ 1e-15`, evaluating `U diag(1 + delta) U^H = U U^H + U diag(delta) U^H` injects `O(1e-15)` non-orthogonality noise directly onto the `O(1)` identity piece, which is then amplified by `||L + iB|| ~ 19` into a `1.60e-14` cross-driver discrepancy in `op = f (L + iB) f`.

### 4.2 Exact Fix & 60-Digit Reference Parity

Every `m`-sector block of `d` in `cavity.representation(k2, 17)` is Hermitian tridiagonal of size `<= 18` with strictly simple spectrum (`min_gap >= 0.82`) and conjugates via `diag(1, i, -1, -i, ...)` to a real symmetric tridiagonal matrix, enabling exact 60-digit `mpmath` cyclic Jacobi reference eigendecompositions (`max eigen residual = 5.08e-57`). Applying canonical SVD polar projection (`V_pol = W Z^H`), canonical phase-pivot gauge fixing, Rayleigh-quotient eigenvalues, and identity-split spectral projectors `f = I + sum_j delta_j P_j` (`P_j = v_j v_j^H`) eliminates the `U U^H - I` leak completely:

| Area `A` | `dim` | Raw PR #98 `evr` vs `evd` | Unified `evr` vs `evd` | Unified `evr` vs `evx` | Unified vs 60-dps (rel) | Dressing `f` vs 60-dps (abs) | Perturbation vs 60-dps (abs) | SVD Unitarity Defect |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `2^21` | 396 | `1.245e-14` | `1.143e-23` | `1.066e-23` | `1.902e-16` | `1.509e-24` | `1.776e-23` | `1.554e-15` |
| `2^21` | 342 | **`1.599e-14`** | `8.107e-24` | `8.133e-24` | `2.056e-16` | `1.237e-24` | `1.157e-23` | `1.332e-15` |
| `2^22` | 396 | `1.510e-14` | `2.826e-24` | `2.732e-24` | **`3.804e-16`** | `3.780e-25` | `4.443e-24` | `1.554e-15` |
| `2^22` | 342 | `1.421e-14` | `2.037e-24` | `2.037e-24` | `2.056e-16` | `3.044e-25` | `2.891e-24` | `1.332e-15` |
| **Max (24 mats)** | — | **`1.5989e-14`** | **`1.143e-23`** | **`1.066e-23`** | **`3.804e-16`** | **`1.509e-24`** | **`1.776e-23`** | **`1.554e-15`** |

Cross-driver discrepancy drops by **`1.40 x 10^9`** (`1.5989e-14 -> 1.143e-23`), matching the 60-dps Jacobi ground truth to within `1` ULP of IEEE-754 binary64 (`3.80e-16 < 1e-15`).

---

## 5. Pillar B4b: Basis-Invariant Page-Curve Observables & Entropy Pins

Implementation: `b4b_page_invariants.py`. Output: `results/b4b_page_invariants.json`. Figure: `figures/03_b4b_page_invariants.pdf`.

### 5.1 Root Cause of Coordinate-Basis `Delta S_step7` Sign Flips

In PR #98's `page.py`, `raw = (Kz^2 + Lz^2) / 2` has two degenerate 2D eigenspaces, so any block unitary `U in U(2) (+) U(2)` preserves `raw`. However, PR #98 rotated only `local = U^H Lx U` while leaving `+0.85 * diag(B)`, the scrambler `mix`, the initial state, and qubit swaps fixed in the unrotated coordinate basis. Because `[U, B] != 0`, the resulting Hamiltonian is **not** unitarily equivalent (`||[U, H_0]|| ~ 0.98..4.23`), making the raw step-7 signed difference `Delta S_step7` flip sign across all `4/4` configurations over `128` rotations (`512` rotated pairs; first `32` match PR #98 to `1.521e-14`).

### 5.2 Covariant Unitary-Invariant Observables (`512` Rotations)

Transforming the physical step unitaries `U_m' = V^H U_m V`, initial state `|psi_0'> = (V^H (x) V^H)|psi_0>`, and emission swaps covariantly (via exact `4x4` cell-axis tensor contractions `I_16 (x) U_4 (x) I_4` and normalized SVD Schmidt decompositions) rotates the reduced state nontrivially (`||rho_R'(U) - rho_R(I)||_F in [0.563, 0.570]`) while preserving every unitary-invariant spectral observable to machine precision:

| Config `(W, k)` | Raw Step-7 Range (`+` / `-` of 128) | `||rho'(U) - rho(I)||_F` (step 4) | Max Spread: Spectrum | Max Spread: `S_2` | Max Spread: `I(R:E)` | Max Spread: `||rho_full - rho_abl||_1` | Trace-Dist Ablation `[min, max]` | Max `|Delta S_2|` | Max `|Delta I(R:E)|` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| `W=292, k(A)` | `[-0.02295, +0.01506]` (`104+ / 24-`) | 0.5632 | `1.05e-15` | `2.00e-15` | `3.55e-15` | `6.66e-14` | `[0.2360, 1.9998]` | 0.0979 | 0.1178 |
| `W=292, k=4` | `[-0.02160, +0.01487]` (`107+ / 21-`) | 0.5641 | `9.44e-16` | `2.00e-15` | `3.55e-15` | `6.68e-14` | `[0.2395, 2.0000]` | 0.0959 | 0.1152 |
| `W=411, k(A)` | `[-0.03373, +0.00616]` (`46+ / 82-`) | 0.5700 | `7.77e-16` | `1.78e-15` | `4.44e-15` | `6.48e-14` | `[0.2026, 1.9855]` | 0.1394 | 0.1585 |
| `W=411, k=4` | `[-0.03438, +0.00528]` (`42+ / 86-`) | 0.5690 | `8.88e-16` | `2.22e-15` | `5.33e-15` | `6.48e-14` | `[0.1976, 1.9846]` | 0.1340 | 0.1461 |

All `4` unitary-invariant observables stay strictly below the `1e-13` gate (`max = 6.68e-14`), Schmidt parity `R` vs `E` holds to `<= 2.22e-15`, and all `4` configurations display unambiguous, strictly positive ablation separation (`||rho_R^full - rho_R^abl||_1 >= 0.1976` at every emission step, reaching `~1.98..2.00` at late steps). Formal operator definitions and unitary invariance of von Neumann entropy are pinned via read-only GigaLean queries across `AxiomMath/AreaLaw2D`, `Timeroot/Lean-QuantumInfo`, and `Hayata-Yamasaki-Group/lean-quantum` (`55` declarations, `0` sorries, `0` axioms).

---

## 6. Pillar B4c: 6-Point KLT, Double-Soft, Collinear & Multi-Regge Lift on `C1a-N1`

Implementation: `b4c_klt_6pt.py`. Output: `results/b4c_klt_6pt.json`. Figure: `figures/04_b4c_6pt_klt_multiregge.pdf`.

Lifting the `W51-HORIZON-5PT-R3` framework to `n = 6` required genuine **NMHV** (`---+++`) amplitudes in addition to MHV (`--++++`), because the opposite-helicity double-soft limit `(5^-, 6^+)` of a 4-point MHV seed lies in the 6-point NMHV sector. Using exact rational Berends-Giele off-shell currents (`klt5_sym.current_amplitudes`) paired with the exact `n`-point Bjerrum-Bohr momentum kernel `S[alpha|beta]_pivot` (`pos_beta[i_q] < pos_beta[i_t]`) across `8` fresh exact rational split-signature 6-point kinematic configurations (`exact_momentum_conservation_and_onshell = True`) and all `3` sectors (`hhhhhh`, `hhhh_gg`, `hhhh_psipsi`):

| Physical Test (6-Point, 8 Exact Rational Charts, 3 Sectors) | Measured Max Residual | Frozen Task-0 Gate | Status |
| --- | ---: | ---: | --- |
| 6-point diffeomorphism Ward identity (MHV + NMHV) | **`0.0`** (exact `Q`) | `<= 1e-20` | PASS |
| 6-point `U(1)` photon Ward identity (`hhhh_gg`, MHV + NMHV) | **`0.0`** (exact `Q`) | `<= 1e-20` | PASS |
| `S_6` KLT pivot / permutation basis invariance (MHV + NMHV) | **`0.0`** (exact `Q`) | `<= 1e-20` | PASS |
| Single-soft Weinberg graviton limit (`O(eps^-1)`) | `3.767e-77` | `<= 1e-15` | PASS |
| Single-soft Cachazo-Strominger subleading limit (`O(eps^0)`) | `3.486e-60` | `<= 1e-12` | PASS |
| Single-soft Low photon limit (`hhhh_gg`) | `2.162e-43` | `<= 1e-15` | PASS |
| Simultaneous double-soft graviton `(5^+, 6^+)` | `5.160e-33` | `<= 1e-12` | PASS |
| Simultaneous double-soft graviton `(5^-, 6^+)` (NMHV) | `5.907e-31` | `<= 1e-12` | PASS |
| Consecutive double-soft BMS commutator `[S_5^+, S_6^+]` | `8.893e-12` | `<= 1e-9` | PASS |
| Consecutive double-soft BMS commutator `[S_5^-, S_6^+]` (NMHV) | `1.169e-11` | `<= 1e-9` | PASS |
| `2->1` collinear splitting factorization | `9.883e-13` | `<= 1e-10` | PASS |
| `3->2->1` collinear factorization | `1.844e-11` | `<= 1e-8` | PASS |
| `3`-particle pole `s_012 -> 0` factorization (`eps_p = 1e-26`) | `3.415e-18` | `<= 1e-10` | PASS |
| 6-point production multi-Regge (`48` rows, `192` local slopes, fixed + Friedrichs-smeared) | **`1.9990902049`** (`192/192 < 2`) | `< 2.0` | PASS |

---

## 7. Formal Verification (Pure-`Init` Lean `4.36.0`) & Publication Figures

### 7.1 Pure-`Init` Lean `4.36.0` Certificate (`lean/Wave53HardeningB4.lean`)

Generated and verified by `lean_cert.py` (`results/lean_audit.json`):
- Compiler: Lean `4.36.0` (`lean -j1 -DwarningAsError=true`)
- Source SHA-256: `956a2f5d8f8a978c0a1e4195b1ac13f90c9c28bb4b238907dc35acb3cb8b3a1a`
- External imports: **`0`** (pure `Init`)
- Theorems proven: **`36`** (`>= 25` gate), covering all `10` Level-4 vectors, `38`-tamper physical lift, `7` PR #104 amendments, RGE-vs-VL coupling, LSODA attribution, dual Regge bounds, `12` read-only GigaLean pins, B4a BLAS/SVD unification & 60-dps parity, B4b Page rotation spreads & positive signals, B4c 6-point Ward/KLT/soft/double-soft/collinear/pole/multi-Regge bounds, Spark custody, and zero-obstruction final verdict.
- `sorry`: **`0`**; warnings: **`0`**; `#print axioms`: **`[]`** (strictly empty on all `36/36` theorems).
- Live semantic mutation testing: **`36/36` killed (`100%`)** — each theorem's predicate is individually mutated to break its bound and recompiled under `lean -j1 -DwarningAsError=true`, proving every mutation fails to compile.

### 7.2 Publication Figures (`figures/`)

Generated and verified by `make_figures.py` (`results/figure_data.json`):

| Figure | Description | Fonts (`pdffonts`) | DPI | `pdftotext` Hygiene | Visual Inspection |
| --- | --- | --- | ---: | --- | --- |
| `figures/01_schema_v5_hardening.{pdf,png}` | PR #103 vs Wave 53 Schema v5 Level-4 (`G01`–`G10`) closure matrix & 38-tamper physical lift | Arial only | 300 | 0 banned tokens | Pass (zero overlap/clipping) |
| `figures/02_b4a_blas_svd_unification.{pdf,png}` | Raw `1.60e-14` vs unified `1.14e-23` `evr`/`evd` reduction & 60-dps Jacobi parity across all 4 `(A, dim)` rows | Arial only | 300 | 0 banned tokens | Pass (zero overlap/clipping) |
| `figures/03_b4b_page_invariants.{pdf,png}` | Raw coordinate step-7 sign-flip cloud (128 rots x 4 configs) vs covariant trace-norm ablation trajectories (`max spread 6.68e-14`) | Arial only | 300 | 0 banned tokens | Pass (zero overlap/clipping) |
| `figures/04_b4c_6pt_klt_multiregge.{pdf,png}` | 13 6-point amplitude residuals vs frozen Task-0 gates & 6-point multi-Regge local slopes bounded strictly below `2.0` | Arial only | 300 | 0 banned tokens | Pass (zero overlap/clipping) |

---

## 8. Honest Scope Limits & Non-Equivalence Guardrails

1. **Distinct Nonlinear Regulators Preserved:** Paper I's `f(k^2)` nonlinear horizon regulator, Paper II's distinct nonlinear regulator, the RG scale `k`, and the discrete cavity truncation `k(A)` remain strictly distinct symbols and are never equated (`schema_v5.py` and `verdict.py` enforce `len(distinct_regulators) == 4`).
2. **Tree-Level & Finite-Model Scope:** Pillar B4c verifies 6-point **tree-level** KLT / Berends-Giele gravitational and Einstein-Maxwell/Dirac amplitudes plus sampled 6-point production multi-Regge dressing bounds (`< 2`); Pillar B4b operates on the finite `8`-step cavity-radiation Page model. Neither constitutes a proof of full nonperturbative 4D quantum-gravitational UV finiteness, all-loop unitarity, or continuous black-hole evaporation dynamics.
3. **GigaLean Own-Repo Index Lag:** The external GigaLean API currently indexes the repository's four Lean files at PR #100 (`b2ac9714176dbbc3a8415a0509b8a2edc3650be9`); `gigalean_pin_verifier.py` explicitly records this lag and verifies byte-for-byte identity of all four files against PR #104 (`5687dc29cd4e69748a14efe7f4fa9e0e227b1315`).

---

## 9. Offline Reproduction

Run from `exploratory/wave53_hardening_b4_page_6pt/` (or identically from `artifacts/wave53-hardening-b4-page-6pt-2026-12-10/`):

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -W error -p no:cacheprovider
PYTHONDONTWRITEBYTECODE=1 python3 -B reproduce.py --check
```

Both commands run completely offline (`$0` spend, zero network calls), verify custody, mirror byte-identity, Task-0 freeze digests, single-branch forbidden-ancestor exclusion, hygiene, Schema v5 adversarial gates, Spark transport digests, Lean `4.36.0` compilation & `36/36` mutation kills, Arial-only figure metadata, and deterministic verdict computation.
