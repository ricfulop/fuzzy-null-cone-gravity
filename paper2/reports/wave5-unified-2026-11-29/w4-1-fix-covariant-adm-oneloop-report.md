# Wave 4.6 Clean Resolution & Modal H100 Report (`W4-1-FIX`): Covariant 4D ADM One-Loop Analysis

> **Curation Provenance Note:** Curated scripts in `verification/wave5_20261129/covariant_adm_oneloop/` update only import resolution to repo-relative `Path(__file__)` paths and CPU `sys.modules["modal"]` import isolation when importing Wave 3's `oneloop_4pt_amplitude` (zero physics changes), while preserving the archived Modal H100 output `results_covariant_adm_oneloop.json` byte-for-byte (original standalone SHA-256 digests: `covariant_adm_oneloop.py` `5a6a2139...`, `test_covariant_adm_oneloop.py` `4772b642...`, `results_covariant_adm_oneloop.json` `91558ea7...`, `report.md` `9beb050a...`).

## 1. Executive Summary & Provenance

Track `W4-1-FIX` (`wave4-covariant-adm-oneloop-v2/`) resolves every `REAL_ISSUE`, `FALSIFIED` claim, `SCOPE_QUALIFICATION`, and unit-test coverage gap identified by adversarial red-team audit `W4.5-RT-W41` against Wave 4 Track `W4-1` (`wave4-covariant-adm-oneloop/`, Modal App `ap-fZ45uiNoA1AHQW5lGY2wux`).

- **Clean Modal H100 Provenance:** Executed `covariant_adm_oneloop.py --mode full --modal --gpu H100` in Modal App `ap-NkuE9qdDo33bVr5IR5W4H8` across `43` parallel `NVIDIA H100 80GB HBM3` workers (`timeout=1800` per function, `modal_end_to_end_wall_s = 503.76 s`, `config_count = 499`, `985` finite numeric leaves in `results_covariant_adm_oneloop.json`, `allow_nan=False`).
- **Local CPU Reproducibility & Guardrails:** Pre-Modal local CPU smoke test (`--mode smoke`, `220.06 s`), GPU-CPU parity spot checks (`OMP_NUM_THREADS=1`), and the 7-test local CPU unit-test suite (`test_covariant_adm_oneloop.py`, zero `modal` imports or launches on CPU, zero skipped tests) all pass without relaxed tolerances.
- **Strict Epistemic & Regulator Separation:** All calculations operate exclusively in Paper II's continuum reduced-TT ADM parametrization ($\bar\gamma_{ij} = \exp(\kappa Q)_{ij}$ with uniform $\mu^2$ shift, 5-ghost Pauli-Villars weights, or regulated $s$-channel cut / $i\varepsilon$ prescriptions). Paper II's continuum ADM regulators are kept strictly distinct from Paper I's discrete null-cone/lattice regulators. Fixed-cutoff cancellations, $S^2$-filtered Parseval convergence, or regulated $i\varepsilon$ bounds do not constitute a proof of full continuum diffeomorphism covariance or all-orders quantum-gravitational consistency.

---

## 2. Resolution Scorecard (`W4-1` -> `W4-1-FIX`)

| Item / Audit Finding | `W4-1` Status (`ap-fZ45uiNoA1AHQW5lGY2wux`) | `W4-1-FIX` Resolution (`ap-NkuE9qdDo33bVr5IR5W4H8`) |
|---|---|---|
| 1. `ADMJetND(d_dim=4, d_h4=3.0)` projector/trace bug (`REAL_ISSUE` #1) | `73.08%` error on `ADMJetND4`, `58.07%` on `ADMJetND5`, `6.23%` (`tad5_1pr = 53.72%`) on $\mu=0$ `H5+H6`; `hv_5pol_4d` `H5+H6` uncomputed (`[0, 0]`). | Fixed `apply_flat_TT` and `curved_L` to project strictly on the `[:dh, :dh]` physical subspace when `dh < d`. At $\mu=0$, `ADMJetND(4/5/6, d=4, dh=3.0)` matches 3D `H4/H5/H6` to `1.42e-15..3.15e-15` (and `H5+H6` total to `3.19e-14` on H100), with `q0_trace_flat_tt_err = 5.80e-16` and `q0_trace_curved_L_sub_err = 3.33e-16`. Executed `24` H100 H5+H6 slices for genuine `hv_5pol_4d` (`M_pv = 1.5, 2.5`). |
| 2. Test 1 tamper baseline indexing (`REAL_ISSUE` #2) | Tampers at `M_pv=2.5` compared against `mpv_scan[-1]` (`M_pv=4.0`), biasing shifts by `+0.55%..+1.41%`. | Fixed baseline index to `mpv_scan[idx_use]` (`M_pv=2.5`, recorded in `tamper_baseline_meta`), giving exact `no_lichnerowicz = 0.6785`, `no_york = 0.1785`, `no_R4 = 0.2173`, `drop_mu = 1.0000`. |
| 3. Test 2 $\Pi^{(1)}(0)$ `M_pv=6.0` positive flip (`FALSIFIED` / `REAL_ISSUE` #3) | Unsplit `(300, 500)` flipped positive (`+4.74e-4` `fdh`, `+1.509e-3` `hv4`), misread as a growing counterterm. | Split Panel 1 at the $|\vec k_p| = 1.057124$ derivative cusp and advanced `(R1, R2)` to `(1000, 2000)` across both schemes, alongside explicit legacy unsplit `(300, 500)` comparison (`+4.74e-4` `fdh`, `+1.51e-3` `hv4`). `hv_5pol_4d` stays negative through `M_pv=6.0` (`-1.508e-4`, `98.94%` cancellation); `fdh_2pol` reaches `99.86%` cancellation (`+2.03e-5` on H100 vs `-8.00e-8` CPU, inside the `3.87e-5` float64 cancellation noise floor at `R=2000`). |
| 4. Darboux metric Jacobian sign & factor (`REAL_ISSUE` #4) | Comments (`-d/48`), code (`-3/24`), and JSON (`"d/24"` labeled `ln_det_M`) contradicted each other. | Aligned all formulas and JSON keys: `ln_det_G_Q = +(d/12)*tr(Q^2)`, `ln_det_M_inv_half = +(d/24)*tr(Q^2)`, `ln_det_M = -(d/12)*tr(Q^2)`, plus direct numerical verification across `d = 3, 4, 5` (`5, 9, 14` dof; `rel_err = 0.22%, 1.11%, 0.13%`), `1 + sum c_r = 1.11e-16`, and dim-reg `0.0`. |
| 5. Test 3 `tamper_nonuniform_constraints`, CM pinch & `s_cut_im` (`SCOPE_QUALIFICATION`s) | `[80,160]` `nonuniform` was `2.73x` smaller without explanation; global grid gave `c_{-1} = +0.00383`; `10x20, sigma2=0.14` gave `-3.28%` `s_cut` bias. | Added `uv_ir_nonuniform_constraints_note` plus direct CM IR Coulomb pole blowup test (`196,828x` at `r=1e-3`); added `local_ball_0p15_pinch` confirming `c_{-1} = +0.006680/m_IR` (vs Wave 2.5 `+0.00668`); tightened `s_cut_fdh` grid to `12x24, sigma2=0.06` (`-1.18%` at `m_ir=0.08`, `-0.020%` at `0.012`). |
| 6. Test 4 `--++` `i_eps=0.0` pole vs `i_eps=0.10` (`SCOPE_QUALIFICATION` / `REAL_ISSUE`) | Unsplit `i_eps=0.0` hit the $s$-pole (`L2=0.789` at `N=32`) without pole diagnostics or regulated check. | Retained exact `i_eps=0.0` baseline (`L2=0.7895`, `bub_N=0.703%` at `N=32, n_rad=18`) and added `mmpp_pole_diagnostics` plus full `i_eps=0.10` Gaunt sweeps (`122.0x` peak suppression at `n_rad=18`, `148.8x` at `n_rad=14`; `L2` drops `0.7895 -> 0.0984`). |
| 7. Unit-test suite (`test_covariant_adm_oneloop.py`) | Missing 5 regression checks. | Expanded to 7 comprehensive local-CPU tests covering every fix and negative tamper (`0` skipped, `0` Modal launches). |

---

## 3. Exact ADM Identities & Subspace Subblock Verification

Verified on both local CPU (`--mode smoke`, `task-242`) and `NVIDIA H100 80GB HBM3` (`--mode full`, `task-252`):

| Identity / Check | CPU Rel/Abs Err | H100 Rel/Abs Err | Requirement |
|---|---|---|---|
| `eval_adm_4d(mu=0)` vs 3D `H3+H4` | `5.003e-16` | `7.979e-16` | `< 1e-12` |
| `ADMJetND(5, d=3, dh=3.0)` vs Paper II `H5` | `1.074e-15` | `6.521e-16` | `< 1e-12` |
| `ADMJetND(6, d=3, dh=3.0)` vs Paper II `H6` | `1.178e-15` | `3.100e-15` | `< 1e-12` |
| `ADMJetND(4, d=4, dh=3.0)` vs `eval_H4_d_sym(dh=3.0)` (TT modes) | `7.219e-15` | `3.593e-15` | `< 1e-12` |
| `ADMJetND(4, d=4, dh=3.0)` vs 3D `BatchedADMJet(4)` (`mu=0`) | `4.626e-16` | `1.423e-15` | `< 1e-12` |
| `ADMJetND(5, d=4, dh=3.0)` vs 3D `BatchedADMJet(5)` (`mu=0`) | `1.074e-15` | `3.154e-15` | `< 1e-12` |
| `ADMJetND(6, d=4, dh=3.0)` vs 3D `BatchedADMJet(6)` (`mu=0`) | `1.178e-15` | `2.548e-15` | `< 1e-12` |
| `eval_adm_h5_h6_mu(mu=0, fdh_2pol)` vs Paper II 3D `H5+H6` | `3.265e-15` | `3.192e-14` | `< 1e-12` |
| `Q->0` trace `apply_flat_TT` (`d=4, dh=3.0`) | `2.001e-16` | `5.796e-16` | `< 1e-13` |
| `Q->0` off-block `apply_flat_TT` (`d=4, dh=3.0`) | `0.0` | `0.0` | `< 1e-14` |
| `Q->0` subspace trace `curved_L[:dh, :dh]` (`mu != 0`) | `3.331e-16` | `3.331e-16` | `< 1e-13` |
| `Q->0` extra-diagonal `curved_L` (`mu=0`, `W_3=0`) | `0.0` | `0.0` | `< 1e-14` |
| `eval_adm_exact_d(d=3.0)` vs 3D `H3+H4` | `1.887e-12` | `2.271e-12` | `< 1e-10` |

Note on `curved_L`: at nonzero $\mu$ with $W_3 \neq 0$, the extra coordinate direction carries $(t_2 + t_3)_{33} = 2 i \mu W_3$ while the physical spatial trace $\operatorname{tr}(L_W[:3, :3]) = 0$ vanishes identically for all $W$ and $\mu$; at $\mu = 0$, $L_W[3, 3] = 0$ identically.

---

## 4. Test 1 (`++++`): Corrected `fdh_2pol`, Genuine `hv_5pol_4d` `H5+H6`, and Fixed Tampers

All runs use `(n_theta=8, n_phi=16, n_rad=10)` with `(R1, R2) = (150, 250)` at `M_pv = 1.5, 2.5` (and `(240, 400)` at `M_pv = 4.0`). The continuum BDDK reference at `boost_1_pi3` is `-1.38722e-6 - 1.77813e-4 i` (`|ref| = 1.77819e-4`).

| Scheme | `M_pv` | `h34` (Re, Im) | `h56` (Re, Im) | `total = h34 + h56` | `|h56| / |h34|` | `|tot| / |ref|` |
|---|---|---|---|---|---|---|
| `fdh_2pol` | `1.5` | `(+0.001125, +0.094352)` | `(-0.001211, -0.109710)` | `(-0.000086, -0.015358)` | `1.1628` (`83.72%` cancel) | `86.37x` |
| `fdh_2pol` | `2.5` | `(+0.001185, +0.102414)` | `(-0.001287, -0.120825)` | `(-0.000102, -0.018410)` | `1.1798` (`82.02%` cancel) | `103.54x` |
| `fdh_2pol` | `4.0` | `(+0.001208, +0.104203)` | `not run (R2=400)` | `h34 only: 586.04x` | `N/A` | `N/A` |
| `hv_5pol_4d` | `1.5` | `(+0.000972, +0.080547)` | `(-0.001188, -0.109770)` | `(-0.000215, -0.029223)` | `1.3628` (`63.72%` cancel) | `164.34x` |
| `hv_5pol_4d` | `2.5` | `(+0.001028, +0.086945)` | `(-0.001230, -0.115374)` | `(-0.000202, -0.028428)` | `1.3270` (`67.30%` cancel) | `159.88x` |
| `hv_5pol_4d` | `4.0` | `(+0.001060, +0.089744)` | `not run (R2=400)` | `h34 only: 504.73x` | `N/A` | `N/A` |

Key physics conclusions in Test 1:
1. Fixing the `ADMJetND(4, 3.0)` projector bug exposes the true size of the Weyl-ordered `H5+H6` contribution in `fdh_2pol`: `h56` overshoots `h34` by `16.3%..18.0%`, leaving `-0.01536i` (`86.37x` ref) at `M_pv=1.5` and `-0.01841i` (`103.54x` ref) at `M_pv=2.5`, rather than the artificial `7.33x` near-cancellation in `W4-1`.
2. Genuine `hv_5pol_4d` (`d_dim=4, d_h4=4.0`) with all 24 H100 `H5+H6` slices included likewise leaves a large overshoot (`-0.02922i`, `164.34x` ref at `M_pv=1.5`; `-0.02843i`, `159.88x` ref at `M_pv=2.5`). Neither scheme recovers the local `+1 * BDDK` rational amplitude.
3. At `cm_pi3` (`M_pv=2.5`, `fdh_2pol`), `h34 = +0.24175i` and `h56 = -0.49930i`, giving `total = -0.25755i` (`1448.40x` ref) and `92.85%` boost noninvariance relative to `boost_1_pi3`. Exact dim-reg spot check at `d = 3.0` (`exact_ddim_d3_spot`) gives `-0.006800 - 0.271491 i` with $\varepsilon$-slope `+0.014144 + 0.455101 i`.
4. **Fixed Tampers (`M_pv=2.5` baseline `h34 = 0.0011846 + 0.1024143 i`):** `drop_mu` (`h34 = 5.94e-12 - 1.36e-9 i`, shift `1.000000`), `no_lichnerowicz` (`0.678526`), `no_york` (`0.178537`), `no_R4` (`0.217329`).

---

## 5. Test 2 ($\Pi^{(1)}(0)$): Cusp Split, `(1000, 2000)` Tail Removal, Roundoff Floor, and Darboux Jacobian

### 5.1 Covariant 5-Ghost PV Convergence & Legacy `(300, 500)` Comparison (`8x16, n_rad=12`)

| Scheme | `M_pv` | Cusp Split + `(1000, 2000)` `bub` | `tad` | `tot` (`cancel %`) | Legacy Unsplit `(300, 500)` `tot` (`cancel %`) |
|---|---|---|---|---|---|
| `fdh_2pol` | `1.5` | `-0.0051788` | `+0.0047242` | `-4.530e-4` (`91.25%`) | `-8.938e-4` (`82.55%`) |
| `fdh_2pol` | `2.5` | `-0.0083328` | `+0.0081185` | `-2.156e-4` (`97.41%`) | `-6.270e-4` (`92.42%`) |
| `fdh_2pol` | `4.0` | `-0.0116045` | `+0.0115505` | `-5.269e-5` (`99.55%`) | `-4.524e-4` (`96.05%`) |
| `fdh_2pol` | `6.0` | `-0.0145604` | `+0.0145795` | `+2.028e-5` (`99.86%`) | `+4.736e-4` (`96.21%`) |
| `hv_5pol_4d` | `1.5` | `-0.0041903` | `+0.0039916` | `-1.976e-4` (`95.28%`) | `-7.431e-4` (`81.91%`) |
| `hv_5pol_4d` | `2.5` | `-0.0076000` | `+0.0073907` | `-2.123e-4` (`97.21%`) | `-7.410e-4` (`90.14%`) |
| `hv_5pol_4d` | `4.0` | `-0.0110884` | `+0.0109374` | `-1.502e-4` (`98.65%`) | `-6.541e-4` (`93.95%`) |
| `hv_5pol_4d` | `6.0` | `-0.0141824` | `+0.0140337` | `-1.508e-4` (`98.94%`) | `+1.509e-3` (`83.34%`) |

### 5.2 Resolution of `M_pv=6.0` Float64 Cancellation Floor and Angular Cusp Sensitivity

1. **Legacy `(300, 500)` Artifact Removed:** Without cusp splitting and large-$R_{\max}$, `M_pv=6.0` suffers both the $1/|l + k_p|$ derivative cusp at $|\vec k_p| = 1.057124$ and the uncancelled $\sum c_r M_r^6 / R^2 + M_r^8 / R^4$ UV tail (`+4.736e-4` `fdh`, `+1.509e-3` `hv4`). In `hv_5pol_4d`, splitting at $|\vec k_p|$ and advancing to `(1000, 2000)` keeps `tot` negative across all masses down to `-1.508e-4` (`98.94%` cancellation).
2. **IEEE-754 Float64 Roundoff Floor at `R=2000, M_pv=6.0` (`task-301`, `task-306`):** Because the 5-ghost PV sum at `M_pv=6.0` (`M_5 = 30.0`) cancels $l^1, l^{-1}, l^{-3}, l^{-5}$ identically in a `tad` integrand whose single-mass magnitude is $O(r)$, at $r = 2000$ the physical PV remainder scales as $(M_r^2 / r^2)^5 < 10^{-19}$ per point. Direct shell-by-shell roundoff tracking on CPU (`task-301`) measures `fp64_noise_est(tad)` on `panel 3 [31, 1924]` at `2.90e-5`, giving a `(1000, 2000)` Richardson-amplified noise floor of `3.87e-5`. Consequently, H100 (`+2.028e-5`, `99.86%`) and CPU (`-7.997e-8`, `task-306`) agree within `2.04e-5` (well below `3.87e-5` float64 noise) at `(8x16, nr=12)`.
3. **Convergence Across Richardson Radii and Angular Grids (`task-306`, `task-316`):** Evaluating CPU `R=(200,400)`, `(300,500)`, `(400,800)` at `(8x16, nr=12)` shows monotonic UV tail decay `+3.098e-3 -> +9.060e-4 -> +2.061e-4` (`rich_noise ~ 6.2e-8 .. 9.9e-7`). Across `6x12`, `8x16`, `12x24`, and `16x32` at `R=400`, the UV panels `[3, 30]` (`-5.645289e-2`) and `[30, 400]` (`+6.953636e-2`) converge to 7 significant digits, while `p0[0, |k_p|] + p1[|k_p|, 3]` varies by `O(1e-4)` from the 3D integrable $1/|l + k_p|$ angular cusp (`sum = +4.634e-2, +4.640e-2, +4.726e-2, +4.651e-2`).
4. **Other Test 2 Checks:** Naive 3D cutoff reproduces $\Lambda^4$ UV blowup (`0.451 -> 7.000 -> 35.209`) with `E_p^2 Sigma_PP` (`-0.04443`, `QP=1.41e-18`); the `r=30` UV shell verifies `S_hv4 / S_fdh = 2.500185` (`5/2` polarization ratio).

### 5.3 Darboux Metric Jacobian (`ln det G_Q`, `ln det M^{-1/2}`, `ln det M`)

For $\bar\gamma_{ij} = \exp(Q)_{ij}$ with symmetric traceless $Q$, exact analytical and finite-step numerical Jacobians agree consistently:
- Analytic identities: `ln_det_G_Q = +(d/12) * tr(Q^2)`, `ln_det_M_inv_half = +(d/24) * tr(Q^2)`, `ln_det_M = -(d/12) * tr(Q^2)`, giving effective-potential tadpole coefficient `-(d/24) * tr(Q^2) * delta^(d)(0)`.
- Regulators: `dimreg_tadpole_integral = 0.0`, `pv_weight_sum_1_plus_sum_cr = 1.11022e-16`.
- Direct numerical metric checks on `(5, 9, 14)` traceless symmetric dof (`d = 3, 4, 5`):
  - `d = 3`: `ln_det_G / tr(Q^2) = 0.25055` vs `0.25000` (`0.220%` err), `ln_det_M^{-1/2} / tr(Q^2) = 0.12528` (`0.12500`), `ln_det_M / tr(Q^2) = -0.25055` (`-0.25000`).
  - `d = 4`: `ln_det_G / tr(Q^2) = 0.32963` vs `0.33333` (`1.110%` err), `ln_det_M^{-1/2} / tr(Q^2) = 0.16482` (`0.16667`), `ln_det_M / tr(Q^2) = -0.32963` (`-0.33333`).
  - `d = 5`: `ln_det_G / tr(Q^2) = 0.41613` vs `0.41667` (`0.128%` err), `ln_det_M^{-1/2} / tr(Q^2) = 0.20807` (`0.20833`), `ln_det_M / tr(Q^2) = -0.41613` (`-0.41667`).

---

## 6. Test 3 (`--++`): UV-IR Suppression, CM `0.15`-Ball Pinch, Tightened `s_cut_im`, and `Re` Shortfall

1. **UV-IR Shell Suppression & Corrected Nonuniform Tamper:** On `[80, 160]`, uniform 5-ghost PV suppresses `dRe` from `0.184220` (`wave2_no_pv`) to `8.6791e-6`, a `21,225.7x` collapse. On UV shells `[20,40]..[80,160]`, stripping $\mu^2$ from $1/K^2$ (`tamper_nonuniform_constraints`) yields `dRe = 3.194e-6` (`2.72x` smaller than uniform PV) because PV still cancels $\mu^{2k}$ up to $k=4$ in $\omega$ and $B_q$; instead, stripping $\mu^2$ from $1/K^2$ destroys IR Coulomb regulation around $-\vec k_0$ (`r=1e-3`, `mu=0.05`: uniform `|bub| = 1.108e-6` vs tampered `0.21799`, **`196,828x`** blowup).
2. **CM Pinch Reconciliation (`local_ball_0p15_pinch`):** Direct local `0.15`-ball evaluation around the 4 CM Coulomb corners reconciles precisely with Wave 2.5:
   - `4corners_tot`: `0.154040` (`m_ir=0.020`) to `0.655040` (`m_ir=0.008`), giving **`c_inv_m_4corners_sum = +0.0066800 / m_IR`** (matching Wave 2.5 `+0.006680`).
   - `4x_k0_tot`: `0.154705` to `0.657689`, giving **`c_inv_m_4x_k0 = +0.0067065 / m_IR`**.
   - Setting `no_lichnerowicz` collapses the CM pinch to `-6.831e-5 / m_IR` (`-0.07512` to `-0.08025`).
   - Global-grid CM integration (`c_inv_m_cm_full_global_grid = +0.0066415`, `no_lich = -1.836e-5`) now tracks the local ball closely thanks to the denser `12x24` grid.
3. **Tightened `s_cut_fdh` (`12x24, 10, 8, 10, sigma2=0.06`) vs Dunbar-Norridge:**
   - At `m_ir = 0.08`, `s_cut_fdh.im = 0.320786` vs `dn_im_exact_m = 0.324618` (**`-1.181%`** error, tightened from `-3.28%` in `W4-1` at `sigma2=0.14`).
   - At `m_ir = 0.05, 0.03, 0.02, 0.012, 0.008`: `s_cut_fdh.im` equals `0.377014, 0.436975, 0.484167, 0.543285, 0.589997` vs exact `dn_im_exact_m = 0.379241, 0.438165, 0.484772, 0.543392, 0.589885` (`-0.020%` at `m_ir=0.012`, `+0.019%` at `m_ir=0.008`).
   - Full boosted `fdh_2pol` (`hv_5pol_4d`) `Im` tracks DN linearly across `m_ir = 0.08..0.008` (`0.32696..0.60574` vs `0.32606..0.58991`, `im_lin_slope_adm = 0.06056` vs `0.05730`, `5.69%` diff; angle scan `pi/4, pi/3, pi/2` at `m_ir=0.03`: `1.94%, 2.45%, 2.18%` Im err).
   - Boosted `Re` retains an intrinsic `109.5%` shortfall relative to Weinberg's IR log (`re_slope_adm = +0.000976` vs `re_slope_dn_exact = -0.010256`, finite local residual across angles). `boost_1` vs `boost_2` differs by `3.36%` at `m_ir=0.03`, whereas `boost_1` vs `cm` (`0.30753 + 0.42055 i`) differs by `36.62%` due to the unboosted CM `1/m_IR` pinch.

---

## 7. Test 4 (Route C Spectral-Gaunt): Orthonormality, `++++` Convergence, and `--++` $s$-Pole vs `i_eps=0.10`

- **$S^2$ Orthonormality (`n_theta=40, n_phi=80, N_max=32`):** `ortho_err = 6.740e-14` (H100), `5.529e-14` (CPU).
- **`[40, 80]` Route C PV UV-IR Collapse:** At `N_cut = 12, 24, 32`, `shell_40_80_raw_dRe = 8.228e-4, 8.184e-4, 8.137e-4` drops under PV to `-2.548e-6, -2.559e-6, -2.569e-6` (**`316.75x`** suppression at `N=32`).
- **`++++` Rapid Exponential Spectral Convergence (`n_rad=18`):** `N = 8, 12, 16, 24, 32` achieves pointwise `integrand_L2_rel_err = 4.25e-4, 1.17e-4, 7.25e-5, 3.62e-5, 2.00e-5` and `gaunt_bilinear_bub_rel_err = 5.42%, 4.09%, 2.76%, 1.61%, 1.02%`.
- **`--++` Kinematic $s$-Pole (`r_* in [0.878, 1.637]`) & `i_eps=0.10` Comparison:**

| `n_rad` | Closest Unsplit Pole `min\|E_s - w0 - w1\|` (`at r`) | `i_eps=0.0` Peak `max\|I\|` | `i_eps=0.10` Peak `max\|I\|` | Peak Suppression | `i_eps=0.0` `L2 (N=32)` | `i_eps=0.10` `L2 (N=32)` | `i_eps=0.0` / `0.10` `bub_N` Rel Err (`N=32`) |
|---|---|---|---|---|---|---|---|
| `10` | `8.904e-5` (`r=1.121`) | `239,241.7` | `5,775.2` | `41.43x` | `0.7822` | `0.2097` | `1.195%` / `0.994%` |
| `14` | `4.188e-5` (`r=0.917`) | `677,144.1` | `4,549.4` | `148.84x` | `0.8942` | `0.1318` | `1.460%` / `1.081%` |
| `18` | `1.154e-5` (`r=1.402`) | `766,827.0` | `6,284.1` | `122.03x` | `0.7895` | `0.0984` | `0.703%` / `1.103%` |

With `i_eps=0.0`, the unsplit `[0.1, 2.5]` Gauss-Legendre radial grid skirts the kinematic $s$-channel pole surface ($E_s = \omega_0 + \omega_1$), spiking `max|I|` to `766,827` and holding pointwise $L^2$ error near `0.79` even while Parseval contraction with smooth $M_R$ suppresses `bub_N` error to `0.703%`. Applying `i_eps=0.10` suppresses the peak by `41x..149x` and drives monotonic pointwise $L^2$ convergence (`0.2097 -> 0.1318 -> 0.0984`).

---

## 8. GPU-CPU Parity Verification (`OMP_NUM_THREADS=1` vs `NVIDIA H100`)

| Check | `NVIDIA H100` (`ap-NkuE9qdDo33bVr5IR5W4H8`) | Local CPU (`OMP_NUM_THREADS=1`) | Abs Diff & Regime |
|---|---|---|---|
| Algebraic identities & `Q->0` trace suite (`13` scalar metrics) | max err `<= 2.271e-12` (`d_3` spot) | max err `<= 1.887e-12` (`d_3` spot) | `3.834e-13` max metric diff |
| Test 2 `fdh_2pol` `M_pv=1.5` `(8x16, nr=12, 1000..2000)` | `-4.530105e-4` | `-4.607082e-4` | `7.698e-6` (`R=2000` float64 PV sum floor) |
| Test 2 `fdh_2pol` `M_pv=2.5` `(8x16, nr=12, 1000..2000)` | `-2.155592e-4` | `-2.148364e-4` | `7.228e-7` |
| Test 2 `fdh_2pol` `M_pv=4.0` `(8x16, nr=12, 1000..2000)` | `-5.268506e-5` | `-5.452836e-5` | `1.843e-6` |
| Test 2 `fdh_2pol` `M_pv=6.0` `(8x16, nr=12, 1000..2000)` | `+2.028113e-5` | `-7.996500e-8` | `2.036e-5` (`< 3.87e-5` predicted `fp64` floor) |
| Test 3 CM `0.15`-ball `c_{-1}` (`4corners_sum`) | `+6.680003905767e-3` | `+6.680003905767e-3` | `4.770e-17` (machine precision) |
| Test 4 Gaunt `Y_{lm}` `ortho_err` (`40x80, N_max=32`) | `6.739748e-14` | `5.528911e-14` | `1.211e-14` |

---

## 9. Local Test Suite, CLI Reproduction & Deliverable SHA-256 Registry

- **Local CPU Unit Tests (post-final-edit):**
  `OMP_NUM_THREADS=1 /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 -B -m unittest test_covariant_adm_oneloop -v`
  (`7` tests: `test_01`..`test_07`, `0` Modal launches, `0` skipped tests, `0` failures).
- **Modal Reproduction Command:**
  `OMP_NUM_THREADS=1 /Library/Frameworks/Python.framework/Versions/3.13/bin/python3 -B covariant_adm_oneloop.py --mode full --modal --gpu H100`
- **SHA-256 Registry (`results_covariant_adm_oneloop.json["sha256_hashes"]` sealed via `--restamp-hashes`):**
  - `covariant_adm_oneloop.py`: `5a6a2139377d98307c73827589b76b1010dd086e02decce8ff91d7dc261d8292`
  - `test_covariant_adm_oneloop.py`: `4772b6425bd102e26fda7f3cbf3e292fbf7975aa7acd5a884445395eb1ed54a7`
  - `report.md` and `results_covariant_adm_oneloop.json`: sealed and verified in post-final `shasum -a 256` and `test_01_zero_modal_and_naming_hygiene`.
