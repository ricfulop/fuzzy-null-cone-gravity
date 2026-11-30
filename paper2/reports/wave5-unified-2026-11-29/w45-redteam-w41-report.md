# Adversarial Red-Team Audit Report (`W4.5-RT-W41`): Wave 4 Track `W4-1` (`Covariant 4D ADM One-Loop`)

## 1. Audit Scope, Provenance, and Regulator Discipline

This report documents a 100% local CPU adversarial audit (`OMP_NUM_THREADS=1`) of Wave 4 Track `W4-1` (`wave4-covariant-adm-oneloop/`), anchored read-only against the Wave 2.5 baseline (`wave25-redteam-oneloop/`) and Paper II (`paper2/paper2/`). All audit computations execute strictly on local CPU (`total_wall_time_s = 293.42 s`, `218` finite floats in `results_redteam_w41.json`, `allow_nan=False`, zero Modal launches).

- **Audited `W4-1` H100 Provenance:** Modal App `ap-fZ45uiNoA1AHQW5lGY2wux`, `16 x NVIDIA H100 80GB HBM3`, `320` configurations, `total_wall_time_s = 1098.864663 s`, `628` finite JSON floats (`0` non-finite entries).
- **Epistemic & Regulator Separation:** Paper II's nonlinear exponential-parametrization ADM formulation ($\bar\gamma_{ij} = \exp(\kappa Q)_{ij}$ in traceless reduced-TT canonical variables with continuous PV/dimensional/spectral-Gaunt regulators) is kept strictly distinct from Paper I's discrete null-cone/lattice regulators. Verification of fixed-cutoff identities, PV cancellations, or $S^2$-filtered Parseval convergence does not constitute a proof of full continuum diffeomorphism covariance or all-orders quantum-gravitational consistency.

---

## 2. Claim-by-Claim Scorecard

| # | `W4-1` Claim / Component | Verdict | Key Quantitative Evidence |
|---|--------------------------|---------|---------------------------|
| 1 | Modal guardrails (`--modal`, zero top-level `modal`, `timeout <= 1800`) | `CONFIRMED` | `modal_imported_at_top_level = False`, `modal_timeouts_s = [1800]`, zero remote calls on import or CPU unit tests. |
| 2 | Genuine ADM vertices in `++++` (no BDDK scalar-box shortcut) | `CONFIRMED` | `uses_bddk_direct_shortcut = False`; `eval_adm_4d` calls `eval_H3_d`/`eval_H4_d_sym`; `eval_adm_h5_h6_mu` calls `ADMJetND` with Weyl-ordered $-0.25i\,\omega_0^{-1}$ / $-0.25i\,\omega_0$ phase (`h56_weyl_ordered = True`); `continuum_ref` used only for comparison. |
| 3 | Algebraic 3D/4D/$d$-dim identities (`mu=0`, `ADMJetND(5,6)` at `d=3`, `Sector S+V+A`, `exact_d4 == hv_5pol_4d`) | `CONFIRMED` | Rel errors on CPU: `adm_4d_vs_ref3d = 5.00e-16`, `jet5 = 1.07e-15`, `jet6 = 1.18e-15`, `exact_ddim_d3 = 1.89e-12`; `exact_d4` vs `hv_5pol_4d` diff `2.53e-15` (box) / `2.15e-14` (tot); $O(d-4)$ linearity err `3.604e-6`. |
| 4 | `fdh_2pol` `H5+H6` implementation via `ADMJetND(5/6, d_dim=4, d_h4=3.0)` | `REAL_ISSUE` | `apply_flat_TT` uses $I_4$ ($\operatorname{tr}_4 P = 3$) divided by $d_{h4}-1=2$ and `curved_L` uses $(-2/d_{h4})(\nabla W)I_4$, corrupting pure 3D ($\mu=0$) vertices: `ADMJetND4(d=4, dh=3.0)` error `73.08%`, `ADMJetND5` error `58.07%`, and `eval_adm_h5_h6_mu(mu=0, fdh_2pol)` error `6.23%` total (`tad5_1pr = 53.72%`). All 12 H100 `test1_h56` slices executed this `(4, 3.0)` configuration. |
| 5 | Test 1 negative tamper shifts (`drop_mu`, `no_lichnerowicz`, `no_york`, `no_R4`) | `REAL_ISSUE` | Physical terms indeed shift `h34` strongly, **but** line 1575 sets `base_h34 = mpv_scan[-1]` (`M_pv = 4.0`) instead of `M_pv = 2.5`, biasing `rel_shift_vs_base`: `no_york` `0.1926` vs true `0.1785` (`+0.0141`), `no_R4` `0.2308` vs `0.2173` (`+0.0134`), `no_lichnerowicz` `0.6840` vs `0.6785` (`+0.0055`). |
| 6 | `++++` `h34` vs `h56` cancellation, `103.7%` boost breaking, and `hv_5pol_4d` `h56` omission | `SCOPE_QUALIFICATION` | `boost_1_pi3`: `h56` cancels `98.62%` at `M_pv=1.5` (`7.33x` ref) $\to$ `91.24%` at `M_pv=2.5` (`50.46x`), leaving growing $O(M_{\rm PV}^2)$ residual. In `cm_pi3` (`M_pv=2.5`), `h56/h34 = -2.0005` (`-0.4836j` vs `+0.2417j`), giving `1360.15x` and `103.71%` boost violation. `hv_5pol_4d` sets `h56=[0.0, 0.0]`, leaving uncompensated `453x..505x`. |
| 7 | Test 2 naive 3D `E_p^2 Sigma_PP`, `[r=30]` `5/2` ratio, and PV `bub+tad` match | `CONFIRMED` | `Lam=4`: `PP/QQ = -8.9625%` (`QP=1.04e-18`); `[r=30]` `S_hv4/S_fdh = 2.500185`; PV internal `max\|bub+tad-tot\| = 4.81e-7`. |
| 8 | Test 2 `M_pv=6.0` positive residual (`+4.74e-4` `fdh`, `+1.509e-3` `hv4`) as growing $O(M_{\rm PV}^2)$ ADM counterterm | `FALSIFIED` / `REAL_ISSUE` | Positive `(300,500)` sign at `M_pv=6.0` (`+5.59e-4` on `6x12`, `+4.74e-4` on H100 `8x16`) is a **finite-$R_{\max}$ $M_{\rm PV}^6/R^2 + M_{\rm PV}^8/R^4$ tail + unsplit cusp artifact**. `pv_5ghost_params` does not cancel $\sum c_r M_r^6$ (`I500_tail(6)/I500_tail(4) = 11.34` vs `(6/4)^6 = 11.39`). Advancing to `(1000,2000)` restores negative `-3.55e-4` matching `M_pv=4.0` (`-3.99e-4`); splitting `Panel 1` at the `\|k_p\| = 1.057124` cusp adds `+2.794e-4`, yielding `-7.59e-5` (`~99.4%` cancellation). |
| 9 | Test 2 Darboux PV identity (`1 + sum c_r = 0`, dim-reg `0.0`) & analytic $O(Q^2)$ coefficient (`-d/48` vs `d/24`) | `REAL_ISSUE` | PV/dim-reg tadpole vanishing `CONFIRMED` (`1 + sum c_r = -2.22e-16`), **but** W4 comments (`-d/48`), code (`-3.0/24.0`), and JSON (`"d / 24 * tr(Q^2)"` labeled `ln_det_M`) are mutually inconsistent. Direct metric Jacobians in $d=3,4,5$ prove $\ln\det G_Q = +(d/12)\operatorname{tr}(Q^2)$, so $\ln\det M^{-1/2} = +(d/24)\operatorname{tr}(Q^2)$ (`rel_err = 0.20%-0.46%` at finite $\epsilon_Q$) and $\ln\det M = -(d/12)\operatorname{tr}(Q^2)$. |
| 10 | Test 3 `--++` `[20..160]` UV-IR shell suppression, `mu=0` 3D/4D parity, `mu=0.01` Yukawa, and `1/r^4` CM pinch | `CONFIRMED` | `[80,160]` suppresses `dRe` by `21,302x` on CPU (`21,226x` H100); `mu=0` 3D/4D err `3.55e-15`; `mu=0.01` 4D vs 3D Yukawa matches to `3.35e-5..4.81e-5` across $r/\mu \in [0.2, 5.0]$; CM `r=5e-4` ball `C_tot = +2.120` drops `2270x` to `-9.34e-4` under `no_lichnerowicz`. |
| 11 | Test 3 `tamper_nonuniform_constraints` on `[80,160]` UV shell | `SCOPE_QUALIFICATION` | Tampered `dRe = 3.162e-6` is `2.73x` *smaller* than uniform PV (`8.648e-6`) on the `[80,160]` UV shell because PV still cancels $\mu^{2k}$ up to $k=4$ in $\omega, B_q$; it is not a monotonic UV-shell inflation test. |
| 12 | Test 3 CM `1/m_IR` slope (`+0.003831` vs Wave 2.5 `+0.00668`), `88%` Re slope shortfall, and `s_cut` vs Dunbar–Norridge | `SCOPE_QUALIFICATION` | True local `0.15`-ball CM difference (`0.020 -> 0.008`) gives `+0.006706/m_IR` matching Wave 2.5 (`+0.00668`), whereas W4's `+0.003831` reflects coarse `n_rad_ir=7, n_cap_lo=6` integration dips (`0.00499 -> 0.00271 -> 0.00443`). Boosted `Re` retains `88.03%` intrinsic shortfall (`-0.001228` vs `-0.010256`). At `m=0.08`, W4 `s_cut_im` (`10x20, sigma2=0.14`) has `-3.28%` Gaussian overlap bias vs `dn_ex`, tightening to `-1.18%` at `12x24, sigma2=0.06`. |
| 13 | Test 4 Route C `Y_lm` orthonormality, `++++` Gaunt bilinear convergence, `[40,80]` `320x` UV-IR collapse | `CONFIRMED` | `ortho_err(40x80, lmax=32) = 5.53e-14`, idempotence `2.26e-14`; `++++` `12x24` `bub_N` error drops `8.06% (N=4) -> 1.67% (N=8) -> 1.33% (N=10)`; H100 `[40,80]` `N=32` suppression `316.8x`. |
| 14 | Test 4 `--++` `L2=0.789` at `N=32` vs `0.703%` bilinear convergence | `SCOPE_QUALIFICATION` / `REAL_ISSUE` | Unsplit `[0.1, 2.5]` GL grid with `i_eps=0.0` hits the $s$-channel pole $r_* \in [0.878, 1.637]$ (`min\|Es-w0-w1\| = 1.15e-5` at `n_rad=18`), inflating `max\|I\| = 6.21e4` (`L2=0.880` at `N=10`). Adding `i_eps=0.10` drops peak `22.4x` (`2.77e3`) and cuts `N=10` `L2` error to `0.509`; `bub_N` converges regardless because smooth $M_R$ preserves $\langle P_N M_L, P_N M_R\rangle = \langle M_L, P_N M_R\rangle$. |
| 15 | GPU–CPU exact parity, JSON integrity, hygiene, and `test_covariant_adm_oneloop.py` completeness | `CONFIRMED` / `SCOPE_QUALIFICATION` | Exact SHA-256 & `628`-float finiteness `CONFIRMED`; zero forbidden strings; GPU–CPU parity `<= 1.9e-15` (identities), `<= 1.1e-13` (Test 2), `3.18e-8` on $O(10^8)$ UV-cancelled `[80,160]`. `test_covariant_adm_oneloop.py` omits 5 critical checks (including `ADMJetND(4,3.0)`). |

---

## 3. Technical Dissections Across Pillars 1–5

### Pillar 1: AST Proof, `ADMJetND(4, 3.0)` Trace Bug, Tamper Baseline Bug, and `++++` Noncovariance

- **Genuine ADM Construction:** AST inspection of `covariant_adm_oneloop.py` confirms no top-level `modal` import (`--modal` CLI only, `@app.function(..., timeout=1800)`), zero BDDK direct calls inside integrand evaluators, and genuine ADM 3-pt/4-pt/5-pt/6-pt contraction graphs. At `mu=0` and in Sector `S+V+A`, algebraic identities reproduce Paper II to `5.00e-16 .. 1.89e-12`, and `eval_adm_exact_d(d=4.0)` matches `hv_5pol_4d` (`d_h4=4.0`) to `2.53e-15` (box) / `2.15e-14` (tot).
- **`REAL_ISSUE` #1 — `ADMJetND(d_dim=4, d_h4=3.0)` Tensor/Trace Corruption:** In `eval_adm_h5_h6_mu`, `run_test1_all_plus`, and `eval_test1_h56_slice`, `fdh_2pol` instantiates `ADMJetND(..., d_dim=4, d_h4=3.0)`. Inside `ADMJetND.apply_flat_TT` (`lines 977-990`), a 3D TT mode tensor (rank $4\times 4$ embedded with vanishing $0$-components) is projected against $I_4$ ($\operatorname{tr}_4 P_{\rm proj} = 3$) while still dividing by $(d_{h4}-1)=2$, and `curved_L` (`line 1008`) injects $(-2/d_{h4})\,(\nabla W) I_4$ into a 4D matrix. Consequently, even pure $\mu=0$ vertices are corrupted:
  - `ADMJetND(4, d=4, dh=3.0)` vs exact `eval_H4_d_sym(dh=3.0)`: **`73.08%`** error (vs `6.08e-15` for `d=3`);
  - `ADMJetND(5, d=4, dh=3.0)` vs `(d=3, dh=3.0)`: **`58.07%`** error;
  - `eval_adm_h5_h6_mu(mu=0, fdh_2pol)` vs Paper II 3D `H5+H6`: **`6.23%`** total (`tad5_1pr = 53.72%`, `bub53 = 1.17%`, `tad6 = 0.98%`).
  All 12 H100 `test1_h56` GPU slices ran with this mismatched `(d_dim=4, d_h4=3.0)` configuration.
- **`REAL_ISSUE` #2 — `run_test1_all_plus` Line 1575 Tamper Baseline:** Line 1575 divides all tampers (evaluated at `M_pv = 2.5`) by `mpv_scan[-1]["fdh_2pol"]["h34"]` (`M_pv = 4.0`) instead of `mpv_scan[idx_use]` (`M_pv = 2.5`), inflating `no_york` (`0.1926` vs true `0.1785`), `no_R4` (`0.2308` vs `0.2173`), and `no_lichnerowicz` (`0.6840` vs `0.6785`).
- **`++++` `h34` vs `h56` and `hv_5pol_4d` Scope:** In `boost_1_pi3`, Weyl-ordered `H5+H6` (`-0.25i*(rQP+rPQ)`) cancels `98.62%` of `h34` at `M_pv=1.5` (`7.33x` BDDK ref), degrading to `91.24%` at `M_pv=2.5` (`50.46x`, $O(M_{\rm PV}^2)$ growth). In `cm_pi3` (`M_pv=2.5`), `h56_imag = -0.48361` overshoots `h34_imag = +0.24175` by `-2.0005x`, yielding `-0.24186i` (`1360.15x` ref) and `103.71%` boost violation. Meanwhile `hv_5pol_4d` omits `h56` entirely (`[0.0, 0.0]`), leaving `453x..505x` uncompensated.

### Pillar 2: Self-Energy $\Pi^{(1)}(0)$, `M_pv=6.0` Artifact, and Darboux Metric Jacobian

- **`REAL_ISSUE` #3 — Why `M_pv=6.0` Flipped Positive (`+4.74e-4` / `+1.509e-3`):**
  1. `pv_5ghost_params` cancels $\sum c_r M_r^{0,2,4}$ and $M_r^{2,4}\ln M_r^2$, leaving $\sum c_r M_r^6 \neq 0$ (`-1.256e6` at `M=4` vs `-1.431e7` at `M=6`). The UV integrand tail therefore scales as $+c\,M_{\rm PV}^6/R^2$: at $R=500$, `I500_tail(M=6) / I500_tail(M=4) = 0.02989 / 0.002636 = 11.340` vs exact `(6/4)^6 = 11.391`. Subleading $M_{\rm PV}^8/R^4$ pollution makes `(300,500)` Richardson overshoot to `+5.593e-4` (`6x12`; `+4.74e-4` H100 `8x16`), while advancing to `(1000,2000)` restores **`-3.553e-4`** matching `M_pv=4.0` (`-3.990e-4` within `4.38e-5`). (`hv_5pol_4d` exhibits `+1.509e-3` at `M=6.0`, scaling with its `~2.5x` `5/2` polarization factor from the same unconverged tail.)
  2. In `Panel 1 [0, 3.0]`, the radial integrand has a derivative cusp at $|\vec k_p| = 1.057124$; splitting the panel at $|\vec k_p|$ shifts all `M_pv` uniformly by `+2.794e-4 .. +2.840e-4`, giving continuum estimates `-1.194e-4` (`M=4`) and **`-7.588e-5`** (`M=6`, `~99.4%` cancellation). Any positive $O(M_{\rm PV}^2)$ ADM counterterm claim is falsified.
- **`REAL_ISSUE` #4 — Darboux Measure Sign & Factor-of-2 Mismatch:** Direct numerical Jacobians of $\bar\gamma(Q) = \exp(Q)$ on symmetric traceless bases in $d=3,4,5$ (`5, 9, 14` dof) yield $\ln\det G_Q/\operatorname{tr}(Q^2) = 0.2495, 0.3318, 0.4153$ vs exact `+(d/12)` (`0.25, 0.3333, 0.4167`), confirming $\ln\det M^{-1/2} = +\frac{1}{2}\ln\det G_Q = +(d/24)\operatorname{tr}(Q^2)$ (`rel_err = 0.20%-0.46%`) and $\ln\det M = -(d/12)\operatorname{tr}(Q^2)$. W4 comments (`-d/48`), code (`-3.0/24.0`), and JSON (`"d / 24 * tr(Q^2)"` labeled `ln_det_M`) disagree with one another.

### Pillar 3: `--++` UV–IR Healing, CM Pinch Reconciliation, and Dunbar–Norridge

- **`[80,160]` & Nonuniform Tamper:** CPU reproduces H100 `[80,160]` suppression (`21,301.8x` vs `21,226x`, GPU–CPU diff `3.10e-8` from cancelling $O(10^8)$ UV partial sums in float64). `tamper_nonuniform_constraints_dRe` (`3.162e-6`) is `2.73x` smaller than uniform PV (`8.648e-6`) on the UV shell because PV still eliminates $\mu^{2k}$ up to $k=4$ in $\omega, B_q$.
- **CM Pinch (`+0.003831` vs `+0.00668`):** Direct local `0.15`-ball evaluation from `m_IR = 0.020 -> 0.008` gives `c_{-1} = +0.006706`, reconciling with Wave 2.5 (`+0.00668`) and confirming W4's `+0.003831` is depressed by `s_cut`-centered `n_rad_ir=7, n_cap_lo=6` quadrature (`0.00499 -> 0.00271 -> 0.00443` pairwise dip).
- **Weinberg `Re`/`Im` & `s_cut`:** Boosted `Re` retains its `88.03%` intrinsic shortfall (`-0.001228` vs `-0.010256`). At `m=0.08`, W4's `10x20, sigma2=0.14` `s_cut_im` (`0.31398`) has a `-3.28%` Gaussian overlap bias vs exact `dn_im = 0.32462`, narrowing to `-1.18%` (`0.32079`) at `12x24, sigma2=0.06`.

### Pillar 4: Route C Spectral-Gaunt Orthonormality and Unregulated `--++` $s$-Channel Pole

- `ortho_err(40x80, lmax=32) = 5.529e-14` (`2.263e-14` idempotence), `++++` Gaunt `12x24` `bub_N` error converges (`8.06% -> 1.33%` at `N=10`), and H100 `[40,80]` `N=32` suppression is `316.8x`.
- On `--++`, the unsplit `[0.1, 2.5]` GL grid traverses the kinematic $s$-channel pole surface $r_*(\hat n) \in [0.878, 1.637]$, hitting `min|Es - w0 - w1| = 8.90e-5, 4.19e-5, 1.15e-5` (`n_rad = 10, 14, 18`), driving `max|I| = 6.21e4` and `L2 = 0.880` (`N=10`; `0.789` at `N=32` on H100). Adding `i_eps=0.10` cuts peak `|I|` by `22.4x` (`2.77e3`) and lowers `N=10` `L2` error from `0.880` to `0.509`; meanwhile `bub_N` converges monotonically whenever $M_R$ is smooth because $\langle P_N M_L, P_N M_R\rangle = \langle M_L, P_N M_R\rangle$.

### Pillar 5: Test-Suite Audit (`test_covariant_adm_oneloop.py`)

All 7 tests in `W4-1` pass with `0` skipped tests, **but** exhibit 5 verified coverage gaps: (1) `ADMJetND(d_dim=4, d_h4=3.0)` is never tested; (2) `test_04` never verifies the line 1575 `M_pv=4.0` tamper baseline bug; (3) `test_05` misses the `M_pv=6.0` unsplit flip and Darboux `d/24` vs `-d/48` mismatch; (4) `test_06` runs only `2x4` smoke checks without asserting the `88%` `Re` shortfall or `0.00383` CM slope; (5) `test_07` omits the `--++` `L2=0.789` unregulated pole obstruction. Our standalone 6-test suite `test_redteam_w41.py` closes all 5 gaps on local CPU (`0` skips, `0` Modal).

---

## 4. Deliverable & Audited File SHA-256 Registry

| Artifact / File | Role | SHA-256 Digest |
|-----------------|------|----------------|
| `wave4-covariant-adm-oneloop/covariant_adm_oneloop.py` | Audited W4-1 source (untouched) | `cc705def6cd9cbd18aced165660face04378a11c44f5627a4fc0ebe542d329ed` |
| `wave4-covariant-adm-oneloop/test_covariant_adm_oneloop.py` | Audited W4-1 tests (untouched) | `ae1eb4fa57375ff949286213b5f499c7c960c4b1abc147d9abb413877f89db23` |
| `wave4-covariant-adm-oneloop/results_covariant_adm_oneloop.json` | Audited W4-1 H100 JSON (untouched) | `f699cb7b56e3a60577632df3ab5ff5dd957f8f0cdba1348fb1526ba2443d1690` |
| `wave4-covariant-adm-oneloop/report.md` | Audited W4-1 report (untouched) | `7197ec87acca594a49c320b55f27ae72746550eda9101bbd93b0246149cb20c3` |
| `wave45-redteam-w41/redteam_w41.py` | W4.5 CPU audit script | `7df6ed53aa1835e94a4d6974752d69ff7ada055efe577a95a460efa27b3b24d4` |
| `wave45-redteam-w41/test_redteam_w41.py` | W4.5 CPU unittest suite (6 tests) | `d4886cb6786e6371e4331a84dadca7445a5641556370e43e6260632e59d94205` |
| `wave45-redteam-w41/report.md` | W4.5 red-team report | `(recorded inside results_redteam_w41.json upon post-write redteam_w41.py execution)` |
| `wave45-redteam-w41/results_redteam_w41.json` | W4.5 structured audit JSON | `(verified via post-final shasum -a 256 after redteam_w41.py execution)` |
