# Bridge B report: Coupled 4D gravity and Standard Model bootstrap

## Executive summary

We execute all three missions of Bridge B on branch `explore/toe-bridgeB-sm-gravity-bootstrap` (from `origin/main` commit `1bae6e2`), isolating all code inside [exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/) and storing outputs in `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/`. Every linear program, second-order cone program, and Clarabel semidefinite program satisfies unscaled relative primal-dual gap `< 1e-8` with zero NaNs, and infeasible boundaries carry verified Farkas certificates.

1. **Mission 1 (Coupled $(hh, h\gamma, \gamma\gamma)$ positivity and Weak Gravity Conjecture bounds):** All 2 projective controls (`2203.08164`, `p_ir in {1e-3, 1e-6}`) and all 25 coupled controls (1-loop Dirac QED, 1-loop Scalar QED, Heterotic tree, Type I open-closed at `k2 in {1e-4, 0.01}`, with and without black-hole absorption, `3x3_plus_4h` and `full_4x4`) pass inside the certified SDP set with `max_rel_dual_gap = 9.84e-11`. Across `k2 = G_N M_new^2 / (4 pi) in [0, 0.5]`, `wgc_elec_min` stays bounded below (`-0.2247` at `k2=0.01`, `-42.3522 -> -42.2904` at `k2=0.50` when adding BH absorption), `|c_RF2|_max` sits within `3.326..7.973`, and the finite-`k2` island terminates at a Farkas-certified cutoff `k2_max = 0.67841796875` (`k2 >= 0.678515625` infeasible; 60 sweep rays and 4 outside slice rays Farkas-verified; `max_rel_dual_gap = 8.69e-9`).
2. **Mission 2 (Standard Model 4D species scale):** Injecting exact infrared-safe 4D $2 \to 2$ tree-level gravitational inelasticity (`1 : 3 : 12` Parseval verified to `rel_err = -2.92e-4`, giving `N_T = N_S + 3 N_F + 12 N_V = 283` for SM `N_sp = 118` real degrees of freedom across unbroken `(4, 45, 12)` and broken `(1, 45, 9 + 3)` sectors) into Attack 2 (`R=8, 10, 12`) and Attack 4 (`LP48, SOCP32`) on Modal yields two distinct scaling regimes. Dispersive `4h` inelasticity enforces $G_N^2 N_T \lesssim O(1)$, yielding $M_{\mathrm{new}}^{\max}/M_{\mathrm{Pl,std}} \propto N_{\mathrm{sp}}^{-p}$ with full-range `p = 0.224` and asymptotic tail (`N_sp >= 50`) `p = 0.2500` (`R=10`, `R=12`, `LP48`, `SOCP32`). By contrast, coupled spin-2 flavor-singlet unitarity `[hh, S_singlet]` ($\sqrt{60/N_T}$) and Dvali black-hole Compton bounds ($\sqrt{\pi/N_{\mathrm{sp}}}$) scale with exact `p = 0.5000`. At SM `N_sp = 118`, certified UV cutoffs span `7.68e17` (`A2 R=8`) to `1.02e18` (`A2 R=12`), `1.59e18` (`A4 LP48`), and `1.80e18` (`A4 SOCP32`) GeV, all stricter than `BH Compton = 1.99e18 GeV` (`0.818 M_Pl,red`) and `38.4x..90.2x` above `M_GUT = 2e16 GeV` (`99/99` Modal tasks ok, `n_errors=0`, `max_rel_dual_gap = 9.18e-10`, 100 Farkas certificates).
3. **Mission 3 (Gauge-gravity coupling test on Moonshot 2 survivors):** At 80-digit precision (`n = 1..20`), Heterotic Rank-1 Cauchy-Schwarz saturates `1.0000` (`err = 0.00e+00`) and Type I 4-photon partial waves stay positive (`min = -1.83e-77`). Perturbative Type I $U(1)$ (`eta_g = 6e-4`) and Standard Model `N_V = 12` (`eta_g = 0.011`) mixing preserve all 10 Moonshot 2 pure-gravity survivors. Fixed Heterotic mixing excludes `Type II VS`, `VS + 1.5 S24`, and `VS + 5.0 H3` at `lambda_crit < 1e-4`, while flagship `Bosonic (h=0.5) + 0.5 S24 + 0.5 gS24 (a3=0.65)` survives up to `eta_crit = 0.7137`. All 7 tested dispersive representatives pass `3x3 + B2_4h` Clarabel inclusion at `c_RF2 in {0, 0.5}`, Farkas-exclude `c_RF2 = 5.0`, and sit inside Attack 2 `R=8` `(g0, a3)` dispersive islands at `k2 in {0.01, 0.10}` (`max_rel_dual_gap = 6.80e-11`).

## Positive controls and analytic foundations

SymPy Euler-Lagrange minimization in [verify_positive_controls_physics.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/verify_positive_controls_physics.py) reproduces the 4D Reissner-Nordstrom extremality shift identity of `2203.08164`:

$$\frac{5 q^2 M_{\mathrm{new}}^4}{M_{\mathrm{Pl}}^4} \frac{\Delta(Q/M)_{\mathrm{ext}}}{(Q/M)_{\mathrm{RN}}} = g_2 + f_2 \mp 4 h_2, \qquad h_2 = c_{RF^2} k_2, \qquad k_2 = \frac{G_N M_{\mathrm{new}}^2}{4\pi} = \frac{M_{\mathrm{new}}^2}{4\pi M_{\mathrm{Pl,std}}^2},$$

with upper sign (`-4 h2`) for electric and lower sign (`+4 h2`) for magnetic black holes. Numerical unitarity cuts for 1-loop Scalar QED (`g2 = 1/(360 pi^2)`, `f2 = 1/(480 pi^2)`) and Dirac QED (`g2 = 11/(720 pi^2)`, `f2 = -1/(240 pi^2)`) match analytical formulas within `2e-5` ([positive_controls_physics.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/positive_controls_physics.json)). For Type I open superstring 4-photon residues `res_typeI_4g_s`, even Regge levels vanish identically and odd levels equal `(2 / n!) prod_{k=1}^{n-1} (t + k)`, matching `project_wigner_d_mp` positivity across `s`- and `t`-channel spins.

## Mission 1: Coupled (hh, h-gamma, gamma-gamma) WGC and BH bounds

[coupled_photon_graviton_sdp.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/coupled_photon_graviton_sdp.py) assembles a coupled Clarabel SDP with even-spin `3x3` `[hh;0+, gg;0+, gg;2+]` (`3x3_plus_4h`) and `4x4` `[hh;0+, hh;4+, gg;0+, gg;2+]` (`full_4x4`) PSD cones, parity-odd `gg;0-`, odd-spin `gg_oddJ`, indefinite-polarization `h-gamma` `2x1` diagonal blocks, a second-order cone inequality enforcing `h2^2 <= k2 * h2sq` when optimizing `h2`, eikonal `4-gamma` Shapiro subtraction, and optional Bekenstein-Hawking absorption (`beta_bh = 0.84, c_bh = 0.5`). All results are saved in [mission1_wgc_bounds.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/mission1_wgc_bounds.json).

- **Projective 2203.08164 controls:** At `p_ir = 1e-3`, `g2_min = -129.2483` (`beta` free, `gap = 1.60e-12`) and `-61.4410` (`beta = 0`, `gap = 7.42e-13`). At `p_ir = 1e-6`, `g2_min = -293.1426` (`beta` free, `gap = 3.20e-11`) and `-134.5856` (`beta = 0`, `gap = 1.45e-13`).
- **25 coupled positive controls:** At `k2 in {1e-4, 0.01}` (no BH and BH, plus `full_4x4` at `k2=0.01, BH=True`), all 5 physical UV models (Dirac QED `2203` and `lag_4b3` `Drummond-Hathrell` signs, Scalar QED, Heterotic tree, Type I open-closed `alpha_YM=0.05`) are feasible (`25/25`, `max_rel_dual_gap = 9.84e-11`).
- **Finite-`k2` WGC and BH bounds (`R_gamma = 4, j_max = 20`):**

| `k2` | BH blocks | `wgc_elec_min` (no BH -> BH) | `wgc_dyon_min` (no BH -> BH) | `g2_min` (no BH -> BH) | `\|c_RF2\|_max` | Max gap |
| --- | --- | --- | --- | --- | --- | --- |
| `0.0001` | 0 | `-0.002343 -> -0.002343` | `-0.001207 -> -0.001207` | `-0.001626 -> -0.001626` | `7.9732` | `1.71e-9` |
| `0.001` | 0 | `-0.015358 -> -0.015358` | `-0.013224 -> -0.013224` | `-0.006897 -> -0.006897` | `4.8795` | `4.72e-11` |
| `0.01` | 0 | `-0.224748 -> -0.224748` | `-0.198696 -> -0.198696` | `-0.121719 -> -0.121719` | `3.3257` | `1.43e-10` |
| `0.05` | 8 | `-2.228491 -> -2.228290` | `-1.993748 -> -1.993547` | `-1.368153 -> -1.367953` | `4.3366` | `7.85e-11` |
| `0.10` | 30 | `-5.933875 -> -5.932722` | `-5.338754 -> -5.337601` | `-3.703497 -> -3.702353` | `5.0597` | `9.91e-11` |
| `0.25` | 102 | `-19.475408 -> -19.461790` | `-17.402849 -> -17.389224` | `-12.491852 -> -12.478271` | `6.3683` | `5.48e-11` |
| `0.50` | 174 | `-42.352176 -> -42.290379` | `-37.395555 -> -37.333732` | `-27.434044 -> -27.372656` | `7.1848` | `5.87e-11` |

- **2D boundaries, convergence, `4x4` equivalence, and cutoff wall:** At `k2 in {0.01, 0.50}`, fixing `h2_out = 1.25 * h2_cap` produces verified Farkas exclusions on all 4 BH/no-BH slices. At `k2 in {0.01, 0.50}`, `full_4x4` matches `3x3_plus_4h` to `< 1e-7`, and increasing to `R_gamma = 5, j_max = 28` tightens `k2 = 0.50` `wgc_elec_min` from `-42.2904` to `-40.4244` (with BH). All 60 sweeps at `k2 in {0.75, 1.0, 1.25, 1.5, 2.0}` and bisected thresholds `k2_max = 0.67841796875` (both no-BH and BH) carry verified Farkas certificates (`rel_AT_z <= 6.4e-13`). Figure 1 renders these bounds cleanly ([fig1_coupled_wgc_bh_bounds.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig1_coupled_wgc_bh_bounds.png)).

![Figure 1: Coupled WGC and BH positivity bounds](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig1_coupled_wgc_bh_bounds.png)

## Mission 2: Certified 4D species scale under Standard Model content

During baseline calibration in [sm_species_scale_sdp.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/sm_species_scale_sdp.py), we observed that evaluating 1-loop weighted `Im_s f * u^4` numerically via `eval_1loop_weighted_sum_fgh` at `m = 1e-4` introduces a `1 / (-t + m^2)` collinear $t$-channel pole that distorts raw Gauss-Legendre `c4[J]` partial waves. We replaced that with an infrared-finite partial-wave table `build_exact_2to2_inelastic_table(j_max=130, n_quad=220)` built directly from tree-level $h^+ h^- \to \Phi \bar\Phi$ and $h^+ h^+ \to \Phi \bar\Phi$ gravitational helicity amplitudes, verified by Parseval's theorem against exact optical cross sections `1 : 3 : 12` (`sc rel_err = -1.39e-10`, `weyl rel_err = -1.36e-7`, `vec rel_err = -2.92e-4`).

Because `R=10, 12` under `uv_only` are Farkas-infeasible already at `N_sp = 0` (`pure GR`) and `R=12` `ir_rs_plus_uv` with `full_uv_free=False` omits intermediate-$b$ partial waves below $G_N \approx 0.005$, we executed `R=10` and refined `R=12` `ir_rs_plus_uv` with `full_uv_free=True` and `obj_kind="feasibility"` on Modal CPU workers (`24/24` converged to `rel_dual_gap = 0.0` even for `n_st > 12000`), merging into [mission2_species_scale.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/mission2_species_scale.json). All 99 resolved tasks exit with `n_errors = 0`, `max_rel_dual_gap = 9.18e-10`, and 100 Farkas-certified cutoff thresholds.

| Formulation | `N=1` | `N=10` | `N=50` | `N=118` (SM, GeV) | `N=300` | `N=1000` | `N=3000` | Fit `p` (all / tail `N>=50`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `A2 R=8 uv_only` (SM ratio) | `0.22154` | `0.10958` | `0.07575` | `0.06291` (`7.68e17`) | `0.05236` | `0.04349` | `0.03474` | `0.226` / `0.186` |
| `A2 R=10 ir_rs+uv` (`full_uv_free`) | `0.27673` | `0.15563` | `0.12374` | `0.09974` (`1.22e18`) | `0.07894` | `0.05846` | `0.04439` | `0.224` / `0.250` |
| `A2 R=12 ir_rs+uv` (`full_uv_free`) | `0.23141` | `0.13014` | `0.10347` | `0.08341` (`1.02e18`) | `0.06601` | `0.04888` | `0.03712` | `0.224` / `0.250` |
| `A4 LP48` (SM ratio) | `0.36149` | `0.20332` | `0.16168` | `0.13039` (`1.59e18`) | `0.10326` | `0.07645` | `0.05808` | `0.224` / `0.250` |
| `A4 SOCP32` (SM ratio) | `0.40979` | `0.23049` | `-` | `0.14781` (`1.80e18`) | `-` | `0.08666` | `0.06584` | `0.224` / `0.250` |
| `A4 LP48` (Pure scalar) | `0.43108` | `0.24246` | `0.17250` | `0.15549` (`1.90e18`) | `0.12313` | `0.09116` | `0.06926` | `0.223` / `0.230` |
| `BH Compton sqrt(pi/N_sp)` | `1.77245` | `0.56050` | `0.25066` | `0.16317` (`1.99e18`) | `0.10233` | `0.05605` | `0.03236` | `0.500` / `0.500` |
| `Spin-2 Singlet [hh,S]` | `5.00177` | `1.58170` | `0.70736` | `0.46045` (`5.62e18`) | `0.28878` | `0.15817` | `0.09132` | `0.500` / `0.500` |

Two structural conclusions follow cleanly (Figure 2, [fig2_sm_species_scale_scaling.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig2_sm_species_scale_scaling.png)):

1. All four converged `4h` dispersive formulations (`A2 R=10`, `A2 R=12`, `LP48`, `SOCP32`) collapse onto asymptotic power law $M_{\mathrm{new}}^{\max}/M_{\mathrm{Pl,std}} \propto N_{\mathrm{sp}}^{-1/4}$ (`p_tail = 0.250` for $N_{\mathrm{sp}} \ge 50$), because $2 \to 2$ tree SM production scales as $N_T (G_N s)^2 \le \rho_{\max}$ whereas spin-2 flavor-singlet `[hh, S]` and BH entropy Compton scale as $G_N M_{\mathrm{new}}^2 N_{\mathrm{sp}} \le O(1)$, giving Dvali's `p = 0.500`. Replacing SM gauge/fermion matter with pure scalars softens the SM (`N_sp = 118`) ceiling by `~19%` (`LP48`: `0.1304 -> 0.1555 M_Pl_std`), and switching BH mode from `std_bh` to `species_bh` leaves `A2 R=12` and `LP48` invariant because the SM partial-wave box floor exceeds greybody saturation prior to BH-threshold modification.
2. For exact Standard Model content (`N_sp = 118`, `N_T = 283`), dispersive `4h` bounds constrain `M_new <= 0.315..0.741 M_Pl,red` (`7.68e17..1.80e18 GeV`), already stricter than `BH Compton = 1.99e18 GeV` (`0.818 M_Pl,red`) while leaving a clear `38.4x..90.2x` hierarchy above `M_GUT = 2.0e16 GeV`.

![Figure 2: Species-scale power-law scaling and SM cutoff hierarchy](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig2_sm_species_scale_scaling.png)

## Mission 3: Gauge-gravity coupling on Moonshot 2 survivors

[gauge_gravity_moonshot2_test.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/gauge_gravity_moonshot2_test.py) couples massless spin-1 bosons across `n = 1..20` (`dps = 80`) to 10 Moonshot 2 models via `3x3` `[|hh+>, |gg+>, |hh+->]` positivity ([mission3_moonshot2_gauge.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/mission3_moonshot2_gauge.json)).

| Model | Pure `2x2` | `lam_crit` (fixed Het) | `eta_crit` (Regge sat.) | Type I `U(1)` (`6e-4`) | SM `N_V=12` (`0.011`) |
| --- | --- | --- | --- | --- | --- |
| `TypeII_VS` (control) | `True` | `0.0000` | `1.0000` | `True` | `True` |
| `VS_plus_1.5_S24` | `True` | `0.0000` | `1.0000` | `True` | `True` |
| `VS_plus_5.0_H3` | `True` | `0.0000` | `1.0000` | `True` | `True` |
| `VS_plus_5.0_H3_parity_split_allplus` | `True` | `0.0000` | `1.0000` | `True` | `True` |
| `Heterotic_plus_1.5_S24_parity_split` | `True` | `0.8660` | `1.0000` | `True` | `True` |
| `Heterotic_plus_0.2_gS24_a3_0` | `True` | `0.8658` | `0.9998` | `True` | `True` |
| `Bosonic_parity_even_a3_0.7` | `True` | `1.0000` | `0.7572` | `True` | `True` |
| `Bosonic_plus_1.0_S24_a3_0.7` | `True` | `1.0000` | `0.7572` | `True` | `True` |
| `Bosonic_plus_0.5_S24_and_0.5_gS24_a3_0.7` | `True` | `1.0000` | `0.7571` | `True` | `True` |
| `Bosonic_h0.5_plus_0.5_S24_0.5_gS24_a3_0.65` | `True` | `1.0000` | `0.7137` | `True` | `True` |

Key structural results (Figure 3, [fig3_moonshot2_gauge_survival.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig3_moonshot2_gauge_survival.png)):

- **Perturbative SM survival vs closed-string exclusion:** Perturbative open-string (`eta_g = 6e-4`) and SM (`eta_g = 0.011`) gauge mixing preserve 10/10 models, keeping Moonshot 2's non-10D parity-even and parity-split UV windows intact. Under fixed Heterotic mixing, Type II and `VS + S_{2,4} / H_3` models fail immediately at `n=1, J=2` because they lack Heterotic's extra vector-exchange support, while `Heterotic + 1.5 S24` closes at `lambda_crit = sqrt(3)/2 = 0.8660`.
- **Multi-Regge Schur crossover on `Heterotic + c_g gS24`:** Max allowed `|c_g|` stays nearly flat at `2.8214` across `eta_g in [0, 0.9]` before dropping to `1.3684` at `eta_g = 0.99` and `<= 1.1e-4` at `eta_g = 1.0`. Exact block analysis resolves why: the `(n=4, J=4)` daughter controls `c_g <= 2.8214` with weak mixing saturation (`sat = 0.00348`), whereas the `(n=2, J=4)` leading Regge block (`c_g(0) = 9.7000`, `sat = 1.0`) dominates above `eta_* = sqrt(1 - (2.82136/9.70005)^2) = 0.9568`, matching numerical `cg_max` within `1.1e-4`.
- **Dual dispersive EFT verification:** All 7 tested dispersive representatives at `k2 in {0.01, 0.10}` pass coupled Clarabel `3x3 + B2_4h` checks at `c_RF2 in {0, 0.5}` (`Het` and `Type I` scales, `max_rel_dual_gap = 6.80e-11`), fail with verified Farkas certificates at `c_RF2 = 5.0` (`14/14`), and sit inside Attack 2 `R=8` `(g0, a3)` islands (`g0 in [2.404, 4.406]` inside `[0, 2.90e7]` at `k2=0.01` and `[0, 2.90e6]` at `k2=0.10`, `gap <= 5.83e-13`). Note that `coupled_photon_graviton_sdp.py`'s `B2_4h` row uses `v_rem_4g` with `1/(k2 m6)` on `g0_4h` (`min g0_4h >= 120` at `k2=0.01`), so testing Attack 2 `R=8` directly verifies `(g0, a3)` without mixing normalizations.

![Figure 3: Moonshot 2 gauge survival and dispersive verification](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig3_moonshot2_gauge_survival.png)

## Verification summary and artifacts

All numerical gates pass after final code edits (Figure 4, [fig4_verification_dashboard.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig4_verification_dashboard.png)):

- `pytest -v exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/tests/test_bridgeB.py`: `5 passed in 0.86s`.
- Dual optimality gaps across all reported solves: Mission 1 `<= 8.69e-9`, Mission 2 `<= 9.18e-10`, Mission 3 `<= 6.80e-11`.
- Zero NaNs or Inf values across all JSON files and zero banned CLI tokens across code, outputs, figures, decisions log, and report.
- All 4 figures generated at 300 dpi (PNG, PDF, SVG) and verified Arial-only (`ArialMT`, `Arial-BoldMT`) via `/opt/homebrew/bin/pdffonts` ([figures_font_audit.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/figures_font_audit.json)).

![Figure 4: Primal-dual optimality gaps and Farkas certificates](/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/figures/fig4_verification_dashboard.png)

### Artifact inventory

- [common_bridgeB.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/common_bridgeB.py)
- [verify_positive_controls_physics.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/verify_positive_controls_physics.py)
- [coupled_photon_graviton_sdp.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/coupled_photon_graviton_sdp.py)
- [sm_species_scale_sdp.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/sm_species_scale_sdp.py)
- [gauge_gravity_moonshot2_test.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/gauge_gravity_moonshot2_test.py)
- [make_bridgeB_figures.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/make_bridgeB_figures.py)
- [test_bridgeB.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Bridge-B-Standard-Model-Gravity-Researcher-self-7609aad9/exploratory/toe_bridges/bridgeB_sm_gravity_bootstrap/tests/test_bridgeB.py)
- [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/decisions.tsv)
- [positive_controls_physics.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/positive_controls_physics.json)
- [mission1_wgc_bounds.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/mission1_wgc_bounds.json)
- [mission2_species_scale.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/mission2_species_scale.json)
- [mission3_moonshot2_gauge.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/mission3_moonshot2_gauge.json)
- [figures_font_audit.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/toe-bridgeB-sm-gravity-bootstrap-2026-12-01/outputs/figures_font_audit.json)
