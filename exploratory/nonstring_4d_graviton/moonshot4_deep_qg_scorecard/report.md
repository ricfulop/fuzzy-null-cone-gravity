# Moonshot 4. Deep non-perturbative 4D causality audit and quantum gravity master scorecard

## Executive summary

Front 3 falsified 17 of 17 propagator-dressed Asymptotic Safety (AS), Infinite-Derivative Gravity (IDG), Lee-Wick, and Fakeon proposals through the 2-Point Spin-2 Stieltjes Obstruction Theorem (`Phi_min = 0.9622`) and falsified pure-gravity black hole self-completion (`M_new <= 0.6016 M_Pl_std` at refined `R = 12`). This report tests the four strongest theoretical rebuttals against those results using arbitrary-precision complex-plane evaluation (`dps = 70`), certified Attack 1 (`R = 10, 12`, `max_rel_dual_gap = 1.67e-5`) and Attack 4 non-projective dual functionals, zero-aliasing oscillatory Hankel quadrature (`err <= 5.05e-13`), and 48 parallel Modal CPU workers (`93,850` Differential Evolution evaluations).

1. **Positive controls replicated exactly.** Type II Virasoro-Shapiro (`VS_typeII`) passes all six gates with fixed-`t` dispersive contour deficit `1.041e-6` and on-shell `t = 0` three-graviton factorization error `1.18e-11`. Heterotic superstring (`VS_heterotic`, `g0 = 2*zeta(3) + 1`, massless dilaton `c_d = 1`) passes all six gates with dispersive deficit `2.12e-5` and strictly positive `++ -> ++` and `+- -> +-` discrete partial-wave residues across `n = 1..4`. Minimally coupled 1-loop Scalar, QED, and heavy Standard Model amplitudes match arXiv:2201.06602 Table 1 to relative error `<= 5.15e-6`, satisfy weak-EFT unitarity, and satisfy `t = 0` factorization to `4.00e-12`.
2. **Rebuttal 1 (Vertex-dressed AS and FRG).** Adding nontrivial crossing-symmetric 3-point and 4-point FRG vertex form factors `(f_3, f_4(s, t, u))` to a Stieltjes-positive or ghost-cancelled graviton propagator `G_2(s)` does not evade the obstruction. Across six continuous coupled `(G_2, f_3, f_4)` families (`93,850` evaluations across 48 parallel Modal workers, 8 seeds per family, `maxiter = 35`, `popsize = 10`), global Differential Evolution yields a strictly positive minimum joint violation `Phi_min = 1.8003 > 0` (`V5 Vertex Ghost-Cancel 1.8003`, `V4 Sigma3 Fact.-Preserving 6.8629`, `V1 KRS KL+Pade4 7.9222`, `V2 DKRS tanh 8.5701`, `V3 PR UHP-Cut 9.2003`, `V6 Finite-Spin Resonances 11.0979`), compared to `0.0000` for `VS_typeII`. Beyond these six ansatze, a model-independent four-way obstruction applies. Any pole dressing `V(s, t, u)/stu` with `V(s, 0, -s) != 1` violates on-shell 3-graviton little-group factorization and creates a logarithmic IR divergence in `Im a_J(s)` (verified on `V3b`, where `alpha = 1.30 < 2` passes Regge yet `t = 0` factorization error is `0.966` and `Im a_0` grows `2.36x` as `z_max` rises from `0.95` to `0.9999`). The unique single-variable dressing preserving exact `t = 0` factorization while softening Regge growth, `f(s, u) = F(sigma_3)/sigma_3` with `F(0) = 1`, violates 4D spin-2 partial-wave unitarity strictly (`min Im a_2 = -0.2952`, `Im a_2 / Im a_0 = -2.2951` at `dps = 70`) because `sigma_3 = (s^3 / 4)(1 - z^2)` opens its cut at `z = 0` where `P_2(0) = -1/2 < 0`.
3. **Rebuttal 2 (Anomalous-dimension UV fixed points `eta_N in [-2.0, +0.5]` and `+1.04`).** We derive and verify at `dps = 70` the Generalized Anomalous-Dimension Stieltjes-Herglotz Theorem for propagators scaling as `G_2(-Q^2) ~ (Q^2)^{-1 + eta_N / 2}`. For every UV-softening exponent `eta_N in (-2, 0)` (both smooth branch-cut Model A and additive RG Model B), Cauchy's theorem forces the exact Oehme-Zimmermann superconvergence identity `int_{0+}^{inf} sigma(s') ds' = -1` (verified to `<= 1.30e-68`), requiring total negative spectral weight `>= 1`. As `eta_N -> -2+` (the Reuter AS fixed point `G_2 ~ Q^{-4}`), the negative spectral cut concentrates into `[M^2, 1.5 M^2]` (`0.0020` at `-0.01`, `0.3918` at `-1.00`, `0.9945` at `-1.99`, `1.0000` at `-2.00`) and collapses smoothly into the exact Stelle real ghost `-delta(s' - M^2)`. For `eta_N < -2`, complex-conjugate ghost poles enter the physical upper half-plane (UHP). Conversely, any UV-hardening exponent `eta_N > 0` preserves 2-point Stieltjes positivity (`sigma(s') > 0`, `Q^2 G_2(-Q^2) >= 1`, Cauchy reconstruction error `<= 5.84e-70`) but drives the 4-graviton fixed-`t` Regge intercept strictly above 2 (`alpha_max = 2.00 + eta_N`, reaching `2.50` at `eta_N = +0.50` and `3.04` at Fehre `eta_* = +1.04`) and breaks partial-wave unitarity (`max |a_J| = 88.3` at `+0.50`, `1150` at `+1.04`). Thus `eta_N = 0` is the unique fixed-point scaling compatible with both `sigma >= 0` and `alpha <= 2`.
4. **Rebuttal 3 (Anselmi Fakeon, Lee-Wick, and IDG macrocausality vs. microcausality).** Exact finite-width minimum-uncertainty Gaussian wavepacket scattering (`sigma_E * sigma_t = 1/2`, cross-checked against direct `dps = 70` Fourier integration to `4.46e-17`) proves that Fakeon and Lee-Wick acausality does not hide below the Heisenberg uncertainty floor `Delta_t * E ~ 1`. We derive and verify to `3.62e-71` the exact single-scattering Ehrenfest-Wigner centroid advance law `|<t>_out| / sigma_t = 2*sqrt(2*pi) * erfcx(Gamma / (2*sqrt(2)*sigma_E))`, which rises monotonically to `2*sqrt(2*pi) = 5.013257 sigma_t` as `sigma_E / Gamma -> inf`. Even for one scattering event at weak coupling (`gamma = Gamma / M = 0.01..1e-4`), the Wigner/CEMZ resolvability is `|Delta_t_Wigner| * E = 4 / gamma = 400..40,000 >> 1`, the single-packet centroid advances by `4.550 sigma_t`, and `33.7%` of the wavepacket arrives before `-5 sigma_t` (SNR `1.28e6` over the causal `VS_typeII` control, with precursor arrival out to `T_pre = 528.6 / M` at `gamma = 0.01` and `52,860 / M` at `gamma = 1e-4`). In high-energy `t`-channel eikonal scattering (`b in [0.1/M, 50/M]`, `s in [0.5 M^2, 100 M^2]`), zero-aliasing Euler-accelerated Hankel integration (`err <= 5.05e-13`) shows the relative Yukawa advance `2 G_N s K_0(M b)` exceeds the Heisenberg floor out to macroscopic impact parameters `b_macro = 8.36 / M` at `G_N s = 5000` and `17.89 / M` at `G_N s = 1e8` (`8.29 / M` and `17.75 / M` for Lee-Wick; `5.10 / M` and `7.90 / M` for IDG `exp(-Box/M^2)`), while channel-dressed 4-graviton Fakeon and Lee-Wick amplitudes yield net negative wavepacket delays across `b in [5/M, 50/M]`. Positive controls `VS_typeII` and `GR + 1-loop SM` stay strictly causal everywhere (`Delta_t > 0`, `b_macro = 0.00`).
5. **Rebuttal 4 (4D quantum gravity programs master scorecard).** Extending the audit to exact 4D Benincasa-Dowker causal-set nonlocal d'Alembertians (`Box_rho` and Belenchia-Benincasa-Liberati smeared `Box_k`), Loop Quantum Gravity (holonomy polymerization and EPRL spin-foam area gap), and Doubly Special Relativity (`kappa`-Poincare superluminal/subluminal and Magueijo-Smolin) puts 26 models across 9 quantum gravity programs on one unified 6-gate scorecard. Only the two string benchmarks (`VS_typeII` and `VS_heterotic`) pass 6/6 gates. All 24 non-string and IR-EFT models fail at least three gates (`0/24` pass 6/6). For the exact 4D Benincasa-Dowker causal-set symbol `g_4^{BD}(s)`, `dps = 70` evaluation confirms exact IR recovery (`g_4(-Q^2)/(-Q^2) = 0.99999442` at `Q = 1e-3`), exact UV flattening (`g_4 -> -4 / (sqrt(6) l_rho^2) = -1.632993 / l_rho^2`, driving `Q^2 |G_2(-Q^2)| ~ Q^2` and Regge `alpha = 4.00`), negative spectral density on `s >= 10 / l_rho^2`, and a physical-sheet UHP complex mass pole (winding `+1`) at `s_* = (25.38404131 + 3.79522482 i) / l_rho^2` (`|g_4(s_*)| = 6.01e-11` at `dps = 50`).

---

## Baseline controls and certified dual suite

All models share the conventions `8*pi*G_N = 1` and new-physics scale `M = 1` (`lambda_Pl = G_N M^2 = 0.05` unless stated otherwise). The Attack 1 (`R = 10, 12`) zero-truncation 6-curve non-SUSY bounds and Attack 4 non-projective islands were rebuilt and verified in [verify_controls_and_build_suite.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/verify_controls_and_build_suite.py) and archived in [controls_verification.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/controls_verification.json):

- Attack 1 `R = 12` `std` corner: `g0 <= 34.5472`, `a3^2 <= 7.5414`, `f0 in [-4.8508, 4.7703]` (`max_rel_dual_gap_r10 = 1.17e-5`, `max_rel_dual_gap_r12 = 1.67e-5`).
- Attack 4 non-projective `Jmax = 32` bounds: `g4_max = 6.3181` at `lambda_Pl = 0.001` and `246.7343` at `lambda_Pl = 0.05`.
- arXiv:2201.06602 Table 1 1-loop checks: relative errors across `(g4, a3, f0)` are `<= 5.15e-6` for spin `0`, `1/2`, and `1`.
- Positive controls: `VS_typeII` passes all gates with `disp_def = 1.041e-6` and `t = 0` factorization error `1.18e-11`; `1loop_Scalar`, `1loop_QED`, and `1loop_SM_heavy` satisfy weak-EFT unitarity, `t = 0` factorization (`4.00e-12`), and dispersive deficits `4.53e-5`, `3.85e-4`, and `3.60e-3`.

---

## Rebuttal 1. Vertex-dressed Asymptotic Safety and FRG

### Model-independent coupled 2-point plus 4-point obstruction

Suppose an asymptotically safe or FRG gravity amplitude keeps the 2-point graviton propagator `G_2(s)` ghost-free and Stieltjes-positive (for example `G_2(s) = 1/s` or a Kallen-Lehmann continuum `G_2(s) = 1/s + int dmu sigma(mu)/(s - mu + i0+)` with `sigma >= 0`), and attempts to unitarize the on-shell 4-graviton amplitude `M(1^+ 2^- 3^- 4^+) = <23>^4 [14]^4 f(s, u)` through nontrivial 3-point and 4-point vertex form factors `(f_3, f_4(s, t, u))`. Four structural constraints close every exit:

1. **On-shell 3-graviton factorization (`t = 0` residue theorem).** By 4D Poincare and little-group invariance, the on-shell 3-graviton amplitude has zero momentum-dependent form factor. Therefore any Lorentz-invariant unitary 4-graviton amplitude must satisfy `lim_{t -> 0} t * f(s, t) = -1 / s^2` identically for all complex `s`. Any multiplicative pole dressing `f = V(s, t, u) / (s t u)` with `V(s, 0, -s) != 1` breaks factorization directly. Worse, if `V` is UHP-analytic with a physical cut on `s >= m^2` (as in Pawlowski-Reichert cut-dressed vertices), then `Im[Res_{t=0} f] != 0`, which inserts a `1/t` pole into `Im M(s, t)` and makes `Im a_J(s)` diverge logarithmically as `z_max -> 1^-` for every partial wave `J`.
2. **Contact and finite-spin non-softening.** Writing `f(s, u) = 1/(s t u) + f_reg(s, t, u)` preserves `t = 0` factorization, but canceling the fixed-`t` graviton Regge term `-s^2 / t` requires `f_reg(s, t, -s - t) -> +1/(t s^2)` as `s -> inf` at fixed `t < 0`. A function regular at `t = 0` for finite `s` can produce a `1/t` asymptote at `s -> inf` only when the `s -> inf` and `t -> 0` limits fail to commute through an infinite tower of unbounded spins (as in `VS_typeII`). Any finite-spin resonance sum (`J <= 4`) plus smooth contact term retains fixed-`t` or fixed-`u` growth `alpha >= 2` (or `alpha >= 4` for `u`-channel poles) and fails dispersive closure.
3. **Exact `sigma_3`-factorization Spin-2 Negative Partial-Wave Theorem.** The unique single-variable dressing that preserves `V(s, 0, -s) = 1` while softening fixed-`t` growth is `f(s, u) = F(sigma_3) / sigma_3` with `sigma_3 = s t u` and `F(0) = 1`. Because `sigma_3(s) = |t| s (s - |t|)` maps the UHP onto the entire complex plane, any singularity of `F(sigma_3)` off `[0, inf)` induces UHP poles in `s`. If instead `F(sigma_3)` has singularities only on `[M^6, inf)` (for example `F(sigma_3) = (1 - sigma_3 / M^6)^{-nu}` with `0 < nu < 1`), then in the physical `s`-channel `sigma_3 = (s^3 / 4)(1 - z^2)` reaches its maximum at `z = 0`. Above threshold `s_th = (4 M^6)^{1/3} = 1.587401 M^2`, the absorptive part `Im f(s + i0+, z) > 0` is supported strictly on `|z| < z_*(s) = sqrt(1 - 4 M^6 / s^3)`. Throughout the open interval `s in (4^{1/3}, 6^{1/3}) M^2 = (1.587401, 1.817121) M^2`, `z_*(s) < 1/sqrt(3)`, so the spin-2 Legendre polynomial `P_2(z) = (3 z^2 - 1) / 2` is strictly negative on the entire support of `Im f`. Consequently `Im a_2(s) < 0` strictly for every positive-discontinuity `F(sigma_3)`. Arbitrary-precision integration (`dps = 70`) in [rebuttal1_vertex_dressed_as.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal1_vertex_dressed_as.py) confirms `min Im a_2 = -0.295196` and `Im a_2 / Im a_0 = -2.2951` (Figure 1b).
4. **Propagator ghost cancellation by vertex zeros.** Canceling a Stelle ghost pole `1 / (1 - s / m_g^2)` by a 3-point vertex factor `(1 - c_cancel s / m_g^2)` restores pure GR (`alpha = 2`) when `c_cancel = 1` and `d_reg = 0`, leaves a real ghost when `c_cancel != 1`, or re-injects UHP poles (`s = +i / sqrt(d_reg)`) when damped by a rational factor `1 / (1 + d_reg s^2)`.

### Global optimization across six coupled vertex families (48 Modal workers)

We ran both local multi-seed Differential Evolution ([rebuttal1_vertex_dressed_as.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal1_vertex_dressed_as.py)) and a 48-container parallel Modal cloud search (6 families x 8 independent seeds, `maxiter = 35`, `popsize = 10`, `93,850` total evaluations in `196.1 s` wall time via [modal_rebuttal1_deep_de.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/modal_rebuttal1_deep_de.py)). Results are stored in [rebuttal1_vertex_dressed_as.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal1_vertex_dressed_as.json) and plotted in Figure 1 ([fig1_rebuttal1_vertex_dressed_obstruction.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig1_rebuttal1_vertex_dressed_obstruction.png)).

| Coupled `(G_2, f_3, f_4)` Family | Total `nfev` (8 seeds) | Modal `Phi_min` (seed spread) | `pen_uhp` | `pen_regge` | `pen_fact` | `pen_im` | `pen_pw` | `pen_disp` | Primary Failure Mode |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `VS_typeII` (Control) | — | **0.0000** | 0.00 | 0.00 | 0.00 | 0.000 | 0.00 | 0.00 | Pass all gates (`disp_def = 1.04e-6`) |
| `V5_Vertex_Ghost_Cancel_Knorr` | 11,520 | **1.8003** (`1.800..2.337`) | 0.10 | 0.00 | 0.19 | 0.000 | 0.00 | 1.32 | UHP pole + `t = 0` fact. + disp. |
| `V4_Sigma3_fact_preserving` | 14,400 | **6.8629** (`6.863..7.518`) | 0.00 | 0.25 | 0.00 | 0.047 | 3.17 | 0.04 | Spin-2 `Im a_2 < 0` + PW `|a_J| > 1` |
| `V1_KRS_KL_plus_Pade4` | 25,920 | **7.9222** (`7.922..8.194`) | 0.73 | 0.00 | 0.02 | 0.000 | 3.22 | 0.71 | UHP poles + PW `|a_J| > 1` + disp. |
| `V2_DKRS_GR_plus_tanh_vertex` | 11,800 | **8.5701** (`8.570..9.181`) | 0.09 | 0.00 | 0.29 | 0.000 | 3.46 | 0.99 | `tanh` UHP poles + fact. + PW + disp. |
| `V3_PR_UHP_analytic_cut_vertex` | 10,050 | **9.2003** (`9.200..9.232`) | 0.00 | 0.25 | 1.30 | 0.000 | 3.17 | 0.00 | Broken `t = 0` fact. + IR `Im a_0` div. + PW |
| `V6_Finite_Spin_Res_plus_FRG` | 20,160 | **11.0979** (`11.098..13.925`) | 0.00 | 2.04 | 0.00 | 0.012 | 4.02 | 0.95 | Finite-spin Regge `alpha >= 4` + PW + disp. |

A dedicated check on pole-only `V3b_PR_pole_only_g0_0` (`g0 = 0`, `nu = 0.35`) isolates the factorization obstruction cleanly: it passes Gate (ii) UHP analyticity and Regge (`alpha_max = 1.30 < 2`), yet fails `t = 0` factorization (`max_rel_err = 0.966`, imaginary residue `0.610`) and exhibits a `2.36x` logarithmic divergence in `Im a_0(s = 4.5; z_max)` between `z_max = 0.95` and `0.9999`. No vertex-dressed survival pocket exists across the tested space (`Phi_min = 1.8003 > 0`).

---

## Rebuttal 2. Anomalous-dimension UV fixed points (`eta_N in [-2.0, +0.5]` and `+1.04`)

We test nonperturbative UV fixed points with graviton propagator scaling `G_2(-Q^2) ~ (Q^2)^{-1 + eta_N / 2}` for Euclidean `Q^2 = -s > 0`. In this Reuter AS convention, `eta_N = 0` is canonical GR (`Q^{-2}`), `eta_N = -2` is the AS non-Gaussian fixed point (`G(k) = g_* / k^2`, so `G_2 ~ Q^{-4}`), and `eta_N > 0` corresponds to slower-than-GR UV decay (matching the Fehre-Litim-Pawlowski-Reichert FRG spectral propagator at `eta_* = +1.04`).

### Generalized Anomalous-Dimension Stieltjes-Herglotz Theorem

Let `G_2(s)` be analytic in `C \ [0, inf)` with massless graviton pole `+1/s`, spectral density `sigma(s') = -(1/pi) Im G_2(s' + i0+)`, and polynomial UV scaling `G_2(-Q^2) ~ C (Q^2)^{-1 + eta_N / 2}` (`C > 0`). For all `eta_N < 2`, `G_2(-Q^2) -> 0` and the unsubtracted Kallen-Lehmann integral converges:

$$Q^2 G_2(-Q^2) = 1 + \int_{0^+}^{\infty} \frac{Q^2}{Q^2 + s'}\,\sigma(s')\,ds'.$$

This identity splits the parameter line cleanly at `eta_N = 0` (model-independent theorem, verified to `dps = 70` in [rebuttal2_anomalous_dim.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal2_anomalous_dim.py) and archived in [rebuttal2_anomalous_dim.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal2_anomalous_dim.json), plotted in Figure 2 [fig2_rebuttal2_anomalous_dim_theorem.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig2_rebuttal2_anomalous_dim_theorem.png)):

1. **UV softening (`eta_N < 0`).** Since `Q^2 G_2(-Q^2) ~ (Q^2)^{eta_N / 2} -> 0`, taking `Q^2 -> inf` forces the exact Oehme-Zimmermann superconvergence sum rule `int_{0+}^{inf} sigma(s') ds' = -1`. Consequently the total negative spectral weight satisfies `int_{sigma < 0} |sigma(s')| ds' >= 1` for every `eta_N < 0`. On both Model A (`G_2(s) = [s (1 - s/M^2)^{-eta_N/2}]^{-1}`) and additive RG Model B (`G_2(s) = [s (1 + (-s/M^2)^{-eta_N/2})]^{-1}`), `dps = 70` quadrature verifies `int sigma = -1` to error `<= 1.30e-68` across every `eta_N in (-2, 0)`. As `eta_N -> -2+`, the continuous negative ghost cut concentrates monotonically onto `s' = M^2` (`frac([M^2, 1.5 M^2]) = 0.0020` at `-0.01`, `0.3918` at `-1.00`, `0.9435` at `-1.90`, `0.9945` at `-1.99`) and collapses smoothly into the exact Stelle real ghost `-delta(s' - M^2)` at `eta_N = -2`. For `eta_N < -2` (`-2.20`, `-2.50`), Model B injects a complex-conjugate ghost pole directly into the physical UHP.
2. **UV hardening (`eta_N > 0`).** Model A gives strictly positive spectral density `sigma(s') = +sin(pi eta_N / 2) / [pi s' (s'/M^2 - 1)^{-eta_N / 2}] > 0` and satisfies exact Stieltjes Cauchy reconstruction at `Q^2 = 10 M^2` to error `<= 5.84e-70` with `Q^2 G_2(-Q^2) >= 1` (`10.0` at `eta_N = +0.50`, `120.2` at `eta_N = +1.04`). Thus `eta_N > 0` escapes the 2-point Stieltjes obstruction. However, in 4-graviton scattering, `s G_2(s) ~ s^{+eta_N / 2}` pushes the fixed-`t` Regge intercept strictly above 2 (`alpha_max = 2.00 + eta_N`), violates partial-wave unitarity (`max |a_J| = 27.1` at `+0.25`, `88.3` at `+0.50`, `1150` at `+1.04`), and breaks twice-subtracted dispersion (`disp_def = 1.23..1.98`).
3. **Unique knife-edge (`eta_N = 0`).** Only canonical scaling `eta_N = 0` avoids both `int sigma = -1` (ghost spectral norm) and `alpha > 2` (super-Regge blowup).

| `eta_N` | `Q^2 G_2(-10^4)` | `int sigma` (Model A, `dps=70`) | Ghost frac. in `[1, 1.5] M^2` | 4g `alpha_max` | `min Im a_2^{prop}` | `max |a_J|` (UV) | `min delta_Shap` | `t = 0` fact. err | Status |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `-2.00` | `1.00e-4` | `-1.0` (`-delta`) | `1.0000` | `0.00` | `-5.03e-8` | `0.198` | `-1.28e-2` | `1.19` | FAIL (Stelle ghost + Shapiro < 0) |
| `-1.50` | `1.00e-3` | `-1.0` (`err 9e-72`) | `0.6971` | `0.50` | `-4.96e-3` | `0.214` | `-4.09e-2` | `1.22` | FAIL (Ghost cut + Shapiro < 0) |
| `-1.00` | `1.00e-2` | `-1.0` (`err 0`) | `0.3918` | `1.00` | `-5.89e-2` | `0.233` | `+2.88e-8` | `1.09` | FAIL (Ghost cut + fact. + disp.) |
| `-0.50` | `1.00e-1` | `-1.0` (`err 9e-72`) | `0.1492` | `1.50` | `-3.50e-1` | `0.803` | `+0.606` | `0.81` | FAIL (Ghost cut `Im=-0.35`) |
| `-0.25` | `3.16e-1` | `-1.0` (`err 0`) | `0.0624` | `1.75` | `-5.50e-1` | `2.58` | `+1.67` | `0.53` | FAIL (Ghost cut `Im=-0.55`, PW) |
| `0.00` | `1.00` | `0.0` | `0.0000` | `2.00` | `+8.33e-10` | `8.33` | `+3.82` | `4.00e-12` | Knife-edge (needs infinite spin) |
| `+0.25` | `3.16` | `+inf` (`sigma > 0`) | `0.0000` | `2.25` | `+8.36e-10` | `27.1` | `+7.45` | `0.95` | FAIL (Super-Regge `alpha = 2.25`) |
| `+0.50` | `10.0` | `+inf` (`sigma > 0`) | `0.0000` | `2.50` | `+8.37e-10` | `88.3` | `+12.0` | `2.62` | FAIL (Super-Regge `alpha = 2.50`) |
| `+1.04` | `120.2` | `+inf` (`sigma > 0`) | `0.0000` | `3.04` | `+8.39e-10` | `1150` | `-7.09` | `11.6` | FAIL (Fehre scaling, `alpha = 3.04`) |

At `eta_N = -0.25`, `disp_def` dips to `0.011` only because the UHP-analytic cut `(1 - s/M^2)^{-0.125}` obeys a dispersion relation with a negative spectral density (`min Im a_2^{prop} = -0.550`) and a shifted `t = 0` residue (`fact_err = 0.531`).

---

## Rebuttal 3. Anselmi Fakeon, Lee-Wick, and IDG macrocausality audit

Proponents of Fakeon and Lee-Wick quadratic gravity argue that microcausality violations remain confined to `b ~ 1/M` and stay hidden below the Heisenberg uncertainty floor `|Delta_t| * E ~ 1`. We test this claim directly in [rebuttal3_fakeon_macrocausality.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal3_fakeon_macrocausality.py) (data in [rebuttal3_fakeon_macrocausality.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal3_fakeon_macrocausality.json), Figure 3 [fig3_rebuttal3_fakeon_lw_wavepacket_causality.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig3_rebuttal3_fakeon_lw_wavepacket_causality.png)) across three independent diagnostics.

### Exact single-wavepacket Ehrenfest-Wigner centroid theorem

Consider a normalized minimum-uncertainty Gaussian wavepacket (`sigma_E * sigma_t = 1/2`) centered at `E_0 = M` scattering through the exact unitary 1-loop matter-dressed Fakeon or Lee-Wick spin-2 partial wave `S_Merlin(E) = (E - M + i Gamma / 2) / (E - M - i Gamma / 2)` (with matter width `Gamma = gamma M`, `|S_Merlin(E)| = 1`). Pointwise Fourier integration at `dps = 70` matches our overflow-safe analytic `erfc` waveform to `4.46e-17`. By Ehrenfest's identity, the exact outgoing centroid time advance is:

$$\frac{|\langle t \rangle_{\mathrm{out}}|}{\sigma_t} = 2\sqrt{2\pi}\,\operatorname{erfcx}\!\left(\frac{\Gamma}{2\sqrt{2}\,\sigma_E}\right) \xrightarrow{\sigma_E / \Gamma \to \infty} 2\sqrt{2\pi} = 5.01325655\dots$$

Direct `dps = 70` quadrature confirms this identity to `3.62e-71`. The Heisenberg uncertainty principle does not mask the advance even for a single wavepacket: `|<t>_out| / sigma_t` exceeds `1.0` for all `sigma_E > 0.28 Gamma` and climbs to `5.013 sigma_t` (Figure 3b). Because the impulse response `K_Merlin(t) = delta(t) - Gamma exp(+Gamma t / 2) theta(-t)` is strictly anti-causal, a short pulse still narrow in energy relative to `M` (`sigma_E = min(0.10 M, 4 Gamma)`) produces a macroscopic pre-arrival precursor tail (Figure 3a):

| Coupling `gamma = Gamma / M` | CEMZ `|Delta_t_Wigner| * E = 4 / gamma` | Single-packet `|<t>| / sigma_t` | `P(t < -5 sigma_t)` Fakeon/LW | `P(t < -5 sigma_t)` Causal VS | Precursor SNR | Precursor Reach `T_pre` (`1e-3` peak) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.50` | `8.0` | `1.417` | `9.79e-4` | `3.89e-8` | `3.44e3` | `28.7 / M` (`5.7 sigma_t`) |
| `0.25` | `16.0` | `2.314` | `2.62e-2` | `1.12e-7` | `9.20e4` | `42.7 / M` (`8.5 sigma_t`) |
| `0.10` | `40.0` | `3.505` | `2.32e-1` | `1.95e-7` | `8.28e5` | `81.8 / M` (`16.4 sigma_t`) |
| `0.05` | `80.0` | `4.151` | `3.70e-1` | `2.34e-7` | `1.32e6` | `133.9 / M` (`26.8 sigma_t`) |
| `0.01` | `400.0` | `4.550` | `3.37e-1` | `2.41e-7` | `1.28e6` | `528.6 / M` (`42.3 sigma_t`) |
| `1e-3` | `4,000` | `4.550` | `3.37e-1` | `2.41e-7` | `1.28e6` | `5,286 / M` (`42.3 sigma_t`) |
| `1e-4` | `40,000` | `4.550` | `3.37e-1` | `2.41e-7` | `1.28e6` | `52,860 / M` (`42.3 sigma_t`) |

For Anselmi's tree-level principal-value prescription (`0.5 (G_ret + G_adv)`), `50%` of the response lies strictly at `t < 0`. For nonlocal IDG `exp(-Box / M^2)`, the pulse broadens symmetrically to `sqrt(sigma_t^2 + 1/M^2)`, leaking acausally outside the lightcone.

### Impact-parameter eikonal reach across `b in [0.1/M, 50/M]` and `s in [0.5 M^2, 100 M^2]`

We evaluated both factorization-preserving `t`-channel exchange (using exact analytic `K_0`, `Re K_0(b sqrt(1 + i gamma))`, `E_1(b^2/4)`, and zero-aligned Euler-accelerated Hankel integration verified against `-K_0(b)` to `5.05e-13` at `b = 2` and `5.00e-13` at `b = 10`) and full channel-dressed 4-graviton models:

- **Factorization-preserving `t`-channel exchange.** Adding the universal IR GR log keeps the net `t`-channel phase positive (`min_dt = +0.6223`), so pure `t`-channel spin-2 exchange produces a *relative* time advance `Delta_delta(b, s) = -2 G_N s K_0(M b)` against GR rather than a net negative total delay. At high energy `G_N s >> 1`, this relative advance exceeds the Heisenberg floor `|Delta_delta| >= 1` out to macroscopic impact parameters `b_macro >> 1/M` (Figure 3c): at `s = 100` (`G_N s = 5`), `b_macro = 2.11 / M` (Fakeon PV), `2.05 / M` (Lee-Wick, IDG `exp(-Box)`), and `1.92 / M` (1-loop Fakeon); at `G_N s = 5000`, `b_macro = 8.36 / M` (Fakeon PV), `8.29 / M` (Lee-Wick), `5.10 / M` (IDG `exp(-Box)`); at `G_N s = 1e8`, `b_macro = 17.89 / M` (Fakeon PV), `17.75 / M` (Lee-Wick), `7.90 / M` (IDG `exp(-Box)`). Both positive controls (`VS_typeII` and `GR + 1-loop SM`) have strictly positive wavepacket delay everywhere (`min_dt = +0.6223`, `b_macro = 0.00`).
- **Full channel-dressed 4-graviton models (Front 3 catalog).** Because `d(s) d(u)` changes sign above `s = M^2`, both `Fakeon_4g_dressed` and `LeeWick_4g_dressed` yield negative eikonal phases across `100%` of the macroscopic `b >= 5/M, s >= 2 M^2` grid (`min_delta_macro = -3.225`, `min_dt_wp_macro = -2.264e3`), `Fakeon_1loop_QG_4g` gives `100%` negative macroscopic phase (`-0.6301`), and `IDG_Tomboulis_4g` gives `46%` negative macroscopic phase (`-3.97e-4`).

---

## Rebuttal 4. 4D quantum gravity programs master scorecard

### Exact 4D Causal-Set Benincasa-Dowker d'Alembertian (`dps = 70`)

In 4D Minkowski spacetime with sprinkling scale `l_rho`, the continuum-averaged Benincasa-Dowker causal-set d'Alembertian with exact layer weights `(1, -9, 16, -8)` and Alexandrov diamond volume `V_4(tau) = (pi / 24) tau^4` has exact momentum-space symbol:

$$g_4^{\mathrm{BD}}(s) = \frac{4}{\sqrt{6}\,l_\rho^2}\left[-1 + \frac{4\pi}{\sqrt{-s}\,l_\rho^2} \int_0^\infty d\tau\,\tau^2 K_1\!\left(\tau\sqrt{-s}\right) e^{-V_4/l_\rho^4}\left(1 - 9\frac{V_4}{l_\rho^4} + 8\frac{V_4^2}{l_\rho^8} - \frac{4}{3}\frac{V_4^3}{l_\rho^{12}}\right)\right].$$

Audited in [rebuttal4_master_scorecard.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal4_master_scorecard.py) and stored in [rebuttal4_master_scorecard.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal4_master_scorecard.json), `g_4^{BD}(s)` exhibits three exact obstructions:

1. **IR recovery and UV plateau.** At `Q = 10^{-3} / l_rho`, `g_4(-Q^2) / (-Q^2) = 0.99999442` (`dps = 70`). At UV `Q^2 = 10^4 / l_rho^2`, `g_4` flattens to `-4 / (sqrt(6) l_rho^2) = -1.632993 / l_rho^2` (`rel_err = 2.51e-7` via exact Mellin asymptotics), so `G_2^{BD}(-Q^2) = 1 / g_4(-Q^2)` approaches a constant (`Q^2 |G_2(-Q^2)| ~ Q^2`, Figure 4b) and drives 4-graviton Regge growth to `alpha = 4.00`.
2. **Physical-sheet UHP complex mass pole.** Argument-principle integration over `[-35, 35] x [0.05, 35]` yields winding number `+1`, pinpointing an exact UHP zero of `g_4^{BD}(s)` (a complex-mass pole of `G_2^{BD}(s)`) at `s_* = (25.38404131 + 3.79522482 i) / l_rho^2` (`|g_4^{BD}(s_*)| = 6.01e-11` at `dps = 50`). For the Belenchia-Benincasa-Liberati mesoscopically smeared kernel (`l_k = 2 l_rho`), the pole scales to `s_* = 6.34601033 + 0.94880620 i`.
3. **Negative spectral density on the real axis.** Along `s > 0`, `Im G_2^{BD}(s + i0+)` changes sign from negative (`-0.482` at `s = 1`) to positive (`+0.0162` at `s = 10`, `+0.281` at `s = 20`), giving negative spectral density `sigma(s') < 0`.

### Loop Quantum Gravity and Doubly Special Relativity

- **LQG holonomy polymerization (`G_2^{-1}(s) = -sin^2(mu_0 sqrt(-s)) / mu_0^2`).** Breaks Lorentz invariance in canonical spatial polymerization (`v_g = cos(mu_0 p)`, Figure 4c); its covariant continuation exhibits an infinite tower of real spacelike tachyon/ghost poles at `Q = n pi / mu_0` and essential `sinh^2` blowup at infinity.
- **LQG covariant EPRL/FK spin-foam (`gamma_BI = 0.2375`, area gap `Delta_A = 5.17 l_Pl^2`).** Recovers classical GR (`1 / (s t u)`) in the semiclassical limit without an infinite Reggeized higher-spin tower, leaving `alpha = 2.00` un-unitarized and violating Front 3 Part B's Farkas-certified pure-gravity black hole entropy ceiling (`M_new <= 0.6016 M_Pl_std`).
- **DSR `kappa`-Poincare and Magueijo-Smolin.** Superluminal `kappa`-Poincare (`v_g = 1 + p / kappa > 1`) violates CEMZ macrocausality (`|Delta_t_adv| * E = L E^2 / kappa >> 1`) and linear Lorentz crossing `s + t + u = 0`. Subluminal `kappa`-Poincare (`v_g = 1 - p / kappa`) and Magueijo-Smolin (`s_tilde = s / (1 - E/kappa)^2`, pole singularity at `E = kappa`) avoid superluminal advance but break linear Lorentz crossing, complex-plane analyticity, and fixed-`t` dispersion (`disp_def >= 1.00`).

### Complete 26-model 6-gate master scorecard

All 26 models are evaluated on identical quantitative criteria in [rebuttal4_master_scorecard.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal4_master_scorecard.json) and displayed in Figure 4 ([fig4_rebuttal4_4d_qg_master_scorecard.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig4_rebuttal4_4d_qg_master_scorecard.png)):

| Quantum Gravity Program / Model | G1 EFT | G2 Anal./Cross./Regge | G3 4D Unit./Fact. | G4 Disp. | G5 CEMZ | G6 BH Ent. | Score | `alpha_max` | `disp_def` | CEMZ `|dt|E` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | ---: | ---: | ---: |
| **String Theory (Type II)** | PASS | PASS | PASS | PASS | PASS | PASS | **6/6** | `1.50` | `1.04e-6` | `0.0` |
| **String Theory (Heterotic)** | PASS | PASS | PASS | PASS | PASS | PASS | **6/6** | `1.50` | `2.12e-5` | `0.0` |
| `GR + 1-Loop SM (IR EFT)` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `1.99` | `3.60e-3` | `0.0` |
| `Pure-GR BH Self-Completion` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `2.00` | `1.00` | `0.0` |
| `AS: Vertex-Dressed KRS+Pade4` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `0.00` | `1.09` | `8.0` |
| `AS: Vertex-Dressed DKRS tanh` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `0.00` | `1.20` | `12.0` |
| `AS: Pawlowski-Reichert Cut Vertex` | PASS | PASS | FAIL | FAIL | FAIL | FAIL | 2/6 | `1.30` | `0.659` | `5.0` |
| `AS: Sigma3 Fact.-Preserving` | PASS | PASS | FAIL | FAIL | PASS | FAIL | 3/6 | `1.20` | `1.00` | `0.0` |
| `AS: Vertex Ghost-Cancel (Knorr)` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `0.00` | `1.13` | `10.0` |
| `AS: Finite-Spin Resonances+FRG` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `4.00` | `0.996` | `0.0` |
| `AS: Platania-Wetterich FRG` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `2.00` | `0.863` | `6.0` |
| `AS: Fehre et al. D3 FRG` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `2.59` | `0.993` | `0.0` |
| `AS Fixed Point (eta_N = -2)` | PASS | PASS | FAIL | FAIL | FAIL | FAIL | 2/6 | `0.00` | `0.877` | `16.0` |
| `AS Fixed Point (eta_N = -1)` | PASS | PASS | FAIL | FAIL | FAIL | FAIL | 2/6 | `1.00` | `0.750` | `8.0` |
| `UV Fixed Point (eta_N = +0.5)` | FAIL | FAIL | FAIL | FAIL | PASS | FAIL | 1/6 | `2.50` | `1.49` | `0.0` |
| `Quadratic Gravity: Anselmi Fakeon` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `2.00` | `1.06` | `16.0` |
| `Quadratic Gravity: Lee-Wick` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `0.00` | `1.06` | `16.0` |
| `Nonlocal IDG: exp(-Box^2/M^4)` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `inf` | `1.06` | `27.1` |
| `Nonlocal IDG: Tomboulis-Kuzmin` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `inf` | `1.00` | `23.5` |
| `Causal-Set: BD4 Nonlocal Box_rho` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `4.00` | `0.691` | `12.0` |
| `Causal-Set: BBL Smeared Box_k` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `4.00` | `0.218` | `12.0` |
| `LQG: Polymer Holonomy` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `inf` | `0.822` | `20.0` |
| `LQG: Spin-Foam EPRL (Area Gap)` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `2.00` | `1.00` | `0.0` |
| `DSR: kappa-Poincare (Superlum.)` | PASS | FAIL | FAIL | FAIL | FAIL | FAIL | 1/6 | `0.99` | `1.06` | `100.0` |
| `DSR: kappa-Poincare (Sublum.)` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `1.01` | `1.12` | `0.0` |
| `DSR: Magueijo-Smolin` | PASS | FAIL | FAIL | FAIL | PASS | FAIL | 2/6 | `4.04` | `1.00` | `0.0` |

### Scope boundary between theorems and ansatz tests

- **Model-independent theorems.** (1) The Generalized Anomalous-Dimension Stieltjes-Herglotz Theorem (`int sigma = -1` for every UHP-analytic `eta_N < 0` propagator with canonical graviton pole `+1/s`); (2) on-shell `t = 0` three-graviton factorization (`lim_{t->0} t f(s, t) = -1/s^2`); (3) the `sigma_3`-factorization Spin-2 Negative Partial-Wave Theorem (`Im a_2(s) < 0` on `s in (4^{1/3}, 6^{1/3}) M^2` for any positive-cut `F(sigma_3) / sigma_3`); (4) the single-wavepacket Ehrenfest-Wigner centroid advance law (`|<t>_out| / sigma_t = 2 sqrt(2 pi) erfcx(Gamma / (2 sqrt(2) sigma_E)) -> 5.013 sigma_t`) for any unitary Merlin/1-loop Fakeon pole `S(E) = (E - M + i Gamma/2)/(E - M - i Gamma/2)`.
- **Ansatz-specific numeric certificates.** (1) The global coupled-vertex DE bound `Phi_min = 1.8003` over the six explicit `(G_2, f_3, f_4)` families (`V1`–`V6`); (2) the specific LQG/DSR covariant propagator proxies (whose canonical non-covariant formulations already violate Lorentz crossing in Gate 2); (3) the 4D Benincasa-Dowker pole location `s_* = (25.3840 + 3.7952 i) / l_rho^2` (exact for the standard 4-layer Benincasa-Dowker operator).

---

## Reproducibility and artifact manifest

- **Git branch and code:** `explore/moonshot4-deep-qg-scorecard` branched from local commit `f37fad0`. All scripts live in `exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/`:
  - [common_m4.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/common_m4.py)
  - [verify_controls_and_build_suite.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/verify_controls_and_build_suite.py)
  - [rebuttal1_vertex_dressed_as.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal1_vertex_dressed_as.py) and [modal_rebuttal1_deep_de.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/modal_rebuttal1_deep_de.py)
  - [rebuttal2_anomalous_dim.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal2_anomalous_dim.py)
  - [rebuttal3_fakeon_macrocausality.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal3_fakeon_macrocausality.py)
  - [rebuttal4_master_scorecard.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/rebuttal4_master_scorecard.py)
  - [make_m4_figures.py](file:///Users/ricfulop/.gemini/antigravity-cli/worktrees/06931874-29b1-490a-a736-a1e6bc507d2d/subagent-Moonshot-4-Deep-QG-Causality-Scorecard-Researcher-self-161c3ea6/exploratory/nonstring_4d_graviton/moonshot4_deep_qg_scorecard/make_m4_figures.py)
- **Zero-NaN JSON artifacts and audit trail in `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/`:**
  - [controls_verification.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/controls_verification.json)
  - [rebuttal1_vertex_dressed_as.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal1_vertex_dressed_as.json)
  - [rebuttal2_anomalous_dim.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal2_anomalous_dim.json)
  - [rebuttal3_fakeon_macrocausality.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal3_fakeon_macrocausality.json)
  - [rebuttal4_master_scorecard.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/rebuttal4_master_scorecard.json)
  - [figures_font_audit.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures_font_audit.json)
  - [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/decisions.tsv)
- **300-dpi Arial-only figures (PNG, PDF, SVG, verified via `/opt/homebrew/bin/pdffonts` with only `ArialMT` and `Arial-BoldMT`):**
  - [fig1_rebuttal1_vertex_dressed_obstruction.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig1_rebuttal1_vertex_dressed_obstruction.png)
  - [fig2_rebuttal2_anomalous_dim_theorem.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig2_rebuttal2_anomalous_dim_theorem.png)
  - [fig3_rebuttal3_fakeon_lw_wavepacket_causality.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig3_rebuttal3_fakeon_lw_wavepacket_causality.png)
  - [fig4_rebuttal4_4d_qg_master_scorecard.png](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot4-deep-qg-scorecard-2026-12-01/figures/fig4_rebuttal4_4d_qg_master_scorecard.png)
