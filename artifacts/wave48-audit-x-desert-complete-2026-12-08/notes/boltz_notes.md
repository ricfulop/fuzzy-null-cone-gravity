# W48-XDESERT probe P2: independent Boltzmann networks (`boltz.py`)

Scope: this re-integrates the two leptogenesis options of W47-DESERT-COMPLETE (Pillar C2) from
the literature, at W47's own benchmark points, in two normalisation variants. It is a check of
one Boltzmann computation, not a statement about the wider model, and certainly not a proof of
full quantum-gravity consistency.

`W47` below means `exploratory/wave47_desert_complete_stability_unification_neutrinos/`.
`boltz.py` imports nothing from that lane. W47 code was run only in an isolated child process
(`python3 -I -B`, cwd = W47 lane) to get reference numbers.

## 1. Equations

Notation: z = M_1/T, Y = n/s, H(M_1) = sqrt(pi^2 g*/90) M_1^2 / M_P (reduced M_P = 2.43536e18 GeV,
BDP Eq. 3), s = (2 pi^2/45) g* T^3, g* = 171.75 (W47 bath). Maxwell-Boltzmann equilibrium:
Y_eq(z) = (45 g / (4 pi^4 g*)) z^2 K_2(z), so Y_eq(0) = 45 g / (2 pi^4 g*).
Final eta_B = (s_0/n_gamma_0) (28/79) Y_{B-L}, with s_0/n_gamma_0 = pi^4 g*S0 / (45 zeta(3)) = 7.0395
and 28/79 from Dick et al. hep-ph/9907562 Eq. 2 (BDP Eq. 10).

### Option N1 (Dirac leptogenesis, heavy doublets Phi_1, Phi_2)

- Width per doublet component: Gamma = M_1 (y_nu1^2 + 3 y_u1^2)/(16 pi); K = Gamma/H(M_1);
  B_nu = y_nu1^2/(y_nu1^2 + 3 y_u1^2).
- CP asymmetry, normalised to Gamma(Phi_1) + Gamma(Phi_1-bar) (Dick et al. Eq. 8):
  eps_nu = (3/(8 pi)) y_nu1 y_nu2 y_u1 y_u2 sin(delta) / (y_nu1^2 + 3 y_u1^2) * M_1^2/(M_2^2 - M_1^2),
  eps_u = -eps_nu. Derivation: |A|^2 - |A-bar|^2 = -4 Im(c_0* c_1) Im(L), where the absorptive part of
  the Phi_1 -> Phi_2 self-energy is Im Pi_21 = N_c y_u1 y_u2* M_1^2/(16 pi). That normalisation is
  fixed by the optical theorem, Im Pi_11 = M Gamma. The nu loop is real and cancels.
  Murayama-Pierce hep-ph/0206177 Eq. 5 has the same structure but normalised to Gamma(Phi_1)
  alone, which is twice this value.
- Network, with Y_Sigma = Y_Phi + Y_Phi-bar (g = 4) and Y_Delta = Y_nuR - Y_nuR-bar:
  - dY_Sigma/dz = -D (Y_Sigma - Y_Sigma^eq) - (2 gamma_A/(sHz)) [(Y_Sigma/Y_Sigma^eq)^2 - 1], with
    D = K z K_1/K_2 (BDP Eq. 18).
  - dY_Delta/dz = eps_nu D (Y_Sigma - Y_Sigma^eq) - (W_ID + W_22) Y_Delta.
  - W_ID = (1/2) B_nu D (Y_Sigma^eq / Y_1w) (1 + 1/2) (BDP Eqs. 19, 22 for a Weyl nu_R of g = 1).
    The extra 1/2 is the lepton-doublet back-reaction, with Delta_L = -Delta_nu and g_L = 2.
  - dY_nu/dz = B_nu D (Y_Sigma - Y_Sigma^eq Y_nu/Y_nu^eq) + 2 (gamma_22/(sHz)) (1 - Y_nu/Y_nu^eq).
    Here Y_nu^eq = 2 Y_1w covers the single coupled nu_R flavour.
- Delta N_eff = (Y_nu/Y_nu^eq) (10.75/g*)^(4/3) per flavour (as in Murayama-Pierce, p. 3).
- Gauge annihilation: gamma_A/M^4 = (1/(64 pi^4 z)) Int_4^inf dx sigma_hat(x) sqrt(x) K_1(z sqrt x).
  This is the standard reaction density (BDP App. B conventions).
  - For W W, B B and W B I use the colour factorisation Sum|M|^2 = [S_sym + S_anti (t-u)^2/s^2] * F_sQED.
    It reproduces the squark result 7/48 + 3(u-t)^2/(16 s^2) for SU(3) triplets. For the doublet,
    S_sym(WW) = 3/8 g2^4, S_anti(WW) = 3/4 g2^4, S(BB) = gY^4/8 and S(WB) = 3/8 g2^2 gY^2.
    F_sQED = 8 B(t,u) is integrated analytically.
  - Fermion and Higgs pairs go through the s-channel: beta^3 [g2^4 (3/4) N_D + gY^4 (1/2) Sum Y^2]/(12 pi),
    with N_D = 24.5 and Sum Y^2 = 12.25 for SM + H + 2Q + 2D.
  - Threshold check: Sum_init sigma v = (3 g2^4 + 6 g2^2 gY^2 + gY^4)/(64 pi M^2). This matches the
    scalar-doublet s-wave of Cirelli-Fornengo-Strumia hep-ph/0512090, and scalar QED gives
    2 pi alpha^2/m^2 by the same route.
- 2 -> 2 (L nu_R <-> Q u_R and its two crossings): the contact limit gives gamma = 15 y_nu^2 y_u^2 T^8/(pi^5 M^4).
  It is interpolated to the high-T limit (9/64) y_nu^2 y_u^2 T^4/pi^5. The term is negligible:
  switching it off changes eta by 1.2e-4.
- eta_B is exactly linear in sin(delta), because eps enters only the source term. One solve
  therefore serves the whole brentq root on [0.01, 0.99].

### Option N2 (thermal N_1, Casas-Ibarra)

- Casas-Ibarra parametrisation (hep-ph/0103065; Davidson-Ibarra hep-ph/0202239 Eq. 15 up to transposition):
  Y = (i/v) U* sqrt(m) R sqrt(M), with v = 246.22/sqrt 2, R = R13(z13) R12(z12) and z12 = 0.35 + i z12_im.
  Then m_nu = -v^2 Y M^-1 Y^T = U* m U^dag.
- eps_1 = (1/(8 pi (Y^dag Y)_11)) Sum_j Im[(Y^dag Y)_1j^2] f(M_j^2/M_1^2), with
  f(x) = sqrt(x)[1 + 1/(1-x) - (1+x) ln((1+x)/x)] (Covi-Roulet-Vissani hep-ph/9605319).
  For x >> 1 this tends to -3/(16 pi) Sum Im(...) M_1/M_j, the non-SUSY half of Davidson-Ibarra
  Eq. 14 in the same sign convention.
- Gamma_N1 = (Y^dag Y)_11 M_1/(8 pi) (BDP Eq. 17); K_1 = Gamma/H(M_1).
- BDP Eqs. 1-2, 12-13: dY_N/dz = -D (Y_N - Y_eq); dY_{B-L}/dz = -eps_1 D (Y_N - Y_eq) - W Y_{B-L},
  with W = W_ID + Delta W.
  - W_ID = (1/4) K z^3 K_1(z) (BDP Eq. 21). I checked this against BDP: it equals
    (1/2) D N_eq/N_l^eq (Eq. 22) with g_N = g_l = 2 (Eq. 20). It does not depend on normalisation.
  - Delta W = (omega/z^2)(M_1/10^10 GeV)(m-bar/eV)^2, with m-bar^2 = Sum m_i^2 (BDP Eq. 130, p. 3).
    The coefficient is omega = 9 sqrt5 M_Pl 10^-8 GeV^3/(4 pi^(9/2) g_l sqrt(g*) v^4) (BDP Eq. 131).
    It evaluates to 0.1874 at g* = 106.75 and 0.1477 at g* = 171.75.
- Unflavoured, with zero initial N_1 abundance at z = 0.1, both as W47 declares (pillar_c2.py:562).

## 2. W47 normalisation factors

"Ratio" is eta (or Delta N_eff) with that single W47 factor switched into the standard network,
divided by the standard value, at W47's benchmark. It comes from the `w47_factors` override and the
`single_factor_attribution_ratio_to_standard` block in `selftest()`.

| # | W47 factor | W47 line | Literature value | Verdict | Effect at benchmark |
|---|---|---|---|---|---|
| 1 | N1 `Y_sig_0 = 45/(pi^4 g*)`, comment "4 real dof" | pillar_c2.py:109 (also `Y_1weyl = Y_sig_0/4`, :110) | MB g = 4: 90/(pi^4 g*); one Weyl: 45/(2 pi^4 g*) | **REFUTED**, factor 1/2 (Y_1weyl is also halved, so W_ID, a ratio, is unaffected) | eta x0.464, not 0.5, because the absolute gamma_A becomes twice as strong relative to the halved Y; Delta N_eff x1.000 |
| 2 | N1 source `0.5*eps_nu*D*(Ysig - yeq)` | pillar_c2.py:132 (eps at :101-106) | eps_nu at :101-106 is normalised to Gamma + Gamma-bar (derivation in Sec. 1), so the source is eps_nu D (Y_Sigma - Y_eq) | **REFUTED**, factor 1/2 (moderate confidence: it rests on the eps normalisation derived above) | eta x0.500 |
| 3 | N1 `W_ID = 0.5*Bnu*D*(yeq/Y_1weyl)*1.5` | pillar_c2.py:127 | (1/2) B_nu D Y_Sigma^eq/Y_nu^eq x (1 + g_nu/g_L) = x1.5 for Delta_L = -Delta_nu | **CONFIRMED** (spectator redistribution neglected, as in W47) | none (same in both variants) |
| 4 | N1 nu_R thermalisation against 3 flavours, `Y_3nuR_eq = 6*Y_1weyl`, Delta N_eff = f x 3 (10.75/g*)^(4/3) | pillar_c2.py:111, 136, 155, 157 | Only the flavour coupled by y_nu1 is produced: Y_nu^eq = 2 Y_1w, Delta N_eff = f_1 (10.75/g*)^(4/3) | **REFUTED**. W47's Delta N_eff = 0.0266 exceeds the one-flavour full-thermal cap of 0.0249 | Delta N_eff x1.456; eta x1.000 |
| 5 | N1 sigma_hat coefficients (9 g2^4 + 6 g2^2 gY^2 + 3 gY^4)/(16 pi) times the scalar-QED shape; fermions (54 g2^4 + 18 gY^4)/(48 pi) beta^3 | pillar_c2.py:50-54 | s-wave (3 g2^4 + 6 g2^2 gY^2 + gY^4)/(16 pi) plus the antisymmetric (t-u)^2/s^2 piece; fermions (18.4 g2^4 + 6.1 gY^4)/(12 pi) beta^3 | **REFUTED in detail** (sigma_hat_W47/sigma_hat_std = 1.97 at x = 4.04, 1.10 at x = 6, 0.92 at x >= 10) | eta x0.998 |
| 6 | N1 gamma_A table, geomspace(0.05, 40, 120) with linear `np.interp` of an exponentially falling function | pillar_c2.py:59, 121 | log interpolation, or a finer table | numerical artefact | eta x0.998 |
| 7 | N1 gamma_22 = 3 y^2 y^2/(64 pi^5) / (z^4 (1 + z^2/6)^2); W_22 without the 1.5 | pillar_c2.py:128-131 | contact coefficient 15/pi^5 (x9 larger), x1.5 in washout | **REFUTED** (coefficient), immaterial | eta x1.0001 |
| 8 | N2 `Y_N1_0 = 45/(2 pi^4 g*)`, comment "2 spin states" | pillar_c2.py:541 | MB g = 2: 45/(pi^4 g*) | **REFUTED**, factor 1/2 | eta x0.500 exactly (the N2 network is linear in this normalisation) |
| 9 | N2 Delta L = 2: `0.186*sqrt(106.75/g*)*M1*MP/v^4*sum_m2/z^2` (GeV, reduced M_P, v = 246.22) | pillar_c2.py:557 | BDP Eq. 130: 0.186 multiplies (M_1/1e10 GeV)(m-bar/eV)^2. It is already dimensionless and carries no extra M_P/v^4 | **REFUTED**, x6.58 too large (coefficient 0.05045 vs 0.00767 at the benchmark) | eta x0.994 |
| 10 | N1 couplings g2, gY | report.md:72 (0.5808, 0.4186; passed by reproduce.py:52-54) vs pillar_c2.py:643 defaults (0.562, 0.434) | n/a | I use the report.md values. The defaults would shift W47's eta by +1.15% | n/a |
| 11 | s_0/n_gamma = 7.0394 | pillar_c2.py:29 | pi^4 g*S0/(45 zeta 3) = 7.03945 | CONFIRMED | <1e-5 |

Cumulative chain from standard to w47 (N1, eta/eta_std): x0.4638 (Y_norm), x0.2319 (+src_half),
x0.2319 (+nuR_3flavour), x0.2306 (+sigma_hat), x0.2301 (+gamma_table), x0.2302 (+gamma22).
That final value equals the w47 variant. **W47's N1 eta is a factor 4.34 below the standard
network, and factors 1 and 2 account for about 99% of that. W47's N2 eta is a factor 2.01 low,
almost entirely from factor 8.** Factors 4 and 9 do not move eta materially. Factor 4 does move
Delta N_eff.

Other observations, outside the factor list:
- W47 integrates only Phi_1 and treats Phi_2 as a mass in eps. With y_nu2 = y_u2 = 0.08,
  Phi_2 has K_2 ~ 1e2 and couples to the same (L, nu_R) pair, as the interference requires. If
  Phi_2 was thermally populated, it would thermalise that nu_R flavour at T ~ M_2, giving
  Delta N_eff -> 0.0249 and a nonzero initial Y_nu. Its off-shell exchange would also add about
  10x the Phi_1 2 -> 2 washout. That is still below the 1e-3 level in eta (scaled from the
  measured 1.2e-4). I follow W47's declared network here. The Delta N_eff <= 0.17 test cannot fail
  in this model: even three fully thermal nu_R flavours give 0.0746.
- N2 at M_1 = 2e11 GeV sits where tau-Yukawa interactions are in equilibrium (two-flavour regime).
  W47 declares an unflavoured treatment, and both variants keep it.
- Maxwell-Boltzmann rather than Fermi-Dirac equilibrium for N_1 and nu_R is a further ~10%
  systematic (n_FD/n_MB = 3 zeta(3)/4 = 0.90) that neither variant includes. Spectator processes
  (the coefficient in factor 3) are another O(10-50%) systematic in the N1 washout.
- Seesaw error is quoted against the Casas-Ibarra convention's own target U* m U^dag (2.1e-16).
  Against U m U^T, as written in the brief, it is 0.112. That number only reflects the conjugate
  convention with delta_CP = 197 deg, not an error. Both are returned.

## 3. Numbers at W47's benchmarks

Default solver: LSODA, rtol 1e-7, atol 1e-11 (scaled variables). A Radau run at rtol 1e-10 agrees to
1.8e-7 (N1 eta), 1.3e-7 (N1 Delta N_eff) and 7.5e-8 (N2 eta).

| Quantity | W47 printed (results.json) | w47 variant | standard variant |
|---|---|---|---|
| N1 eta_B at sin_delta* = 0.2025303466 | 6.1200000021e-10 | 6.119844e-10 (rel 2.6e-5) | **2.659026e-9** |
| N1 eta_B at sin_delta = 0.01 / 0.99 | n/a | 3.022e-11 / 2.991e-9 | 1.313e-10 / 1.300e-8 |
| N1 brentq root sin_delta | 0.2025303466 | 0.2025355 | **0.0466143** |
| N1 nu_R fraction | 0.35648 (of 3 flavours) | 0.35648 | 0.73507 (of the one flavour) |
| N1 Delta N_eff (root and sin_delta*; it does not depend on phase) | 0.0265766 | 0.0265766 (rel 1.7e-7) | **0.0182673** (rel 0.313) |
| N1 K, B_nu, eps_nu(sin_delta*) | 53.866, 5.1813e-3, 8.0167e-7 | same | same |
| N1 pass (root and Delta N_eff <= 0.17) | True | True | True |
| N2 eta_B at z13_im* = -0.080310688623 | 6.12e-10 | 6.1200003e-10 (rel 5.3e-8) | **1.231500e-9** |
| N2 K_1 | 9.6413598701 | 9.6413598701 | 9.6413598701 (rel 4e-12) |
| N2 eps_1 | -5.5463361538e-6 | -5.5463362e-6 | -5.5463362e-6 (rel 1e-11) |
| N2 Tr(Y^dag Y) | 4.2403951194e-3 | 4.2403951e-3 | 4.2403951e-3 |
| N2 seesaw rebuild error | 2.10e-16 | 2.10e-16 | 2.10e-16 |
| N2 Delta W coefficient (per z^-2) | n/a | 0.05045 | 0.007671 |
| N2 root z13_im (W47 grid + brentq) | -0.080310688623 | -0.0803107 | **-0.0289799** (K_1 9.4486, eps_1 -2.6853e-6, Tr 4.2087e-3) |
| N2 pass (root, err < 1e-13, Tr < 4 pi) | True | True | True |
| Davidson-Ibarra bound on eps_1 | n/a | 3.79e-5 | 3.79e-5 |

The w47 variant reproduces W47's printed eta to 2.6e-5 (N1) and 5.3e-8 (N2), well inside 1%.
For N1, a live child-process run of W47's own `integrate_dirac_leptogenesis` at the printed
sin_delta* gives 6.1198458e-10. The w47 variant matches that to 2e-7. The residual 2.5e-5 against
the printed 6.12e-10 is consistent with the g2, gY that W47 actually used, which report.md prints
to only four digits. The sensitivity is d(eta)/eta ~ 1.15% for a 0.02 shift.

Sensitivities at the benchmark:
- N1 standard with annihilation off: 3.337e-9 (+25%).
- N1 w47 with annihilation off: 8.343e-10 (+36%). A W47 child-process run gives the same, 8.3426e-10.
- N1 standard with g* = 174.75 (Phi_1 d.o.f. included): -1.0%.
- N2 with Delta L = 2 off: standard +0.11%, w47 +0.72%.

## 4. A6 verdict

The frozen rule (`design_gate.json` amend_triggers.A6, tolerances.boltzmann_*) is judged on the
standard variant:

| Check | Value | Fires? |
|---|---|---|
| N1 eta_B at W47's benchmark in [6.08e-10, 6.16e-10] | 2.659e-9 | **yes** |
| N2 eta_B at W47's benchmark in [6.08e-10, 6.16e-10] | 1.2315e-9 | **yes** |
| N1 Delta N_eff relative difference > 0.25 | 0.313 | **yes** |
| N2 K_1 relative difference > 0.05 | 4e-12 | no |
| N2 eps_1 relative difference > 0.05 | 1e-11 | no |

**A6 fires.** The cause is the normalisation errors above, not the particle-physics inputs:
K_1, eps_1, Tr and the seesaw rebuild agree to about 1e-11. The repair set F2 is not overturned at
the benchmark. With the standard normalisation, both roots still exist inside W47's brackets
(sin_delta = 0.0466; z13_im = -0.0290), Delta N_eff = 0.018 <= 0.17, the seesaw error is 2e-16 and
Tr = 4.2e-3 < 4 pi. So the N1 and N2 pass flags hold, but at different parameter points from
W47's printed sin_delta* and z13_im*.

## 5. API and timing

`w47_benchmark_constants()`, `n1_eta(sin_delta, variant, **overrides)`, `n1_benchmark(variant)`,
`n2_eta(z13_im, variant, **overrides)`, `n2_benchmark(variant)`,
`n1_corridor_point(y_nu1, y_u1, M1, r21, variant)`,
`n2_corridor_point(M1, m_lightest, z13_re, z13_im, z12_im, variant)`, `P2A_GRID`, `P2B_GRID`,
`N1_W47_FACTORS`, `N2_W47_FACTORS`, `selftest()`.

Overrides include `w47_factors=[...]` (single-factor attribution), `annihilation`, `scattering_22`,
`dL2`, `g2`, `gY`, `gstar`, `method` ("LSODA" by default, "Radau" or "BDF"), `rtol` and `atol`.

Measured CPU time per call on the local machine (Python 3.13, numpy 2.3.3, scipy 1.16.2, nice 10,
loaded):

| Call | Typical | Sample mean | Worst |
|---|---|---|---|
| N1 network solve, both variants (288-point P2A sample) | 0.03 s | 0.059 s | 0.41 s |
| N2 network solve (308-point P2B sample) | 0.008 s | 0.012 s | 0.075 s |

The N1 worst case is the w47 variant at K = 2545 (y_nu1 = 0.03, y_u1 = 0.15, M1 = 3e11), where
W47's linear gamma_A interpolation makes the right-hand side kinked. The standard variant's worst
case is 0.14 s.

`selftest()` takes 2.6 s CPU and about 3 s wall. Estimated full sweeps for both variants:
P2A (900 points) about 110 s CPU; P2B (4,536 points) about 110 s CPU.

Across the P2A sample (144 grid points x 2 variants) and the P2B sample
(150 random points plus the 4 corners), 0 solver failures occurred. All outputs passed
`json.dumps(allow_nan=False)`.

Not run on the sweep machine's stack (Python 3.12.3, numpy 1.26.4, scipy 1.11.4). The module
uses only APIs present there: `solve_ivp` LSODA/Radau with `jac`, `scipy.special.kve/kn/k1`,
`np.polynomial.legendre.leggauss`, and no `np.trapezoid`.
