# Wave 45 Track 3 (`W45-FERMIONSCAT`): Coupled SM48 Chiral Fermion + Photon + Graviton 4-Point S-Matrix Scored Live on `W26-1R2` (`A5`, `A1c`, `A2d`, `A3g`)

**Frozen Verdict:** `SM48_COUPLED_SCATTER_W261R2_ADMISSIBLE`  
**Sub-Verdict:** `POLE_FREE_SM48_W261R2_ADMISSIBLE_BELOW_SPECIES_CEILING`  
**Branch:** `research/wave45-fermionscat-sm48-chiral-w261r2-2026-12-08`  
**Baseline Commit:** `3241bf0a5cd758179e5495d98673a57e67ecb6e3`  
**Task-0 Freeze Commit:** `31c1d609b4d075556e8bf551b7ffdbac5d0c82e7` (`design_gate.json`, `verdict.py`, `tests/test_gate.py` unmodified)  
**Pinned Live Gate:** `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py` (`AMD-01` formally `ACCEPTED` as `PATCH_VERIFIED`, `BOUNDS_SHA256 = eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`)  
**Compute Spend:** `$0` remote cloud / GPU spend (local single-threaded CPU only)

---

## Executive Summary

We construct and verify a crossing-symmetric 5-channel 4-point gravitational scattering amplitude `(hh, h-gamma, gamma-gamma, h-psi, psi-psi)` (plus `gamma-psi`) coupled to the exact anomaly-free 48-Weyl chiral fermion spectrum of `INV-1` ($N_f = 48$ chiral Weyl fermions, $N_V = 12$ massless gauge bosons, $N_S = 4$ real Higgs scalars, $c_W = 73/30$, zero dimension-6 `QQQL`/`uude` proton decay), compare a pole-free $C^2$ scale-smeared Type-II Regge continuum (`mech_b_sm48_pole_free`) against a second-sheet finite-width heterotic-hybrid tower (`mech_c_sm48_hybrid`), certify the exact $N_f = 48$ and full SM48 species-scale unitarity ceilings, and score directly Taylor-extracted Wilson coefficients live through `W26-1R2` across all four Link 1 sectors (`A5`, `A1c`, `A2d`, `A3g`).

All five audit guards identified by `W45-XSCATTER` (`43327e38`) on the earlier `W44-SCATTER` evaluator are resolved from first principles and verified to 50 digits:

1. **Exact Virasoro-Shapiro residues (`1/((n-1)! n!)` for $V$, `1/(n!)^2` for $V/(x t u)$):** Certified against 60-digit `mpmath` limits across $n = 1..5$ with maximum relative error `3.21e-15` (giving exact `3/32` for $V$ and `1/16` for $V/(x t u)$ at $n = 2, z = 1/2$, never `3/64`).
2. **Elimination of the `tu_factor` high-spin artifact:** Splitting $f_{\rm grav} = f_{\rm pole}^{\rm IR} + f_{\rm UV}^{\rm reg} + f_{\rm box} V_{\rm smear}$ with $t, u$ unshifted in $f_{\rm UV}^{\rm reg} = \int w(u)(V - 1)/(s t u)\,du$ removes all 20 negative-absorption spins produced by legacy `tu_factor` (`-1.9e-15` to `-2.5e-16`), achieving strictly nonnegative UV partial waves (`min_im = +9.62e-23`) across $J = 0..40$.
3. **Near-edge Principal-Value (PV) accuracy:** Analytic subtraction of all poles in $[u_{\min} - 0.25, u_{\max} + 0.25]$ matches 60-digit `mpmath` complex contour integration to maximum relative error `2.71e-12` across 10 threshold-edge tests ($\alpha = n u_{\min} \pm 10^{-7}$, $n u_{\max} \pm 10^{-7}$) for both mechanisms and heterotic Compton kernels.
4. **Strict Taylor faithfulness and all-channel Regge softening:** All 9 `W26-1R2` couplings plus `A2d` $(g_0^{(R^4)}, g_2^{(D^4 R^4)}, g_3^{(D^6 R^4)})$ are extracted directly via 50-digit complex-Cauchy contour derivatives (`max_rel_err <= 5.08e-43`) from explicit amplitude terms, cross-checked directly against the float64 P1 evaluator. Fixed-$t < 0$ Regge exponents stay strictly below `2.0` on all 9+ channels including Compton `h-gamma` and `h-psi` (`max = 1.402` on `mech_b`, `1.452` on `mech_c`). Both strict-Taylor `c_hh = 0` and explicitly matched-$R^4$ `c_hh = g_0^{(R^4)}` score `ADMISSIBLE` live on `W26-1R2` in both `dimensionless_M` and `physical_GeV` (`0.0` unit-conversion difference).
5. **Unambiguous unitarity conventions across integer and half-integer spins:** Both $S_J = I + 2i T_J$ ($\operatorname{Im} T_J - T_J^\dagger T_J \succ 0$) and $S_J = I + i F_J$ with $F_J = 2 T_J$ ($2\operatorname{Im} F_J - F_J^\dagger F_J \succ 0$) agree identically (`max_rel_err = 0.0`) across bosonic $J = 0..30$ (+ diagnostic $32..40$) and half-integer fermionic $J = 3/2..59/2$ (`h-psi` $\beta = 3, 5$) and $J = 1/2..59/2$ (`gamma-psi` $\lambda = 1/2, 3/2$).

---

## Pillar P1: 5-Channel SM48 Chiral Fermion + Photon + Graviton S-Matrix

### SM48 Chiral Content, Anomaly Cancellation, and Zero Dimension-6 Proton Decay

Importing `exploratory/wave42_inv1_instanton_safe_chiral_smg/algebra.py` read-only confirms all 48 left-handed Weyl modes across 3 generations ($3 \times 16 = 48$), exact cancellation of all gauge, mixed-gravitational, and $B-L$ anomalies ($\operatorname{Tr} Y = \operatorname{Tr} Y^3 = \operatorname{Tr}(SU(3)^2 Y) = \operatorname{Tr}(SU(2)^2 Y) = \operatorname{Tr}(B-L) = \operatorname{Tr}((B-L)^3) = 0$, 12 even $SU(2)$ Witten doublets), electromagnetic charge sums $\sum Q^2 = 16$ and $\sum Q^4 = 88/9$, and exact Weyl anomaly trace $c_W = (4 + 3 \cdot 48 + 12 \cdot 12)/120 = 73/30$ ($6/5$ for 48 Weyl fermions alone, $13/10$ for 48 Weyl fermions plus one photon).

Every dimension-6 proton-decay operator across all 3 families (`48` `QQQL` monomials with $\Delta(3B) = +3, \Delta L = +1$ and `9` `uude` monomials with $\Delta(3B) = -3, \Delta L = -1$) violates $\mathbb{Z}_3^{\rm lep}$ lepton triality ($\Delta L \equiv \pm 1 \not\equiv 0 \pmod 3$). Because our 5-channel chiral amplitude conserves chirality along every massless fermion line ($\Delta(N_L - N_R) = 0$), $B - L$, and $\mathbb{Z}_3^{\rm lep}$, both chirality-flipping transitions (`psi_L psi_L -> psibar_R psibar_R`, `h+ h+ -> psi_L psi_L`) and dimension-6 `QQQL`/`uude` projections vanish identically.

### Quantitative P1 Verification (`M_UV = Lambda_SMG = 3.29e15 GeV`, `m_IR / M_UV = 1e-6`)

Using an exponential boundary-layer composite Gauss-Legendre quadrature (`256` nodes resolving the forward graviton Coulomb pole at $\mu^2 / s \sim 10^{-13}$ to `6.02e-14` under grid doubling `128 -> 256`), both mechanisms pass all P1 checks across $\alpha = s / M_{\rm UV}^2 \in [10^{-8}, 100.5]$:

| Metric | `mech_b_sm48_pole_free` | `mech_c_sm48_hybrid` | Threshold |
| :--- | :---: | :---: | :---: |
| Pole-free continuum | `True` ($C^2$ on $[1, 2]$) | `False` (Breit-Wigner $\Gamma/M=0.1$ on $[0.85, 2.5]$) | Both evaluated |
| Max crossing residual ($S_3$ + $t\leftrightarrow u$ + heterotic $s\leftrightarrow u$) | `6.12e-15` | `4.63e-15` | `< 1e-12` |
| Max Einstein graviton residue relative error (6 channels) | `1.97e-12` | `1.97e-12` | `< 1e-10` |
| Clean UV linear positivity min ($J = 0..40$) | `+9.62e-23` | `+9.62e-23` | `>= -1e-17` |
| Min nonlinear unitarity eig ($\operatorname{Im} T_J - T_J^\dagger T_J$, all 13 blocks) | `+1.474e-30` | `+1.474e-30` | `> 0.0` |
| Convention equivalence error ($U_F$ vs $4 U_T$) | `0.0` | `0.0` | `< 1e-14` |
| Quadrature doubling (`128` vs `256`, `hh` / `h-psi`) | `6.02e-14` / `5.12e-14` | `3.15e-14` / `2.54e-14` | `< 1e-7` |
| Max fixed-$t$ Regge exponent ($t = -0.5 M^2$, all channels) | `1.4024` (`gpsi_32`) | `1.4522` (`hg_pm`) | `< 2.0` |
| Optical absorption ratio at $\alpha = 1.5$ ($\max b_{J \le 30}$ / $\sum b_{J \le 30}$) | `3.245e8` / `3.249e8` | `1.657e8` / `1.660e8` | `> 63.84` / `> 271.26` |
| `A3g` impact parameter $\max \tilde{b}$ vs cap `16,812` | `60.0` (`280.2x` headroom) | `65.1` (`258.3x` headroom) | `< 16,812` |

The optical dual floors extend `W43-FUSION-A` (`625/36 = 17.361`) and `W44-SCATTER` ($J \le 20$: minimax `51.775`, sum `183.437`) to $J \le 30$ (exact rational minimax `63.840`, sum `271.263`, independently cross-checked via `cvxpy` CLARABEL to `2.45e-9`).

![Pillar P1 5-channel unitarity, zero tu_factor artifact, half-integer h-psi corridor, and Regge softening](figures/fig1_p1_chiral_5channel_unitarity.png)

---

## Pillar P2: $N_f = 48$ and Full SM48 Species-Scale Unitarity Ceiling

Symbolic 4D stress-energy tensor contractions in `sm48_chiral_content.py` derive the exact Einstein $J = 2$ $s$-channel gravitational annihilation amplitudes per species (`-1/120`, `-3/120`, `-12/120` in units of $G_N s$ for a real scalar, chiral Weyl fermion, and massless gauge boson, exact `1 : 3 : 12` ratios, exact rank-1 cross-channel factorization `(-1/20)^2 = (-1/10)(-1/40)`, and exact SM48 singlet trace $c_W = 73/30$).

Separating the flavor-diagonal $t$-channel exchange ($\delta_{ab}$, multiplicity `1`) from the flavor-universal $s$-channel gravitational annihilation ($1_a 1_b$, multiplicity $c_W$) via the exact closed-form Hilbert-transform once-subtracted dispersion relation of `mech_b_sm48_pole_free`'s KLT $J = 2$ UV continuum yields exact sub-Planckian species-scale ceilings on the primary 20-level UV domain ($\alpha = s / M_{\rm UV}^2 \in [10^{-8}, 20.5]$, $\sqrt{s} \le 4.53 M_{\rm UV}$):

| Scale Rung | $M_{\rm UV}$ (GeV) | $M_{\rm UV} / M_P$ | Full SM48 ($c_W = 73/30$) $\min\lambda(U_F)$ | $N_f = 48$ ($c_W = 6/5$) $\min\lambda(U_F)$ | Status |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\Lambda_{\rm SMG}$ | `3.290e+15` | `0.001351` | `+4.299e-28` | `+5.037e-28` | `PASS` |
| `1e16 GeV` | `1.000e+16` | `0.004106` | `+3.670e-26` | `+4.299e-26` | `PASS` |
| `1e17 GeV` | `1.000e+17` | `0.041062` | `+3.670e-22` | `+4.299e-22` | `PASS` |
| $\Lambda_{\rm sp}^{\rm exact}(\text{SM48})$ | `4.010e+17` | `0.164652` | `-1.19e-12` (root `0`) | `+1.111e-19` | `SM48 CEILING` |
| $\Lambda_{\rm sp}^{\rm exact}(N_f = 48)$ | `4.810e+17` | `0.197513` | `-2.687` | `-9.43e-13` (root `0`) | `Nf=48 CEILING` |
| Planck $M_P$ | `2.435e+18` | `1.000000` | `-6.344e+05` | `-5.941e+05` | `VIOLATED` (+ `W26-1R2` `FAIL_CLOSED_INVALID`) |

Higher-spin coupled $4 \times 4$ blocks ($J \in \{4, 6, 8, 10, 20, 30\}$) remain strictly positive at both $\Lambda_{\rm SMG}$ (`min U_F = +5.70e-11`) and `1e17 GeV` (`min U_F = +4.87e-5`). On the pure $s$-channel annihilation block, the ceiling ratio $\Lambda_{\rm sp}^{\rm ann}(\text{SM48}) / \Lambda_{\rm sp}^{\rm ann}(N_f = 48) = 0.702246883177$ matches exact $\sqrt{36/73} = 0.702246883177$ to 12 digits, and the $N_f \in \{1, 4, 16, 48, 96, 192\}$ sweep obeys exact $1/\sqrt{N_f}$ scaling with maximum relative deviation `3.94e-13`. The full coupled SM48 ceiling (`4.010e17 GeV`) is `3.04x` tighter than `W26-1R2`'s single-species weak-coupling guard (`0.5 M_P = 1.218e18 GeV`).

### Multi-Horizon Sensitivity and Forward Coulomb Eikonalization Disclosure

Because $\operatorname{Re} \tau_2^{\rm UV}(\alpha)$ grows with energy horizon $\alpha_{\max} = s_{\max} / M_{\rm UV}^2$, the pure $s$-channel annihilation ceiling tightens smoothly with $\alpha_{\max}$ while maintaining the exact $\sqrt{36/73}$ ratio:

| Horizon $\alpha_{\max}$ ($\sqrt{s}/M_{\rm UV}$) | $\Lambda_{\rm sp}^{\rm ann}(\text{SM48})$ (GeV) | $\Lambda_{\rm sp}^{\rm ann}(N_f = 48)$ (GeV) | Ratio |
| :---: | :---: | :---: | :---: |
| `1.5` (`1.22`) | `1.494e+18` (`0.614 M_P`) | `2.128e+18` (`0.874 M_P`) | `0.702247` |
| `5.5` (`2.35`) | `9.735e+17` (`0.400 M_P`) | `1.386e+18` (`0.569 M_P`) | `0.702247` |
| `10.5` (`3.24`) | `6.353e+17` (`0.261 M_P`) | `9.046e+17` (`0.371 M_P`) | `0.702247` |
| `20.5` (`4.53`, primary) | `3.922e+17` (`0.161 M_P`) | `5.585e+17` (`0.229 M_P`) | `0.702247` |
| `40.5` (`6.36`) | `2.426e+17` (`0.100 M_P`) | `3.455e+17` (`0.142 M_P`) | `0.702247` |
| `100.5` (`10.02`) | `1.286e+17` (`0.053 M_P`) | `1.831e+17` (`0.075 M_P`) | `0.702247` |

At $\alpha = 100.5$ and $M_{\rm UV} = 10^{17}\text{ GeV}$, $\sqrt{s} = 1.00 \times 10^{18}\text{ GeV} = 0.41 M_P$ reaches the single-species forward gravitational Coulomb eikonalization scale $(G_N s / \pi)\ln(s/m_{\rm IR}^2) \sim 1$ even at $N_f = 1$; eikonal resummation of trans-Planckian forward logs lies honestly outside scope.

![Pillar P2 species-scale unitarity zero-crossings, 1/sqrt(N_f) scaling, and scale hierarchy](figures/fig2_p2_species_scale_ceiling.png)

---

## Pillar P3: Direct 50-Digit Taylor Extraction and Live `W26-1R2` Scoring

### Directly Extracted Wilson Coefficients (Zero Hardcoded Inputs)

All 9 `W26-1R2` inputs plus `A2d` graviton $R^4$/$D^4 R^4$/$D^6 R^4$ coefficients are extracted directly from 50-digit complex-Cauchy contour derivatives of our 5-channel amplitudes (max error `5.08e-43` on `mech_b`, `1.29e-43` on `mech_c`):

| Coupling (dimensionless hat) | `mech_b_sm48_pole_free` | `mech_c_sm48_hybrid` | Physical Dimension |
| :--- | :---: | :---: | :---: |
| `g_2` ($\hat{g}_2$) | `2.000000000000` | `2.000000000000` | $M^{-2} M_P^{-2}$ |
| `f_2` ($\hat{f}_2$) | `0.0` | `0.400000000000` | $M^{-2} M_P^{-2}$ |
| `g_3` ($\hat{g}_3$) | `0.0` | `0.050000000000` | $M^{-4}$ |
| `beta` ($\hat{\beta}$) | `0.0` | `0.292946952026` | $M^{-2}$ |
| `c_R2` (4D topological GB) | `0.0` | `0.0` | dimensionless |
| `c_hpsi` ($\hat{c}_{h\psi}$, `A3g`) | `0.787107866019` | `1.005162919936` | $M^{-6} M_P^{-2}$ |
| `c_R2F2` ($\hat{c}_{R^2 F^2}$) | `0.0` | `0.015000000000` | $M^{-6} M_P^{-2}$ |
| `c_hh` (strict $s^2$ Taylor) | `0.0` (`6.0e-48`) | `0.0` (`8.2e-46`) | $M^{-2} M_P^{-2}$ |
| `c_hh` (explicitly matched $R^4$ proxy) | `0.787107866019` | `1.005162919936` | matched $\hat{g}_0^{(R^4)}$ |
| `c_4psi` ($\hat{c}_{4\psi}$) | `1.000000000000` | `1.000000000000` | $M^{-2} M_P^{-2}$ |
| `A2d` `g_0^{(R^4)} / g_2^{(D^4 R^4)} / g_3^{(D^6 R^4)}` | `0.7871 / 0.3513 / 0.3612` | `1.0052 / 0.5839 / 0.6968` | $M^{-6,-10,-12} M_P^{-2}$ |

### Live `W26-1R2` Margins (`M_UV = 3.29e15 GeV`, `m_IR/M = 1e-6`) and Exact Exclusion Boundaries

Both `mech_b_sm48_pole_free` and `mech_c_sm48_hybrid` score `status == "ADMISSIBLE"` across all 10 live `W26-1R2` bounds in both `dimensionless_M` and `physical_GeV` (`0.0` max margin discrepancy) and under both `c_hh = 0` and matched `c_hh = g_0^{(R^4)}`, across all 4 sub-Planckian rungs (`3.29e15`, `1e16`, `1e17`, `4.01e17` GeV), while failing closed at `M_P`:

| Live `W26-1R2` Bound (Sector) | `mech_b` (`c_hh=0`) | `mech_b` (`c_hh=g0`) | `mech_c` (`c_hh=0`) |
| :--- | :---: | :---: | :---: |
| `A5_single_g2` (`A5`) | `+388.972` | `+388.972` | `+388.972` |
| `A5_cartesian_rn_wgc` (`A5`) | `+1433.922` | `+1433.922` | `+1432.351` |
| `A1c_pure_g2` (`A1c`) | `+320.364` | `+320.364` | `+320.364` |
| `A1c_lin_beta` (`A1c`) | `+223.988` | `+223.988` | `+223.695` |
| `A1c_gg_2x2_rn_wgc` (`A1c`) | `+922.013` | `+922.013` | `+920.441` |
| `W26_1R_hgamma_beta2_univ` (`h-gamma`) | `+108.133` | `+108.133` | `+108.047` |
| `W26_1R_witness_pure_g2` (Coupled) | `+279.972` | `+279.972` | `+279.972` |
| `W26_1R_witness_rn_wgc_2x2` (Coupled) | `+873.815` | `+873.815` | `+872.243` |
| `W26_1R_witness_rn_wgc_4x4` (Coupled) | `+916.409` | `+916.504` | `+914.831` |
| `W26_1R_witness_rn_wgc_5x5` (`A3g` + `c_4psi`) | `+939.505` | `+939.599` | `+937.926` |

Mapping the exact live `W26-1R2` rejection walls in `(c_hpsi, c_4psi, M_UV)`:
- **1D `|c_hpsi|` wall (at physical `c_4psi = 1`):** `|c_hpsi|_max = 1.8320343e+07` (`mech_b`), `1.8289563e+07` (`mech_c`), triggering `REJECT_COUPLED_SDP` with `excluded_only_by_coupled_sdp = True` on `W26_1R_witness_rn_wgc_5x5`.
- **1D `c_4psi` wall (at physical `c_hpsi`):** `c_4psi_min = -23,486.6` (`mech_b`), `-23,447.2` (`mech_c`), triggering `REJECT_COUPLED_SDP` with `excluded_only_by_coupled_sdp = True`.
- **2D `(c_4psi, |c_hpsi|)` tradeoff wall:** Exact linear boundary with live slope `d|c_hpsi|_max / d(c_4psi) = 780.0000000005` (`mech_b`) and `780.0000000005` (`mech_c`), confirming the exact rational coefficient ratio `(1/25) / (1/19500) = 780` formalized in Lean.
- **`M_UV` boundary:** Live `W26-1R2` admits up to `0.5 M_P = 1.21768e18 GeV` and rejects at `M_eff >= 0.5 M_P` (`FAIL_CLOSED_INVALID`). Our coupled SM48 species ceiling (`4.010e17 GeV`) tightens this cutoff by `3.04x`.
- **Negative controls:** All 4 controls (`c_hpsi = 3e7`, `c_4psi = -4e4`, `g_2 = -1e6`, `M_UV = M_P`) reject with the exact expected fail-closed or SDP status.

![Pillar P3 live W26-1R2 margins, 2D (c_4psi, |c_hpsi|) exclusion wall, and coupled SDP crossing](figures/fig3_p3_w261r2_taylor_and_boundaries.png)

---

## Pure-`Init` Lean `4.36.0` Certificate and Software Verification

- **Lean certificate (`lean/W45FermionScat.lean`):** Pure-`Init` (zero external imports), `34` theorems (`6` zero-axiom, standard Lean axioms `{Classical.choice, Quot.sound, propext}` only), `0` sorry, `0` warnings, `22/22` (`100%`) live semantic mutations killed via `lean -j1 --stdin`. Covers SM48 anomaly cancellations, $c_W = 73/30$, chiral helicity selection and zero dim-6 proton-decay overlap, exact Virasoro-Shapiro residue identity (`3/32` vs `3/64`, `1/16`), unitarity convention equivalence, 3x3 rank-1 KLT PSD, 2x2 species congruence, the species-scale singlet unitarity ceiling bound, Han-Willenbrock `1:3:12` and `36/73` ratio, `A3g` half-integer spin parity and headroom, `rn_wgc_5x5` `+780` tradeoff and `c_hh` monotonicity, and $H_{30}$ optical dual monotonicity.
- **Test suite & deterministic replay:** `pytest -W error -p no:cacheprovider` passes all gate and calculation tests cleanly; `reproduce.py --check` confirms byte-identical JSON replay in an isolated temp directory, unchanged Task-0 frozen files (`31c1d609b4d075556e8bf551b7ffdbac5d0c82e7`), clean decoded PDF streams, Arial-only fonts, 300 dpi PNGs, and byte-identical mirror sync to `artifacts/wave45-fermionscat-sm48-chiral-w261r2-2026-12-08/`.

---

## Honest Open Limits

- **No claim of full 4D quantum-gravitational consistency:** This lane constructs explicit perturbative 4-point flat-space S-matrices in the weakly coupled regime $M_{\rm UV} < \Lambda_{\rm sp}^{\rm exact} \ll M_P$. It does not prove non-perturbative 4D quantum gravity, multi-particle ($n \ge 5$) factorization, or black-hole unitarity.
- **No equation of Paper I and Paper II regulators:** The nonlinear regulators of Paper I and Paper II remain distinct and are not equated here.
- **No trans-Planckian eikonalization claim:** Forward Coulomb logs at $\sqrt{s} \gtrsim 0.35 M_P$ (e.g., $\alpha = 100.5$ at $M_{\rm UV} = 10^{17}\text{ GeV}$) require multi-loop eikonal resummation outside the tree + 1-loop box scope of this study.
- **Finite-IR corridor scope:** Live `W26-1R2` and `A3g` bounds hold strictly on the certified finite-IR impact-parameter corridor (`m_IR / M_UV = 1e-6`, `b_tilde <= 16,812` for `A3g`); unconditional $m_{\rm IR} \to 0$ limits and non-perturbative QCD hadronic loops remain outside scope, and `link1_full_pass_claimed` remains `false`.
- **No citation of refuted `W26-1`:** All live scoring uses the patched `AMD-01`-verified `W26-1R2` gate exclusively.

---

## Offline Single-Threaded Reproduction

```bash
export PATH="$HOME/.elan/bin:$HOME/.local/bin:$PATH"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
uv run --offline --isolated --no-project --python 3.12 \
  --with python-flint==0.9.0 --with sympy==1.14.0 --with mpmath \
  --with numpy --with scipy --with cvxpy --with matplotlib \
  --with pillow --with pytest \
  python -B -W error exploratory/wave45_fermionscat_sm48_chiral_w261r2/reproduce.py --check
```
