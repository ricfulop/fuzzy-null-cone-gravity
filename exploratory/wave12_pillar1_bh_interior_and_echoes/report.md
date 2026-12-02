# Wave 12 Pillar 1: Quantum black hole interior bounce, horizon reflectivity, and Page remnant audit

This study tests whether [Paper II](../../paper2/README.md)'s `U_q(sl_2)_k` area spectrum (`gamma_ENP_inf = 0.2740668582328892`) resolves the Schwarzschild interior singularity, produces detectable gravitational-wave echoes across LIGO, Einstein Telescope (ET), and LISA, and preserves unitarity without violating the Bekenstein bound at the bounce core. Every calculation runs locally on CPU with strict RFC-8259 JSON verification (`allow_nan=False`), live positive and negative controls, pure `Init` Lean 4.36.0 proofs, and Arial-only publication figures.

Primary deliverables are [module1a_interior_bounce_wdw.py](module1a_interior_bounce_wdw.py) ([module1a_results.json](module1a_results.json)), [module1b_rw_zerilli_echo_microphysics.py](module1b_rw_zerilli_echo_microphysics.py) ([module1b_results.json](module1b_results.json)), [module1c_bounce_page_remnant_audit.py](module1c_bounce_page_remnant_audit.py) ([module1c_results.json](module1c_results.json)), [wave12_pillar1_bh_interior_theorems.lean](wave12_pillar1_bh_interior_theorems.lean), [make_pillar1_figures.py](make_pillar1_figures.py), [test_wave12_pillar1.py](test_wave12_pillar1.py), and [decisions.tsv](decisions.tsv).

---

## Executive summary of verified results

| Domain | Observable or gate | Measured result | Verification control |
| :--- | :--- | :--- | :--- |
| Interior bounce (`mu-bar`) | `K_max` across `M = 10..1e10 M_Pl` | `228.8` to `292.5 l_P^-4` (`M^0.0127`) | `Delta_q -> 0` matches GR `48 M^2/r^6` to `2.50e-11`; `sinh` fails to bounce |
| Interior bounce (`AOS`) | `r_min(M)` and `M_WH / M_BH` | `r_min ~ M^0.3333` (`0.6317` to `631.74 l_P`); `M_WH/M_BH -> 0.999987` | `K_max -> 34805.9 l_P^-4` (`M^0.0002`); `H_rel <= 3.68e-12` |
| Unitary WdW lattice | Phenomenological 1D Crank-Nicolson bounce | `<r>_min = 2.232 l_P > 0.940 l_P` (`k=inf`) | Max norm drift `6.44e-15 < 1e-12` |
| RW / Zerilli QNMs | Complex-contour and time-domain `M omega_220` | FD err `1.41e-6`, FD iso `6.24e-7`; TD err `0.184%`, TD iso `3.00e-4` | Real-`w` `|T_RW^2 - T_Z^2| <= 8.34e-10`; `|R| = 1.15` blows up `1.08e12x` |
| Horizon echo phase diagram | Boltzmann vs `U_q` comb `eta_c` (`SNR = 5`) | Schwarzschild Boltzmann `E_echo/E_QNM = 1.873e-5` (`SNR <= 2.12`); CFK comb `eta_c(R_0=0.85)` = `0.457` (LIGO O5 `30 M_sun @ 100 Mpc`), `0.888` (O5 `100 M_sun`), `1.578` (ET), `1.490` (LISA) | `V_comb` and CFK `E_echo/E_QNM` decrease monotonically over `eta in [0.02, 5.0]` |
| 14-qubit Page remnant | `d_tot = 16,384` unitary circuit (`n_core in {0,2,4,6}`) | `n_core = 0` purifies to `0.000` (`< 1e-13`); `n_core >= 4` violates `Delta_q/(4G) = 1.491 nats`; `n_core = 6` violates `2 a_{1/2}/(4G) = 2.983 nats` | Max norm drift `2.04e-14`; unscrambled control `S_rad = 0` |
| Formal proofs & typography | Lean 4.36.0 and `pdffonts` | 6 pure-`Init` `Int`-scaled theorems compile offline (`0 sorry`, `0` warnings) | Strictly `ArialMT` and `Arial-BoldMT` in all 3 PDFs |

---

## 1. Interior bounce in Kantowski-Sachs and 1D Wheeler-DeWitt lattice

[module1a_interior_bounce_wdw.py](module1a_interior_bounce_wdw.py) evaluates Paper II's finite-`k` area spectrum across `k in {4, 8, 16, 64, inf}` under both the sinc deformation `Delta_q(k) = 4 pi gamma_ENP l_P^2 sqrt(3) sinc(pi/(k+2))` (`5.6964 l_P^2` at `k=4` to `5.9652 l_P^2` at `k=inf`) and the exact `U_q(sl_2)_k` spin-1/2 singlet pair `2 a_{1/2}(k) = 16 pi gamma_ENP l_P^2 sqrt([1/2]_q [3/2]_q)` (`11.7868 l_P^2` at `k=4` to `11.9305 l_P^2` at `k=inf`). Integrating the Kantowski-Sachs Hamilton equations from `r_0 = M` over `M / M_Pl in {10, 1e2, 1e4, 1e6, 1e10}` yields three scaling regimes:

1. **Dynamic `mu-bar` polymer scheme (`delta_b = sqrt(Delta_q / p_c)`, `delta_c = sqrt(Delta_q p_c) / p_b`).** The first bounce radius grows as `r_min ~ M^0.3282` (`0.9398 l_P` at `M=10` to `817.86 l_P` at `M=1e10`), while the maximum Kretschmann scalar `K_max` plateaus at a mass-independent Planck ceiling (`230.0 l_P^-4` at `M=10`, `228.8 l_P^-4` at `M=100`, `284.4 l_P^-4` at `M=1e4`, `292.5 l_P^-4` at `M=1e6`, and `291.4 l_P^-4` at `M=1e10`, fitted exponent `0.0127`). True dimensionless Hamiltonian constraint error `|T_1 + T_2| / (|T_1| + |T_2|)` stays within `5.23e-13` (`M=10`), `2.42e-9` (`M=1e6`), and `1.03e-6` (`M=1e10`). At `k=4`, the smaller area gap raises `K_max` at `M=100` by `10.3%` from `228.79` to `252.37 l_P^-4`. Post-bounce trajectories enter damped oscillations toward a Nariai-asymptotic metric (`r -> 0.747 l_P`) rather than a symmetric white hole.
2. **Ashtekar-Olmedo-Singh (AOS) trajectory-constant scheme (`delta_b ~ M^-1/3`, `L_0 delta_c ~ M^-1/3`).** Solving in log-tangent coordinates `w_c = ln(-tan(delta_c c / 2))` eliminates underflow up to `M = 1e10` (`H_rel <= 3.68e-12`). The bounce radius obeys `r_min ~ M^0.33333` (`0.6317 l_P` to `631.74 l_P`), `K_max` converges to `34,805.9 l_P^-4` (`M^0.00021`), horizon evaluation-slice Kretschmann deviations decay as `M^-0.6728` (`1.47e-2` down to `1.29e-8`), and the white-hole mass ratio converges to unity (`M_WH / M_BH = 0.7901` at `M=10` to `0.999987` at `M=1e10`).
3. **Fixed-parameter `mu_0` control (`delta_b = L_0 delta_c = sqrt(Delta_q)/5000`).** Holding holonomy lengths independent of `M` yields `r_min ~ M^0.5000` (`0.0366 l_P` at `M=10` to `1157.04 l_P` at `M=1e10`) and collapses `K_max` as `M^-1.0216` (`1.716e13 l_P^-4` at `M=10` down to `1.073e4 l_P^-4` at `M=1e10`). This macroscopic `M`-dependent drop violates Planck-scale curvature universality.

Both negative controls behave as predicted. Setting `Delta_q = 1e-14 l_P^2` recovers classical GR `K(r=2) = 75.00000000` to `2.50e-11` relative error, while replacing polymer `sin` with hyperbolic `sinh` eliminates the bounce (`bounced = False`, `r` plunges to `0.455 l_P` with `K = 5.44e5 l_P^-4`). Both `mu-bar` and `AOS` violate the null energy condition strictly across the primary bounce lobe (`int (rho_eff + p_eff)_neg d tau = -0.123` to `-0.180` in `mu-bar`, and `-0.535` to `-0.583` in `AOS`). In addition, a phenomenological 500-site 1D Crank-Nicolson Wheeler-DeWitt lattice propagator on `x = ln(r / r_min)` reflects an infalling wavepacket off `r_min = 0.940 l_P` (`<r>_min = 2.232 l_P`, `max_norm_drift = 6.44e-15`) for `k = inf` and off `0.924 l_P` (`<r>_min = 2.213 l_P`, `norm_drift = 4.22e-15`) for `k = 4`, expanding monotonically to `80.4 l_P` without touching the outer box wall.

![Interior bounce Kretschmann scaling and 1D WdW reflection](figures/fig1_interior_bounce_kretschmann_and_wdw.png)

---

## 2. Regge-Wheeler and Zerilli echoes and detector SNR phase diagram

[module1b_rw_zerilli_echo_microphysics.py](module1b_rw_zerilli_echo_microphysics.py) validates both frequency-domain shooting and `(1+1)`D fourth-order Runge-Kutta time-domain PDE evolution against Leaver's exact `l=2, n=0` Schwarzschild mode `M omega_220 = 0.37367168 - 0.08896232i`:

- **Positive controls.** Complex-contour shooting yields `0.37367145 - 0.08896281i` for Regge-Wheeler (`1.41e-6` relative error) and `0.37367121 - 0.08896278i` for Zerilli (`1.70e-6` error), establishing complex QNM isospectrality to `6.24e-7`. Vectorized real-frequency scattering (`M omega in [0.04, 1.00]`, 1537 modes) matches `|T_RW|^2` and `|T_Z|^2` via the normalized Chandrasekhar Darboux transform to `8.34e-10` with Wronskian residuals `<= 3.75e-5`. Time-domain Matrix-Pencil plus Levenberg-Marquardt fits recover `M omega_220` to `0.184%` (RW) and `0.207%` (Zerilli) with `3.00e-4` time-domain isospectrality.
- **Negative control (`|R| > 1`).** Setting a superradiant Robin wall `R_wall = -1.15` injects energy at each reflection and drives exponential echo-train blowup by a factor of `1.079e12`.

Comparing the four horizon reflectivity laws reveals a sharp tension between thermodynamic damping and echo detectability:

1. **GR (`R = 0`).** Zero echo energy (`E_echo / E_QNM = 0`).
2. **Oshita-Wang-Afshordi Boltzmann reflectivity (`R_B(w) = -exp(-|w|/(2 T_H))`).** At the Schwarzschild QNM peak, `|R_B(omega_220)| = exp(-4 pi 0.37367168) = 0.009135`, suppressing the energy ratio to `E_echo / E_QNM = 1.873e-5`. Even for high-SNR benchmark events in ET (`100 M_sun` at `400 Mpc`, `SNR_QNM = 442.45`) and LISA (`1e6 M_sun` at `6700 Mpc`, `SNR_QNM = 443.54`), non-spinning Schwarzschild Boltzmann echoes yield `SNR = 2.122` and `2.019`, below a `5`-sigma detection threshold.
3. **`U_q(sl_2)_k` discrete area-transition comb (`omega_n = n * 0.47470 * sinc(pi/(k+2)) * kappa_H`).** At `k=4`, the fundamental comb spacing shifts down by `-4.51%` (`0.45330 kappa_H` under `Delta_q` sinc scaling) or by `-1.20%` (`0.46898 kappa_H` under exact Casimir `2 a_{1/2}`). For `R_0 = 0.85` at cavity length `wall_pos = 35 M`, increasing the broadening ratio `eta_broad = Gamma / Delta_omega` from `0.02` to `5.0` monotonically washes out both comb visibility `V_comb = sech(pi eta_broad)` (`0.9980` down to `3.01e-7`) and CFK discrete-absorption echo energy (`0.4819` down to `6.25e-14`), while the resonant-peak Airy variant rises from `0.0186` at `eta=0.02` to a peak `0.1884` at `eta=0.3353` before decaying to `2.69e-7` at `eta=5.0`. Extending the cavity length from `35 M` to the physical Planck-wall length `360 M` shifts CFK `E_echo / E_QNM` at `eta = 0.20` by `3.97%` (`0.2659` to `0.2765`).
4. **Microscopic broadening audit.** For `M in {10, 30, 100, 1e6} M_sun`, physical Planck-wall echo delays span `35.86 ms` (`27.89 Hz`), `108.87 ms` (`9.19 Hz`), `367.65 ms` (`2.72 Hz`), and `4039.4 s` (`0.248 mHz`), while horizon puncture counts reach `N_punc = 7.03e78` to `7.03e88`. Unprotected combinatorial transitions across `exp(S_BH)` microstates carry `log10(eta_broad) ~ S_BH / ln 10 ~ 4.56e78` at `10 M_sun`, extinguishing echoes completely. Only coherent collective `q`-braid transitions near Hawking (`eta_H = 0.3353`) or QNM (`eta_QNM = 0.7496`) widths sit inside the detectable phase space.

| Detector benchmark | `M` (`M_sun`) | `d_L` (`Mpc`) | Primary `SNR_QNM` | Schwarzschild Boltzmann `SNR` | Critical `eta_c` (`R_0 = 0.50`) | Critical `eta_c` (`R_0 = 0.85`) | Critical `eta_c` (`R_0 = 0.95`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| LIGO O4 | `10` | `400` | `0.49` | `0.001` | `0.000` (undetectable) | `0.000` (undetectable) | `0.000` (undetectable) |
| LIGO O5 | `30` | `400` | `9.25` | `0.038` | `0.000` (undetectable) | `0.000` (undetectable) | `0.000` (undetectable) |
| LIGO O5 (nearby) | `30` | `100` | `37.00` | `0.151` | `0.193` | `0.457` | `0.505` |
| LIGO O5 | `100` | `400` | `56.36` | `0.261` | `0.699` | `0.888` | `0.927` |
| ET-D | `30` | `400` | `64.47` | `0.260` | `0.538` | `0.740` | `0.780` |
| ET-D | `100` | `400` | `442.45` | `2.122` | `1.407` | `1.578` | `1.613` |
| LISA (`z ~ 1`) | `1e6` | `6700` | `443.54` | `2.019` | `1.319` | `1.490` | `1.526` |

Even in ET and LISA, Lyapunov-rate broadening (`eta_Lyap = 1/(gamma sqrt(3)) = 2.1066`) exceeds `eta_c` across all `R_0 <= 0.95` and erases echoes below `SNR = 5`.

![Horizon echo comb washout and detector SNR phase diagram](figures/fig2_rwz_echo_comb_and_snr_phase_diagram.png)

---

## 3. Unitary 14-qubit Page curve and Bekenstein remnant audit

[module1c_bounce_page_remnant_audit.py](module1c_bounce_page_remnant_audit.py) simulates an exact `d_tot = 2^14 = 16,384` unitary brick-wall `SU(4)` scrambling and sequential Hawking emission circuit (`max_unitary_norm_err <= 2.04e-14`), reproducing Page's analytical Haar entanglement formula within `0.0095 nats` (`peak S_rad = 4.3580 nats` at `t = 7`):

- **Full evaporation (`n_core = 0`).** Emitting all 14 qubits purifies the radiation state to `S_rad(14) = 0.0000 nats` (`< 1e-13`). Removing unitary scrambling yields `S_rad(t) = 0` everywhere (negative control).
- **Trapped bounce core (`n_core in {2, 4, 6}`).** Halting evaporation at `n_core` leaves `S_rad(inf) = S_core <= n_core ln 2`: measured entropies are `1.3857` (`n_core = 2`, cap `1.3863`), `2.7642` (`n_core = 4`, cap `2.7726`), and `4.0244 nats` (`n_core = 6`, cap `4.1589`).
- **Bekenstein bound audit at `A_min`.** Against a Planck-area bounce core `S_Bek = Delta_q(k)/(4G)` (`1.4241 nats` at `k=4`, `1.4913 nats` at `k=inf`), `n_core = 2` remains compliant, while `n_core = 4` and `n_core = 6` violate the bound across all `k` (`+1.273` and `+2.533 nats` excess at `k=inf`). Against the larger singlet-pair area `2 a_{1/2}(k)/(4G)` (`2.9467` to `2.9826 nats`), `n_core = 4` complies while `n_core = 6` still violates the bound (`+1.042 nats` excess).
- **Pre-bounce information release bottleneck.** Keeping trapped entropy below `Delta_q(inf)/(4G)` requires releasing at least `f_rel_min = 84.63%` (`85.32%` at `k=4`) of initial entropy before hitting the core in the 14-qubit circuit. For an astrophysical `10 M_sun` black hole (`S_BH0 = 1.0489e79 nats`), a Planck-area core holds at most `1.42e-79` of initial entropy (`f_rel_min = 1 - 1.42e-79`), and even an AOS macroscopic bounce throat (`r_min = 2.845e12 l_P`, `A_min/(4G) = 2.543e25 nats`) holds only `2.42e-54` of `S_BH0`.

![14-qubit Page curve and Bekenstein bound remnant audit](figures/fig3_page_curve_remnant_and_bekenstein_audit.png)

---

## 4. Formal verification, typography, and honest caveats

- **Pure `Init` Lean 4.36.0 (`ELAN_OFFLINE=1`).** [wave12_pillar1_bh_interior_theorems.lean](wave12_pillar1_bh_interior_theorems.lean) proves six `Int`-scaled algebraic theorems (`polymer_bounce_positive_radius_bounds_kretschmann`, `boltzmann_reflectivity_unitarity_no_ergo_blowup`, `broadening_washout_visibility_ceiling`, `broadening_cosh_visibility_monotone`, `remnant_bekenstein_entropy_obstruction`, and `echo_delay_logarithmic_wall_scaling`) with exit status `0`, zero `sorryAx`, zero warnings, and clean core axioms.
- **Publication figures.** [make_pillar1_figures.py](make_pillar1_figures.py) generates 300-dpi PNG, PDF, and SVG triplets under `figures/`, verified via `pdffonts` to embed strictly `ArialMT` and `Arial-BoldMT`.
- **Reproducibility.** Execute `pytest -p no:cacheprovider -v` on [test_wave12_pillar1.py](test_wave12_pillar1.py) to run live out-of-sample checks, Lean 4 compilation, font verification, strict JSON validation, and banned-token checks.

### Honest caveats

1. Both `mu-bar` and AOS use homogeneous Kantowski-Sachs minisuperspace effective constraints rather than full inhomogeneous 4D Lorentzian LQG dynamics; `mu-bar` suffers from the `p_b -> 0` horizon artifact and exits to a Nariai branch, while AOS introduces explicit `M`-dependent holonomy parameters `delta_b, delta_c ~ M^-1/3` to stabilize the horizon and enforce `M_WH / M_BH -> 1`.
2. The 1D Wheeler-DeWitt propagator in [module1a_interior_bounce_wdw.py](module1a_interior_bounce_wdw.py) is a phenomenological reduced log-radial Crank-Nicolson reflection model using `r_min(M, k)` as a boundary condition, rather than a full 2D polymer difference operator in `(b, c)`.
3. The six Lean 4.36.0 theorems verify integer-scaled algebraic scaling and monotonicity proxies (`K_r * r^6`, `r_bh * r_wall`, `(S_max - S_min)/(S_max + S_min)`, `4*G*S_Bek = A_min`, `c*dt`) rather than transcendental real-analysis ODEs or exponential functions.
4. Non-spinning Schwarzschild Boltzmann reflectivity suppresses echoes to `SNR <= 2.12`, and the LISA `z ~ 1` benchmark uses detector-frame mass `M = 1e6 M_sun` without explicit `(1+z)` source-frame redshifting; rapid Kerr spin (`a -> 1`) shifts Boltzmann damping near superradiant frequencies (`omega - m Omega_H`) and would raise Boltzmann echo SNR, which lies outside this Schwarzschild baseline.
5. Astrophysical observability of `U_q(sl_2)_k` echo combs requires coherent collective `q`-braid protection against generic `O(exp(S_BH))` microstate line broadening and effective broadening below `eta_c ~ 0.46..1.58`.
6. The Bekenstein obstruction at `r_min` assumes entropy inside the bounce throat scales with the minimal surface area `A_min / (4G)`; a long-lived large-volume white-hole remnant can evade an area bound at the throat only by decoupling interior spatial volume from throat area over a `~ M^2` to `~ M^4` white-hole lifetime.
