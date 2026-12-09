# D4 notes: independent inflation engine `inflation2f.py`

Scope: the engine behind amend triggers A1(ii) and A2 and probes P1b and P1c of `design_gate.json`.
It is a classical Einstein-frame background plus linear-perturbation (Mukhanov-Sasaki) computation
with RG-improved tree-level quartics. It is a limited EFT check of the W48 inflation pillar, not a
statement about full non-perturbative 4D quantum-gravity consistency. The RG scale `mu` used here
is a running scale of the matter couplings; it is not either paper's regulator and not the running
scale `k` of those papers. The module was written from scratch and imports nothing from the W47 or W48
lanes. W48 numbers are used only as printed comparison targets.

## Model and conventions (M_P = 1 inside the solver, M_P = 2.43536e18 GeV)

- Jordan potential `V = lH h^4/4 + lHS h^2 s^2/4 + lS s^4/4`, with `Omega = 1 + xi_H h^2 + xi_S s^2`.
- Einstein frame: `U = V / Omega^2` and `G_IJ = delta_IJ/Omega + 6 xi_I xi_J phi_I phi_J / Omega^2`.
- Field-space Ricci scalar (closed form, derived symbolically and checked in the tests against
  finite-difference Christoffels; MTW sign, so a sphere has R > 0):
  `R = 2 [xi_H + xi_S + 6 xi_H xi_S + 2 xi_H xi_S (1+6 xi_H) h^2 + 2 xi_H xi_S (1+6 xi_S) s^2
  + xi_H^2 (xi_S - xi_H)(1+6 xi_H) h^4 + xi_S^2 (xi_H - xi_S)(1+6 xi_S) s^4] / D^2`,
  where `D = 1 + xi_H (1+6 xi_H) h^2 + xi_S (1+6 xi_S) s^2`.
- Running: `t = ln(mu/GeV)`, with `mu = M_P r / sqrt(Omega)` (einstein) or `M_P r` (jordan) and
  `r = sqrt(h^2 + s^2)`. The t-dependence enters U_I and U_IJ through `t_I` and `t_IJ` (chain rule with
  the first and second t-derivatives of a not-a-knot cubic spline). Outside the table the end values
  are used and the t-derivatives vanish (clamped). **Jordan: `mu_* = M_P r_* ~ 1.5 M_P` lies above a
  table that ends at ln M_P, so that run sits on the clamp.**
- Background in e-folds N: `D_N phi'^I = -(3 - eps)(phi'^I + G^IJ U_J / U)`,
  `eps = (1/2) G_IJ phi'^I phi'^J`, `H^2 = U / (3 - eps)`.
- End of inflation: the first upward crossing of `eps_H = 1` that follows at least 1 e-fold of
  `eps_H < 1`. This gate stops a non-inflating transient from being taken for the end, for example a
  released heavy-direction offset. `N_total` counts from the last `eps_H >= 1` moment before inflation
  (or from the start). The starting radius is chosen by a secant in r^2 so that
  `N_total` is in `[max(N_list)+10, max(N_list)+16]`. The start is on the slow-roll attractor if that gives
  `eps < 0.1`, otherwise from rest (the 0.05 rad heavy offset).
- `N_*` means e-folds of the exact background before that end. The pivot is `k_* = a(N_*) H(N_*)`.

## Observables

- Potential slow roll at phi_*: `A_s_sr = U/(24 pi^2 eps_V)`, `n_s_sr = 1 - 6 eps_V + 2 eta_V`,
  `r_sr = 16 eps_V`. In two-field runs eta is taken along the gradient direction.
  `alpha_s_sr = d n_s_sr / d ln k` along the trajectory, with `d ln k = (1 - eps_H) dN`.
- Hubble-flow first order at phi_*: `A_s_hf = H^2/(8 pi^2 eps_H)`, `n_s_hf1 = 1 - 2 eps_H - eps_2`,
  `r_hf1 = 16 eps_H` and `eps_2 = d ln eps_H / dN`. **W48's printed "slow-roll" numbers match this
  convention, not the potential one** (test 5).
- Mukhanov-Sasaki, single field: `R'' + (3 - eps + eps_2) R' + (k/aH)^2 R = 0`.
- Mukhanov-Sasaki, two field: the covariant flat-gauge system in e-folds,
  `D_N Q = Q' + Gamma Q`, `D_N P = -(3 - eps) P - (k/aH)^2 Q - (M/H^2) Q`, with
  `M^I_J/H^2 = G^IK nabla_K nabla_J U / H^2 + (R/2)(2 eps delta^I_J - phi'^I phi'_J)
  + (3 - eps) phi'^I phi'_J + (U^I phi'_J + phi'^I U_J)/H^2`. That is the
  `-R^I_LMJ phi^L phi^M - a^-3 D_t(a^3 phi^I phi_J / H)` form worked out in 2D.
  - Two quantum realizations are evolved, plus the tensor mode
    `T'' + (3 - eps) T' + (k/aH)^2 T = 0`.
  - `R = phi'_J Q^J / (2 eps)` and `S = e_s.Q / sqrt(2 eps)`, with `e_s` the G-orthonormal normal to
    the velocity.
  - `P_X = H_*^2 |X~|^2 / (4 pi^2)` with `X~ = X sqrt(2 k^3) / H_*`, and `P_t = 2 H_*^2 |T~|^2 / pi^2`.
  - `beta_iso = P_S/(P_S + P_R)` at the end of inflation.
- Initial state: adiabatic (first-order WKB) vacuum at `k/(aH) = X_START = 200` along each eigen-direction
  of the frame mass matrix. Frequencies are
  `w^2 = (k/aH)^2 - (2 - eps) + mu_a^2` (fields and tensor) and
  `w_R^2 = (k/aH)^2 - z''/(z (aH)^2)` (single-field R). The derivative term `-w'/(2w)` is included. For
  light modes this reduces to Bunch-Davies with the `1 - i/(k tau)` correction. For the heavy h direction
  it is the massive adiabatic vacuum.
- `n_s` and `alpha_s` are central differences in ln k with step `DLNK = 0.4` around `k_*`; `r = P_t/P_R` at `k_*`.

## Numerics

- Background: DOP853 with rtol 1e-10 and atol 1e-13, dense output.
- Modes: LSODA (`odeint`) with rtol 1e-8 and atol 1e-11 for mode amplitudes O(1)-O(200). The background
  is co-evolved inside each mode solve (atol 1e-14), so no interpolation enters.
- The h direction is very heavy on the valley: `m_h^2/H^2 ~ 6 lHS xi_S / lS - 12 xi_H ~ 1.26e5`
  (computed exactly: 1.2776e5, so m/H = 357.4 at N_* = 55). The two-field system is therefore highly
  oscillatory: about 4.2 s and 4.6e5 RHS calls per mode on one core. The heavy realization decays like
  a^-3/2, so `beta_iso` comes out at the integrator floor (~3e-29, set by MODE_ATOL). The analytic WKB
  value is `~ (eps_*/eps_end)(H/m) e^{-3 N_*} ~ 1e-78`, effectively zero.
- Couplings: `Couplings(t, lH, lHS, lS)` takes a cubic spline of the table. `Couplings.constant(...)` gives
  constant couplings. `swapped()` exchanges lH and lS, which maps a Higgs-direction run onto the valley code.

## Validation summary (`results/inflation2f_validation.json`)

| test | what | result |
|---|---|---|
| 1 | phi^4, xi = 1e-6 | n_s_sr agrees with `1 - 3/(N_SR + 1)` to 8e-6, and r_sr with `16/(N_SR + 1)` to 4e-4 relative. The exact-background N exceeds the slow-roll count by 1.0 (N_SR = N - 1.02 at N = 55). MS: `(n_s - (1 - 3/N)) N^2 = -1.7` and `(r/(16/N) - 1) N = -1.1`. |
| 2 | xi = 1e4, lambda = 0.1 | `(n_s_sr - (1 - 2/N)) N^2 = 1.1-1.2`, the MS version 3.8 (second-order shift). `r_sr/(12/N^2) - 1 = -0.07` and `A_sr/A_lead - 1 = +0.05`; both are O(1/N). |
| 3 | MS vs Stewart-Lyth | `A_ms/(A_hf [1 - 2(C+1) eps_1 - C eps_2]) - 1`: 7e-5 (phi^4), 7e-4 (xi = 1e4), 6.9e-4 (W48 benchmark), which equals the second-order SL term `(C^2/2 + pi^2/8 - 1) eps_2^2`. Against the potential `A_sr` the ratio differs by the first-order factor `A_hf/A_sr` (1.0118 at the benchmark). |
| 4 | two field vs single | valley (alpha0 = pi/2): A_s 1.6e-7 rel, n_s 6e-8 abs, r 2e-9. Higgs direction (lHS = xi_S = 0, alpha0 = 0): A_s 7e-6, n_s 1e-6, with a massless spectator giving beta_iso = 0.010. |
| 5 | W48 benchmark (diagnostic) | see below |
| 6 | valley stability | released from rest at alpha0 = pi/2 - 0.05: h/s at N_* = 50, 55, 60 = -3.6e-16, -9.3e-13, 2.1e-9, so the valley relaxes. Isocurvature mass `m^2/H^2 = 1.279e5, 1.278e5, 1.276e5`. MS at N_* = 55 matches the valley start to 1e-8. |
| conv | tolerance halving / doubling X_START | single field: dA 2e-7 / 1e-6, dn_s 1.6e-7 / 5e-7. Two field: dA 8e-8 / 2e-6, dn_s 2e-8 / 4e-7. |

### Test 5: constant couplings equal to W48's horizon-exit values (xi_H = 1, xi_S = 33.812109985)

| N_* = 55 | W49 two field | W48 printed | difference |
|---|---|---|---|
| A_s MS | 2.155555e-9 | 2.1557109e-9 | -7.3e-5 rel |
| n_s MS | 0.9648956 | 0.9648969 | -1.3e-6 |
| r MS | 0.0035670 | 0.0035674 | -1.0e-4 rel |
| alpha_s MS | -6.212e-4 | -6.2048e-4 | -7e-7 |
| A_s hf / sr(pot) | 2.100528e-9 / 2.076006e-9 | 2.1004446e-9 | +4.0e-5 / -1.16e-2 rel |
| n_s hf1 / sr(pot) | 0.9644427 / 0.9640252 | 0.9644339 | +8.9e-6 / -4.1e-4 |
| r hf1 / sr(pot) | 0.0036610 / 0.0037039 | 0.0036612 | -5.6e-5 / +1.17e-2 rel |
| beta_iso | ~3e-29 (floor) | 3.509e-8 | physical value ~1e-78 |

At N_* = 50 and 60, the MS n_s differs by -1.5e-6 and -1.1e-6, and r by -1.1e-4 and -0.9e-4 relative.
With the running `lS(t) = 5.3442092821e-7 (1 + 0.0024 (t - t_*))`, the differences at N_* = 55 are:
MS A_s -1.1e-4, n_s -2.0e-6, r -4.9e-5; Hubble-flow A_s +3.6e-6, n_s +8.2e-6. The `xi_S` tuning at
constant `lS = 5.3442092821e-7` gives 33.6179 (sr, potential), 33.8164 (hf) and 34.2576 (ms), against
W48's 33.8121.

Jordan prescription, same slope (`mu_*` goes from 4.16e17 GeV in the Einstein frame to 3.69e18 GeV,
which is 1.51 M_P). Shifts relative to Einstein at N_* = 55:

| table | A_s MS | n_s MS | r MS |
|---|---|---|---|
| extrapolated linearly to ln M_P + 3 | -3.95% | +7.7e-4 | +1.7e-4 |
| clamped at ln M_P (lambda_S constant above M_P) | +1.33% | +1.57e-4 | -3.1e-5 |
| W48 printed | +1.46% | +1.75e-4 | -3.5e-5 |

The clamped case reproduces W48's Jordan shift closely. W48's Jordan variant is therefore evaluated
mostly on the clamp above M_P, where its RGE table ends. The sign and size of the Jordan shift depend
on how lambda_S is continued above M_P (an inference from these two runs). Compare it with the real RGE
table and do not read it as a prescription effect.

## Timings (one core, local python 3.13; the Spark stack is about the same)

- `single_field_valley` (MS, 3 N values): 0.25 s.
- `tune_xi_single`: sr or hf 0.3 s, ms 0.7 s; 2-3 s at extreme lambda (19-21 evaluations).
- `two_field` (MS): about 13 s per N value on the valley, about 40 s for 3 N values.
- `two_field` background with the 0.05 rad offset: 7 s.
- Full `--validate`: about 3 min. `pytest -W error tests/test_inflation2f.py`: about 43 s.

## API (as implemented)

- `MP = 2.43536e18`
- `Couplings(t, lH, lHS, lS)`, `Couplings.constant(lH, lHS, lS)`, `__call__(t) -> (lH, lHS, lS)`,
  `eval_d(t) -> (values, d/dt, d2/dt2)`, `swapped()`
- `mu_of(r, Omega, prescription)`
- `single_field_valley(coup, xi_S, N_list=(50, 55, 60), prescription="einstein", ms=True)`. Each per-N
  block holds the required keys plus `A_s_hf`, `n_s_hf1`, `r_hf1`, `A_s_sl1`, `eps_H_star`, `eps2_star`,
  `A_t_ms` and `n_t_ms`. The top level holds `N`, `N_total`, `ok`, `reason` and `Lambda_uni_GeV`, plus
  `N_begin` and `s_start`.
- `tune_xi_single(coup, target_As=2.10e-9, N_star=55, convention="sr"|"hf"|"ms", prescription="einstein")`
  returns `{xi_S, A_s, converged, iterations}`.
- `two_field(coup, xi_H, xi_S, alpha0=pi/2, N_list=(50, 55, 60), prescription="einstein", ms=True, r0=None)`.
  Each per-N block holds the required keys plus `A_s_hf`, `n_s_hf1`, `r_hf1`, `eps2_star`, `n_t_ms`,
  `P_iso`, `P_cross`, `m2_eig_over_H2`, `m2_iso_over_H2` and `M_frame_over_H2`. The top level holds
  `N`, `N_total`, `ok`, `reason`, `Lambda_uni_GeV` and `valley_relaxed`, plus `N_begin` and `r_start`.
- Failures do not raise. They return `ok = False` with a `reason` string.

## For the lead

- To mimic W48's "slow-roll A_s tuning", use `convention="hf"`, since W48's printed slow-roll numbers are
  Hubble-flow first-order quantities. For the A2 slow-roll clause, compare W48's printed sr values with
  `A_s_hf`, `n_s_hf1` and `r_hf1`. `A_s_sr`, `n_s_sr` and `r_sr` are the potential slow-roll quantities,
  1.2% and 4e-4 away at the benchmark, purely from convention.
- The engine's `beta_iso` is a numerical floor. A gate on `beta_iso` should treat any value below about 1e-20 as zero.
