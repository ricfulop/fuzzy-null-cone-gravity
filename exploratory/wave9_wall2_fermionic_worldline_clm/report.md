# Wave 9 Wall 2: Unquenched dynamical fermions and (0+1)D worldline hopping in gauge-cooled NT Lorentzian CLM

## Executive summary and tiered verdict

We test whether two mechanisms beyond purely bosonic zero-dimensional Yang-Mills matrices produce emergent `SO(9) -> SO(3)` dimensional reduction or a parametrically separated massless spin-2 gap ($m_2 / m_0 \ll 1$) under gauge-cooled Nishimura-Tsuchiya (NT) Lorentzian Complex Langevin (CLM). Prong 1 couples unquenched holomorphic adjoint-Weyl and Majorana-Weyl fermions across $D \in \{4, 6, 10\}$. Prong 2 adds periodic `(0+1)D` nearest-neighbor worldline kinetic hopping with $N_t \in \{8, 16\}$ time slices in $D = 4$.

### Tiered verdict

1. Pre-flight exactness and singular-drift gating are verified. Holomorphic GPU fermion drift without complex conjugation agrees with central complex finite differences across $D \in \{4, 6, 10\}$ (`nt` and `euc` spinor contours) within `5.32e-09`, `SL(N, C)` conjugation invariance holds within `4.31e-14`, and $D=10$ skew-symmetry holds to `0.00`. All `12/12` small-mass negative controls ($m_f \in \{0.01, 0.02\}$ in $D=4, N=2,3,4$) fail the audit (`7/12` fail `singular_drift_free`, `5/12` fail `nns_ok` with $p_{\text{drift}} \le 2.46$).
2. Calibration against reweighted HMC succeeds cleanly on Euclidean spinors and exposes a borderline subsampling caveat on NT contours. On the `euc` contour with $\langle e^{i\phi}\rangle \ge 0.15$ (`4` runs), `t0.re`, `ts.re`, and `t2.re` all agree with HMC ($|z| \le 1.95$). Across all `15/36` `CLM_TRUSTED` runs, `t0.re` agrees within $|z| \le 2.32$. However, cross-model auditing uncovered that `cal_D4_N2_nt_eps0.60_mf0.50` ($\langle e^{i\phi}\rangle = 0.154$, $p_{\text{drift}} = 3.17$, flagged `CLM_TRUSTED`) disagrees on `ts.re` (`0.5165 +- 0.0646` vs HMC `0.8194 +- 0.0133`, $z = -4.59$), `t2.re` ($z = -4.43$), and `t0.im` ($z = +7.35$); dense resampling (`dtau0 = 2e-4`, `n_meas = 8000`) confirms that `stride = 5` subsampling missed rare singular-drift excursions (`p_drift = 2.65`, `sigma_min_min = 3.31e-4`).
3. Prong 1 production shows finite-$N$ fermionic anisotropy enhancement without large-$N$ spontaneous symmetry breaking or massless spin-2 separation across `275` ensembles (`67 CLM_TRUSTED`). Unquenched fermions lift $\lambda_3 / \lambda_4$ above bosonic baselines at fixed $N$, rising at $D=10, N=4, \epsilon=1.00$ from `1.396 +- 0.022` (bosonic) to `1.645 +- 0.041` (`nt`, $m_f = 2.0$), `1.674 +- 0.072` (`euc`, $m_f = 2.0$), and `1.857 +- 0.130` (`nt`, $m_f = 1.0$). Yet $\lambda_3 / \lambda_4$ decreases monotonically with $N$ in every trusted sequence (`1.645 -> 1.332 -> 1.252` in `D=10 nt`, `1.674 -> 1.323 -> 1.228` in `D=10 euc`, `2.292 -> 1.524 -> 1.343` in `D=6 nt`), while all `42/42` $D=10$ runs at $m_f \le 0.5$ hit `singular_drift_free = False`. Spin-2 gap ratios stay $O(1)$ across all `67` trusted runs: `SO(3)` $m_2 / m_0 \in [0.712, 1.561]$ (`D=4`: `0.712` to `1.038`; `D=6`: `0.748` to `1.014`; `D=10`: `0.764` to `1.561`) and full `SO(D-1)` $m_2 / m_0 \in [0.569, 2.269]$ (`D=6` minimum `0.586` at $N=8$; `D=10` minimum `0.569` at $N=8$).
4. Prong 2 worldline hopping stabilizes small-$\epsilon$ NT Langevin tails across `120` ensembles (`92 CLM_TRUSTED`), without causal `1/N` localization or a graviton pole. Free ($g_{\text{ym}} = 0$) chains match complex Fourier propagators within `0.0046` to `0.0093`, and `4/4` Euclidean interacting calibrations ($\langle e^{i\phi}\rangle = 1.000$) match HMC across both `t0` and `ts` ($\max|z| \le 1.58$). Raising $\kappa_{\text{hop}}$ increases $\epsilon = 0.40$ trusted yield from `0/8` ($\kappa_{\text{hop}} = 0.00$) to `8/8` at $\kappa_{\text{hop}} = 5.00$ (non-monotonically: `0/8, 4/8, 1/8, 5/8, 8/8`), where $p_{\text{drift}} \in [17.61, 24.86]$ (`[14.18, 24.86]` across all $\epsilon$). Band width $w_{\text{band}} / N$ increases from `[0.332, 0.341]` ($\kappa_{\text{hop}} = 0$) to `[0.389, 0.397]` ($\kappa_{\text{hop}} = 5.0$), approaching the random-matrix baseline `0.408` rather than `1/N`. Spin-2 gaps remain $O(1)$ (`m_2 / m_0` susceptibility in `[0.778, 2.139]` across all `92` trusted runs; `[0.810, 2.139]` for $\kappa_{\text{hop}} > 0$; `m2_over_m0_dir01` in `[0.390, 1.882]` on `75/92` runs; `m2_over_m0_eff` in `[0.334, 1.676]` on `79/92` runs).

---

## 1. Formulation and pre-flight verification

### 1.1 Holomorphic fermion matrix and three-part trust audit

For complexified traceless matrices $X_\mu = \sum_a z_\mu^a T^a$ ($z_\mu^a \in \mathbb{C}$), the adjoint fermion operator is built holomorphically in $z_\mu^a$ without `.conj()` calls:

$$M_{\text{reg}}(z) = \sum_{\mu=0}^{D-1} \left(\Sigma_\mu^{\text{cont}} \otimes \text{ad}(X_\mu)\right) + m_f R, \qquad S_F(z) = -c_f \log \det M_{\text{reg}}(z),$$

with $c_f = 1.0$ for $D \in \{4, 6\}$ and $c_f = 0.5$ for $D = 10$. Two spinor continuations are sampled: `nt` ($\Sigma_0(\epsilon) = -i e^{i\epsilon} \Sigma_E^0$) and `euc` ($\Sigma_0 = \Sigma_E^0$ with NT bosonic rotation). For $D = 10$, $R = i (\gamma^8 \gamma^9) \otimes I_{N^2-1}$ is skew-symmetric ($R^T = -R$) and unitary, preserving $\det M_{\text{reg}}(z) = (\text{Pf}\, M_{\text{reg}}(z))^2$.

An ensemble passes `CLM_TRUSTED` when three gates hold simultaneously:

1. NNS drift tail exponent $p_{\text{drift}} > 3.0$ or `exp_decay = True`.
2. Hermiticity norm $N_{\text{Herm}} = -\text{Tr}\!\left[(X_\mu - X_\mu^\dagger)^2\right] / (2 N D) < 2.5$ (and $2 N D N_t$ for worldlines) without second-half drift growth.
3. Singular-drift fermion floor when $c_f > 0$: $\sigma_{\min,\min} \ge 10^{-3}$, $\sigma_{\min,p01} \ge 5 \times 10^{-3}$, and zero samples below $10^{-3}$.

In the saved Modal JSON artifacts (`wave9_wall2_calibration_results.json`, `prong1_fermionic_clm_results.json`), `build_dual_trust_audit` originally grouped `(not singular_ok) or (not nns_ok)` under `CLM_UNTRUSTED_SINGULAR_DRIFT`; `170` of `182` flagged Prong 1 production runs failed `singular_drift_free = False` directly and `12` failed only `nns_ok`. That condition is fixed in [wave9_wall2_clm_sweep.py](wave9_wall2_clm_sweep.py) and covered by `test_dual_trust_status_classification_unit`, while the saved Modal JSON files are kept verbatim.

### 1.2 Offline pre-flight checks and GPU timing baseline

Offline `--local-smoke` checks on CPU `float64`/`complex128` give complex finite-difference drift errors between `4.51e-10` and `5.32e-09` across $D \in \{4, 6, 10\}$, `SL(N, C)` gauge-cooling invariance within `3.18e-15` to `4.31e-14` (`0.00e+00` on worldlines), and `D=10` skew-symmetry error `0.00`. An initial A100 benchmark recorded in [bench_gpu_timing.json](bench_gpu_timing.json) (prior to removing per-step `.item()` synchronization) measured `D10_N8_B8_dim1008 = 69.0 ms/step`, `D10_N6_B12_dim560 = 43.2 ms/step`, `D4_N12_B10_dim286 = 23.4 ms/step`, `D6_N8_B10_dim252 = 22.0 ms/step`, and `WL_D4_N12_Nt16_B10 = 7.0 ms/step`.

---

## 2. Prong 1: Calibration and production sweep (`D = 4, 6, 10`)

### 2.1 `D = 4` HMC calibration and subsampling caveat

Across `48` fermionic CLM runs and `36` sign-reweighted HMC runs at $N \in \{2, 3, 4\}$:

1. All `12/12` small-mass controls ($m_f \in \{0.01, 0.02\}$, $\epsilon = 0.60$) are rejected (`7/12` fail `singular_drift_free`, `5/12` fail `nns_ok`).
2. Among the `4` `euc` `CLM_TRUSTED` points with $\langle e^{i\phi}\rangle \ge 0.15$ (`N=2 eps=1.0 mf=0.5`, `N=2 eps=1.0 mf=0.2`, `N=2 eps=0.6 mf=0.5`, `N=3 eps=1.0 mf=0.5`), `t0.re`, `ts.re`, and `t2.re` match HMC within `0.10` to `1.95` combined standard errors ($\max|z|$ over all six real and imaginary components is `2.70` at $N=2$ and `3.98` on `ts.im` at $N=3$).
3. Three `nt` `CLM_TRUSTED` points near $p_{\text{drift}} \in (3.0, 3.3)$ diverge from HMC on `ts`, `t2`, or `t0.im`: `cal_D4_N2_nt_eps0.60_mf0.50` ($\langle e^{i\phi}\rangle = 0.154, p_{\text{drift}} = 3.17$, $z_{t_s}^{\text{re}} = -4.59$, $z_{t_0}^{\text{im}} = +7.35$), `cal_D4_N2_nt_eps0.40_mf0.50` ($\langle e^{i\phi}\rangle = 0.053, p_{\text{drift}} = 3.24$, $z_{t_s}^{\text{re}} = -4.67$), and `cal_D4_N4_nt_eps0.40_mf0.20` ($\langle e^{i\phi}\rangle = 0.008, p_{\text{drift}} = 3.03$, $z_{t_s}^{\text{re}} = -8.91$). Because `sigma_min` was recorded only every `5` Langevin steps in `cal`, borderline `nt` ensembles can pass `stride = 5` while failing under dense sampling. Meanwhile, manifestly untrusted singular-drift runs flag strong wrong convergence, such as `cal_D4_N2_nt_eps1.00_mf0.20` ($p_{\text{drift}} = 1.87$, $z_{t_0}^{\text{re}} = 7.45$).

### 2.2 Production sweep (`275` ensembles)

Status totals across `275` Prong 1 runs: `67 CLM_TRUSTED`, `182 CLM_UNTRUSTED_SINGULAR_DRIFT` (`170` with `singular_drift_free = False` and `12` with `nns_ok = False` only), `22 CLM_UNTRUSTED_NH_RUNAWAY`, and `4 CLM_UNTRUSTED_DRIFT_TAIL`.

| Sector | Total | Trusted | Bosonic | SUSY | `SO(3)` $m_2 / m_0$ | `SO(D-1)` $m_2 / m_0$ | $w_{\text{band}} / N$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `D = 4` ($N \in \{4,6,8,12\}$, $c_f=1$) | 116 | 26 | 10 / 16 | 16 / 100 | `0.712` to `1.038` | `0.712` to `1.038` | `0.248` to `0.353` |
| `D = 6` ($N \in \{4,6,8\}$, $c_f=1$) | 72 | 21 | 6 / 9 | 15 / 63 | `0.748` to `1.014` | `0.586` to `0.976` | `0.302` to `0.366` |
| `D = 10` ($N \in \{4,6,8\}$, $c_f=0.5$) | 87 | 20 | 7 / 9 | 13 / 78 | `0.764` to `1.561` | `0.569` to `2.269` | `0.325` to `0.424` |

Selected $\epsilon = 1.00$ `CLM_TRUSTED` ensembles in $D = 6$ and $D = 10$ (standard errors on $\lambda_3 / \lambda_4$ computed by quadrature from `se3` and `se4`):

| Ensemble ($\epsilon = 1.00$) | $N = 4$ $\lambda_3 / \lambda_4$ | $N = 6$ $\lambda_3 / \lambda_4$ | $N = 8$ $\lambda_3 / \lambda_4$ | $N = 8$ `SO(3)` $m_2 / m_0$ | $N = 8$ `SO(D-1)` $m_2 / m_0$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `bos_D6` ($c_f=0$) | `1.711 +- 0.047` | `1.375 +- 0.030` | `1.266 +- 0.014` | `0.921 +- 0.057` | `0.826 +- 0.029` |
| `susy_D6_nt` ($m_f=1.0$) | `2.292 +- 0.256` | `1.524 +- 0.046` | `1.343 +- 0.029` | `0.909 +- 0.100` | `0.702 +- 0.051` |
| `susy_D6_euc` ($m_f=1.0$) | `2.028 +- 0.145` | `1.532 +- 0.052` | `1.335 +- 0.029` | `0.851 +- 0.112` | `0.586 +- 0.062` |
| `bos_D10` ($c_f=0$) | `1.396 +- 0.022` | `1.236 +- 0.016` | `1.166 +- 0.014` | `0.914 +- 0.046` | `0.724 +- 0.042` |
| `susy_D10_nt` ($m_f=2.0$) | `1.645 +- 0.041` | `1.332 +- 0.022` | `1.252 +- 0.029` | `0.811 +- 0.090` | `0.645 +- 0.037` |
| `susy_D10_euc` ($m_f=2.0$) | `1.674 +- 0.072` | `1.323 +- 0.020` | `1.228 +- 0.027` | `0.955 +- 0.129` | `0.569 +- 0.048` |
| `susy_D10_nt` ($m_f=1.0$, $N=8$ untrusted) | `1.857 +- 0.130` | `1.418 +- 0.045` | untrusted | untrusted | untrusted |

![Prong 1 calibration, dual audit, and spectra](figures/fig1_fermionic_nt_clm_calibration_and_audit.png)

---

## 3. Prong 2: `(0+1)D` worldline hopping sweep (`D = 4, N_t \in \{8, 16\}`)

The worldline kinetic term $S_{\text{kin}} = \frac{1}{2} N \kappa_{\text{hop}} \sum_t [\phi_0 \text{Tr}(\Delta X_0^2) + \phi_s \sum_i \text{Tr}(\Delta X_i^2)]$ ($\phi_0 = i e^{-i\epsilon}$, $\phi_s = -i e^{i\epsilon}$) preserves global `SL(N, C)` gauge cooling (`0.00e+00` action drift). At $g_{\text{ym}} = 0$, CLM matches exact Fourier propagators within `0.0051` ($N=3$) and `0.0056` ($N=4$) for `t0.re` and `0.0093` ($N=3$) and `0.0046` ($N=4$) for `ts.re`. Interacting Euclidean calibrations (`4/4`, $\langle e^{i\phi}\rangle = 1.000$) agree with HMC across both `t0` and `ts` ($\max|z| \le 1.58$), while NT $\epsilon = 1.00$ calibrations exhibit severe reweighting overlap loss ($\langle e^{i\phi}\rangle \in [0.004, 0.028]$).

Across `120` production ensembles (`92 CLM_TRUSTED`, `27 CLM_UNTRUSTED_DRIFT_TAIL`, `1 CLM_UNTRUSTED_NH_RUNAWAY`):

| $\kappa_{\text{hop}}$ | Trusted (all $\epsilon$) | Trusted ($\epsilon = 0.40$) | $w_{\text{band}} / N$ (trusted) | `m_2 / m_0` susc (trusted) |
| :---: | :---: | :---: | :---: | :---: |
| `0.00` | `10 / 24` | `0 / 8` | `0.332` to `0.341` | `0.778` to `1.268` |
| `0.25` | `20 / 24` | `4 / 8` | `0.343` to `0.353` | `0.810` to `0.918` |
| `1.00` | `17 / 24` | `1 / 8` | `0.369` to `0.379` | `0.832` to `2.139` |
| `2.50` | `21 / 24` | `5 / 8` | `0.382` to `0.388` | `0.868` to `1.428` |
| `5.00` | `24 / 24` | `8 / 8` | `0.389` to `0.397` | `0.891` to `1.190` |

![Prong 2 worldline hopping causality and spin-2 gap](figures/fig2_worldline_hopping_causality_and_spin2.png)

---

## 4. Formal verification (Lean 4.36.0)

The standalone pure-`Init` module [wall2_wave9_fermion_worldline_theorems.lean](wall2_wave9_fermion_worldline_theorems.lean) compiles with zero warnings, zero `sorry`, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), proving:

1. `Wave9Wall2.holomorphic_jacobi_and_sl2_invariance`
2. `Wave9Wall2.singular_drift_inverse_gap_bound`
3. `Wave9Wall2.worldline_chain_sparsity_and_kinetic_positivity`
4. `Wave9Wall2.so9_to_so3_anisotropy_separation`
5. `Wave9Wall2.spin2_quadrupole_trace_positivity_and_gap`
6. `Wave9Wall2.dual_trust_conjunction_exclusion`

---

## 5. Reproducibility and artifacts

All JSON deliverables use `allow_nan=False`, match byte-for-byte between the repository directory and the local scratch mirror `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave9-wall2-fermionic-worldline-clm-2026-12-01`, and both PDFs embed `ArialMT` and `Arial-BoldMT` fonts only.

1. Simulation and GPU sweep: [wave9_wall2_clm_sweep.py](wave9_wall2_clm_sweep.py)
2. Offline CPU verification suite: [test_wave9_wall2.py](test_wave9_wall2.py) (`PYTHONDONTWRITEBYTECODE=1 pytest -p no:cacheprovider -v`)
3. Figure generator: [make_wave9_wall2_figures.py](make_wave9_wall2_figures.py)
4. Decision trail: [decisions.tsv](decisions.tsv)
5. JSON outputs: [bench_gpu_timing.json](bench_gpu_timing.json), [wave9_wall2_calibration_results.json](wave9_wall2_calibration_results.json), [prong1_fermionic_clm_results.json](prong1_fermionic_clm_results.json), and [prong2_worldline_clm_results.json](prong2_worldline_clm_results.json)
6. Figures: [fig1_fermionic_nt_clm_calibration_and_audit.pdf](figures/fig1_fermionic_nt_clm_calibration_and_audit.pdf) and [fig2_worldline_hopping_causality_and_spin2.pdf](figures/fig2_worldline_hopping_causality_and_spin2.pdf)
