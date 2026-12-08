# Methods & Reproducibility Protocol — Wave 30 Track W30-Q (`N5b`)

## 1. Frozen Gate & Provenance Architecture

All decision thresholds, primary experimental bounds, SHA-256 input pins, and the fail-closed three-way verdict function (`SURVIVOR_STRING_QUINTESSENCE_N5B`, `SCOPED_OBSTRUCTION_STRING_QUINTESSENCE_N5B`, `HOLD_EXACT_OPEN_GAP`) were committed in Task-0 (`b8338d72c5749792410106ae59139db2203b55fd`) prior to running any Pillar 1–4 calculation:

- `design_gate.json` (SHA-256 `ca758e1ed914d57850284d00dca248e99d62c9ecf01bae39dfde5ba5435d222a`)
- `verdict.py` (SHA-256 `1cc0ea50658336a6b39cd9a25584923a40194d21e23d873ce2a8da6449dc1066`)
- `test_gate.py` (SHA-256 `a64c0273be940897dc1a254ce7b25a3f1a70110add43e7364d7e9ab4e011b12f`)

All nine upstream Wave 25 files (`5` in `exploratory/wave25_E_bao_cpl/` and `4` Link-1 handoffs in `wave25_A5`, `wave25_A1c`, `wave25_A2d`, `wave25_A3g`) are verified read-only by SHA-256 against `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`. Quarantined commits `c3c4dca`, `a0a5f68`, and `417c8be` are verified non-ancestors (`git merge-base --is-ancestor` exits `1`). Refuted `W26-1` (`ab0ae252`) is never imported, read, or cited as valid.

## 2. Pillar 1 — 120-Digit String Potential Slopes (`p1_string_slopes.py`)

Evaluated at `mp.dps = 120` in reduced Planck units ($M_P = (8\pi G)^{-1/2} = 2.43536 \times 10^{18}\,\text{GeV}$):
1. **Asymptotic runaways:** Exact Kähler-metric contraction $\epsilon = \epsilon_s + \frac{1}{4}(\partial_{\tau^a}\ln V)K^{a\bar b}(\partial_{\tau^b}\ln V)$, $\lambda = \sqrt{2\epsilon}$, verifying the no-scale Euler identity $K^{a\bar b}K_a K_{\bar b} = 3$ to `< 1e-120` across Type IIB (`2112.10779`), Type IIA (`0711.2512`), Heterotic, Shiu–Tonioni–Tran (`2303.03418`/`2306.07327`), and Hebecker–Schreyer–Venken $D = 4+k$ decompactification (`2306.17213`, $\lambda_{{\rm dS}_{4+k}} = \sqrt{2k/(k+2)} < \lambda_{\rm KK=H} = \sqrt{2(k+2)/k}$).
2. **K3/$T^4$-fibred CY3 (`2112.10783` Sec. 3.4):** Explicit verification of the canonical basis $\tau_1 = e^{\sqrt{2/3}\chi + (2/\sqrt{3})\phi}$, $\tau_2 = e^{\sqrt{2/3}\chi - (1/\sqrt{3})\phi}$ (`2 J^T G_log J = I_2` residual `1.94e-121`), Sylvester positivity of the full $3\times 3$ Swiss-cheese Kähler metric at $\mathcal{V}_E = 5000$, positive-definite orthogonal $(\mathcal{V}_E, \tau_s)$ LVS Hessian, and exact Light-Volume/KL/CMP exponent gaps plus F-term overshoot (`1909.08625`).
3. **Hyperbolic-plane two-field dynamics (`2206.10649`):** Exact derivation and verification of the non-geodesic fixed point $\epsilon_{\rm NG} = 3k_2/(k_2+2k_1)$, $w_{\rm NG} = (k_2-2k_1)/(k_2+2k_1)$ (exists iff $k_2(k_2+2k_1) > 6$).
4. **Hilltop / $S$-dual lifetime (`2112.10783` Sec. 4, `2503.19428`):** Axion WGC $f_a S_{\rm inst} \le M_P$ with $\Lambda^4 = M_P^2 m_{3/2}^2 e^{-S_{\rm inst}} = \rho_{\rm DE}/2$, computing growing-mode exponent $\alpha_+ = (-3 + \sqrt{9 + 12|\eta_V|})/2$ and stochastic inflationary ceiling $H_{\rm inf} \le 2\pi f_a e^{-\alpha_+}$.

## 3. Pillar 2 — Fifth-Force & $\dot\alpha/\alpha$ Audit (`p2_fifth_force_alpha_audit.py`)

Uses Damour–Donoghue (`1007.2792`) conventions $\phi_{\rm DD} = \sqrt{4\pi G}\,\varphi_{\rm can} = \varphi_{\rm can}/(\sqrt{2}M_P)$, $d_X = \sqrt{2}\beta_X$, $\Delta Q'_{\hat m}(\text{Pt}-\text{Ti}) = 3.33 \times 10^{-3}$, $\Delta Q'_e(\text{Pt}-\text{Ti}) = 2.05 \times 10^{-3}$, $Q'_e(\text{Earth}) = 1.673 \times 10^{-3}$, QCD RG factor $K_{\rm QCD} = 40$, and exact Pillar 3 120-digit velocities $|\dot\phi_0 / M_P| = H_0\sqrt{3\Omega_{\phi,0}(1+w_0)}$ and excursions $\Delta\phi(z)/M_P$ to evaluate:
- MICROSCOPE Ti-Pt (`2209.15487`, $|\eta| \le 7.0 \times 10^{-15}$ at $2\sigma$, plus $1.5 \times 10^{-15}$ benchmark),
- Cassini PPN ($|\gamma - 1| = 2 d_g^2 / (1 + d_g^2) \le 2.3 \times 10^{-5}$),
- PTB Yb$^+$ optical clocks (`2301.03433` Eqs. 9–10: $|\dot\alpha/\alpha| \le 6.8 \times 10^{-19}\,\text{yr}^{-1}$ and $|c^2 d\ln\alpha/d\Phi_\odot| \le 8.4 \times 10^{-9}$ at $2\sigma$),
- Oklo (`1503.06011`, $|\Delta\alpha/\alpha| < 1.1 \times 10^{-8}$ at $z = 0.14$), Quasar (`2409.01554`, $10^{-6}$ at $z = 1.5$), CMB (`2307.06768`, $2 \times 10^{-3}$ at $z = 1100$), and BBN (`2305.15849`, $2 \times 10^{-2}$ at $z = 10^9$).

Evaluates tree-level Weyl/gauge couplings (`S1`–`S3`), Kaplunovsky–Louis 1-loop QED Weyl anomaly, 1-loop string thresholds $\alpha/(4\pi)$ (`S4`–`S5`), and irreducible 1-loop $S$-$\tau_2$ Kähler mixing (`1811.10633` Eq. 3.99: $|\zeta| = \lambda_2 / (\sqrt{6}\tau_2)$, $\lambda_2 = g_s / (16\pi^2)$, `S6a`–`S6b`).

## 4. Pillar 3 — 120-Digit Coupled Thawing ODE & Direct DESI DR2 `E-BAO` (`p3_coupled_ebao_cosmology.py`)

Integrates the flat-FLRW autonomous system $(x, y, \Omega_r, \phi/M_P, \ln E)$ from $N = \ln a = -15$ (deep radiation domination) to $N = 0$ via 4th-order Runge–Kutta shooting. Profiling over $(\Omega_m, h, \omega_b)$ on the 13-point SHA-256-pinned DESI DR2 BAO+BBN likelihood uses `CubicSpline` interpolation of $\ln E(N)$ and 48-node Gauss–Legendre quadrature for $I_c(z) = \int_0^z dz'/E(z')$, calibrated against Wave 25 `E-BAO` G2b ($\Lambda$CDM $|\Delta\chi^2| = 3.84 \times 10^{-7}$). Every key benchmark is re-solved at `mp.dps = 120` (shooting residual `< 1e-45`, kinematic identity residual `< 1e-45`).

## 5. Pillar 4, Independent Cross-Check, Lean 4.36.0, & Figures

- `p4_link1_and_verdict.py`: Verifies `9/9` Wave 25 SHA-256 pins, scores EFT benchmarks on audited `A5`/`A1c`/`A2d`/`A3g` (`w26_1_used = false`), and runs frozen `verdict.judge_track_w30_q`.
- `crosscheck_independent.py`: AST-audited zero local imports, 80-digit independent recomputation of `16` checks (`max_rel_err = 5.154e-15 <= 1e-9`).
- `lean/Wave30TrackQStringQuintessence.lean` + `lean_verify.py`: Standalone Pure-`Init` Lean 4.36.0 (`-j1`), `18` theorems (`11` axiom-free), `0` external imports, `0` `Classical.choice`, `0` `native_decide`, `0` `sorry`, `0` warnings, `10/10` live mutations rejected.
- `make_figures.py`: Generates 300-dpi PNG and Arial-only PDF figures verified via `pdffonts` (`ArialMT`, `Arial-BoldMT`).

## 6. Exact Single-Threaded Local Reproduction

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
# Full regeneration from scratch (~90s single-thread local CPU):
nice -n 19 python3 exploratory/wave30_Q_string_quintessence_fifth_force_alpha/reproduce.py
# Deterministic verification, Task-0 freeze diff, Lean 4.36.0 + 10 mutations, and hygiene check:
nice -n 19 python3 exploratory/wave30_Q_string_quintessence_fifth_force_alpha/reproduce.py --check
# Strict warning-free test suite:
nice -n 19 python3 -m pytest -p no:cacheprovider -W error -v exploratory/wave30_Q_string_quintessence_fifth_force_alpha/
```
