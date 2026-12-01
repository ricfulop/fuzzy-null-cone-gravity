# Observer-Dressed Crossed-Product Resolution of Lorentz Covariance, Virtual-State Shift, and Type $\mathrm{II}_1$ GSL Unification

## 1. Verdict & Significance

Unitary observer-clock crossed-product dressing ($U = \exp(-i\hat{Q}_{\mathrm{grav}} \otimes \hat{p}_q)$, total dressed budget $\hat{Q}_{\mathrm{tot}} = \hat{Q}_{\mathrm{grav}} + \hat{q}$) **exactly eliminates** Paper II's Proposition 3 finite-budget Lorentz boost compression defect and Proposition 2 interacting $1 \leftrightarrow 2$ Wigner-$6j$ virtual-state shift in the Type $\mathrm{II}_\infty$ regime, and **simultaneously** resolves the finite-trace Type $\mathrm{II}_1$ ($q \ge 0$) clock-floor obstruction when the clock wavepacket is smoothly peaked away from $q = 0^+$ via Gamma thermal profiles $f_k(q) \propto q^{k/2} e^{-\beta q / 2}$. Crucially, raising $k$ from $k = 0$ (Paper II Wave 5 bare Boltzmann clock) to $k = 28$ at fixed $\beta = 1.0$ creates **zero thermodynamic trade-off**: it crushes the two-body IR graviton $(j_1=2, j_2=3)$ boost defect by $8.5 \times 10^7\times$ while tightening the agreement between exact Type $\mathrm{II}_1$ modular entropy shifts $\Delta S_{\mathrm{II}_1}$ and the Generalized Second Law $\Delta S_{\mathrm{gen}} = \Delta\langle A/4G\hbar\rangle + \Delta S_{\mathrm{bulk}} > 0$ by $57\times\text{–}135\times$ across all tested horizon pulses.

**Honest scope & limitations:** This result resolves the **kinematical budget-truncation obstructions** formulated in Paper II Propositions 2 and 3 (combining finite Type $\mathrm{II}_1$ trace, Lorentz boost covariance, full virtual resolvent closure, and the Generalized Second Law within a bounded total clock-plus-graviton algebra). It does **not** constitute a two-loop gravitational UV completion or resolve dynamical horizon backreaction beyond the semiclassical crossed-product regime.

---

## 2. Formal Lean 4.36.0 Proof (`observer_dressed_prop3.lean`)

All five operator-algebraic theorems compile cleanly under Lean `4.36.0` (`LEAN_OK`, zero external dependencies beyond Lean core `Init`, zero `sorry`, zero custom axioms) in [`observer_dressed_prop3.lean`](../../verification/sprint2_20261130/observer_dressed_prop3/observer_dressed_prop3.lean):

| Theorem | Exact Formalized Content | Role |
|---|---|---|
| `unitary_dressing_preserves_commutator` | $[U^{-1} K_x U,\; U^{-1} K_y U] = U^{-1}[K_x, K_y]U$ | Preserves exact Lorentz algebra under dressing |
| `dressed_commuting_projector_zero_defect` | $[P, K_x]=[P, K_y]=0 \implies D_{xy}(P)=0$ | Exact Type $\mathrm{II}_\infty$ covariance for $P_{\mathrm{cov}} = \mathbf{1}_{\hat{Q}_{\mathrm{tot}} \le B_{\mathrm{tot}}}$ |
| `prop3_compression_identity` | $D_{xy}(P) = -Px(1-P)yP + Py(1-P)xP$ | Exact identity for arbitrary idempotent $P^2=P$ |
| `typeII1_floor_defect_decomposition` | Splitting $P_{\mathrm{II}_1}=P_{\mathrm{cov}}P_{\ge 0}$ isolates $D_{xy}(P_{\mathrm{II}_1})$ purely onto $1 - P_{\ge 0}$ | Proves finite trace $B_{\mathrm{tot}}$ causes zero bulk defect; all leakage sits at clock floor $q=0^+$ |
| `clock_headroom_annihilates_floor_defect` | $(1-P_{\ge 0})K_{x,y}P_{\mathrm{II}_1}V = 0 \implies D_{xy}(P_{\mathrm{II}_1})V = 0$ | Exact annihilation once clock headroom exceeds the boost step $\Delta\omega_{\max}$ |

---

## 3. Baseline Anchor & Exact Tensor-Product vs. Fiberwise Parity

All numerical calculations reuse Paper II's read-only spin-2 Gel'fand–Naimark generators and 2,497-state Wigner-$6j$ Fock Hamiltonian (`projection_and_constraint_defects.py`) and Wave 5's $M=8$ Type $\mathrm{II}_1$ crossed-product entropy engine (`corner_action_derivation.py`), with results persisted in [`results_observer_dressed_prop3.json`](../../verification/sprint2_20261130/observer_dressed_prop3/results_observer_dressed_prop3.json) and reproduced by [`test_observer_dressed_prop3.py`](../../verification/sprint2_20261130/observer_dressed_prop3/test_observer_dressed_prop3.py).

- **Paper II undressed baseline verified identically:**
  - Two-body IR graviton state $|(j_1=2,m=0),(j_2=3,m=0)\rangle$ at sharp cutoff $B=9$: $\|D_{xy}\|_2 = 7.142857$ ($50/7$); worst singular vector in the $(j_1=2, j_2=3)$ multiplet at $B=9$: $\|D_{xy}\|_2 = 7.457362$; at $B=12$: $5.142857$.
  - Single-body boundary shell $j=5$ ($\omega_5 = 15$) at $B=15$: $\|D_{xy}\|_2 = 14.545455$ ($160/11$, matching `prop3_1body_B_scan` at `j_cut=5` to $2.1\times 10^{-15}$).
  - Interacting 2,497-state Wigner-$6j$ Prop 2 virtual self-energy at $B=6$: $\|\Sigma_Q\|_2 = 0.160477$ (`prop2_base` exact scan).
- **Exact sparse tensor-product permutation matrix verification (`nq = 75`, integer shift steps `dq = 1.0`, zero FFT approximation):**
  - Type $\mathrm{II}_\infty$ 2-body IR $(j_1=2, j_2=3)$ defect at $B_{\mathrm{tot}} = 55$: **$\|D_{xy}^{\mathrm{dressed}}\|_2 = 0.000 \times 10^0$** (`full_lorentz_comm_err = 1.25e-15`).
  - Type $\mathrm{II}_\infty$ 1-body $j=5$ defect at $B_{\mathrm{tot}} = 65$: **$\|D_{xy}^{\mathrm{dressed}}\|_2 = 0.000 \times 10^0$** (`full_lorentz_comm_err = 8.02e-15`).
  - Type $\mathrm{II}_1$ ($q \ge 0$) with tight total ceiling $B_{\mathrm{tot}} = 30$ and shifted Gaussian clock ($q_0=15, \sigma_q=1.5$): **$\|D_{xy}^{\mathrm{dressed}}\|_2 = 0.000 \times 10^0$**, confirming $B_{\mathrm{tot}}$ never generates bulk covariance defects.
  - Type $\mathrm{II}_1$ matrix-vs-fiber parity check deep inside the clock-floor zone ($q_0 = 2.0, \sigma_q = 1.5$): full tensor-product matrix $6.335810$ vs. fiberwise direct integral $6.335810$ (**difference $= 0.00 \times 10^0$**).

---

## 4. Type $\mathrm{II}_1$ Clock-Floor Trade-Off & Fixed-Frame Comparison

On a fine clock lattice ($\Delta q = 0.25$, convergence checked across $\Delta q \in \{1.0, 0.5, 0.25\}$), the irreducible residual Type $\mathrm{II}_1$ boost defect on the worst $(j_1=2, j_2=3)$ IR graviton state ($\Delta\omega_1 = 4$) obeys the Lean-certified floor-tail bound and collapses exponentially with observer headroom $q_0$ (Gaussian) or polynomial shape $k$ (Gamma thermal $q^{k/2}e^{-\beta q/2}$):

- **Gaussian headroom scan ($\sigma_q = 1.5$):**
  - $q_0 = 0$: $\|D_{xy}\|_2 = 7.3395$ ($\sigma_q = 1.5$ wall leakage), matching the $O(1)$ Paper II defect (`7.4574`) when headroom vanishes (negative/anti-tautology control).
  - $q_0 = 8$: $0.2952$; $q_0 = 12$: $8.899 \times 10^{-4}$; $q_0 = 16$: $8.806 \times 10^{-8}$; $q_0 = 20$: **$2.622 \times 10^{-13}$** (full matrix at $q_0=20, \sigma_q=2.0$: $3.330 \times 10^{-8}$); $q_0 \ge 24$: $< 10^{-16}$.
- **Contrast with fixed-frame smooth Gaussian apodization (Target 2 baseline):**
  Smooth fixed-frame energy apodization $W = \exp(-\omega^2 / (4B^2))$ on the **same** spin-2 state improves only algebraically with $B$: $1.3790$ at $B=9$, $1.2825$ at $B=12$, $0.9609$ at $B=16$, $0.6054$ at $B=22$, and $0.3567$ at $B=30$, whereas crossed-product Type $\mathrm{II}_1$ dressing achieves $10^{-8}\text{–}10^{-13}$ at moderate clock headroom.
- **Wave 5 Boltzmann Wall vs. Smooth Gamma Thermal Clock ($\beta = 0.5$):**
  - Bare Boltzmann $e^{-\beta q/2}$ ($k=0$): retains slow algebraic leakage because the clock wavefunction peaks at $q = 0^+$: $\|D_{xy}\|_2 = 7.4519$ ($\beta=2$), $7.3264$ ($\beta=1$, $\langle\hat{q}\rangle = 0.880$), $6.7473$ ($\beta=0.5$), $4.4201$ ($\beta=0.125$), and still **$2.5969$** even at $\beta=0.03125$ ($\langle\hat{q}\rangle = 21.06$).
  - Smooth Gamma thermal $q^{k/2}e^{-\beta q/2}$ ($\beta=0.5$): **$6.7473$ ($k=0$) $\to 1.3060$ ($k=4$) $\to 0.07431$ ($k=8$) $\to 1.976 \times 10^{-3}$ ($k=12$) $\to 2.993 \times 10^{-5}$ ($k=16$) $\to 2.089 \times 10^{-9}$ ($k=24$) $\to 1.205 \times 10^{-11}$ ($k=28$)**.

See Figure 11: [`fig11_crossed_product_prop3_covariance.pdf`](../../figs/fig11_crossed_product_prop3_covariance.pdf).

---

## 5. Prop 2 Resolvent Collapse & Simultaneous Type $\mathrm{II}_1$ GSL Unification

- **Interacting 2,497-state Wigner-$6j$ Prop 2 Resolvent (`B_ext = 26.0`, $E_{\mathrm{exact}} = 2.841310$):**
  - Undressed fixed cutoff misses $\Delta E = 0.158690$ ($\|\Sigma_P\|_2 = 0.106856$) at $B=6$ and $\Delta E = 0.130416$ ($\|\Sigma_P\|_2 = 0.088243$) at $B=14$, closing only above $B=26$.
  - With dressed Type $\mathrm{II}_1$ clocks ($\Delta q = 0.25$, $B_{\mathrm{tot}} = 60$), both virtual self-energy and missed energy shift collapse once clock headroom bridges $\omega_{\max} - \omega_0 = 23$: Gaussian $\sigma_q = 2$ drops from $\Delta E = 0.158576$ ($q_0=0$) to $5.131 \times 10^{-5}$ ($q_0=28$, $\|\Sigma_{\mathrm{II}_1}\|_2 = 1.526 \times 10^{-3}$); Gamma $\beta=0.5$ drops from $\Delta E = 0.157911$ ($k=0$) to $4.323 \times 10^{-5}$ ($k=24$, $\|\Sigma_{\mathrm{II}_1}\|_2 = 1.426 \times 10^{-3}$).
  - Independent matrix-free $N_q = 128$ spectral-FFT cross-check (`n_red = 183`, $B_{\mathrm{ext}} = 13$): undressed `||Q H P||` leak $= 0.375956$ falls to **$2.454 \times 10^{-9}$** (Type $\mathrm{II}_\infty$, $B_{\mathrm{tot}}=40$) and $0.026284$ (Type $\mathrm{II}_1$ at $q_0=14, \sigma_q=2$).

- **Exact Wave 5 $M=8$ Type $\mathrm{II}_1$ GSL Preservation & Boundary-Error Tightening (`beta = 1.0`, `N_q = 256`, `dq = 0.25`):**
  Every clock shape $k \in \{0, 4, 16, 28\}$ maintains exact normalization $\mathrm{Tr}_{\mathrm{II}_1}(\rho_{\mathrm{mod}}) = 1.000000000000$ ($|\mathrm{Tr}-1| < 3.5 \times 10^{-14}$) and strictly positive generalized entropy $\Delta S_{\mathrm{gen}} > 0$, $\Delta S_{\mathrm{II}_1} > 0$ across all four horizon-crossing pulses (coherent $\Delta S_{\mathrm{gen}} = 0.115548$, squeezed $0.241267$, cooled negative-energy $\Delta A/4G\hbar = -0.401019 < 0$ yet $\Delta S_{\mathrm{gen}} = +0.259409 > 0$, hot thermal $0.049089$). Simultaneously, raising $k = 0 \to 4 \to 16 \to 28$ removes the $q=0^+$ boundary overlap deficit in $\Delta S_{\mathrm{II}_1} \to \Delta S_{\mathrm{gen}}$ **while** crushing the Prop 3 boost defect at identical $\beta = 1.0$:

  | Clock ($M=8, \beta=1.0$) | 2-body $(2,3)$ $\|D_{xy}\|_2$ | Coherent $|\Delta S_{\mathrm{gen}} - \Delta S_{\mathrm{II}_1}|$ | Squeezed $|\Delta S_{\mathrm{gen}} - \Delta S_{\mathrm{II}_1}|$ | Cooled ($\Delta A < 0$) $|\Delta S_{\mathrm{gen}} - \Delta S_{\mathrm{II}_1}|$ | Hot thermal $|\Delta S_{\mathrm{gen}} - \Delta S_{\mathrm{II}_1}|$ |
  |---|---|---|---|---|---|
  | $k=0$ Bare Boltzmann | $7.326381$ | $2.187 \times 10^{-2}$ | $5.883 \times 10^{-2}$ | $9.322 \times 10^{-3}$ | $2.772 \times 10^{-3}$ |
  | $k=4$ Smooth Gamma | $3.735568$ | $1.375 \times 10^{-3}$ | $7.908 \times 10^{-3}$ | $1.178 \times 10^{-3}$ | $2.850 \times 10^{-4}$ |
  | $k=16$ Smooth Gamma | $4.405 \times 10^{-3}$ | $2.897 \times 10^{-4}$ | $1.844 \times 10^{-3}$ | $2.803 \times 10^{-4}$ | $6.363 \times 10^{-5}$ |
  | $k=28$ Smooth Gamma | $8.583 \times 10^{-8}$ | $1.614 \times 10^{-4}$ | $1.036 \times 10^{-3}$ | $1.583 \times 10^{-4}$ | $3.561 \times 10^{-5}$ |

See Figure 12: [`fig12_prop2_resolvent_and_gsl_unification.pdf`](../../figs/fig12_prop2_resolvent_and_gsl_unification.pdf).

---

## 6. Verification & Provenance Summary

- **Lean 4.36.0:** `/Users/ricfulop/.elan/bin/lean verification/sprint2_20261130/observer_dressed_prop3/observer_dressed_prop3.lean` exited `0`, zero `sorry`, zero external imports.
- **Numerical & Figure Audit:** `verification/sprint2_20261130/observer_dressed_prop3/observer_dressed_covariance.py`, `test_observer_dressed_prop3.py`, and `figs/generate_sprint2_figures.py` pass locally on CPU, embedding exclusively Arial TrueType fonts (`Arial-BoldMT`, `Arial-ItalicMT`, `ArialMT`) verified via `/opt/homebrew/bin/pdffonts`.
- **Exploratory Source Branch:** Originally discovered on `explore/sprint2-front4-observer-dressed-prop3` (commit `bc7b3a8`) and integrated into Paper II (`paper2/sprint2-observer-dressed-prop3`) with zero edits to `paper1/`.
