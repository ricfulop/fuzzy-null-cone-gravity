# Wave 14 Gate 3: Paper II nonlinear corner charges and a positive causal-diamond regulator

- **Branch:** `research/wave14-gate3-nonlinear-corner-2026-12-02`, from `main` at `35f67a9`. It builds on the results of Wave 13 Track 1 (`4cea7e9`). It does not use quarantined Wave 12 (`c3c4dca`).
- **Compute:** $0 GPU. Local CPU only: SymPy, NumPy, SciPy and Clarabel, plus Lean 4.36.0 compiled with `ELAN_OFFLINE=1`.
- **Mirror:** [wave14-gate3-nonlinear-corner-2026-12-02](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/)
- **Scope:** only Paper II's regulator is studied. Paper I's nonlinear regulator is not used, and the two regulators are not equated. Nothing here is a proof of full gravitational consistency.

## Verdict

**Blocker A: largely resolved, with stated limits.** One fact organizes the result.

> **Projector rigidity.** Track 1 found two exact identities:
> - the optical identity $\mathrm{Im}\,M_R(0) = \frac{1}{64\pi}\int dz\,|M_R|^2$;
> - the Ward identity $W_3^R + \text{Q-flux}^R = W_3^{\text{cont}}$.
>
> Both hold for every input if and only if $R^\dagger(1-R) = 0$, that is, if and only if the regulator is an orthogonal projector. The defect equals $\sum r(1-r)(\dots)$ exactly.

$U_q(\mathfrak{sl}_2)_k$ weights fail this test, and so do heat-kernel and Fejér weights, even though the latter two are positive. Projectors pass at round-off. A projector is automatically positive ($0 \le P \le 1$), so the remaining question was which projector keeps main's R = 8 graviton positivity system feasible.

- **Fixed spin cutoff fails.** A cutoff $J \le L$ is infeasible for every $L$ tested (8 to 40): it removes the impact-parameter tail, and neither pole sign survives.
- **U_q signs fail.** U_q weights turn some states into ghosts. For $k \le 40$ both pole signs become feasible, so the sign bound is lost; at $k = 80$ only the inverted pole is feasible.
- **The diamond projector works.** It keeps heavy states with impact parameter $b = 2J/m \le b_D$. It is a function of the Poincaré Casimirs $s$ and $J$ only, so it is Lorentz invariant.
  - It keeps the physical pole and excludes the inverted one for every $b_D \ge b_D^* = 45/M$.
  - The threshold is bracketed: $b_D^* \in (40, 45]$.
  - At large $b_D$ the $a_3$ bound returns to the unregulated value, within solver tolerance.

The same projector class gives:
- Krein-Gram minimum $\ge 0$ (round-off);
- a self-adjoint positive semigroup;
- a second-order Strang splitting;
- a positive-semidefinite reflection-positivity (RP) Gram matrix;
- exact KMS (Kubo–Martin–Schwinger) thermality for the restricted state.

The finite-$k$ / Type II$_1$ link enters through Jones's index rigidity. The Temperley–Lieb Markov trace is positive exactly at $\delta = 2\cos(\pi/(k+2))$ (or $\delta \ge 2$), and quantum dimensions are positive exactly on the integrable window. U_q data can therefore be a positive trace weight on the window, but never a partial-wave weight.

**Blocker B: resolved for $l = 0, 1$; $\gamma_J = 4$ refuted as a derived quantity.**
- The $O(\kappa^2)$ News-quadratic charges fill $l = 0$ (energy) and $l = 1$ (momentum, with $|P| \le E$). The linear pullback leaves these exactly empty.
- The dressing changes no symplectic eigenvalue: Robertson–Schrödinger holds for the dressed $l = 0, 1$ composites, and sub-vacuum controls violate it.
- A scale-free invariant does emerge, $\Gamma = 4C/S = 12.851$, but only after a stated calibration. It is not Wave 10's $\gamma_J = 4$: on Track 1's normalization the equivalent value is $9.7\times10^{-7}$.

**Gate 6 handoff: a falsification rule, not a fitted $w(z)$.**
- The mean diamond first law is the Friedmann equation, which is ΛCDM.
- The derived fluctuation backreaction is $\delta w \sim 1.2\times10^{-61}$.
- Monotone relaxation of the Type II$_1$ trace, for a separately conserved dark sector, forces $w(z) \ge -1$ at every redshift.

## Modules and checks

| Module | What it does | Checks | Runtime |
|---|---|---|---|
| [module1_nonlinear_corner_charges.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/module1_nonlinear_corner_charges.py) | $O(\kappa^2)$ charges, bracket, fluctuations, Robertson, $\Gamma$, crossed product | 139/139 | 7 s |
| [module2_positive_diamond_regulator.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/module2_positive_diamond_regulator.py) | projector rigidity, W3 port, R = 8 scan, Krein / Jones, RP / KMS / Strang | 149/149 | 4 min |
| [module3_modular_backreaction_gate6.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/module3_modular_backreaction_gate6.py) | diamond first law, fluctuation size, monotone-trace bound, reducibility | 16/16 | 3 s |
| [wave14_gate3_theorems.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/wave14_gate3_theorems.lean) | 29 pure-`Init` theorems | 0 warnings, 0 sorry | 2 s |
| [test_wave14_gate3.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/test_wave14_gate3.py) | stored and live results, Lean and mutations, figures, hygiene | 28/28 passed, 0 skipped, 0 warnings | 32 s |

Shared tools are in [gate3_common.py](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/gate3_common.py). It holds the exact spin-weighted Gaunt engine (SymPy `wigner_3j`), strict JSON writing, the decision log and the Arial figure pipeline. Track 1's engine and reference values were ported with their blob hashes. Track 1's commit is not checked out, because its ancestry runs through the quarantined Wave 12 history.

## Task 1: nonlinear $O(\kappa^2)$ dressed corner (Blocker B)

**Linear versus quadratic.** The test uses seven News packets $N$ on bands 2 to 4, including Track 1's $C = {}_2Y_{20} + {}_2Y_{21}/2 + i\,{}_2Y_{2,-2}/3$.
- The linear term $\bar\eth^2 N$ projects to zero at $l \le 1$ in exact arithmetic. This matches the spin-2 factor $(l-1)l(l+1)(l+2)$, which vanishes at $l = 0, 1$ (Lean D1).
- The quadratic flux $F = |N|^2$ fills both channels:
  - $l = 0$ gives the energy $E = \sum|N_{lm}|^2$, by exact Parseval (e.g. $E = 49/36$ for Track 1's $C$);
  - $l = 1$ gives the momentum, with $E^2 - P^2 \ge 0$ for every packet.
- The $l \ge 2$ remainder is the nonlinear memory source. It carries 16% to 43% of the flux norm across the packets.
- Quadrature agrees with the exact Gaunt sums to $2.7\times10^{-15}$.

This is the Bondi balance structure: $l = 0, 1$ are charges, and $l \ge 2$ is memory.

**Gauge.** Charges built from the News are invariant under supertranslations: the energy-flux change is exactly 0. A monopole built from the shear itself is not invariant. For $f = Y_{20} + (Y_{21} - Y_{2,-1})/2 + Y_{30}/3$ it changes by $5\sqrt6 + 148/3$. For an $l \le 1$ parameter, $\eth^2 f$ is empty, consistent with $l \le 1$ being charges rather than gauge directions.

**Extended phase-space bracket.** The quadratic one-body charges $Q_O = a^\dagger O a$ satisfy $[Q_O, Q_{O'}] = Q_{[O,O']}$.
- On every band $L = 2, \dots, 14$, the rotations close to $10^{-14}$, and the $l = 1$ multiplication (momentum-flux) operators are vector operators to $10^{-15}$.
- The commutator $[X_{+1}, X_{-1}]$ is supported only on the edge $l = L$ (off-edge $\le 2.4\times10^{-16}$). At $L = 2$ its diagonal is exactly $(1/6\pi, 1/12\pi, 0, -1/12\pi, -1/6\pi)$.
- Its relative size falls from 0.707 to 0.330 as $L^{-0.415}$.

This is the $O(\kappa^2)$ analogue of Track 1's "Jacobiator = −Q-flux": the corner bracket closes up to a flux through the regulator edge.

**Fluctuations and the uncertainty bound.** Track 1's corner state has each mode thermal, with $\bar n = (\nu-1)/2$.

| L | modes | modular skewness | excess kurtosis | $C/S$ | $\mathrm{Var}\,J_z$ |
|---|---|---|---|---|---|
| 2 | 5 | 1.879 | 3.931 | 2.171 | 0.732 |
| 16 | 285 | 0.405 | 0.171 | 3.061 | 300.0 |
| 200 | 40397 | 0.036 | 0.0014 | 3.210 | $5.50\times10^6$ |

- The connected non-Gaussian cumulants (skewness, kurtosis) are largest at small $L$, and the skewness decays as $L^{-0.93}$.
- The capacity-to-entropy ratio tends to $C/S = 3.2127$ per mode.
- $J_z$ distributions from exact FFT match the closed-form variance to $10^{-9}$.

For the dressed monopole pair $(q^2, D)$, the Robertson–Schrödinger ratio goes from 1.146 at $L = 2$ to 1.0405 at $L = 200$. It stays $\ge 1$ because every $\nu_l \ge 1$:
- The per-mode identity $\nu^2(\nu^2+1)/8 - 2\nu^2/8 = \nu^2(\nu^2-1)/8$ is proved in Lean (D5 to D7, both directions).
- The multimode step uses Cauchy–Schwarz (D8 to D10).
- Sub-vacuum controls $\nu = 0.95, 0.8, 0.5$ give ratios 0.951, 0.820 and 0.625, so the check is sensitive.

For the dipole pair $(J_x, J_y)$, the coherent vacuum saturates at 1. Track 1's state gives 11.35, and a $\nu = 0.98$ control is unphysical.

**Crossed-product (Type II$_1$) modular shift.** On the $l = 2$ mode ($\nu_2 = 1.1371$, Fock $n = 70$), every excitation lowers the regulated crossed-product entropy by exactly its relative entropy: $S(\hat\Phi) - S(\hat\Psi) = -S_{\text{rel}}(\Phi\|\Psi)$. The first law $\Delta\langle K\rangle = \Delta S + S_{\text{rel}}$ holds to $10^{-15}$.

| excitation | $S_{\text{rel}}$ |
|---|---|
| coherent $\alpha = 1$ | 2.7468 |
| squeezed $r = 0.3$ | 0.2896 |
| thermal reweight to $\bar n = 0.137$ | 0.0243 |

The corner vacuum is therefore the maximal-entropy state.

**Is a $\gamma_J$-analogue derived?** A scale-free invariant does emerge, $\Gamma = 4C/S \to 12.851$. $G$ and $R$ cancel in $\nu_l$, so $\Gamma$ depends on neither. However, it requires one stated calibration: the corner entropy is identified with $A/4G$, and the dressed monopole with the one-sided modular charge. Without the calibration, the result is only $\mathrm{Var}(\delta A^{(2)}_{00}) = (4G)^2 C_L$.

In Track 1's normalization, the derived monopole is 154.2 times the hemisphere variance; Wave 10's value was 0.0759. On Wave 10's ladder this corresponds to $\gamma_J \approx 9.7\times10^{-7}$. **Wave 10's $\gamma_J = 4$ is not derived.**

## Task 2: a strictly positive common causal-diamond regulator (Blocker A)

![Projector rigidity](figures/gate3_fig1_projector_rigidity.png "Optical defect by regulator family (a) and the exact W3 + Q-flux defect (b). Only orthogonal projectors, or a unitarised K-matrix, keep both identities.")

**Optical rigidity.** This uses Track 1's screened MHV partial waves ($G_s = 0.05$, $\mu^2/s = 0.05$, $J \le 132$, 3000-node quadrature). Write $\chi_J = w_J/(2J+1)$. Then

$$\mathrm{Im}\,M_w(0) - \tfrac{1}{64\pi}\int|M_w|^2 = 8\pi\sum_J (2J+1)\,\chi_J(1-\chi_J)\,|T_J|^2.$$

- Every projector stays at or below $8.1\times10^{-13}$: sharp $J \le L$, the diamond $2\sqrt{J(J+1)/s} \le b_D$, and the integrable window $J \le k/2$.
- U_q weights fail. They reproduce Track 1's defects ($0.030, \dots, 0.00023$) to the quoted digits, and they also fail inside the window.
- Heat-kernel weights fail ($2\times10^{-3}$ to $6\times10^{-2}$), and so do Fejér weights ($3\times10^{-2}$).
- Regulating the dynamics instead of the weights keeps the identity. The K-matrix form $\tilde T = K/(1 - iK/2)$, with any real heat-kernel-damped $K$, is optical to $10^{-12}$, and the elastic unitarity behind this is Lean B1.

**Ward rigidity (exact).** Porting Track 1's Ward hierarchy reproduces $W_3 = (-749736 + 227657\sqrt6)/(9335088\pi)$ exactly. Then $W_3^R + \text{flux}^R - W_3^{\text{cont}}$ equals $-\tfrac12\langle a_2, R^\dagger(1-R)d_1r\rangle - \mathrm{Re}\langle r\sigma, R^\dagger(1-R)d_1\sigma\rangle$ identically. It is exactly 0 for the projectors (band $L = 2$, band $L = 3$, window $k = 4$). It is non-zero for $U_q$ at $k = 4$ ($3.28\times10^{-3}$), the heat kernel ($1.29\times10^{-3}$) and Fejér ($3.32\times10^{-3}$). Rigidity in Lean is A1 to A7: scalar, scaled-rational and two-mode forms, with the converse.

![R = 8 diamond scan](figures/gate3_fig2_R8_diamond_scan.png "Phase-1 distance from the pole vector to main's R = 8 cone versus diamond size (a), the a3 bound for feasible diamonds (b), and U_q / fixed-J controls (c).")

**R = 8 positivity.** The system is main's Attack 1 coupled builder, unchanged: R = 8, $p_{\max} = 0.995$, $p_{IR} = 0.01$, 5543 scalar states, 2591 2x2 blocks and 57 equations. It is solved with a primal SOCP written here in Clarabel; cvxpy is not installed, so Attack 1's own solver could not be used. Bounds use the Schur relaxation $a_3^2 \le a_{3,sq}$. Feasibility uses both direct solves with Farkas certificates and a phase-1 distance $\|r\|_2/\|\text{pole}\|$, in one common equilibrated metric.

- **Baseline.** The physical pole is feasible (distance $1.0\times10^{-8}$). The inverted pole is Farkas-certified infeasible ($|A^Tz|/|b\cdot z| = 9\times10^{-9}$). Max $a_3^2 = 8.970$, against 8.964 to 8.976 recorded by Attack 1.
- **Positive rescaling.** Every state is rescaled by $e^{-10^{-4}b^2}$, with weights down to $10^{-11}$, then re-equilibrated. The outcome is unchanged, and the $a_3$ bound moves by $3.5\times10^{-3}$, which is solver tolerance. The cone invariance itself is Lean C1.
- **U_q signs.** The weights are $\mathrm{sgn}[2J+1]_q$ with the oscillating $J\to\infty$ rays dropped, as in Track 1. For $k = 6$ to 40, between 1751 and 2266 scalar states and 824 to 1133 blocks become ghosts, and both pole signs become feasible (distances at most $1.1\times10^{-9}$). At $k = 80$ only the inverted pole is feasible. The integrable-window projector $J \le k/2$ excludes both signs.
- **Fixed spin cutoff.** $J \le 8, 16, 24, 32, 40$ excludes both signs. The physical-pole distance falls only from 0.88 to 0.68.
- **Causal-diamond projector.** Discrete states with $2J/m \le b_D$ are kept, along with the b-space and large-$m^2$ columns with $b \le b_D$ and the forward/dB3 rays; the $b\to\infty$ and $J\to\infty$ rays are dropped.

| $b_D$ (1/M) | 2 | 10 | 20 | 30 | **40** | **45** | 60 | 150 | 500 |
|---|---|---|---|---|---|---|---|---|---|
| pole distance | 0.96 | 0.88 | 0.69 | 0.60 | 0.0145 | $2\times10^{-8}$ | $6\times10^{-9}$ | $2\times10^{-8}$ | $1\times10^{-8}$ |
| inverted distance | 1.00 | 1.00 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 |
| max $a_3$ (Schur) | – | – | – | – | – | 2.993 | 2.994 | 2.994 | 2.995 |

Every $b_D \ge 45$ (10 values up to 500) keeps the physical sign and excludes the inverted pole. The pole distance never increases as $b_D$ grows, as nested cones require. The $a_3$ bound is monotone within solver tolerance (spread about 0.3% in $a_3^2$; Clarabel reports AlmostSolved).

**Lorentz invariance.** The cut $b = 2J/m$ uses the heavy state's invariant mass $m^2 = s$ and its spin $J$ (the Pauli–Lubanski Casimir). It acts only on internal states and leaves external dispersion $\omega = |k|$ untouched, so it adds no dimension-5 operator and respects Track 4's $a_3 = 0$. Track 4's $a_3$, the Lorentz-violation coefficient, is a different object from the amplitude coupling $a_3$ above.

**Krein positivity.** Track 1's Gupta–Bleuler controls are reproduced exactly: $-0.09620271847511425$ (constraint-violating frequencies) and $-0.14617272478158316$ (J-self-adjoint, non-Hermitian). Compressing each generator to the physical slice with the orthogonal projector $P = P^\dagger = P^2$ gives a Krein norm $\ge -2\times10^{-16}$ and a Krein Gram minimum $\ge -1.4\times10^{-16}$.

**Finite-$k$ / Type II$_1$.** Link-state Gram matrices of Temperley–Lieb were checked up to 14 points:
- They are positive semidefinite at $\delta = 2\cos(\pi/(k+2))$ for $k = 1, 2, 3, 4, 6, 8, 10$, and at $\delta = 2, 2.5$.
- They are indefinite at generic $\delta = 1.2, 1.5, 1.7, 1.8$.
- The first indefinite size matches the Chebyshev-zero prediction $2(m^*-1)$ in every case.

This is Jones's index rigidity; the GNS completion of the positive Markov trace is the hyperfinite II$_1$ factor. Quantum dimensions are positive exactly for $j \le k/2$ and negative beyond. $D^2 = (k+2)/(2\sin^2(\pi/(k+2)))$ holds to $10^{-12}$ for $k = 1$ to 12, and the q-Casimir area spectrum on the window is non-negative (Lean F1 to F3).

**Semigroup, reflection positivity and KMS.** The test system is Track 1's one-mode corner reduction $H = H_2 + g_3c_3q^3 + g_4c_4q^4$, with $c_3 = 2/35$ and $c_4 = 3/35$, on a 40-level window.

The spectral projector of $H$ gives:
- an exact semigroup (residual $3\times10^{-15}$);
- a positive transfer operator;
- a positive-semidefinite RP Gram matrix;
- exact KMS: the trace distance to the compressed-flow Gibbs state is $5\times10^{-15}$, and the two-point identity holds to $6\times10^{-12}$.

The Fock window, which does not commute with $H$, keeps its own semigroup but breaks KMS (trace distance $5.4\times10^{-4}$). Strang splitting into the free and Gaunt parts gives self-adjoint positive steps with order 1.99. Lie–Trotter has order 1.01, and its steps are not self-adjoint.

**Same-regulator table.** One projector class is used throughout:
- optical defect $8.1\times10^{-13}$;
- $W_3 + \text{flux}$ exactly 0;
- Krein Gram $\ge 0$;
- RP Gram $\ge 0$;
- KMS defect $5\times10^{-15}$;
- Strang order 2;
- R = 8 at $b_D = 45$ with the physical sign only and $a_3$ bounded;
- Lorentz invariance by construction.

The JSON reports this as `all_pass = true`.

## Task 2: de Sitter diamond backreaction, handed to Gate 6

![Corner statistics and the Gate 6 rule](figures/gate3_fig3_corner_and_gate6.png "Calibrated capacity invariant and Robertson ratio (a), the edge-supported O(kappa^2) bracket (b), and an illustrative non-phantom relaxation w(z) for Gate 6 (c).")

- **Mean level (exact, SymPy).** The first law $-dE = T\,dS$ on the apparent horizon ($T = H/2\pi$, $S = A/4G$) gives $\dot H = -4\pi G(\rho+p)$. Then $H^2 - 8\pi G\rho/3$ is a constant of motion, so Λ is an integration constant. The diamond area tracks $A/A_\Lambda = 1 - \Omega_m(a)$ (Lean G1). This is ΛCDM: the mean level produces no $w(z)$.
- **Fluctuation level.** Module 1's calibrated variance $\mathrm{Var}\,\delta A = \Gamma G A$ gives $\delta A/A = \sqrt{\Gamma/4\pi}\,l_P H \approx 1.2\times10^{-61}$ for $H_0 = 67$ to 73 km/s/Mpc. These values set the order of magnitude only; nothing is fitted.
- **Monotone trace.** Take a separately conserved dark sector with $S_{DE} = 3/(8G^2\rho_{DE})$. Then $dS_{DE}/dt = 9H(1+w)/(8G^2\rho_{DE})$ (SymPy, and Lean G2), so relaxation toward the maximal-entropy diamond forces $w \ge -1$ at every $z$. With energy exchange, only the total bound $\dot H \le 0$ survives, i.e. $w_{DE} \ge -1 - \Omega_m/\Omega_{DE}$.
- **Reducibility warnings.** Two common forms reduce to constant-$w$ power laws, which is Wave 11's failure mode:
  - $Q = \beta H\rho_{DE}$ gives constant $w_{\text{eff}} = w_0 + \beta/3$;
  - a running vacuum $\rho_{\text{vac}} = c + \nu\rho_{\text{tot}}$ gives Λ plus a fluid with $w = -\nu$.
- **Candidate ansatz.** A fixed-rate relaxation $\dot\rho_{DE} = -\Gamma_r(\rho_{DE} - \rho_\infty)$ is not reducible, because $d\ln(\rho_{DE} - \rho_\infty)/dN = -\Gamma_r/H(N)$ varies. It:
  - keeps $w \ge -1$;
  - has a canonical-scalar realization ($\dot\phi^2 = (1+w)\rho \ge 0$, $c_s^2 = 1$);
  - leaves $\Omega_{DE}(z = 1100) \sim 2\times10^{-9}$;
  - sits in the freezing quadrant ($w_0 \ge -1$, $w_a \ge 0$).

  Its amplitude $\varepsilon$ and rate $\Gamma_r/H_\infty$ are not derived here. The plotted curves are illustrative.

The handoff file is [gate6_handoff.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/gate6_handoff.json). It names Paper II's causal-diamond projector, records `paper1_regulator_used = false`, and uses no data. Gate 6 owns every likelihood statement. **Falsification rule:** a phantom epoch ($w < -1$ at any $z$) falsifies the monotone-trace branch for a non-interacting dark sector.

## Lean certificates

[wave14_gate3_theorems.lean](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/wave14_gate3_theorems.lean) contains 29 theorems, pure `Init`, compiled offline with Lean 4.36.0: 0 warnings, 0 `sorry`, no `axiom` declarations. `#print axioms` shows at most `[propext, Classical.choice, Quot.sound]`; the `grind`-based proofs add `Classical.choice`. The theorem groups are:

- **A. Projector rigidity:** split and defect identity; rigidity and its converse; scaled-rational p/q form; two-mode form; sign of the defect.
- **B. K-matrix:** elastic unitarity $|T|^2 D^2 = 2\,\mathrm{Im}T\, D^2$ for every real $K$, with $\mathrm{Im}\,T \ge 0$.
- **C. Positive cone:** positive rescaling keeps a point on its ray of the cone.
- **D. Corner spectrum:**
  - $(l-1)l(l+1)(l+2)$ is zero at $l = 0, 1$ and positive for $l \ge 2$;
  - Track 1's corner identity;
  - **$\nu_l > 1$ for every $l \ge 2$** under the rational hypothesis $\pi \le P/Q$ with $7P \le 22Q$. No π axiom is used; the hypothesis is carried explicitly;
  - the Robertson identity in both directions;
  - Lagrange identities with 2 and 3 terms, and the Cauchy–Schwarz step.
- **E. Bondi:** $|P| \le E$ for three direction cosines.
- **F. Finite-$k$:** $[n-1][n+1] = [n]^2 - 1$; $D^2 = 2, 4, 12$; the 4-point Temperley–Lieb Gram.
- **G. Backreaction:** $A/A_\Lambda = 1 - \Omega_m$; $1 + w \ge 0$ from monotone entropy; the relaxation is non-phantom.

The tests also compile four mutated copies, and each is rejected:
- $D^2 = 13$;
- the Robertson hypothesis reversed;
- a wrong K-matrix denominator;
- $7P \le 23Q$. This bound is too weak, since $(23/7)^2 > 32/3$.

## Reproduce

From this folder:

```
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 TORCH_NUM_THREADS=4 ELAN_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
python3 module1_nonlinear_corner_charges.py
python3 module2_positive_diamond_regulator.py      # about 4 min (R = 8 scan)
python3 module3_modular_backreaction_gate6.py
python3 make_gate3_figures.py
/Users/ricfulop/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean wave14_gate3_theorems.lean
python3 -m pytest -p no:cacheprovider -v test_wave14_gate3.py
```

Main's Attack 1 builder is imported read-only from `exploratory/nonstring_4d_graviton/attack1_extremal_spectrum/`, so the modules must run inside a checkout of the repository.

## Files

- Results:
  - [module1_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/module1_results.json)
  - [module2_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/module2_results.json)
  - [module3_results.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/module3_results.json)
  - [gate6_handoff.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/gate6_handoff.json)
  - [figures_manifest.json](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/figures_manifest.json)
- Decisions: [decisions.tsv](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/decisions.tsv)
- Figures, as PNG, SVG and PDF:
  - [fig1](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/figures/gate3_fig1_projector_rigidity.pdf)
  - [fig2](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/figures/gate3_fig2_R8_diamond_scan.pdf)
  - [fig3](file:///Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/wave14-gate3-nonlinear-corner-2026-12-02/figures/gate3_fig3_corner_and_gate6.pdf)

## Honest Open Limits

1. **"Same regulator" means one class, not one operator.** Every test uses an orthogonal projector selected by a positive Casimir or spectral condition. However, the concrete projectors differ between test systems:
   - $2\sqrt{J(J+1)/s} \le b_D$ on the partial waves;
   - $2J/m \le b_D$ on the R = 8 states;
   - a harmonic band on $S^2$ in the W3 test;
   - the physical slice in the Krein test;
   - a spectral window in the RP/KMS test.

   No single operator on one Hilbert space has been shown to do all of this at once.
2. **The R = 8 system is main's Attack 1 system, not a Gate 2 output.** No Gate 2 system was available on this branch. The solver is a Clarabel SOCP written here. Many solves end as AlmostSolved, which gives the $a_3$ bounds about 0.3% accuracy. A fixed-$a_3$ bisection brackets $a_3 \in [3.006, 3.009]$, slightly above the Schur value 2.995, which is the same tolerance effect. Several direct solves at small $b_D$ stall with NumericalError, and those verdicts come from the phase-1 distance with thresholds $10^{-6}$ (feasible) and $10^{-4}$ (infeasible). The threshold $b_D^* \in (40, 45]$ is in units of the heavy-state gap and is specific to R = 8, $p_{\max} = 0.995$ and $p_{IR} = 0.01$.
3. **The finite-$k$ link is structural, not dynamical.** Jones's theorem supplies the positive II$_1$ trace at the quantized $\delta$, but the diamond is not a fixed-level truncation. The window projector $J \le k/2$ alone (without the $b$-tail) is infeasible at R = 8. An inference, not a derivation: a finite-$k$ reading of the diamond needs a level that grows with energy, $k \gtrsim b_D\sqrt s$. Its relation to Paper II's area spectrum is not derived.
4. **Lorentz invariance is shown by construction, not tested numerically.** The cut is a function of $s$ and $J$ only. No boosted-frame recomputation was run.
5. **$\Gamma = 12.851$ is conditional.** It needs the calibration $S_L = A/4G$ and $\delta A^{(2)}/4G = K - \langle K\rangle$. Without it, only $\mathrm{Var}(\delta A^{(2)}_{00}) = (4G)^2 C_L$ is derived. Wave 10's $\gamma_J = 4$ remains underived (equivalent $9.7\times10^{-7}$).
6. **The bracket and the crossed product are finite models.** The $O(\kappa^2)$ bracket is the one-body quadratic algebra on bands $L \le 14$, not the full Wald–Zoupas / Donnelly–Freidel phase space with edge modes. The crossed-product statements are made on a Fock truncation, which is Type I. Their Type II$_1$ meaning is by analogy with the regulated algebra.
7. **Module 3 is conditional.**
   - Module 1's flat-space corner statistics are extrapolated to the cosmological horizon.
   - The $w \ge -1$ rule assumes a separately conserved dark sector whose effective de Sitter entropy is monotone.
   - The relaxation ansatz has free amplitude and rate.
   - No likelihood was evaluated and no survey numbers are used; Gate 6 owns that.
8. **Lean limits.** All Lean statements are over the integers, with rationals cross-multiplied. Nothing about π is proved; $\pi \le P/Q$ is an explicit hypothesis of $\nu_l > 1$. The `grind`-based theorems depend on `Classical.choice`.
9. **Paper I's nonlinear regulator is not used and is not equated with Paper II's.** No result here proves full gravitational consistency.
