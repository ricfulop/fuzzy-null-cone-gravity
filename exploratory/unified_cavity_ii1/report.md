# Moonshot 3: Unified Observer-Dressed Type $\mathrm{II}_1$, Pure-GR Dirichlet Brown-York Cavity, and Braided $U_q(\mathfrak{sl}_2)_k$ Corner Synthesis

## 1. Goal and verdict

This work welds Sprint 2 Front 4's smooth-Gamma observer-clock Type $\mathrm{II}_1$ crossed product directly onto Paper II Wave 4's pure-GR Dirichlet Brown-York cavity ($0 \le \hat H_{\mathrm{BY}} \le E_{\max} = R_*/G$, zero $Q^7$ wall) and Wave 4/5's $SO(3)$-equivariant braided $U_q(\mathfrak{sl}_2)_k$ corner algebra ($G_q > 0$, level $k$, spin cap $j_{\max} = k/2$, Palatini-Holst parameter $\gamma$) into one coupled mathematical architecture. All 17 formal theorems in Lean 4.36.0 compile with zero `sorry`, zero warnings, and zero custom axioms, and all five physical pillars pass simultaneously in one Python verification laboratory (`7/7` pytest checks passing, all four 300-dpi figures verified Arial-only via `pdffonts`).

**Postulate-reduction verdict (honest scorecard).** Coupling pure-GR Brown-York energy compactness ($E_{\max} = R_*/G$) to Palatini-Holst $U_q(\mathfrak{sl}_2)_k$ corner quantization and Type $\mathrm{II}_1$ trace normalization reduces Paper II v0.5.1's four minimal irreducible UV postulates as follows:
1. **Eliminated as an independent postulate (P1):** The Planck pixel cap $N_{\mathrm{punc}} \le \lfloor A_*/a_{1/2}(k) \rfloor \sim A_*/(G\hbar)$, angular cutoff $\ell_{\max} \sim \sqrt{A_*/(G\hbar)}$, Chern-Simons level $k = G E_{\max}^2 / (\gamma \hbar)$, and spin cap $j_{\max} = k/2$ follow directly from $E_{\max} = R_*/G$ ($A_* = 4\pi G^2 E_{\max}^2$) plus the nonzero $U_q(\mathfrak{sl}_2)_k$ area gap $a_{1/2}(k) = 8\pi\gamma G\hbar\sqrt{[1/2]_q[3/2]_q} > 0$.
2. **Partially reduced (P3 extensivity scaling derived):** Summing a uniform local $O(1)$ holonomy stiffness $\gamma_{\eta,1} > 0$ over the derived $N_{\mathrm{punc}} = A_*/\bar a \propto A_*/\ell_{\mathrm{P}}^2$ punctures forces $\gamma_\eta^{\mathrm{eff}} = N_{\mathrm{punc}}\gamma_{\eta,1} \propto A_*/\ell_{\mathrm{P}}^2$ and makes the collective corner frequency squared $\Omega_c^2 = \pi \gamma_0^2 \gamma_J \gamma_{\eta,1} / \bar a$ strictly independent of cavity radius $R_*$. The existence and $O(1)$ magnitude of the local per-puncture stiffness $\gamma_{\eta,1} > 0$ remain UV inputs.
3. **Irreducible UV postulates remaining (P2 and P4):**
   - **(P2 + $\gamma_{\eta,1}$):** Nonzero Barbero-Immirzi parameter $\gamma = \gamma_0(k)$, the isolated-horizon Chern-Simons boundary condition $F^i|_S = -(2\pi/k)\Sigma^i|_S$ yielding braided $U_q(\mathfrak{sl}_2)_k$ quantization with Wenzl-Kirillov metric $G_q > 0$, and the local puncture stiffness $\gamma_{\eta,1} > 0$. Pure metric GR ($\gamma = \infty$) has no discrete area gap and no nontrivial finite-dimensional unitary representations of $SL(2,\mathbb{R})$; Type $\mathrm{II}_1$ finiteness alone fixes only relative entropy differences up to an undetermined additive constant $C_0$, not an absolute microstate count $e^{S_{\mathrm{BH}}}$.
   - **(P4):** Unitary 4D bulk graviton UV completion above the Pauli-Villars pair-production threshold $s > 4 M_{\mathrm{PV}}^2$ (two-loop and higher scattering).

**Regulator non-equivalence guard.** Paper I's archived $S_{\mathrm{FSG}}$ and `S_redTT_HMC` lattice models are distinct regulators and are never equated with Paper II or this exploratory synthesis. Zero files inside `paper1/` or `paper2/` were modified.

---

## 2. Formal Lean 4.36.0 proof suite

The standalone proof file `exploratory/unified_cavity_ii1/unified_cavity_ii1.lean` (copied to `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot3-unified-cavity-ii1-2026-12-01/unified_cavity_ii1.lean`) depends only on Lean 4 core `Init`, compiles with exit code `0`, zero warnings, zero `sorry`, and clean `#print axioms` (`[]`, `[propext]`, or `[propext, Quot.sound]` only). Both abstract typeclasses (`OrderedCommRingOps` and `PreHilbertOps`) carry concrete `Int` witness instances proving non-vacuity.

| Part | Lean 4 Theorem | Proved Statement | `#print axioms` |
|---|---|---|---|
| I | `unitary_dressing_preserves_commutator` | $[U^{-1}K_x U, U^{-1}K_y U] = U^{-1}[K_x, K_y]U$ | `[propext]` |
| I | `prop3_compression_identity` | $D_{xy}(P) = -Px(1-P)yP + Py(1-P)xP$ for $P^2=P$ | `[propext]` |
| I | `double_cutoff_defect_decomposition` | Splits $D_{xy}(P_{\mathrm{cov}}P_{\ge 0}P_{\mathrm{BY}})$ into $(1-P_{\ge 0})$ floor plus $P_{\ge 0}(1-P_{\mathrm{BY}})$ ceiling terms | `[propext]` |
| I | `covariant_ceiling_implies_by_bound` | $Q_{\mathrm{grav}} + q \le E_{\max} \land 0 \le q \implies Q_{\mathrm{grav}} \le E_{\max}$ | `[propext, Quot.sound]` |
| I | `covariant_by_ceiling_eliminates_upper_defect` | $(P_{\mathrm{cov}}P_{\ge 0})P_{\mathrm{BY}} = P_{\mathrm{cov}}P_{\ge 0}$ annihilates Brown-York ceiling defect identically | `[propext]` |
| I | `double_headroom_annihilates_defect` | Floor headroom plus cavity ceiling headroom imply $D_{xy}(P_{\mathrm{uni}})V = 0$ | `[propext]` |
| II | `finite_geometric_trace_telescoping` | $(1-r)\sum_{k=0}^N r^k + r^{N+1} = 1$ exact discrete Type $\mathrm{II}_1$ trace normalization | `[propext]` |
| II | `by_ceiling_trace_normalization_and_max_entropy` | Normalized weights $\sum w_i = 1$ plus Gibbs-Klein give $S_{\mathrm{II}_1}(\rho) \le 0$ and $S_{\mathrm{phys}} \le S_{\max}$ | `[propext]` |
| II | `coupled_cavity_clock_corner_gsl_monotonicity` | $\Delta S_{\mathrm{gen}} = \beta(E_\sigma - E_\beta) + (S_\beta - S_\sigma) = S_{\mathrm{rel}} \ge 0$ | `[propext]` |
| II | `cooled_pulse_entropic_compensation` | $\Delta A/(4G\hbar) < 0 \land \Delta S_{\mathrm{gen}} \ge 0 \implies \Delta S_{\mathrm{bulk}} \ge -\Delta A/(4G\hbar) > 0$ | none |
| III | `wenzl_kirillov_metric_psd` | $G_q = T^\dagger T$ satisfies $\langle v, G_q v \rangle \ge 0$ | none |
| III | `glued_transfer_operator_psd` | $T_{\mathrm{glue}}(\tau) = S^\dagger_{G_q} S$ satisfies $\langle v, G_q T_{\mathrm{glue}}(\tau) v \rangle \ge 0$ | none |
| III | `os_reflection_positivity_gram` | Finite OS history Gram form equals $\|\sum_a c_a T h_a\|^2 \ge 0$ | none |
| III | `bratteli_intertwiner_dim_bound` | Exact $U_q(\mathfrak{sl}_2)_k$ singlet Bratteli count satisfies `bratteliCount k N 0 <= 2^N` (+ 6 `decide` witnesses) | `[propext, Quot.sound]` |
| III | `braided_corner_finite_glued_dimension` | $a_{\min} > 0 \land N_{\mathrm{punc}} a_{\min} \le A_* \implies d_L d_R \dim \mathcal{I}_k(N_{\mathrm{punc}}) \le d_L d_R 2^{\lfloor A_*/a_{\min}\rfloor}$ | `[propext, Quot.sound]` |
| IV | `postulate_reduction_theorem` | Derives $2 j_{\max} = G E_{\max}^2 / (\gamma\hbar)$, $N_{\mathrm{punc}} a_{\min} \le 4\pi G^2 E_{\max}^2$, $R_*$-independent $\Omega_c^2$, and $(R_*,\hbar)$-independent $\beta_{\mathrm{BY}}\Delta\omega_{\mathrm{IR}} = 2\pi c_{\mathrm{IR}}$ | `[propext]` |
| IV | `unitary_page_curve_bounds` | Schmidt bounds imply $2 S_{\mathrm{rad}} \le S_{\mathrm{tot}}$ and endpoint purification $S_{\mathrm{rad}} \le 0$ at $S_{\max}^{\mathrm{rad}}=0$ or $S_{\max}^{\mathrm{cav}}=0$ | none |

---

## 3. Live pure-GR Brown-York cavity anchor

All numerical pillars draw live eigenstates and operators directly from Paper II Wave 4's nonlinear Lichnerowicz and curved York PDE cavity solver (`AxisymEB2CavitySolver`, `n_q_pde = n_p_pde = n_basis = 36`, `hbar_eff = 0.25`, zero $Q^7$ confining term) in `results_unified_cavity_ii1.json`:
- $E_2(m=0)$ mode: $E_0 = 0.99142672$, $E_1 = 2.87853594$, orthogonal-sine Weyl condition number `1.000000000000009`, `15` eigenstates strictly below $E_{\max} = R_*/G = 16\pi = 50.265482$, live large-$|p|$ coercivity exponent `0.57825` (strictly exceeding Paper II's analytic $(8/7,8)$-Hölder $|p|^{1/4} = 0.25$ lower bound).
- $B_2(m=0)$ mode: $E_0 = 1.25245189$, $E_1 = 3.64928796$, basis condition number `1.000000000000015`, `20` sub-horizon eigenstates, live large-$|p|$ exponent `0.71726 > 0.25`.

---

## 4. Joint verification across all five pillars

### Pillar (i): Postulate reduction, area law, and exact logarithmic correction $c_{\log}$

Symbolic SymPy checks confirm exact zero residuals (`0`) for the Brown-York ceiling Smarr identity $\beta_{\mathrm{BY}}^{\mathrm{ceil}} E_{\max} = 2 S_{\mathrm{BH}}$ ($\beta_{\mathrm{BY}}^{\mathrm{ceil}} = 2\pi R_*/\hbar$), the Tolman redshifted Brown-York first law $\partial S_{\mathrm{BH}}/\partial E_{\mathrm{BY}}|_{R_*} = (8\pi G M/\hbar)\sqrt{1 - 2GM/R_*}$, the Chern-Simons level lock $k = G E_{\max}^2 / (\gamma\hbar)$, radius invariance $\partial \Omega_c^2/\partial R_* = 0$, and scale-invariant thermal boost headroom $\beta_{\mathrm{BY}}\Delta\omega_{\mathrm{IR}} = 2\pi c_{\mathrm{IR}}$.

Evaluating exact factorized Verlinde sums across $A_*/\ell_{\mathrm{P}}^2 \in [400, 51200]$ (Fig. 1a) and discrete plus live pure-GR Gamma observer-clock entropies across $k_{\mathrm{cl}} \in [0, 28]$ (Fig. 1b) establishes the exact logarithmic entropy expansion $S_{\mathrm{uni}}(A_*) = \frac{A_*}{4G\hbar} + c_{\log}\ln(A_*/G\hbar) + O(1)$:

| Regime | Measured $c_{\log}$ | Analytic value | Mechanism |
|---|---|---|---|
| Physical $k(A_*) \propto A_*$ GC Verlinde + normalized Type $\mathrm{II}_1$ Gamma clock ($k_{\mathrm{cl}} = O(1)$) | `-1.5026` | `-1.5000` ($-3/2$) | Kaul-Majumdar $SU(2)$ singlet projection; $\beta_{\mathrm{BY}}\Delta\omega_{\mathrm{IR}} = O(1)$ allows fixed $k_{\mathrm{cl}}$ |
| Physical $k(A_*) \propto A_*$ MC Verlinde (fixed $N$) | `-2.0026` | `-2.0000` ($-2$) | $-3/2$ singlet minus $1/2$ Gaussian area saddle |
| Physical $k(A_*) \propto A_*$ GC + Planck-resolution clock measure $-\ln(\beta_{\mathrm{BY}}/M_{\mathrm{P}})$ | `-2.0026` | `-2.0000` ($-2$) | $-3/2$ singlet minus $1/2$ from $\beta_{\mathrm{BY}} \propto A_*^{1/2}$ |
| Fixed $k = 16$ control (GC / MC) | `+3.94e-13` / `-0.5000` | `0` / `-0.5000` | Discrete Verlinde gap freezes $r \ge 2$ |
| Logarithmic clock scaling $k_{\mathrm{cl}}(A_*) = \alpha\ln(A_*/G\hbar)$ ($\alpha = 0.5, 1.0$) | `-1.9532` / `-2.4513` | `-1.9471` / `-2.4471` (finite-$A$ w/ $\frac{1}{2}\ln\ln A_*$) | Shifts $c_{\log} \to -3/2 - \alpha$ asymptotically |
| Bulk 3D cavity radiation below $E_{\max} = R_*/G$ | area exp `0.7500` | `0.7500` ($A_*^{3/4}$) | Sub-area bulk radiation strictly below $S_{\mathrm{BH}}$ |

At fixed $k_{\mathrm{cl}} = O(1)$, the normalized Type $\mathrm{II}_1$ Gamma-clock entropy offset obeys the exact closed-form digamma law
$$\Delta S_{\mathrm{clock}}^{\mathrm{II}_1}(k_{\mathrm{cl}}) = -D_{\mathrm{KL}}(p_{k_{\mathrm{cl}}} \| p_0) = \ln\Gamma(k_{\mathrm{cl}} + 1) - k_{\mathrm{cl}}\psi(k_{\mathrm{cl}} + 1),$$
verified on the live pure-GR $E_2$ KMS cavity state across $k_{\mathrm{cl}} \in \{0, 2, 4, 8, 16, 24, 28\}$ to `1.00e-03` (the exact $\frac{1}{2}\beta\Delta q$ discretization floor at $\Delta q = 0.002$) with temperature invariance `5.00e-04` between $\beta = 0.5$ and $\beta = 1.0$.

### Pillar (ii): Double-cutoff Lorentz boost covariance inside the bounded Brown-York cavity

Testing Paper II's exact spin-2 Gel'fand-Naimark boost generators on the two-body IR graviton multiplet $(j_1=2, j_2=3)$ ($\omega_0 = 9$, $\Delta\omega_1 = 4$, Paper II undressed defect `7.457362`) under BOTH the lower clock floor $q \ge 0$ and the pure-GR Brown-York ceiling $E_{\max} = 16\pi = 50.265482$ confirms every Lean 4 theorem numerically (Fig. 2):
- **Exact sparse tensor-product verification of Lean Theorems 3, 4b, 5:**
  - Covariant Brown-York ceiling $B_{\mathrm{tot}} = E_{\max} = 50.0$ ($\beta = 1.25, k_{\mathrm{cl}} = 28$): `covariant_subsumes_BY = True`, `max_Qgrav_admitted = 50.0`, ceiling defect `0.000e+00`, split error `0.00e+00`, cavity survival `0.999792`, total boost defect `1.737e-07`.
  - Exact double-headroom box ($B_{\mathrm{tot}} = E_{\max} = 32.0$, compact Gaussian $q \in [6, 22]$): total, floor, and ceiling defects all `0.000e+00`.
  - **Negative control (tight uncoupled sharp ceiling $E_{\max} = 12.0 < \omega_0 + \Delta\omega_1 = 13$):** ceiling defect jumps to `5.142857`, floor defect stays `1.737e-07`, and Lean Theorem 3 decomposition holds to `5.67e-16`.
- **Goldilocks cavity window inside $E_{\max} = 16\pi$ ($\Delta q = 0.25$):**
  - At $\beta = 1.25, k_{\mathrm{cl}} = 36$: boost defect drops $1.30 \times 10^{10}\times$ from `7.4574` down to **`5.730e-10`** ($\le 10^{-8}$) while cavity survival $\|P_{\mathrm{cov}}(16\pi)\Psi\|^2$ remains **`0.986477`** (`0.997784` at $k_{\mathrm{cl}} = 32$, defect `3.163e-08`).
  - At $\beta = 1.00, k_{\mathrm{cl}} = 32$: boost defect reaches **`1.266e-09`** (`0.920307` survival); at $k_{\mathrm{cl}} = 36$, defect reaches **`1.470e-11`** (`0.772490` survival).

### Pillar (iii): Exact GSL across positive, neutral, and cooled ($\Delta A < 0$) pulses inside the bounded cavity

Coupling the live pure-GR $E_2(m=0)$ cavity gap ($\omega_0 = 1.75$) and $U_q(\mathfrak{sl}_2)_4$ corner sector to the smooth-Gamma clock inside $E_{\mathrm{tot}} \le E_{\max} = 16\pi$ verifies strict GSL monotonicity across all six horizon-crossing pulses (Fig. 3a):
- **Live unrounded pure-GR $E_2(d=4) \otimes U_q(\mathfrak{sl}_2)_4$ ladder ($d=3$, 12 coupled states, $E_{\max}^{\mathrm{coupled}} = 16.828 < 16\pi$) continuous-spectrum Type $\mathrm{II}_1$ check:** trace normalization error `1.11e-16`; cooled negative-energy pulse has $\Delta A/(4G\hbar) = -0.231021 < 0$, $\Delta S_{\mathrm{bulk}} = +0.296566$, $\Delta S_{\mathrm{gen}} = +0.065545$, matching exact continuous Type $\mathrm{II}_1$ entropy shift $\Delta S_{\mathrm{II}_1} = +0.065545$ to **`2.728e-14`**.
- **Bounded-cavity multi-mode ($M=8, \beta=1.25, E_{\mathrm{tot}} \le 16\pi$) GSL tightening across $k_{\mathrm{cl}} = 0 \to 28 \to 36$:**
  - `neutral_unitary_control`: $\Delta A = 0, \Delta S_{\mathrm{gen}} = 0$, error `3.47e-17` at $k_{\mathrm{cl}} = 36$.
  - `neutral_isoenergetic_dA0`: $\Delta A = 0, \Delta S_{\mathrm{gen}} = +0.3092$, error drops $26.8\times$ from `1.881e-01` ($k=0$) to `7.016e-03` ($k=36$).
  - `cooled_negative_energy_dA_lt_0`: $\Delta A/(4G\hbar) = -0.1773 < 0$, $\Delta S_{\mathrm{gen}} = +0.1207 > 0$, error drops $42.0\times$ from `3.909e-02` ($k=0$) to **`9.318e-04`** ($k=36$).
  - `hot_thermal_dSbulk_lt_0` ($\Delta S_{\mathrm{bulk}} = -0.4451 < 0, \Delta S_{\mathrm{gen}} = +0.2494$) and warming coherent/squeezed pulses tighten monotonically from $k=0$ to $k=28$ (`3.298e-02 -> 3.688e-03` on hot thermal, survival `0.999984`), then show a controlled upper-tail uptick at $k=36$ (`1.850e-02`, survival `0.997524`) as the high-energy tail meets the Brown-York ceiling $16\pi$.
- **Negative controls:** Dropping the area term on the hot pulse yields $\Delta S_{\mathrm{bulk}} = -0.4451 < 0$; corrupting modular temperature $\beta \to 2.5\beta$ on the cooled pulse yields $\Delta S = -0.1452 < 0$.

### Pillar (iv): Positive Euclidean transfer-operator gluing ($B_L \cup_S B_R$)

Gluing live pure-GR $B_L$ ($E_2, d_L=3$) and $B_R$ ($B_2, d_R=3$) across a shared braided $U_q(\mathfrak{sl}_2)_k$ corner ($k \in \{3, 4\}$, physical kink ladder $d_{\mathrm{lad}}=3$, unprojected edge cell $V_{1/2}^L \otimes V_{1/2}^R$ of dim `4` with Wenzl-Kirillov metric $G_q > 0$, extensive $\gamma_\eta = 0.5 A_*$) produces a strictly finite glued Hilbert space of dimension **`108`** (Fig. 3b):
- **Wall-boost gauge quotient vs. physical Hayward kink:** On the two-sided spin ladder ($\hbar = 0.05$), $[a_S, \eta_{\mathrm{kink}}]/(i\hbar) = +0.9906$ and $[\Delta a, \eta_{\mathrm{wall}}]/(i\hbar) = +0.9906$ (where $\eta_{\mathrm{kink}} = \eta_L + \eta_R$ and $\eta_{\mathrm{wall}} = \frac{1}{2}(\eta_L - \eta_R)$), while cross-brackets $[a_S, \eta_{\mathrm{wall}}]/(i\hbar) = -1.78\times 10^{-19}$ and $[\Delta a, \eta_{\mathrm{kink}}]/(i\hbar) = +4.09\times 10^{-19}$ vanish to machine precision.
- **Transfer positivity and OS reflection positivity ($k = 4$, $d = 108$):** $G_q$ minimum eigenvalue `+0.6172` (vs. naive Euclidean symmetrization tamper `-0.0774`, and `-0.1180` at $k=3$); $H_{\mathrm{glue}}$ $G_q$-self-adjointness `1.78e-14`; $T_{\mathrm{glue}}(\tau)$ minimum eigenvalue `+7.965e-14 > 0`; semigroup error `< 1e-13`; vacuum OS RP `-3.07e-16`; multi-time OS RP `+1.19e-08`; thermal OS RP `+1.55e-08`; Lorentzian $G_q$-unitarity `5.10e-14` (raw unsymmetrized `expm` `1.96e-12`); complex-$z$ Wick continuation `2.22e-17`.
- **Observer clock matching across $S$ (dressed Type $\mathrm{II}_1$):** $|\mathrm{Tr}_{\mathrm{II}_1}(\Pi) - 1| = 2.54\times 10^{-14}$, traciality error `1.69e-21`, dressed thermal OS RP minimum eigenvalue `+6.777e-06 > 0`.
- **Additivity, subadditivity, and strong subadditivity:** Decoupled product cavities obey exact additivity to `0.0`; glued $(B_L, S_{\mathrm{corner}}, B_R)$ satisfies strict subadditivity $I(B_L:B_R) = +8.753\times 10^{-4} > 0$, $I(B_L S : B_R) = +9.098\times 10^{-4} > 0$, and strong subadditivity $S(B_L S) + S(S B_R) - S(S) - S(B_L S B_R) = +8.790\times 10^{-4} > 0$. Exact $U_q(\mathfrak{sl}_2)_k$ Verlinde intertwiner dimensions match Lean 4's kernel-checked `bratteliCount` bit-for-bit across all 6 tested $(k, N_{\mathrm{punc}})$ pairs (`4, 5, 5, 8, 13, 14`).

### Pillar (v): Exact unitary Page curve of the coupled dressed cavity

Coupling the 256-dimensional live pure-GR Brown-York cavity ($d_{E_2}=4$) $\otimes$ braided $U_q(\mathfrak{sl}_2)_4$ ($G_q > 0$, $d=4$) $\otimes$ $B_2$ corner-coupled sector ($d=4$) $\otimes$ Gamma observer clock ($d=4$) to an 8-qubit radiation bath ($D_{\mathrm{tot}} = 256 \times 256 = 65{,}536$, initial cavity energy $E_{\mathrm{cav}}(0) = 7.579 < E_{\max} = 50.265$) yields (Fig. 4a):
- Exact $G_q$-unitarity of the coupled 256-dim evolution operator: `3.778e-13`.
- Exact KMS modular flow strip identity $\mathrm{Tr}(\rho_\beta A \sigma_{t-i}(B)) = \mathrm{Tr}(\rho_\beta B \sigma_{-t}(A))$: `2.219e-15`.
- Fine-grained radiation entropy $S_{\mathrm{vN}}(\rho_{\mathrm{rad}}(m))$ starts at `6.66e-16` nats ($m=0$), rises along the exact Page (1993) curve to its peak `2.2032` nats at the Page step $m = 4$ (analytic Page 1993 value `2.2749` nats, strictly inside the QES min-bound `2.7726` nats), and purifies cleanly back to **`4.441e-16` nats** at complete evaporation $m = 8$ (Schmidt parity error `7.77e-16`, global norm error `< 1e-13` at every step).
- Coarse-grained generalized entropy $S_{\mathrm{gen}}^{\mathrm{coarse}}(m)$ increases monotonically at every step ($\min \Delta S_{\mathrm{gen}}^{\mathrm{coarse}} = +0.2426 > 0$), while the non-unitary Hawking thermal negative control fails to purify and ends at `5.5452` nats ($8 \ln 2$).

---

## 5. Artifacts and verification provenance

All outputs reside in `/Users/ricfulop/.local/share/openresearch/files/scratch-db17dab4/moonshot3-unified-cavity-ii1-2026-12-01/` and committed code lives strictly under `exploratory/unified_cavity_ii1/` on branch `explore/moonshot3-unified-cavity-ii1`:
- Lean 4 proof suite: `unified_cavity_ii1.lean` (`exit 0`, `0 sorry`, `0 warnings`, `#print axioms` clean).
- Verification lab and test suite: `exploratory/unified_cavity_ii1/unified_cavity_ii1_lab.py`, `exploratory/unified_cavity_ii1/test_unified_cavity_ii1.py` (`7/7` pytest passing in `8.05s`), `exploratory/unified_cavity_ii1/plot_and_audit_unified_cavity_ii1.py`.
- Data and logs: `results_unified_cavity_ii1.json`, `audit_summary.json`, `decisions.tsv`.
- Figures (300-dpi PNG, PDF, SVG; `pdffonts` verified exclusively `Arial-BoldMT`, `Arial-ItalicMT`, `ArialMT`):
  - `figures/fig1_postulate_reduction_and_clog.{png,pdf,svg}`
  - `figures/fig2_double_cutoff_cavity_covariance.{png,pdf,svg}`
  - `figures/fig3_bounded_gsl_and_glued_transfer.{png,pdf,svg}`
  - `figures/fig4_unitary_page_curve_and_architecture.{png,pdf,svg}`
