# Wave 31 Track W31-A — Mathematical Methods, Literature Grounding, and Verification Protocol

## 1. Reference Constants & Cosmological Scales

All quantitative evaluations in Pillars 1–4 use `mpmath` at `120` decimal digits of working precision (`mp.dps = 120`, strictly exceeding the frozen floor `min_mpmath_dps = 100`) together with exact `sympy` symbolic algebra for every identity.

- Reduced Planck mass (anchored to audited Wave 25 `A5` `c3_results.json` on `origin/main` `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`):
  $$M_P = 2.43536 \times 10^{18}\,\mathrm{GeV}, \qquad M_{\rm Pl} = \sqrt{8\pi}\,M_P \approx 1.220908446981 \times 10^{19}\,\mathrm{GeV}.$$
- Present Hubble parameter (Wave 25 `A5` benchmark):
  $$H_0 = 1.43692352 \times 10^{-42}\,\mathrm{GeV}, \qquad \Omega_\Lambda = 0.6847.$$
- Critical and observed vacuum energy densities:
  $$\rho_{\rm crit,0} = 3 M_P^2 H_0^2 = 3.6737948325 \times 10^{-47}\,\mathrm{GeV}^4,$$
  $$\Lambda_{\rm obs} = \Omega_\Lambda \rho_{\rm crit,0} = 2.5154473218 \times 10^{-47}\,\mathrm{GeV}^4 = 7.1509304213 \times 10^{-121}\,M_P^4 = 1.1320948975 \times 10^{-123}\,M_{\rm Pl}^4.$$
- Standard Model electroweak, QCD, and dark-radiation inputs:
  $v_{\rm EW} = 246.22\,\mathrm{GeV}$, $m_H = 125.25\,\mathrm{GeV}$, $m_t = 172.69\,\mathrm{GeV}$, $m_e = 5.1099895 \times 10^{-4}\,\mathrm{GeV}$ (pinned in Wave 25 `A1c` `sm_light_spectrum_v1.json`), $\Lambda_{\rm QCD} = 0.2\,\mathrm{GeV}$, $f_\pi = 0.0924\,\mathrm{GeV}$, $m_\pi = 0.13957\,\mathrm{GeV}$.

## 2. Pillar 1 Methodology — Global, Local 4-Form, and *Omnia Sequestra* Sequestering

### 2.1 Global Kaloper–Padilla Sequestering (`1309.6562v2`, `1406.0711v3`)
The global action couples global variables $(\Lambda, \lambda)$ to matter via $\tilde{g}_{\mu\nu} = \lambda^2 g_{\mu\nu}$:
$$S = \int d^4x\,\sqrt{-g}\left[\frac{M_P^2}{2}R - \Lambda + \lambda^4 \mathcal{L}_m(\lambda^{-2} g^{\mu\nu}, \Phi)\right] + \sigma\!\left(\frac{\Lambda}{\lambda^4 \mu^4}\right).$$
Varying with respect to $\Lambda$ and $\lambda$ eliminates $\sigma'$ and fixes the spacetime average
$$\Lambda = \frac{1}{4}\langle T^\mu{}_\mu \rangle - \Delta\Lambda, \qquad \langle X \rangle \equiv \frac{\int d^4x\,\sqrt{-g}\,X}{\int d^4x\,\sqrt{-g}},$$
yielding the trace-subtracted Einstein equation $M_P^2 G^\mu{}_\nu = T^\mu{}_\nu - \frac{1}{4}\delta^\mu{}_\nu \langle T^\alpha{}_\alpha \rangle - \Delta\Lambda\,\delta^\mu{}_\nu$. Decomposing $T^\mu{}_\nu = -V_{\rm vac}\delta^\mu{}_\nu + \tau^\mu{}_\nu$, the constant $V_{\rm vac}$ cancels identically (verified symbolically in SymPy and formally in Lean 4 Theorem 1). However, $\sigma'(\Lambda/(\lambda^4\mu^4)) = \lambda^4\mu^4 \int d^4x\,\sqrt{-g}$ diverges as $V_4 \to \infty$, forcing either $\lambda \to 0$ (all physical masses vanish) or a finite-4-volume Big Crunch spacetime incompatible with eternal de Sitter or infinite Minkowski vacua.

### 2.2 Local 4-Form Sequestering & Mixed Graviton-Matter Loops (`1505.01492v2`, `1606.04958v1`, `1812.11625v3`)
Promoting $\Lambda, \kappa^2 \equiv M_P^2$ to local fields constrained by two 4-forms $F_4 = dA_3$, $\hat F_4 = d\hat A_3$ yields the action (`1505.01492v2`, `1606.04958v1` Eq. 1)
$$S = \int d^4x\,\sqrt{-g}\left[\frac{\kappa^2}{2}R - \Lambda + \mathcal{L}_m(g,\Phi)\right] + \int \left[\sigma\!\left(\frac{\Lambda}{\mu^4}\right)F_4 + \hat\sigma\!\left(\frac{\kappa^2}{M_P^2}\right)\hat F_4\right].$$
On-shell, $\partial_\mu \Lambda = \partial_\mu \kappa^2 = 0$, while the integrated 4-form equations yield $\langle R \rangle$ proportionality via the flux ratio $c/\hat c$. Evaluating `1606.04958v1` Eq. (7) for the quantum-corrected effective potential including graviton loops,
$$V_{\rm grav}(M, \kappa) = a_0 M^4 + a_1 \frac{M^6}{\kappa^2} + a_2 \frac{M^8}{\kappa^4} + \dots,$$
the $\kappa^2$-variation shifts the residual cosmological constant to
$$\Lambda_{\rm eff} = \frac{1}{4}\langle \tau^\mu{}_\mu \rangle + \Delta\Lambda - a_1\frac{M^6}{2\kappa^2} - a_2\frac{M^8}{\kappa^4} + \dots$$
While the $a_0 M^4$ pure matter term cancels identically, the mixed matter-graviton loop terms $-a_1 M^6/(2 M_P^2) - a_2 M^8/M_P^4$ are **not** cancelled (verified symbolically and in Lean 4 Theorem 2). Furthermore, `1812.11625v3` Sec. 3.1 shows that matching observed dark energy in finite 4-volume requires boundary flux tuning $|\hat c/c| = (2\Lambda_{\rm obs}/(\mu^4 M_P^2))\cdot(\text{O}(1))$.

### 2.3 Phase Transitions & Bubble Nucleation in Local Sequestering (`1604.04000v1`)
Across a phase transition separating pre-transition vacuum $V_+$ ($q_+^2 = V_+/(3M_P^2)$) and post-transition vacuum $V_-$ ($q_-^2 = V_-/(3M_P^2)$) with 4-volume ratio $I = V_+/V_-$, `1604.04000v1` Eqs. (54)–(55) give
$$q_-^2 = \Lambda_{\rm flux} - \frac{\Delta q^2}{1 + I^{-1}}, \qquad q_+^2 = \Lambda_{\rm flux} + \frac{\Delta q^2}{1 + I}, \qquad \Delta q^2 \equiv q_+^2 - q_-^2.$$
For de Sitter-to-de Sitter transitions (`1604.04000v1` Eq. D5), $I_{\rm dS\to dS} = \mathcal{C}\,q_-/q_+$. Substituting $I = q_-/q_+$ ($\mathcal{C}=1$) gives the exact algebraic see-saw identity (Lean 4 Theorem 4):
$$\Lambda_{\rm flux} = q_- q_+ \implies \frac{\Lambda_{\rm flux}}{H_0^2} = \frac{q_+}{H_0}\sqrt{\Omega_\Lambda}.$$
For any transition into AdS ($\text{dS}\to\text{AdS}$, $\text{Minkowski}\to\text{AdS}$, $\text{AdS}\to\text{AdS}$), the AdS interior crunches in finite proper time while the exterior has infinite 4-volume ($I = \infty$, `1604.04000v1` Eqs. 60–62), yielding $q_-^2 = \Lambda_{\rm flux} - \Delta q^2$: **100% of the jump fails to sequester**.

### 2.4 *Omnia Sequestra* Gauss–Bonnet Extension (`1606.04958v1`, `1903.02829v1`)
Adding the topological Gauss–Bonnet coupling $\int d^4x\,\sqrt{-g}\,\theta(\kappa^2, \Lambda) R_{\rm GB}$ cancels flat-space graviton loops, but in FLRW cosmology (`1903.02829v1` Eq. 3.6) relates $\Delta\Lambda$ to the spacetime average of quadratic curvature:
$$\langle R_{\rm GB} \rangle = -\frac{4}{3 M_P^4}\left[\frac{1}{2}(1+3w)\langle \rho^2 \rangle + \dots\right] \quad \text{(verified in Lean 4 Theorem 3)}.$$
Radiation domination ($w = 1/3$, $\rho \propto a^{-4}$) produces a Big-Bang UV divergence $\int_{a_{\rm UV}}^{a_{\rm eq}} da\,a^3 H^{-1} \rho^2 \propto a_{\rm UV}^{-3}$ that can only be diluted below $\Lambda_{\rm obs}$ by a sufficiently large future 4-volume (`1903.02829v1` Sec. 3.3), yielding the exact future e-fold lower bound $\Delta N_{\rm future} = \ln(a_{\max}/a_0)$ computed to 120 digits for $M_{\rm UV} \in \{1\,\mathrm{TeV}, 10^{16}\,\mathrm{GeV}, M_P, M_{\rm Pl}\}$ and for EW/QCD/GUT phase transitions.

### 2.5 Four-Form Membrane Nucleation & Membrane WGC (`2303.17723v1`)
Following `2303.17723v1` (Lüst–Padilla–Palti):
- Single 4-form Brown–Teitelboim requires $|q| \le \Lambda_{\rm obs}/M_P^2 \approx 7.15 \times 10^{-121} M_P^2$, which suppresses reheating below $T_{\rm BBN} = 1\,\mathrm{MeV}$ by `-35.15` dex (empty-universe obstruction).
- Multi-form Bousso–Polchinski probabilistic stability of a near-Minkowski vacuum against rapid decay (`2303.17723v1` Eq. 6.29) imposes
  $$\frac{M_P q}{\tau} \le \left(\frac{9 e \pi}{32 N}\right)^{1/4} < 1 \quad \forall N \ge 3 \qquad (\text{proven axiom-free in Lean 4 Theorem 6}),$$
  directly contradicting the unit membrane Weak Gravity Conjecture $M_P q/\tau \ge 1$.
- Kaloper–Westphal irrational-charge flux cascades yield bounce action $B_c = 1184.35$ at $q = 0.1 M_P^2$ only by omitting $F_4^2$ kinetic terms and requiring irrational charge ratios.

## 3. Pillar 2 Methodology — Unimodular Gravity UV Quantization & Wave 25 Link-1 Calibration

- **Propagating DOF & Tree Equivalence (`1301.5130v3`, `1605.02667v1`):** Both `TDiff`/`WTDiff` ($\sqrt{-g} = \omega$) and Henneaux–Teitelboim (`Diff` + 3-form Stückelberg $A_3$, `HT89`) propagate exactly `2` massless helicity-$\pm 2$ graviton modes (`0` ghosts, Lean 4 Theorem 9), with identical on-shell TT propagator residues and tree-level graviton amplitudes to GR.
- **Audited Wave 25 Link-1 Verification:** `pillar2_unimodular_uv_link1.py` hashes all `7` Wave 25 `A5`/`A1c`/`A2d`/`A3g` files live on disk against the frozen `design_gate.json` SHA-256 pins, recomputes the live Standard Model 1-loop pure-$g_2$ and RN-WGC positivity margins directly from `sm_light_spectrum_v1.json`, and runs three live negative controls (flipped-sign pure-$g_2$, flipped-sign RN-WGC, and `A1c` matrix determinant violation `-0.15294 < 0`). Passing IR positivity yields diagnostic IR EFT admissibility only (`link1_full_pass_granted = false`) because unimodular gravity is UV non-complete.
- **Phase-Transition Pre-Tuning (`1409.3573v2`, `1505.04978v4`, `2203.15714v3`):** Taking the covariant divergence of the trace-free Einstein equation enforces $\partial_\mu(R/4 + \kappa^{-2} T/4) = 0$, introducing a spacetime-constant integration constant $\Lambda_{\rm int}$ ($\partial_\mu \Lambda_{\rm int} = 0$). Because $\Lambda_{\rm int}$ cannot dynamically shift across cosmic phase transitions, avoiding catastrophic vacuum-energy domination today requires pre-tuning $\Lambda_{\rm int}$ before QCD (`+43.80` dex bag / `+42.82` dex chiral), EW tree (`+54.67` dex), EW 1-loop top Coleman–Weinberg (`+53.83` dex, proving loop-order-dependent retuning), and GUT (`+110.60` dex).
- **1-Loop Counterterms, Non-Minimal RG Split, & Euclidean Unboundedness (`1505.01995v4`, `2006.06698v3`, `2207.08499v2`, `1907.11173v1`):**
  - `1505.01995v4` Eqs. (3.39)–(3.45): Exact symbolic cancellation of the gauge parameter $\alpha$, yielding the on-shell 1-loop divergence $\frac{119}{90} E_4 - \frac{83}{120} R^2$ (Euler coefficient shift $+\frac{13}{90}$ vs GR's $\frac{53}{45}$, Lean 4 Theorem 7).
  - `2006.06698v3` Eq. (173) vs (A9): Exact physical beta-function split for a non-minimally coupled scalar $\xi \phi^2 R$:
    $$\beta_{\rm UG}(\Delta) - \beta_{\rm GR}(\Delta) = -\frac{15}{2\pi^2}\,\Delta\,G\,\xi \qquad (\text{Lean 4 Theorem 8}).$$
  - `2207.08499v2` Eq. (109): Unboundedness of the Euclidean unimodular path integral along longitudinal diffeomorphisms; `1907.11173v1` leaves Lorentzian unitarity and higher-curvature ghost freedom open in unimodular asymptotic safety.

## 4. Pillar 3 Methodology — Idealized 4D CC Oracle String-Unlock Audit

To test whether *any* CC mechanism could rescue previously obstructed string constructions without $\overline{D3}$ uplift, we grant an idealized 4D CC oracle ($V_0 \mapsto \Lambda_{\rm obs}$ at zero cost, $Q_{\rm throat}^{\rm quot} = 0$) and audit every remaining non-CC obstruction across all three predecessor catalogs:

1. **Universal Algebraic Invariance & 10D/4D Weyl-Frame Mismatch:**
   - Adding a constant $\Lambda_{\rm int}$ in 4D Einstein frame leaves $\partial_I V$ and $\partial_I\partial_J V$ strictly invariant (Lean 4 Theorem 10), so every runaway slope and tachyon persists.
   - Fixing the 10D unimodular determinant instead produces a 4D Einstein-frame potential $\Lambda_{10,E}\,\mathcal{V}_E^{-1}$ (Einstein frame) or $\Lambda_{10,s}\,e^{5\phi/2}\mathcal{V}_E^{-1}$ (string frame), which is itself a runaway potential rather than a constant CC (Lean 4 Theorem 13).
2. **`W29-NS` (`5` families + Freund–Rubin + Dudas–Mourad):** Audits exact orientifold slope $\sqrt{6}$, heterotic Casimir radion tachyon $\eta_V < -16/3$ (Lean 4 Theorem 14), Banks–Zaks (`2412.01914`) $>20$ unstabilized geometric moduli, circle enhancements `0/107` minima (`2307.13745`), rigid asymmetric orbifolds slope $2\sqrt{2}$ (`2406.00185`), antiperiodic Scherk–Schwarz Witten Bubble of Nothing $S_{\rm BoN} = \pi^2 M_P^2 / (4 M_{\rm SS}^2) < 560$ for $M_{\rm SS} > 1.61655 \times 10^{17}\,\mathrm{GeV}$, dark radiation $\Delta N_{\rm eff} = 1.660 > 0.17$ for 62 hidden bosons (max 6 thermal bosons, Lean 4 Theorem 15), Freund–Rubin BF tachyons and WGC brane decay, and Dudas–Mourad 10D singularities.
3. **`W28-B2` (`16` published + `1,159,086` `CMMNS26` vacua):**
   - For the 11 moderate-$W_0$ vacua (`MMNS24` Ex1–5, `CMMNS26` Ex1–6) and the `1,159,086` `CMMNS26` ensemble, removing the single $\overline{D3}$ pair ($Q = -2$ covering) triggers an exact **D3-tadpole Gauss-law overflow** $Q_{\rm rem}^{\rm cov} = Q_O^{\rm cov} - Q_{\rm flux+bdl}^{\rm cov} = -2 < 0$ (deficit `-8` relative to a minimal $+6$ fractional-D3 SM quiver, Lean 4 Theorem 11), while `Jain 2610.28730` ($I_Q = 0$), `BMP07` ($h^{1,1}_- = 0$), `0/347` spare rigid divisors, $\tau_{s,\min}^{\rm ED3} < 1$, and `0` light Kähler QCD axions all persist.
   - For the 5 `DKMMR21` SUSY AdS vacua (`2107.09064v3`), solving the universal cosmological moduli problem (CMP) bound $m_{\rm mod} = 2 m_{3/2}\ln(M_P/m_{3/2}) \ge 30\,\mathrm{TeV}$ to 120 digits yields $m_{3/2,\min} = 413.07524714698\,\mathrm{GeV}$ (exact root residual `0.0`), leaving all `5/5` vacua short by `-12.61` to `-90.43` dex (and `3/5` failing Eöt-Wash fifth-force bounds by `-40.0` to `-74.7` dex).
   - Setting $W_0 = 0$ (Minkowski KKLT) eliminates the negative AdS term and leaves a strict non-perturbative runaway $\partial_T V < 0$ everywhere.
4. **`W29-G` (`11` global F-theory / Whitney / CY4 / exceptional geometries):** Setting $Q_{\rm throat}^{\rm quot} = 0$ still leaves all `5/5` global Whitney and large-$h^{3,1}$ elliptic CY4 geometries failing the Tadpole Conjecture at $\alpha_{\rm TC} = 1/3$ (`CQSV22` `-1097.33`, `BBGL20` `-320.67`, `TW15` `-25197.33`, `CQV20` `-59.67`, `CGLP24` `-5.33`, Lean 4 Theorem 12), while `WANG20` (Open Corner R1) lacks weak coupling, Kähler stabilization, and chiral SM, and `LT22 E_6 dP_4` lacks Yukawas and moduli stabilization.

## 5. Pillar 4 Methodology — Inflation, PPN, BBN, and SM Higgs Metastability

- **Slow-Roll Inflation vs Sequestering (`1406.0711v3`, `1604.04000v1`):** For 5 benchmark scenarios ($V_{\rm inf}^{1/4} \in [10^{10}, 10^{16}]\,\mathrm{GeV}$, $N_{\rm inf} = 60$, $T_{\rm RH} \in [10^4, 10^{15}]\,\mathrm{GeV}$), we evaluate the exact worldvolume suppression ratio $|\Lambda_{\rm inf}|/V_{\rm inf} = \mathcal{V}_{4,\rm inf}/\mathcal{V}_{4,\rm tot}$ including matter-like reheating expansion $(a_{\rm end}/a_{\rm RH})^3 = \min(1, \rho_{\rm RH}/V_{\rm inf})$ alongside the conservative instantaneous-reheating upper bound.
- **IR & Local Gravity (`1507.04158v2`, `1604.04000v1`):** Local 4-form sequestering and unimodular gravity give exact PPN $\gamma = 1$, $\beta = 1$, fifth-force coupling $\alpha_{\rm 5th} = 0$, and $\Delta N_{\rm eff} = 0$ (contrasted with the excluded `BDRW15` localized dilaton and untuned unimodular BBN overshoots of `+8.66` dex QCD and `+19.53` dex EW). For SM Higgs metastability, we verify `1604.04000v1` Eq. (34): healthy Minkowski-to-AdS tunneling suppression requires $r_{\hat\sigma} > 2, r_\sigma > 0$, whereas linear $\hat\sigma$ ($r_{\hat\sigma} = 1$) flips the Euclidean action sign (`-12 < 0`, Lean 4 Theorem 5).

## 6. Independent Verification, Pure-`Init` Lean 4 Scope, and Reproducibility

- **Independent Zero-Local-Import Cross-Check (`crosscheck_independent.py`):** AST-verified zero local imports; independently recomputes `18` benchmark quantities spanning all 4 pillars using independent root solvers (`scipy.optimize.brentq`) and `150`-digit `mpmath`, requiring `max_rel_err <= 1e-9` (achieved `0.0`).
- **Pure-`Init` Lean 4 Formalization (`lean/Wave31TrackA.lean`, `lean_verify.py`):** Compiles cleanly under Lean 4.36.0 with zero external imports (`no Mathlib`), zero warnings, zero `sorry`, zero `native_decide`, zero `Classical.choice`, `18` kernel-checked theorems (`8` strictly axiom-free, `10` using only `propext` / `Quot.sound`), and `10/10` live adversarial kernel mutations rejected (`0` escaped).
  - *Bounded Scope Disclosure:* The Lean 4 certificate formally proves the exact algebraic identities, integer-cleared rational inequalities, Weyl-frame scaling exponents, tadpole deficits, and the deterministic fail-closed 3-way verdict logic. Curved-spacetime QFT path integrals, differential geometry, and 120-digit transcendental evaluations are verified numerically in Python/SymPy and cross-checked in `crosscheck_independent.py`.
- **Single-Threaded Deterministic Reproduction:**
  ```bash
  export PATH="$HOME/.elan/bin:$PATH"
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
  nice -n 19 python3 exploratory/wave31_A_vacuum_energy_sequestering_unimodular_uv/reproduce.py --all
  nice -n 19 python3 exploratory/wave31_A_vacuum_energy_sequestering_unimodular_uv/reproduce.py --check
  nice -n 19 pytest -p no:cacheprovider -W error -v exploratory/wave31_A_vacuum_energy_sequestering_unimodular_uv
  ```
