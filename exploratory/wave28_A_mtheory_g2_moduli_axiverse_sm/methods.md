# Methods & Reproducibility Protocol — Wave 28 Track W28-A

## 1. Scope & Hygiene Governance

- **Track:** `wave28_A_mtheory_g2_moduli_axiverse_sm` (`W28-A`)
- **Branch:** `research/wave28-A-mtheory-g2-moduli-axiverse-sm-2026-12-06` (branched directly from clean `origin/main` = `86058231da7fe02bdb454ce7ff76a36a8bbbe6a9`; quarantined non-ancestors `c3c4dca`, `a0a5f68`, `417c8be` verified exit `1`)
- **Task-0 Frozen Gate:** `design_gate.json`, `verdict.py`, and `test_gate.py` were committed at Task 0 before any main physics computation (`6a776f1c6a988da4c867648f8ee19168c8570c25`) and verified byte-identical (`0`-byte diff, exact SHA-256 invariance) through final commit.
- **Compute Policy:** `$0` remote cloud spend, `0` tracked cloud runs, 100% single-threaded local CPU (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `PYTHONDONTWRITEBYTECODE=1`, `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1`, `nice -n 19`).
- **Anti-Proxy Discipline:** `fabricated_proxy_spectrum_used = false` strictly enforced; Link-4 credit stays fail-closed `OPEN` unless a concrete compact $G_2$ manifold clears Pillars 1–3 and Link 1 (`W26-1`) simultaneously.

---

## 2. Pillar 1 — Compact $G_2$ Geometry, Chiral $SU(5)$/SM Singularities, & Racetrack Cycles

Implemented in `pillar1_g2_geometry_chiral_sm.py` $\to$ `results/p1_g2_geometry_chiral_sm.json`:

1. **Compact $G_2$ Family Census:** Audits all three proved compact $G_2$-holonomy constructions — Joyce orbifold resolutions $T^7/\Gamma$ (Joyce 1996/2000; Barrett–Lukas `hep-th/0411071`; Acharya–Baldwin `2309.12869`), Twisted Connected Sums `TCS` (Kovalev 2003; Corti–Haskins–Nordström–Pacini `1207.4470`; Halverson–Morrison `1412.4123`; Guio–Jockers–Klemm–Yeh `1702.05435`; Braun–Schäfer-Nameki `1708.07215`; Braun et al. `1803.02343`, `1812.06072`), and Extra-Twisted Connected Sums `ETCS` (Nordström `1809.09083`; Goette–Nordström `2010.16367`) — alongside local non-compact conical/Higgs-bundle models (Acharya–Witten `hep-th/0109152`; Pantev–Wijnholt `0905.1968`; `1812.06072`).
2. **Discrete Wilson Lines & Ray–Singer Torsion:** For $Q_{\rm vis} = S^3/\mathbb{Z}_q$ breaking $SU(5) \to SU(3)\times SU(2)\times U(1)_Y$ ($k_Y = 5/3$ exact), evaluates Friedmann–Witten (`hep-th/0211269` Eqs. (3.29), (4.10)–(4.14)):
   $$L(Q) = 4q \sin^2\!\left(\frac{5\pi w}{q}\right), \quad G_N = \frac{\alpha_{\rm GUT}^3 L(Q)^{2/3}}{32\pi^2 a M_{\rm GUT}^2}, \quad M_{11} = \frac{2\pi M_{\rm GUT}}{\alpha_{\rm GUT}^{1/3} L(Q)^{1/3}},$$
   with $a \equiv V_X / V_Q^{7/3}$, $\tilde V_Q = \alpha_{\rm GUT}^{-1} = 25$, $\tilde V_X = a \tilde V_Q^{7/3}$, and $M_{\rm KK,bulk} = M_{11} / \tilde V_X^{1/7}$.
3. **ABKKS Hidden-Sector Racetrack Ranks:** Evaluates the exact Acharya–Bobkov (`0810.3285` Eq. (141)) zero-CC tuning formula
   $$P_{\rm eff}(\Delta Q) = \frac{14(3\Delta Q - 2)}{3\left(3\Delta Q - 2\sqrt{6\Delta Q}\right)}, \qquad \Delta Q = Q - P \ge 3,$$
   alongside the single-cycle Wilson-line unification rank $A_{P+Q}$ for $SU(P+1+Q) \to SU(P+1)\times SU(Q)\times U(1)$.

---

## 3. Pillar 2 — 120-Digit Full $(2b_3 + 2)\times(2b_3 + 2)$ Real dS Moduli Stabilization

Implemented in `pillar2_120digit_g2_ds_moduli_stab.py` $\to$ `results/p2_120digit_g2_ds_moduli_stab.json` at `mp.mp.dps = 120`:

1. **Exact 4D $\mathcal{N}=1$ SUGRA Potential (`0810.3285` Eqs. (5), (74)–(78)):**
   $$K = -3\ln\!\left(4\pi^{1/3} V_X(s_1,\dots,s_{b_3})\right) + \frac{\phi\bar\phi}{V_X} + c_4\left(\frac{\phi\bar\phi}{V_X}\right)^2, \qquad W = A_1 \phi^a e^{i b_1 f_1(z)} - A_2 e^{i b_2 f_2(z)},$$
   with $z_i = t_i + i s_i$, $\phi = \phi_R + i \phi_I$, $b_1 = 2\pi/P$, $b_2 = 2\pi/Q$, $a = -2/P$, and exact degree-$7/3$ homogeneity of $V_X(s)$.
2. **Exact Real Kinetic Metric & Physical Mass Matrix:** Using the Jacobian $J_A^I = \partial\Phi^I/\partial x^A$ on $x = (s_1,\dots,s_{b_3},\phi_R,t_1,\dots,t_{b_3},\phi_I)$, constructs $\mathcal{G}_{AB} = 2\operatorname{Re}(J^\dagger K_{I\bar J} J)$, checks strict positive-definiteness of $\mathcal{G}$, computes the full $(2b_3+2)\times(2b_3+2)$ real Hessian $H_V$ with central differences $h = 10^{-22}$ ($>40$ exact digits per entry), and diagonalizes $M_{\rm phys}^2 = \mathcal{G}^{-1/2} H_V \mathcal{G}^{-1/2} / m_{3/2}^2$ at 120-digit `mpmath` precision.
3. **Sub-Experiments:**
   - **2A:** Non-diagonal $b_3=2$ AB08 Eq. (147) benchmark ($V_X = s_1^{7/6}s_2^{7/6} + \frac{1}{3}s_1 s_2^{4/3} + \frac{1}{2}s_1^{1/3}s_2^2$, $P=27, Q=30, A_1=27$) tuned to $V_0 / (m_{3/2}^2 M_P^2) = +10^{-24}$, plus subleading M2-instanton axion-lifting probe.
   - **2B:** Scan over $b_3 \in \{2,3,5,7,10,23,43,50,100\}$ ($Q \in \{15, 30\}$) for democratic monomial $V_X$, non-diagonal $b_3=3$ full $8\times 8$ Hessian, and hierarchical Acharya–Pongkitivanichkul (`1512.07907` Eqs. (3.31)–(3.32)) exponents proving the Pigeonhole 3-Cycle Volume Wall $\min_i(N_i s_i) \le V_Q/b_3$.
   - **2C:** Non-proportional hidden cycles $f_1 \neq f_2$ stability test ($N_1=(1,1)$ vs $N_2 \in \{(1.02,1), (1.10,1), (2,1)\}$, and orthogonal $(1,0)$ vs $(0,1)$).
   - **2D:** Continuation scan in unknown quartic meson Kähler coefficient $c_4 \in [-0.20, +0.20]$ around $\phi_c^2 = 0.746$.
   - **2E:** Exact evaluation of the TCS Kovalev-limit Kähler potential (`1702.05435` Eq. (4.13)) verifying $K^{I\bar J}K_I K_{\bar J} = 7$ to $<10^{-110}$.

---

## 4. Pillar 3 — $G_2$ Axiverse Hydra, Wino Sommerfeld DM, BHSR, & Proton Decay

Implemented in `pillar3_g2_axiverse_hydra_day0.py` $\to$ `results/p3_g2_axiverse_hydra_day0.json`:

1. **$G_2$ Multi-Axion Dark Radiation Hydra (`1512.07907`, `0804.0863`, `2503.14454`):**
   - Exact orthogonal ABKKS mass eigenbasis $U_{kj}$ (`1512.07907` Eq. (3.26)) with heavy mode $U_{k,b_3} = \sqrt{3 a_k / 7}$ and $(b_3-1)$ degenerate light moduli orthogonal to $\delta V_X$.
   - Projects canonical cubic modulus–axion couplings $U_{kj}/\sqrt{a_k}$ onto the $(b_3-1)$-dimensional light-axion subspace $P_{\rm light} = I - e_{\rm heavy} e_{\rm heavy}^T$: $\Gamma(X_j \to \text{light axions}) = \frac{1}{48\pi}\|P_{\rm light}\operatorname{diag}(U_{\cdot j}/\sqrt{a}) P_{\rm light}\|_F^2\, m_X^3/M_P^2$, plus exact numerical third-derivative computation for non-diagonal AB08 Eq. (147).
   - Evaluates $\Delta N_{\rm eff} = \frac{43}{7}(g_*(T_\nu)/g_*(T_{\rm rh}))^{1/3} \Gamma_{\rm ax}/\Gamma_{\rm vis}$ against ACT DR6 P-ACT-LB 95% CL $\Delta N_{\rm eff} < 0.17$ (`2503.14454` Eq. (32)).
2. **2-Channel Non-Relativistic Sommerfeld Wino Solver (`1307.4082`, `2608.07234`):**
   - Solves the coupled $(\chi^0\chi^0, \chi^+\chi^-)$ radial Schrödinger Jost matrix backward from $r_{\max}$ to $r_{\min}$ using `scipy.integrate.solve_ivp(..., method="DOP853", rtol=1e-9, atol=1e-11)` with $\delta m = 164.4\,\text{MeV}$, $\alpha_2 = 1/29.5$, $\alpha_{\rm em} = 1/128$, $m_W = 80.379\,\text{GeV}$, $m_Z = 91.1876\,\text{GeV}$, plus NLL electroweak Sudakov resummation $F_{\rm NLL} = \exp[-2(\alpha_2/\pi)\ln^2(2m_{\tilde W}/m_W)]$.
   - Grades against H.E.S.S. 2026 IGS 546h line limits (`2608.07234`, Einasto / NFW / cored cNFW), Fermi-LAT dSph $W^+W^-$, LHC disappearing tracks ($m_{\tilde W} \ge 500\,\text{GeV}$), and pre-BBN non-thermal relic abundance $\Omega_{\tilde W}^{\rm NT} h^2 = \Omega_{\tilde W}^{\rm th} h^2 (T_F/T_{\rm rh})$ (`0804.0863` Eq. (A.29)).
3. **BHSR & Proton Decay:**
   - Evaluates canonical $f_{a,i} = \frac{\sqrt{3 a_i/2}}{2\pi s_i} M_P$ against Witte–Mummery (`2412.03655`) stellar-mass BHSR $[10^{-14}, 10^{-10}]\,\text{eV}$ ($f_a > 10^{14}\,\text{GeV}$, immune to SMBH stellar quenching `2610.40895`) and SMBH BHSR $[2.6\times 10^{-21}, 9.6\times 10^{-17}]\,\text{eV}$ (with explicit `2610.40895` caveat).
   - Evaluates Friedmann–Witten (`hep-th/0211269` Eq. (5.14)) amplitude enhancement $\mathcal{E}_{\rm FW} = \frac{C}{2} L(Q)^{2/3} \alpha_{\rm GUT}^{-1/3}$ across $Q = S^3/\mathbb{Z}_q$ ($q \in \{2,3,4,6,7,8\}$, $C \in \{0.5, 1.0, 2.0\}$) against Super-K (`2010.16098`, `1408.1195`) and Hyper-K (`1805.04163`).

---

## 5. Pillar 4, Independent Cross-Check, Lean 4.36.0, & Exact Reproduction Commands

- **Link 1 (`pillar4_link1_w26_1_and_link4.py`):** SHA-256 verifies all 7 files in `inputs/pinned_w26_1/` against `design_gate.json` and grades clearly labeled EFT-only $G_2$ benchmarks plus coupled-SDP/single-channel/weak-coupling calibration probes through `uv_eft_gate.py`.
- **V1A (`crosscheck_independent.py`):** Zero-import 100-digit independent recomputation of 16 checks across Pillars 1–4, including exact closed-form derivation of the democratic Hydra identity $\Delta N_{\rm eff} = \frac{43}{49}(b_3 - 2) / [1 + \frac{9/7}{b_3 - 1}]$.
- **V1B (`lean/Wave28TrackA.lean`, `lean_verify.py`):** Pure-`Init` Lean 4.36.0 certificate (19 theorems, 0 external imports, 0 warnings, 0 `sorry`, 0 `Classical.choice`, 0 `native_decide`, 10/10 live failing kernel mutations rejected).

### Exact Reproduction Commands

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
cd exploratory/wave28_A_mtheory_g2_moduli_axiverse_sm

# Full deterministic regeneration + handoff + 300-dpi Arial-only PNG/PDF figures
nice -n 19 python3 reproduce.py

# Deterministic byte-identical replay, Task-0 freeze, hygiene, and pdffonts verification
nice -n 19 python3 reproduce.py --check

# Complete test suite (strict warning-as-error mode)
nice -n 19 python3 -m pytest -p no:cacheprovider -W error
```
