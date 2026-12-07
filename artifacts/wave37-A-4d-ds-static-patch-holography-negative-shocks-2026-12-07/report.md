# Wave 37 Track W37-A: 4D Static-Patch dS Holography, Negative Shocks & Matter

**Frozen Verdict:** `SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH`  
**Branch:** `research/wave37-A-4d-ds-static-patch-holography-negative-shocks-2026-12-07`  
**Baseline (`origin/main`):** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`  
**Frozen Task-0 Commit:** `96537f5efc0110365d014945e2aec103094f2e99` (`0`-byte diff, `4/4` SHA-256 parity)  
**Quarantine Ancestor Checks:** `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9` (`rc=1`), `a0a5f688fbb2e7f5059e872d5cf42876024236f8` (`rc=1`), `417c8bef2b3726c30a28f50eb7ae417347029945` (`rc=1`)  
**Governance & Spend:** `LINK1-CONDITIONAL`, `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`, remote cloud spend `` `$0` ``, `0` tracked cloud runs, single-threaded local CPU (`nice -n 19`) only. Paper I and Paper II distinct nonlinear regulators are preserved without conflation; refuted `W26-1` is excluded and `2d7ad976` remains strictly tagged `W26-1R_UNAUDITED_CANDIDATE`.

---

## Executive Summary

Track `W37-A` evaluates whether **4D static-patch de Sitter holography** (finite Gibbons–Hawking entropy $S_{\rm dS} = \pi M_{\rm Pl}^2 / H^2$ with a Chandrasekaran–Longo–Penington–Witten Type $\mathrm{II}_1$ observer algebra) can serve as a consistent non-perturbative UV gravity host for 4D propagating gravitons, 3-generation chiral Standard Model (`48`-Weyl) matter, and real cosmological expansion.

**Bottom line (`SCOPED_OBSTRUCTION_4D_DS_STATIC_PATCH`):** Every encouraging 1-loop / linearized building block is independently reproduced to high precision—the IR-finite free static-patch graviton two-point function (`arXiv:1405.3827v2`), the hidden $SL(2,\mathbb{R})$ 4D graviton QNM structure (`arXiv:1109.4942v2`), the observer + inverse-Laplace cancellation of Polchinski's $S^4$ phase $i^6 = -1 \to -i \to +1$ (`arXiv:2412.14014v3`, `arXiv:2511.01400v2`), and the $\mathrm{dS}_3$ $G_N \to 0$ midpoint-screen $SL(2,\mathbb{C})$ $6j$-symbol positivity bound (`arXiv:2612.04480v1`). Yet **all three physics pillars hit proven, quantitative structural obstructions in interacting 4D gravity + chiral SM cosmology**:

| Pillar | Reproduced Constructive Result | Proved Structural Obstruction in 4D Static-Patch dS |
| :--- | :--- | :--- |
| **Pillar 1 (Negative Shocks, OTOC & Repairs)** | Exact 85-digit reproduction of `2607.14042v1` App. C $\mathrm{SdS}_4$ shockwave Green function (`6.65e-76` max ODE/projection error), recoil dipole $+\cos\theta/(2m)$, `W36-C` $\theta_* = 74.678135^\circ$ (`1.49e-88` zero-mode residual), `2607.13665v1` crossed-product non-traciality, and `2612.04480v1` $\mathrm{dS}_3$ $G_N = 0$ midpoint bound ($J_0 \le 1$). | Across the entire sub-Nariai range $0 < G_N m < 1/(3\sqrt{3})$, the $\ell = 0$ $S^2$ shockwave eigenvalue $\lambda_0 = -(3 r_c^2 - 1) < 0$ yields strictly negative spherical average $\langle h_{\rm dS_4} \rangle_{S^2} = -G_N/(2 r_c) \le -G_N/2$. Regularized eikonal OTOCs breach the Cauchy–Schwarz trace-positivity ceiling (`1.0`), peaking at `1.4791` ($\Delta = 1/2$) and `2.3717` ($\Delta = 1$) with nonzero Stokes non-cyclicity jump `|F_12 - F_14|` up to `2.3115` / `5.8112`; crossed-product cyclicity fails for every observer weight $\rho_\Psi$ (contradiction factor $e^{2\pi} = 535.49$). None of the four tested repairs (Regge smearing, finite observer mass, non-tracial state, or `2612.04480v1` midpoint screen) restores simultaneous cyclicity + positivity in 4D gravity ($G_N > 0$). |
| **Pillar 2 (4D Gravitons, 1-Loop Self-Energy, Boosts & Phase)** | Verified 2 propagating helicity-$\pm 2$ modes ($\ell \ge 2$ scalar+vector, 0 $S^2$ tensor harmonics, $\omega^{1/2}$ IR scaling), Polchinski phase cancellation $-1 \to -i \to +1$ (`2511.01400v2` App. F exact $\frac{6}{5} - 3 = -\frac{9}{5}$), and `2611.02120v1` GW mode single-log coefficient `3041/2304` (double-log refuted). | (i) `2611.02120v1` Eq. (144)–(145) nonlocal, counterterm-independent 1-loop graviton self-energy yields $\Delta\Psi^{(1)}/\Psi^{(0)} = -(8/S_{\rm dS}) N_e^3$ and gravitational slip $-(16/S_{\rm dS}) N_e^2$, breaking perturbation theory at $N_{\rm break} = (S_{\rm dS}/8)^{1/3} \ll S_{\rm dS}$ (`8.36e3` e-folds at inflation, `3.46e40` at late $\Lambda$; gauge purge & resummation open); (ii) finite-dim $\mathcal{H}_{\rm dS}$ admits no nontrivial unitary representation of non-compact $SO(1,3)$ / $SO(1,4)$ boosts, and soft spin-2 codes obey `W34-B`'s exact floor $D + 9\delta + 2\delta^2 + \delta_L + \frac{137}{252}\epsilon_{\rm desc}^2 \ge \frac{50}{7}$ (hard-edge norm `7.45736`). |
| **Pillar 3 (48-Weyl Chiral SM & FLRW Expansion)** | Exact `W35-C2` 48-Weyl (`+3\nu_R`) anomaly/curvature parameters (`c_Weyl = 73/30`, `a_Euler = 253/90`, `str[a_0] = -68`) and `2610.20707v1` expanding Poincaré-patch gluon S-matrix residue structure. | Real FLRW expansion from inflation ($H_{\rm inf} = 10^{13}\ \mathrm{GeV}$, $S_{\rm dS} = 4.68\times 10^{12}$) to late-time $\Lambda$ ($S_{\rm dS} = 3.31\times 10^{122}$) expands horizon entropy by **`+109.85` dex** (`+110.14` dex from Starobinsky $1.4\times 10^{13}\ \mathrm{GeV}$). Post-reheating SM entropy already exceeds fixed $S_{\rm dS}^{\rm inf}$ by **`+36.57` dex** at EWSB and **`+75.83` dex** today, forbidding unitary embedding in fixed $\mathcal{H}_{\rm dS,inf}$. EWSB ($\Delta V_{\rm EW}/\rho_\Lambda$: **`+54.67` dex**) and QCD (`+43.80` dex) vacuum shifts violate fixed-$H$ horizon equilibrium, CLPW Type $\mathrm{II}_1$ collapses to Witten's unnormalizable Type $\mathrm{II}_\infty$ (`2308.03663v3` §5.2), and static-patch dS holography re-triggers `W34-A`'s $N(t)$ / Null-State Paradox. |
| **Pillar 4 (Wave 25 Floor, Cross-Check & Lean)** | Live SHA-256 + exact `Fraction` replay of all `5/5` pinned audited Wave 25 files on `1dcaa9a6` (`A5 < A1c < A2d < A3g` across `1e-6`, `1e-10`, `H0/me`; `30/30` A5 C4 mutations killed). | Independent AST-verified zero-local-import cross-checker (`crosscheck_independent.py`): **`22/22` passed**, `max_rel_err = 2.714e-11`. Pure-`Init` Lean 4.36.0 certificate (`lean/W37ACertificate.lean`): **`14` public theorems**, `0` imports/warnings/forbidden axioms, **`10/10` live adversarial mutations rejected**. `pytest -W error`: **`24/24` passed**. |

---

## Pillar 1: Negative Shocks, Trace Cyclicity/Positivity & Anti-Scrambling in $\mathrm{dS}_4$

### 1.1 Exact 4D Schwarzschild–de Sitter Shockwave Green Function (`2607.14042v1` App. C & `2607.13665v1` §2.1)

In $\ell_{\rm dS} = 1$ ($\Lambda = 3$) units, the exterior of a spherically symmetric static-patch observer of mass $m$ in $\mathrm{dS}_4$ has metric function
$$f(r) = 1 - r^2 - \frac{2 G_N m}{r}, \qquad 0 < G_N m < \frac{1}{3\sqrt{3}} \approx 0.19245009,$$
with cosmological horizon radius $r_c \in (1/\sqrt{3}, 1)$ and surface-gravity parameter $|f'(r_c)| = (3 r_c^2 - 1)/r_c$. The linearized $--$ Einstein equation for a null shockwave $X^+(\Omega)\,\delta(x^-)(dx^-)^2$ on the $S^2$ cosmological horizon (`2607.14042v1` Eq. (C.8)–(C.10) and `2607.13665v1` Eq. (2.21), matching identically) is:
$$\left(-\nabla_{S^2}^2 - \mu^2\right) G_{\mu^2}^{S^2}(\theta) = \delta^{(2)}(\Omega), \qquad \mu^2 = |f'(r_c)| r_c = 3 r_c^2 - 1 \in (0, 2),$$
solved in closed form by $G_{\mu^2}^{S^2}(\theta) = \frac{\Gamma(-j)\Gamma(j+1)}{4\pi}\,{}_2F_1\!\left(-j, j+1; 1; \cos^2\frac{\theta}{2}\right) = -\frac{1}{4\sin(\pi j)}\,P_j(-\cos\theta)$ where $j = -\frac{1}{2} + \sqrt{\frac{1}{4} + \mu^2} \in (0, 1)$.

- **Exact `W36-C` Zero-Mode-Subtracted Benchmark:** Removing $\ell = 0$ at $\mu^2 = 0$ yields $G_{\not 0}^{S^2}(\theta) = -\frac{1}{4\pi}[1 + 2\ln\sin(\theta/2)]$, with exact zero-mode integral verified to `1.49e-88`, antipodal value $-1/(4\pi) = -0.0795775$, and exact sign-flip angle $\theta_* = 2\arcsin(e^{-1/2}) = \mathbf{74.678135^\circ}$.
- **Exact $\mathrm{SdS}_4$ Spectrum & Spherical Average:** On $S^2$ harmonics $Y_{\ell m}$, the operator eigenvalues are $\lambda_\ell = \ell(\ell+1) - \mu^2$:
  - $\ell = 0$: $\lambda_0 = -\mu^2 = -(3 r_c^2 - 1) < 0$ is **strictly negative** across the entire physical sub-Nariai interval, fixing the exact spherical average $\langle h_{\rm dS_4}\rangle_{S^2} = -G_N / (2 r_c) \le -G_N/2 < 0$ (verified via 85-digit ODE residuals and log-singularity-free $u = e^{-t}$ spherical-harmonic projections to max relative error `6.65e-76`).
  - $\ell = 1$: $\lambda_1 = 2 - \mu^2 = 3(1 - r_c^2) = 6 G_N m + O((G_N m)^2) > 0$ lifts the pure-dS gauge zero mode into the physical observer recoil dipole $h_{\rm recoil}(\theta) = +\frac{\cos\theta}{2m}$ (`2607.14042v1` Eq. (C.12), (C.20), (E.10)), matched at $G_N m = 10^{-6}$ to `1.50e-6` (`0.499998` vs exact `1/2`).
  - $\ell \ge 2$: $\lambda_\ell > 0$ produces the flat-space logarithmic Shapiro delay $+\frac{1}{2\pi}\ln(1/\sin(\theta/2))$ at small impact parameter $\theta \to 0^+$.

| $G_N m / \ell_{\rm dS}$ | Horizon $r_c$ | $\mu^2 = 3 r_c^2 - 1$ | $\lambda_0 = -\mu^2$ | $\lambda_1 = 2 - \mu^2$ | Sign-flip $\vartheta_*$ (deg) | $\langle h_{\rm dS_4} \rangle_{S^2} / G_N$ | $(m)\cdot\text{dipole}_{\ell=1}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1.0e-6` | `0.999999` | `1.999994` | `-1.999994` | `+6.000e-6` | `90.000` | `-0.50000` | `0.499998` |
| `1.0e-3` | `0.998998` | `1.993994` | `-1.993994` | `+6.006e-3` | `89.885` | `-0.50050` | `0.498498` |
| `1.0e-2` | `0.989846` | `1.939385` | `-1.939385` | `+6.062e-2` | `88.820` | `-0.50513` | `0.484846` |
| `5.0e-2` | `0.945649` | `1.682758` | `-1.682758` | `+0.31724` | `83.259` | `-0.52874` | `0.420689` |
| `1.0e-1` | `0.878885` | `1.317317` | `-1.317317` | `+0.68268` | `73.268` | `-0.56890` | `0.329329` |
| `1.5e-1` | `0.786483` | `0.855664` | `-0.855664` | `+1.14434` | `54.919` | `-0.63574` | `0.213916` |
| `1.8e-1` | `0.693424` | `0.442512` | `-0.442512` | `+1.55749` | `28.076` | `-0.72106` | `0.110628` |
| `1.92e-1` | `0.600000` | `0.080000` | `-0.080000` | `+1.92000` | `0.140` | `-0.83333` | `0.020000` |

### 1.2 Regularized Worldline OTOC, Lateral Borel Resummations & Crossed-Product Non-Traciality

For the regularized $s$-wave eikonal OTOC (`2607.14042v1` Eq. (2.16)–(2.17), App. A Eq. (A.25)–(A.26)) with dimensionless shock strength $z = e^t / (8|C|)$ ($|C| = S_m / (2\pi)$):
- **Black Hole ($C > 0$):** $F_{\rm BH}(z) = z^{-2\Delta} U(2\Delta, 1, 1/z) \sim 1 - (2\Delta)^2 z + \dots$ is Borel-summable, unique, and satisfies $F_{\rm BH}(z) \le 1$ everywhere.
- **de Sitter ($C = -|C| < 0$):** The Borel pole moves onto the positive real axis $s = 1/z > 0$, producing a non-alternating series $1 + (2\Delta)^2 z + \dots > 1$ with two cyclicity-interchanged lateral Borel resummations $F_{12}(z)$ (`-i0`) and $F_{14}(z) = F_{12}(z)^*$ (`+i0`). For $\Delta = 1/2$, the rotated UHP contour (`s = u e^{i\pi/4}`) matches the exact analytical expression $F_{12}(z) = \frac{e^{-1/z}}{z}[\operatorname{Ei}(1/z) + i\pi]$ to **`1.60e-86`** relative error across the full grid!

| $z = e^t/(8|C|)$ | $F_{\rm BH}$ ($\Delta=\tfrac12$) | $\operatorname{Re} F_{12} = \bar F$ ($\Delta=\tfrac12$) | Stokes $\|F_{12}-F_{14}\|$ ($\Delta=\tfrac12$) | $F_{\rm BH}$ ($\Delta=1$) | $\operatorname{Re} F_{12} = \bar F$ ($\Delta=1$) | Stokes $\|F_{12}-F_{14}\|$ ($\Delta=1$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.01` | `0.990194` | `1.010206` | `0.000000` | `0.961710` | `1.041902` | `0.000000` |
| `0.05` | `0.954371` | `1.055956` | `0.000000` | `0.835782` | `1.263244` | `0.000098` |
| `0.10` | `0.915633` | `1.131470` | `0.002853` | `0.719667` | `1.832318` | `0.256731` |
| `0.15` | `0.881906` | `1.227920` | `0.053379` | `0.632121` | **`2.371720`** | `2.013856` |
| `0.30` | `0.801186` | **`1.479058`** | `0.747154` | `0.461580` | `0.392671` | **`5.811201`** |
| `1.00` | `0.596347` | `0.697175` | **`2.311455`** | `0.192695` | `-1.000000` | `0.000000` |

- **Cauchy–Schwarz + Phragmén–Lindelöf Contradiction (`2607.14042v1` §3.1–3.2):** Both individual resummations $F_{12}, F_{14}$ AND their cyclic average $\bar F(z) = \operatorname{Re} F_{12}(z)$ strictly exceed the trace-positivity ceiling `1.0` (`+47.9%` at $\Delta = 1/2$, `+137.2%` at $\Delta = 1$). In the pure-recoil $\mathrm{dS}_4$ limit (`2607.14042v1` App. E Eq. (E.9)–(E.10)), $\int_0^\pi \frac{\sin\phi}{2} \cosh(y\cos\phi)\,d\phi = \frac{\sinh y}{y} = 1 + \frac{y^2}{6} + \dots > 1$ ($\langle\cos^2\phi\rangle_{S^2} = 1/3$, $\lambda_L^{\rm recoil} = 2 H$).
- **Crossed-Product Non-Traciality (`2607.13665v1` §3.3.2 Eq. (3.119)–(3.123)):** In the anti-scrambling algebra $\mathcal{A}_{\rm cr}$ with $x < 0$, the Hartle–Hawking state obeys $G_2^{\rm cr}/G_1^{\rm cr} = e^{-2\pi(E_1 - E_2 + E_3 - E_4)} \neq 1$. Allowing any arbitrary observer clock weight $\rho_\Psi(q)$ demands $\rho_\Psi(E_4)/\rho_\Psi(E_1) = e^{2\pi(E_2 - E_3)}$, which is algebraically impossible over independent energies (yielding an explicit contradiction factor $e^{2\pi} = \mathbf{535.4917}$ at matched $E_1 = E_4 = 1$ between $E_2 - E_3 = 0$ and $E_2 - E_3 = 1$). Moreover, the vacuum is cyclic but not separating for $\mathcal{A}$ (`2607.13665v1` §4.1, conjectured trivial commutant $\mathcal{A}' = \mathbb{C}$).

### 1.3 Quantitative Stress-Test of Four Candidate Repairs in $\mathrm{dS}_4$

1. **Stringy / Regge Smearing ($\alpha' t > 0$):** Transverse diffusive spreading $e^{-\alpha' t \ell(\ell+1)/r_c^2}$ and Reggeization $j(\ell) = 2 - \frac{1}{2}\alpha'\ell(\ell+1)/r_c^2$ leave $\ell = 0$ **identically invariant** (`max_l0_drift = 0.0` across $\alpha' t/r_c^2 \in [0, 5]$): $\langle h_{\rm Regge} \rangle_{S^2} \equiv \langle h_{\rm GR}\rangle_{S^2} < 0$ and $j(\ell=0) = 2$. **Fails.**
2. **Finite Observer Mass Recoil ($m > 0$):** Across all $0 < G_N m < 1/(3\sqrt{3})$, $|\langle h_{\rm dS_4} \rangle_{S^2}|/G_N \ge 1/2$ strictly; small $m$ amplifies the $\ell = 1$ recoil growth $O(e^{2t}/m^2)$, while large $m$ drives $\lambda_0 = -(3 r_c^2 - 1) \to 0^-$ and blows up the negative Nariai $s$-wave pole. **Fails.**
3. **Non-Tracial Observer State ($\rho_\Psi(q) \neq e^{-2\pi q}$):** Algebraically excluded for cyclicity on $\mathcal{A}_{\rm cr}$ by `2607.13665v1` Eq. (3.123); abandoning traciality destroys CLPW's Type $\mathrm{II}_1$ maximum-entropy identification $\rho_{\rm empty\ dS} = \mathbf{1}/e^{S_{\rm dS}}$. **Fails.**
4. **Worldline Diagrammatic Rules (`2612.04480v1`, Dec 2026):** We independently verify `2612.04480v1` Eq. (5.10)–(5.11) ($J_0 \le 1$ on the $\tau = 0$ midpoint screen) and Eq. (5.23) (relaxed boundary TOC bound $[\sinh(\pi s)/(2s)]^2 = 33.34,\, 4480.5,\, 1.066\times 10^6$ for $s = 1, 2, 3$ at $\tau = \pm\pi/2$). However, this **does not repair 4D gravitational static-patch worldline holography** for four concrete reasons: (i) strictly $\mathrm{dS}_3$ ($SL(2,\mathbb{C})$ topological gravity, 0 gravitons) at $G_N \to 0$, with no 4D $SO(1,4)$ topological $6j$-braiding for 2 local gravitons; (ii) relocates the dual off the observer worldline onto a Euclidean midpoint screen ($\tau = \pi/2$) with non-local antipodal $\mathbb{Z}_2$ identification $\phi^-(X) \equiv \phi^+(X^A)$; (iii) leaves the $G_N > 0$ $\ell = 0$ negative gravitational shock and local worldline Phragmén–Lindelöf contradiction unresolved; (iv) no microscopic dual Hamiltonian reproducing both TOCs and OTOCs is identified even in $\mathrm{dS}_3$ at $G_N = 0$ (`2612.04480v1` §6). **Fails for 4D $G_N > 0$ static-patch holography.**

![Pillar 1 dS4 negative shockwave sign-flip, regularized eikonal OTOC positivity breach and Stokes discontinuity, and sub-Nariai observer mass sweep](figures/fig1_ds4_negative_shocks_otoc_and_repairs.png)

---

## Pillar 2: 4D Propagating Gravitons, $\mathrm{dS}_4$ 1-Loop Self-Energy, Boosts & Sphere Phase

### 2.1 Linearized 4D Static-Patch Gravitons (`1405.3827v2`, `1109.4942v2`) vs 1-Loop Self-Energy (`2611.02120v1`)

- **Linearized Sector (Constructive):** In $D = 4$ ($S^2$ spatial sections), Kodama–Ishibashi decomposition has **0** $S^2$ tensor harmonics, **1** vector-type ($\ell \ge 2$) master mode, and **1** scalar-type ($\ell \ge 2$) master mode = **2 propagating helicity-$\pm 2$ gravitons**. Evaluating `1405.3827v2` Eq. (102) confirms $|A_S^{(\omega\ell)}| \propto \omega^{1/2}$ (numerical log-slope `0.500000000014` for $\ell = 2, 3, 4$), guaranteeing an IR-finite, time-translation-invariant free Bunch–Davies static-patch graviton two-point function. Moreover, 4D gravitons sit at $x = 1/2$, realizing `1109.4942v2`'s enhanced hidden $SL(2,\mathbb{R})$ QNM structure ($\Delta = \ell + 1$, $\ell_{\rm dS}\omega_0^\pm = -i(\ell+1)$), though an interacting worldline CQM dual remains open (`1109.4942v2` §5.1).
- **Interacting 1-Loop Graviton Self-Energy on $\mathrm{dS}_4$ (`2611.02120v1`):** Dimensionally regulated, BPHZ-renormalized pure quantum gravity on $\mathrm{dS}_4$ refutes the older guessed double-log GW enhancement, giving instead a single-log GW correction $u(t,k) \to \frac{H}{\sqrt{2k^3}}\left\{1 + \frac{3041}{2304\pi^2}\kappa^2 H^2 \ln a(t)\right\}$ (Eq. 133) removable by the finite counterterm $\frac{3041}{1536\pi^2}\kappa^2\Delta\mathcal{L}_{\rm Extra}$ (Eq. 134). **Crucially**, however, the **nonlocal, counterterm-independent** 1-loop self-energy produces a triple-log secular breakdown of sub-horizon Newton's law and a double-log gravitational slip (Eq. 144–145). Using $\kappa^2 = 16\pi G_N$ and $S_{\rm dS} = \pi/(G_N H^2)$, these simplify to the exact universal $1/S_{\rm dS}$ relations:
  $$\frac{\Psi^{(1)}(t, r)}{\Psi^{(0)}(t, r)} \to -\frac{\kappa^2 H^2}{2\pi^2} \ln^3 a(t) = -\frac{8}{S_{\rm dS}} N_e^3, \qquad \frac{\Phi^{(1)} - \Psi^{(1)}}{\Psi^{(0)}} \to -\frac{\kappa^2 H^2}{\pi^2} \ln^2 a(t) = -\frac{16}{S_{\rm dS}} N_e^2.$$

| Cosmic Epoch | $H$ (GeV) | $\log_{10} S_{\rm dS}$ | $N_{\rm scr} = \ln S_{\rm dS}$ | $N_{\rm break} = (S_{\rm dS}/8)^{1/3}$ | $N_{\rm slip} = (S_{\rm dS}/16)^{1/2}$ | $|\Delta\Psi^{(1)}/\Psi^{(0)}|$ at $N_{\rm ref}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Inflation ($10^{13}\ \mathrm{GeV}$, $N_{\rm ref}=60$) | `1.00e+13` | `12.67` | `29.2` | `8.365e+3` | `5.410e+5` | `3.690e-7` |
| Starobinsky ($1.4\times 10^{13}\ \mathrm{GeV}$, $N_{\rm ref}=60$) | `1.40e+13` | `12.38` | `28.5` | `6.684e+3` | `3.864e+5` | `7.233e-7` |
| EWSB quasi-dS ($\Delta V_{\rm EW}$, $N_{\rm ref}=1$) | `2.58e-15` | `67.85` | `156.2` | `2.063e+22` | `2.095e+33` | `1.140e-67` |
| Late-time $\Lambda$ (Planck 2018, $N_{\rm ref}=1$) | `1.19e-42` | `122.52` | `282.1` | `3.458e+40` | `4.547e+60` | `2.418e-122` |

Perturbation theory breaks down at $N_{\rm break} = (S_{\rm dS}/8)^{1/3} \ll S_{\rm dS}$ at every epoch (well before Page/recurrence times). In strict fidelity to `2611.02120v1` §6, we record the explicit caveat that this 1-loop self-energy is gauge-dependent (computed in the simplest de Sitter gauge; gauge-purging via Nielsen/Vilkovisky–DeWitt identities and non-perturbative stochastic resummation remain open).

### 2.2 Sub-Horizon Lorentz/Boost Obstruction (`W34-B`) & Polchinski $S^4$ Phase (`2511.01400v2`)

- **Sub-Horizon Boost Obstruction (`W34-B` Tradeoff):** The static-patch isometry group $\mathbb{R}_t \times SO(3)$ has dimension 4—missing all 3 local spatial translations and all 3 local Lorentz boosts $K_i$ (which act as the $\ell = 1$ observer-recoil shocks of `2607.14042v1` App. C.1). Furthermore, non-compact simple Lie groups $SO(1,3)$ and $SO(1,4)$ admit **no nontrivial finite-dimensional unitary representations**, so no finite-dimensional static-patch Hilbert space $\dim \mathcal{H}_{\rm dS} = e^{S_{\rm dS}}$ can unitarily represent exact sub-horizon boosts. On the two-particle spin-2 sector (`W34-B`), any soft-code encoding satisfies the exact reconstruction-independent lower bound $D + 9\delta + 2\delta^2 + \delta_L + \frac{137}{252}\epsilon_{\rm desc}^2 \ge \frac{50}{7}$ (hard-edge commutator norm $5\sqrt{109}/7 = \mathbf{7.45736}$, `0.0` minimum margin across the full Gaussian-taper frontier $r \in [0, 1]$), strictly forbidding simultaneous vanishing of energy-intertwining and boost defects.
- **Polchinski $S^4$ Phase Cancellation (`2412.14014v3` & `2511.01400v2` App. F):** Pure 1-loop Euclidean gravity on $S^D$ gives phase $(-i)^{-(D+2)} = i^{D+2}$ ($i^6 = -1$ in $D = 4$). Adding a real observer breaks $D - 1$ of the $D + 1$ CKVs, multiplying by $(-i)^{D-1}$ to yield the **universal phase $(-i)^{-3} = i^3 = -i$ in every dimension $D \ge 3$** (verified for $D = 3, 4, 5, 6, 10, 11$). In `2511.01400v2` App. F ($\mathrm{dS}_4$ smeared-dust observer), shifting $\delta\beta_{\rm obs} = \delta\beta - \frac{3\pi G}{r_0}\delta\mu$ transforms Eq. (F.11)'s $+\frac{6}{5}$ into Eq. (F.14)'s $-\frac{9}{5}$ (exact Hessian determinant $-1/4 < 0$, stable $\delta\beta_{\rm obs}$ after $\delta\mu$ integration, reproducing Maldacena's naive overall minus sign $-1$). Integrating $\beta$ **first** along the inverse-Laplace contour $\int_{-i\infty}^{i\infty} \frac{d\beta}{2\pi i} e^{-\beta E + E^2}$ supplies $+i$, cancelling $-i \to +1$ (subject to `2511.01400v2` §5's open caveat on $(-i)^{-4} = +1$). Thus the **static 0-point sphere phase is constructively repaired**, but the *same authors'* 4-point OTOC analysis (`2607.14042v1`) shows trace positivity breaks as soon as operators are inserted.

![Pillar 2 dS4 1-loop graviton self-energy e-fold hierarchy, W34-B sub-horizon boost tradeoff frontier, and Polchinski S4 phase cancellation](figures/fig2_graviton_self_energy_boost_tradeoff_and_phase.png)

---

## Pillar 3: Coupling to 48-Weyl Chiral SM Matter & Dynamic FLRW Horizon Expansion

### 3.1 Continuum 48-Weyl Chiral SM (`W35-C2`) & Worldline/Poincaré Scattering (`2610.20707v1`, `2612.04480v1`)

From `W35-C2`, curved-spacetime anomaly cancellation on $K3$, $\mathbb{CP}^2$, $\mathbb{RP}^5$, and $S^4$ selects the 3-generation `48`-Weyl (`45 + 3\nu_R`) chiral SM matter spectrum ($N_s = 4$, $N_W = 48$, $N_v = 12$), with exact trace-anomaly and vacuum-energy supertrace coefficients $c_{\rm Weyl} = \mathbf{73/30}$, $a_{\rm Euler} = \mathbf{253/90}$, and $\mathrm{str}[a_0] = \mathbf{-68}$ (`+107.70` dex quartic vacuum-energy overshoot at `W34-C`'s conditional SMG floor).
- `2610.20707v1` (Lindsay–Taylor, Oct 2026) constructs an observer-centric tree-level 3- and 4-gluon S-matrix in the **expanding Poincaré patch** of $\mathrm{dS}_4$ (not the static patch!), where conformal time ending at $\mathcal{I}^+$ gives $\int_{-\infty}^0 d\eta\,e^{-i k_T \eta} = \frac{i}{k_T + i\epsilon}$ and nonzero $\tilde S_3^{+++}, \tilde S_3^{---}$ away from the total-energy pole $k_T \to 0$. This relies critically on classical 4D conformal invariance of pure Yang–Mills on fixed non-backreacting $\mathrm{dS}_4$ (no gravity, no Type $\mathrm{II}_1$ finite Hilbert space); chiral Yukawas, Higgs EWSB, and QCD confinement break conformal invariance immediately.
- `2612.04480v1` treats only spinless scalars in $\mathrm{dS}_3$ at $G_N \to 0$ and supplies neither 4D chiral Weyl fermions nor gauge fields nor gravity.

### 3.2 Real FLRW Cosmic History: `+110` Dex Entropy Growth, EW/QCD Shifts & `W34-A` Null-State Obstruction

Evaluating $S_H(t) = \pi M_{\rm Pl}^2 / H(t)^2$ and Hubble-volume SM thermal entropy $S_{\rm SM} = \frac{4\pi}{3 H^3} \cdot \frac{2\pi^2}{45} g_{*s} T^3$ across real cosmic history (`M_Pl = 1.220890e19 GeV`, Planck 2018 $H_0 = 67.4\ \mathrm{km/s/Mpc}$, $\Omega_\Lambda = 0.6847$, $H_\Lambda = 1.190\times 10^{-42}\ \mathrm{GeV}$):

| Cosmic Epoch | $H$ (GeV) | Horizon $\log_{10} S_H$ | SM Thermal $\log_{10} S_{\rm SM}$ | $\log_{10}(S_H / S_{\rm inf})$ | $\Delta V$ or $\rho_{\rm vac}$ ($\mathrm{GeV}^4$) | $\log_{10}(\Delta V / \rho_\Lambda)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1. Inflation ($10^{13}\ \mathrm{GeV}$) | `1.00e+13` | `12.67` | — | `0.00` | `1.78e+63` | `+109.85` |
| 2. EWSB ($T = 159.5\ \mathrm{GeV}$) | `3.57e-14` | `65.56` | `49.24` (`+36.57` dex $> S_{\rm inf}$) | `+52.89` | `1.19e+8` | **`+54.67`** |
| 3. QCD ($T = 155\ \mathrm{MeV}$) | `2.57e-20` | `77.85` | `58.40` (`+45.73` dex $> S_{\rm inf}$) | `+65.18` | `1.60e-3` | **`+43.80`** |
| 4. Today ($H_0 = 67.4$) | `1.44e-42` | `122.36` | `88.50` (`+75.83` dex $> S_{\rm inf}$) | `+109.68` | `2.52e-47` | `0.00` |
| 5. Late-time $\Lambda$ asymptote | `1.19e-42` | `122.52` | `88.50` | **`+109.85`** | `2.52e-47` | `0.00` |

*(From Starobinsky inflation $H_{\rm inf} = 1.4\times 10^{13}\ \mathrm{GeV}$, $S_{\rm dS}^{\rm inf} = 2.39\times 10^{12}$, total horizon entropy growth reaches **`+110.14` dex**; against the canonical benchmark $S_{\rm dS}^\Lambda = 2.9\times 10^{122}$, growth from $10^{13}\ \mathrm{GeV}$ is **`+109.79` dex**.)*

This exposes **three sharp cosmological obstructions** showing static-patch dS holography does **not** escape `W34-A`'s $N(t)$ / Null-State Paradox:
1. **Unitary Fixed-Dimension Non-Embedding:** A fixed inflationary static-patch Hilbert space of dimension $\exp(4.68\times 10^{12})$ cannot unitarily hold the EWSB thermal plasma (`+36.57` dex larger entropy), today's CMB+neutrino radiation (`+75.83` dex larger), or late-time de Sitter space (`+109.85` dex larger). Growing the physical Hilbert space dynamically ($\dot S_H / S_H = 2\epsilon H > 0$, with $d\ln S_H / dN_e = 4$ in radiation domination and $3$ in matter domination) requires non-autonomous time-dependent isometric injection or non-isometric compression with enormous $\ker(V)$—directly re-triggering `W34-A`'s $N(t)$ / Null-State Paradox.
2. **CLPW Type $\mathrm{II}_1 \to$ Witten Type $\mathrm{II}_\infty$ Collapse (`2206.10780v5`, `2308.03663v3`):** CLPW's finite trace and maximum-entropy state depend strictly on an exact static Killing vector ($\dot H = 0$). In expanding FLRW spacetime ($\epsilon > 0$), no maximum-entropy state exists at finite time, and Witten (`2308.03663v3` §5.2) notes that the Hartle–Hawking no-boundary weight becomes unnormalizable ($\operatorname{Tr}\mathbf{1} = \infty$), forcing the observer algebra from Type $\mathrm{II}_1$ to Type $\mathrm{II}_\infty$.
3. **EW / QCD Latent-Heat & Radiative Vacuum Shifts:** Crossing EWSB shifts vacuum energy by $\Delta V_{\rm EW} = \frac{1}{8} m_H^2 v^2 = 1.19\times 10^8\ \mathrm{GeV}^4$ (`+54.67` dex above $\rho_\Lambda$), changing the equilibrium de Sitter horizon entropy from $7.02\times 10^{67}$ to $3.31\times 10^{122}$; QCD confinement shifts vacuum energy by `+43.80` dex; and 48-Weyl radiative loops carry $\mathrm{str}[a_0] = -68$ (`+107.70` dex at `W34-C`'s SMG floor). Fixed-$H$ static-patch holography supplies no dynamical screening mechanism for these phase transitions (mirroring `W34-A`'s `+26.75` dex EW / `+21.31` dex QCD branch-A collapse).

![Pillar 3 dynamic FLRW entropy growth, chiral SM vacuum shifts, and Pillar 4 audited Wave 25 Link-1 physical corridor hierarchy](figures/fig3_flrw_entropy_growth_ew_qcd_and_wave25_floor.png)

---

## Pillar 4: Audited Wave 25 Link-1 Floor, Cross-Check & Pure-`Init` Lean 4.36.0 Certificate

### 4.1 Live Replay of 5 Pinned Audited Wave 25 Files on `1dcaa9a6`

All `5/5` pinned Wave 25 files matched their frozen SHA-256 digests (`A5 c3`: `2c3f8751...`, `A5 c4`: `6c847050...`, `A1c e3`: `c3d65064...`, `A2d S4`: `bd97406d...`, `A3g g2`: `8623c833...`), exact rational constants (`c1 = 2801/100`, $M = m_e = 10219979/2\times 10^{10}\ \mathrm{GeV}$, `A1c` pure-$g_2$ slope `3243/125`, `A2d` slopes `12492480/330151` and `99/7`, `A5 C4` `30/30` mutations killed with `L1-OPEN-03` open), and exact `Fraction` strict corridor ordering $b_{\rm A5} < b_{\rm A1c} < b_{\rm A2d} < b_{\rm A3g}$ across all three IR schemes:

| $m_{\rm IR}/M$ | A5 Binding `b_max` ($\mathrm{GeV}^{-1}$) | A1c Lower Bound ($\mathrm{GeV}^{-1}$) | A2d $hh$ `b_max` ($\mathrm{GeV}^{-1}$) | A3g $h\psi$ `b_max` ($\mathrm{GeV}^{-1}$) | Exact `Fraction` Ordering |
| :--- | ---: | ---: | ---: | ---: | :---: |
| `1e-6` | `9.487086e+5` (`1385111736000/1459997`) | `7.795686e+6` | `1.261059e+7` (raw `6444`) | `3.289831e+7` (raw `16811`) | Verified (`A5<A1c<A2d<A3g`) |
| `1e-10` | `4.420097e+8` (`410666392061000/929089`) | `3.618437e+9` | `5.854623e+9` (raw `2991706`) | `1.527155e+10` (raw `7803746`) | Verified (`A5<A1c<A2d<A3g`) |
| `H0/me` | `4.779977e+27` | `3.913019e+28` | `6.331258e+28` | `1.651483e+29` | Verified (`A5<A1c<A2d<A3g`) |

### 4.2 Independent Cross-Checker, Lean 4.36.0 Certificate & Verification Ledger

- **Independent Zero-Local-Import Cross-Checker (`crosscheck_independent.py`):** AST-verified to import only stdlib + `mpmath` (zero local imports). Recomputed `22/22` quantitative checks across Pillars 1–4 using independent solvers (Newton cubic root, direct 2nd-order ODE residual, log-free $u = e^{-t}$ quadrature, alternative $\alpha = \pi/6$ Borel contour, exact `Ei(1/z)` closed form, independent SHA-256 + `Fraction` replay): **`22/22` passed**, `max_rel_err = 2.714e-11`.
- **Pure-`Init` Lean 4.36.0 Certificate (`lean/W37ACertificate.lean`, `lean_verify.py`):** Compiles cleanly under `lean -DwarningAsError=true` with **`0` external imports**, **`0` warnings**, **`0` `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`** (verified via live `#print axioms` on all 14 theorems), **`14` public theorems**, and **`10/10` live adversarial statement mutations rejected**.
- **Publication Figures & Determinism:** `3` multi-panel figures (`300` dpi PNG + vector PDF), Okabe–Ito palette, **`100%` Arial-only embedded TrueType fonts** verified by `pdffonts`, visually inspected with zero text/legend overlaps. `reproduce.py --check` passed with byte-identical deterministic SHA-256 parity across all `9/9` JSON outputs. `pytest -W error` passed **`24/24`** (`0` warnings, `0` skips).

---

## Primary Literature Register (All Verified from Primary arXiv PDFs)

1. `arXiv:2607.14042v1` — Y. Chen, D. Stanford, H. Tang, Z. Yang, *Negative shocks versus static patch holography* (Jul 2026).
2. `arXiv:2607.13665v1` — W. Cui, D. K. Kolchmeyer, *A de Sitter Anti-Scrambling Algebra* (Jul 2026).
3. `arXiv:2609.19454v1` — B. Mühlmann, *Notes On De Sitter Space* (Sep 2026).
4. `arXiv:2611.02120v1` — B. Yesilyurt, N. C. Tsamis, R. P. Woodard, *Dimensionally Regulated Graviton Self-Energy from Gravitons on de Sitter* (Nov 2026).
5. `arXiv:2612.04480v1` — D. Kim, T. Marini, D. Tietto, H. Verlinde, J. Xu, *Diagrammatic rules for de Sitter worldline correlators: Some positive news for static patch observers* (Dec 2026).
6. `arXiv:2610.20707v1` — A. Lindsay, T. R. Taylor, *Gluon Scattering in Expanding de Sitter Universe* (Oct 2026).
7. `arXiv:2508.14478v2` — S.-M. Ruan, Y.-k. Suzuki, *Toward a Consistent Definition of Holographic Entanglement Entropy in de Sitter Space* (Aug 2025).
8. `arXiv:2511.01400v2` — Y. Chen, D. Stanford, H. Tang, Z. Yang, *On the phase of the de Sitter density of states* (JHEP 05 (2026) 068 / Feb 2026).
9. `arXiv:2206.10780v5` — V. Chandrasekaran, R. Longo, G. Penington, E. Witten, *An Algebra of Observables for de Sitter Space* (JHEP 02 (2023) 082).
10. `arXiv:2308.03663v3` — E. Witten, *A Background-Independent Algebra in Quantum Gravity* (JHEP 03 (2024) 077).
11. `arXiv:2412.14014v3` — J. Maldacena, *Real observers solving some imaginary problems* (Nov 2025).
12. `arXiv:1405.3827v2` — R. P. Bernar, L. C. B. Crispino, A. Higuchi, *Infrared-finite graviton two-point function in static de Sitter space* (Feb 2024).
13. `arXiv:1109.4942v2` — D. Anninos, S. A. Hartnoll, D. M. Hofman, *Static Patch Solipsism: Conformal Symmetry of the de Sitter Worldline* (Dec 2011).
