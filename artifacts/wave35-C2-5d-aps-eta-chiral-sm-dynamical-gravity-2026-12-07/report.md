# Wave 35 Track W35-C2: 5D APS $\eta$-Invariant, Curved Spin Geometry & Induced Gravity Audit for Finite-$\mathcal{H}$ Chiral SM

**Frozen Verdict:** **`SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY`**  
**Option Classification:** **`OPTION_3_MATTER_REGULATOR_NEEDING_INDEPENDENT_UV_GRAVITY_HOST`**  
**Branch & Baseline:** `research/wave35-C2-5d-aps-eta-chiral-sm-dynamical-gravity-2026-12-07` off `origin/main` = `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`  
**Quarantine Verification:** `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9` (exit `1`), `a0a5f688fbb2e7f5059e872d5cf42876024236f8` (exit `1`), `417c8bef2b3726c30a28f50eb7ae417347029945` (exit `1`)  
**Task-0 Freeze Commit:** `3c162d200537d8fed21949a3aa287f032f26af90` (`0`-byte diff & 4/4 exact SHA-256 parity verified)  
**Compute & Governance:** Local single-threaded CPU only (`nice -n 19`, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`), `` `$0` `` remote cloud spend, `0` tracked cloud runs, `fabricated_proxy_spectrum_used = false`, `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`. Refuted `W26-1` (`ab0ae252`) is excluded; `2d7ad976` is tagged `W26-1R_UNAUDITED_CANDIDATE`.

[Interface JSON](w35c2_interface.json) · [Frozen Gate](design_gate.json) · [Pillar 1](results/pillar1_5d_aps_curved_spin.json) · [Pillar 2](results/pillar2_induced_gravity.json) · [Pillar 3](results/pillar3_synthesis_and_verdict.json) · [Pillar 4](results/pillar4_wave25_link1.json) · [Independent Cross-Check](results/crosscheck_results.json) · [Lean 4.36.0 Certificate](results/lean_status.json) · [SHA-256 Manifest](SHA256SUMS)

---

## 1. Executive Summary

Wave 35 Track `W35-C2` audits whether a 5D domain-wall / Atiyah–Patodi–Singer (APS) finite-$\mathcal{H}$ chiral Standard Model (`SM`) construction can couple directly to dynamical 4D gravity as a standalone 4D Theory of Everything (**Option 2**), or whether it strictly functions as a non-perturbative continuum matter regulator requiring an independent UV-complete gravitational host (**Option 3**).

Across four quantitative pillars — verified in 120-digit `mpmath`, exact rational/SymPy algebra, an AST-verified zero-local-import cross-checker (`21/21` checks, `max_rel_err = 2.905e-12`), and a Pure-`Init` Lean 4.36.0 formal certificate (`17` theorems, `14` zero-axiom, `0` warnings, `8/8` live adversarial mutations rejected) — we prove a sharp **split verdict**:

1. **Pillar 1 — Exact 5D APS $\eta$-Invariant on Curved Spin & $\mathrm{Spin}^c$ 5-Manifolds (Nuanced Continuum Pass + Finite-$\mathcal{H}$ Collapse):**
   - **No pure 4D gravitational framing anomaly for $N_L - N_R = 48$ on Spin 5-manifolds:** In $D=4$ ($5$D bulk), $[\hat{A}(T)]_6 = 0$ identically and $\Omega_5^{\rm Spin}(\mathrm{pt}) = 0$. By Kramers pairing ($C = *\gamma_1\gamma_2$, $C^2 = -1$, $\{C, i\not{D}_5\} = 0$; Witten–Yonekura `1909.08775v3` p. 52 fn. 30), every closed Spin 5-manifold satisfies $\eta_{\rm doubled} \in 4\mathbb{Z} \implies \Upsilon(\overline{Y}_5) = \exp(-i\pi\eta_{\rm doubled}/2) = +1$ for any Weyl count.
   - **Sharp 45-Weyl vs 48-Weyl separation on curved Spin/$\mathrm{Spin}^c$/$\mathrm{Spin}-\mathbb{Z}_4$ backgrounds:** In the continuum limit, adding $3\nu_R$ (`48` Weyls) cancels **6/6** tested curved 5-manifold anomalies ($K3\times S^1$ pure gravity, $U(1)_Y$, and $U(1)_{B-L}$; $\mathbb{CP}^2\times S^1$ $\mathrm{Spin}^c$ with odd $q=3(B-L)$ lift; $\mathbb{RP}^5$ $\mathrm{Spin}-\mathbb{Z}_4$; and $S^4\times S^1$ $SU(2)/SU(5)$ $k=1$ instantons). Without $\nu_R$ (`45` Weyls), **3/6** fail: $K3\times S^1$ $U(1)_{B-L}$ has continuous anomaly $\Upsilon = e^{-6i\phi}$ ($-1$ at $\phi=\pi/6$); $\mathbb{CP}^2\times S^1$ has odd Dirac index `9` ($\Upsilon(\phi=0) = -1$) and nonzero $I_6^{\rm Spin^c}$ coefficient `-9`; and $\mathbb{RP}^5$ has $\eta_{\rm WY} = 45/16 \equiv 13/16 \pmod 1$.
   - **Exact curved-metric 5D APS Galerkin solver on Berger $Y_5 = S^3_{T(s)}\times S^1_y \times [0,1]$:** Using exact $2\times 2$ $SU(2)$ spinor-harmonic blocks $M_{n,r}(T(s))$ and exact unitary spin-connection cancellation ($T(s)^{1/2}$), we derive from the Levi-Civita curvature of $ds^2 = ds^2 + \sigma_1^2 + \sigma_2^2 + T(s)^2\sigma_3^2$ the exact Pontryagin density
     $$\int_{S^3_{T(s)}}\left(-\frac{p_1(R_4)}{24}\right) = \frac{d}{ds}\left[\frac{(T(s)^2 - 1)^2}{12} + \frac{T'(s)^2}{24}\right]\,ds.$$
     Comparing Metric Extension I ($T(s) \equiv 8/5$) against non-separable Metric Extension II ($T_{\rm II}(s) = 1 + \frac{3}{5}\cos^2(\pi s)$), anomaly-free 3-gen SM $U(1)_Y$ (`48` Weyls, $\Theta_{4D} = -0.049206\text{ rad}$) and $SU(5)$ $\mathbf{10}\oplus\overline{\mathbf{5}}$ ($\Theta_{4D} = -0.0008122\text{ rad}$) converge smoothly onto the exact 4D curved phase (`0.027%` / `3.73%` and `0.033%` / `4.23%` quadratic extrapolations), while anomalous `45`-Weyl $3(B-L)$ shows an explicit bulk-metric divergence $\Delta\Theta = +0.1792\text{ rad}$ matching the exact Levi-Civita Pontryagin integral $+0.1785\text{ rad}$ to **`0.40%`** (versus `0.0000` for `48`-Weyl $3(B-L)$).
   - **Exact finite-$\mathcal{H}$ cutoff obstruction:** Any finite-dimensional balanced Hermitian truncation $H_5^{(N_{\rm cut})}$ satisfies $\lim_{\delta\to 0}\eta_\delta(H_5^{(N_{\rm cut})}) = N_+ - N_- = 0 \in 2\mathbb{Z}$, collapsing $\exp(-i\pi\eta) \to +1$ and erasing the continuous curved 4D phase $\Theta_{4D}$. Together with non-null-bordant fiducial $\theta_{\rm grav}$ on $K3$ ($\Omega_4^{\rm Spin}(\mathrm{pt}) = \mathbb{Z}$; Witten `2611.05051v1` §2.3) and curved domain-wall topological-core mirror zero modes (`2401.05636v2`), exact bulk-extension independence requires the non-commuting continuum limit $\lim_{\delta\to 0}\lim_{N_{\rm cut}\to\infty}$ on an infinite-dimensional Hilbert space.

2. **Pillar 2 — Dynamical 4D Vierbein Coupling & Induced-Gravity Ghost / $\Lambda_{\rm SMG}^4$ Obstructions:**
   - For `48` Weyls + `12` vectors + `4` real Higgs scalars, every spin adds **positively** to the Weyl-squared anomaly: $c_{\rm Weyl} = \frac{4 + 144 + 144}{120} = \frac{73}{30}$, $a_{\rm Euler} = \frac{253}{90}$, $c_{R^2}(\xi) = 2(\xi - \frac{1}{6})^2$ ($\frac{1}{18}$ at $\xi=0$, $0$ at $\xi=\frac{1}{6}$), with vanishing parity-odd Pontryagin Weyl anomaly (`2512.05545v3`).
   - **Exact Fermion–Vector $G_{\rm ind}^{-1}$ Cancellation Theorem:** In the induced Einstein–Hilbert supertrace $\mathrm{str}[k_1](\xi) = 4(\frac{1}{6}-\xi) + 48(\frac{1}{6}) + 12(-\frac{2}{3}) = \frac{2}{3} - 4\xi$, the 48 Weyls (`+8`) and 12 gauge vectors (`-8`) **cancel identically**. In pure induced gravity: conformal $\xi = \frac{1}{6}$ yields $M_{P,\rm ind}^2 = 0$ (pure $C^2$ dipole gravity matching `W31-B2`); $\xi > \frac{1}{6}$ yields wrong-sign anti-gravity ($G_{\rm ind} < 0$); and minimal $\xi = 0$ yields $A_{\rm ind}^{(48)} = \frac{10}{73} < e^{-1}$, producing **two real sub-cutoff Euclidean spin-2 tachyon poles** at $p_E/\Lambda_{\rm SMG} = 0.20926$ ($3.221\,M_{P,\rm ind}$) and $0.92270$.
   - **Local Stelle Quadratic Gravity & Resummed 1-Loop Spin-2 Poles:** Renormalized $\alpha_C > 0$ produces a massive spin-2 ghost at $M_2 = M_P/\sqrt{4\alpha_C}$ with residue $-1$ (sub-Planckian $M_2 = 0.721\,M_P$ from $\Lambda_{\rm SMG} = 3.29\times 10^{15}\,\mathrm{GeV} \to m_Z$), breaching Wave 25 `A1c`'s pure-$g_2$ slope $-\frac{3243}{125}$ for $M/M_2 > \sqrt{3243/250} = 3.6017$ (cross-checked with `W31-AB` and `W31-B2`). Even setting bare $\alpha_C(\Lambda_{\rm SMG})=0$ with bare $M_P^2$, resumming the 1-loop $c_{\rm Weyl} = \frac{73}{30}$ self-energy $w\ln w = -A$ yields a **complex-conjugate physical-sheet pole pair** for every $\Lambda_{\rm SMG} < \Lambda_{\rm crit} = \sqrt{240\pi^2 e/73}\,M_P = 9.3916\,M_P$ ($|s_*|^{1/2}/M_P = 0.707$ at `14 TeV`, $1.505$ at `W34-C` $3.29\times 10^{15}\,\mathrm{GeV}$, $3.146$ at $M_P$, $4.677$ at $M_{\rm Pl}$) and two real Euclidean tachyons for $\Lambda_{\rm SMG} \ge \Lambda_{\rm crit}$.
   - **Quartic $\Lambda_{\rm SMG}^4$ Vacuum Energy Shift:** $\mathrm{str}[a_0] = 28 - 96 = -68$ (wrong AdS sign; $-66$ even with 2 graviton helicities) generates $\Delta\rho_\Lambda^{\rm PT} = -\frac{17}{16\pi^2}\Lambda_{\rm SMG}^4$, overshooting $\rho_{\Lambda,\rm obs}$ by **`+62.22` dex** (`14 TeV`), **`+107.70` dex** (`W34-C` $3.29\times 10^{15}\,\mathrm{GeV}$), **`+119.18` dex** ($M_P$), and **`+121.98` dex** ($M_{\rm Pl}$).

3. **Pillars 3 & 4 — Option 2 vs Option 3 Synthesis & Audited Wave 25 Link-1 Floor:**
   - Synthesizing `W35-C2` with `W31-AB`, `W31-B2`, `W32-N6`, `W34-A`, `W34-B`, and `W34-C`, standalone finite-$\mathcal{H}$ chiral SM + dynamical 4D gravity (**Option 2**) passes **`0 / 6`** criteria (`SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY`), while continuum 48-Weyl chiral SM as a non-perturbative matter regulator on a fixed curved background (**Option 3**) passes **`4 / 4`** anomaly/locality criteria and requires an independent UV-complete gravitational host.
   - All `5 / 5` pinned Wave 25 files (`A5 c3`, `A5 c4`, `A1c e3`, `A2d S4`, `A3g g2`) pass live SHA-256 and exact `Fraction` recomputation (`LINK1-CONDITIONAL`, `30/30` `A5 C4` mutations killed, `link1_full_pass = false`).

---

## 2. Pillar 1: Exact 5D APS $\eta$-Invariant Phase on Curved Spin & $\mathrm{Spin}^c$ 5-Manifolds

### 2.1 Unified Phase Normalization & Closed Curved 5-Manifold Audit

For one 4D left-handed Weyl fermion, the single complex 5D Dirac operator $D^0_Y$ (4 complex components; Misumi `2611.27307v2`) has raw spectral asymmetry $\eta_{\rm raw}(D^0_Y) = \eta_0 + h$ and half-normalized Witten–Yonekura invariant $\eta_{\rm WY}(D^0_Y) = \frac{1}{2}(\eta_0 + h)$, while the Majorana-doubled 8-component operator $D_Y = D^0_Y \oplus \overline{D^0_Y}$ (`1909.08775v3` p. 52 fn. 30) has $\eta_{\rm doubled} = 2\eta_{\rm raw}(D^0_Y)$. The anomaly inflow phase is identically
$$\Upsilon(Y_5) = \exp\!\left(-i\pi\frac{\eta_{\rm doubled}(D_Y)}{2}\right) = \exp\bigl(-i\pi\eta_{\rm raw}(D^0_Y)\bigr) = \exp\bigl(-2\pi i\,\eta_{\rm WY}(D^0_Y)\bigr).$$

| Closed Curved 5-Manifold $\overline{Y}_5$ | Structure / Instanton | 45 Weyls (no $\nu_R$) | 48 Weyls ($+3\nu_R$) | Verdict |
|---|---|---|---|---|
| Any closed Spin $\overline{Y}_5$ | Pure 4D gravity (Kramers $C^2=-1$) | $\eta_{\rm doubled}\in 4\mathbb{Z}$, $\Upsilon=+1$ | $\eta_{\rm doubled}\in 4\mathbb{Z}$, $\Upsilon=+1$ | Both PASS (no framing anomaly) |
| $K3 \times S^1_{R/\mathrm{NS}}$ ($\mathrm{ind}_{K3}=2$) | $U(1)_Y$ holonomy $\phi = \pi/\sqrt{7}$ | $\sum Y = 0 \implies \Upsilon = +1$ | $\sum Y = 0 \implies \Upsilon = +1$ | Both PASS |
| $K3 \times S^1_R$ ($\mathrm{ind}_{K3}=2$) | $U(1)_{B-L}$ holonomy $\phi$ | $\sum(B-L) = -3 \implies \Upsilon = e^{-6i\phi}$ ($-1$ at $\pi/6$) | $\sum(B-L) = 0 \implies \Upsilon = +1$ | **45 FAIL / 48 PASS** |
| $\mathbb{CP}^2 \times S^1_R$ (non-Spin) | $\mathrm{Spin}^c$ with odd $q = 3(B-L)$ | $\mathrm{ind}_{\mathbb{CP}^2} = 9$ (odd $\implies \Upsilon(0)=-1$), $I_6=-9$ | $\mathrm{ind}_{\mathbb{CP}^2} = 12$ (even), $I_6=0$, $\Upsilon(\phi)=+1\;\forall\phi$ | **45 FAIL / 48 PASS** |
| $\mathbb{RP}^5$ ($\Omega_5^{\mathrm{Spin}-\mathbb{Z}_4}=\mathbb{Z}_{16}$) | $\mathrm{Spin}-\mathbb{Z}_4$ (`1808.00009`) | $\eta_{\rm WY} = 45/16 \equiv 13/16 \pmod 1$ ($|\Upsilon-1|=1.111$) | $\eta_{\rm WY} = 48/16 = 3 \equiv 0 \pmod 1$ ($\Upsilon = +1$) | **45 FAIL / 48 PASS** |
| $S^4 \times S^1_{R/\mathrm{NS}}$ | $SU(2)$ / $SU(5)$ $k=1$ instanton | $12$ doublets / $12$ zero modes (even $\implies \Upsilon=+1$) | $12$ doublets / $12$ zero modes (even $\implies \Upsilon=+1$) | Both PASS (1-doublet control: $-1$) |

All $S^1$ Hurwitz-zeta values $\eta_{\rm WY}(S^1_R; \alpha) = \frac{1}{2}(\zeta(0, a) - \zeta(0, 1-a)) = \frac{1}{2} - a$ were independently verified both by direct heat-kernel summation (`abs_diff < 1e-10`) and by polylogarithm Fourier-series evaluation in `crosscheck_independent.py` (`abs_diff < 1e-110`). Across all four SM gauge quotients $\Gamma_n \in \{1, \mathbb{Z}_2, \mathbb{Z}_3, \mathbb{Z}_6\}$, $\Omega_5^{\mathrm{Spin}^c}(BG_{\rm SM}/\Gamma_n) = 0$ (`1910.11277v3` §7.2 Eq. 7.8) and $\mathbb{Z}_3$ lepton-triality lens-space Dai–Freed classes vanish once $\nu_R = 3$ (`1808.00009v3` Eqs. 4.24–4.25; `W34-C`).

### 2.2 Exact Curved Berger-Sphere 5D APS Computation & Finite-$\mathcal{H}$ Collapse

On the squashed homogeneous Berger 3-sphere $S^3_T$ (unit $S^2$ curvature, Hopf fiber $T$), the exact Dirac operator $D_T = (\frac{T}{2} + \frac{1}{T})I + 2(\sigma_1 J_1 + \sigma_2 J_2 + \frac{1}{T}\sigma_3 J_3)$ splits into unpaired modes $\frac{T}{2} + \frac{n+1}{T}$ (mult $2(n+1)$) and exact $2\times 2$ blocks $M_{n,r}(T) = \frac{T}{2}I_2 + \frac{r}{T}\tau_3 + \sqrt{(n+1)^2-r^2}\,\tau_1$. At $T_0 = 8/5$, heat-kernel extrapolation reproduces Dowker's $\eta(\not{D}_{S^3_{T_0}}) = -\frac{(T_0^2-1)^2}{6} = -\frac{507}{1250} = -0.4056$ to relative error `2.76e-7`, and `crosscheck_independent.py` matches explicit $SU(2)\times\mathrm{Pauli}$ matrix diagonalization for $n=0,\dots,6$ to `< 1e-13`.

On the curved 5-manifold $Y_5 = S^3_{T(s)} \times S^1_y \times [0,1]_s$ with metric $ds^2 = ds^2 + dy^2 + \sigma_1^2 + \sigma_2^2 + T(s)^2\sigma_3^2$ and $A_y(s) = q h s$ ($h = 17/50$), conjugating by $T(s)^{1/2}$ cancels the extrinsic spin-connection term $\frac{T'(s)}{2T(s)}\gamma_s$ identically, yielding the exact non-adiabatic Hermitian operator $\widetilde{H}_5 = i\Gamma_s\partial_s + B(s)$ with APS boundary projectors ($\Pi_+(0)$ at $s=0$, $\Pi_-(1)$ at $s=1$; max numerical Hermiticity residual `< 1e-9`, charge-conjugation antisymmetry $|\eta(+q)+\eta(-q)| < 10^{-12}$). From the torsion-free Levi-Civita curvature 2-form $\Omega_{ab}$ of $M_4 = S^3_{T(s)}\times [0,1]_s$, SymPy derives the exact 4D Pontryagin density
$$\int_{S^3_{T(s)}} \hat{A}_4(R_4) = \frac{d}{ds}\left[\frac{(T(s)^2 - 1)^2}{12} + \frac{T'(s)^2}{24}\right]\,ds.$$
For Metric Extension I ($T(s)\equiv 8/5$) vs Metric Extension II ($T_{\rm II}(s) = 1 + \frac{3}{5}\cos^2(\pi s)$), the exact single-charge mixed gauge–gravity bulk mismatch is
$$\Delta\Theta_{\rm grav}^{\rm exact}(q) = -q h\left(\frac{42351}{320000} - \frac{3\pi^2}{400}\right) = -0.019830446\,q\;\mathrm{rad}.$$

| Chiral Multiplet on $S^3_{8/5} \times S^1_y$ | $\sum n_i q_i$ | Exact 4D $\Theta_{4D}$ [rad] | Ext I Quad Extrap (rel err) | Ext II Quad Extrap (rel err) | Bulk Diff $\Theta_{\rm I}-\Theta_{\rm II}$ vs Exact Pontryagin |
|---|---|---|---|---|---|
| Single charge $q = +1$ (anomalous) | $+1$ | $-0.020799$ | — | — | $-0.019743$ vs $-0.019830$ (**`0.439%`**) |
| $SU(5)$ $\mathbf{10}\oplus\overline{\mathbf{5}}$ (1 gen, 15W) | $0$ | $-0.00081222$ | $-0.00081249$ (**`0.033%`**) | $-0.00084657$ (`4.23%`) | Cancels ($\Delta\Theta_{\rm exact}=0$) |
| 3-gen SM $U(1)_Y$ ($Y_6$, 48W) | $0$ | $-0.04920596$ | $-0.04921912$ (**`0.027%`**) | $-0.05104115$ (`3.73%`) | Cancels ($\Delta\Theta_{\rm exact}=0$) |
| 3-gen SM $3(B-L)$ (48W, $+3\nu_R$) | $0$ | $0.00000000$ | $0.00000000$ (`0%`) | $0.00000000$ (`0%`) | `< 1e-13` vs `0.000000` |
| **3-gen SM $3(B-L)$ (45W, no $\nu_R$)** | **$-9$** | $+0.20914495$ | — | — | **`+0.179184` vs `+0.178474` (`0.398%`)** |

**Finite-$\mathcal{H}$ Cutoff Collapse:** Evaluating the exact same `SU(5)` $\mathbf{10}\oplus\overline{\mathbf{5}}$ operator on a fixed finite basis ($N_{\rm cut}=6, K_y=3, L=12$) as $\delta \to 0$ drives $\eta_\delta \to 0.0 \in 2\mathbb{Z}$ on both Metric Extensions I and II (Figure 1b; formalized in Lean `thm09_finite_H_balanced_eta_even`), erasing $\Theta_{4D} = -0.8122\text{ mrad}$. Combined with non-null-bordant fiducial $\theta_{\rm grav}$ on $K3$ (`2611.05051v1` §2.3) and dynamical topological-core mirror zero modes (`2401.05636v2`), a strictly finite-$\mathcal{H}$ wall cannot preserve continuum curved 4D diffeomorphism locality.

![Pillar 1 curved Berger 5D APS eta phase, finite-H collapse, and 45 vs 48 Weyl anomaly audit](figures/fig1_pillar1_5d_aps_curved_berger_eta.png)

---

## 3. Pillar 2: Dynamical 4D Vierbein Coupling & Induced-Gravity Ghost / $\Lambda_{\rm SMG}^4$ Audit

Integrating out the 3-generation `48`-Weyl (`+3\nu_R`) + `12`-vector + `4`-Higgs chiral SM wall on a curved 4D metric yields exact 1-loop Seeley–DeWitt heat-kernel coefficients (grounded in Duff `hep-th/9308075v1`, Larsen–Wilczek `hep-th/9506066v1`, Vassilevich `hep-th/0306138v3`, Partouche–de Vaulchier `1912.11296v1`, Salvio `1804.09944v2`, and Álvarez et al. `2512.05545v3`):

- **Weyl-squared anomaly (all spins strictly positive):** $c_{\rm Weyl}^{(48)} = \frac{4}{120} + \frac{48}{40} + \frac{12}{10} = \frac{292}{120} = \mathbf{\frac{73}{30}}$ (and $c_{\rm Weyl}^{(45)} = \frac{283}{120}$).
- **Euler anomaly:** $a_{\rm Euler}^{(48)} = \frac{4}{360} + \frac{11\cdot 48}{720} + \frac{31\cdot 12}{180} = \mathbf{\frac{253}{90}}$.
- **$R^2$ coefficient:** $c_{R^2}(\xi) = \frac{4}{2}(\xi - \frac{1}{6})^2 = 2(\xi - \frac{1}{6})^2$ ($\frac{1}{18}$ at minimal $\xi = 0$, $0$ at conformal $\xi = \frac{1}{6}$).
- **Parity-odd Pontryagin Weyl anomaly:** Identically $0$ for Weyl fermions (`2512.05545v3`).
- **Induced Newton supertrace (Exact Fermion–Vector Cancellation):**
  $$\mathrm{str}[k_1](\xi) = 4\left(\frac{1}{6} - \xi\right) + 48\left(\frac{1}{6}\right) + 12\left(-\frac{2}{3}\right) = \left(\frac{2}{3} - 4\xi\right) + \underbrace{(+8 - 8)}_{=0} = \mathbf{\frac{2}{3} - 4\xi}.$$
- **Quartic vacuum-energy supertrace:** $\mathrm{str}[a_0] = (4 + 2\cdot 12) - 2\cdot 48 = 28 - 96 = \mathbf{-68}$ (`-66` with 2 graviton helicities; wrong AdS sign!).

### 3.1 Three Dynamical Spin-2 Regimes — Universal Ghost / Dipole / Tachyon Obstruction

1. **Scenario 2A (Pure Induced Gravity, bare $M_P^2 = 0$):**
   - At conformal $\xi = 1/6$: $\mathrm{str}[k_1] = 0 \implies M_{P,\rm ind}^2 = 0$; the induced action collapses to pure $\int C^2$ **dipole gravity** (double pole $1/p^4$, reproducing `W31-B2`'s conformal dipole obstruction).
   - For $\xi > 1/6$: $\mathrm{str}[k_1] < 0 \implies G_{\rm ind} < 0$ (**wrong-sign anti-gravity**; Lean `thm12`).
   - At minimal $\xi = 0$: $\mathrm{str}[k_1] = \frac{2}{3}$, giving $M_{P,\rm ind}^2 = \frac{\Lambda_{\rm SMG}^2}{24\pi^2}$ ($\Lambda_{\rm SMG}/M_{P,\rm ind} = 2\sqrt{6}\pi = 15.3906$) and dimensionless pole ratio $A_{\rm ind}^{(48)} = \frac{1/3}{73/30} = \mathbf{\frac{10}{73}} < e^{-1}$ (Lean `thm13`). Hence the resummed propagator $w\ln w = -A_{\rm ind}$ has **two real sub-cutoff Euclidean spin-2 tachyon poles** at $p_E/\Lambda_{\rm SMG} = \mathbf{0.20926}$ ($3.2206\,M_{P,\rm ind}$, ghost residue $-1.470$) and $\mathbf{0.92270}$ (residue $+0.192$).
2. **Scenario 2B (Local Stelle Quadratic Gravity + Bare $M_P^2$):**
   - Positive matter beta function $\frac{d\alpha_C}{d\ln\mu} = -\frac{c_{\rm Weyl}}{16\pi^2} = -\frac{73}{480\pi^2}$ generates $\alpha_C(\mu) = \frac{73}{480\pi^2}\ln(\Lambda_{\rm SMG}/\mu) > 0$, forcing a **Stelle spin-2 ghost** at $M_2 = M_P/\sqrt{4\alpha_C}$ with relative residue **$-1$**: $M_2 = 0.7209\,M_P$ ($\Lambda_{\rm SMG} = 3.29\times 10^{15}\,\mathrm{GeV} \to m_Z$), $0.6121\,M_P$ ($\to m_e$), and $0.6549\,M_P$ ($M_P \to m_Z$).
   - Tree-level graviton exchange $g_2 = -\frac{2}{M_2^2 M_P^2}$ breaches audited Wave 25 `A1c`'s pure-$g_2$ positivity floor $-\frac{3243}{125}$ whenever $M/M_2 > \sqrt{3243/250} = \mathbf{3.601666}$ (Lean `thm14`; matches `W31-AB` Pillar 3).
3. **Scenario 2C (Resummed 1-Loop Matter Self-Energy, $\alpha_C(\Lambda_{\rm SMG}) = 0$ + Bare $M_P^2$):**
   - Setting $w = p_E^2/\Lambda_{\rm SMG}^2$ and $A = \frac{8\pi^2}{c_{\rm Weyl}}(M_P/\Lambda_{\rm SMG})^2$, the exact pole equation $w\ln w = -A$ yields a **complex-conjugate pair of physical-sheet spin-2 poles** for EVERY $\Lambda_{\rm SMG} < \Lambda_{\rm crit} = \sqrt{240\pi^2 e/73}\,M_P = \mathbf{9.391637\,M_P}$, and two real Euclidean tachyons for $\Lambda_{\rm SMG} \ge \Lambda_{\rm crit}$ (120-digit `ridder`/`lambertw` cross-checked against independent complex Newton iteration to `< 1e-110`):

| Wall Cutoff $\Lambda_{\rm SMG}$ | Regime | Resummed Pole $|s_*|^{1/2}/M_P$ | $\arg(w_*)/\pi$ | Proper-Time $\Delta\rho_\Lambda^{\rm PT}$ [$\mathrm{GeV}^4$] | CC Overshoot PT / 3-mom [dex] |
|---|---|---|---|---|---|
| LHC $14\,\mathrm{TeV}$ | Complex physical-sheet pair | `0.7068` | `0.9848` | $-4.136\times 10^{15}$ | **`+62.22`** / `+62.82` |
| `W34-C` SMG $3.29\times 10^{15}\,\mathrm{GeV}$ | Complex physical-sheet pair | `1.5045` | `0.9344` | $-1.261\times 10^{61}$ | **`+107.70`** / `+108.30` |
| Reduced Planck $M_P$ | Complex physical-sheet pair | `3.1457` | `0.7464` | $-3.787\times 10^{72}$ | **`+119.18`** / `+119.78` |
| Full Planck $M_{\rm Pl}$ | Complex physical-sheet pair | `4.6768` | `0.4701` | $-2.392\times 10^{75}$ | **`+121.98`** / `+122.58` |
| Supercritical $10\,M_P > \Lambda_{\rm crit}$ | Two real Euclidean tachyons | `4.5203` ($p_{E,\rm lo}/\Lambda = 0.452$) | `0` (real) | — | — |

In an Option 3 EFT embedded inside an independent UV-complete gravitational host (e.g., string scale $M_s \ll M_P$), poles at `1.505`–`3.146 M_P` simply mark breakdown of the 1-loop graviton EFT; in a standalone Option 2 ToE with no higher-spin UV gravitational host, they are unavoidable physical-sheet unitarity/microcausality violations, compounded by the wrong-sign quartic vacuum energy shift $\Delta\rho_\Lambda^{\rm PT} = -\frac{17}{16\pi^2}\Lambda_{\rm SMG}^4$ (`+62.22` to `+121.98` dex).

![Pillars 2-3 induced gravity cancellation, resummed spin-2 poles, quartic CC overshoot, and Option 2 vs 3 gate](figures/fig2_pillar2_3_induced_gravity_poles_cc_gate.png)

---

## 4. Pillar 3: Cross-Audit Against Waves 31–34 (Option 2 vs Option 3 Gate)

| Predecessor Track | Frozen Verdict | Impact on Option 2 (Standalone Finite-$\mathcal{H}$ 4D ToE) | Cross-Audit Link to `W35-C2` |
|---|---|---|---|
| `W31-AB` | `SCOPED_OBSTRUCTION_CROSS_AXIS_AB` | **OBSTRUCTED** (0/28 survivors; unimodular ASQG & Stelle/nonlocal no-gos) | Matches Pillar 2 Stelle residue $-1$ and `A1c` breach $M/M_2 > 3.6017$. |
| `W31-B2` | `SCOPED_OBSTRUCTION_4D_TWISTOR_CELESTIAL` | **OBSTRUCTED** (conformal $C^2$ dipole, no 3-gen chiral Einstein completion) | Matches Pillar 2 conformal $\xi=1/6$ pure $C^2$ dipole ($M_{P,\rm ind}^2=0$). |
| `W32-N6` | `HOLD_EXACT_OPEN_GAP` | **OPEN GAP** (`L1-OPEN-03`; no dressed-to-crossed Gram map at fixed $G_N M_P^2$) | Blocks claiming IR-finite graviton–SM S-matrix closure without UV host. |
| `W34-A` | `SCOPED_OBSTRUCTION_DECOUPLED_CARDINAL` | **OBSTRUCTED** (Compression–Screening Tradeoff: `+26.75` dex EW / Null-State Paradox) | Closes non-isometric cardinality escape from Pillar 2's $\Lambda_{\rm SMG}^4$ shift. |
| `W34-B` | `SCOPED_OBSTRUCTION_SOFT_CODE_TRADEOFF` | **OBSTRUCTED** (soft spin-2 descendant vs boost defect; scalar stress obstruction) | Independently obstructs finite-$\mathcal{H}$ Lorentz/boost dynamics alongside Pillar 1. |
| `W34-C` | `HOLD_EXACT_OPEN_GAP` | **AUDITED HERE** (48W triality passes in background; slab gauge & gravity open) | `W35-C2` resolves the dynamical-gravity side: **Option 2 obstructed, Option 3 viable in continuum**. |

- **Option 2 (Standalone Finite-$\mathcal{H}$ Chiral SM + Dynamical 4D Gravity):** **`0 / 6`** criteria pass $\implies$ **`SCOPED_OBSTRUCTION_CURVED_SLAB_GRAVITY`**.
- **Option 3 (Non-Perturbative Continuum Matter Regulator Needing Independent UV-Complete Gravitational Host):** **`4 / 4`** continuum curved anomaly & locality criteria pass for `48` Weyls (`+3\nu_R`), contingent on: (i) an independent UV-complete 4D gravitational host resolving spin-2 poles and the $\Lambda_{\rm SMG}^4$ vacuum shift, (ii) the continuum infinite-$\mathcal{H}$ limit and coupled local slab gauge dynamics (`W34-C`), and (iii) IR-finite graviton–SM amplitude closure (`W32-N6`).

---

## 5. Pillar 4: Audited Wave 25 Link-1 Floor & Verification Ledger

All `5 / 5` pinned audited Wave 25 JSON files on `origin/main` (`1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`) were live-verified by SHA-256 and exact `Fraction` recomputation (`common_c1 = 2801/100`, $m_e = 10219979/20000000000\,\mathrm{GeV}$, $H_0/m_e = 2245193 / 798435859375\times 10^{33}$, `A5 C4` `30/30` mutations killed, `link1_global_verdict = "LINK1-CONDITIONAL"`, `link1_full_pass = false`, `A1c` pure-$g_2$ slope `-3243/125 = -25.944`):

| IR Scheme $m_{\rm IR}/M$ | `A5` Binding $\tilde{b}$ | `A5` Physical $b_{\max}$ [$\mathrm{GeV}^{-1}$] | `A2d` Raw $Mb$ | `A3g` Raw $Mb$ | `A1c` Floor $b_{\max}$ [$\mathrm{GeV}^{-1}$] | Hierarchy `A5 < A2d, A3g, A1c` |
|---|---|---|---|---|---|---|
| `1e-6` | `504` | `9.4871e+05` | `6,444` | `16,811` | `7.7957e+06` | PASS (exact) |
| `1e-10` | `234,817` | `4.4201e+08` | `2,991,706` | `7,803,746` | `3.6184e+09` | PASS (exact) |
| `H0_over_me` | `2.5394e+24` | `4.7800e+27` | `3.2353e+25` | `8.4391e+25` | `3.9130e+28` | PASS (exact) |

### Independent Verification & Formal Certificate Summary

- **Task-0 Immutability:** `design_gate.json`, `verdict.py`, `test_gate.py`, `conftest.py` match commit `3c162d200537d8fed21949a3aa287f032f26af90` with `0`-byte diff and exact SHA-256 parity.
- **Independent Zero-Local-Import Cross-Check (`crosscheck_independent.py`):** AST-verified zero local imports; `21 / 21` checks passed across explicit $SU(2)$ Berger-sphere matrices, polylogarithm Fourier $S^1$ $\eta$, 120-digit `mp.quad` Pontryagin integral, cancellation-free 4D curved phases, 120-digit complex Newton spin-2 poles, CC overshoots, and Wave 25 live SHA-256/rationals (`max_rel_err = 2.905e-12`).
- **Pure-`Init` Lean 4.36.0 Certificate (`lean/Wave35C2Audit.lean`):** `0` external imports, `0` `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`, `0` warnings; **`17 / 17` theorems verified** (`14 / 17` strictly zero-axiom, `3 / 17` using only `propext`/`Quot.sound`); **`8 / 8` live adversarial mutations rejected**. Bounded scope: certifies the exact algebraic/integer/rational core and 3-way verdict classifier soundness; continuum Galerkin convergence and transcendental root finding are verified numerically in 120-digit Python.
- **Figures & Hygiene:** `2` 300-dpi PNG+PDF figures (`4200x1365`, `4200x1395`), Arial-only embedded fonts (`pdffonts` verified), Okabe–Ito palette, strict RFC-8259 JSON (`allow_nan=False`), `0` home-path leaks, `0` banned tokens, `100%` SHA-256 parity across track, repo `artifacts/`, and scratch mirror, and `pytest -W error` passing with zero warnings and zero skips.

---

## 6. Primary Grounded Literature

- Misumi, *Numerical tests of 5D APS $\eta$-invariant phases for 4D chiral fermions*, `arXiv:2611.27307v2`.
- Witten, *A Note On Lattice Definition of Gauge Theories With Chiral Fermions*, `arXiv:2611.05051v1` (§2.3).
- Dang, Karur & Sen, *Disk boundary / slab gauge flow for chiral fermions*, `arXiv:2606.05305v1` & `arXiv:2606.05306v2`.
- García-Etxebarria & Montero, *Dai–Freed anomalies in particle physics*, `arXiv:1808.00009v3`.
- Witten & Yonekura, *Anomaly Inflow and the $\eta$-Invariant*, `arXiv:1909.08775v3` (p. 52 fn. 30, §3.4); Witten, `arXiv:1508.04715v2`.
- Davighi, Gripaios & Lohitsiri, *Global anomalies in the Standard Model(s) and Beyond*, `arXiv:1910.11277v3` (Table 1, Eq. 7.8).
- Kling & Schueth, `arXiv:2204.12990v1`; Dowker, `arXiv:2307.03100v2`; Aoki, Fukaya & Kan, `arXiv:2212.11583v3` & `arXiv:2401.05636v2`.
- Duff, *Twenty Years of the Weyl Anomaly*, `hep-th/9308075v1`; Álvarez, Álvarez-Gaumé, Anero & Martín, `arXiv:2512.05545v3`.
- Visser, *Sakharov's induced gravity*, `gr-qc/0204062v1`; Larsen & Wilczek, `hep-th/9506066v1`; Vassilevich, `hep-th/0306138v3`; Partouche & de Vaulchier, `arXiv:1912.11296v1`; Salvio, *Quadratic Gravity*, `arXiv:1804.09944v2`.
