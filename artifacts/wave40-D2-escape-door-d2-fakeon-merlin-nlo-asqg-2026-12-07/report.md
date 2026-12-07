# Wave 40 Track W40-D2 — Operation Thread the Needle: Constructive Breach Attempt on Escape Door D2

**Track ID:** `W40-D2`  
**Title:** Constructive Breach Attempt on Escape Door D2 (Fakeon / Merlin / Hidden-Partner / PT / Dual-IHO Unitary Quadratic Gravity + Lorentzian NLO Asymptotically Safe Quantum Gravity Coupled to the Exact 48-Weyl Standard Model)  
**Pre-Registered Frozen Verdict:** **`HOLD_EXACT_OPEN_GAP`**  
**Baseline Commit:** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` (`origin/main`)  
**Task-0 Freeze Commit:** `1859b53ca971b7674f14c466be6c515f9199c4af` (`0`-byte diff across all 4 frozen pre-registration files)  
**Branch:** `research/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07`  
**Compute & Governance:** Local single-threaded CPU only (`$0` remote cloud spend, `0` tracked cloud runs); `3/3` quarantined commits verified non-ancestors (`exit 1`); `5/5` pinned audited Wave 25 files live-replayed; `LINK1-CONDITIONAL`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`.

---

## Executive Summary

Wave 40 Track **W40-D2** executes a pre-registered, adversarial, constructive breach test of **Escape Door D2** identified across Waves `W35-C2`, `W37-B`, `W39-A`, and `W39-C`: whether coupling the exact **48-Weyl Standard Model** (`4` real Higgs scalars, `48` Weyl fermions $= 24$ Dirac equivalents including $3\,\nu_R$, `12` gauge vectors; exact Weyl anomaly $c_{\mathrm{Weyl}}^{(48)} = \frac{73}{30}$, Euler anomaly $a_{\mathrm{Euler}}^{(48)} = \frac{253}{90}$, cosmological-constant supertrace $\mathrm{str}[a_0]^{(48)} = -68$, induced Newton trace $\mathrm{str}[k_1](\xi) = \frac{2}{3} - 4\xi$ with exact $+8 - 8 = 0$ fermion–vector cancellation) to either:

- **Branch A — Unitary / Non-Standard Quadratic Gravity:**
  1. `A1`: Anselmi Fakeon (`arXiv:2201.00832`, `2601.06346`, `1806.03605`, `2005.10293`, `2510.05276`)
  2. `A2`: Donoghue–Menezes Merlin (`arXiv:2112.01974`, `1908.02416`, `2105.00898`, `1804.04980`)
  3. `A3`: Buoninfante Hidden Asymptotic Partner (`arXiv:2611.10128`)
  4. `A4`: Kuntz $\mathcal{PT}$-Symmetric Quantum Gravity (`arXiv:2410.08278`)
  5. `A5`: Kumar–Marto Dual Inverted-Harmonic-Oscillator Gravity (`arXiv:2603.07150`, `2604.19707`) audited against Jodłowski (`arXiv:2602.20474`)
- **Branch B — Lorentzian & NLO Asymptotically Safe Quantum Gravity (ASQG) + `48`-Weyl SM:**
  6. `B1`: NLO Yukawa–gravity flow (`arXiv:2510.09572`), Lorentzian spectral fRG (`arXiv:2507.22169`, `2606.19321`, `2606.18343`), 4-photon positivity & gauge dependence (`arXiv:2405.08862`, `2405.08860`), 3-point graviton vertices (`arXiv:2610.29717`, `2603.10168`), and gravitational eikonal sum rules (`arXiv:2410.21499`)

can simultaneously clear all six pre-registered physical criteria: Lorentzian unitarity, microcausality & interferometric constraints, curved-background stability, dispersive positivity & vertex consistency, sub-Planckian `48`-Weyl SM UV completion, and cosmological-constant (`Gate 5`) catastrophe resolution.

### Core Outcome

Evaluated deterministically by the frozen Task-0 classifier (`verdict.py`), Track **W40-D2** returns **`HOLD_EXACT_OPEN_GAP`**:

1. **No Constructive Breach (`0/6` schemes clear all 6 criteria):** Zero schemes in Branch A or Branch B clear the pre-registered breach bar; every scheme also fails the cosmological-constant vise (`all_cc_obstructed = True`, `0.00` dex dynamical EW/QCD vacuum-energy screening, `Gate 5 = OPEN`).
2. **Branch A Closes Completely Across Its Physical Parameter Space (`branch_a_all_obstructed = True`):** Every one of the five quadratic-gravity quantization prescriptions (`A1`–`A5`) hits quantitatively verified, parameter-space-wide non-CC physical obstructions when coupled to the `48`-Weyl SM:
   - **Fakeon (`A1`):** Clears tree-level optical theorem (`Im G_FK = 0`), but breaks microcausality `(C)` in Matsui's interferometric Källén–Lehmann trilemma (`2610.25994`) with time-symmetric advanced fringes (peak $|\Delta\phi_{B|A}^{\rm FK}| = 0.022472$ at $m_2\tau = 2$), fails perturbative resummation inside the peak-uncertainty band $\Delta E < \Delta E_{\min} = |\Gamma_2|/2$ (`0.02473 m_2` at $m_2 = 0.7209\,M_P$), violates the Wave 25 `A1c` pure-$g_2$ dispersive floor $-\frac{3243}{125}$ whenever $M/M_2 > \sqrt{3243/250} = 3.601666$, and suffers Held–Lim (`2503.13428`) nonlinear Gregory–Laflamme black-hole instability for $r_g = 2GM \lesssim 0.87/m_2$.
   - **Merlin (`A2`):** Refuted across ALL finite $m_2 > 0$ by Kubo–Kugo (`2402.15956`) anti-instability. Exact 70-digit first-sheet pole & continuum integration for `48`-Weyl SM confirms $-(Z + Z^*) + C = -1 \iff Z + Z^* = 1 + C > 1$ across the entire $10$-point mass sweep ($m_2/M_P \in [3.08\times 10^{-6}, 2.0]$, max defect **`3.31e-50`** at the narrow inflationary peak, **`4.13e-57`** at `W35-C2`). At the `W35-C2` 1-loop RG scale $m_2 = 0.720906\,M_P$, $|\Gamma_2|/m_2 = 0.049466$, $C = 0.968546$, and **$Z + Z^* = 1.968546$** — the negative-norm spin-2 weight nearly *doubles* instead of decaying away, with reversed causality spanning $\Delta t_{\rm Merlin} = \Gamma_2^{-1} = 20.22\,\Delta t_{\rm FK,tree}$ (`28.04 t_P`, up to `3.54e17 t_P` at the inflationary bound).
   - **Hidden Asymptotic Partner (`A3`, `2611.10128`):** Confirms anti-instability, leaves persistent negative-norm one-particle states with giant $O(\Gamma_2^{-1})$ ghost–composite interference (`3.35e6` at $m_2 = 0.1\,M_P$), explicitly fails to rule out observable negative localization probabilities, and lacks any curved non-asymptotically-flat construction.
   - **$\mathcal{PT}$-Symmetric QG (`A4`, `2410.08278`):** Free complexified gravity has $\eta_{\rm free} = 1$, but coupling $i H_{\mu\nu}$ to the real `48`-Weyl SM stress tensor $T_{\rm SM}^{\mu\nu}$ is strictly non-Hermitian, reproduces Stelle static weakening via $(i)^2 = -1$ (triggering Matsui's trilemma), immediately crosses the $\mathcal{PT}$ exceptional point ($\Delta E = 0 < 2|g|$) on the gapless SM48 continuum regenerating first-sheet complex poles, and lacks any constructed non-perturbative Dyson map $\eta = \rho^\dagger\rho$.
   - **Dual-IHO Gravity (`A5`, `2603.07150`, `2604.19707`, $\beta > 0$):** Closed by four independent obstructions across ALL finite $\mu_2 > 0$: (i) exact 3D PV Fourier transform verified to **`1.35e-46`** yields undamped oscillatory $1/r$ potential $V_{\rm dIHO}(r)/V_{\rm GR}(r) = 1 - \frac{4}{3}\cos(\mu_2 r) + \frac{1}{3}e^{-m_0 r}$ and $O(\mu_2 r)$-growing force (`10^{24.3}`–`10^{29.7}` at $r_{\rm Lee} = 52\,\mu\mathrm{m}$); (ii) spacelike pole $t_* = -\mu_2^2$ lies inside physical $2\to 2$ scattering $(-s, 0)$ for all $s > \mu_2^2$; (iii) wrong-sign $\beta > 0$ + `48`-Weyl SM loses asymptotic freedom ($\beta_\beta = -\frac{109}{96\pi^2} < 0$, SM48 accelerates the UV Landau pole by `545/399 = 1.366x`, hitting $\mu_{\rm Landau} = 17.571\,M_P$ at $\mu_2 = 2\,M_P$); and (iv) Jodłowski (`2602.20474`) proves exponential commutator growth $I_1(\mu_2\tau)/(\mu_2\tau)$ (`10^{18.8}` at $\mu_2\tau = 50$), no local Hermitian realization of tachyonic PVP, and Euclidean action unbounded below.
3. **Branch B Fails All Current Truncations Yet Retains a Rigorous Non-Perturbative Open Gap (`branch_b_all_obstructed = False`):**
   - **Genuine Positive Partial Results:** (i) Extending `2510.09572` from 45-Weyl to exact **48-Weyl SM** boosts the $N_f$-driven Yukawa entry by exact `16/15` (`+40 -> +42.667`), raising the 2-loop sum from `+44.27 g^2` to **`+46.94 g^2`** and yielding $\Theta_y^{(48)} = +0.924$ (`100%` of NNLO MC draws positive at $g_* = 0.17$, and $+0.418$ at $g_*^{\rm ALR} = 0.114$); (ii) in harmonic-gauge Lorentzian spectral RG (`2507.22169`, `2606.19321` + SM48), the on-shell fixed point survives (`PRW+SM48 g_* = 0.3644`, `ALR Coupled(ii)+SM48 g_* = 0.1142, eta_TT* = 0.4155 < 10/11`), the IR continuum jumps `3.393x` (`61/60 -> 69/20`), $\rho_{\rm TT}^{\rm SM48}(\omega) > 0$ for all $\omega$, and Herglotz–Nevanlinna certifies UHP pole-freedom (`min Im G_TT = +0.2598 > 0`).
   - **Sharp Truncation-Level Obstructions:** (i) **Exact Gauge–Positivity Clash:** `2405.08862` Eq. (13) uses the *identical* de Donder gauge parameter $\beta_h$ as `2507.22169` Eq. (A2) and `2610.29717` Eq. (7); 4-photon EFT positivity ($4c_1 + 3c_2 > |4c_1 + c_2|$) holds ONLY for $\beta_h \lesssim -1$ (PMS $\beta_h \to -\infty$, IR positivity ratio `515.5`) and is **VIOLATED along the entire RG trajectory at harmonic gauge $\beta_h = +1$** where all positive Lorentzian graviton spectral functions live; (ii) `2610.29717` finds $O(1)$ non-minimal 3-pt vertices with **$10\times$ Landau–deWitt vs harmonic spread** and $p \gtrsim M_P$ breakdown without self-feedback; (iii) `2405.08860` finds Planck-suppressed positivity and electric WGC breaches across the 4th-order photon–graviton AS landscape; (iv) Knorr (`2606.18343`) is non-normalizable and hits the SM48 phase-wrapping wall at $g_*^{\rm wrap} = 96\pi/395 = 0.7635$ ($\beta = +1$), while scalar $\rho_0$ and background $\rho_{\bar g}^{\rm cont}(0) = -111/190$ carry negative weight; (v) minimal-vertex nonlocal $f_y(\eta)$ flips positive only at $\eta = 28/13 = 2.154 > 2$ (strictly violating Källén–Lehmann unitarity); and (vi) `Gate 5` CC catastrophe remains unscreened ($\mathrm{Re}\,\theta_\Lambda \in [1.62, 3.60] \implies 97.6$–$216.8$ dex UV amplification from $M_P$ to $H_0$, EW `+54.67` dex, QCD `+43.80` dex, `0.00` dex screening).
   - **Why `HOLD_EXACT_OPEN_GAP` (and NOT `SCOPED_OBSTRUCTION_DOOR_D2_CLOSED`):** Every non-CC obstruction in Branch B is tied to *specific current truncations or gauge choices*; no truncation-independent non-perturbative no-go theorem rules out a unified self-consistent Lorentzian NLO FRG fixed point + gauge-invariant 2-to-2 gravitational S-matrix coupled to the `48`-Weyl SM.

---

## 1. Pillar 1 — Anselmi Fakeon & Donoghue–Menezes Merlin Coupled to the 48-Weyl SM

### 1.1 Exact `48`-Weyl SM Heat-Kernel Traces, Induced $M_2$, and 1-Loop Spin-2 Width

For the exact `48`-Weyl Standard Model ($+3\,\nu_R$: $N_S = 4$, $N_W = 48$ [$N_D = 24$], $N_V = 12$), exact rational arithmetic (`Fraction`, independently confirmed in SymPy and Pure-`Init` Lean `4.36.0`) establishes:

| Quantity | Exact Rational / Expression | Numerical Value | Provenance / Physical Role |
| :--- | :---: | :---: | :--- |
| $c_{\mathrm{Weyl}}^{(48)}$ | $\frac{73}{30}$ | $2.433333$ | $C^2$ beta function & spin-2 decay width (vs $c_{\mathrm{Weyl}}^{(45)} = \frac{283}{120}$) |
| $a_{\mathrm{Euler}}^{(48)}$ | $\frac{253}{90}$ | $2.811111$ | Gauss–Bonnet topological anomaly |
| $\mathrm{str}[a_0]^{(48)}$ | $-68$ | $-68$ | Quartic CC supertrace ($-66$ with GR, $-60$ with full QG bosons; wrong AdS sign) |
| $\mathrm{str}[k_1](\xi)$ | $\frac{2}{3} - 4\xi$ | $\frac{2}{3}$ ($\xi=0$), $0$ ($\xi=\frac{1}{6}$) | Exact fermion ($+8$) + vector ($-8$) $= 0$ cancellation in $G_{\rm ind}^{-1}$ |
| $c_{R^2}(\xi)$ | $2(\xi - \frac{1}{6})^2$ | $\frac{1}{18}$ ($\xi=0$), $0$ ($\xi=\frac{1}{6}$) | Scalaron $R^2$ coupling |
| $|\Gamma_2^{\mathrm{SM48}}|/m_2$ | $\frac{73}{240\pi}\left(\frac{m_2}{M_P}\right)^2$ | $0.096819\left(\frac{m_2}{M_P}\right)^2$ | Exact 1-loop spin-2 decay width (with scalaron: $\frac{293}{960\pi}(m_2/M_P)^2$) |
| $N_{\mathrm{eff}}^{(48)}$ (`DM 1908.02416`) | $\frac{73}{3}$ | $24.333333$ | $10\,c_{\mathrm{Weyl}}^{(48)}$ (vs $\frac{283}{12}$ for 45W; exact $+3/4$ shift from $3\,\nu_R$) |
| RG-induced $M_2$ (`W35-C2` $\Lambda_{\rm SMG}\to m_Z$) | $(2\alpha_C)^{-1/2} M_P$ | $0.720917\,M_P$ ($1.756\times 10^{18}\,\mathrm{GeV}$) | Matter-only ($\alpha_C = 0.4810$); gravity+SM48 lowers $M_2$ to $0.3731\,M_P$ |
| Wave 25 `A1c` pure-$g_2$ Stelle breach | $(M/M_2)^2 > \frac{3243}{250}$ | $M/M_2 > 3.601666$ | Live `e2_wgc_matrix_allspin.json` slope $-\frac{3243}{125}$ |

*Convention Audit (`1908.02416` Eq. 11/13 vs `1806.03605` Eq. 5.4):* Direct helicity-channel summation (`4*(1/960) + 48*(3/960) + 12*(12/960) = 73/240`) gives the exact full decay width $\Gamma_2 / m_2 = \frac{c_{\mathrm{Weyl}}}{8\pi}(m_2/M_P)^2 = \frac{73}{240\pi}(m_2/M_P)^2 = \frac{73}{30} G m_2^2$. Donoghue–Menezes (`1908.02416` Eq. 13) write the half-width $\gamma = \Gamma_2 / 2 = \frac{N_{\mathrm{eff}}}{120\pi}(m_2/M_P)^2 \cdot \frac{m_2}{?}$ with a factor-of-2 difference in pole definition (`s_pole = m_R^2 - i m_R Gamma` vs `m_R^2 - 2 i m_R gamma`); both conventions are recorded explicitly in `results/p1_fakeon_merlin_sm48.json` and reconciled with the exact pole equation.

### 1.2 Kubo–Kugo (`2402.15956`) Anti-Instability Verified to 57 Digits

Solving the exact 1-loop `48`-Weyl SM dressed spin-2 inverse propagator $D_2^{-1}(w) = w\big[1 - w - \kappa w(\ln w - i\pi)\big]$ on the upper half of the first Riemann sheet ($\kappa = \frac{73}{240\pi^2}(m_2/M_P)^2$, pole residual $< 6.6\times 10^{-83}$) and evaluating the exact continuum integral $C = \int_0^\infty \rho_{\mathrm{cont}}(x)\,dx$ at `70`-digit `mpmath` precision confirms the Kubo–Kugo sum rule $-(Z + Z^*) + C = -1 \iff Z + Z^* = 1 + C > 1$ across all 10 mass benchmarks with sweep-wide maximum defect **`3.31e-50`** (`4.13e-57` at `W35-C2`, independently cross-checked to `1.48e-15` via secant iteration + composite Gauss–Legendre quadrature):

| $m_2 / M_P$ | $m_2$ [GeV] | $|\Gamma_2|/m_2$ (exact) | $Z + Z^*$ | $C$ (SM48 cont.) | Sum-Rule Defect | $\Delta t_{\rm FK,tree}$ [$t_P$] | $\Delta t_{\rm Merlin}$ [$t_P$] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $3.080\times 10^{-6}$ (Infl. bound) | $7.50\times 10^{12}$ | $9.18\times 10^{-13}$ | $1.9999999999994$ | $0.9999999999994$ | $3.31\times 10^{-50}$ | $3.25\times 10^{5}$ | $3.54\times 10^{17}$ |
| $0.100$ | $2.44\times 10^{17}$ | $9.68\times 10^{-4}$ | $1.99938382$ | $0.99938382$ | $5.15\times 10^{-57}$ | $10.00$ | $1.03\times 10^{4}$ |
| $0.6549$ ($M_P\to m_Z$) | $1.59\times 10^{18}$ | $4.09\times 10^{-2}$ | $1.97394870$ | $0.97394870$ | $4.50\times 10^{-57}$ | $1.53$ | $37.33$ |
| **$0.7209$ (`W35-C2` $\Lambda_{\rm SMG}\to m_Z$)** | **$1.76\times 10^{18}$** | **$4.95\times 10^{-2}$** | **$1.96854600$** | **$0.96854600$** | **$4.13\times 10^{-57}$** | **$1.39$** | **$28.04$** |
| $1.000$ | $2.44\times 10^{18}$ | $9.39\times 10^{-2}$ | $1.94069071$ | $0.94069071$ | $2.63\times 10^{-57}$ | $1.00$ | $10.65$ |
| $2.000$ | $4.87\times 10^{18}$ | $3.32\times 10^{-1}$ | $1.79859799$ | $0.79859799$ | $4.13\times 10^{-57}$ | $0.50$ | $1.51$ |

For **every** finite $m_2 > 0$, dressing the Merlin ghost with `48`-Weyl SM loops **amplifies** its negative-norm asymptotic weight ($Z + Z^* \to 2$ in the weak-coupling limit, never $< 1$). Thus the Donoghue–Menezes Merlin escape fails Lorentzian unitarity across the entire physical parameter space.

### 1.3 Fakeon Optical Theorem, Peak Uncertainty, Matsui Trilemma (`2610.25994`), and Black-Hole Instability (`2503.13428`)

- **Fakeon Perturbative Cut vs Peak-Uncertainty Non-Convergence:** The average-continuation fakeon propagator satisfies $\mathrm{Im}\,G_{\mathrm{FK}}(s) \equiv 0$ on the real axis (`tree_fakeon_cut_vanishes_identically = True`), preserving the perturbative optical theorem. However, resummed Dyson perturbation theory diverges inside Anselmi's peak-uncertainty band $\Delta E < \Delta E_{\min} = |\Gamma_2|/2$ (`0.02473 m_2` at $m_2 = 0.7209\,M_P$), blocking analytic continuation across the resonance.
- **Matsui Interferometric Trilemma (`2610.25994`):** Any UV-softened $1/k^4$ static quadratic-gravity mediator satisfies $1 + w_{\rm spin2} + \frac{1}{3} = 0 \implies w_{\rm spin2} = -\frac{4}{3} < 0$. Consequently, no Gaussian mediator can simultaneously preserve `(P)` positive-norm Källén–Lehmann spectral density, `(D)` UV-softened $1/k^4$ falloff, and `(C)` microcausality. Fakeons explicitly sacrifice `(C)`: the time-symmetric fakeon propagator splits the retarded interferometric wake 50/50 into retarded and **advanced** pre-pulse fringe shifts, peaking at $|\Delta\phi_{B|A}^{\rm FK}| = 0.022472$ (at $m_2\tau = 2$, $\Delta t/\tau = 5$), where causal GR gives $\Delta\phi_{B|A} \equiv 0$. At Anselmi–Bianchi–Piva's (`2005.10293`) inflationary lower bound $m_\chi = m_\phi/4 \approx 7.5\times 10^{12}\,\mathrm{GeV}$, the fakeon acausal scale extends to `1.63e6 t_Pl` (`3.25e5` reduced $t_P$).
- **Held–Lim Nonlinear Black-Hole Instability (`2503.13428`):** In nonlinear $3+1$D quadratic gravity, Schwarzschild/Kerr black holes below $r_g = 2GM \approx 0.87/m_2$ suffer a Gregory–Laflamme instability to non-Kerr branches ($M_{\rm BH,crit} = 3.69\times 10^{19}\,\mathrm{GeV} = 6.58\times 10^{-5}\,\mathrm{g}$, $t_{\rm GL} \approx 1.50\times 10^{-42}\,\mathrm{s}$ at $m_2 = 0.7209\,M_P$; $M_{\rm BH,crit} = 15.4\,\mathrm{g}$ at $m_\chi = 7.5\times 10^{12}\,\mathrm{GeV}$).

![Branch A Quadratic Gravity Obstructions](figures/fig1_branch_a_fakeon_merlin_dualiho_trilemma.png)
*Figure 1: Branch A Quadratic Gravity + exact 48-Weyl SM obstructions. (a) Merlin reversed-causality window ($\Gamma_2^{-1}$) vs Fakeon tree acausality window ($m_2^{-1}$) in reduced Planck times. (b) Kubo–Kugo anti-instability $Z+Z^* = 1+C > 1$ verified to $4.13\times 10^{-57}$, with inset showing Matsui's acausal advanced fakeon fringe shift $|\Delta\phi_{B|A}^{\rm FK}|$ vs causal zero. (c) Kumar–Marto Dual-IHO undamped oscillatory $1/r$ static potential vs Stelle Yukawa recovery.*

---

## 2. Pillar 2 — Hidden Partner (`2611.10128`), $\mathcal{PT}$-QG (`2410.08278`), Dual-IHO (`2603.07150`/`2604.19707`), and the CC Vise

### 2.1 Buoninfante Hidden Asymptotic Partner (`2611.10128`) & Kuntz $\mathcal{PT}$-QG (`2410.08278`)

- **Hidden Asymptotic Partner (`A3`):** Confirms Kubo–Kugo anti-instability across all $m_2$ benchmarks (`Z + Z* = 1.9994` at $m_2 = 0.1\,M_P$, `1.9685` at $0.7209\,M_P$), retains persistent negative-norm one-particle states with off-diagonal/diagonal ghost–composite peak interference reaching `3.35e6` at $m_2 = 0.1\,M_P$, explicitly declines to rule out observable negative localization probabilities (`observable_negative_probabilities_ruled_out = False`), and has no proved extension to curved non-asymptotically-flat spacetimes.
- **Kuntz $\mathcal{PT}$-Symmetric QG (`A4`):** Complexifying the metric $g_{\mu\nu} = \eta_{\mu\nu} + h_{\mu\nu} + i H_{\mu\nu}$ yields a Hermitian free theory ($\eta_{\rm free} = 1$), but coupling to the real `48`-Weyl SM stress tensor gives $-(i/M_P) H_{\mu\nu} T_{\rm SM}^{\mu\nu}$ — strictly non-Hermitian in the physical SM basis. Tree exchange reproduces Stelle's negative static residue via $(i)^2 = -1$ (triggering Matsui's trilemma identically), while the gapless `48`-Weyl SM continuum ($\Delta E = 0$) violates the $\mathcal{PT}$-unbroken condition $\Delta E \ge 2|g|$ for every $g > 0$, regenerating first-sheet complex conjugate poles; no non-perturbative metric operator $\eta = \rho^\dagger\rho$ has been constructed for interacting QG + SM48.

### 2.2 Kumar–Marto Dual-IHO Gravity (`2603.07150`, `2604.19707`, $\beta > 0$) + Jodłowski (`2602.20474`)

Flipping the Weyl-squared sign to $\beta > 0$ replaces the massive spin-2 ghost with a spacelike pole $k^2 = +\mu_2^2$ quantized via principal-value (PVP) / dual-IHO boundary conditions. Pillar 2 proves **four independent parameter-space-wide obstructions** for ALL finite $\mu_2 > 0$:

1. **Undamped Oscillatory $1/r$ Static Potential & Diverging Force Envelope:** Independent 70-digit Cauchy contour evaluation (cross-checked to `8.33e-42` via exact `Si`/`Ci` closed form!) proves
   $$\mathrm{PV}\int \frac{d^3k}{(2\pi)^3}\frac{e^{i\mathbf{k}\cdot\mathbf{r}}}{\mathbf{k}^2 - \mu_2^2} = \frac{\cos(\mu_2 r)}{4\pi r} \quad (\text{max rel. err } 1.35\times 10^{-46}),$$
   yielding $V_{\mathrm{dIHO}}(r)/V_{\mathrm{GR}}(r) = 1 - \frac{4}{3}\cos(\mu_2 r) + \frac{1}{3}e^{-m_0 r}$ and an $O(\mu_2 r)$-growing oscillatory radial force envelope reaching $\mu_2 r \sim 10^{29.7}$ ($\mu_2 = M_P$) or $10^{24.3}$ ($\mu_2 = 10^{13}\,\mathrm{GeV}$) at the Lee et al. (2020) $52\,\mu\mathrm{m}$ torsion-balance scale — completely destroying Newton's $1/r^2$ law.
2. **Physical $t$-Channel Scattering Pole:** For every massless SM $2\to 2$ scattering energy $s > \mu_2^2$, the spacelike pole at $t_* = -\mu_2^2$ lies strictly inside the physical scattering interval $(-s, 0)$ at $\cos\theta_* = 1 - 2\mu_2^2/s \in (-1, 1)$, rendering integrated cross-sections non-integrably divergent.
3. **Loss of Asymptotic Freedom & SM48-Accelerated UV Landau Pole:** With $\beta > 0$, the 1-loop RG beta function $\frac{d\beta}{d\ln\mu} = -\frac{1}{16\pi^2}\big(\frac{133}{10} + 2 c_{\mathrm{Weyl}}^{(48)}\big) = -\frac{109}{96\pi^2} < 0$ drives $\beta(\mu) \to 0$ (infinite coupling $1/\beta \to \infty$) at finite UV scale $\mu_{\mathrm{Landau}} = \mu_2 \exp\big(\frac{96\pi^2}{109}\frac{M_P^2}{\mu_2^2}\big)$ (`17.571 M_P` at $\mu_2 = 2\,M_P$). Exact `48`-Weyl SM matter accelerates the Landau pole by exact ratio $\frac{545}{399} = 1.366\times$.
4. **Jodłowski (`2602.20474`) Commutator Growth & Unbounded Action:** The tachyonic commutator grows exponentially as $I_1(\mu_2\tau)/(\mu_2\tau)$ (`10^{6.33}` at $\mu_2\tau = 20$, `10^{18.76}` at $\mu_2\tau = 50$), admits no local Hermitian canonical free-field realization of tachyonic PVP, and leaves the Euclidean action unbounded below.

### 2.3 Cosmological Constant Vise & Insufficiency of Pure $R + R^2$

Across all Branch A schemes, $\mathrm{str}[a_0]^{(48)} = -68$ (`-66` with GR graviton, `-60` with full QG spin-2 + scalaron bosons — still strictly negative AdS sign). Proper-time quartic overshoots span **`+62.21` dex** ($\Lambda = 14\,\mathrm{TeV}$), **`+107.69` dex** ($\Lambda_{\rm SMG} = 3.29\times 10^{15}\,\mathrm{GeV}$), **`+119.17` dex** ($M_P$), and **`+121.97` dex** ($M_{\rm Pl}$), alongside irreducible electroweak (`+54.67` dex) and QCD (`+43.80` dex) phase-transition latent heats with **`0.00` dex** dynamical screening. Truncating to ghost-free pure $R + R^2$ leaves spin-2 UV falloff at $1/p^2$ (non-renormalizable), while 1-loop `48`-Weyl SM matter immediately re-generates the $C^2$ counterterm with coefficient $\frac{73}{480\pi^2}$.

---

## 3. Pillar 3 — Lorentzian & NLO Asymptotically Safe Quantum Gravity Coupled to the 48-Weyl SM

### 3.1 Genuine Positive Partial Results Under Exact `48`-Weyl SM

1. **Euclidean NLO Yukawa Relevance (`2510.09572` Extended to `48`-Weyl SM):** Shifting $N_f = 22.5 \to 24$ multiplies the dominant $N_f$-driven $y_{\bar\psi\psi}$ entry (`+40`) by exact $\frac{48}{45} = \frac{16}{15}$ (`+42.667`), raising the 2-loop Table-3 sum from `+44.27 g^2` to **`+46.94 g^2`** and lowering the Yukawa-relevance threshold from $g_{\rm crit}^{(45)} = 0.02937$ to **$g_{\rm crit}^{(48)} = 0.02770$**. In the calibrated $7\times 7$ NLO + 6-field NNLO Monte Carlo (`5000` draws):
   - At $g = 0.170$: $\Theta_y^{(45)} = +0.872 \to \Theta_y^{(48)} = \mathbf{+0.924}$ (`[+0.872, +0.975]` 16%–84%, **`100%`** positive; published full resummed `2510.09572` SM45 value is $+2.2^{+1.3}_{-1.0}$).
   - At shifted $g = 0.1594$: $\Theta_y^{(48)} = +0.818$ (`100%` positive).
   - At Lorentzian ALR Coupled(ii) $g_* = 0.1142$: $\Theta_y^{(48)} = +0.418$ (`100%` positive).
2. **Harmonic-Gauge Lorentzian Spectral Positivity (`2507.22169`, `2606.19321` + SM48):** Adding exact `48`-Weyl SM shifts the fluctuation anomalous dimension by $\Delta\hat\eta_h^{\rm SM48} = \frac{16}{3\pi}$ (`1311.2898` Eq. 27), keeping the on-shell fixed point real and positive (`PRW+SM48 g_* = 0.3644`, `ALR On-Shell+SM48 g_* = 1140*pi/9131 = 0.3922`, `ALR Coupled(ii)+SM48 g_* = 0.1142, eta_TT* = 0.4155 < 10/11`). The exact IR continuum weight jumps **`3.393x`** from $\frac{61}{60}$ to $\frac{61}{60} + \frac{73}{30} = \frac{69}{20} = 3.45$, $\rho_{\rm TT}^{\rm SM48}(\omega) > 0$ across the full real axis (`min = 4.37e-6` at $\omega = 100\,M_P$), and Herglotz–Nevanlinna UHP checks certify pole-freedom (`min Im G_TT(z) = +0.2598 > 0`).

### 3.2 Exact Gauge–Positivity Clash, Vertex Spread, Wrapping Walls, and CC Vise

Despite those two genuine positives, Branch B fails all 6 pre-registered criteria in every currently solved truncation:

| Test / Paper | Quantitative Finding for Exact `48`-Weyl SM | Status |
| :--- | :--- | :---: |
| **Gauge–Positivity Clash** (`2405.08862` vs `2507.22169`/`2606.19321`) | Identical de Donder parameter $\beta_h$. Eqs. (4)–(5) 4-photon positivity ($4c_1+3c_2 > |4c_1+c_2|$) holds ONLY for $\beta_h \lesssim -1$ (PMS $\beta_h\to -\infty$: FP $c_1=-0.819, c_2=3.163$, IR positivity ratio **`515.47`**), and is **VIOLATED along the entire RG trajectory at harmonic $\beta_h = +1$**, where all positive Lorentzian graviton spectral functions live. Gauge overlap is **empty**. | Truncation Clash |
| **3-Point Vertex Spread** (`2610.29717`) | Non-minimal form factor $F_{dd\phi}$ is $O(1)$, shows a **$10\times$ spread** between Landau–deWitt ($\alpha=0$) and harmonic ($\alpha=1$) gauges, and breaks down for $p \gtrsim M_P$ without self-feedback. | Truncation Obstruction |
| **Knorr Wrapping & Non-TT Sectors** (`2606.18343`, `2507.22169`) | Knorr propagator is non-normalizable and hits SM48 Sokhotski–Plemelj phase-wrapping walls at $g_*^{\rm wrap}(\beta=+1) = \frac{96\pi}{395} = 0.7635$ and $g_*^{\rm wrap}(\beta=-1) = \frac{24\pi}{77} = 0.9792$. Scalar $\rho_0$ and background $\rho_{\bar g}^{\rm cont}(0) = -\frac{111}{190}$ have negative weight. | Truncation Obstruction |
| **Minimal-Vertex Nonlocal $f_y(\eta)$** (`W37-B`) | Minimal-vertex gravitational Yukawa factor $f_y(\eta) < 0$ for all Källén–Lehmann-allowed $\eta \le 2$; sign flip occurs only at forbidden $\eta = \frac{28}{13} = 2.1538 > 2$. | Minimal-Vertex No-Go |
| **Landscape & Eikonal** (`2405.08860`, `2410.21499`) | Knorr–Platania (`2405.08860`) finds Planck-suppressed positivity and electric WGC breaches across the 4th-order photon–graviton AS landscape; Haring–Zhiboedov (`2410.21499`) eikonal double-trace sum rule ($G_N s_{50} = 0.628$ at $\beta = 0.2$) is unverified for any Lorentzian ASQG 2-to-2 amplitude (`2603.10168` does only Euclidean-reconstructed $s$-channel exchange). | Unclosed / Obstructed |
| **CC Vise (`Gate 5`)** | $\mathrm{Re}\,\theta_\Lambda \in [1.62, 3.60]$ (`1.7` in `2510.09572` $\implies$ **`102.39` dex** UV amplification from $M_P$ to $H_0$; canonical `2.0` $\implies$ `120.46` dex; range `97.57`–`216.82` dex). $\Lambda_k = 0$ imposed by hand in `2507.22169`/`2606.19321`. EW `+54.67` dex & QCD `+43.80` dex receive **`0.00` dex** dynamical screening. | **OBSTRUCTED (`OPEN`)** |

![Branch B Lorentzian NLO ASQG & Escape Door D2 Scorecard](figures/fig2_branch_b_lorentzian_nlo_asqg_sm48_crucible.png)
*Figure 2: Branch B Lorentzian NLO ASQG + exact 48-Weyl SM and full 6-scheme scorecard. (a) Harmonic-gauge Lorentzian graviton spectral density showing the $3.393\times$ SM48 IR boost ($\frac{61}{60}\to\frac{69}{20}$), strict positivity, and Knorr wrapping / negative-sector caveats. (b) Extended `2510.09572` NLO Yukawa critical exponent $\Theta_y(g)$ showing the $+16/15$ SM48 boost and $100\%$ positive NNLO MC intervals vs minimal-vertex $\eta > 28/13$ and $\beta_h = +1$ clash. (c) Complete 6-scheme $\times$ 6-criterion Escape Door D2 matrix establishing `HOLD_EXACT_OPEN_GAP`.*

---

## 4. Exact Open Theoretical Gaps (Why `HOLD_EXACT_OPEN_GAP`)

Closing Escape Door D2 completely — or constructively breaching it — requires resolving three explicitly delineated non-perturbative open gaps in **Branch B** (`B1_lorentzian_nlo_asqg_sm48`):

1. **Gap G1 — Unified Self-Consistent Lorentzian NLO FRG Flow + `48`-Weyl SM:** Solve a single unified Lorentzian (not Euclidean-continued) NLO functional RG flow incorporating 2-loop spin-2 graviton spectral feedback, non-minimal 3-point/4-point vertex self-feedback (`2610.29717`), exact `48`-Weyl SM Yukawa/gauge couplings (`2510.09572`), and non-zero cosmological constant $\lambda_* \neq 0$.
2. **Gap G2 — Gauge-Invariant Non-Perturbative Lorentzian $2\to 2$ Gravitational S-Matrix:** Compute a physical, gauge-invariant Lorentzian $2\to 2$ graviton/photon/fermion scattering amplitude in ASQG to resolve the `2405.08862` ($\beta_h \lesssim -1$) vs `2507.22169`/`2606.19321` ($\beta_h = +1$) gauge–positivity clash and directly test the Haring–Zhiboedov (`2410.21499`) eikonal sum rule and the Wave 25 smeared dispersive corridor (`A5 < A1c < A2d < A3g`).
3. **Gap G3 — Cosmological Constant & EW/QCD Vacuum-Energy Screening (`Gate 5`):** Even if Gaps G1 and G2 close positively, an independent dynamical or unimodular/sequestering mechanism is still required to neutralize the `+97.6`–`+216.8` dex UV-relevant $\Lambda$ amplification and the `+54.67` dex EW / `+43.80` dex QCD phase-transition shifts without breaking general covariance or reintroducing ghosts.

---

## 5. Pillar 4 — Verification, Adversarial Cross-Check, Formal Lean 4.36.0 Certificate & Provenance Ledger

| Audit Layer | Artifact / Script | Verified Metric | Result |
| :--- | :--- | :--- | :---: |
| **Task-0 Pre-Registration Freeze** | `design_gate.json`, `verdict.py`, `tests/conftest.py`, `tests/test_gate.py` | Commit `1859b53ca971b7674f14c466be6c515f9199c4af`; `0`-byte `git diff` to `HEAD`; `4/4` exact SHA-256 parity | **PASS** |
| **Quarantine Non-Ancestor Audit** | `c3c4dca4...`, `a0a5f688...`, `417c8bef...` | All `3/3` return exit code `1` under `git merge-base --is-ancestor <sha> HEAD` | **PASS** |
| **Pinned Wave 25 Live Replay** | `c3`, `c4`, `e3`, `stage_S4`, `g2` (`+ e2` `3243/125`) | `5/5` live-hashed; `common_c1 = 2801/100`, `M = m_e`, `LINK1-CONDITIONAL`, `30/30` muts, strict corridor `234817 < 1849017.4 < 4904323 < 7803747` | **PASS** |
| **Independent Crosscheck** | `crosscheck_independent.py` (`results/crosscheck_independent.json`) | AST-verified **zero local imports**; **`15/15`** independent algorithmic recomputations (`C03` `1.48e-15`, `C08` `8.33e-42`, `C11` `4.44e-16`) | **PASS** |
| **Pure-`Init` Lean `4.36.0` Cert** | `lean/Wave40D2DoorD2Cert.lean` (`results/lean_verification.json`) | **`16`** named non-vacuous theorems, zero Mathlib, zero `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`, zero warnings, **`12/12`** live mutations killed under `lake build` | **PASS** |
| **Publication Figures** | `figures/fig1_...`, `figures/fig2_...` (`results/figure_audit.json`) | `2` multi-panel `300`-dpi PNG + PDF figures; `pdffonts` certifies **Arial-only** embedded (`ArialMT`, `Arial-BoldMT`, `Arial-ItalicMT`); Okabe–Ito palette; visually audited | **PASS** |
| **Test Suite & Hygiene** | `pytest -W error`, `reproduce.py --check`, `SHA256SUMS` | Strict RFC-8259 JSON (`allow_nan=False`), `0` warnings, `0` home-path leaks, `0` banned-acronym hits, `100%` `SHA256SUMS` parity | **PASS** |

### Epistemic & Cross-Paper Governance Invariants
- `LINK1-CONDITIONAL` preserved verbatim (`link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`).
- Paper I and Paper II distinct nonlinear regulators are kept strictly separate and never equated.
- Refuted `W26-1` (`ab0ae252`) is strictly excluded.
- All outputs are confined strictly to `exploratory/wave40_D2_escape_door_d2_fakeon_merlin_nlo_asqg/` and `artifacts/wave40-D2-escape-door-d2-fakeon-merlin-nlo-asqg-2026-12-07/` with local commits only (`$0` remote cloud spend, `0` tracked cloud runs).
