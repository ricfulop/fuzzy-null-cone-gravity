# Wave 38 Track W38-B: Hořava–Lifshitz $z = 3$ & Khronometric Gravity Coupled to the `48`-Weyl Standard Model

**Track:** `W38-B`  
**Branch:** `research/wave38-B-horava-lifshitz-z3-lorentz-violating-sm-2026-12-07`  
**Baseline Commit (`origin/main`):** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`  
**Task-0 Freeze Commit:** `143c36774112d3b238e5aedec7020ed46f1af70f`  
**Final Verdict (Frozen `verdict.py`):** **`SCOPED_OBSTRUCTION_HORAVA_LIFSHITZ_SM`**  
**Compute & Spend:** Single-threaded local CPU only; `$0` remote cloud spend, `0` tracked cloud runs.  
**Governance Floor:** `LINK1-CONDITIONAL`, `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`. Distinct Paper I and Paper II nonlinear regulators are preserved without conflation. All three quarantined commits (`c3c4dca4`, `a0a5f688`, `417c8bef`) are verified non-ancestors (`git merge-base --is-ancestor` exit code `1`).

---

## Executive Summary

Relativistic local higher-derivative gravity (`W31-AB`, `W35-C2`) encounters the Stelle spin-2 ghost, while nonlocal entire-function infinite-derivative gravity (`W37-B`) re-triggers physical-sheet complex spin-2 poles under `48`-Weyl Standard Model (SM) dressing alongside acausal Gödel-type vacuum solutions. Track `W38-B` audits the sole local $(3+1)$D power-counting renormalizable evasion of the Ostrogradsky/Stelle ghost: **UV Lorentz-violating Hořava–Lifshitz $z = 3$ gravity** (both projectable and non-projectable khronometric branches) coupled to the `48`-Weyl SM ($N_S = 4$, $N_W = 48$ including $3\,\nu_R$, $N_V = 12$).

Executing four coupled quantitative pillars at `100`-digit `mpmath` + exact `Fraction` precision, cross-checked by an AST-verified zero-local-import script (`crosscheck_independent.py`, `8/8` checks passed) and a Pure-`Init` Lean 4.36.0 formal certificate (`14` theorems, `10/10` live adversarial mutations rejected, `0` warnings, `0` external imports), we establish:

1. **Genuine Positive Features Credited Honestly:**
   - **Projectable UV asymptotic freedom:** We independently reproduce Barvinsky–Kurov–Sibiryakov (`arXiv:2310.07841v1` Table I–II, Eqs. 10–16), uncovering the exact algebraic factorization $\theta_1(u_s) = -\frac{3(2u_s^2 - u_s - 3)}{40\pi^2 u_s(1+u_s)} = -\frac{3(2u_s - 3)}{40\pi^2 u_s}$ with exact bifurcation threshold $u_s = 3/2$ separating fixed points №1–3 (IR attractive into $\varrho = 1$) from №4–8 (IR repulsive), reproducing Fixed Point A ($\theta_1 = -0.014143$, $k_I = -13.6890$ vs published `-0.0141`, `-13.69`) and Fixed Point B ($\theta_1 = -0.015146$, $k_{II} = +3.8438$ vs published `-0.0151`, `+3.84`).
   - **Non-projectable pure-gravity IR window:** Even after GW170817 ($-3\times 10^{-15} \le c_T - 1 \le 7\times 10^{-16}$, `arXiv:1710.05834v2`), a narrow pure-gravity IR parameter wedge survives simultaneous unitarity, gradient stability, BBN ($G_C/G_N \in (7/8, 9/8)$), Solar-System PPN ($|\alpha_1| < 10^{-4}$, $|\alpha_2| < 4\times 10^{-7}$), binary pulsar (`arXiv:1311.7144v4`), and vacuum Cherenkov ($c_T, c_S \ge 1$) bounds (`arXiv:1711.08845v2`).
   - **Continuum odd-$z = 3$ chiral Weyl anomalies:** Because $z = 3$ is odd, continuum $z = 3$ Weyl fermions (`arXiv:0905.2928v3`, `arXiv:1204.3833v1`) avoid fermion doubling, preserve exact chirality (unlike even $z = 2n$ in `arXiv:1505.00715v4`), and retain all six exact `48`-Weyl SM (+$3\,\nu_R$) gauge, gravitational, and Witten global $SU(2)$ anomaly cancellations identically.

2. **Three Formally Certified Structural Obstructions (`SCOPED_OBSTRUCTION_HORAVA_LIFSHITZ_SM`):**
   - **Pillar 1 (Projectable IR Instability & Post-GW170817 Khronometric Scale Vise):**
     - In projectable $z = 3$ gravity, the IR scalar squared speed $c_{s,\rm proj}^2 = -\eta(\lambda - 1)/(3\lambda - 1)$ is **strictly negative** across the entire ghost-free unitary domain $\lambda \in (-\infty, 1/3) \cup (1, \infty)$, while $\lambda \in (1/3, 1)$ is an IR ghost (whose vacuum-decay cutoff is capped at $\Lambda \lesssim 10\,\text{TeV}$, `arXiv:1601.05405v3`). Suppressing the IR gradient instability below $H_0$ up to $M_* \ge 1\,\text{meV}$ forces $\lambda - 1 \le 4.13\times 10^{-60}$ and collapses the strong-coupling momentum cutoff to $\Lambda_p \le 7.06\times 10^{-18}\,\text{eV}$ ($\ell_{\rm sc} \ge 2.80\times 10^{12}\,\text{cm}$, `arXiv:1007.3503v1` Eq. 3.21), obstructing perturbative GR recovery at $\lambda \to 1^+$.
     - In non-projectable khronometric gravity, GW170817 ($0 \le \beta \le 1.4\times 10^{-15}$ with Cherenkov) collapses the pre-GW170817 zero-PPN plane $\alpha = 2\beta$ to $\alpha \le 2.8\times 10^{-15}$ ($M_{\rm sc} \le 1.29\times 10^{11}\,\text{GeV}$). Even across the entire post-GW170817 $(\alpha, \gamma)$ plane, the global maximum strong-coupling scale occurs at the fine-tuned $\alpha_2^{\rm PPN} = 0$, $c_S = 1$ apex ($\alpha = 2.5\times 10^{-5}$, $\gamma = \alpha/(1-2\alpha)$) at $M_{\rm sc}^{\max} = 1.218\times 10^{16}\,\text{GeV}$ (using reduced $M_P = (8\pi G_N)^{-1/2} = 2.4353\times 10^{18}\,\text{GeV}$ per `1711.08845v2` Eq. 8) — **strictly below the Crab Nebula synchrotron universal-scale bound $M_{\rm LV}^{\rm Crab} = 2.0\times 10^{16}\,\text{GeV}$** (`arXiv:1207.0670v2`). Meanwhile, non-projectable $z = 3$ gravity still lacks an all-order perturbative renormalization proof across its $\mathcal{O}(10^2)$ couplings.
   - **Pillar 2 (Radiative Shift-Vector Percolation, Uninvited Guest & `48`-Weyl SM Speed-RG Crucible):**
     - Attempting scale separation ($M_* \ll M_P$) with a classically Lorentz-invariant SM fails in **both** non-projectable (`arXiv:1010.5249v3` Eq. 55: $\delta c_\gamma^2 - \delta c_\phi^2 \supset -\frac{\Lambda_{\rm UV}^2}{24\pi^2 M_P^2} = -4.22\times 10^{-3}$ at $\Lambda_{\rm UV} = M_P$) and projectable (`arXiv:1805.10299v1` Eqs. 49–50: $\frac{2(D-2)}{D} J_3^{(1)} \to +\frac{\Lambda_{\rm UV}^2}{4\pi^2 M_P^2} = +2.53\times 10^{-2}$ at $D = 3$) theories due to non-cancelling spin-1 shift-vector loops — exceeding SME bounds ($|\Delta c_{q\gamma}| \le 10^{-23}$) by `20.3`–`21.1` dex regardless of $M_*$.
     - Adding mixed derivatives $(\nabla_i K_{jk})^2$ to damp shift loops (`1010.5249v3` Eq. 57) triggers by $\text{Diff}_F$ closure the lapse kinetic term $\sigma_1 A_i A^i$ (`arXiv:1604.04215v1` Eqs. 36 & 40), spawning a 4th propagating mode with $\bar K_2 = \frac{\sigma_1}{2}\kappa^2$ and $\omega_2^2/M_*^2 = -4\alpha/\sigma_1$: inevitably a ghost ($\sigma_1 < 0$) or a catastrophic IR tachyon ($\sigma_1 > 0$, $t_{\rm ins} \le 6.6\times 10^{-6}\,\text{s}$ even at $M_* = 1\,\text{meV}, \alpha = 10^{-15}$). Even hypothetically ignoring this ghost/tachyon, log-suppressed percolation caps $M_* \le 1.65\times 10^7\,\text{GeV}$ for $|\Delta c_{q\gamma}| \le 10^{-23}$ (`9.1` dex below Crab).
     - Solving the exact coupled 11-species 1-loop `48`-Weyl SM (+ sterile $\nu_R$ + graviton) limiting-speed RG system (`arXiv:1102.0789v2` Eqs. 18, 33, 38, 41, 44–47 + gauge-invariant $R_\xi$-verified Higgs gauge rate) from $M_P$ to $m_Z$ shows logarithmic convergence of **at most `1.32` dex** (`q-g`: `0.0480`, `q-γ`: `0.4114`, `e-γ` to $m_e$: `0.3272`, `g-γ`: `0.8332`, graviton and $\nu_R$: `1.0000`), leaving a **`+20.41` dex overshoot** vs $|\Delta c_{q\gamma}| \le 10^{-23}$ and **`+17.26` dex overshoot** vs $|\Delta c_{e\gamma}| \le 10^{-20}$ (`U(1)_Y` hits its Landau pole at $10^{41.5}\,\text{GeV}$ millennia before perturbative QED emergence).
     - Both proposed custodial repairs fail or remain unconstructed: supersymmetrizing the khronon re-introduces **fourth-order Ostrogradsky time derivatives** (`arXiv:1109.4495v1` Eqs. 56–57), renormalizable Lifshitz SUSY gauge theories collapse to $z = 1$ (`arXiv:1106.2035v2`), and walking-CFT strong dynamics (`arXiv:1305.0011v3`) requires $\gamma_{\rm LV} \ge 1.62$–$4.20$ across the entire SM plus gravity (to satisfy GW170817) with no concrete `48`-Weyl SM + Hořava realization.
   - **Pillar 3 (Lifshitz $z = 3$ Matter Obstructions, Sextic Vacuum Energy & `A5` Superluminal Incompatibility):**
     - At $z = 3$, the Higgs scalar becomes dimensionless ($[\phi]_w = 0$), opening an infinite tower of marginal $\phi^{2n}$ operators; gauging $z = 3$ fermions conflicts with light-cone universality (`arXiv:2209.11060v1`), and 2-loop flavor-violating Lifshitz fermion diagrams regenerate quadratic $(\Lambda_{\rm UV}/M_*)^2$ IR speed splittings (`arXiv:1204.2246v3`, $\kappa \simeq -3.49\times 10^{-5}$).
     - With $\mathrm{str}[a_0]^{(48+\rm HL)} = 31 - 96 = -65$ (vs `-68` for SM48 and `-66` with GR), the exact 1-loop $z = 3$ vacuum energy integral $I(\Lambda, M_*) = \frac{M_*^4}{24\pi^2}[(1+\Lambda^4/M_*^4)^{3/2}-1]$ worsens UV vacuum divergence from quartic to **sextic** $\Lambda_{\rm UV}^6/(24\pi^2 M_*^2)$ (weighted dimension `6 > 4`, exceeding $z=1$ by $\frac{2}{3}(\Lambda_{\rm UV}/M_*)^2$). In the IR, BBN restricts $G_C/G_N \in (7/8, 9/8)$ ($\le 0.058$ dex shift), yielding **0.00 dex screening** of EW (`+54.67` dex) and QCD (`+43.80` dex) phase-transition latent heat.
     - UV superluminal dispersion $\omega^2(k) = k^2(1 + k^4/M_*^4)$ gives $v_g(k) = (1 + 3k^4/M_*^4)/\sqrt{1 + k^4/M_*^4} > c$ strictly for all $k > 0$ ($v_g(M_*) = 2.828\,c$, $v_g(10 M_*) = 300.0\,c$, asymptotic $3(k/M_*)^2 \to \infty$), violating relativistic microcausality, Mandelstam crossing, and subluminal positivity, placing Hořava–Lifshitz gravity strictly outside the Wave 25 `A5` / `L1-OPEN-03` dispersive corridor.

---

## Pillar 1 — Projectable vs Non-Projectable Khronometric Dispersion, Ghosts, RG & GW170817/PPN Vise

### 1.1 Projectable $z = 3$ Hořava–Lifshitz Gravity (`0901.3775v2`, `1007.3503v1`, `1601.05405v3`, `2310.07841v1`)

In the projectable theory ($N = N(t) = 1$), flat-space perturbations around $\Lambda = 0$ propagate two transverse-traceless tensor modes and one scalar mode (`2310.07841v1` Eqs. 8a–8b):
$$\omega_{\rm tt}^2(k) = \eta k^2 + \mu_2 k^4 + \nu_5 k^6, \qquad \omega_s^2(k) = \frac{1-\lambda}{1-3\lambda}\left[-\eta k^2 + (8\mu_1 + 3\mu_2) k^4\right] + u_s^2 \nu_5 k^6.$$
Because scalar kinetic positivity requires $K_s = \frac{2(3\lambda-1)}{\lambda - 1} > 0 \iff \lambda < 1/3$ or $\lambda > 1$ (equivalently $\varrho \equiv \frac{3(1-\lambda)}{1-3\lambda} > 0$), the factor $\frac{1-\lambda}{1-3\lambda} = \frac{\lambda - 1}{3\lambda - 1}$ is **strictly positive across the entire ghost-free domain** (formally proved in Lean `thm01_projectable_ghost_and_ir_gradient_instability`). Consequently, for any healthy tensor sector ($\eta > 0$), the IR scalar sound speed squared $c_{s,\rm proj}^2 = -\eta\frac{\lambda-1}{3\lambda-1} < 0$ exhibits a universal gradient instability, while $\lambda \in (1/3, 1)$ is an IR ghost (where vacuum-decay bounds still cap the strong-coupling cutoff at $\Lambda \lesssim 10\,\text{TeV}$, `1601.05405v3`).

Evaluating `2310.07841v1` Eq. (12) on the $\varrho = 1$ ($\lambda \to \infty$) fixed-point hyperplane yields the exact factored stability eigenvalue
$$\theta_1(u_s) = \left.\frac{\partial\tilde\beta_\varrho}{\partial\varrho}\right|_{\varrho=1} = -\frac{3(2u_s^2 - u_s - 3)}{40\pi^2 u_s(1+u_s)} = -\frac{3(2u_s - 3)}{40\pi^2 u_s},$$
which changes sign at the exact rational threshold $u_s = 3/2$ (Lean `thm02_barvinsky_theta1_factorization_and_threshold`), reproducing all `8/8` flow-out classifications of `2310.07841v1` Table I and matching Fixed Points A and B to sub-percent precision:

| Fixed Point (`2310.07841v1`) | $u_s$ | $\beta_{\mathcal{G}}/\mathcal{G}^2$ | $\theta_1$ (computed) | $\theta_1$ (published) | $k = \hat\beta_{\mathcal{G}}/\hat\beta_\lambda$ (computed) | $k$ (published) | AF? | Flows out of $\varrho=1$? |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: |
| FP1 | `0.0195` | `-0.2004` | `+1.1538` | `> 0` | `+0.1737` | — | Yes | No |
| FP2 | `0.0418` | `-1.1440` | `+0.5303` | `> 0` | `+2.1573` | — | Yes | No |
| FP3 | `0.0553` | `-1.0790` | `+0.3971` | `> 0` | `+2.7172` | — | Yes | No |
| FP4 | `12.28` | `-0.1267` | `-0.013347` | `< 0` | `-9.4929` | — | Yes | Yes |
| **FP5 (Point A)** | **`21.60`** | **`-0.1936`** | **`-0.014143`** | **`-0.0141`** | **`-13.6890`** | **`-13.69`** | **Yes** | **Yes** |
| **FP6 (Point B)** | **`440.4`** | **`+0.05822`** | **`-0.015146`** | **`-0.0151`** | **`+3.8438`** | **`+3.84`** | **No** | **Yes** |
| FP7 | `571.9` | `-0.0745` | `-0.015158` | `< 0` | `-4.9148` | — | Yes | Yes |
| FP8 | `950.6` | `+0.4237` | `-0.015174` | `< 0` | `+27.923` | — | No | Yes |

Although trajectories from Point A bypass Point B and flow toward $\lambda \to 1^+$, the $\beta$-functions (Eqs. 10b–10c) carry poles $(1-\lambda)^{-2}$ and $(1-\lambda)^{-3}$, and the IR khronon effective action (`1007.3503v1` Eqs. 3.18–3.21) suffers strong coupling at $\Lambda_p = (\lambda-1)^{3/4} M_P$, $\Lambda_\omega = (\lambda-1)^{5/4} M_P$. Keeping the gradient instability slower than $H_0$ up to sub-mm scales $M_* = 1\,\text{meV}$ forces $\lambda - 1 \le 4.13\times 10^{-60}$, collapsing $\Lambda_p \le 7.06\times 10^{-18}\,\text{eV}$ ($\ell_{\rm sc} \ge 2.80\times 10^{12}\,\text{cm}$).

### 1.2 Non-Projectable Khronometric ("Healthy Extension") Parameter-Space Vise (`1007.3503v1`, `1711.08845v2`, `1311.7144v4`, `1710.05834v2`)

Using the exact covariant parameterization $(\alpha, \beta, \gamma)$ of `1711.08845v2` Eqs. (2)–(15) ($\lambda_{\rm ADM} = \frac{1+\gamma}{1-\beta}$, $\eta = \frac{\alpha}{1-\beta}$, $\xi = \frac{1}{1-\beta}$, $M_P^2 = M_{\text{\AE}}^2(1-\alpha/2)$, with exact equivalence $\lambda' = (1-\beta)(\lambda_{\rm ADM}-1)-\beta = \gamma$, Lean `thm03`), the tensor and scalar speeds, BBN ratio, PPN parameters, and decoupling strong-coupling scale are:
$$c_T^2 = \frac{1}{1-\beta}, \qquad c_S^2 = \frac{(2-\alpha)(\gamma+\beta)}{\alpha(1-\beta)(2+3\gamma+\beta)}, \qquad \frac{G_C}{G_N} = \frac{2-\alpha}{2+3\gamma+\beta},$$
$$\alpha_1^{\rm PPN} = -\frac{4(\alpha-2\beta)}{1-\beta}, \qquad \alpha_2^{\rm PPN} = \frac{\alpha-2\beta}{2-\alpha}\left(1 - \frac{(\alpha-2\beta)(1+\beta+2\gamma)}{(1-\beta)(\beta+\gamma)}\right),$$
$$M_{\rm sc} = \begin{cases}\sqrt{\alpha}\,M_{\text{\AE}}\,c_S^{3/2}(1-\beta)^{3/4}, & c_S^2(1-\beta) < 1, \\ \sqrt{\alpha}\,M_{\text{\AE}}\,c_S^{-1/2}(1-\beta)^{-1/4}, & c_S^2(1-\beta) > 1.\end{cases}$$

Across `3 × 25,921` grid points at post-GW170817 slices $\beta \in \{0, +1.4\times 10^{-15}, -6.0\times 10^{-15}\}$ plus exact analytical optimization:

| Khronometric Benchmark Point | $\alpha$ | $\beta$ | $\gamma$ | $c_S$ | $|\alpha_1^{\rm PPN}|$ | $|\alpha_2^{\rm PPN}|$ | $M_{\rm sc}$ (GeV) | Survives IR + Cherenkov? | $M_{\rm sc} \ge M_{\rm Crab}^{\rm univ}$? |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | :---: |
| Tuned $c_S=1, \alpha_2=0$ apex ($\beta=0$) | `2.50e-5` | `0` | `2.5001e-5` | `1.0000` | `1.00e-4` | `0.00` | **`1.218e16`** | Edge (`= 1e-4`) | **No (`0.609x`)** |
| Tuned $c_S=1, \alpha_2=0$ apex ($\beta=+1.4\times 10^{-15}$) | `2.50e-5` | `1.4e-15` | `2.5001e-5` | `1.0000` | `1.00e-4` | `0.00` | **`1.218e16`** | Edge (`= 1e-4`) | **No (`0.609x`)** |
| Generic untuned $c_S = \sqrt{2}$ | `1.59e-6` | `1.4e-15` | `3.18e-6` | `1.4142` | `6.36e-6` | `3.97e-7` | `2.582e15` | Yes | **No (`0.129x`)** |
| Generic untuned large-$c_S$ ($\gamma=10^{-3}$) | `7.90e-7` | `1.4e-15` | `1.00e-3` | `35.55` | `3.16e-6` | `3.95e-7` | `3.631e14` | Yes | **No (`0.018x`)** |
| Collapsed zero-PPN plane $\alpha = 2\beta$ ($c_S=1$) | `2.80e-15` | `1.4e-15` | `1.40e-15` | `1.0000` | `0.00` | `0.00` | **`1.289e11`** | Yes | **No (`6.44e-6x`)** |
| Collapsed zero-PPN plane $\alpha = 2\beta$ ($\gamma=10^{-2}$) | `2.80e-15` | `1.4e-15` | `1.00e-2` | `1.88e6` | `0.00` | `0.00` | `9.40e7` | Yes | **No (`4.70e-9x`)** |

Because perturbative UV completion requires $M_* < M_{\rm sc}$ (`1007.3503v1`, `1711.08845v2` Sec. III), **a universal gravity+matter Lifshitz scale ($M_* = M_{\rm LV} \ge 2.0\times 10^{16}\,\text{GeV}$ from Crab Nebula synchrotron radiation, `1207.0670v2`) is strictly excluded across the entire post-GW170817 khronometric parameter space** (formally proved in Lean `thm05_khronometric_ppn_apex_and_crab_exclusion`).

![Figure 1: Projectable z=3 instability and Barvinsky et al. RG flow vs non-projectable khronometric post-GW170817 parameter vise](figures/fig1_projectable_vs_khronometric_gw170817_vise.png)

---

## Pillar 2 — Radiative Lorentz-Violation Percolation into the `48`-Weyl SM & Speed-of-Light RG Crucible

### 2.1 Quadratic Shift-Vector Percolation & Uninvited-Guest Obstruction (`1010.5249v3`, `1805.10299v1`, `1604.04215v1`)

Keeping the bare `48`-Weyl SM Lorentz-invariant ($z = 1$) while lowering the gravity Lifshitz scale $M_* \ll M_P$ (Pospelov–Shang Option 2) fails because non-Lifshitz spin-1 shift-vector loops fail to cancel in $D = 3$ spatial dimensions:
- **Non-projectable (`1010.5249v3` Eq. 55):** $(\delta c_\gamma^2 - \delta c_\phi^2)_{\rm quad} = -\frac{\Lambda_{\rm UV}^2}{24\pi^2 M_P^2} = -4.222\times 10^{-3}$ at $\Lambda_{\rm UV} = M_P$ (`+20.32` dex above $2\times 10^{-23}$).
- **Projectable in $D$ dimensions (`1805.10299v1` Eqs. 49–50):** $\delta c_A^2 - \delta c_\phi^2 = \frac{2(D-2)}{D} J_3^{(1)}$, vanishing only for $D \le 2$ and giving $+\frac{\Lambda_{\rm UV}^2}{4\pi^2 M_P^2} = +2.533\times 10^{-2}$ at $D = 3$, $\Lambda_{\rm UV} = M_P$ (`+21.10` dex above $2\times 10^{-23}$; Lean `thm06`).
- **Mixed-derivative escape blocked (`1604.04215v1` Eqs. 36, 40, 42):** Introducing $\nabla_i K_{jk}$ forces $\sigma_1 A_i A^i$ under $\text{Diff}_F$, generating a 4th mode with $\bar K_2 = \frac{\sigma_1}{2}\kappa^2$ and $\omega_2^2/M_*^2 = -4\alpha/\sigma_1$ (Lean `thm07`). For khronon stability ($\alpha > 0$) and ghost freedom ($\sigma_1 > 0$), this mode is an IR tachyon with instability time $t_{\rm ins} = \frac{\hbar\sqrt{\sigma_1}}{\pi M_*\sqrt{\alpha}} \le 6.62\times 10^{-6}\,\text{s}$ even at the extreme sub-mm corner ($M_* = 1\,\text{meV}, \alpha = 10^{-15}$), `22.8` dex faster than the Hubble time!
- **Optimistic log-suppressed ceiling (hypothetically assuming the uninvited guest absent):** Even granting `1010.5249v3` Eq. (59) ($\delta c \sim \frac{M_*^2}{24\pi^2 M_P^2}\ln\frac{M_P^2}{M_*^2}$), SME $|\Delta c_{q\gamma}| \le 10^{-23}$ caps $M_* \le 1.653\times 10^7\,\text{GeV}$ (`1.344e7 GeV` at $\frac{1}{16\pi^2}\ln$), $|\Delta c_{e\gamma}| \le 10^{-20}$ caps $M_* \le 5.626\times 10^8\,\text{GeV}$, and $|\Delta c_{e\gamma}| \le 10^{-15}$ caps $M_* \le 2.077\times 10^{11}\,\text{GeV}$ — leaving zero protection for $c_T - c_\gamma$ (`1710.05834v2`) and clashing by `5.0`–`9.1` dex with the Crab Nebula universal-scale bound.

### 2.2 Exact Coupled 1-Loop `48`-Weyl SM + Gravity Limiting-Speed RG Crucible (`1102.0789v2`, `0906.3477v3`)

Integrating the exact coupled 11-species 1-loop `48`-Weyl SM limiting-speed anomalous-dimension matrix $\Gamma_{ij}(g_Y, g_2, g_3, y_t)$ (derived from `1102.0789v2` Eqs. 18, 33, 38, 41, 44–47 plus our gauge-invariant $R_\xi$-verified scalar-gauge Higgs coefficient $C_{2,A}(H)g_A^2/(4\pi^2)$; exact zero row-sum rescaling invariance $|\sum_j \Gamma_{ij}| < 10^{-15}$; plus sterile $\nu_R$ and spin-2 graviton with `0.00` dex IR running) yields:

| Species Pair $\Delta c_{ij}$ | Pure Analytic Benchmark (`1102.0789v2`) | Ratio $|\Delta c(m_Z)/\Delta c(M_P)|$ | Suppression (dex) | Option-1 IR $|\Delta c|$ ($\alpha_{\rm SM}/\pi$ UV) | Experimental Bound | Overshoot (dex) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Quark – Gluon (`q - g`) | $(\alpha_s(M_P)/\alpha_s(m_Z))^{68/63} = 0.1453$ | `0.04804` | `1.32` | — | — | — |
| Quark – Photon (`q - γ`) | Coupled SM $SU(3)\times SU(2)\times U(1)_Y$ | `0.41137` | `0.39` | `2.59e-3` | `1.0e-23` (UHECR/SME) | **`+20.41`** |
| Electron – Photon (`e - γ`) | Coupled SM + QED down to $m_e$ | `0.32722` | `0.49` | `1.82e-3` | `1.0e-20` / `1.0e-15` | **`+17.26` / `+12.26`** |
| Higgs – Top (`H - t_R`) | Coupled SM + $y_t$ Yukawa | `0.34532` | `0.46` | — | — | — |
| Gluon – Photon (`g - γ`) | Coupled SM | `0.83322` | `0.08` | — | — | — |
| Graviton – Photon (`c_T - c_γ`) | Irrelevant $G_N E^2$ coupling | **`1.00000`** | **`0.00`** | `O(1)`–`O(1e-2)` | `1.4e-15` (GW170817) | **`+13`–`+15`** |
| Sterile $\nu_R$ – Photon | Gauge singlet ($y_\nu \lesssim 10^{-12}$) | **`1.00000`** | **`0.00`** | Unscreened | — | Unscreened |

Over the entire Planck-to-$m_Z$ lever arm ($t_{\rm UV} = \ln(M_P/m_Z) = 37.82$), perturbative `48`-Weyl SM RG flow reduces speed splittings by at most **`1.32` dex** (`0.39`–`0.49` dex for experimentally bounded quark/electron-photon splittings). Reaching $10^{-20}$ via perturbative QED would require $M_{\rm UV} \sim 10^{16368}\,\text{GeV}$, while SM $U(1)_Y$ hits its 1-loop Landau pole at $10^{41.52}\,\text{GeV}$.

### 2.3 Quantitative Audit of Custodial Repair Proposals

| Proposed Repair Mechanism | Primary Literature | Quantitative Outcome / Obstruction |
| --- | --- | --- |
| Pospelov–Shang scale separation + mixed derivatives | `1010.5249v3`, `1503.07544v3`, `1604.04215v1`, `1805.10299v1` | **Obstructed:** Shift-vector $\Lambda_{\rm UV}^2/M_P^2$ divergence fails to cancel in $D=3$ (`+20.3`–`+21.1` dex); mixed-derivative fix forces unstable 4th scalar $\omega_2^2 = -4\alpha M_*^2/\sigma_1 < 0$. |
| Supersymmetry (MSSM + SUSY Hořava / aether) | `hep-ph/0404271v4`, `1309.5569v1`, `1109.4495v1`, `1106.2035v2` | **Obstructed:** Complexified khronon superfield induces **4th-order Ostrogradsky time derivatives** (`1109.4495v1` Eqs. 56–57); renormalizable Lifshitz SUSY gauge theories collapse to $z=1$ (`1106.2035v2`); LHC $m_{\rm soft} \ge 2\,\text{TeV}$ implies $\Lambda_{\rm HL} \ge 6.98\times 10^{10}\,\text{GeV}$ in `1309.5569v1`. |
| Strong dynamics / walking CFT | `1305.0011v3`, `1102.0789v2` Sec. 7 | **Unconstructed:** Requires anomalous dimension $\gamma_{\rm LV} = \Delta_{\mathcal{O}}-4 \ge 1.62$ (at $M_* = 10^{16}\,\text{GeV}$) to `4.20` (at $M_* = 10^8\,\text{GeV}$) across the **entire** `48`-Weyl SM **and** gravity (for GW170817), or $\sim 10^9$ hidden $U(1)$ sectors (`1102.0789v2`); zero concrete SM48 + Hořava model exists. |
| Spectral action / correlated Dirac operator | `1508.00137v1` | **Incomplete (IR only):** Relates IR parameters without solving UV $z=3$ multi-spin loop percolation; induces radial Earth-gravity Kostelecký parameter $m_r = (c_3 - 1/2)G_N M/r^2$ (`1508.00137v1` Eq. 55). |

---

## Pillar 3 — `48`-Weyl Chiral Fermions at $z = 3$, Lifshitz Vacuum Energy & `A5` Dispersion Audit

### 3.1 Continuum `48`-Weyl Chiral Fermions at Odd $z = 3$ (`0905.2928v3`, `1204.3833v1`, `1505.00715v4`, `1204.2246v3`, `2209.11060v1`)

With weighted dimensions $[x]_w = -1$, $[t]_w = -3$, $[\psi]_w = 3/2$, the continuum $z = 3$ Weyl kinetic operator $\psi_L^\dagger[iD_t + i(\vec\sigma\cdot\vec D)(1 - \vec D^2/M_*^2)]\psi_L$ preserves exact chirality because $z = 3$ is odd, yielding dispersion $\omega_f(k) = k(1 + k^2/M_*^2)$ without doublers and preserving the exact relativistic ABJ/gauge anomaly coefficient (`0905.2928v3` Eq. 29, `1204.3833v1` Sec. 4). All six `48`-Weyl SM (+$3\,\nu_R$) anomalies cancel identically (Lean `thm09`): $\mathrm{Tr}[Y] = 0$, $\mathrm{Tr}[Y^3] = 0$, $\mathrm{Tr}[SU(3)^2 Y] = 0$, $\mathrm{Tr}[SU(2)^2 Y] = 0$, $\mathrm{Tr}[SU(3)^3] = 0$, and $N_{SU(2)\,\rm doublets} = 12 \equiv 0 \pmod 2$.

However, completing the `48`-Weyl SM itself at $z = 3$ hits three obstructions:
1. The Higgs scalar has weighted dimension $[\phi]_w = 0$, rendering every $\phi^{2n}$ polynomial marginal/relevant (`2209.11060v1`).
2. Gauging $\vec D^3$ introduces momentum-dependent vertices that clash with universal light cones (`2209.11060v1`), while 2-loop flavor-violating $z = 3$ fermion self-energies (superficial degree of divergence $\omega = 6 - \frac{3}{2}E = 3$ for $E=2$) regenerate quadratic $(\Lambda_{\rm UV}/M_*)^2$ IR speed splittings (`1204.2246v3` Eq. 81, $\kappa \simeq -3.49\times 10^{-5}$).
3. $z = 3$ Hořava gravity admits Berger-sphere gravitational instantons triggering anomalous $B+L$ chiral violation absent in Einstein gravity (`1204.3833v1` Eq. 39).

### 3.2 Sextic UV Vacuum Energy & `0.00` dex Screening of EW (`+54.67` dex) / QCD (`+43.80` dex) Latent Heat

Counting bosonic and fermionic degrees of freedom gives $\mathrm{str}[a_0]^{(48)} = 28 - 96 = -68$, $\mathrm{str}[a_0]^{(48+\rm GR)} = -66$, and with Hořava gravity's extra khronon scalar, $\mathrm{str}[a_0]^{(48+\rm HL)} = 31 - 96 = -65$ (Lean `thm10`). Evaluating the exact 1-loop zero-point energy density for $\omega(k) = \sqrt{k^2 + k^6/M_*^4}$ yields the closed-form identity (verified to `< 1e-95` against direct 100-dps quadrature):
$$\rho_{\rm vac}^{(z=3)}(\Lambda_{\rm UV}, M_*) = \frac{\mathrm{str}[a_0]^{(48+\rm HL)}\,M_*^4}{24\pi^2}\left[\left(1 + \frac{\Lambda_{\rm UV}^4}{M_*^4}\right)^{3/2} - 1\right] \xrightarrow{\Lambda_{\rm UV} \gg M_*} \frac{\mathrm{str}[a_0]^{(48+\rm HL)}}{24\pi^2}\,\frac{\Lambda_{\rm UV}^6}{M_*^2}.$$
Because $[\rho_{\rm vac}]_w = z + d = 6 > 4$, the UV vacuum divergence is **sextic** — worse than relativistic $z = 1$ by $\frac{2}{3}(\Lambda_{\rm UV}/M_*)^2$ (`+120.7` dex at $M_* = M_P$, rising to `+136.6` dex at $M_* = 10^{10}\,\text{GeV}$ and `+140.6` dex at $M_* = 10^8\,\text{GeV}$). In the IR Friedmann equation, BBN constrains $G_C/G_N \in (7/8, 9/8)$ ($\le 0.058$ dex), providing **0.00 dex screening** of classical EW ($\Delta V_{\rm EW} = 1.1888\times 10^8\,\text{GeV}^4$, **`+54.67` dex** above $\rho_\Lambda^{\rm ref} = 2.546\times 10^{-47}\,\text{GeV}^4$) and QCD ($\Delta V_{\rm QCD} = 1.6\times 10^{-3}\,\text{GeV}^4$, **`+43.80` dex**) phase-transition latent heat (Lean `thm14`).

### 3.3 Incompatibility with Relativistic `A5` Causal Dispersion (`L1-OPEN-03`)

For $\omega^2(k) = k^2(1 + k^4/M_*^4)$, the exact group velocity $v_g(k) = (1 + 3 x^2)/\sqrt{1 + x^2}$ ($x = k^2/M_*^2$) satisfies $v_g^2 - 1 = x^2(5 + 9 x^2)/(1 + x^2) > 0$ for all $k > 0$ (Lean `thm11`), reaching $v_g(M_*) = 2.828\,c$, $v_g(10 M_*) = 300.0\,c$, and diverging as $3(k/M_*)^2 \to \infty$. Unbounded superluminality along the preferred foliation $\Sigma_t$ breaks relativistic light-cone microcausality, destroys Lorentz-invariant Mandelstam $(s,t,u)$ crossing and twice-subtracted Froissart polynomial boundedness, forces $c_T, c_S \ge 1$ in the IR via Cherenkov absence, and replaces Killing event horizons with universal horizons (`1701.06087v3` Sec. III). Hence Hořava–Lifshitz gravity sits strictly outside — and does not close — Wave 25 `A5` / `L1-OPEN-03`.

![Figure 2: Coupled 1-loop 48-Weyl SM speed-of-light RG crucible and Lifshitz scale vs vacuum-energy vise](figures/fig2_sm48_lv_percolation_rg_and_vac_energy_vise.png)

---

## Pillar 4 — Audited Wave 25 Link-1 Floor, Independent Cross-Check & Pure-`Init` Lean 4.36.0 Certificate

### 4.1 Live Replay of Pinned Audited Wave 25 Files (`5/5` SHA-256 & `12/12` Exact `Fraction` Checks)

| Pinned Key | File on `1dcaa9a6` | Verified SHA-256 | Exact `Fraction` / Status Checks |
| --- | --- | --- | --- |
| `A5_c3` | `exploratory/wave25_A5_common_cross_channel_cert/results/c3_results.json` | `2c3f8751...adbc3` | `M_primary = 10219979/20000000000`, `M_secondary = 2*M_primary`, `c1 = 2801/100`, `CERTIFIED`, consistent |
| `A5_c4` | `exploratory/wave25_A5_common_cross_channel_cert/results/c4_results.json` | `6c847050...58cf0` | `LINK1-CONDITIONAL`, `link1_full_pass_granted = false`, Pumice dets `-95/256` & `-49/32`, `30/30` mutations, `L1-OPEN-03` open |
| `A1c_e3` | `exploratory/wave25_A1c_wgc_matrix_cert/results/e3_sm_rn_wgc_and_ir.json` | `c3d65064...1b4c8` | `all_sm_inside_all_benchmarks = true`, `max_sm_recomp_rel_err = 3.89e-16` |
| `A2d_s4` | `exploratory/wave25_A2d_hh_flatspace_b4_corridor/results/stage_S4_ir_corridor.json` | `bd97406d...ab578` | `M_primary = 51099895/100000000000 == A5_c3 M_primary`, AM-GM continuous cert verified |
| `A3g_g2` | `exploratory/wave25_A3g_hpsi_allspin_bmax_corridor/results/g2_bmax_corridor.json` | `8623c833...2718e` | `a_eff_pure_lb = 3012...283 / 2^99 > 475/100`, `a_eff_ortho_lb = 4101...553 / 2^99 > 647/100`, `VERIFIED_PASS` |

*(Note: `2d7ad976` is tracked strictly as `W26-1R_UNAUDITED_CANDIDATE`; all Link-1 metrics derive exclusively from the five pinned audited Wave 25 files above.)*

### 4.2 Independent Cross-Checker & Pure-`Init` Lean 4.36.0 Certificate

- **AST-Verified Zero-Local-Import Cross-Checker (`crosscheck_independent.py`):** Verified to import only Python stdlib (`__future__`, `ast`, `fractions`, `hashlib`, `json`, `math`, `pathlib`, `sys`, `typing`). Passes **`8/8`** independent Pillar 1–4 cross-checks with relative errors `< 1e-14` (`0.0` exact on rationals and EW/QCD dex).
- **Pure-`Init` Lean 4.36.0 Certificate (`lean/Wave38BHoravaLifshitz.lean`):** Compiles cleanly under `Lean 4.36.0` with **`0` external imports**, **`0` warnings**, **`0` forbidden tokens** (`sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`), **`14` proved theorems**, and **`10/10` live adversarial mutations rejected** by the live Lean compiler.
- **Figure Font & Determinism Audits:** Both 300-dpi PNG + vector PDF figures pass `pdffonts` with **100% Arial-only embedded fonts** (`ArialMT`, `Arial-BoldMT`, Okabe–Ito palette) and pass `reproduce.py --check` with exact SHA-256 determinism.

---

## Primary Verified Bibliography

1. P. Hořava, *Quantum Gravity at a Lifshitz Point*, Phys. Rev. D 79, 084008 (2009), `arXiv:0901.3775v2`.
2. A. Dhar, G. Mandal, S. R. Wadia, *Asymptotically free four-fermi theory in 4 dimensions at the $z=3$ Lifshitz-like fixed point*, Phys. Rev. D 80, 105018 (2009), `arXiv:0905.2928v3`.
3. R. Iengo, J. G. Russo, M. Serone, *Renormalization group in Lifshitz-type theories*, JHEP 11 (2009) 020, `arXiv:0906.3477v3`.
4. D. Blas, O. Pujolàs, S. Sibiryakov, *Models of non-relativistic quantum gravity: the good, the bad and the healthy*, JHEP 04 (2011) 018, `arXiv:1007.3503v1`.
5. M. Pospelov, Y. Shang, *On Lorentz violation in Hořava–Lifshitz type theories*, Phys. Rev. D 85, 105001 (2012), `arXiv:1010.5249v3`.
6. M. M. Anber, J. F. Donoghue, *The emergence of a universal limiting speed*, Phys. Rev. D 83, 105027 (2011), `arXiv:1102.0789v2`.
7. D. Redigolo, *On Lorentz-Violating Supersymmetric Quantum Field Theories*, Phys. Rev. D 85, 085009 (2012), `arXiv:1106.2035v2`.
8. O. Pujolàs, S. Sibiryakov, *Supersymmetric Aether*, JHEP 01 (2012) 062, `arXiv:1109.4495v1`.
9. J. Alexandre, J. Brister, N. Houston, *On higher-order corrections in a four-fermion Lifshitz model*, Phys. Rev. D 86, 025030 (2012), `arXiv:1204.2246v3`.
10. I. Bakas, *Anomalies, instantons and chiral symmetry breaking at a Lifshitz point*, PoS (2012), `arXiv:1204.3833v1`.
11. S. Liberati, L. Maccione, T. P. Sotiriou, *Scale hierarchy in Hořava–Lifshitz gravity: a strong constraint from synchrotron radiation in the Crab nebula*, Phys. Rev. Lett. 109, 151602 (2012), `arXiv:1207.0670v2`.
12. G. Bednik, O. Pujolàs, S. Sibiryakov, *Emergent Lorentz invariance from Strong Dynamics: Holographic examples*, JHEP 11 (2013) 064, `arXiv:1305.0011v3`.
13. M. Pospelov, C. Tamarit, *Lifshitz-sector mediated SUSY breaking*, JHEP 01 (2014) 048, `arXiv:1309.5569v1`.
14. K. Yagi, D. Blas, E. Barausse, N. Yunes, *Constraints on Einstein-Æther theory and Hořava gravity from binary pulsar observations*, Phys. Rev. D 89, 084067 (2014), `arXiv:1311.7144v4`.
15. M. Colombo, A. E. Gümrükçüoğlu, T. P. Sotiriou, *Hořava Gravity with Mixed Derivative Terms: Power-Counting Renormalizability with Lower Order Dispersions*, Phys. Rev. D 92, 064037 (2015), `arXiv:1503.07544v3`.
16. T. Mariz, J. R. Nascimento, A. Yu. Petrov, *On the Adler–Bell–Jackiw anomaly in a Hořava–Lifshitz-like QED*, `arXiv:1505.00715v4`.
17. J. Alexandre, J. Brister, *Effective matter dispersion relation in quantum covariant Hořava–Lifshitz gravity*, Phys. Rev. D 92, 024025 (2015), `arXiv:1505.01392v2`.
18. D. V. Lopes, A. Mamiya, A. Pinzul, *IR Hořava–Lifshitz gravity coupled to Lorentz violating matter: A spectral action approach*, Class. Quant. Grav. 33, 045008 (2016), `arXiv:1508.00137v1`.
19. S. Ramazanov, F. Arroja, M. Celoria, S. Matarrese, L. Pilo, *Living with ghosts in Hořava–Lifshitz gravity*, JHEP 06 (2016) 020, `arXiv:1601.05405v3`.
20. A. Coates, M. Colombo, A. E. Gümrükçüoğlu, T. P. Sotiriou, *The uninvited guest in mixed derivative Hořava Gravity*, Phys. Rev. D 94, 084014 (2016), `arXiv:1604.04215v1`.
21. A. Wang, *Hořava Gravity at a Lifshitz Point: A Progress Report*, Int. J. Mod. Phys. D 26, 1730014 (2017), `arXiv:1701.06087v3`.
22. LIGO Scientific, Virgo, Fermi-GBM, and INTEGRAL Collaborations, *Gravitational Waves and Gamma-Rays from a Binary Neutron Star Merger: GW170817 and GRB 170817A*, Astrophys. J. Lett. 848, L13 (2017), `arXiv:1710.05834v2`.
23. A. E. Gümrükçüoğlu, M. Saravani, T. P. Sotiriou, *Hořava Gravity after GW170817*, Phys. Rev. D 97, 024032 (2018), `arXiv:1711.08845v2`.
24. A. Coates, C. Melby-Thompson, S. Mukohyama, *Revisiting Lorentz violation in Hořava gravity*, Phys. Rev. D 98, 124001 (2018), `arXiv:1805.10299v1`.
25. E. Rizza, D. Zappalà, *Lorentz symmetry violating Lifshitz-type field theories*, Eur. Phys. J. C 82, 1081 (2022), `arXiv:2209.11060v1`.
26. A. O. Barvinsky, A. V. Kurov, S. M. Sibiryakov, *Asymptotic freedom in (3+1)-dimensional projectable Hořava gravity: connecting ultraviolet to infrared*, Phys. Rev. D 108, L121503 (2023), `arXiv:2310.07841v1`.
27. S. Groot Nibbelink, M. Pospelov, *Lorentz Violation in Supersymmetric Field Theories*, Phys. Rev. Lett. 94, 081601 (2005), `arXiv:hep-ph/0404271v4`.
