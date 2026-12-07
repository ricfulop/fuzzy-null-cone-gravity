# Wave 38 Track W38-A — CDT & Causal Lorentzian Spinfoam 4D QG + 48-Weyl SM

**Frozen Verdict:** **`SCOPED_OBSTRUCTION_DISCRETE_4D_QG`**

**Baseline Commit:** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` (`origin/main`)  
**Task-0 Freeze Commit:** `32efbc158925a8331f439044671c441aaf1f5889` (`0`-byte diff, `4/4` SHA-256 parity across `design_gate.json`, `verdict.py`, `test_gate.py`, `conftest.py`)  
**Branch:** `research/wave38-A-cdt-causal-spinfoam-4d-qg-chiral-sm-2026-12-07` (local only; no push, no PR)  
**Compute & Spend:** Single-threaded local CPU (`nice -n 19`), `$0` remote cloud spend, `0` tracked cloud runs  
**Audited Link-1 Floor:** `LINK1-CONDITIONAL` (`5/5` Wave 25 files live SHA-256 & exact `Fraction` verified; `link1_full_pass = false`, `link3_full_pass = false`, `link4_day0_pass = false`, `gate5_credit = "OPEN"`, `fabricated_proxy_spectrum_used = false`)

---

## Executive Summary

Wave 38 Track W38-A audits the two leading background-independent discrete four-dimensional Lorentzian quantum gravity programs—**4D Causal Dynamical Triangulations (CDT)** and **Causal Lorentzian EPRL Spinfoams**—as candidate ultraviolet gravitational hosts for the anomaly-free **48-Weyl Standard Model** ($N_S = 4$, $N_W = 48$ including $3\,\nu_R$, $N_V = 12$, $c_{\rm Weyl} = 73/30$, $a_{\rm Euler} = 253/90$, $\mathrm{str}[a_0] = -68$) under the four-criterion `W35-C2` UV-host gate.

Both discrete frameworks reproduce their landmark semiclassical and combinatorial results to full arbitrary precision (`80`–`90` decimal digits):
- **4D CDT** (`2604.05641v1`, `2408.07808v3`, `0807.4481v2`, `hep-th/0505113v2`) reproduces the round Euclidean de Sitter ($S^4$) minisuperspace action ($\delta_0 = 9(2\pi^2)^{2/3} = 65.734849\ldots$, $\omega_0 = (3/(8\pi^2))^{1/4} = 0.441502\ldots$, Euler–Lagrange residual $1.13 \times 10^{-77}$), positive-definite projected discrete volume-fluctuation covariance $C = \hat P^+$ collapsing onto $(\sigma_{N_3}/\bar N_3) N_4^{1/4} \approx 0.74$, and dynamical spectral-dimension reduction $D_S(\sigma) = 4.02 - 119/(54 + \sigma)$ from $4.02 \pm 0.10$ to $1.80 \pm 0.25$.
- **Causal Lorentzian EPRL Spinfoams** (`2601.23162v1`) satisfy the exact Toller $T$-matrix decomposition $T^{(+)} + T^{(-)} = D$ (`max |t^(+) + t^(-) - d| = 1.77e-78` across spins up to $j=10$), exact Toller-pole residue cancellation across all poles $i\rho \in \{-j, \ldots, +j\}$ (`max |Res t^(+) + Res t^(-)| = 4.41e-60` with non-zero individual residues up to $9.08$), the exact Barrett–Crane/Livine–Oriti limit (`2.45e-81`), the $2^{10} = 1024 = 16\,C^+ + 16\,C^- + 992$ non-causal wedge partition with universal triangle parity ($\pm 1$), and unique single-exponential $e^{+i S_{\rm Regge}/\hbar}$ causal rigidity on explicit non-degenerate $1\to 4$ and $2\to 3$ Lorentzian 4-simplices.

Despite these exact nonperturbative achievements, **neither framework passes the four-criterion `W35-C2` 48-Weyl UV-host gate** (`0/4` criteria passed for 4D CDT; `0/4` passed for Causal Lorentzian EPRL Spinfoams, with `C2` partially advanced at single-vertex level only). Both face quantitative scoped obstructions across propagating 4D spin-2 gravitons, continuum Lorentzian causality/refinement and boost invariance, doubler-free chiral 48-Weyl SM coupling, and cosmological constant stability across post-inflationary EW (`+54.67` dex) and QCD (`+43.80` dex) phase transitions.

---

## Pillar 1 — 4D CDT Emergent $S^4$ Minisuperspace, UV Continuum Limit & Graviton/Chiral-SM Audit

Primary literature verified directly from arXiv PDFs: Ambjørn & Loll (`2604.05641v1`), Ambjørn–Gizbert-Studnicki–Görlich–Németh (`2408.07808v3`), Loll (`1905.08669v1`), Gizbert-Studnicki (`2301.06068v1`), Ambjørn et al. (`2002.01693v1`), Ambjørn–Görlich–Jurkiewicz–Loll (`0807.4481v2`), Ambjørn–Jurkiewicz–Loll (`hep-th/0505113v2`), and Collins–Perez–Sudarsky–Urrutia–Vucetich (`gr-qc/0403053v4`).

### 1.1 Exact $S^4$ Minisuperspace, Covariance Collapse & Spectral Dimension Flow

In the de Sitter phase $C_{dS}$, the emergent 3-volume profile and effective action (`2604.05641v1` Eqs. 16–23, `2408.07808v3` Eqs. 16–18) take the form
$$S_{\rm eff}[n_3] = \frac{\sqrt{N_4}}{\Gamma} \int_{-\pi\omega/2}^{\pi\omega/2} ds \left[\frac{\dot n_3(s)^2}{n_3(s)} + \delta\, n_3(s)^{1/3}\right], \qquad n_3^{\rm cl}(s) = \frac{3}{4\omega}\cos^3\!\left(\frac{s}{\omega}\right),$$
with $\delta = \delta_0 (\omega_0/\omega)^{8/3}$, $\delta_0 = 9(2\pi^2)^{2/3} = 65.73484907\ldots$, and $\omega_0 = (3/(8\pi^2))^{1/4} = 0.44150221\ldots$.
Our 80-digit implementation ([`pillar1_cdt_4d_qg_sm48.py`](../../exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/pillar1_cdt_4d_qg_sm48.py)) and independent SymPy cross-check verify:
- Exact scale-factor identity $\delta_0 \omega_0^{8/3} = 9(3/4)^{2/3}$ (residual `< 1e-77`), normalization $\int n_3^{\rm cl}(s)\,ds = 1$ (residual `0.0`), constrained Euler–Lagrange residual $1.13 \times 10^{-77}$ with exact Lagrange multiplier $\lambda_V = 9/\omega^2$, and exact dimensionless on-shell action $18/\omega^2$ (residual `0.0`).
- **Exact continuum $S^4$ normalization audit:** In standard 4D Euclidean Einstein–Hilbert gravity, $S^4$ of radius $R_{\rm dS} = \sqrt{3/\Lambda}$ has 4-volume $V_4 = \frac{24\pi^2}{\Lambda^2}$, giving $\frac{\sqrt{V_4}}{24\pi G} = \frac{\sqrt{6}}{12\Lambda G} = \frac{1}{2\sqrt{6}\,\lambda g}$ ($2\sqrt{6} \approx 4.8990$) and exact Gibbons–Hawking on-shell action $S_E(S^4) = -\frac{3\pi}{G\Lambda}$ (verified to `< 1e-77`). By contrast, `2408.07808v3` Eq. (4) sets $R_k = 3/\sqrt{\Lambda_k}$, shifting $V_4$ by $3^2 = 9$ and $\frac{\sqrt{V_4}}{24\pi G_k}$ by $3$ to $\frac{1}{(4/\sqrt{6})\,\lambda_k g_k}$ ($4/\sqrt{6} = 1.632993\ldots$, matching the published `1.63` in `2408.07808v3` Eqs. 23 & 42). All RG critical exponents $(\alpha, \beta, \nu_{\rm UV})$ are strictly invariant under this constant normalization factor.
- **Discrete covariance & fluctuation scaling (`0807.4481v2` Eqs. 19–32):** Constructing the exact analytic Hessian $\hat P$ of the symmetric transfer-matrix effective action projected orthogonal to the fixed-volume zero mode $e^{(0)}_i = 1/\sqrt{T_{\rm blob}}$ yields `100%` strictly positive physical eigenvalues across $N_4 \in \{80\text{k}, 160\text{k}, 362\text{k}, 720\text{k}\}$ (`18/18`, `22/22`, `28/28`, `34/34`), with scaled peak fluctuation $(\sigma_{N_3}/\bar N_3) N_4^{1/4}$ collapsing to `0.7360`, `0.7366`, `0.7390`, `0.7403`.
- **Spectral dimension flow (`hep-th/0505113v2`, `2604.05641v1` Fig. 5):** The return-probability ODE $-2\sigma \frac{d\ln P}{d\sigma} = D_S(\sigma) = 4.02 - \frac{119}{54 + \sigma}$ integrates analytically to $P(\sigma) \propto \sigma^{-a/2}(1+c/\sigma)^{-b/(2c)}$ (verified to `< 1e-77`), flowing from $D_S(0) = 1.8163$ (published $1.80 \pm 0.25$) through $D_S(\sigma_{1/2}) = 3$ at $\sigma_{1/2} = 62.67$ lattice steps to $D_S(\infty) = 4.02 \pm 0.10$.

![4D CDT emergent S4 volume profile, spectral dimension flow, and A-CdS UV scaling boundary](figures/fig1_cdt_minisuperspace_spectral_uv.png)

### 1.2 Quantitative Obstructions in 4D CDT

| CDT Audit Dimension | Quantitative Finding | Primary Evidence / Track Link | Status |
|---|---|---|---|
| **Local spin-2 graviton ($1/r^2$)** | `0` local transverse-traceless polarizations confirmed; only 1D global $l=0$ 3-volume correlator $C(i,j)$ measured | `2002.01693v1` Abstract; `2604.05641v1` Secs. 8, 10 | **OBSTRUCTED / UNPROVEN** |
| **UV continuum limit ($a \to 0$)** | Interior $C_{dS}$: IR Gaussian ($a \approx 1.54\,\ell_P$, diam $\sim 20\,\ell_P$ at $N_4=400\text{k}$). $C_b$–$C_{dS}$ & $B$–$C_b$: $\omega^2\Gamma$ bounded (no UV limit). $A$–$C_{dS}$: first-order tunneling/hysteresis ($\nu_{\rm UV}=0.16\pm 0.03$ vs $0.25\pm 0.03$); $\delta_{\rm UV} = 0.56 \pm 0.04$ ($1.5\sigma$ above $0.50$), $\eta_t = 0.24 \pm 0.02$ ($0.5\sigma$ from $0.25$ time-collapse wall; $0.0\sigma$ in $N_4^{(4,1)}$ fit) | `2408.07808v3` Eqs. 51–60; `2604.05641v1` Sec. 7 | **UNPROVEN / MARGINAL** |
| **ASQG+SM48 universality inheritance** | If CDT reaches the continuum ASQG UV fixed point, it inherits `W37-B`'s 48-Weyl SM obstructions ($c_{\rm Weyl}=73/30$, Knorr $\beta=1$ phase wrap at $g_*=0.7635$, minimal $f_y \le -\frac{551G}{640\pi}$, decoupled $U(1)_Y$ Landau pole at $10^{42.62}\,\mathrm{GeV}$) | `2408.07808v3` Sec. I–II; `W37-B` (`SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG`) | **INHERITED OBSTRUCTION** |
| **Preferred foliation & radiative LIV** | Fixed proper-time slicing breaks local boost invariance (`W34-B` soft-code bound $D + 9\delta + 2\delta^2 + \delta_L + \frac{137}{252}\epsilon_{\rm desc}^2 \ge \frac{50}{7}$). Coupling SM matter to a spatial UV cutoff generates 1-loop species-dependent $\delta c/c$ splitting $= 8.81\times 10^{-3}$ (exp cutoff; exact brackets `3/2`, `2`, `5/3`), requiring **`14.14` dex** fine-tuning vs LHAASO (`7` TeV) and **`16.43` dex** vs Fermi-LAT (`30` GeV) | `gr-qc/0403053v4` Eq. A.2; `W34-B` | **OBSTRUCTED** |
| **48-Weyl chiral SM on 4-simplices** | Local Hermitian fermion hopping on spatial slices yields `8` modes (`4L + 4R`, net chirality `0`) in 3D and `16` modes (`8L + 8R`, net chirality `0`) in 4D Euclidean triangulations; 4D CDT lacks the 5D APS $\eta$-inflow required by `W35-C2` | Nielsen–Ninomiya; `W35-C2` | **OBSTRUCTED** |
| **Bare $\kappa_4 \to \kappa_4^c$ CC fine-tuning** | Requires bare tuning $\kappa_4 - \kappa_4^c \sim 10^{-121.55}$ with zero dynamical compensation for $\mathrm{str}[a_0] = -68$ (`+122.95` dex at $M_{\rm Pl}$), EW (`+54.67` dex), or QCD (`+43.80` dex) vacuum jumps | `2604.05641v1` Eqs. 6, 11–12; `W35-C2`; `W37-B` | **OBSTRUCTED** |

---

## Pillar 2 — Causal Lorentzian EPRL Spinfoams: Toller $T$-Matrix, Flatness Problem & Graviton Propagator

Primary literature verified directly from arXiv PDFs: Bianchi–Chen–Gamonal (`2601.23162v1`), Han (`2611.25033v1`, `2602.18665v1`), Qu–Tobin–Liu–Han (`2611.25031v1`), Hrytseniak–Livine–Maris (`2607.22412v3`), Bruno–Donà–Sreeram (`2609.37179v2`), Han–Huang–Liu–Qu (`2110.10670v1`), Donà–Gozzini–Sarno (`2004.12911v3`), Bianchi–Ding (`1109.6538v2`), Riello (`1302.1781v2`, `1310.2174v1`), Bianchi–Magliaro–Perini (`0905.4082v1`), Bianchi et al. (`1012.4719v2`), Barnett–Smolin (`1507.01232v1`), and Rovelli–Speziale (`gr-qc/0205108v1`).

### 2.1 Exact Toller $T$-Matrix Verification & Single-Simplex Causal Rigidity

In `2601.23162v1` Eqs. (3), (5), (8)–(10), replacing the $\mathrm{SL}(2,\mathbb{C})$ Wigner $D$-matrices in the EPRL vertex with Feynman-$i\varepsilon$ Toller $T$-matrices encodes combinatorial wedge causality $\kappa_{ab} = \sigma_a \sigma_b$:
$$T^{(+,\rho,k)}_{jm\,ln}(g) + T^{(-,\rho,k)}_{jm\,ln}(g) = D^{(\rho,k)}_{jm\,ln}(g),$$
with closed-form $\gamma$-simple reduced boost matrices $d^{(\gamma j, j)}_{jjm}(\beta)$ and $t^{(\pm, \gamma j, j)}_{jjm}(\beta)$ in terms of ${}_2F_1$ (Gauss linear connection identity `DLMF 15.8.4`). Our 80-digit implementation ([`pillar2_causal_lorentzian_spinfoam.py`](../../exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/pillar2_causal_lorentzian_spinfoam.py)) verifies:
- **Exact additive identity:** Across `9` combinations spanning $j \in [1/2, 10]$, $m \in [-2, 3]$, $\gamma \in [0.1, 1.2]$, and $\beta \in [0.4, 1.57]$, $\max |t^{(+)} + t^{(-)} - d| = 1.77 \times 10^{-78}$ (and $6.89 \times 10^{-91}$ at 90 digits in the independent cross-checker).
- **Exact Toller-pole cancellation (`2601.23162v1` Fig. 2 & Eq. A4):** Evaluating Cauchy contour residues around all simple Toller poles $i\rho \in \{-j, \ldots, +j\}$ for $(j=1, m=0, \beta=\pi/2)$ (residues $0.0615, 0.3088, 0.0615$) and $(j=2, m=1, \beta=0.8)$ (residues $0.508, 3.622, 9.078, 8.997, 2.518$) gives $\max |\mathrm{Res}\, t^{(+)} + \mathrm{Res}\, t^{(-)}| = 4.41 \times 10^{-60}$, while $d^{(\rho, j)}_{jjm}(\beta)$ is entire ($|\mathrm{Res}\, d| \le 4.3 \times 10^{-103}$).
- **Exact Barrett–Crane / Livine–Oriti limit (`2601.23162v1` Eq. 10):** At $j=k=l=m=0$, $t^{(\pm,\rho,0)}_{000}(\beta) = \frac{\pm 1}{2i\rho}\frac{e^{\pm i\rho\beta}}{\sinh\beta}$ matches the general hypergeometric formula to $2.45 \times 10^{-81}$.
- **Single-exponential phase velocity:** As $\beta$ grows, $d\arg(t^{(\pm)})/d\beta \to \pm \rho = \pm \gamma j$ (relative error $9.3 \times 10^{-7}$ at $j=5, \beta=8$), selecting a single oscillatory exponential instead of $\cos(\rho\beta)$.
- **Exact 4-simplex causal rigidity:** Exhaustive enumeration of all $2^{10} = 1024$ wedge sign assignments confirms `16` causal ($\kappa_{ab} = +\sigma_a\sigma_b$: `1` of $0\leftrightarrow 5$, `5` of $1\leftrightarrow 4$, `10` of $2\leftrightarrow 3$), `16` co-causal ($\kappa_{ab} = -\sigma_a\sigma_b$), and `992` non-causal configurations; causal and co-causal sets are universally disjoint by the triangle parity invariant $\kappa_{ab}\kappa_{bc}\kappa_{ca} = \pm 1$. Explicit non-degenerate Minkowski 4-simplices in both $1\to 4$ and $2\to 3$ classes satisfy exact timelike closure (residual `0.0`) and select the unique $+i S_{\rm Regge}/\hbar$ saddle (`1` causal class matched, `0` anti-matched), while $0\leftrightarrow 5$ is geometrically forbidden by timelike closure.

![Toller T-matrix causal split and spinfoam flatness suppression window](figures/fig2_spinfoam_toller_flatness_refinement.png)

### 2.2 Quantitative Audit of Flatness, Propagator, Melons, Area Gap, Chiral SM & $\Lambda_{\rm obs}$

1. **Flatness Problem & $\gamma$-Dependence (`2110.10670v1`, `2004.12911v3`, `2611.25033v1`, `2611.25031v1`):**
   - Real critical points enforce accidental flatness $\gamma \delta_h \in 4\pi\mathbb{Z}$ (half-integer spins; $2\pi\mathbb{Z}$ for $k_h = 2j_h$). Complex critical points (`2110.10670v1` Eq. 49, Table X; replayed to `< 1.1%` relative error across $10^{-12} \le \delta_h \le 2\times 10^{-4}$) and Han's pure-integral quadratic effective action (`2611.25033v1` Eqs. 2, 107–108; `2611.25031v1` fitted $p \in [0.999176, 0.999982]$) yield
     $$I_{\rm eff}(\ell) = i S_{\rm Regge}(\ell) - \frac{\gamma^2}{8}\varepsilon^\top K(\gamma)\varepsilon + O(\delta\ell^3), \qquad K(\gamma) = \frac{K_0}{\gamma} + O(1),$$
     producing exponential damping $\exp(-c_{\rm spin} J \gamma^2 \delta_h^2) = \exp(-c_{\rm area} (A/\ell_P^2) \gamma \delta_h^2)$ with $c_{\rm spin} = 0.016$ and $c_{\rm area} = c_{\rm spin}/(8\pi) = 6.366 \times 10^{-4}$ calibrated on $\Delta_3$.
   - **Macroscopic refinement vs area-gap vise:** For curvature radius $L_R$ triangulated by simplices of edge $\ell_s$ ($\delta_h \sim \ell_s^2/L_R^2$), avoiding exponential suppression requires $\ell_s \lesssim (c_{\rm area}\gamma)^{-1/6} \ell_P^{1/3} L_R^{2/3}$. For a $1\,M_\odot$ horizon ($L_R = 3\,\mathrm{km}$) at canonical LQG black-hole-entropy $\gamma_{\rm BH} = 0.23753296$, this forces $\ell_s \lesssim 2.26 \times 10^{-9}\,\mathrm{m}$ and **$N_{\text{4-simplices}} \ge 10^{48.48}$**! Escaping flatness on coarse complexes by sending $\gamma \to 0$ at fixed $A$ sends the LQG minimal area gap $\Delta_A = 4\sqrt{3}\pi \gamma \ell_P^2 \to 0$, destroying Planckian area discreteness. Moreover, at finite $\gamma$, non-Regge area fluctuations ($K_{\rm SF}$) generate a continuum Weyl-squared $W^2$ term (`2611.25033v1` Sec. IX.B), and the holonomy correction $G^\top N_{\hat e}^{-1} G$ becomes physical once coupled to matter!
2. **Graviton Propagator, Radiative Melons & Continuum Refinement (`0905.4082v1`, `1109.6538v2`, `1302.1781v2`, `1310.2174v1`, `2602.18665v1`, `2601.23162v1` Sec. V):**
   - Bianchi–Ding (`1109.6538v2` Eq. 82) obtains $G^{abcd}_{nm}(\alpha) = (\gamma j_o)^3 (R^{abcd}_{nm}(\alpha) + O(\gamma))$ strictly on a **single 4-simplex** and strictly in the **BBMP limit** ($\gamma \to 0, j_o \to \infty, \gamma j_o = \mathrm{const}$).
   - Riello (`1302.1781v2` Eq. C.5–C.6) shows the Lorentzian EPRL-FK melonic self-energy diverges logarithmically ($\ln\Lambda$) in the non-degenerate sector (for face weight $2j+1$) and suffers a degenerate-sector Hessian rank drop of **`-8`**, yielding a **linear $\Lambda^1$ power enhancement** ($W_{M,\mathrm{deg}} \sim \Lambda^1 W_{M,\mathrm{non\text{-}deg}}$). In `1310.2174v1`, inserting a melon modifies all graviton cross-correlations at finite $\gamma$, decoupling only as $\gamma \to 0$.
   - In `2601.23162v1` Sec. V, Toller-pole vertex finiteness, degenerate/Euclidean/vector boundary saddles, and multi-vertex causal dynamics are all explicitly open. Han's candidate UV fixed point (`2602.18665v1`) condenses to a small-spin **topological theory with frozen bulk degrees of freedom** ($3^{|L(\Gamma)|}$-dimensional boundary space), leaving the RG trajectory to propagating IR spin-2 gravitons + SM open.
3. **Area Gap, Boost Invariance (`W34-B`), 48-Weyl Chiral SM & $\Lambda_{\rm obs}$:**
   - At $\gamma_{\rm BH} = 0.23753296$, the minimal area gap is $\Delta_A = 5.170\,\ell_P^2$. While Rovelli–Speziale (`gr-qc/0205108v1`) resolves naive classical Lorentz contraction kinematically via probability distributions over discrete eigenvalues, no dynamical unitary boost generator on the physical Hilbert space with matter clocks has been constructed (`W34-B` boost tradeoff + `gr-qc/0403053v4` radiative LIV if matter sees a fixed cutoff).
   - Barnett & Smolin (`1507.01232v1`) prove Hamiltonian LQG suffers from **Nielsen–Ninomiya fermion doubling** (explaining why Thiemann's finite anomaly-free constraint algebra accommodates arbitrary chiral multiplets only by doubling them into vector-like mirrors). Covariant spinfoam fermions (`1012.4719v2`) rely on naive dual-edge differences $\psi_{t_e} - \psi_{s_e}$ with neither overlap/Ginsparg–Wilson structure nor 5D APS $\eta$-inflow (`W35-C2`).
   - Against $\Lambda_{\rm obs}\ell_P^2 = 2.84 \times 10^{-122}$, the observed de Sitter horizon area $A_{dS} = 12\pi/\Lambda_{\rm obs}$ corresponds to **$10^{122.41}$ LQG area quanta** (Chern–Simons quantum-group level $k \approx 10^{123.45}$), with zero dynamical cancellation of $\mathrm{str}[a_0] = -68$ or post-inflationary EW (`+54.67` dex) and QCD (`+43.80` dex) transitions.

---

## Pillar 3 — Unified Discrete 4D QG vs `W35-C2` 48-Weyl UV Host Gate

Evaluating both discrete 4D quantum gravity candidates alongside `W35-C2` and `W37-B` baselines ([`pillar3_w35c2_uv_host_gate.py`](../../exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/pillar3_w35c2_uv_host_gate.py)):

| Candidate Framework | C1: Ghost-free 4D Spin-2 Graviton | C2: Continuum Lorentzian Unitarity, Causality & Boosts | C3: Anomaly-Free 48-Weyl Chiral SM (No Doublers) | C4: Controlled CC Across EW (`+54.67` dex) / QCD (`+43.80` dex) | Passed |
|---|---|---|---|---|---|
| **4D CDT (W38-A)** | **OBSTRUCTED / UNPROVEN** ($N_3$ $l=0$ mode only; $A$–$C_{dS}$ $\eta_t=0.24\pm 0.02$ at $0.25$ wall) | **OBSTRUCTED** (lattice reflection-positive, but foliation LIV `14.1`–`16.4` dex) | **OBSTRUCTED** (NN doubling net $\chi=0$; no 5D APS inflow) | **OBSTRUCTED** (bare $\kappa_4 \to \kappa_4^c$ tuning vs `+54.67`/`+43.80` dex) | **`0/4`** |
| **Causal EPRL Spinfoams (W38-A)** | **OBSTRUCTED** (1-simplex BBMP $\gamma\to 0$ only; flatness, $W^2$, melon $\Lambda\ln\Lambda$, topological UV FP) | **PARTIAL / OPEN** (1-vertex causal rigidity exact; Toller finiteness, multi-vertex & physical boosts open) | **OBSTRUCTED** (LQG doubling `1507.01232`; naive edge diff `1012.4719`; no 5D APS) | **OBSTRUCTED** ($\Delta_A$ vs $A_{dS}$ `122.4` dex; $k \sim 10^{123.4}$; no EW/QCD cancellation) | **`0/4`** |
| **5D APS Slab Induced QG (`W35-C2` ref)** | **OBSTRUCTED** ($c_{\rm Weyl}=73/30$ Stelle ghost; 48W/12V $G_{\rm ind}$ cancellation) | **OBSTRUCTED** (finite-$H$ integer $\eta$ + ghost pole) | **PASS (in continuum host)** (48W anomaly-free on $K3, \mathbb{CP}^2, \mathbb{RP}^5, S^4$) | **OBSTRUCTED** ($\mathrm{str}[a_0]=-68$ quartic `+107.7` dex at `W34-C` floor) | **`1/4`** |
| **Lorentzian ASQG & Nonlocal IDG (`W37-B` ref)** | **OBSTRUCTED** (ASQG phase wrap; IDG SM48 complex poles) | **OBSTRUCTED** (Gödel acausality; complex-$s$ dispersion failure) | **OBSTRUCTED** ($f_y \le -\frac{551G}{640\pi}$; IDG $U(1)_Y$ Landau $10^{42.6}$ GeV) | **OBSTRUCTED** ($E(0)=1$ / WEP; EW `+54.67` / QCD `+43.80` dex) | **`0/4`** |

![Quantitative obstruction scale ladder and W35-C2 four-criterion UV-host gate matrix](figures/fig3_w35c2_discrete_qg_scorecard_and_scales.png)

---

## Pillar 4 — Audited Wave 25 Link-1 Floor, Independent Cross-Check & Pure-`Init` Lean 4.36.0 Certificate

### 4.1 Audited Wave 25 Link-1 Floor Live Replay (`1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb`)

All `5/5` pinned audited Wave 25 files pass live SHA-256 verification and exact `Fraction` replay across all three infrared schemes (`common_c1 = 2801/100`, `common_M_primary = 10219979/20000000000 GeV`, `A5 c4` `30/30` mutations killed, `A1c e3` all SM inside all benchmarks, `A2d S4` AM-GM verified, `A3g g2` `VERIFIED_PASS`, `LINK1-CONDITIONAL`, $h\gamma$ withheld):

| $m_{\rm IR}/M$ | `A5` Binding Channel | `A5` Common $b$ ($\mathrm{GeV}^{-1}$) | `A1c` $b_{\rm lb}$ ($\mathrm{GeV}^{-1}$) | `A2d` $hh$ Raw $Mb$ | `A3g` $h\psi$ Raw $Mb$ | Exact Hierarchy `A5 < A2d < A3g` & `A5 < A1c` |
|---|---|---|---|---|---|---|
| `1e-6` | `gg_g1c_lumen_route` | `9.487086e+05` | `7.795686e+06` | `6444` | `16811` | **EXACT TRUE** |
| `1e-10` | `gg_g1c_lumen_route` | `4.420097e+08` | `3.618437e+09` | `2991706` | `7803746` | **EXACT TRUE** |
| `H0_over_me` | `gg_g1c_lumen_route` | `4.779977e+27` | `3.913019e+28` | `32352662580064876080291995` | `84390605673628285723165963` | **EXACT TRUE** |

### 4.2 Pure-`Init` Lean 4.36.0 Certificate & Independent Cross-Checker

- **Lean 4.36.0 Certificate** ([`Wave38ACdtSpinfoamCert.lean`](lean/Wave38ACdtSpinfoamCert.lean), [`lean_verification.json`](results/lean_verification.json)):
  - Pure `Init` (`0` external imports), `0` warnings, `0` unproven holes, `0` custom postulates, `0` classical choice (`clean_pure_init_kernel = true`).
  - **`12` kernel-verified theorems** covering CDT $\delta_0\omega_0^{8/3}$ exact clearing, `2408.07808` factor-of-3 ratio vs 4D EH, `2408.07808` UV boundary (`eta_t = 0.25` collapse wall), spectral-dimension monotonicity & UV bracket (`1.80 < D_S(0) < 1.82`), 4-simplex `1024 = 16 + 16 + 992` & `1 + 5 + 10` partition, universal causal vs co-causal triangle parity ($\pm 1$), universal causal/co-causal disjointness, timelike closure impossibility of `0 <-> 5`, Riello (`1302.1781`) `-8` rank drop & `+1` power enhancement, 3D & 4D Nielsen–Ninomiya zero net chirality, exact 48-Weyl SM (`73/30`, `253/90`, `-68`) & `W34-B` constants, and exact Wave 25 Link-1 hierarchy + `W35-C2` gate obstruction.
  - **`10/10` live adversarial statement mutations rejected** by Lean 4.36.0.
- **Independent Zero-Local-Import Cross-Checker** ([`crosscheck_independent.py`](../../exploratory/wave38_A_cdt_causal_spinfoam_4d_qg_chiral_sm/crosscheck_independent.py), [`crosscheck_independent.json`](results/crosscheck_independent.json)):
  - Statically AST-verified zero local imports. Independently verifies SymPy symbolic CDT Euler–Lagrange (`0`), spectral-dimension ODE (`0`), Collins–Perez LIV brackets (`3/2, 2, 5/3`), 90-digit Toller $T^{(+)} + T^{(-)} = D$ (`6.89e-91`), Barrett–Crane (`0.0`), 1024-wedge combinatorics, SM48 invariants, and `5/5` Wave 25 SHA-256 + `Fraction` identities.

---

## Governance, Provenance & Open Construction Gaps

- **Quarantine Ancestor Check:** `git merge-base --is-ancestor <sha> HEAD` returns exit code `1` at both Task-0 (`32efbc15`) and final `HEAD` for all three quarantined commits: `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8`, and `417c8bef2b3726c30a28f50eb7ae417347029945` (note: the 39-character string in the prompt omitted `f` at position 21; the full 40-character Wave 13 Track 2 object hash is `417c8bef2b3726c30a28f50eb7ae417347029945`, verified non-ancestor with exit code `1`).
- **Regulator & Provenance Discipline:** Paper I and Paper II distinct nonlinear regulators are never equated; refuted `W26-1` (`ab0ae252`) is strictly excluded; any external reference to `2d7ad976` carries strict tag `W26-1R_UNAUDITED_CANDIDATE`.
- **Open Construction Gaps:**
  1. **4D CDT:** Higher-volume Monte Carlo simulations near $A$–$C_{dS}$ to resolve first-order hysteresis and $\beta/(4\nu_{\rm UV}) < 1/4$, plus any confirmed local 4D spin-2 $1/r^2$ curvature two-point function.
  2. **Causal Lorentzian Spinfoams (`2601.23162v1`):** Proof of vertex finiteness with Toller poles, degenerate/Euclidean/vector boundary saddles, and multi-vertex continuum refinement connecting the `2602.18665v1` topological UV fixed point to IR Regge gravitons without destroying the area gap via $\gamma \to 0$.
  3. **48-Weyl Chiral SM Coupling:** Any background-independent discrete 4D fermion construction evading Nielsen–Ninomiya doubling (`1507.01232v1`) without invoking a 5D APS bulk (`W35-C2`).
  4. **Cosmological Constant:** Any dynamical mechanism in CDT or spinfoams stabilizing $\Lambda_{\rm obs} \sim 10^{-122} M_P^2$ across $\mathrm{str}[a_0] = -68$ and post-inflationary EW (`+54.67` dex) / QCD (`+43.80` dex) transitions.
