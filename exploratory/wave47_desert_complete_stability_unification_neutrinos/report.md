# Wave 47 Track 3 (`W47-DESERT-COMPLETE`): Joint Full 2-Loop Higgs Stability, Proton- and Species-Safe Unification, the `INV-1` Neutrino Fork, and Live `W26-1R2` 1-Loop Threshold Matching

**Frozen Verdict:** **`DESERT_COMPLETE_JOINT_SOLUTION_FOUND`** (two complete, distinct desert architectures — `C1a_N1_unbroken_Z3lep` and `C1a_N2_broken_Z3lep_flavon` — independently satisfy all five pre-registered single-architecture requirements without cross-model pooling; all three global checks and all four live negative controls pass).

**Provenance & Custody**
- **Baseline commit:** `56500fcfed15b9e5d6fe6d9d8d44ec16c45d62fc` (`origin/main`), verified free of quarantined ancestors `c3c4dca468a3024c2850e16d0cb2809dc2bc34e9`, `a0a5f688fbb2e7f5059e872d5cf42876024236f8`, and `417c8bef2b3726c30a2850eb7ae417347029945` (all `git merge-base --is-ancestor` exited `1`).
- **Branch:** `research/wave47-desert-complete-stability-unification-neutrinos-2026-12-08` (local commits only).
- **Task-0 freeze commit:** `b8d1134878c51f84abaec3fd285f1c434a504ed0` freezing [`design_gate.json`](design_gate.json), [`verdict.py`](verdict.py), and [`test_gate.py`](test_gate.py) (byte-identical to mirror before any production sweep).
- **Compute & budget:** `$0` remote cloud / GPU spend; local single-threaded CPU (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `lean -j1`), `python-flint` (`arb` 200-bit precision), `numpy`, `scipy`, `matplotlib`, `pytest`, and Pure-`Init` Lean `4.36.0`.
- **Byte-identical mirror:** `artifacts/wave47-desert-complete-stability-unification-neutrinos-2026-12-08/`.

---

## 1. Executive Summary

Wave 46 (`W46-DESERT-BRIDGE`, `7f5f4627`) left four concrete cracks open: (i) mixed 1-loop/2-loop scalar portal equations and two small vacuum-polarization coefficient errors in its SM 2-loop Yukawa/quartic functions, (ii) no simultaneous architecture achieving exact 2-loop unification above the Super-K proton floor and below the tightened $\alpha_{\max}=100.5$ species ceiling ($4.73 \times 10^{16}\text{ GeV} \times \sqrt{292/W}$) together with $\pm 2\sigma$ top-mass Higgs stability, (iii) an unresolved `INV-1` lepton-triality ($\mathbb{Z}_3^{\rm lep}$) neutrino fork blocking bare Majorana masses and standard seesaw leptogenesis, and (iv) no live 1-loop threshold-to-Wilson EFT matching scored against the accepted `AMD-01` `W26-1R2` gate (`uv_eft_gate.py`, `ef784e0c`) with strict $c_{hh} = c_{R^2} = 0$ per `W46-XFERMIONSCAT` (`bf6caf0a`).

This work closes all four cracks inside a single self-consistent calculation ([`reproduce.py`](reproduce.py)):

| Architecture | Unified Field Content ($W$, $c_W$) | Full 2-Loop $M_U$ (GeV) | Super-K Floor / Tightened Ceiling (GeV) | 2-Loop $\lambda_H^{\min}$ ($+2\sigma\ m_t$) / $\lambda_H(M_P)$ | Neutrino Sector & Baryogenesis ($\eta_B$) | Live `W26-1R2` at $M_U$ & All Rungs |
|---|---|---:|---:|---:|---|---|
| **`C1a-N1` (Unbroken $\mathbb{Z}_3^{\rm lep}$)** | SM48 + $S(10^7)$ + $a(10^{12})$ + $2(Q{+}D)(3.40\times 10^9)$ + $\Phi_{1,2}(1,3\times 10^{12})$ ($W=410$, $41/12$) | **`1.447e+16`** ($\alpha_U = 0.02841$, res $= 0.0$) | `1.049e+16` (and $\ge 1.11\times 10^{16}$) / **`3.994e+16`** (`2.76x` margin) | **`+0.02061`** / **`+0.05324`** (perturbative to $M_P$) | Pure Dirac ($m_{\beta\beta} = 0$, exact zero dim-6 $p$ decay), $\eta_B = 6.12\times 10^{-10}$, $\Delta N_{\rm eff} = 0.0266 \le 0.17$ | **`ADMISSIBLE`** (dual-unit rel diff $1.2\times 10^{-16}$, coupled margin `285.73`, $\Delta = +5.76$) |
| **`C1a-N2` ($\Delta L = 2$ Flavon $\sigma$)** | SM48 + $S(10^7)$ + $a(10^{12})$ + $2(Q{+}D)(8.98\times 10^8)$ + $\sigma(3\times 10^{11})$ + $N_{1,2,3}$ ($W=404$, $101/30$) | **`3.311e+16`** ($\alpha_U = 0.02884$, res $= 5.7\times 10^{-14}$) | `1.057e+16` (and $\ge 1.11\times 10^{16}$) / **`4.023e+16`** (`1.22x` margin) | **`+0.02061`** / **`+0.05713`** (perturbative to $M_P$) | Residual $\mathbb{Z}_3^B \times \mathbb{Z}_2^{B-L}$ blocks all $\Delta B \neq 0$ through dim 9; Type-I seesaw $\eta_B = 6.12\times 10^{-10}$, $m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$ | **`ADMISSIBLE`** (dual-unit rel diff $1.8\times 10^{-16}$, coupled margin `280.80`, $\Delta = +0.83$) |
| **`C1b` Pati-Salam (7 spectra)** | $SU(4)_C \times SU(2)_L \times SU(2)_R$ + actual bidoublet / $\Delta_R$ / $\chi_R$ / $\Sigma_{15}$ scalars ($W = 416\text{–}580$) | `8.05e+14` to `8.54e+16` | Fails at least one of $M_{\rm PS} \ge 10^{10}$, Super-K floor, tightened ceiling, $\lambda_H > 0$, or $y_t \neq y_b$ | Bare $\lambda_H(M_{\rm PS}^-) < 0$ for all $M_{\rm PS} \ge 10^{10}$ at $+2\sigma\ m_t$; `PS1` hits $\Delta_R$ Landau pole for $\lambda_{\Delta,\Phi\Delta}\ge 0.05$ | — (fails C1 vise) | Not promoted (`0/7` realistic Pati-Salam spectra pass) |

---

## 2. Pillar C1 — Full Consistent 2-Loop RGEs, Joint Stability & Unification, and Complete Pati-Salam Audit

### 2.1 Full 2-Loop RGE Audit & Correction of Two Wave 46 Vacuum-Polarization Terms
In [`rge_core.py`](rge_core.py#L68-L370), every SM, real-singlet portal $S$, complex flavon $\sigma$, Dirac-leptogenesis mediator $\Phi_{1,2}$, and vector-like multiplet coupling is evolved with full consistent 2-loop Machacek-Vaughn / Luo-Wang-Xiao (`hep-ph/0211440` Eqs. 23, 30, 35, 44) / Costa et al. (`1411.4048` App. B) beta functions, eliminating Wave 46's mixed 1-loop/2-loop approximation. Symbolic verification of the fermion and scalar vacuum-polarization matrices uncovered and corrected two small coefficient bugs in Wave 46's `sm.py:66-70` (formally certified in [`lean/DesertComplete.lean`](lean/DesertComplete.lean#L180-L204)):
1. The $U(1)_Y$ fermion vacuum-polarization entry in $\beta_{y_b}^{(2)}$ is $-\tfrac{1}{90}$ (not $+\tfrac{1}{90}$).
2. The Higgs quartic vacuum-polarization terms in $\beta_{\lambda_H}^{(2)}$ must carry per-Weyl-$S_2(F)$ coefficients $(+g_1^4 S_1^F + 5 g_2^4 S_2^F)\lambda_H - (\tfrac{6}{25}g_1^6 + \tfrac{2}{5}g_1^4 g_2^2)S_1^F - (2 g_2^6 + \tfrac{2}{5}g_1^2 g_2^4)S_2^F$ (half the Dirac-$S_2$ values used in Wave 46).

Cross-checking the real-singlet benchmark ($M_S = 10^7\text{ GeV}$, $\lambda_{HS} = 0.06$, $\lambda_S = 0.04$, $\Delta\lambda_H = 0.05$) reproduces Wave 46's mixed-order value $\lambda_H(M_P) = 0.048136308784$ while the full consistent 2-loop system gives $\lambda_H(M_P) = 0.048134329142$ ($\Delta\lambda_H = -1.98\times 10^{-6}$, $\Delta\lambda_{HS} = +3.63\times 10^{-4}$, $\Delta\lambda_S = -7.86\times 10^{-6}$; [`pillar_c1.py`](pillar_c1.py#L670-L712)). Pure SM reproduces the central instability scale $\mu_0 = 3.408\times 10^{10}\text{ GeV}$ ($\lambda_H(M_P) = -0.01099$ central, $-0.01480$ at $+2\sigma\ m_t$).

### 2.2 C1-a: Why Minimal Single-Copy VL Multiplets Fail and Why $2(Q+D)$ Wins
A systematic 2-loop scan over 11 degenerate vector-like combinations plus 6 split $1Q + 1D$ mass points ([`pillar_c1.py`](pillar_c1.py#L209-L383)) establishes the exact threshold selection rule:
- Single copies $D, U, L, E$ fail to unify perturbatively; single $Q$ unifies at $M_U = 1.26\times 10^{15}\text{ GeV}$ ($9\times$ below the Super-K floor).
- Even splitting $1Q + 1D$ with $M_Q$ down to $10^4\text{ GeV}$ caps unification at $M_U \le 8.32\times 10^{15}\text{ GeV}$ (or $8.44\times 10^{15}\text{ GeV}$ with $2\Phi$), still below the Super-K floor $1.04\text{–}1.11\times 10^{16}\text{ GeV}$.
- Two degenerate copies **$2(Q + D)$** contribute $\Delta b^{(1)} = (\tfrac{4}{5}, 4, 4)$ ([`lean/DesertComplete.lean`](lean/DesertComplete.lean#L154-L162)), which satisfies $\Delta(b_2 - b_3) = 0$ while keeping QCD asymptotically free ($b_3^{\rm tot} = -3 < 0$). That cleanly lifts $M_U$ above the Super-K proton floor while remaining strictly beneath the tightened $\alpha_{\max}=100.5$ species ceiling $4.73256\times 10^{16}\sqrt{292/W}\text{ GeV}$ (evaluated to 200-bit `arb` rigor in [`rge_core.py`](rge_core.py#L90-L111)).

Coupling $2(Q+D)$ with the stabilizing real singlet $S$ ($M_S = 10^7\text{ GeV}$, $\Delta\lambda_H = 0.05$, $\lambda_{HS} = 0.06$, $\lambda_S = 0.04$), QCD axion ($M_a = 10^{12}\text{ GeV}$), and the complete neutrino/leptogenesis field content yields **two fully unified joint benchmarks** ([`pillar_c1.py`](pillar_c1.py#L715-L919)):
- **`C1a-N1` (`2(Q+D) + S + a + Phi_1 + Phi_2`, $W = 410$, $c_W = 41/12$):**
  - Exact 2-loop root at $M_{\rm VL} = 3.4024\times 10^9\text{ GeV}$: $M_U = 1.4471\times 10^{16}\text{ GeV}$, $\alpha_U = 0.028406$ ($\alpha_U^{-1} = 35.2040$, max inverse-$\alpha$ residual `0.00e+00`, `rtol=1e-10` vs `1e-12` relative drift $8.53\times 10^{-14}$).
  - Clears Super-K floor $M_X^{\rm SK}(\alpha_U) = 1.0489\times 10^{16}\text{ GeV}$ (and the fixed $1.11\times 10^{16}\text{ GeV}$ benchmark; $\tau_p \approx 8.70\times 10^{34}\text{ yr}$ even if embedded into a gauge-boson GUT, though no proton-decay gauge bosons are assumed in `INV-1`), and sits `2.76x` below the tightened $\alpha_{\max}=100.5$ ceiling $3.9939\times 10^{16}\text{ GeV}$ (and `22.9x` below the $\alpha_{\max}=20.5$ ceiling $3.3101\times 10^{17}\text{ GeV}$).
  - Global full 2-loop Higgs stability across ALL $\pm 2\sigma$ top-mass and $\pm 1\sigma$ Higgs-mass variations: $\lambda_H^{\min} = +0.02321$ (central), $+0.02061$ ($+2\sigma\ m_t = 173.15\text{ GeV}$), $\lambda_H(M_P) = +0.05324$ (central), $+0.04843$ ($+2\sigma$), $\lambda_S^{\min} = 0.04$, $\max\alpha = 0.1080 < 1$, $\max|\lambda| = 0.1262 \ll 4\pi$.
- **`C1a-N2` (`2(Q+D) + S + a + sigma + N_1,2,3`, $W = 404$, $c_W = 101/30$):**
  - Exact 2-loop root at $M_{\rm VL} = 8.9836\times 10^8\text{ GeV}$: $M_U = 3.3105\times 10^{16}\text{ GeV}$, $\alpha_U = 0.028841$ ($\alpha_U^{-1} = 34.6725$, residual $5.68\times 10^{-14}$, `rtol` drift $1.14\times 10^{-13}$).
  - Clears Super-K ($M_X^{\rm SK} = 1.0569\times 10^{16}\text{ GeV}$, $\tau_p \approx 2.31\times 10^{36}\text{ yr}$) and sits below the tightened $\alpha_{\max}=100.5$ ceiling $4.0234\times 10^{16}\text{ GeV}$ (`1.22x` headroom) and $\alpha_{\max}=20.5$ ceiling $3.3346\times 10^{17}\text{ GeV}$.
  - Globally stable & perturbative across all $\pm 2\sigma\ m_t$ and $\pm 1\sigma\ m_h$: $\lambda_H^{\min} = +0.02321$ (central), $+0.02061$ ($+2\sigma$), $\lambda_H(M_P) = +0.05713$ (central), $+0.05232$ ($+2\sigma$), $\max\alpha = 0.1080$, $\max|\lambda| = 0.1262$.

### 2.3 C1-b: Complete 2-Loop Pati-Salam Scalar + Gauge Audit (`0/7` Realistic Spectra Pass)
Integrating the full 2-loop $SU(4)_C \times SU(2)_L \times SU(2)_R$ gauge, Yukawa, and coupled bidoublet/triplet $(\lambda_\Phi, \lambda_\Delta, \lambda_{\Phi\Delta})$ quartic system across seven canonical scalar spectra ([`rge_core.py`](rge_core.py#L464-L597), [`pillar_c1.py`](pillar_c1.py#L444-L668)) shows why Pati-Salam fails the simultaneous vise:

| Spectrum | $W$ | $M_{\rm PS}$ (GeV) | $M_U$ (GeV) | Tightened Ceiling (GeV) | $\lambda_H(M_{\rm PS}^-)$ (cent / $+2\sigma$) | Splits $m_t \neq m_b$? | Primary Failure Mode(s) |
|---|---:|---:|---:|---:|---:|:---:|---|
| `PS1_W46_10R_126C` | 580 | `7.99e+09` | `6.73e+16` | `3.36e+16` | `+0.0028` / `-0.0006` | Yes | Fails $M_{\rm PS}\ge 10^{10}$, breaches tightened ceiling `2.0x`, $+2\sigma$ unstable below $M_{\rm PS}$, $\Delta_R$ Landau pole for $\lambda_{\Delta,\Phi\Delta}\ge 0.05$ |
| `PS2a_min_PhiR_DelR` | 460 | `9.61e+10` | `1.12e+16` | `3.77e+16` | `-0.0017` / `-0.0053` | **No** | Bare SM quartic turns negative below $M_{\rm PS}$; real $(1,2,2)_{\mathbb{R}}$ enforces $y_t=y_b=y_\tau$; even with auxiliary $S(10^7)$, $\Delta_R$ loses perturbativity below $M_P$ ($1.69\times 10^{18}\text{ GeV}$) |
| `PS2b_PhiC_DelR` | 464 | `1.51e+11` | `7.42e+15` | `3.75e+16` | `-0.0024` / `-0.0060` | Yes | $M_U$ drops below Super-K floor (`9.26e+15` / `1.11e+16`); $\lambda_H(M_{\rm PS}^-) < 0$ |
| `PS2c_PhiC_DelR_Sig15` | 479 | `1.00e+10` | `8.54e+16` | `3.70e+16` | `+0.0023` / `-0.0011` | Yes | Breaches tightened ceiling `2.3x`; $+2\sigma$ unstable below $M_{\rm PS}$ |
| `PS2d_LR_PhiC_DelR_DelL` | 524 | `4.34e+13` | `8.05e+14` | `3.53e+16` | `-0.0084` / `-0.0121` | Yes | $M_U$ `12x` below Super-K; $\lambda_H(M_{\rm PS}^-) < 0$ |
| `PS3_PhiR_ChiR` | 416 | `3.66e+13` | `1.23e+15` | `3.97e+16` | `-0.0082` / `-0.0120` | No | $M_U$ `9x` below Super-K; $\lambda_H < 0$; $y_t=y_b$ |
| `PS3b_PhiC_ChiR_Sig15` | 435 | `3.61e+13` | `1.64e+15` | `3.88e+16` | `-0.0082` / `-0.0120` | Yes | $M_U$ `7x` below Super-K; $\lambda_H < 0$ |

![Full 2-loop gauge unification, Higgs quartic stability, and architecture comparison against Super-K and species bounds](figures/fig1_c1_unification_stability.png)
*Figure 1 ([PDF](figures/fig1_c1_unification_stability.pdf), Arial-only). (a) Full 2-loop inverse gauge couplings of `C1a-N1` (solid) vs pure SM (dashed), hitting an exact 2-loop unification root $M_U = 1.45\times 10^{16}\text{ GeV}$ strictly inside the Super-K / $\alpha_{\max}=100.5$ window. (b) Global 2-loop Higgs quartic $\lambda_H(\mu)$ across $\pm 2\sigma$ top-mass uncertainty, lifted cleanly above zero ($\min = +0.0206$ at $+2\sigma$) by the singlet portal $S$ at $10^7\text{ GeV}$. (c) Unification scale $M_U$ vs Super-K proton floor and per-architecture tightened species ceiling across `C1a-N1`, `C1a-N2`, split $Q+D$, and the Pati-Salam spectra.*

---

## 3. Pillar C2 — Solving `INV-1`'s Lepton-Triality Neutrino Fork ($\mathbb{Z}_3^{\rm lep}$)

Both branches of the `INV-1` neutrino fork are solved quantitatively in [`pillar_c2.py`](pillar_c2.py) using the live running gauge couplings extracted from `C1a-N1` at $M_{\Phi_1} = 10^{12}\text{ GeV}$ ($g_2 = 0.5808$, $g_Y = 0.4186$) and formally certified in Pure-`Init` Lean ([`lean/DesertComplete.lean`](lean/DesertComplete.lean#L44-L150)).

### 3.1 Option N1 — Strictly Unbroken $\mathbb{Z}_3^{\rm lep} \times U(1)_{B-L}$: Pure Dirac Neutrinos + Dirac Leptogenesis
Keeping $\mathbb{Z}_3^{\rm lep}$ and $U(1)_{B-L}$ strictly unbroken forbids bare Majorana terms $\nu^c\nu^c$ and all dimension-6 proton-decay operators $QQQL$, $u^cu^cd^ce^c$, $u^cd^cd^c\nu^c$ exactly, giving the sharp prediction **$m_{\beta\beta} = 0$** (zero neutrinoless double-beta decay). Two heavy $\Delta L = 0$ Higgs-like doublet mediators $\Phi_{1,2} \sim (1, 2, +\tfrac{1}{2}, Q_B = 0, Q_L = 0)$ couple to $y_\nu \bar{L}\tilde{\Phi}\nu_R + y_u \bar{Q}\tilde{\Phi}u_R$ with soft $\mu_1^2 \Phi_1^\dagger H$ mixing ($\mu_1 = 7.59\times 10^6\text{ GeV}$, induced $\langle\Phi_1\rangle = 1.00\times 10^{-8}\text{ GeV}$), naturally generating $y_\nu^{\rm eff} = 2.88\times 10^{-13}$ and normal-ordering Dirac masses $(0.001, 0.00867, 0.05011)\text{ eV}$ ($\sum m_\nu = 0.0598\text{ eV}$).

Integrating the stiff Radau Boltzmann system (`rtol=1e-10` vs `1e-12` relative difference $4.33\times 10^{-10}$, including thermally Bessel-averaged gauge annihilation $\gamma_A(z)$, decay/inverse decay, and $2\to 2$ washout with $g_* = 171.75$) at $M_{\Phi_1} = 10^{12}\text{ GeV}$, $M_{\Phi_2} = 3\times 10^{12}\text{ GeV}$, $y_{\nu 1} = 0.005$, $y_{u1} = 0.04$, $y_{\nu 2} = y_{u2} = 0.08$, $\sin\delta = 0.2025$ ([`pillar_c2.py`](pillar_c2.py#L76-L264)) gives:
- Exact CPT balance $\varepsilon_\nu = -\varepsilon_u = +8.017\times 10^{-7}$ ($\varepsilon_\nu + \varepsilon_u = 0$), $K_{\rm decay} = 53.87$, $B_\nu = 0.00518$.
- Sequestered asymmetry $Y_{\Delta\nu_R}(\infty) = 2.453\times 10^{-10} \implies Y_B = 8.694\times 10^{-11} \implies$ **$\eta_B = 6.120\times 10^{-10}$** (exact Planck match).
- Non-thermalized $\nu_R$ freeze-in fraction $0.3565$ yields **$\Delta N_{\rm eff} = 0.0266 \le 0.17$** (and even the full-thermal cap at $g_* = 171.75$ is $0.0746 \le 0.17$), with electroweak left-right equilibration rate $\Gamma_{\rm LR}/H(T_{\rm EW}) = 4.48\times 10^{-12} \ll 1$. Eight of twelve points in the $(y_{\nu 1}, y_{u1})$ corridor sweep achieve viable baryogenesis with $\Delta N_{\rm eff} \in [0.0051, 0.0624]$.

### 3.2 Option N2 — Spontaneous $\Delta B = 0, \Delta L = 2$ Flavon Breaking ($\langle\sigma\rangle = M_R$)
Introducing a gauge-singlet flavon $\sigma \sim (1, 1, 0, Q_B = 0, Q_L = +2)$ enables the invariant Yukawa $\sigma \nu^c \nu^c$ and generates heavy Majorana masses $M_R$ at $\langle\sigma\rangle = 3\times 10^{11}\text{ GeV}$. Exhaustive enumeration of all **631** SM48+$\sigma$ gauge-invariant operators through dimension 9 ([`pillar_c2.py`](pillar_c2.py#L267-L456)) paired with exact integer proofs in Lean ([`lean/DesertComplete.lean`](lean/DesertComplete.lean#L79-L150)) reveals a crucial structural distinction:
1. **Full `INV-1` UV symmetry $U(1)_{B-L} \times \mathbb{Z}_3^{\rm lep}$ broken by $\langle\sigma\rangle$:** Leaves exact residual **$\mathbb{Z}_3^B \times \mathbb{Z}_2^{B-L}$** ($\Delta B \equiv 0 \pmod 3$, $\Delta(B-L) \equiv 0 \pmod 2$). This admits dim-4 $\sigma \nu^c \nu^c$ and post-VEV dim-5 Weinberg $(LH)^2$, while forbidding **all 0** $\Delta B = \pm 1$ proton-decay operators (dim 6/7/8/9/all) and **all 0** $\Delta B = \pm 2$ $n-\bar n$ oscillation operators (dim 9). The first allowed $\Delta B \neq 0$ witnesses have $\Delta B = -3$ at **dim-15** `((uc dc dc)^3 nuc)` (UV dim 16) and **dim-16** `((uc dc dc)^3 L^dag H^dag)` (UV dim 17, pure SM external fields). The global $U(1)_{B-L}$ Majoron is safely gapped by the renormalizable $\sigma^3$ term ($\Delta L = 6$), which preserves $\mathbb{Z}_3^B \times \mathbb{Z}_3^{\rm lep} \times \mathbb{Z}_2^{B-L}$.
2. **Contrast (`Z_3^lep` alone, without $U(1)_{B-L}$):** Fails proton safety catastrophically! Twenty dim-7 operators (including $\sigma QQQL$ and $\sigma^\dagger u^cu^cd^ce^c$) are $\mathbb{Z}_3^{\rm lep}$-invariant and collapse post-VEV to effective dim-6 proton decay $c_6 \sim M_R/\Lambda^3$ (86 $\Delta B = \pm 1$ operators through dim 9). Conversely, $U(1)_{B-L}$ alone admits all 6 standard dim-6 proton-decay operators. **Both** factors of `INV-1` are necessary for proton-safe flavon seesaw.
3. **3-Flavor Seesaw + Thermal Leptogenesis:** At $M_R = (2\times 10^{11}, 8\times 10^{11}, 3\times 10^{12})\text{ GeV}$ with normal-ordering masses $(0.002, 0.00884, 0.05014)\text{ eV}$ ($\sum m_\nu = 0.0610\text{ eV}$, exact Casas-Ibarra reconstruction error $2.10\times 10^{-16}$), integrating the stiff Boltzmann thermal $N_1$ equations ($g_* = 171.75$, $\varepsilon_{N_1} = -5.546\times 10^{-6}$, $K_1 = 9.641$, `rtol` diff $2.00\times 10^{-13}$) gives **$\eta_B = 6.120\times 10^{-10}$**, $\Delta N_{\rm eff} = 0$, and Majorana prediction **$m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$**.

**Experimental Fork:** Options N1 and N2 separate cleanly in future precision data: N1 predicts $m_{\beta\beta} = 0$ and $\Delta N_{\rm eff} = 0.027$ (within CMB-S4 reach); N2 predicts $m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$ and $\Delta N_{\rm eff} = 0$.

---

## 4. Pillar C3 — Live `W26-1R2` 1-Loop Threshold-to-Wilson EFT Matching

In [`pillar_c3.py`](pillar_c3.py), every surviving desert field in `C1a-N1` and `C1a-N2` is integrated out at 1-loop (`1/(16\pi^2)` Euler-Heisenberg $F^4$ boxes, curvature-photon $\beta$ and $c_{R^2 F^2}$ triangles, Yukawa/gauge fermion-graviton $c_{h\psi}$, and 4-fermion box $c_{4\psi}$, maintaining strict **$c_{hh} = 0$** and **$c_{R^2} = 0$** per `W46-XFERMIONSCAT` `bf6caf0a`). Combined with both clean SM48 UV baselines (`mech_b_sm48_pole_free` and `mech_c_sm48_hybrid`), every payload is scored **LIVE** through read-only `exploratory/wave43_w26_1r2_uv_gate_patch/uv_eft_gate.py` (bounds SHA-256 `eef277c3d55623d3aa6ae8c5be7b859f43c15f14afe800641720a100adaf2eb1`, `AMD-01` verdict `PATCH_VERIFIED`) in **both** `dimensionless_M` and `physical_GeV` unit conventions:

| Architecture & Scale | Total 1-Loop $\Delta(\hat{g}_2, \hat{f}_2, \hat{c}_{4\psi}, \hat{c}_{h\psi}, \hat{\beta})$ | Strict $c_{hh}=c_{R^2}=0$ | `mech_b` Status & Min Coupled / Single Margin | 1-Loop Shift to Coupled Margin | Dual-Unit Max Rel Diff |
|---|---|:---:|---|---:|---:|
| **`C1a-N1` @ $M_U = 1.45\times 10^{16}$** | `(+5.761, -0.714, +0.108, +7.32e-6, -2.83e-5)` | Yes | **`ADMISSIBLE`**: `285.733` / `108.133` | **`+5.761`** | `1.23e-16` |
| **`C1a-N1` @ $\Lambda_{\rm SMG} = 3.29\times 10^{15}$** | `(+111.45, -13.82, +2.083, +7.32e-6, -2.83e-5)` | Yes | **`ADMISSIBLE`**: `391.426` / `108.133` | **`+111.45`** | `1.32e-16` |
| **`C1a-N2` @ $M_U = 3.31\times 10^{16}$** | `(+0.825, -0.225, +0.018, +1.78e-6, -3.83e-5)` | Yes | **`ADMISSIBLE`**: `280.797` / `108.133` | **`+0.825`** | `1.77e-16` |
| **`C1a-N2` @ $\Lambda_{\rm SMG} = 3.29\times 10^{15}$** | `(+83.56, -22.79, +1.850, +1.78e-6, -3.83e-5)` | Yes | **`ADMISSIBLE`**: `363.534` / `108.133` | **`+83.56`** | `1.52e-16` |
| **Sequential desert rungs ($M_S \to M_{\Phi_2}$ / $M_{N_3}$)** | All 4 rungs (`C1a-N1`) & 7 rungs (`C1a-N2`) | Yes | **All `ADMISSIBLE`** (`min_coupled >= 285.9`) | Positive at every rung | `<= 1.44e-15` |

All four live negative controls pass their expected rejection modes ([`pillar_c3.py`](pillar_c3.py#L508-L558)): `scale_only_missing_keys` $\to$ `FAIL_CLOSED_INVALID` (6 missing keys), `wrong_sign_g2_minus500` $\to$ `REJECT_SINGLE_CHANNEL`, `coupled_5x5_chpsi_wall` $\to$ `REJECT_COUPLED_SDP` (`W26_1R_witness_rn_wgc_5x5` only), and `weak_coupling_wall_half_MP` $\to$ `FAIL_CLOSED_INVALID` (`weak_coupling_scope_violated:M_eff_ge_0.5_M_P`).

![Boltzmann leptogenesis trajectories for Options N1 and N2 and live W26-1R2 margins across desert thresholds](figures/fig2_c2_c3_neutrinos_w261r2.png)
*Figure 2 ([PDF](figures/fig2_c2_c3_neutrinos_w261r2.pdf), Arial-only). (a) Stiff Boltzmann evolution of Option N1 Dirac leptogenesis ($\mathbb{Z}_3^{\rm lep}$ unbroken), reaching $\eta_B = 6.12\times 10^{-10}$ with $\Delta N_{\rm eff} = 0.027$ and $m_{\beta\beta} = 0$. (b) Option N2 thermal $N_1$ leptogenesis under the $\Delta L = 2$ flavon ($\mathbb{Z}_3^B \times \mathbb{Z}_2^{B-L}$ proton-safe), hitting $\eta_B = 6.12\times 10^{-10}$ with $m_{\beta\beta} \in [0.20, 5.09]\text{ meV}$. (c) Live `W26-1R2` coupled (solid) and single-channel (dashed) margins across every desert threshold rung and UV matching scale with strict $c_{hh} = c_{R^2} = 0$.*

---

## 5. Formal Verification, GigaLean Cross-Checks, and Honest Open Limits

- **Local Pure-`Init` Lean `4.36.0` Certificate:** [`lean/DesertComplete.lean`](lean/DesertComplete.lean) (`0` imports, `22` theorems, `0` `sorry`, `0` warnings, `22/22` live adversarial mutations rejected by `lean -j1 --stdin` in [`verify_lean.py`](verify_lean.py), recorded in [`lean_status.json`](lean_status.json)). Formalizes SM48 anomaly cancellation, exact $\mathbb{Z}_3^{\rm lep}$ Dirac & proton-decay selection rules, Option N2 residual $\mathbb{Z}_3^B \times \mathbb{Z}_2^{B-L}$ non-existence of all $\Delta B = \pm 1, \pm 2$ operators and $\Delta B = -3$ dim-15/16 sharpness witnesses, the $\mathbb{Z}_3^{\rm lep}$-only dim-7 collapse witness, Majoron $\sigma^3$ gapping, $2(Q+D)$ and Pati-Salam 1-loop $\beta$ coefficients, 2-loop real-singlet and vacuum-polarization corrections, species-weight accounting and ceiling monotonicity, strict $\Delta\lambda_H > 0$, and 1-loop Euler-Heisenberg charge sums.
- **Read-Only GigaLean Cross-Checks:** Inspected read-only (zero write/submit calls) `leanprover-community/physlib` (`a710980296f52359659be8abd30a2b1b3b254713`: `AnomalyCancellation/Basic.lean` 27 decls, `Representations.lean` 4 decls; 0 sorry, 0 axioms) and `ricfulop/fuzzy-null-cone-gravity` (`a3877c2a74acfb918fc71d9095581578be6c5df8`: `exploratory/wave42_inv1_instanton_safe_chiral_smg/lean/InstantonSafe.lean` 30 decls, 0 sorry, 0 axioms) to cross-verify SM48 anomaly equations and `INV-1` charges.
- **Honest Scope & Open Limits:**
  1. **No claim of full 4D quantum-gravity consistency:** Passing `W26-1R2` positivity bounds, 2-loop RGE stability, and species ceilings verifies necessary low-energy EFT consistency checks only; finite EFT models do not establish full nonperturbative 4D quantum gravity consistency.
  2. **Distinct regulators:** Paper I and Paper II use distinct nonlinear regulators that are never equated with one another or identified with a running momentum scale $k$.
  3. **IR-log dominance in `W26-1R2`:** Consistent with `W46-XFERMIONSCAT` (`bf6caf0a`), at $m_{\rm IR}/M = 10^{-6}$ the `W26-1R2` gravitational IR-log cushion contributes $\mathcal{O}(280)$ to the coupled margin; our 1-loop threshold shifts are strictly positive (`+0.83` to `+111.5`), strengthening rather than eating into admissibility, and the negative controls confirm that `W26-1R2` still sharply rejects wrong-sign $g_2$ and $5\times 5$ $c_{h\psi}$ wall violations.
  4. **Unification without assuming proton-decay gauge bosons:** Both `C1a-N1` and `C1a-N2` satisfy exact 2-loop gauge unification strictly above the Super-K $M_X$ floor even under a hypothetical gauge-GUT embedding, while `INV-1` itself requires no light proton-decay gauge bosons. Full flavor-model dynamics for the vector-like $2(Q+D)$ decays to SM fermions (which must occur before BBN via tiny mixings without destabilizing $\lambda_H$) remain an explicit model-building choice for downstream work.

---

## 6. Reproducibility & Verification Commands

Run from `exploratory/wave47_desert_complete_stability_unification_neutrinos/`:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
uv run --python 3.12 --no-project --isolated \
  --with numpy==2.3.3 --with scipy==1.16.2 --with matplotlib==3.10.6 \
  --with python-flint==0.9.0 --with pyparsing==3.2.3 \
  python -B -W error reproduce.py --check

OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
uv run --python 3.12 --no-project --isolated \
  --with numpy==2.3.3 --with scipy==1.16.2 --with matplotlib==3.10.6 \
  --with python-flint==0.9.0 --with pyparsing==3.2.3 --with pytest \
  python -B -m pytest -W error -q -p no:cacheprovider

python3 -B -W error verify_lean.py --check
python3 -B -W error hygiene.py --check
```
