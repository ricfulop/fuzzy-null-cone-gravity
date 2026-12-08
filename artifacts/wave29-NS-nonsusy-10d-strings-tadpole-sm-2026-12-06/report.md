# Wave 29 Track `W29-NS`: Non-SUSY 10D Strings — Tadpole Stabilization, 4D de Sitter Stability, Non-Perturbative Instabilities, & Chiral SM Audit

**Frozen Verdict:** **`SCOPED_OBSTRUCTION_NONSUSY_10D_STRINGS`**  
**Unified Weak-Coupling 4D dS 3-Gen SM Survivors:** `0` | **Link 4 Credit:** `OPEN` (fail-closed) | **Link-1 Baseline:** Audited Wave 25 `A5`/`A1c`/`A2d`/`A3g` (`w26_1_used = false`, `link1_full_pass_granted = false`, `fabricated_proxy_spectrum_used = false`) | **Compute Spend:** `$0` (`0` remote runs, 100% single-threaded local CPU).

---

## Executive Summary

We audited all three tachyon-free 10D non-supersymmetric string theories — the $SO(16)\times SO(16)$ heterotic string (Alvarez-Gaumé–Ginsparg–Moore–Vafa 1986), the Sugimoto $USp(32)$ brane-supersymmetry-breaking orientifold (`hep-th/9905159`), and the Sagnotti $0'B$ $U(32)$ orientifold (`hep-th/9509080`) — together with their 4D non-SUSY heterotic compactifications, Freund–Rubin flux vacua, Dudas–Mourad warped intervals, non-perturbative decay channels, Day-0 cosmological bounds, and audited Wave 25 Link-1 dispersive EFT constraints.

Across **every controlled weak-coupling ($g_s \ll 1$), large-volume ($R \gg \ell_s$) static construction** audited across Pillars 1–4, **zero viable 4D de Sitter 3-generation Standard Model vacua survive**:
1. **Universal 4D tadpole/Casimir dS obstruction (Pillar 1, Lean Thms 5–12):** Orientifolds ($USp(32)$, $0'B$) have strictly monotonic runaway $\partial_\phi V \ge \frac{3}{2} V_T > 0$ even when arbitrary-sign curvature and 4D Casimir energies are added. In $SO(16)\times SO(16)$ heterotic compactifications, classical flux+curvature extrema are strictly AdS ($V_{\rm ext} = -V_T < 0$, slope floor $c \ge \sqrt{50/19} = 1.622 > \sqrt{2/3}$); adding an arbitrary-sign 4D 1-loop Casimir energy ($e^{-16\sigma}$) can lift $V_{\rm ext} \ge 0$ only at the cost of a **universal radion tachyon** $V_{\sigma\sigma} = -20 V_T - 4 V_F - 128 V_{\rm ext} < 0$, forcing $\eta_V < -\frac{16}{3} = -5.3333$ everywhere. Two-term Banks–Zaks dilaton stabilization (`2412.01914`) is strictly AdS ($\eta_V = -12$ if dS is attempted); 3-term perturbative racetracks require Dine–Seiberg-violating $g_s \approx 0.68$ for $O(1)$ coefficients.
2. **All Freund–Rubin AdS vacua and Dudas–Mourad intervals fail stability or smoothness (Pillar 1 & 3):** $AdS_3\times S^7$ violates the BF bound at $\ell \in \{2,3,4\}$ ($m^2 L^2 = -4/3, -3/2, -4/3$) and nucleates super-extremal D1 branes ($\beta_1 = \sqrt{3/2}$); $AdS_7\times S^3$ fails BF at $\ell=1$ ($m^2 L^2 = -12 < -9$) and nucleates NS5 branes ($\beta_5 = \sqrt{5/3}$); $AdS_4\times S^3\times \tilde S^3$ (`2604.18692`) exits its BF-tachyonic band $[0.2139, 4.6741]$ only with inverse scale separation ($\tilde L/L_A \to \infty$) while NS5 nucleation ($\beta_{\max} > 1$ for all $\mu$, bounce action collapsing by $1.11\times 10^{-7}$ at $\xi=5$) drives fluxes back into the tachyonic band. Dudas–Mourad intervals (`hep-th/0004165`) possess finite 9D Planck mass but terminate on uncontrolled $\alpha'$ curvature ($y\to 0^+$) and strong-coupling ($y\to\infty$) singularities.
3. **Chiral 3-gen SM & $N_b=N_f$ escapes fail at 2 loops and moduli stabilization (Pillar 2):** While exact anomaly-free 3-generation SM / Pati–Salam spectra with $k_Y=5/3$ exist in $SO(16)\times SO(16)$ CY3 line bundles (`1507.06147`) and Scherk–Schwarz super no-scale heterotic orbifolds (`1502.03087`, `2206.09732`), generic 2-loop sunset diagrams (`1701.06629`) restore $\Lambda_2 \propto g_s^2/(16\pi^2)^2 R^{-4}$, overshooting $\Lambda_{\rm obs} = 10^{-120} M_P^4$ by **$\ge +56.66$ dex** at $M_{\rm SS}=1$ TeV (and $+108.66$ dex at $10^{16}$ GeV), while dilaton and geometric moduli remain unstabilized. Circle enhancements (`2307.13745`) have `0/107` local minima (`99` tachyonic, `8` unstable extrema); rigid asymmetric orbifolds (`2406.00185`) freeze geometric moduli but retain dilaton runaway ($|\nabla V|/V = 2\sqrt{2} = 2.828$) and lack a 3-gen SM.
4. **Non-perturbative decay and Day-0 bounds compound the obstruction (Pillar 3):** Witten Bubbles of Nothing destroy string-scale antiperiodic Scherk–Schwarz circles ($S_{\rm BoN} < 560$ for $M_{\rm SS} > 1.617\times 10^{17}$ GeV). Unstabilized light dilatons violate Eöt-Wash ($m_{\rm mod} \ge 5.112$ meV), MICROSCOPE (by $\sim 11.8$ orders), and BBN ($m_{\rm mod} \ge 30$ TeV). Thermalized hidden-sector bosons compensating the SM fermion excess ($n_F - n_B = 62$) give $\Delta N_{\rm eff} = 1.660$ ($9.76\times$ above $0.17$; max allowed thermal bosons $= 6$).
5. **Wave 25 Link-1 EFT admissibility does not grant Link 4 credit (Pillar 4):** All 4 weakly-coupled diagnostic EFT benchmarks (`B1`–`B4`) clear the merged Wave 25 `A5`/`A1c`/`A2d`/`A3g` bounds (with `6/6` live calibration controls and `X26-1-M1` subnormal guard verified), confirming that the obstruction is a **Link-3 UV/moduli-stabilization & 2-loop CC obstruction**, not a dispersive positivity failure. Because `unified_survivor_count = 0`, Link 4 remains fail-closed `OPEN`.

---

## Pillar 1: 10D Tadpoles, Freund–Rubin Vacua, Dudas–Mourad, and 4D $V_{\rm eff}$

### 10D Tachyon-Free Non-SUSY Strings (120-Digit `mpmath`)

| 10D String Theory | Gauge Group | $n_B$ / $n_F$ | $n_B - n_F$ | Tadpole Origin | Einstein $\gamma$ | Exact Coefficient / 1-Loop Integral |
|---|---|---:|---:|---|---:|---|
| Heterotic $SO(16)\times SO(16)$ | $SO(16)^2$ | $1984 / 4096$ | $-2112$ | 1-loop torus | $5/2$ | $I_{\rm raw}=725.9671763549$, $\Lambda_{10}(2\pi\alpha')^5 = 0.0370670179$, $\lambda_{\rm BRS}=0.7316736058$ |
| Sugimoto BSB (`hep-th/9905159`) | $USp(32)$ | $4288 / 4032$ | $+256$ | Disk + $\mathbb{R}P^2$ ($64\,T_{D9}$) | $3/2$ | $T\alpha' = 16/\pi^2 = 1.621139$ |
| Sagnotti $0'B$ (`hep-th/9509080`) | $U(32)$ | $8292 / 7936$ | $+356$ | Disk ($32\,T_{D9}$) | $3/2$ | $T\alpha' = 8/\pi^2 = 0.810569$ |

*Precision check:* $S$- and $T$-modular invariance of $Z_{SO(16)^2}$ holds to $3.58\times 10^{-121}$; $q$-series strip+arc integration (`I_strip = -400.0041615`, `I_arc = -325.9630148`) agrees with direct 2D $\theta/\eta$ quadrature to relative error $2.84\times 10^{-27}$. Our exact $\Lambda_{10}(2\pi\alpha')^5 = 0.0370670179$ reproduces AGMV (1986) `0.0371`; our exact $\lambda_{\rm BRS} = I_{\rm raw}/(4(2\pi)^3) = 0.7316736058$ corrects the $1.27\%$ truncated estimate `~0.741` in `2604.18692` Eq. (16).

### Sub-Audits 1a–1c Summary

| Sub-Audit | Background / Potential | Exact Quantitative Obstruction |
|---|---|---|
| **1a. Freund–Rubin** | $AdS_3\times S^7$ ($USp(32)$/$0'B$) | Non-scale-separated ($L/R = 1/\sqrt{6}$); BF violations at $\ell\in\{2,3,4\}$ ($m^2L^2 = -4/3, -3/2, -4/3 < -1$). |
| **1a. Freund–Rubin** | $AdS_7\times S^3$ ($SO(16)^2$) | Non-scale-separated ($L/R = \sqrt{12}$); exact $\ell=1$ mode $m^2L^2 = -12 < -9$ ($\mathbb{R}P^3$ removes $\ell=1$, NS5 decay persists). |
| **1a. Freund–Rubin** | $AdS_4\times S^3\times \tilde S^3$ (`2604.18692`) | Equal-flux $m_-^2/\Lambda = (7-\sqrt{61})/2 = -0.405125 < -3/8$; BF-tachyonic for $\mu \in [0.2139, 4.6741]$ ($\xi_{\rm crit}=1.8778$); inverse scale sep ($\tilde L/L_A\to\infty$) & NS5 decay at $\mu > 4.6741$. |
| **1b. Dudas–Mourad** | Warped 9D interval (`hep-th/0004165`) | Finite $L_{\rm int}$ ($\Gamma(1/4)/\sqrt{3}=2.0932$ orient.; $B(3/16,25/16)/2=2.3794$ het.) and $M_{P,9}^7$ ($\Gamma(4/9)/2=0.9964$; $9/8=1.125$), but $\alpha'$ curvature singularity at $y\to 0^+$ AND $g_s\to\infty$ at $y\to\infty$ ($g_s(5)=4.06\times 10^8$ orient., $4.74\times 10^4$ het.), plus spinor obstruction above 6D (`2107.04064`). |
| **1c. 4D $V_{\rm eff}(\phi,\sigma)$** | Orientifolds ($USp(32)$/$0'B$) | $\partial_\phi V \ge \frac{3}{2}V_T > 0$ everywhere $\implies$ 0 extrema (pure tadpole slope $\sqrt{6}=2.449 > \sqrt{2/3}$). |
| **1c. 4D $V_{\rm eff}(\phi,\sigma)$** | Heterotic classical ($V_{\rm Cas}=0$) | $V_{\rm ext} = -V_T < 0$ (strictly AdS); exact canonical slope floor $c \ge \sqrt{50/19} = 1.6222 > \sqrt{2/3}$ on $V>0$. |
| **1c. 4D $V_{\rm eff}(\phi,\sigma)$** | Heterotic + arbitrary 4D Casimir | $V_{\rm ext} = -V_T - V_{\rm Cas}$, $V_{\sigma\sigma} = -20 V_T - 4 V_F - 128 V_{\rm ext} < 0 \implies \eta_V < -16/3$ (max on 24-pt grid: `-5.33417`; $\det H < 0$ for $V_F=0$). |
| **1c. 4D $V_{\rm eff}(\phi_4)$** | Banks–Zaks 1v2-loop (`2412.01914`) | $V_{\hat\phi\hat\phi} = -12 V_{\rm ext} \implies$ strictly AdS minima only ($\eta_V = -12$ if dS attempted). |
| **1c. 4D $V_{\rm eff}(\phi_4)$** | 3-term perturbative racetrack | dS minimum only in $L_1 L_3/L_2^2 \in (1/4, 9/32)$, giving $g_s \approx 0.68$ for $O(1)$ coefficients (Dine–Seiberg breakdown). |

![Freund-Rubin BF Instabilities and Universal 4D Casimir+Flux dS Tachyon Ceiling](figures/fig1_nonsusy_10d_tadpole_and_ds_obstruction.png)

---

## Pillar 2: Chiral 3-Generation Standard Model & $N_b = N_f$ 2-Loop CC Audit

Exact SM anomaly cancellation holds identically per generation ($\mathrm{Tr}\,Y = \mathrm{Tr}\,Y^3 = \mathrm{Tr}\,T_{SU(3)}^2 Y = \mathrm{Tr}\,T_{SU(2)}^2 Y = 0$, $4$ $SU(2)$ doublets), with canonical hypercharge normalization $k_Y = 5/3$ ($\sin^2\theta_W^{\rm GUT}=3/8$) and minimal massless fermion excess $n_F - n_B = 90 - 28 = 62$ ($68$ with $\nu_R$). The Scherk–Schwarz 1-loop Bessel-$K_{5/2}$ sum matches the exact massless coefficient $\frac{93\zeta(5)}{1024\pi^6} = 9.79563\times 10^{-5}$ to $1.23\times 10^{-13}$.

| Family | Sources | 3-Gen SM & $k_Y=5/3$ | $N_b=N_f$ 1-Loop | 2-Loop CC vs $\Lambda_{\rm obs}$ | Stabilized Weak 4D dS | Primary Obstruction |
|---|---|---:|---:|---:|---:|---|
| **F1:** CY3 $SO(16)^2$ line bundles | `1507.06147`, `1407.6362` | Yes | No | Fail ($>100$ dex) | **0** | Unsuppressed 10D tadpole runaway; 0 moduli stabilized; $O(10^{28})$ Higgs tuning. |
| **F2:** Scherk–Schwarz super no-scale | `1502.03087`, `1701.06629`, `2206.09732` | Yes | Yes | Fail ($\ge +56.7$ dex) | **0** | 2-loop sunset restores $\Lambda_2 \sim g_s^2/(16\pi^2)^2 R^{-4}$; dilaton/volume runaway or Hagedorn tachyon at $R_H = \sqrt{2\alpha'}$. |
| **F3:** Free-fermionic $D$-term / BZ | `2011.04113`, `2306.16878`, `2412.01914` | Yes | Yes | Fail (AdS or runaway) | **0** | $D$-term uplifts fixed-moduli sign only; dilaton runs away, or BZ yields strictly $AdS_4$ ($\Lambda/M_P^4 \sim -1.3\times 10^{-13}$) with $>20$ unfixed moduli. |
| **F4:** $SO(16)^2$ circle enhancements | `2307.13745` | No | No | Fail | **0** | `99/107` maximal points tree-tachyonic; `8/8` tachyon-free points unstable (`1` max, `3` saddles, `4` tachyon boundary, `0` minima). |
| **F5:** Rigid asymmetric orbifolds | `2406.00185` | No | No | Fail | **0** | Geometric moduli frozen, but no 3-gen SM; dilaton runs away ($|\nabla V|/V = 2\sqrt{2} = 2.828$); charged scalars generically 1-loop tachyonic. |

*2-loop CC vs Higgs hierarchy scan (`R M_s = 100`, $g_s=0.5$):* Even when $N_b^0 = N_f^0$ suppresses $\log_{10}(|\Lambda_1|/M_P^4)$ to $-328.7$ (at $M_{\rm SS}=1$ TeV) or $-284.7$ ($10^{14}$ GeV), generic 2-loop diagrams restore $\log_{10}(|\Lambda_2|/M_P^4) = -63.34$ ($+56.66$ dex above $\Lambda_{\rm obs}$) at $1$ TeV and $-11.34$ ($+108.66$ dex) at $10^{16}$ GeV, on top of electroweak ($-65.55$) and QCD ($-76.34$) condensates and Higgs fine-tuning up to $10^{25.3}$ at $10^{16}$ GeV.

---

## Pillar 3: Non-Perturbative Instabilities & Day-0 Cosmological Bounds

| Channel / Observable | Quantitative Result | Threshold / Implication |
|---|---|---|
| **Witten Bubble of Nothing** (antiperiodic SS $S^1$) | $S_{\rm BoN} = \pi^2(M_P R)^2$; $S_{\rm BoN}=554.73$ at $M_P R = 7.5326$ ($M_{\rm SS}=1.617\times 10^{17}$ GeV) | Instant decay ($\Gamma/H_0^4 \gg 1$) for string-scale radii ($S_{\rm BoN}=58.5$ at $M_{\rm SS}=5\times 10^{17}$ GeV); periodic spin structures also admit cobordism BoN (`2005.06494`). |
| **D1 Nucleation** ($AdS_3\times S^7$) | $\beta_1 = \sqrt{3/2} = 1.2247 > 1$, $B_{\rm dim}(p=1) = 0.403822$, $S_B \sim n^{1/2}$ | Super-extremal WGC decay drives flux down toward strong coupling. |
| **NS5 Nucleation** ($AdS_7\times S^3$ & $AdS_4\times S^3\times \tilde S^3$) | $\beta_5 = \sqrt{5/3} = 1.2910 > 1$, $B_{\rm dim}(p=5)=0.247393$; $AdS_4$: $B_{\rm dim}(p=2,\text{eq})=0.275749$, collapses by $1.11\times 10^{-7}$ at $\xi=5$ | Persists even on $\mathbb{R}P^3$; in $AdS_4\times S^3\times \tilde S^3$ drives $\mu$ back into BF-tachyonic band $[0.214, 4.674]$. (Also caught factor-of-2 misprint in `2604.18692` Eq. 281.) |
| **Fifth Force & MICROSCOPE EP** | Eöt-Wash $\lambda \le 38.6\,\mu\text{m} \implies m_{\rm mod} \ge 5.112$ meV; MICROSCOPE $\eta_{\rm EP}<1.5\times 10^{-15}$ | Unstabilized/light dilaton excluded by $\sim 11.8$ orders of magnitude. |
| **Cosmological Moduli Problem (BBN)** | $T_{\rm RH}(m_{\rm mod}=30\text{ TeV}) = 0.90$ MeV $< 4$ MeV ($c_\phi=1$) | Requires stabilized $m_{\rm mod} \gtrsim 30\text{–}100$ TeV. |
| **Dark Radiation ($\Delta N_{\rm eff}$)** | $0.026772$ per thermal hidden boson ($T_{\rm dec}>m_t$); $g_{*,\rm hid}=62 \implies \Delta N_{\rm eff}=1.660$ ($68 \implies 1.821$) | Exceeds $0.17$ by $9.76\times$ (max allowed thermal hidden bosons $= 6$; Lean Thm 20). |
| **Dim-6 Proton Decay** | Super-K $\tau_p > 2.4\times 10^{34}$ yr ($\alpha_{\rm GUT}=0.04$) $\implies M_X \ge 6.05\times 10^{15}$ GeV | Rules out low-scale $M_s \ll 10^{15}$ GeV GUT-like completions unless baryon number is gauged/protected. |

![1-Loop vs 2-Loop CC Restoration, Witten BoN Wall, and Day-0 Dark Radiation vs Wave 25 Link-1](figures/fig2_chiral_sm_2loop_cc_and_day0_obstructions.png)

---

## Pillar 4: Audited Wave 25 Link-1 Baseline (`X26-1` Containment) & Link 4

Refuted `W26-1` (`ab0ae252`) is quarantined and completely unused (`w26_1_used = false`). All Link-1 checks pin the live SHA-256 digests of the merged Wave 25 artifacts on `1dcaa9a6`:
- **`A5`** (`d81a35c9...`): common $c_1 = 2801/100$, global status `LINK1-CONDITIONAL` (`link1_full_pass_granted = false`).
- **`A1c`** (`1dbeaafe...`): pure-$g_2$ $c_1 = 3243/125$, linear-$\beta$ $c_1 = 18909/1000$, full RN-WGC $c_1 = 19191/250$.
- **`A2d`** (`dcc37b5b...`): $hh$ flat-space $b_{\max}=6444$ at $m_{\rm IR}/M=10^{-6}$.
- **`A3g`** (`eeb8c9ba...`): $h\psi$ all-spin $b_{\max}=16811$ at $m_{\rm IR}/M=10^{-6}$.

All `6/6` live calibration controls and the `X26-1-M1` subnormal guard ($\epsilon = 5\times 10^{-324}$) pass. All `4/4` diagnostic weakly-coupled EFT benchmarks (`B1` $SO(16)^2$ CY3 SM, `B2` Sugimoto $USp(32)$, `B3` Sagnotti $0'B$, `B4` super no-scale Pati–Salam) satisfy the Wave 25 Link-1 inequalities with minimum margin $\ge 9.998$, demonstrating that weak-coupling non-SUSY string EFTs are not ruled out by dispersive positivity; rather, `unified_survivor_count = 0` because **none** clears Link 3 (stabilized weak-coupling 4D dS 3-gen SM vacuum). Accordingly, `link4_credit = "OPEN"` fail-closed.

---

## Verification, Formal Certificate, and Honest Scope Boundaries

- **Pure-`Init` Lean 4.36.0 Certificate (`lean/Wave29TrackNS.lean`):** `22` theorems (`15` zero-axiom, `7` `[propext, Quot.sound]`), `0` external imports, `0` `Classical.choice`, `0` `native_decide`, `0` `sorry`, `0` warnings, and `10/10` live failing kernel mutations rejected (`exit_code = 1`).
- **Independent Cross-Check (`crosscheck_independent.py`):** `numpy`/`scipy`/`Fraction` confirms `AdS3xS7` eigenvalues ($\le 2.13\times 10^{-14}$), `AdS4xS3xS3` $\mu_{\rm crit}$ ($9.50\times 10^{-16}$), Dudas–Mourad integrals ($1.97\times 10^{-16}$), 4D Casimir rational identities (exact), Bessel-$K_{5/2}$ ($0.0$), bounce integrals ($1.23\times 10^{-15}$), and $\Delta N_{\rm eff}$ ($0.0$).
- **Frozen Task-0 Gate & Tamper Battery:** Exact SHA-256 identity preserved on all 4 Task-0 files (`767d7a2d`); `12/12` leaf-tamper controls cleanly flip verdict to `HOLD_EXACT_OPEN_GAP`.
- **Honest Scope Boundaries (Why `SCOPED_OBSTRUCTION` and Not Universal Impossibility):** This obstruction rigorously closes **controlled weak-coupling ($g_s \ll 1$), large-volume ($R \gg \ell_s$), static 4D dS 3-gen SM vacua** of the three tachyon-free 10D non-SUSY strings. Four regimes lie explicitly outside this obstruction theorem and remain open theoretical targets: (i) strongly coupled non-perturbative regimes ($g_s \gtrsim 1$, e.g., $SO(16)^2$/orientifold dualities or 2-loop+ non-perturbative balancing); (ii) finely tuned $\ge 3$-loop racetracks with simultaneous hierarchical suppression of both 1-loop and 2-loop potentials and exact Abel–Stewart (`1701.06629`) 2-loop cancellations in a 3-gen SM; (iii) time-dependent cosmological backgrounds (climbing scalars / thawing quintessence, `1711.11494`, `2509.24703`); and (iv) non-static braneworld / AdS$_5$ dark-bubble cosmologies.

### Exact Reproduction Commands
```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1
nice -n 19 python3 exploratory/wave29_NS_nonsusy_10d_strings_tadpole_sm/reproduce.py --all
nice -n 19 python3 exploratory/wave29_NS_nonsusy_10d_strings_tadpole_sm/reproduce.py --check
nice -n 19 pytest -p no:cacheprovider -W error -v exploratory/wave29_NS_nonsusy_10d_strings_tadpole_sm
```
