# Wave 37 Track W37-B — Lorentzian Form-Factor ASQG & Nonlocal Gravity + 48-Weyl Standard Model

**Frozen Verdict:** `SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG`  
**Baseline Commit:** `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` (`origin/main`)  
**Task-0 Freeze Commit:** `b172c9d87cab55c1391618e1a919ec450b24715c` (`0`-byte diff on all `4/4` frozen gate files)  
**Branch:** `research/wave37-B-lorentzian-form-factor-asqg-nonlocal-gravity-sm-2026-12-07`  
**Compute & Spend:** Single-threaded local CPU only; strictly `` `$0` `` remote cloud spend, `0` tracked cloud runs.

---

## Executive Summary

Earlier waves established three sharp boundaries: `W31-AB` closed *local* unimodular $f(R)$ and local quadratic gravity via the universal Yukawa ceiling $f_y \le -551G/(640\pi) < 0$; `W35-C2` showed that the anomaly-free `48`-Weyl Standard Model ($N_S=4, N_W=48\equiv N_D=24, N_V=12, c_{\rm Weyl}=73/30, \mathrm{str}[a_0]=-68$) requires an independent UV-complete gravitational host; and `W36-C` proved that at $M_{\rm UV} \sim M_P$ (`arXiv:2410.21499`), crossing symmetry does not force a sub-Planckian string tower. Meanwhile, June 2026 papers (`arXiv:2606.18343`, `arXiv:2606.19321`, `arXiv:2606.13098`) reported ghost-free, pole-free, positive Källén–Lehmann Lorentzian graviton spectral functions in pure Asymptotically Safe Quantum Gravity (ASQG).

Track `W37-B` performs an independent 80-digit reproduction of those Lorentzian form-factor ASQG results and subjects both **Lorentzian Form-Factor ASQG** and **Nonlocal Infinite-Derivative Gravity (IDG)** to the coupled `48`-Weyl Standard Model crucible across four audited pillars:

1. **Pillar 1 — Lorentzian Form-Factor ASQG + `48`-Weyl SM (Sharp Nuanced Split, Overall Scoped Obstruction):**
   - We reproduce Knorr (`2606.18343v1` Eqs. C5–C10, D1–D3, A4–A6) and Assant–Litim–Reichert (`2606.19321v1` §§IV–VI, Apps. B–C) to 44–81 significant digits (documenting two typographical sign/factor discrepancies in `2606.19321v1` Eqs. B4 and B6 relative to their own exact Eqs. B8–B9, plus the exact Oehme–Zimmermann superconvergence sign identity in Knorr's spin-0 sector).
   - **Genuine Positive Result (2-point ALR harmonic gauge):** Coupling the exact Callan–Symanzik `48`-Weyl SM cut ($\pi A_{\rm TT}^{\rm SM48} = 73/30$, boosting the IR continuum $3.39\times$ from $61/60$ to $69/20$) together with fluctuation-fRG matter backreaction (`1510.07018`, `1710.04669`, `1311.2898`) shifts the Coupled (ii) fixed point from $(g_*, \mu_{\rm TT}^*, \eta_{\rm TT}^*, \eta_0^*) = (0.596, -0.471, +1.184, -0.943)$ to $(0.1142, -0.5701, +0.4155, -0.2721)$, pulling $\eta_{\rm TT}^*$ safely below the exact UV ghost-dominance threshold $\eta_{\rm TT}^{\rm crit} = 10/11$. In harmonic gauge $(\alpha,\beta)=(1,1)$, $\rho_{\rm TT}^{\rm SM48}(\omega) > 0$ everywhere ($\min \rho_{\rm TT} = 6.39\times 10^{-10} > 0$) and satisfies the Herglotz–Nevanlinna upper-half-plane pole-freedom theorem ($\min \mathrm{Im}[\Gamma_{\rm TT}^{(2)}(z)/z] = 6.33\times 10^{-4} > 0$).
   - **Scoped Obstructions Blocking a Complete Unitary 4D Host:** (i) Knorr's `2606.18343` propagator is strictly non-normalisable ($\int \lambda\rho_2\,d\lambda = \infty$ for every $\eta_{2*}(0)>0$), its pole absence is tautological ($Z_2 = e^{\ln Z_2}\neq 0$ for finite $\ln Z_2$), and adding the `48`-Weyl SM ($\Delta\hat\eta_h^{\rm DEP} = 16/(3\pi)$) drives Knorr's exact Sokhotski–Plemelj phase $\Phi_2(\infty) = \frac{\pi}{2}\eta_{2*}(0)$ across $\pi$ (flipping $\rho_2 < 0$) for $g_* > 0.7635$ ($\beta=1$) or $g_* > 0.9792$ ($\beta=-1$); (ii) 2-point $\rho_{\rm TT}$ is gauge-dependent (not a physical S-matrix observable), while scalar $\rho_0$ and Glaviano (`2606.13098`) background $\rho_{\bar g}$ have negative spectral weight / zero Oehme–Zimmermann integral; (iii) Eckert–Knorr (`2610.29717`) find $O(1)$ non-minimal 3-point form factors with $10\times$ gauge variation between Landau–deWitt and harmonic gauges and leading-order breakdown at $p \gtrsim M_P$; and (iv) Knorr–Platania (`2405.08860`) report Planck-suppressed EFT positivity and WGC violations in AS photon-graviton landscapes.

2. **Pillar 2 — Nonlocal IDG (`2405.14056`, `2605.01413`) + `48`-Weyl SM (Hard Scoped Obstruction):**
   - Under 1-loop `48`-Weyl SM dressing ($\alpha_{\rm SM} = 73/(240\pi^2 M_P^2)$), **all 16/16 tested `(family, M_NL)` combinations** across Exponential ($n=1,2$) and asymptotically polynomial Kuz'min/Tomboulis ($n=1,2$) entire form factors develop physical-sheet complex-conjugate spin-2 poles (residuals $< 1.5\times 10^{-76}$; e.g., Kuz'min $n=2$ at $M_{\rm NL}=M_P$: $z/M_P^2 = -0.02157 \pm 1.29453i$, $|p| = 1.1379 M_P$; at $M_{\rm NL}=0.1 M_P$: $|p| = 0.1294 M_P$).
   - Zhao–Modesto–Bambi (`2605.01413v2`) exact acausal Gödel-type vacuum solutions with macroscopic closed timelike curves ($r > r_c = 1/\omega$) are reproduced to vacuum field-equation residual $7.49\times 10^{-78}$ for every nonlocal scale above the exact threshold $\Lambda_* > \frac{3}{4} M_P$ ($\lambda < 8/9$).
   - Outside the conical convergence domain $\Theta = \pi/(2n)$ (`2405.14056`), Exponential ($n=1,2$) grows exponentially and Kuz'min ($n=2$) grows **double-exponentially** ($\log_{10}|\mathcal{M}| \approx 2.59\times 10^5$ at $|s|/M_{\rm NL}^2 = 4$), violating Phragmén–Lindelöf / Froissart–Martin polynomial boundedness required by `A5`/`A1c`/`W36-C`/`2410.21499` twice-subtracted dispersion relations (also blocking `2306.09416` non-minimal nonlocal matter).
   - Shapiro positivity (`1803.08748`) holds only for GR-equivalent tree actions $R + G\gamma R + O(R^4)$, which saturate $J=2$ partial-wave tree unitarity with the `48`-Weyl SM at $E_{\rm CM}^{(48)} = \sqrt{15/73}\,M_{\rm Pl} = 0.4533\,M_{\rm Pl} = 5.534\times 10^{18}\,\mathrm{GeV}$ ($N_{\rm HW}^{(48)} = 292/3$).

3. **Pillar 3 — Nonlocal $f_y$ Functional Obstruction & Cosmological Constant Vise (Hard Scoped Obstruction):**
   - Extending `W31-AB`'s local ceiling $f_y \le -551G/(640\pi)$ to momentum-dependent form factors via exact integration by parts of the Litim-regulated minimal-vertex threshold integrals (`1907.11173` App. C), we prove:
     - **Spin-0 Universal Theorem:** $-f_y^{(0)}[Z_0] = \frac{G}{160\pi}\left[\frac{2}{Z_0(1)} + \frac{48}{Z_0(1)^2}\int_0^1 x^2 Z_0(x)\,dx\right] > 0$ strictly for **every** positive $Z_0(x) > 0$ on $[0,1]$.
     - **Spin-2 Monotone & Power-Law Unified Theorem:** $-f_y^{(\rm TT)}[Z_{\rm TT}] > 0$ for **every** non-decreasing positive $Z_{\rm TT}$ (exponential IDG, Kuz'min, Glaviano, ALR Eq. 79), and for power-law $Z_{\rm TT}(x) = x^{-\eta/2}$ (with $Z_0=1$), $-f_y(\eta)/G = \frac{504 - 234\eta}{160\pi(6-\eta)}$ flips positive only at $\eta > 28/13 = 2.1538 > 2$ — strictly inside the forbidden regime where Knorr's $\Phi_2(\infty) = \frac{\pi}{2}\eta$ crosses $\pi$ ($\rho_2 < 0$) and fRG regulator positivity ($\eta < 2$) breaks. IDG UV decoupling sends $f_g, f_y, f_\lambda \to 0$, leaving the SM $U(1)_Y$ Landau pole at $10^{41.6}\,\mathrm{GeV}$ uncured. Conditional Euclidean NLO non-minimal escapes (`2510.09572`) require Diff-invariant $\lambda_* = +0.23$ and $O(1)$ gauge-sensitive non-minimal vertices (`2610.29717`) and do not resolve the cosmological constant vise.
   - **Cosmological Constant Vise:** Against `W35-C2`'s $\mathrm{str}[a_0]^{(48)} = -68$ (`-66` with graviton) and EW (`+54.67` dex) / QCD (`+43.80` dex) latent heat, Moffat's nonlocal suppression (`1407.2086`) fails doubly because $E(p_G=0) = 1$ gives `0.00` dex IR/classical phase-transition suppression and $\Lambda_G < 1\,\mathrm{MeV}$ ($\ell_G > 197.33\,\mathrm{fm}$) breaches the MICROSCOPE WEP bound ($|\eta_{\rm WEP}| < 1.5\times 10^{-15}$) by $> 8$–$14$ orders of magnitude; meanwhile AS UV fixed points (`1311.2898` $\tilde\Lambda_*^{(48)} = -11/6, \tilde G_*^{(48)} = 2\pi/7$; ALR $\theta_\Lambda \in [1.62, 3.60]$) treat $\Lambda$ as a UV-relevant direction requiring $\ge 54.67$–$120.46$ digits of fine-tuning (and ALR enforces $\Lambda_{\rm IR}=0$ as an input boundary condition).

4. **Pillar 4 — Audited Wave 25 Link-1 Floor, Cross-Check & Pure-`Init` Lean 4.36.0 Certificate:**
   - All `5/5` pinned Wave 25 files on `1dcaa9a6` pass live SHA-256 verification and `18/18` exact `Fraction` assertions.
   - AST-verified zero-local-import `crosscheck_independent.py` passes `18/18` checks.
   - Pure-`Init` Lean `4.36.0` certificate (`0` external imports, `0` `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`, `0` warnings) proves `15` exact theorems and rejects `12/12` live adversarial mutations.

---

## Governance & Provenance Ledger

| Governance Field | Value | Verification Status |
|---|---|---|
| `baseline_commit` (`origin/main`) | `1dcaa9a66d27dddeccf051bb9dc58b0efc1e0bbb` | Verified |
| `task0_freeze_commit` | `b172c9d87cab55c1391618e1a919ec450b24715c` | `0`-byte diff (`4/4` SHA-256 parity) |
| Quarantined commits (`c3c4dca4`, `a0a5f688`, `417c8bef`) | `git merge-base --is-ancestor` exit code `1` (`3/3`) | Verified at Task-0 and final `HEAD` |
| `link1_global_verdict` | `LINK1-CONDITIONAL` | Preserved |
| `link1_full_pass` / `link3_full_pass` / `link4_day0_pass` | `false` / `false` / `false` | Preserved |
| `gate5_credit` / `fabricated_proxy_spectrum_used` | `"OPEN"` / `false` | Preserved |
| Remote cloud spend / tracked cloud runs | `` `$0` `` / `0` | Single-threaded local CPU only |
| Paper I vs Paper II nonlinear regulators | Kept strictly distinct | Preserved |
| Refuted `W26-1` (`ab0ae252`) citation count | `0` | Excluded |

---

## Pillar 1: Lorentzian Form-Factor ASQG & `48`-Weyl SM Spectral Crucible

### 1A. Independent 80-Digit Reproduction of Knorr (`2606.18343v1`)

From Knorr Eq. (C4) and Eqs. (A4)–(A5), the timelike analytic continuation $X = -s - i\epsilon$ ($s = G_N \lambda^2 / g_* > 0$) yields the exact Sokhotski–Plemelj phase theorem:
$$\Phi_2(\lambda) \equiv \mathrm{Im}\,\ln Z_2(-s - i\epsilon) = \frac{\pi g_*}{2}\left[\hat\eta_2(0, \beta) - \hat\eta_2(s, \beta)\right], \qquad \hat\eta_2(0, \beta) = \frac{-12\tilde\beta^2 + 192\tilde\beta - 41}{48\pi}, \quad \tilde\beta = \frac{2}{3-\beta}.$$
Exact algebraic cancellation of the $\tilde\beta^3$ and $\tilde\beta^4$ terms gives $\hat\eta_2(0, -1) = \frac{13}{12\pi} = 0.344836$ and $\hat\eta_2(0, 1) = \frac{139}{48\pi} = 0.921772$. Evaluating the full 7-basis closed form Eqs. (C5)–(C10) at 80-digit precision confirms:

| Benchmark (`2606.18343v1`) | Exact Analytic Value | Computed (80-digit) | Discrepancy |
|---|---|---|---|
| $A_h(\beta=1)$ (Eq. 8, D2b) | $7/(20\pi) = 0.11140846016$ | `0.11140846016432673` | `< 1e-80` |
| $A_h(\beta=-1)$ (Eq. D2b) | $29/(240\pi) = 0.03846244458$ | `0.03846244458054137` | `< 1e-80` |
| $C_h(\beta=1, g_*=\frac{570\pi}{833})$ (Eq. 9) | `0.2947` (published) | `0.29470347606484143` | `3.5e-6` |
| IR gauge-positivity roots (Eq. 10) | $(-2.19, 1.72)\cup(1.98, 3)$ | `-2.1921, 1.7231, 1.9764` | Exact match |
| Sokhotski–Plemelj $\Phi_2$ vs Eqs. C5–C9 | Identity | `max rel_err = 4.78e-44` | Limited only by $\epsilon=10^{-45}$ |
| Small-$X$ expansion $Z_2$ & $Z_0$ (Eqs. D1–D3, $X=10^{-6}$) | $O(X)$ | `2.19e-7` ($Z_2$), `5.26e-7` ($Z_0$) | Exact $O(X)$ |

**Spin-0 Superconvergence Note:** Because $Z_0(X) \to +\infty$ as $X \to +\infty$ ($\ln Z_0(15) = +0.880 > 0$), $p^2 G_0(p^2) \to 0$ obeys Oehme–Zimmermann superconvergence $\int_0^\infty \frac{d\lambda}{\pi}\lambda\rho_0(\lambda) = 0$. Consequently, the massless pole and the continuum **must** carry opposite signs: in Eq. (C2) / ALR convention ($G_0 = +G_N/(p^2 Z_0)$, pole residue $+1$), the continuum is strictly negative (matching Knorr Fig. 4 and ALR $f_0 < 0$); in Eq. (2)'s conformal-sign convention ($G_0 = -G_N/(p^2 Z_0)$, pole residue $-1$), the continuum is positive so $-1 + 1 = 0$.

**Three Obstructions in Knorr's Construction Under the `48`-Weyl SM:**
1. **Strict non-normalisability:** $G_2(p^2) \sim p^{-2+\eta_{2*}(0)} \implies \int^\infty \lambda\rho_2(\lambda)\,d\lambda = \infty$ for every $\eta_{2*}(0) > 0$.
2. **Tautological pole absence:** Writing $Z_2 = \exp(\ln Z_2)$ precludes zeros whenever $\ln Z_2$ is finite, whereas finite-cutoff flows ($k>0$) retain infinitely many regulator-artefact poles.
3. **Exact phase-wrapping wall $\eta_{2*}(0) = 2$:** Since $\rho_2(\lambda) \propto \sin\Phi_2(\lambda)$ and $\Phi_2(\infty) = \frac{\pi}{2}\eta_{2*}(0)$, any coupling with $g_* \hat\eta_2(0) > 2$ drives $\Phi_2 > \pi$ and flips $\rho_2(\lambda) < 0$. Adding the `48`-Weyl SM anomalous dimension shift $\Delta\hat\eta_h^{\rm DEP} = \frac{16}{3\pi} \approx 1.6977$ (`1311.2898` Eq. 27) drops the wrapping threshold to **$g_*^{\rm wrap} = 0.7635$ ($\beta=1$)** and **$0.9792$ ($\beta=-1$)** — so at $g_* = 1.0$, $\Phi_2(\infty)/\pi = 1.3097 > 1$ ($\beta=1$) and $1.0212 > 1$ ($\beta=-1$), violating spin-2 spectral positivity.

### 1B & 1C. Assant–Litim–Reichert (`2606.19321v1`) Coupled Flow & `48`-Weyl SM Crucible

We independently reproduce all five pure-gravity fixed-point systems of `2606.19321v1` to every published digit, documenting two typographical discrepancies in `2606.19321v1` Appendix B:
- **Eq. (B4) typo:** The printed constant $-(\sqrt{3}\pi+147)/(54\pi)$ disagrees with ALR's own exact Eq. (B8) sum at $\eta_0=\eta_{\rm TT}$, which yields $+(5\sqrt{3}\pi+147)/(54\pi)$ and reproduces Eq. (34) to all published digits.
- **Eq. (B6) typo:** The ghost term carries the inverted overall sign relative to Eqs. (35) and (68); correcting its sign reproduces Eqs. (35) and (68) identically.

We also prove analytically:
- **Exact IR cancellation (harmonic gauge $\alpha=\beta=1$):** $\pi A_{\rm TT}^{\rm pure}(1,1) = \frac{71}{60}\text{ (3-pt)} - \frac{10}{60}\text{ (ghost)} = \frac{61}{60}$, boosted by the `48`-Weyl SM Callan–Symanzik matter cut $\pi A_{\rm TT}^{\rm SM48} = c_{\rm Weyl} = \frac{73}{30}$ to **$\pi A_{\rm TT}^{\rm total} = \frac{69}{20} = 3.45$** ($3.393\times$ boost).
- **Exact UV ghost-dominance threshold:** In $\rho_{\rm TT}(\omega\to\infty)$, the graviton-minus-ghost coefficient $11(2-\eta_{\rm TT}^*) - 12 > 0 \iff \eta_{\rm TT}^* < \frac{10}{11} \approx 0.9091$, explaining why Decoupled TT ($\eta_{\rm TT}^* = 1.028 > 10/11$) flips negative in the UV ($\min \rho_{\rm TT} = -1.266\times 10^{-10}$, matching ALR Fig. 5).

| System (`2606.19321v1` + `48`-Weyl SM) | $g_*$ | $\mu_{\rm TT}^*$ | $\eta_{\rm TT}^*$ | $\pi A_{\rm TT}^{\rm IR}$ | $\min \rho_{\rm TT}^{\rm norm}$ | Strictly Positive? | $Z_{\rm IR}^{\rm TT}$ (unit sum) |
|---|---|---|---|---|---|---|---|
| Decoupled TT (pure) | `1.2170` | `-0.3708` | `1.0284` (`>10/11`) | `61/60` (`1.0167`) | `-1.266e-10` | **No** (UV dip) | `1.9068` |
| Coupled (i) (pure) | `0.6100` | `-0.2293` | `0.6977` | `61/60` (`1.0167`) | `+7.478e-10` | **Yes** | `1.9469` |
| Coupled (ii) (pure) | `0.5957` | `-0.4713` | `1.1836` | `61/60` (`1.0167`) | `+2.167e-09` | **Yes** | `1.6564` |
| Coupled (iii) On-Shell (pure) | `380*pi/1017 = 1.1738` | `0` | `0` | `61/60` (`1.0167`) | `+2.683e-10` | **Yes** | `1.9897` |
| **Coupled (ii) + `48`-Weyl SM** | **`0.1142`** | **`-0.5701`** | **`0.4155` (`<10/11`)** | **`69/20` (`3.4500`)** | **`+6.394e-10`** | **Yes (harmonic)** | **`2.0639`** |
| **On-Shell (iii) + `48`-Weyl SM** | **`0.3919`** | **`0`** | **`0`** | **`69/20` (`3.4500`)** | **`+2.344e-10`** | **Yes (harmonic)** | **`1.9904`** |

**Honest Interpretation:** At the 2-point harmonic-gauge level, coupling the `48`-Weyl SM to ALR's flow *improves* spin-2 spectral positivity ($\eta_{\rm TT}^*$ drops from $1.184$ to $0.4155 < 10/11$, and $\min_{\mathrm{Im}\,z>0} \mathrm{Im}[\Gamma_{\rm TT}^{(2)}(z)/z] = +6.33\times 10^{-4} > 0$ certifies absence of UHP/physical-sheet poles by the Herglotz–Nevanlinna theorem). Yet this does **not** establish a unitary 4D quantum-gravity host: $\rho_{\rm TT}$ is gauge-dependent (unphysical), the scalar and background (`2606.13098`, `2102.02217` $\rho_{\bar g}^{\rm cont}(0) = -111/190$) spectral functions violate positivity, non-minimal 3-point vertices (`2610.29717`) are $O(1)$ equally large with $10\times$ Landau–deWitt vs harmonic gauge spread and break down at $p\gtrsim M_P$, and AS photon-graviton EFT landscapes (`2405.08860`) exhibit Planck-suppressed positivity and WGC breaches.

![Figure 1: Pillar 1 ALR spectral functions and Knorr phase-wrapping wall](figures/fig1_pillar1_asqg_sm48_spectral_and_phase.png)

---

## Pillar 2: Nonlocal Infinite-Derivative Gravity (`2405.14056`, `2605.01413`) + `48`-Weyl SM

### 2A. 1-Loop `48`-Weyl SM Physical-Sheet Complex Spin-2 Pole Re-Emergence

Dressing the tree-level ghost-free spin-2 inverse propagator $p_E^2 \exp(H(p_E^2/M_{\rm NL}^2))$ with the universal 1-loop `48`-Weyl SM Weyl self-energy $\alpha_{\rm SM} = \frac{c_{\rm Weyl}}{8\pi^2 M_P^2} = \frac{73}{240\pi^2 M_P^2} = 0.030819/M_P^2$ yields $D_2^{-1}(z)/z = \exp(H(z/M_{\rm NL}^2)) + \alpha_{\rm SM} z \ln(z/M_{\rm NL}^2) = 0$. All **16/16** tested `(family, M_NL)` combinations develop complex-conjugate physical-sheet poles ($\mathrm{Im}\,z \neq 0$, nonzero residues, equation residual $\le 1.5\times 10^{-76}$):

| IDG Family | Conical Half-Angle $\Theta$ | $M_{\rm NL}/M_P = 0.1$ ($z/M_P^2$, $|p|/M_P$) | $M_{\rm NL}/M_P = 0.5$ ($z/M_P^2$, $|p|/M_P$) | $M_{\rm NL}/M_P = 1.0$ ($z/M_P^2$, $|p|/M_P$) | $M_{\rm NL}/M_P = 5.0$ ($z/M_P^2$, $|p|/M_P$) |
|---|---|---|---|---|---|
| Exponential $n=1$ | $90^\circ$ ($\pi/2$) | `-0.0520 + 0.0089i` (`0.2296`) | `-0.6784 + 0.2240i` (`0.8452`) | `-1.7776 + 0.8680i` (`1.4065`) | `-3.8615 + 13.9570i` (`3.8054`) |
| Exponential $n=2$ | $45^\circ$ ($\pi/4$) | `-0.0010 + 0.0256i` (`0.1599`) | `-0.0220 + 0.4788i` (`0.6923`) | `-0.0730 + 1.5828i` (`1.2588`) | `+2.9250 + 15.2444i` (`3.9399`) |
| Kuz'min $n=1$ | $90^\circ$ ($\pi/2$) | `-0.0260 + 0.0025i` (`0.1617`) | `-0.4661 + 0.0991i` (`0.6903`) | `-1.4402 + 0.4965i` (`1.2343`) | `-4.7490 + 13.9078i` (`3.8336`) |
| Kuz'min $n=2$ | $45^\circ$ ($\pi/4$) | `-0.0002 + 0.0167i` (`0.1294`) | `-0.0054 + 0.3623i` (`0.6019`) | `-0.0216 + 1.2945i` (`1.1379`) | `+2.7972 + 14.9438i` (`3.8991`) |

### 2B. Acausal Exact Gödel-Type Vacua (`2605.01413v2`)

Zhao–Modesto–Bambi (`2605.01413v2` Eqs. 32–39) showed that super-renormalizable nonlocal gravity with Kuz'min/Tomboulis form factors admits exact acausal Gödel-type vacuum solutions with $\exp(H_2(\zeta)) = 1 - \frac{9}{8}\lambda$, requiring $\lambda = M_P^2/(2\Lambda_*^2) < 8/9 \iff \Lambda_* > \frac{3}{4} M_P$. Solving $\mathrm{Ein}(-\zeta^3) = \ln(1 - \frac{9}{8}\lambda)$ and checking all three vacuum field equations (Eqs. 32–34) to 80 digits gives maximum residual **`7.49e-78`** across $\Lambda_*/M_P \in \{0.8, 1.0, 2.0, 5.0, 10.0\}$, with critical CTC radius $r_c M_P = \sqrt{6/\zeta}\,(M_P/\Lambda_*)$ shrinking from `2.892` ($\Lambda_*=0.8 M_P$) to `2.607` ($\Lambda_*=M_P$) and `0.581` ($\Lambda_*=10 M_P$).

### 2C. Conical Convergence Breach, Dispersion Incompatibility & `48`-Weyl Unitarity

- **Dispersion breakdown (`2405.14056` vs `A5`/`A1c`/`W36-C`/`2410.21499`):** Outside the conical domain $|\arg z| < \pi/(2n)$, Exponential $n=1$ diverges along the timelike axis ($\log_{10}|\mathcal{M}| = 1.74$ vs $|s|^2$ ceiling $1.20$ at $|s|/M_{\rm NL}^2=4$), Exponential $n=2$ diverges along the imaginary axis ($\log_{10} = 6.95$), and Kuz'min $n=2$ diverges **double-exponentially** ($\log_{10} = 7.67$ at $R=2$, $449.5$ at $R=3$, **$258{,}647.4$** at $R=4$), destroying the Phragmén–Lindelöf polynomial bound required by twice-subtracted dispersion relations (and equally obstructing `2306.09416` non-minimal nonlocal matter).
- **Shapiro positivity (`1803.08748`) & $J=2$ tree unitarity (`hep-ph/0404182`):** Zero Shapiro time-advance holds only for GR-equivalent tree actions $R + G\gamma R + O(R^4)$, which leave the tree-level $J=2$ gravitational scattering amplitude of `48`-Weyl SM matter completely unmodified and saturate partial-wave unitarity at $E_{\rm CM}^{(48)} = \sqrt{15/73}\,M_{\rm Pl} = 0.4533\,M_{\rm Pl} = 5.534\times 10^{18}\,\mathrm{GeV}$ ($N_{\rm HW}^{(48)} = 292/3 = 40\cdot\frac{73}{30}$, compared to $N_{\rm HW}^{(45)} = 283/3$ and $5.622\times 10^{18}\,\mathrm{GeV}$ without $3\nu_R$).

![Figure 2: Pillar 2 IDG complex poles, dispersion violation, and exact Godel CTC vacua](figures/fig2_pillar2_idg_poles_godel_and_dispersion.png)

---

## Pillar 3: Nonlocal Yukawa/Hypercharge $f_y$ Theorem & Cosmological Constant Vise

### 3A. Exact Functional Extension of `W31-AB` Beyond Local $f(R)$

Integrating by parts the Litim-regulated minimal-vertex gravitational Yukawa threshold integrals (`1907.11173` App. C) for arbitrary positive momentum-dependent graviton wave-function dressings $Z_{\rm TT}(x), Z_0(x)$ ($x = q^2/k^2 \in [0,1]$) yields exact functionals:
$$-f_y^{(0)}[Z_0] = \frac{G}{160\pi}\left[\frac{2}{Z_0(1)} + \frac{48}{Z_0(1)^2}\int_0^1 x^2 Z_0(x)\,dx\right] > 0, \qquad -f_y^{(\rm TT)}[Z_{\rm TT}] = \frac{75G}{160\pi}\left[\frac{6}{Z_{\rm TT}(1)} - \frac{12}{Z_{\rm TT}(1)^2}\int_0^1 x^2 Z_{\rm TT}(x)\,dx\right].$$
- **Theorem A (Spin-0 Universal):** $-f_y^{(0)}[Z_0] > 0$ strictly for **every** positive ghost-free / tachyon-free spin-0 form factor $Z_0(x) > 0$.
- **Theorem B (Spin-2 Monotone & Unified $\eta=2$ Boundary):** For every non-decreasing positive $Z_{\rm TT}$ on $[0,1]$, $\int_0^1 x^2 Z_{\rm TT}\,dx \le \frac{1}{3} Z_{\rm TT}(1) \implies -f_y^{(\rm TT)} \ge \frac{150G}{160\pi Z_{\rm TT}(1)} > 0$. For a UV-softening power law $Z_{\rm TT}(x) = x^{-\eta/2}$ (with $Z_0=1$),
  $$-\frac{f_y(\eta)}{G} = \frac{225(2-\eta) + 9(6-\eta)}{160\pi(6-\eta)} = \frac{504 - 234\eta}{160\pi(6-\eta)},$$
  which flips sign only at **$\eta > 2$** (TT alone) and **$\eta > \frac{28}{13} = 2.1538$** (total) — strictly inside the forbidden region where Knorr's exact phase $\Phi_2(\infty) = \frac{\pi}{2}\eta$ crosses $\pi$ (negative $\rho_2$) AND the fRG Litim-regulator positivity bound $\eta < 2$ fails.

| Form-Factor Model | $f_y / G$ | $f_y^{(\rm TT)} / G$ | $f_y^{(0)} / G$ | $f_g / G$ | $f_\lambda / G$ |
|---|---|---|---|---|---|
| `U1_local_EH` (W31-AB baseline) | `-0.334225` | `-0.298416` | `-0.035810` | `+0.106103` | `+1.114085` |
| `U2_local_fR_global_max_a_11_42` (`-551/(640 pi)`) | `-0.274045` | `-0.298416` | `+0.024371` | `+0.198502` | `+0.085546` |
| `IDG_exp_c1` ($e^{x}$) | `-0.166037` | `-0.155291` | `-0.010747` | `+0.029324` | `+0.540918` |
| `IDG_exp_c10` ($e^{10x}$, UV decoupling) | `-0.000035` | `-0.000034` | `-0.000001` | `+0.000000` | `+0.000109` |
| `IDG_kuzmin_n2_c1` | `-0.210567` | `-0.197795` | `-0.012772` | `+0.034344` | `+0.684460` |
| `Glaviano_2606_13098_AS_form_factor` | `-0.247082` | `-0.224977` | `-0.022105` | `+0.054406` | `+0.819220` |
| `ALR_2606_19321_Eq79_SM48_positive_KL` | `-0.305684` | `-0.276948` | `-0.028736` | `+0.077107` | `+1.008207` |
| `Knorr_power_eta_0p415` (ALR+SM48 $\eta_{\rm TT}^*$) | `-0.289877` | `-0.254067` | `-0.035810` | `+0.121872` | `+0.995823` |
| `Knorr_power_eta_2p00_boundary` ($\eta=2$ wall) | `-0.035810` | `0.000000` | `-0.035810` | `+0.212207` | `+0.318310` |

In IDG, exponential UV decoupling drives $f_g \to 0$ along with $f_y \to 0$, leaving the SM $U(1)_Y$ Landau pole at $\sim 10^{41.6}\,\mathrm{GeV}$ uncured. Conditional Euclidean NLO non-minimal escapes (`2510.09572` Table 3: $\Theta_{y,\rm SM} = +2.2^{+1.3}_{-1.0}$) depend on Diff-invariant $\lambda_* = +0.23$ and $O(1)$ non-minimal vertices ($y_{\bar\psi\psi}=+40, y_{R^2}=+32$) subject to `2610.29717`'s $10\times$ gauge sensitivity, remain unconstructed in Lorentzian signature, and leave the cosmological constant vise untouched.

### 3B. Cosmological Constant Vise (`1407.2086` & AS UV Fixed Points vs `W35-C2`)

For the `48`-Weyl SM, $\mathrm{str}[a_0]^{(48)} = -68$ (`-66` including the graviton), with EW tree latent heat $\Delta V_{\rm EW} = 1.1888\times 10^8\,\mathrm{GeV}^4$ (`+54.67` dex above $\rho_\Lambda^{\rm ref} = 2.546\times 10^{-47}\,\mathrm{GeV}^4$), QCD bag latent heat $1.6\times 10^{-3}\,\mathrm{GeV}^4$ (`+43.80` dex), and reduced Planck density $M_P^4$ (`+120.14` dex):
- **Moffat (`1407.2086v1`) double obstruction:** The nonlocal graviton-vertex form factor $E(p_G^2) = \exp(-p_G^2/(2\Lambda_G^2))$ satisfies $E(0) = 1$ identically, providing `0.00` dex suppression of zero-momentum classical EW/QCD phase-transition vacuum jumps. Moreover, requiring $\exp(-\bar p_G^2/(2\Lambda_G^2)) = 10^{-59}$ ($\bar p_G/\Lambda_G = 16.4835$) with $\Lambda_G < 1\,\mathrm{MeV}$ ($\ell_G > 197.33\,\mathrm{fm}$) violates the MICROSCOPE Weak Equivalence Principle bound ($|\eta_{\rm WEP}| < 1.5\times 10^{-15}$) by $> 6.7\times 10^7$ (conservative atomic Lamb-shift fraction $10^{-7}$) to $> 10^{14}$ (nuclear binding).
- **AS UV fixed-point relevant-direction tuning:** From `1311.2898` Eq. (37), the `48`-Weyl SM+gravity fixed point sits at $\tilde\Lambda_*^{(48)} = -11/6, \tilde G_*^{(48)} = 2\pi/7$. With UV-relevant critical exponent $\theta_\Lambda \ge 2$ (canonical $2$; ALR Coupled (ii) $2.05$), UV perturbations amplify by $2\log_{10}(M_P/H_0) = 120.46$ decades, demanding $\ge 54.67$–$120.14$ digits of fine-tuning (and ALR `2606.19321` imposes $\Lambda_{\rm IR}=0$ by hand).

![Figure 3: Pillar 3 nonlocal f_y functional theorem and Cosmological Constant Vise](figures/fig3_pillar3_nonlocal_fy_and_cc_vise.png)

---

## Pillar 4: Audited Wave 25 Link-1 Floor, Independent Cross-Check & Lean 4.36.0 Certificate

- **Audited Wave 25 Link-1 Floor (`5/5` SHA-256 + `18/18` Exact `Fraction` Checks):** Live replay directly from `origin/main` (`1dcaa9a6`) verifies all five pinned files (`A5 c3`, `A5 c4`, `A1c e3`, `A2d S4`, `A3g g2`) including exact `M2 = 2*M1`, `c1 = 2801/100`, `A_eff(F_g3_imp) = 76677/1000`, `Erratum-60` conditional enforcement, `D35` naive fixed-$t$ rejection, and `A3g` `b_tilde = b_raw + 1` on all three IR scales.
- **Independent Zero-Local-Import Cross-Checker (`crosscheck_independent.py`):** AST inspection verifies zero local or relative imports; `18/18` checks pass (including direct numerical quadrature of Knorr Eq. C4, 64-point Gauss–Legendre verification of nonlocal $f_y$, independent power-series $\mathrm{Ein}(-u)$ Gödel root and Eqs. 32–34 residual, and independent complex pole residuals).
- **Pure-`Init` Lean `4.36.0` Formal Certificate (`lean/Wave37BLorentzianFormFactor.lean`):** Zero external imports, zero `sorry`/`admit`/`axiom`/`Classical.choice`/`native_decide`, zero compiler warnings, **`15` verified theorems** covering all four pillars, and **`12/12` live adversarial mutations rejected** by the Lean kernel (`lean_verify.py`).

---

## Open Construction Gaps (Why the Verdict Is *Scoped* Obstruction)

Our frozen verdict `SCOPED_OBSTRUCTION_NONLOCAL_FORM_FACTOR_QG` explicitly separates proven obstructions from exact open theoretical problems:
1. A full Lorentzian, gauge-invariant 2-to-2 gravitational scattering amplitude $A(s,t)$ in coupled `48`-Weyl SM + ASQG (going beyond 2-point $\rho_{\rm TT}$ and `2610.29717`'s leading-order 3-point vertex) remains unconstructed.
2. Whether non-minimal NLO Yukawa vertices (`2510.09572`) survive Lorentzian continuation and self-consistent gauge invariance without triggering Planck-scale positivity/WGC violations (`2405.08860`) remains open.
3. No Lorentzian form-factor ASQG or entire-function IDG mechanism currently resolves the `48`-Weyl SM cosmological constant vise (`+54.67` / `+43.80` dex) without fine-tuning or WEP violation.
